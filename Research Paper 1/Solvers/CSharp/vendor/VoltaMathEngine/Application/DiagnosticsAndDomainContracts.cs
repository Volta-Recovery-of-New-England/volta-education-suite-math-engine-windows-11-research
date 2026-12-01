using System.Collections.ObjectModel;
using System.Text.Json;
using System.Text.RegularExpressions;
using VoltaMathEngine.Graphing;

namespace VoltaMathEngine.Application;

public enum ErrorSeverity { Information, Warning, Error, Critical }
public enum RecoveryAction { None, Retry, Reconfigure, RecoverWorkspace, RestartApplication }
public sealed record UserSafeError(string Summary, string ActionHint, string CorrelationId, ErrorSeverity Severity, RecoveryAction Recovery);

public static class UserSafeErrorTranslator
{
    public static UserSafeError Translate(VoltaError error) => error.Category switch
    {
        VoltaErrorCategory.Math => new("The calculation could not be completed.", "Review the expression and try again.", error.CorrelationId, ErrorSeverity.Error, RecoveryAction.None),
        VoltaErrorCategory.Persistence => new("The workspace could not be saved.", "Check the workspace location and try again.", error.CorrelationId, ErrorSeverity.Error, RecoveryAction.Retry),
        VoltaErrorCategory.Policy => new("This operation is restricted.", "Review the current policy or choose another operation.", error.CorrelationId, ErrorSeverity.Warning, RecoveryAction.None),
        VoltaErrorCategory.Lifecycle => new("The application could not complete this lifecycle operation.", "Retry after the current operation finishes.", error.CorrelationId, ErrorSeverity.Error, RecoveryAction.Retry),
        _ => new("The operation could not be completed.", "Try again or use the diagnostic reference.", error.CorrelationId, error.IsRecoverable ? ErrorSeverity.Warning : ErrorSeverity.Error, error.IsRecoverable ? RecoveryAction.Retry : RecoveryAction.None)
    };
}

public sealed record DiagnosticEvent(string Type, DateTimeOffset Timestamp, VoltaErrorCategory Category, ErrorSeverity Severity, string CorrelationId, string Component, IReadOnlyDictionary<string, string> Metadata);

public static class DiagnosticEventSchema
{
    public static DiagnosticEvent Validate(DiagnosticEvent diagnostic)
    {
        if (string.IsNullOrWhiteSpace(diagnostic.Type) || diagnostic.Type.Length > 80) throw new ArgumentException("Diagnostic type is invalid.", nameof(diagnostic));
        if (string.IsNullOrWhiteSpace(diagnostic.Component) || diagnostic.Component.Length > 80) throw new ArgumentException("Diagnostic component is invalid.", nameof(diagnostic));
        if (diagnostic.Metadata.Count > 32) throw new ArgumentException("Diagnostic metadata is too large.", nameof(diagnostic));
        foreach (var item in diagnostic.Metadata)
            if (item.Key.Length is 0 or > 64 || item.Value.Length > 256) throw new ArgumentException("Diagnostic metadata is invalid.", nameof(diagnostic));
        return diagnostic with { Metadata = SensitiveDataRedactor.Redact(diagnostic.Metadata) };
    }
}

public interface IDiagnosticSink { void Write(DiagnosticEvent diagnostic); }
public sealed class InMemoryDiagnosticSink : IDiagnosticSink
{
    private readonly List<DiagnosticEvent> _events = [];
    public IReadOnlyList<DiagnosticEvent> Events => _events;
    public void Write(DiagnosticEvent diagnostic) { try { _events.Add(DiagnosticEventSchema.Validate(diagnostic)); } catch (ArgumentException) { } }
}

public sealed class LocalDiagnosticSink(string directory, long maximumBytes = 256 * 1024)
    : IDiagnosticSink
{
    private readonly object _gate = new();
    private readonly string _path = Path.Combine(directory ?? throw new ArgumentNullException(nameof(directory)), "diagnostics.jsonl");
    public void Write(DiagnosticEvent diagnostic)
    {
        try
        {
            var validated = DiagnosticEventSchema.Validate(diagnostic);
            lock (_gate)
            {
                Directory.CreateDirectory(Path.GetDirectoryName(_path)!);
                if (File.Exists(_path) && new FileInfo(_path).Length >= maximumBytes) File.Move(_path, _path + ".previous", true);
                File.AppendAllText(_path, JsonSerializer.Serialize(validated) + Environment.NewLine);
            }
        }
        catch (IOException) { }
        catch (UnauthorizedAccessException) { }
    }
}

public static class SensitiveDataRedactor
{
    private static readonly Regex SecretPattern = new("(?i)(token|secret|password|api[-_]?key)\\s*[:=]\\s*[^,;\\s]+", RegexOptions.Compiled);
    private static readonly Regex PathPattern = new("(?i)(?<![a-z0-9])(?:[a-z]:\\\\|/)[^\\s,;\\\"'<>|]+", RegexOptions.Compiled);
    public static IReadOnlyDictionary<string, string> Redact(IReadOnlyDictionary<string, string> metadata)
    {
        var result = new Dictionary<string, string>(StringComparer.Ordinal);
        foreach (var item in metadata)
        {
            if (IsSensitiveKey(item.Key)) continue;
            result[item.Key] = RedactText(item.Value);
        }
        return result;
    }
    public static string RedactText(string value) => PathPattern.Replace(SecretPattern.Replace(value, "[REDACTED]"), "[PATH]");
    private static bool IsSensitiveKey(string key)
    {
        var normalized = key.Replace("-", string.Empty, StringComparison.Ordinal).Replace("_", string.Empty, StringComparison.Ordinal);
        return key.Contains("prompt", StringComparison.OrdinalIgnoreCase) || key.Contains("expression", StringComparison.OrdinalIgnoreCase) || key.Contains("workspace", StringComparison.OrdinalIgnoreCase) || key.Contains("token", StringComparison.OrdinalIgnoreCase) || key.Contains("secret", StringComparison.OrdinalIgnoreCase) || key.Contains("password", StringComparison.OrdinalIgnoreCase) || normalized.Contains("apikey", StringComparison.OrdinalIgnoreCase);
    }
}

public sealed record ValidationIssue(string Code, string Message);
public static class SecureInputValidator
{
    public static IReadOnlyList<ValidationIssue> Text(string? value, int maximumLength, bool required = true)
    {
        var isMissing = required && string.IsNullOrWhiteSpace(value);
        var isTooLarge = value is not null && value.Length > maximumLength;
        if (!isMissing && !isTooLarge) return Array.Empty<ValidationIssue>();
        var issues = new List<ValidationIssue>(2);
        if (isMissing) issues.Add(new("required", "A value is required."));
        if (isTooLarge) issues.Add(new("too-large", "The value exceeds the supported size."));
        return issues;
    }
    public static IReadOnlyList<ValidationIssue> Path(string? value, string root)
    {
        var textIssues = Text(value, 4096);
        if (textIssues.Count > 0) return textIssues;
        try
        {
            var fullRoot = System.IO.Path.GetFullPath(root).TrimEnd(System.IO.Path.DirectorySeparatorChar) + System.IO.Path.DirectorySeparatorChar;
            var fullPath = System.IO.Path.GetFullPath(value!);
            return fullPath.StartsWith(fullRoot, StringComparison.OrdinalIgnoreCase)
                ? Array.Empty<ValidationIssue>()
                : new[] { new ValidationIssue("outside-root", "The path is outside the allowed root.") };
        }
        catch (ArgumentException) { return new[] { new ValidationIssue("invalid-path", "The path is invalid.") }; }
    }
}

public readonly record struct WorkspaceIdentity(Guid Value)
{
    public static WorkspaceIdentity Create() => new(Guid.NewGuid());
    public static WorkspaceIdentity Parse(string value) => Guid.TryParse(value, out var id) && id != Guid.Empty ? new(id) : throw new FormatException("Workspace identity is invalid.");
}
public readonly record struct DocumentIdentity(Guid Value)
{
    public static DocumentIdentity Create() => new(Guid.NewGuid());
    public static DocumentIdentity Parse(string value) => Guid.TryParse(value, out var id) && id != Guid.Empty ? new(id) : throw new FormatException("Document identity is invalid.");
}

public sealed record WorkspaceMetadata(string Title, DateTimeOffset CreatedAt, DateTimeOffset ModifiedAt, int FormatVersion = 1, string? Description = null)
{
    public WorkspaceMetadata Validate() => SecureInputValidator.Text(Title, 200).Count == 0 && (Description is null || SecureInputValidator.Text(Description, 2000, false).Count == 0) && FormatVersion > 0 ? this : throw new ArgumentException("Workspace metadata is invalid.");
}
public sealed record DocumentMetadata(string Title, DateTimeOffset CreatedAt, DateTimeOffset ModifiedAt, string Type = "math", string? Description = null)
{
    public DocumentMetadata Validate() => SecureInputValidator.Text(Title, 200).Count == 0 && SecureInputValidator.Text(Type, 40).Count == 0 && (Description is null || SecureInputValidator.Text(Description, 2000, false).Count == 0) ? this : throw new ArgumentException("Document metadata is invalid.");
}
public sealed record MathDocument(DocumentIdentity Id, DocumentMetadata Metadata, string CanonicalContent, GraphWorkspaceState? GraphState = null)
{
    private const int MaximumCanonicalContentCharacters = 5_000_000;
    public MathDocument Validate() { Metadata.Validate(); if (SecureInputValidator.Text(CanonicalContent, MaximumCanonicalContentCharacters, false).Count > 0) throw new ArgumentException("Document content is invalid."); return this; }
}

public enum WorkspaceLifecycleState { Created, Open, Loaded, Dirty, Closing, Closed, Recovery }
public sealed class WorkspaceAggregate
{
    private readonly Dictionary<DocumentIdentity, MathDocument> _documents = [];
    private readonly List<DocumentIdentity> _documentOrder = [];
    private IReadOnlyList<MathDocument>? _documentsSnapshot;
    private bool _relationshipsValidated;
    public WorkspaceIdentity Id { get; }
    public WorkspaceMetadata Metadata { get; private set; }
    public WorkspaceLifecycleState State { get; private set; } = WorkspaceLifecycleState.Created;
    public IReadOnlyList<MathDocument> Documents
    {
        get
        {
            if (_documentsSnapshot is not null) return _documentsSnapshot;
            var documents = new MathDocument[_documentOrder.Count];
            for (var index = 0; index < documents.Length; index++) documents[index] = _documents[_documentOrder[index]];
            return _documentsSnapshot = new ReadOnlyCollection<MathDocument>(documents);
        }
    }
    public DocumentIdentity? ActiveDocumentId { get; private set; }
    public WorkspaceAggregate(WorkspaceIdentity id, WorkspaceMetadata metadata) { if (id.Value == Guid.Empty) throw new ArgumentException("Workspace identity is invalid.", nameof(id)); Id = id; Metadata = metadata.Validate(); }
    public void Rename(string title) => Metadata = (Metadata with { Title = title, ModifiedAt = DateTimeOffset.UtcNow }).Validate();
    public void Attach(MathDocument document) { document.Validate(); if (!_documents.TryAdd(document.Id, document)) throw new InvalidOperationException("Document is already attached."); _documentOrder.Add(document.Id); _documentsSnapshot = null; _relationshipsValidated = false; ActiveDocumentId ??= document.Id; }
    public void Detach(DocumentIdentity id) { if (!_documents.Remove(id)) throw new KeyNotFoundException("Document is not attached."); _documentOrder.Remove(id); _documentsSnapshot = null; _relationshipsValidated = false; if (ActiveDocumentId == id) ActiveDocumentId = _documentOrder.FirstOrDefault(); }
    public void Move(DocumentIdentity id, int index) { if (!_documents.ContainsKey(id)) throw new KeyNotFoundException("Document is not attached."); if (index < 0 || index >= _documentOrder.Count) throw new ArgumentOutOfRangeException(nameof(index)); _documentOrder.Remove(id); _documentOrder.Insert(index, id); _documentsSnapshot = null; _relationshipsValidated = false; }
    public void SetActive(DocumentIdentity id) { if (!_documents.ContainsKey(id)) throw new KeyNotFoundException("Document is not attached."); ActiveDocumentId = id; }
    public void ValidateRelationships()
    {
        if (_relationshipsValidated) return;
        if (_documentOrder.Count != _documents.Count) throw new InvalidOperationException("Workspace document relationships are invalid.");
        var identities = new HashSet<DocumentIdentity>(_documentOrder.Count);
        foreach (var id in _documentOrder)
            if (!identities.Add(id) || !_documents.ContainsKey(id)) throw new InvalidOperationException("Workspace document relationships are invalid.");
        if (ActiveDocumentId is not null && !_documents.ContainsKey(ActiveDocumentId.Value)) throw new InvalidOperationException("Active document relationship is invalid.");
        _relationshipsValidated = true;
    }
    public void Transition(WorkspaceLifecycleState target)
    {
        var legal = (State, target) switch { (WorkspaceLifecycleState.Created, WorkspaceLifecycleState.Open) => true, (WorkspaceLifecycleState.Open, WorkspaceLifecycleState.Loaded) => true, (WorkspaceLifecycleState.Open, WorkspaceLifecycleState.Dirty) => true, (WorkspaceLifecycleState.Loaded, WorkspaceLifecycleState.Dirty) => true, (WorkspaceLifecycleState.Dirty, WorkspaceLifecycleState.Open) => true, (WorkspaceLifecycleState.Dirty, WorkspaceLifecycleState.Closing) => true, (WorkspaceLifecycleState.Open, WorkspaceLifecycleState.Closing) => true, (WorkspaceLifecycleState.Loaded, WorkspaceLifecycleState.Closing) => true, (WorkspaceLifecycleState.Closing, WorkspaceLifecycleState.Closed) => true, (_, WorkspaceLifecycleState.Recovery) => true, (WorkspaceLifecycleState.Recovery, WorkspaceLifecycleState.Open) => true, _ => false };
        if (!legal) throw new InvalidOperationException($"Workspace transition '{State}' to '{target}' is invalid.");
        State = target;
    }
}
