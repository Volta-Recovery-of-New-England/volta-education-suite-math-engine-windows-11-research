using System.Collections.ObjectModel;
using System.Text;
using System.Text.Json;
using VoltaMathEngine.Graphing;

namespace VoltaMathEngine.Application;

public sealed record PersistenceSchemaVersion
{
    public PersistenceSchemaVersion(string schemaId, int workspaceVersion, int documentVersion)
    {
        SchemaId = string.IsNullOrWhiteSpace(schemaId) ? throw new ArgumentException("Schema identity is required.", nameof(schemaId)) : schemaId;
        WorkspaceVersion = workspaceVersion < 1 ? throw new ArgumentOutOfRangeException(nameof(workspaceVersion)) : workspaceVersion;
        DocumentVersion = documentVersion < 1 ? throw new ArgumentOutOfRangeException(nameof(documentVersion)) : documentVersion;
    }
    public string SchemaId { get; }
    public int WorkspaceVersion { get; }
    public int DocumentVersion { get; }
}

public static class PersistenceSchemaRegistry
{
    public static PersistenceSchemaVersion Current { get; } = new("volta.math-engine.workspace", 1, 1);
    public static IReadOnlySet<int> SupportedWorkspaceVersions { get; } = new HashSet<int> { Current.WorkspaceVersion };
    public static IReadOnlySet<int> SupportedDocumentVersions { get; } = new HashSet<int> { Current.DocumentVersion };
}

public enum VersionCompatibility { Current, SupportedOlder, Future, UnsupportedOlder, Unversioned, Malformed }

public sealed record VersionCompatibilityResult(VersionCompatibility Compatibility, string SchemaId, int? Version, string Diagnostic)
{
    public bool CanRead => Compatibility is VersionCompatibility.Current or VersionCompatibility.SupportedOlder;
}

public static class PersistenceVersionDetector
{
    public static VersionCompatibilityResult Classify(string? schemaId, int? version, int currentVersion, IReadOnlySet<int> supportedVersions)
    {
        if (string.IsNullOrWhiteSpace(schemaId)) return new(VersionCompatibility.Unversioned, "", version, "Persistence schema identity is missing.");
        if (version is null || version < 0) return new(VersionCompatibility.Malformed, schemaId ?? "", version, "Persistence version metadata is malformed.");
        if (!StringComparer.Ordinal.Equals(schemaId, PersistenceSchemaRegistry.Current.SchemaId)) return new(VersionCompatibility.UnsupportedOlder, schemaId, version, "Persistence schema has no registered compatible reader.");
        if (version > currentVersion) return new(VersionCompatibility.Future, schemaId ?? "", version, "Persistence version is newer than this engine.");
        if (version == currentVersion) return new(VersionCompatibility.Current, schemaId, version, "Persistence version is supported.");
        if (supportedVersions.Contains(version.Value)) return new(VersionCompatibility.SupportedOlder, schemaId ?? "", version, "Persistence version is supported by a registered reader.");
        return new(VersionCompatibility.UnsupportedOlder, schemaId ?? "", version, "Persistence version is older and has no registered reader.");
    }
}

public interface IVersionedMigration
{
    string SchemaId { get; }
    int FromVersion { get; }
    int ToVersion { get; }
    string Migrate(string content);
}

public sealed class MigrationRegistry
{
    private readonly Dictionary<(string SchemaId, int From, int To), IVersionedMigration> _migrations = [];
    public void Register(IVersionedMigration migration)
    {
        ArgumentNullException.ThrowIfNull(migration);
        if (migration.FromVersion < 1 || migration.ToVersion <= migration.FromVersion) throw new ArgumentException("Migration versions must move forward.", nameof(migration));
        if (!_migrations.TryAdd((migration.SchemaId, migration.FromVersion, migration.ToVersion), migration)) throw new InvalidOperationException("The migration is already registered.");
    }

    public string Migrate(string schemaId, int fromVersion, int toVersion, string content)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(schemaId);
        ArgumentNullException.ThrowIfNull(content);
        if (fromVersion == toVersion) return content;
        if (!_migrations.TryGetValue((schemaId, fromVersion, toVersion), out var migration)) throw new InvalidOperationException("No migration is registered for the requested versions.");
        var migrated = migration.Migrate(content);
        if (string.IsNullOrWhiteSpace(migrated)) throw new InvalidOperationException("A migration returned empty content.");
        return migrated;
    }
}

public enum PipelineResultStatus { Success, InvalidInput, Canceled, Failed }
public sealed record PipelineIssue(string Code, string Message);
public sealed record PipelineResult<T>(PipelineResultStatus Status, T? Value, IReadOnlyList<PipelineIssue> Issues, bool IsLossy = false)
{
    public bool IsSuccess => Status == PipelineResultStatus.Success;
    public static PipelineResult<T> Success(T value, bool isLossy = false, params PipelineIssue[] issues) => new(PipelineResultStatus.Success, value, issues, isLossy);
    public static PipelineResult<T> Failure(PipelineResultStatus status, params PipelineIssue[] issues) => new(status, default, issues);
}

public sealed record ImportRequest
{
    public ImportRequest(string formatId, string content, IReadOnlyDictionary<string, string>? options = null)
    {
        FormatId = formatId?.Trim() ?? throw new ArgumentNullException(nameof(formatId));
        if (string.IsNullOrWhiteSpace(FormatId)) throw new ArgumentException("Import format is required.", nameof(formatId));
        Content = content ?? throw new ArgumentNullException(nameof(content)); Options = options;
    }
    public string FormatId { get; }
    public string Content { get; }
    public IReadOnlyDictionary<string, string>? Options { get; }
}

public sealed record ExportRequest(string FormatId, string? Destination = null, IReadOnlyDictionary<string, string>? Options = null);
public sealed record ImportPreview<T>(T Value, IReadOnlyList<PipelineIssue> Warnings, bool IsLossy);
public interface IImporter<T> { string FormatId { get; } PipelineResult<ImportPreview<T>> Import(ImportRequest request, CancellationToken cancellationToken = default); }
public interface IExporter<T> { string FormatId { get; } PipelineResult<string> Export(T value, ExportRequest request, CancellationToken cancellationToken = default); }

public sealed class WorkspaceImportPipeline
{
    public PipelineResult<WorkspaceAggregate> Commit(IImporter<WorkspaceAggregate> importer, ImportRequest request, WorkspaceAggregate? current = null, CancellationToken cancellationToken = default)
    {
        ArgumentNullException.ThrowIfNull(importer);
        if (!StringComparer.Ordinal.Equals(importer.FormatId, request.FormatId)) return PipelineResult<WorkspaceAggregate>.Failure(PipelineResultStatus.InvalidInput, new[] { new PipelineIssue("format.mismatch", "The importer does not support the requested format.") });
        var preview = importer.Import(request, cancellationToken);
        if (!preview.IsSuccess || preview.Value is null) return new(preview.Status, default, preview.Issues, preview.IsLossy);
        try { preview.Value.Value.ValidateRelationships(); return PipelineResult<WorkspaceAggregate>.Success(preview.Value.Value, preview.Value.IsLossy, preview.Value.Warnings.ToArray()); }
        catch (Exception exception) when (exception is ArgumentException or InvalidOperationException) { return PipelineResult<WorkspaceAggregate>.Failure(PipelineResultStatus.InvalidInput, new[] { new PipelineIssue("workspace.invalid", exception.Message) }); }
    }
}

public sealed record SanitizedExternalValue(string Value, IReadOnlyList<PipelineIssue> Issues)
{
    public bool IsLossy => Issues.Count > 0;
}

public static class ExternalInputSanitizer
{
    public static SanitizedExternalValue Text(string? value, int maxLength = 4096)
    {
        value ??= string.Empty;
        if (maxLength < 1) throw new ArgumentOutOfRangeException(nameof(maxLength));
        var trimmed = value.Trim();
        var firstFilteredCharacter = -1;
        for (var index = 0; index < value.Length; index++)
            if (char.IsControl(value[index]) && value[index] is not ('\n' or '\r' or '\t')) { firstFilteredCharacter = index; break; }
        var normalized = firstFilteredCharacter < 0 ? trimmed : FilterText(value).Trim();
        List<PipelineIssue>? issues = null;
        if (normalized.Length != trimmed.Length) (issues ??= new List<PipelineIssue>(2)).Add(new("text.normalized", "External text was normalized."));
        if (normalized.Length > maxLength) { normalized = normalized[..maxLength]; (issues ??= new List<PipelineIssue>(2)).Add(new("text.truncated", "External text exceeded the permitted length.")); }
        return new(normalized, issues is null ? Array.Empty<PipelineIssue>() : issues);
    }

    private static string FilterText(string value)
    {
        var filtered = new StringBuilder(value.Length);
        foreach (var character in value)
            if (!char.IsControl(character) || character is '\n' or '\r' or '\t') filtered.Append(character);
        return filtered.ToString();
    }

    public static SanitizedExternalValue RelativePath(string? path)
    {
        var input = path?.Trim() ?? string.Empty;
        if (Path.IsPathRooted(input) || input.Contains("..", StringComparison.Ordinal)) return new(string.Empty, new[] { new PipelineIssue("path.rejected", "External paths must be relative and contained.") });
        var normalized = input.Replace('\\', '/');
        if (normalized.Contains(':') || normalized.StartsWith("//", StringComparison.Ordinal)) return new(string.Empty, new[] { new PipelineIssue("path.rejected", "External path syntax is not permitted.") });
        return new(normalized, Array.Empty<PipelineIssue>());
    }
}

public sealed record WorkspaceValidationIssue(string Code, string Message);
public sealed record WorkspaceValidationResult(bool IsValid, IReadOnlyList<WorkspaceValidationIssue> Issues);
public sealed class ImportedWorkspaceValidator
{
    public WorkspaceValidationResult Validate(WorkspaceAggregate workspace, int maxDocuments = 1000)
    {
        ArgumentNullException.ThrowIfNull(workspace);
        var issues = new List<WorkspaceValidationIssue>();
        try { workspace.ValidateRelationships(); } catch (Exception exception) when (exception is ArgumentException or InvalidOperationException or KeyNotFoundException) { issues.Add(new("relationships.invalid", exception.Message)); }
        if (workspace.Documents.Count > maxDocuments) issues.Add(new("documents.limit", "The imported workspace contains too many documents."));
        return new(issues.Count == 0, issues);
    }
}

public sealed record PortableDocument(string Id, string Title, string CanonicalContent, GraphWorkspaceState? GraphState = null);
public sealed record PortableWorkspace(string SchemaId, int Version, string WorkspaceId, IReadOnlyList<PortableDocument> Documents);
public sealed class PortableWorkspaceCodec
{
    private static readonly JsonSerializerOptions Options = new() { WriteIndented = true };
    public string Export(WorkspaceAggregate workspace)
    {
        ArgumentNullException.ThrowIfNull(workspace);
        workspace.ValidateRelationships();
        var sourceDocuments = workspace.Documents;
        var documents = new PortableDocument[sourceDocuments.Count];
        for (var index = 0; index < documents.Length; index++)
        {
            var document = sourceDocuments[index];
            documents[index] = new PortableDocument(document.Id.Value.ToString("D"), document.Metadata.Title, document.CanonicalContent, document.GraphState);
        }
        var portable = new PortableWorkspace(PersistenceSchemaRegistry.Current.SchemaId, PersistenceSchemaRegistry.Current.WorkspaceVersion, workspace.Id.Value.ToString("D"), documents);
        return JsonSerializer.Serialize(portable, Options);
    }
    public WorkspaceAggregate Import(string content)
    {
        if (string.IsNullOrWhiteSpace(content)) throw new WorkspaceLoadException(WorkspaceLoadFailureKind.MissingRequiredField, "Portable workspace content is empty.");
        PortableWorkspace? portable;
        try { portable = JsonSerializer.Deserialize<PortableWorkspace>(content); }
        catch (JsonException exception) { throw new WorkspaceLoadException(WorkspaceLoadFailureKind.InvalidJson, "Portable workspace content is not valid JSON.", exception); }
        if (portable is null || string.IsNullOrWhiteSpace(portable.SchemaId) || string.IsNullOrWhiteSpace(portable.WorkspaceId) || portable.Documents is null) throw new WorkspaceLoadException(WorkspaceLoadFailureKind.MissingRequiredField, "Portable workspace required fields are missing.");
        if (!StringComparer.Ordinal.Equals(portable.SchemaId, PersistenceSchemaRegistry.Current.SchemaId)) throw new WorkspaceLoadException(WorkspaceLoadFailureKind.UnsupportedVersion, "Portable workspace version is not supported.");
        var compatibility = PersistenceVersionDetector.Classify(portable.SchemaId, portable.Version, PersistenceSchemaRegistry.Current.WorkspaceVersion, PersistenceSchemaRegistry.SupportedWorkspaceVersions);
        if (compatibility.Compatibility == VersionCompatibility.Future) throw new WorkspaceLoadException(WorkspaceLoadFailureKind.UnsupportedVersion, compatibility.Diagnostic);
        if (!compatibility.CanRead) throw new WorkspaceLoadException(WorkspaceLoadFailureKind.UnsupportedOlderVersion, compatibility.Diagnostic);
        try
        {
            var now = DateTimeOffset.UtcNow;
            var workspace = new WorkspaceAggregate(WorkspaceIdentity.Parse(portable.WorkspaceId), new("Portable Workspace", now, now));
            foreach (var document in portable.Documents)
            {
                if (document is null || string.IsNullOrWhiteSpace(document.Id) || string.IsNullOrWhiteSpace(document.Title) || document.CanonicalContent is null) throw new WorkspaceLoadException(WorkspaceLoadFailureKind.MissingRequiredField, "Portable document required fields are missing.");
                workspace.Attach(new MathDocument(DocumentIdentity.Parse(document.Id), new(document.Title, now, now), document.CanonicalContent, document.GraphState));
            }
            workspace.ValidateRelationships();
            return workspace;
        }
        catch (WorkspaceLoadException) { throw; }
        catch (Exception exception) when (exception is ArgumentException or FormatException or InvalidOperationException)
        { throw new WorkspaceLoadException(WorkspaceLoadFailureKind.InvalidData, "Portable workspace data is invalid.", exception); }
    }
}

public sealed class JsonWorkspaceImporter : IImporter<WorkspaceAggregate>
{
    private readonly IWorkspaceSerializer _serializer;
    public JsonWorkspaceImporter(IWorkspaceSerializer? serializer = null) => _serializer = serializer ?? new JsonWorkspaceSerializer();
    public string FormatId => "volta.workspace.json";
    public PipelineResult<ImportPreview<WorkspaceAggregate>> Import(ImportRequest request, CancellationToken cancellationToken = default)
    {
        if (cancellationToken.IsCancellationRequested) return PipelineResult<ImportPreview<WorkspaceAggregate>>.Failure(PipelineResultStatus.Canceled, new[] { new PipelineIssue("import.canceled", "Import was canceled.") });
        if (!StringComparer.Ordinal.Equals(request.FormatId, FormatId)) return PipelineResult<ImportPreview<WorkspaceAggregate>>.Failure(PipelineResultStatus.InvalidInput, new[] { new PipelineIssue("format.unsupported", "The requested import format is not supported.") });
        try
        {
            var workspace = _serializer.Deserialize(request.Content);
            var validation = new ImportedWorkspaceValidator().Validate(workspace);
            return validation.IsValid ? PipelineResult<ImportPreview<WorkspaceAggregate>>.Success(new(workspace, [], false)) : PipelineResult<ImportPreview<WorkspaceAggregate>>.Failure(PipelineResultStatus.InvalidInput, validation.Issues.Select(issue => new PipelineIssue(issue.Code, issue.Message)).ToArray());
        }
        catch (WorkspaceLoadException exception) { return PipelineResult<ImportPreview<WorkspaceAggregate>>.Failure(PipelineResultStatus.InvalidInput, new[] { new PipelineIssue($"import.{exception.Kind}", exception.Message) }); }
    }
}

public sealed class JsonWorkspaceExporter : IExporter<WorkspaceAggregate>
{
    private readonly IWorkspaceSerializer _serializer;
    public JsonWorkspaceExporter(IWorkspaceSerializer? serializer = null) => _serializer = serializer ?? new JsonWorkspaceSerializer();
    public string FormatId => "volta.workspace.json";
    public PipelineResult<string> Export(WorkspaceAggregate value, ExportRequest request, CancellationToken cancellationToken = default)
    {
        ArgumentNullException.ThrowIfNull(value);
        if (cancellationToken.IsCancellationRequested) return PipelineResult<string>.Failure(PipelineResultStatus.Canceled, new[] { new PipelineIssue("export.canceled", "Export was canceled.") });
        if (!StringComparer.Ordinal.Equals(request.FormatId, FormatId)) return PipelineResult<string>.Failure(PipelineResultStatus.InvalidInput, new[] { new PipelineIssue("format.unsupported", "The requested export format is not supported.") });
        try { return PipelineResult<string>.Success(_serializer.Serialize(value)); }
        catch (Exception exception) when (exception is ArgumentException or InvalidOperationException) { return PipelineResult<string>.Failure(PipelineResultStatus.Failed, new[] { new PipelineIssue("export.failed", exception.Message) }); }
    }
}
