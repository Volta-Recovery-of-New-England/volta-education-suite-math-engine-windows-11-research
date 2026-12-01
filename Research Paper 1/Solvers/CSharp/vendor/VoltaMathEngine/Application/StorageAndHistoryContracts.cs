using System.Security.Cryptography;
using System.Text;
using System.Text.Json;
using VoltaMathEngine.Graphing;

namespace VoltaMathEngine.Application;

public static class WorkspaceFormatVersion { public static readonly int Current = PersistenceSchemaRegistry.Current.WorkspaceVersion; }
public static class DocumentFormatVersion { public static readonly int Current = PersistenceSchemaRegistry.Current.DocumentVersion; }

public enum WorkspaceLoadFailureKind { InvalidJson, MissingRequiredField, UnsupportedVersion, UnsupportedOlderVersion, FutureVersion, Unversioned, InvalidData, CorruptRelationship, IoFailure }
public sealed class WorkspaceLoadException(WorkspaceLoadFailureKind kind, string message, Exception? inner = null) : Exception(message, inner) { public WorkspaceLoadFailureKind Kind { get; } = kind; }

public sealed record DocumentStorageRecord(int FormatVersion, string Id, DocumentMetadata Metadata, string CanonicalContent, GraphWorkspaceState? GraphState = null);
public sealed record WorkspaceStorageRecord(int FormatVersion, string Id, WorkspaceMetadata Metadata, IReadOnlyList<DocumentStorageRecord> Documents, string? ActiveDocumentId, string? SchemaId = null);

public interface IWorkspaceSerializer
{
    string Serialize(WorkspaceAggregate workspace);
    WorkspaceAggregate Deserialize(string content);
}

public sealed class JsonWorkspaceSerializer : IWorkspaceSerializer
{
    private static readonly JsonSerializerOptions Options = new(JsonSerializerDefaults.General) { WriteIndented = true, PropertyNameCaseInsensitive = false };

    public string Serialize(WorkspaceAggregate workspace)
    {
        ArgumentNullException.ThrowIfNull(workspace);
        workspace.ValidateRelationships();
        var sourceDocuments = workspace.Documents;
        var documents = new DocumentStorageRecord[sourceDocuments.Count];
        for (var index = 0; index < documents.Length; index++)
        {
            var document = sourceDocuments[index];
            documents[index] = new DocumentStorageRecord(DocumentFormatVersion.Current, document.Id.Value.ToString("D"), document.Metadata, document.CanonicalContent, document.GraphState);
        }
        var record = new WorkspaceStorageRecord(WorkspaceFormatVersion.Current, workspace.Id.Value.ToString("D"), workspace.Metadata with { FormatVersion = WorkspaceFormatVersion.Current },
            documents,
            workspace.ActiveDocumentId?.Value.ToString("D"), PersistenceSchemaRegistry.Current.SchemaId);
        return JsonSerializer.Serialize(record, Options);
    }

    public WorkspaceAggregate Deserialize(string content)
    {
        if (string.IsNullOrWhiteSpace(content)) throw new WorkspaceLoadException(WorkspaceLoadFailureKind.MissingRequiredField, "Workspace content is empty.");
        WorkspaceStorageRecord? record;
        try { record = JsonSerializer.Deserialize<WorkspaceStorageRecord>(content, Options); }
        catch (JsonException exception) { throw new WorkspaceLoadException(WorkspaceLoadFailureKind.InvalidJson, "Workspace content is not valid JSON.", exception); }
        if (record is null || string.IsNullOrWhiteSpace(record.Id) || record.Metadata is null || record.Documents is null) throw new WorkspaceLoadException(WorkspaceLoadFailureKind.MissingRequiredField, "Workspace required fields are missing.");
        var compatibility = PersistenceVersionDetector.Classify(record.SchemaId, record.FormatVersion, WorkspaceFormatVersion.Current, PersistenceSchemaRegistry.SupportedWorkspaceVersions);
        EnsureReadableVersion(compatibility);
        EnsureReadableVersion(PersistenceVersionDetector.Classify(record.SchemaId, record.Metadata.FormatVersion, WorkspaceFormatVersion.Current, PersistenceSchemaRegistry.SupportedWorkspaceVersions));
        try
        {
            var workspace = new WorkspaceAggregate(WorkspaceIdentity.Parse(record.Id), record.Metadata with { FormatVersion = WorkspaceFormatVersion.Current });
            foreach (var document in record.Documents)
            {
                if (document is null || string.IsNullOrWhiteSpace(document.Id) || document.Metadata is null || document.CanonicalContent is null) throw new WorkspaceLoadException(WorkspaceLoadFailureKind.MissingRequiredField, "Document required fields are missing.");
                EnsureReadableVersion(PersistenceVersionDetector.Classify(record.SchemaId, document.FormatVersion, DocumentFormatVersion.Current, PersistenceSchemaRegistry.SupportedDocumentVersions));
                workspace.Attach(new MathDocument(DocumentIdentity.Parse(document.Id), document.Metadata, document.CanonicalContent, document.GraphState));
            }
            if (record.ActiveDocumentId is not null) workspace.SetActive(DocumentIdentity.Parse(record.ActiveDocumentId));
            workspace.ValidateRelationships();
            return workspace;
        }
        catch (WorkspaceLoadException) { throw; }
        catch (KeyNotFoundException exception) { throw new WorkspaceLoadException(WorkspaceLoadFailureKind.CorruptRelationship, "Workspace relationships are invalid.", exception); }
        catch (Exception exception) when (exception is ArgumentException or FormatException or InvalidOperationException)
        { throw new WorkspaceLoadException(WorkspaceLoadFailureKind.InvalidData, "Workspace data is invalid.", exception); }
    }

    private static void EnsureReadableVersion(VersionCompatibilityResult compatibility)
    {
        if (compatibility.CanRead) return;
        var failureKind = compatibility.Compatibility switch
        {
            VersionCompatibility.Unversioned => WorkspaceLoadFailureKind.Unversioned,
            VersionCompatibility.Future => WorkspaceLoadFailureKind.FutureVersion,
            VersionCompatibility.Malformed => WorkspaceLoadFailureKind.UnsupportedVersion,
            _ => WorkspaceLoadFailureKind.UnsupportedOlderVersion
        };
        throw new WorkspaceLoadException(failureKind, compatibility.Diagnostic);
    }
}

public sealed class AtomicFileStore
{
    public void Save(string path, string content, Action? beforeCommit = null)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(path);
        var directory = Path.GetDirectoryName(Path.GetFullPath(path))!;
        Directory.CreateDirectory(directory);
        var temporaryPath = path + ".tmp-" + Guid.NewGuid().ToString("N");
        try
        {
            using (var stream = new FileStream(temporaryPath, FileMode.CreateNew, FileAccess.Write, FileShare.None, 64 * 1024, FileOptions.SequentialScan))
            using (var writer = new StreamWriter(stream, new UTF8Encoding(false))) { writer.Write(content); writer.Flush(); stream.Flush(true); }
            beforeCommit?.Invoke();
            File.Move(temporaryPath, path, true);
        }
        finally { if (File.Exists(temporaryPath)) File.Delete(temporaryPath); }
    }
}

public sealed record HistoryOperation(string Name, Action Apply, Action Undo);
public sealed class HistoryManager
{
    private readonly Stack<HistoryOperation> _undo = [];
    private readonly Stack<HistoryOperation> _redo = [];
    private List<HistoryOperation>? _group;
    public bool CanUndo => _undo.Count > 0;
    public bool CanRedo => _redo.Count > 0;
    public void Execute(HistoryOperation operation) { ArgumentNullException.ThrowIfNull(operation); operation.Apply(); if (_group is null) _undo.Push(operation); else _group.Add(operation); _redo.Clear(); }
    public void BeginGroup() { if (_group is not null) throw new InvalidOperationException("A history group is already open."); _group = []; }
    public void CommitGroup(string name) { if (_group is null) throw new InvalidOperationException("No history group is open."); var operations = _group; _group = null; if (operations.Count == 0) return; _undo.Push(new HistoryOperation(name, () => { foreach (var operation in operations) operation.Apply(); }, () => { foreach (var operation in operations.AsEnumerable().Reverse()) operation.Undo(); })); }
    public void Undo() { if (_group is not null) throw new InvalidOperationException("Close the history group before undoing."); var operation = _undo.Pop(); operation.Undo(); _redo.Push(operation); }
    public void Redo() { if (_group is not null) throw new InvalidOperationException("Close the history group before redoing."); var operation = _redo.Pop(); operation.Apply(); _undo.Push(operation); }
}

public sealed class DirtyStateTracker
{
    private string? _savedHash;
    public bool IsDirty { get; private set; }
    public void MarkSaved(string serializedState) { _savedHash = Hash(serializedState); IsDirty = false; }
    public void MarkChanged(string serializedState) { IsDirty = _savedHash is null || !StringComparer.Ordinal.Equals(_savedHash, Hash(serializedState)); }
    private static string Hash(string value) => Convert.ToHexString(SHA256.HashData(Encoding.UTF8.GetBytes(value)));
}

public sealed class AutosaveCoordinator
{
    private readonly Func<CancellationToken, Task> _save;
    private int _dirty;
    public AutosaveCoordinator(Func<CancellationToken, Task> save) => _save = save ?? throw new ArgumentNullException(nameof(save));
    public void MarkDirty() => Interlocked.Exchange(ref _dirty, 1);
    public async Task FlushAsync(CancellationToken cancellationToken = default)
    {
        if (Interlocked.Exchange(ref _dirty, 0) != 1) return;
        try { await _save(cancellationToken).ConfigureAwait(false); }
        catch
        {
            Interlocked.Exchange(ref _dirty, 1);
            throw;
        }
    }
}

public sealed record RecoverySnapshot(string Id, DateTimeOffset CreatedAt, string WorkspaceContent);
public sealed class RecoverySnapshotStore(string directory)
{
    private readonly string _directory = directory ?? throw new ArgumentNullException(nameof(directory));
    public string Save(string workspaceContent) { Directory.CreateDirectory(_directory); var snapshot = new RecoverySnapshot(Guid.NewGuid().ToString("N"), DateTimeOffset.UtcNow, workspaceContent); var path = Path.Combine(_directory, snapshot.Id + ".snapshot.json"); new AtomicFileStore().Save(path, JsonSerializer.Serialize(snapshot)); return path; }
    public IEnumerable<RecoverySnapshot> LoadValid(IWorkspaceSerializer serializer) { foreach (var path in Directory.EnumerateFiles(_directory, "*.snapshot.json")) { RecoverySnapshot? snapshot = null; try { snapshot = JsonSerializer.Deserialize<RecoverySnapshot>(File.ReadAllText(path)); if (snapshot is not null) serializer.Deserialize(snapshot.WorkspaceContent); } catch (Exception exception) when (snapshot is null || exception is WorkspaceLoadException or IOException or UnauthorizedAccessException or JsonException) { continue; } if (snapshot is not null) yield return snapshot; } }
}
