using System.Text.Json;
using System.Text.Json.Nodes;
using VoltaMathEngine.Application;

namespace VoltaMathEngine.Lab;

/// <summary>One entry as recorded when a workspace was saved. The result and status are what the engine produced then.</summary>
public sealed record LabStoredEntry(string Id, string Source, string? ResultText, LabVerificationState Status, long Revision = 1, bool IsPrivate = false)
{
    public static LabStoredEntry From(string id, LabResult result, long revision, bool isPrivate = false) =>
        new(id, result.Input.Source, ResultSummary(result), result.Verification.State, revision, isPrivate);

    public static string? ResultSummary(LabResult result) => result.Forms.Count > 0 ? result.Forms[0].Text : result.Working?.Heading;
}

public sealed record LabStoredBlock(string Id, string Expression, string EntryId, long LabRevision);

public sealed record LabStoredGraph(string EntryId, double XMin, double XMax, double YMin, double YMax, bool EqualScale, bool ShowGrid, bool ShowAxisLabels)
{
    public static LabStoredGraph From(string entryId, LabGraphView view) => new(entryId, view.X.Minimum, view.X.Maximum, view.Y.Minimum, view.Y.Maximum, view.EqualScale, view.ShowGrid, view.ShowAxisLabels);

    public LabGraphView ToView() => new(new(XMin, XMax), new(YMin, YMax), EqualScale, ShowGrid, ShowAxisLabels);
}

/// <summary>The saved state of a workspace: entries, equation blocks, graph views and snapshots.</summary>
public sealed record LabWorkspaceDocument(
    int SchemaVersion,
    string Id,
    string Name,
    string[] Tags,
    DateTimeOffset UpdatedAt,
    bool Archived,
    LabStoredEntry[] Entries,
    LabStoredBlock[] Blocks,
    LabStoredGraph[] Graphs,
    LabSnapshotCollection.Stored.Entry[] Snapshots)
{
    public const int CurrentSchema = 1;

    public static LabWorkspaceDocument Create(string name, DateTimeOffset now) =>
        new(CurrentSchema, Guid.NewGuid().ToString("N"), name.Trim(), [], now, false, [], [], [], []);
}

public sealed record LabWorkspaceSummary(string Id, string Name, string[] Tags, DateTimeOffset UpdatedAt, bool Archived, int EntryCount, LabMessage? Problem);

public sealed record LabSaveOutcome(bool Succeeded, LabMessage? Refusal, LabMessage? VersionNotice);

public sealed record LabOpenOutcome(LabWorkspaceDocument? Document, LabMessage? Refusal, bool Upgraded)
{
    public bool IsOpen => Document is not null;
}

public sealed record LabWorkspaceVersion(string VersionId, DateTimeOffset SavedAt, string? Note, bool Kept);

/// <summary>A workspace opened again: every entry has been run through the engine, and any difference from what was recorded is flagged.</summary>
public sealed record LabReopenedEntry(LabStoredEntry Stored, LabResult Fresh, bool ResultChanged, bool StatusChanged);

public static class LabWorkspaceReopen
{
    /// <summary>Re-runs each stored entry. Recorded results are never shown as current; the engine's fresh result replaces them.</summary>
    public static IReadOnlyList<LabReopenedEntry> Run(LabWorkspaceDocument document, LabEvaluator evaluator)
    {
        ArgumentNullException.ThrowIfNull(document);
        ArgumentNullException.ThrowIfNull(evaluator);
        var list = new List<LabReopenedEntry>(document.Entries.Length);
        foreach (var stored in document.Entries)
        {
            var fresh = evaluator.Evaluate(stored.Source);
            var text = LabStoredEntry.ResultSummary(fresh);
            list.Add(new(stored, fresh, !string.Equals(text, stored.ResultText, StringComparison.Ordinal), fresh.Verification.State != stored.Status));
        }

        return list;
    }
}

/// <summary>
/// Saves workspaces as local files, keeps earlier versions, archives and restores them, and reads files written by other versions.
/// Nothing here computes a result; saved results are records, and opening a workspace re-runs the engine.
/// </summary>
public sealed class LabWorkspaceStore
{
    public const int DefaultMaximumVersions = 20;
    public const int MaximumNameLength = 80;
    private static readonly JsonSerializerOptions Json = new() { WriteIndented = false };
    private readonly string _root;
    private readonly Func<DateTimeOffset> _clock;
    private readonly int _maximumVersions;
    private readonly IReadOnlyDictionary<int, Func<JsonObject, JsonObject>> _migrations;
    private readonly AtomicFileStore _files = new();

    /// <param name="migrations">Maps a schema number to the step that upgrades a file of that schema to the next one.</param>
    public LabWorkspaceStore(string root, Func<DateTimeOffset>? clock = null, int maximumVersions = DefaultMaximumVersions, IReadOnlyDictionary<int, Func<JsonObject, JsonObject>>? migrations = null)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(root);
        ArgumentOutOfRangeException.ThrowIfLessThan(maximumVersions, 1);
        _root = root;
        _clock = clock ?? (() => DateTimeOffset.UtcNow);
        _maximumVersions = maximumVersions;
        _migrations = migrations ?? new Dictionary<int, Func<JsonObject, JsonObject>>();
    }

    public int MaximumVersions => _maximumVersions;

    private string FileFor(string id) => Path.Combine(_root, SafeId(id) + ".json");

    private string VersionFolder(string id) => Path.Combine(_root, SafeId(id) + ".versions");

    private static string SafeId(string id)
    {
        if (string.IsNullOrWhiteSpace(id) || id.Any(c => !char.IsAsciiLetterOrDigit(c) && c != '-' && c != '_')) throw new ArgumentException("A workspace id is letters, digits, '-' and '_' only.", nameof(id));
        return id;
    }

    public static LabMessage? ValidateName(string? name)
    {
        if (string.IsNullOrWhiteSpace(name)) return LabMessages.WorkspaceNameRequired;
        return name.Trim().Length > MaximumNameLength ? LabMessages.WorkspaceNameTooLong : null;
    }

    /// <summary>Saves the document as the current version and records a labeled copy as a version.</summary>
    public LabSaveOutcome Save(LabWorkspaceDocument document, string? note = null)
    {
        ArgumentNullException.ThrowIfNull(document);
        if (ValidateName(document.Name) is { } nameProblem) return new(false, nameProblem, null);
        var stamped = document with { SchemaVersion = LabWorkspaceDocument.CurrentSchema, Name = document.Name.Trim(), Tags = LabTags.Normalize(document.Tags), UpdatedAt = _clock() };
        try
        {
            _files.Save(FileFor(stamped.Id), JsonSerializer.Serialize(stamped, Json));
            var notice = WriteVersion(stamped, note);
            return new(true, null, notice);
        }
        catch (Exception exception) when (exception is IOException or UnauthorizedAccessException)
        {
            return new(false, LabMessages.WorkspaceSaveFailed, null);
        }
    }

    private LabMessage? WriteVersion(LabWorkspaceDocument document, string? note)
    {
        var folder = VersionFolder(document.Id);
        Directory.CreateDirectory(folder);
        var versions = ReadVersions(document.Id);
        var excess = versions.Count + 1 - _maximumVersions;
        if (excess > 0)
        {
            var removable = versions.Where(version => !version.Kept).OrderBy(version => version.SavedAt).Take(excess).ToArray();
            if (removable.Length < excess) return LabMessages.WorkspaceVersionLimit;
            foreach (var version in removable) File.Delete(Path.Combine(folder, version.VersionId + ".json"));
        }

        var id = _clock().UtcTicks.ToString("D19") + "-" + Guid.NewGuid().ToString("N")[..6];
        var stored = new StoredVersion(id, _clock(), string.IsNullOrWhiteSpace(note) ? null : note.Trim(), false, document);
        _files.Save(Path.Combine(folder, id + ".json"), JsonSerializer.Serialize(stored, Json));
        return null;
    }

    private sealed record StoredVersion(string VersionId, DateTimeOffset SavedAt, string? Note, bool Kept, LabWorkspaceDocument Document);

    private List<LabWorkspaceVersion> ReadVersions(string id)
    {
        var folder = VersionFolder(id);
        var list = new List<LabWorkspaceVersion>();
        if (!Directory.Exists(folder)) return list;
        foreach (var file in Directory.EnumerateFiles(folder, "*.json"))
        {
            try
            {
                var stored = JsonSerializer.Deserialize<StoredVersion>(File.ReadAllText(file));
                if (stored is not null) list.Add(new(stored.VersionId, stored.SavedAt, stored.Note, stored.Kept));
            }
            catch (Exception exception) when (exception is IOException or JsonException or UnauthorizedAccessException) { }
        }

        return list.OrderByDescending(version => version.SavedAt).ThenByDescending(version => version.VersionId, StringComparer.Ordinal).ToList();
    }

    public IReadOnlyList<LabWorkspaceVersion> Versions(string id) => ReadVersions(id);

    public LabMessage? SetVersionKept(string id, string versionId, bool kept)
    {
        var path = Path.Combine(VersionFolder(id), SafeId(versionId) + ".json");
        try
        {
            var stored = JsonSerializer.Deserialize<StoredVersion>(File.ReadAllText(path));
            if (stored is null) return LabMessages.WorkspaceVersionMissing;
            _files.Save(path, JsonSerializer.Serialize(stored with { Kept = kept }, Json));
            return null;
        }
        catch (Exception exception) when (exception is IOException or JsonException or UnauthorizedAccessException) { return LabMessages.WorkspaceVersionMissing; }
    }

    public LabOpenOutcome OpenVersion(string id, string versionId)
    {
        try
        {
            var text = File.ReadAllText(Path.Combine(VersionFolder(id), SafeId(versionId) + ".json"));
            var node = JsonNode.Parse(text) as JsonObject;
            if (node?["Document"] is not JsonObject document) return new(null, LabMessages.WorkspaceUnreadable, false);
            return Read(document.ToJsonString());
        }
        catch (Exception exception) when (exception is IOException or JsonException or UnauthorizedAccessException) { return new(null, LabMessages.WorkspaceVersionMissing, false); }
    }

    /// <summary>Makes an earlier version current. The state being replaced is kept as a new version first, so a restore can be undone.</summary>
    public LabOpenOutcome RestoreVersion(string id, string versionId)
    {
        var current = Open(id);
        var opened = OpenVersion(id, versionId);
        if (!opened.IsOpen) return opened;
        if (current.IsOpen) { var kept = Save(current.Document!, null); if (!kept.Succeeded) return new(null, kept.Refusal, false); }
        var saved = Save(opened.Document! with { Archived = false }, null);
        return saved.Succeeded ? opened with { Document = opened.Document! with { UpdatedAt = _clock() } } : new(null, saved.Refusal, false);
    }

    public LabOpenOutcome Open(string id)
    {
        string text;
        try { text = File.ReadAllText(FileFor(id)); }
        catch (FileNotFoundException) { return new(null, LabMessages.WorkspaceMissing, false); }
        catch (DirectoryNotFoundException) { return new(null, LabMessages.WorkspaceMissing, false); }
        catch (Exception exception) when (exception is IOException or UnauthorizedAccessException) { return new(null, LabMessages.WorkspaceUnreadable, false); }
        return Read(text);
    }

    /// <summary>Reads workspace JSON from any version of the lab: upgrades older files and refuses newer or damaged ones.</summary>
    public LabOpenOutcome Read(string json)
    {
        try
        {
            if (JsonNode.Parse(json) is not JsonObject node) return new(null, LabMessages.WorkspaceUnreadable, false);
            var version = node["SchemaVersion"] is JsonValue value && value.TryGetValue<int>(out var number) ? number : 0;
            if (version > LabWorkspaceDocument.CurrentSchema) return new(null, LabMessages.WorkspaceTooNew, false);
            var upgraded = false;
            while (version < LabWorkspaceDocument.CurrentSchema)
            {
                if (!_migrations.TryGetValue(version, out var step)) return new(null, LabMessages.WorkspaceTooOld, false);
                node = step(node);
                node["SchemaVersion"] = ++version;
                upgraded = true;
            }

            var document = node.Deserialize<LabWorkspaceDocument>(Json);
            if (document is null || string.IsNullOrWhiteSpace(document.Id) || document.Entries is null) return new(null, LabMessages.WorkspaceUnreadable, false);
            document = document with { Tags = document.Tags ?? [], Blocks = document.Blocks ?? [], Graphs = document.Graphs ?? [], Snapshots = document.Snapshots ?? [] };
            SafeId(document.Id);
            return new(document, null, upgraded);
        }
        catch (Exception exception) when (exception is JsonException or ArgumentException or InvalidOperationException or FormatException)
        {
            return new(null, LabMessages.WorkspaceUnreadable, false);
        }
    }

    /// <summary>Lists saved workspaces, newest first. Archived ones are hidden unless asked for; damaged files are listed with their problem.</summary>
    public IReadOnlyList<LabWorkspaceSummary> List(bool includeArchived = false)
    {
        var list = new List<LabWorkspaceSummary>();
        if (!Directory.Exists(_root)) return list;
        foreach (var file in Directory.EnumerateFiles(_root, "*.json"))
        {
            var id = Path.GetFileNameWithoutExtension(file);
            var opened = Open(id);
            if (!opened.IsOpen) { list.Add(new(id, id, [], File.GetLastWriteTimeUtc(file), false, 0, opened.Refusal)); continue; }
            var document = opened.Document!;
            if (document.Archived && !includeArchived) continue;
            list.Add(new(document.Id, document.Name, document.Tags, document.UpdatedAt, document.Archived, document.Entries.Length, null));
        }

        return list.OrderByDescending(summary => summary.UpdatedAt).ToArray();
    }

    public IReadOnlyList<LabWorkspaceDocument> LoadAll(bool includeArchived = false) =>
        List(includeArchived).Where(summary => summary.Problem is null).Select(summary => Open(summary.Id).Document).Where(document => document is not null).Select(document => document!).ToArray();

    private LabMessage? Update(string id, Func<LabWorkspaceDocument, LabWorkspaceDocument> change)
    {
        var opened = Open(id);
        if (!opened.IsOpen) return opened.Refusal;
        var updated = change(opened.Document!);
        try { _files.Save(FileFor(id), JsonSerializer.Serialize(updated with { SchemaVersion = LabWorkspaceDocument.CurrentSchema }, Json)); return null; }
        catch (Exception exception) when (exception is IOException or UnauthorizedAccessException) { return LabMessages.WorkspaceSaveFailed; }
    }

    /// <summary>Moves a workspace out of the default list. Nothing is removed.</summary>
    public LabMessage? Archive(string id) => Update(id, document => document with { Archived = true });

    public LabMessage? Restore(string id) => Update(id, document => document with { Archived = false });

    public LabMessage? SetTags(string id, IEnumerable<string> tags) => Update(id, document => document with { Tags = LabTags.Normalize(tags) });

    public LabMessage? Rename(string id, string name) => ValidateName(name) ?? Update(id, document => document with { Name = name.Trim() });

    /// <summary>Removes a workspace and its versions for good. It does nothing unless the caller says the person confirmed.</summary>
    public LabMessage? DeletePermanently(string id, bool confirmed)
    {
        if (!confirmed) return LabMessages.WorkspaceDeleteNeedsConfirmation;
        try
        {
            var path = FileFor(id);
            if (!File.Exists(path)) return LabMessages.WorkspaceMissing;
            File.Delete(path);
            if (Directory.Exists(VersionFolder(id))) Directory.Delete(VersionFolder(id), true);
            return null;
        }
        catch (Exception exception) when (exception is IOException or UnauthorizedAccessException) { return LabMessages.WorkspaceSaveFailed; }
    }
}

public sealed record LabExportSummary(int EntryCount, int PrivateExcluded, int BlockCount, int GraphCount, int SnapshotCount);

/// <summary>
/// Packages a workspace as one file another person can open. Entries marked private are left out, the contents are summarized
/// before anything is written, and the file goes only where the person chose.
/// </summary>
public static class LabWorkspaceExport
{
    public static LabExportSummary Summarize(LabWorkspaceDocument document)
    {
        var shared = Shareable(document);
        return new(shared.Entries.Length, document.Entries.Length - shared.Entries.Length, shared.Blocks.Length, shared.Graphs.Length, shared.Snapshots.Length);
    }

    public static LabWorkspaceDocument Shareable(LabWorkspaceDocument document)
    {
        ArgumentNullException.ThrowIfNull(document);
        var hidden = document.Entries.Where(entry => entry.IsPrivate).ToArray();
        var hiddenIds = hidden.Select(entry => entry.Id).ToHashSet(StringComparer.Ordinal);
        var hiddenSources = hidden.Select(entry => entry.Source).ToHashSet(StringComparer.Ordinal);
        return document with
        {
            Entries = document.Entries.Where(entry => !entry.IsPrivate).ToArray(),
            Blocks = document.Blocks.Where(block => !hiddenIds.Contains(block.EntryId) && !hiddenSources.Contains(block.Expression)).ToArray(),
            Graphs = document.Graphs.Where(graph => !hiddenIds.Contains(graph.EntryId)).ToArray(),
            Snapshots = document.Snapshots.Where(snapshot => !hiddenSources.Contains(snapshot.Expression)).ToArray()
        };
    }

    public static string Build(LabWorkspaceDocument document) => JsonSerializer.Serialize(Shareable(document) with { SchemaVersion = LabWorkspaceDocument.CurrentSchema });

    /// <summary>Writes only to the chosen file. An empty path or a folder is refused and nothing is created.</summary>
    public static LabMessage? WriteTo(string? path, LabWorkspaceDocument document)
    {
        if (string.IsNullOrWhiteSpace(path)) return LabMessages.ExportNoLocation;
        if (Directory.Exists(path)) return LabMessages.ExportLocationIsFolder;
        try { new AtomicFileStore().Save(path, Build(document)); return null; }
        catch (Exception exception) when (exception is IOException or UnauthorizedAccessException or ArgumentException or NotSupportedException) { return LabMessages.ExportWriteFailed; }
    }

    /// <summary>Opens a shared file as a new workspace so it never overwrites one of the same name. The caller re-runs the engine on it.</summary>
    public static LabOpenOutcome Open(string text, LabWorkspaceStore reader, Func<DateTimeOffset>? clock = null)
    {
        var read = reader.Read(text);
        if (!read.IsOpen) return read;
        var now = (clock ?? (() => DateTimeOffset.UtcNow))();
        return read with { Document = read.Document! with { Id = Guid.NewGuid().ToString("N"), Archived = false, UpdatedAt = now } };
    }
}
