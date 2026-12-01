using System.Text.Json;
using VoltaMathEngine.Application;

namespace VoltaMathEngine.Lab;

/// <summary>Free-text labels. They are the person's own and never affect how anything is computed.</summary>
public static class LabTags
{
    public const int MaximumLength = 32;
    public const int MaximumPerItem = 12;

    public static string[] Normalize(IEnumerable<string>? tags)
    {
        if (tags is null) return [];
        var seen = new HashSet<string>(StringComparer.OrdinalIgnoreCase);
        var result = new List<string>();
        foreach (var raw in tags)
        {
            var tag = string.Join(' ', (raw ?? string.Empty).Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries | StringSplitOptions.TrimEntries));
            if (tag.Length == 0) continue;
            if (tag.Length > MaximumLength) tag = tag[..MaximumLength].TrimEnd();
            if (seen.Add(tag)) result.Add(tag);
            if (result.Count == MaximumPerItem) break;
        }

        return result.ToArray();
    }

    public static string[] Add(IEnumerable<string> tags, string tag) => Normalize(tags.Append(tag));

    public static string[] Remove(IEnumerable<string> tags, string tag) => Normalize(tags.Where(existing => !string.Equals(existing.Trim(), tag?.Trim(), StringComparison.OrdinalIgnoreCase)));

    /// <summary>Splits comma or semicolon separated text into tags.</summary>
    public static string[] Parse(string? text) => Normalize((text ?? string.Empty).Split([',', ';'], StringSplitOptions.RemoveEmptyEntries));
}

public enum LabExperimentKind { Evaluation, Graph, Surface }

/// <summary>One experiment as it was run: the expression, its parameters, the time, and the result and status the engine produced then.</summary>
public sealed record LabExperiment(
    string Id,
    DateTimeOffset At,
    LabExperimentKind Kind,
    string Expression,
    Dictionary<string, string> Parameters,
    string? ResultText,
    LabVerificationState Status,
    string[] Tags,
    string? WorkspaceId);

public sealed record LabExperimentDay(DateOnly Date, IReadOnlyList<LabExperiment> Experiments);

/// <summary>
/// The running record of what has been tried. Entries are written when an experiment is run and are never recalculated or edited
/// when shown; only the person's tags can change.
/// </summary>
public sealed class LabExperimentLog
{
    private readonly string _path;
    private readonly Func<DateTimeOffset> _clock;
    private readonly AtomicFileStore _files = new();
    private readonly List<LabExperiment> _items = [];

    public LabExperimentLog(string path, Func<DateTimeOffset>? clock = null)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(path);
        _path = path;
        _clock = clock ?? (() => DateTimeOffset.UtcNow);
        try
        {
            if (File.Exists(path) && JsonSerializer.Deserialize<LabExperiment[]>(File.ReadAllText(path)) is { } stored) _items.AddRange(stored.Where(item => item is not null && !string.IsNullOrWhiteSpace(item.Id)));
        }
        catch (Exception exception) when (exception is IOException or JsonException or UnauthorizedAccessException) { }
    }

    public IReadOnlyList<LabExperiment> All => _items.OrderByDescending(item => item.At).ToArray();

    /// <summary>Records a run that produced a result. Returns null when there was nothing to record.</summary>
    public LabExperiment? Record(LabResult result, LabExperimentKind kind = LabExperimentKind.Evaluation, IReadOnlyDictionary<string, string>? parameters = null, string? workspaceId = null)
    {
        ArgumentNullException.ThrowIfNull(result);
        if (!result.Input.IsParsed || !result.HasResult) return null;
        var parameterCopy = new Dictionary<string, string>(parameters ?? new Dictionary<string, string>(), StringComparer.Ordinal);
        parameterCopy.TryAdd("origin", result.Input.Origin.ToString());
        var item = new LabExperiment(Guid.NewGuid().ToString("N"), _clock(), kind, result.Input.Source, parameterCopy, LabStoredEntry.ResultSummary(result), result.Verification.State, [], workspaceId);
        _items.Add(item);
        Persist();
        return item;
    }

    /// <summary>Groups by the person's local date, newest day and newest run first.</summary>
    public IReadOnlyList<LabExperimentDay> ByDate() =>
        _items.OrderByDescending(item => item.At)
            .GroupBy(item => DateOnly.FromDateTime(item.At.ToLocalTime().DateTime))
            .Select(group => new LabExperimentDay(group.Key, group.ToArray()))
            .OrderByDescending(day => day.Date)
            .ToArray();

    public LabMessage? SetTags(string id, IEnumerable<string> tags)
    {
        var index = _items.FindIndex(item => item.Id == id);
        if (index < 0) return LabMessages.ExperimentMissing;
        _items[index] = _items[index] with { Tags = LabTags.Normalize(tags) };
        Persist();
        return null;
    }

    private void Persist()
    {
        try { _files.Save(_path, JsonSerializer.Serialize(_items)); }
        catch (Exception exception) when (exception is IOException or UnauthorizedAccessException) { }
    }
}

public enum LabBookmarkState { Current, PendingChange, SourceMissing }

/// <summary>A result worth finding again. It keeps its own copy of the recorded result and stays linked to the workspace entry it came from.</summary>
public sealed record LabBookmark(string Id, string WorkspaceId, string WorkspaceName, string EntryId, string Expression, string? ResultText, LabVerificationState Status, DateTimeOffset CreatedAt, string[] Tags);

public sealed class LabBookmarkStore
{
    private readonly string _path;
    private readonly Func<DateTimeOffset> _clock;
    private readonly AtomicFileStore _files = new();
    private readonly List<LabBookmark> _items = [];

    public LabBookmarkStore(string path, Func<DateTimeOffset>? clock = null)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(path);
        _path = path;
        _clock = clock ?? (() => DateTimeOffset.UtcNow);
        try
        {
            if (File.Exists(path) && JsonSerializer.Deserialize<LabBookmark[]>(File.ReadAllText(path)) is { } stored) _items.AddRange(stored.Where(item => item is not null && !string.IsNullOrWhiteSpace(item.Id)));
        }
        catch (Exception exception) when (exception is IOException or JsonException or UnauthorizedAccessException) { }
    }

    public IReadOnlyList<LabBookmark> All => _items.OrderByDescending(item => item.CreatedAt).ToArray();

    /// <summary>Bookmarks a saved entry. The same entry is not bookmarked twice.</summary>
    public (LabBookmark? Bookmark, LabMessage? Refusal) Add(LabWorkspaceDocument workspace, LabStoredEntry entry)
    {
        ArgumentNullException.ThrowIfNull(workspace);
        ArgumentNullException.ThrowIfNull(entry);
        if (_items.Any(item => item.WorkspaceId == workspace.Id && item.EntryId == entry.Id)) return (null, LabMessages.BookmarkExists);
        var bookmark = new LabBookmark(Guid.NewGuid().ToString("N"), workspace.Id, workspace.Name, entry.Id, entry.Source, entry.ResultText, entry.Status, _clock(), []);
        _items.Add(bookmark);
        Persist();
        return (bookmark, null);
    }

    public bool Remove(string id)
    {
        var removed = _items.RemoveAll(item => item.Id == id) > 0;
        if (removed) Persist();
        return removed;
    }

    public LabMessage? SetTags(string id, IEnumerable<string> tags)
    {
        var index = _items.FindIndex(item => item.Id == id);
        if (index < 0) return LabMessages.BookmarkMissing;
        _items[index] = _items[index] with { Tags = LabTags.Normalize(tags) };
        Persist();
        return null;
    }

    /// <summary>Compares the bookmark's copy with the saved entry. A difference is reported, never applied.</summary>
    public static LabBookmarkState StateAgainst(LabBookmark bookmark, LabWorkspaceDocument? workspace)
    {
        ArgumentNullException.ThrowIfNull(bookmark);
        var source = workspace?.Entries.FirstOrDefault(entry => entry.Id == bookmark.EntryId);
        if (source is null) return LabBookmarkState.SourceMissing;
        return source.Source == bookmark.Expression && source.ResultText == bookmark.ResultText && source.Status == bookmark.Status ? LabBookmarkState.Current : LabBookmarkState.PendingChange;
    }

    /// <summary>Takes the saved entry's recorded version after the person asks for it.</summary>
    public LabMessage? AcceptSourceChange(string id, LabWorkspaceDocument workspace)
    {
        var index = _items.FindIndex(item => item.Id == id);
        if (index < 0) return LabMessages.BookmarkMissing;
        var entry = workspace.Entries.FirstOrDefault(candidate => candidate.Id == _items[index].EntryId);
        if (entry is null) return LabMessages.BookmarkSourceMissing;
        _items[index] = _items[index] with { Expression = entry.Source, ResultText = entry.ResultText, Status = entry.Status, WorkspaceName = workspace.Name };
        Persist();
        return null;
    }

    private void Persist()
    {
        try { _files.Save(_path, JsonSerializer.Serialize(_items)); }
        catch (Exception exception) when (exception is IOException or UnauthorizedAccessException) { }
    }
}

public enum LabSearchKind { Workspace, Experiment, Bookmark }

public sealed record LabSearchHit(LabSearchKind Kind, string Id, string? WorkspaceId, string Title, string Context, string[] Tags, DateTimeOffset At);

/// <summary>Finds saved work by name, expression or tag. It reads stored records only and never runs the engine.</summary>
public static class LabWorkspaceSearch
{
    public static IReadOnlyList<LabSearchHit> Find(string? query, IEnumerable<LabWorkspaceDocument> workspaces, IEnumerable<LabExperiment> experiments, IEnumerable<LabBookmark> bookmarks)
    {
        var terms = (query ?? string.Empty).Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries | StringSplitOptions.TrimEntries);
        if (terms.Length == 0) return [];
        var hits = new List<LabSearchHit>();

        foreach (var workspace in workspaces)
        {
            var fields = new List<string> { workspace.Name };
            fields.AddRange(workspace.Tags);
            fields.AddRange(workspace.Entries.Select(entry => entry.Source));
            if (!Matches(terms, fields)) continue;
            var matching = workspace.Entries.FirstOrDefault(entry => terms.Any(term => Contains(entry.Source, term)));
            var context = matching is null
                ? string.Format(System.Globalization.CultureInfo.CurrentCulture, LabMessages.SearchEntryCount.Text, workspace.Entries.Length)
                : matching.Source + (matching.ResultText is { Length: > 0 } text ? " = " + text : string.Empty);
            hits.Add(new(LabSearchKind.Workspace, workspace.Id, workspace.Id, workspace.Name, context, workspace.Tags, workspace.UpdatedAt));
        }

        foreach (var experiment in experiments)
        {
            var fields = new List<string> { experiment.Expression };
            fields.AddRange(experiment.Tags);
            if (!Matches(terms, fields)) continue;
            hits.Add(new(LabSearchKind.Experiment, experiment.Id, experiment.WorkspaceId, experiment.Expression, experiment.ResultText is { Length: > 0 } result ? "= " + result : string.Empty, experiment.Tags, experiment.At));
        }

        foreach (var bookmark in bookmarks)
        {
            var fields = new List<string> { bookmark.Expression, bookmark.WorkspaceName };
            fields.AddRange(bookmark.Tags);
            if (!Matches(terms, fields)) continue;
            hits.Add(new(LabSearchKind.Bookmark, bookmark.Id, bookmark.WorkspaceId, bookmark.Expression, bookmark.WorkspaceName + (bookmark.ResultText is { Length: > 0 } result ? " = " + result : string.Empty), bookmark.Tags, bookmark.CreatedAt));
        }

        return hits.OrderByDescending(hit => hit.At).ToArray();
    }

    private static bool Matches(string[] terms, IEnumerable<string> fields)
    {
        var list = fields.ToArray();
        return terms.All(term => list.Any(field => Contains(field, term)));
    }

    private static bool Contains(string? field, string term) => field is not null && field.Contains(term, StringComparison.CurrentCultureIgnoreCase);
}
