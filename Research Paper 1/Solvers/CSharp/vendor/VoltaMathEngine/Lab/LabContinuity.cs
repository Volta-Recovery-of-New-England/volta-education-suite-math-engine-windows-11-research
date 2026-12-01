using System.Text.Json;
using VoltaMathEngine.Application;

namespace VoltaMathEngine.Lab;

/// <summary>What the lab needs to open again where the person left off: the workspace, the input, the cursor and the layout.</summary>
public sealed record LabSessionState(string? WorkspaceId, string InputText, int CaretIndex, string LayoutJson);

public sealed record LabResumePlan(LabDestination Destination, LabWorkspaceDocument? Workspace, string InputText, int CaretIndex, LabWorkspaceShell Shell, LabMessage? Notice);

public sealed class LabSessionStore
{
    private readonly string _path;
    private readonly AtomicFileStore _files = new();

    public LabSessionStore(string path)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(path);
        _path = path;
    }

    public void Save(LabSessionState state)
    {
        ArgumentNullException.ThrowIfNull(state);
        try { _files.Save(_path, JsonSerializer.Serialize(state)); }
        catch (Exception exception) when (exception is IOException or UnauthorizedAccessException) { }
    }

    public LabSessionState? Load()
    {
        try { return File.Exists(_path) ? JsonSerializer.Deserialize<LabSessionState>(File.ReadAllText(_path)) : null; }
        catch (Exception exception) when (exception is IOException or JsonException or UnauthorizedAccessException) { return null; }
    }

    /// <summary>
    /// Works out how to reopen. A workspace that is missing or cannot be read sends the person to the homepage with a
    /// notice. Results are not restored; the caller re-runs the engine when the workspace opens.
    /// </summary>
    public LabResumePlan Resume(LabWorkspaceStore workspaces)
    {
        ArgumentNullException.ThrowIfNull(workspaces);
        var state = Load();
        if (state is null) return new(LabDestination.Lab, null, string.Empty, 0, new LabWorkspaceShell(), null);
        var shell = LabWorkspaceShell.Restore(state.LayoutJson);
        var input = state.InputText ?? string.Empty;
        var caret = Math.Clamp(state.CaretIndex, 0, input.Length);
        if (string.IsNullOrEmpty(state.WorkspaceId)) return new(shell.Destination, null, input, caret, shell, null);
        LabOpenOutcome opened;
        try { opened = workspaces.Open(state.WorkspaceId); }
        catch (ArgumentException) { opened = new(null, LabMessages.WorkspaceMissing, false); }
        if (!opened.IsOpen)
        {
            shell.Navigate(LabDestination.Homepage);
            return new(LabDestination.Homepage, null, string.Empty, 0, shell, opened.Refusal == LabMessages.WorkspaceMissing ? LabMessages.ResumeWorkspaceMissing : LabMessages.ResumeWorkspaceUnreadable);
        }

        return new(shell.Destination, opened.Document, input, caret, shell, null);
    }
}

/// <summary>Unsaved work as it stood at the last interval: inputs and the entries, with every status held back as Unverified.</summary>
public sealed record LabRecoveryCopy(DateTimeOffset SavedAt, string InputText, LabWorkspaceDocument Work);

/// <summary>
/// Keeps a recovery copy while the lab is open and removes it on a clean close. A copy that is still there at start means the
/// last session ended unexpectedly. Recovered work is rebuilt through the engine, never trusted as recorded.
/// </summary>
public sealed class LabRecoveryStore
{
    private readonly string _path;
    private readonly Func<DateTimeOffset> _clock;
    private readonly AtomicFileStore _files = new();

    public LabRecoveryStore(string path, Func<DateTimeOffset>? clock = null)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(path);
        _path = path;
        _clock = clock ?? (() => DateTimeOffset.UtcNow);
    }

    /// <summary>Writes the copy. Nothing is written when there is no work, so an empty lab leaves nothing to recover.</summary>
    public bool Write(string inputText, LabWorkspaceDocument work)
    {
        ArgumentNullException.ThrowIfNull(work);
        if (work.Entries.Length == 0 && string.IsNullOrWhiteSpace(inputText)) { Discard(); return false; }
        var unverified = work with { Entries = work.Entries.Select(entry => entry with { Status = LabVerificationState.Unverified }).ToArray() };
        try { _files.Save(_path, JsonSerializer.Serialize(new LabRecoveryCopy(_clock(), inputText ?? string.Empty, unverified))); return true; }
        catch (Exception exception) when (exception is IOException or UnauthorizedAccessException) { return false; }
    }

    public LabRecoveryCopy? Pending()
    {
        try
        {
            var copy = File.Exists(_path) ? JsonSerializer.Deserialize<LabRecoveryCopy>(File.ReadAllText(_path)) : null;
            return copy?.Work?.Entries is null ? null : copy with { Work = copy.Work with { Blocks = copy.Work.Blocks ?? [], Graphs = copy.Work.Graphs ?? [], Snapshots = copy.Work.Snapshots ?? [], Tags = copy.Work.Tags ?? [] } };
        }
        catch (Exception exception) when (exception is IOException or JsonException or UnauthorizedAccessException) { return null; }
    }

    /// <summary>Called on a clean close, and when the person declines recovery.</summary>
    public void Discard()
    {
        try { if (File.Exists(_path)) File.Delete(_path); }
        catch (Exception exception) when (exception is IOException or UnauthorizedAccessException) { }
    }

    /// <summary>Rebuilds recovered entries through the engine. Until this runs, their status is Unverified.</summary>
    public static IReadOnlyList<LabReopenedEntry> Rebuild(LabRecoveryCopy copy, LabEvaluator evaluator) => LabWorkspaceReopen.Run(copy.Work, evaluator);
}

public enum LabLearningKind { LessonCompleted, ExerciseAttempted, MasteryChanged }

/// <summary>A study event that was recorded when it happened.</summary>
public sealed record LabLearningRecord(string Id, DateTimeOffset At, string Topic, LabLearningKind Kind, string Detail);

/// <summary>The recorded study activity. It belongs to the study tools; this lab only reads it.</summary>
public interface ILabLearningRecordSource
{
    IReadOnlyList<LabLearningRecord> Records();
}

public sealed record LabTimelineOutcome(IReadOnlyList<LabLearningRecord> Records, IReadOnlyList<string> Topics, LabMessage? Refusal, string? Diagnostic)
{
    public bool IsAvailable => Refusal is null;
}

/// <summary>
/// Study activity over time, filtered by topic and date. Each point is a record that was kept; nothing is added or estimated.
/// With no record source registered the timeline refuses with a diagnostic instead of showing an invented history.
/// </summary>
public sealed class LabLearningTimeline
{
    private readonly ILabLearningRecordSource? _source;

    public LabLearningTimeline(ILabLearningRecordSource? source = null) => _source = source;

    public LabTimelineOutcome Query(string? topic = null, DateOnly? from = null, DateOnly? to = null)
    {
        if (_source is null) return new([], [], LabMessages.TimelineProviderMissing, "learning.record-provider-missing");
        var all = _source.Records().Where(record => record is not null).ToArray();
        var topics = all.Select(record => record.Topic).Distinct(StringComparer.OrdinalIgnoreCase).OrderBy(name => name, StringComparer.CurrentCultureIgnoreCase).ToArray();
        var filtered = all.AsEnumerable();
        if (!string.IsNullOrWhiteSpace(topic)) filtered = filtered.Where(record => string.Equals(record.Topic, topic.Trim(), StringComparison.OrdinalIgnoreCase));
        if (from is { } start) filtered = filtered.Where(record => DateOnly.FromDateTime(record.At.ToLocalTime().DateTime) >= start);
        if (to is { } end) filtered = filtered.Where(record => DateOnly.FromDateTime(record.At.ToLocalTime().DateTime) <= end);
        return new(filtered.OrderByDescending(record => record.At).ToArray(), topics, null, null);
    }
}
