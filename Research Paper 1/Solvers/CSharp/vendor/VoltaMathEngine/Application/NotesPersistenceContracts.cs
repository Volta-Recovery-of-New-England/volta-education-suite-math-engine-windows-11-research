using System.Collections.ObjectModel;

namespace VoltaMathEngine.Application;

public sealed record NoteDependencySnapshot(string SourceObjectId, string SourceRevision, bool IsStale)
{
    public NoteDependencySnapshot Validate() => string.IsNullOrWhiteSpace(SourceObjectId) || string.IsNullOrWhiteSpace(SourceRevision) ? throw new ArgumentException("Note dependencies require stable source identity and revision.") : this;
}

public sealed class NoteDependencyTracker
{
    private readonly Dictionary<string, NoteDependencySnapshot> _dependencies = new(StringComparer.Ordinal);
    private IReadOnlyList<NoteDependencySnapshot>? _dependenciesSnapshot;
    public IReadOnlyList<NoteDependencySnapshot> Dependencies => _dependenciesSnapshot ??= Snapshot(_dependencies.Values);
    private static IReadOnlyList<T> Snapshot<T>(ICollection<T> values)
    {
        var snapshot = new T[values.Count];
        values.CopyTo(snapshot, 0);
        return new ReadOnlyCollection<T>(snapshot);
    }
    public void Track(NoteReference reference)
    {
        reference.Validate();
        var next = new NoteDependencySnapshot(reference.SourceObjectId, reference.SourceRevision, false);
        if (_dependencies.TryGetValue(reference.SourceObjectId, out var current) && current == next) return;
        _dependencies[reference.SourceObjectId] = next;
        _dependenciesSnapshot = null;
    }
    public void ObserveRevision(string sourceObjectId, string sourceRevision) { if (string.IsNullOrWhiteSpace(sourceObjectId) || string.IsNullOrWhiteSpace(sourceRevision)) throw new ArgumentException("Source identity and revision are required."); if (_dependencies.TryGetValue(sourceObjectId, out var dependency)) { var isStale = !dependency.SourceRevision.Equals(sourceRevision, StringComparison.Ordinal); if (dependency.IsStale != isStale) { _dependencies[sourceObjectId] = dependency with { IsStale = isStale }; _dependenciesSnapshot = null; } } }
    public bool IsStale(string sourceObjectId) => _dependencies.TryGetValue(sourceObjectId, out var dependency) && dependency.IsStale;
}

public sealed class NotesPersistenceAdapter(IWorkspaceSerializer serializer)
{
    public void Save(WorkspaceAggregate workspace, NotesDocument note) { ArgumentNullException.ThrowIfNull(workspace); ArgumentNullException.ThrowIfNull(note); workspace.Attach(note.ToMathDocument()); _ = serializer.Serialize(workspace); }
    public void Save(WorkspaceAggregate workspace, NotesWorkspaceContract note) { ArgumentNullException.ThrowIfNull(workspace); ArgumentNullException.ThrowIfNull(note); workspace.Attach(note.ToMathDocument()); _ = serializer.Serialize(workspace); }
    public NotesDocument Load(MathDocument document) => NotesDocument.FromMathDocument(document);
    public NotesWorkspaceContract LoadWorkspaceContract(MathDocument document) => NotesWorkspaceContract.FromMathDocument(document);
}

public sealed class NotesScenarioHarness(IWorkspaceSerializer serializer)
{
    public NotesDocument SaveAndReopen(WorkspaceAggregate workspace, NotesDocument note)
    {
        ArgumentNullException.ThrowIfNull(workspace); ArgumentNullException.ThrowIfNull(note);
        var stored = note.ToMathDocument(); workspace.Attach(stored); var reopened = serializer.Deserialize(serializer.Serialize(workspace));
        return NotesDocument.FromMathDocument(reopened.Documents.Single(document => document.Id == note.Id));
    }
}
