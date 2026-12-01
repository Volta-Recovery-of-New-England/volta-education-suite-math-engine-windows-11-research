namespace VoltaMathEngine.Geometry;

public sealed class GeometryWorkspaceHistory
{
    private readonly Stack<GeometryWorkspaceSnapshot> _undo = new();
    private readonly Stack<GeometryWorkspaceSnapshot> _redo = new();
    public GeometryWorkspaceHistory(GeometryWorkspace workspace) => Current = workspace ?? throw new ArgumentNullException(nameof(workspace));
    public GeometryWorkspace Current { get; }
    public bool CanUndo => _undo.Count > 0;
    public bool CanRedo => _redo.Count > 0;
    public GeometryOperationResult Execute(Func<GeometryOperationResult> mutation)
    {
        ArgumentNullException.ThrowIfNull(mutation); var before = Current.Snapshot(); var result = mutation(); if (result.IsSuccess) { _undo.Push(before); _redo.Clear(); } else { Current.Restore(before); } return result;
    }
    public bool Undo()
    {
        if (_undo.Count == 0) return false; _redo.Push(Current.Snapshot()); Current.Restore(_undo.Pop()); return true;
    }
    public bool Redo()
    {
        if (_redo.Count == 0) return false; _undo.Push(Current.Snapshot()); Current.Restore(_redo.Pop()); return true;
    }
    public void Clear() { _undo.Clear(); _redo.Clear(); }
    /// <summary>The number of steps that can be undone.</summary>
    public int UndoDepth => _undo.Count;
    /// <summary>Merges every step recorded after <paramref name="depth"/> into a single undo step.</summary>
    public void CollapseSince(int depth)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(depth); while (_undo.Count > depth + 1) _undo.Pop();
    }
    /// <summary>Returns the workspace to its state at <paramref name="depth"/> and forgets the steps after it, without recording a redo.</summary>
    public void RevertTo(int depth)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(depth); if (_undo.Count <= depth) return; GeometryWorkspaceSnapshot target; do { target = _undo.Pop(); } while (_undo.Count > depth); Current.Restore(target);
    }
}