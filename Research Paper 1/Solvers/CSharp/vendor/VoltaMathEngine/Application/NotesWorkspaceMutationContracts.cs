namespace VoltaMathEngine.Application;

public sealed partial class NotesWorkspaceContract
{
    private void UpdateInternalLinkStates(string blockId, NoteInternalLinkReferenceState from, NoteInternalLinkReferenceState to)
    {
        List<string>? linkIds = null;
        foreach (var pair in _internalLinks)
            if (pair.Value.TargetDocumentId is null && pair.Value.TargetBlockId.Equals(blockId, StringComparison.Ordinal) && pair.Value.State == from)
                (linkIds ??= new List<string>()).Add(pair.Key);
        if (linkIds is null) return;
        foreach (var linkId in linkIds)
            _internalLinks[linkId] = _internalLinks[linkId] with { State = to };
    }
    public void MarkBlockRemoved(string blockId)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(blockId);
        UpdateInternalLinkStates(blockId, NoteInternalLinkReferenceState.Linked, NoteInternalLinkReferenceState.BrokenReference);
        _internalLinksSnapshot = null;
    }
    public void MarkBlockRestored(string blockId)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(blockId);
        if (!Document.Contains(blockId)) throw new KeyNotFoundException("The restored note block is not present.");
        UpdateInternalLinkStates(blockId, NoteInternalLinkReferenceState.BrokenReference, NoteInternalLinkReferenceState.Linked);
        _internalLinksSnapshot = null;
    }
    public void RejectStaleCalculation(string blockId, IReadOnlyDictionary<string, string> currentRevisions)
    {
        if (!_calculations.TryGetValue(blockId, out var calculation)) throw new KeyNotFoundException("Calculation state is not registered.");
        ArgumentNullException.ThrowIfNull(currentRevisions);
        if (calculation.Mode == NoteCalculationMode.LiveLinked)
            foreach (var item in calculation.DependencyRevisions!)
                if (!currentRevisions.TryGetValue(item.Key, out var current) || !current.Equals(item.Value, StringComparison.Ordinal)) throw new InvalidOperationException("A calculation result is stale for its dependency revision.");
    }
}
