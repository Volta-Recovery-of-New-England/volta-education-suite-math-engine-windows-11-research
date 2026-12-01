using VoltaMathEngine.Substrate;

namespace VoltaMathEngine.Application;

/// <summary>
/// Lets a note hold a reference to part of a composite result. The note stores the stable key and revision it already stores for
/// every other source; the reference is re-checked against the result's owner and reads as broken when the part is gone.
/// </summary>
public static class NoteResultReferences
{
    /// <summary>A note reference to a result part, or null when the reference has no unambiguous key form.</summary>
    public static NoteReference? Create(CompositeResultReference reference, string revision)
        => reference is { HasStableKey: true } && !string.IsNullOrWhiteSpace(revision) ? new NoteReference(reference.Key, revision) : null;

    public static bool TryRead(NoteReference reference, out CompositeResultReference result)
        => CompositeResultReference.TryParseKey(reference.SourceObjectId, out result);

    /// <summary>
    /// Re-checks a linked result reference with the owner's resolver. A stale or unreadable reference becomes a broken reference
    /// that keeps its identity; a snapshot is left alone because it no longer depends on the source.
    /// </summary>
    public static NoteReference Refresh(NoteReference reference, Func<CompositeResultReference, SubstrateDiagnostic> resolve)
    {
        ArgumentNullException.ThrowIfNull(resolve);
        if (reference.State != NoteReferenceState.Linked) return reference;
        if (!TryRead(reference, out var result)) return reference with { State = NoteReferenceState.BrokenReference };
        return resolve(result).IsRefusal ? reference with { State = NoteReferenceState.BrokenReference } : reference;
    }
}
