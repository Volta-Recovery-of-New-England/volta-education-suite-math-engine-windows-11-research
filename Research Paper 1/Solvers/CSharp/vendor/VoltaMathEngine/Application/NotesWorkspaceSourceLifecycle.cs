namespace VoltaMathEngine.Application;

public sealed partial class NotesWorkspaceContract
{
    public IReadOnlyList<string> ObserveSourceRevision(string sourceObjectId, string sourceRevision)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(sourceObjectId);
        ArgumentException.ThrowIfNullOrWhiteSpace(sourceRevision);
        List<string>? changed = null;
        var command = new NotesCommandSet(Document);
        foreach (var block in Document.Blocks)
        {
            NoteReference[]? references = null;
            for (var index = 0; index < block.References!.Count; index++)
            {
                var reference = block.References[index];
                if (!reference.SourceObjectId.Equals(sourceObjectId, StringComparison.Ordinal) || reference.State != NoteReferenceState.Linked || reference.SourceRevision.Equals(sourceRevision, StringComparison.Ordinal)) continue;
                references ??= block.References.ToArray();
                references[index] = reference with { SourceRevision = sourceRevision };
            }
            if (references is null) continue;
            command.Replace(block with { References = references, Revision = checked(block.Revision + 1) });
            if (_tables.TryGetValue(block.Id, out var table) && table.DatasetReference is { State: NoteReferenceState.Linked } dataset && dataset.SourceObjectId.Equals(sourceObjectId, StringComparison.Ordinal))
                _tables[block.Id] = table with { DatasetReference = dataset with { SourceRevision = sourceRevision } };
            (changed ??= new List<string>(Document.BlockCount)).Add(block.Id);
        }
        List<string>? embedIds = null;
        foreach (var pair in _embeds)
            if (pair.Value.Reference.SourceObjectId.Equals(sourceObjectId, StringComparison.Ordinal) && pair.Value.Reference.State == NoteReferenceState.Linked)
                (embedIds ??= new List<string>(_embeds.Count)).Add(pair.Key);
        if (embedIds is not null)
        foreach (var embedId in embedIds)
        {
            var embed = _embeds[embedId];
            var reference = Document.GetBlock(embedId).References!.Single(item => item.SourceObjectId.Equals(sourceObjectId, StringComparison.Ordinal));
            _embeds[embedId] = embed with { Reference = reference };
        }
        _tablesSnapshot = null;
        _embedsSnapshot = null;
        return changed is null ? Array.Empty<string>() : changed;
    }
    public IReadOnlyList<string> MarkSourceRemoved(string sourceObjectId)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(sourceObjectId);
        List<string>? broken = null;
        HashSet<string>? brokenIds = null;
        var command = new NotesCommandSet(Document);
        List<string>? embedIds = null;
        foreach (var pair in _embeds)
            if (pair.Value.Reference.SourceObjectId.Equals(sourceObjectId, StringComparison.Ordinal) && pair.Value.Reference.State != NoteReferenceState.FrozenSnapshot)
                (embedIds ??= new List<string>(_embeds.Count)).Add(pair.Key);
        if (embedIds is not null)
        foreach (var embedId in embedIds)
        {
            var embed = _embeds[embedId];
            var brokenReference = embed.Reference with { State = NoteReferenceState.BrokenReference };
            _embeds[embedId] = embed with { Reference = brokenReference };
            var block = Document.GetBlock(embedId);
            var references = block.References!.Select(reference =>
                reference.SourceObjectId.Equals(sourceObjectId, StringComparison.Ordinal) && reference.State != NoteReferenceState.FrozenSnapshot
                    ? reference with { State = NoteReferenceState.BrokenReference }
                    : reference).ToArray();
            command.Replace(block with { References = references, Revision = checked(block.Revision + 1) });
            (brokenIds ??= new HashSet<string>(Document.BlockCount + _embeds.Count, StringComparer.Ordinal)).Add(embedId);
            (broken ??= new List<string>(Document.BlockCount + _embeds.Count)).Add(embedId);
        }
        foreach (var block in Document.Blocks)
        {
            NoteReference[]? references = null;
            for (var index = 0; index < block.References!.Count; index++)
            {
                var reference = block.References[index];
                if (!reference.SourceObjectId.Equals(sourceObjectId, StringComparison.Ordinal) || reference.State is NoteReferenceState.FrozenSnapshot or NoteReferenceState.BrokenReference) continue;
                references ??= block.References.ToArray();
                references[index] = reference with { State = NoteReferenceState.BrokenReference };
            }
            if (references is null) continue;
            command.Replace(block with { References = references, Revision = checked(block.Revision + 1) });
            if ((brokenIds ??= new HashSet<string>(Document.BlockCount + _embeds.Count, StringComparer.Ordinal)).Add(block.Id))
                (broken ??= new List<string>(Document.BlockCount + _embeds.Count)).Add(block.Id);
            if (_tables.TryGetValue(block.Id, out var table) && table.DatasetReference is { } dataset && dataset.SourceObjectId.Equals(sourceObjectId, StringComparison.Ordinal) && dataset.State != NoteReferenceState.FrozenSnapshot)
                _tables[block.Id] = table with { DatasetReference = dataset with { State = NoteReferenceState.BrokenReference } };
        }
        _tablesSnapshot = null;
        _embedsSnapshot = null;
        return broken is null ? Array.Empty<string>() : broken;
    }
}
