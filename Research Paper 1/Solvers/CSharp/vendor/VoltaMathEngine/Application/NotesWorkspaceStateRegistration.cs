namespace VoltaMathEngine.Application;

public sealed partial class NotesWorkspaceContract
{
    public void RegisterTable(NoteTableState table)
    {
        table.Validate();
        RequireBlockKind(table.BlockId, NoteBlockKind.Table, "Table block is not present in the note.");
        if (!_tables.TryAdd(table.BlockId, table)) throw new InvalidOperationException("Table state is already registered for this block.");
        _tablesSnapshot = null;
    }
    public void UpdateTable(NoteTableState table)
    {
        table.Validate();
        if (!_tables.ContainsKey(table.BlockId)) throw new KeyNotFoundException("Table state is not registered.");
        RequireBlockKind(table.BlockId, NoteBlockKind.Table, "Table block is not present in the note.");
        _tables[table.BlockId] = table;
        _tablesSnapshot = null;
    }
    public void RegisterList(NoteListState list)
    {
        list.Validate();
        RequireBlockKind(list.BlockId, NoteBlockKind.List, "List block is not present in the note.");
        list.ValidateBlockIdentities(Document.BlockIds);
        if (!_lists.TryAdd(list.BlockId, list)) throw new InvalidOperationException("List state is already registered for this block.");
        _listsSnapshot = null;
    }
    public void UpdateList(NoteListState list)
    {
        list.Validate(Document.Blocks);
        if (!_lists.ContainsKey(list.BlockId)) throw new KeyNotFoundException("List state is not registered.");
        RequireBlockKind(list.BlockId, NoteBlockKind.List, "List block is not present in the note.");
        _lists[list.BlockId] = list;
        _listsSnapshot = null;
    }
    public void RegisterScratchwork(NoteScratchworkState group)
    {
        group.Validate(Document.Blocks);
        if (!_scratchwork.TryAdd(group.GroupId, group)) throw new InvalidOperationException("Scratchwork group is already registered.");
        _scratchworkSnapshot = null;
    }
    public NoteDerivationProvenanceLink LinkScratchworkDerivation(string groupId, VoltaMathEngine.Verification.HierarchicalDerivation derivation)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(groupId);
        if (!_scratchwork.TryGetValue(groupId, out var group)) throw new KeyNotFoundException($"Scratchwork group '{groupId}' is not registered.");
        var link = group.LinkDerivation(derivation);
        var references = (group.DerivationReferences ?? []).Append(link.DerivationId).Distinct(StringComparer.Ordinal).ToArray();
        var links = (group.DerivationLinks ?? []).Append(link).GroupBy(item => item.DerivationId, StringComparer.Ordinal).Select(items => items.Last()).ToArray();
        var updated = group with { DerivationReferences = references, DerivationLinks = links };
        updated.Validate(Document.Blocks);
        _scratchwork[groupId] = updated;
        _scratchworkSnapshot = null;
        return link;
    }
    public void RegisterColumnLayout(NoteColumnLayout layout)
    {
        layout.Validate(Document.Blocks);
        foreach (var existing in _columnLayouts)
            if (existing.Columns.SequenceEqual(layout.Columns)) throw new InvalidOperationException("Column layout is already registered.");
        _columnLayouts.Add(layout);
        _columnLayoutsSnapshot = null;
    }
    public void RegisterAlignedMath(NoteAlignedMathState aligned)
    {
        aligned.Validate();
        RequireBlockKind(aligned.BlockId, NoteBlockKind.DisplayMath, "Display-math block is not present in the note.");
        ValidateAlignedContent(aligned);
        if (!_alignedMath.TryAdd(aligned.BlockId, aligned)) throw new InvalidOperationException("Aligned math state is already registered for this block.");
        _alignedMathSnapshot = null;
    }
    public void UpdateAlignedMath(NoteAlignedMathState aligned)
    {
        aligned.Validate();
        if (!_alignedMath.ContainsKey(aligned.BlockId)) throw new KeyNotFoundException("Aligned math state is not registered.");
        RequireBlockKind(aligned.BlockId, NoteBlockKind.DisplayMath, "Display-math block is not present in the note.");
        ValidateAlignedContent(aligned);
        _alignedMath[aligned.BlockId] = aligned;
        _alignedMathSnapshot = null;
    }
    public void RemoveAlignedMath(string blockId)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(blockId);
        if (!_alignedMath.Remove(blockId)) throw new KeyNotFoundException("Aligned math state is not registered.");
        _alignedMathSnapshot = null;
    }
    private void ValidateAlignedContent(NoteAlignedMathState aligned)
    {
        var expected = string.Join('\n', aligned.Rows);
        if (!string.Equals(Document.GetBlock(aligned.BlockId).Content, expected, StringComparison.Ordinal))
            throw new ArgumentException("Aligned math rows must match the display-math block content.", nameof(aligned));
    }
    public void SetSectionCollapsed(string headingBlockId, bool isCollapsed)
    {
        if (string.IsNullOrWhiteSpace(headingBlockId) || Document.GetBlock(headingBlockId).Kind != NoteBlockKind.Heading) throw new ArgumentException("Sections require an existing heading block.");
        if (isCollapsed) _collapsedSections.Add(headingBlockId); else _collapsedSections.Remove(headingBlockId);
        _collapsedSectionsSnapshot = null; _collapsedSectionIdsSnapshot = null;
    }
    public void RegisterInternalLink(NoteInternalLinkState link)
    {
        link.Validate(Document.BlockIds, Document.Id.Value.ToString("D"));
        if (!_internalLinks.TryAdd(link.LinkId, link)) throw new InvalidOperationException("Internal link identity is already registered.");
        _internalLinksSnapshot = null;
    }
    public void SetOrganization(NoteOrganizationMetadata? organization)
    {
        organization?.Validate();
        _organization = organization;
    }
}
