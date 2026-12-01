namespace VoltaMathEngine.Application;

public sealed record NoteSectionState(string HeadingBlockId, bool IsCollapsed)
{
    public NoteSectionState Validate(IReadOnlyList<NoteBlock> blocks)
    {
        if (string.IsNullOrWhiteSpace(HeadingBlockId) || blocks is null) throw new ArgumentException("Sections require an existing heading block.");
        foreach (var block in blocks)
            if (block.Id.Equals(HeadingBlockId, StringComparison.Ordinal) && block.Kind == NoteBlockKind.Heading) return this;
        throw new ArgumentException("Sections require an existing heading block.");
    }
}

public sealed class NoteLinkResolver
{
    public NoteBlock Resolve(NotesDocument document, NoteLinkTarget target)
    {
        ArgumentNullException.ThrowIfNull(document); target.Validate();
        if (!document.Contains(target.TargetBlockId)) throw new KeyNotFoundException("The linked note block does not exist.");
        return document.GetBlock(target.TargetBlockId);
    }
}

public sealed class NoteCrossNoteLinkResolver
{
    public NoteBlock Resolve(IReadOnlyDictionary<string, NotesDocument> documents, NoteInternalLinkState link)
    {
        ArgumentNullException.ThrowIfNull(documents);
        ArgumentNullException.ThrowIfNull(link);
        link.Validate(new HashSet<string>(StringComparer.Ordinal));
        if (link.State == NoteInternalLinkReferenceState.BrokenReference) throw new InvalidOperationException("The cross-note link target is broken.");
        if (link.TargetDocumentId is null) throw new ArgumentException("The link does not target another note.", nameof(link));
        if (!documents.TryGetValue(link.TargetDocumentId, out var document)) throw new KeyNotFoundException("The target note document is not present.");
        if (!document.Contains(link.TargetBlockId)) throw new KeyNotFoundException("The target note block is not present.");
        return document.GetBlock(link.TargetBlockId);
    }
}

public static class NoteBlockClipboard
{
    public static NoteBlock Copy(NoteBlock source, string? newId = null)
    {
        ArgumentNullException.ThrowIfNull(source); source.Validate();
        var id = string.IsNullOrWhiteSpace(newId) ? Guid.NewGuid().ToString("N") : newId;
        var references = source.References is null ? [] : source.References.Select(reference => reference with { }).ToArray();
        var richContent = source.RichContent is null
            ? null
            : new NoteRichText(source.RichContent.Spans.Select(span => span with
            {
                Metadata = span.Metadata is null ? null : new Dictionary<string, string>(span.Metadata, StringComparer.Ordinal)
            }).ToArray()).Validate();
        var diagnostics = source.Diagnostics is { Count: > 0 }
            ? source.Diagnostics.Select(diagnostic => diagnostic with { }).ToArray()
            : source.Kind == NoteBlockKind.Paragraph
                ? NoteRichTextEditing.Diagnostics(source.Content)
                : source.Kind is NoteBlockKind.InlineMath or NoteBlockKind.DisplayMath
                    ? NoteMathSource.Diagnostics(source.Content)
                    : null;
        return NoteBlockHydration.Prepare(source with { Id = id, Revision = 1, References = references, RichContent = richContent, Diagnostics = diagnostics });
    }
}
