using System.Collections.ObjectModel;

namespace VoltaMathEngine.Application;

internal static class NoteBlockHydration
{
    public static NoteBlock CloneForOwnership(NoteBlock block)
    {
        ArgumentNullException.ThrowIfNull(block);
        var richContent = block.RichContent is null
            ? null
            : new NoteRichText(NoteRichTextEditing.OwnSpans(block.RichContent.Spans.Select(span => span is null
                ? null!
                : span with { Metadata = span.Metadata is null ? null : new ReadOnlyDictionary<string, string>(new Dictionary<string, string>(span.Metadata, StringComparer.Ordinal)) })));
        return block with
        {
            References = CloneReferences(block.References),
            RichContent = richContent,
            Diagnostics = block.Diagnostics is null ? null : CloneDiagnostics(block.Diagnostics)
        };
    }

    public static NoteBlock Prepare(NoteBlock block)
    {
        ArgumentNullException.ThrowIfNull(block);
        if (block.Kind == NoteBlockKind.Paragraph)
        {
            var rich = NoteRichTextEditing.NormalizeMathMetadata(block.RichContent ?? NoteRichTextEditing.Parse(block.Content).Validate());
            return block with
            {
                References = CloneReferences(block.References),
                RichContent = rich,
                Diagnostics = MergeDiagnostics(block.Diagnostics, NoteRichTextEditing.Diagnostics(block.Content))
            };
        }
        if (block.Kind is NoteBlockKind.InlineMath or NoteBlockKind.DisplayMath)
        {
            var presentation = block.MathPresentation ?? new NoteMathPresentationState(NoteMathSource.Canonicalize(block.Content), SourceExpression: block.Content);
            return block with
            {
                References = CloneReferences(block.References),
                MathPresentation = presentation,
                Diagnostics = MergeDiagnostics(block.Diagnostics, NoteMathSource.Diagnostics(block.Content))
            };
        }
        return block;
    }

    private static IReadOnlyList<NoteDiagnostic>? MergeDiagnostics(IReadOnlyList<NoteDiagnostic>? existing, IReadOnlyList<NoteDiagnostic>? computed)
    {
        if (existing is { Count: > 0 } && !existing.Any(IsParserDiagnostic)) return CloneDiagnostics(existing);
        var retained = existing is null ? [] : CloneDiagnostics(existing.Where(diagnostic => !IsParserDiagnostic(diagnostic)));
        var merged = retained.Concat(computed ?? []).ToArray();
        return merged.Length == 0 ? null : merged;
    }

    private static bool IsParserDiagnostic(NoteDiagnostic? diagnostic) => diagnostic?.Code is "math.parse" or "math.parse.incomplete";

    private static IReadOnlyList<NoteDiagnostic> CloneDiagnostics(IEnumerable<NoteDiagnostic> diagnostics) => new ReadOnlyCollection<NoteDiagnostic>(diagnostics.Select(diagnostic => diagnostic is null ? null! : diagnostic with { }).ToArray());

    private static IReadOnlyList<NoteReference>? CloneReferences(IReadOnlyList<NoteReference>? references) => references is null ? null : new ReadOnlyCollection<NoteReference>(references.ToArray());
}
