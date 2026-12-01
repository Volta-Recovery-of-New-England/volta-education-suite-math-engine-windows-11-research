using System.Collections.ObjectModel;
using VoltaMathEngine.Application;
using VoltaMathEngine.Parsing;

namespace VoltaMathEngine.Ui;

public sealed record NoteMathRenderResult(bool IsSuccess, IReadOnlyList<MathRendererResult> Lines, IReadOnlyList<NoteDiagnostic>? Diagnostics);

public sealed class NoteMathRenderService
{
    public NoteMathRenderResult RenderBlock(NoteBlock block, IMathRenderer renderer, double availableWidth)
    {
        ArgumentNullException.ThrowIfNull(block);
        ArgumentNullException.ThrowIfNull(renderer);
        ValidateWidth(availableWidth);
        block.Validate();
        if (block.Kind is not (NoteBlockKind.InlineMath or NoteBlockKind.DisplayMath)) throw new InvalidOperationException("Only math blocks can be rendered through the note math renderer.");

        var scale = block.MathPresentation?.Scale ?? 1;
        var lines = block.Content.Split('\n');
        var rendered = new List<MathRendererResult>(lines.Length);
        var diagnostics = block.Diagnostics?.ToList() ?? [];
        var offset = 0;
        for (var index = 0; index < lines.Length; index++)
        {
            RenderLine(lines[index].TrimEnd('\r'), lines[index].Length, offset, index, scale, availableWidth, renderer, rendered, diagnostics);
            offset += lines[index].Length + 1;
        }
        return CreateResult(rendered, diagnostics);
    }

    public NoteMathRenderResult RenderInlineMath(NoteBlock paragraph, IMathRenderer renderer, double availableWidth)
    {
        ArgumentNullException.ThrowIfNull(paragraph);
        ArgumentNullException.ThrowIfNull(renderer);
        ValidateWidth(availableWidth);
        paragraph.Validate();
        if (paragraph.Kind != NoteBlockKind.Paragraph) throw new InvalidOperationException("Inline math rendering requires a paragraph block.");
        var rich = paragraph.RichContent ?? NoteRichTextEditing.Parse(paragraph.Content).Validate();
        var rendered = new List<MathRendererResult>();
        var diagnostics = paragraph.Diagnostics?.ToList() ?? [];
        var offset = 0;
        var ordinal = 0;
        foreach (var span in rich.Spans)
        {
            if (span.Kind == NoteInlineSpanKind.InlineMath)
            {
                RenderLine(span.Source, span.Source.Length + 4, offset, ordinal++, 1, availableWidth, renderer, rendered, diagnostics);
                offset += span.Source.Length + 4;
            }
            else offset += span.Source.Length;
        }
        return CreateResult(rendered, diagnostics);
    }

    private static void RenderLine(string source, int sourceSpanLength, int offset, int ordinal, double scale, double availableWidth, IMathRenderer renderer, ICollection<MathRendererResult> rendered, ICollection<NoteDiagnostic> diagnostics)
    {
        var parse = new MathExpressionParser().Parse(source);
        if (!parse.IsSuccess)
        {
            AddDiagnostic(diagnostics, new NoteDiagnostic("math.parse", parse.Diagnostic ?? "The mathematical expression could not be parsed.", offset, sourceSpanLength));
            return;
        }
        MathRendererResult result;
        try
        {
            var candidate = renderer.Render(new MathRenderRequest(parse.Expression!, null, null, availableWidth, scale, $"note-math-{ordinal}"));
            result = candidate is null || candidate.IsSuccess && (candidate.Layout is null || !candidate.Layout.IsValid || candidate.Accessibility is null)
                ? new MathRendererResult(false, null, null, "The mathematical expression could not be rendered.")
                : candidate;
        }
        catch (Exception)
        {
            result = new MathRendererResult(false, null, null, "The mathematical expression could not be rendered.");
        }
        rendered.Add(result);
        if (!result.IsSuccess) AddDiagnostic(diagnostics, new NoteDiagnostic("math.render", result.Diagnostic ?? "The mathematical expression could not be rendered.", offset, sourceSpanLength));
    }

    private static void AddDiagnostic(ICollection<NoteDiagnostic> diagnostics, NoteDiagnostic diagnostic)
    {
        if (!diagnostics.Contains(diagnostic)) diagnostics.Add(diagnostic);
    }

    private static NoteMathRenderResult CreateResult(List<MathRendererResult> rendered, List<NoteDiagnostic> diagnostics) => new(diagnostics.Count == 0 && rendered.All(result => result.IsSuccess), new ReadOnlyCollection<MathRendererResult>(rendered), diagnostics.Count == 0 ? null : new ReadOnlyCollection<NoteDiagnostic>(diagnostics));

    private static void ValidateWidth(double availableWidth)
    {
        if (!double.IsFinite(availableWidth) || availableWidth <= 0) throw new ArgumentOutOfRangeException(nameof(availableWidth));
    }
}
