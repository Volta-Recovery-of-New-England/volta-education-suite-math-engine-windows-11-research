using VoltaMathEngine.Parsing;

namespace VoltaMathEngine.Ui;

public sealed record StructuredEditResult(
    bool IsSuccess,
    string Text,
    ParseResult ParseResult,
    MathInputEditTransaction? Transaction,
    string? Diagnostic)
{
    public static StructuredEditResult Failure(string text, ParseResult parseResult, string diagnostic) => new(false, text, parseResult, null, diagnostic);
}

public static class StructuredExpressionEditing
{
    public static StructuredEditResult Replace(MathInputController input, MathSelection selection, string replacement)
    {
        ArgumentNullException.ThrowIfNull(input);
        ArgumentNullException.ThrowIfNull(replacement);
        var text = input.Snapshot().Text;
        var range = selection.Normalize(text.Length).NormalizedRange;
        return Apply(input, text, range.Start.Offset, range.End.Offset - range.Start.Offset, replacement);
    }

    public static StructuredEditResult Insert(MathInputController input, MathCursorPosition position, string text) =>
        Replace(input, new(position, position), text);

    public static StructuredEditResult Wrap(MathInputController input, MathSelection selection, string prefix, string suffix)
    {
        ArgumentNullException.ThrowIfNull(prefix);
        ArgumentNullException.ThrowIfNull(suffix);
        var source = input.Snapshot().Text;
        var selected = selection.ExtractText(source);
        var range = selection.Normalize(source.Length).NormalizedRange;
        return Apply(input, source, range.Start.Offset, range.End.Offset - range.Start.Offset, prefix + selected + suffix);
    }

    public static StructuredEditResult Group(MathInputController input, MathSelection selection) => Wrap(input, selection, "(", ")");

    private static StructuredEditResult Apply(MathInputController input, string source, int start, int length, string replacement)
    {
        var candidate = source[..start] + replacement + source[(start + length)..];
        var parsed = new MathExpressionParser().Parse(candidate);
        if (!parsed.IsSuccess) return StructuredEditResult.Failure(source, parsed, "The structured edit would produce invalid mathematical input.");
        input.SetSelection(start, length);
        var transaction = input.ReplaceSelection(replacement);
        return new(true, candidate, parsed, transaction, null);
    }
}
