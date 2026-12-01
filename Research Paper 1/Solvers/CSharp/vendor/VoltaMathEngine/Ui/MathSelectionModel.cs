using VoltaMathEngine.Expressions;
using VoltaMathEngine.Parsing;

namespace VoltaMathEngine.Ui;

public readonly record struct MathSelection(MathCursorPosition Anchor, MathCursorPosition Focus)
{
    public MathCursorRange NormalizedRange => Anchor.Offset <= Focus.Offset
        ? new(Anchor, Focus)
        : new(Focus, Anchor);
    public bool IsReversed => Anchor.Offset > Focus.Offset;
    public bool IsEmpty => Anchor.Offset == Focus.Offset;

    public MathSelection Normalize(int textLength) => new(Anchor.Normalize(textLength), Focus.Normalize(textLength));

    public string ExtractText(string text)
    {
        ArgumentNullException.ThrowIfNull(text);
        var selection = Normalize(text.Length).NormalizedRange;
        return text[selection.Start.Offset..selection.End.Offset];
    }
}

public static class MathSelectionModel
{
    public static bool TryParseSelectedExpression(MathSelection selection, string text, out ExpressionNode? expression)
    {
        var selectedText = selection.ExtractText(text);
        var parsed = new MathExpressionParser().Parse(selectedText);
        expression = parsed.Expression;
        return parsed.IsSuccess;
    }
}
