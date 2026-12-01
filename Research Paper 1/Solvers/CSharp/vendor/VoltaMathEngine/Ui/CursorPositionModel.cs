using VoltaMathEngine.Parsing;

namespace VoltaMathEngine.Ui;

public readonly record struct MathCursorPosition(int Offset)
{
    public MathCursorPosition Normalize(int textLength)
    {
        if (textLength < 0) throw new ArgumentOutOfRangeException(nameof(textLength));
        return new(Math.Clamp(Offset, 0, textLength));
    }

    public MathCursorPosition Move(int delta, int textLength) => new MathCursorPosition(Offset + delta).Normalize(textLength);
}

public readonly record struct MathCursorRange(MathCursorPosition Start, MathCursorPosition End)
{
    public static MathCursorRange FromSourceSpan(SourceSpan span, int textLength)
    {
        ArgumentNullException.ThrowIfNull(span);
        var start = new MathCursorPosition(span.Start).Normalize(textLength);
        var end = new MathCursorPosition(span.Start + span.Length).Normalize(textLength);
        return start.Offset <= end.Offset ? new(start, end) : new(end, start);
    }
}

public static class MathCursorPositionModel
{
    public static MathCursorPosition AdjustAfterEdit(MathCursorPosition position, MathInputEditTransaction transaction)
    {
        ArgumentNullException.ThrowIfNull(transaction);
        var start = transaction.BeforeCaret;
        var end = start + transaction.BeforeSelectionLength;
        if (position.Offset < start) return position;
        if (transaction.BeforeSelectionLength == 0 && position.Offset == start) return new(transaction.AfterCaret);
        if (position.Offset <= end) return new(transaction.AfterCaret);
        var delta = transaction.AfterText.Length - transaction.BeforeText.Length;
        return new(position.Offset + delta);
    }
}
