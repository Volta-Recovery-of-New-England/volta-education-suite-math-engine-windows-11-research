namespace VoltaMathEngine.Ui;

public static class MathTokenNavigation
{
    public static MathInputSnapshot Move(MathInputController input, int direction)
    {
        ArgumentNullException.ThrowIfNull(input);
        if (direction is not (-1 or 1)) throw new ArgumentOutOfRangeException(nameof(direction));
        var snapshot = input.Snapshot();
        var target = direction > 0 ? Next(snapshot.Text, snapshot.Caret) : Previous(snapshot.Text, snapshot.Caret);
        input.SetSelection(target);
        return input.Snapshot();
    }

    private static int Next(string source, int caret)
    {
        if (caret >= source.Length) return source.Length;
        if (IsTokenCharacter(source[caret]))
        {
            while (caret < source.Length && IsTokenCharacter(source[caret])) caret++;
            return caret;
        }
        return caret + 1;
    }

    private static int Previous(string source, int caret)
    {
        if (caret <= 0) return 0;
        caret--;
        if (IsTokenCharacter(source[caret]))
            while (caret > 0 && IsTokenCharacter(source[caret - 1])) caret--;
        return caret;
    }

    private static bool IsTokenCharacter(char value) => char.IsLetterOrDigit(value) || value is '_' or '\u03C0';
}
