using VoltaMathEngine.Parsing;

namespace VoltaMathEngine.Ui;

public sealed record MathDelimiterPairResult(
    bool Applied,
    string Text,
    int Caret,
    ParseResult ParseResult,
    MathInputEditTransaction? Transaction,
    string? Diagnostic);

public static class MathDelimiterPairing
{
    public static MathDelimiterPairResult InsertPair(MathInputController input, char opening, char closing)
    {
        ArgumentNullException.ThrowIfNull(input);
        if (!IsSupported(opening, closing)) return Failure(input, "The delimiter pair is not supported.");
        var snapshot = input.Snapshot();
        var selected = snapshot.Text.Substring(snapshot.Caret, snapshot.SelectionLength);
        var replacement = opening + selected + closing;
        input.SetSelection(snapshot.Caret, snapshot.SelectionLength);
        var transaction = input.ReplaceSelection(replacement);
        var caret = snapshot.Caret + 1 + selected.Length;
        input.SetSelection(caret);
        return new(true, input.Snapshot().Text, caret, input.Snapshot().ParseResult, transaction, null);
    }

    private static MathDelimiterPairResult Failure(MathInputController input, string diagnostic) =>
        new(false, input.Snapshot().Text, input.Snapshot().Caret, input.Snapshot().ParseResult, null, diagnostic);

    private static bool IsSupported(char opening, char closing) => (opening, closing) is ('(', ')') or ('[', ']') or ('{', '}');
}
