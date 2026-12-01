using VoltaMathEngine.Parsing;

namespace VoltaMathEngine.Ui;

public enum MathInputValidationState { Empty, Valid, Incomplete, Invalid }

public sealed record MathInputSnapshot(string Text, int Caret, int SelectionLength, long Revision, ParseResult ParseResult, bool IsFocused = false)
{
    public bool HasSelection => SelectionLength > 0;
    public MathInputValidationState ValidationState => MathInputValidation.Classify(Text, ParseResult);
    public MathCursorPosition Cursor => new(Caret);
    public MathCursorRange Selection => new(new(Caret), new(Caret + SelectionLength));
}

public sealed record MathInputEditTransaction(
    string BeforeText,
    int BeforeCaret,
    int BeforeSelectionLength,
    string AfterText,
    int AfterCaret,
    int AfterSelectionLength,
    long Revision);

public static class MathInputValidation
{
    public static MathInputValidationState Classify(string text, ParseResult parseResult)
    {
        if (string.IsNullOrWhiteSpace(text)) return MathInputValidationState.Empty;
        if (parseResult.IsSuccess) return MathInputValidationState.Valid;
        if (text.Contains("()", StringComparison.Ordinal)) return MathInputValidationState.Incomplete;
        var trimmed = text.TrimEnd();
        var openParentheses = trimmed.Count(c => c == '(');
        var closeParentheses = trimmed.Count(c => c == ')');
        var hasUnclosedParenthesis = openParentheses > closeParentheses;
        var endsWithContinuation = trimmed.Length > 0 && "+-*/^,(".Contains(trimmed[^1]);
        return hasUnclosedParenthesis || endsWithContinuation ? MathInputValidationState.Incomplete : MathInputValidationState.Invalid;
    }
}

public sealed class MathInputController
{
    private readonly int _maxLength;
    private string _text = "";
    private int _caret;
    private int _selectionLength;
    private long _revision;
    private readonly Stack<MathInputEditTransaction> _undoHistory = [];
    public Action<MathInputSnapshot>? StateChanged { get; set; }

    public MathInputController(int maxLength = 16_384)
    {
        if (maxLength < 1) throw new ArgumentOutOfRangeException(nameof(maxLength));
        _maxLength = maxLength;
    }

    public MathInputSnapshot Snapshot() => new(_text, _caret, _selectionLength, _revision, ParseCurrent(), IsFocused);
    public MathCursorPosition Cursor => new(_caret);
    public bool IsFocused { get; private set; }
    public int MaxLength => _maxLength;
    public void SetFocusState(bool isFocused) { IsFocused = isFocused; StateChanged?.Invoke(Snapshot()); }
    public void SetText(string text, int caret = -1)
    {
        if (text is null) throw new ArgumentNullException(nameof(text));
        var normalized = MathInputNormalization.Normalize(text).NormalizedText;
        if (normalized.Length > _maxLength) throw new InvalidOperationException("The mathematical input exceeds its configured limit.");
        var requestedCaret = caret < 0 ? text.Length : Math.Clamp(caret, 0, text.Length);
        _text = normalized; _caret = MathInputNormalization.Normalize(text[..requestedCaret]).NormalizedText.Length; _selectionLength = 0; _revision++; _undoHistory.Clear();
        StateChanged?.Invoke(Snapshot());
    }
    public void SetSelection(int caret, int selectionLength = 0)
    {
        if (caret < 0 || selectionLength < 0 || caret + selectionLength > _text.Length) throw new ArgumentOutOfRangeException(nameof(caret));
        _caret = caret; _selectionLength = selectionLength; StateChanged?.Invoke(Snapshot());
    }
    public MathInputEditTransaction ReplaceSelection(string replacement)
    {
        if (replacement is null) throw new ArgumentNullException(nameof(replacement));
        var normalizedReplacement = MathInputNormalization.Normalize(replacement).NormalizedText;
        var nextLength = _text.Length - _selectionLength + normalizedReplacement.Length;
        if (nextLength > _maxLength) throw new InvalidOperationException("The mathematical input exceeds its configured limit.");
        var beforeText = _text; var beforeCaret = _caret; var beforeSelectionLength = _selectionLength;
        _text = _text.Remove(_caret, _selectionLength).Insert(_caret, normalizedReplacement);
        _caret += normalizedReplacement.Length; _selectionLength = 0; _revision++;
        var transaction = new MathInputEditTransaction(beforeText, beforeCaret, beforeSelectionLength, _text, _caret, _selectionLength, _revision);
        _undoHistory.Push(transaction); StateChanged?.Invoke(Snapshot()); return transaction;
    }
    public MathInputEditTransaction Paste(string value) => ReplaceSelection(value);
    public void MoveCaret(int offset, bool extendSelection = false)
    {
        var next = Math.Clamp(_caret + offset, 0, _text.Length);
        if (extendSelection) { var end = _caret + _selectionLength; _caret = Math.Min(next, end); _selectionLength = Math.Abs(next - end); }
        else { _caret = next; _selectionLength = 0; }
        StateChanged?.Invoke(Snapshot());
    }
    public void SelectAll() { _caret = 0; _selectionLength = _text.Length; StateChanged?.Invoke(Snapshot()); }
    public bool CanUndo => _undoHistory.Count > 0;
    public bool Undo()
    {
        if (_undoHistory.Count == 0) return false;
        var transaction = _undoHistory.Pop();
        _text = transaction.BeforeText; _caret = transaction.BeforeCaret; _selectionLength = transaction.BeforeSelectionLength; _revision++;
        StateChanged?.Invoke(Snapshot()); return true;
    }
    public void Backspace()
    {
        if (_selectionLength == 0 && _caret > 0) { _caret--; _selectionLength = 1; }
        if (_selectionLength > 0) ReplaceSelection("");
    }
    public void Delete()
    {
        if (_selectionLength == 0 && _caret < _text.Length) _selectionLength = 1;
        if (_selectionLength > 0) ReplaceSelection("");
    }
    // Every snapshot carries a parse of the current text, and caret moves, focus changes and
    // repeated snapshots of unchanged text would otherwise parse it again each time.
    private string? _parsedText;
    private ParseResult? _parsedResult;
    public string Text => _text;
    public ParseResult ParseCurrent()
    {
        var text = _text;
        if (_parsedResult is not null && string.Equals(_parsedText, text, StringComparison.Ordinal)) return _parsedResult;
        var result = new MathExpressionParser().Parse(text);
        _parsedText = text; _parsedResult = result;
        return result;
    }
    public async Task<(MathInputSnapshot Snapshot, bool IsCurrent)> ParseLatestAsync(CancellationToken cancellationToken = default)
    {
        var requested = Snapshot();
        await Task.Delay(1, cancellationToken);
        cancellationToken.ThrowIfCancellationRequested();
        var parsed = new MathInputSnapshot(requested.Text, requested.Caret, requested.SelectionLength, requested.Revision, new MathExpressionParser().Parse(requested.Text));
        return (parsed, parsed.Revision == _revision);
    }
}
