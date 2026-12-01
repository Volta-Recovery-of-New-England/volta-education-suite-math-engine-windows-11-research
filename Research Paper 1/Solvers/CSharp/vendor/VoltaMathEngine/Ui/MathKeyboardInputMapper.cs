namespace VoltaMathEngine.Ui;

[Flags]
public enum MathKeyboardModifiers { None = 0, Shift = 1, Control = 2, Alt = 4 }
public enum MathKeyboardKey { Character, Left, Right, Home, End, Backspace, Delete, A, C, V, X, Z, Enter }
public readonly record struct MathKeyboardGesture(MathKeyboardKey Key, MathKeyboardModifiers Modifiers = MathKeyboardModifiers.None, string? Text = null);
public sealed record MathKeyboardMappingResult(bool Handled, string Command, string? ClipboardText = null);

public sealed class MathKeyboardInputMapper
{
    private readonly MathInputController _input;
    public MathKeyboardInputMapper(MathInputController input) => _input = input ?? throw new ArgumentNullException(nameof(input));

    public MathKeyboardMappingResult Handle(MathKeyboardGesture gesture)
    {
        var control = gesture.Modifiers.HasFlag(MathKeyboardModifiers.Control);
        var shift = gesture.Modifiers.HasFlag(MathKeyboardModifiers.Shift);
        var alt = gesture.Modifiers.HasFlag(MathKeyboardModifiers.Alt);
        if (alt) return new(false, "unhandled");

        if (control)
        {
            return gesture.Key switch
            {
                MathKeyboardKey.A when !shift => SelectAll(),
                MathKeyboardKey.C when !shift => Copy(),
                MathKeyboardKey.X when !shift => Cut(),
                MathKeyboardKey.V when !shift => Paste(gesture.Text),
                MathKeyboardKey.Z when !shift => Undo(),
                _ => new(false, "unhandled")
            };
        }

        return gesture.Key switch
        {
            MathKeyboardKey.Character when !string.IsNullOrEmpty(gesture.Text) => Insert(gesture.Text!),
            MathKeyboardKey.Left => Move(-1, shift),
            MathKeyboardKey.Right => Move(1, shift),
            MathKeyboardKey.Home => MoveTo(0, shift),
            MathKeyboardKey.End => MoveTo(_input.Snapshot().Text.Length, shift),
            MathKeyboardKey.Backspace => Edit(() => _input.Backspace(), "backspace"),
            MathKeyboardKey.Delete => Edit(() => _input.Delete(), "delete"),
            MathKeyboardKey.Enter => new(true, "submit"),
            _ => new(false, "unhandled")
        };
    }

    private MathKeyboardMappingResult SelectAll() { _input.SelectAll(); return new(true, "select-all"); }
    private MathKeyboardMappingResult Copy()
    {
        var snapshot = _input.Snapshot();
        var text = new MathSelection(new(snapshot.Selection.Start.Offset), new(snapshot.Selection.End.Offset)).ExtractText(snapshot.Text);
        return new(true, "copy", text);
    }
    private MathKeyboardMappingResult Cut()
    {
        var copied = Copy();
        if (string.IsNullOrEmpty(copied.ClipboardText)) return new(true, "cut", copied.ClipboardText);
        _input.ReplaceSelection("");
        return new(true, "cut", copied.ClipboardText);
    }
    private MathKeyboardMappingResult Paste(string? text)
    {
        var result = MathClipboardPaster.Paste(_input, new(text));
        return result.IsSuccess ? new(true, "paste") : new(false, result.Reason ?? "paste-rejected");
    }
    private MathKeyboardMappingResult Undo() => _input.Undo() ? new(true, "undo") : new(true, "undo-empty");
    private MathKeyboardMappingResult Insert(string text) => Edit(() => _input.ReplaceSelection(text), "insert");
    private MathKeyboardMappingResult Move(int delta, bool extendSelection)
    {
        var snapshot = _input.Snapshot();
        if (!extendSelection && snapshot.HasSelection)
        {
            var target = delta < 0 ? snapshot.Selection.Start.Offset : snapshot.Selection.End.Offset;
            _input.SetSelection(target);
        }
        else _input.MoveCaret(delta, extendSelection);
        return new(true, "move");
    }
    private MathKeyboardMappingResult MoveTo(int offset, bool extendSelection)
    {
        var snapshot = _input.Snapshot();
        if (extendSelection) _input.MoveCaret(offset - snapshot.Caret, true);
        else _input.SetSelection(offset);
        return new(true, "move-boundary");
    }
    private static MathKeyboardMappingResult Edit(Action action, string command) { action(); return new(true, command); }
}
