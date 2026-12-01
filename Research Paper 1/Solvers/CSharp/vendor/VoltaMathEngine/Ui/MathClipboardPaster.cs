namespace VoltaMathEngine.Ui;

public sealed record MathClipboardData(string? PlainText, string? Html = null, string? Rtf = null);
public sealed record MathClipboardPasteResult(bool IsSuccess, string? Text, MathInputValidationState? ValidationState, string? Reason);

public static class MathClipboardPaster
{
    public static MathClipboardPasteResult Paste(MathInputController input, MathClipboardData? data)
    {
        ArgumentNullException.ThrowIfNull(input);
        if (data is null) return new(false, null, null, "clipboard.empty");
        if (data.PlainText is null) return new(false, null, null, "clipboard.plain-text-required");
        if (!TryNormalize(data.PlainText, input.MaxLength, out var normalized, out var reason)) return new(false, null, null, reason);
        if (normalized.Length == 0) return new(true, normalized, input.Snapshot().ValidationState, null);
        try { input.ReplaceSelection(normalized); }
        catch (InvalidOperationException) { return new(false, null, null, "clipboard.exceeds-input-limit"); }
        return new(true, normalized, input.Snapshot().ValidationState, null);
    }

    private static bool TryNormalize(string text, int maximumLength, out string normalized, out string reason)
    {
        normalized = text.Replace("\r\n", "\n", StringComparison.Ordinal).Replace('\r', '\n').Replace('\n', ' ').Replace('\t', ' ');
        if (normalized.Any(c => char.IsControl(c))) { reason = "clipboard.control-character"; return false; }
        normalized = MathInputNormalization.Normalize(normalized).NormalizedText;
        if (normalized.Length > maximumLength) { reason = "clipboard.oversized"; return false; }
        reason = ""; return true;
    }
}
