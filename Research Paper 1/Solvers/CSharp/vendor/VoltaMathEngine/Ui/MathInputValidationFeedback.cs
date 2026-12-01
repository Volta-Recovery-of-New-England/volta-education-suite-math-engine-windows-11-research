using System.Text.RegularExpressions;

namespace VoltaMathEngine.Ui;

public enum MathInputFeedbackSeverity { None, Informational, Warning, Error }

public sealed record MathInputFeedback(
    MathInputValidationState State,
    MathInputFeedbackSeverity Severity,
    string Message,
    MathCursorRange? SourceRange,
    bool IsAccessibleAnnouncement);

public static partial class MathInputValidationFeedback
{
    public static MathInputFeedback Create(MathInputSnapshot snapshot)
    {
        ArgumentNullException.ThrowIfNull(snapshot);
        return snapshot.ValidationState switch
        {
            MathInputValidationState.Empty => new(snapshot.ValidationState, MathInputFeedbackSeverity.Informational, "Enter a mathematical expression.", null, true),
            MathInputValidationState.Valid => new(snapshot.ValidationState, MathInputFeedbackSeverity.None, "Expression is valid.", null, false),
            MathInputValidationState.Incomplete => new(snapshot.ValidationState, MathInputFeedbackSeverity.Warning, "Expression is incomplete; continue editing.", TrailingRange(snapshot.Text), true),
            _ => new(snapshot.ValidationState, MathInputFeedbackSeverity.Error, InvalidMessage(snapshot), DiagnosticRange(snapshot), true)
        };
    }

    // The parser already says what it expected (for example the argument order of integral); showing it beats a bare "invalid syntax".
    private static string InvalidMessage(MathInputSnapshot snapshot)
    {
        var detail = PositionSuffixPattern().Replace(snapshot.ParseResult.Diagnostic ?? string.Empty, string.Empty).Trim();
        return detail.Length == 0 ? "Expression contains invalid syntax." : "Expression contains invalid syntax. " + detail;
    }

    private static MathCursorRange TrailingRange(string text)
    {
        var start = Math.Max(0, text.TrimEnd().Length - 1);
        return new(new(start), new(Math.Max(start, text.Length)));
    }

    private static MathCursorRange? DiagnosticRange(MathInputSnapshot snapshot)
    {
        var match = PositionPattern().Match(snapshot.ParseResult.Diagnostic ?? string.Empty);
        if (!match.Success || !int.TryParse(match.Groups[1].Value, out var position)) return null;
        var normalized = new MathCursorPosition(position).Normalize(snapshot.Text.Length);
        var end = new MathCursorPosition(Math.Min(snapshot.Text.Length, normalized.Offset + 1));
        return new(normalized, end);
    }

    [GeneratedRegex("\\s*(?:At|at) position \\d+\\.\\s*$", RegexOptions.CultureInvariant)]
    private static partial Regex PositionSuffixPattern();

    [GeneratedRegex("(?:At|at) position (\\d+)\\.", RegexOptions.CultureInvariant)]
    private static partial Regex PositionPattern();
}
