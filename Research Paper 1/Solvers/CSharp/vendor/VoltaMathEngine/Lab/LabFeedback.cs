using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Lab;

public enum LabFeedbackCategory { Syntax, Incomplete, Unsupported, Domain, Evaluation }

/// <summary>A proposed correction. It is only a proposal: nothing is applied until the user accepts it.</summary>
public sealed record LabSuggestion(string Id, LabMessage Description, string ReplacementText);

/// <summary>
/// Feedback for input the parser or engine could not handle. Every item carries the engine's own diagnostic,
/// so a message can always be traced to a real failure.
/// </summary>
public sealed record LabFeedback(
    LabFeedbackCategory Category,
    LabMessage Message,
    string EngineDiagnostic,
    int? Position,
    int Length,
    IReadOnlyList<LabSuggestion> Suggestions)
{
    public bool IsSyntaxProblem => Category is LabFeedbackCategory.Syntax or LabFeedbackCategory.Incomplete;
}

public static class LabFeedbackBuilder
{
    public static LabFeedback? FromParse(LabParseOutcome outcome)
    {
        ArgumentNullException.ThrowIfNull(outcome);
        if (outcome.Kind != LabParseKind.SyntaxError) return null;
        var diagnostic = outcome.Diagnostic ?? "parse-failed";
        var suggestions = Suggest(outcome.Source);
        var incomplete = suggestions.Count > 0 || EndsWithContinuation(outcome.Source);
        return new(
            incomplete ? LabFeedbackCategory.Incomplete : LabFeedbackCategory.Syntax,
            incomplete ? LabMessages.IncompleteExpression : LabMessages.SyntaxProblem,
            diagnostic,
            outcome.Position,
            outcome.Length,
            suggestions);
    }

    /// <summary>A construct the parser read but the engine cannot evaluate is reported as unsupported, not as wrong.</summary>
    public static LabFeedback FromEvaluation(NumericFailureKind kind, string? diagnostic)
    {
        var detail = string.IsNullOrWhiteSpace(diagnostic) ? kind.ToString() : diagnostic;
        return kind switch
        {
            NumericFailureKind.Unsupported => new(LabFeedbackCategory.Unsupported, LabMessages.UnsupportedConstruct, detail, null, 0, []),
            NumericFailureKind.Domain or NumericFailureKind.Undefined or NumericFailureKind.DivisionByZero => new(LabFeedbackCategory.Domain, LabMessages.DomainProblem, detail, null, 0, []),
            NumericFailureKind.Parse or NumericFailureKind.InvalidInput => new(LabFeedbackCategory.Syntax, LabMessages.SyntaxProblem, detail, null, 0, []),
            _ => new(LabFeedbackCategory.Evaluation, LabMessages.EvaluationFailed, detail, null, 0, [])
        };
    }

    public static LabFeedback FromSymbolicFailure(string? diagnostic, bool unsupported)
    {
        var detail = string.IsNullOrWhiteSpace(diagnostic) ? "symbolic-failed" : diagnostic;
        return unsupported
            ? new(LabFeedbackCategory.Unsupported, LabMessages.UnsupportedConstruct, detail, null, 0, [])
            : new(LabFeedbackCategory.Evaluation, LabMessages.EvaluationFailed, detail, null, 0, []);
    }

    private static List<LabSuggestion> Suggest(string source)
    {
        var suggestions = new List<LabSuggestion>();
        var trimmed = source.TrimEnd();
        var open = trimmed.Count(c => c == '(');
        var close = trimmed.Count(c => c == ')');
        if (open > close) suggestions.Add(new("close-parenthesis", LabMessages.SuggestCloseParenthesis, trimmed + new string(')', open - close)));
        if (trimmed.Length > 1 && EndsWithContinuation(trimmed) && trimmed[^1] != '(')
            suggestions.Add(new("drop-trailing-operator", LabMessages.SuggestDropTrailingOperator, trimmed[..^1].TrimEnd()));
        return suggestions;
    }

    private static bool EndsWithContinuation(string source)
    {
        var trimmed = source.TrimEnd();
        return trimmed.Length > 0 && "+-*/^,(".Contains(trimmed[^1], StringComparison.Ordinal);
    }
}
