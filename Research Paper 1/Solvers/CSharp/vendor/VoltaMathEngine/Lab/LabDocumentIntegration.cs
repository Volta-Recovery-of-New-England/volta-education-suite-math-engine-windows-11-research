using System.Text;
using System.Text.RegularExpressions;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Ui;
using VoltaMathEngine.Verification;

namespace VoltaMathEngine.Lab;

/// <summary>
/// The text a document receives for one lab entry. Result and status are copied from the lab's own result and are
/// never recalculated here; the status always travels with the result.
/// </summary>
public sealed record LabDocumentExport(string Text, string Expression, string Result, LabVerificationState Status);

public sealed record LabDocumentExportOutcome(LabDocumentExport? Export, LabMessage? Refusal);

public static class LabDocumentNotation
{
    public const string EquationKey = "equation";
    public const string ResultKey = "result";
    public const string StatusKey = "status";

    public static string StatusText(LabVerificationState state) => state switch
    {
        LabVerificationState.Verified => LabMessages.BadgeVerified.Text,
        LabVerificationState.PartiallyVerified => LabMessages.BadgePartiallyVerified.Text,
        _ => LabMessages.BadgeUnverified.Text
    };

    public static LabDocumentExportOutcome Export(LabResult result)
    {
        ArgumentNullException.ThrowIfNull(result);
        if (!result.Input.IsParsed || result.Forms.Count == 0) return new(null, LabMessages.DocumentNoResult);
        var expression = result.Input.UnderstoodForm ?? result.Input.Source;
        var value = result.Forms[0].Text;
        var state = result.Verification.State;
        var text = $"{EquationKey}: {expression}\n{ResultKey}: {value}\n{StatusKey}: {StatusText(state)}\n";
        return new(new(text, expression, value, state), null);
    }
}

public sealed record LabImportedEquation(string Source, ExpressionNode Expression, LabVerification Verification)
{
    public string Understood => ReadableMathFormatter.Format(Expression);

    /// <summary>The lab entry for an import: parsed, with no result, and Unverified.</summary>
    public LabResult ToEntry() => new(new LabParseOutcome(LabParseKind.Parsed, Source, Expression, null, null, 0, LabInputOrigin.Pasted, false), [], Verification, null);
}

public sealed record LabRejectedEquation(string Source, LabFeedback Feedback);

public sealed record LabImportOutcome(IReadOnlyList<LabImportedEquation> Imported, IReadOnlyList<LabRejectedEquation> Rejected, LabMessage? Notice)
{
    public bool NothingFound => Imported.Count == 0 && Rejected.Count == 0;
}

/// <summary>
/// Reads equations out of document text with the same parser as typed input. An equation either parses completely or is
/// reported and left out; there is no partial import. Imports carry no result or status from the source.
/// </summary>
public sealed class LabDocumentImporter
{
    private static readonly Regex Marked = new(@"^\s*equation\s*:\s*(?<e>.+?)\s*$", RegexOptions.IgnoreCase | RegexOptions.Multiline | RegexOptions.Compiled);
    private static readonly Regex Display = new(@"\$\$(?<e>.+?)\$\$", RegexOptions.Singleline | RegexOptions.Compiled);
    private static readonly Regex Inline = new(@"(?<!\$)\$(?<e>[^$\n]+?)\$(?!\$)", RegexOptions.Compiled);
    private readonly LabExpressionParser _parser = new();

    public LabImportOutcome Import(string? document)
    {
        if (string.IsNullOrWhiteSpace(document)) return new([], [], LabMessages.ImportNothingFound);
        var found = new List<string>();
        foreach (Match match in Marked.Matches(document)) found.Add(match.Groups["e"].Value);
        var stripped = Marked.Replace(document, string.Empty);
        foreach (Match match in Display.Matches(stripped)) found.Add(match.Groups["e"].Value.Trim());
        stripped = Display.Replace(stripped, string.Empty);
        foreach (Match match in Inline.Matches(stripped)) found.Add(match.Groups["e"].Value.Trim());
        if (found.Count == 0) return new([], [], LabMessages.ImportNothingFound);
        var imported = new List<LabImportedEquation>();
        var rejected = new List<LabRejectedEquation>();
        foreach (var source in found.Where(text => text.Length > 0))
        {
            var outcome = _parser.Parse(source, LabInputOrigin.Pasted);
            if (outcome.IsParsed) imported.Add(new(source, outcome.Expression!, LabVerification.Unverified(LabUnverifiedReason.NoIndependentCheck)));
            else if (LabFeedbackBuilder.FromParse(outcome) is { } feedback) rejected.Add(new(source, feedback));
        }
        return new(imported, rejected, null);
    }
}

public enum LabEquationBlockState { Current, PendingChange }

/// <summary>
/// An equation in a document: the expression and a reference to its result. It holds no value of its own, so the
/// result is always recomputed by the engine when the block is shown.
/// </summary>
public sealed record LabEquationBlock(string Id, string Expression, string EntryId, long LabRevision)
{
    public LabOpenRequest OpenInLab() => new(Expression, EntryId);

    public LabResult Recompute(LabEvaluator evaluator) => evaluator.Evaluate(Expression, LabInputOrigin.Pasted);

    /// <summary>Compares with the lab's current version. A difference is reported as pending; the block is never updated here.</summary>
    public LabEquationBlockState StateAgainst(string labExpression, long labRevision)
    {
        if (labRevision == LabRevision) return LabEquationBlockState.Current;
        return Same(Expression, labExpression) ? LabEquationBlockState.Current : LabEquationBlockState.PendingChange;
    }

    /// <summary>Takes the lab's version after the person asks for it.</summary>
    public LabEquationBlock AcceptLabVersion(string labExpression, long labRevision) => this with { Expression = labExpression, LabRevision = labRevision };

    private static bool Same(string a, string b)
    {
        var parser = new LabExpressionParser();
        var left = parser.Parse(a, LabInputOrigin.Typed); var right = parser.Parse(b, LabInputOrigin.Typed);
        return left.IsParsed && right.IsParsed ? left.Expression!.Equals(right.Expression!) : string.Equals(a.Trim(), b.Trim(), StringComparison.Ordinal);
    }
}

public sealed record LabOpenRequest(string Source, string EntryId);

public enum LabRoundTripStatus { Equivalent, EquivalentWithConditions, Different, Undetermined, NotComparable }

public sealed record LabRoundTripReport(
    LabRoundTripStatus Status,
    LabMessage Summary,
    string Strategy,
    IReadOnlyList<string> Differences,
    ExpressionEquivalenceOutcome? Evidence);

/// <summary>Compares an expression before and after it travels to or from a document, using the engine's equivalence logic and not text.</summary>
public sealed class LabRoundTripChecker
{
    private readonly LabExpressionParser _parser = new();
    private readonly ExpressionEquivalenceVerifier _verifier = new();

    public LabRoundTripReport Compare(string? original, string? returned)
    {
        var left = _parser.Parse(original, LabInputOrigin.Typed);
        var right = _parser.Parse(returned, LabInputOrigin.Pasted);
        if (!left.IsParsed || !right.IsParsed) return new(LabRoundTripStatus.NotComparable, LabMessages.RoundTripNotComparable, "parse-failed", [], null);
        var outcome = _verifier.VerifyWithNumericalCounterexampleSearch(left.Expression!, right.Expression!, AssumptionSet.Empty, 17);
        return outcome.Status switch
        {
            ExpressionEquivalenceStatus.ProvenEquivalent => new(LabRoundTripStatus.Equivalent, LabMessages.RoundTripEquivalent, outcome.Strategy, [], outcome),
            ExpressionEquivalenceStatus.EquivalentSubjectToConditions => new(LabRoundTripStatus.EquivalentWithConditions, LabMessages.RoundTripConditional, outcome.Strategy, outcome.Conditions.Select(condition => ReadableMathFormatter.Format(condition.Expression)).ToArray(), outcome),
            ExpressionEquivalenceStatus.ProvenNonEquivalent => new(LabRoundTripStatus.Different, LabMessages.RoundTripDifferent, outcome.Strategy, [$"{outcome.LeftWitness}", $"{outcome.RightWitness}"], outcome),
            _ => new(LabRoundTripStatus.Undetermined, LabMessages.RoundTripUndetermined, outcome.Strategy, [], outcome)
        };
    }

    /// <summary>Checks an entry against what a document would hold for it.</summary>
    public LabRoundTripReport AfterExport(LabResult entry)
    {
        var export = LabDocumentNotation.Export(entry);
        if (export.Export is null) return new(LabRoundTripStatus.NotComparable, LabMessages.RoundTripNotComparable, "no-export", [], null);
        var imported = new LabDocumentImporter().Import(export.Export.Text);
        return imported.Imported.Count == 1 ? Compare(entry.Input.Source, imported.Imported[0].Source) : new(LabRoundTripStatus.NotComparable, LabMessages.RoundTripNotComparable, "import-failed", [], null);
    }
}
