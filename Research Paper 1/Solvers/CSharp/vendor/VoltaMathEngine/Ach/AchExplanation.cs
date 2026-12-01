using System.Globalization;
using System.Text.Json;
using System.Text.RegularExpressions;
using VoltaMathEngine.Application;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Parsing;
using VoltaMathEngine.Verification;

namespace VoltaMathEngine.Ach;

/// <summary>One recorded step the explanation may talk about. The text is the deterministic explanation for the step; the expressions are what it produced.</summary>
public sealed record AchGroundedStep(string Id, string RuleId, string DeterministicText, string BeforeExpression, string AfterExpression);

/// <summary>Everything the model is allowed to see: the recorded steps and whether the record is complete. Nothing else reaches it.</summary>
public sealed record AchGroundedInput(IReadOnlyList<AchGroundedStep> Steps, bool CoverageComplete, string? Question = null, string? Visual = null);

public enum AchSegmentState { Verified, Unverified, Withheld }

/// <summary>A piece of model-written text. The marker is part of the data, so it survives rendering, copying and saving.</summary>
public sealed record AchAiSegment(string Text, AchSegmentState State, string Marker = AchAiSegment.AiMarker, string? Reason = null)
{
    public const string AiMarker = "ai-generated";
}

public sealed record AchExplanation(IReadOnlyList<AchGroundedStep> Steps, IReadOnlyList<AchAiSegment> AiSegments, IReadOnlyList<string> Notices)
{
    private static readonly JsonSerializerOptions Options = new() { WriteIndented = false };

    /// <summary>The saved form. Every model segment carries its marker; a segment whose marker is missing is rejected on read.</summary>
    public string Serialize() => JsonSerializer.Serialize(this, Options);

    public static AchExplanation? Deserialize(string json)
    {
        var parsed = JsonSerializer.Deserialize<AchExplanation>(json, Options);
        return parsed is null || parsed.AiSegments.Any(static s => s.Marker != AchAiSegment.AiMarker) ? null : parsed;
    }

    /// <summary>Plain text for copying: the deterministic steps first, then each model segment prefixed with its marker.</summary>
    public string ToCopyText()
    {
        var lines = Steps.Select(static s => s.DeterministicText).ToList();
        lines.AddRange(AiSegments.Where(static s => s.State != AchSegmentState.Withheld).Select(static s => "[" + s.Marker + (s.State == AchSegmentState.Unverified ? ", unverified" : "") + "] " + s.Text));
        lines.AddRange(Notices);
        return string.Join(Environment.NewLine, lines);
    }
}

/// <summary>
/// Adds model-written explanation around recorded steps. The steps are copied through untouched; the model's text is a separate layer that is
/// checked before it is shown. The template layer is always present, so a missing or rejected model costs nothing but the extra wording.
/// </summary>
public sealed partial class AchExplanationAnnotator(IAchModel? model, AchThresholds thresholds)
{
    /// <summary>Shown when the record behind an explanation has gaps.</summary>
    public const string GapNotice = "Part of the working for this answer was not recorded, so this explanation may leave out a step.";

    public int ModelCalls { get; private set; }

    public Task<AchExplanation> ExplainAsync(AchGroundedInput input, CancellationToken cancellationToken = default) => ExplainCoreAsync(input, "Narrate these steps for a student, the way a tutor talks someone through the working: say what is done in each step and why. Do not restate the whole problem or copy the steps back, because the student can already see them.", cancellationToken);

    /// <summary>Another wording of the same steps. Each variant is checked exactly like the first, not trusted because the first passed.</summary>
    public async Task<IReadOnlyList<AchExplanation>> ExplainAnotherWayAsync(AchGroundedInput input, int variants, CancellationToken cancellationToken = default)
    {
        var styles = new[] { "Explain with a short everyday analogy.", "Explain in the fewest words that stay correct.", "Explain by naming what changed in each step." };
        var results = new List<AchExplanation>();
        for (var i = 0; i < Math.Min(variants, styles.Length); i++) results.Add(await ExplainCoreAsync(input, styles[i], cancellationToken).ConfigureAwait(false));
        return results;
    }

    private async Task<AchExplanation> ExplainCoreAsync(AchGroundedInput input, string style, CancellationToken cancellationToken)
    {
        var steps = input.Steps.ToList();
        var notices = new List<string>();
        if (!input.CoverageComplete) notices.Add(GapNotice);
        var segments = new List<AchAiSegment>();
        if (model is not null && steps.Count > 0)
        {
            ModelCalls++;
            var reply = await model.CompleteAsync(BuildPrompt(input, style), thresholds.ExplanationMaxTokens, cancellationToken).ConfigureAwait(false);
            if (CleanReply(reply) is { Length: > 0 } cleaned) segments.Add(Check(cleaned, steps, input.Question, input.Visual));
        }
        return new(steps, segments, notices);
    }

    /// <summary>
    /// Removes an opening line that only announces the answer or repeats the instructions ("Here are the steps in plain language, using only the
    /// provided steps:"), so wording from the prompt never reaches the student.
    /// </summary>
    internal static string CleanReply(string? reply)
    {
        var lines = (reply ?? "").Trim().Split('\n').ToList();
        while (lines.Count > 0 && (string.IsNullOrWhiteSpace(lines[0]) || PromptEcho().IsMatch(lines[0]))) lines.RemoveAt(0);
        return string.Join("\n", lines).Trim();
    }

    [GeneratedRegex(@"^\s*(?:(?:here(?:'s| is| are)|sure|certainly|okay|ok|of course)\b.*|.*\b(?:using only|only the (?:provided )?steps|plain language for a student|as a tutor|the problem:).*)$", RegexOptions.IgnoreCase)]
    private static partial Regex PromptEcho();

    private static string BuildPrompt(AchGroundedInput input, string style)
    {
        var lines = input.Steps.Select(static (s, i) => (i + 1).ToString(CultureInfo.InvariantCulture) + ". " + s.DeterministicText + " (" + s.BeforeExpression + " becomes " + s.AfterExpression + ")");
        var problem = string.IsNullOrWhiteSpace(input.Question) ? "" : "The problem: " + input.Question + "\n";
        // The picture reaches the model as words, never as an image, so it can say what the student is looking at without being able to change it.
        var visual = string.IsNullOrWhiteSpace(input.Visual) ? "" : "The student is also looking at this picture, described in words. You may point to it (for example, the groups on screen) but add no number it does not state:\n" + input.Visual + "\n";
        return style + " Start directly with the narration: no introduction, no headings, no mention of these instructions. Cover only the mathematical moves recorded below, in one or two short sentences each, saying what is done and why it is allowed. Leave out everything that is not a move: never tell the student to look at, read, check or write down anything, and add no closing summary or check of the answer. Use only the problem and steps below. Do not add results, and do not mention any number that is not written in the steps, not even in a general rule. Never write an expression in plain text: put every expression inside double square brackets like [[x+1]], without exception.\n" + problem + visual + string.Join("\n", lines);
    }

    /// <summary>The checks a model's text must pass: every bracketed expression equals a recorded one, and no number appears that the record does not contain.</summary>
    internal static AchAiSegment Check(string text, IReadOnlyList<AchGroundedStep> steps, string? question = null, string? visual = null)
    {
        var recorded = new List<(string Source, ExpressionNode Node)>();
        var parser = new MathExpressionParser();
        foreach (var step in steps)
            foreach (var source in new[] { step.BeforeExpression, step.AfterExpression })
                if (parser.Parse(source).Expression is { } node) recorded.Add((source, node));

        var unknown = false;
        foreach (Match match in BracketedExpression().Matches(text))
        {
            var written = match.Groups[1].Value;
            var parsed = parser.Parse(written).Expression;
            if (parsed is null) return new(text, AchSegmentState.Withheld, Reason: "unparseable-expression");
            var verdicts = recorded.Select(r => new ExpressionEquivalenceVerifier().VerifyExact(parsed, r.Node, AssumptionSet.Empty).Status).ToList();
            if (verdicts.Any(static v => v is ExpressionEquivalenceStatus.ProvenEquivalent or ExpressionEquivalenceStatus.EquivalentSubjectToConditions)) continue;
            if (verdicts.Count > 0 && verdicts.All(static v => v == ExpressionEquivalenceStatus.ProvenNonEquivalent)) return new(text, AchSegmentState.Withheld, Reason: "expression-not-equivalent-to-record");
            // The exact verifier answers Unknown for most unequal pairs, so a numeric counterexample is what separates "wrong" from "not proven".
            var agreement = recorded.Select(r => SampledAgreement(written, r.Source)).ToList();
            if (agreement.Any(static a => a == Sampled.Agree)) { unknown = true; continue; }
            if (agreement.Any(static a => a == Sampled.Disagree)) return new(text, AchSegmentState.Withheld, Reason: "expression-not-equivalent-to-record");
            unknown = true;
        }

        var allowed = new HashSet<string>(steps.SelectMany(static s => Numbers(s.DeterministicText + " " + s.BeforeExpression + " " + s.AfterExpression)).Concat(Numbers(question ?? "")).Concat(Numbers(visual ?? "")));
        // A list ordinal at the start of a line ("1." or "2)") is formatting, not a claim about the record.
        var outside = ListOrdinal().Replace(StepReference().Replace(BracketedExpression().Replace(text, " "), " "), " ");
        // An expression written outside the brackets is never compared with the record, so a reply that contains one is not shown.
        if (LooseExpression().IsMatch(outside)) return new(text, AchSegmentState.Withheld, Reason: "expression-outside-brackets");
        var stray = Numbers(outside).Where(n => !allowed.Contains(n)).ToList();
        if (stray.Count > 0) return new(text, AchSegmentState.Withheld, Reason: "ungrounded-number:" + stray[0]);
        // A reply that only talks about the first step is not an explanation of the working, so every step the record can name has to be mentioned.
        var bracketed = BracketedExpression().Matches(text).Select(static m => m.Groups[1].Value).ToList();
        var narratable = steps.Where(step => parser.Parse(step.BeforeExpression).Expression is not null || parser.Parse(step.AfterExpression).Expression is not null).ToList();
        var uncovered = narratable.Count(step => !bracketed.Any(w => SameExpression(w, step.BeforeExpression, parser) || SameExpression(w, step.AfterExpression, parser)));
        if (uncovered > 0) return new(text, AchSegmentState.Withheld, Reason: "incomplete:" + (narratable.Count - uncovered).ToString(CultureInfo.InvariantCulture) + "-of-" + narratable.Count.ToString(CultureInfo.InvariantCulture) + "-steps");
        return unknown ? new(text, AchSegmentState.Unverified, Reason: "equivalence-unknown") : new(text, AchSegmentState.Verified);
    }

    private static bool SameExpression(string written, string recorded, MathExpressionParser parser)
    {
        if (parser.Parse(written).Expression is not { } left || parser.Parse(recorded).Expression is not { } right) return false;
        if (new ExpressionEquivalenceVerifier().VerifyExact(left, right, AssumptionSet.Empty).Status is ExpressionEquivalenceStatus.ProvenEquivalent or ExpressionEquivalenceStatus.EquivalentSubjectToConditions) return true;
        return SampledAgreement(written, recorded) == Sampled.Agree;
    }

    [GeneratedRegex(@"(?:(?<![A-Za-z])[A-Za-z0-9]|\))\s*[+×*/^=−÷]\s*(?:\(|[0-9]|[A-Za-z](?![A-Za-z]))")]
    private static partial Regex LooseExpression();

    [GeneratedRegex(@"(?m)^\s*\d+[.)]\s")]
    private static partial Regex ListOrdinal();

    private enum Sampled { Agree, Disagree, Unknown }

    private static readonly MathApplicationService Sampler = new();

    /// <summary>Compares two expressions at fixed sample points. Agreement is evidence, not proof; a difference at any point is a counterexample.</summary>
    private static Sampled SampledAgreement(string left, string right)
    {
        var agreed = 0;
        foreach (var x in new[] { 0.7, 1.3, 2.9 })
        {
            var a = Sample(left, x);
            var b = Sample(right, x);
            if (a is null || b is null) continue;
            if (System.Numerics.Complex.Abs(a.Value - b.Value) > 1e-9 * Math.Max(1, System.Numerics.Complex.Abs(b.Value))) return Sampled.Disagree;
            agreed++;
        }
        return agreed == 0 ? Sampled.Unknown : Sampled.Agree;
    }

    private static System.Numerics.Complex? Sample(string source, double x)
    {
        var text = VariableName().Replace(source, "(" + x.ToString("R", CultureInfo.InvariantCulture) + ")");
        var result = Sampler.Evaluate(text, new EvaluationContext(EvaluationIntent.Approximate, DomainPreference: EvaluationDomainPreference.ComplexCapable));
        if (result.Evaluation?.IsSuccess != true || result.Evaluation.Value is not { } value) return null;
        return value.Kind == NumericKind.Complex ? value.ComplexValue : value.ToDouble();
    }

    [GeneratedRegex(@"(?<![A-Za-z0-9_])x(?![A-Za-z0-9_(])")]
    private static partial Regex VariableName();

    private static IEnumerable<string> Numbers(string text) => NumberToken().Matches(text).Select(static m => m.Value);

    [GeneratedRegex(@"\[\[(.+?)\]\]")]
    private static partial Regex BracketedExpression();

    [GeneratedRegex(@"\bstep\s+\d+", RegexOptions.IgnoreCase)]
    private static partial Regex StepReference();

    [GeneratedRegex(@"\d+(?:\.\d+)?")]
    private static partial Regex NumberToken();
}
