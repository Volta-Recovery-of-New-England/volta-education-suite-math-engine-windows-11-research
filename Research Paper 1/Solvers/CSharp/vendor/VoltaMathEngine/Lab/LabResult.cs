using VoltaMathEngine.Application;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Solving;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Ui;
using VoltaMathEngine.Verification;

namespace VoltaMathEngine.Lab;

public enum LabResultKind { Exact, Approximate, Symbolic, Unavailable }

/// <summary>One displayable form of a result, such as the exact value beside its decimal approximation.</summary>
public sealed record LabResultForm(LabResultKind Kind, LabMessage Label, string Text, ExpressionNode? Expression = null);

/// <summary>
/// The lab's view of one evaluation: the forms to show, the verification state from the verification layer,
/// and feedback when nothing could be produced. The lab never computes a value itself.
/// </summary>
public sealed record LabResult(
    LabParseOutcome Input,
    IReadOnlyList<LabResultForm> Forms,
    LabVerification Verification,
    LabFeedback? Feedback,
    SolveDisplay? Working = null)
{
    public bool HasResult => Forms.Count > 0 || Working is not null;
    public LabVerificationBadge Badge => LabVerificationBadge.For(Verification);
    public LabUnverifiedBanner? Banner => LabUnverifiedBanner.For(Verification);
}

/// <summary>Evaluates lab input through the application service and verifies it through the verification layer.</summary>
public sealed class LabEvaluator
{
    private readonly IMathApplicationService _service;
    private readonly CalculatorPage _page;
    private readonly ExpressionEquivalenceVerifier _equivalence = new();
    private readonly LabExpressionParser _parser = new();

    public LabEvaluator(IMathApplicationService? service = null)
    {
        _service = service ?? new MathApplicationService();
        _page = new CalculatorPage(_service);
    }

    public LabResult Evaluate(string? text, LabInputOrigin origin = LabInputOrigin.Typed)
    {
        var input = _parser.Parse(text, origin);
        if (!input.IsParsed || input.Expression is null)
        {
            return new(input, [], LabVerification.Unverified(LabUnverifiedReason.NoIndependentCheck), LabFeedbackBuilder.FromParse(input));
        }

        ApplicationEvaluation evaluation;
        try
        {
            // The same page the expression screen uses, so definitions, Ans references and the evaluation context behave identically.
            _page.SetEntry(input.Source);
            evaluation = _page.Submit();
        }
        catch (Exception exception) when (exception is ArgumentException or InvalidOperationException or NotSupportedException or OverflowException)
        {
            return new(input, [], LabVerification.Unverified(LabUnverifiedReason.NoIndependentCheck), LabFeedbackBuilder.FromEvaluation(NumericFailureKind.InvalidInput, exception.GetType().Name));
        }

        var forms = new List<LabResultForm>();
        var numeric = evaluation.Evaluation;
        var symbolic = evaluation.Symbolic;
        if (numeric is { IsSuccess: true, Value: { } value })
        {
            forms.Add(value.Exactness == Exactness.Exact
                ? new(LabResultKind.Exact, LabMessages.ResultExact, value.ToString(), new NumericValueExpression(value))
                : new(LabResultKind.Approximate, LabMessages.ResultApproximate, value.ToString(), new NumericValueExpression(value)));
        }

        if (symbolic is { Expression: { } symbolicExpression, Status: SymbolicResultStatus.Evaluated or SymbolicResultStatus.Conditional })
        {
            var text2 = ReadableMathFormatter.Format(symbolicExpression);
            if (forms.All(form => form.Text != text2)) forms.Add(new(LabResultKind.Symbolic, LabMessages.ResultSymbolic, text2, symbolicExpression));
        }

        var working = LabWorkingBuilder.Build(input.Source, evaluation, _page.Symbols);
        // An input the engine left as it was is still shown, unless there is worked solution that already says more.
        if (symbolic is { Status: SymbolicResultStatus.Unchanged, Expression: { } same } && working is null && forms.Count == 0)
        {
            forms.Add(new(LabResultKind.Symbolic, LabMessages.ResultSymbolic, ReadableMathFormatter.Format(same), same));
        }

        var independent = LabIndependentChecks.Check(input.Source, evaluation, _service);
        if (forms.Count == 0 && working is not null) return new(input, forms, independent ?? LabVerification.Unverified(LabUnverifiedReason.NoIndependentCheck), null, working);
        if (forms.Count == 0)
        {
            // The engine's own reason (a wrong argument count, an undefined limit) is more useful than a generic one.
            var feedback = symbolic is { IsSuccess: false, Diagnostic: { Length: > 0 } reasonText }
                ? LabFeedbackBuilder.FromSymbolicFailure(reasonText, false)
                : numeric is { FailureKind: { } kind }
                    ? LabFeedbackBuilder.FromEvaluation(kind, numeric.Diagnostic)
                    : LabFeedbackBuilder.FromSymbolicFailure(symbolic?.Diagnostic, symbolic is null);
            var reason = feedback.Category == LabFeedbackCategory.Unsupported ? LabUnverifiedReason.Unsupported : LabUnverifiedReason.NoIndependentCheck;
            return new(input, [], LabVerification.Unverified(reason), feedback);
        }

        if (symbolic is { Status: SymbolicResultStatus.Unchanged } && numeric is not { IsSuccess: true } && symbolic.Expression is { } unchanged && ReadableMathFormatter.Format(unchanged) == ReadableMathFormatter.Format(input.Expression))
        {
            // Nothing was done to the input, so comparing it with itself would prove nothing.
            return new(input, forms, LabVerification.Unverified(LabUnverifiedReason.NoIndependentCheck), null, working);
        }

        var exactValue = numeric is { IsSuccess: true, Value: { Exactness: Exactness.Exact } exact } ? _parser.Parse(exact.ToString(), origin).Expression : null;
        var equivalence = Verify(input.Expression, symbolic?.Expression ?? exactValue, symbolic, numeric is { IsSuccess: true });
        return new(input, forms, Strongest(equivalence, independent), null, working);
    }

    /// <summary>
    /// Takes the stronger of two checks. A proof wins, then a failed check (a refutation outranks silence),
    /// then a sampled check, then whatever remains.
    /// </summary>
    private static LabVerification Strongest(LabVerification first, LabVerification? second)
    {
        if (second is null) return first;
        static int Rank(LabVerification v) => v.State switch
        {
            LabVerificationState.Verified => 3,
            LabVerificationState.Unverified when v.Reason == LabUnverifiedReason.CheckFailed => 2,
            LabVerificationState.PartiallyVerified => 1,
            _ => 0
        };

        var stronger = Rank(second) > Rank(first) ? second : first;
        var other = ReferenceEquals(stronger, first) ? second : first;
        // Every check that ran is reported, so the disclosure counts all of them and not only the winner.
        if (stronger.State == LabVerificationState.Unverified || other.State == LabVerificationState.Unverified) return stronger;
        var evidence = stronger.EvidenceReferences.Concat(other.EvidenceReferences).Distinct(StringComparer.Ordinal).ToArray();
        var records = stronger.Records.Concat(other.Records).GroupBy(record => record.Reference).Select(group => group.First()).ToArray();
        return stronger.State == LabVerificationState.Verified ? LabVerification.Verified(evidence, records) : LabVerification.Partial(stronger.Reason, evidence, records);
    }

    /// <summary>
    /// The independent check is exact equivalence between the parsed input and the symbolic engine's result.
    /// A numeric value alone has no second source, so it is reported as not verified rather than assumed correct.
    /// </summary>
    private LabVerification Verify(ExpressionNode parsed, ExpressionNode? reached, SymbolicResult? symbolic, bool hadNumeric)
    {
        if (reached is not { } result || symbolic?.Status is SymbolicResultStatus.Failed or SymbolicResultStatus.Incomplete)
        {
            return LabVerification.Unverified(LabUnverifiedReason.NoIndependentCheck);
        }

        ExpressionEquivalenceOutcome outcome;
        try
        {
            outcome = _equivalence.VerifyExact(parsed, result, AssumptionSet.Empty);
        }
        catch (Exception exception) when (exception is ArgumentException or InvalidOperationException or NotSupportedException)
        {
            return LabVerification.Unverified(LabUnverifiedReason.NoIndependentCheck);
        }

        return outcome.Status switch
        {
            ExpressionEquivalenceStatus.ProvenEquivalent => LabVerification.Verified([outcome.Strategy], [LabEquivalenceRecord.For(outcome)]),
            ExpressionEquivalenceStatus.EquivalentSubjectToConditions => LabVerification.Partial(LabUnverifiedReason.PartialCoverage, [outcome.Strategy], [LabEquivalenceRecord.For(outcome)]),
            ExpressionEquivalenceStatus.ProvenNonEquivalent => LabVerification.Unverified(LabUnverifiedReason.CheckFailed),
            _ when IsPolynomialIdentity(parsed, result) => LabVerification.Verified(["polynomial-identity"], [LabEquivalenceRecord.For(ExpressionEquivalenceOutcome.Equivalent("polynomial-identity", [], parsed, result))]),
            _ => LabVerification.Unverified(hadNumeric ? LabUnverifiedReason.NoIndependentCheck : LabUnverifiedReason.Unsupported)
        };
    }

    /// <summary>
    /// Two polynomials in plain symbols are the same function when their difference expands to exactly zero. There is no division and no function
    /// call, so the identity holds for every value and carries no condition.
    /// </summary>
    private static bool IsPolynomialIdentity(ExpressionNode left, ExpressionNode right)
    {
        static bool Plain(ExpressionNode node) => node.TraversePreOrder().All(part => part switch
        {
            SymbolExpression or LiteralExpression { LiteralKind: LiteralKind.Integer or LiteralKind.Decimal } => true,
            UnaryExpression { Operator: "-" or "+" } => true,
            BinaryExpression { Operator: "+" or "-" or "*" } => true,
            BinaryExpression { Operator: "^", Right: LiteralExpression { LiteralKind: LiteralKind.Integer } } => true,
            _ => false
        });
        // expand, factor and simplify rewrite their argument, so the argument is what the result has to equal.
        if (left is FunctionExpression { Arguments.Length: 1 } rewrite && rewrite.Name.ToLowerInvariant() is "expand" or "factor" or "simplify") left = ((FunctionExpression)left).Arguments[0];
        if (!Plain(left) || !Plain(right)) return false;
        var expanded = PolynomialAlgebra.Expand(new BinaryExpression("-", left, right));
        return expanded.Status != SymbolicResultStatus.Failed && expanded.Expression is LiteralExpression { LiteralKind: LiteralKind.Integer, Value: "0" };
    }
}
