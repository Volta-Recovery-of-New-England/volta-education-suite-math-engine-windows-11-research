using System.Globalization;
using VoltaMathEngine.Application;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Solving;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Ui;
using VoltaMathEngine.Verification;

namespace VoltaMathEngine.Lab;

/// <summary>
/// Checks a result by a route other than the one that produced it: differentiating an antiderivative, differencing a
/// derivative, substituting solutions back, comparing a rewrite with its input, or recomputing at higher precision.
/// A proof is reported as verified. A check that rests on sampled points is reported as partial, because sampling is
/// evidence and not proof. Returns null when no check applies, so the caller can say so honestly.
/// </summary>
public static class LabIndependentChecks
{
    private static readonly HashSet<string> Rewrites = new(StringComparer.OrdinalIgnoreCase) { "expand", "factor", "simplify", "cancel", "together", "apart", "collect" };

    public static LabVerification? Check(string source, ApplicationEvaluation evaluation, IMathApplicationService service)
    {
        ArgumentNullException.ThrowIfNull(evaluation);
        ArgumentNullException.ThrowIfNull(service);
        if (evaluation.Parse.Expression is not { } expression) return null;
        try
        {
            if (evaluation.Evaluation?.IsSuccess != true && RelationSolveText.IsRelation(expression)) return CheckSolutions(source);
            if (evaluation.Evaluation?.IsSuccess == true) return CheckPrecision(source, evaluation, service);
            if (evaluation.Symbolic is not { Expression: { } result }) return null;
            return expression switch
            {
                BoundExpression { BinderKind: "integral", Lower: null, Upper: null } integral => CheckAntiderivative(integral, result),
                FunctionExpression { Arguments.Length: >= 1 } call when call.Name.Equals("diff", StringComparison.OrdinalIgnoreCase) => CheckDerivative(call, result),
                FunctionExpression { Arguments.Length: 1 } call when Rewrites.Contains(call.Name) => CheckRewrite(call.Arguments[0], result),
                FunctionExpression call when call.Name.ToLowerInvariant() is "limit" or "lim" => CheckLimit(call, result),
                _ => null
            };
        }
        catch (Exception exception) when (exception is ArgumentException or InvalidOperationException or NotSupportedException or OverflowException)
        {
            return null;
        }
    }

    private static LabVerification CheckSolutions(string source)
    {
        var outcome = RelationSolveText.Solve(source);
        if (outcome.Result is null) return LabVerification.Unverified(LabUnverifiedReason.NoIndependentCheck);
        var audits = SolutionVerifier.Audit(outcome.Result);
        if (audits.Count == 0) return LabVerification.Unverified(LabUnverifiedReason.NoIndependentCheck);
        var record = new LabCheckRecord("solution-substitution", [new("Original relation", Text: source), .. audits.Select(audit => new LabCheckLine(audit.Passed ? "Satisfied" : "Not confirmed", Text: audit.Subject + ": " + audit.Detail))]);
        if (audits.All(audit => audit.Passed)) return LabVerification.Verified(["solution-substitution"], [record]);
        // A value the real-number check cannot evaluate (a complex root) is not a refutation; only a value that
        // is evaluated and fails the original relation is.
        var refuted = audits.Any(audit => !audit.Passed
            && !audit.Detail.Contains("undefined", StringComparison.OrdinalIgnoreCase)
            && !audit.Detail.Contains("domain", StringComparison.OrdinalIgnoreCase));
        if (refuted) return LabVerification.Unverified(LabUnverifiedReason.CheckFailed);
        return audits.Any(audit => audit.Passed)
            ? LabVerification.Partial(LabUnverifiedReason.PartialCoverage, ["solution-substitution"], [record])
            : LabVerification.Unverified(LabUnverifiedReason.NoIndependentCheck);
    }

    private static LabVerification CheckAntiderivative(BoundExpression integral, ExpressionNode result)
    {
        var check = AntiderivativeChecker.Check(integral.Body, result, integral.BinderName);
        List<LabCheckLine> lines = [new("Integrand", Expression: integral.Body), new("Answer", Expression: result), new("Method", Text: check.Method == AntiderivativeVerificationMethod.SymbolicIdentity ? "The answer was differentiated symbolically and compared with the integrand." : "The answer was differentiated and compared with the integrand at sample points.")];
        if (check.Numerical is { } numerical) lines.Add(new("Samples", Text: $"{numerical.SamplesUsed} used, {numerical.SamplesSkipped} skipped, largest difference {numerical.MaxError:G3}."));
        return check.Method switch
        {
            AntiderivativeVerificationMethod.SymbolicIdentity => LabVerification.Verified(["antiderivative-differentiation"], [new("antiderivative-differentiation", lines)]),
            AntiderivativeVerificationMethod.NumericalSpotCheck => LabVerification.Partial(LabUnverifiedReason.PartialCoverage, ["antiderivative-sampling"], [new("antiderivative-sampling", lines)]),
            _ => LabVerification.Unverified(check.Numerical is { Passed: false, SamplesUsed: > 0 } ? LabUnverifiedReason.CheckFailed : LabUnverifiedReason.NoIndependentCheck)
        };
    }

    public static LabVerification CheckDerivative(FunctionExpression call, ExpressionNode result)
    {
        var variable = call.Arguments.Length > 1 && call.Arguments[1] is SymbolExpression symbol ? symbol.Name : "x";
        var check = DerivativeVerifier.Verify(call.Arguments[0], result, variable, AntiderivativeChecker.SamplePoints());
        LabCheckRecord record = new("finite-difference-sampling", [new("Function", Expression: call.Arguments[0]), new("Claimed derivative", Expression: result), new("Samples", Text: $"{check.SamplesUsed} used, {check.SamplesSkipped} skipped, largest difference {check.MaxError:G3}.")]);
        return check.Passed
            ? LabVerification.Partial(LabUnverifiedReason.PartialCoverage, ["finite-difference-sampling"], [record])
            : LabVerification.Unverified(check.SamplesUsed > 0 ? LabUnverifiedReason.CheckFailed : LabUnverifiedReason.NoIndependentCheck);
    }

    /// <summary>A two-sided limit is checked by evaluating the function close to the point from both sides.</summary>
    private static LabVerification CheckLimit(FunctionExpression call, ExpressionNode result)
    {
        if (call.Arguments.Length < 3 || call.Arguments[1] is not SymbolExpression symbol) return LabVerification.Unverified(LabUnverifiedReason.NoIndependentCheck);
        if (!DoubleFunction.TryCompile(call.Arguments[0], symbol.Name, out var f, out _)
            || !DoubleFunction.TryCompile(call.Arguments[2], symbol.Name, out var point, out _)
            || !DoubleFunction.TryCompile(result, symbol.Name, out var value, out _)) return LabVerification.Unverified(LabUnverifiedReason.NoIndependentCheck);
        var at = point(0);
        var claimed = value(0);
        if (!double.IsFinite(at) || !double.IsFinite(claimed)) return LabVerification.Unverified(LabUnverifiedReason.NoIndependentCheck);
        var agreeing = 0;
        List<LabCheckLine> seen = [new("Function", Expression: call.Arguments[0]), new("Approaching", Text: $"{symbol.Name} approaches {at:G6}"), new("Claimed limit", Expression: result)];
        foreach (var offset in new[] { 1e-4, -1e-4, 1e-6, -1e-6 })
        {
            var sample = f(at + offset);
            if (!double.IsFinite(sample)) continue;
            if (Math.Abs(sample - claimed) > 1e-2 * Math.Max(1, Math.Abs(claimed))) return LabVerification.Unverified(LabUnverifiedReason.CheckFailed);
            seen.Add(new($"At {at + offset:G8}", Text: $"{sample:G8}"));
            agreeing++;
        }

        return agreeing >= 2
            ? LabVerification.Partial(LabUnverifiedReason.PartialCoverage, ["limit-sampling"], [new("limit-sampling", seen)])
            : LabVerification.Unverified(LabUnverifiedReason.NoIndependentCheck);
    }

    private static LabVerification CheckRewrite(ExpressionNode operand, ExpressionNode result)
    {
        var outcome = new ExpressionEquivalenceVerifier().VerifyWithNumericalCounterexampleSearch(operand, result, AssumptionSet.Empty, 17);
        var record = LabEquivalenceRecord.For(outcome);
        return outcome.Status switch
        {
            ExpressionEquivalenceStatus.ProvenEquivalent => LabVerification.Verified([outcome.Strategy], [record]),
            ExpressionEquivalenceStatus.ProvenNonEquivalent => LabVerification.Unverified(LabUnverifiedReason.CheckFailed),
            _ when outcome.NumericalEvidence is { SamplesEvaluated: > 0 } => LabVerification.Partial(LabUnverifiedReason.PartialCoverage, [outcome.Strategy], [record]),
            _ => LabVerification.Unverified(LabUnverifiedReason.NoIndependentCheck)
        };
    }

    /// <summary>An approximate value is recomputed at a much higher precision and must agree with the shown digits.</summary>
    private static LabVerification? CheckPrecision(string source, ApplicationEvaluation evaluation, IMathApplicationService service)
    {
        if (evaluation.Evaluation?.Value is not { } shown || shown.Exactness == Exactness.Exact) return null;
        var high = service.Evaluate(source, new PrecisionSettings(40));
        if (high.Evaluation is not { IsSuccess: true, Value: { } precise }) return null;
        if (!double.TryParse(shown.ToString(), NumberStyles.Float, CultureInfo.InvariantCulture, out var a)
            || !double.TryParse(precise.ToString(), NumberStyles.Float, CultureInfo.InvariantCulture, out var b)) return null;
        var agrees = Math.Abs(a - b) <= 1e-9 * Math.Max(1, Math.Max(Math.Abs(a), Math.Abs(b)));
        LabCheckRecord record = new("higher-precision-agreement", [new("Value shown", Text: shown.ToString()), new("Recomputed at 40 digits", Text: precise.ToString())]);
        return agrees
            ? LabVerification.Partial(LabUnverifiedReason.PartialCoverage, ["higher-precision-agreement"], [record])
            : LabVerification.Unverified(LabUnverifiedReason.CheckFailed);
    }
}

/// <summary>Turns an equivalence outcome into the lines the person sees when they open that check.</summary>
internal static class LabEquivalenceRecord
{
    public static LabCheckRecord For(ExpressionEquivalenceOutcome outcome)
    {
        List<LabCheckLine> lines = [new("Compared", Expression: outcome.Left), new("With", Expression: outcome.Right), new("Method", Text: outcome.Strategy.Replace('-', ' '))];
        if (outcome.LeftWitness is { Length: > 0 } left) lines.Add(new("Value of the first", Text: left));
        if (outcome.RightWitness is { Length: > 0 } right) lines.Add(new("Value of the second", Text: right));
        lines.AddRange(outcome.Conditions.Select(condition => new LabCheckLine("Holds where", Expression: condition.Expression)));
        if (outcome.NumericalEvidence is { } numerical) lines.Add(new("Sampled", Text: $"{numerical.SamplesEvaluated} points."));
        return new(outcome.Strategy, lines);
    }
}