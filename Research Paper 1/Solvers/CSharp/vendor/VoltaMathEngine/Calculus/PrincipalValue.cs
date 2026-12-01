using System.Collections.Immutable;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Calculus;

/// <summary>
/// A Cauchy principal value. It is a separate quantity from the integral: an integral that diverges as an ordinary improper integral can still have a principal
/// value, and that value is never reported as the integral itself. <see cref="OrdinaryConvergence"/> keeps what the integral really does.
/// </summary>
public sealed record PrincipalValueResult(
    CalculusStatus Status,
    DefiniteIntegralRequest Request,
    ExpressionNode? Value,
    ExpressionNode? Pole,
    IntegralConvergence OrdinaryConvergence,
    bool EqualsOrdinaryIntegral,
    ImmutableArray<CalculusRuleStep> Steps,
    string? Diagnostic = null)
{
    public bool IsExact => Status == CalculusStatus.Exact && Value is not null;
}

/// <summary>
/// Principal values by symmetric excision. For one interior pole c the excised pieces are joined as the limit of F(c - e) - F(c + e); over the whole line
/// the symmetric truncation F(R) - F(-R) is used. The antiderivative F must be valid on both sides of the pole, which is checked by differentiation, not assumed.
/// </summary>
public static class PrincipalValueIntegrator
{
    private const string Epsilon = "pv_excision";

    public static PrincipalValueResult Compute(DefiniteIntegralRequest request, IntegrationOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(request);
        var steps = new List<CalculusRuleStep>();
        PrincipalValueResult Refuse(CalculusStatus status, string why, IntegralConvergence convergence = IntegralConvergence.Unknown, ExpressionNode? pole = null)
            => new(status, request, null, pole, convergence, false, [.. steps], why);

        var ordinary = DefiniteIntegrator.Integrate(request.AllowingImproper(), new DefiniteIntegralOptions { Integration = options ?? new() });
        if (ordinary.IsExact)
        {
            steps.Add(new("principal-value-equals-integral", "The integral converges as an ordinary improper integral, so its principal value is the same number."));
            return new(CalculusStatus.Exact, request, ordinary.ExactValue, null, IntegralConvergence.Convergent, true, [.. steps], null);
        }
        if (ordinary.Convergence is IntegralConvergence.Unknown or IntegralConvergence.Oscillatory && ordinary.Status != CalculusStatus.Unevaluated)
            return Refuse(CalculusStatus.Unevaluated, ordinary.Diagnostic ?? "The integral could not be classified.", ordinary.Convergence);

        var variable = request.Variable;
        var antiderivative = SymbolicIntegrator.Integrate(request.Integrand, variable, options);
        if (antiderivative.Status != CalculusStatus.Exact)
            return Refuse(CalculusStatus.Unevaluated, antiderivative.Diagnostic ?? "No antiderivative was found.", ordinary.Convergence);
        var f = antiderivative.Antiderivative;

        var poles = ordinary.Singularities.Where(static s => s.Treatment == IntegralPointTreatment.ImproperEndpoint).ToList();
        if (ordinary.Singularities.Any(static s => s.Treatment == IntegralPointTreatment.Unresolved))
            return Refuse(CalculusStatus.Unevaluated, "A singular point of the integrand could not be classified.", ordinary.Convergence);

        ExpressionNode? poleNode = null;
        if (request.Lower is null && request.Upper is null)
        {
            if (poles.Count > 0) return Refuse(CalculusStatus.Unsupported, "A principal value over the whole line with a pole on it needs both an excision at the pole and a symmetric truncation, which are not combined here.", ordinary.Convergence);
            var radius = Ex.Sym(Epsilon);
            var truncated = Ex.Sub(Ex.Substitute(f, variable, radius), Ex.Substitute(f, variable, Ex.Neg(radius)));
            if (!SampleCheck(f, request.Integrand, variable, [-3.5, -2.1, -0.7, 0.6, 1.9, 3.3], out var whyNot)) return Refuse(CalculusStatus.Unevaluated, whyNot, ordinary.Convergence);
            var normalized = RPoly.TryParse(truncated, Epsilon, out var polynomial) ? polynomial.ToExpression(Epsilon) : CombineLogarithms(truncated);
            var limit = CalculusLimits.Evaluate(LimitRequest.AtInfinity(Ex.SimplifyKeeping(normalized, []), Epsilon, 1));
            if (limit.Outcome != LimitOutcome.Finite || limit.Value is null)
                return Refuse(CalculusStatus.Unevaluated, "The symmetric truncation has no finite limit: " + (limit.Diagnostic ?? limit.Outcome.ToString()), ordinary.Convergence);
            steps.Add(new("principal-value-symmetric-truncation", "The principal value over the whole line is the limit of the integral over [-R, R] as R grows.", truncated, limit.Value));
            return new(CalculusStatus.Exact, request, limit.Value, null, ordinary.Convergence, false, [.. steps], null);
        }

        if (request.Lower is null || request.Upper is null)
            return Refuse(CalculusStatus.Unsupported, "A principal value is defined here for a finite range with one interior pole, or for the whole line.", ordinary.Convergence);
        if (poles.Count != 1)
            return Refuse(CalculusStatus.Unsupported, poles.Count == 0 ? "The integrand has no pole inside the range, so there is nothing to excise." : "More than one pole lies in the range; only a single interior pole is excised.", ordinary.Convergence);

        var pole = poles[0];
        var low = Numeric(request.Lower);
        var high = Numeric(request.Upper);
        var reversed = low > high;
        var lowerBound = reversed ? request.Upper : request.Lower;
        var upperBound = reversed ? request.Lower : request.Upper;
        var (lowValue, highValue) = reversed ? (high, low) : (low, high);
        if (!(pole.Approximation > lowValue && pole.Approximation < highValue))
            return Refuse(CalculusStatus.Unsupported, "The pole is at an end of the range, where the integral is improper but has no principal value.", ordinary.Convergence, pole.Point);
        poleNode = pole.Point;

        var inner = new[] { lowValue + (pole.Approximation - lowValue) * 0.3, lowValue + (pole.Approximation - lowValue) * 0.6, lowValue + (pole.Approximation - lowValue) * 0.9,
            pole.Approximation + (highValue - pole.Approximation) * 0.1, pole.Approximation + (highValue - pole.Approximation) * 0.4, pole.Approximation + (highValue - pole.Approximation) * 0.7 };
        if (!SampleCheck(f, request.Integrand, variable, inner, out var problem))
            return Refuse(CalculusStatus.Unevaluated, "The antiderivative is not valid on both sides of the pole: " + problem, ordinary.Convergence, poleNode);

        var e = Ex.Sym(Epsilon);
        var around = Ex.Sub(Ex.Substitute(f, variable, Ex.Sub(pole.Point, e)), Ex.Substitute(f, variable, Ex.Add(pole.Point, e)));
        var excised = CalculusLimits.Evaluate(LimitRequest.At(Ex.SimplifyKeeping(CombineLogarithms(around), []), Epsilon, Ex.Int(0), LimitDirection.FromRight));
        if (excised.Outcome != LimitOutcome.Finite || excised.Value is null)
            return Refuse(CalculusStatus.Unevaluated, "The symmetric excision has no finite limit, so the principal value does not exist: " + (excised.Diagnostic ?? excised.Outcome.ToString()), ordinary.Convergence, poleNode);
        var ends = Ex.Sub(Ex.Substitute(f, variable, upperBound), Ex.Substitute(f, variable, lowerBound));
        var value = Ex.SimplifyKeeping(Ex.Add(ends, excised.Value), []);
        if (reversed) value = Ex.SimplifyKeeping(Ex.Neg(value), []);
        steps.Add(new("principal-value-symmetric-excision", "The principal value removes the same distance on both sides of the pole and takes the limit of what is left.", around, excised.Value));
        return new(CalculusStatus.Exact, request, value, poleNode, ordinary.Convergence, false, [.. steps], null);
    }

    /// <summary>
    /// Rewrites a sum of rational multiples of logarithms so that terms with the same coefficient size share one logarithm: k ln|a| - k ln|b| becomes k ln|a / b|.
    /// The symmetric excision differences two unbounded logarithms, and only the combined form has a limit the engine can read. Other terms are left alone.
    /// </summary>
    internal static ExpressionNode CombineLogarithms(ExpressionNode expression)
    {
        var terms = new List<(ExpressionNode Node, int Sign)>();
        Flatten(expression, 1, terms);
        var rest = new List<ExpressionNode>();
        var byArgument = new Dictionary<string, (ExpressionNode Argument, Rational Coefficient)>(StringComparer.Ordinal);
        foreach (var (node, sign) in terms)
        {
            if (LogTerm(node) is { } log)
            {
                var key = log.Argument.CanonicalForm;
                var coefficient = sign > 0 ? log.Coefficient : -log.Coefficient;
                byArgument[key] = byArgument.TryGetValue(key, out var existing) ? (existing.Argument, existing.Coefficient + coefficient) : (log.Argument, coefficient);
            }
            else rest.Add(sign > 0 ? node : Ex.Neg(node));
        }
        if (byArgument.Count == 0) return expression;
        var result = new List<ExpressionNode>(rest);
        foreach (var group in byArgument.Values.Where(static v => v.Coefficient != Rational.Zero).GroupBy(static v => v.Coefficient < Rational.Zero ? -v.Coefficient : v.Coefficient))
        {
            ExpressionNode numerator = Ex.Int(1);
            ExpressionNode denominator = Ex.Int(1);
            foreach (var (argument, coefficient) in group)
            {
                if (coefficient > Rational.Zero) numerator = Ex.IsOne(numerator) ? argument : new BinaryExpression("*", numerator, argument);
                else denominator = Ex.IsOne(denominator) ? argument : new BinaryExpression("*", denominator, argument);
            }
            ExpressionNode ratio = Ex.IsOne(denominator) ? numerator : new BinaryExpression("/", numerator, denominator);
            result.Add(new BinaryExpression("*", Ex.Rat(group.Key), new FunctionExpression("ln", [new FunctionExpression("abs", [ratio])])));
        }
        return result.Count == 0 ? Ex.Int(0) : result.Aggregate(Ex.Add);
    }

    private static void Flatten(ExpressionNode node, int sign, List<(ExpressionNode, int)> terms)
    {
        switch (node)
        {
            case BinaryExpression { Operator: "+" } sum: Flatten(sum.Left, sign, terms); Flatten(sum.Right, sign, terms); break;
            case BinaryExpression { Operator: "-" } difference: Flatten(difference.Left, sign, terms); Flatten(difference.Right, -sign, terms); break;
            case UnaryExpression { Operator: "-" } negation: Flatten(negation.Operand, -sign, terms); break;
            default: terms.Add((node, sign)); break;
        }
    }

    private static (Rational Coefficient, ExpressionNode Argument)? LogTerm(ExpressionNode node)
    {
        static ExpressionNode? Inside(ExpressionNode n)
            => n is FunctionExpression { Name: "ln", Arguments.Length: 1 } log ? (log.Arguments[0] is FunctionExpression { Name: "abs", Arguments.Length: 1 } abs ? abs.Arguments[0] : log.Arguments[0]) : null;
        if (Inside(node) is { } direct) return (Rational.One, direct);
        if (node is BinaryExpression { Operator: "*" } product)
        {
            if (Ex.TryRational(product.Left, out var left) && Inside(product.Right) is { } r) return (left, r);
            if (Ex.TryRational(product.Right, out var right) && Inside(product.Left) is { } l) return (right, l);
        }
        return null;
    }

    private static DefiniteIntegralRequest AllowingImproper(this DefiniteIntegralRequest request)
        => request.AllowImproper ? request : new(request.Integrand, request.Variable, request.Lower, request.Upper, true);

    private static double Numeric(ExpressionNode node) => DoubleFunction.TryCompile(node, "\u0001", out var f, out _) ? f(0) : double.NaN;

    private static bool SampleCheck(ExpressionNode antiderivative, ExpressionNode integrand, string variable, IReadOnlyList<double> points, out string why)
    {
        var check = DerivativeVerifier.Verify(antiderivative, integrand, variable, points, 1e-4);
        why = check.Reason ?? "";
        return check.Passed && check.Samples.Length >= points.Count;
    }
}
