using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Calculus;

/// <summary>
/// Checks a candidate antiderivative by differentiating it. A match that holds as an identity is reported as a symbolic identity; a match found only
/// by sampling is reported as a numerical spot check, which is evidence and not proof. A candidate that does not match is rejected.
/// </summary>
internal static class AntiderivativeChecker
{
    private static readonly Rational[] ParameterValues =
    [
        new(3, 2), new(7, 3), new(5, 4), new(11, 5), new(9, 7), new(13, 6), new(17, 8), new(19, 9)
    ];

    internal static AntiderivativeVerification Check(ExpressionNode integrand, ExpressionNode antiderivative, string variable)
    {
        if (antiderivative.TraversePreOrder().Any(static n => n is BoundExpression { BinderKind: "integral" }))
            return AntiderivativeVerification.NotAttempted("The result still contains an unevaluated integral.");
        // d/dx ln|u| = u'/u = d/dx ln(u), so the absolute value is dropped for the symbolic comparison only; the sampled check below keeps it.
        var forDerivative = IntegrationEngine.NormalizeExponentials(IntegrationEngine.DropAbsInLogarithm(antiderivative));
        var derivative = new CalculusDifferentiator().Differentiate(forDerivative, variable, new DerivativeOptions(Simplify: true, MaxNodes: 6000));
        if (derivative.IsExact && derivative.Expression is not null && SymbolicallyEqual(derivative.Expression, integrand, variable))
            return new(true, AntiderivativeVerificationMethod.SymbolicIdentity, null, null);
        return Spot(integrand, antiderivative, variable);
    }

    internal static AntiderivativeVerification Spot(ExpressionNode integrand, ExpressionNode antiderivative, string variable)
    {
        var bindings = ParametersOf(integrand, antiderivative, variable);
        var f = bindings.Aggregate(antiderivative, static (node, pair) => Ex.Substitute(node, pair.Key, Ex.Rat(pair.Value)));
        var g = bindings.Aggregate(integrand, static (node, pair) => Ex.Substitute(node, pair.Key, Ex.Rat(pair.Value)));
        var numerical = DerivativeVerifier.Verify(f, g, variable, SamplePoints());
        return new(numerical.Passed, numerical.Passed ? AntiderivativeVerificationMethod.NumericalSpotCheck : AntiderivativeVerificationMethod.None, numerical,
            numerical.Passed ? "Verified by sampling only: the derivative of the result agrees with the integrand at " + numerical.SamplesUsed + " points, which is evidence and not a proof." : numerical.Reason);
    }

    internal static IReadOnlyList<double> SamplePoints()
    {
        // Dense inside (-1, 1) so functions with a restricted domain still get samples, then spread out; nothing sits near zero where poles are common.
        double[] points =
        [
            -0.86, -0.71, -0.543, -0.397, -0.231, 0.173, 0.291, 0.468, 0.637, 0.791, 0.876,
            -1.31, -2.27, -2.63, -3.41, -4.13, -5.37, -6.9, -8.6, 1.31, 2.27, 2.63, 3.41, 4.13, 5.37, 6.9, 8.6
        ];
        return points;
    }

    private static Dictionary<string, Rational> ParametersOf(ExpressionNode integrand, ExpressionNode antiderivative, string variable)
    {
        var names = Ex.FreeSymbols(integrand).Concat(Ex.FreeSymbols(antiderivative)).Where(n => n != variable).Distinct(StringComparer.Ordinal).Order(StringComparer.Ordinal).ToList();
        var map = new Dictionary<string, Rational>(StringComparer.Ordinal);
        for (var i = 0; i < names.Count; i++) map[names[i]] = ParameterValues[i % ParameterValues.Length] + new Rational(i / ParameterValues.Length, 1);
        return map;
    }

    private static bool BaseEquals(ExpressionNode first, ExpressionNode second, string variable)
        => first.CanonicalForm == second.CanonicalForm
            || (RPoly.TryParse(first, variable, out var p) && RPoly.TryParse(second, variable, out var q) && p.SameAs(q))
            || (FactorForm.IsEulerPower(first) && FactorForm.IsEulerPower(second)
                && SymbolicallyEqual(((BinaryExpression)first).Right, ((BinaryExpression)second).Right, variable));

    internal static bool SymbolicallyEqual(ExpressionNode left, ExpressionNode right, string variable)
    {
        if (left.CanonicalForm == right.CanonicalForm) return true;
        if (RationalFunctionParser.TryParse(left, variable, out var n1, out var d1) && RationalFunctionParser.TryParse(right, variable, out var n2, out var d2))
            return n1.Mul(d2).SameAs(n2.Mul(d1)) && !d1.IsZero && !d2.IsZero;
        var a = FactorForm.Parse(left, variable);
        var b = FactorForm.Parse(right, variable);
        if (a.Coefficient == b.Coefficient && a.Constants.Count == b.Constants.Count && a.Factors.Count == b.Factors.Count)
        {
            var same = a.Factors.All(f => b.Factors.Any(g => g.Exponent == f.Exponent && BaseEquals(f.Base, g.Base, variable)))
                && a.Constants.All(f => b.Constants.Any(g => g.Base.CanonicalForm == f.Base.CanonicalForm && g.Exponent == f.Exponent));
            if (same) return true;
        }
        var difference = Ex.SimplifyKeeping(Ex.Sub(left, right), []);
        return Ex.IsZero(difference);
    }
}
