using System.Collections.Immutable;
using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Variations;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Optimization.Conic;
using VoltaMathEngine.Optimization.Convex;

namespace VoltaMathEngine.Optimization.Nonlinear;

/// <summary>What the exact Hessian at an exact stationary point says.</summary>
internal enum StationaryKind
{
    /// <summary>No rounding of the iterate is an exact stationary point, or the Hessian there is not rational.</summary>
    Undecided,
    /// <summary>The Hessian is positive definite: a strict local minimum.</summary>
    StrictLocalMinimum,
    /// <summary>The Hessian has a negative direction: not a local minimum.</summary>
    NegativeDirection,
    /// <summary>The Hessian is positive semidefinite and singular: the second-order test cannot decide.</summary>
    SingularSemidefinite,
}

internal sealed record ExactStationaryResult(StationaryKind Kind, ImmutableArray<Rational> Point, Inertia? Inertia, double Distance, string Detail)
{
    internal static ExactStationaryResult None(string detail) => new(StationaryKind.Undecided, [], null, double.NaN, detail);
}

/// <summary>
/// Turns a numerical stationary point into an exact one when the objective allows it. The iterate is rounded to fractions by continued fractions with
/// denominators up to 10, 100 and so on up to 10⁶; a candidate within 10⁻³ · max(1, ‖x‖) of the iterate is substituted into the symbolic gradient, which
/// must simplify to exactly zero in every component. The exact Hessian at that point is then classified by congruence diagonalization, which gives its
/// inertia exactly. Nothing here is numerical: a candidate either passes the exact test or is discarded.
/// </summary>
internal static class ExactStationaryPoint
{
    internal static ExactStationaryResult Check(ExpressionNode f, IReadOnlyList<string> variables, IReadOnlyList<double> x)
    {
        var n = variables.Count;
        ExpressionNode[] gradient;
        try { gradient = [.. variables.Select(v => HessianCertifier.Tidy(VariationalAlgebra.D(f, v)))]; }
        catch (VariationsStop stop) { return ExactStationaryResult.None($"the exact gradient was not formed: {stop.Message}"); }

        var radius = 1e-3 * Math.Max(1, Dense.Norm(x));
        var seen = new HashSet<string>(StringComparer.Ordinal);
        for (var limit = new BigInteger(10); limit <= 1_000_000; limit *= 10)
        {
            var candidate = ConicVerifier.Round(x, limit);
            if (!seen.Add(string.Join(",", candidate))) continue;
            var distance = Math.Sqrt(candidate.Select((r, i) => Math.Pow(ConicSolver.ToDouble(r) - x[i], 2)).Sum());
            if (distance > radius) continue;
            var values = candidate.Select(static r => (ExpressionNode)Ex.Rat(r)).ToArray();
            if (!gradient.All(g => Ex.TryRational(VariationalAlgebra.Simplify(VariationalAlgebra.Substitute(g, variables, values)), out var r) && r == Rational.Zero)) continue;
            return Classify(gradient, variables, candidate, values, distance);
        }
        return ExactStationaryResult.None("no rounding of the point with denominator up to 10⁶ makes the exact gradient zero, so the point stays numerical");
    }

    private static ExactStationaryResult Classify(ExpressionNode[] gradient, IReadOnlyList<string> variables, Rational[] point, ExpressionNode[] values, double distance)
    {
        var n = variables.Count;
        var where = $"({string.Join(", ", point.Select(ConvexText.Number))})";
        var entries = new Rational[n * n];
        try
        {
            for (var i = 0; i < n; i++)
                for (var j = i; j < n; j++)
                {
                    var e = VariationalAlgebra.Simplify(VariationalAlgebra.Substitute(HessianCertifier.Tidy(VariationalAlgebra.D(gradient[i], variables[j])), variables, values));
                    if (!Ex.TryRational(e, out var r))
                        return new(StationaryKind.Undecided, [.. point], null, distance, $"the exact gradient is zero at {where}, but the Hessian entry ({i + 1}, {j + 1}) there is not a rational number");
                    entries[i * n + j] = entries[j * n + i] = r;
                }
        }
        catch (VariationsStop stop) { return new(StationaryKind.Undecided, [.. point], null, distance, $"the exact gradient is zero at {where}, but the exact Hessian was not formed: {stop.Message}"); }

        var h = new ExactMatrix(n, n, entries);
        if (QuadraticForms.Diagonalize(h) is not { } diagonal)
            return new(StationaryKind.Undecided, [.. point], null, distance, $"the exact gradient is zero at {where}, but the Hessian there could not be diagonalized");
        var inertia = diagonal.Inertia;
        var kind = inertia.Negative > 0 ? StationaryKind.NegativeDirection : inertia.Zero > 0 ? StationaryKind.SingularSemidefinite : StationaryKind.StrictLocalMinimum;
        var detail = kind switch
        {
            StationaryKind.StrictLocalMinimum => $"the exact gradient is zero at {where} and the exact Hessian there is positive definite (inertia {inertia}), so the point is a strict local minimum",
            StationaryKind.NegativeDirection => $"the exact gradient is zero at {where}, but the exact Hessian there has {inertia.Negative} negative direction(s) (inertia {inertia}), so the point is not a local minimum",
            _ => $"the exact gradient is zero at {where} and the exact Hessian there is positive semidefinite but singular (inertia {inertia}), so the second-order test does not decide whether it is a minimum",
        };
        return new(kind, [.. point], inertia, distance, detail);
    }
}
