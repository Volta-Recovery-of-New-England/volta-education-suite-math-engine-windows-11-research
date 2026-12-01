using VoltaMathEngine.FunctionBehavior;
using VoltaMathEngine.Groebner;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.PolynomialOptimization;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.DifferentialEquations.Nullclines;

/// <summary>
/// A real solution of a zero-dimensional planar system from the Groebner provider: its parameter τ as an exact real algebraic number (a root of one
/// square-free part of the separating polynomial), its intersection multiplicity, and a certified rational box around (x, y).
/// </summary>
internal sealed class PlanarPoint
{
    internal PlanarPoint(SolutionPoint point, ZeroDimensionalAnalysis analysis)
    {
        Point = point;
        Analysis = analysis;
        Tau = point.RationalParameter is { } r ? ExactPoint.Of(r)
            : ExactPoint.Root(Univariate.ToSparse(point.Factor), Univariate.Variable, point.ParameterInterval!.Value.Lo, point.ParameterInterval.Value.Hi);
        X = point.Coordinates[0].Real;
        Y = point.Coordinates[1].Real;
    }

    internal SolutionPoint Point { get; }
    internal ZeroDimensionalAnalysis Analysis { get; }
    internal ExactPoint Tau { get; }
    internal double X { get; }
    internal double Y { get; }
    internal int Multiplicity => Point.Multiplicity;
    internal Rational? RationalCoordinate(int i) => Point.RationalParameter is { } r ? Univariate.Evaluate(Analysis.Coordinates[i], r) : null;

    /// <summary>The box of coordinate i, refined with τ.</summary>
    internal (Rational Lo, Rational Hi) Box(int i)
    {
        if (Point.RationalParameter is { } r) { var v = Univariate.Evaluate(Analysis.Coordinates[i], r); return (v, v); }
        return Univariate.Enclose(Analysis.Coordinates[i], Tau.Bounds.Lower, Tau.Bounds.Upper);
    }

    /// <summary>The exact sign of a polynomial in (x, y) at the point: q(g₁(τ), g₂(τ)) reduced modulo the part of τ, signed at τ.</summary>
    internal int SignOf(SparsePolynomial q, string x, string y)
    {
        if (q.IsZero) return 0;
        var exact = ExactPolynomial.FromExpression(q.ToExpression(), [x, y]);
        var reduced = ZeroDimensional.Compose(exact, Analysis.Coordinates, Point.Factor);
        if (Univariate.Trim(reduced).Length == 0) return 0;
        return Tau.SignOf(Univariate.ToSparse(reduced), Univariate.Variable);
    }

    /// <summary>
    /// Coordinate i as an exact point: the rational value, or the unique root of the square-free <paramref name="projection"/> (the resultant onto that
    /// axis) whose isolating interval meets the box, after refining both until only one does.
    /// </summary>
    internal ExactPoint Coordinate(int i, RPolyRoots projection)
    {
        if (Point.RationalParameter is { } r) return ExactPoint.Of(Univariate.Evaluate(Analysis.Coordinates[i], r));
        for (var step = 0; step < 4000; step++)
        {
            var (lo, hi) = Box(i);
            var meeting = projection.Roots.Where(root => !(root.Bounds.Upper < lo || root.Bounds.Lower > hi)).ToList();
            if (meeting.Count == 1) return meeting[0];
            if (meeting.Count == 0 && step > 64) break;
            Tau.Refine();
            foreach (var root in meeting) root.Refine();
        }
        throw new NullclineRefusal(NullclineCodes.ResourceLimited, "a coordinate could not be matched to a root of the projection within the refinement limit");
    }
}

/// <summary>The real roots of a univariate polynomial as exact points, refined in place when coordinates are matched to them.</summary>
internal sealed class RPolyRoots(IReadOnlyList<ExactPoint> roots)
{
    internal IReadOnlyList<ExactPoint> Roots { get; } = roots;
}

/// <summary>The exact real solutions of f = g = 0 in the plane from the Groebner zero-dimensional solver.</summary>
internal static class ExactPlanarSolver
{
    internal const int Digits = 12;

    /// <summary>
    /// Solves f = g = 0. Returns null when the system has infinitely many solutions (a common curve). The count of non-real solutions, without
    /// multiplicity, is returned alongside.
    /// </summary>
    internal static (List<PlanarPoint> Real, int NonReal, string Record)? Solve(SparsePolynomial f, SparsePolynomial g, string x, string y) => Solve([f, g], x, y);

    internal static (List<PlanarPoint> Real, int NonReal, string Record)? Solve(IReadOnlyList<SparsePolynomial> equations, string x, string y)
    {
        // The real solutions are isolated from an eliminant of about the size of the resultant of the two smallest equations; refuse before the
        // Groebner run when that is already beyond the exact limits.
        var pair = equations.Where(static e => !e.IsZero).OrderBy(static e => e.TotalDegree).Take(2).ToList();
        if (pair.Count == 2 && pair[0].TotalDegree > 0)
        {
            var eliminant = PlanarAlgebra.ResultantIn(pair[0], pair[1], y, x);
            if (!eliminant.IsZero) PlanarAlgebra.CheckRootCost(eliminant);
        }
        var ring = new GbRing(2, MonomialOrder.Grevlex(2), CoefficientField.Rationals);
        var generators = equations.Where(static e => !e.IsZero).Select(e => ring.FromExact(ExactPolynomial.FromExpression(e.ToExpression(), [x, y]))).ToList();
        var budget = new GroebnerBudget(GroebnerLimits.Default with { Seconds = 10 });
        ZeroDimensionalAnalysis analysis;
        try { analysis = ZeroDimensional.Analyze(ring, generators, budget); }
        catch (GroebnerRefusal refusal) when (refusal.Code == GroebnerCodes.PositiveDimension) { return null; }
        catch (GroebnerRefusal refusal) { throw new NullclineRefusal(NullclineCodes.ResourceLimited, $"the Groebner provider stopped: {refusal.Code}: {refusal.Message}"); }
        if (analysis.Empty) return ([], 0, Record(budget));
        var points = ZeroDimensional.Points(analysis, Digits);
        var real = points.Where(static p => p.Real).Select(p => new PlanarPoint(p, analysis)).ToList();
        return (real, points.Count(static p => !p.Real), Record(budget));
    }

    private static string Record(GroebnerBudget budget)
        => $"Groebner basis: {budget.PairsProcessed} S-pairs, largest basis {budget.LargestBasis}, largest degree {budget.LargestDegree}";
}
