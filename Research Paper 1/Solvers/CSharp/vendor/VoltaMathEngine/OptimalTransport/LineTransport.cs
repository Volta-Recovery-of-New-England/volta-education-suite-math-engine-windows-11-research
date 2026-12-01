using VoltaMathEngine.Numerics;
using System.Numerics;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.NumericalMethods.Approximation;

namespace VoltaMathEngine.OptimalTransport;

/// <summary>A discrete measure on the real line with exact rational atoms and weights.</summary>
internal sealed record LineMeasure(Rational[] Points, Rational[] Weights)
{
    internal Rational Mass => TransportProblem.Sum(Weights);

    /// <summary>The same measure with atoms sorted and atoms at the same point merged.</summary>
    internal LineMeasure Normalized(out bool merged)
    {
        var groups = Points.Zip(Weights).GroupBy(p => p.First).OrderBy(g => g.Key).ToArray();
        merged = groups.Length < Points.Length;
        return new LineMeasure([.. groups.Select(g => g.Key)], [.. groups.Select(g => TransportProblem.Sum(g.Select(p => p.Second)))]);
    }
}

/// <summary>One piece of the monotone coupling: mass carried from source atom I to target atom J.</summary>
internal sealed record CouplingPiece(int I, int J, Rational Source, Rational Target, Rational Mass);

/// <summary>
/// Optimal transport on the real line. For a convex cost |x − y|^p with p ≥ 1 the monotone (quantile) coupling is optimal, and for discrete
/// measures it is found exactly by merging the breakpoints of the two cumulative weight sequences.
/// </summary>
internal static class LineTransport
{
    /// <summary>The monotone coupling of two measures of equal mass, with atoms indexed in sorted order.</summary>
    internal static List<CouplingPiece> MonotoneCoupling(LineMeasure source, LineMeasure target)
    {
        TransportProblem.CheckMeasures(source.Weights, target.Weights);
        var s = source.Normalized(out _);
        var t = target.Normalized(out _);
        var pieces = new List<CouplingPiece>();
        int i = 0, j = 0;
        var restA = s.Weights[0];
        var restB = t.Weights[0];
        while (i < s.Points.Length && j < t.Points.Length)
        {
            var mass = restA < restB ? restA : restB;
            if (mass > Rational.Zero) pieces.Add(new CouplingPiece(i, j, s.Points[i], t.Points[j], mass));
            restA -= mass;
            restB -= mass;
            if (restA == Rational.Zero) { i++; if (i < s.Points.Length) restA = s.Weights[i]; }
            if (restB == Rational.Zero) { j++; if (j < t.Points.Length) restB = t.Weights[j]; }
        }
        return pieces;
    }

    /// <summary>|d|^p exactly for a whole number p ≥ 1.</summary>
    internal static Rational Power(Rational d, int p)
    {
        var magnitude = d < Rational.Zero ? -d : d;
        var result = Rational.One;
        for (var k = 0; k < p; k++) result *= magnitude;
        return result;
    }

    /// <summary>Σ mass·|x − y|^p over the coupling, exactly, for a whole number p.</summary>
    internal static Rational Cost(IEnumerable<CouplingPiece> coupling, int p)
        => coupling.Aggregate(Rational.Zero, (sum, c) => sum + c.Mass * Power(c.Source - c.Target, p));

    /// <summary>Σ mass·|x − y|^p in floating point, for a real p.</summary>
    internal static double Cost(IEnumerable<CouplingPiece> coupling, double p)
        => coupling.Sum(c => c.Mass.ToDouble() * Math.Pow(Math.Abs((c.Source - c.Target).ToDouble()), p));

    /// <summary>W₁ = ∫ |F − G| dx, the cumulative distribution formula, evaluated exactly on the merged support. An independent route to W₁.</summary>
    internal static Rational CdfW1(LineMeasure first, LineMeasure second) => CdfIntegral(first, second, d => d < Rational.Zero ? -d : d);

    /// <summary>2 ∫ (F − G)² dx, which equals the energy distance on the line, exactly.</summary>
    internal static Rational CdfEnergy(LineMeasure first, LineMeasure second) => CdfIntegral(first, second, d => d * d) * new Rational(2, 1);

    private static Rational CdfIntegral(LineMeasure first, LineMeasure second, Func<Rational, Rational> integrand)
    {
        var points = first.Points.Concat(second.Points).Distinct().OrderBy(x => x).ToArray();
        var total = Rational.Zero;
        Rational fa = Rational.Zero, fb = Rational.Zero;
        for (var k = 0; k + 1 < points.Length; k++)
        {
            for (var i = 0; i < first.Points.Length; i++) if (first.Points[i] == points[k]) fa += first.Weights[i];
            for (var j = 0; j < second.Points.Length; j++) if (second.Points[j] == points[k]) fb += second.Weights[j];
            total += integrand(fa - fb) * (points[k + 1] - points[k]);
        }
        return total;
    }

    /// <summary>Whether the rational has an exact rational p-th root, and the root.</summary>
    internal static bool TryRoot(Rational value, int p, out Rational root)
    {
        root = Rational.Zero;
        if (value < Rational.Zero) return false;
        if (!TryIntegerRoot(value.Numerator, p, out var num) || !TryIntegerRoot(value.Denominator, p, out var den)) return false;
        root = new Rational(num, den);
        return true;
    }

    private static bool TryIntegerRoot(BigInteger value, int p, out BigInteger root)
    {
        root = BigInteger.Zero;
        if (value.IsZero) return true;
        var guess = new BigInteger(Math.Round(Math.Exp(BigInteger.Log(value) / p)));
        for (var candidate = BigInteger.Max(BigInteger.Zero, guess - 2); candidate <= guess + 2; candidate++)
            if (BigInteger.Pow(candidate, p) == value) { root = candidate; return true; }
        return false;
    }

    /// <summary>
    /// W_p^p = ∫₀¹ |Q₁(u) − Q₂(u)|^p du for two quantile functions, by adaptive Gauss–Kronrod quadrature. The nodes avoid the endpoints, where a
    /// quantile function of an unbounded law is infinite. The quantile functions are checked to be nondecreasing on a grid first.
    /// </summary>
    internal static QuadratureResult QuantileIntegral(Func<double, double> q1, Func<double, double> q2, double p)
    {
        const int grid = 400;
        double last1 = double.NegativeInfinity, last2 = double.NegativeInfinity;
        for (var k = 1; k < grid; k++)
        {
            var u = (double)k / grid;
            double v1 = q1(u), v2 = q2(u);
            if (!double.IsFinite(v1) || !double.IsFinite(v2))
                throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, $"A quantile function is not finite at u = {u}.");
            var slack1 = 1e-12 * Math.Max(1, Math.Abs(v1));
            var slack2 = 1e-12 * Math.Max(1, Math.Abs(v2));
            if (v1 < last1 - slack1) throw new TransportRefusal(OptimalTransportCodes.QuantileNotMonotone, $"The first quantile function decreases near u = {u}; a quantile function is nondecreasing on (0, 1).");
            if (v2 < last2 - slack2) throw new TransportRefusal(OptimalTransportCodes.QuantileNotMonotone, $"The second quantile function decreases near u = {u}; a quantile function is nondecreasing on (0, 1).");
            last1 = v1;
            last2 = v2;
        }
        return QuadratureRules.Adaptive(u => Math.Pow(Math.Abs(q1(u) - q2(u)), p), 0, 1, relativeTolerance: 1e-10, absoluteTolerance: 1e-14);
    }

    /// <summary>
    /// The integral of h(u) = |Q₁(u) − Q₂(u)|^p over (0, 1) is finite only if u·h(u) → 0 at 0 and (1 − u)·h(u) → 0 at 1 (h is monotone near each
    /// end). This compares the end weights at distances 2⁻²⁰ and 2⁻⁴⁰ from each end: a tail like 1/u, where the p-th moment is infinite, keeps
    /// the weight constant or growing, while any finite-moment tail of the usual kinds (polynomial of order below 1/p, logarithmic, Gaussian)
    /// shrinks it. Weights that fail to halve across twenty dyadic steps are refused as an infinite moment. The test is a criterion on samples,
    /// not a proof, and a tail that decays more slowly than u^0.05 is refused although its integral is finite.
    /// </summary>
    internal static void CheckTails(Func<double, double> q1, Func<double, double> q2, double p)
    {
        double Weight(double u, double distance) => distance * Math.Pow(Math.Abs(q1(u) - q2(u)), p);
        foreach (var (name, near, far) in new[]
        {
            ("0", Weight(Math.Pow(2, -20), Math.Pow(2, -20)), Weight(Math.Pow(2, -40), Math.Pow(2, -40))),
            ("1", Weight(1 - Math.Pow(2, -20), Math.Pow(2, -20)), Weight(1 - Math.Pow(2, -40), Math.Pow(2, -40))),
        })
        {
            if (!double.IsFinite(far) || (far > 1e-300 && far >= 0.5 * near))
                throw new TransportRefusal(OptimalTransportCodes.MomentInfinite, $"Near u = {name} the weight distance·|Q₁(u) − Q₂(u)|^p is {near:G6} at distance 2⁻²⁰ and {far:G6} at distance 2⁻⁴⁰; it does not shrink, so the p-th moment of the difference appears to be infinite and W_p is not finite.");
        }
    }
}
