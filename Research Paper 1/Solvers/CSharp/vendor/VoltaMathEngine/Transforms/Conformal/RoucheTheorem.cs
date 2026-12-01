using System.Numerics;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Transforms.Conformal;

/// <summary>The outcome of a Rouché check. <see cref="Zeros"/> is the common number of zeros of f and g inside the contour when the pair is valid.</summary>
internal sealed record RoucheResult(string? Refusal, string Message, int Zeros, ApproximationStatus Status, double WorstRatio, Complex? WorstPoint, string Method)
{
    internal bool IsRefused => Refusal is not null;
}

/// <summary>
/// Rouché's theorem for functions analytic on and inside a contour: if |f − g| &lt; |g| on the contour, f and g have the same number of zeros inside.
/// A polynomial pair whose dominant term g is a monomial on a circle with a real rational centre and radius is checked in exact rational arithmetic
/// by the triangle inequality, which gives an exact proof. Any other pair is checked by sampling the ratio |f − g| / |g| densely, which can show that
/// the inequality fails but proves it only as an estimate.
/// </summary>
internal static class RoucheTheorem
{
    private const int Samples = 4096;
    private const double MinimumMargin = 1e-6;

    /// <summary>
    /// Exact check for a real rational polynomial f (coefficients lowest degree first) on |z − centre| = radius, trying each monomial a_m (z − centre)^m
    /// as g. When Σ_{k≠m} |a_k| r^k &lt; |a_m| r^m, f has exactly m zeros in the disc.
    /// </summary>
    internal static RoucheResult ExactPolynomial(IReadOnlyList<Rational> coefficients, Rational centre, Rational radius)
    {
        if (!(radius > Rational.Zero)) return Refuse("invalid:contour", "The radius must be positive.", "exact");
        var shifted = TaylorShift(coefficients, centre);
        var weights = shifted.Select((a, k) => Abs(a) * Power(radius, k)).ToArray();
        var total = weights.Aggregate(Rational.Zero, (s, w) => s + w);
        for (var m = 0; m < weights.Length; m++)
        {
            if (weights[m] == Rational.Zero) continue;
            var rest = total - weights[m];
            if (rest < weights[m])
                return new(null, $"Exact: on the circle the other terms add up to at most {Text(rest)}, which is less than {Text(weights[m])}, the size of the term {Text(Abs(shifted[m]))}(z - c)^{m}, so f has {m} zero(s) inside.", m, ApproximationStatus.Exact, rest.ToDouble() / ((double)weights[m].Numerator / (double)weights[m].Denominator), null, "exact triangle inequality");
        }
        return Refuse("unsupported:no-dominant-term", "No single term of the polynomial outweighs the sum of the others on this circle, so the triangle inequality gives no exact certificate.", "exact");
    }

    /// <summary>
    /// Exact check of a stated pair of real rational polynomials on |z − centre| = radius when g is a single term b (z − c)^m: if Σ |h_k| r^k &lt; |b| r^m
    /// for h = f − g, then |f − g| &lt; |g| on the circle and f and g both have m zeros inside. Returns null when g is not such a term or the sum is not smaller,
    /// which proves nothing about the pair (the triangle inequality is only sufficient).
    /// </summary>
    internal static RoucheResult? ExactPair(IReadOnlyList<Rational> f, IReadOnlyList<Rational> g, Rational centre, Rational radius)
    {
        if (!(radius > Rational.Zero)) return null;
        var length = Math.Max(f.Count, g.Count);
        Rational At(IReadOnlyList<Rational> p, int i) => i < p.Count ? p[i] : Rational.Zero;
        var h = Enumerable.Range(0, length).Select(i => At(f, i) - At(g, i)).ToArray();
        var gs = TaylorShift(Enumerable.Range(0, length).Select(i => At(g, i)).ToArray(), centre);
        var hs = TaylorShift(h, centre);
        var terms = Enumerable.Range(0, length).Where(i => gs[i] != Rational.Zero).ToArray();
        if (terms.Length != 1) return null;
        var m = terms[0];
        var lhs = hs.Select((a, k) => Abs(a) * Power(radius, k)).Aggregate(Rational.Zero, (s, w) => s + w);
        var rhs = Abs(gs[m]) * Power(radius, m);
        if (!(lhs < rhs)) return null;
        return new(null, $"Exact: g is a single term of size {Text(rhs)} on the circle, and the terms of f - g add up to at most {Text(lhs)}, which is smaller, so f and g both have {m} zero(s) inside.", m,
            ApproximationStatus.Exact, lhs.ToDouble() / (rhs.ToDouble()), null, "exact triangle inequality");
    }

    /// <summary>Checks |f − g| &lt; |g| on the contour by dense sampling with local refinement of the largest ratios, then counts the zeros of g by the phase winding.</summary>
    internal static RoucheResult Numerical(Func<Complex, Complex> f, Func<Complex, Complex> g, Contour contour)
    {
        var worst = 0.0;
        Complex? worstPoint = null;
        var candidates = new List<(double Ratio, int Arc, double S)>();
        for (var a = 0; a < contour.Arcs.Count; a++)
        {
            var arc = contour.Arcs[a];
            var perArc = Math.Max(64, Samples / contour.Arcs.Count);
            for (var k = 0; k <= perArc; k++)
            {
                var s = (double)k / perArc;
                var ratio = Ratio(f, g, arc.Point(s));
                candidates.Add((ratio, a, s));
            }
        }
        foreach (var (ratio, arcIndex, s) in candidates.OrderByDescending(static c => c.Ratio).Take(8))
        {
            var arc = contour.Arcs[arcIndex];
            var (bestS, bestRatio) = Maximise(p => Ratio(f, g, arc.Point(p)), Math.Max(0, s - 2.0 / Samples), Math.Min(1, s + 2.0 / Samples), ratio, s);
            if (bestRatio > worst) { worst = bestRatio; worstPoint = arc.Point(bestS); }
        }
        if (double.IsNaN(worst) || double.IsInfinity(worst) || worst >= 1 - MinimumMargin)
            return Refuse("invalid:rouche-inequality",
                worst >= 1 ? $"|f - g| is at least |g| on the contour (ratio {worst:G6} near {Point(worstPoint)}), so the pair is refused." : $"The largest ratio |f - g| / |g| sampled on the contour is {worst:G10}, too close to 1 to accept without a proof.", "sampling");
        var count = ArgumentPrinciple.ZerosMinusPoles(g, contour, 0);
        if (count.IsRefused) return Refuse(count.Refusal!, count.Message, "sampling");
        return new(null, $"The largest sampled ratio |f - g| / |g| on the {contour.Description} is {worst:G6}, below 1. This is a sample maximum, not a proof. g has {count.ZerosMinusPoles} zero(s) inside, so f has the same number.", count.ZerosMinusPoles,
            ApproximationStatuses.Weakest(ApproximationStatus.Estimate, count.Status), worst, worstPoint, "sampled inequality and phase winding of g");
    }

    private static string Point(Complex? p) => p is { } z ? $"{z.Real:G6}{(z.Imaginary < 0 ? "-" : "+")}{Math.Abs(z.Imaginary):G6}i" : "an unresolved point";

    private static double Ratio(Func<Complex, Complex> f, Func<Complex, Complex> g, Complex z)
    {
        var gv = g(z);
        var fv = f(z);
        var gm = Complex.Abs(gv);
        if (gm == 0 || !double.IsFinite(gm)) return double.PositiveInfinity;
        return Complex.Abs(fv - gv) / gm;
    }

    private static (double S, double Value) Maximise(Func<double, double> h, double lo, double hi, double startValue, double startS)
    {
        var bestS = startS;
        var best = startValue;
        var phi = (Math.Sqrt(5) - 1) / 2;
        double a = lo, b = hi;
        double c = b - phi * (b - a), d = a + phi * (b - a);
        double hc = h(c), hd = h(d);
        for (var k = 0; k < 60; k++)
        {
            if (hc > best) { best = hc; bestS = c; }
            if (hd > best) { best = hd; bestS = d; }
            if (hc < hd) { a = c; c = d; hc = hd; d = a + phi * (b - a); hd = h(d); }
            else { b = d; d = c; hd = hc; c = b - phi * (b - a); hc = h(c); }
        }
        return (bestS, best);
    }

    private static RoucheResult Refuse(string code, string message, string method) => new(code, message, 0, ApproximationStatus.Unverified, double.NaN, null, method);

    private static Rational Abs(Rational r) => r < Rational.Zero ? -r : r;

    private static Rational Power(Rational b, int k)
    {
        var r = Rational.One;
        for (var i = 0; i < k; i++) r *= b;
        return r;
    }

    private static string Text(Rational r) => r.Denominator.IsOne ? r.Numerator.ToString() : $"{r.Numerator}/{r.Denominator}";

    /// <summary>The coefficients of p(z + c), lowest degree first, by repeated synthetic division.</summary>
    internal static Rational[] TaylorShift(IReadOnlyList<Rational> coefficients, Rational c)
    {
        var a = coefficients.ToArray();
        var n = a.Length;
        for (var i = 0; i < n; i++)
            for (var j = n - 2; j >= i; j--) a[j] += c * a[j + 1];
        return a;
    }
}
