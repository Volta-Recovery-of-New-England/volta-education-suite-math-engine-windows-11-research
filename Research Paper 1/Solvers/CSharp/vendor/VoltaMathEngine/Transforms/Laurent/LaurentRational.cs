using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Transforms.Laurent;

/// <summary>The outcome of an exact expansion: a series, or a refusal whose text starts with its machine code, or a request to use the sampled route.</summary>
internal sealed record LaurentOutcome(LaurentSeries? Series, string? Refusal, bool UseSampling = false)
{
    internal static LaurentOutcome Refused(string text) => new(null, text);
    internal static LaurentOutcome Sampled(string why) => new(null, why, true);
}

/// <summary>
/// The exact Laurent expansion of a rational function with rational coefficients about a Gaussian-rational centre, in the annulus that contains a given rational
/// radius. Each irreducible factor of the denominator lies wholly inside or wholly outside that circle, decided exactly by the Schur–Cohn count, so the
/// denominator splits as Q = lead·Q_in·Q_out with rational coefficients. A Bezout identity U·Q_out + V·Q_in = 1 then separates f into a polynomial, a part
/// A/Q_in that expands in powers of 1/(z − z₀), and a part B/Q_out that expands in powers of z − z₀. All of it is rational arithmetic. A factor with zeros on
/// both sides of the circle has algebraic coefficients, so the exact route does not apply and the caller uses the sampled route instead.
/// </summary>
internal static class LaurentRational
{
    internal const int MaxOrder = 400;

    internal static LaurentOutcome Expand(RPoly numerator, RPoly denominator, ComplexRational centre, Rational? radius, int order, bool innermost = false)
    {
        if (denominator.IsZero) return LaurentOutcome.Refused("unsupported:zero-denominator");
        if (order < 0 || order > MaxOrder) return LaurentOutcome.Refused($"resource-limited:order-above-{MaxOrder}");
        if (numerator.IsZero) return LaurentOutcome.Refused("unsupported:zero-function");
        var gcd = RPoly.Gcd(numerator, denominator);
        if (gcd.Degree >= 1) { numerator = numerator.DivRem(gcd).Quotient; denominator = denominator.DivRem(gcd).Quotient; }
        var centreD = ComplexPoly.ToComplex(centre);

        var factorization = PolynomialFactoring.Factor(denominator);
        var factors = factorization.Factors.Concat(factorization.Unfactored).ToList();

        Rational rho;
        if (radius is { } given)
        {
            if (given <= Rational.Zero) return LaurentOutcome.Refused("invalid:annulus-radius-not-positive");
            rho = given;
        }
        else
        {
            var chosen = DefaultRadius(factors, centreD, innermost);
            if (chosen is null) return LaurentOutcome.Refused("unverified:root-moduli-not-separated (the roots of the denominator could not be located)");
            rho = chosen.Value;
        }

        var inside = new List<PolyFactor>();
        var outside = new List<PolyFactor>();
        foreach (var factor in factors)
        {
            var shifted = ComplexPoly.FromReal(factor.Poly).Compose(centre, rho);
            var count = SchurCohn.CountInsideUnitDisk(shifted);
            if (count is null)
            {
                if (SomeRootNearCircle(factor.Poly, centreD, ComplexPoly.Approx(rho))) return LaurentOutcome.Refused($"invalid:annulus-contains-singularity (a pole lies on or very near |z − z₀| = {rho})");
                return LaurentOutcome.Sampled("The exact count of zeros inside the circle was undecided for a denominator factor.");
            }
            if (count == 0) outside.Add(factor);
            else if (count == factor.Poly.Degree) inside.Add(factor);
            else return LaurentOutcome.Sampled($"A denominator factor of degree {factor.Poly.Degree} has zeros on both sides of |z − z₀| = {rho}, so its Laurent coefficients are algebraic numbers.");
        }

        RPoly Product(List<PolyFactor> list)
        {
            var p = RPoly.One;
            foreach (var f in list) p = p.Mul(f.Poly.Pow(f.Multiplicity));
            return p;
        }
        var qIn = Product(inside);
        var qOut = Product(outside).Scale(factorization.Lead);

        // f = polynomial + A/Qin + B/Qout.
        RPoly polynomialPart, a, b;
        if (qIn.Degree == 0)
        {
            (polynomialPart, b) = numerator.DivRem(qOut);
            a = RPoly.Zero;
        }
        else if (qOut.Degree == 0)
        {
            (polynomialPart, a) = numerator.DivRem(qIn);
            polynomialPart = polynomialPart.Scale(Rational.One / qOut[0]);
            a = a.Scale(Rational.One / qOut[0]);
            b = RPoly.Zero;
        }
        else
        {
            var (u, v) = Bezout(qOut, qIn);
            var (q1, r1) = numerator.Mul(u).DivRem(qIn);
            var (q2, r2) = numerator.Mul(v).DivRem(qOut);
            polynomialPart = q1.Add(q2);
            a = r1;
            b = r2;
        }

        var low = -order;
        var values = new ComplexRational[2 * order + 1];
        Array.Fill(values, ComplexRational.Zero);
        void Add(int n, ComplexRational c) { if (n >= low && n <= order) values[n - low] += c; }

        var polyU = ComplexPoly.FromReal(polynomialPart).Compose(centre, Rational.One);
        for (var k = 0; k <= Math.Min(polyU.Degree, order); k++) Add(k, polyU[k]);

        if (!b.IsZero)
        {
            var bu = ComplexPoly.FromReal(b).Compose(centre, Rational.One);
            var qu = ComplexPoly.FromReal(qOut).Compose(centre, Rational.One);
            var series = GaussianSeries.Divide(bu.Coefficients, qu.Coefficients, order + 1);
            for (var k = 0; k <= order; k++) Add(k, series[k]);
        }
        if (!a.IsZero)
        {
            var au = ComplexPoly.FromReal(a).Compose(centre, Rational.One);
            var qinU = ComplexPoly.FromReal(qIn).Compose(centre, Rational.One);
            int e = au.Degree, d = qinU.Degree;
            var ar = Enumerable.Range(0, e + 1).Select(j => au[e - j]).ToArray();
            var qr = Enumerable.Range(0, d + 1).Select(j => qinU[d - j]).ToArray();
            var leading = d - e;
            var terms = order - leading + 1;
            if (terms > 0)
            {
                var series = GaussianSeries.Divide(ar, qr, terms);
                for (var j = 0; j < terms; j++) Add(-leading - j, series[j]);
            }
        }

        var inner = qIn.Degree == 0 ? Radius.Zero : MaxModulus(inside, centre, centreD);
        var outer = qOut.Degree == 0 ? Radius.Infinity : MinModulus(outside, centre, centreD);
        var doubles = values.Select(ComplexPoly.ToComplex).ToArray();
        var series0 = new LaurentSeries(centreD, centre, inner, outer, low, order, doubles, values, ApproximationStatus.Exact, "exact-rational-bezout");
        series0.Notes.Add($"The expansion is valid in {inner} < |z − z₀| < {outer}; the circle |z − z₀| = {rho} lies inside it.");
        if (!inner.IsExact || !outer.IsExact) series0.Notes.Add("An annulus endpoint is an irrational modulus, reported as a numerical figure; the coefficients themselves are exact.");
        series0.Class = ClassifyAtCentre(a, qIn, b, centre, inner);
        return new(series0, null);
    }

    /// <summary>Classification from the exact principal part, available when the annulus reaches the centre (inner radius 0).</summary>
    private static SingularityClass? ClassifyAtCentre(RPoly a, RPoly qIn, RPoly b, ComplexRational centre, Radius inner)
    {
        if (inner.Value != 0) return null;
        if (qIn.Degree == 0 || a.IsZero) return new(SingularityKind.Regular, 0, ApproximationStatus.Exact, "No negative powers in the exact Laurent series.");
        var au = ComplexPoly.FromReal(a).Compose(centre, Rational.One);
        var d = qIn.Degree;
        // Qin is a power of (z − z₀) times a constant, so A/Qin = Σ a_k u^(k−d).
        var top = Enumerable.Range(0, au.Degree + 1).Where(k => au[k] != ComplexRational.Zero).Min();
        var order = d - top;
        return order > 0 ? new(SingularityKind.Pole, order, ApproximationStatus.Exact, "Finitely many negative powers in the exact Laurent series.")
            : new(SingularityKind.Regular, 0, ApproximationStatus.Exact, "No negative powers in the exact Laurent series.");
    }

    private static (RPoly U, RPoly V) Bezout(RPoly a, RPoly b)
    {
        RPoly r0 = a, r1 = b, s0 = RPoly.One, s1 = RPoly.Zero, t0 = RPoly.Zero, t1 = RPoly.One;
        while (!r1.IsZero)
        {
            var (q, r) = r0.DivRem(r1);
            (r0, r1) = (r1, r);
            (s0, s1) = (s1, s0.Sub(q.Mul(s1)));
            (t0, t1) = (t1, t0.Sub(q.Mul(t1)));
        }
        if (r0.Degree != 0) throw new InvalidOperationException("The two parts of the denominator share a factor.");
        var scale = Rational.One / r0[0];
        return (s0.Scale(scale), t0.Scale(scale));
    }

    private static IEnumerable<(double Modulus, Rational? Square)> Moduli(PolyFactor factor, ComplexRational centre, Complex centreD)
    {
        var p = factor.Poly;
        if (p.Degree == 1)
        {
            var root = new ComplexRational(-p[0] / p[1], Rational.Zero);
            var difference = root - centre;
            yield return (Math.Sqrt(ToDouble(difference.NormSquared)), difference.NormSquared);
            yield break;
        }
        if (p.Degree == 2 && centre.Im == Rational.Zero)
        {
            var discriminant = p[1] * p[1] - new Rational(4, 1) * p[2] * p[0];
            if (discriminant < Rational.Zero)
            {
                var re = -p[1] / (new Rational(2, 1) * p[2]) - centre.Re;
                var square = re * re + (-discriminant) / (new Rational(4, 1) * p[2] * p[2]);
                var m = Math.Sqrt(ToDouble(square));
                yield return (m, square);
                yield return (m, square);
                yield break;
            }
        }
        var roots = PolynomialRootFinder.Roots(p.Coefficients.Select(ToDouble).ToArray()) ?? [];
        foreach (var r in roots) yield return ((r - centreD).Magnitude, null);
    }

    private static double ToDouble(Rational r) => ComplexPoly.Approx(r);

    private static Radius MaxModulus(List<PolyFactor> factors, ComplexRational centre, Complex centreD)
    {
        var all = factors.SelectMany(f => Moduli(f, centre, centreD)).ToList();
        var best = all.OrderByDescending(m => m.Modulus).First();
        var allExact = all.All(m => m.Square is not null);
        return allExact ? new(best.Modulus, all.Where(m => m.Square is not null).MaxBy(m => m.Square!.Value)!.Square) : new(best.Modulus, null);
    }

    private static Radius MinModulus(List<PolyFactor> factors, ComplexRational centre, Complex centreD)
    {
        var all = factors.SelectMany(f => Moduli(f, centre, centreD)).ToList();
        var best = all.OrderBy(m => m.Modulus).First();
        return all.All(m => m.Square is not null) ? new(best.Modulus, all.MinBy(m => m.Square!.Value)!.Square) : new(best.Modulus, null);
    }

    private static bool SomeRootNearCircle(RPoly factor, Complex centre, double radius)
    {
        var roots = PolynomialRootFinder.Roots(factor.Coefficients.Select(ToDouble).ToArray());
        if (roots is null) return true;
        return roots.Any(r => Math.Abs((r - centre).Magnitude - radius) <= 1e-7 * Math.Max(1, radius));
    }

    /// <summary>
    /// A radius in the gap between the sorted root moduli that contains the unit circle, or the nearest gap to it, as a rational. The gap is chosen with
    /// floating-point moduli; the choice is then verified exactly by the zero counts, so a wrong guess is refused or sampled and never silently used.
    /// </summary>
    internal static Rational? DefaultRadius(IReadOnlyList<PolyFactor> factors, Complex centre, bool innermost = false)
    {
        var moduli = new List<double>();
        foreach (var f in factors)
        {
            var roots = PolynomialRootFinder.Roots(f.Poly.Coefficients.Select(ToDouble).ToArray());
            if (roots is null) return null;
            moduli.AddRange(roots.Select(r => (r - centre).Magnitude));
        }
        moduli.Sort();
        var distinct = new List<double>();
        foreach (var m in moduli) if (distinct.Count == 0 || m - distinct[^1] > 1e-9 * Math.Max(1, m)) distinct.Add(m);
        var edges = new List<double> { 0 };
        edges.AddRange(distinct.Where(m => m > 1e-12));
        var gaps = new List<(double Lo, double Hi)>();
        for (var i = 0; i < edges.Count; i++) gaps.Add((edges[i], i + 1 < edges.Count ? edges[i + 1] : double.PositiveInfinity));
        if (innermost) return Nearby(double.IsInfinity(gaps[0].Hi) ? 1 : gaps[0].Hi / 2);
        if (gaps.Any(g => g.Lo < 1 && 1 < g.Hi)) return Rational.One;
        var chosen = gaps.OrderBy(g => g.Hi <= 1 ? 1 - g.Hi : g.Lo - 1).First();
        var target = double.IsInfinity(chosen.Hi) ? Math.Max(chosen.Lo * 2, chosen.Lo + 1) : (chosen.Lo + chosen.Hi) / 2;
        return Nearby(target);
    }

    private static Rational Nearby(double value)
    {
        const long scale = 1_000_000;
        return new Rational((long)Math.Round(value * scale), scale);
    }
}
