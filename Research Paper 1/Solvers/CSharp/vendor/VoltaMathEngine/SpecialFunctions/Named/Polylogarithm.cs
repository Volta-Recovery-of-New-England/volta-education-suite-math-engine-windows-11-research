using System.Numerics;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.SpecialFunctions.Hypergeometric;

namespace VoltaMathEngine.SpecialFunctions.Named;

/// <summary>
/// The polylogarithm Li_s(z) = Σ z^k / k^s for complex order s and complex argument z, continued analytically to the plane cut along [1, ∞).
/// For real z &gt; 1 the value depends on the side of the cut, Li_s(x ± i0), and a side is required.
/// Every route forms its terms through their logarithms and reports a relative error from its own rounding, cancellation and truncation, and the most
/// accurate route is kept:
/// the defining series for |z| &lt; 1, with a bound on the rest once the terms fall for good;
/// the expansion about z = 1, Li_s(e^μ) = Γ(1−s)(−μ)^(s−1) + Σ ζ(s−k) μ^k/k! (DLMF 25.12.12, and its logarithmic form 25.12.13 at a positive integer s), for |μ| ≤ 4.5;
/// the lattice sum Li_s(e^μ) = Γ(1−s) Σ_k (2πik − μ)^(s−1) (Jonquière's formula), with its two tails summed as Hurwitz zeta functions so that it holds for every s
/// that is not a positive integer;
/// the inversion formula Li_s(z) + e^(iπs) Li_s(1/z) = (2πi)^s/Γ(s) ζ(1−s, 1/2 + ln(−z)/(2πi)) for |z| &gt; 1;
/// for |z| &gt; 1 and Re s &gt; 0, the series cut where its terms are smallest, with Lindelöf's integral bounding what is left;
/// and Li_s(z) = Σ_(k≤K) z^k/k^s + (1/Γ(s)) ∫ t^(s−1) e^(K(μ−t))/(e^(t−μ) − 1) dt for Re s ≥ 1/2, |z| ≥ 1, on a ray through the saddle of the integrand,
/// with the residues of the poles the ray passes, summed by the trapezoidal rule in ln t.
/// A non-positive integer order gives a rational function of z with no cut, and Li_(−n)(z) = (−1)^(n+1) Li_(−n)(1/z) moves |z| &gt; 1 inside the unit circle.
/// A value outside the double range is refused as resource-limited:overflow or resource-limited:underflow.
/// </summary>
public static class Polylogarithm
{
    private const string Convention = "Convention: Li_s(z) = sum of z^k/k^s for |z| < 1, continued to the plane cut along [1, infinity); on the cut Li_s(x +- i0) takes the limit from the stated side.";

    private const double Epsilon = 2.220446049250313e-16;

    private const double LogMax = 709.782712893384;

    private const double LogMinNormal = -708.3964185322641;

    private const int MaxSeriesTerms = 400_000;

    private const long MaxLatticeTerms = 2_000_000;

    private static readonly double LogTwoPi = Math.Log(2 * Math.PI);

    /// <summary>Li_s(z). A real z above 1 lies on the cut and needs <paramref name="side"/>.</summary>
    public static NamedValue Li(Complex s, Complex z, CutSide side = CutSide.None)
    {
        if (!double.IsFinite(s.Real) || !double.IsFinite(s.Imaginary) || !double.IsFinite(z.Real) || !double.IsFinite(z.Imaginary))
            return NamedValue.Refuse("domain:outside-supported", "The order and argument must be finite.");
        if (z == Complex.Zero) return NamedValue.Ok(0, ApproximationStatus.Exact, Convention, "Li_s(0) = 0.");
        if (s.Imaginary == 0 && s.Real <= 0 && Math.Floor(s.Real) == s.Real)
        {
            if (z == Complex.One) return NamedValue.Refuse("pole", "Li_s(1) diverges for Re s <= 1.");
            var n = -s.Real;
            const string rational = "Method: rational function of z for a non-positive integer order; it has no cut.";
            if (n == 0) return NamedValue.Ok(z / (1 - z), ApproximationStatus.Numerical, Convention, ApproximationStatuses.StatusLine(ApproximationStatus.Numerical), "Method: Li_0(z) = z/(1 - z).");
            if (z == -Complex.One && Math.IEEERemainder(n, 2) == 0)
                return NamedValue.Ok(0, ApproximationStatus.Exact, Convention, "Method: Li_(-n)(-1) = -eta(-n) = 0 for an even n >= 2.");
            return Finish(NegativeInteger(n, z), [Convention], rational);
        }
        var onCut = z.Imaginary == 0 && z.Real > 1;
        if (onCut && side == CutSide.None)
            return NamedValue.Refuse("ambiguous:branch-cut-side", $"Li_s({z.Real:R}) lies on the branch cut [1, infinity); give the side, above (+0i) or below (-0i).");
        var sign = onCut ? (side == CutSide.Above ? 1 : -1) : 0;
        var notes = new List<string> { Convention };
        if (onCut) notes.Add($"Side: limit from {(sign > 0 ? "above (Im z -> 0+)" : "below (Im z -> 0-)")}.");

        if (z == Complex.One)
        {
            if (s.Real > 1) return Finish(Zeta(s), notes, "Method: Li_s(1) = zeta(s).");
            return NamedValue.Refuse("pole", "Li_s(1) diverges for Re s <= 1.");
        }
        if (s == Complex.One && Complex.Abs(z) > 0.5)
        {
            // For z = x ± i0 with x > 1, 1 − z is negative real with the opposite sign of imaginary part.
            var logOneMinusZ = onCut ? new Complex(Math.Log(z.Real - 1), sign > 0 ? -Math.PI : Math.PI) : ComplexLog.Log(1 - z);
            return NamedValue.Ok(-logOneMinusZ, ApproximationStatus.Numerical, [.. notes, ApproximationStatuses.StatusLine(ApproximationStatus.Numerical), "Method: Li_1(z) = -ln(1 - z)."]);
        }
        return Finish(General(s, z, sign), notes, null);
    }

    private static NamedValue Finish(Part? result, List<string> notes, string? method)
    {
        if (result is not { } p || !p.Usable || p.Relative >= 0.5)
            return NamedValue.Refuse("resource-limited", "No method for Li_s(z) reached a usable accuracy at these arguments.");
        if (p.Mantissa != Complex.Zero)
        {
            var logAbs = p.LogAbs;
            if (logAbs > LogMax) return NamedValue.Refuse("resource-limited:overflow", $"|Li_s(z)| is about e^{logAbs:G6}, beyond the largest double.");
            if (logAbs < LogMinNormal) return NamedValue.Refuse("resource-limited:underflow", $"|Li_s(z)| is about e^{logAbs:G6}, below the smallest normal double, where it would lose its relative accuracy.");
        }
        if (p.Relative > 1e-3)
            return NamedValue.Refuse("resource-limited", $"The most accurate method for Li_s(z) here carries a relative error of about {p.Relative:0.#e+0}.");
        var value = p.Mantissa == Complex.Zero ? Complex.Zero : p.Mantissa / Complex.Abs(p.Mantissa) * Math.Exp(p.LogAbs);
        var status = p.Relative <= 1e-10 ? ApproximationStatus.Numerical : ApproximationStatus.Estimate;
        var all = new List<string>(notes) { ApproximationStatuses.StatusLine(status), method ?? "Method: " + p.Method + "." };
        if (status == ApproximationStatus.Estimate) all.Add($"Rounding-error estimate: about {p.Relative:0.#e+0} relative, from cancellation among the terms.");
        return NamedValue.Ok(value, status, [.. all]);
    }

    // ---- choosing a route ---------------------------------------------------------------------------------------------------------------

    /// <summary>The most accurate route for Li_s(z), s not a non-positive integer, z not 0 or 1.</summary>
    private static Part? General(Complex s, Complex z, int sign)
    {
        var mu = z.Imaginary == 0 && z.Real > 1 ? new Complex(Math.Log(z.Real), 0) : ComplexLog.Log(z);
        Part? best = null;
        bool Need() => best is null || best.Value.Relative > 1e-15;
        void Consider(Part? candidate)
        {
            if (candidate is { } c && c.Usable && (best is null || c.Relative < best.Value.Relative)) best = c;
        }
        var r = Complex.Abs(z);
        if (r <= 1) Consider(Direct(s, mu));
        if (Need()) Consider(NearOne(s, mu, sign));
        if (r > 1 && Need()) Consider(Truncated(s, z, mu, sign));
        if (Need()) Consider(Lattice(s, mu, sign));
        if (r > 1 && Need()) Consider(Inversion(s, z, sign));
        if (r >= 1 && Need()) Consider(Integral(s, mu, sign));
        return best;
    }

    /// <summary>Li_(−n)(z) for an integer n ≥ 1.</summary>
    private static Part? NegativeInteger(double n, Complex z)
    {
        if (Complex.Abs(z) > 1)
        {
            // Li_(−n)(z) = (−1)^(n+1) Li_(−n)(1/z), the inversion formula with 1/Γ(−n) = 0.
            var inner = NegativeInteger(n, ComplexLog.Reciprocal(z));
            if (inner is not { } v) return null;
            var odd = Math.IEEERemainder(n, 2) != 0;
            return v with { Mantissa = odd ? v.Mantissa : -v.Mantissa, Relative = v.Relative + Epsilon, Method = v.Method + ", with Li_(-n)(z) = (-1)^(n+1) Li_(-n)(1/z)" };
        }
        var s = new Complex(-n, 0);
        var mu = ComplexLog.Log(z);
        Part? best = null;
        void Consider(Part? candidate)
        {
            if (candidate is { } c && c.Usable && (best is null || c.Relative < best.Value.Relative)) best = c;
        }
        if (Complex.Abs(z) < 1) Consider(Direct(s, mu));
        if (n <= 150) Consider(Stirling((int)n, z));
        if (best is null || best.Value.Relative > 1e-15) Consider(NearOne(s, mu, 0));
        if (best is null || best.Value.Relative > 1e-15) Consider(Lattice(s, mu, 0));
        return best;
    }

    // ---- routes -------------------------------------------------------------------------------------------------------------------------

    /// <summary>The defining series Σ e^(kμ − s ln k), with a bound on the rest once the terms fall for good; null when it does not settle.</summary>
    private static Part? Direct(Complex s, Complex mu)
    {
        var re = mu.Real;
        if (re > 1e-14) return null;
        var unit = re > -1e-14; // |z| = 1 to rounding
        if (unit && s.Real <= 1) return null;
        var sum = new LogSum();
        var absMu = Complex.Abs(mu);
        var absS = Complex.Abs(s);
        for (var k = 1; k <= MaxSeriesTerms; k++)
        {
            var lnk = Math.Log(k);
            var log = k * mu - s * lnk;
            sum.Add(log, Epsilon * (k * absMu + absS * lnk + 2));
            var size = sum.Scaled(log.Real);
            // The ratio of the next term to this one is |z| (k/(k+1))^σ, at most |z| for σ ≥ 0 and falling with k for σ < 0, so it bounds every later ratio.
            var tail = double.PositiveInfinity;
            if (!unit)
            {
                var ratio = Math.Exp(re + Math.Max(0, -s.Real) * Math.Log(1 + 1.0 / k));
                if (ratio < 1) tail = size * ratio / (1 - ratio);
            }
            if (s.Real > 1)
            {
                // Σ_(j>k) |z|^j j^(−σ) ≤ k^(1−σ)/(σ−1) e^(j Re μ), with e^(j Re μ) ≤ 1.01 for every j this loop reaches.
                tail = Math.Min(tail, 1.01 * size * k / (s.Real - 1) * Math.Exp(-k * Math.Min(re, 0)));
            }
            if (tail <= 1e-17 * sum.Magnitude) return sum.ToPart("defining series", tail);
        }
        return null;
    }

    /// <summary>Li_(−n)(z) = Σ_(k=0..n) k! S(n+1, k+1) (z/(1−z))^(k+1), with S the Stirling numbers of the second kind, for |z| ≤ 1 and n ≤ 150.</summary>
    private static Part? Stirling(int n, Complex z)
    {
        var u = z / (1 - z);
        var row = new double[n + 2];
        row[0] = 1; // S(0, 0)
        for (var m = 1; m <= n + 1; m++)
        {
            for (var j = m; j >= 1; j--) row[j] = j * row[j] + row[j - 1];
            row[0] = 0;
        }
        var sum = Complex.Zero;
        var abs = 0.0;
        var factorial = 1.0;
        var power = u;
        for (var k = 0; k <= n; k++)
        {
            if (k > 0) factorial *= k;
            var term = factorial * row[k + 1] * power;
            sum += term;
            abs += Complex.Abs(term);
            power *= u;
        }
        if (!Complex.IsFinite(sum) || sum == Complex.Zero) return null;
        // Each term carries the rounding of the n products that formed it, and of u.
        var relative = (2 * n + 4) * Epsilon * abs / Complex.Abs(sum);
        return new Part(sum, 0, relative, "rational function from the Stirling numbers of the second kind");
    }

    /// <summary>
    /// DLMF 25.12.12: Li_s(e^μ) = Γ(1−s)(−μ)^(s−1) + Σ ζ(s−k) μ^k/k!, and at a positive integer s = n, DLMF 25.12.13, where the term k = n − 1 and the
    /// gamma term combine into μ^(n−1)/(n−1)! (H_(n−1) − ln(−μ)). The series converges for |μ| &lt; 2π; it is used for |μ| ≤ 4.5 and |s| ≤ 300.
    /// </summary>
    private static Part? NearOne(Complex s, Complex mu, int sign)
    {
        var absMu = Complex.Abs(mu);
        var absS = Complex.Abs(s);
        if (absMu > 4.5 || absS > 300 || mu == Complex.Zero) return null;
        // ln(−μ): principal, except that for μ real and positive the side of the cut gives −iπ above and +iπ below.
        var lnMinusMu = mu.Imaginary == 0 && mu.Real > 0 ? new Complex(Math.Log(mu.Real), sign >= 0 ? -Math.PI : Math.PI) : Complex.Log(-mu);
        var lnMu = Complex.Log(mu);
        var integer = HypergeometricGamma.IsInteger(s) && s.Real >= 1;
        var n = integer ? (int)s.Real : -1;
        var sum = new LogSum();
        var previous = double.PositiveInfinity;
        var limit = (int)(Math.Max(0, s.Real) + 4 * absS + 400);
        var settled = false;
        var tail = 0.0;
        for (var k = 0; k <= limit; k++)
        {
            var size = 0.0;
            if (k != n - 1)
            {
                var zeta = Zeta(s - k);
                if (zeta is not { } zv || !double.IsFinite(zv.Relative)) return null;
                if (zv.Mantissa != Complex.Zero)
                {
                    var logFactorial = HypergeometricGamma.LogGamma(k + 1).Real;
                    var log = new Complex(zv.Log, 0) + Complex.Log(zv.Mantissa) + k * lnMu - logFactorial;
                    sum.Add(log, zv.Relative + Epsilon * (k * Complex.Abs(lnMu) + logFactorial + 4));
                    size = sum.Scaled(log.Real);
                }
            }
            // Beyond k ≈ |s| the terms shrink by about |μ| |k + 1 − s| / (2π (k + 1)) per step; ζ(s − k) can vanish, so two terms are looked at.
            var ratio = absMu * (k + 1 + absS) / (2 * Math.PI * (k + 1));
            if (k > Math.Max(0, s.Real) + 2 && ratio < 0.95)
            {
                tail = (size + previous) * ratio / (1 - ratio);
                if (tail <= 1e-17 * sum.Magnitude) { settled = true; break; }
            }
            previous = size;
        }
        if (!settled) return null;
        if (integer)
        {
            var harmonic = 0.0;
            for (var j = 1; j < n; j++) harmonic += 1.0 / j;
            var logPower = (n - 1) * lnMu - HypergeometricGamma.LogGamma(n).Real;
            var bracket = harmonic - lnMinusMu;
            sum.Add(logPower + Complex.Log(bracket), Epsilon * (Complex.Abs(logPower) + (harmonic + Complex.Abs(lnMinusMu)) / Complex.Abs(bracket) + 4));
            return sum.ToPart("expansion about z = 1 (DLMF 25.12.13)", tail);
        }
        var logGamma = HypergeometricGamma.LogGamma(1 - s);
        var singular = logGamma + (s - 1) * lnMinusMu;
        sum.Add(singular, Epsilon * (8 * Complex.Abs(logGamma) + Complex.Abs((s - 1) * lnMinusMu) + 8));
        return sum.ToPart("expansion about z = 1 (DLMF 25.12.12)", tail);
    }

    /// <summary>
    /// Li_s(e^μ) = Γ(1−s) Σ_k (2πik − μ)^(s−1) over all integers k. The terms |k| ≤ K are summed; the rest is bounded when Re s &lt; 0 and small enough,
    /// and otherwise summed as (2πi)^(s−1) ζ(1−s, K+1 + iμ/(2π)) + (−2πi)^(s−1) ζ(1−s, K+1 − iμ/(2π)), which continues the sum to every s that is not a
    /// positive integer.
    /// </summary>
    private static Part? Lattice(Complex s, Complex mu, int sign)
    {
        if (HypergeometricGamma.IsInteger(s) && s.Real >= 1) return null;
        var logGamma = HypergeometricGamma.LogGamma(1 - s);
        var sm1 = s - 1;
        var absSm1 = Complex.Abs(sm1);
        var absMu = Complex.Abs(mu);
        var gammaError = 8 * Epsilon * (Complex.Abs(logGamma) + 1);
        var sum = new LogSum();
        void Term(Complex lnw) => sum.Add(logGamma + sm1 * lnw, gammaError + Epsilon * (absSm1 * Complex.Abs(lnw) + 4));
        // k = 0: ln(−μ), principal, except on the cut, where the side gives −iπ above and +iπ below.
        Term(mu.Imaginary == 0 && mu.Real > 0 ? new Complex(Math.Log(mu.Real), sign >= 0 ? -Math.PI : Math.PI) : Complex.Log(-mu));
        var hurwitzK = (long)Math.Ceiling(absSm1 + absMu / (2 * Math.PI)) + 10;
        var minK = (long)Math.Ceiling(absMu / Math.PI) + 1;
        var sigma = s.Real;
        var tau = Math.Abs(s.Imaginary);
        long k = 1;
        for (; ; k++)
        {
            var twoPiK = 2 * Math.PI * k;
            Term(Complex.Log(new Complex(-mu.Real, twoPiK - mu.Imaginary)));
            Term(Complex.Log(new Complex(-mu.Real, -twoPiK - mu.Imaginary)));
            if (sigma < 0 && k >= minK)
            {
                // For |j| > k, |2πij − μ| ≥ 2πj − |μ| and |arg(2πij − μ)| ≤ π/2 + (π/2)|μ|/(2πj − |μ|), so the rest is at most
                // 2 |Γ(1−s)| e^(τ(π/2)(1 + |μ|/(2πk − |μ|))) (2πk − |μ|)^σ / (2π|σ|).
                var gap = twoPiK - absMu;
                var logTail = logGamma.Real + tau * Math.PI / 2 * (1 + absMu / gap) + Math.Log(2) + sigma * Math.Log(gap) - Math.Log(2 * Math.PI * -sigma);
                var tail = sum.Scaled(logTail);
                if (tail <= 1e-17 * sum.Magnitude) return sum.ToPart("lattice sum Gamma(1-s) sum (2 pi i k - mu)^(s-1)", tail);
            }
            if (k >= hurwitzK || k >= MaxLatticeTerms) break;
        }
        if (k < hurwitzK) return null;
        var shift = new Complex(0, 1) * mu / (2 * Math.PI);
        var plus = HurwitzTail(1 - s, k + 1 + shift);
        var minus = HurwitzTail(1 - s, k + 1 - shift);
        if (plus is not { } p || minus is not { } m) return null;
        sum.Add(p.Times(logGamma + sm1 * new Complex(LogTwoPi, Math.PI / 2)));
        sum.Add(m.Times(logGamma + sm1 * new Complex(LogTwoPi, -Math.PI / 2)));
        return sum.ToPart("lattice sum Gamma(1-s) sum (2 pi i k - mu)^(s-1), with Hurwitz zeta tails", 0);
    }

    /// <summary>The inversion formula Li_s(z) = (2πi)^s/Γ(s) ζ(1−s, a) − e^(iπs) Li_s(1/z), a = 1/2 + ln(−z)/(2πi), for |z| &gt; 1.</summary>
    private static Part? Inversion(Complex s, Complex z, int sign)
    {
        // ln(−z), principal; on the cut −z is negative real and the side picks the angle (z + i0 gives −z − i0).
        var lnMinusZ = z.Imaginary == 0 && z.Real > 1 ? new Complex(Math.Log(z.Real), sign > 0 ? -Math.PI : Math.PI) : ComplexLog.Log(-z);
        var a = 0.5 + lnMinusZ / new Complex(0, 2 * Math.PI);
        var sigma = 1 - s;
        Part? hurwitz = null;
        // ζ(σ, a) with no terms summed first (an asymptotic expansion in a, good when |a| is large next to |σ|), or after ⌈|σ|⌉ + 10 terms.
        foreach (var head in new long[] { 0, (long)Math.Ceiling(Complex.Abs(sigma)) + 10 })
        {
            if (head > MaxLatticeTerms) continue;
            var candidate = Hurwitz(sigma, a, head);
            if (candidate is { } c && c.Usable && (hurwitz is null || c.Relative < hurwitz.Value.Relative)) hurwitz = c;
        }
        if (hurwitz is not { } h) return null;
        var logGamma = HypergeometricGamma.LogGamma(s);
        var front = s * new Complex(LogTwoPi, Math.PI / 2) - logGamma;
        var first = h.Times(front) with { Relative = h.Relative + Epsilon * (Complex.Abs(front) + 8 * Complex.Abs(logGamma) + 4) };
        var inner = General(s, ComplexLog.Reciprocal(z), 0);
        var sum = new LogSum();
        sum.Add(first);
        if (inner is { } v)
        {
            var reflected = v.Times(new Complex(0, Math.PI) * s);
            sum.Add(reflected with { Mantissa = -reflected.Mantissa });
        }
        else return null;
        return sum.ToPart("inversion formula with a Hurwitz zeta function", 0);
    }

    /// <summary>
    /// For |z| &gt; 1 and Re s &gt; 0: Σ_(n≤N) z^n n^(−s), with N where the bound on the rest is smallest. Lindelöf's formula writes the rest as
    /// ∫ over Re w = N + 1/2 of (−z)^w w^(−s) / (2i sin πw) dw, which gives the bounds used here.
    /// </summary>
    private static Part? Truncated(Complex s, Complex z, Complex mu, int sign)
    {
        var sigma = s.Real;
        var tau = Math.Abs(s.Imaginary);
        var lnr = mu.Real;
        if (sigma <= 0 || lnr <= 0) return null;
        // arg(−z), with the side on the cut.
        var phi = Math.Abs(z.Imaginary == 0 && z.Real > 1 ? Math.PI : ComplexLog.Log(-z).Imaginary);
        var halfCosine = phi < Math.PI ? Math.Log(2 * Math.Cos(phi / 2)) : double.NaN;
        var cutFactor = sigma > 1 ? 0.5 * Math.Log(Math.PI) + HypergeometricGamma.LogGamma((sigma - 1) / 2).Real - HypergeometricGamma.LogGamma(sigma / 2).Real : double.NaN;
        var sum = new LogSum();
        var absMu = Complex.Abs(mu);
        var absS = Complex.Abs(s);
        Part? best = null;
        var stop = Math.Min(MaxSeriesTerms, sigma / lnr + 2);
        for (var n = 1; n <= stop; n++)
        {
            var lnn = Math.Log(n);
            sum.Add(n * mu - s * lnn, Epsilon * (n * absMu + absS * lnn + 2));
            var c = n + 0.5;
            var lnc = Math.Log(c);
            var logFront = c * lnr - sigma * lnc;
            // |(−z)^w w^(−s)| ≤ |z|^c e^(−t arg(−z)) c^(−σ) e^(τ |arg w|), with |arg w| ≤ min(π/2, |t|/c), and 1/|sin π(c + it)| = 1/cosh πt.
            var logBound = double.PositiveInfinity;
            if (!double.IsNaN(halfCosine)) logBound = logFront + tau * Math.PI / 2 - halfCosine;
            var beta = tau / c;
            if (beta + phi < Math.PI) logBound = Math.Min(logBound, logFront + Math.Log(1 / (Math.PI - beta - phi) + 1 / (Math.PI - beta + phi)));
            if (!double.IsNaN(cutFactor)) logBound = Math.Min(logBound, logFront + tau * Math.PI / 2 + lnc + cutFactor);
            var candidate = sum.ToPart("series cut at its smallest term, with the rest bounded by Lindelof's integral", sum.Scaled(logBound));
            if (candidate.Usable && (best is null || candidate.Relative < best.Value.Relative)) best = candidate;
            if (best is { Relative: < 1e-17 }) break;
        }
        return best;
    }

    /// <summary>
    /// Li_s(z) = Σ_(k≤K) z^k k^(−s) + (1/Γ(s)) ∫_0^∞ t^(s−1) e^(K(μ−t)) / (e^(t−μ) − 1) dt, for Re s ≥ 1/2 and |z| ≥ 1. The path is turned to the ray through
    /// the saddle of t^(s−1) e^(−(K+1)t), away from the poles t = μ + 2πik, and each pole it passes adds ±2πi t^(s−1)/Γ(s); the integral is summed by
    /// the trapezoidal rule in u = ln|t|, with the step halved until two results agree.
    /// </summary>
    private static Part? Integral(Complex s, Complex mu, int sign)
    {
        var sigma = s.Real;
        var tau = s.Imaginary;
        var absS = Complex.Abs(s);
        if (sigma < 0.5 || mu.Real < 0 || absS > 20000) return null;
        var logGammaS = HypergeometricGamma.LogGamma(s);
        var absMu = Complex.Abs(mu);
        var headCount = (long)Math.Max(0, Math.Floor((sigma - 1) / (mu.Real + 3)));
        if (headCount > MaxSeriesTerms) return null;
        var total = new LogSum();
        for (long k = 1; k <= headCount; k++)
        {
            var lnk = Math.Log(k);
            total.Add(k * mu - s * lnk, Epsilon * (k * absMu + absS * lnk + 2));
        }
        double K = headCount;

        // The saddle of t^(s−1) e^(−(K+1)t) lies at t = (s−1)/(K+1).
        const double limit = Math.PI / 2 - 0.02;
        var phi0 = Math.Clamp(Math.Atan2(tau, Math.Max(sigma - 1, 1e-3)), -limit, limit);
        var width = Math.Min(0.3, 1 / Math.Sqrt(Math.Max(Complex.Abs(s - 1), 1)));
        var poles = new List<(Complex T, double Angle)>();
        if (mu.Real > 0)
        {
            var reach = mu.Real * Math.Tan(limit + 0.01);
            var lowest = (long)Math.Ceiling((-reach - mu.Imaginary) / (2 * Math.PI));
            var highest = (long)Math.Floor((reach - mu.Imaginary) / (2 * Math.PI));
            if (highest - lowest > 200_000) return null;
            for (var k = lowest; k <= highest; k++)
            {
                var t = new Complex(mu.Real, mu.Imaginary + 2 * Math.PI * k);
                // On the cut the pole t = μ sits just above (side above) or below the real axis.
                var angle = t.Imaginary == 0 ? sign * 1e-300 : Math.Atan2(t.Imaginary, t.Real);
                poles.Add((t, angle));
            }
        }
        double Distance(double phi)
        {
            var d = double.PositiveInfinity;
            foreach (var p in poles) d = Math.Min(d, Math.Abs(p.Angle - phi));
            return d;
        }
        var phi = phi0;
        if (Distance(phi) < width / 2)
        {
            // Move the ray to the nearest angle at least `width` from every pole, or to the middle of the widest gap near the saddle.
            var candidates = new List<double>();
            foreach (var p in poles)
                if (Math.Abs(p.Angle - phi0) < 4 * width + 0.5)
                {
                    candidates.Add(p.Angle + width);
                    candidates.Add(p.Angle - width);
                }
            var sorted = poles.Select(p => p.Angle).Where(a => Math.Abs(a - phi0) < 4 * width + 0.5).OrderBy(a => a).ToList();
            for (var i = 0; i + 1 < sorted.Count; i++) candidates.Add((sorted[i] + sorted[i + 1]) / 2);
            var bestPhi = phi;
            var bestScore = double.NegativeInfinity;
            foreach (var candidate in candidates)
            {
                if (Math.Abs(candidate) > limit) continue;
                var d = Math.Min(Distance(candidate), width);
                var score = d - 0.5 * Math.Abs(candidate - phi0);
                if (score > bestScore) { bestScore = score; bestPhi = candidate; }
            }
            phi = bestPhi;
        }
        var distance = Math.Min(Distance(phi), Math.PI / 2);
        if (distance < 1e-6) return null;

        // Residues of the poles between the real axis and the ray: ∫ along [0, ∞) = ∫ along the ray ± 2πi Σ residues, residue t_k^(s−1).
        var orientation = phi > 0 ? 1 : -1;
        foreach (var p in poles)
        {
            var crossed = phi > 0 ? p.Angle > 0 && p.Angle < phi : p.Angle < 0 && p.Angle > phi;
            if (!crossed) continue;
            var lnt = p.T.Imaginary == 0 ? new Complex(Math.Log(p.T.Real), 0) : Complex.Log(p.T);
            var log = new Complex(LogTwoPi, orientation * Math.PI / 2) + (s - 1) * lnt - logGammaS;
            total.Add(log, Epsilon * (Complex.Abs((s - 1) * lnt) + 8 * Complex.Abs(logGammaS) + 4));
        }

        var direction = new Complex(Math.Cos(phi), Math.Sin(phi));
        Complex Log(double u)
        {
            var t = Math.Exp(u) * direction;
            return s * new Complex(u, phi) + K * (mu - t) - LogExpMinusOne(t - mu) - logGammaS;
        }
        double LogError(double u)
        {
            var t = Math.Exp(u) * direction;
            return Epsilon * (absS * (Math.Abs(u) + Math.Abs(phi)) + K * (absMu + Complex.Abs(t)) + Complex.Abs(t - mu) + 8 * Complex.Abs(logGammaS) + 8);
        }
        Complex Rate(double u)
        {
            var t = Math.Exp(u) * direction;
            var x = t - mu;
            // d/du of the logarithm: s − K t − t e^x/(e^x − 1).
            var fraction = x.Real > 30 ? Complex.One : x.Real < -30 ? Complex.Zero : Complex.Abs(x) < 1e-8 ? 1 / x : Complex.Exp(x) / (Complex.Exp(x) - 1);
            return s - K * t - t * fraction;
        }

        // Find where the integrand matters, on a grid fine enough for the width of its peak.
        var centre = Math.Log(Math.Max(Complex.Abs(s - 1), 1e-3) / (K + 1));
        var low = Math.Min(centre, Math.Log(absMu + 1e-300)) - 50 / sigma - 3;
        var high = Math.Max(centre, Math.Log(absMu + 1)) + 5;
        var gridStep = Math.Min(0.05, 0.25 / Math.Sqrt(absS + 1));
        var gridCount = (int)Math.Ceiling((high - low) / gridStep);
        if (gridCount > 400_000) return null;
        var peak = double.NegativeInfinity;
        var values = new double[gridCount + 1];
        for (var i = 0; i <= gridCount; i++)
        {
            values[i] = Log(low + i * gridStep).Real;
            if (double.IsNaN(values[i])) return null;
            peak = Math.Max(peak, values[i]);
        }
        int first = -1, last = -1;
        for (var i = 0; i <= gridCount; i++)
            if (values[i] > peak - 46) { if (first < 0) first = i; last = i; }
        if (first < 0) return null;
        var from = low + Math.Max(first - 2, 0) * gridStep;
        var to = low + Math.Min(last + 2, gridCount) * gridStep;
        // The ends of the range lie e^(−46) below the peak, and the integrand falls away beyond them.
        var rate = 0.0;
        for (var i = Math.Max(first - 2, 0); i <= Math.Min(last + 2, gridCount); i++) rate = Math.Max(rate, Complex.Abs(Rate(low + i * gridStep)));
        var h = Math.Min(gridStep, Math.Min(0.3 / Math.Max(rate, 1e-9), 2 * Math.PI * distance / 40));
        var nodes = (long)Math.Ceiling((to - from) / h);
        if (nodes > 2_000_000) return null;
        h = (to - from) / nodes;

        var level = new LogSum();
        for (long i = 0; i <= nodes; i++)
        {
            var u = from + i * h;
            level.Add(Log(u), LogError(u));
        }
        var previous = level.ToPart("", 0).Times(Math.Log(h));
        Part? integral = null;
        for (var refinement = 0; refinement < 5; refinement++)
        {
            for (long i = 0; i < nodes; i++)
            {
                var u = from + (i + 0.5) * h;
                level.Add(Log(u), LogError(u));
            }
            nodes *= 2;
            h /= 2;
            var current = level.ToPart("", 0).Times(Math.Log(h));
            var difference = Difference(current, previous);
            integral = current with { Relative = current.Relative + difference + 1e-19 * Math.Exp(Math.Min(peak - current.LogAbs, 700)) };
            if (difference < 1e-16 || nodes > 4_000_000) break;
            previous = current;
        }
        if (integral is not { } value) return null;
        total.Add(value);
        return total.ToPart("Li_s(z) = head of the series + integral of t^(s-1)/(e^(t-mu) - 1) on a ray through the saddle, with the residues it passes", 0);
    }

    /// <summary>|a − b| / |a|, for two parts.</summary>
    private static double Difference(Part a, Part b)
    {
        if (a.Mantissa == Complex.Zero) return double.PositiveInfinity;
        var scale = a.LogAbs;
        var x = a.Mantissa * Math.Exp(a.Log - scale);
        var y = b.Mantissa == Complex.Zero ? Complex.Zero : b.Mantissa * Math.Exp(Math.Max(b.Log - scale, -745));
        return Complex.Abs(x - y) / Complex.Abs(x);
    }

    /// <summary>ln(e^x − 1), on any branch, without overflow and without cancellation near x = 0.</summary>
    private static Complex LogExpMinusOne(Complex x)
    {
        if (x.Real > 20) return x + Complex.Log(1 - Complex.Exp(-x));
        if (x.Real < -20) return new Complex(0, Math.PI) + Complex.Log(1 - Complex.Exp(x));
        if (Complex.Abs(x) < 0.5)
        {
            // (e^x − 1)/x = Σ x^j/(j+1)!
            var series = Complex.One;
            var term = Complex.One;
            for (var j = 1; j < 30; j++)
            {
                term *= x / (j + 1);
                series += term;
                if (Complex.Abs(term) < 1e-18) break;
            }
            return Complex.Log(x) + Complex.Log(series);
        }
        return Complex.Log(Complex.Exp(x) - 1);
    }

    // ---- zeta functions -----------------------------------------------------------------------------------------------------------------

    // B_2j/(2j)! for j = 1 … 10: B2/2! = 1/12, B4/4! = −1/720, and so on.
    private static readonly double[] ExactBernoulliOverFactorial =
    [
        1.0 / 12, -1.0 / 720, 1.0 / 30240, -1.0 / 1209600, 1.0 / 47900160, -691.0 / 1307674368000, 1.0 / 74724249600,
        -3617.0 / 10670622842880000, 43867.0 / 5109094217170944000, -174611.0 / 802857662698291200000.0
    ];

    /// <summary>The Hurwitz zeta function ζ(σ, a) for Re a &gt; 0 by Euler–Maclaurin summation, in double arithmetic, for moderate σ.</summary>
    internal static Complex HurwitzZeta(Complex sigma, Complex a)
    {
        // Enough terms for the tail to converge (x well above |σ|/2π) without the cancellation a long head sum causes for negative Re σ.
        if (sigma.Imaginary == 0 && sigma.Real <= 0 && sigma.Real >= -24 && Math.Floor(sigma.Real) == sigma.Real)
        {
            // ζ(−m, a) = −B_{m+1}(a)/(m+1), exact for a non-positive integer order.
            var m = (int)-sigma.Real;
            return -BernoulliPolynomial(m + 1, a) / (m + 1);
        }
        var n = (int)Math.Ceiling(Complex.Abs(sigma) / 2) + 6;
        var sum = Complex.Zero;
        for (var j = 0; j < n; j++) sum += Complex.Exp(-sigma * Complex.Log(j + a));
        var x = n + a;
        var logX = Complex.Log(x);
        var xPowerMinusSigma = Complex.Exp(-sigma * logX);
        sum += xPowerMinusSigma * x / (sigma - 1) + xPowerMinusSigma / 2;
        var rising = sigma; // σ (σ+1) … (σ + 2j − 2)
        var power = xPowerMinusSigma / x; // x^(−σ−1)
        var x2 = x * x;
        for (var j = 1; j <= ExactBernoulliOverFactorial.Length; j++)
        {
            sum += ExactBernoulliOverFactorial[j - 1] * rising * power;
            rising *= (sigma + 2 * j - 1) * (sigma + 2 * j);
            power /= x2;
        }
        return sum;
    }

    private static Complex BernoulliPolynomial(int n, Complex x)
    {
        // Bernoulli numbers B_0..B_n by the Akiyama–Tanigawa algorithm, then B_n(x) = Σ C(n,k) B_k x^(n−k).
        var numbers = new double[n + 1];
        var work = new double[n + 1];
        for (var m = 0; m <= n; m++)
        {
            work[m] = 1.0 / (m + 1);
            for (var j = m; j >= 1; j--) work[j - 1] = j * (work[j - 1] - work[j]);
            numbers[m] = work[0];
        }
        if (n >= 1) numbers[1] = -0.5; // the polynomial uses B_1 = −1/2
        var sum = Complex.Zero;
        var binomial = 1.0;
        var power = Complex.One;
        var powers = new Complex[n + 1];
        for (var k = 0; k <= n; k++) { powers[k] = power; power *= x; }
        for (var k = 0; k <= n; k++)
        {
            if (k > 0) binomial = binomial * (n - k + 1) / k;
            sum += binomial * numbers[k] * powers[n - k];
        }
        return sum;
    }

    // B_2j/(2j)! for j = 1, 2, …: exact for j ≤ 10, and (−1)^(j+1) 2 ζ(2j)/(2π)^(2j) beyond, where ζ(2j) is summed directly.
    private static readonly double[] BernoulliOverFactorial = BuildBernoulli(100);

    private static double[] BuildBernoulli(int count)
    {
        var exact = ExactBernoulliOverFactorial;
        var values = new double[count];
        for (var j = 1; j <= count; j++)
        {
            if (j <= exact.Length) { values[j - 1] = exact[j - 1]; continue; }
            var zeta = 0.0;
            for (var k = 10; k >= 1; k--) zeta += Math.Pow(k, -2.0 * j);
            values[j - 1] = (j % 2 == 1 ? 2 : -2) * zeta * Math.Exp(-2 * j * LogTwoPi);
        }
        return values;
    }

    /// <summary>
    /// ζ(σ, a) = Σ_(j&lt;n) (a + j)^(−σ) + ζ(σ, a + n), the second part by the Euler–Maclaurin expansion
    /// A^(−σ) (A/(σ−1) + 1/2 + Σ B_2j/(2j)! (σ)_(2j−1) A^(1−2j)) at A = a + n, cut at its smallest term; null when a + j is zero or σ = 1.
    /// </summary>
    private static Part? Hurwitz(Complex sigma, Complex a, long n)
    {
        if (sigma == Complex.One) return null;
        var sum = new LogSum();
        var absSigma = Complex.Abs(sigma);
        for (long j = 0; j < n; j++)
        {
            var w = a + j;
            if (w == Complex.Zero) return null;
            var lnw = Complex.Log(w);
            sum.Add(-sigma * lnw, Epsilon * (absSigma * Complex.Abs(lnw) + 4));
        }
        var tail = HurwitzTail(sigma, a + n);
        if (tail is not { } t) return null;
        sum.Add(t);
        return sum.ToPart("Hurwitz zeta function", 0);
    }

    /// <summary>The Euler–Maclaurin expansion of ζ(σ, A) with no terms summed first; null when A is zero, on the negative axis, or σ = 1.</summary>
    private static Part? HurwitzTail(Complex sigma, Complex a)
    {
        if (sigma == Complex.One || a == Complex.Zero || (a.Imaginary == 0 && a.Real < 0)) return null;
        var lnA = Complex.Log(a);
        var bracket = a / (sigma - 1) + 0.5;
        var abs = Complex.Abs(a / (sigma - 1)) + 0.5;
        var term = BernoulliOverFactorial[0] * sigma / a;
        var a2 = a * a;
        var truncation = 0.0;
        var settled = false;
        for (var j = 1; j <= BernoulliOverFactorial.Length; j++)
        {
            bracket += term;
            abs += Complex.Abs(term);
            if (j == BernoulliOverFactorial.Length) { truncation = Complex.Abs(term); break; }
            var next = term * (BernoulliOverFactorial[j] / BernoulliOverFactorial[j - 1]) * (sigma + 2 * j - 1) * (sigma + 2 * j) / a2;
            if (Complex.Abs(next) <= 1e-17 * Complex.Abs(bracket)) { settled = true; truncation = Complex.Abs(next); break; }
            if (j > 1 && Complex.Abs(next) >= Complex.Abs(term)) { truncation = 2 * Complex.Abs(term); break; }
            term = next;
        }
        _ = settled;
        if (bracket == Complex.Zero || !Complex.IsFinite(bracket)) return null;
        var relative = (4 * Epsilon * abs + truncation) / Complex.Abs(bracket) + Epsilon * (Complex.Abs(sigma * lnA) + 4);
        return new Part(bracket, 0, relative, "Hurwitz zeta function").Times(-sigma * lnA);
    }

    /// <summary>ζ(s): the Dirichlet series for Re s ≥ 10, the Euler–Maclaurin expansion for 1/2 ≤ Re s &lt; 10, and the functional equation below.</summary>
    private static Part? Zeta(Complex s)
    {
        if (s == Complex.One) return null;
        if (s.Imaginary == 0 && s.Real == 0) return new Part(-0.5, 0, Epsilon, "zeta(0) = -1/2");
        if (s.Imaginary == 0 && s.Real < 0 && Math.IEEERemainder(s.Real, 2) == 0) return new Part(Complex.Zero, 0, 0, "trivial zero of zeta");
        if (s.Real >= 10)
        {
            var sum = new LogSum();
            var absS = Complex.Abs(s);
            for (var k = 1; k < 100_000; k++)
            {
                var lnk = Math.Log(k);
                sum.Add(-s * lnk, Epsilon * (absS * lnk + 2));
                // Σ_(j>k) j^(−σ) ≤ k^(1−σ)/(σ−1)
                var tail = Math.Exp((1 - s.Real) * lnk) / (s.Real - 1);
                if (tail <= 1e-18) return sum.ToPart("Dirichlet series", tail);
            }
            return null;
        }
        if (s.Real >= 0.5)
        {
            var n = (long)Math.Ceiling(Complex.Abs(s)) + 10;
            return n > MaxLatticeTerms ? null : Hurwitz(s, 1, n);
        }
        // ζ(s) = π^(s−1/2) Γ((1−s)/2) / Γ(s/2) ζ(1−s)
        var reflected = Zeta(1 - s);
        if (reflected is not { } r) return null;
        var g1 = HypergeometricGamma.LogGamma((1 - s) / 2);
        var g2 = HypergeometricGamma.LogGamma(s / 2);
        var factor = (s - 0.5) * Math.Log(Math.PI) + g1 - g2;
        return r.Times(factor) with { Relative = r.Relative + Epsilon * (Complex.Abs(factor) + 8 * (Complex.Abs(g1) + Complex.Abs(g2)) + 4) };
    }

    // ---- scaled values ------------------------------------------------------------------------------------------------------------------

    /// <summary>A value Mantissa·e^Log, carried outside the double range until the end, with an estimate of its relative error.</summary>
    private readonly record struct Part(Complex Mantissa, double Log, double Relative, string Method)
    {
        internal double LogAbs => Mantissa == Complex.Zero ? double.NegativeInfinity : Math.Log(Complex.Abs(Mantissa)) + Log;

        internal bool Usable => Complex.IsFinite(Mantissa) && !double.IsNaN(Log) && !double.IsPositiveInfinity(Log) && double.IsFinite(Relative) && Mantissa != Complex.Zero;

        /// <summary>This value times e^logFactor; the phase of a large factor carries a rounding error of its own size.</summary>
        internal Part Times(Complex logFactor) =>
            this with { Mantissa = Mantissa * Complex.Exp(new Complex(0, logFactor.Imaginary)), Log = Log + logFactor.Real, Relative = Relative + Epsilon * (Complex.Abs(logFactor) + 1) };
    }

    /// <summary>A sum of terms e^L, rescaled to its largest term as it goes, with the sum of the terms' sizes and of their own errors.</summary>
    private sealed class LogSum
    {
        private Complex sum;
        private double abs;
        private double error;
        private double scale = double.NegativeInfinity;
        private long count;
        private bool broken;

        /// <summary>Adds e^log, whose own relative error is <paramref name="relative"/> (the absolute error of log).</summary>
        internal void Add(Complex log, double relative)
        {
            if (double.IsNegativeInfinity(log.Real)) return;
            if (double.IsNaN(log.Real) || double.IsNaN(log.Imaginary) || double.IsPositiveInfinity(log.Real) || double.IsInfinity(log.Imaginary)) { broken = true; return; }
            if (log.Real > scale)
            {
                if (!double.IsNegativeInfinity(scale))
                {
                    var factor = Math.Exp(scale - log.Real);
                    sum *= factor;
                    abs *= factor;
                    error *= factor;
                }
                scale = log.Real;
            }
            var size = Math.Exp(log.Real - scale);
            sum += size * new Complex(Math.Cos(log.Imaginary), Math.Sin(log.Imaginary));
            abs += size;
            error += size * relative;
            count++;
        }

        internal void Add(Part part)
        {
            if (part.Mantissa == Complex.Zero) return;
            if (!part.Usable) { broken = true; return; }
            Add(new Complex(part.LogAbs, part.Mantissa.Phase), part.Relative);
        }

        /// <summary>e^logSize in the units of the current scale.</summary>
        internal double Scaled(double logSize) => double.IsNegativeInfinity(scale) ? double.PositiveInfinity : Math.Exp(Math.Min(logSize - scale, 700));

        /// <summary>|sum| in the units of the current scale.</summary>
        internal double Magnitude => Complex.Abs(sum);

        /// <summary>The sum, with a relative error from rounding, the terms' own errors and <paramref name="tail"/> (in the units of the current scale).</summary>
        internal Part ToPart(string method, double tail)
        {
            if (broken || sum == Complex.Zero || double.IsNegativeInfinity(scale)) return new Part(Complex.Zero, 0, double.PositiveInfinity, method);
            var relative = ((4 + Math.Sqrt(count)) * Epsilon * abs + error + tail) / Complex.Abs(sum);
            return new Part(sum, scale, relative, method);
        }
    }
}
