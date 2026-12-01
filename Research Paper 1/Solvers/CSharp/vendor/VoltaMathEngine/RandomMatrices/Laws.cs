using System.Numerics;
using VoltaMathEngine.FunctionSpaces;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.RandomMatrices;

/// <summary>
/// The two limit laws of random matrix spectra with variance σ²: Wigner's semicircle on [−2σ, 2σ], the limit of the spectrum of H/√N for every
/// classical ensemble, and the Marchenko–Pastur law of W = XXᵀ/n with ratio c = p/n, on [σ²(1 − √c)², σ²(1 + √c)²] with an atom of mass 1 − 1/c at
/// zero when c &gt; 1. The semicircle CDF is closed form. The Marchenko–Pastur CDF is a quadrature after the substitution x = m + h cos θ, which turns the
/// square-root endpoints into a smooth periodic integrand; the rule is run at two node counts and the difference is the error estimate. Moments are
/// exact: Catalan numbers for the semicircle and Narayana sums for Marchenko–Pastur.
/// </summary>
internal static class Laws
{
    internal const double QuadratureTolerance = 1e-10;

    // ---- the semicircle

    internal static double SemicirclePdf(double x, double variance)
    {
        var r2 = 4 * variance;
        return x * x >= r2 ? 0 : Math.Sqrt(r2 - x * x) / (2 * Math.PI * variance);
    }

    internal static double SemicircleCdf(double x, double variance)
    {
        var sigma = Math.Sqrt(variance);
        if (x <= -2 * sigma) return 0;
        if (x >= 2 * sigma) return 1;
        var t = x / sigma;
        return 0.5 + t * Math.Sqrt(4 - t * t) / (4 * Math.PI) + Math.Asin(t / 2) / Math.PI;
    }

    /// <summary>The Catalan number C_k = binom(2k, k)/(k + 1), the 2k-th moment of the unit semicircle.</summary>
    internal static BigInteger Catalan(int k) => Binomial(2 * k, k) / (k + 1);

    internal static BigInteger Binomial(int n, int k)
    {
        if (k < 0 || k > n) return BigInteger.Zero;
        k = Math.Min(k, n - k);
        BigInteger r = BigInteger.One;
        for (var i = 1; i <= k; i++) r = r * (n - k + i) / i;
        return r;
    }

    /// <summary>The k-th moment of the semicircle of variance σ²: 0 for odd k, σ^k C_{k/2} for even k.</summary>
    internal static Rational SemicircleMoment(int k, Rational variance)
        => k % 2 == 1 ? Rational.Zero : new Rational(Catalan(k / 2), 1) * Calculus.Ex.IntegerPower(variance, k / 2);

    // ---- Marchenko–Pastur

    internal static (double A, double B) MpEdges(double c, double variance)
        => (variance * (1 - Math.Sqrt(c)) * (1 - Math.Sqrt(c)), variance * (1 + Math.Sqrt(c)) * (1 + Math.Sqrt(c)));

    internal static double MpAtom(double c) => c > 1 ? 1 - 1 / c : 0;

    /// <summary>The density of the continuous part, √((b − x)(x − a))/(2π c σ² x); for c &gt; 1 it carries mass 1/c.</summary>
    internal static double MpPdf(double x, double c, double variance)
    {
        var (a, b) = MpEdges(c, variance);
        if (x <= a || x >= b) return 0;
        return Math.Sqrt((b - x) * (x - a)) / (2 * Math.PI * c * variance * x);
    }

    /// <summary>The CDF with its error estimate (the difference between the 60- and 120-node rules in θ).</summary>
    internal static (double Value, double Error) MpCdf(double x, double c, double variance)
    {
        var (a, b) = MpEdges(c, variance);
        var atom = x >= 0 ? MpAtom(c) : 0;
        if (x <= a) return (atom, 0);
        if (x >= b) return (1, 0);
        var coarse = MpContinuous(x, c, variance, 60);
        var fine = MpContinuous(x, c, variance, 120);
        return (atom + fine, Math.Abs(fine - coarse));
    }

    /// <summary>∫_a^x of the continuous density with x = m + h cos θ, θ from θ(x) to π: the integrand h² sin²θ/(2π c σ² x(θ)) is smooth.</summary>
    private static double MpContinuous(double x, double c, double variance, int nodes)
    {
        var (a, b) = MpEdges(c, variance);
        var m = (a + b) / 2;
        var h = (b - a) / 2;
        var theta0 = Math.Acos(Math.Clamp((x - m) / h, -1, 1));
        var (t, w) = IntegralSupport.GaussLegendre(nodes, theta0, Math.PI);
        var sum = 0.0;
        for (var i = 0; i < t.Length; i++)
        {
            var s = Math.Sin(t[i]);
            var xi = m + h * Math.Cos(t[i]);
            if (xi <= 0) continue;
            sum += w[i] * h * h * s * s / (2 * Math.PI * c * variance * xi);
        }
        return sum;
    }

    /// <summary>The Narayana sum m_k = σ^{2k} Σ_{j&lt;k} c^j binom(k, j) binom(k − 1, j)/(j + 1), valid for every c &gt; 0 (the atom adds nothing for k ≥ 1).</summary>
    internal static Rational MpMoment(int k, Rational c, Rational variance)
    {
        if (k == 0) return Rational.One;
        var sum = Rational.Zero;
        for (var j = 0; j < k; j++)
            sum += new Rational(Binomial(k, j) * Binomial(k - 1, j), j + 1) * Calculus.Ex.IntegerPower(c, j);
        return sum * Calculus.Ex.IntegerPower(variance, k);
    }

    internal static double MpMoment(int k, double c, double variance)
    {
        if (k == 0) return 1;
        var sum = 0.0;
        for (var j = 0; j < k; j++) sum += (double)(Binomial(k, j) * Binomial(k - 1, j)) / (j + 1) * Math.Pow(c, j);
        return sum * Math.Pow(variance, k);
    }

    // ---- Kolmogorov distance of a sample

    internal sealed record Ks(double Distance, double ScaledDistance, int Outside, int OutsideBeyondFluctuation, double FluctuationScale);

    /// <summary>
    /// max_i max(i/N − F(x₍ᵢ₎), F(x₍ᵢ₎) − (i − 1)/N) over the sorted sample, √N times it, and the number of points outside [lo, hi], in total and by more
    /// than four edge fluctuation scales.
    /// </summary>
    internal static Ks Kolmogorov(double[] sample, Func<double, double> cdf, double lo, double hi, double fluctuation, Func<double, bool>? exempt = null)
    {
        var x = sample.OrderBy(v => v).ToArray();
        var n = x.Length;
        var d = 0.0;
        for (var i = 1; i <= n; i++)
        {
            var f = cdf(x[i - 1]);
            d = Math.Max(d, Math.Max((double)i / n - f, f - (double)(i - 1) / n));
        }
        int outside = 0, beyond = 0;
        foreach (var v in x)
        {
            if (exempt?.Invoke(v) == true) continue;
            if (v < lo || v > hi) outside++;
            if (v < lo - 4 * fluctuation || v > hi + 4 * fluctuation) beyond++;
        }
        return new Ks(d, Math.Sqrt(n) * d, outside, beyond, fluctuation);
    }
}
