using VoltaMathEngine.FunctionSpaces;
using VoltaMathEngine.SpecialFunctions;

namespace VoltaMathEngine.RandomMatrices;

/// <summary>
/// The Tracy–Widom distributions F₁ and F₂ by two independent routes: Bornemann's Fredholm determinants (F₂ = det(I − K_Ai) on (s, ∞), F₁ =
/// det(I − B_s) on (0, ∞) with B_s(x, y) = Ai(x + y + s), Ferrari and Spohn) and the Hastings–McLeod solution of Painlevé II. The Fredholm route is
/// the reported value where it keeps its relative accuracy; below that the Painlevé route is used and said so. Densities come from the Painlevé
/// log-derivative formulas, moments from Gauss–Legendre quadrature of those densities, and quantiles from a bracketing root finder on the CDF.
/// </summary>
internal static class TracyWidom
{
    /// <summary>Below this F₂ is under 10⁻⁸ and the determinant loses relative accuracy; the Painlevé route takes over.</summary>
    internal const double LeftTailStart = -6.5;

    /// <summary>The truncated Airy kernel domain (s, s + Window); the L-versus-L + 2 comparison measures the truncation.</summary>
    internal const double Window = 16;

    /// <summary>log τ₂ = (log 2)/24 + ζ′(−1), the constant in F₂(s) ~ τ₂ e^{−|s|³/12} |s|^{−1/8} (Baik, Buckingham and DiFranco).</summary>
    internal const double LogTau2 = -0.1365400111771199;

    /// <summary>log τ₁ = −(11/48) log 2 + ζ′(−1)/2, the constant in F₁(s) ~ τ₁ e^{−|s|³/24 − |s|^{3/2}/(3√2)} |s|^{−1/16}.</summary>
    internal static readonly double LogTau1 = -11.0 / 48 * Math.Log(2) + ZetaPrimeMinusOne / 2;

    internal const double ZetaPrimeMinusOne = -0.16542114370045092;

    internal sealed record FredholmValue(double Value, double QuadratureError, double TruncationError, int Nodes, bool Converged);

    /// <summary>F_β(s) by the Fredholm determinant, with the m-versus-2m and L-versus-L + 2 differences.</summary>
    internal static FredholmValue Fredholm(int beta, double s)
    {
        if (beta == 2)
        {
            var r = RandomMatrices.Fredholm.Determinant(Kernels.Airy, s, s + Window);
            var longer = RandomMatrices.Fredholm.Determinant(Kernels.Airy, s, s + Window + 2);
            return new FredholmValue(r.Determinant, r.ErrorEstimate, Math.Abs(longer.Determinant - r.Determinant), r.Nodes, r.Converged);
        }
        var length = Math.Max(0, -s) + 14;
        var one = RandomMatrices.Fredholm.Determinant((x, y) => Kernels.AiryShifted(x, y, s), 0, length);
        var two = RandomMatrices.Fredholm.Determinant((x, y) => Kernels.AiryShifted(x, y, s), 0, length + 2);
        return new FredholmValue(one.Determinant, one.ErrorEstimate, Math.Abs(two.Determinant - one.Determinant), one.Nodes, one.Converged);
    }

    /// <summary>F_β(s) and its density f_β(s) by the Painlevé route, with the relative error the starting data causes.</summary>
    internal static (double F, double Density, double RelativeError) Painleve(int beta, double s)
    {
        var v = HastingsMcLeod.Instance.At(s);
        return beta == 2 ? (v.F2, v.Density2, v.F2Error) : (v.F1, v.Density1, v.F1Error);
    }

    /// <summary>The CDF on the whole line: the Painlevé route down to its floor, the left-tail asymptotics below it (used only inside moment quadratures).</summary>
    internal static (double F, double Density) Anywhere(int beta, double s)
    {
        if (s >= HastingsMcLeod.Floor) { var p = Painleve(beta, s); return (p.F, p.Density); }
        // Match the asymptotic form to the integration at the floor, so the tail is continuous; its relative error is O(|s|^{−3/2}).
        var at = Painleve(beta, HastingsMcLeod.Floor);
        var scale = at.F / Tail(beta, HastingsMcLeod.Floor).F;
        var t = Tail(beta, s);
        return (scale * t.F, scale * t.Density);
    }

    /// <summary>The left-tail asymptotic forms of F₁ and F₂ and their derivatives.</summary>
    internal static (double F, double Density) Tail(int beta, double s)
    {
        var a = -s;
        if (beta == 2)
        {
            var log = LogTau2 - a * a * a / 12 - Math.Log(a) / 8;
            var f = Math.Exp(log);
            return (f, f * (a * a / 4 + 1 / (8 * a)));
        }
        var l1 = LogTau1 - a * a * a / 24 - Math.Pow(a, 1.5) / (3 * Math.Sqrt(2)) - Math.Log(a) / 16;
        var f1 = Math.Exp(l1);
        return (f1, f1 * (a * a / 8 + Math.Sqrt(a) / (2 * Math.Sqrt(2)) + 1 / (16 * a)));
    }

    internal sealed record Moments(double Mass, double Mean, double Variance, double Skewness, double ExcessKurtosis);

    /// <summary>Mass, mean, variance, skewness and excess kurtosis by 100-point Gauss–Legendre on [−12, −8], [−8, 0], [0, 8] and [8, 16].</summary>
    internal static Moments MomentsOf(Func<double, double> density)
    {
        double m0 = 0, m1 = 0, m2 = 0, m3 = 0, m4 = 0;
        foreach (var (a, b) in new[] { (-12.0, -8.0), (-8.0, 0.0), (0.0, 8.0), (8.0, 16.0) })
        {
            var (x, w) = IntegralSupport.GaussLegendre(100, a, b);
            for (var i = 0; i < x.Length; i++)
            {
                var f = w[i] * density(x[i]);
                m0 += f; m1 += f * x[i]; m2 += f * x[i] * x[i]; m3 += f * x[i] * x[i] * x[i]; m4 += f * x[i] * x[i] * x[i] * x[i];
            }
        }
        var mean = m1 / m0;
        var variance = m2 / m0 - mean * mean;
        var c3 = m3 / m0 - 3 * mean * m2 / m0 + 2 * mean * mean * mean;
        var c4 = m4 / m0 - 4 * mean * m3 / m0 + 6 * mean * mean * m2 / m0 - 3 * mean * mean * mean * mean;
        return new Moments(m0, mean, variance, c3 / Math.Pow(variance, 1.5), c4 / (variance * variance) - 3);
    }

    /// <summary>Solves F(s) = p by bisection refined with the secant step, to 10⁻¹² in s, on the bracket [lo, hi].</summary>
    internal static double Quantile(Func<double, double> cdf, double p, double lo, double hi)
    {
        double flo = cdf(lo) - p, fhi = cdf(hi) - p;
        if (flo > 0 || fhi < 0) throw new RandomMatrixRefusal(RandomMatrixCodes.QuantileOutOfBracket, $"p = {p:G6} is outside [{cdf(lo):G6}, {cdf(hi):G6}], the range of the CDF on [{lo}, {hi}].");
        for (var i = 0; i < 200 && hi - lo > 1e-12; i++)
        {
            var mid = 0.5 * (lo + hi);
            var secant = lo - flo * (hi - lo) / (fhi - flo);
            var x = secant > lo + 0.05 * (hi - lo) && secant < hi - 0.05 * (hi - lo) && i % 2 == 0 ? secant : mid;
            var fx = cdf(x) - p;
            if (fx == 0) return x;
            if (fx < 0) { lo = x; flo = fx; } else { hi = x; fhi = fx; }
        }
        return 0.5 * (lo + hi);
    }

    /// <summary>The β = 4 law in the edge normalization of the tridiagonal model: F₄(s) = K(2^{2/3}s) with K = (F₁ + F₂/F₁)/2 = cosh(U)√F₂.</summary>
    internal static (double F, double Density) Four(double s)
    {
        var x = Math.Pow(2, 2.0 / 3) * s;
        var (f1, d1) = Anywhere(1, x);
        var (f2, d2) = Anywhere(2, x);
        var k = (f1 + f2 / f1) / 2;
        var dk = (d1 + (d2 * f1 - f2 * d1) / (f1 * f1)) / 2;
        return (k, Math.Pow(2, 2.0 / 3) * dk);
    }
}
