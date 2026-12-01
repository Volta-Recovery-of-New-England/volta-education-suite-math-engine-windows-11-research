namespace VoltaMathEngine.SpecialFunctions;

/// <summary>
/// The Airy functions Ai and Bi and their derivatives for real arguments, the solutions of w″ = x w with Ai decaying as x → +∞.
/// Near the origin, and for Bi everywhere on the positive axis, the Maclaurin series Ai = c₁f − c₂g, Bi = √3(c₁f + c₂g) is summed, where
/// f = Σ 3^k (1/3)_k x^{3k}/(3k)!, g = Σ 3^k (2/3)_k x^{3k+1}/(3k+1)!, c₁ = Ai(0) and c₂ = −Ai′(0). On the positive axis every term of f and g is positive, so Bi has
/// no cancellation there; Ai does, so beyond x = 1 it uses Ai(x) = (1/π)√(x/3) K_{1/3}(ζ) and Ai′(x) = −(x/(π√3)) K_{2/3}(ζ) with ζ = (2/3)x^{3/2}.
/// Below x = −3 the series cancels, and the Bessel J relations are used instead:
/// Ai(−z) = (√z/3)(J_{1/3}(ζ) + J_{−1/3}(ζ)), Bi(−z) = √(z/3)(J_{−1/3}(ζ) − J_{1/3}(ζ)), Ai′(−z) = (z/3)(J_{2/3}(ζ) − J_{−2/3}(ζ)), Bi′(−z) = (z/√3)(J_{−2/3}(ζ) + J_{2/3}(ζ)).
/// Arguments outside [<see cref="AiryMinimumArgument"/>, <see cref="AiryMaximumArgument"/>] return NaN: below, the Bessel J route is out of range; above, Bi overflows.
/// </summary>
public static partial class RealSpecialFunctions
{
    /// <summary>Most negative argument the Airy functions accept: ζ = (2/3)|x|^{3/2} stays within the Bessel J range.</summary>
    public const double AiryMinimumArgument = -380;

    /// <summary>Largest argument the Airy functions accept: Bi(x) and Bi′(x) stay below the double overflow.</summary>
    public const double AiryMaximumArgument = 100;

    private const double AiryC1 = 0.355028053887817239260; // Ai(0) = 1 / (3^(2/3) Γ(2/3))
    private const double AiryC2 = 0.258819403792806798405; // −Ai′(0) = 1 / (3^(1/3) Γ(1/3))
    private const double AirySeriesLeft = -3;
    private const double AiryAiSeriesRight = 1;

    public static double AiryAi(double x) => Airy(x).Ai;

    public static double AiryAiPrime(double x) => Airy(x).AiPrime;

    public static double AiryBi(double x) => Airy(x).Bi;

    public static double AiryBiPrime(double x) => Airy(x).BiPrime;

    /// <summary>Ai, Ai′, Bi and Bi′ at x together; every component is NaN outside the supported range.</summary>
    public static (double Ai, double AiPrime, double Bi, double BiPrime) Airy(double x)
    {
        if (!double.IsFinite(x) || x < AiryMinimumArgument || x > AiryMaximumArgument) return (double.NaN, double.NaN, double.NaN, double.NaN);
        if (x < AirySeriesLeft) return AiryNegative(-x);
        var (f, fp, g, gp) = AirySeries(x);
        var bi = Math.Sqrt(3) * (AiryC1 * f + AiryC2 * g);
        var bip = Math.Sqrt(3) * (AiryC1 * fp + AiryC2 * gp);
        if (x <= AiryAiSeriesRight) return (AiryC1 * f - AiryC2 * g, AiryC1 * fp - AiryC2 * gp, bi, bip);
        var zeta = 2.0 / 3.0 * x * Math.Sqrt(x);
        var ai = Math.Sqrt(x / 3) / Math.PI * BesselK(1.0 / 3.0, zeta);
        var aip = -x / (Math.PI * Math.Sqrt(3)) * BesselK(2.0 / 3.0, zeta);
        return (ai, aip, bi, bip);
    }

    /// <summary>
    /// f, f′, g, g′ of the Maclaurin series. With t_k the k-th term of f, t_k = t_{k−1} x³/((3k−1)(3k)) and f′ = x² Σ_{k≥1} t_{k−1}/(3k−1); with w_k = (k-th term of g)/x,
    /// w_k = w_{k−1} x³/((3k)(3k+1)), g = x Σ w_k and g′ = Σ (3k+1) w_k. Neither form divides by x.
    /// </summary>
    private static (double F, double FPrime, double G, double GPrime) AirySeries(double x)
    {
        var cube = x * x * x;
        double t = 1, f = 1, fpSum = 0, w = 1, gSum = 1, gp = 1;
        for (var k = 1; k < 4000; k++)
        {
            fpSum += t / (3 * k - 1);
            t *= cube / ((3.0 * k - 1) * (3.0 * k));
            f += t;
            w *= cube / ((3.0 * k) * (3.0 * k + 1));
            gSum += w;
            gp += (3 * k + 1) * w;
            if (Math.Abs(t) <= 1e-18 * Math.Abs(f) && Math.Abs(w) * (3 * k + 1) <= 1e-18 * Math.Abs(gp) && Math.Abs(t) <= 1e-18 * Math.Abs(fpSum)) break;
        }
        return (f, x * x * fpSum, x * gSum, gp);
    }

    private static (double Ai, double AiPrime, double Bi, double BiPrime) AiryNegative(double z)
    {
        var zeta = 2.0 / 3.0 * z * Math.Sqrt(z);
        var jp13 = BesselJReal(1.0 / 3.0, zeta);
        var jm13 = BesselJReal(-1.0 / 3.0, zeta);
        var jp23 = BesselJReal(2.0 / 3.0, zeta);
        var jm23 = BesselJReal(-2.0 / 3.0, zeta);
        var root = Math.Sqrt(z);
        return (
            root / 3 * (jp13 + jm13),
            z / 3 * (jp23 - jm23),
            root / Math.Sqrt(3) * (jm13 - jp13),
            z / Math.Sqrt(3) * (jm23 + jp23));
    }
}
