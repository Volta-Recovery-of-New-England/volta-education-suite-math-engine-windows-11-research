using System.Numerics;

namespace VoltaMathEngine.Numerics;

/// <summary>Double-precision gamma and error functions of a complex argument, used to draw them (for example as the modulus surface over the plane).</summary>
internal static class ComplexSpecialFunctions
{
    private static readonly double[] Lanczos =
    [
        0.99999999999980993, 676.5203681218851, -1259.1392167224028, 771.32342877765313, -176.61502916214059,
        12.507343278686905, -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7
    ];

    internal static Complex Gamma(Complex z)
    {
        if (z.Imaginary == 0 && z.Real <= 0 && Math.Floor(z.Real) == z.Real) return new Complex(double.NaN, double.NaN);
        if (z.Real < 0.5) return Math.PI / (Complex.Sin(Math.PI * z) * Gamma(1 - z));
        z -= 1;
        var x = new Complex(Lanczos[0], 0);
        for (var i = 1; i < Lanczos.Length; i++) x += Lanczos[i] / (z + i);
        var t = z + 7.5;
        return Math.Sqrt(2 * Math.PI) * Complex.Pow(t, z + 0.5) * Complex.Exp(-t) * x;
    }

    /// <summary>
    /// erf(z). Real arguments use the real erf, which is accurate on the whole line. Elsewhere the Maclaurin series is used while it cannot cancel badly (|z| of
    /// at most 5, or z near the imaginary axis where its terms share a sign), and beyond that erf(z) = 1 - erfc(z) from the continued fraction, reflected for
    /// Re z &lt; 0.
    /// </summary>
    internal static Complex Erf(Complex z)
    {
        if (double.IsNaN(z.Real) || double.IsNaN(z.Imaginary)) return new Complex(double.NaN, double.NaN);
        if (z.Imaginary == 0) return new Complex(SpecialFunctions.RealSpecialFunctions.Erf(z.Real), 0);
        if (Complex.Abs(z) <= 5 || Math.Abs(z.Real) < 1) return ErfSeries(z);
        return z.Real > 0 ? 1 - ErfcContinuedFraction(z) : ErfcContinuedFraction(-z) - 1;
    }

    /// <summary>erfc(z), keeping relative precision in the tail: the real erfc for real arguments, the continued fraction for Re z of at least 1 and |z| above 5,
    /// and 1 - erf(z) elsewhere, where erfc(z) is not small.</summary>
    internal static Complex Erfc(Complex z)
    {
        if (double.IsNaN(z.Real) || double.IsNaN(z.Imaginary)) return new Complex(double.NaN, double.NaN);
        if (z.Imaginary == 0) return new Complex(SpecialFunctions.RealSpecialFunctions.Erfc(z.Real), 0);
        if (z.Real >= 1 && Complex.Abs(z) > 5) return ErfcContinuedFraction(z);
        return 1 - Erf(z);
    }

    private static Complex ErfSeries(Complex z)
    {
        var sum = Complex.Zero;
        var term = z;
        var square = z * z;
        for (var n = 0; n < 4000; n++)
        {
            var contribution = term / (2 * n + 1);
            sum += contribution;
            if (Complex.Abs(contribution) < 1e-17 * Math.Max(1, Complex.Abs(sum)) && n > 2 && n > square.Magnitude) break;
            term *= -square / (n + 1);
            if (!double.IsFinite(term.Real) || !double.IsFinite(term.Imaginary)) return new Complex(double.NaN, double.NaN);
        }
        return 2 / Math.Sqrt(Math.PI) * sum;
    }

    /// <summary>erfc(z) for Re z &gt; 0 by the Lentz continued fraction erfc(z) = exp(-z^2) / (sqrt(pi) (z + (1/2)/(z + 1/(z + (3/2)/(z + ...))))).</summary>
    private static Complex ErfcContinuedFraction(Complex z)
    {
        const double tiny = 1e-300;
        var f = z;
        var c = f;
        var d = Complex.Zero;
        for (var k = 1; k < 20000; k++)
        {
            var a = k / 2.0;
            d = z + a * d;
            if (d == Complex.Zero) d = tiny;
            c = z + a / c;
            if (c == Complex.Zero) c = tiny;
            d = 1 / d;
            var delta = c * d;
            f *= delta;
            if (Complex.Abs(delta - 1) < 1e-16) break;
        }
        return Complex.Exp(-z * z) / (Math.Sqrt(Math.PI) * f);
    }

    /// <summary>
    /// The Riemann zeta function: the Borwein alternating series where it converges quickly, and the functional equation to the left of
    /// Re(s) = 1/2. The pole at s = 1 is reported as undefined. Real arguments take an exact-value and log-space path (see <see cref="RealZeta"/>).
    /// </summary>
    internal static Complex Zeta(Complex s)
    {
        if (s.Imaginary == 0) return new Complex(RealZeta(s.Real), 0);
        if (s.Real < 0.5)
            return Complex.Pow(2, s) * Complex.Pow(Math.PI, s - 1) * Complex.Sin(Math.PI * s / 2) * Gamma(1 - s) * Zeta(1 - s);
        var d = BorweinCoefficients;
        var factor = d[^1];
        var total = Complex.Zero;
        for (var k = 0; k < d.Length - 1; k++) total += (k % 2 == 0 ? 1 : -1) * (d[k] - factor) / Complex.Pow(k + 1, s);
        var eta = -total / factor;
        return eta / (1 - Complex.Pow(2, 1 - s));
    }

    /// <summary>
    /// ζ(x) for real x. ζ(0) = −1/2 and the trivial zeros ζ(−2n) = 0 are returned exactly. Elsewhere left of 1/2 the functional equation
    /// ζ(x) = 2^x π^(x−1) sin(πx/2) Γ(1−x) ζ(1−x) is summed in log space, so the result overflows only when |ζ(x)| itself exceeds the double
    /// range. Near the pole, ζ(1+ε) comes from its Laurent series, which keeps full relative accuracy where 1 − 2^(1−x) cancels.
    /// </summary>
    internal static double RealZeta(double x)
    {
        // ζ(x) tends to 1 as x grows; it has no limit as x falls, and NaN stays NaN.
        if (!double.IsFinite(x)) return x > 0 ? 1 : double.NaN;
        if (x == 1) return double.NaN;
        if (Math.Abs(x - 1) < LaurentRadius) return ZetaNearPole(x - 1);
        if (x >= 0.5) return RealBorwein(x);
        if (x == 0) return -0.5;
        if (x < 0 && Math.IEEERemainder(x, 2) == 0) return 0;
        // ζ(x) = −1/2 − ln(2π)/2 · x + O(x²); below this size the x² term is under the double rounding of the result.
        if (Math.Abs(x) < 1e-8) return -0.5 - HalfLogTwoPi * x;
        // For small |x| the reflected argument 1 − x lies inside the Laurent disc, with ε = −x exact.
        var reflected = Math.Abs(x) < LaurentRadius ? ZetaNearPole(-x) : RealBorwein(1 - x);
        var sine = SinHalfPi(x);
        var logMagnitude = x * Math.Log(2) + (x - 1) * Math.Log(Math.PI) + Math.Log(Math.Abs(sine))
            + SpecialFunctions.RealSpecialFunctions.LogGamma(1 - x) + Math.Log(Math.Abs(reflected));
        return Math.Sign(sine) * Math.Sign(reflected) * Math.Exp(logMagnitude);
    }

    private const double LaurentRadius = 1e-2;
    private const double HalfLogTwoPi = 0.91893853320467274178;

    // Stieltjes constants γ_0 … γ_4.
    private static readonly double[] Stieltjes = [0.57721566490153286061, -0.072815845483676724861, -0.0096903631928723184845, 0.0020538344203033458662, 0.0023253700654673000077];

    /// <summary>ζ(1+ε) = 1/ε + Σ (−1)^n γ_n ε^n / n!; for |ε| &lt; 10^−2 the first omitted term is below 10^−15 of the result.</summary>
    private static double ZetaNearPole(double epsilon)
    {
        var sum = 0d;
        var power = 1d;
        var factorial = 1d;
        for (var n = 0; n < Stieltjes.Length; n++)
        {
            if (n > 0) { power *= -epsilon; factorial *= n; }
            sum += Stieltjes[n] * power / factorial;
        }
        return 1 / epsilon + sum;
    }

    /// <summary>sin(πx/2) with the argument reduced exactly first, so odd integers give ±1 exactly and large arguments keep their phase.</summary>
    private static double SinHalfPi(double x)
    {
        var u = Math.IEEERemainder(x / 2, 2);
        if (Math.Abs(u) == 0.5) return Math.Sign(u);
        if (u > 0.5) return Math.Sin(Math.PI * (1 - u));
        if (u < -0.5) return -Math.Sin(Math.PI * (1 + u));
        return Math.Sin(Math.PI * u);
    }

    private static double RealBorwein(double x)
    {
        var d = BorweinCoefficients;
        var factor = d[^1];
        var total = 0d;
        // A power too large for a double contributes nothing, so the overflow to infinity is harmless here.
        for (var k = 0; k < d.Length - 1; k++) total += (k % 2 == 0 ? 1 : -1) * (d[k] - factor) / Math.Pow(k + 1, x);
        var eta = -total / factor;
        return eta / (1 - Math.Pow(2, 1 - x));
    }

    private static readonly double[] BorweinCoefficients = BuildBorweinCoefficients(40);

    // d_k = n * sum_{j<=k} (n + j - 1)! 4^j / ((n - j)! (2j)!), built in log space to avoid overflow.
    private static double[] BuildBorweinCoefficients(int n)
    {
        var d = new double[n + 1];
        for (var k = 0; k <= n; k++)
        {
            double sum = 0;
            for (var j = 0; j <= k; j++) sum += Math.Exp(LogFactorial(n + j - 1) + j * Math.Log(4) - LogFactorial(n - j) - LogFactorial(2 * j));
            d[k] = n * sum;
        }
        return d;
    }

    private static double LogFactorial(int n)
    {
        double sum = 0;
        for (var i = 2; i <= n; i++) sum += Math.Log(i);
        return sum;
    }
}
