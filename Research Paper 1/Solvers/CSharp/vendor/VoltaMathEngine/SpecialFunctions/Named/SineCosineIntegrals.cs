using System.Numerics;
using VoltaMathEngine.NumericalMethods.Approximation;

namespace VoltaMathEngine.SpecialFunctions.Named;

/// <summary>
/// The sine and cosine integrals Si, Ci and the hyperbolic Shi, Chi for complex arguments (DLMF 6.2(ii)).
/// Si(z) = ∫ from 0 to z of sin t / t dt and Shi(z) = ∫ from 0 to z of sinh t / t dt are entire and odd.
/// Ci(z) = γ + ln z + ∫ from 0 to z of (cos t − 1)/t dt and Chi(z) = γ + ln z + ∫ from 0 to z of (cosh t − 1)/t dt have the principal logarithm,
/// so their cut is (−∞, 0] and an argument on it needs a side: Ci(−x ± i0) = Ci(x) ± iπ, and the same for Chi.
/// Evaluation: the Maclaurin series (400-bit fixed point for 1 ≤ |z| ≤ 100, double precision below that) and, for |z| &gt; 100, the exponential integral E₁ through
/// Si(z) = π/2 + (E₁(iz) − E₁(−iz))/(2i) and Ci(z) = −(E₁(iz) + E₁(−iz))/2 on Re z &gt; 0, the symmetries Si(−z) = −Si(z), Ci(−z) = Ci(z) ± iπ, and on the
/// imaginary axis the real functions Shi and Chi from Ei and E₁.
/// </summary>
public static class SineCosineIntegrals
{
    private const double EulerGamma = 0.57721566490153286061;

    private const double SeriesLimit = 100;

    private const string SiConvention = "Convention: Si(z) = integral from 0 to z of sin(t)/t dt, entire and odd.";
    private const string ShiConvention = "Convention: Shi(z) = integral from 0 to z of sinh(t)/t dt, entire and odd.";
    private const string CiConvention = "Convention: Ci(z) = gamma + ln z + integral from 0 to z of (cos t - 1)/t dt, principal branch, cut on (-infinity, 0]; on the cut Ci(-x +- i0) = Ci(x) +- i pi.";
    private const string ChiConvention = "Convention: Chi(z) = gamma + ln z + integral from 0 to z of (cosh t - 1)/t dt, principal branch, cut on (-infinity, 0]; on the cut Chi(-x +- i0) = Chi(x) +- i pi.";

    /// <summary>Si(z).</summary>
    public static NamedValue Si(Complex z)
    {
        if (!Finite(z)) return NamedValue.Refuse("domain:outside-supported", "The argument must be finite.");
        if (z == Complex.Zero) return NamedValue.Ok(0, ApproximationStatus.Exact, SiConvention, "Si(0) = 0.");
        return Finish(SiRaw(z, out var method), SiConvention, method);
    }

    /// <summary>Shi(z).</summary>
    public static NamedValue Shi(Complex z)
    {
        if (!Finite(z)) return NamedValue.Refuse("domain:outside-supported", "The argument must be finite.");
        if (z == Complex.Zero) return NamedValue.Ok(0, ApproximationStatus.Exact, ShiConvention, "Shi(0) = 0.");
        return Finish(ShiRaw(z, out var method), ShiConvention, method);
    }

    /// <summary>Ci(z). A negative real z lies on the cut and needs <paramref name="side"/>.</summary>
    public static NamedValue Ci(Complex z, CutSide side = CutSide.None) => Logarithmic(z, side, true);

    /// <summary>Chi(z). A negative real z lies on the cut and needs <paramref name="side"/>.</summary>
    public static NamedValue Chi(Complex z, CutSide side = CutSide.None) => Logarithmic(z, side, false);

    private static bool Finite(Complex z) => double.IsFinite(z.Real) && double.IsFinite(z.Imaginary);

    private static NamedValue Logarithmic(Complex z, CutSide side, bool cosine)
    {
        var name = cosine ? "Ci" : "Chi";
        var convention = cosine ? CiConvention : ChiConvention;
        if (!Finite(z)) return NamedValue.Refuse("domain:outside-supported", "The argument must be finite.");
        if (z == Complex.Zero) return NamedValue.Refuse("pole", $"{name}(0) is -infinity; {name}(x) - ln x tends to Euler's constant as x -> 0.");
        var onCut = z.Imaginary == 0 && z.Real < 0;
        if (onCut && side == CutSide.None)
            return NamedValue.Refuse("ambiguous:branch-cut-side", $"{name}({z.Real:R}) lies on the branch cut; give the side, above (+0i) or below (-0i).");
        var value = LogRaw(z, side, cosine, out var method);
        var result = Finish(value, convention, method);
        return onCut && !result.IsRefusal ? result.With($"Side: limit from {(side == CutSide.Above ? "above (Im z -> 0+)" : "below (Im z -> 0-)")}.") : result;
    }

    private static NamedValue Finish(Complex value, string convention, string method)
    {
        if (!Finite(value)) return NamedValue.Refuse("resource-limited", "The value does not fit in a double.");
        return NamedValue.Ok(value, ApproximationStatus.Numerical, convention, ApproximationStatuses.StatusLine(ApproximationStatus.Numerical), "Method: " + method + ".");
    }

    private const string SeriesMethod = "Maclaurin series";
    private const string FractionMethod = "relation to the exponential integral E1";

    private static Complex SiRaw(Complex z, out string method)
    {
        if (Complex.Abs(z) <= SeriesLimit) { method = SeriesMethod; return Series(z, true, true); }
        method = FractionMethod + " (continued fraction)";
        if (z.Real < 0) return -SiRaw(-z, out _);
        if (z.Real == 0) return Complex.ImaginaryOne * ShiRaw(new Complex(z.Imaginary, 0), out _);
        var a = ExponentialIntegrals.E1Value(Complex.ImaginaryOne * z);
        var b = ExponentialIntegrals.E1Value(-Complex.ImaginaryOne * z);
        return Math.PI / 2 + (a - b) / new Complex(0, 2);
    }

    private static Complex ShiRaw(Complex z, out string method)
    {
        if (Complex.Abs(z) <= SeriesLimit) { method = SeriesMethod; return Series(z, true, false); }
        method = FractionMethod + " (continued fraction)";
        if (z.Real < 0) return -ShiRaw(-z, out _);
        if (z.Imaginary == 0)
        {
            // Shi(x) = (Ei(x) + E1(x))/2 for x > 100, with no cancellation.
            var ei = ExponentialIntegrals.Ei(z.Real);
            return ei.IsRefusal ? new Complex(double.PositiveInfinity, 0) : (ei.Real + ExponentialIntegrals.E1Value(z.Real).Real) / 2;
        }
        if (z.Real == 0) return Complex.ImaginaryOne * SiRaw(new Complex(z.Imaginary, 0), out _);
        return -Complex.ImaginaryOne * SiRaw(Complex.ImaginaryOne * z, out _);
    }

    private static Complex LogRaw(Complex z, CutSide side, bool cosine, out string method)
    {
        if (Complex.Abs(z) <= SeriesLimit)
        {
            method = SeriesMethod;
            var ln = z.Imaginary == 0 && z.Real < 0 ? new Complex(Math.Log(-z.Real), side == CutSide.Below ? -Math.PI : Math.PI) : Complex.Log(z);
            return EulerGamma + ln + Series(z, false, cosine);
        }
        method = FractionMethod + " (continued fraction)";
        if (z.Real > 0)
        {
            if (cosine)
            {
                var a = ExponentialIntegrals.E1Value(Complex.ImaginaryOne * z);
                var b = ExponentialIntegrals.E1Value(-Complex.ImaginaryOne * z);
                return -(a + b) / 2;
            }
            return LogRaw(Complex.ImaginaryOne * z, CutSide.None, true, out _) - new Complex(0, Math.PI / 2);
        }
        if (z.Real < 0)
        {
            var sign = z.Imaginary == 0 ? (side == CutSide.Below ? -1 : 1) : Math.Sign(z.Imaginary);
            return LogRaw(-z, CutSide.None, cosine, out _) + new Complex(0, sign * Math.PI);
        }
        // Purely imaginary z = iy: Ci(iy) = Chi(|y|) + i pi/2 sgn(y) and Chi(iy) = Ci(|y|) + i pi/2 sgn(y).
        var s = Math.Sign(z.Imaginary);
        var x = Math.Abs(z.Imaginary);
        var real = cosine ? ChiReal(x) : LogRaw(new Complex(x, 0), CutSide.None, true, out _).Real;
        return new Complex(real, s * Math.PI / 2);
    }

    /// <summary>Chi(x) for a real x &gt; 100, from Chi(x) = (Ei(x) − E₁(x))/2.</summary>
    private static double ChiReal(double x)
    {
        var ei = ExponentialIntegrals.Ei(x);
        if (ei.IsRefusal) return double.PositiveInfinity;
        return (ei.Real - ExponentialIntegrals.E1Value(x).Real) / 2;
    }

    /// <summary>
    /// The odd series Σ s^k z^(2k+1)/((2k+1)(2k+1)!) (Si when alternating, Shi when not) or the even series Σ s^k z^(2k)/(2k (2k)!) for k ≥ 1 (the part of Ci when
    /// alternating, of Chi when not).
    /// </summary>
    private static Complex Series(Complex z, bool odd, bool alternating)
    {
        var magnitude = Complex.Abs(z);
        if (magnitude < 1) return DoubleSeries(z, odd, alternating);
        var x = FixedComplex.From(z);
        var u = FixedComplex.One;
        var sum = FixedComplex.Zero;
        var tolerance = System.Numerics.BigInteger.One << 8;
        var limit = 2 * magnitude + 10;
        for (var n = 1; n < 100_000; n++)
        {
            u = u * x / n;
            if ((n % 2 == 1) == odd)
            {
                var term = u / n;
                var negative = alternating && ((odd ? (n - 1) / 2 : n / 2) % 2 == 1);
                sum += negative ? FixedComplex.Zero - term : term;
            }
            if (n > limit && u.Size < tolerance) break;
        }
        return sum.ToComplex();
    }

    private static Complex DoubleSeries(Complex z, bool odd, bool alternating)
    {
        var u = Complex.One;
        var sum = Complex.Zero;
        for (var n = 1; n < 60; n++)
        {
            u = u * z / n;
            if ((n % 2 == 1) == odd)
            {
                var negative = alternating && ((odd ? (n - 1) / 2 : n / 2) % 2 == 1);
                var term = u / n;
                sum += negative ? -term : term;
            }
            if (n > 4 && Complex.Abs(u) < 1e-20 * Math.Max(Complex.Abs(sum), 1e-300)) break;
        }
        return sum;
    }
}
