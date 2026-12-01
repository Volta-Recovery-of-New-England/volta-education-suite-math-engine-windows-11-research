using System.Numerics;
using VoltaMathEngine.NumericalMethods.Approximation;

namespace VoltaMathEngine.SpecialFunctions.Named;

/// <summary>Which normalization of the Fresnel integrals is meant.</summary>
public enum FresnelNormalization
{
    /// <summary>C(z) = ∫ cos(πt²/2) dt and S(z) = ∫ sin(πt²/2) dt, from 0 to z (DLMF 7.2.7 and 7.2.8). The default.</summary>
    PiOverTwo,

    /// <summary>C(z) = ∫ cos(t²) dt and S(z) = ∫ sin(t²) dt, from 0 to z.</summary>
    Unscaled,
}

/// <summary>
/// The Fresnel integrals S and C for complex arguments. Both are entire and odd, with C(∞) = S(∞) = 1/2 along the real axis in the default normalization.
/// The normalization is a convention and is stated in every result: the default follows DLMF 7.2.7 and 7.2.8 (πt²/2), and the other one (t²) is a separate convention.
/// Evaluation: the Maclaurin series C(z) = z Σ_{n even} (−1)^(n/2) yⁿ/(n!(2n+1)), S(z) = z Σ_{n odd} (−1)^((n−1)/2) yⁿ/(n!(2n+1)) with y = πz²/2, in 400-bit
/// fixed point while |y| ≤ 150, and for larger |y| the identity C(z) + iS(z) = ((1+i)/2) erf((1−i)√π z/2) (and its conjugate partner), with erfc taken from its
/// asymptotic series, whose smallest term is about e^(−|y|). The oscillating factor exp(±iπz²/2) is formed with the phase reduced exactly.
/// </summary>
public static class FresnelIntegrals
{
    private const double YLimit = 150;

    private static string Convention(FresnelNormalization normalization) => normalization == FresnelNormalization.PiOverTwo
        ? "Convention: normalization pi t^2/2 (DLMF 7.2.7, 7.2.8): C(z) = integral from 0 to z of cos(pi t^2/2) dt and S(z) = integral from 0 to z of sin(pi t^2/2) dt; entire and odd."
        : "Convention: normalization t^2: C(z) = integral from 0 to z of cos(t^2) dt and S(z) = integral from 0 to z of sin(t^2) dt, equal to sqrt(pi/2) times the pi t^2/2 integral at z sqrt(2/pi); entire and odd.";

    /// <summary>S(z).</summary>
    public static NamedValue S(Complex z, FresnelNormalization normalization = FresnelNormalization.PiOverTwo) => Evaluate(z, normalization, false);

    /// <summary>C(z).</summary>
    public static NamedValue C(Complex z, FresnelNormalization normalization = FresnelNormalization.PiOverTwo) => Evaluate(z, normalization, true);

    private static NamedValue Evaluate(Complex z, FresnelNormalization normalization, bool cosine)
    {
        var convention = Convention(normalization);
        if (!double.IsFinite(z.Real) || !double.IsFinite(z.Imaginary)) return NamedValue.Refuse("domain:outside-supported", "The argument must be finite.");
        if (z == Complex.Zero) return NamedValue.Ok(0, ApproximationStatus.Exact, convention, cosine ? "C(0) = 0." : "S(0) = 0.");
        var scale = normalization == FresnelNormalization.PiOverTwo ? 1 : Math.Sqrt(2 / Math.PI);
        var argument = z * scale;
        var value = Raw(argument, cosine, normalization == FresnelNormalization.Unscaled ? z : null, out var method);
        if (normalization == FresnelNormalization.Unscaled) value /= scale;
        if (!double.IsFinite(value.Real) || !double.IsFinite(value.Imaginary)) return NamedValue.Refuse("resource-limited", "The value does not fit in a double.");
        return NamedValue.Ok(value, ApproximationStatus.Numerical, convention, ApproximationStatuses.StatusLine(ApproximationStatus.Numerical), "Method: " + method + ".");
    }

    private static Complex Raw(Complex z, bool cosine, Complex? original, out string method)
    {
        var y = Math.PI / 2 * Complex.Abs(z) * Complex.Abs(z);
        if (y <= YLimit)
        {
            method = "Maclaurin series" + (y < 2 ? " in double precision" : " in 400-bit fixed point");
            return y < 2 ? DoubleSeries(z, cosine) : FixedSeries(z, cosine);
        }
        method = "erf relation with the asymptotic series of erfc";
        // C(z) + i S(z) = ((1+i)/2) erf(w) with w = (1-i) sqrt(pi) z / 2, and C(z) - i S(z) = ((1-i)/2) erf(i w).
        var c = Math.Sqrt(Math.PI) / 2;
        var w = new Complex(c, -c) * z;
        var plus = new Complex(0.5, 0.5) * Erf(w, z, 1, original);
        var minus = new Complex(0.5, -0.5) * Erf(Complex.ImaginaryOne * w, z, -1, original);
        return cosine ? (plus + minus) / 2 : (plus - minus) / new Complex(0, 2);
    }

    private static Complex DoubleSeries(Complex z, bool cosine)
    {
        var y = Math.PI / 2 * z * z;
        var t = Complex.One;
        var sum = Complex.Zero;
        for (var n = 0; n < 80; n++)
        {
            if (n > 0) t = t * y / n;
            if ((n % 2 == 0) == cosine)
            {
                var k = cosine ? n / 2 : (n - 1) / 2;
                var term = t / (2 * n + 1);
                sum += k % 2 == 0 ? term : -term;
            }
            if (n > 4 && Complex.Abs(t) < 1e-20) break;
        }
        return z * sum;
    }

    private static Complex FixedSeries(Complex z, bool cosine)
    {
        var x = FixedComplex.From(z);
        var square = x * x;
        var halfPi = FixedMath.Pi / 2;
        var y = new FixedComplex(FixedMath.Mul(square.Re, halfPi), FixedMath.Mul(square.Im, halfPi));
        var t = FixedComplex.One;
        var sum = FixedComplex.Zero;
        var tolerance = BigInteger.One << 8;
        var limit = 2 * Complex.Abs(y.ToComplex()) + 20;
        for (var n = 0; n < 100_000; n++)
        {
            if (n > 0) t = t * y / n;
            if ((n % 2 == 0) == cosine)
            {
                var k = cosine ? n / 2 : (n - 1) / 2;
                var term = t / (2 * n + 1);
                sum += k % 2 == 0 ? term : FixedComplex.Zero - term;
            }
            if (n > limit && t.Size < tolerance) break;
        }
        return (x * sum).ToComplex();
    }

    /// <summary>
    /// erf(w) for the argument w = ((1 ∓ i) √π/2) z with |w|² large. For Re w ≥ 0 it is 1 − erfc(w), and erfc(w) = e^(−w²)/(w√π) Σ (−1)^k (2k−1)!!/(2w²)^k;
    /// for Re w &lt; 0 the oddness of erf is used. e^(−w²) is exp(i·sign·πz²/2) with the phase reduced exactly.
    /// </summary>
    private static Complex Erf(Complex w, Complex z, int sign, Complex? original)
    {
        if (w.Real < 0) return -Erf(-w, z, sign, original);
        var exponential = original is { } exact ? ExpPhaseUnscaled(exact, sign) : ExpPhase(z, sign);
        var twoW2 = 2 * w * w;
        var term = Complex.One;
        var sum = Complex.One;
        var previous = double.MaxValue;
        for (var k = 1; k < 400; k++)
        {
            term *= -(2 * k - 1) / twoW2;
            var size = Complex.Abs(term);
            if (size > previous) break;
            previous = size;
            sum += term;
            if (size < 1e-18) break;
        }
        var erfc = exponential / (w * Math.Sqrt(Math.PI)) * sum;
        return 1 - erfc;
    }

    /// <summary>exp(sign · i x²) for the original argument x of the t² normalization, with x² reduced modulo 2π in 400-bit fixed point so the phase stays exact for large |x|.</summary>
    internal static Complex ExpPhaseUnscaled(Complex x, int sign)
    {
        var fixedX = FixedComplex.From(x);
        var square = fixedX * fixedX;
        var twoPi = 2 * FixedMath.Pi;
        var reduced = square.Re % twoPi;
        var phase = sign * FixedMath.ToDouble(reduced);
        var damping = Math.Exp(-sign * 2 * x.Real * x.Imaginary);
        return damping * new Complex(Math.Cos(phase), Math.Sin(phase));
    }

    /// <summary>exp(sign · iπ z²/2), with the real part of z² reduced modulo 4 exactly so that the phase is accurate for large |z|.</summary>
    internal static Complex ExpPhase(Complex z, int sign)
    {
        var a = z.Real;
        var b = z.Imaginary;
        var pa = a * a;
        var ea = Math.FusedMultiplyAdd(a, a, -pa);
        var pb = b * b;
        var eb = Math.FusedMultiplyAdd(b, b, -pb);
        var reduced = Math.IEEERemainder(pa, 4) - Math.IEEERemainder(pb, 4) + ea - eb;
        var phase = sign * Math.PI / 2 * reduced;
        var damping = Math.Exp(-sign * Math.PI * a * b);
        return damping * new Complex(Math.Cos(phase), Math.Sin(phase));
    }
}
