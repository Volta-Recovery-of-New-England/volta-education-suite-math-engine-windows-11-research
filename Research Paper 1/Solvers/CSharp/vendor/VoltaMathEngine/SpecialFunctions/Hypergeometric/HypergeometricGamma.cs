using System.Numerics;

namespace VoltaMathEngine.SpecialFunctions.Hypergeometric;

/// <summary>Codes this area returns for requests it cannot value, and the labels it puts on values it can.</summary>
internal static class HypergeometricCodes
{
    internal const string DivergentNoSeries = "divergent:no-series-value";
    internal const string DefinedBy = "defined-by:DLMF-16.5.1";
    internal const string LowerPole = "pole:lower-parameter";
    internal const string TerminatingBeforePole = "terminating-before-pole";
    internal const string AmbiguousSide = "ambiguous:branch-cut-side";
    internal const string InvalidMeijer = "invalid:meijer-parameters";
    internal const string CoincidentPoles = "unsupported:meijer-coincident-poles";
    internal const string NoContour = "unsupported:meijer-no-contour";
    internal const string BoundaryAbsolute = "boundary:absolute";
    internal const string BoundaryConditional = "boundary:conditional";
    internal const string BoundaryDivergent = "boundary:divergent";
    internal const string UnitPoint = "singular:unit-point";
    internal const string Invalid = "unsupported:invalid-argument";
    internal const string Pole = "pole";
    internal const string Overflow = "resource-limited:overflow";
    internal const string Underflow = "resource-limited:underflow";
    internal const string ResourceLimited = "resource-limited";
    internal const string SizeLimit = "unsupported:size-limit";
}

/// <summary>Gamma, log-gamma and reciprocal gamma of a complex number in double precision.</summary>
internal static class HypergeometricGamma
{
    // B(2k) / (2k (2k - 1)) for k = 1..9: the coefficients of the Stirling series in 1/z^(2k - 1).
    private static readonly double[] Stirling =
    [
        1.0 / 12, -1.0 / 360, 1.0 / 1260, -1.0 / 1680, 1.0 / 1188, -691.0 / 360360, 1.0 / 156, -3617.0 / 122400, 43867.0 / 244188,
    ];

    /// <summary>True when z is 0, -1, -2, ..., where gamma has a pole.</summary>
    internal static bool IsPole(Complex z) => z.Imaginary == 0 && z.Real <= 0 && Math.Floor(z.Real) == z.Real;

    /// <summary>True when z is a nonpositive integer.</summary>
    internal static bool IsNonpositiveInteger(Complex z) => IsPole(z);

    internal static bool IsInteger(Complex z) => z.Imaginary == 0 && Math.Floor(z.Real) == z.Real;

    /// <summary>A value whose exponential is gamma(z); the branch is not fixed. At a pole the real part is +infinity.</summary>
    internal static Complex LogGamma(Complex z)
    {
        if (IsPole(z)) return new Complex(double.PositiveInfinity, 0);
        if (z.Real < 0.5) return Math.Log(Math.PI) - LogSinPi(z) - LogGamma(1 - z);
        var shift = Complex.Zero;
        while (z.Real < 18)
        {
            shift += Complex.Log(z);
            z += 1;
        }
        var inverse = 1 / z;
        var square = inverse * inverse;
        var series = Complex.Zero;
        var power = inverse;
        foreach (var coefficient in Stirling)
        {
            series += coefficient * power;
            power *= square;
        }
        return (z - 0.5) * Complex.Log(z) - z + 0.5 * Math.Log(2 * Math.PI) + series - shift;
    }

    /// <summary>A logarithm of sin(pi z), with z reduced by the nearest integer first (exactly) so that the value keeps its relative accuracy next to an integer.</summary>
    private static Complex LogSinPi(Complex z)
    {
        var n = Math.Round(z.Real);
        var w = Math.PI * new Complex(z.Real - n, z.Imaginary);
        // Near the real axis sin itself is accurate; the exponential form below would cancel in 1 - e^(2iw) when w is small.
        var value = Math.Abs(w.Imaginary) < 1 ? Complex.Log(Complex.Sin(w)) : LogSine(w);
        return Math.IEEERemainder(n, 2) == 0 ? value : value + new Complex(0, Math.PI);
    }

    /// <summary>A logarithm of sin(w) that does not overflow when w is far from the real axis.</summary>
    private static Complex LogSine(Complex w)
    {
        var i = Complex.ImaginaryOne;
        if (w.Imaginary >= 0) return Complex.Log(i / 2) - i * w + Complex.Log(1 - Complex.Exp(2 * i * w));
        return -Complex.Log(2 * i) + i * w + Complex.Log(1 - Complex.Exp(-2 * i * w));
    }

    /// <summary>Gamma(z); the pole values are NaN.</summary>
    internal static Complex Gamma(Complex z) => IsPole(z) ? new Complex(double.NaN, double.NaN) : Complex.Exp(LogGamma(z));

    /// <summary>1 / Gamma(z), which is entire and zero at the poles of gamma.</summary>
    internal static Complex ReciprocalGamma(Complex z) => IsPole(z) ? Complex.Zero : Complex.Exp(-LogGamma(z));

    /// <summary>The Pochhammer symbol (z)_n for a nonnegative integer n, as a product.</summary>
    internal static Complex Pochhammer(Complex z, int n)
    {
        var product = Complex.One;
        for (var k = 0; k < n; k++) product *= z + k;
        return product;
    }
}
