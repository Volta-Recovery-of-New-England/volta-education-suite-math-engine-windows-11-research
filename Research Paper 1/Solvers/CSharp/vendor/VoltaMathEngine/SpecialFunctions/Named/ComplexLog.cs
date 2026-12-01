using System.Numerics;

namespace VoltaMathEngine.SpecialFunctions.Named;

/// <summary>
/// The principal logarithm of a finite complex number whose modulus may not be a double: when both parts are near the largest double, |z| overflows,
/// and ln|z| is then formed from the larger part without forming |z|.
/// </summary>
internal static class ComplexLog
{
    /// <summary>ln|z| for a finite z.</summary>
    internal static double LogModulus(Complex z)
    {
        var modulus = Complex.Abs(z);
        if (!double.IsInfinity(modulus)) return Math.Log(modulus);
        var big = Math.Max(Math.Abs(z.Real), Math.Abs(z.Imaginary));
        var ratio = Math.Min(Math.Abs(z.Real), Math.Abs(z.Imaginary)) / big;
        return Math.Log(big) + 0.5 * Math.Log(1 + ratio * ratio);
    }

    /// <summary>ln z = ln|z| + i arg z with arg z in (−π, π].</summary>
    internal static Complex Log(Complex z) => new(LogModulus(z), z.Phase);

    /// <summary>1/z for a finite nonzero z, also when |z| is beyond the largest double (the result is then subnormal and has lost relative accuracy).</summary>
    internal static Complex Reciprocal(Complex z) =>
        double.IsInfinity(Complex.Abs(z)) ? Complex.FromPolarCoordinates(Math.Exp(-LogModulus(z)), -z.Phase) : 1 / z;
}
