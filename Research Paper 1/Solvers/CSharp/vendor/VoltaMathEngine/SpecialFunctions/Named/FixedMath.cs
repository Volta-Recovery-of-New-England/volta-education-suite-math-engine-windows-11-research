using System.Numerics;

namespace VoltaMathEngine.SpecialFunctions.Named;

/// <summary>
/// Fixed-point arithmetic on <see cref="BigInteger"/> with <see cref="Bits"/> fractional bits. The power series of the Airy functions lose about
/// log2(e^ζ) bits to cancellation, so they are summed here with far more bits than a double carries and rounded once at the end.
/// </summary>
internal static class FixedMath
{
    internal const int Bits = 400;

    internal static readonly BigInteger One = BigInteger.One << Bits;

    internal static BigInteger FromInt(long n) => new BigInteger(n) << Bits;

    internal static BigInteger FromDouble(double x)
    {
        if (x == 0 || !double.IsFinite(x)) return BigInteger.Zero;
        var bits = BitConverter.DoubleToInt64Bits(x);
        var exponent = (int)((bits >> 52) & 0x7FF);
        var mantissa = bits & 0xFFFFFFFFFFFFFL;
        if (exponent == 0) exponent++; else mantissa |= 1L << 52;
        var shift = exponent - 1075 + Bits;
        var value = new BigInteger(mantissa);
        value = shift >= 0 ? value << shift : value >> -shift;
        return bits < 0 ? -value : value;
    }

    internal static double ToDouble(BigInteger v)
    {
        if (v.IsZero) return 0;
        var length = (int)BigInteger.Abs(v).GetBitLength();
        if (length <= 62) return Math.ScaleB((double)v, -Bits);
        var shift = length - 62;
        return Math.ScaleB((double)(v >> shift), shift - Bits);
    }

    internal static BigInteger Mul(BigInteger a, BigInteger b) => (a * b) >> Bits;

    internal static BigInteger ISqrt(BigInteger n)
    {
        if (n.Sign <= 0) return BigInteger.Zero;
        var x = BigInteger.One << (int)((n.GetBitLength() + 1) / 2);
        while (true)
        {
            var y = (x + n / x) >> 1;
            if (y >= x) return x;
            x = y;
        }
    }

    /// <summary>The integer k-th root, rounded down.</summary>
    internal static BigInteger IRoot(BigInteger n, int k)
    {
        if (n.Sign <= 0) return BigInteger.Zero;
        var x = BigInteger.One << (int)((n.GetBitLength() + k - 1) / k);
        while (true)
        {
            var y = ((k - 1) * x + n / BigInteger.Pow(x, k - 1)) / k;
            if (y >= x) return x;
            x = y;
        }
    }

    internal static BigInteger Sqrt(BigInteger a) => ISqrt(a << Bits);

    internal static BigInteger Root(BigInteger a, int k) => IRoot(a << ((k - 1) * Bits), k);

    private static BigInteger ArctanInverse(int n)
    {
        var power = One / n;
        var square = (BigInteger)n * n;
        var sum = power;
        for (var k = 1; ; k++)
        {
            power /= square;
            if (power.IsZero) break;
            var term = power / (2 * k + 1);
            sum += k % 2 == 0 ? term : -term;
        }
        return sum;
    }

    /// <summary>π by Machin's formula.</summary>
    internal static readonly BigInteger Pi = 16 * ArctanInverse(5) - 4 * ArctanInverse(239);

    /// <summary>
    /// Γ(1/3), from the singular value K(sin 15°) = 3^(1/4) Γ(1/3)³ / (2^(7/3) π) with K = π / (2 AGM(1, cos 15°)).
    /// </summary>
    internal static readonly BigInteger GammaThird = ComputeGammaThird();

    private static BigInteger ComputeGammaThird()
    {
        var kPrime = (Sqrt(FromInt(6)) + Sqrt(FromInt(2))) / 4;
        var a = One;
        var b = kPrime;
        for (var i = 0; i < 64; i++)
        {
            var next = (a + b) >> 1;
            b = Sqrt(Mul(a, b));
            a = next;
            if (BigInteger.Abs(a - b) < 16) break;
        }
        var k = Pi * One / (2 * a);
        var twoToSevenThirds = 4 * Root(FromInt(2), 3);
        var cube = Mul(Mul(twoToSevenThirds, Pi), k) * One / Root(FromInt(3), 4);
        return Root(cube, 3);
    }

    /// <summary>ln 2 = 2 atanh(1/3).</summary>
    internal static readonly BigInteger Ln2 = AtanhSeries(One / 3);

    /// <summary>2 atanh(s) = 2 (s + s³/3 + s⁵/5 + …) for a fixed-point s with |s| &lt; 1.</summary>
    private static BigInteger AtanhSeries(BigInteger s)
    {
        var square = Mul(s, s);
        var power = s;
        var sum = s;
        for (var k = 1; k < 4000; k++)
        {
            power = Mul(power, square);
            if (BigInteger.Abs(power) <= 1) break;
            sum += power / (2 * k + 1);
        }
        return 2 * sum;
    }

    /// <summary>The natural logarithm of a positive fixed-point value.</summary>
    internal static BigInteger Ln(BigInteger v)
    {
        var exponent = (int)v.GetBitLength() - Bits;
        var m = exponent >= 0 ? v >> exponent : v << -exponent;
        // m is in [0.5, 1); move it to [0.75, 1.5).
        if (m < One * 3 / 4) { m <<= 1; exponent--; }
        var s = (m - One) * One / (m + One);
        return exponent * Ln2 + AtanhSeries(s);
    }

    /// <summary>The arctangent of a fixed-point value, by three halvings of the angle and the Maclaurin series.</summary>
    internal static BigInteger Atan(BigInteger t)
    {
        var halvings = 4;
        for (var i = 0; i < halvings; i++)
            t = t * One / (One + Sqrt(One + Mul(t, t)));
        var square = Mul(t, t);
        var power = t;
        var sum = t;
        for (var k = 1; k < 4000; k++)
        {
            power = Mul(power, square);
            if (BigInteger.Abs(power) <= 1) break;
            var term = power / (2 * k + 1);
            sum += k % 2 == 0 ? term : -term;
        }
        return sum << halvings;
    }

    /// <summary>The angle of the point (x, y), in (−π, π].</summary>
    internal static BigInteger Atan2(BigInteger y, BigInteger x)
    {
        if (x.IsZero && y.IsZero) return BigInteger.Zero;
        if (x.IsZero) return y.Sign > 0 ? Pi / 2 : -Pi / 2;
        if (BigInteger.Abs(y) > BigInteger.Abs(x))
            return (y.Sign > 0 ? Pi / 2 : -Pi / 2) - Atan(x * One / y);
        var angle = Atan(y * One / x);
        if (x.Sign > 0) return angle;
        return y.Sign >= 0 ? angle + Pi : angle - Pi;
    }

    /// <summary>Euler's constant by the Brent–McMillan method with N = 75; the neglected term is below π e^(−300).</summary>
    internal static readonly BigInteger EulerGamma = ComputeEulerGamma();

    private static BigInteger ComputeEulerGamma()
    {
        const int n = 75;
        var term = One;
        var harmonic = BigInteger.Zero;
        var a = BigInteger.Zero;
        var b = One;
        var nSquared = (long)n * n;
        for (var k = 1; k < 2000; k++)
        {
            term = term * nSquared / ((long)k * k);
            harmonic += One / k;
            a += Mul(term, harmonic);
            b += term;
            if (k > 2 * n && term.IsZero) break;
        }
        return a * One / b - Ln(FromInt(n));
    }

    /// <summary>The principal logarithm of a double-precision complex number, evaluated exactly from its inputs. A negative real number takes the angle +π or −π given by <paramref name="below"/>.</summary>
    internal static (BigInteger Re, BigInteger Im) Log(Complex z, bool below)
    {
        var x = FromDouble(z.Real);
        var y = FromDouble(z.Imaginary);
        var norm = Mul(x, x) + Mul(y, y);
        var re = Ln(norm) / 2;
        BigInteger im;
        if (z.Imaginary == 0 && z.Real < 0) im = below ? -Pi : Pi;
        else im = Atan2(y, x);
        return (re, im);
    }

    /// <summary>Ai(0) = 1 / (3^(2/3) Γ(2/3)) = Γ(1/3) / (2π 3^(1/6)).</summary>
    internal static readonly BigInteger AiryC1 = GammaThird * One / Mul(2 * Pi, Root(FromInt(3), 6));

    /// <summary>−Ai′(0) = 1 / (3^(1/3) Γ(1/3)).</summary>
    internal static readonly BigInteger AiryC2 = One * One / Mul(Root(FromInt(3), 3), GammaThird);
}

/// <summary>A complex number in the fixed-point format of <see cref="FixedMath"/>.</summary>
internal readonly record struct FixedComplex(BigInteger Re, BigInteger Im)
{
    internal static FixedComplex From(Complex z) => new(FixedMath.FromDouble(z.Real), FixedMath.FromDouble(z.Imaginary));

    internal static readonly FixedComplex Zero = new(BigInteger.Zero, BigInteger.Zero);

    internal static readonly FixedComplex One = new(FixedMath.One, BigInteger.Zero);

    internal Complex ToComplex() => new(FixedMath.ToDouble(Re), FixedMath.ToDouble(Im));

    public static FixedComplex operator +(FixedComplex a, FixedComplex b) => new(a.Re + b.Re, a.Im + b.Im);

    public static FixedComplex operator -(FixedComplex a, FixedComplex b) => new(a.Re - b.Re, a.Im - b.Im);

    public static FixedComplex operator *(FixedComplex a, FixedComplex b) =>
        new((a.Re * b.Re - a.Im * b.Im) >> FixedMath.Bits, (a.Re * b.Im + a.Im * b.Re) >> FixedMath.Bits);

    public static FixedComplex operator *(FixedComplex a, BigInteger scalar) => new(a.Re * scalar, a.Im * scalar);

    public static FixedComplex operator /(FixedComplex a, BigInteger scalar) => new(a.Re / scalar, a.Im / scalar);

    /// <summary>The larger of the two absolute components, a cheap size measure.</summary>
    internal BigInteger Size => BigInteger.Max(BigInteger.Abs(Re), BigInteger.Abs(Im));
}
