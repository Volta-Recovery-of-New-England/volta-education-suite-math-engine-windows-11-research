using System.Numerics;

namespace VoltaMathEngine.Numerics;

public readonly struct Rational : IEquatable<Rational>, IComparable<Rational>
{
    public Rational(BigInteger numerator, BigInteger denominator)
    {
        if (denominator.IsZero) throw new DivideByZeroException("Rational denominator cannot be zero.");
        if (denominator.Sign < 0) { numerator = -numerator; denominator = -denominator; }
        var gcd = BigInteger.GreatestCommonDivisor(BigInteger.Abs(numerator), denominator);
        Numerator = numerator / gcd; Denominator = denominator / gcd;
    }
    public BigInteger Numerator { get; }
    public BigInteger Denominator { get; }
    /// <summary>
    /// The nearest double. Dividing the two parts as doubles fails once either passes about 1.8e308 (a degree-170 Legendre value at a decimal point
    /// has parts of thousands of digits), so each part keeps its leading 64 bits and the power of two is put back afterwards.
    /// </summary>
    public double ToDouble()
    {
        var a = Math.Max(0L, (long)Numerator.GetBitLength() - 64);
        var b = Math.Max(0L, (long)Denominator.GetBitLength() - 64);
        if (a == 0 && b == 0) return (double)Numerator / (double)Denominator;
        var quotient = (double)(Numerator >> (int)a) / (double)(Denominator >> (int)b);
        return Math.ScaleB(quotient, (int)Math.Clamp(a - b, int.MinValue, int.MaxValue));
    }
    public static Rational Zero => new(0, 1);
    public static Rational One => new(1, 1);
    public static Rational operator +(Rational a, Rational b)
    {
        var denominatorGcd = BigInteger.GreatestCommonDivisor(a.Denominator, b.Denominator);
        var leftScale = b.Denominator / denominatorGcd;
        var rightScale = a.Denominator / denominatorGcd;
        return new(a.Numerator * leftScale + b.Numerator * rightScale, a.Denominator * leftScale);
    }
    public static Rational operator -(Rational a, Rational b)
    {
        var denominatorGcd = BigInteger.GreatestCommonDivisor(a.Denominator, b.Denominator);
        var leftScale = b.Denominator / denominatorGcd;
        var rightScale = a.Denominator / denominatorGcd;
        return new(a.Numerator * leftScale - b.Numerator * rightScale, a.Denominator * leftScale);
    }
    public static Rational operator *(Rational a, Rational b)
    {
        var leftGcd = BigInteger.GreatestCommonDivisor(BigInteger.Abs(a.Numerator), b.Denominator);
        var rightGcd = BigInteger.GreatestCommonDivisor(BigInteger.Abs(b.Numerator), a.Denominator);
        return new((a.Numerator / leftGcd) * (b.Numerator / rightGcd), (a.Denominator / rightGcd) * (b.Denominator / leftGcd));
    }
    public static Rational operator /(Rational a, Rational b)
    {
        if (b.Numerator.IsZero) throw new DivideByZeroException("Cannot divide by zero.");
        var numeratorGcd = BigInteger.GreatestCommonDivisor(BigInteger.Abs(a.Numerator), BigInteger.Abs(b.Numerator));
        var denominatorGcd = BigInteger.GreatestCommonDivisor(a.Denominator, b.Denominator);
        return new((a.Numerator / numeratorGcd) * (b.Denominator / denominatorGcd), (a.Denominator / denominatorGcd) * (b.Numerator / numeratorGcd));
    }
    public static Rational operator -(Rational value) => new(-value.Numerator, value.Denominator);
    public bool Equals(Rational other) => Numerator == other.Numerator && Denominator == other.Denominator;
    public override bool Equals(object? obj) => obj is Rational other && Equals(other);
    public override int GetHashCode() => HashCode.Combine(Numerator, Denominator);
    public int CompareTo(Rational other) => (Numerator * other.Denominator).CompareTo(other.Numerator * Denominator);
    public static bool operator ==(Rational left, Rational right) => left.Equals(right);
    public static bool operator !=(Rational left, Rational right) => !left.Equals(right);
    public static bool operator <(Rational left, Rational right) => left.CompareTo(right) < 0;
    public static bool operator <=(Rational left, Rational right) => left.CompareTo(right) <= 0;
    public static bool operator >(Rational left, Rational right) => left.CompareTo(right) > 0;
    public static bool operator >=(Rational left, Rational right) => left.CompareTo(right) >= 0;
    public override string ToString() => Denominator == BigInteger.One ? Numerator.ToString() : $"{Numerator}/{Denominator}";
}
