using System.Numerics;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Polytopes;

/// <summary>A refusal from the polytope library: a code from <see cref="PolytopeCodes"/> and a sentence.</summary>
internal sealed class PolytopeRefusal(string code, string message) : Exception(message)
{
    public string Code { get; } = code;
}

/// <summary>
/// An exact element a + b√5 of the field Q(√5). Every polytope computation runs in this field, so rational polytopes and the icosahedral family
/// share one code path; a rational number is the case b = 0, and it takes the rational fast path. The order is exact: the sign of a + b√5 is
/// decided by comparing a² with 5b².
/// </summary>
internal readonly struct Q5 : IEquatable<Q5>, IComparable<Q5>
{
    public Q5(Rational a, Rational b) { A = a; B = b; }
    public Q5(Rational a) { A = a; B = Rational.Zero; }

    public Rational A { get; }
    public Rational B { get; }

    public static Q5 Zero => new(Rational.Zero);
    public static Q5 One => new(Rational.One);
    public static Q5 Sqrt5 => new(Rational.Zero, Rational.One);
    public static Q5 Of(long value) => new(new Rational(value, 1));
    public static Q5 Of(long numerator, long denominator) => new(new Rational(numerator, denominator));

    public bool IsRational => B.Numerator.IsZero;
    public bool IsZero => A.Numerator.IsZero && B.Numerator.IsZero;

    public int Sign
    {
        get
        {
            int sa = A.Numerator.Sign, sb = B.Numerator.Sign;
            if (sb == 0) return sa;
            if (sa == 0) return sb;
            if (sa == sb) return sa;
            var a2 = A * A;
            var b2 = new Rational(5, 1) * B * B;
            return a2 > b2 ? sa : sb;
        }
    }

    public static Q5 operator +(Q5 x, Q5 y) => x.IsRational && y.IsRational ? new(x.A + y.A) : new(x.A + y.A, x.B + y.B);
    public static Q5 operator -(Q5 x, Q5 y) => x.IsRational && y.IsRational ? new(x.A - y.A) : new(x.A - y.A, x.B - y.B);
    public static Q5 operator -(Q5 x) => new(-x.A, -x.B);
    public static Q5 operator *(Q5 x, Q5 y)
        => x.IsRational && y.IsRational ? new(x.A * y.A) : new(x.A * y.A + new Rational(5, 1) * x.B * y.B, x.A * y.B + x.B * y.A);
    public static Q5 operator /(Q5 x, Q5 y)
    {
        if (y.IsZero) throw new DivideByZeroException("Division by zero in Q(√5).");
        if (y.IsRational) return x.IsRational ? new(x.A / y.A) : new(x.A / y.A, x.B / y.A);
        var norm = y.A * y.A - new Rational(5, 1) * y.B * y.B;
        return x * new Q5(y.A / norm, -y.B / norm);
    }
    public static bool operator ==(Q5 x, Q5 y) => x.Equals(y);
    public static bool operator !=(Q5 x, Q5 y) => !x.Equals(y);
    public static bool operator <(Q5 x, Q5 y) => (x - y).Sign < 0;
    public static bool operator >(Q5 x, Q5 y) => (x - y).Sign > 0;
    public static bool operator <=(Q5 x, Q5 y) => (x - y).Sign <= 0;
    public static bool operator >=(Q5 x, Q5 y) => (x - y).Sign >= 0;

    public Q5 Abs => Sign < 0 ? -this : this;
    public double ToDouble() => A.ToDouble() + B.ToDouble() * Math.Sqrt(5);
    public bool Equals(Q5 other) => A == other.A && B == other.B;
    public override bool Equals(object? obj) => obj is Q5 other && Equals(other);
    public override int GetHashCode() => HashCode.Combine(A, B);
    public int CompareTo(Q5 other) => (this - other).Sign;

    public override string ToString()
    {
        if (IsRational) return A.ToString();
        var b = B.Numerator.Sign < 0 ? -B : B;
        var surd = b == Rational.One ? "√5" : $"{b}√5";
        if (A.Numerator.IsZero) return (B.Numerator.Sign < 0 ? "-" : "") + surd;
        return $"{A}{(B.Numerator.Sign < 0 ? "-" : "+")}{surd}";
    }

    /// <summary>The exact square root when the value is the square of a rational, else null.</summary>
    public static Rational? RationalSqrt(Rational value)
    {
        if (value.Numerator.Sign < 0) return null;
        var n = IntegerSqrt(value.Numerator);
        var d = IntegerSqrt(value.Denominator);
        return n * n == value.Numerator && d * d == value.Denominator ? new Rational(n, d) : null;
    }

    public static BigInteger IntegerSqrt(BigInteger n)
    {
        if (n.Sign <= 0) return BigInteger.Zero;
        var x = (BigInteger)Math.Sqrt((double)n);
        while (x * x > n) x--;
        while ((x + 1) * (x + 1) <= n) x++;
        return x;
    }
}
