using System.Numerics;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.DifferentialEquations.Analytic;

/// <summary>An element a + b·√D of the quadratic field Q(√D) fixed by a <see cref="QuadraticField"/>.</summary>
internal readonly record struct QNum(Rational A, Rational B)
{
    internal static QNum Zero => new(Rational.Zero, Rational.Zero);
    internal static QNum One => new(Rational.One, Rational.Zero);
    internal static QNum FromRational(Rational r) => new(r, Rational.Zero);
    internal bool IsZero => A == Rational.Zero && B == Rational.Zero;
    internal bool IsRational => B == Rational.Zero;
}

/// <summary>
/// Arithmetic in Q(√D). D is chosen the first time an irrational square root is required and then fixed; every element produced afterwards
/// lives in that one field. Requests that would need a second extension are reported as failures, never approximated.
/// </summary>
internal sealed class QuadraticField
{
    internal Rational? D { get; private set; }

    internal QNum Add(QNum x, QNum y) => new(x.A + y.A, x.B + y.B);
    internal QNum Sub(QNum x, QNum y) => new(x.A - y.A, x.B - y.B);
    internal QNum Neg(QNum x) => new(-x.A, -x.B);

    internal QNum Mul(QNum x, QNum y)
    {
        var cross = x.A * y.B + x.B * y.A;
        if (x.B == Rational.Zero || y.B == Rational.Zero) return new(x.A * y.A, cross);
        return new(x.A * y.A + D!.Value * x.B * y.B, cross);
    }

    internal QNum Scale(QNum x, Rational r) => new(x.A * r, x.B * r);

    internal QNum Inverse(QNum x)
    {
        if (x.IsZero) throw new DivideByZeroException();
        if (x.B == Rational.Zero) return new(Rational.One / x.A, Rational.Zero);
        var norm = x.A * x.A - D!.Value * x.B * x.B;
        return new(x.A / norm, -x.B / norm);
    }

    internal QNum Div(QNum x, QNum y) => Mul(x, Inverse(y));

    /// <summary>A square root of v in the field, fixing D if v is a rational number that is not a rational square and D is still free.</summary>
    internal bool TrySqrt(QNum v, out QNum root)
    {
        root = QNum.Zero;
        if (v.IsZero) return true;
        if (v.B == Rational.Zero)
        {
            if (TryRationalSqrt(v.A, out var r)) { root = QNum.FromRational(r); return true; }
            if (D is null)
            {
                var (squarefree, factor) = SquarefreeSplit(v.A);
                D = squarefree;
                root = new(Rational.Zero, factor);
                return true;
            }
            if (TryRationalSqrt(v.A / D.Value, out var q)) { root = new(Rational.Zero, q); return true; }
            return false;
        }
        if (D is null) return false;
        // (x + y√D)² = a + b√D: x² + D y² = a, 2xy = b. The norm a² − D b² must be a rational square r².
        var norm = v.A * v.A - D.Value * v.B * v.B;
        if (!TryRationalSqrt(norm, out var n)) return false;
        foreach (var sign in new[] { Rational.One, -Rational.One })
        {
            var x2 = (v.A + sign * n) / new Rational(2, 1);
            if (!TryRationalSqrt(x2, out var x) || x == Rational.Zero) continue;
            var y = v.B / (new Rational(2, 1) * x);
            var candidate = new QNum(x, y);
            if (Mul(candidate, candidate) == v) { root = candidate; return true; }
        }
        return false;
    }

    internal static bool TryRationalSqrt(Rational r, out Rational root)
    {
        root = Rational.Zero;
        if (r < Rational.Zero) return false;
        if (!TryIntegerSqrt(r.Numerator, out var n) || !TryIntegerSqrt(r.Denominator, out var d)) return false;
        root = new Rational(n, d);
        return true;
    }

    private static bool TryIntegerSqrt(BigInteger value, out BigInteger root)
    {
        root = BigInteger.Zero;
        if (value.Sign < 0) return false;
        if (value.IsZero) return true;
        var x = (BigInteger)Math.Sqrt((double)value);
        for (var i = 0; i < 200; i++)
        {
            var next = (x + value / x) / 2;
            if (BigInteger.Abs(next - x) <= 1) { x = next; break; }
            x = next;
        }
        for (var candidate = x - 2; candidate <= x + 2; candidate++)
            if (candidate.Sign >= 0 && candidate * candidate == value) { root = candidate; return true; }
        return false;
    }

    /// <summary>Writes r = squarefree · factor² (with factor rational) so that √r = factor·√squarefree.</summary>
    private static (Rational Squarefree, Rational Factor) SquarefreeSplit(Rational r)
    {
        var n = r.Numerator * r.Denominator; // r = n / den², so √r = √n / den
        var sign = n.Sign < 0 ? BigInteger.MinusOne : BigInteger.One;
        var m = BigInteger.Abs(n);
        BigInteger factor = 1, squarefree = 1;
        for (BigInteger p = 2; p * p <= m && p < 100000; p += p == 2 ? 1 : 2)
        {
            var exponent = 0;
            while ((m % p).IsZero) { m /= p; exponent++; }
            if (exponent % 2 == 1) squarefree *= p;
            for (var i = 0; i < exponent / 2; i++) factor *= p;
        }
        squarefree *= m; // the unfactored remainder
        return (new Rational(sign * squarefree, BigInteger.One), new Rational(factor, r.Denominator));
    }
}

/// <summary>
/// A formal Laurent series Σ c_e·s^e over a quadratic field, exact for every exponent up to and including <see cref="Cap"/>
/// (int.MaxValue means the series is exact everywhere, e.g. a finite sum).
/// </summary>
internal sealed class LaurentSeries
{
    internal const int Exact = int.MaxValue;
    private readonly QuadraticField _field;

    internal LaurentSeries(QuadraticField field, Dictionary<int, QNum> terms, int cap)
    {
        _field = field;
        Terms = terms.Where(kv => !kv.Value.IsZero && kv.Key <= cap).ToDictionary(kv => kv.Key, kv => kv.Value);
        Cap = cap;
    }

    internal Dictionary<int, QNum> Terms { get; }
    internal int Cap { get; }
    internal int? Valuation => Terms.Count == 0 ? null : Terms.Keys.Min();
    internal QNum Coefficient(int exponent) => Terms.TryGetValue(exponent, out var c) ? c : QNum.Zero;

    internal static LaurentSeries Zero(QuadraticField field, int cap = Exact) => new(field, [], cap);

    internal LaurentSeries Add(LaurentSeries other)
    {
        var terms = new Dictionary<int, QNum>(Terms);
        foreach (var (e, c) in other.Terms) terms[e] = terms.TryGetValue(e, out var x) ? _field.Add(x, c) : c;
        return new(_field, terms, Math.Min(Cap, other.Cap));
    }

    internal LaurentSeries Scale(QNum factor) =>
        new(_field, Terms.ToDictionary(kv => kv.Key, kv => _field.Mul(kv.Value, factor)), Cap);

    internal LaurentSeries Shift(int exponentShift) =>
        new(_field, Terms.ToDictionary(kv => kv.Key + exponentShift, kv => kv.Value), Cap == Exact ? Exact : Cap + exponentShift);

    /// <summary>The product, exact up to min(a.Cap + val(b), b.Cap + val(a)).</summary>
    internal LaurentSeries Multiply(LaurentSeries other)
    {
        // The unknown part of a series starts at Cap + 1. The product's unknown part starts at the smallest of
        // (a's unknown start + b's lowest possible exponent) and (a's lowest possible exponent + b's unknown start).
        long? lowest = null;
        void Consider(long value) => lowest = lowest is null ? value : Math.Min(lowest.Value, value);
        long? LowestKnown(LaurentSeries x) => x.Valuation is { } v ? v : x.Cap == Exact ? null : (long)x.Cap + 1;
        if (Cap != Exact && LowestKnown(other) is { } lb) Consider((long)Cap + 1 + lb);
        if (other.Cap != Exact && LowestKnown(this) is { } la) Consider((long)other.Cap + 1 + la);
        var finalCap = lowest is null ? Exact : (int)(lowest.Value - 1);
        var terms = new Dictionary<int, QNum>();
        foreach (var (e1, c1) in Terms)
            foreach (var (e2, c2) in other.Terms)
            {
                var e = e1 + e2;
                if (e > finalCap) continue;
                var product = _field.Mul(c1, c2);
                terms[e] = terms.TryGetValue(e, out var x) ? _field.Add(x, product) : product;
            }
        return new(_field, terms, finalCap);
    }

    /// <summary>The same series in the variable s' where s = s'^factor.</summary>
    internal LaurentSeries Ramify(int factor) =>
        new(_field, Terms.ToDictionary(kv => kv.Key * factor, kv => kv.Value), Cap == Exact ? Exact : Cap * factor + (factor - 1));
}
