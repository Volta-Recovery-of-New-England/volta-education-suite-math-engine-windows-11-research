using System.Collections.Immutable;
using System.Numerics;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Transforms.Distributions;

/// <summary>A polynomial in one variable with exact Gaussian rational coefficients.</summary>
internal sealed class ComplexPolynomial : IEquatable<ComplexPolynomial>
{
    private readonly ImmutableArray<ComplexRational> _c;

    internal ComplexPolynomial(IEnumerable<ComplexRational> coefficients)
    {
        var list = coefficients.ToList();
        while (list.Count > 0 && IsZero(list[^1])) list.RemoveAt(list.Count - 1);
        _c = [.. list];
    }

    internal static ComplexPolynomial Zero { get; } = new([]);
    internal static ComplexPolynomial One { get; } = Const(ComplexRational.Real(Rational.One));
    internal static ComplexPolynomial X { get; } = new([ComplexRational.Zero, ComplexRational.Real(Rational.One)]);
    internal static ComplexPolynomial Const(ComplexRational value) => new([value]);

    internal static bool IsZero(ComplexRational value) => value.Re == Rational.Zero && value.Im == Rational.Zero;

    internal int Degree => _c.Length - 1;
    internal bool IsZeroPolynomial => _c.Length == 0;
    internal ComplexRational this[int index] => index >= 0 && index < _c.Length ? _c[index] : ComplexRational.Zero;
    internal bool IsConstant => _c.Length <= 1;
    internal IReadOnlyList<ComplexRational> Coefficients => _c;

    internal ComplexPolynomial Add(ComplexPolynomial other)
    {
        var n = Math.Max(_c.Length, other._c.Length);
        return new(Enumerable.Range(0, n).Select(i => this[i] + other[i]));
    }

    internal ComplexPolynomial Scale(ComplexRational factor) => new(_c.Select(c => c * factor));

    internal ComplexPolynomial Mul(ComplexPolynomial other)
    {
        if (IsZeroPolynomial || other.IsZeroPolynomial) return Zero;
        var result = new ComplexRational[_c.Length + other._c.Length - 1];
        Array.Fill(result, ComplexRational.Zero);
        for (var i = 0; i < _c.Length; i++)
            for (var j = 0; j < other._c.Length; j++) result[i + j] += _c[i] * other._c[j];
        return new(result);
    }

    internal ComplexPolynomial Derivative() => new(_c.Skip(1).Select((c, i) => c * ComplexRational.Real(new Rational(i + 1, 1))));

    /// <summary>The polynomial x ↦ P(x + shift).</summary>
    internal ComplexPolynomial Shift(Rational shift)
    {
        var result = Zero;
        var power = One;
        var linear = new ComplexPolynomial([ComplexRational.Real(shift), ComplexRational.Real(Rational.One)]);
        for (var i = 0; i < _c.Length; i++)
        {
            result = result.Add(power.Scale(_c[i]));
            power = power.Mul(linear);
        }
        return result;
    }

    /// <summary>The polynomial x ↦ P(factor · x).</summary>
    internal ComplexPolynomial Dilate(Rational factor)
    {
        var scale = Rational.One;
        return new(_c.Select(c => { var r = c * ComplexRational.Real(scale); scale *= factor; return r; }));
    }

    internal ComplexRational Evaluate(ComplexRational x)
    {
        var result = ComplexRational.Zero;
        for (var i = _c.Length - 1; i >= 0; i--) result = result * x + _c[i];
        return result;
    }

    internal Complex Evaluate(Complex x)
    {
        var result = Complex.Zero;
        for (var i = _c.Length - 1; i >= 0; i--) result = result * x + ToComplex(_c[i]);
        return result;
    }

    internal static Complex ToComplex(ComplexRational value) => new(ToDouble(value.Re), ToDouble(value.Im));

    internal static double ToDouble(Rational value)
    {
        var n = value.Numerator;
        var d = value.Denominator;
        var shift = (int)Math.Max(0, Math.Max(n.GetBitLength(), d.GetBitLength()) - 900);
        if (shift > 0) { n >>= shift; d >>= shift; }
        return d.IsZero ? double.NaN : (double)n / (double)d;
    }

    public bool Equals(ComplexPolynomial? other) => other is not null && _c.Length == other._c.Length && _c.Zip(other._c).All(p => p.First == p.Second);
    public override bool Equals(object? obj) => Equals(obj as ComplexPolynomial);
    public override int GetHashCode() => _c.Aggregate(17, (h, c) => HashCode.Combine(h, c));
}
