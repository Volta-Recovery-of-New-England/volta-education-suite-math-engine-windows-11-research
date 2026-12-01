using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Transforms.Laurent;

/// <summary>A polynomial with Gaussian-rational coefficients, lowest power first, with trailing zeros removed.</summary>
internal sealed class ComplexPoly
{
    private readonly ComplexRational[] _c;

    internal ComplexPoly(IEnumerable<ComplexRational> coefficients)
    {
        var list = coefficients.ToList();
        while (list.Count > 0 && list[^1] == ComplexRational.Zero) list.RemoveAt(list.Count - 1);
        _c = [.. list];
    }

    internal static ComplexPoly FromReal(RPoly p) => new(p.Coefficients.Select(ComplexRational.Real));
    internal int Degree => _c.Length - 1;
    internal bool IsZero => _c.Length == 0;
    internal ComplexRational this[int index] => index >= 0 && index < _c.Length ? _c[index] : ComplexRational.Zero;
    internal IReadOnlyList<ComplexRational> Coefficients => _c;

    internal ComplexPoly Add(ComplexPoly other)
    {
        var n = Math.Max(_c.Length, other._c.Length);
        return new(Enumerable.Range(0, n).Select(i => this[i] + other[i]));
    }

    internal ComplexPoly Mul(ComplexPoly other)
    {
        if (IsZero || other.IsZero) return new([]);
        var r = new ComplexRational[_c.Length + other._c.Length - 1];
        Array.Fill(r, ComplexRational.Zero);
        for (var i = 0; i < _c.Length; i++)
            for (var j = 0; j < other._c.Length; j++) r[i + j] += _c[i] * other._c[j];
        return new(r);
    }

    /// <summary>The coefficients of w ↦ p(centre + radius·w).</summary>
    internal ComplexPoly Compose(ComplexRational centre, Rational radius)
    {
        var step = new ComplexPoly([centre, ComplexRational.Real(radius)]);
        var result = new ComplexPoly([]);
        for (var i = Degree; i >= 0; i--) result = result.Mul(step).Add(new ComplexPoly([_c[i]]));
        return result;
    }

    internal Complex Evaluate(Complex z)
    {
        var r = Complex.Zero;
        for (var i = _c.Length - 1; i >= 0; i--) r = r * z + ToComplex(_c[i]);
        return r;
    }

    internal static Complex ToComplex(ComplexRational c) => new(Approx(c.Re), Approx(c.Im));

    internal static double Approx(Rational r)
    {
        var d = r.ToDouble();
        if (double.IsFinite(d)) return d;
        if (r.Numerator.IsZero) return 0;
        var magnitude = Math.Exp(BigInteger.Log(BigInteger.Abs(r.Numerator)) - BigInteger.Log(r.Denominator));
        return r.Numerator.Sign < 0 ? -magnitude : magnitude;
    }
}

/// <summary>Power-series arithmetic on Gaussian-rational coefficient arrays.</summary>
internal static class GaussianSeries
{
    /// <summary>The first <paramref name="count"/> coefficients of a/b. The constant term of b must not be zero.</summary>
    internal static ComplexRational[] Divide(IReadOnlyList<ComplexRational> a, IReadOnlyList<ComplexRational> b, int count)
    {
        if (b.Count == 0 || b[0] == ComplexRational.Zero) throw new DivideByZeroException();
        var result = new ComplexRational[count];
        for (var n = 0; n < count; n++)
        {
            var s = n < a.Count ? a[n] : ComplexRational.Zero;
            for (var k = 1; k <= n && k < b.Count; k++) s -= b[k] * result[n - k];
            result[n] = s / b[0];
        }
        return result;
    }
}

/// <summary>
/// Exact count of the zeros of a polynomial with Gaussian-rational coefficients in the open unit disk, by the Schur–Cohn reduction. With
/// p* the reversed conjugate of p, the combination T = conj(aₙ) p − a₀ p* has no constant term, so T = z·S. When |aₙ| &gt; |a₀| Rouché's theorem gives
/// Z(p) = 1 + Z(S); when |aₙ| &lt; |a₀| the p* term dominates and Z(p) = n − 1 − Z(S). Every step is exact rational arithmetic. A step with |aₙ| = |a₀| cannot be
/// decided this way and the count is null, which includes the case of a zero on the unit circle.
/// </summary>
internal static class SchurCohn
{
    internal static int? CountInsideUnitDisk(ComplexPoly p)
    {
        if (p.IsZero) return null;
        var n = p.Degree;
        if (n == 0) return 0;
        var a0 = p[0];
        var an = p[n];
        var cmp = an.NormSquared.CompareTo(a0.NormSquared);
        if (cmp == 0) return null;
        var conjAn = Conjugate(an);
        var s = new ComplexRational[n];
        for (var j = 0; j < n; j++) s[j] = conjAn * p[j + 1] - a0 * Conjugate(p[n - j - 1]);
        var inner = CountInsideUnitDisk(new ComplexPoly(s));
        if (inner is null) return null;
        return cmp > 0 ? 1 + inner.Value : n - 1 - inner.Value;
    }

    private static ComplexRational Conjugate(ComplexRational c) => new(c.Re, -c.Im);
}
