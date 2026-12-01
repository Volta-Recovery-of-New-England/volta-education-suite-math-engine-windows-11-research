using System.Numerics;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Calculus.Amp;

/// <summary>Exact helpers over <see cref="RPoly"/> that the symbolic decision procedures share: exact division, extended gcd, and modular inverses.</summary>
internal static class AmpPoly
{
    internal static RPoly ExactDivide(RPoly numerator, RPoly denominator)
    {
        var (quotient, remainder) = numerator.DivRem(denominator);
        if (!remainder.IsZero) throw new InvalidOperationException("Exact polynomial division left a remainder.");
        return quotient;
    }

    /// <summary>Returns (g, s, t) with s·a + t·b = g and g monic, or g = 0 when both inputs are zero.</summary>
    internal static (RPoly Gcd, RPoly S, RPoly T) ExtendedGcd(RPoly a, RPoly b)
    {
        RPoly r0 = a, r1 = b, s0 = RPoly.One, s1 = RPoly.Zero, t0 = RPoly.Zero, t1 = RPoly.One;
        while (!r1.IsZero)
        {
            var (q, r) = r0.DivRem(r1);
            (r0, r1) = (r1, r);
            (s0, s1) = (s1, s0.Sub(q.Mul(s1)));
            (t0, t1) = (t1, t0.Sub(q.Mul(t1)));
        }
        if (r0.IsZero) return (RPoly.Zero, RPoly.Zero, RPoly.Zero);
        var scale = Rational.One / r0.Lead;
        return (r0.Scale(scale), s0.Scale(scale), t0.Scale(scale));
    }

    /// <summary>The inverse of <paramref name="value"/> modulo <paramref name="modulus"/>, or false with the nontrivial common factor when none exists.</summary>
    internal static bool TryInverse(RPoly value, RPoly modulus, out RPoly inverse, out RPoly commonFactor)
    {
        var (g, s, _) = ExtendedGcd(value, modulus);
        commonFactor = g;
        inverse = RPoly.Zero;
        if (g.Degree != 0) return false;
        inverse = s.DivRem(modulus).Remainder;
        return true;
    }

    /// <summary>The coefficient of x^k of the derivative of a polynomial whose coefficients are polynomials in z is handled elsewhere; this is the plain derivative.</summary>
    internal static RPoly Pow(RPoly value, int exponent) => value.Pow(exponent);

    /// <summary>Lagrange interpolation through the points (xs[i], ys[i]).</summary>
    internal static RPoly Interpolate(IReadOnlyList<Rational> xs, IReadOnlyList<Rational> ys)
    {
        var result = RPoly.Zero;
        for (var i = 0; i < xs.Count; i++)
        {
            var basis = RPoly.One;
            var denominator = Rational.One;
            for (var j = 0; j < xs.Count; j++)
            {
                if (j == i) continue;
                basis = basis.Mul(new RPoly([-xs[j], Rational.One]));
                denominator *= xs[i] - xs[j];
            }
            result = result.Add(basis.Scale(ys[i] / denominator));
        }
        return result;
    }
}

/// <summary>A polynomial in x whose coefficients are polynomials in a parameter z, lowest x-degree first. The coefficient ring is the exact rational polynomial ring Q[z].</summary>
internal sealed class BiPoly
{
    private readonly RPoly[] _c;

    internal BiPoly(IEnumerable<RPoly> coefficients)
    {
        var list = coefficients.ToList();
        while (list.Count > 0 && list[^1].IsZero) list.RemoveAt(list.Count - 1);
        _c = [.. list];
    }

    internal static BiPoly Zero { get; } = new([]);
    internal static BiPoly FromConstants(RPoly p) => new(p.Coefficients.Select(RPoly.Const));

    internal int Degree => _c.Length - 1;
    internal bool IsZero => _c.Length == 0;
    internal RPoly Lead => _c.Length == 0 ? RPoly.Zero : _c[^1];
    internal RPoly this[int k] => k >= 0 && k < _c.Length ? _c[k] : RPoly.Zero;
    internal IReadOnlyList<RPoly> Coefficients => _c;

    internal BiPoly ScaleBy(RPoly factor) => new(_c.Select(c => c.Mul(factor)));
    internal BiPoly ExactDivideBy(RPoly divisor) => new(_c.Select(c => AmpPoly.ExactDivide(c, divisor)));
    internal BiPoly ShiftUp(int k) => new(Enumerable.Repeat(RPoly.Zero, k).Concat(_c));

    internal BiPoly Sub(BiPoly other)
    {
        var length = Math.Max(_c.Length, other._c.Length);
        return new(Enumerable.Range(0, length).Select(i => this[i].Sub(other[i])));
    }

    /// <summary>The pseudo-remainder lc(b)^(deg a − deg b + 1)·a mod b.</summary>
    internal static BiPoly PseudoRemainder(BiPoly a, BiPoly b)
    {
        if (b.IsZero) throw new DivideByZeroException();
        var r = a;
        var steps = a.Degree - b.Degree + 1;
        while (!r.IsZero && r.Degree >= b.Degree)
        {
            var shift = r.Degree - b.Degree;
            r = r.ScaleBy(b.Lead).Sub(b.ShiftUp(shift).ScaleBy(r.Lead));
            steps--;
        }
        return steps > 0 ? r.ScaleBy(b.Lead.Pow(steps)) : r;
    }
}

/// <summary>The outcome of a subresultant polynomial remainder sequence.</summary>
internal sealed record SubresultantChain(IReadOnlyList<BiPoly> Elements, RPoly Resultant);

internal static class Subresultants
{
    /// <summary>
    /// The subresultant polynomial remainder sequence of a and b (Collins; Brown) with deg a &gt; deg b, over Q[z]. The elements are the nonzero subresultants up to sign,
    /// and the resultant is returned up to a nonzero constant factor, which is all the root structure needs.
    /// </summary>
    internal static SubresultantChain Chain(BiPoly a, BiPoly b)
    {
        if (a.Degree < b.Degree) (a, b) = (b, a);
        var elements = new List<BiPoly> { a, b };
        var g = RPoly.One;
        var h = RPoly.One;
        while (true)
        {
            if (b.Degree == 0) break;
            var delta = a.Degree - b.Degree;
            var remainder = BiPoly.PseudoRemainder(a, b);
            if (remainder.IsZero) return new(elements, RPoly.Zero);
            var divisor = g.Mul(h.Pow(delta));
            a = b;
            b = remainder.ExactDivideBy(divisor);
            elements.Add(b);
            g = a.Lead;
            h = delta == 0 ? h : delta == 1 ? g : AmpPoly.ExactDivide(g.Pow(delta), h.Pow(delta - 1));
        }
        // b is a nonzero constant in x. res(a, b) = b^deg(a) up to the accumulated factor h^(1-deg a).
        var degree = a.Degree;
        var resultant = degree <= 1 ? b[0].Pow(degree) : AmpPoly.ExactDivide(b[0].Pow(degree), h.Pow(degree - 1));
        return new(elements, resultant);
    }
}

/// <summary>The quotient algebra Q[z]/(q) for a monic polynomial q, with exact inverses and the trace to Q.</summary>
internal sealed class ResidueAlgebra
{
    private readonly Rational[] _powerSums;

    internal ResidueAlgebra(RPoly monicModulus)
    {
        if (monicModulus.Degree < 1 || monicModulus.Lead != Rational.One) throw new ArgumentException("The modulus must be monic of positive degree.", nameof(monicModulus));
        Modulus = monicModulus;
        var d = monicModulus.Degree;
        _powerSums = new Rational[d];
        _powerSums[0] = new Rational(d, 1);
        for (var k = 1; k < d; k++)
        {
            // Newton's identities for the roots of q = z^d + a_{d-1} z^{d-1} + ... + a_0.
            var sum = new Rational(k, 1) * monicModulus[d - k];
            for (var j = 1; j < k; j++) sum += monicModulus[d - j] * _powerSums[k - j];
            _powerSums[k] = -sum;
        }
    }

    internal RPoly Modulus { get; }
    internal int Degree => Modulus.Degree;

    internal RPoly Reduce(RPoly value) => value.DivRem(Modulus).Remainder;
    internal RPoly Mul(RPoly a, RPoly b) => Reduce(a.Mul(b));

    internal Rational Trace(RPoly element)
    {
        var reduced = Reduce(element);
        var total = Rational.Zero;
        for (var k = 0; k < Degree; k++) total += reduced[k] * _powerSums[k];
        return total;
    }
}

/// <summary>A polynomial in x over a residue algebra Q[z]/(q), lowest degree first. Leading coefficients that vanish in the algebra are dropped.</summary>
internal sealed class AlgebraPolynomial
{
    private readonly RPoly[] _c;

    internal AlgebraPolynomial(ResidueAlgebra algebra, IEnumerable<RPoly> coefficients)
    {
        Algebra = algebra;
        var list = coefficients.Select(algebra.Reduce).ToList();
        while (list.Count > 0 && list[^1].IsZero) list.RemoveAt(list.Count - 1);
        _c = [.. list];
    }

    internal ResidueAlgebra Algebra { get; }
    internal int Degree => _c.Length - 1;
    internal bool IsZero => _c.Length == 0;
    internal RPoly Lead => _c.Length == 0 ? RPoly.Zero : _c[^1];
    internal RPoly this[int k] => k >= 0 && k < _c.Length ? _c[k] : RPoly.Zero;
    internal IReadOnlyList<RPoly> Coefficients => _c;

    internal AlgebraPolynomial Derivative() => new(Algebra, _c.Skip(1).Select((c, i) => c.Scale(new Rational(i + 1, 1))));
    internal AlgebraPolynomial Scale(RPoly factor) => new(Algebra, _c.Select(c => Algebra.Mul(c, factor)));
    internal AlgebraPolynomial Sub(AlgebraPolynomial other) => new(Algebra, Enumerable.Range(0, Math.Max(_c.Length, other._c.Length)).Select(i => this[i].Sub(other[i])));
    internal AlgebraPolynomial Add(AlgebraPolynomial other) => new(Algebra, Enumerable.Range(0, Math.Max(_c.Length, other._c.Length)).Select(i => this[i].Add(other[i])));

    internal AlgebraPolynomial Mul(AlgebraPolynomial other)
    {
        if (IsZero || other.IsZero) return new(Algebra, []);
        var result = Enumerable.Repeat(RPoly.Zero, _c.Length + other._c.Length - 1).ToArray();
        for (var i = 0; i < _c.Length; i++)
            for (var j = 0; j < other._c.Length; j++)
                result[i + j] = result[i + j].Add(Algebra.Mul(_c[i], other._c[j]));
        return new(Algebra, result);
    }

    /// <summary>Division with remainder. Fails with the zero-divisor factor when the divisor's leading coefficient is not invertible in the algebra.</summary>
    internal bool TryDivRem(AlgebraPolynomial divisor, out AlgebraPolynomial quotient, out AlgebraPolynomial remainder, out RPoly zeroDivisor)
    {
        quotient = new(Algebra, []);
        remainder = this;
        zeroDivisor = RPoly.One;
        if (divisor.IsZero) throw new DivideByZeroException();
        if (!AmpPoly.TryInverse(divisor.Lead, Algebra.Modulus, out var inverse, out zeroDivisor)) return false;
        var q = new RPoly[Math.Max(0, Degree - divisor.Degree + 1)];
        Array.Fill(q, RPoly.Zero);
        var r = this;
        while (!r.IsZero && r.Degree >= divisor.Degree)
        {
            var shift = r.Degree - divisor.Degree;
            var factor = Algebra.Mul(r.Lead, inverse);
            q[shift] = factor;
            r = r.Sub(divisor.Scale(factor).ShiftUp(shift));
        }
        quotient = new(Algebra, q);
        remainder = r;
        return true;
    }

    internal AlgebraPolynomial ShiftUp(int k) => new(Algebra, Enumerable.Repeat(RPoly.Zero, k).Concat(_c));
}

/// <summary>
/// The monic greatest common divisor over Q[z]/(q), found by Euclid with splitting on zero divisors: when a leading coefficient shares a nontrivial factor
/// with the modulus, the modulus is split and each part is handled on its own, so the result is a list of (modulus piece, gcd) pairs covering the original modulus.
/// </summary>
internal static class ResidueGcd
{
    internal static List<(RPoly Modulus, List<RPoly> Gcd)> Compute(RPoly monicModulus, BiPoly f, BiPoly g)
    {
        var output = new List<(RPoly, List<RPoly>)>();
        Run(monicModulus, f, g, output, 0);
        return output;
    }

    private static void Run(RPoly modulus, BiPoly f, BiPoly g, List<(RPoly, List<RPoly>)> output, int depth)
    {
        if (depth > 64) throw new InvalidOperationException("Splitting did not terminate.");
        var algebra = new ResidueAlgebra(modulus);
        var a = new AlgebraPolynomial(algebra, f.Coefficients);
        var b = new AlgebraPolynomial(algebra, g.Coefficients);
        while (!b.IsZero)
        {
            if (!a.TryDivRem(b, out _, out var remainder, out var zeroDivisor))
            {
                var first = zeroDivisor.Monic();
                var second = AmpPoly.ExactDivide(modulus, first).Monic();
                Run(first, f, g, output, depth + 1);
                Run(second, f, g, output, depth + 1);
                return;
            }
            (a, b) = (b, remainder);
        }
        if (a.IsZero) { output.Add((modulus, [])); return; }
        if (!AmpPoly.TryInverse(a.Lead, modulus, out var inverse, out var factor))
        {
            var first = factor.Monic();
            var second = AmpPoly.ExactDivide(modulus, first).Monic();
            Run(first, f, g, output, depth + 1);
            Run(second, f, g, output, depth + 1);
            return;
        }
        var monic = a.Scale(inverse);
        output.Add((modulus, [.. monic.Coefficients]));
    }
}
