using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.LinearAlgebra;

/// <summary>
/// Exact eigenvalues and singular values in closed form when every root but one quadratic factor is rational: the quadratic factor gives
/// a real surd (p ± q√m) or a complex pair. Anything of higher degree is left to the numerical path, which the callers keep.
/// </summary>
internal static class ExactSurdSpectrum
{
    internal readonly record struct Root(double Approximation, ExpressionNode Node, Rational? Rational);

    /// <summary>sqrt(value) = coefficient * sqrt(radicand) with the radicand free of square factors.</summary>
    internal static (Rational Coefficient, BigInteger Radicand) SquareRootParts(Rational value)
    {
        var scaled = value.Numerator * value.Denominator;
        var square = BigInteger.One;
        var rest = scaled;
        for (BigInteger p = 2; p * p <= rest && p < 1000000; p++)
            while (rest % (p * p) == 0) { rest /= p * p; square *= p; }
        // what is left may still be a perfect square (a large prime squared), so test it directly
        var r = (BigInteger)Math.Sqrt((double)rest);
        for (var step = -2; step <= 2; step++)
            if (r + step > 0 && (r + step) * (r + step) == rest) { square *= r + step; rest = 1; break; }
        return (new Rational(square, value.Denominator), rest);
    }

    internal static ExpressionNode SquareRoot(Rational value)
    {
        if (value == Rational.Zero) return Ex.Int(0);
        var (coefficient, radicand) = SquareRootParts(value);
        if (radicand.IsOne) return Ex.Rat(coefficient);
        var root = Ex.Fn("sqrt", Ex.Rat(new Rational(radicand, BigInteger.One)));
        return coefficient == Rational.One ? root : Ex.Mul(Ex.Rat(coefficient), root);
    }

    private static double ToDouble(Rational v) => v.ToDouble();

    /// <summary>The quadratic left after the rational roots are divided out, or null when the remainder is not a quadratic.</summary>
    private static (Rational A, Rational B, Rational C)? Remainder(ExactMatrix m, ExactMatrix.ExactSpectrum spectrum)
    {
        if (spectrum.RationalMultiplicity != m.Rows - 2) return null;
        var polynomial = m.CharacteristicPolynomial().Value!.Reverse().ToArray();
        foreach (var pair in spectrum.Pairs)
            for (var k = 0; k < pair.AlgebraicMultiplicity; k++)
            {
                var quotient = new Rational[polynomial.Length - 1];
                quotient[0] = polynomial[0];
                for (var i = 1; i < quotient.Length; i++) quotient[i] = polynomial[i] + quotient[i - 1] * pair.Value;
                polynomial = quotient;
            }
        return polynomial.Length == 3 ? (polynomial[0], polynomial[1], polynomial[2]) : null;
    }

    /// <summary>Real eigenvalues of a square rational matrix as exact nodes, including a real irrational quadratic pair. False when the spectrum is not of that shape.</summary>
    internal static bool TryRealRoots(ExactMatrix m, out List<Root> roots)
    {
        roots = [];
        var spectrum = m.RationalSpectrum().Value!;
        foreach (var pair in spectrum.Pairs)
            for (var k = 0; k < pair.AlgebraicMultiplicity; k++) roots.Add(new Root(ToDouble(pair.Value), Ex.Rat(pair.Value), pair.Value));
        if (spectrum.RationalMultiplicity == m.Rows) return true;
        if (Remainder(m, spectrum) is not var (a, b, c)) return false;
        var discriminant = b * b - new Rational(4, 1) * a * c;
        if (discriminant < Rational.Zero) return false;
        var twoA = new Rational(2, 1) * a;
        var centre = -b / twoA;
        var (k2, radicand) = SquareRootParts(discriminant);
        if (radicand.IsOne)
        {
            foreach (var sign in new[] { -1, 1 }) { var v = centre + new Rational(sign, 1) * k2 / twoA; roots.Add(new Root(ToDouble(v), Ex.Rat(v), v)); }
            return true;
        }
        var spread = k2 / twoA;
        var root = (double)Math.Sqrt((double)radicand);
        foreach (var sign in new[] { -1, 1 })
        {
            var signed = new Rational(sign, 1) * spread;
            var positive = signed > Rational.Zero;
            var magnitude = positive ? signed : -signed;
            ExpressionNode radical = Ex.Fn("sqrt", Ex.Rat(new Rational(radicand, BigInteger.One)));
            if (magnitude != Rational.One) radical = Ex.Mul(Ex.Rat(magnitude), radical);
            var node = centre == Rational.Zero ? (positive ? radical : Ex.Neg(radical)) : positive ? Ex.Add(Ex.Rat(centre), radical) : Ex.Sub(Ex.Rat(centre), radical);
            roots.Add(new Root(ToDouble(centre) + sign * ToDouble(spread) * root, node, null));
        }
        return true;
    }

    /// <summary>Singular values of an exact matrix, largest first, from the eigenvalues of the smaller Gram matrix.</summary>
    internal static bool TrySingularValues(ExactMatrix a, out ExpressionNode[] values)
    {
        values = [];
        var gram = a.Rows <= a.Columns ? a * a.Transpose() : a.Transpose() * a;
        if (!TryRealRoots(gram, out var roots)) return false;
        var list = new List<(double Value, ExpressionNode Node)>();
        foreach (var root in roots.OrderByDescending(static r => r.Approximation))
        {
            if (root.Rational is { } rational) { list.Add((Math.Sqrt(Math.Max(0, root.Approximation)), rational < Rational.Zero ? Ex.Int(0) : SquareRoot(rational))); continue; }
            if (root.Approximation < 0) list.Add((0, Ex.Int(0)));
            else list.Add((Math.Sqrt(root.Approximation), Ex.Fn("sqrt", root.Node)));
        }
        values = [.. list.OrderByDescending(static t => t.Value).Select(static t => t.Node)];
        return true;
    }
}
