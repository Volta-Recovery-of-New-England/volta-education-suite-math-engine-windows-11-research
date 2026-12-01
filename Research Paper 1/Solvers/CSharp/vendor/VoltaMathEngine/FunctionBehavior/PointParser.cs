using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Solving;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.FunctionBehavior;

/// <summary>
/// Reads an exact real algebraic number from an expression: a rational (decimals are read exactly, so 0.4 is 2/5); polyroot(p, x, a, b), the
/// root of p in (a, b); or a rational function of one square root √r with rational r, which is reduced to a + b√r and written as the root of
/// (x − a)² − b²r on the side the sign of b picks. Anything else is not read, so a transcendental number is never treated as exact.
/// </summary>
internal static class PointParser
{
    internal static bool TryParse(ExpressionNode node, out ExactPoint point)
    {
        point = null!;
        if (Ex.TryRational(node, out var rational)) { point = ExactPoint.Of(rational); return true; }
        if (node is FunctionExpression { Name: "polyroot", Arguments: [var p, SymbolExpression v, var a, var b] }
            && SparsePolynomial.TryFromExpression(p, out var polynomial) && RationalBehavior.OnlyIn(polynomial, v.Name)
            && Ex.TryRational(a, out var lower) && Ex.TryRational(b, out var upper))
        {
            try { point = ExactPoint.Root(polynomial, v.Name, lower, upper); return true; }
            catch (ArgumentException) { return false; }
        }
        return TrySurd(node, out point);
    }

    private static bool TrySurd(ExpressionNode node, out ExactPoint point)
    {
        point = null!;
        Rational? radicand = null;
        const string s = "square_root_radical";
        var consistent = true;
        var replaced = Replace(node);
        if (!consistent || radicand is not { } r || r <= Rational.Zero) return false;
        if (!SolverSupport.TryRationalFunction(replaced, out var numerator, out var denominator)) return false;
        if (!RationalBehavior.OnlyIn(numerator, s) || !RationalBehavior.OnlyIn(denominator, s)) return false;
        var (n0, n1) = Reduce(numerator, s, r);
        var (d0, d1) = Reduce(denominator, s, r);
        // (n0 + n1 s)/(d0 + d1 s) = (n0 + n1 s)(d0 − d1 s)/(d0² − d1² r), and d0² − d1² r ≠ 0 since √r is irrational or the radicand is a square.
        var norm = d0 * d0 - d1 * d1 * r;
        if (norm == Rational.Zero) return false;
        var a = (n0 * d0 - n1 * d1 * r) / norm;
        var b = (n1 * d0 - n0 * d1) / norm;
        if (b == Rational.Zero || PolynomialFactoring.TryRationalSquareRoot(r, out _))
        {
            var root = PolynomialFactoring.TryRationalSquareRoot(r, out var exactRoot) ? exactRoot : Rational.Zero;
            point = ExactPoint.Of(a + b * root);
            return true;
        }
        // x = a + b√r is the larger root of (x − a)² − b²r when b > 0, the smaller when b < 0; the roots are a ± |b|√r and are isolated by
        // (a, a + |b|(⌊√r⌋ + 1)) and (a − |b|(⌊√r⌋ + 1), a).
        var magnitude = b < Rational.Zero ? -b : b;
        var bound = magnitude * new Rational(IntegerSqrt(r) + 1, 1);
        var x = SparsePolynomial.FromTerm(new PolynomialMonomial(new Dictionary<string, int> { [ExactPoint.Variable] = 1 }), Rational.One);
        var shifted = x.Subtract(SparsePolynomial.FromTerm(new PolynomialMonomial(), a));
        var quadratic = shifted.Multiply(shifted).Subtract(SparsePolynomial.FromTerm(new PolynomialMonomial(), b * b * r));
        point = b > Rational.Zero ? ExactPoint.Root(quadratic, ExactPoint.Variable, a, a + bound) : ExactPoint.Root(quadratic, ExactPoint.Variable, a - bound, a);
        return true;

        ExpressionNode Replace(ExpressionNode n)
        {
            ExpressionNode? inner = n switch
            {
                FunctionExpression { Name: "sqrt", Arguments: [var argument] } => argument,
                BinaryExpression { Operator: "^" } power when Ex.TryRational(power.Right, out var e) && e == new Rational(1, 2) => power.Left,
                _ => null,
            };
            if (inner is not null)
            {
                if (!Ex.TryRational(inner, out var value)) { consistent = false; return n; }
                if (radicand is { } existing && existing != value) { consistent = false; return n; }
                radicand = value;
                return Ex.Sym(s);
            }
            return n switch
            {
                BinaryExpression bin => new BinaryExpression(bin.Operator, Replace(bin.Left), Replace(bin.Right)),
                UnaryExpression un => new UnaryExpression(un.Operator, Replace(un.Operand)),
                FunctionExpression or SymbolExpression or NamedConstantExpression => Fail(n),
                _ => n,
            };
        }

        ExpressionNode Fail(ExpressionNode n) { consistent = false; return n; }
    }

    /// <summary>A polynomial in s reduced modulo s² − r, as c0 + c1·s.</summary>
    private static (Rational C0, Rational C1) Reduce(SparsePolynomial polynomial, string s, Rational r)
    {
        var coefficients = polynomial.CoefficientList(s);
        var degree = coefficients.Count - 1;
        Rational c0 = Rational.Zero, c1 = Rational.Zero;
        for (var k = 0; k <= degree; k++)
        {
            var c = coefficients[degree - k];
            var power = Rational.One;
            for (var i = 0; i < k / 2; i++) power *= r;
            if (k % 2 == 0) c0 += c * power; else c1 += c * power;
        }
        return (c0, c1);
    }

    private static BigInteger IntegerSqrt(Rational r)
    {
        var floor = BigInteger.Divide(r.Numerator, r.Denominator);
        if (floor.Sign <= 0) return BigInteger.Zero;
        var x = (BigInteger)Math.Sqrt((double)floor);
        while (x * x > floor) x--;
        while ((x + 1) * (x + 1) <= floor) x++;
        return x;
    }
}
