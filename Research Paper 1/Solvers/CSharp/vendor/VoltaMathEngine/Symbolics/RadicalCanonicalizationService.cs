using System.Numerics;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Symbolics;

public static class RadicalCanonicalizationService
{
    public static SymbolicResult Canonicalize(ExpressionNode expression, SymbolicContext context)
    {
        if (expression is not FunctionExpression { Name: var name, Arguments: [var argument] } || !name.Equals("sqrt", StringComparison.OrdinalIgnoreCase))
            return SymbolicResult.Unchanged(expression, "radical-canonicalize");
        if (!TryGetRational(argument, out var radicand)) return SymbolicResult.Unchanged(expression, "radical-canonicalize");
        if (radicand < Rational.Zero && context.DomainPreference == EvaluationDomainPreference.RealOnly)
            return SymbolicResult.Failed("Square root requires a non-negative real value.", "radical-canonicalize");
        if (radicand < Rational.Zero) return SymbolicResult.Unchanged(expression, "radical-canonicalize");
        if (!TrySquare(radicand, out var squareRoot)) return SymbolicResult.Unchanged(expression, "radical-canonicalize");
        return SymbolicResult.Evaluated(ToExpression(squareRoot), "radical-canonicalize");
    }

    private static bool TryGetRational(ExpressionNode node, out Rational value)
    {
        if (node is UnaryExpression { Operator: "-", Operand: var operand } && TryGetRational(operand, out var positive)) { value = -positive; return true; }
        if (node is BinaryExpression { Operator: "/", Left: var numerator, Right: var denominator } && TryGetRational(numerator, out var top) && TryGetRational(denominator, out var bottom) && bottom != Rational.Zero) { value = top / bottom; return true; }
        if (node is LiteralExpression { LiteralKind: LiteralKind.Integer, Value: var integer } && BigInteger.TryParse(integer, out var whole)) { value = new Rational(whole, BigInteger.One); return true; }
        if (node is NumericValueExpression { Value: { Exactness: Exactness.Exact, Kind: NumericKind.Integer, IntegerValue: var wholeValue } }) { value = new Rational(wholeValue, BigInteger.One); return true; }
        if (node is NumericValueExpression { Value: { Exactness: Exactness.Exact, Kind: NumericKind.Rational, RationalValue: var rational } }) { value = rational; return true; }
        value = Rational.Zero;
        return false;
    }

    private static bool TrySquare(Rational value, out Rational root)
    {
        root = Rational.Zero;
        if (!TryIntegerSquare(BigInteger.Abs(value.Numerator), out var numerator) || !TryIntegerSquare(value.Denominator, out var denominator)) return false;
        root = new Rational(numerator, denominator);
        return true;
    }

    private static bool TryIntegerSquare(BigInteger value, out BigInteger root)
    {
        root = BigInteger.Zero;
        if (value < 0) return false;
        root = IntegerSquareRoot(value);
        return root * root == value;
    }

    private static BigInteger IntegerSquareRoot(BigInteger value)
    {
        if (value < 2) return value;
        var root = BigInteger.One << ((int)Math.Ceiling(BigInteger.Log(value, 2) / 2));
        while (root * root > value) root = (root + value / root) / 2;
        while ((root + 1) * (root + 1) <= value) root++;
        return root;
    }

    private static ExpressionNode ToExpression(Rational value)
        => value.Denominator == BigInteger.One
            ? LiteralExpression.Integer(value.Numerator)
            : new NumericValueExpression(NumericValue.Rational(value));
}
