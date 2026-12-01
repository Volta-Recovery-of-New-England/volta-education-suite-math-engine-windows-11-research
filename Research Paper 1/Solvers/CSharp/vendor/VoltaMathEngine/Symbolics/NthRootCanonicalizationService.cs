using System.Numerics;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Symbolics;

public static class NthRootCanonicalizationService
{
    public static SymbolicResult Canonicalize(ExpressionNode expression, SymbolicContext context)
    {
        if (expression is not FunctionExpression { Name: var name, Arguments: [var indexExpression, var radicandExpression] }
            || !name.Equals("root", StringComparison.OrdinalIgnoreCase)
            || !TryGetInteger(indexExpression, out var index)
            || !TryGetInteger(radicandExpression, out var radicand)
            || index < 1)
            return SymbolicResult.Unchanged(expression, "nth-root-canonicalize");
        if (index == 1) return SymbolicResult.Evaluated(LiteralExpression.Integer(radicand), "nth-root-canonicalize");
        if (radicand.Sign < 0 && index.IsEven) return SymbolicResult.Unchanged(expression, "nth-root-canonicalize");
        var magnitude = BigInteger.Abs(radicand);
        if (!TryIntegerRoot(magnitude, index, out var root)) return SymbolicResult.Unchanged(expression, "nth-root-canonicalize");
        if (radicand.Sign < 0) root = -root;
        return SymbolicResult.Evaluated(LiteralExpression.Integer(root), "nth-root-canonicalize");
    }

    private static bool TryGetInteger(ExpressionNode expression, out BigInteger value)
    {
        if (expression is LiteralExpression { LiteralKind: LiteralKind.Integer, Value: var text } && BigInteger.TryParse(text, out value)) return true;
        if (expression is UnaryExpression { Operator: "-", Operand: LiteralExpression { LiteralKind: LiteralKind.Integer, Value: var negativeText } } && BigInteger.TryParse(negativeText, out var positive)) { value = -positive; return true; }
        if (expression is NumericValueExpression { Value: { Exactness: Exactness.Exact, Kind: NumericKind.Integer, IntegerValue: var integer } }) { value = integer; return true; }
        value = BigInteger.Zero;
        return false;
    }

    private static bool TryIntegerRoot(BigInteger value, BigInteger index, out BigInteger root)
    {
        root = BigInteger.Zero;
        if (value < 0 || index < 1 || index > int.MaxValue) return false;
        if (value == BigInteger.Zero || value == BigInteger.One) { root = value; return true; }
        root = BigInteger.One << Math.Max(1, (int)Math.Ceiling(BigInteger.Log(value, 2) / (double)index));
        while (Power(root, index) > value) root--;
        while (Power(root + 1, index) <= value) root++;
        return Power(root, index) == value;
    }

    private static BigInteger Power(BigInteger value, BigInteger exponent)
    {
        var result = BigInteger.One;
        while (exponent > 0)
        {
            if (!exponent.IsEven) result *= value;
            value *= value;
            exponent /= 2;
        }
        return result;
    }
}
