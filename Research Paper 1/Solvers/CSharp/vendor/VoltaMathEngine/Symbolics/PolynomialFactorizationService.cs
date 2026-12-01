using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Symbolics;

public static class PolynomialFactorizationService
{
    public static SymbolicResult Factor(ExpressionNode expression)
    {
        var canonical = SymbolicEngine.Canonicalize(expression);
        if (TryDifferenceOfSquares(canonical, out var factored)) return SymbolicResult.Evaluated(factored, "factor");
        return SymbolicResult.Unchanged(canonical, "factor");
    }

    private static bool TryDifferenceOfSquares(ExpressionNode expression, out ExpressionNode factored)
    {
        factored = expression;
        if (expression is not BinaryExpression { Operator: "-", Left: BinaryExpression { Operator: "^", Left: var left, Right: LiteralExpression { LiteralKind: LiteralKind.Integer, Value: "2" } }, Right: BinaryExpression { Operator: "^", Left: var right, Right: LiteralExpression { LiteralKind: LiteralKind.Integer, Value: "2" } } }) return false;
        var difference = new BinaryExpression("-", left, right);
        var sum = new BinaryExpression("+", left, right);
        factored = new BinaryExpression("*", difference, sum);
        return true;
    }
}
