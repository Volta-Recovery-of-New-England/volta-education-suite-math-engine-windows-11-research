using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Symbolics;

public static class ExactTrigonometricValueService
{
    public static SymbolicResult Canonicalize(ExpressionNode expression, SymbolicContext context)
    {
        if (expression is not FunctionExpression { Name: var name, Arguments: [var argument] })
            return SymbolicResult.Unchanged(expression, "exact-trigonometric-value");
        var function = name.ToLowerInvariant();
        if (IsInteger(argument, 0))
            return function switch
            {
                "sin" or "tan" => SymbolicResult.Evaluated(LiteralExpression.Integer(0), "exact-trigonometric-value"),
                "cos" => SymbolicResult.Evaluated(LiteralExpression.Integer(1), "exact-trigonometric-value"),
                _ => SymbolicResult.Unchanged(expression, "exact-trigonometric-value")
            };
        if (IsPiMultiple(argument, 1, 2))
            return function switch
            {
                "sin" => SymbolicResult.Evaluated(LiteralExpression.Integer(1), "exact-trigonometric-value"),
                "cos" => SymbolicResult.Evaluated(LiteralExpression.Integer(0), "exact-trigonometric-value"),
                "tan" => SymbolicResult.Unchanged(expression, "exact-trigonometric-value"),
                _ => SymbolicResult.Unchanged(expression, "exact-trigonometric-value")
            };
        if (IsPiMultiple(argument, 1, 1))
            return function switch
            {
                "sin" => SymbolicResult.Evaluated(LiteralExpression.Integer(0), "exact-trigonometric-value"),
                "cos" => SymbolicResult.Evaluated(LiteralExpression.Integer(-1), "exact-trigonometric-value"),
                "tan" => SymbolicResult.Evaluated(LiteralExpression.Integer(0), "exact-trigonometric-value"),
                _ => SymbolicResult.Unchanged(expression, "exact-trigonometric-value")
            };
        return SymbolicResult.Unchanged(expression, "exact-trigonometric-value");
    }

    private static bool IsInteger(ExpressionNode expression, int expected)
        => expression is LiteralExpression { LiteralKind: LiteralKind.Integer, Value: var value } && value == expected.ToString();

    private static bool IsPiMultiple(ExpressionNode expression, int numerator, int denominator)
    {
        if (denominator == 1 && expression is NamedConstantExpression { Name: var wholeName })
            return wholeName.Equals("pi", StringComparison.OrdinalIgnoreCase) && numerator == 1;
        return expression is BinaryExpression { Operator: "/", Left: NamedConstantExpression { Name: var name }, Right: LiteralExpression { LiteralKind: LiteralKind.Integer, Value: var value } }
            && name.Equals("pi", StringComparison.OrdinalIgnoreCase)
            && value == denominator.ToString()
            && numerator == 1;
    }
}
