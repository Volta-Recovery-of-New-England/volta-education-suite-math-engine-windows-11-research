using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Symbolics;

public static class ExponentialCanonicalizationService
{
    public static SymbolicResult Canonicalize(ExpressionNode expression, SymbolicContext context)
    {
        if (expression is FunctionExpression { Name: var name, Arguments: [var argument] } && name.Equals("exp", StringComparison.OrdinalIgnoreCase)
            && argument is LiteralExpression { LiteralKind: LiteralKind.Integer, Value: "0" })
            return SymbolicResult.Evaluated(LiteralExpression.Integer(1), "exponential-canonicalize");
        if (expression is BinaryExpression { Operator: "*", Left: FunctionExpression { Name: var leftName, Arguments: [var leftArgument] }, Right: FunctionExpression { Name: var rightName, Arguments: [var rightArgument] } }
            && leftName.Equals("exp", StringComparison.OrdinalIgnoreCase)
            && rightName.Equals("exp", StringComparison.OrdinalIgnoreCase))
            return SymbolicResult.Evaluated(new FunctionExpression("exp", [new BinaryExpression("+", leftArgument, rightArgument)]), "exponential-canonicalize");
        return SymbolicResult.Unchanged(expression, "exponential-canonicalize");
    }
}
