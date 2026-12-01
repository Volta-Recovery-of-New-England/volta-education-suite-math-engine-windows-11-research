using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Symbolics;

public static class InverseTrigonometricCanonicalizationService
{
    public static SymbolicResult Canonicalize(ExpressionNode expression, SymbolicContext context)
    {
        if (expression is not FunctionExpression { Name: var name, Arguments: [LiteralExpression { LiteralKind: LiteralKind.Integer, Value: var value }] })
            return SymbolicResult.Unchanged(expression, "inverse-trigonometric-canonicalize");
        var function = name.ToLowerInvariant();
        if ((function == "asin" && value == "0") || (function == "acos" && value == "1") || (function == "atan" && value == "0"))
            return SymbolicResult.Evaluated(LiteralExpression.Integer(0), "inverse-trigonometric-canonicalize");
        return SymbolicResult.Unchanged(expression, "inverse-trigonometric-canonicalize");
    }
}
