using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Symbolics;

public static class HyperbolicCanonicalizationService
{
    public static SymbolicResult Canonicalize(ExpressionNode expression, SymbolicContext context)
    {
        if (expression is not FunctionExpression { Name: var name, Arguments: [LiteralExpression { LiteralKind: LiteralKind.Integer, Value: "0" }] })
            return SymbolicResult.Unchanged(expression, "hyperbolic-canonicalize");
        return name.ToLowerInvariant() switch
        {
            "sinh" or "tanh" or "asinh" or "atanh" => SymbolicResult.Evaluated(LiteralExpression.Integer(0), "hyperbolic-canonicalize"),
            "cosh" or "acosh" when name.Equals("cosh", StringComparison.OrdinalIgnoreCase) => SymbolicResult.Evaluated(LiteralExpression.Integer(1), "hyperbolic-canonicalize"),
            _ => SymbolicResult.Unchanged(expression, "hyperbolic-canonicalize")
        };
    }
}
