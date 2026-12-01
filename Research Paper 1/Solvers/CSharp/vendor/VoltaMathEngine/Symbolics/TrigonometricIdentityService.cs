using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Symbolics;

public static class TrigonometricIdentityService
{
    public static SymbolicResult Canonicalize(ExpressionNode expression, SymbolicContext context)
    {
        if (expression is not FunctionExpression { Name: var name, Arguments: [UnaryExpression { Operator: "-", Operand: var operand }] })
            return SymbolicResult.Unchanged(expression, "trigonometric-identity");
        var function = name.ToLowerInvariant();
        return function switch
        {
            "sin" or "tan" => SymbolicResult.Evaluated(new UnaryExpression("-", new FunctionExpression(function, [operand])), "trigonometric-identity"),
            "cos" => SymbolicResult.Evaluated(new FunctionExpression("cos", [operand]), "trigonometric-identity"),
            _ => SymbolicResult.Unchanged(expression, "trigonometric-identity")
        };
    }
}
