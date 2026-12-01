using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Formulas;

/// <summary>
/// How a typed provider call is written when it is shown back: the standard symbols of the field instead of the call name that was typed,
/// so grad(f, x, y) reads as the gradient of f and inverse(A) as A to the power -1. Only the layout changes; the expression is the same question.
/// </summary>
public static class ProviderNotation
{
    public static ExpressionNode Present(ExpressionNode node)
    {
        ArgumentNullException.ThrowIfNull(node);
        if (node is not FunctionExpression call || call.Arguments.Length == 0) return node;
        var first = call.Arguments[0];
        return call.Name switch
        {
            "grad" => new FunctionExpression("nabla", [first]),
            "laplacian" => new FunctionExpression("nabla2", [first]),
            "divergence" => new FunctionExpression("nabladot", [first]),
            "curl" => new FunctionExpression("nablacross", [first]),
            "hessian" => new FunctionExpression("H", [first]),
            "jacobian" => new FunctionExpression("J", [first]),
            "jacobiandet" => new FunctionExpression("det", [new FunctionExpression("J", [first])]),
            "determinant" => new FunctionExpression("det", [first]),
            "trace" => new FunctionExpression("tr", [first]),
            "transpose" when call.Arguments.Length == 1 => new BinaryExpression("^", first, new SymbolExpression("T")),
            "inverse" when call.Arguments.Length == 1 => new BinaryExpression("^", first, new UnaryExpression("-", LiteralExpression.Integer(1))),
            _ => node
        };
    }
}
