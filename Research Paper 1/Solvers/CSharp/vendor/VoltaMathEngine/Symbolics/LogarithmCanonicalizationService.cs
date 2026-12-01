using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Symbolics;

public static class LogarithmCanonicalizationService
{
    public static SymbolicResult Canonicalize(ExpressionNode expression, SymbolicContext context)
    {
        if (expression is not FunctionExpression { Name: var name, Arguments: [var argument] }
            || !name.Equals("log", StringComparison.OrdinalIgnoreCase))
            return SymbolicResult.Unchanged(expression, "logarithm-canonicalize");
        if (argument is LiteralExpression { LiteralKind: LiteralKind.Integer, Value: "1" })
            return SymbolicResult.Evaluated(LiteralExpression.Integer(0), "logarithm-canonicalize");
        if ((argument is SymbolExpression { Name: var symbol } && symbol.Equals("e", StringComparison.OrdinalIgnoreCase))
            || (argument is NamedConstantExpression { ConstantName: var constant } && constant.Equals("e", StringComparison.OrdinalIgnoreCase)))
            return SymbolicResult.Evaluated(LiteralExpression.Integer(1), "logarithm-canonicalize");
        return SymbolicResult.Unchanged(expression, "logarithm-canonicalize");
    }
}
