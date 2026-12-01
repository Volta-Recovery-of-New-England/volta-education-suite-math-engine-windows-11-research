using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Ui;

/// <summary>Explains a bare infinity typed on its own, which is a direction of growth and has no numerical value to evaluate.</summary>
public static class InfinityNote
{
    public static bool IsInfinity(ExpressionNode expression) => expression switch
    {
        SymbolExpression { Name: var name } => name.ToLowerInvariant() is "inf" or "infinity" or "oo" or "∞",
        UnaryExpression { Operator: "-" or "+", Operand: var operand } => IsInfinity(operand),
        _ => false
    };

    public static string? For(ExpressionNode expression)
    {
        if (!IsInfinity(expression)) return InfinityArithmetic.Compare(expression) ?? InfinityArithmetic.Describe(expression);
        var negative = expression is UnaryExpression { Operator: "-" };
        return (negative ? "Negative infinity" : "Infinity")
            + "\n\nInfinity is not a number. It describes a quantity that grows without bound in the "
            + (negative ? "negative" : "positive")
            + " direction, so there is no value to evaluate.\n\nUse it as the end of a limit or an interval, for example limit(1/x, x to infinity) or integral(1/x^2, x, 1, infinity).";
    }
}
