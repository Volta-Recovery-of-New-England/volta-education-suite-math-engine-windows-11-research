using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Symbolics;

public static class CanonicalExpressionOrdering
{
    public static int Compare(ExpressionNode left, ExpressionNode right)
    {
        ArgumentNullException.ThrowIfNull(left);
        ArgumentNullException.ThrowIfNull(right);
        var rank = Rank(left).CompareTo(Rank(right));
        return rank != 0 ? rank : StringComparer.Ordinal.Compare(left.CanonicalForm, right.CanonicalForm);
    }

    private static int Rank(ExpressionNode expression) => expression switch
    {
        NumericValueExpression or LiteralExpression => 0,
        UnaryExpression { Operator: "-", Operand: LiteralExpression } => 0,
        BinaryExpression { Operator: "^" } => 1,
        SymbolExpression or NamedConstantExpression => 2,
        FunctionExpression => 3,
        BinaryExpression => 4,
        CompositeExpression => 5,
        UnaryExpression => 4,
        _ => 6
    };
}
