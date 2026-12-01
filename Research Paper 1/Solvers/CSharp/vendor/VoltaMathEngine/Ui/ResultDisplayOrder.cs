using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Ui;

/// <summary>
/// Reorders the terms and factors of an answer the way a textbook writes them (2/3 x + 1/4, not 1/4 + 2/3 x; pi r^2, not r^2 pi). Display only:
/// the engine's canonical order, which equality and caching rely on, is untouched, and what the user typed is never reordered.
/// </summary>
public static class ResultDisplayOrder
{
    public static ExpressionNode Apply(ExpressionNode expression)
    {
        ArgumentNullException.ThrowIfNull(expression);
        if (expression.TraversePreOrder().Any(static node => node is MatrixExpression || node is FunctionExpression { Name: var name } && name.Equals("vector", StringComparison.OrdinalIgnoreCase)))
            return expression;
        return Rewrite(expression);
    }

    private static ExpressionNode Rewrite(ExpressionNode node)
    {
        if (node is BinaryExpression { Operator: "+" or "*" } chain)
        {
            var op = chain.Operator;
            var terms = new List<ExpressionNode>();
            Flatten(chain, op, terms);
            var items = terms.Select(Rewrite).ToList();
            var complexOnly = op == "+" && terms.SelectMany(static term => term.TraversePreOrder()).OfType<SymbolExpression>().All(static symbol => symbol.Name == "i") && terms.Any(static term => term.TraversePreOrder().OfType<SymbolExpression>().Any());
            var ordered = items.Select((item, index) => (item, index)).OrderBy(pair => complexOnly ? (pair.item.TraversePreOrder().OfType<SymbolExpression>().Any() ? 1 : 0) : Rank(pair.item, op)).ThenBy(pair => pair.index).Select(pair => pair.item).ToList();
            return ordered.Skip(1).Aggregate(ordered[0], (left, right) => new BinaryExpression(op, left, right));
        }
        return node switch
        {
            BinaryExpression binary => new BinaryExpression(binary.Operator, Rewrite(binary.Left), Rewrite(binary.Right)),
            UnaryExpression unary => new UnaryExpression(unary.Operator, Rewrite(unary.Operand)),
            FunctionExpression function => new FunctionExpression(function.Name, [.. function.Arguments.Select(Rewrite)]),
            _ => node
        };
    }

    private static void Flatten(ExpressionNode node, string op, List<ExpressionNode> into)
    {
        if (node is BinaryExpression binary && binary.Operator == op) { Flatten(binary.Left, op, into); Flatten(binary.Right, op, into); }
        else into.Add(node);
    }

    private static int Rank(ExpressionNode node, string op)
    {
        var isNumber = node is LiteralExpression or NumericValueExpression or UnaryExpression { Operator: "-", Operand: LiteralExpression }
            or BinaryExpression { Operator: "/", Left: LiteralExpression or UnaryExpression { Operand: LiteralExpression }, Right: LiteralExpression };
        if (op == "+") return node is SymbolExpression { Name: "C" } ? 2 : isNumber ? 1 : 0;
        if (isNumber) return 0;
        var constant = node is NamedConstantExpression || node is FunctionExpression { Name: "sqrt" or "root" } && !node.TraversePreOrder().OfType<SymbolExpression>().Any();
        if (constant) return 1;
        var variable = node is SymbolExpression || node is BinaryExpression { Operator: "^", Left: SymbolExpression };
        return variable ? 2 : 3;
    }
}
