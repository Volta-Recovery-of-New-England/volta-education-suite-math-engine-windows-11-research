using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Symbolics;

public static class TermCollectionService
{
    public static SymbolicResult Collect(ExpressionNode expression, ExpressionNode target)
    {
        ArgumentNullException.ThrowIfNull(expression);
        ArgumentNullException.ThrowIfNull(target);
        var terms = SumTerms(SymbolicEngine.Canonicalize(expression));
        var matching = terms.Where(term => ContainsFactor(term, target)).ToArray();
        if (matching.Length < 2) return SymbolicResult.Unchanged(expression, "collect");
        var collected = matching.Skip(1).Aggregate(matching[0], (current, term) => new BinaryExpression("+", current, term));
        var unrelated = terms.Where(term => !ContainsFactor(term, target)).ToArray();
        var result = unrelated.Length == 0 ? collected : unrelated.Append(collected).Skip(1).Aggregate(unrelated[0], (current, term) => new BinaryExpression("+", current, term));
        return SymbolicResult.Evaluated(SymbolicEngine.Canonicalize(result), "collect");
    }

    private static bool ContainsFactor(ExpressionNode expression, ExpressionNode target)
    {
        if (expression.Equals(target)) return true;
        return expression is BinaryExpression { Operator: "*", Left: var left, Right: var right } && (ContainsFactor(left, target) || ContainsFactor(right, target));
    }

    private static List<ExpressionNode> SumTerms(ExpressionNode expression)
    {
        var terms = new List<ExpressionNode>();
        void Collect(ExpressionNode node) { if (node is BinaryExpression { Operator: "+", Left: var left, Right: var right }) { Collect(left); Collect(right); } else terms.Add(node); }
        Collect(expression);
        return terms;
    }
}
