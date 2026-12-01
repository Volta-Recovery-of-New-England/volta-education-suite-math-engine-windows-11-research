using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Calculus;

/// <summary>
/// Cancels equal terms of opposite sign in a sum, so u v - (u v - w) becomes w. Integration by parts returns that shape when the residual integral
/// reproduces the product, and the unreduced form hides the finite limit at a cut. Terms are compared by canonical form, never by value.
/// </summary>
internal static class TermCancellation
{
    internal static ExpressionNode Collapse(ExpressionNode node)
    {
        var terms = new List<(ExpressionNode Node, int Sign)>();
        Flatten(node, 1, terms);
        if (terms.Count < 3) return node;
        var open = new List<(ExpressionNode Node, int Sign)>();
        var changed = false;
        foreach (var term in terms)
        {
            var match = open.FindIndex(o => o.Sign == -term.Sign && o.Node.CanonicalForm == term.Node.CanonicalForm);
            if (match >= 0) { open.RemoveAt(match); changed = true; }
            else open.Add(term);
        }
        if (!changed) return node;
        if (open.Count == 0) return Ex.Int(0);
        return open.Select(static t => t.Sign > 0 ? t.Node : Ex.Neg(t.Node)).Aggregate(Ex.Add);
    }

    private static void Flatten(ExpressionNode node, int sign, List<(ExpressionNode, int)> terms)
    {
        switch (node)
        {
            case BinaryExpression { Operator: "+" } sum: Flatten(sum.Left, sign, terms); Flatten(sum.Right, sign, terms); break;
            case BinaryExpression { Operator: "-" } difference: Flatten(difference.Left, sign, terms); Flatten(difference.Right, -sign, terms); break;
            case UnaryExpression { Operator: "-" } negation: Flatten(negation.Operand, -sign, terms); break;
            default: terms.Add((node, sign)); break;
        }
    }
}
