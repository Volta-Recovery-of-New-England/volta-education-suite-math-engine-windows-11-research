using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Calculus;

/// <summary>
/// Applies sin(a)^2 + cos(a)^2 = 1 to an expression that is a polynomial in symbols and function values. Every function value becomes an atom, the polynomial
/// is reduced by replacing each sin(a)^2 with 1 - cos(a)^2 wherever cos(a) is also present, and the atoms are put back. Anything that is not such a polynomial,
/// or that gains nothing, is returned unchanged, so the result always equals the input.
/// </summary>
internal static class TrigReduction
{
    public static ExpressionNode Reduce(ExpressionNode node)
    {
        if (node is MatrixExpression or FunctionExpression { Name: "vector" or "matrix" })
            return node.Children.IsDefaultOrEmpty ? node : SymbolicTraversal.Rebuild(node, [.. node.Children.Select(Reduce)]);
        return TryReduce(node) ?? node;
    }

    private static ExpressionNode? TryReduce(ExpressionNode node)
    {
        var functions = node.TraversePreOrder().OfType<FunctionExpression>().ToList();
        if (!functions.Any(static f => f.Name == "sin") || !functions.Any(static f => f.Name == "cos")) return null;

        var taken = node.TraversePreOrder().OfType<SymbolExpression>().Select(static s => s.Name).ToHashSet(StringComparer.Ordinal);
        var atoms = new Dictionary<string, (string Name, ExpressionNode Node)>(StringComparer.Ordinal);
        string Name(FunctionExpression f)
        {
            if (atoms.TryGetValue(f.CanonicalForm, out var known)) return known.Name;
            var name = "trigatom" + atoms.Count;
            while (taken.Contains(name)) name += "x";
            atoms[f.CanonicalForm] = (name, f);
            return name;
        }
        var replaced = SymbolicTraversal.Replace(node, n => n is FunctionExpression f ? new SymbolExpression(Name(f)) : null);
        if (!SparsePolynomial.TryFromExpression(replaced, out var polynomial)) return null;

        var pairs = new List<(string Sin, string Cos)>();
        foreach (var (_, sine) in atoms.Where(static a => a.Value.Node is FunctionExpression { Name: "sin", Arguments.Length: 1 }))
        {
            var argument = ((FunctionExpression)sine.Node).Arguments[0].CanonicalForm;
            foreach (var (_, cosine) in atoms)
                if (cosine.Node is FunctionExpression { Name: "cos", Arguments.Length: 1 } c && c.Arguments[0].CanonicalForm == argument) pairs.Add((sine.Name, cosine.Name));
        }
        if (pairs.Count == 0) return null;

        var reduced = SparsePolynomial.Zero;
        var work = new Stack<(Dictionary<string, int> Exponents, Rational Coefficient)>();
        foreach (var (monomial, coefficient) in polynomial.Terms) work.Push((monomial.Exponents.ToDictionary(static e => e.Key, static e => e.Value), coefficient));
        var guard = 0;
        while (work.Count > 0)
        {
            if (++guard > 20000) return null;
            var (exponents, coefficient) = work.Pop();
            var (sin, cos) = pairs.FirstOrDefault(p => exponents.GetValueOrDefault(p.Sin) >= 2);
            if (sin is null)
            {
                reduced = reduced.Add(SparsePolynomial.FromTerm(new PolynomialMonomial(exponents.Where(static e => e.Value > 0).ToDictionary(static e => e.Key, static e => e.Value)), coefficient));
                continue;
            }
            var lowered = new Dictionary<string, int>(exponents) { [sin] = exponents[sin] - 2 };
            work.Push((lowered, coefficient));
            work.Push((new Dictionary<string, int>(lowered) { [cos] = lowered.GetValueOrDefault(cos) + 2 }, -coefficient));
        }

        var back = SymbolicTraversal.Replace(reduced.ToExpression(), n => n is SymbolExpression s && atoms.Values.FirstOrDefault(a => a.Name == s.Name) is { Node: { } original } ? original : null);
        var tidy = Ex.Tidy(back);
        return tidy.CanonicalForm.Length < node.CanonicalForm.Length ? tidy : null;
    }
}
