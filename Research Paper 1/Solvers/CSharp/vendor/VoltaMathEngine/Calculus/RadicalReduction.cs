using System.Numerics;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Calculus;

/// <summary>
/// Reduces an expression that is a polynomial with rational coefficients in square roots of positive integers using sqrt(m)^2 = m, so that
/// (sqrt(3)/3)^3 becomes sqrt(3)/9. Anything else, or anything that does not get shorter, is returned unchanged, so the result always equals the input.
/// </summary>
internal static class RadicalReduction
{
    public static ExpressionNode Reduce(ExpressionNode node)
    {
        var roots = node.TraversePreOrder().OfType<FunctionExpression>().Where(static f => f.Name == "sqrt").ToList();
        if (roots.Count == 0) return node;
        var atoms = new Dictionary<string, (string Name, BigInteger Radicand, ExpressionNode Node)>(StringComparer.Ordinal);
        var taken = node.TraversePreOrder().OfType<SymbolExpression>().Select(static s => s.Name).ToHashSet(StringComparer.Ordinal);
        var ok = true;
        var replaced = SymbolicTraversal.Replace(node, n =>
        {
            if (n is not FunctionExpression { Name: "sqrt", Arguments.Length: 1 } f) return null;
            if (!Ex.TryRational(f.Arguments[0], out var radicand) || radicand.Denominator != 1 || radicand.Numerator <= 0) { ok = false; return null; }
            if (!atoms.TryGetValue(f.CanonicalForm, out var known))
            {
                var name = "radatom" + atoms.Count;
                while (taken.Contains(name)) name += "x";
                known = (name, radicand.Numerator, f);
                atoms[f.CanonicalForm] = known;
            }
            return new SymbolExpression(known.Name);
        });
        if (!ok || !SparsePolynomial.TryFromExpression(replaced, out var polynomial)) return node;

        var reduced = SparsePolynomial.Zero;
        foreach (var (monomial, coefficient) in polynomial.Terms)
        {
            var scale = coefficient;
            var exponents = new Dictionary<string, int>();
            foreach (var (name, power) in monomial.Exponents)
            {
                var atom = atoms.Values.FirstOrDefault(a => a.Name == name);
                if (atom.Name is null) { exponents[name] = power; continue; }
                for (var k = 0; k < power / 2; k++) scale *= new Rational(atom.Radicand, BigInteger.One);
                if (power % 2 == 1) exponents[name] = 1;
            }
            reduced = reduced.Add(SparsePolynomial.FromTerm(new PolynomialMonomial(exponents), scale));
        }
        var back = SymbolicTraversal.Replace(reduced.ToExpression(), n => n is SymbolExpression s && atoms.Values.FirstOrDefault(a => a.Name == s.Name) is { Node: { } original } ? original : null);
        var tidy = Ex.Tidy(back);
        return tidy.CanonicalForm.Length < node.CanonicalForm.Length ? tidy : node;
    }
}
