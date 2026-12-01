using System.Numerics;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;
using static VoltaMathEngine.Calculus.Ex;

namespace VoltaMathEngine.Calculus;

/// <summary>
/// Merges terms of a sum that differ only by a rational coefficient, and repeated factors of a product into whole powers. Repeated differentiation
/// relies on it: the product rule doubles the number of terms at every order, and without merging, e^x/(x+1) and e^x*(x+1)^-1 are kept as separate
/// terms, so the expression grows exponentially with the order.
/// </summary>
/// <remarks>
/// Every rewrite is an identity wherever the input is defined, and none of them widens or narrows that domain: a factor's positive and negative
/// powers are kept apart, so x*x^-1 is never cancelled to 1 and a singularity can never be dropped, and only whole-number powers are split or merged,
/// so no root or fractional power changes branch.
/// </remarks>
internal static class LikeTerms
{
    private const int MaxDistributedTerms = 4096;

    private sealed class Monomial
    {
        public Rational Coefficient = Rational.One;
        // Factor key (canonical base text and the sign of its exponent) -> base and the summed whole exponent, in first-seen order.
        public readonly List<(string Key, ExpressionNode Base, BigInteger Exponent)> Factors = [];

        public void Multiply(ExpressionNode factor, BigInteger exponent)
        {
            var key = Canonical(factor) + (exponent.Sign < 0 ? "|-" : "|+");
            var index = Factors.FindIndex(f => f.Key == key);
            if (index < 0) Factors.Add((key, factor, exponent));
            else Factors[index] = (key, Factors[index].Base, Factors[index].Exponent + exponent);
        }

        public string Signature => string.Join("*", Factors.Select(static f => f.Key + "^" + f.Exponent.ToString()).Order(StringComparer.Ordinal));
    }

    /// <summary>The expression with like terms merged, or the input itself when merging would not make it smaller.</summary>
    internal static ExpressionNode Collect(ExpressionNode node)
    {
        var terms = new List<(Rational Sign, ExpressionNode Term)>();
        Terms(node, Rational.One, terms);
        if (terms.Count < 2) return node;

        var merged = new List<Monomial>();
        var bySignature = new Dictionary<string, Monomial>(StringComparer.Ordinal);
        foreach (var (sign, term) in terms)
        {
            var monomial = new Monomial { Coefficient = sign };
            Factor(term, BigInteger.One, monomial);
            if (monomial.Coefficient == Rational.Zero) continue;
            var signature = monomial.Signature;
            if (bySignature.TryGetValue(signature, out var existing)) existing.Coefficient += monomial.Coefficient;
            else { bySignature[signature] = monomial; merged.Add(monomial); }
        }

        ExpressionNode? result = null;
        foreach (var monomial in merged.Where(static m => m.Coefficient != Rational.Zero))
        {
            var negative = monomial.Coefficient < Rational.Zero;
            var magnitude = negative ? -monomial.Coefficient : monomial.Coefficient;
            var body = Product(monomial);
            var term = magnitude == Rational.One ? body : Mul(Rat(magnitude), body);
            result = result is null ? (negative ? Neg(term) : term)
                : negative ? Sub(result, term) : Add(result, term);
        }
        result ??= Int(0);
        return Size(result) < Size(node) ? result : node;
    }

    private static int Size(ExpressionNode node) => node.TraversePreOrder().Count();

    private static void Terms(ExpressionNode node, Rational sign, List<(Rational, ExpressionNode)> terms)
    {
        switch (node)
        {
            case BinaryExpression { Operator: "+" } sum:
                Terms(sum.Left, sign, terms);
                Terms(sum.Right, sign, terms);
                break;
            case BinaryExpression { Operator: "-" } difference:
                Terms(difference.Left, sign, terms);
                Terms(difference.Right, -sign, terms);
                break;
            case UnaryExpression { Operator: "-" } negation:
                Terms(negation.Operand, -sign, terms);
                break;
            // A rational multiple of a sum is distributed, so the terms inside it can merge with terms outside it.
            case BinaryExpression { Operator: "*" } scaled when TryRational(scaled.Left, out var left):
                Terms(scaled.Right, sign * left, terms);
                break;
            case BinaryExpression { Operator: "*" } scaled when TryRational(scaled.Right, out var right):
                Terms(scaled.Left, sign * right, terms);
                break;
            case BinaryExpression { Operator: "/" } divided when TryRational(divided.Right, out var divisor) && divisor != Rational.Zero:
                Terms(divided.Left, sign / divisor, terms);
                break;
            // A product or quotient involving a sum is distributed, up to a bounded number of resulting terms, so the product rule's
            // (f'g + fg')*h shapes can merge with the rest of the sum.
            case BinaryExpression { Operator: "*" or "/" } product:
                var leftTerms = new List<(Rational, ExpressionNode)>();
                Terms(product.Left, Rational.One, leftTerms);
                var rightTerms = new List<(Rational, ExpressionNode)>();
                if (product.Operator == "*") Terms(product.Right, Rational.One, rightTerms);
                else rightTerms.Add((Rational.One, product.Right));
                if (leftTerms.Count * rightTerms.Count == 1 || leftTerms.Count * rightTerms.Count > MaxDistributedTerms)
                {
                    terms.Add((sign, node));
                    break;
                }
                foreach (var (ls, lt) in leftTerms)
                    foreach (var (rs, rt) in rightTerms)
                        terms.Add((sign * ls * rs, new BinaryExpression(product.Operator, lt, rt)));
                break;
            default:
                terms.Add((sign, node));
                break;
        }
    }

    private static void Factor(ExpressionNode node, BigInteger exponent, Monomial monomial)
    {
        if (TryRational(node, out var value))
        {
            // A zero raised to a negative power is undefined, so such a term is left whole rather than folded.
            if (value == Rational.Zero && exponent.Sign < 0) { monomial.Multiply(node, exponent); return; }
            monomial.Coefficient *= IntegerPower(value, (int)exponent);
            return;
        }
        switch (node)
        {
            case UnaryExpression { Operator: "-" } negation:
                if (!exponent.IsEven) monomial.Coefficient = -monomial.Coefficient;
                Factor(negation.Operand, exponent, monomial);
                return;
            case BinaryExpression { Operator: "*" } product:
                Factor(product.Left, exponent, monomial);
                Factor(product.Right, exponent, monomial);
                return;
            // Inverting a divisor or power that was already inverted would move a factor out of a denominator and drop its nonzero condition,
            // so a doubly inverted part is kept whole.
            case BinaryExpression { Operator: "/" } quotient when exponent.Sign > 0:
                Factor(quotient.Left, exponent, monomial);
                Factor(quotient.Right, -exponent, monomial);
                return;
            case BinaryExpression { Operator: "^" } power when TryRational(power.Right, out var whole) && whole.Denominator.IsOne
                                                               && BigInteger.Abs(whole.Numerator * exponent) <= 4096 && !whole.Numerator.IsZero
                                                               && (whole.Numerator.Sign > 0 || exponent.Sign > 0):
                Factor(power.Left, exponent * whole.Numerator, monomial);
                return;
            default:
                monomial.Multiply(node, exponent);
                return;
        }
    }

    private static ExpressionNode Product(Monomial monomial)
    {
        ExpressionNode result = Int(1);
        foreach (var (_, factorBase, exponent) in monomial.Factors)
        {
            if (exponent.IsZero) continue;
            result = Mul(result, exponent.IsOne ? factorBase : new BinaryExpression("^", factorBase, Exponent(exponent)));
        }
        return result;
    }

    private static ExpressionNode Exponent(BigInteger exponent)
        => exponent.Sign < 0 ? new UnaryExpression("-", LiteralExpression.Integer(-exponent)) : LiteralExpression.Integer(exponent);

    private static string Canonical(ExpressionNode node) => SymbolicEngine.Canonicalize(node).CanonicalForm;
}
