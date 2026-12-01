using System.Text;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Transforms;

namespace VoltaMathEngine.DifferentialEquations;

/// <summary>
/// Collects a sum of products into terms of the form coefficient * (other factors) * exp(exponent), merging products of exponentials into one
/// exponential and adding the coefficients of terms that share the same factors and exponent. Anything it does not understand stays an opaque factor.
/// </summary>
internal static class ExponentialForm
{
    private sealed record Term(Rational Coefficient, List<ExpressionNode> Factors, List<ExpressionNode> Exponents);

    internal static ExpressionNode Normalize(ExpressionNode node)
    {
        var terms = Expand(node);
        var groups = new Dictionary<string, (Rational Coefficient, List<ExpressionNode> Factors, ExpressionNode Exponent)>(StringComparer.Ordinal);
        var order = new List<string>();
        foreach (var term in terms)
        {
            var exponent = term.Exponents.Count == 0 ? Ex.Int(0) : Ex.SimplifyKeeping(term.Exponents.Aggregate(Ex.Add), []);
            var factors = term.Factors.OrderBy(static f => f.CanonicalForm, StringComparer.Ordinal).ToList();
            var key = new StringBuilder().AppendJoin('*', factors.Select(static f => f.CanonicalForm)).Append('|').Append(exponent.CanonicalForm).ToString();
            if (groups.TryGetValue(key, out var existing)) groups[key] = (existing.Coefficient + term.Coefficient, existing.Factors, existing.Exponent);
            else { groups[key] = (term.Coefficient, factors, exponent); order.Add(key); }
        }
        ExpressionNode total = Ex.Int(0);
        foreach (var key in order)
        {
            var (coefficient, factors, exponent) = groups[key];
            if (coefficient == Rational.Zero) continue;
            ExpressionNode product = Ex.Int(1);
            foreach (var factor in factors) product = Ex.Mul(product, factor);
            if (!Ex.IsZero(exponent)) product = Ex.Mul(product, Ex.Fn("exp", exponent));
            var magnitude = coefficient < Rational.Zero ? -coefficient : coefficient;
            var term = Ex.Mul(Ex.Rat(magnitude), product);
            total = coefficient < Rational.Zero ? Ex.Sub(total, term) : Ex.Add(total, term);
        }
        return total;
    }

    private static List<Term> Expand(ExpressionNode node)
    {
        switch (node)
        {
            case BinaryExpression { Operator: "+" } sum:
                return [.. Expand(sum.Left), .. Expand(sum.Right)];
            case BinaryExpression { Operator: "-" } difference:
                return [.. Expand(difference.Left), .. Expand(difference.Right).Select(static t => t with { Coefficient = -t.Coefficient })];
            case UnaryExpression { Operator: "-" } negative:
                return [.. Expand(negative.Operand).Select(static t => t with { Coefficient = -t.Coefficient })];
            case BinaryExpression { Operator: "*" } product:
            {
                var left = Expand(product.Left);
                var right = Expand(product.Right);
                return [.. left.SelectMany(l => right.Select(r => new Term(l.Coefficient * r.Coefficient, [.. l.Factors, .. r.Factors], [.. l.Exponents, .. r.Exponents])))];
            }
            case FunctionExpression { Name: "exp", Arguments.Length: 1 } exponential:
                return [new(Rational.One, [], [exponential.Arguments[0]])];
            case BinaryExpression { Operator: "^", Left: FunctionExpression { Name: "exp", Arguments.Length: 1 } baseExp } power when Ex.TryRational(power.Right, out var n) && n.Denominator.IsOne:
                return [new(Rational.One, [], [Ex.Mul(Ex.Rat(n), baseExp.Arguments[0])])];
        }
        return Ex.TryRational(node, out var value)
            ? [new(value, [], [])]
            : [new(Rational.One, [node], [])];
    }
}

internal static class IntegratingFactor
{
    /// <summary>
    /// exp of an antiderivative. A term c*ln(x) or c*ln(abs(x)) with c rational becomes the power |x|^c (x^c where x is positive), so the factor can be multiplied and integrated.
    /// Other terms stay inside exp. The flag reports whether a logarithm was turned into a power, which carries the condition x &gt; 0.
    /// </summary>
    internal static ExpressionNode Exp(ExpressionNode antiderivative, string variable, out bool usedLogarithm)
        => Exp(antiderivative, variable, out usedLogarithm, out _);

    /// <summary>
    /// As above for a logarithm of any expression: c*ln(u) becomes u^c, so exp(ln(1 + x^2)) is 1 + x^2. When u is not provably positive for every real x the factor carries the condition
    /// u &gt; 0 (for the bare variable that is x &gt; 0).
    /// </summary>
    internal static ExpressionNode Exp(ExpressionNode antiderivative, string variable, out bool usedLogarithm, out List<ExpressionNode> conditions)
    {
        usedLogarithm = false;
        conditions = [];
        var rest = new List<ExpressionNode>();
        ExpressionNode powers = Ex.Int(1);
        foreach (var (sign, term) in Terms(OdeTermCollector.Collect(antiderivative), 1))
        {
            if (TryLog(term, variable, out var c, out var argument))
            {
                powers = Ex.Mul(powers, Ex.Pow(argument, Ex.Rat(sign > 0 ? c : -c)));
                usedLogarithm = true;
                // A whole-number power is defined wherever its base is not zero (the sign it takes for a negative base is absorbed by the constant), so only a fractional power needs a positive base.
                var condition = new BinaryExpression(c.Denominator.IsOne ? "!=" : ">", argument, Ex.Int(0));
                if (!PositiveEverywhere(argument, variable) && !conditions.Any(existing => existing.CanonicalForm == condition.CanonicalForm)) conditions.Add(condition);
            }
            else rest.Add(sign > 0 ? term : Ex.Neg(term));
        }
        if (rest.Count == 0) return powers;
        var exponent = rest.Aggregate(Ex.Add);
        return Ex.Mul(powers, Ex.Fn("exp", exponent));
    }

    /// <summary>A polynomial in the variable with no real root that is positive at zero.</summary>
    private static bool PositiveEverywhere(ExpressionNode argument, string variable)
    {
        if (argument is SymbolExpression) return false;
        if (!RationalFunction.TryParse(argument, variable, out var function) || function.Denominator.Degree != 0 || function.Numerator.IsZero) return false;
        if (!OdeSupport.TryRealRoots(argument, variable, out var roots, out _) || roots.Count > 0) return false;
        return OdeOperations.TryNumber(Ex.Substitute(argument, variable, Ex.Int(0)), out var atZero) && atZero > 0;
    }

    private static IEnumerable<(int Sign, ExpressionNode Term)> Terms(ExpressionNode node, int sign)
    {
        switch (node)
        {
            case BinaryExpression { Operator: "+" } s:
                foreach (var t in Terms(s.Left, sign).Concat(Terms(s.Right, sign))) yield return t;
                break;
            case BinaryExpression { Operator: "-" } d:
                foreach (var t in Terms(d.Left, sign).Concat(Terms(d.Right, -sign))) yield return t;
                break;
            case UnaryExpression { Operator: "-" } n:
                foreach (var t in Terms(n.Operand, -sign)) yield return t;
                break;
            default:
                yield return (sign, node);
                break;
        }
    }

    private static bool TryLog(ExpressionNode term, string variable, out Rational coefficient, out ExpressionNode argument)
    {
        coefficient = Rational.One;
        if (LogArgument(term, variable) is { } direct) { argument = direct; return true; }
        if (term is BinaryExpression { Operator: "*" } m)
        {
            if (Ex.TryRational(m.Left, out var l) && LogArgument(m.Right, variable) is { } right) { coefficient = l; argument = right; return true; }
            if (Ex.TryRational(m.Right, out var r) && LogArgument(m.Left, variable) is { } left) { coefficient = r; argument = left; return true; }
        }
        if (term is BinaryExpression { Operator: "/" } q && Ex.TryRational(q.Right, out var den) && den != Rational.Zero && LogArgument(q.Left, variable) is { } top)
        {
            coefficient = Rational.One / den;
            argument = top;
            return true;
        }
        if (term is UnaryExpression { Operator: "-" } u && TryLog(u.Operand, variable, out var inner, out argument)) { coefficient = -inner; return true; }
        argument = term;
        return false;
    }

    /// <summary>The u of ln(u) or ln(abs(u)) when u mentions the variable, otherwise null.</summary>
    private static ExpressionNode? LogArgument(ExpressionNode node, string variable)
    {
        if (node is not FunctionExpression { Name: "ln" or "log", Arguments.Length: 1 } f) return null;
        var inner = f.Arguments[0] is FunctionExpression { Name: "abs", Arguments.Length: 1 } a ? a.Arguments[0] : f.Arguments[0];
        return Ex.Mentions(inner, variable) ? inner : null;
    }
}
