using System.Numerics;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Symbolics;

public static class CommonFactorExtractionService
{
    public static SymbolicResult Extract(ExpressionNode expression)
    {
        var terms = SumTerms(expression);
        if (terms.Count < 2) return SymbolicResult.Unchanged(expression, "factor-common");
        var decomposed = terms.Select(Decompose).ToArray();
        var commonCoefficient = CommonCoefficient(decomposed.Select(item => item.Coefficient));
        var commonFactors = new List<ExpressionNode>();
        foreach (var factor in decomposed[0].Factors)
        {
            if (commonFactors.Any(existing => existing.Equals(factor))) continue;
            var multiplicity = decomposed.Min(item => item.Factors.Count(candidate => candidate.Equals(factor)));
            for (var occurrence = 0; occurrence < multiplicity; occurrence++) commonFactors.Add(factor);
        }
        if (commonCoefficient == Rational.One && commonFactors.Count == 0) return SymbolicResult.Unchanged(expression, "factor-common");
        var residuals = decomposed.Select(item => BuildTerm(item.Coefficient / commonCoefficient, RemoveFactors(item.Factors, commonFactors))).ToArray();
        var residualSum = residuals.Skip(1).Aggregate(residuals[0], (current, term) => new BinaryExpression("+", current, term));
        var common = BuildTerm(commonCoefficient, commonFactors);
        return SymbolicResult.Evaluated(new BinaryExpression("*", common, residualSum), "factor-common");
    }

    private static (Rational Coefficient, List<ExpressionNode> Factors) Decompose(ExpressionNode term)
    {
        var coefficient = Rational.One;
        var factors = new List<ExpressionNode>();
        void Collect(ExpressionNode node)
        {
            if (node is UnaryExpression { Operator: "-", Operand: var operand }) { coefficient = -coefficient; Collect(operand); return; }
            if (node is BinaryExpression { Operator: "*", Left: var left, Right: var right }) { Collect(left); Collect(right); return; }
            if (TryGetRational(node, out var numeric)) coefficient *= numeric;
            else factors.Add(node);
        }
        Collect(term);
        return (coefficient, factors);
    }

    private static Rational CommonCoefficient(IEnumerable<Rational> coefficients)
    {
        var values = coefficients.ToArray();
        if (values.All(value => value.Denominator == BigInteger.One))
            return new Rational(values.Select(value => BigInteger.Abs(value.Numerator)).Aggregate(BigInteger.GreatestCommonDivisor), BigInteger.One);
        var numerator = values.Select(value => BigInteger.Abs(value.Numerator)).Aggregate(BigInteger.GreatestCommonDivisor);
        var denominator = values.Select(value => value.Denominator).Aggregate((left, right) => left / BigInteger.GreatestCommonDivisor(left, right) * right);
        return new Rational(numerator, denominator);
    }

    private static List<ExpressionNode> RemoveFactors(IReadOnlyList<ExpressionNode> factors, IReadOnlyList<ExpressionNode> common)
    {
        var remaining = factors.ToList();
        foreach (var factor in common) remaining.Remove(factor);
        return remaining;
    }

    private static ExpressionNode BuildTerm(Rational coefficient, IReadOnlyList<ExpressionNode> factors)
    {
        var result = new List<ExpressionNode>();
        if (coefficient != Rational.One || factors.Count == 0) result.Add(coefficient.Denominator == BigInteger.One ? LiteralExpression.Integer(coefficient.Numerator) : new NumericValueExpression(NumericValue.Rational(coefficient)));
        result.AddRange(factors);
        return result.Skip(1).Aggregate(result[0], (current, factor) => new BinaryExpression("*", current, factor));
    }

    private static bool TryGetRational(ExpressionNode node, out Rational value)
    {
        if (node is UnaryExpression { Operator: "-", Operand: var operand } && TryGetRational(operand, out var positive)) { value = -positive; return true; }
        if (node is BinaryExpression { Operator: "/", Left: var left, Right: var right } && TryGetRational(left, out var numerator) && TryGetRational(right, out var denominator) && denominator.Numerator != BigInteger.Zero) { value = numerator / denominator; return true; }
        switch (node)
        {
            case LiteralExpression { LiteralKind: LiteralKind.Integer, Value: var integer }: value = new Rational(BigInteger.Parse(integer), BigInteger.One); return true;
            case NumericValueExpression { Value: { Exactness: Exactness.Exact, Kind: NumericKind.Integer, IntegerValue: var integer } }: value = new Rational(integer, BigInteger.One); return true;
            case NumericValueExpression { Value: { Exactness: Exactness.Exact, Kind: NumericKind.Rational, RationalValue: var rational } }: value = rational; return true;
            default: value = default; return false;
        }
    }

    private static List<ExpressionNode> SumTerms(ExpressionNode expression)
    {
        var terms = new List<ExpressionNode>();
        void Collect(ExpressionNode node) { if (node is BinaryExpression { Operator: "+", Left: var left, Right: var right }) { Collect(left); Collect(right); } else terms.Add(node); }
        Collect(expression);
        return terms;
    }
}
