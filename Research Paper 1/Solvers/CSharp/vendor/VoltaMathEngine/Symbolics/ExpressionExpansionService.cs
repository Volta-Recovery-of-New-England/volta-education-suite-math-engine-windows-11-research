using System.Numerics;
using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Symbolics;

public static class ExpressionExpansionService
{
    public static SymbolicResult Expand(ExpressionNode expression, int budget = 100)
    {
        if (budget < 0) throw new ArgumentOutOfRangeException(nameof(budget));
        if (budget == 0) return SymbolicResult.Incomplete(expression, "Expansion budget exhausted.", "expand");
        var remaining = budget;
        try
        {
            var expanded = ExpandNode(expression, ref remaining);
            return SymbolicResult.Evaluated(SymbolicEngine.Canonicalize(expanded), "expand");
        }
        catch (ExpansionLimitException)
        {
            return SymbolicResult.Incomplete(expression, "Expansion budget exhausted.", "expand");
        }
    }

    private static ExpressionNode ExpandNode(ExpressionNode node, ref int remaining) => node switch
    {
        BinaryExpression { Operator: "+", Left: var left, Right: var right } => new BinaryExpression("+", ExpandNode(left, ref remaining), ExpandNode(right, ref remaining)),
        BinaryExpression { Operator: "*", Left: var left, Right: var right } => Distribute(ExpandNode(left, ref remaining), ExpandNode(right, ref remaining), ref remaining),
        BinaryExpression { Operator: "^", Left: var baseExpression, Right: LiteralExpression { LiteralKind: LiteralKind.Integer, Value: var exponent } } when System.Numerics.BigInteger.TryParse(exponent, out var power) && power >= 0 && power <= int.MaxValue => ExpandPower(ExpandNode(baseExpression, ref remaining), (int)power, ref remaining),
        UnaryExpression unary => new UnaryExpression(unary.Operator, ExpandNode(unary.Operand, ref remaining)),
        FunctionExpression function => ExpandFunction(function, ref remaining),
        PiecewiseExpression piecewise => ExpandPiecewise(piecewise, ref remaining),
        _ => node
    };

    private static PiecewiseExpression ExpandPiecewise(PiecewiseExpression piecewise, ref int remaining)
    {
        var branches = new List<PiecewiseExpression.Branch>();
        foreach (var branch in piecewise.Branches) branches.Add(new(ExpandNode(branch.Condition, ref remaining), ExpandNode(branch.Value, ref remaining)));
        return new PiecewiseExpression(branches, piecewise.Otherwise is null ? null : ExpandNode(piecewise.Otherwise, ref remaining));
    }

    private static FunctionExpression ExpandFunction(FunctionExpression function, ref int remaining)
    {
        var arguments = new List<ExpressionNode>(function.Arguments.Length);
        foreach (var argument in function.Arguments) arguments.Add(ExpandNode(argument, ref remaining));
        return new FunctionExpression(function.Name, arguments);
    }

    private static ExpressionNode Distribute(ExpressionNode left, ExpressionNode right, ref int remaining)
    {
        if (left is BinaryExpression { Operator: "+", Left: var leftTerm, Right: var leftOther })
            return AddProducts(leftTerm, leftOther, right, ref remaining);
        if (right is BinaryExpression { Operator: "+", Left: var rightTerm, Right: var rightOther })
            return AddProducts(rightTerm, rightOther, left, ref remaining);
        return new BinaryExpression("*", left, right);
    }

    private static ExpressionNode AddProducts(ExpressionNode first, ExpressionNode second, ExpressionNode factor, ref int remaining)
    {
        Consume(ref remaining);
        return new BinaryExpression("+", new BinaryExpression("*", first, factor), new BinaryExpression("*", second, factor));
    }

    private static ExpressionNode ExpandPower(ExpressionNode baseExpression, int power, ref int remaining)
    {
        if (power == 0) return LiteralExpression.Integer(1);
        var sumTerms = SumTerms(baseExpression);
        if (sumTerms.Count > 1) return ExpandMultinomial(sumTerms, power, ref remaining);
        var result = baseExpression;
        for (var index = 1; index < power; index++) result = Distribute(result, baseExpression, ref remaining);
        return result;
    }

    private static ExpressionNode ExpandMultinomial(IReadOnlyList<ExpressionNode> terms, int power, ref int remaining)
    {
        var combinations = BinomialCoefficient(power + terms.Count - 1, terms.Count - 1);
        if (combinations > remaining) throw new ExpansionLimitException();
        var budget = remaining;
        var expandedTerms = new List<ExpressionNode>();
        Generate(0, power, [], BigInteger.One);
        remaining = budget;
        return expandedTerms.Skip(1).Aggregate(expandedTerms[0], (current, term) => new BinaryExpression("+", current, term));

        void Generate(int index, int remainingPower, List<int> exponents, BigInteger coefficient)
        {
            if (index == terms.Count - 1)
            {
                exponents.Add(remainingPower);
                Consume(ref budget);
                expandedTerms.Add(BuildMultinomialTerm(terms, exponents, coefficient * Factorial(power) / exponents.Aggregate(BigInteger.One, (value, exponent) => value * Factorial(exponent))));
                exponents.RemoveAt(exponents.Count - 1);
                return;
            }
            for (var exponent = 0; exponent <= remainingPower; exponent++)
            {
                exponents.Add(exponent);
                Generate(index + 1, remainingPower - exponent, exponents, coefficient);
                exponents.RemoveAt(exponents.Count - 1);
            }
        }
    }

    private static ExpressionNode BuildMultinomialTerm(IReadOnlyList<ExpressionNode> terms, IReadOnlyList<int> exponents, BigInteger coefficient)
    {
        var factors = new List<ExpressionNode>();
        if (coefficient != BigInteger.One) factors.Add(LiteralExpression.Integer(coefficient));
        for (var index = 0; index < terms.Count; index++)
            if (exponents[index] > 0) factors.Add(exponents[index] == 1 ? terms[index] : new BinaryExpression("^", terms[index], LiteralExpression.Integer(exponents[index])));
        return factors.Count == 0 ? LiteralExpression.Integer(1) : factors.Skip(1).Aggregate(factors[0], (current, factor) => new BinaryExpression("*", current, factor));
    }

    private static List<ExpressionNode> SumTerms(ExpressionNode expression)
    {
        var terms = new List<ExpressionNode>();
        void Collect(ExpressionNode node)
        {
            if (node is BinaryExpression { Operator: "+", Left: var left, Right: var right }) { Collect(left); Collect(right); }
            else terms.Add(node);
        }
        Collect(expression);
        return terms;
    }

    private static BigInteger Factorial(int value)
    {
        var result = BigInteger.One;
        for (var index = 2; index <= value; index++) result *= index;
        return result;
    }

    private static BigInteger BinomialCoefficient(int n, int k) => Factorial(n) / (Factorial(k) * Factorial(n - k));

    private static void Consume(ref int remaining)
    {
        if (remaining-- <= 0) throw new ExpansionLimitException();
    }

    private sealed class ExpansionLimitException : Exception;
}
