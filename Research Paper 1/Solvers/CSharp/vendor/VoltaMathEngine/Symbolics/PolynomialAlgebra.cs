using System.Numerics;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Symbolics;

/// <summary>Exact expand, factor and cancel over polynomials with rational coefficients.</summary>
public static class PolynomialAlgebra
{
    private const int MaximumPower = 64;
    private const long MaximumDivisorSearch = 1_000_000_000_000;

    public static SymbolicResult Expand(ExpressionNode expression)
    {
        ArgumentNullException.ThrowIfNull(expression);
        if (!TryParse(expression, out var polynomial)) return ExpressionExpansionService.Expand(expression);
        return SymbolicResult.Evaluated(Render(ReduceImaginaryUnit(polynomial)), "expand");
    }

    public static SymbolicResult Factor(ExpressionNode expression)
    {
        ArgumentNullException.ThrowIfNull(expression);
        if (!TryParse(expression, out var polynomial) || polynomial.IsZero) return SymbolicResult.Unchanged(expression, "factor");
        var factored = FactorPolynomial(polynomial);
        return factored is null ? SymbolicResult.Unchanged(Render(polynomial), "factor") : SymbolicResult.Evaluated(factored, "factor");
    }

    /// <summary>Collects like terms and cancels a shared polynomial factor between numerator and denominator.</summary>
    public static SymbolicResult Simplify(ExpressionNode expression)
    {
        ArgumentNullException.ThrowIfNull(expression);
        if (expression is BinaryExpression { Operator: "/", Left: var numerator, Right: var denominator }
            && TryParse(numerator, out var top) && TryParse(denominator, out var bottom) && !bottom.IsZero)
        {
            var variables = Variables(top).Union(Variables(bottom), StringComparer.OrdinalIgnoreCase).ToArray();
            if (variables.Length == 1 && top.DegreeIn(variables[0]) >= 1 && bottom.DegreeIn(variables[0]) >= 1)
            {
                var variable = variables[0];
                var common = top.Gcd(bottom, variable);
                if (common.DegreeIn(variable) >= 1)
                {
                    var reducedTop = top.DivideBy(common, variable).Quotient;
                    var reducedBottom = bottom.DivideBy(common, variable).Quotient;
                    var cancelled = SymbolicResult.Evaluated(RenderQuotient(reducedTop, reducedBottom), "simplify-cancel");
                    return cancelled.WithCondition(new BinaryExpression("!=", Render(common), LiteralExpression.Integer(0)));
                }
            }
        }
        if (TryParse(expression, out var polynomial) && !HasProductOfSums(expression))
            return SymbolicResult.Evaluated(Render(ReduceImaginaryUnit(polynomial)), "simplify-collect");
        var tidy = AlgebraicNormalizer.Normalize(expression);
        if (tidy.Expression.CanonicalForm == expression.CanonicalForm) return SymbolicResult.Unchanged(expression, "simplify");
        return tidy.Conditions.Aggregate(SymbolicResult.Evaluated(tidy.Expression, "simplify-collect"), static (current, condition) => current.WithCondition(condition));
    }

    /// <summary>The imaginary unit satisfies i^2 = -1, so a power of i is one of 1, i, -1 or -i. The numerical evaluator already reads i this way; this makes expand and simplify agree with it.</summary>
    internal static SparsePolynomial ReduceImaginaryUnit(SparsePolynomial polynomial)
    {
        var reduced = SparsePolynomial.Zero;
        var changed = false;
        foreach (var (monomial, coefficient) in polynomial.Terms)
        {
            var name = monomial.Exponents.Keys.FirstOrDefault(static key => key.Equals("i", StringComparison.OrdinalIgnoreCase));
            if (name is null || monomial.Exponents[name] < 2) { reduced = reduced.Add(SparsePolynomial.FromTerm(monomial, coefficient)); continue; }
            changed = true;
            var power = monomial.Exponents[name] % 4;
            var rest = monomial.Exponents.Where(pair => pair.Key != name).ToDictionary(static pair => pair.Key, static pair => pair.Value);
            if (power == 1 || power == 3) rest[name] = 1;
            var sign = power is 2 or 3 ? -coefficient : coefficient;
            reduced = reduced.Add(SparsePolynomial.FromTerm(new PolynomialMonomial(rest), sign));
        }
        return changed ? reduced : polynomial;
    }

    private static bool TryParse(ExpressionNode expression, out SparsePolynomial polynomial)
    {
        polynomial = SparsePolynomial.Zero;
        if (MaximumExponent(expression) > MaximumPower) return false;
        return SparsePolynomial.TryFromExpression(expression, out polynomial);
    }

    private static int MaximumExponent(ExpressionNode expression)
    {
        var largest = 0;
        foreach (var node in expression.TraversePreOrder())
            if (node is BinaryExpression { Operator: "^", Right: LiteralExpression { LiteralKind: LiteralKind.Integer, Value: var text } })
                largest = Math.Max(largest, BigInteger.TryParse(text, out var power) && power < int.MaxValue ? (int)power : int.MaxValue);
        return largest;
    }

    private static bool HasProductOfSums(ExpressionNode expression) => expression.TraversePreOrder().Any(node => node switch
    {
        BinaryExpression { Operator: "*", Left: var left, Right: var right } => ContainsSum(left) && ContainsSum(right),
        BinaryExpression { Operator: "^", Left: var left } => ContainsSum(left),
        _ => false
    });

    private static bool ContainsSum(ExpressionNode expression) =>
        expression.TraversePreOrder().Any(node => node is BinaryExpression { Operator: "+" or "-" });

    private static string[] Variables(SparsePolynomial polynomial) => polynomial.Terms.Keys
        .SelectMany(monomial => monomial.Exponents.Keys)
        .Distinct(StringComparer.OrdinalIgnoreCase)
        .OrderBy(name => name, StringComparer.OrdinalIgnoreCase)
        .ToArray();

    // Factoring.

    private static ExpressionNode? FactorPolynomial(SparsePolynomial polynomial)
    {
        var variables = Variables(polynomial);
        var monomialPowers = new Dictionary<string, int>(StringComparer.OrdinalIgnoreCase);
        foreach (var variable in variables)
        {
            var lowest = polynomial.Terms.Keys.Min(monomial => monomial.Exponents.GetValueOrDefault(variable));
            if (lowest > 0) monomialPowers[variable] = lowest;
        }

        var reduced = monomialPowers.Count == 0
            ? polynomial
            : SparsePolynomial.Zero.Add(polynomial.Terms.Aggregate(SparsePolynomial.Zero, (sum, pair) => sum.Add(SparsePolynomial.FromTerm(
                new PolynomialMonomial(pair.Key.Exponents.ToDictionary(item => item.Key, item => item.Value - monomialPowers.GetValueOrDefault(item.Key))
                    .Where(item => item.Value > 0).ToDictionary(item => item.Key, item => item.Value)), pair.Value))));

        var factors = new List<(SparsePolynomial Polynomial, int Multiplicity)>();
        var remaining = Variables(reduced);
        if (remaining.Length == 1 && reduced.DegreeIn(remaining[0]) >= 2)
        {
            var split = FactorUnivariate(reduced, remaining[0]);
            if (split is null) return null;
            factors.AddRange(split);
        }
        else if (remaining.Length > 1 && SplitPerfectPowerBinomial(reduced) is { } split)
        {
            factors.AddRange(split.Select(part => (ClearDenominators(part), 1)));
        }
        else if (remaining.Length > 0 || reduced.TotalDegree > 0)
        {
            factors.Add((MakePrimitive(reduced), 1));
        }

        var product = SparsePolynomial.FromTerm(new PolynomialMonomial(), Rational.One);
        foreach (var (variable, power) in monomialPowers)
            product = product.Multiply(SparsePolynomial.FromTerm(new PolynomialMonomial(new Dictionary<string, int> { [variable] = power }), Rational.One));
        foreach (var (factor, multiplicity) in factors) product = product.Multiply(factor.Power(multiplicity));
        if (product.IsZero) return null;
        var constant = polynomial.LeadingCoefficient / product.LeadingCoefficient;
        if (!polynomial.Subtract(product.Scale(constant)).IsZero) return null;

        var written = new List<ExpressionNode>();
        foreach (var (variable, power) in monomialPowers.OrderBy(item => item.Key, StringComparer.OrdinalIgnoreCase))
            written.Add(power == 1 ? new SymbolExpression(variable) : new BinaryExpression("^", new SymbolExpression(variable), LiteralExpression.Integer(power)));
        var ordered = factors.Where(item => item.Polynomial.TotalDegree > 0)
            .OrderBy(item => item.Polynomial.TotalDegree).ThenBy(item => item.Polynomial.CoefficientList(Variables(item.Polynomial).FirstOrDefault() ?? "x").Select(value => value.ToString()).Aggregate("", (a, b) => a + "," + b), StringComparer.Ordinal);
        foreach (var (factor, multiplicity) in ordered)
        {
            var rendered = Render(factor);
            written.Add(multiplicity == 1 ? rendered : new BinaryExpression("^", rendered, LiteralExpression.Integer(multiplicity)));
        }

        if (monomialPowers.Count == 0 && factors.Count == 1 && factors[0].Multiplicity == 1) return null;
        var meaningfulFactors = written.Count + (constant == Rational.One ? 0 : 1);
        if (meaningfulFactors <= 1 && monomialPowers.Count == 0 && factors.Count == 1 && factors[0].Multiplicity == 1) return null;
        if (written.Count == 0) return RationalExpression(constant);
        var body = written.Skip(1).Aggregate(written[0], (current, item) => new BinaryExpression("*", current, item));
        if (constant == Rational.One) return body;
        if (constant == -Rational.One) return new UnaryExpression("-", body);
        return new BinaryExpression("*", RationalExpression(constant), body);
    }

    /// <summary>a^2 - b^2, a^3 + b^3 and a^3 - b^3 when both terms are perfect powers, in any number of variables.</summary>
    private static List<SparsePolynomial>? SplitPerfectPowerBinomial(SparsePolynomial polynomial)
    {
        if (polynomial.Terms.Count != 2) return null;
        var terms = polynomial.Terms.ToArray();
        static SparsePolynomial? Root(KeyValuePair<PolynomialMonomial, Rational> term, int k)
        {
            if (term.Key.Exponents.Values.Any(power => power % k != 0)) return null;
            var negative = term.Value.Numerator.Sign < 0;
            if (negative && k % 2 == 0) return null;
            var numerator = IntegerRoot(BigInteger.Abs(term.Value.Numerator), k);
            var denominator = IntegerRoot(term.Value.Denominator, k);
            if (numerator is null || denominator is null) return null;
            var coefficient = new Rational(negative ? -numerator.Value : numerator.Value, denominator.Value);
            return SparsePolynomial.FromTerm(new PolynomialMonomial(term.Key.Exponents.ToDictionary(item => item.Key, item => item.Value / k)), coefficient);
        }
        if (terms[0].Value.Numerator.Sign != terms[1].Value.Numerator.Sign)
        {
            var positive = terms[0].Value.Numerator.Sign > 0 ? terms[0] : terms[1];
            var negative = terms[0].Value.Numerator.Sign > 0 ? terms[1] : terms[0];
            var a = Root(positive, 2);
            var b = Root(new(negative.Key, -negative.Value), 2);
            if (a is not null && b is not null) return [a.Subtract(b), a.Add(b)];
        }
        var cubeA = Root(terms[0], 3);
        var cubeB = Root(terms[1], 3);
        if (cubeA is not null && cubeB is not null)
            return [cubeA.Add(cubeB), cubeA.Multiply(cubeA).Subtract(cubeA.Multiply(cubeB)).Add(cubeB.Multiply(cubeB))];
        return null;
    }

    private static BigInteger? IntegerRoot(BigInteger value, int k)
    {
        if (value.Sign < 0 || value > new BigInteger(1L << 52)) return null;
        var guess = (BigInteger)Math.Round(Math.Pow((double)value, 1.0 / k));
        return BigInteger.Pow(guess, k) == value ? guess : null;
    }

    private static List<(SparsePolynomial Polynomial, int Multiplicity)>? FactorUnivariate(SparsePolynomial polynomial, string variable)
    {
        var result = new List<(SparsePolynomial, int)>();
        foreach (var (part, multiplicity) in SquareFreeParts(polynomial, variable))
        {
            var primitive = MakePrimitive(part);
            var remainder = primitive;
            foreach (var linear in RationalRootFactors(primitive, variable))
            {
                while (true)
                {
                    var division = remainder.DivideBy(linear, variable);
                    if (!division.Remainder.IsZero) break;
                    result.Add((linear, multiplicity));
                    remainder = division.Quotient;
                }
            }
            if (remainder.DegreeIn(variable) >= 1) result.Add((MakePrimitive(remainder), multiplicity));
        }
        return result.GroupBy(item => string.Join(",", item.Item1.Terms.OrderBy(pair => pair.Key.CanonicalKey, StringComparer.Ordinal).Select(pair => $"{pair.Key.CanonicalKey}:{pair.Value}")))
            .Select(group => (group.First().Item1, group.Sum(item => item.Item2))).ToList();
    }

    /// <summary>Yun's square-free decomposition: the parts are pairwise coprime and the polynomial is the product of part^multiplicity.</summary>
    private static IEnumerable<(SparsePolynomial Part, int Multiplicity)> SquareFreeParts(SparsePolynomial polynomial, string variable)
    {
        var derivative = polynomial.Derivative(variable);
        var gcd = polynomial.Gcd(derivative, variable);
        if (gcd.DegreeIn(variable) < 1) { yield return (polynomial, 1); yield break; }
        var b = polynomial.DivideBy(gcd, variable).Quotient;
        var c = derivative.DivideBy(gcd, variable).Quotient;
        var d = c.Subtract(b.Derivative(variable));
        for (var index = 1; b.DegreeIn(variable) >= 1 && index <= MaximumPower; index++)
        {
            var a = b.Gcd(d, variable);
            if (a.DegreeIn(variable) >= 1) yield return (a, index);
            b = b.DivideBy(a, variable).Quotient;
            c = d.DivideBy(a, variable).Quotient;
            d = c.Subtract(b.Derivative(variable));
        }
    }

    private static IEnumerable<SparsePolynomial> RationalRootFactors(SparsePolynomial polynomial, string variable)
    {
        var coefficients = polynomial.CoefficientList(variable).Select(value => value.Numerator).ToArray();
        if (coefficients.Length < 3) yield break;
        var constant = BigInteger.Abs(coefficients[^1]);
        var leading = BigInteger.Abs(coefficients[0]);
        if (constant.IsZero || constant > MaximumDivisorSearch || leading > MaximumDivisorSearch) yield break;
        var numerators = Divisors(constant);
        var denominators = Divisors(leading);
        if (numerators is null || denominators is null) yield break;
        foreach (var q in denominators)
            foreach (var p in numerators)
            {
                if (BigInteger.GreatestCommonDivisor(p, q) != BigInteger.One) continue;
                foreach (var signed in new[] { p, -p })
                    if (IsRoot(coefficients, signed, q))
                        yield return SparsePolynomial.FromTerm(new PolynomialMonomial(new Dictionary<string, int> { [variable] = 1 }), new Rational(q, BigInteger.One))
                            .Add(SparsePolynomial.FromTerm(new PolynomialMonomial(), new Rational(-signed, BigInteger.One)));
            }
    }

    private static bool IsRoot(BigInteger[] coefficients, BigInteger numerator, BigInteger denominator)
    {
        var sum = BigInteger.Zero;
        var degree = coefficients.Length - 1;
        for (var index = 0; index <= degree; index++)
            sum += coefficients[index] * BigInteger.Pow(numerator, degree - index) * BigInteger.Pow(denominator, index);
        return sum.IsZero;
    }

    private static List<BigInteger>? Divisors(BigInteger value)
    {
        var found = new List<BigInteger>();
        for (BigInteger candidate = 1; candidate * candidate <= value; candidate++)
        {
            if (candidate > 2_000_000) return null;
            if (value % candidate != 0) continue;
            found.Add(candidate);
            if (candidate * candidate != value) found.Add(value / candidate);
        }
        return found;
    }

    /// <summary>Scales by a positive factor to integer coefficients, keeping the written sign of the terms.</summary>
    private static SparsePolynomial ClearDenominators(SparsePolynomial polynomial) =>
        polynomial.Scale(new Rational(polynomial.Terms.Values.Select(value => value.Denominator).Aggregate(BigInteger.One, (a, b) => a * b / BigInteger.GreatestCommonDivisor(a, b)), BigInteger.One));

    /// <summary>Scales to integer coefficients with no common factor and a positive leading coefficient.</summary>
    private static SparsePolynomial MakePrimitive(SparsePolynomial polynomial)
    {
        var denominators = polynomial.Terms.Values.Select(value => value.Denominator).Aggregate(BigInteger.One, (a, b) => a * b / BigInteger.GreatestCommonDivisor(a, b));
        var scaled = polynomial.Scale(new Rational(denominators, BigInteger.One));
        var content = scaled.Terms.Values.Select(value => BigInteger.Abs(value.Numerator)).Aggregate(BigInteger.Zero, BigInteger.GreatestCommonDivisor);
        if (content.IsZero) return polynomial;
        var factor = new Rational(scaled.LeadingCoefficient.Numerator.Sign < 0 ? -BigInteger.One : BigInteger.One, content);
        return scaled.Scale(factor);
    }

    // Rendering.

    public static ExpressionNode Render(SparsePolynomial polynomial)
    {
        if (polynomial.IsZero) return LiteralExpression.Integer(0);
        var variables = Variables(polynomial);
        var ordered = polynomial.Terms
            .OrderByDescending(pair => pair.Key.Exponents.Values.Sum())
            .ThenByDescending(pair => string.Join(",", variables.Select(name => pair.Key.Exponents.GetValueOrDefault(name).ToString("D4"))), StringComparer.Ordinal)
            .ToArray();
        ExpressionNode? result = null;
        foreach (var pair in ordered)
        {
            var negative = pair.Value.Numerator.Sign < 0;
            var term = RenderTerm(pair.Key, negative ? -pair.Value : pair.Value, variables);
            result = result is null
                ? (negative ? new UnaryExpression("-", term) : term)
                : new BinaryExpression(negative ? "-" : "+", result, term);
        }
        return result!;
    }

    private static ExpressionNode RenderTerm(PolynomialMonomial monomial, Rational magnitude, string[] variables)
    {
        var factors = new List<ExpressionNode>();
        var hasVariables = monomial.Exponents.Values.Any(power => power > 0);
        if (magnitude != Rational.One || !hasVariables) factors.Add(RationalExpression(magnitude));
        foreach (var variable in variables)
        {
            var power = monomial.Exponents.GetValueOrDefault(variable);
            if (power == 0) continue;
            factors.Add(power == 1 ? new SymbolExpression(variable) : new BinaryExpression("^", new SymbolExpression(variable), LiteralExpression.Integer(power)));
        }
        return factors.Skip(1).Aggregate(factors[0], (current, factor) => new BinaryExpression("*", current, factor));
    }

    internal static ExpressionNode RenderQuotient(SparsePolynomial numerator, SparsePolynomial denominator)
    {
        if (denominator.Terms.Count == 1 && denominator.TotalDegree == 0)
            return Render(numerator.Scale(Rational.One / denominator.LeadingCoefficient));
        var top = Render(numerator);
        var bottom = Render(denominator);
        return new BinaryExpression("/", top, bottom);
    }

    private static ExpressionNode RationalExpression(Rational value) => value.Denominator == BigInteger.One
        ? (value.Numerator.Sign < 0 ? new UnaryExpression("-", LiteralExpression.Integer(-value.Numerator)) : LiteralExpression.Integer(value.Numerator))
        : new NumericValueExpression(NumericValue.Rational(value));
}
