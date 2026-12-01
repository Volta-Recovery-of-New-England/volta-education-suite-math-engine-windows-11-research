using System.Collections.Immutable;
using System.Numerics;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Symbolics;

public sealed class PolynomialMonomial : IEquatable<PolynomialMonomial>
{
    public PolynomialMonomial(IReadOnlyDictionary<string, int>? exponents = null)
    {
        var values = (exponents ?? new Dictionary<string, int>()).Where(pair => pair.Value != 0).ToDictionary(pair => pair.Key, pair => pair.Value, StringComparer.OrdinalIgnoreCase);
        if (values.Any(pair => pair.Value < 0)) throw new ArgumentException("Polynomial exponents must be nonnegative.", nameof(exponents));
        Exponents = values.ToImmutableDictionary(StringComparer.OrdinalIgnoreCase);
    }
    public IReadOnlyDictionary<string, int> Exponents { get; }
    public string CanonicalKey => Exponents.OrderBy(pair => pair.Key, StringComparer.OrdinalIgnoreCase).Select(pair => $"{pair.Key}^{pair.Value}").Aggregate("1", (current, item) => $"{current}*{item}");
    public PolynomialMonomial Multiply(PolynomialMonomial other)
    {
        var result = Exponents.ToDictionary(pair => pair.Key, pair => pair.Value, StringComparer.OrdinalIgnoreCase);
        foreach (var pair in other.Exponents) result[pair.Key] = result.GetValueOrDefault(pair.Key) + pair.Value;
        return new(result);
    }
    public bool Equals(PolynomialMonomial? other) => other is not null && CanonicalKey.Equals(other.CanonicalKey, StringComparison.OrdinalIgnoreCase);
    public override bool Equals(object? obj) => obj is PolynomialMonomial other && Equals(other);
    public override int GetHashCode() => StringComparer.OrdinalIgnoreCase.GetHashCode(CanonicalKey);
}

public sealed class SparsePolynomial
{
    private readonly ImmutableDictionary<PolynomialMonomial, Rational> _terms;
    private SparsePolynomial(IEnumerable<KeyValuePair<PolynomialMonomial, Rational>> terms)
        => _terms = terms.Where(pair => pair.Value != Rational.Zero).ToImmutableDictionary(pair => pair.Key, pair => pair.Value);
    public IReadOnlyDictionary<PolynomialMonomial, Rational> Terms => _terms;
    public bool IsZero => _terms.Count == 0;
    public int TotalDegree => _terms.Count == 0 ? -1 : _terms.Keys.Max(monomial => monomial.Exponents.Values.Sum());
    public int DegreeIn(string variable)
    {
        _ = new SymbolExpression(variable);
        return _terms.Count == 0 ? -1 : _terms.Keys.Max(monomial => monomial.Exponents.GetValueOrDefault(variable));
    }
    public KeyValuePair<PolynomialMonomial, Rational>? LeadingTerm => _terms.Count == 0
        ? null
        : _terms
            .OrderByDescending(pair => pair.Key.Exponents.Values.Sum())
            .ThenByDescending(pair => pair.Key.CanonicalKey, StringComparer.Ordinal)
            .First();
    public Rational LeadingCoefficient => LeadingTerm?.Value ?? Rational.Zero;
    public SparsePolynomial CoefficientOf(string variable, int power)
    {
        _ = new SymbolExpression(variable);
        if (power < 0) throw new ArgumentOutOfRangeException(nameof(power));
        var terms = _terms.Where(pair => pair.Key.Exponents.GetValueOrDefault(variable) == power).Select(pair => new KeyValuePair<PolynomialMonomial, Rational>(new PolynomialMonomial(pair.Key.Exponents.Where(item => !item.Key.Equals(variable, StringComparison.OrdinalIgnoreCase)).ToDictionary(item => item.Key, item => item.Value)), pair.Value));
        return new(terms);
    }
    public IReadOnlyList<Rational> CoefficientList(string variable)
    {
        var degree = DegreeIn(variable);
        return degree < 0 ? Array.Empty<Rational>() : Enumerable.Range(0, degree + 1).Reverse().Select(power => CoefficientOf(variable, power).Terms.TryGetValue(new PolynomialMonomial(), out var coefficient) ? coefficient : Rational.Zero).ToArray();
    }
    public static SparsePolynomial Zero { get; } = new([]);
    public static SparsePolynomial FromTerm(PolynomialMonomial monomial, Rational coefficient) => new([new KeyValuePair<PolynomialMonomial, Rational>(monomial, coefficient)]);
    public SparsePolynomial Add(SparsePolynomial other, int sign = 1)
    {
        var result = _terms.ToDictionary(pair => pair.Key, pair => pair.Value);
        foreach (var pair in other._terms)
        {
            var monomial = result.Keys.FirstOrDefault(existing => existing.Equals(pair.Key)) ?? pair.Key;
            result[monomial] = (result.TryGetValue(monomial, out var current) ? current : Rational.Zero) + (sign == 1 ? pair.Value : -pair.Value);
            if (result[monomial] == Rational.Zero) result.Remove(monomial);
        }
        return new(result);
    }
    public SparsePolynomial Subtract(SparsePolynomial other) => Add(other, -1);
    public SparsePolynomial Scale(Rational factor) => new(_terms.Select(pair => new KeyValuePair<PolynomialMonomial, Rational>(pair.Key, pair.Value * factor)));
    /// <summary>The exact partial derivative with respect to one variable.</summary>
    public SparsePolynomial Derivative(string variable)
    {
        _ = new SymbolExpression(variable);
        var terms = new List<KeyValuePair<PolynomialMonomial, Rational>>();
        foreach (var pair in _terms)
        {
            var power = pair.Key.Exponents.GetValueOrDefault(variable);
            if (power == 0) continue;
            var exponents = pair.Key.Exponents.Where(item => !item.Key.Equals(variable, StringComparison.OrdinalIgnoreCase)).ToDictionary(item => item.Key, item => item.Value);
            if (power > 1) exponents[variable] = power - 1;
            terms.Add(new(new PolynomialMonomial(exponents), pair.Value * new Rational(power, 1)));
        }
        return new(terms);
    }
    public SparsePolynomial Multiply(SparsePolynomial other)
    {
        var result = new Dictionary<PolynomialMonomial, Rational>();
        foreach (var left in _terms)
        foreach (var right in other._terms)
        {
            var monomial = left.Key.Multiply(right.Key);
            var existing = result.Keys.FirstOrDefault(candidate => candidate.Equals(monomial)) ?? monomial;
            result[existing] = (result.TryGetValue(existing, out var current) ? current : Rational.Zero) + left.Value * right.Value;
        }
        return new(result);
    }
    public SparsePolynomial Power(int exponent)
    {
        if (exponent < 0) throw new ArgumentOutOfRangeException(nameof(exponent));
        var result = FromTerm(new PolynomialMonomial(), Rational.One);
        var factor = this;
        var remaining = exponent;
        while (remaining > 0)
        {
            if ((remaining & 1) != 0) result = MultiplyWithinPowerBudget(result, factor);
            remaining >>= 1;
            if (remaining > 0) factor = MultiplyWithinPowerBudget(factor, factor);
        }
        return result;
    }

    private static SparsePolynomial MultiplyWithinPowerBudget(SparsePolynomial left, SparsePolynomial right)
    {
        const int maximumTermProducts = 16_384;
        const long maximumCoefficientBits = 4096;
        if ((long)left._terms.Count * right._terms.Count > maximumTermProducts)
            throw new InvalidOperationException("Polynomial power exceeds the configured multiplication budget.");
        foreach (var leftTerm in left._terms)
        foreach (var rightTerm in right._terms)
        {
            if (leftTerm.Value.Numerator.GetBitLength() + rightTerm.Value.Numerator.GetBitLength() > maximumCoefficientBits + 1
                || leftTerm.Value.Denominator.GetBitLength() + rightTerm.Value.Denominator.GetBitLength() > maximumCoefficientBits + 1)
                throw new InvalidOperationException("Polynomial power exceeds the configured coefficient-growth budget.");
            foreach (var exponent in leftTerm.Key.Exponents)
                if ((long)exponent.Value + rightTerm.Key.Exponents.GetValueOrDefault(exponent.Key) > int.MaxValue)
                    throw new InvalidOperationException("Polynomial power exceeds the supported degree range.");
        }

        var product = left.Multiply(right);
        if (product._terms.Values.Any(value => value.Numerator.GetBitLength() > maximumCoefficientBits || value.Denominator.GetBitLength() > maximumCoefficientBits))
            throw new InvalidOperationException("Polynomial power exceeds the configured coefficient-growth budget.");
        return product;
    }
    public SparsePolynomial Compose(string variable, SparsePolynomial replacement)
    {
        _ = new SymbolExpression(variable);
        ArgumentNullException.ThrowIfNull(replacement);
        var result = Zero;
        foreach (var term in _terms)
        {
            var exponent = term.Key.Exponents.GetValueOrDefault(variable);
            var remaining = new PolynomialMonomial(term.Key.Exponents.Where(item => !item.Key.Equals(variable, StringComparison.OrdinalIgnoreCase)).ToDictionary(item => item.Key, item => item.Value));
            result = result.Add(FromTerm(remaining, term.Value).Multiply(replacement.Power(exponent)));
        }
        return result;
    }
    public PolynomialDivisionResult DivideBy(SparsePolynomial divisor, string variable)
    {
        ArgumentNullException.ThrowIfNull(divisor);
        _ = new SymbolExpression(variable);
        if (divisor.IsZero) throw new DivideByZeroException("Polynomial divisor cannot be zero.");
        if (!IsUnivariate(variable) || !divisor.IsUnivariate(variable)) throw new InvalidOperationException("Polynomial division requires a declared univariate domain.");
        var quotient = Zero;
        var remainder = this;
        var divisorDegree = divisor.DegreeIn(variable);
        var divisorCoefficient = divisor.LeadingCoefficient;
        while (!remainder.IsZero && remainder.DegreeIn(variable) >= divisorDegree)
        {
            var exponent = remainder.DegreeIn(variable) - divisorDegree;
            var coefficient = remainder.LeadingCoefficient / divisorCoefficient;
            var term = FromTerm(new PolynomialMonomial(new Dictionary<string, int> { [variable] = exponent }), coefficient);
            quotient = quotient.Add(term);
            remainder = remainder.Subtract(divisor.Multiply(term));
        }
        return new(quotient, remainder);
    }
    public SparsePolynomial MakeMonic()
    {
        if (IsZero) return this;
        return Scale(Rational.One / LeadingCoefficient);
    }
    public SparsePolynomial Gcd(SparsePolynomial other, string variable)
    {
        ArgumentNullException.ThrowIfNull(other);
        var left = this;
        var right = other;
        if (left.IsZero) return right.MakeMonic();
        if (right.IsZero) return left.MakeMonic();
        while (!right.IsZero)
        {
            var remainder = left.DivideBy(right, variable).Remainder;
            left = right;
            right = remainder;
        }
        return left.MakeMonic();
    }
    public SparsePolynomial Lcm(SparsePolynomial other, string variable)
    {
        ArgumentNullException.ThrowIfNull(other);
        if (IsZero || other.IsZero) return Zero;
        var gcd = Gcd(other, variable);
        return Multiply(other).DivideBy(gcd, variable).Quotient.MakeMonic();
    }
    private bool IsUnivariate(string variable) => _terms.Keys.All(monomial => monomial.Exponents.Keys.All(name => name.Equals(variable, StringComparison.OrdinalIgnoreCase)));
    public ExpressionNode ToExpression()
    {
        if (_terms.Count == 0) return LiteralExpression.Integer(0);
        var terms = _terms.OrderByDescending(pair => pair.Key.CanonicalKey, StringComparer.Ordinal).Select(BuildTerm).ToArray();
        return terms.Skip(1).Aggregate(terms[0], (current, term) => new BinaryExpression("+", current, term));
    }
    /// <summary>The polynomial as a reader writes it: a minus sign between terms instead of a negative coefficient, and no coefficient of one.</summary>
    public ExpressionNode ToDisplayExpression()
    {
        if (_terms.Count == 0) return LiteralExpression.Integer(0);
        ExpressionNode? total = null;
        foreach (var pair in _terms.OrderByDescending(pair => pair.Key.CanonicalKey, StringComparer.Ordinal))
        {
            var negative = pair.Value < Rational.Zero;
            var magnitude = negative ? -pair.Value : pair.Value;
            var term = BuildTerm(new(pair.Key, magnitude));
            total = total is null ? negative ? new UnaryExpression("-", term) : term : new BinaryExpression(negative ? "-" : "+", total, term);
        }
        return total!;
    }
    public static bool TryFromExpression(ExpressionNode expression, out SparsePolynomial polynomial)
    {
        try { polynomial = Parse(expression); return true; }
        catch (InvalidOperationException) { polynomial = Zero; return false; }
        catch (ArgumentException) { polynomial = Zero; return false; }
    }
    private static SparsePolynomial Parse(ExpressionNode expression) => expression switch
    {
        LiteralExpression { LiteralKind: LiteralKind.Integer, Value: var value } => FromTerm(new PolynomialMonomial(), new Rational(BigInteger.Parse(value), BigInteger.One)),
        NumericValueExpression { Value: { Exactness: Exactness.Exact, Kind: NumericKind.Integer, IntegerValue: var value } } => FromTerm(new PolynomialMonomial(), new Rational(value, BigInteger.One)),
        NumericValueExpression { Value: { Exactness: Exactness.Exact, Kind: NumericKind.Rational, RationalValue: var value } } => FromTerm(new PolynomialMonomial(), value),
        SymbolExpression symbol => FromTerm(new PolynomialMonomial(new Dictionary<string, int> { [symbol.Name] = 1 }), Rational.One),
        UnaryExpression { Operator: "-", Operand: var operand } => Zero.Add(Parse(operand), -1),
        BinaryExpression { Operator: "+", Left: var left, Right: var right } => Parse(left).Add(Parse(right)),
        BinaryExpression { Operator: "-", Left: var left, Right: var right } => Parse(left).Add(Parse(right), -1),
        BinaryExpression { Operator: "*", Left: var left, Right: var right } => Parse(left).Multiply(Parse(right)),
        BinaryExpression { Operator: "/", Left: var left, Right: var right } => Divide(Parse(left), Parse(right)),
        BinaryExpression { Operator: "^", Left: var left, Right: LiteralExpression { LiteralKind: LiteralKind.Integer, Value: var exponent } } when int.TryParse(exponent, out var power) && power >= 0 => Parse(left).Power(power),
        _ => throw new InvalidOperationException("Expression is outside the supported polynomial domain.")
    };
    private static SparsePolynomial Divide(SparsePolynomial numerator, SparsePolynomial denominator)
    {
        if (denominator._terms.Count != 1 || denominator._terms.Keys.Single().Exponents.Count != 0) throw new InvalidOperationException("Polynomial division requires a nonzero constant denominator.");
        var divisor = denominator._terms.Single().Value;
        if (divisor == Rational.Zero) throw new InvalidOperationException("Polynomial denominator cannot be zero.");
        return new(numerator._terms.Select(pair => new KeyValuePair<PolynomialMonomial, Rational>(pair.Key, pair.Value / divisor)));
    }
    private static ExpressionNode BuildTerm(KeyValuePair<PolynomialMonomial, Rational> term)
    {
        var factors = new List<ExpressionNode>();
        if (term.Value != Rational.One || term.Key.Exponents.Count == 0) factors.Add(term.Value.Denominator == BigInteger.One ? LiteralExpression.Integer(term.Value.Numerator) : new NumericValueExpression(NumericValue.Rational(term.Value)));
        foreach (var exponent in term.Key.Exponents.OrderBy(pair => pair.Key, StringComparer.OrdinalIgnoreCase)) factors.Add(exponent.Value == 1 ? new SymbolExpression(exponent.Key) : new BinaryExpression("^", new SymbolExpression(exponent.Key), LiteralExpression.Integer(exponent.Value)));
        return factors.Skip(1).Aggregate(factors[0], (current, factor) => new BinaryExpression("*", current, factor));
    }
}

public sealed record PolynomialDivisionResult(SparsePolynomial Quotient, SparsePolynomial Remainder);
