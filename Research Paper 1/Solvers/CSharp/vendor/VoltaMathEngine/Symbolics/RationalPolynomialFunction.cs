using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Symbolics;

public sealed class RationalPolynomialFunction
{
    private RationalPolynomialFunction(SparsePolynomial numerator, SparsePolynomial denominator, IReadOnlyList<SparsePolynomial> excludedFactors)
        => (Numerator, Denominator, ExcludedFactors) = (numerator, denominator, excludedFactors);
    public SparsePolynomial Numerator { get; }
    public SparsePolynomial Denominator { get; }
    public IReadOnlyList<SparsePolynomial> ExcludedFactors { get; }
    public static RationalPolynomialFunction Create(SparsePolynomial numerator, SparsePolynomial denominator, string variable)
    {
        ArgumentNullException.ThrowIfNull(numerator);
        ArgumentNullException.ThrowIfNull(denominator);
        if (denominator.IsZero) throw new DivideByZeroException("Rational-function denominator cannot be zero.");
        var gcd = numerator.Gcd(denominator, variable);
        if (gcd.Terms.Count == 1 && gcd.LeadingCoefficient == VoltaMathEngine.Numerics.Rational.One && gcd.Terms.Single().Key.Exponents.Count == 0)
            return new(numerator, denominator, []);
        var reducedNumerator = numerator.DivideBy(gcd, variable).Quotient;
        var reducedDenominator = denominator.DivideBy(gcd, variable).Quotient;
        return new(reducedNumerator, reducedDenominator, [gcd]);
    }
    public RationalPolynomialFunction Add(RationalPolynomialFunction other, string variable) => Combine(other, variable, Numerator.Multiply(other.Denominator).Add(other.Numerator.Multiply(Denominator)), Denominator.Multiply(other.Denominator));
    public RationalPolynomialFunction Subtract(RationalPolynomialFunction other, string variable) => Combine(other, variable, Numerator.Multiply(other.Denominator).Subtract(other.Numerator.Multiply(Denominator)), Denominator.Multiply(other.Denominator));
    public RationalPolynomialFunction Multiply(RationalPolynomialFunction other, string variable) => Combine(other, variable, Numerator.Multiply(other.Numerator), Denominator.Multiply(other.Denominator));
    public RationalPolynomialFunction Divide(RationalPolynomialFunction other, string variable)
    {
        if (other.Numerator.IsZero) throw new DivideByZeroException("Cannot divide by the zero rational function.");
        return Combine(other, variable, Numerator.Multiply(other.Denominator), Denominator.Multiply(other.Numerator));
    }
    public RationalPolynomialFunction Power(int exponent, string variable)
    {
        if (exponent == 0) return new RationalPolynomialFunction(SparsePolynomial.FromTerm(new PolynomialMonomial(), VoltaMathEngine.Numerics.Rational.One), SparsePolynomial.FromTerm(new PolynomialMonomial(), VoltaMathEngine.Numerics.Rational.One), ExcludedFactors).Normalize(variable);
        if (exponent < 0) return new RationalPolynomialFunction(Denominator.Power(checked(-exponent)), Numerator.Power(checked(-exponent)), ExcludedFactors).Normalize(variable);
        return new RationalPolynomialFunction(Numerator.Power(exponent), Denominator.Power(exponent), ExcludedFactors).Normalize(variable);
    }
    private RationalPolynomialFunction Combine(RationalPolynomialFunction other, string variable, SparsePolynomial numerator, SparsePolynomial denominator)
    {
        var result = Create(numerator, denominator, variable);
        return new(result.Numerator, result.Denominator, result.ExcludedFactors.Concat(ExcludedFactors).Concat(other.ExcludedFactors).ToArray());
    }
    private RationalPolynomialFunction Normalize(string variable)
    {
        var normalized = Create(Numerator, Denominator, variable);
        var excluded = normalized.ExcludedFactors.Concat(ExcludedFactors)
            .DistinctBy(factor => factor.ToExpression().CanonicalForm)
            .ToArray();
        return new(normalized.Numerator, normalized.Denominator, excluded);
    }
    public ExpressionNode ToExpression() => new BinaryExpression("/", Numerator.ToExpression(), Denominator.ToExpression());
}
