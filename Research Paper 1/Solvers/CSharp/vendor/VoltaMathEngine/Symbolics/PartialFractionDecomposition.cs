using System.Numerics;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Symbolics;

public sealed record PartialFractionTerm(SparsePolynomial Numerator, SparsePolynomial Factor, int Power)
{
    public SparsePolynomial Denominator => Factor.Power(Power);
    public ExpressionNode ToExpression() => new BinaryExpression("/", Numerator.ToExpression(), Denominator.ToExpression());
}

public sealed record PartialFractionDecompositionResult(
    SparsePolynomial PolynomialPart,
    IReadOnlyList<PartialFractionTerm> Terms,
    IReadOnlyList<SparsePolynomial> ExcludedFactors,
    string Variable)
{
    public ExpressionNode ToExpression()
    {
        var parts = new List<ExpressionNode>();
        if (!PolynomialPart.IsZero) parts.Add(PolynomialPart.ToExpression());
        parts.AddRange(Terms.Where(term => !term.Numerator.IsZero).Select(term => term.ToExpression()));
        return parts.Count switch
        {
            0 => LiteralExpression.Integer(0),
            1 => parts[0],
            _ => parts.Skip(1).Aggregate(parts[0], (current, part) => new BinaryExpression("+", current, part))
        };
    }
}

/// <summary>Decomposes exact univariate rational functions over rational coefficients.</summary>
public static class PartialFractionDecomposition
{
    public static PartialFractionDecompositionResult Decompose(SparsePolynomial numerator, SparsePolynomial denominator, string variable)
    {
        ArgumentNullException.ThrowIfNull(numerator);
        ArgumentNullException.ThrowIfNull(denominator);
        _ = new SymbolExpression(variable);
        if (denominator.IsZero) throw new DivideByZeroException("Rational-function denominator cannot be zero.");
        if (!IsUnivariate(numerator, variable) || !IsUnivariate(denominator, variable)) throw new InvalidOperationException("Partial-fraction decomposition requires a declared univariate domain.");
        if (denominator.DegreeIn(variable) < 1)
        {
            var constant = Coefficient(denominator, variable, 0);
            if (constant == Rational.Zero) throw new DivideByZeroException("Rational-function denominator cannot be zero.");
            return new(numerator.Scale(Rational.One / constant), [], [], variable);
        }

        var rational = RationalPolynomialFunction.Create(numerator, denominator, variable);
        if (rational.Denominator.DegreeIn(variable) < 1)
        {
            var reducedConstant = Coefficient(rational.Denominator, variable, 0);
            return new(rational.Numerator.Scale(Rational.One / reducedConstant), [], rational.ExcludedFactors, variable);
        }
        var leading = rational.Denominator.LeadingCoefficient;
        var monicDenominator = rational.Denominator.Scale(Rational.One / leading);
        var scaledNumerator = rational.Numerator.Scale(Rational.One / leading);
        var division = scaledNumerator.DivideBy(monicDenominator, variable);
        var factors = FactorWithMultiplicity(monicDenominator, variable);
        var terms = SolveProperPart(division.Remainder, monicDenominator, factors, variable);
        return new(division.Quotient, terms, rational.ExcludedFactors, variable);
    }

    private static IReadOnlyList<PartialFractionTerm> SolveProperPart(
        SparsePolynomial properNumerator,
        SparsePolynomial denominator,
        IReadOnlyList<(SparsePolynomial Factor, int Multiplicity)> factors,
        string variable)
    {
        var unknowns = new List<(SparsePolynomial Factor, int Power, int Degree)>();
        foreach (var (factor, multiplicity) in factors)
        for (var power = 1; power <= multiplicity; power++)
        for (var basisDegree = 0; basisDegree < factor.DegreeIn(variable); basisDegree++)
            unknowns.Add((factor, power, basisDegree));

        var denominatorDegree = denominator.DegreeIn(variable);
        if (unknowns.Count != denominatorDegree) throw new InvalidOperationException("Partial-fraction basis is not complete.");
        var matrix = new Rational[denominatorDegree, denominatorDegree + 1];
        for (var row = 0; row < denominatorDegree; row++)
        {
            matrix[row, denominatorDegree] = Coefficient(properNumerator, variable, row);
            for (var column = 0; column < unknowns.Count; column++)
            {
                var unknown = unknowns[column];
                var divisor = unknown.Factor.Power(unknown.Power);
                var quotient = denominator.DivideBy(divisor, variable);
                var basis = quotient.Remainder.IsZero
                    ? quotient.Quotient.Multiply(Monomial(variable, unknown.Degree))
                    : throw new InvalidOperationException("Partial-fraction factor does not divide the denominator.");
                matrix[row, column] = Coefficient(basis, variable, row);
            }
        }

        var solution = Solve(matrix);
        var result = new List<PartialFractionTerm>();
        var offset = 0;
        foreach (var (factor, multiplicity) in factors)
        {
            for (var power = 1; power <= multiplicity; power++)
            {
                var coefficients = Enumerable.Range(0, factor.DegreeIn(variable)).Select(index => solution[offset + index]).ToArray();
                result.Add(new(FromCoefficients(variable, coefficients), factor, power));
                offset += factor.DegreeIn(variable);
            }
        }
        return result;
    }

    private static Rational[] Solve(Rational[,] matrix)
    {
        var size = matrix.GetLength(0);
        for (var column = 0; column < size; column++)
        {
            var pivot = Enumerable.Range(column, size - column).FirstOrDefault(row => matrix[row, column] != Rational.Zero, -1);
            if (pivot < 0) throw new InvalidOperationException("Partial-fraction coefficient system is singular.");
            if (pivot != column) SwapRows(matrix, pivot, column);
            var scale = matrix[column, column];
            for (var index = column; index <= size; index++) matrix[column, index] /= scale;
            for (var row = 0; row < size; row++)
            {
                if (row == column) continue;
                var factor = matrix[row, column];
                if (factor == Rational.Zero) continue;
                for (var index = column; index <= size; index++) matrix[row, index] -= factor * matrix[column, index];
            }
        }
        return Enumerable.Range(0, size).Select(row => matrix[row, size]).ToArray();
    }

    private static void SwapRows(Rational[,] matrix, int first, int second)
    {
        for (var column = 0; column < matrix.GetLength(1); column++) (matrix[first, column], matrix[second, column]) = (matrix[second, column], matrix[first, column]);
    }

    private static IReadOnlyList<(SparsePolynomial Factor, int Multiplicity)> FactorWithMultiplicity(SparsePolynomial polynomial, string variable)
    {
        var factors = new List<(SparsePolynomial Factor, int Multiplicity)>();
        foreach (var factor in FactorSquareFree(polynomial, variable).GroupBy(item => item.ToExpression().CanonicalForm, StringComparer.Ordinal).Select(group => group.First()))
        {
            var remaining = polynomial;
            var multiplicity = 0;
            while (!remaining.IsZero)
            {
                var division = remaining.DivideBy(factor, variable);
                if (!division.Remainder.IsZero) break;
                remaining = division.Quotient;
                multiplicity++;
            }
            if (multiplicity > 0) factors.Add((factor, multiplicity));
        }
        var product = factors.Aggregate(SparsePolynomial.FromTerm(new PolynomialMonomial(), Rational.One), (current, item) => current.Multiply(item.Factor.Power(item.Multiplicity)));
        if (!polynomial.Subtract(product).IsZero) throw new InvalidOperationException("Denominator contains an unsupported factorization.");
        return factors;
    }

    private static IReadOnlyList<SparsePolynomial> FactorSquareFree(SparsePolynomial polynomial, string variable)
    {
        if (polynomial.DegreeIn(variable) <= 1) return [polynomial.MakeMonic()];
        if (TryFindRationalRoot(polynomial, variable, out var root))
        {
            var factor = FromCoefficients(variable, [-root, Rational.One]);
            var quotient = polynomial.DivideBy(factor, variable).Quotient;
            return [factor, .. FactorSquareFree(quotient, variable)];
        }
        if (TrySquareRoot(polynomial, variable, out var squareRoot)) return [.. FactorSquareFree(squareRoot, variable)];
        if (TrySplitEvenQuartic(polynomial, variable, out var left, out var right)) return [left, right];
        return [polynomial.MakeMonic()];
    }

    private static bool TryFindRationalRoot(SparsePolynomial polynomial, string variable, out Rational root)
    {
        root = Rational.Zero;
        var degree = polynomial.DegreeIn(variable);
        var coefficients = Enumerable.Range(0, degree + 1).Select(power => Coefficient(polynomial, variable, power)).ToArray();
        var commonDenominator = coefficients.Select(coefficient => coefficient.Denominator).Aggregate(BigInteger.One, LeastCommonMultiple);
        var integerCoefficients = coefficients.Select(coefficient => coefficient.Numerator * (commonDenominator / coefficient.Denominator)).ToArray();
        var constant = integerCoefficients[0];
        var leading = integerCoefficients[^1];
        if (constant.IsZero) return true;
        foreach (var numerator in Divisors(BigInteger.Abs(constant)))
        foreach (var denominator in Divisors(BigInteger.Abs(leading)))
        foreach (var candidate in new[] { new Rational(numerator, denominator), new Rational(-numerator, denominator) })
        {
            if (Evaluate(polynomial, variable, candidate) == Rational.Zero) { root = candidate; return true; }
        }
        return false;
    }

    private static BigInteger LeastCommonMultiple(BigInteger left, BigInteger right) => BigInteger.Abs(left / BigInteger.GreatestCommonDivisor(left, right) * right);

    private static bool TrySquareRoot(SparsePolynomial polynomial, string variable, out SparsePolynomial root)
    {
        root = SparsePolynomial.Zero;
        var degree = polynomial.DegreeIn(variable);
        if (degree < 2 || degree % 2 != 0 || Coefficient(polynomial, variable, degree) != Rational.One) return false;
        var rootDegree = degree / 2;
        var coefficients = Enumerable.Repeat(Rational.Zero, rootDegree + 1).ToArray();
        coefficients[rootDegree] = Rational.One;
        for (var rootPower = rootDegree - 1; rootPower >= 0; rootPower--)
        {
            var targetPower = rootDegree + rootPower;
            var known = Rational.Zero;
            for (var left = rootPower + 1; left <= rootDegree; left++)
            for (var right = rootPower + 1; right <= rootDegree; right++)
                if (left + right == targetPower) known += coefficients[left] * coefficients[right];
            coefficients[rootPower] = (Coefficient(polynomial, variable, targetPower) - known) / new Rational(2, 1);
        }
        var candidate = FromCoefficients(variable, coefficients);
        if (candidate.Power(2).Subtract(polynomial).IsZero) { root = candidate; return true; }
        return false;
    }

    private static bool TrySplitEvenQuartic(SparsePolynomial polynomial, string variable, out SparsePolynomial left, out SparsePolynomial right)
    {
        left = right = SparsePolynomial.Zero;
        if (polynomial.DegreeIn(variable) != 4 || Coefficient(polynomial, variable, 4) != Rational.One || Coefficient(polynomial, variable, 3) != Rational.Zero || Coefficient(polynomial, variable, 1) != Rational.Zero) return false;
        var sum = Coefficient(polynomial, variable, 2);
        var product = Coefficient(polynomial, variable, 0);
        var discriminant = sum * sum - new Rational(4, 1) * product;
        if (!TryRationalSquare(discriminant, out var square)) return false;
        var first = (sum + square) / new Rational(2, 1);
        var second = (sum - square) / new Rational(2, 1);
        left = FromCoefficients(variable, [first, Rational.Zero, Rational.One]);
        right = FromCoefficients(variable, [second, Rational.Zero, Rational.One]);
        return true;
    }

    private static bool TryRationalSquare(Rational value, out Rational square)
    {
        square = Rational.Zero;
        if (value.Numerator < 0 || !TryIntegerSquare(value.Numerator, out var numerator) || !TryIntegerSquare(value.Denominator, out var denominator)) return false;
        square = new Rational(numerator, denominator);
        return true;
    }

    private static bool TryIntegerSquare(BigInteger value, out BigInteger root)
    {
        if (value < 2) { root = value; return true; }
        root = BigInteger.One << ((int)Math.Ceiling(BigInteger.Log(value, 2) / 2));
        while (true)
        {
            var next = (root + value / root) / 2;
            if (next >= root) break;
            root = next;
        }
        return root * root == value;
    }

    private static IEnumerable<BigInteger> Divisors(BigInteger value)
    {
        if (value.IsZero) yield break;
        for (var index = BigInteger.One; index * index <= value; index++)
            if (value % index == BigInteger.Zero)
            {
                yield return index;
                if (index * index != value) yield return value / index;
            }
    }

    private static Rational Evaluate(SparsePolynomial polynomial, string variable, Rational value)
    {
        var result = Rational.Zero;
        for (var power = polynomial.DegreeIn(variable); power >= 0; power--) result = result * value + Coefficient(polynomial, variable, power);
        return result;
    }

    private static Rational Coefficient(SparsePolynomial polynomial, string variable, int degree)
        => polynomial.CoefficientOf(variable, degree).Terms.TryGetValue(new PolynomialMonomial(), out var coefficient) ? coefficient : Rational.Zero;

    private static bool IsUnivariate(SparsePolynomial polynomial, string variable)
        => polynomial.Terms.Keys.All(monomial => monomial.Exponents.Keys.All(name => name.Equals(variable, StringComparison.OrdinalIgnoreCase)));

    private static SparsePolynomial Monomial(string variable, int degree) => FromCoefficients(variable, Enumerable.Repeat(Rational.Zero, degree).Append(Rational.One).ToArray());

    private static SparsePolynomial FromCoefficients(string variable, IReadOnlyList<Rational> coefficients)
    {
        var terms = coefficients.Select((coefficient, degree) => new KeyValuePair<PolynomialMonomial, Rational>(new PolynomialMonomial(degree == 0 ? null : new Dictionary<string, int> { [variable] = degree }), coefficient));
        return terms.Any(term => term.Value != Rational.Zero) ? Build(terms) : SparsePolynomial.Zero;
    }

    private static SparsePolynomial Build(IEnumerable<KeyValuePair<PolynomialMonomial, Rational>> terms)
    {
        var result = SparsePolynomial.Zero;
        foreach (var term in terms) result = result.Add(SparsePolynomial.FromTerm(term.Key, term.Value));
        return result;
    }
}
