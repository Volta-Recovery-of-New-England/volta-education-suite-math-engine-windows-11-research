using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Symbolics;

public static class PolynomialInvariants
{
    public static Rational Resultant(SparsePolynomial first, SparsePolynomial second, string variable)
    {
        ArgumentNullException.ThrowIfNull(first);
        ArgumentNullException.ThrowIfNull(second);
        Validate(first, variable);
        Validate(second, variable);
        var firstDegree = first.DegreeIn(variable);
        var secondDegree = second.DegreeIn(variable);
        if (firstDegree < 0 || secondDegree < 0) return Rational.Zero;
        var size = firstDegree + secondDegree;
        if (size == 0) return Rational.One;
        var matrix = new Rational[size, size];
        for (var row = 0; row < size; row++) for (var column = 0; column < size; column++) matrix[row, column] = Rational.Zero;
        var firstCoefficients = Coefficients(first, variable, firstDegree);
        var secondCoefficients = Coefficients(second, variable, secondDegree);
        for (var row = 0; row < secondDegree; row++) for (var index = 0; index <= firstDegree; index++) matrix[row, row + index] = firstCoefficients[index];
        for (var row = 0; row < firstDegree; row++) for (var index = 0; index <= secondDegree; index++) matrix[secondDegree + row, row + index] = secondCoefficients[index];
        return Determinant(matrix);
    }

    public static Rational Discriminant(SparsePolynomial polynomial, string variable)
    {
        Validate(polynomial, variable);
        var degree = polynomial.DegreeIn(variable);
        if (degree < 2) return Rational.Zero;
        var leading = Coefficient(polynomial, variable, degree);
        var derivative = Derivative(polynomial, variable);
        var sign = (degree * (degree - 1) / 2) % 2 == 0 ? Rational.One : new Rational(-1, 1);
        return sign * Resultant(polynomial, derivative, variable) / leading;
    }

    private static SparsePolynomial Derivative(SparsePolynomial polynomial, string variable)
    {
        var result = SparsePolynomial.Zero;
        foreach (var term in polynomial.Terms)
        {
            var exponent = term.Key.Exponents.GetValueOrDefault(variable);
            if (exponent == 0) continue;
            var monomial = new PolynomialMonomial(exponent == 1 ? null : new Dictionary<string, int> { [variable] = exponent - 1 });
            result = result.Add(SparsePolynomial.FromTerm(monomial, term.Value * new Rational(exponent, 1)));
        }
        return result;
    }

    private static Rational Determinant(Rational[,] matrix)
    {
        var size = matrix.GetLength(0);
        var determinant = Rational.One;
        for (var column = 0; column < size; column++)
        {
            var pivot = Enumerable.Range(column, size - column).FirstOrDefault(row => matrix[row, column] != Rational.Zero, -1);
            if (pivot < 0) return Rational.Zero;
            if (pivot != column) { SwapRows(matrix, pivot, column); determinant = -determinant; }
            var pivotValue = matrix[column, column];
            determinant *= pivotValue;
            for (var row = column + 1; row < size; row++)
            {
                var factor = matrix[row, column] / pivotValue;
                for (var index = column + 1; index < size; index++) matrix[row, index] -= factor * matrix[column, index];
            }
        }
        return determinant;
    }

    private static void SwapRows(Rational[,] matrix, int first, int second)
    {
        for (var column = 0; column < matrix.GetLength(1); column++) (matrix[first, column], matrix[second, column]) = (matrix[second, column], matrix[first, column]);
    }

    private static Rational[] Coefficients(SparsePolynomial polynomial, string variable, int degree)
        => Enumerable.Range(0, degree + 1).Reverse().Select(power => Coefficient(polynomial, variable, power)).ToArray();

    private static Rational Coefficient(SparsePolynomial polynomial, string variable, int degree)
        => polynomial.CoefficientOf(variable, degree).Terms.TryGetValue(new PolynomialMonomial(), out var coefficient) ? coefficient : Rational.Zero;

    private static void Validate(SparsePolynomial polynomial, string variable)
    {
        _ = new VoltaMathEngine.Expressions.SymbolExpression(variable);
        if (polynomial.Terms.Keys.Any(monomial => monomial.Exponents.Keys.Any(name => !name.Equals(variable, StringComparison.OrdinalIgnoreCase))))
            throw new InvalidOperationException("Polynomial invariant requires a declared univariate domain.");
    }
}
