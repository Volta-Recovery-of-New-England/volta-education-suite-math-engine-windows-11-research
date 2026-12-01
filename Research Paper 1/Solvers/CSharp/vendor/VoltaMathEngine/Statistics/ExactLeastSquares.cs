using System.Globalization;
using System.Numerics;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Statistics;

/// <summary>
/// Least squares in exact rational arithmetic. Floating point QR leaves errors near 1e-15 even when the answer is exact
/// (a perfect line through 1,3 / 2,5 / 3,7 came out as 0.9999999999999845 + 2.0000000000000004x), and no rounding rule can
/// repair that for every input without damaging real values. When every datum is a finite decimal or rational the normal
/// equations are solved exactly, the result is rounded once to a double, and residuals are computed exactly.
/// </summary>
public static class ExactLeastSquares
{
    /// <summary>The exact value of a real number: integers and rationals as they are, approximate values as the decimal they print as.</summary>
    public static Rational? ToRational(NumericValue value)
    {
        switch (value.Kind)
        {
            case NumericKind.Integer: return new Rational(value.IntegerValue, BigInteger.One);
            case NumericKind.Rational: return value.RationalValue;
            case NumericKind.Approximate:
                var number = value.ApproximateValue;
                if (!double.IsFinite(number) || Math.Abs(number) > 1e15) return null;
                if (!decimal.TryParse(number.ToString("R", CultureInfo.InvariantCulture), NumberStyles.Float, CultureInfo.InvariantCulture, out var parsed)) return null;
                var bits = decimal.GetBits(parsed);
                var scale = (bits[3] >> 16) & 0xFF;
                var unscaled = (new BigInteger((uint)bits[2]) << 64) | (new BigInteger((uint)bits[1]) << 32) | new BigInteger((uint)bits[0]);
                if (bits[3] < 0) unscaled = -unscaled;
                return new Rational(unscaled, BigInteger.Pow(10, scale));
            default: return null;
        }
    }

    public static Rational[]? ToRationals(IEnumerable<NumericValue> values)
    {
        var result = new List<Rational>();
        foreach (var value in values)
        {
            if (ToRational(value) is not { } rational) return null;
            result.Add(rational);
        }
        return [.. result];
    }

    /// <summary>Fits the design matrix to the response. Null when the system is singular or a result does not fit a double.</summary>
    public static (double[] Coefficients, double[] Fitted, double[] Residuals)? Fit(Rational[][] design, Rational[] response)
    {
        if (design.Length == 0 || design.Length != response.Length) return null;
        var columns = design[0].Length;
        var matrix = new Rational[columns, columns + 1];
        for (var row = 0; row < columns; row++) for (var column = 0; column <= columns; column++) matrix[row, column] = Rational.Zero;
        for (var row = 0; row < design.Length; row++)
            for (var left = 0; left < columns; left++)
            {
                for (var right = 0; right < columns; right++) matrix[left, right] += design[row][left] * design[row][right];
                matrix[left, columns] += design[row][left] * response[row];
            }
        for (var pivot = 0; pivot < columns; pivot++)
        {
            var found = -1;
            for (var row = pivot; row < columns; row++) if (matrix[row, pivot] != Rational.Zero) { found = row; break; }
            if (found < 0) return null;
            if (found != pivot) for (var column = 0; column <= columns; column++) (matrix[pivot, column], matrix[found, column]) = (matrix[found, column], matrix[pivot, column]);
            for (var row = 0; row < columns; row++)
            {
                if (row == pivot || matrix[row, pivot] == Rational.Zero) continue;
                var factor = matrix[row, pivot] / matrix[pivot, pivot];
                for (var column = pivot; column <= columns; column++) matrix[row, column] -= factor * matrix[pivot, column];
            }
        }
        var exact = new Rational[columns];
        for (var index = 0; index < columns; index++) exact[index] = matrix[index, columns] / matrix[index, index];
        var fitted = new double[design.Length];
        var residuals = new double[design.Length];
        for (var row = 0; row < design.Length; row++)
        {
            var value = Rational.Zero;
            for (var column = 0; column < columns; column++) value += design[row][column] * exact[column];
            if (!TryDouble(value, out fitted[row]) || !TryDouble(response[row] - value, out residuals[row])) return null;
        }
        var coefficients = new double[columns];
        for (var index = 0; index < columns; index++) if (!TryDouble(exact[index], out coefficients[index])) return null;
        return (coefficients, fitted, residuals);
    }

    /// <summary>The double nearest to the rational (ties to even), so exact coefficients such as 1/10 become exactly the double 0.1.</summary>
    private static bool TryDouble(Rational value, out double result)
    {
        result = 0;
        if (value.Numerator.IsZero) return true;
        var negative = value.Numerator.Sign < 0;
        var numerator = BigInteger.Abs(value.Numerator);
        var denominator = value.Denominator;
        var shift = 53 - (int)(numerator.GetBitLength() - denominator.GetBitLength());
        BigInteger quotient, remainder;
        while (true)
        {
            var top = shift >= 0 ? numerator << shift : numerator;
            var bottom = shift >= 0 ? denominator : denominator << -shift;
            quotient = BigInteger.DivRem(top, bottom, out remainder);
            if (quotient.GetBitLength() > 53) { shift--; continue; }
            if (quotient.GetBitLength() < 53) { shift++; continue; }
            var twice = remainder << 1;
            var compare = twice.CompareTo(bottom);
            if (compare > 0 || compare == 0 && !quotient.IsEven) quotient += 1;
            break;
        }
        result = (double)quotient * Math.Pow(2, -shift);
        if (negative) result = -result;
        return double.IsFinite(result);
    }
}
