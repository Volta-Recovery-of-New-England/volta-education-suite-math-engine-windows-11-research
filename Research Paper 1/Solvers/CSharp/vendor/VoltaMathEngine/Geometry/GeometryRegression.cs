using System.Globalization;

namespace VoltaMathEngine.Geometry;

public enum GeometryRegressionModelKind
{
    Linear,
    Quadratic,
    Cubic,
    Polynomial,
    Exponential,
    Logarithmic,
    Power
}

public sealed record GeometryRegressionResult(
    GeometryRegressionModelKind Model,
    string Equation,
    IReadOnlyDictionary<string, double> Parameters,
    double RSquared,
    double RootMeanSquaredError,
    int Degree,
    int ObservationCount)
{
    public void Validate()
    {
        if (string.IsNullOrWhiteSpace(Equation) || Parameters.Count == 0) throw new ArgumentException("A regression result requires an equation and parameters.");
        if (!double.IsFinite(RSquared) || !double.IsFinite(RootMeanSquaredError) || ObservationCount < 1) throw new ArgumentException("A regression result requires finite diagnostics and observations.");
    }
}

public static class GeometryRegressionService
{
    public static GeometryRegressionResult Fit(IReadOnlyList<GeometryCoordinate> points, GeometryRegressionModelKind model, int customDegree = 3)
    {
        ArgumentNullException.ThrowIfNull(points);
        var clean = points.Where(point => point.IsFinite).ToArray();
        if (clean.Length < 2) throw new ArgumentException("Regression requires at least two finite points.", nameof(points));
        var degree = model switch { GeometryRegressionModelKind.Linear => 1, GeometryRegressionModelKind.Quadratic => 2, GeometryRegressionModelKind.Cubic => 3, GeometryRegressionModelKind.Polynomial => customDegree, _ => 1 };
        if (model == GeometryRegressionModelKind.Polynomial && (customDegree < 1 || customDegree > 8)) throw new ArgumentOutOfRangeException(nameof(customDegree), "Custom polynomial degree must be between 1 and 8.");
        var valid = model switch
        {
            GeometryRegressionModelKind.Exponential => clean.Where(point => point.Y > 0).ToArray(),
            GeometryRegressionModelKind.Logarithmic => clean.Where(point => point.X > 0).ToArray(),
            GeometryRegressionModelKind.Power => clean.Where(point => point.X > 0 && point.Y > 0).ToArray(),
            _ => clean
        };
        var transformed = model switch
        {
            GeometryRegressionModelKind.Exponential => clean.Where(point => point.Y > 0).Select(point => (point.X, Y: Math.Log(point.Y))).ToArray(),
            GeometryRegressionModelKind.Logarithmic => clean.Where(point => point.X > 0).Select(point => (Math.Log(point.X), point.Y)).ToArray(),
            GeometryRegressionModelKind.Power => clean.Where(point => point.X > 0 && point.Y > 0).Select(point => (Math.Log(point.X), Y: Math.Log(point.Y))).ToArray(),
            _ => clean.Select(point => (point.X, point.Y)).ToArray()
        };
        if (transformed.Length < degree + 1) throw new ArgumentException("The selected regression requires more valid points than are available.");
        var coefficients = SolveLeastSquares(transformed, degree);
        var predicted = valid.Select(point => Predict(model, coefficients, point.X)).ToArray();
        var mean = valid.Average(point => point.Y);
        var sse = valid.Zip(predicted, (point, fit) => Math.Pow(point.Y - fit, 2)).Sum();
        var sst = valid.Sum(point => Math.Pow(point.Y - mean, 2));
        var rSquared = sst > 1e-15 ? 1 - sse / sst : sse <= 1e-15 ? 1 : 0;
        var parameters = coefficients.Select((value, index) => ($"c{index}", value)).ToDictionary(item => item.Item1, item => item.value, StringComparer.Ordinal);
        var equation = FormatEquation(model, coefficients);
        var result = new GeometryRegressionResult(model, equation, parameters, rSquared, Math.Sqrt(sse / valid.Length), degree, valid.Length);
        result.Validate();
        return result;
    }

    private static double[] SolveLeastSquares(IReadOnlyList<(double X, double Y)> points, int degree)
    {
        var size = degree + 1;
        var matrix = new double[size, size + 1];
        for (var row = 0; row < size; row++)
        {
            for (var column = 0; column < size; column++) matrix[row, column] = points.Sum(point => Math.Pow(point.X, row + column));
            matrix[row, size] = points.Sum(point => point.Y * Math.Pow(point.X, row));
        }
        for (var pivot = 0; pivot < size; pivot++)
        {
            var best = pivot;
            for (var row = pivot + 1; row < size; row++) if (Math.Abs(matrix[row, pivot]) > Math.Abs(matrix[best, pivot])) best = row;
            if (Math.Abs(matrix[best, pivot]) < 1e-12) throw new ArgumentException("The selected regression is not estimable from these points.");
            if (best != pivot) for (var column = pivot; column <= size; column++) (matrix[pivot, column], matrix[best, column]) = (matrix[best, column], matrix[pivot, column]);
            for (var row = pivot + 1; row < size; row++)
            {
                var factor = matrix[row, pivot] / matrix[pivot, pivot];
                for (var column = pivot; column <= size; column++) matrix[row, column] -= factor * matrix[pivot, column];
            }
        }
        var result = new double[size];
        for (var row = size - 1; row >= 0; row--)
        {
            var value = matrix[row, size];
            for (var column = row + 1; column < size; column++) value -= matrix[row, column] * result[column];
            result[row] = value / matrix[row, row];
        }
        return result;
    }

    private static double Predict(GeometryRegressionModelKind model, IReadOnlyList<double> coefficients, double x)
    {
        if (model == GeometryRegressionModelKind.Exponential) return Math.Exp(coefficients[0] + coefficients[1] * x);
        if (model == GeometryRegressionModelKind.Logarithmic) return coefficients[0] + coefficients[1] * Math.Log(x);
        if (model == GeometryRegressionModelKind.Power) return Math.Exp(coefficients[0]) * Math.Pow(x, coefficients[1]);
        var value = 0d; for (var index = coefficients.Count - 1; index >= 0; index--) value = value * x + coefficients[index]; return value;
    }

    private static string FormatEquation(GeometryRegressionModelKind model, IReadOnlyList<double> coefficients)
    {
        static string Number(double value) => value.ToString("G8", CultureInfo.InvariantCulture);
        return model switch
        {
            GeometryRegressionModelKind.Exponential => $"y = {Number(Math.Exp(coefficients[0]))} * exp({Number(coefficients[1])}x)",
            GeometryRegressionModelKind.Logarithmic => $"y = {Number(coefficients[0])} + {Number(coefficients[1])} * ln(x)",
            GeometryRegressionModelKind.Power => $"y = {Number(Math.Exp(coefficients[0]))} * x^{Number(coefficients[1])}",
            _ => "y = " + string.Join(" + ", coefficients.Select((value, index) => index == 0 ? Number(value) : $"{Number(value)}x^{index}"))
        };
    }
}



