using VoltaMathEngine.Numerics;
using VoltaMathEngine.Graphing;

namespace VoltaMathEngine.Statistics;

public sealed record RegressionOptions(bool IncludeIntercept = true, int PolynomialDegree = 1, double? ConditionThreshold = null);
internal static class PolynomialRegressionDegree
{
    public static int Decode(string expression)
    {
        const string prefix = "polynomial:";
        if (!expression.StartsWith(prefix, StringComparison.Ordinal) ||
            !int.TryParse(expression.AsSpan(prefix.Length), System.Globalization.NumberStyles.None, System.Globalization.CultureInfo.InvariantCulture, out var degree) ||
            degree is < 0 or > 20)
            throw new FormatException("Polynomial regression degree is invalid.");
        return degree;
    }
}
public sealed record RegressionModelContract(
    string ModelId,
    DatasetIdentity DatasetId,
    long DatasetVersion,
    IReadOnlyList<DatasetColumnIdentity> PredictorColumns,
    DatasetColumnIdentity ResponseColumn,
    string Expression,
    IReadOnlyDictionary<string, NumericValue> Parameters,
    IReadOnlyList<double> FittedValues,
    IReadOnlyList<double> Residuals,
    IReadOnlySet<DatasetRowIdentity> ExcludedRows,
    string FitMethod,
    IReadOnlyList<StatisticalDiagnostic> Diagnostics,
    Func<IReadOnlyDictionary<DatasetColumnIdentity, double>, double>? PredictionFunction = null,
    IReadOnlyList<DatasetRowIdentity>? IncludedRowIds = null,
    IReadOnlyList<double>? LeverageValues = null)
{
    public bool IsConverged => Diagnostics.All(diagnostic => diagnostic.Code != "regression.non-converged");
    public RegressionDiagnostics FitDiagnostics => RegressionDiagnosticsService.Analyze(this);
    public double SumSquaredError => Residuals.Sum(value => value * value);
    public double TotalSumOfSquares
    {
        get { var observed = FittedValues.Zip(Residuals, (fitted, residual) => fitted + residual).ToArray(); if (observed.Length == 0) return 0; var mean = observed.Average(); return observed.Sum(value => Math.Pow(value - mean, 2)); }
    }
    public double RegressionSumOfSquares => TotalSumOfSquares - SumSquaredError;
    public RegressionModelResult ToStatisticalResult() => new(ModelId, DatasetId, DatasetVersion, PredictorColumns.Append(ResponseColumn).ToArray(), Expression, Parameters, FittedValues.Select(value => (NumericValue?)NumericValue.Approximate(value)).ToArray(), Residuals.Select(value => (NumericValue?)NumericValue.Approximate(value)).ToArray(), Exactness.Approximate, Diagnostics);
    public RegressionModelContract Validate(StatisticalDataset dataset)
    {
        if (DatasetId != dataset.Id || DatasetVersion != dataset.Version) throw new InvalidOperationException("Regression model dataset provenance is stale.");
        if (PredictorColumns.Count == 0 || PredictorColumns.Any(column => dataset.Column(column).Type != DatasetColumnType.Numeric) || dataset.Column(ResponseColumn).Type != DatasetColumnType.Numeric) throw new ArgumentException("Regression columns must be numeric.");
        return this;
    }
    public double Predict(IReadOnlyDictionary<DatasetColumnIdentity, double> predictors)
    {
        if (PredictionFunction is not null) return PredictionFunction(predictors);
        if (Expression.StartsWith("linear", StringComparison.Ordinal))
        {
            var value = Parameters.TryGetValue("intercept", out var intercept) ? intercept.ToDouble() : 0;
            for (var index = 0; index < PredictorColumns.Count; index++) value += Parameters[$"b{index}"].ToDouble() * predictors[PredictorColumns[index]];
            return value;
        }
        if (Expression.StartsWith("polynomial:", StringComparison.Ordinal)) { var x = predictors[PredictorColumns[0]]; var result = 0d; for (var index = 0; index <= PolynomialRegressionDegree.Decode(Expression); index++) result += Parameters[$"b{index}"].ToDouble() * Math.Pow(x, index); return result; }
        if (Expression.StartsWith("exponential:", StringComparison.Ordinal)) { var x = predictors[PredictorColumns[0]]; return Parameters.TryGetValue("k", out var k) ? Parameters["a"].ToDouble() * Math.Exp(k.ToDouble() * x) : Parameters["a"].ToDouble() * Math.Pow(Parameters["b"].ToDouble(), x); }
        if (Expression.StartsWith("logarithmic:", StringComparison.Ordinal)) return Parameters["intercept"].ToDouble() + Parameters["b0"].ToDouble() * Math.Log(predictors[PredictorColumns[0]]);
        if (Expression.StartsWith("power:", StringComparison.Ordinal)) return Parameters["a"].ToDouble() * Math.Pow(predictors[PredictorColumns[0]], Parameters["b"].ToDouble());
        throw new InvalidOperationException("The regression model expression is not supported.");
    }
    public GraphRegressionModelContract ToGraphContract(GraphDomainInterval domain)
    {
        var parameters = Parameters.ToDictionary(item => item.Key, item => item.Value.ToDouble(), StringComparer.Ordinal);
        return new(ModelId, DatasetId.ToString(), Expression, parameters, domain, FitMethod, Exactness.Approximate, Diagnostics.Select(diagnostic => new GraphDiagnostic(GraphDiagnosticKind.EvaluationFailure, diagnostic.Code, diagnostic.Message)).ToArray(), DatasetId.ToString(), DatasetVersion.ToString());
    }
}

public sealed partial class RegressionService
{
    public RegressionModelContract FitSimpleLinear(StatisticalDataset dataset, DatasetColumnIdentity xColumnId, DatasetColumnIdentity yColumnId, RegressionOptions? options = null)
        => FitMultipleLinear(dataset, [xColumnId], yColumnId, options) with { Expression = "linear:x" };

    public RegressionModelContract FitMultipleLinear(StatisticalDataset dataset, IReadOnlyList<DatasetColumnIdentity> predictorColumns, DatasetColumnIdentity responseColumn, RegressionOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(dataset); ArgumentNullException.ThrowIfNull(predictorColumns); options ??= new();
        if (predictorColumns.Count == 0 || predictorColumns.Distinct().Count() != predictorColumns.Count) throw new ArgumentException("Regression requires unique predictor columns.");
        if (predictorColumns.Any(column => dataset.Columns.All(candidate => candidate.Id != column)) || dataset.Columns.All(column => column.Id != responseColumn)) throw new ArgumentException("Regression columns must belong to the dataset.");
        if (predictorColumns.Any(column => dataset.Column(column).Type != DatasetColumnType.Numeric) || dataset.Column(responseColumn).Type != DatasetColumnType.Numeric) throw new ArgumentException("Regression columns must be numeric.");
        var usable = dataset.Rows.Select(row => (row, predictors: predictorColumns.Select(column => row.Get(column)).ToArray(), response: row.Get(responseColumn))).Where(item => item.predictors.All(value => value.Kind == DatasetValueKind.Numeric && double.IsFinite(value.Number!.ToDouble())) && item.response.Kind == DatasetValueKind.Numeric && double.IsFinite(item.response.Number!.ToDouble())).ToArray();
        var excluded = dataset.Rows.Where(row => usable.All(item => item.row.Id != row.Id)).Select(row => row.Id).ToHashSet();
        var diagnostics = new List<StatisticalDiagnostic>(); var dimension = predictorColumns.Count + (options.IncludeIntercept ? 1 : 0);
        if (usable.Length < dimension) diagnostics.Add(new("regression.insufficient-sample", "The number of usable rows is insufficient for the selected model.", Application.ErrorSeverity.Error));
        var design = usable.Select(item => (options.IncludeIntercept ? new[] { 1d } : Array.Empty<double>()).Concat(item.predictors.Select(value => value.Number!.ToDouble())).ToArray()).ToArray();
        var response = usable.Select(item => item.response.Number!.ToDouble()).ToArray();
        var coefficients = TrySolveLeastSquares(design, response, out var conditionEstimate, out var rank);
        if (coefficients is null) diagnostics.Add(new("regression.rank-deficient", "The predictor matrix is rank deficient and coefficients are not uniquely estimable.", Application.ErrorSeverity.Error));
        else if (conditionEstimate > (options.ConditionThreshold ?? 1e10)) diagnostics.Add(new("regression.poor-conditioning", "The predictor matrix is poorly conditioned.", Application.ErrorSeverity.Warning, new Dictionary<string, string> { ["condition-estimate"] = conditionEstimate.ToString("G17") }));
        if (rank < dimension) diagnostics.Add(new("regression.rank-deficient", "The predictor matrix does not have full rank.", Application.ErrorSeverity.Error));
        coefficients ??= new double[dimension];
        var exactRows = rank == dimension ? usable.Select(item => ExactLeastSquares.ToRationals(item.predictors.Select(value => value.Number!))).ToArray() : [];
        var exactResponse = rank == dimension ? ExactLeastSquares.ToRationals(usable.Select(item => item.response.Number!)) : null;
        var exact = exactResponse is not null && exactRows.Length > 0 && exactRows.All(row => row is not null)
            ? ExactLeastSquares.Fit(exactRows.Select(row => (options.IncludeIntercept ? [Rational.One] : Array.Empty<Rational>()).Concat(row!).ToArray()).ToArray(), exactResponse)
            : null;
        if (exact is { } exactFit) coefficients = exactFit.Coefficients;
        var fitted = exact?.Fitted ?? design.Select(row => Dot(row, coefficients)).ToArray(); var residuals = exact?.Residuals ?? response.Zip(fitted, (observed, fit) => observed - fit).ToArray();
        var leverage = CalculateLeverage(design);
        var parameters = new Dictionary<string, NumericValue>(StringComparer.Ordinal); var offset = options.IncludeIntercept ? 1 : 0; if (options.IncludeIntercept) parameters["intercept"] = NumericValue.Approximate(coefficients[0]); for (var index = 0; index < predictorColumns.Count; index++) parameters[$"b{index}"] = NumericValue.Approximate(coefficients[index + offset]);
        return new($"model-{Guid.NewGuid():N}", dataset.Id, dataset.Version, predictorColumns, responseColumn, "linear", parameters, fitted, residuals, excluded, "qr", diagnostics, IncludedRowIds: usable.Select(item => item.row.Id).ToArray(), LeverageValues: leverage);
    }

    public RegressionModelContract FitPolynomial(StatisticalDataset dataset, DatasetColumnIdentity xColumnId, DatasetColumnIdentity yColumnId, int degree, RegressionOptions? options = null)
    {
        if (degree < 0 || degree > 20) throw new ArgumentOutOfRangeException(nameof(degree));
        var polynomialColumns = Enumerable.Range(0, degree).Select(_ => DatasetColumnIdentity.Create()).ToArray();
        var usable = dataset.Rows.Select(row => (row, x: row.Get(xColumnId), y: row.Get(yColumnId))).Where(item => item.x.Kind == DatasetValueKind.Numeric && item.y.Kind == DatasetValueKind.Numeric && double.IsFinite(item.x.Number!.ToDouble()) && double.IsFinite(item.y.Number!.ToDouble())).ToArray();
        var excluded = dataset.Rows.Where(row => usable.All(item => item.row.Id != row.Id)).Select(row => row.Id).ToHashSet(); var diagnostics = new List<StatisticalDiagnostic>();
        if (usable.Length < degree + 1) diagnostics.Add(new("regression.insufficient-sample", "The polynomial degree requires more usable rows.", Application.ErrorSeverity.Error));
        var design = usable.Select(item => Enumerable.Range(0, degree + 1).Select(power => Math.Pow(item.x.Number!.ToDouble(), power)).ToArray()).ToArray(); var response = usable.Select(item => item.y.Number!.ToDouble()).ToArray();
        var coefficients = TrySolveLeastSquares(design, response, out var conditionEstimate, out var rank) ?? new double[degree + 1]; if (rank < degree + 1) diagnostics.Add(new("regression.rank-deficient", "Polynomial columns are rank deficient.", Application.ErrorSeverity.Error)); if (conditionEstimate > 1e10) diagnostics.Add(new("regression.poor-conditioning", "Polynomial basis is poorly conditioned.", Application.ErrorSeverity.Warning));
        var exactX = rank == degree + 1 ? ExactLeastSquares.ToRationals(usable.Select(item => item.x.Number!)) : null;
        var exactY = rank == degree + 1 ? ExactLeastSquares.ToRationals(usable.Select(item => item.y.Number!)) : null;
        var exact = exactX is not null && exactY is not null
            ? ExactLeastSquares.Fit(exactX.Select(x => { var row = new Rational[degree + 1]; row[0] = Rational.One; for (var power = 1; power <= degree; power++) row[power] = row[power - 1] * x; return row; }).ToArray(), exactY)
            : null;
        if (exact is { } exactFit) coefficients = exactFit.Coefficients;
        var fitted = exact?.Fitted ?? design.Select(row => Dot(row, coefficients)).ToArray(); var residuals = exact?.Residuals ?? response.Zip(fitted, (observed, fit) => observed - fit).ToArray(); var leverage = CalculateLeverage(design); var parameters = coefficients.Select((value, index) => (Key: $"b{index}", Value: NumericValue.Approximate(value))).ToDictionary(item => item.Key, item => item.Value, StringComparer.Ordinal);
        return new($"model-{Guid.NewGuid():N}", dataset.Id, dataset.Version, [xColumnId], yColumnId, $"polynomial:{degree}", parameters, fitted, residuals, excluded, "qr", diagnostics, IncludedRowIds: usable.Select(item => item.row.Id).ToArray(), LeverageValues: leverage);
    }

    private static double[]? TrySolveLeastSquares(double[][] matrix, double[] response, out double conditionEstimate, out int rank)
    {
        conditionEstimate = 0; rank = 0; if (matrix.Length == 0) return null; var rows = matrix.Length; var columns = matrix[0].Length; var q = new double[rows, columns]; var r = new double[columns, columns]; var norms = new double[columns];
        for (var column = 0; column < columns; column++)
        {
            var vector = matrix.Select(row => row[column]).ToArray(); for (var previous = 0; previous < column; previous++) { var projection = 0d; for (var row = 0; row < rows; row++) projection += q[row, previous] * vector[row]; r[previous, column] = projection; for (var row = 0; row < rows; row++) vector[row] -= projection * q[row, previous]; }
            var norm = Math.Sqrt(vector.Sum(value => value * value)); norms[column] = norm; if (norm <= 1e-12 * Math.Max(1, matrix.Max(row => row.Max(value => Math.Abs(value))))) continue; r[column, column] = norm; rank++; for (var row = 0; row < rows; row++) q[row, column] = vector[row] / norm;
        }
        var nonzero = norms.Where(value => value > 0).ToArray(); conditionEstimate = nonzero.Length == 0 ? double.PositiveInfinity : nonzero.Max() / nonzero.Min(); if (rank < columns) return null; var qtY = new double[columns]; for (var column = 0; column < columns; column++) for (var row = 0; row < rows; row++) qtY[column] += q[row, column] * response[row]; var coefficients = new double[columns]; for (var row = columns - 1; row >= 0; row--) { var value = qtY[row]; for (var column = row + 1; column < columns; column++) value -= r[row, column] * coefficients[column]; coefficients[row] = value / r[row, row]; } return coefficients;
    }
    private static IReadOnlyList<double> CalculateLeverage(double[][] design)
    {
        if (design.Length == 0) return [];
        var columns = design[0].Length;
        var gram = new double[columns, columns];
        for (var row = 0; row < design.Length; row++)
            for (var left = 0; left < columns; left++)
                for (var right = 0; right < columns; right++)
                    gram[left, right] += design[row][left] * design[row][right];
        if (!TryInvert(gram, out var inverse)) return Enumerable.Repeat(Math.Min(1, columns / (double)design.Length), design.Length).ToArray();
        return design.Select(values =>
        {
            var leverage = 0d;
            for (var left = 0; left < columns; left++)
                for (var right = 0; right < columns; right++)
                    leverage += values[left] * inverse[left, right] * values[right];
            return double.IsFinite(leverage) ? Math.Clamp(leverage, 0, 1) : Math.Min(1, columns / (double)design.Length);
        }).ToArray();
    }

    private static bool TryInvert(double[,] matrix, out double[,] inverse)
    {
        var size = matrix.GetLength(0); inverse = new double[size, size];
        var augmented = new double[size, size * 2];
        for (var row = 0; row < size; row++) for (var column = 0; column < size; column++) { augmented[row, column] = matrix[row, column]; augmented[row, size + column] = row == column ? 1 : 0; }
        for (var column = 0; column < size; column++)
        {
            var pivot = Enumerable.Range(column, size - column).OrderByDescending(row => Math.Abs(augmented[row, column])).First();
            if (Math.Abs(augmented[pivot, column]) <= 1e-12) return false;
            if (pivot != column) for (var item = 0; item < size * 2; item++) (augmented[pivot, item], augmented[column, item]) = (augmented[column, item], augmented[pivot, item]);
            var divisor = augmented[column, column]; for (var item = 0; item < size * 2; item++) augmented[column, item] /= divisor;
            for (var row = 0; row < size; row++) if (row != column) { var factor = augmented[row, column]; for (var item = 0; item < size * 2; item++) augmented[row, item] -= factor * augmented[column, item]; }
        }
        for (var row = 0; row < size; row++) for (var column = 0; column < size; column++) inverse[row, column] = augmented[row, size + column];
        return true;
    }
    private static double Dot(IReadOnlyList<double> left, IReadOnlyList<double> right) { var result = 0d; for (var index = 0; index < left.Count; index++) result += left[index] * right[index]; return result; }
}
