using System.Globalization;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Statistics;

public sealed record RegressionCoefficientInterval(
    string Parameter,
    NumericValue Estimate,
    NumericValue Lower,
    NumericValue Upper,
    NumericValue StandardError,
    NumericValue DegreesOfFreedom,
    NumericValue ConfidenceLevel,
    string Method,
    IReadOnlyDictionary<string, string> Metadata);

public sealed record RegressionCoefficientIntervalsResult(
    string ResultId,
    DatasetIdentity DatasetId,
    long DatasetVersion,
    IReadOnlyList<DatasetColumnIdentity> SourceColumns,
    string ModelId,
    IReadOnlyList<RegressionCoefficientInterval> Intervals,
    Exactness Exactness,
    IReadOnlyList<StatisticalDiagnostic> Diagnostics)
    : StatisticalResult(ResultId, StatisticalResultKind.Interval, DatasetId, DatasetVersion, SourceColumns, Exactness, Diagnostics);

public sealed class RegressionCoefficientIntervalService
{
    public RegressionCoefficientIntervalsResult Compute(StatisticalDataset dataset, RegressionModelContract model, double confidenceLevel = .95)
    {
        ArgumentNullException.ThrowIfNull(dataset);
        ArgumentNullException.ThrowIfNull(model);
        model.Validate(dataset);
        if (!double.IsFinite(confidenceLevel) || confidenceLevel <= 0 || confidenceLevel >= 1) throw new ArgumentOutOfRangeException(nameof(confidenceLevel));
        var design = BuildDesign(dataset, model, out var observed);
        var parameterNames = ParameterNames(model).ToArray();
        if (design.Count <= parameterNames.Length) throw new ArgumentException("Regression coefficient intervals require positive residual degrees of freedom.");
        if (!TryInvert(Gram(design), out var inverse)) throw new ArgumentException("Regression coefficients are not estimable because the design matrix is rank deficient.");
        var residuals = observed.Zip(design, (value, row) => value - Dot(row, parameterNames.Select(name => model.Parameters[name].ToDouble()).ToArray())).ToArray();
        var degreesOfFreedom = design.Count - parameterNames.Length;
        var variance = residuals.Sum(value => value * value) / degreesOfFreedom;
        var critical = new VitalDistributionProvider().Quantile("t", (1 + confidenceLevel) / 2, degreesOfFreedom);
        var intervals = parameterNames.Select((name, index) =>
        {
            var estimate = model.Parameters[name].ToDouble();
            var standardError = Math.Sqrt(Math.Max(0, variance * inverse[index, index]));
            var margin = critical * standardError;
            return new RegressionCoefficientInterval(name, NumericValue.Approximate(estimate), NumericValue.Approximate(estimate - margin), NumericValue.Approximate(estimate + margin), NumericValue.Approximate(standardError), NumericValue.Approximate(degreesOfFreedom), NumericValue.Approximate(confidenceLevel), "t-coefficient", new Dictionary<string, string> { ["distribution"] = "t", ["degrees-of-freedom"] = degreesOfFreedom.ToString(CultureInfo.InvariantCulture) });
        }).ToArray();
        return new($"{model.ModelId}:coefficients", dataset.Id, dataset.Version, model.PredictorColumns.Append(model.ResponseColumn).ToArray(), model.ModelId, intervals, Exactness.Approximate, model.Diagnostics);
    }

    private static IReadOnlyList<double[]> BuildDesign(StatisticalDataset dataset, RegressionModelContract model, out double[] observed)
    {
        var rows = dataset.Rows.Where(row => model.IncludedRowIds is null || model.IncludedRowIds.Contains(row.Id)).Select(row =>
        {
            var predictors = model.PredictorColumns.Select(column => row.Get(column)).ToArray();
            var response = row.Get(model.ResponseColumn);
            return (predictors, response);
        }).Where(item => item.predictors.All(value => value.Kind == DatasetValueKind.Numeric && double.IsFinite(value.Number!.ToDouble())) && item.response.Kind == DatasetValueKind.Numeric && double.IsFinite(item.response.Number!.ToDouble())).ToArray();
        var design = rows.Select(item => DesignRow(model, item.predictors.Select(value => value.Number!.ToDouble()).ToArray())).ToArray();
        observed = rows.Select(item => item.response.Number!.ToDouble()).ToArray();
        return design;
    }

    private static double[] DesignRow(RegressionModelContract model, double[] predictors)
    {
        if (model.Expression.StartsWith("polynomial:", StringComparison.Ordinal)) return Enumerable.Range(0, PolynomialRegressionDegree.Decode(model.Expression) + 1).Select(power => Math.Pow(predictors[0], power)).ToArray();
        return (model.Parameters.ContainsKey("intercept") ? new[] { 1d } : Array.Empty<double>()).Concat(predictors).ToArray();
    }

    private static IEnumerable<string> ParameterNames(RegressionModelContract model)
    {
        if (model.Parameters.ContainsKey("intercept")) yield return "intercept";
        for (var index = 0; model.Parameters.ContainsKey($"b{index}"); index++) yield return $"b{index}";
    }

    private static double[,] Gram(IReadOnlyList<double[]> design)
    {
        var size = design[0].Length; var gram = new double[size, size];
        foreach (var row in design) for (var left = 0; left < size; left++) for (var right = 0; right < size; right++) gram[left, right] += row[left] * row[right];
        return gram;
    }

    private static bool TryInvert(double[,] matrix, out double[,] inverse)
    {
        var size = matrix.GetLength(0); inverse = new double[size, size]; var augmented = new double[size, size * 2];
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

    private static double Dot(IReadOnlyList<double> left, IReadOnlyList<double> right) => left.Zip(right, (a, b) => a * b).Sum();
}

