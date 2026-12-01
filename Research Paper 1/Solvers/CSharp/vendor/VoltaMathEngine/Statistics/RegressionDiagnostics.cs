using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Statistics;

public sealed record RegressionResidualRow(
    DatasetRowIdentity? RowId,
    double Observed,
    double Fitted,
    double Residual,
    double StandardizedResidual,
    double StudentizedResidual,
    double ExternallyStudentizedResidual,
    double Leverage,
    double CookDistance);

public sealed record RegressionFitMetrics(
    int ObservationCount,
    int ParameterCount,
    int DegreesOfFreedom,
    double SumSquaredError,
    double RegressionSumOfSquares,
    double TotalSumOfSquares,
    double RSquared,
    double AdjustedRSquared,
    double RootMeanSquaredError,
    double MeanAbsoluteError,
    double MeanAbsolutePercentageError,
    double AkaikeInformationCriterion,
    double CorrectedAkaikeInformationCriterion,
    double BayesianInformationCriterion,
    string RSquaredConvention,
    string InformationCriteriaConvention);

public sealed record RegressionDiagnostics(
    RegressionFitMetrics Metrics,
    IReadOnlyList<RegressionResidualRow> Residuals,
    IReadOnlyList<StatisticalDiagnostic> Diagnostics,
    IReadOnlyDictionary<string, string>? Metadata = null)
{
    public bool IsUsable => Diagnostics.All(item => item.Severity is not Application.ErrorSeverity.Error and not Application.ErrorSeverity.Critical);
}

public static class RegressionDiagnosticsService
{
    public static RegressionDiagnostics Analyze(RegressionModelContract model, IReadOnlyList<double>? observedValues = null)
    {
        ArgumentNullException.ThrowIfNull(model);
        var residuals = model.Residuals ?? [];
        var fitted = model.FittedValues ?? [];
        if (residuals.Count != fitted.Count) throw new ArgumentException("Regression fitted and residual vectors must have equal length.", nameof(model));
        var observed = observedValues?.ToArray() ?? fitted.Zip(residuals, (fit, residual) => fit + residual).ToArray();
        if (observed.Length != residuals.Count) throw new ArgumentException("Regression observed values must match the residual vector length.", nameof(observedValues));

        var diagnostics = new List<StatisticalDiagnostic>();
        var metadata = new Dictionary<string, string>(StringComparer.Ordinal);
        var parameterCount = Math.Max(1, model.Parameters.Count);
        var n = residuals.Count;
        var sse = residuals.Sum(value => value * value);
        var mean = n == 0 ? double.NaN : observed.Average();
        var centered = model.Parameters.ContainsKey("intercept")
            || model.Expression.StartsWith("polynomial:", StringComparison.Ordinal) && model.Parameters.ContainsKey("b0");
        var sst = double.IsFinite(mean) ? (centered ? observed.Sum(value => Math.Pow(value - mean, 2)) : observed.Sum(value => value * value)) : double.NaN;
        var ssr = double.IsFinite(sst) ? Math.Max(0, sst - sse) : double.NaN;
        var df = n - parameterCount;
        var mse = df > 0 ? sse / df : double.NaN;
        var rSquared = sst > 0 ? 1 - sse / sst : double.NaN;
        var adjusted = df > 0 && n > parameterCount && double.IsFinite(rSquared) ? 1 - (1 - rSquared) * (centered ? n - 1d : n) / df : double.NaN;
        var rmse = n > 0 ? Math.Sqrt(sse / n) : double.NaN;
        var mae = n > 0 ? residuals.Sum(Math.Abs) / n : double.NaN;
        var mapeDenominator = observed.Count(value => value != 0);
        var mape = mapeDenominator == 0 ? double.NaN : observed.Zip(residuals, (actual, residual) => actual == 0 ? 0 : Math.Abs(residual / actual)).Sum() / mapeDenominator * 100;
        var supportsLikelihood = model.FitMethod is "qr";
        // The Gaussian likelihood also estimates the residual variance, so the model has the regression coefficients plus one.
        var likelihoodParameterCount = parameterCount + 1;
        var aic = supportsLikelihood && n > 0 && sse > 0 ? n * Math.Log(sse / n) + 2 * likelihoodParameterCount : double.NaN;
        var aicc = supportsLikelihood && double.IsFinite(aic) && n > likelihoodParameterCount + 1 ? aic + 2d * likelihoodParameterCount * (likelihoodParameterCount + 1) / (n - likelihoodParameterCount - 1) : double.NaN;
        var bic = supportsLikelihood && n > 0 && sse > 0 ? n * Math.Log(sse / n) + likelihoodParameterCount * Math.Log(n) : double.NaN;
        metadata["r-squared-convention"] = centered ? "centered-response" : "uncentered-response";
        metadata["studentization-method"] = "internal-and-external";
        metadata["information-criteria-convention"] = supportsLikelihood ? "Gaussian least-squares residual likelihood" : "unavailable-without-defined-likelihood";
        metadata["leverage-high-guidance"] = $"2p/n={2d * parameterCount / Math.Max(1, n):G17}";
        metadata["cooks-distance-guidance"] = $"4/n={4d / Math.Max(1, n):G17}";
        if (n == 0) diagnostics.Add(new("regression.no-observations", "The regression contains no usable observations.", Application.ErrorSeverity.Error));
        if (df <= 0) diagnostics.Add(new("regression.nonpositive-degrees-of-freedom", "The regression has no positive residual degrees of freedom.", Application.ErrorSeverity.Warning));
        if (sst == 0) diagnostics.Add(new("regression.zero-total-variance", "The observed response has zero total variance; R-squared is undefined.", Application.ErrorSeverity.Warning));
        if (!supportsLikelihood) diagnostics.Add(new("regression.information-criteria-unavailable", "Information criteria require a defined likelihood convention for this fit method.", Application.ErrorSeverity.Warning));

        var leverage = model.LeverageValues is { Count: > 0 } values && values.Count == n
            ? values
            : Enumerable.Repeat(n == 0 ? double.NaN : Math.Min(1, parameterCount / (double)n), n).ToArray();
        var includedRows = model.IncludedRowIds ?? [];
        var residualRows = new List<RegressionResidualRow>(n);
        for (var index = 0; index < n; index++)
        {
            var h = Math.Clamp(leverage[index], 0, 1);
            var standardError = mse > 0 ? Math.Sqrt(mse * Math.Max(1e-12, 1 - h)) : double.NaN;
            var standardized = standardError > 0 ? residuals[index] / standardError : double.NaN;
            var externalMse = df > 1 ? (sse - residuals[index] * residuals[index] / Math.Max(1e-12, 1 - h)) / (df - 1) : double.NaN;
            var externallyStudentized = externalMse > 0 ? residuals[index] / Math.Sqrt(externalMse * Math.Max(1e-12, 1 - h)) : double.NaN;
            var cook = mse > 0 && parameterCount > 0 ? residuals[index] * residuals[index] * h / (parameterCount * mse * Math.Max(1e-12, (1 - h) * (1 - h))) : double.NaN;
            residualRows.Add(new(includedRows.Count == n ? includedRows[index] : null, observed[index], fitted[index], residuals[index], standardized, standardized, externallyStudentized, h, cook));
        }

        return new(new(n, parameterCount, df, sse, ssr, sst, rSquared, adjusted, rmse, mae, mape, aic, aicc, bic, centered ? "centered-response" : "uncentered-response", supportsLikelihood ? "Gaussian least-squares residual likelihood" : "unavailable"), residualRows, diagnostics, metadata);
    }
}

public sealed record RegressionResidualPlotPoint(
    DatasetRowIdentity? RowId,
    double Fitted,
    double Residual,
    double StandardizedResidual);

public sealed record RegressionResidualPlotState(
    string PlotId,
    string ModelId,
    DatasetIdentity DatasetId,
    long DatasetVersion,
    IReadOnlyList<RegressionResidualPlotPoint> Points,
    IReadOnlyList<StatisticalDiagnostic> Diagnostics);

public static class RegressionResidualPlotService
{
    public static RegressionResidualPlotState Create(RegressionModelContract model)
    {
        ArgumentNullException.ThrowIfNull(model);
        var diagnostics = model.FitDiagnostics;
        return new($"residuals:{model.ModelId}", model.ModelId, model.DatasetId, model.DatasetVersion,
            diagnostics.Residuals.Select(item => new RegressionResidualPlotPoint(item.RowId, item.Fitted, item.Residual, item.StandardizedResidual)).ToArray(),
            diagnostics.Diagnostics);
    }
}
