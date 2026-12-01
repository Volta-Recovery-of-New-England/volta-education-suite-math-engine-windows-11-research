using System.Globalization;
using System.Text.Json;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Statistics;

public sealed class RegressionModelJsonCodec
{
    private readonly JsonSerializerOptions _options = new(JsonSerializerDefaults.General);

    public string Serialize(RegressionModelContract model)
    {
        ArgumentNullException.ThrowIfNull(model);
        return JsonSerializer.Serialize(new ModelStorage(model.ModelId, model.DatasetId.ToString(), model.DatasetVersion, model.PredictorColumns.Select(column => column.ToString()).ToArray(), model.ResponseColumn.ToString(), model.Expression, model.Parameters.ToDictionary(item => item.Key, item => item.Value.ToString(), StringComparer.Ordinal), model.FittedValues, model.Residuals, model.ExcludedRows.Select(row => row.ToString()).ToArray(), model.FitMethod, model.Diagnostics.Select(diagnostic => new DiagnosticStorage(diagnostic.Code, diagnostic.Message, diagnostic.Severity)).ToArray(), model.IncludedRowIds?.Select(row => row.ToString()).ToArray(), model.LeverageValues), _options);
    }

    public RegressionModelContract Deserialize(string content)
    {
        if (string.IsNullOrWhiteSpace(content)) throw new ArgumentException("Regression model content is required.", nameof(content));
        try
        {
            var model = JsonSerializer.Deserialize<ModelStorage>(content, _options) ?? throw new ArgumentException("Regression model content is empty.");
            var parameters = model.Parameters.ToDictionary(item => item.Key, item => ParseNumeric(item.Value), StringComparer.Ordinal);
            var diagnostics = model.Diagnostics.Select(item => new StatisticalDiagnostic(item.Code, item.Message, item.Severity)).ToList();
            if (model.Expression.StartsWith("nonlinear", StringComparison.Ordinal)) diagnostics.Add(new("regression.prediction-unavailable", "The serialized general nonlinear model requires its original callable model provider for prediction.", Application.ErrorSeverity.Warning));
            return new(model.ModelId, DatasetIdentity.Parse(model.DatasetId), model.DatasetVersion, model.Predictors.Select(DatasetColumnIdentity.Parse).ToArray(), DatasetColumnIdentity.Parse(model.Response), model.Expression, parameters, model.FittedValues, model.Residuals, model.ExcludedRows.Select(DatasetRowIdentity.Parse).ToHashSet(), model.FitMethod, diagnostics, IncludedRowIds: model.IncludedRowIds?.Select(DatasetRowIdentity.Parse).ToArray(), LeverageValues: model.LeverageValues);
        }
        catch (JsonException exception) { throw new ArgumentException("Regression model content is invalid.", exception); }
    }

    private static NumericValue ParseNumeric(string value)
    {
        if (value.Contains('/', StringComparison.Ordinal)) { var parts = value.Split('/'); if (parts.Length == 2 && System.Numerics.BigInteger.TryParse(parts[0], out var numerator) && System.Numerics.BigInteger.TryParse(parts[1], out var denominator)) return NumericValue.Rational(new Rational(numerator, denominator)); }
        if (System.Numerics.BigInteger.TryParse(value, out var integer)) return NumericValue.Integer(integer);
        if (double.TryParse(value, NumberStyles.Float, CultureInfo.InvariantCulture, out var approximate)) return NumericValue.Approximate(approximate);
        throw new ArgumentException("Regression parameter storage is invalid.");
    }

    private sealed record ModelStorage(string ModelId, string DatasetId, long DatasetVersion, IReadOnlyList<string> Predictors, string Response, string Expression, IReadOnlyDictionary<string, string> Parameters, IReadOnlyList<double> FittedValues, IReadOnlyList<double> Residuals, IReadOnlyList<string> ExcludedRows, string FitMethod, IReadOnlyList<DiagnosticStorage> Diagnostics, IReadOnlyList<string>? IncludedRowIds = null, IReadOnlyList<double>? LeverageValues = null);
    private sealed record DiagnosticStorage(string Code, string Message, Application.ErrorSeverity Severity);
}
