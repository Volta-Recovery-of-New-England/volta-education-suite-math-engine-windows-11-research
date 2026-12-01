using VoltaMathEngine.Application;

namespace VoltaMathEngine.Statistics;

public enum StatisticalAlternative { TwoSided, Less, Greater }

public sealed record StatisticalIntervalRequest(
    string Method,
    double ConfidenceLevel,
    IReadOnlyList<DatasetColumnIdentity> SourceColumns,
    IReadOnlyDictionary<string, string>? Options = null)
{
    public StatisticalIntervalRequest Validate(StatisticalDataset dataset)
    {
        ArgumentNullException.ThrowIfNull(dataset);
        if (string.IsNullOrWhiteSpace(Method)) throw new ArgumentException("An interval method is required.");
        if (!double.IsFinite(ConfidenceLevel) || ConfidenceLevel <= 0 || ConfidenceLevel >= 1) throw new ArgumentOutOfRangeException(nameof(dataset), "Confidence level must be between zero and one.");
        if (SourceColumns is null || SourceColumns.Count == 0 || SourceColumns.Any(column => dataset.Columns.All(candidate => candidate.Id != column))) throw new ArgumentException("Interval source columns are invalid.");
        return this;
    }
}

public sealed record StatisticalHypothesisTestRequest(
    string Method,
    StatisticalAlternative Alternative,
    double? SignificanceLevel,
    IReadOnlyList<DatasetColumnIdentity> SourceColumns,
    IReadOnlyDictionary<string, string>? Options = null)
{
    public StatisticalHypothesisTestRequest Validate(StatisticalDataset dataset)
    {
        ArgumentNullException.ThrowIfNull(dataset);
        if (string.IsNullOrWhiteSpace(Method)) throw new ArgumentException("A hypothesis-test method is required.");
        if (SignificanceLevel is { } alpha && (!double.IsFinite(alpha) || alpha <= 0 || alpha >= 1)) throw new ArgumentOutOfRangeException(nameof(dataset), "Significance level must be between zero and one.");
        if (SourceColumns is null || SourceColumns.Count == 0 || SourceColumns.Any(column => dataset.Columns.All(candidate => candidate.Id != column))) throw new ArgumentException("Hypothesis-test source columns are invalid.");
        return this;
    }
}

public sealed record StatisticalSamplingRequest(
    string Method,
    int ReplicateCount,
    int Seed,
    bool WithReplacement,
    IReadOnlyList<DatasetColumnIdentity> SourceColumns,
    IReadOnlyDictionary<string, string>? Options = null)
{
    public StatisticalSamplingRequest Validate(StatisticalDataset dataset)
    {
        ArgumentNullException.ThrowIfNull(dataset);
        if (string.IsNullOrWhiteSpace(Method)) throw new ArgumentException("A sampling method is required.");
        if (ReplicateCount is < 1 or > 1_000_000) throw new ArgumentOutOfRangeException(nameof(dataset), "Replicate count is outside the supported bound.");
        if (SourceColumns is null || SourceColumns.Any(column => dataset.Columns.All(candidate => candidate.Id != column))) throw new ArgumentException("Sampling source columns are invalid.");
        return this;
    }
}

public sealed class StatisticalProviderWorkflow
{
    private readonly StatisticsProviderRegistry _providers;

    public StatisticalProviderWorkflow(StatisticsProviderRegistry? providers = null) => _providers = providers ?? StatisticsProviderRegistry.CreateVitalProviders();
    public StatisticsProviderRegistry Providers => _providers;

    public Task<CommandResult<StatisticalResult>> RunIntervalAsync(StatisticalDataset dataset, StatisticalAnalysisRequest analysis, StatisticalIntervalRequest interval, CancellationToken cancellationToken = default)
        => RunAsync(StatisticsProviderKind.Inference, dataset, analysis, interval.Validate(dataset), cancellationToken);

    public Task<CommandResult<StatisticalResult>> RunHypothesisTestAsync(StatisticalDataset dataset, StatisticalAnalysisRequest analysis, StatisticalHypothesisTestRequest test, CancellationToken cancellationToken = default)
        => RunAsync(StatisticsProviderKind.Inference, dataset, analysis, test.Validate(dataset), cancellationToken);

    public Task<CommandResult<StatisticalResult>> RunSamplingAsync(StatisticalDataset dataset, StatisticalAnalysisRequest analysis, StatisticalSamplingRequest sampling, CancellationToken cancellationToken = default)
        => RunAsync(StatisticsProviderKind.Simulation, dataset, analysis, sampling.Validate(dataset), cancellationToken);

    private Task<CommandResult<StatisticalResult>> RunAsync(StatisticsProviderKind kind, StatisticalDataset dataset, StatisticalAnalysisRequest analysis, object operation, CancellationToken cancellationToken)
    {
        ArgumentNullException.ThrowIfNull(dataset);
        ArgumentNullException.ThrowIfNull(analysis);
        if (analysis.DatasetId != dataset.Id || analysis.DatasetVersion != dataset.Version) throw new InvalidOperationException("The statistical workflow request targets a stale dataset.");
        analysis.Validate(dataset);
        var options = analysis.Options?.ToDictionary(item => item.Key, item => item.Value, StringComparer.Ordinal) ?? new Dictionary<string, string>(StringComparer.Ordinal);
        IReadOnlyList<DatasetColumnIdentity> sourceColumns = analysis.SelectedColumns;
        switch (operation)
        {
            case StatisticalIntervalRequest interval:
                options["statistics.operation"] = "interval";
                options["statistics.method"] = interval.Method;
                options["statistics.confidence-level"] = interval.ConfidenceLevel.ToString("G17", System.Globalization.CultureInfo.InvariantCulture);
                sourceColumns = interval.SourceColumns;
                break;
            case StatisticalHypothesisTestRequest test:
                options["statistics.operation"] = "hypothesis-test";
                options["statistics.method"] = test.Method;
                options["statistics.alternative"] = test.Alternative.ToString();
                if (test.SignificanceLevel is { } alpha) options["statistics.significance-level"] = alpha.ToString("G17", System.Globalization.CultureInfo.InvariantCulture);
                sourceColumns = test.SourceColumns;
                break;
            case StatisticalSamplingRequest sampling:
                options["statistics.operation"] = "sampling";
                options["statistics.method"] = sampling.Method;
                options["statistics.replicate-count"] = sampling.ReplicateCount.ToString(System.Globalization.CultureInfo.InvariantCulture);
                options["statistics.seed"] = sampling.Seed.ToString(System.Globalization.CultureInfo.InvariantCulture);
                options["statistics.with-replacement"] = sampling.WithReplacement.ToString();
                sourceColumns = sampling.SourceColumns;
                break;
            default:
                throw new ArgumentException("Unsupported statistical provider operation.");
        }
        var operationOptions = operation switch
        {
            StatisticalIntervalRequest interval => interval.Options,
            StatisticalHypothesisTestRequest test => test.Options,
            StatisticalSamplingRequest sampling => sampling.Options,
            _ => null
        };
        foreach (var item in operationOptions ?? new Dictionary<string, string>()) options[item.Key] = item.Value;
        var routed = analysis with { SelectedColumns = sourceColumns, Options = options };
        cancellationToken.ThrowIfCancellationRequested();
        return _providers.ExecuteAsync(kind, dataset, routed, cancellationToken);
    }
}