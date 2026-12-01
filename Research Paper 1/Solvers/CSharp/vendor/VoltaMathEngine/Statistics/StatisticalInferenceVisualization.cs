namespace VoltaMathEngine.Statistics;

public sealed record StatisticalIntervalOverlayState(
    string OverlayId,
    string ResultId,
    DatasetIdentity DatasetId,
    long DatasetVersion,
    double Estimate,
    double Lower,
    double Upper,
    IReadOnlyDictionary<string, string> Metadata,
    bool IsStale);

public sealed record SamplingDistributionOverlayState(
    string OverlayId,
    string SimulationResultId,
    DatasetIdentity SimulationDatasetId,
    long SimulationDatasetVersion,
    IReadOnlyDictionary<string, double> Markers,
    bool IsStale);

public sealed class StatisticalInferenceVisualizationService
{
    private readonly StatisticsDependencyGraph _dependencies;
    public StatisticalInferenceVisualizationService(StatisticsDependencyGraph? dependencies = null) => _dependencies = dependencies ?? new();

    public StatisticalIntervalOverlayState AttachInterval(StatisticalIntervalResult result)
    {
        ArgumentNullException.ThrowIfNull(result);
        _dependencies.Register(result);
        return new($"interval:{result.ResultId}", result.ResultId, result.DatasetId, result.DatasetVersion, result.Estimate.ToDouble(), result.Lower.ToDouble(), result.Upper.ToDouble(), result.Metadata, false);
    }

    public StatisticalIntervalOverlayState RefreshInterval(StatisticalIntervalOverlayState overlay, StatisticalDataset dataset, IEnumerable<DatasetColumnIdentity> changedColumns)
    {
        ArgumentNullException.ThrowIfNull(overlay);
        ArgumentNullException.ThrowIfNull(dataset);
        _dependencies.Invalidate(dataset.Id, dataset.Version, changedColumns);
        return overlay with { IsStale = _dependencies.IsStale(overlay.ResultId) };
    }

    public SamplingDistributionOverlayState AttachSamplingDistribution(StatisticalSimulationResult simulation, StatisticalDataset simulationDataset, double? observed = null, IReadOnlyDictionary<string, double>? referenceMarkers = null)
    {
        ArgumentNullException.ThrowIfNull(simulation);
        ArgumentNullException.ThrowIfNull(simulationDataset);
        var markers = (referenceMarkers ?? new Dictionary<string, double>()).ToDictionary(item => item.Key, item => item.Value, StringComparer.Ordinal);
        if (observed is { } value) markers["observed"] = value;
        return new($"sampling:{simulation.ResultId}", simulation.ResultId, simulationDataset.Id, simulationDataset.Version, markers, false);
    }
}
