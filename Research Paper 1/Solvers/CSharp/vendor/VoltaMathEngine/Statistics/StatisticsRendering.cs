namespace VoltaMathEngine.Statistics;

public sealed record StatisticsRenderModel(string PageId, DatasetIdentity? DatasetId, long? DatasetVersion, StatisticalResult? Result, object? Plot, IReadOnlyList<StatisticsSelection> Selections);
public interface IStatisticsRenderer
{
    StatisticsRenderModel Render(StatisticsPageState state, IReadOnlyList<StatisticsSelection>? selections = null);
}

public sealed class StatisticsRenderer : IStatisticsRenderer
{
    public StatisticsRenderModel Render(StatisticsPageState state, IReadOnlyList<StatisticsSelection>? selections = null)
    {
        ArgumentNullException.ThrowIfNull(state); return new("statistics", state.SelectedDatasetId, state.LastResult?.DatasetVersion, state.LastResult, state.SelectedPlot, selections ?? []);
    }
}
