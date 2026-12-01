namespace VoltaMathEngine.Statistics;

public sealed class StatisticsSelectionService
{
    public StatisticsSelection FromScatterPoint(StatisticalDataset dataset, ScatterPoint point, DatasetColumnIdentity xColumn, DatasetColumnIdentity yColumn)
    {
        if (!dataset.Rows.Any(row => row.Id == point.RowId)) throw new KeyNotFoundException("Scatter point row was not found."); return new(StatisticsSelectionKind.Point, dataset.Id, new HashSet<DatasetRowIdentity> { point.RowId }, new HashSet<DatasetColumnIdentity> { xColumn, yColumn });
    }
    public StatisticsSelection FromRow(StatisticalDataset dataset, DatasetRowIdentity rowId, IEnumerable<DatasetColumnIdentity>? columns = null)
    {
        if (!dataset.Rows.Any(row => row.Id == rowId)) throw new KeyNotFoundException("Dataset row was not found."); var selectedColumns = (columns ?? []).ToHashSet(); new StatisticsSelection(StatisticsSelectionKind.Row, dataset.Id, new HashSet<DatasetRowIdentity> { rowId }, selectedColumns).Validate(dataset); return new(StatisticsSelectionKind.Row, dataset.Id, new HashSet<DatasetRowIdentity> { rowId }, selectedColumns);
    }
    public bool IsSelected(StatisticsSelection selection, DatasetRowIdentity rowId) => selection.Rows.Contains(rowId);
}
