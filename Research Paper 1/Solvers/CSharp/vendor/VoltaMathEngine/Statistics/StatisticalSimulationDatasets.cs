using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Statistics;

public sealed class StatisticalSimulationDatasetService
{
    public StatisticalDataset ToDataset(StatisticalSimulationResult simulation)
    {
        ArgumentNullException.ThrowIfNull(simulation);
        if (simulation.Values.Count == 0) throw new ArgumentException("The simulation must contain at least one value.", nameof(simulation));

        var column = new DatasetColumn(DatasetColumnIdentity.Create(), "simulation-value", DatasetColumnType.Numeric);
        var rows = simulation.Values.Select(value => new DatasetRow(
            DatasetRowIdentity.Create(),
            new Dictionary<DatasetColumnIdentity, DatasetValue> { [column.Id] = DatasetValue.Numeric(value) })).ToArray();
        var metadata = new DatasetMetadata(
            $"simulation:{simulation.Method}",
            $"generator={simulation.Generator};seed={simulation.Seed};replicates={simulation.ReplicateCount}",
            simulation.Provenance);
        return new StatisticalDataset(DatasetIdentity.Create(), 1, metadata, [column], rows);
    }
}
