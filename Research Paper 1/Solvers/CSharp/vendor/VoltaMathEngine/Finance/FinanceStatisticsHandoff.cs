using System.Collections.ObjectModel;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Statistics;

namespace VoltaMathEngine.Finance;

/// <summary>Projects typed finance cash flows into the shared statistics dataset contract.</summary>
public sealed class FinanceStatisticsHandoffService
{
    public StatisticalDataset CreateCashFlowDataset(IEnumerable<FinanceCashFlow> cashFlows, string datasetName = "Finance cash flows")
    {
        ArgumentNullException.ThrowIfNull(cashFlows);
        if (string.IsNullOrWhiteSpace(datasetName)) throw new ArgumentException("A finance statistics dataset name is required.", nameof(datasetName));

        var flows = cashFlows.ToArray();
        if (flows.Length == 0) throw new ArgumentException("At least one finance cash flow is required.", nameof(cashFlows));
        foreach (var flow in flows) flow.Validate();

        var period = new DatasetColumn(DatasetColumnIdentity.Create(), "Period", DatasetColumnType.Numeric, Description: "Finance cash-flow period.");
        var value = new DatasetColumn(DatasetColumnIdentity.Create(), "Cash flow", DatasetColumnType.Numeric, Description: "Signed finance cash-flow value.");
        var rows = flows.Select(flow => new DatasetRow(
            DatasetRowIdentity.Create(),
            new ReadOnlyDictionary<DatasetColumnIdentity, DatasetValue>(new Dictionary<DatasetColumnIdentity, DatasetValue>
            {
                [period.Id] = DatasetValue.Numeric(NumericValue.Integer(flow.Period)),
                [value.Id] = DatasetValue.Numeric(flow.Value)
            }))).ToArray();

        return new StatisticalDataset(
            DatasetIdentity.Create(),
            1,
            new DatasetMetadata(datasetName, "Typed finance cash flows projected for shared statistics and regression analysis.", "finance.cash-flow"),
            [period, value],
            rows);
    }
}
