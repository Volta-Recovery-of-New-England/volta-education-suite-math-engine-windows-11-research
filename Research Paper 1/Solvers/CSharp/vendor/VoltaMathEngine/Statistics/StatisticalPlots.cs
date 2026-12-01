using VoltaMathEngine.Numerics;
using VoltaMathEngine.Graphing;

namespace VoltaMathEngine.Statistics;

public enum HistogramNormalization { Count, Density, RelativeFrequency }
public sealed record HistogramBin(double LowerBound, double UpperBound, bool IncludesUpperBound, IReadOnlyList<DatasetRowIdentity> SourceRows, double Value);
public sealed record HistogramPlotState(string PlotId, DatasetIdentity DatasetId, long DatasetVersion, DatasetColumnIdentity ColumnId, IReadOnlyList<HistogramBin> Bins, HistogramNormalization Normalization, string BinningMethod);
public sealed record BoxPlotGroup(string Key, NumericValueSummary Quartiles, IReadOnlyList<DatasetRowIdentity> OutlierRows, IReadOnlyList<DatasetRowIdentity> SourceRows, IReadOnlyList<double>? OutlierValues = null);
public sealed record NumericValueSummary(double Minimum, double LowerQuartile, double Median, double UpperQuartile, double Maximum, string QuantileMethod);
public sealed record BoxPlotState(string PlotId, DatasetIdentity DatasetId, long DatasetVersion, DatasetColumnIdentity ColumnId, IReadOnlyList<BoxPlotGroup> Groups, string OutlierRule, string QuantileMethod);
public sealed record ScatterPoint(DatasetRowIdentity RowId, double X, double Y, string? Group = null);
public sealed record ScatterPlotState(string PlotId, DatasetIdentity DatasetId, long DatasetVersion, DatasetColumnIdentity XColumnId, DatasetColumnIdentity YColumnId, IReadOnlyList<ScatterPoint> Points, IReadOnlyList<DatasetRowIdentity> ExcludedRows);
public sealed record QqPoint(DatasetRowIdentity RowId, double Observed, double Theoretical);
public sealed record QqPlotState(string PlotId, DatasetIdentity DatasetId, long DatasetVersion, DatasetColumnIdentity ColumnId, IReadOnlyList<QqPoint> Points, string PlottingPosition, string? Distribution, IReadOnlyList<StatisticalDiagnostic> Diagnostics);
public interface ITheoreticalQuantileProvider
{
    bool TryGetQuantile(string distribution, double probability, out double quantile);
}

public sealed class UnavailableTheoreticalQuantileProvider : ITheoreticalQuantileProvider
{
    public bool TryGetQuantile(string distribution, double probability, out double quantile) { quantile = 0; return false; }
}

public sealed partial class StatisticalPlotService
{
    public GraphDataset ToGraphDataset(ScatterPlotState scatter)
    {
        ArgumentNullException.ThrowIfNull(scatter);
        return new GraphDataset($"statistics:{scatter.DatasetId}", scatter.Points.Select(point => (point.X, point.Y, point.RowId.ToString())).ToArray(), scatter.DatasetId.ToString(), scatter.DatasetVersion.ToString()).Validate();
    }

    private readonly ITheoreticalQuantileProvider _quantileProvider;

    public StatisticalPlotService(ITheoreticalQuantileProvider? quantileProvider = null) => _quantileProvider = quantileProvider ?? new VitalTheoreticalQuantileProvider();

    private sealed class VitalTheoreticalQuantileProvider : ITheoreticalQuantileProvider
    {
        public bool TryGetQuantile(string distribution, double probability, out double quantile)
        {
            try
            {
                quantile = new VitalDistributionProvider().Quantile(distribution, probability);
                return double.IsFinite(quantile);
            }
            catch (ArgumentException)
            {
                quantile = 0;
                return false;
            }
        }
    }

    public BoxPlotState BoxPlot(StatisticalDataset dataset, DatasetColumnIdentity columnId, QuantileMethod method = QuantileMethod.Linear, double outlierMultiplier = 1.5)
    {
        ValidateOutlierMultiplier(outlierMultiplier);
        if (dataset.Column(columnId).Type != DatasetColumnType.Numeric) throw new ArgumentException("Box plot column must be numeric.");
        var values = dataset.Rows.Select(row => (row.Id, value: row.Get(columnId))).Where(item => item.value.Kind == DatasetValueKind.Numeric && double.IsFinite(item.value.Number!.ToDouble())).Select(item => (item.Id, value: item.value.Number!.ToDouble())).OrderBy(item => item.value).ToArray();
        if (values.Length == 0) return new("box", dataset.Id, dataset.Version, columnId, [], $"IQR*{outlierMultiplier:G17}", method.ToString());
        var numeric = values.Select(item => NumericValue.Approximate(item.value)).ToArray(); var q1 = Quantile(numeric, .25, method); var median = Quantile(numeric, .5, method); var q3 = Quantile(numeric, .75, method); var iqr = q3 - q1; var lower = q1 - outlierMultiplier * iqr; var upper = q3 + outlierMultiplier * iqr; var inliers = values.Where(item => item.value >= lower && item.value <= upper).ToArray(); var outliers = values.Where(item => item.value < lower || item.value > upper).ToArray(); var group = new BoxPlotGroup("all", new(inliers.Length == 0 ? q1 : inliers[0].value, q1, median, q3, inliers.Length == 0 ? q3 : inliers[^1].value, method.ToString()), outliers.Select(item => item.Id).ToArray(), values.Select(item => item.Id).ToArray(), outliers.Select(item => item.value).ToArray());
        return new("box", dataset.Id, dataset.Version, columnId, [group], $"IQR*{outlierMultiplier:G17}", method.ToString());
    }

    public BoxPlotState BoxPlot(StatisticalDataset dataset, DatasetColumnIdentity columnId, DatasetColumnIdentity groupColumnId, QuantileMethod method = QuantileMethod.Linear, double outlierMultiplier = 1.5)
    {
        ValidateOutlierMultiplier(outlierMultiplier);
        if (dataset.Column(groupColumnId).Type is not (DatasetColumnType.Categorical or DatasetColumnType.Ordinal or DatasetColumnType.Label or DatasetColumnType.Boolean)) throw new ArgumentException("Box plot grouping must be categorical or label data.");
        if (dataset.Column(columnId).Type != DatasetColumnType.Numeric) throw new ArgumentException("Box plot column must be numeric.");
        var groups = dataset.Rows.GroupBy(row => row.Get(groupColumnId).Kind switch { DatasetValueKind.Text => row.Get(groupColumnId).Text!, DatasetValueKind.Boolean => row.Get(groupColumnId).Boolean.ToString(), DatasetValueKind.Missing => "missing", _ => row.Get(groupColumnId).Number!.ToString() }, StringComparer.Ordinal).Select(group =>
        {
            var values = group.Select(row => (row.Id, value: row.Get(columnId))).Where(item => item.value.Kind == DatasetValueKind.Numeric && double.IsFinite(item.value.Number!.ToDouble())).Select(item => (item.Id, value: item.value.Number!.ToDouble())).OrderBy(item => item.value).ToArray();
            if (values.Length == 0) return null;
            var numeric = values.Select(item => NumericValue.Approximate(item.value)).ToArray(); var q1 = Quantile(numeric, .25, method); var median = Quantile(numeric, .5, method); var q3 = Quantile(numeric, .75, method); var lower = q1 - outlierMultiplier * (q3 - q1); var upper = q3 + outlierMultiplier * (q3 - q1);
            var inliers = values.Where(item => item.value >= lower && item.value <= upper).ToArray(); var outliers = values.Where(item => item.value < lower || item.value > upper).ToArray();
            return new BoxPlotGroup(group.Key, new(inliers.Length == 0 ? q1 : inliers[0].value, q1, median, q3, inliers.Length == 0 ? q3 : inliers[^1].value, method.ToString()), outliers.Select(item => item.Id).ToArray(), values.Select(item => item.Id).ToArray(), outliers.Select(item => item.value).ToArray());
        }).Where(group => group is not null).Cast<BoxPlotGroup>().ToArray();
        return new("box", dataset.Id, dataset.Version, columnId, groups, $"IQR*{outlierMultiplier:G17}", method.ToString());
    }

    private static void ValidateOutlierMultiplier(double outlierMultiplier)
    {
        if (outlierMultiplier < 0 || !double.IsFinite(outlierMultiplier)) throw new ArgumentOutOfRangeException(nameof(outlierMultiplier));
    }

    public QqPlotState QqPlot(StatisticalDataset dataset, DatasetColumnIdentity columnId, string? distribution = "normal", string plottingPosition = "(i-0.5)/n")
    {
        if (dataset.Column(columnId).Type != DatasetColumnType.Numeric) throw new ArgumentException("Q-Q plot column must be numeric.");
        var values = dataset.Rows.Select(row => (row.Id, value: row.Get(columnId))).Where(item => item.value.Kind == DatasetValueKind.Numeric && double.IsFinite(item.value.Number!.ToDouble())).OrderBy(item => item.value.Number!.ToDouble()).ToArray();
        var diagnostics = new List<StatisticalDiagnostic>();
        if (string.IsNullOrWhiteSpace(distribution) || values.Length == 0 || !_quantileProvider.TryGetQuantile(distribution, .5, out _)) diagnostics.Add(new("plot.distribution.unavailable", "The requested theoretical distribution provider is unavailable.", Application.ErrorSeverity.Error));
        var mean = values.Length == 0 ? 0 : values.Average(item => item.value.Number!.ToDouble()); var scale = values.Length <= 1 ? 1 : Math.Sqrt(values.Sum(item => Math.Pow(item.value.Number!.ToDouble() - mean, 2)) / (values.Length - 1));
        var points = new List<QqPoint>();
        foreach (var (item, index) in values.Select((item, index) => (item, index)))
        {
            var probability = (index + .5) / Math.Max(1, values.Length);
            if (_quantileProvider.TryGetQuantile(distribution ?? string.Empty, probability, out var theoretical)) points.Add(new(item.Id, item.value.Number!.ToDouble(), mean + scale * theoretical));
        }
        return new("qq", dataset.Id, dataset.Version, columnId, points, plottingPosition, distribution, diagnostics);
    }

    private static double Quantile(IReadOnlyList<VoltaMathEngine.Numerics.NumericValue> sorted, double probability, QuantileMethod method) { if (sorted.Count == 0) return double.NaN; var position = (sorted.Count - 1) * probability; var lower = (int)Math.Floor(position); var upper = (int)Math.Ceiling(position); if (lower == upper || method == QuantileMethod.Lower) return sorted[lower].ToDouble(); if (method == QuantileMethod.Higher) return sorted[upper].ToDouble(); if (method == QuantileMethod.NearestRank) return sorted[Math.Clamp((int)Math.Ceiling(probability * sorted.Count) - 1, 0, sorted.Count - 1)].ToDouble(); return method == QuantileMethod.Midpoint ? (sorted[lower].ToDouble() + sorted[upper].ToDouble()) / 2 : sorted[lower].ToDouble() + (sorted[upper].ToDouble() - sorted[lower].ToDouble()) * (position - lower); }
    public HistogramPlotState Histogram(StatisticalDataset dataset, DatasetColumnIdentity columnId, int binCount = 10, HistogramNormalization normalization = HistogramNormalization.Count)
    {
        if (binCount < 1) throw new ArgumentOutOfRangeException(nameof(binCount));
        var column = dataset.Column(columnId);
        if (column.Type != DatasetColumnType.Numeric) throw new ArgumentException("Histogram column must be numeric.");
        var values = dataset.Rows.Select(row => (row, value: row.Get(columnId))).Where(item => item.value.Kind == DatasetValueKind.Numeric && double.IsFinite(item.value.Number!.ToDouble())).Select(item => (item.row.Id, value: item.value.Number!.ToDouble())).ToArray();
        if (values.Length == 0) return new("histogram", dataset.Id, dataset.Version, columnId, [], normalization, "equal-width");
        var minimum = values.Min(item => item.value); var maximum = values.Max(item => item.value);
        var rangeMinimum = minimum; var rangeMaximum = maximum;
        if (minimum == maximum)
        {
            const double sqrtMachineEpsilon = 1.4901161193847656e-8;
            var padding = Math.Max(0.5, Math.Abs(minimum) * sqrtMachineEpsilon);
            rangeMinimum = minimum - padding;
            rangeMaximum = maximum + padding;
            if (!double.IsFinite(rangeMinimum)) rangeMinimum = minimum;
            if (!double.IsFinite(rangeMaximum)) rangeMaximum = maximum;
            if (rangeMinimum == rangeMaximum) throw new ArgumentException("A finite histogram range cannot be represented for this value.");
        }
        var width = (rangeMaximum - rangeMinimum) / binCount;
        if (!double.IsFinite(width) || width <= 0) throw new ArgumentException("Histogram bin widths must be finite and positive.");
        var bins = Enumerable.Range(0, binCount).Select(index => new HistogramBin(rangeMinimum + width * index, index == binCount - 1 ? rangeMaximum : rangeMinimum + width * (index + 1), index == binCount - 1, [], 0)).ToArray();
        var counts = new int[binCount]; var rows = new List<DatasetRowIdentity>[binCount]; for (var index = 0; index < binCount; index++) rows[index] = [];
        foreach (var item in values) { var index = Math.Min(binCount - 1, Math.Max(0, (int)((item.value - rangeMinimum) / width))); counts[index]++; rows[index].Add(item.Id); }
        var total = values.Length;
        return new("histogram", dataset.Id, dataset.Version, columnId, bins.Select((bin, index) => bin with { SourceRows = rows[index].ToArray(), Value = normalization switch { HistogramNormalization.Count => counts[index], HistogramNormalization.RelativeFrequency => (double)counts[index] / total, HistogramNormalization.Density => counts[index] / (total * (bin.UpperBound - bin.LowerBound)), _ => counts[index] } }).ToArray(), normalization, "equal-width");
    }

    public HistogramPlotState Histogram(StatisticalDataset dataset, DatasetColumnIdentity columnId, IReadOnlyList<double> boundaries, HistogramNormalization normalization = HistogramNormalization.Count)
    {
        if (boundaries is null || boundaries.Count < 2 || boundaries.Any(value => !double.IsFinite(value)) || boundaries.Zip(boundaries.Skip(1), (left, right) => right > left).Any(valid => !valid)) throw new ArgumentException("Histogram boundaries must be finite and strictly increasing.");
        if (dataset.Column(columnId).Type != DatasetColumnType.Numeric) throw new ArgumentException("Histogram column must be numeric.");
        var values = dataset.Rows.Select(row => (row.Id, value: row.Get(columnId))).Where(item => item.value.Kind == DatasetValueKind.Numeric && double.IsFinite(item.value.Number!.ToDouble())).Select(item => (item.Id, value: item.value.Number!.ToDouble())).ToArray(); var rows = Enumerable.Range(0, boundaries.Count - 1).Select(_ => new List<DatasetRowIdentity>()).ToArray();
        foreach (var item in values) { var index = Array.BinarySearch(boundaries.ToArray(), item.value); if (index < 0) index = ~index - 1; else if (index == boundaries.Count - 1) index--; if (index >= 0 && index < rows.Length) rows[index].Add(item.Id); }
        var total = values.Length; var bins = rows.Select((source, index) => new HistogramBin(boundaries[index], boundaries[index + 1], index == rows.Length - 1, source, normalization switch { HistogramNormalization.Count => source.Count, HistogramNormalization.RelativeFrequency => total == 0 ? 0 : (double)source.Count / total, HistogramNormalization.Density => total == 0 ? 0 : source.Count / (total * (boundaries[index + 1] - boundaries[index])), _ => source.Count })).ToArray();
        return new("histogram", dataset.Id, dataset.Version, columnId, bins, normalization, "explicit");
    }

    public ScatterPlotState Scatter(StatisticalDataset dataset, DatasetColumnIdentity xColumnId, DatasetColumnIdentity yColumnId)
    {
        if (dataset.Column(xColumnId).Type != DatasetColumnType.Numeric || dataset.Column(yColumnId).Type != DatasetColumnType.Numeric) throw new ArgumentException("Scatter columns must be numeric.");
        var points = new List<ScatterPoint>(); var excluded = new List<DatasetRowIdentity>();
        foreach (var row in dataset.Rows)
        {
            var x = row.Get(xColumnId); var y = row.Get(yColumnId);
            if (x.Kind == DatasetValueKind.Numeric && y.Kind == DatasetValueKind.Numeric && double.IsFinite(x.Number!.ToDouble()) && double.IsFinite(y.Number!.ToDouble())) points.Add(new(row.Id, x.Number.ToDouble(), y.Number.ToDouble())); else excluded.Add(row.Id);
        }
        return new("scatter", dataset.Id, dataset.Version, xColumnId, yColumnId, points, excluded);
    }

    public IReadOnlyList<ScatterPoint> Scatter(StatisticalDataset dataset, DatasetColumnIdentity xColumnId, DatasetColumnIdentity yColumnId, IReadOnlySet<DatasetRowIdentity> includedRows, DatasetColumnIdentity? groupColumn = null)
    {
        var state = Scatter(dataset, xColumnId, yColumnId); var groups = groupColumn is null ? null : dataset.Column(groupColumn.Value);
        if (groups is not null && groups.Type is not (DatasetColumnType.Categorical or DatasetColumnType.Ordinal or DatasetColumnType.Label or DatasetColumnType.Boolean)) throw new ArgumentException("Scatter grouping must be categorical or label data.");
        return state.Points.Where(point => includedRows.Contains(point.RowId)).Select(point => point with { Group = groups is null ? null : dataset.Rows.First(row => row.Id == point.RowId).Get(groups.Id).Text ?? dataset.Rows.First(row => row.Id == point.RowId).Get(groups.Id).Boolean.ToString() }).ToArray();
    }
}
