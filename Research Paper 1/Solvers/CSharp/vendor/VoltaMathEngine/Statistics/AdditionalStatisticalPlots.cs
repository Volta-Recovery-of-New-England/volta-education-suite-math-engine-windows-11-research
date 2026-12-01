using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Statistics;

public sealed record DotPlotPoint(DatasetRowIdentity RowId, double TrueValue, double DisplayValue, string? Group);
public sealed record DotPlotState(string PlotId, DatasetIdentity DatasetId, long DatasetVersion, DatasetColumnIdentity ColumnId, IReadOnlyList<DotPlotPoint> Points, double JitterBound);
public sealed record StemLeafRow(string Stem, IReadOnlyList<string> Leaves, IReadOnlyList<DatasetRowIdentity> SourceRows);
public sealed record StemLeafState(string PlotId, DatasetIdentity DatasetId, long DatasetVersion, DatasetColumnIdentity ColumnId, int PlaceScale, IReadOnlyList<StemLeafRow> Rows);
public sealed record SequencePoint(DatasetRowIdentity RowId, double X, double Y);
public sealed record SequencePlotState(string PlotId, DatasetIdentity DatasetId, long DatasetVersion, DatasetColumnIdentity YColumnId, DatasetColumnIdentity? XColumnId, IReadOnlyList<SequencePoint> Points, IReadOnlyList<DatasetRowIdentity> ExcludedRows);
public sealed record PlotOverlay(string OverlayId, string ResultId, string Kind, IReadOnlyDictionary<string, double> Values);
public sealed record PlotOverlayState(PlotOverlay Overlay, DatasetIdentity DatasetId, long DatasetVersion, bool IsStale);

public sealed class PlotOverlayService
{
    private readonly StatisticsDependencyGraph _dependencies;
    public PlotOverlayService(StatisticsDependencyGraph? dependencies = null) => _dependencies = dependencies ?? new();
    public PlotOverlayState Attach(StatisticalResult result, string kind, IReadOnlyDictionary<string, double> values)
    {
        ArgumentNullException.ThrowIfNull(result); ArgumentNullException.ThrowIfNull(values);
        var overlay = new PlotOverlay($"overlay-{Guid.NewGuid():N}", result.ResultId, kind, values);
        _dependencies.Register(result); return new(overlay, result.DatasetId, result.DatasetVersion, false);
    }
    public PlotOverlayState Attach(RegressionModelContract model, string kind, IReadOnlyDictionary<string, double> values)
    {
        ArgumentNullException.ThrowIfNull(model); var overlay = new PlotOverlay($"overlay-{Guid.NewGuid():N}", model.ModelId, kind, values); _dependencies.Register(model); return new(overlay, model.DatasetId, model.DatasetVersion, false);
    }
    public PlotOverlayState Refresh(PlotOverlayState overlay, StatisticalDataset dataset, IEnumerable<DatasetColumnIdentity> changedColumns)
    {
        ArgumentNullException.ThrowIfNull(overlay); ArgumentNullException.ThrowIfNull(dataset);
        _dependencies.Invalidate(dataset.Id, dataset.Version, changedColumns);
        return overlay with { IsStale = _dependencies.IsStale(overlay.Overlay.ResultId) };
    }
}

public sealed partial class StatisticalPlotService
{
    public DotPlotState DotPlot(StatisticalDataset dataset, DatasetColumnIdentity columnId, double jitterBound = 0.15)
    {
        if (jitterBound < 0 || !double.IsFinite(jitterBound)) throw new ArgumentOutOfRangeException(nameof(jitterBound));
        if (dataset.Column(columnId).Type != DatasetColumnType.Numeric) throw new ArgumentException("Dot plot column must be numeric.");
        var source = dataset.Rows.Select(row => (row.Id, value: row.Get(columnId))).Where(item => item.value.Kind == DatasetValueKind.Numeric && double.IsFinite(item.value.Number!.ToDouble())).Select(item => (item.Id, value: item.value.Number!.ToDouble())).ToArray();
        var grouped = source.GroupBy(item => item.value).ToDictionary(group => group.Key, group => group.Select(item => item.Id).ToArray()); var points = new List<DotPlotPoint>();
        foreach (var item in source)
        {
            var peers = grouped[item.value];
            var ordinal = Array.IndexOf(peers, item.Id);
            var displacement = peers.Length <= 1 ? 0 : ((double)ordinal / (peers.Length - 1) * 2 - 1) * jitterBound;
            points.Add(new(item.Id, item.value, item.value + displacement, null));
        }
        return new("dot", dataset.Id, dataset.Version, columnId, points, jitterBound);
    }

    public StemLeafState StemLeaf(StatisticalDataset dataset, DatasetColumnIdentity columnId, int? placeScale = null)
    {
        if (placeScale == 0) throw new ArgumentOutOfRangeException(nameof(placeScale));
        if (dataset.Column(columnId).Type != DatasetColumnType.Numeric) throw new ArgumentException("Stem-and-leaf column must be numeric.");
        var entries = dataset.Rows.Select(row => (row.Id, value: row.Get(columnId))).Where(item => item.value.Kind == DatasetValueKind.Numeric && double.IsFinite(item.value.Number!.ToDouble())).Select(item => (item.Id, value: item.value.Number!.ToDouble())).ToArray();
        var scale = placeScale ?? AutoPlaceScale(entries.Select(item => item.value).ToArray());
        var rows = entries.GroupBy(item => Math.Floor(item.value / scale) * scale).OrderBy(group => group.Key).Select(group => new StemLeafRow(group.Key.ToString("G17"), group.OrderBy(item => item.value).Select(item => (item.value - group.Key).ToString("G17")).ToArray(), group.Select(item => item.Id).ToArray())).ToArray();
        return new("stem-leaf", dataset.Id, dataset.Version, columnId, scale, rows);
    }

    // Stem-and-leaf conventionally puts a single digit in the leaf (the stem is "everything but
    // the last digit"), which is why a raw placeScale of 1 degenerates for whole-number data: every
    // value lands in its own stem with an all-zero leaf. Default to a place scale of 10 for integers
    // — scaling up further only if that would still produce an unreasonable number of stem rows —
    // and fall back to 1 for data with a fractional part, where the leaf carries the decimal digit.
    private static int AutoPlaceScale(IReadOnlyList<double> values)
    {
        if (values.Count == 0) return 1;
        if (values.Any(value => Math.Abs(value - Math.Round(value)) > 1e-9)) return 1;
        var range = values.Max() - values.Min();
        var scale = 10;
        while (range / scale > 20 && scale < 1_000_000_000) scale *= 10;
        return scale;
    }

    public SequencePlotState Sequence(StatisticalDataset dataset, DatasetColumnIdentity yColumnId, DatasetColumnIdentity? xColumnId = null)
    {
        if (dataset.Column(yColumnId).Type != DatasetColumnType.Numeric || xColumnId is not null && dataset.Column(xColumnId.Value).Type != DatasetColumnType.Numeric) throw new ArgumentException("Sequence plot columns must be numeric.");
        var points = new List<SequencePoint>(); var excluded = new List<DatasetRowIdentity>(); var index = 0d;
        foreach (var row in dataset.Rows) { var y = row.Get(yColumnId); var x = xColumnId is null ? DatasetValue.Numeric(NumericValue.Approximate(index)) : row.Get(xColumnId.Value); index++; if (x.Kind == DatasetValueKind.Numeric && y.Kind == DatasetValueKind.Numeric && double.IsFinite(x.Number!.ToDouble()) && double.IsFinite(y.Number!.ToDouble())) points.Add(new(row.Id, x.Number.ToDouble(), y.Number.ToDouble())); else excluded.Add(row.Id); }
        return new("sequence", dataset.Id, dataset.Version, yColumnId, xColumnId, points, excluded);
    }
}
