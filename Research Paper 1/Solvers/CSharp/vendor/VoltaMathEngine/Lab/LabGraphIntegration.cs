using System.Globalization;
using System.Text;
using VoltaMathEngine.Application;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Graphing;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Lab;

public enum LabAxisScale { Linear, Logarithmic }

public sealed record LabAxisRange(double Minimum, double Maximum, LabAxisScale Scale = LabAxisScale.Linear);

/// <summary>
/// How a graph is looked at: ranges, scale and display options. A view never changes the expression or any marked
/// point; it only decides which part of the engine's data is shown.
/// </summary>
public sealed record LabGraphView(LabAxisRange X, LabAxisRange Y, bool EqualScale, bool ShowGrid, bool ShowAxisLabels)
{
    public static LabGraphView Default { get; } = new(new(-10, 10), new(-10, 10), true, true, true);

    public GraphViewport ToViewport() => new(X.Minimum, X.Maximum, Y.Minimum, Y.Maximum, EqualScale);

    /// <summary>Returns the view with the vertical range adjusted so one unit has the same length on both axes.</summary>
    public LabGraphView WithEqualScaleFor(GraphSize size)
    {
        size.Validate();
        var span = (X.Maximum - X.Minimum) * size.Height / size.Width;
        var centre = (Y.Minimum + Y.Maximum) / 2;
        return this with { EqualScale = true, Y = Y with { Minimum = centre - span / 2, Maximum = centre + span / 2 } };
    }
}

public sealed record LabGraphViewOutcome(LabGraphView? View, LabMessage? Refusal, string? Diagnostic)
{
    public bool IsAccepted => View is not null;
}

public static class LabGraphViews
{
    /// <summary>Validates typed or dragged ranges. Logarithmic scales are refused until a provider for them is registered.</summary>
    public static LabGraphViewOutcome Create(LabAxisRange x, LabAxisRange y, bool equalScale = true, bool showGrid = true, bool showAxisLabels = true)
    {
        ArgumentNullException.ThrowIfNull(x); ArgumentNullException.ThrowIfNull(y);
        if (x.Scale != LabAxisScale.Linear || y.Scale != LabAxisScale.Linear)
            return new(null, LabMessages.GraphLogScaleUnavailable, "graph.axis-scale-provider-missing");
        if (!IsOrdered(x) || !IsOrdered(y)) return new(null, LabMessages.GraphRangeInvalid, "graph.range-invalid");
        return new(new LabGraphView(x, y, equalScale, showGrid, showAxisLabels), null, null);
    }

    private static bool IsOrdered(LabAxisRange range) =>
        double.IsFinite(range.Minimum) && double.IsFinite(range.Maximum) && range.Minimum < range.Maximum && double.IsFinite(range.Maximum - range.Minimum);

    public static LabGraphViewOutcome Pan(LabGraphView view, double deltaX, double deltaY) =>
        Create(view.X with { Minimum = view.X.Minimum + deltaX, Maximum = view.X.Maximum + deltaX }, view.Y with { Minimum = view.Y.Minimum + deltaY, Maximum = view.Y.Maximum + deltaY }, view.EqualScale, view.ShowGrid, view.ShowAxisLabels);

    public static LabGraphViewOutcome Zoom(LabGraphView view, double factor)
    {
        if (!double.IsFinite(factor) || factor <= 0) return new(null, LabMessages.GraphRangeInvalid, "graph.zoom-invalid");
        static LabAxisRange Scale(LabAxisRange range, double factor)
        {
            var centre = (range.Minimum + range.Maximum) / 2; var half = (range.Maximum - range.Minimum) / 2 / factor;
            return range with { Minimum = centre - half, Maximum = centre + half };
        }
        return Create(Scale(view.X, factor), Scale(view.Y, factor), view.EqualScale, view.ShowGrid, view.ShowAxisLabels);
    }
}

public enum LabGraphMarkerKind { Undefined, PossibleBreak, SamplingLimit }

/// <summary>A place the engine could not draw through. It comes from the engine's own diagnostics, never from the lab's guess.</summary>
public sealed record LabGraphMarker(LabGraphMarkerKind Kind, double? X, LabMessage Message, string EngineCode);

/// <summary>One plotted expression: the engine's sampled points, the continuous pieces between gaps, and markers for the gaps.</summary>
public sealed record LabPlot(
    string Expression,
    LabAxisRange XRange,
    LabGraphView View,
    IReadOnlyList<GraphCoordinate> Points,
    IReadOnlyList<IReadOnlyList<GraphCoordinate>> Segments,
    IReadOnlyList<LabGraphMarker> Markers,
    string? Diagnostic)
{
    public bool IsDrawable => Diagnostic is null && Points.Count > 0;
}

public sealed class LabGraphPlotter
{
    private readonly IMathApplicationService _application;
    private readonly ApplicationGraphExpressionService _graphService;
    private readonly AdaptiveCartesianSampler _sampler = new();

    public LabGraphPlotter(IMathApplicationService? application = null)
    {
        _application = application ?? new MathApplicationService();
        _graphService = new(_application);
    }

    public IMathApplicationService Application => _application;

    /// <summary>Plots a single-variable expression over the view's horizontal range using the engine's graphing provider.</summary>
    public LabPlot Plot(string source, LabGraphView view, string variable = "x", GraphSamplingProfile? profile = null, CancellationToken cancellationToken = default)
    {
        ArgumentNullException.ThrowIfNull(view);
        var drawn = CurveSide(source, variable, out var isEquation);
        if (isEquation && drawn is null) return new(source ?? string.Empty, view.X, view, [], [], [], "graph.equation");
        var prepared = _graphService.Prepare(drawn ?? source ?? string.Empty, variable, new EvaluationContext(EvaluationIntent.Approximate));
        if (!prepared.IsSuccess) return new(source ?? string.Empty, view.X, view, [], [], [], prepared.Diagnostic ?? "graph.not-drawable");
        var plot = new CartesianPlotObject("lab-plot", drawn ?? source!);
        var polyline = _sampler.Sample(plot, prepared, view.ToViewport(), _graphService, profile, cancellationToken);
        return new(source!, view.X, view, polyline.Points.ToArray(), polyline.ContinuousSegments.Select(segment => (IReadOnlyList<GraphCoordinate>)segment.ToArray()).ToArray(), Markers(polyline.Diagnostics), null);
    }

    /// <summary>
    /// A rule such as y = 3x + 4 draws its other side. Any other equation has no single curve to draw, so it is reported
    /// as an equation instead of being sent to the sampler.
    /// </summary>
    private static string? CurveSide(string? source, string variable, out bool isEquation)
    {
        isEquation = false;
        if (LabEngineBridge.Parse(source) is not BinaryExpression { Operator: "=" } equation) return null;
        isEquation = true;
        var at = source!.IndexOf('=', StringComparison.Ordinal);
        if (at < 0) return null;
        var left = source[..at];
        var right = source[(at + 1)..];
        bool Lone(ExpressionNode side, ExpressionNode other) => side is SymbolExpression { Name: "y" } && LabEngineBridge.FreeVariables(other).All(name => name == variable);
        if (Lone(equation.Left, equation.Right)) return right.Trim();
        if (Lone(equation.Right, equation.Left)) return left.Trim();
        return null;
    }

    private static IReadOnlyList<LabGraphMarker> Markers(IReadOnlyList<GraphDiagnostic> diagnostics) =>
        diagnostics.Select(diagnostic => diagnostic.Kind switch
        {
            GraphDiagnosticKind.BudgetExhausted => new LabGraphMarker(LabGraphMarkerKind.SamplingLimit, null, LabMessages.GraphMarkerSamplingLimit, diagnostic.Code),
            GraphDiagnosticKind.InsufficientConfidence when diagnostic.Code == "graph.discontinuity-suspected" => new LabGraphMarker(LabGraphMarkerKind.PossibleBreak, diagnostic.Parameter, LabMessages.GraphMarkerPossibleBreak, diagnostic.Code),
            GraphDiagnosticKind.UnsupportedValue or GraphDiagnosticKind.EvaluationFailure or GraphDiagnosticKind.DomainExhausted => new LabGraphMarker(LabGraphMarkerKind.Undefined, diagnostic.Parameter, LabMessages.GraphMarkerUndefined, diagnostic.Code),
            _ => null!
        }).Where(marker => marker is not null).DistinctBy(marker => (marker.Kind, marker.X)).ToArray();
}

/// <summary>Screen geometry for a plot. The screen and the exported image both draw from these exact paths.</summary>
public static class LabGraphRenderer
{
    public static IReadOnlyList<IReadOnlyList<GraphScreenPoint>> Paths(LabPlot plot, GraphSize size)
    {
        var projection = plot.View.ToViewport().CreateProjection(size);
        return plot.Segments.Select(segment => (IReadOnlyList<GraphScreenPoint>)segment.Select(projection.ToScreen).ToArray()).ToArray();
    }

    public static IReadOnlyList<GraphScreenPoint> MarkerPositions(LabPlot plot, GraphSize size)
    {
        var projection = plot.View.ToViewport().CreateProjection(size);
        return plot.Markers.Where(marker => marker.X is not null).Select(marker => projection.ToScreen(new GraphCoordinate(marker.X!.Value, 0))).ToArray();
    }

    public static IReadOnlyList<double> GridLines(LabAxisRange range) =>
        GraphAxisScale.EnumerateTicks(range.Minimum, range.Maximum, GraphAxisScale.ChooseTickStep(range.Maximum - range.Minimum));
}

public sealed record LabExportOutcome(bool Succeeded, LabMessage? Refusal, string? Path);

/// <summary>Image and data export. Files are written only to the path the person chose, and only from the plot's own sampled points.</summary>
public static class LabGraphExport
{
    private static string Number(double value) => value.ToString("G17", CultureInfo.InvariantCulture);

    public static string NoteLine(LabPlot plot) =>
        $"expression: {plot.Expression}; x from {Number(plot.XRange.Minimum)} to {Number(plot.XRange.Maximum)}";

    public static string DataCsv(LabPlot plot)
    {
        var text = new StringBuilder();
        text.Append("# ").Append(NoteLine(plot)).Append('\n');
        text.Append("segment,x,y\n");
        for (var index = 0; index < plot.Segments.Count; index++)
            foreach (var point in plot.Segments[index]) text.Append(index).Append(',').Append(Number(point.X)).Append(',').Append(Number(point.Y)).Append('\n');
        return text.ToString();
    }

    public static string ImageSvg(LabPlot plot, GraphSize size)
    {
        var text = new StringBuilder();
        text.Append(CultureInfo.InvariantCulture, $"<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{Number(size.Width)}\" height=\"{Number(size.Height)}\" viewBox=\"0 0 {Number(size.Width)} {Number(size.Height)}\">\n");
        text.Append("<desc>").Append(System.Security.SecurityElement.Escape(NoteLine(plot))).Append("</desc>\n");
        foreach (var path in LabGraphRenderer.Paths(plot, size).Where(path => path.Count > 0))
            text.Append("<polyline fill=\"none\" stroke=\"currentColor\" points=\"").Append(string.Join(' ', path.Select(point => $"{Number(point.X)},{Number(point.Y)}"))).Append("\"/>\n");
        return text.Append("</svg>\n").ToString();
    }

    public static LabExportOutcome Write(string? path, string content, AtomicFileStore? files = null)
    {
        if (string.IsNullOrWhiteSpace(path)) return new(false, LabMessages.GraphExportNoPath, null);
        if (Directory.Exists(path)) return new(false, LabMessages.GraphExportPathIsFolder, null);
        try { (files ?? new()).Save(path, content); }
        catch (Exception exception) when (exception is IOException or UnauthorizedAccessException or ArgumentException or NotSupportedException) { return new(false, LabMessages.GraphExportFailed, null); }
        return new(true, null, path);
    }

    public static LabExportOutcome WriteData(LabPlot plot, string? path) => plot.Points.Count == 0 ? new(false, LabMessages.GraphExportNothing, null) : Write(path, DataCsv(plot));

    public static LabExportOutcome WriteImage(LabPlot plot, GraphSize size, string? path) => plot.Points.Count == 0 ? new(false, LabMessages.GraphExportNothing, null) : Write(path, ImageSvg(plot, size));
}

/// <summary>Linking between the expression and the graph. Only points the engine already sampled can be selected; nothing new is computed.</summary>
public static class LabGraphSelection
{
    public static GraphCoordinate? NearestToX(LabPlot plot, double x)
    {
        if (plot.Points.Count == 0 || !double.IsFinite(x)) return null;
        var best = plot.Points.OrderBy(point => Math.Abs(point.X - x)).First();
        var spacing = Spacing(plot);
        return Math.Abs(best.X - x) <= spacing ? best : null;
    }

    /// <summary>Sampled points whose output equals the given value (to within the sampling spacing of the output).</summary>
    public static IReadOnlyList<GraphCoordinate> PointsWithOutput(LabPlot plot, double y)
    {
        if (!double.IsFinite(y)) return [];
        var tolerance = 1e-9 * Math.Max(1, Math.Abs(y));
        return plot.Points.Where(point => Math.Abs(point.Y - y) <= tolerance).ToArray();
    }

    private static double Spacing(LabPlot plot)
    {
        var xs = plot.Points.Select(point => point.X).Distinct().Order().ToArray();
        if (xs.Length < 2) return 0;
        return xs.Zip(xs.Skip(1), (a, b) => b - a).Max();
    }
}

/// <summary>An immutable record of a graph at one moment: the drawing, and what was plotted over which range.</summary>
public sealed record LabGraphSnapshot(string Id, string Expression, LabAxisRange XRange, LabAxisRange YRange, DateTimeOffset CapturedAt, string ImageSvg, IReadOnlyList<GraphCoordinate> Points);

/// <summary>
/// Snapshots held in one workspace file. There are no loose image files: the drawing travels inside the workspace.
/// Snapshots can be added and read, never edited.
/// </summary>
public sealed class LabSnapshotCollection
{
    private readonly List<LabGraphSnapshot> _snapshots = [];
    private readonly Func<DateTimeOffset> _clock;

    public LabSnapshotCollection(Func<DateTimeOffset>? clock = null) => _clock = clock ?? (() => DateTimeOffset.UtcNow);

    public IReadOnlyList<LabGraphSnapshot> Snapshots => _snapshots.ToArray();

    public LabGraphSnapshot Capture(LabPlot plot, GraphSize size)
    {
        ArgumentNullException.ThrowIfNull(plot);
        var snapshot = new LabGraphSnapshot(Guid.NewGuid().ToString("N"), plot.Expression, plot.View.X, plot.View.Y, _clock(), LabGraphExport.ImageSvg(plot, size), plot.Points.ToArray());
        _snapshots.Add(snapshot);
        return snapshot;
    }

    public void Save(string path, AtomicFileStore? files = null) =>
        (files ?? new()).Save(path, System.Text.Json.JsonSerializer.Serialize(new Stored(_snapshots.Select(Stored.Entry.From).ToArray())));

    /// <summary>Rebuilds a collection from snapshots saved inside a workspace.</summary>
    public static LabSnapshotCollection FromStored(IEnumerable<Stored.Entry> entries, Func<DateTimeOffset>? clock = null)
    {
        var collection = new LabSnapshotCollection(clock);
        collection._snapshots.AddRange(entries.Select(entry => entry.ToSnapshot()));
        return collection;
    }

    public static LabSnapshotCollection Load(string path, Func<DateTimeOffset>? clock = null)
    {
        var collection = new LabSnapshotCollection(clock);
        try
        {
            if (!File.Exists(path)) return collection;
            var stored = System.Text.Json.JsonSerializer.Deserialize<Stored>(File.ReadAllText(path));
            if (stored?.Snapshots is not null) collection._snapshots.AddRange(stored.Snapshots.Select(entry => entry.ToSnapshot()));
        }
        catch (Exception exception) when (exception is IOException or System.Text.Json.JsonException or UnauthorizedAccessException) { }
        return collection;
    }

    public sealed record Stored(Stored.Entry[] Snapshots)
    {
        public sealed record Entry(string Id, string Expression, double XMin, double XMax, double YMin, double YMax, DateTimeOffset CapturedAt, string ImageSvg, double[][] Points)
        {
            public static Entry From(LabGraphSnapshot snapshot) => new(snapshot.Id, snapshot.Expression, snapshot.XRange.Minimum, snapshot.XRange.Maximum, snapshot.YRange.Minimum, snapshot.YRange.Maximum, snapshot.CapturedAt, snapshot.ImageSvg, snapshot.Points.Select(point => new[] { point.X, point.Y }).ToArray());
            public LabGraphSnapshot ToSnapshot() => new(Id, Expression, new(XMin, XMax), new(YMin, YMax), CapturedAt, ImageSvg, Points.Select(point => new GraphCoordinate(point[0], point[1])).ToArray());
        }
    }
}
