using System.Globalization;
using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Parsing;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Ui;

namespace VoltaMathEngine.Graphing;

/// <summary>
/// The interaction views of the 2D graph page: a point moved along a curve, the trace history, function tables, the inverse relation, tangent and
/// normal sketches, and shaded setups. Every view is wiring over existing providers (the evaluator, the graph tangent and area-between calls, the
/// region renderer); none computes mathematics of its own, and an operation with no provider is refused as data.
/// </summary>
public sealed partial class GraphPage
{
    private const int MaximumTableRows = 1000;
    private const int MaximumPathStops = 10000;
    private readonly Dictionary<string, GraphTracePath> _tracePaths = new(StringComparer.Ordinal);
    private readonly List<GraphTraceHistoryEntry> _traceHistory = [];
    private readonly Dictionary<string, (GraphTangentNormalSketch Sketch, string Source)> _tangentSketches = new(StringComparer.Ordinal);
    private readonly Dictionary<string, (GraphShadedRegion Region, (string Id, string Source)[] Plots)> _shadedRegions = new(StringComparer.Ordinal);
    private int _traceSequence;

    /// <summary>Paths whose plot is still registered with the same source.</summary>
    public IReadOnlyList<GraphTracePath> TracePaths => _tracePaths.Values.Where(path => IsCurrentPlot(path.PlotId, path.Source)).ToArray();
    public IReadOnlyList<GraphTraceHistoryEntry> TraceHistory => _traceHistory;
    public IReadOnlyList<GraphTangentNormalSketch> TangentNormalSketches => _tangentSketches.Values.Where(entry => IsCurrentPlot(entry.Sketch.PlotId, entry.Source)).Select(entry => entry.Sketch).ToArray();
    public IReadOnlyList<GraphShadedRegion> ShadedRegions => _shadedRegions.Values.Where(entry => entry.Plots.All(plot => IsCurrentPlot(plot.Id, plot.Source))).Select(entry => entry.Region).ToArray();

    // ---- path plot ----------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// Moves a point along a plot from <paramref name="start"/> in <paramref name="stops"/> − 1 steps of <paramref name="step"/> and keeps the path it
    /// leaves. The step may be larger than the viewport; the trail follows the curve between the stops, sampled with the profile's curve samples
    /// across the visited range near the view, and breaks where the function is undefined.
    /// </summary>
    public GraphTracePath TracePath(string plotId, double start, double step, int stops, Graph2DDetailProfile? profile = null)
    {
        var detail = (profile ?? Graph2DDetailProfile.Balanced).Validate();
        if (!double.IsFinite(start)) throw new ArgumentOutOfRangeException(nameof(start), "The start must be a finite number.");
        if (!double.IsFinite(step) || step == 0) throw new ArgumentOutOfRangeException(nameof(step), "The trace step must be a finite, non-zero number.");
        if (stops < 1 || stops > MaximumPathStops) throw new ArgumentOutOfRangeException(nameof(stops), $"The path needs between 1 and {MaximumPathStops} stops.");
        var plot = RequirePlot(plotId);
        var source = PlotCollection.ResolveSource(plot);
        var prepared = PreparePlot(plot);
        var visited = new List<GraphTracePathStop>(stops);
        for (var index = 0; index < stops; index++)
        {
            var parameter = start + index * step;
            var value = EvaluatePlotValue(plot, prepared, RationalFromDouble(parameter), parameter);
            visited.Add(new(index, parameter, value.IsDefined ? PlotCoordinate(plot, parameter, value.Value!.Value) : null, value));
        }
        var first = Math.Min(start, start + (stops - 1) * step);
        var last = Math.Max(start, start + (stops - 1) * step);
        var path = new GraphTracePath(plotId, source, start, step, visited, SampleTrail(plot, prepared, first, last, detail.CurveSamples, visited.Where(stop => !stop.Value.IsDefined).Select(stop => stop.Parameter)));
        _tracePaths[plotId] = path;
        foreach (var stop in visited.Where(stop => stop.Coordinate is not null))
            RecordTrace(new GraphTraceResult(plotId, stop.Coordinate!.Value, stop.Parameter, source, "graph:path-stop", Exactness: stop.Value.Status == GraphValueStatus.Exact ? Exactness.Exact : Exactness.Approximate), stop.Value);
        Invalidate(GraphLayerKind.Trace);
        return path;
    }

    public bool ClearTracePath(string plotId) { var removed = _tracePaths.Remove(plotId); if (removed) Invalidate(GraphLayerKind.Trace); return removed; }

    private IReadOnlyList<IReadOnlyList<GraphCoordinate>> SampleTrail(CartesianPlotObject plot, GraphExpressionResult prepared, double first, double last, int samples, IEnumerable<double> undefinedStops)
    {
        if (!(last > first)) return [];
        // Only the part of the visited range within one view-width of the view can be seen while panning, so the curve samples are spent there.
        var viewport = State.Viewport;
        var yFromX = plot.Orientation == CartesianOrientation.YFromX;
        var (viewMinimum, viewMaximum) = yFromX ? (viewport.MinimumX, viewport.MaximumX) : (viewport.MinimumY, viewport.MaximumY);
        var span = viewMaximum - viewMinimum;
        var lo = Math.Max(first, viewMinimum - span);
        var hi = Math.Min(last, viewMaximum + span);
        if (!(hi > lo)) return [];
        // The stops where the function is undefined are sampled too, so the trail breaks there even when the grid steps over them.
        var parameters = Enumerable.Range(0, samples).Select(index => index == samples - 1 ? hi : lo + (hi - lo) * index / (samples - 1))
            .Concat(undefinedStops.Where(parameter => parameter > lo && parameter < hi)).Order().ToArray();
        double Along(GraphCoordinate point) => yFromX ? point.X : point.Y;
        var runs = new List<List<GraphCoordinate>>();
        var run = new List<GraphCoordinate>();
        foreach (var parameter in parameters)
        {
            var sample = _expressionService.Evaluate(prepared, parameter);
            if (sample.Coordinate is { } coordinate && coordinate.IsFinite) run.Add(coordinate);
            else if (run.Count > 0) { if (run.Count > 1) runs.Add(run); run = []; }
        }
        if (run.Count > 1) runs.Add(run);
        // Jumps and poles between samples are found by the existing discontinuity analysis, and the trail is broken across them.
        var trail = new List<IReadOnlyList<GraphCoordinate>>();
        foreach (var piece in runs)
        {
            var breaks = yFromX
                ? Analysis.Discontinuities(plot.Id, new GraphPolyline(piece, []), new GraphAnalysisScope(new(Along(piece[0]), Along(piece[^1])))).Select(item => item.Marker.Coordinate.X).Order().ToArray()
                : [];
            var current = new List<GraphCoordinate> { piece[0] };
            for (var index = 1; index < piece.Count; index++)
            {
                if (breaks.Any(at => at >= Along(piece[index - 1]) && at <= Along(piece[index]))) { if (current.Count > 1) trail.Add(current); current = []; }
                current.Add(piece[index]);
            }
            if (current.Count > 1) trail.Add(current);
        }
        return trail;
    }

    // ---- trace history ------------------------------------------------------------------------------------------------------------------------

    /// <summary>Adds a deliberately traced point to the history. Hover tracing is not recorded.</summary>
    public GraphTraceHistoryEntry RecordTrace(GraphTraceResult trace) => RecordTrace(trace, null);

    private GraphTraceHistoryEntry RecordTrace(GraphTraceResult trace, GraphStatusValue? dependent)
    {
        ArgumentNullException.ThrowIfNull(trace);
        var exact = trace.Exactness == Exactness.Exact;
        var entry = new GraphTraceHistoryEntry(++_traceSequence, trace, CoordinateValue(trace.Coordinate.X, exact), dependent is { } value && TryPlot(trace.ObjectId) is { Orientation: CartesianOrientation.YFromX } ? value : CoordinateValue(trace.Coordinate.Y, exact));
        _traceHistory.Add(entry);
        Invalidate(GraphLayerKind.Trace);
        return entry;
    }

    public void ClearTraceHistory() { _traceHistory.Clear(); Invalidate(GraphLayerKind.Trace); }

    /// <summary>The calculator handoff for a history entry, through the existing graph handoff service.</summary>
    public GraphMathHandoff HandoffTraceHistory(int sequence)
    {
        var entry = _traceHistory.SingleOrDefault(item => item.Sequence == sequence) ?? throw new KeyNotFoundException("The trace history has no such entry.");
        var exact = entry.X.Status == GraphValueStatus.Exact && entry.Y.Status == GraphValueStatus.Exact;
        return HandoffTrace(entry.Trace, exact ? Exactness.Exact : Exactness.Approximate);
    }

    /// <summary>A traced coordinate is shown as exact only when the trace was exact and the number is written out in full.</summary>
    private static GraphStatusValue CoordinateValue(double value, bool exact)
    {
        var text = value.ToString("R", CultureInfo.InvariantCulture);
        return exact && double.IsFinite(value) && !text.Contains('E') && text.Length <= 12 ? GraphStatusValue.Exact(value, text) : GraphStatusValue.Numerical(value);
    }

    // ---- function tables ----------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The table of a plot with inputs start + k·step for k = 0 … rows − 1, each computed exactly from the typed start and step. A row where the
    /// function has no real value is undefined, never a number.
    /// </summary>
    public GraphFunctionTable BuildTable(string plotId, string start, string step, int rows)
    {
        var plot = RequirePlot(plotId);
        var source = PlotCollection.ResolveSource(plot);
        if (rows < 1 || rows > MaximumTableRows) return new(plotId, source, start, step, [], new("invalid-argument", $"A table has between 1 and {MaximumTableRows} rows."));
        if (!TryExactNumber(start, out var first)) return new(plotId, source, start, step, [], new("invalid-argument", "The table start must be an exact number, such as -1, 0.5 or 1/3."));
        if (!TryExactNumber(step, out var increment) || increment == Rational.Zero) return new(plotId, source, start, step, [], new("invalid-argument", "The table step must be an exact non-zero number, such as 1, 0.1 or 1/4."));
        var prepared = PreparePlot(plot);
        var table = new List<GraphTableRow>(rows);
        for (var index = 0; index < rows; index++)
        {
            var x = first + increment * new Rational(index, 1);
            var xValue = x.ToDouble();
            table.Add(new(index, xValue, RationalText(x), EvaluatePlotValue(plot, prepared, x, xValue)));
        }
        return new(plotId, source, start, step, table);
    }

    public GraphFunctionTable BuildTable(string plotId, double start, double step, int rows)
        => BuildTable(plotId, start.ToString("R", CultureInfo.InvariantCulture), step.ToString("R", CultureInfo.InvariantCulture), rows);

    /// <summary>Draws a table's defined rows as a linked point layer; undefined rows are left out of the graph.</summary>
    public GraphDataLayer PlotTable(GraphFunctionTable table, GraphPresentationMetadata? presentation = null)
    {
        ArgumentNullException.ThrowIfNull(table);
        var plot = TryPlot(table.PlotId);
        var swap = plot?.Orientation == CartesianOrientation.XFromY;
        var rows = table.Rows.Where(row => row.Value.IsDefined)
            .Select(row => swap ? (row.Value.Value!.Value, row.X, $"row-{row.Index}") : (row.X, row.Value.Value!.Value, $"row-{row.Index}")).ToArray();
        return LinkDataset(new GraphDataset($"table:{table.PlotId}", rows), presentation: presentation);
    }

    // ---- inverse relation ---------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The reflection of y = f(x) in the line y = x, drawn as the relation x = f(y). Nothing is inverted, so a function that is not one-to-one gives
    /// its whole reflected relation (both branches of x = y² for f(x) = x²).
    /// </summary>
    public CartesianPlotObject AddInversePlot(string plotId, GraphPresentationMetadata? presentation = null)
    {
        var plot = RequirePlot(plotId);
        if (plot.Orientation != CartesianOrientation.YFromX) throw new NotSupportedException("The reflection is drawn for plots of the form y = f(x).");
        var prepared = PreparePlot(plot);
        var reflected = SubstitutionService.Apply(prepared.Expression!, [new KeyValuePair<string, ExpressionNode>("x", new SymbolExpression("y"))]);
        if (!reflected.IsSuccess || reflected.Expression is null) throw new InvalidOperationException(reflected.Diagnostic ?? "The reflection could not be formed.");
        var inverseId = $"{plotId}:inverse";
        if (TryPlot(inverseId) is not null) RemovePlot(inverseId);
        return AddPlot(ExpressionSourceSerializer.Serialize(reflected.Expression), CartesianOrientation.XFromY, null, plot.Context, presentation, SymbolsForPlot(plot.Id), plotId: inverseId);
    }

    // ---- tangent and normal -------------------------------------------------------------------------------------------------------------------

    /// <summary>The tangent and normal lines at x = <paramref name="at"/> from the graph tangent provider, or its refusal.</summary>
    public GraphTangentNormalSketch SketchTangentNormal(string plotId, string at)
    {
        var plot = RequirePlot(plotId);
        if (!TryParseNumber(at, out var point, out var a))
            return TangentRefusal(plotId, double.NaN, new("invalid-argument", "The point must be a number, such as 2, 1/2 or pi/4."));
        if (plot.Orientation != CartesianOrientation.YFromX)
            return TangentRefusal(plotId, a, new("unsupported", "The graph tangent provider takes plots of the form y = f(x)."));
        var prepared = PreparePlot(plot);
        var result = ProviderCalls.TryEvaluate(new FunctionExpression("graphtangent", [prepared.Expression!, new SymbolExpression("x"), point]), new SymbolicContext(AssumptionContext.Empty));
        if (result is null) return TangentRefusal(plotId, a, new(GraphViewRefusal.ProviderMissing, "No provider is registered for graphtangent."));
        if (!result.IsSuccess) return TangentRefusal(plotId, a, GraphViewRefusal.FromDiagnostic(result.Diagnostic));
        var status = GraphValueStatuses.FromProvider(result);
        var parts = result.Expression is FunctionExpression { Name: "vector" } vector ? vector.Arguments : [];
        if (parts.Length != 3 || parts[0] is not BinaryExpression { Operator: "=" } tangentLine || parts[1] is not BinaryExpression { Operator: "=" } normalLine)
            return TangentRefusal(plotId, a, new("unresolved", "The graph tangent provider returned an answer in an unexpected form."));
        var viewport = State.Viewport;
        var width = Math.Max(viewport.MaximumX - viewport.MinimumX, 1e-9);
        var height = Math.Max(viewport.MaximumY - viewport.MinimumY, 1e-9);
        var tangent = LineSegment(tangentLine, a, width, height, viewport);
        var normal = LineSegment(normalLine, a, width, height, viewport);
        if (tangent is null || normal is null) return TangentRefusal(plotId, a, new("unresolved", "The returned lines could not be drawn."));
        var vertical = tangentLine.Left is SymbolExpression { Name: "x" };
        double? y = vertical ? LineValue(normalLine, a) : LineValue(tangentLine, a);
        var slope = NumericalOperations.TryConstant(parts[2], out var m) && double.IsFinite(m)
            ? new GraphStatusValue(m, ReadableMathFormatter.Format(parts[2]), status)
            : vertical ? new GraphStatusValue(double.PositiveInfinity, ReadableMathFormatter.Format(parts[2]), status, "The tangent is vertical.") : GraphStatusValue.Unresolved("The slope was not a number.");
        var sketch = new GraphTangentNormalSketch(plotId, a, y is { } value ? new GraphCoordinate(a, value) : null, slope, vertical,
            ReadableMathFormatter.Format(tangentLine), ReadableMathFormatter.Format(normalLine), tangent, normal, status);
        _tangentSketches[plotId] = (sketch, PlotCollection.ResolveSource(plot));
        Invalidate(GraphLayerKind.Analysis);
        return sketch;
    }

    public bool ClearTangentNormal(string plotId) { var removed = _tangentSketches.Remove(plotId); if (removed) Invalidate(GraphLayerKind.Analysis); return removed; }

    private static GraphTangentNormalSketch TangentRefusal(string plotId, double at, GraphViewRefusal refusal)
        => new(plotId, at, null, GraphStatusValue.Unresolved(refusal.Message), false, null, null, null, null, GraphValueStatus.Unresolved, refusal);

    /// <summary>A drawable piece of the line y = (expression in x) or x = c, long enough to cross the view.</summary>
    private static GraphSegment? LineSegment(BinaryExpression line, double at, double width, double height, GraphViewport viewport)
    {
        if (line.Left is SymbolExpression { Name: "x" } && NumericalOperations.TryConstant(line.Right, out var c) && double.IsFinite(c))
            return new GraphSegment(new(c, viewport.MinimumY - height), new(c, viewport.MaximumY + height));
        if (line.Left is not SymbolExpression { Name: "y" }) return null;
        var left = Math.Min(at, viewport.MinimumX) - width;
        var right = Math.Max(at, viewport.MaximumX) + width;
        return LineValue(line, left) is { } y0 && LineValue(line, right) is { } y1 ? new GraphSegment(new(left, y0), new(right, y1)) : null;
    }

    private static double? LineValue(BinaryExpression line, double x)
    {
        var substituted = SubstitutionService.Apply(line.Right, [new KeyValuePair<string, ExpressionNode>("x", new NumericValueExpression(NumericValue.Approximate(x)))]);
        return substituted.IsSuccess && substituted.Expression is { } node && NumericalOperations.TryConstant(node, out var value) && double.IsFinite(value) ? value : null;
    }

    // ---- shaded setups ------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// Shades the region between two plots over [a, b] using the area-between provider: the region is split at the exact crossings it reports, and
    /// the signed integral of the first plot minus the second is reported apart from the total area.
    /// </summary>
    public GraphShadedRegion ShadeAreaBetween(string firstPlotId, string secondPlotId, string a, string b, Graph2DDetailProfile? profile = null)
    {
        var detail = (profile ?? Graph2DDetailProfile.Balanced).Validate();
        var first = RequirePlot(firstPlotId);
        var second = RequirePlot(secondPlotId);
        var id = $"area-between:{firstPlotId}:{secondPlotId}";
        var description = $"Area between {PlotCollection.ResolveSource(first)} and {PlotCollection.ResolveSource(second)} on [{a}, {b}]";
        if (first.Orientation != CartesianOrientation.YFromX || second.Orientation != CartesianOrientation.YFromX)
            return ShadingRefusal(id, GraphShadingKind.AreaBetween, description, new("unsupported", "The area-between provider takes plots of the form y = f(x)."));
        if (!TryParseNumber(a, out var lowerNode, out var lower) || !TryParseNumber(b, out var upperNode, out var upper))
            return ShadingRefusal(id, GraphShadingKind.AreaBetween, description, new("invalid-argument", "The bounds must be numbers, such as 0, 1/2 or pi."));
        if (!(lower < upper))
            return ShadingRefusal(id, GraphShadingKind.AreaBetween, description, new("invalid-argument", "The lower bound must be less than the upper bound."));
        var f = PreparePlot(first);
        var g = PreparePlot(second);
        var result = ProviderCalls.TryEvaluate(new FunctionExpression("areabetween", [f.Expression!, g.Expression!, new SymbolExpression("x"), lowerNode, upperNode]), new SymbolicContext(AssumptionContext.Empty));
        if (result is null) return ShadingRefusal(id, GraphShadingKind.AreaBetween, description, new(GraphViewRefusal.ProviderMissing, "No provider is registered for areabetween."));
        if (!result.IsSuccess) return ShadingRefusal(id, GraphShadingKind.AreaBetween, description, GraphViewRefusal.FromDiagnostic(result.Diagnostic));
        var status = GraphValueStatuses.FromProvider(result);
        var parts = result.Expression is FunctionExpression { Name: "vector" } vector ? vector.Arguments : [];
        if (parts.Length != 3) return ShadingRefusal(id, GraphShadingKind.AreaBetween, description, new("unresolved", "The area-between provider returned an answer in an unexpected form."));
        // The crossings slot is the word none, or a vector of the crossings strictly inside (a, b).
        var crossingNodes = parts[0] is FunctionExpression { Name: "vector" } list ? list.Arguments.ToArray() : parts[0] is SymbolExpression { Name: "none" } ? [] : [parts[0]];
        var crossings = new List<GraphStatusValue>();
        foreach (var node in crossingNodes)
        {
            if (!NumericalOperations.TryConstant(node, out var at) || !double.IsFinite(at))
                return ShadingRefusal(id, GraphShadingKind.AreaBetween, description, new("unresolved", "A crossing point was not a number."));
            crossings.Add(status == GraphValueStatus.Exact ? GraphStatusValue.Exact(at, ReadableMathFormatter.Format(node)) : new GraphStatusValue(at, GraphStatusValue.Format(at), status));
        }
        var signed = ProviderValue(parts[1], status);
        var total = ProviderValue(parts[2], status);
        var bounds = new List<double> { lower };
        bounds.AddRange(crossings.Select(crossing => crossing.Value!.Value));
        bounds.Add(upper);
        var polygons = new List<IReadOnlyList<GraphCoordinate>>();
        for (var index = 0; index + 1 < bounds.Count; index++)
        {
            var count = Math.Max(8, (int)Math.Ceiling(detail.CurveSamples * (bounds[index + 1] - bounds[index]) / (upper - lower)));
            polygons.AddRange(BandPolygons(f, g, bounds[index], bounds[index + 1], count));
        }
        var region = new GraphShadedRegion(id, GraphShadingKind.AreaBetween, description, polygons, crossings, signed, total);
        StoreShading(region, total.Value ?? double.NaN, total.IsDefined, $"area:{firstPlotId}:{secondPlotId}", lower, upper, [first, second]);
        return region;
    }

    /// <summary>
    /// Shades the setup of a solid of revolution: the region between y = f(x) and the x-axis over [a, b] together with its mirror image across the
    /// axis of revolution. No volume-of-revolution provider is registered, so the volume itself is refused with a provider-missing reason.
    /// </summary>
    public GraphShadedRegion ShadeRevolution(string plotId, GraphRevolutionAxis axis, string a, string b, Graph2DDetailProfile? profile = null)
    {
        var detail = (profile ?? Graph2DDetailProfile.Balanced).Validate();
        var plot = RequirePlot(plotId);
        var id = $"revolution:{plotId}";
        var description = $"Region under {PlotCollection.ResolveSource(plot)} on [{a}, {b}] revolved about the {(axis == GraphRevolutionAxis.XAxis ? "x" : "y")}-axis";
        if (plot.Orientation != CartesianOrientation.YFromX)
            return ShadingRefusal(id, GraphShadingKind.Revolution, description, new("unsupported", "The revolution setup is drawn for plots of the form y = f(x)."), axis);
        if (!TryParseNumber(a, out _, out var lower) || !TryParseNumber(b, out _, out var upper) || !(lower < upper))
            return ShadingRefusal(id, GraphShadingKind.Revolution, description, new("invalid-argument", "The bounds must be numbers with the lower bound first."), axis);
        var prepared = PreparePlot(plot);
        var zero = _expressionService.Prepare("0", "x", plot.Context ?? new EvaluationContext(EvaluationIntent.Approximate));
        var region = BandPolygons(prepared, zero, lower, upper, detail.CurveSamples);
        var mirrored = region.Select(polygon => (IReadOnlyList<GraphCoordinate>)polygon.Select(point => axis == GraphRevolutionAxis.XAxis ? new GraphCoordinate(point.X, -point.Y) : new GraphCoordinate(-point.X, point.Y)).ToArray()).ToArray();
        var refusal = new GraphViewRefusal(GraphViewRefusal.ProviderMissing, "No volume-of-revolution provider is registered, so the setup is shaded and the volume is not computed.");
        var shaded = new GraphShadedRegion(id, GraphShadingKind.Revolution, description, [.. region, .. mirrored], [], GraphStatusValue.Unresolved(refusal.Message), GraphStatusValue.Unresolved(refusal.Message), refusal, axis);
        StoreShading(shaded, double.NaN, false, plotId, lower, upper, [plot]);
        return shaded;
    }

    /// <summary>Shades an inequality through the existing region renderer at the profile's grid resolution.</summary>
    public IReadOnlyList<GraphCoordinate> ShadeInequality(GraphRegion region, Graph2DDetailProfile? profile = null)
        => AddRegion(region, (profile ?? Graph2DDetailProfile.Balanced).Validate().GridResolution);

    public bool ClearShading(string id)
    {
        var removed = _shadedRegions.Remove(id) | _areaOverlays.Remove(id);
        if (removed) Invalidate(GraphLayerKind.Analysis);
        return removed;
    }

    private void StoreShading(GraphShadedRegion region, double value, bool complete, string sourceId, double lower, double upper, IEnumerable<CartesianPlotObject> plots)
    {
        _shadedRegions[region.Id] = (region, plots.Select(plot => (plot.Id, PlotCollection.ResolveSource(plot))).ToArray());
        _areaOverlays.Remove(region.Id);
        if (region.Polygons.Count > 0)
            _areaOverlays[region.Id] = new GraphAreaOverlay(region.Id, sourceId, new GraphAnalysisScope(new(lower, upper)), true,
                new GraphIntegralResult(value, 0, complete, region.Kind == GraphShadingKind.AreaBetween ? "graph:area-between-provider" : "graph:revolution-setup"), region.Polygons[0], region.Polygons).Validate();
        Invalidate(GraphLayerKind.Analysis);
    }

    private GraphShadedRegion ShadingRefusal(string id, GraphShadingKind kind, string description, GraphViewRefusal refusal, GraphRevolutionAxis? axis = null)
        => new(id, kind, description, [], [], GraphStatusValue.Unresolved(refusal.Message), GraphStatusValue.Unresolved(refusal.Message), refusal, axis);

    private static GraphStatusValue ProviderValue(ExpressionNode node, GraphValueStatus status)
        => NumericalOperations.TryConstant(node, out var value) && double.IsFinite(value)
            ? new GraphStatusValue(value, status == GraphValueStatus.Exact ? ReadableMathFormatter.Format(node) : GraphStatusValue.Format(value), status)
            : GraphStatusValue.Unresolved("The provider's value was not a number.");

    /// <summary>The band between two curves over [lo, hi] as closed polygons, broken where either curve is undefined.</summary>
    private List<IReadOnlyList<GraphCoordinate>> BandPolygons(GraphExpressionResult top, GraphExpressionResult bottom, double lo, double hi, int count)
    {
        var polygons = new List<IReadOnlyList<GraphCoordinate>>();
        var upper = new List<GraphCoordinate>();
        var lowerEdge = new List<GraphCoordinate>();
        void Close()
        {
            if (upper.Count >= 2) polygons.Add([.. upper, .. Enumerable.Reverse(lowerEdge)]);
            upper = []; lowerEdge = [];
        }
        for (var index = 0; index < count; index++)
        {
            var x = index == count - 1 ? hi : lo + (hi - lo) * index / (count - 1);
            var p = _expressionService.Evaluate(top, x).Coordinate;
            var q = _expressionService.Evaluate(bottom, x).Coordinate;
            if (p is { } pv && q is { } qv && pv.IsFinite && qv.IsFinite) { upper.Add(new(x, pv.Y)); lowerEdge.Add(new(x, qv.Y)); }
            else Close();
        }
        Close();
        return polygons;
    }

    // ---- shared helpers -----------------------------------------------------------------------------------------------------------------------

    private CartesianPlotObject? TryPlot(string plotId) => _plots.SingleOrDefault(plot => plot.Id == plotId);
    private bool IsCurrentPlot(string plotId, string source) => TryPlot(plotId) is { } plot && string.Equals(PlotCollection.ResolveSource(plot), source, StringComparison.Ordinal);

    private GraphExpressionResult PreparePlot(CartesianPlotObject plot)
    {
        var prepared = _expressionService.Prepare(PlotCollection.ResolveSource(plot), plot.IndependentVariable, plot.Context ?? new EvaluationContext(EvaluationIntent.Approximate), SymbolsForPlot(plot.Id));
        if (!prepared.IsSuccess || prepared.Expression is null) throw new InvalidOperationException(prepared.Diagnostic ?? "The graph expression could not be prepared.");
        return prepared;
    }

    private static GraphCoordinate PlotCoordinate(CartesianPlotObject plot, double parameter, double value)
        => plot.Orientation == CartesianOrientation.YFromX ? new(parameter, value) : new(value, parameter);

    /// <summary>
    /// The plot's value at an exact input. The expression is first simplified with the input substituted exactly; a rational or closed-form constant
    /// is exact. Otherwise the evaluator's floating-point value is numerical. With neither, the function is undefined there.
    /// </summary>
    private GraphStatusValue EvaluatePlotValue(CartesianPlotObject plot, GraphExpressionResult prepared, Rational? exactInput, double input)
    {
        var sample = _expressionService.Evaluate(prepared, input);
        double? numeric = sample.Coordinate is { } coordinate && coordinate.IsFinite ? (plot.Orientation == CartesianOrientation.YFromX ? coordinate.Y : coordinate.X) : null;
        if (exactInput is { } x && TryExactValue(prepared.Expression!, plot.IndependentVariable, x, out var exactValue, out var exactText))
        {
            // The evaluator is the reference for whether a value exists; an exact answer that disagrees with it is not trusted.
            if (numeric is null || Math.Abs(exactValue - numeric.Value) <= 1e-9 * Math.Max(1, Math.Abs(exactValue))) return GraphStatusValue.Exact(exactValue, exactText);
            return new GraphStatusValue(numeric.Value, GraphStatusValue.Format(numeric.Value), GraphValueStatus.Unreliable, $"The exact simplification gave {exactText}, which does not match the evaluator.");
        }
        if (numeric is { } value) return GraphStatusValue.Numerical(value);
        return GraphStatusValue.Undefined(sample.Diagnostic?.Message ?? "The function has no real value here.");
    }

    private static bool TryExactValue(ExpressionNode expression, string variable, Rational input, out double value, out string text)
    {
        value = double.NaN; text = string.Empty;
        try
        {
            var substituted = SubstitutionService.Apply(expression, [new KeyValuePair<string, ExpressionNode>(variable, Ex.Rat(input))]);
            if (!substituted.IsSuccess || substituted.Expression is null) return false;
            var simplified = SymbolicEngine.Simplify(substituted.Expression, new SymbolicContext(AssumptionContext.Empty));
            if (!simplified.IsSuccess || simplified.Expression is not { } result) return false;
            if (Ex.TryRational(result, out var rational)) { value = rational.ToDouble(); text = RationalText(rational); return double.IsFinite(value); }
            if (!IsClosedForm(result) || !NumericalOperations.TryConstant(result, out value) || !double.IsFinite(value)) return false;
            text = ReadableMathFormatter.Format(result);
            return true;
        }
        catch (Exception exception) when (exception is ArithmeticException or ArgumentException or InvalidOperationException or NotSupportedException)
        {
            return false;
        }
    }

    /// <summary>An expression free of variables and of stored floating-point values, and not one of the undefined or infinite words.</summary>
    private static bool IsClosedForm(ExpressionNode node) => node switch
    {
        NumericValueExpression => false,
        SymbolExpression symbol => symbol.Name is "pi" or "e" or "π",
        _ => node.Children.All(IsClosedForm),
    };

    private static string RationalText(Rational value) => value.Denominator.IsOne
        ? value.Numerator.ToString(CultureInfo.InvariantCulture)
        : $"{value.Numerator.ToString(CultureInfo.InvariantCulture)}/{value.Denominator.ToString(CultureInfo.InvariantCulture)}";

    private static bool TryExactNumber(string text, out Rational value)
    {
        value = Rational.Zero;
        if (string.IsNullOrWhiteSpace(text)) return false;
        try
        {
            var parsed = new MathExpressionParser().Parse(text.Trim()).Expression;
            if (parsed is null) return false;
            if (Ex.TryRational(parsed, out value)) return true;
            var simplified = SymbolicEngine.Simplify(parsed, new SymbolicContext(AssumptionContext.Empty));
            return simplified.IsSuccess && simplified.Expression is { } result && Ex.TryRational(result, out value);
        }
        catch (Exception exception) when (exception is ArithmeticException or ArgumentException or InvalidOperationException or FormatException)
        {
            return false;
        }
    }

    private static bool TryParseNumber(string text, out ExpressionNode node, out double value)
    {
        node = null!; value = double.NaN;
        if (string.IsNullOrWhiteSpace(text)) return false;
        try
        {
            if (new MathExpressionParser().Parse(text.Trim()).Expression is not { } parsed) return false;
            node = TryExactNumber(text, out var rational) ? Ex.Rat(rational) : parsed;
            return NumericalOperations.TryConstant(node, out value) && double.IsFinite(value);
        }
        catch (Exception exception) when (exception is ArithmeticException or ArgumentException or InvalidOperationException or FormatException)
        {
            return false;
        }
    }

    /// <summary>The decimal the number prints as, read exactly: 0.1 is 1/10, not the nearest binary fraction.</summary>
    private static Rational? RationalFromDouble(double value)
    {
        if (!double.IsFinite(value)) return null;
        var text = value.ToString("R", CultureInfo.InvariantCulture);
        if (text.Contains('E')) return null;
        var negative = text.StartsWith('-');
        if (negative) text = text[1..];
        var dot = text.IndexOf('.');
        var digits = dot < 0 ? text : text.Remove(dot, 1);
        var scale = dot < 0 ? 0 : text.Length - dot - 1;
        var numerator = BigInteger.Parse(digits, CultureInfo.InvariantCulture);
        return new Rational(negative ? -numerator : numerator, BigInteger.Pow(10, scale));
    }
}
