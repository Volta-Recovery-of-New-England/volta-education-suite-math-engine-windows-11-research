using VoltaMathEngine.Application;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Ui;

namespace VoltaMathEngine.Graphing;

public sealed record GraphPageState(GraphViewport Viewport, IReadOnlyList<CartesianPlotObject> Plots, GraphRenderState Render, GraphInteractionMode InteractionMode, bool IsUsable)
{
    public static GraphPageState Empty => new(new(), [], GraphRenderState.Empty, GraphInteractionMode.Neutral, true);
}

public sealed partial class GraphPage : IDisposable
{
    public const string RouteId = "graph-2d";
    private readonly IGraphExpressionService _expressionService;
    private readonly Dictionary<string, GraphEvaluationCoordinator> _coordinators = new(StringComparer.Ordinal);
    private readonly AdaptiveCartesianSampler _sampler = new();
    private readonly GraphExactPolynomialRootService _exactRoots = new();
    private readonly List<CartesianPlotObject> _plots = [];
    private readonly Dictionary<string, SymbolTable> _plotSymbols = new(StringComparer.Ordinal);
    private readonly Dictionary<string, GraphPolyline> _geometry = new(StringComparer.Ordinal);
    private readonly Dictionary<string, GraphAreaOverlay> _areaOverlays = new(StringComparer.Ordinal);
    private readonly Dictionary<string, GraphAsymptoteOverlay> _asymptoteOverlays = new(StringComparer.Ordinal);
    private readonly Dictionary<GraphLayerKind, long> _layerRevisions = Enum.GetValues<GraphLayerKind>().ToDictionary(kind => kind, _ => 0L);
    private long _viewportRevision;
    private bool _disposed;
    public GraphPage(IMathApplicationService applicationService) : this(new ApplicationGraphExpressionService(applicationService)) { AdvancedSession = new(applicationService); }
    public GraphPage(IGraphExpressionService expressionService)
    {
        _expressionService = expressionService ?? throw new ArgumentNullException(nameof(expressionService));
        State = GraphPageState.Empty;
        Commands.Register(new("graph.reset-viewport", "Reset graph viewport", null, null, () => true, cancellationToken => { cancellationToken.ThrowIfCancellationRequested(); SetViewport(new()); return Task.FromResult(new PipelineCommandResult(true)); }));
        Commands.Register(new("graph.cancel-interaction", "Cancel graph interaction", null, "Escape", () => Interaction.Mode != GraphInteractionMode.Neutral, cancellationToken => { cancellationToken.ThrowIfCancellationRequested(); CancelInteraction(); return Task.FromResult(new PipelineCommandResult(true)); }));
    }
    public GraphInteractionState Interaction { get; } = new();
    public GraphTraceCursor TraceCursor { get; } = new();
    public GraphTraceCatalog TraceCatalog { get; } = new();
    public GraphCoordinateInspector CoordinateInspector { get; } = new();
    public GraphAnalysisService Analysis { get; } = new();
    public GraphPlotCollection PlotCollection { get; } = new();
    public GraphOverlayBridge OverlayBridge { get; } = new();
    public GraphSession? AdvancedSession { get; }
    public UiCommandSurface Commands { get; } = new();
    public GraphPageState State { get; private set; }

    /// <summary>
    /// The detail level the 2D page draws at, from Draft to Research (Balanced by default). It sets the adaptive sampling of graphs, paths and
    /// implicit relations and the counts of every drawn analysis. Changing it marks the plots stale and raises <see cref="DetailProfileChanged"/>;
    /// the next resampling (<see cref="ReevaluateVisiblePlotsAsync(CancellationToken)"/>) draws at the new level.
    /// </summary>
    public Graph2DDetailProfile DetailProfile
    {
        get => _detailProfile;
        set
        {
            ArgumentNullException.ThrowIfNull(value);
            if (value == _detailProfile) return;
            _detailProfile = value.Validate();
            if (AdvancedSession is { } session) session.DetailProfile = _detailProfile;
            Invalidate(GraphLayerKind.Plots);
            DetailProfileChanged?.Invoke(this, EventArgs.Empty);
        }
    }
    private Graph2DDetailProfile _detailProfile = Graph2DDetailProfile.Balanced;

    /// <summary>Raised after <see cref="DetailProfile"/> changes.</summary>
    public event EventHandler? DetailProfileChanged;
    public IReadOnlyDictionary<string, GraphPolyline> Geometry => _geometry;
    public IReadOnlyDictionary<string, GraphAreaOverlay> AreaOverlays => _areaOverlays;
    public IReadOnlyDictionary<string, GraphAsymptoteOverlay> AsymptoteOverlays => _asymptoteOverlays;
    public IReadOnlyList<GraphTraceTarget> TraceTargets
    {
        get
        {
            // Hover asks for these on every pointer move. Each target is rebuilt only when the geometry or
            // object it describes has been replaced; resolving piecewise branches re-prepares expressions,
            // which is far too slow to repeat per move.
            var touched = new HashSet<(char, string)>();
            var targets = new List<GraphTraceTarget>(_geometry.Count);
            foreach (var entry in _geometry)
            {
                var plot = _plots.FirstOrDefault(item => item.Id == entry.Key);
                var polyline = entry.Value;
                targets.Add(CachedTraceTarget('c', entry.Key, touched, [polyline, plot, _plotSymbols.GetValueOrDefault(entry.Key)], () =>
                {
                    var parameters = plot?.Orientation == CartesianOrientation.XFromY
                        ? polyline.Points.Select(point => point.Y).ToArray()
                        : polyline.Points.Select(point => point.X).ToArray();
                    return new GraphTraceTarget(entry.Key, polyline.Points, plot?.Source ?? entry.Key, plot?.IndependentVariable, parameters, plot?.Presentation?.IsVisible ?? true, ConditionalBranches: plot is null ? null : ResolveConditionalBranches(plot, polyline.Points), SegmentBreakIndices: SegmentBreakIndices(polyline.ContinuousSegments));
                }));
            }
            if (AdvancedSession is { } advanced)
            {
                var paths = advanced.Paths;
                foreach (var entry in advanced.PathSamples.OrderBy(entry => entry.Key, StringComparer.Ordinal))
                {
                    var path = paths[entry.Key];
                    var samples = entry.Value;
                    targets.Add(CachedTraceTarget('p', entry.Key, touched, [samples, path], () =>
                    {
                        var coordinates = new List<GraphCoordinate>();
                        var parameters = new List<double>();
                        var sourceValues = new List<double?>();
                        var segmentBreaks = new HashSet<int>();
                        var breakBeforeNext = false;
                        foreach (var sample in samples)
                        {
                            if (sample.IsSegmentBreak || sample.Coordinate is null || !sample.Coordinate.Value.IsFinite)
                            {
                                breakBeforeNext = true;
                                continue;
                            }

                            if (breakBeforeNext && coordinates.Count > 0) segmentBreaks.Add(coordinates.Count);
                            coordinates.Add(sample.Coordinate.Value);
                            parameters.Add(sample.Parameter);
                            sourceValues.Add(sample.SourceValue);
                            breakBeforeNext = false;
                        }

                        return new GraphTraceTarget(path.Id, coordinates, path.Source, path switch { ParametricCurveObject parametric => parametric.ParameterName, PolarCurveObject polar => polar.ParameterName, _ => null }, parameters, path.Presentation?.IsVisible ?? true, null, null, sourceValues, segmentBreaks);
                    }));
                }
                var relations = advanced.Relations;
                foreach (var entry in advanced.Contours.OrderBy(entry => entry.Key, StringComparer.Ordinal))
                {
                    var relation = relations[entry.Key];
                    var contour = entry.Value;
                    targets.Add(CachedTraceTarget('r', entry.Key, touched, [contour, relation], () =>
                    {
                        var points = contour.Segments.SelectMany(segment => new[] { segment.Start, segment.End }).ToArray();
                        return new GraphTraceTarget(relation.Id, points, relation.Source, null, null, relation.Presentation?.IsVisible ?? true, SegmentBreakIndices: SegmentBreakIndices(contour.Segments.Select(segment => (IReadOnlyList<GraphCoordinate>)[segment.Start, segment.End]).ToArray()));
                    }));
                }
                foreach (var entry in advanced.DataLayers.OrderBy(entry => entry.Key, StringComparer.Ordinal))
                {
                    var layer = entry.Value;
                    targets.Add(CachedTraceTarget('d', entry.Key, touched, [layer], () =>
                    {
                        var dataset = layer.Dataset;
                        var rows = dataset.Rows.Where(row => double.IsFinite(row.X) && double.IsFinite(row.Y)).ToArray();
                        return new GraphTraceTarget(dataset.Id, rows.Select(row => new GraphCoordinate(row.X, row.Y)).ToArray(), dataset.Id, null, null, layer.Presentation?.IsVisible ?? true, null, rows.Select(row => row.RowId).ToArray());
                    }));
                }
            }
            if (_traceTargetCache.Count > touched.Count)
                foreach (var stale in _traceTargetCache.Keys.Where(key => !touched.Contains(key)).ToArray()) _traceTargetCache.Remove(stale);
            return targets;
        }
    }
    private readonly Dictionary<(char Kind, string Id), (object?[] Sources, GraphTraceTarget Target)> _traceTargetCache = new();
    private GraphTraceTarget CachedTraceTarget(char kind, string id, HashSet<(char, string)> touched, object?[] sources, Func<GraphTraceTarget> build)
    {
        var key = (kind, id);
        touched.Add(key);
        if (_traceTargetCache.TryGetValue(key, out var cached) && cached.Sources.Length == sources.Length && cached.Sources.Zip(sources).All(pair => ReferenceEquals(pair.First, pair.Second)))
            return cached.Target;
        var target = build();
        _traceTargetCache[key] = (sources, target);
        return target;
    }
    public GraphCoordinateInspection? LastInspection { get; private set; }
    private GraphSession RequireAdvancedSession() => AdvancedSession ?? throw new InvalidOperationException("Advanced graph services are unavailable without an application service.");
    private SymbolTable? SymbolsForPlot(string plotId)
    {
        var hasPlotSymbols = _plotSymbols.TryGetValue(plotId, out var plotSymbols);
        var hasAdvancedSymbols = AdvancedSession is not null && (AdvancedSession.Parameters.Count > 0 || AdvancedSession.Models.ContainsKey(plotId));
        if (!hasPlotSymbols && !hasAdvancedSymbols) return null;
        if (hasPlotSymbols && !hasAdvancedSymbols) return plotSymbols;

        var symbols = new SymbolTable();
        foreach (var entry in plotSymbols?.Entries ?? []) symbols.Define(entry, allowReassignment: true);
        if (AdvancedSession is { } session)
        {
            foreach (var entry in session.CreateParameterSymbols()?.Entries ?? [])
                if (!symbols.TryResolve(entry.Name, out _)) symbols.Define(entry, allowReassignment: true);
            if (session.Models.TryGetValue(plotId, out var model))
                foreach (var parameter in model.Parameters)
                    if (!symbols.TryResolve(parameter.Key, out _))
                        symbols.Define(new SymbolEntry(parameter.Key, SymbolEntryKind.Variable, null, NumericValue.Approximate(parameter.Value), $"regression:{model.ModelId}", new HashSet<string>()), allowReassignment: true);
        }
        return symbols;
    }
    private static bool DatasetsMatch(GraphDataset left, GraphDataset right) => string.Equals(left.SourceDocumentId, right.SourceDocumentId, StringComparison.Ordinal) && string.Equals(left.SourceRevision, right.SourceRevision, StringComparison.Ordinal) && left.Rows.SequenceEqual(right.Rows);
    private static bool ModelsMatch(RegressionOverlay left, RegressionOverlay right) => string.Equals(left.ModelId, right.ModelId, StringComparison.Ordinal) && string.Equals(left.DatasetId, right.DatasetId, StringComparison.Ordinal) && string.Equals(left.ModelVersion, right.ModelVersion, StringComparison.Ordinal) && string.Equals(left.Equation, right.Equation, StringComparison.Ordinal) && left.Domain == right.Domain && left.Parameters.OrderBy(item => item.Key, StringComparer.Ordinal).SequenceEqual(right.Parameters.OrderBy(item => item.Key, StringComparer.Ordinal));
    private IReadOnlyList<string?>? ResolveConditionalBranches(CartesianPlotObject plot, IReadOnlyList<GraphCoordinate> points)
    {
        var symbols = SymbolsForPlot(plot.Id);
        var context = plot.Context ?? new EvaluationContext(EvaluationIntent.Approximate);
        var prepared = _expressionService.Prepare(PlotCollection.ResolveSource(plot), plot.IndependentVariable, context, symbols);
        if (prepared.Expression is not PiecewiseExpression piecewise) return null;
        var conditions = piecewise.Branches.Select(branch => _expressionService.Prepare(ExpressionSourceSerializer.Serialize(branch.Condition), plot.IndependentVariable, context, symbols)).ToArray();
        var labels = new List<string?>(points.Count);
        foreach (var point in points)
        {
            var parameter = plot.Orientation == CartesianOrientation.YFromX ? point.X : point.Y;
            string? selected = null;
            for (var index = 0; index < conditions.Length; index++)
            {
                var result = _expressionService.Evaluate(conditions[index], parameter);
                if (result.Coordinate is { } coordinate && double.IsFinite(coordinate.Y))
                {
                    if (Math.Abs(coordinate.Y - 1) <= 1e-9) { selected = $"branch:{index}"; break; }
                    if (Math.Abs(coordinate.Y) > 1e-9) { selected = "unresolved"; break; }
                }
            }
            labels.Add(selected ?? (piecewise.Otherwise is null ? "unresolved" : "otherwise"));
        }
        return labels;
    }
    public GraphInvalidationResult InvalidateDependency(string sourceId)
    {
        var advanced = AdvancedSession?.InvalidateDependency(sourceId) ?? new(new HashSet<string>(), new HashSet<string>());
        var plots = advanced.InvalidatedPlotIds.ToHashSet(StringComparer.Ordinal);
        if (_plots.Any(plot => string.Equals(plot.Id, sourceId, StringComparison.Ordinal))) plots.Add(sourceId);
        foreach (var plot in PlotCollection.AffectedBy(sourceId)) plots.Add(plot.Id);
        var linkedDerivativeIds = _plots
            .Where(plot => plot.Id.EndsWith(":derivative", StringComparison.Ordinal) && plots.Contains(plot.Id[..^":derivative".Length]))
            .Select(plot => plot.Id)
            .ToArray();
        foreach (var derivativeId in linkedDerivativeIds) plots.Add(derivativeId);
        var staleAnalysis = _areaOverlays.Keys.Where(id => IsOverlayAffected(_areaOverlays[id].SourceId, sourceId, plots)).ToArray();
        foreach (var id in staleAnalysis) _areaOverlays.Remove(id);
        var staleAsymptotes = _asymptoteOverlays.Values.Where(overlay => plots.Contains(overlay.SourceId) || string.Equals(overlay.SourceId, sourceId, StringComparison.Ordinal)).Select(overlay => overlay.SourceId).ToArray();
        foreach (var id in staleAsymptotes) _asymptoteOverlays.Remove(id);
        foreach (var plotId in plots) _geometry.Remove(plotId);
        if (linkedDerivativeIds.Length > 0)
        {
            foreach (var derivativeId in linkedDerivativeIds) PlotCollection.Remove(derivativeId);
            _plots.RemoveAll(plot => linkedDerivativeIds.Contains(plot.Id, StringComparer.Ordinal));
            State = State with { Plots = _plots.ToArray() };
        }
        if (plots.Count > 0) Invalidate(GraphLayerKind.Plots);
        if (staleAnalysis.Length > 0 || staleAsymptotes.Length > 0) Invalidate(GraphLayerKind.Analysis);
        return new(plots, advanced.InvalidatedMarkerIds);
    }
    private static bool IsOverlayAffected(string overlaySource, string sourceId, IReadOnlySet<string> invalidatedPlots) =>
        string.Equals(overlaySource, sourceId, StringComparison.Ordinal) ||
        invalidatedPlots.Any(plotId => string.Equals(overlaySource, plotId, StringComparison.Ordinal) || overlaySource.Contains($":{plotId}", StringComparison.Ordinal));
    public GraphWorkspaceState CaptureWorkspaceState() => new(State.Viewport, _plots.ToArray(), State.InteractionMode, AdvancedSession?.CaptureWorkspaceState(), _areaOverlays.Values.ToArray(), _asymptoteOverlays.Values.ToArray());
    public MathDocument CaptureDocumentState(MathDocument document) => (document ?? throw new ArgumentNullException(nameof(document))) with { GraphState = CaptureWorkspaceState() };
    public void RestoreDocumentState(MathDocument document)
    {
        ArgumentNullException.ThrowIfNull(document);
        if (document.GraphState is not null) RestoreWorkspaceState(document.GraphState);
    }
    public void RestoreWorkspaceState(GraphWorkspaceState workspace)
    {
        ArgumentNullException.ThrowIfNull(workspace); SetViewport(workspace.Viewport);
        AdvancedSession?.RestoreWorkspaceState(workspace.Advanced ?? new([], [], []));
        _plots.Clear(); _plotSymbols.Clear(); PlotCollection.Clear();
        foreach (var plot in workspace.Plots.Select(plot => plot.Validate()))
        {
            var expression = _expressionService.Prepare(plot.Source, plot.IndependentVariable, plot.Context ?? new EvaluationContext(EvaluationIntent.Approximate), SymbolsForPlot(plot.Id));
            _plots.Add(plot); PlotCollection.Add(plot, expression.Dependencies);
        }
        _geometry.Clear(); _areaOverlays.Clear(); _asymptoteOverlays.Clear();
        foreach (var overlay in workspace.AreaOverlays ?? []) _areaOverlays[overlay.Id] = overlay.Validate();
        foreach (var overlay in workspace.AsymptoteOverlays ?? []) _asymptoteOverlays[overlay.SourceId] = overlay.Validate();
        Interaction.Begin(workspace.InteractionMode); State = State with { Plots = _plots.ToArray(), InteractionMode = workspace.InteractionMode }; Invalidate(GraphLayerKind.Plots, GraphLayerKind.Interaction);
    }
    public void Register(ViewRouter router, NavigationState navigation)
    {
        ArgumentNullException.ThrowIfNull(router); ArgumentNullException.ThrowIfNull(navigation);
        navigation.SetRouteAvailability(RouteId, NavigationAvailability.Available);
        router.Register(new(RouteId, _ => this));
    }
    public RouteResult Open(ViewRouter router, NavigationState navigation)
    {
        var result = router.Navigate(RouteId); if (result.IsSuccess) navigation.Open(RouteId); return result;
    }
    public void SetViewport(GraphViewport viewport)
    {
        ObjectDisposedException.ThrowIf(_disposed, this);
        var validated = viewport.Validate();
        foreach (var coordinator in _coordinators.Values) coordinator.Cancel();
        State = State with { Viewport = validated };
        _viewportRevision++;
        Invalidate(GraphLayerKind.Grid, GraphLayerKind.Axes, GraphLayerKind.Plots);
    }
    public void Pan(double deltaX, double deltaY) => SetViewport(State.Viewport.Pan(deltaX, deltaY).Validate());
    public void Zoom(double factor, GraphCoordinate? anchor = null) => SetViewport(State.Viewport.Zoom(factor, anchor).Validate());
    public CartesianPlotObject AddPlot(string source, CartesianOrientation orientation = CartesianOrientation.YFromX, GraphDomainInterval? domain = null, EvaluationContext? context = null, GraphPresentationMetadata? presentation = null, SymbolTable? symbols = null, GraphDomainSet? domainSet = null, string? plotId = null)
    {
        ObjectDisposedException.ThrowIf(_disposed, this);
        var plot = new CartesianPlotObject(plotId ?? Guid.NewGuid().ToString("N"), source, orientation, domain, context ?? new EvaluationContext(EvaluationIntent.Approximate), presentation, null, domainSet).Validate();
        if (symbols is not null) _plotSymbols[plot.Id] = symbols;
        var expression = _expressionService.Prepare(plot.Source, plot.IndependentVariable, plot.Context!, SymbolsForPlot(plot.Id));
        if (!expression.IsSuccess) throw new ArgumentException(expression.Diagnostic, nameof(source));
        PlotCollection.Add(plot, expression.Dependencies);
        _plots.Add(plot);
        State = State with { Plots = _plots.ToArray() };
        Invalidate(GraphLayerKind.Plots);
        return plot;
    }
    public bool RemovePlot(string id)
    {
        if (_coordinators.TryGetValue(id, out var coordinator)) coordinator.Cancel();
        var linkedDerivativeIds = _plots.Where(plot => plot.Id == $"{id}:derivative").Select(plot => plot.Id).ToArray();
        foreach (var derivativeId in linkedDerivativeIds)
            if (_coordinators.TryGetValue(derivativeId, out var derivativeCoordinator)) derivativeCoordinator.Cancel();
        var removed = _plots.RemoveAll(plot => plot.Id == id || linkedDerivativeIds.Contains(plot.Id, StringComparer.Ordinal)) > 0;
        PlotCollection.Remove(id);
        _plotSymbols.Remove(id);
        foreach (var derivativeId in linkedDerivativeIds) { PlotCollection.Remove(derivativeId); _geometry.Remove(derivativeId); }
        _geometry.Remove(id);
        if (removed) { AdvancedSession?.InvalidateMarkers(id); State = State with { Plots = _plots.ToArray() }; Invalidate(GraphLayerKind.Plots); }
        return removed;
    }
    public IReadOnlyList<CartesianPlotObject> CreateFamily(string source, string parameter, IEnumerable<double> values, GraphPresentationMetadata? presentation = null, SymbolTable? symbols = null)
    {
        ObjectDisposedException.ThrowIf(_disposed, this);
        var family = PlotCollection.CreateFamily(source, parameter, values, presentation);
        foreach (var plot in family)
        {
            if (symbols is not null) _plotSymbols[plot.Id] = symbols;
            var prepared = _expressionService.Prepare(PlotCollection.ResolveSource(plot), plot.IndependentVariable, plot.Context ?? new EvaluationContext(EvaluationIntent.Approximate), SymbolsForPlot(plot.Id));
            PlotCollection.SetDependencies(plot.Id, prepared.Dependencies);
        }
        _plots.AddRange(family);
        State = State with { Plots = _plots.ToArray() };
        Invalidate(GraphLayerKind.Plots);
        return family;
    }
    public bool SetPlotVisibility(string id, bool isVisible)
    {
        var index = _plots.FindIndex(plot => plot.Id == id);
        if (index < 0 || !PlotCollection.SetVisibility(id, isVisible)) return false;
        _plots[index] = _plots[index] with { Presentation = (_plots[index].Presentation ?? new()) with { IsVisible = isVisible } };
        State = State with { Plots = _plots.ToArray() };
        Invalidate(GraphLayerKind.Plots);
        return true;
    }
    public bool SetPlotPresentation(string id, GraphPresentationMetadata presentation)
    {
        var index = _plots.FindIndex(plot => plot.Id == id);
        if (index < 0 || !PlotCollection.SetPresentation(id, presentation)) return false;
        _plots[index] = _plots[index] with { Presentation = presentation };
        State = State with { Plots = _plots.ToArray() };
        Invalidate(GraphLayerKind.Plots);
        return true;
    }
    public bool MovePlot(string id, int destinationIndex)
    {
        if (!PlotCollection.Move(id, destinationIndex)) return false;
        var plot = _plots.First(item => item.Id == id); _plots.Remove(plot); _plots.Insert(Math.Clamp(destinationIndex, 0, _plots.Count), plot);
        State = State with { Plots = _plots.ToArray() };
        Invalidate(GraphLayerKind.Plots);
        return true;
    }
    public Task<GraphEvaluationResult> EvaluatePlotAsync(string id, SymbolTable? symbols = null, GraphSamplingProfile? profile = null, CancellationToken cancellationToken = default) => EvaluatePlotAsync(id, symbols, profile, null, cancellationToken);

    public async Task<GraphEvaluationResult> EvaluatePlotAsync(string id, SymbolTable? symbols, GraphSamplingProfile? profile, GraphViewport? samplingViewport, CancellationToken cancellationToken = default)
    {
        ObjectDisposedException.ThrowIf(_disposed, this);
        var plot = _plots.SingleOrDefault(item => item.Id == id) ?? throw new KeyNotFoundException("The graph plot is not registered.");
        var expression = _expressionService.Prepare(PlotCollection.ResolveSource(plot), plot.IndependentVariable, plot.Context ?? new EvaluationContext(EvaluationIntent.Approximate), symbols ?? SymbolsForPlot(plot.Id));
        // Resumes on the caller's context: the page's collections and state are not thread-safe, and the window reads them on its own thread.
        var result = await GetCoordinator(plot.Id).EvaluateAsync(plot, expression, samplingViewport ?? State.Viewport, _expressionService, profile ?? DetailProfile.CartesianSampling(), cancellationToken);
        if (!_plots.Any(registered => ReferenceEquals(registered, plot)))
            return result with { IsCurrent = false, Polyline = null, Diagnostics = [.. result.Diagnostics, new(GraphDiagnosticKind.InsufficientConfidence, "graph.removed-plot-result", "The graph plot was removed before its evaluation completed.")] };
        if (result.IsCurrent && result.Polyline is not null) { _geometry[id] = result.Polyline; Invalidate(GraphLayerKind.Plots); State = State with { Render = ComposeRenderState(result.Diagnostics) }; }
        return result;
    }
    public Task<IReadOnlyList<GraphEvaluationResult>> ReevaluateVisiblePlotsAsync(CancellationToken cancellationToken = default) => ReevaluateVisiblePlotsAsync(null, cancellationToken);

    public async Task<IReadOnlyList<GraphEvaluationResult>> ReevaluateVisiblePlotsAsync(GraphViewport? samplingViewport, CancellationToken cancellationToken = default)
    {
        var plots = _plots.Where(plot => plot.Presentation?.IsVisible != false).ToArray();
        var results = new List<GraphEvaluationResult>(plots.Length);
        foreach (var plot in plots)
        {
            cancellationToken.ThrowIfCancellationRequested();
            results.Add(await EvaluatePlotAsync(plot.Id, null, null, samplingViewport, cancellationToken));
        }
        AdvancedSession?.ReevaluateVisiblePaths(samplingViewport ?? State.Viewport, cancellationToken: cancellationToken);
        if (AdvancedSession is { } session)
        {
            await session.ReevaluateVisibleRelationsAsync(samplingViewport ?? State.Viewport, cancellationToken);
            Invalidate(GraphLayerKind.Plots);
        }
        return results;
    }
    public void BeginInteraction(GraphInteractionMode mode, GraphCoordinate? anchor = null) { Interaction.Begin(mode, anchor); State = State with { InteractionMode = mode }; Invalidate(GraphLayerKind.Interaction); }
    public void CancelInteraction() { Interaction.Cancel(); State = State with { InteractionMode = GraphInteractionMode.Neutral }; Invalidate(GraphLayerKind.Interaction); }
    public void HandleFocusLost() { Interaction.OnFocusLost(); State = State with { InteractionMode = GraphInteractionMode.Neutral }; Invalidate(GraphLayerKind.Interaction); }
    public GraphRenderState ComposeRenderState(IEnumerable<GraphDiagnostic>? diagnostics = null)
    {
        var layers = Enum.GetValues<GraphLayerKind>().Select(kind => new GraphLayer(kind, kind switch { GraphLayerKind.Grid or GraphLayerKind.Axes => State.Viewport.ShowAxes, _ => true }, (int)kind, kind switch
        {
            GraphLayerKind.Plots => _geometry.Values.Cast<object>().Concat(AdvancedSession?.PathSamples.Values.SelectMany(samples => samples).Cast<object>() ?? []).Concat(AdvancedSession?.Contours.Values.SelectMany(contour => contour.Segments).Cast<object>() ?? []).ToArray(),
            GraphLayerKind.Data => (AdvancedSession?.DataLayers.Values.Cast<object>() ?? []).Concat(AdvancedSession?.FitBands.Values.Cast<object>() ?? []).Concat(AdvancedSession?.RegionCells.Values.SelectMany(cells => cells).Cast<object>() ?? []).ToArray(),
            GraphLayerKind.Analysis => (AdvancedSession?.Markers.Values.Cast<object>() ?? []).Concat(_areaOverlays.Values.Cast<object>()).Concat(_asymptoteOverlays.Values.Cast<object>()).ToArray(),
            GraphLayerKind.Trace => TraceCursor.Current is { } trace ? [trace] : [],
            _ => []
        }, _layerRevisions[kind])).OrderBy(layer => layer.ZIndex).ToArray();
        return new(layers, diagnostics?.ToArray() ?? [], _viewportRevision);
    }
    private void Invalidate(params GraphLayerKind[] layers) { foreach (var layer in layers) _layerRevisions[layer]++; State = State with { Render = ComposeRenderState() }; }
    public void Dispose() { if (_disposed) return; _disposed = true; foreach (var coordinator in _coordinators.Values) coordinator.Dispose(); _coordinators.Clear(); _plotSymbols.Clear(); _areaOverlays.Clear(); _asymptoteOverlays.Clear(); AdvancedSession?.Dispose(); }
    private GraphEvaluationCoordinator GetCoordinator(string plotId)
    {
        if (!_coordinators.TryGetValue(plotId, out var coordinator)) _coordinators[plotId] = coordinator = new();
        return coordinator;
    }
}

public sealed record GraphWorkspaceState(GraphViewport Viewport, IReadOnlyList<CartesianPlotObject> Plots, GraphInteractionMode InteractionMode = GraphInteractionMode.Neutral, GraphAdvancedWorkspaceState? Advanced = null, IReadOnlyList<GraphAreaOverlay>? AreaOverlays = null, IReadOnlyList<GraphAsymptoteOverlay>? AsymptoteOverlays = null);
public sealed record GraphAsymptoteOverlay(string SourceId, IReadOnlyList<GraphAsymptoteResult> Results, IReadOnlyList<GraphLineFeature> Lines)
{
    public GraphAsymptoteOverlay Validate()
    {
        if (string.IsNullOrWhiteSpace(SourceId) || Results is null || Lines is null || Results.Count != Lines.Count)
            throw new ArgumentException("An asymptote overlay must retain matching source, result, and line collections.");
        foreach (var result in Results)
            if (string.IsNullOrWhiteSpace(result.Kind) || !double.IsFinite(result.Value) || string.IsNullOrWhiteSpace(result.Provenance) || (result.Slope is { } slope && !double.IsFinite(slope)))
                throw new ArgumentException("An asymptote result is invalid.");
        foreach (var line in Lines) line.Validate();
        return this;
    }
}
public sealed record GraphAsymptoteAnalysis(IReadOnlyList<GraphAsymptoteResult> Results, IReadOnlyList<GraphFeatureMarker> Markers, IReadOnlyList<GraphLineFeature>? Lines = null);
public sealed record GraphCalculusResult(GraphSegment? Segment, double? Slope, string Provenance, bool IsDefined, bool IsVertical = false);

public enum GraphScenarioKind { Linear, Polynomial, Rational, Trigonometric, Piecewise, Implicit, Parametric, Polar, Data, Failure }

public sealed record GraphScenario(GraphScenarioKind Kind, string Source, CartesianOrientation Orientation = CartesianOrientation.YFromX, GraphDomainInterval? Domain = null);
public sealed record GraphScenarioResult(GraphScenarioKind Kind, bool IsSuccess, int GeometryCount, IReadOnlyList<GraphDiagnostic> Diagnostics);

public sealed class GraphScenarioRunner
{
    private readonly GraphPage _page;
    public GraphScenarioRunner(GraphPage page) => _page = page ?? throw new ArgumentNullException(nameof(page));
    public GraphPage Page => _page;
    public void SetViewport(GraphViewport viewport) => _page.SetViewport(viewport);
    public CartesianPlotObject RegisterPlot(string source, CartesianOrientation orientation = CartesianOrientation.YFromX, GraphDomainInterval? domain = null) => _page.AddPlot(source, orientation, domain);
    public Task<GraphEvaluationResult> SampleAsync(string id, CancellationToken cancellationToken = default) => _page.EvaluatePlotAsync(id, cancellationToken: cancellationToken);
    public IReadOnlyList<GraphScenario> SeededScenarios =>
    [
        new(GraphScenarioKind.Linear, "x"), new(GraphScenarioKind.Polynomial, "x^2"), new(GraphScenarioKind.Rational, "1/x"),
        new(GraphScenarioKind.Trigonometric, "sin(x)"), new(GraphScenarioKind.Piecewise, "piecewise(x<0,-x,x)"),
        new(GraphScenarioKind.Implicit, "x^2+y^2=1"), new(GraphScenarioKind.Parametric, "t"), new(GraphScenarioKind.Polar, "1"),
        new(GraphScenarioKind.Data, "data"), new(GraphScenarioKind.Failure, "unsupported(x)")
    ];
    public async Task<GraphScenarioResult> RunAsync(GraphScenario scenario, CancellationToken cancellationToken = default)
    {
        ArgumentNullException.ThrowIfNull(scenario); cancellationToken.ThrowIfCancellationRequested();
        try
        {
            switch (scenario.Kind)
            {
                case GraphScenarioKind.Implicit:
                    var contour = _page.AddImplicitRelation(new($"scenario:{scenario.Kind}", scenario.Source, scenario.Domain ?? new(-10, 10), scenario.Domain ?? new(-10, 10)), 32, cancellationToken); return new(scenario.Kind, contour.Segments.Count > 0, contour.Segments.Count, contour.Diagnostics);
                case GraphScenarioKind.Parametric:
                    _page.AddParametricPlot($"scenario:{scenario.Kind}", scenario.Source, scenario.Source, scenario.Domain ?? new(0, 1)); var parametric = _page.SampleAdvancedPath($"scenario:{scenario.Kind}", cancellationToken: cancellationToken); return new(scenario.Kind, parametric.Any(sample => sample.Coordinate is not null), parametric.Count, parametric.Select(sample => sample.Diagnostic).OfType<GraphDiagnostic>().ToArray());
                case GraphScenarioKind.Polar:
                    _page.AddPolarPlot($"scenario:{scenario.Kind}", scenario.Source, scenario.Domain ?? new(0, Math.PI * 2)); var polar = _page.SampleAdvancedPath($"scenario:{scenario.Kind}", cancellationToken: cancellationToken); return new(scenario.Kind, polar.Any(sample => sample.Coordinate is not null), polar.Count, polar.Select(sample => sample.Diagnostic).OfType<GraphDiagnostic>().ToArray());
                case GraphScenarioKind.Data:
                    _page.AdvancedSession!.LinkDataset(new("scenario-data", [(0d, 0d, "0"), (1d, 1d, "1")])); return new(scenario.Kind, true, 2, []);
                case GraphScenarioKind.Failure:
                    try { var failurePlot = _page.AddPlot(scenario.Source, scenario.Orientation, scenario.Domain); var failureResult = await _page.EvaluatePlotAsync(failurePlot.Id, cancellationToken: cancellationToken); return new(scenario.Kind, !failureResult.IsCurrent || failureResult.Polyline is null, failureResult.Polyline?.Points.Count ?? 0, failureResult.Diagnostics); } catch (ArgumentException error) { return new(scenario.Kind, true, 0, [new(GraphDiagnosticKind.EvaluationFailure, "graph.failure-scenario", error.Message)]); }
                default:
                    var plot = _page.AddPlot(scenario.Source, scenario.Orientation, scenario.Domain); var result = await _page.EvaluatePlotAsync(plot.Id, cancellationToken: cancellationToken); return new(scenario.Kind, result.IsCurrent && result.Polyline is { Points.Count: > 0 }, result.Polyline?.Points.Count ?? 0, result.Diagnostics);
            }
        }
        catch (OperationCanceledException) { throw; }
        catch (Exception error) { return new(scenario.Kind, false, 0, [new(GraphDiagnosticKind.EvaluationFailure, "graph.scenario-failed", error.Message)]); }
    }
    public GraphCoordinate Inspect(string id, double parameter)
    {
        var geometry = _page.Geometry.TryGetValue(id, out var polyline) ? polyline : throw new InvalidOperationException("The plot has not been sampled.");
        var plot = _page.State.Plots.SingleOrDefault(candidate => candidate.Id == id);
        return geometry.Points.OrderBy(point => Math.Abs((plot?.Orientation == CartesianOrientation.XFromY ? point.Y : point.X) - parameter)).FirstOrDefault();
    }
}
