using VoltaMathEngine.Application;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Ui;

namespace VoltaMathEngine.Graphing;

public sealed partial class GraphPage
{
    public void DefineParameter(GraphParameterDefinition definition) => RequireAdvancedSession().DefineParameter(definition);
    public async Task<IReadOnlyList<GraphEvaluationResult>> SetParameterAsync(string name, double value, CancellationToken cancellationToken = default)
    {
        var session = RequireAdvancedSession();
        session.SetParameter(name, value);
        var affected = PlotCollection.AffectedBy(name).Select(plot => plot.Id).ToHashSet(StringComparer.Ordinal);
        foreach (var plotId in affected) { GetCoordinator(plotId).Cancel(); InvalidateDependency(plotId); }
        if (affected.Count > 0) Invalidate(GraphLayerKind.Plots, GraphLayerKind.Analysis);
        var results = new List<GraphEvaluationResult>(affected.Count);
        foreach (var plotId in _plots.Where(plot => affected.Contains(plot.Id)).Select(plot => plot.Id))
        {
            cancellationToken.ThrowIfCancellationRequested();
            // On the caller's context, like the plot evaluation itself: the paths and layers below are not thread-safe.
            results.Add(await EvaluatePlotAsync(plotId, cancellationToken: cancellationToken));
        }
        var affectedPaths = session.PathsAffectedBy(name).Where(session.PathSamples.ContainsKey).ToArray();
        foreach (var pathId in affectedPaths) session.InvalidateDependency(pathId);
        session.ReevaluatePathsForParameter(name, State.Viewport, cancellationToken);
        if (session.Paths.Keys.Any(pathId => session.PathSamples.ContainsKey(pathId))) Invalidate(GraphLayerKind.Plots);
        return results;
    }
    public ParametricCurveObject AddParametricPlot(string id, string xSource, string ySource, GraphDomainInterval domain, GraphPresentationMetadata? presentation = null, EvaluationContext? context = null, SymbolTable? symbols = null) { var path = RequireAdvancedSession().AddParametric(id, xSource, ySource, domain, presentation, context, symbols); Invalidate(GraphLayerKind.Plots); return path; }
    public (OdeCurveObject Curve, string? Note) AddOdeCurve(string id, string source, GraphPresentationMetadata? presentation = null) { var added = RequireAdvancedSession().AddOdeCurve(id, source, presentation); Invalidate(GraphLayerKind.Plots); return added; }
    public bool RemoveParametricPlot(string id) { var removed = RequireAdvancedSession().RemovePath(id); if (removed) Invalidate(GraphLayerKind.Plots); return removed; }
    public PolarCurveObject AddPolarPlot(string id, string radiusSource, GraphDomainInterval domain, GraphPresentationMetadata? presentation = null, EvaluationContext? context = null, SymbolTable? symbols = null) { var path = RequireAdvancedSession().AddPolar(id, radiusSource, domain, presentation, context, symbols); Invalidate(GraphLayerKind.Plots); return path; }
    public IReadOnlyList<GraphPathSample> SampleAdvancedPath(string id, int count = 256, CancellationToken cancellationToken = default) => RequireAdvancedSession().SamplePath(id, count, cancellationToken);
    public IReadOnlyList<GraphPathSample> SampleAdvancedPathAdaptive(string id, GraphPathSamplingProfile? profile = null, CancellationToken cancellationToken = default) => RequireAdvancedSession().SamplePathAdaptive(id, State.Viewport, profile, cancellationToken);
    public GraphContour AddImplicitRelation(ImplicitRelationPlotObject relation, int? resolution = null, CancellationToken cancellationToken = default) { var contour = RequireAdvancedSession().AddImplicit(relation, resolution, cancellationToken); Invalidate(GraphLayerKind.Plots); return contour; }
    public async Task<GraphContour> AddImplicitRelationAsync(ImplicitRelationPlotObject relation, int? resolution = null, CancellationToken cancellationToken = default)
    {
        ObjectDisposedException.ThrowIf(_disposed, this);
        var contour = await RequireAdvancedSession().AddImplicitAsync(relation, resolution, cancellationToken);
        Invalidate(GraphLayerKind.Plots);
        return contour;
    }
    public bool RemoveImplicitRelation(string id) { var removed = RequireAdvancedSession().RemoveImplicit(id); if (removed) Invalidate(GraphLayerKind.Plots); return removed; }
    public ConicFeatureOverlay AnalyzeConic(string relationId)
    {
        var overlay = RequireAdvancedSession().AnalyzeConic(relationId);
        Invalidate(GraphLayerKind.Analysis);
        return overlay;
    }
    public IReadOnlyList<GraphCoordinate> AddRegion(GraphRegion region, int resolution = 64, CancellationToken cancellationToken = default)
    {
        var samples = RequireAdvancedSession().AddRegion(region, resolution, cancellationToken);
        Invalidate(GraphLayerKind.Data);
        return samples;
    }
    public bool RemoveRegion(string id) { var removed = RequireAdvancedSession().RemoveRegion(id); if (removed) Invalidate(GraphLayerKind.Data); return removed; }
    public bool SetPathPresentation(string id, GraphPresentationMetadata presentation)
    {
        var changed = RequireAdvancedSession().SetPathPresentation(id, presentation);
        if (changed) Invalidate(GraphLayerKind.Plots);
        return changed;
    }
    public bool SetRelationPresentation(string id, GraphPresentationMetadata presentation)
    {
        var changed = RequireAdvancedSession().SetRelationPresentation(id, presentation);
        if (changed) Invalidate(GraphLayerKind.Plots);
        return changed;
    }
    public bool SetRegionPresentation(string id, GraphPresentationMetadata presentation)
    {
        var changed = RequireAdvancedSession().SetRegionPresentation(id, presentation);
        if (changed) Invalidate(GraphLayerKind.Data);
        return changed;
    }
    public bool SetModelPresentation(string id, GraphPresentationMetadata presentation)
    {
        var changed = RequireAdvancedSession().SetModelPresentation(id, presentation);
        if (changed)
        {
            var index = _plots.FindIndex(plot => plot.Id == id);
            if (index >= 0) { _plots[index] = _plots[index] with { Presentation = presentation }; State = State with { Plots = _plots.ToArray() }; }
            Invalidate(GraphLayerKind.Data, GraphLayerKind.Plots);
        }
        return changed;
    }
    public GraphDataLayer LinkDataset(GraphDataset dataset, string xRole = "x", string yRole = "y", GraphPresentationMetadata? presentation = null)
    {
        var layer = RequireAdvancedSession().LinkDataset(dataset, xRole, yRole, presentation);
        Invalidate(GraphLayerKind.Data, GraphLayerKind.Trace);
        return layer;
    }
    public bool SetDataLayerPresentation(string id, GraphPresentationMetadata presentation)
    {
        var changed = RequireAdvancedSession().SetDataLayerPresentation(id, presentation) || RequireAdvancedSession().SetDataLayerPresentation($"data:{id}", presentation);
        if (changed) Invalidate(GraphLayerKind.Data, GraphLayerKind.Trace);
        return changed;
    }
    public GraphInvalidationResult UpdateDataset(GraphDataset dataset)
    {
        var session = RequireAdvancedSession();
        var staleModelIds = session.Models.Values.Where(model => model.DatasetId.Equals(dataset.Id, StringComparison.Ordinal)).Select(model => model.Id).ToHashSet(StringComparer.Ordinal);
        var result = session.UpdateDataset(dataset);
        foreach (var modelId in staleModelIds.Where(id => _plots.Any(plot => plot.Id == id))) RemovePlot(modelId);
        Invalidate(GraphLayerKind.Data, GraphLayerKind.Analysis, GraphLayerKind.Trace);
        return result;
    }
    /// <summary>Takes a dataset off the graph together with the models fitted to it and the curves drawn for them.</summary>
    public bool UnlinkDataset(string datasetId)
    {
        if (RequireAdvancedSession().UnlinkDataset(datasetId) is not { } modelIds) return false;
        foreach (var modelId in modelIds) RemovePlot(modelId);
        Invalidate(GraphLayerKind.Data, GraphLayerKind.Analysis, GraphLayerKind.Trace);
        return true;
    }
    /// <summary>Takes one fitted model and its curve off the graph, leaving its dataset in place.</summary>
    public bool RemoveModel(string id)
    {
        if (!RequireAdvancedSession().RemoveModel(id)) return false;
        RemovePlot(id);
        Invalidate(GraphLayerKind.Data, GraphLayerKind.Analysis);
        return true;
    }
    public void LinkRegression(RegressionOverlay model)
    {
        var session = RequireAdvancedSession(); session.LinkRegression(model);
        if (_plots.All(plot => plot.Id != model.Id)) AddPlot(model.Equation, domain: model.Domain, presentation: model.Presentation ?? new(), symbols: CreateModelSymbols(model), plotId: model.Id);
        Invalidate(GraphLayerKind.Data);
    }
    public RegressionOverlay LinkRegression(GraphRegressionModelContract model, string? overlayId = null, GraphPresentationMetadata? presentation = null)
    {
        var session = RequireAdvancedSession();
        var overlay = session.LinkRegression(model, overlayId, presentation);
        if (_plots.All(plot => plot.Id != overlay.Id)) AddPlot(overlay.Equation, domain: overlay.Domain, presentation: overlay.Presentation ?? new(), symbols: CreateModelSymbols(overlay), plotId: overlay.Id);
        Invalidate(GraphLayerKind.Data);
        return overlay;
    }
    public FitBandOverlay LinkFitBand(FitBandOverlay band)
    {
        var linked = RequireAdvancedSession().LinkFitBand(band);
        Invalidate(GraphLayerKind.Data);
        return linked;
    }
    public bool SetFitBandPresentation(string bandId, GraphPresentationMetadata presentation)
    {
        var changed = RequireAdvancedSession().SetFitBandPresentation(bandId, presentation);
        if (changed) Invalidate(GraphLayerKind.Data);
        return changed;
    }
    public ModelComparison CompareModels(string comparisonId, string datasetId, IEnumerable<string> modelIds)
    {
        var comparison = RequireAdvancedSession().CompareModels(comparisonId, datasetId, modelIds);
        Invalidate(GraphLayerKind.Data);
        return comparison;
    }
    public GraphSelection SelectDatasetRows(GraphDataset dataset, IEnumerable<string> rowIds)
    {
        var session = RequireAdvancedSession();
        if (!session.Datasets.TryGetValue(dataset.Id, out var current) || !DatasetsMatch(current, dataset)) throw new InvalidOperationException("The dataset selection is stale or is not linked to this graph.");
        return session.OverlayBridge.ToStatisticsSelection(current, rowIds);
    }
    public GraphSelection SelectRegressionForStatistics(RegressionOverlay model)
    {
        var session = RequireAdvancedSession();
        if (!session.Models.TryGetValue(model.Id, out var current) || !ModelsMatch(current, model)) throw new InvalidOperationException("The regression selection is stale or is not linked to this graph.");
        return session.OverlayBridge.ToStatisticsSelection(current);
    }
    public GraphStatisticsHandoff HandoffResiduals(RegressionOverlay model)
    {
        var session = RequireAdvancedSession();
        if (!session.Models.TryGetValue(model.Id, out var current) || !ModelsMatch(current, model)) throw new InvalidOperationException("The regression selection is stale or is not linked to this graph.");
        var handoff = session.OverlayBridge.ToResidualStatistics(current);
        if (!session.Datasets.TryGetValue(current.DatasetId, out var dataset)) throw new InvalidOperationException("The regression dataset is not linked to this graph.");
        return handoff.Validate(dataset);
    }
    public RegressionModelInspection InspectRegression(RegressionOverlay model, Exactness exactness = Exactness.Approximate)
    {
        var session = RequireAdvancedSession();
        if (!session.Models.TryGetValue(model.Id, out var current) || !ModelsMatch(current, model)) throw new InvalidOperationException("The regression selection is stale or is not linked to this graph.");
        return session.OverlayBridge.InspectModel(current, exactness);
    }
    public IReadOnlyList<GraphCoordinate> SampleRegressionOverlay(string modelId, int count = 256)
    {
        if (count < 2) throw new ArgumentOutOfRangeException(nameof(count));
        var session = RequireAdvancedSession();
        if (!session.Models.TryGetValue(modelId, out var model)) throw new KeyNotFoundException("The regression overlay is not linked.");
        var symbols = new SymbolTable();
        foreach (var parameter in model.Parameters)
            symbols.Define(new(parameter.Key, SymbolEntryKind.Variable, null, NumericValue.Approximate(parameter.Value), "regression-parameter", new HashSet<string>()));
        var prepared = _expressionService.Prepare(model.Equation, "x", new EvaluationContext(EvaluationIntent.Approximate), symbols);
        if (!prepared.IsSuccess) return [];
        var points = new List<GraphCoordinate>(count);
        for (var index = 0; index < count; index++)
        {
            var x = model.Domain.Minimum + (model.Domain.Maximum - model.Domain.Minimum) * index / (count - 1);
            var sample = _expressionService.Evaluate(prepared, x);
            if (sample.Coordinate is { } coordinate && coordinate.IsFinite) points.Add(new(x, coordinate.Y));
        }
        return points;
    }
    public IReadOnlyList<GraphLegendEntry> Legend()
    {
        var entries = _plots.Select((plot, index) => new GraphLegendEntry(plot.Id, plot.Presentation?.Label ?? plot.Source, plot.Presentation?.IsVisible ?? true, index, plot.Presentation ?? new())).ToList();
        var advanced = RequireAdvancedSession().Legend();
        var offset = entries.Count;
        var identities = entries.Select(entry => entry.ObjectId).ToHashSet(StringComparer.Ordinal);
        entries.AddRange(advanced.Where(entry => identities.Add(entry.ObjectId)).Select((entry, index) => entry with { Order = offset + index }));
        return entries;
    }
    public IReadOnlyList<string> PlotRenderOrder() => _plots
        .Select((plot, index) => (plot, index))
        .OrderBy(item => item.plot.Presentation?.ZIndex ?? 0)
        .ThenBy(item => item.index)
        .Select(item => item.plot.Id)
        .ToArray();
    public RegionInspection InspectRegion(GraphRegion region, GraphCoordinate coordinate) => RequireAdvancedSession().Regions.Inspect(region, coordinate);
    public GraphTraceResult TraceNearest(GraphScreenPoint screenPoint, GraphProjection projection, IEnumerable<GraphTraceTarget>? targets = null)
    {
        var result = TraceCursor.SelectNearest(screenPoint, projection, targets ?? TraceTargets);
        LastInspection = CoordinateInspector.Inspect(result);
        Invalidate(GraphLayerKind.Trace);
        return result;
    }
    /// <summary>
    /// Selects an analysis marker (an intersection, root or extremum) when the pointer is within the
    /// threshold of one, and otherwise the nearest point on a plotted curve. Markers need this because
    /// they sit on curves that are already selectable, so the curve always won the nearest-point test
    /// and a marker could never be picked however close the pointer was.
    /// </summary>
    public GraphTraceResult TraceNearestOrFeature(GraphScreenPoint screenPoint, GraphProjection projection, double featureThresholdPixels = 14, IEnumerable<GraphTraceTarget>? targets = null)
    {
        if (AdvancedSession is { } session)
        {
            GraphFeatureMarker? nearest = null;
            var nearestDistance = double.MaxValue;
            foreach (var marker in session.Markers.Values)
            {
                if (!marker.Coordinate.IsFinite) continue;
                var markerScreen = projection.ToScreen(marker.Coordinate);
                if (!markerScreen.IsFinite) continue;
                var distance = Math.Sqrt(Math.Pow(markerScreen.X - screenPoint.X, 2) + Math.Pow(markerScreen.Y - screenPoint.Y, 2));
                if (distance <= featureThresholdPixels && distance < nearestDistance) { nearest = marker; nearestDistance = distance; }
            }
            if (nearest is not null) return SnapToFeature(screenPoint, projection, nearest.SourceId, nearest.Kind, session.Markers.Values.Where(marker => marker.Id == nearest.Id));
        }
        return TraceNearest(screenPoint, projection, targets);
    }
    public GraphTraceResult SnapToIntegerCoordinate(GraphScreenPoint screenPoint, GraphProjection projection, IEnumerable<GraphTraceTarget>? targets = null)
    {
        var trace = TraceCursor.SelectNearest(screenPoint, projection, targets ?? TraceTargets);
        var plot = _plots.SingleOrDefault(item => item.Id == trace.ObjectId);
        if (plot is null) return trace;
        var naturalParameter = plot.Orientation == CartesianOrientation.YFromX ? trace.Coordinate.X : trace.Coordinate.Y;
        var snappedParameter = Math.Round(naturalParameter, MidpointRounding.AwayFromZero);
        if (!double.IsFinite(snappedParameter) || plot.Domain is { } domain && !domain.Contains(snappedParameter)) return trace;
        var prepared = _expressionService.Prepare(plot.Source, plot.IndependentVariable, plot.Context ?? new EvaluationContext(EvaluationIntent.Approximate), SymbolsForPlot(plot.Id));
        var sample = _expressionService.Evaluate(prepared, snappedParameter);
        if (sample.Coordinate is not { } coordinate || !coordinate.IsFinite) return trace;
        var snapped = trace with { Coordinate = coordinate, Parameter = snappedParameter, Provenance = $"{trace.Provenance}:integer-snap" };
        LastInspection = CoordinateInspector.Inspect(snapped);
        Invalidate(GraphLayerKind.Trace);
        return snapped;
    }
    public void ClearInspection()
    {
        if (LastInspection is null) return;
        LastInspection = null;
        Invalidate(GraphLayerKind.Trace);
    }
    public GraphTraceResult CycleTrace(GraphScreenPoint screenPoint, GraphProjection projection)
    {
        var targets = TraceTargets;
        foreach (var target in targets) TraceCatalog.Register(target);
        var result = TraceCatalog.Cycle(screenPoint, projection);
        LastInspection = CoordinateInspector.Inspect(result);
        Invalidate(GraphLayerKind.Trace);
        return result;
    }
    public GraphTraceResult SnapToFeature(GraphScreenPoint screenPoint, GraphProjection projection, string objectId, string source, IEnumerable<GraphFeatureMarker>? markers = null)
    {
        var result = RequireAdvancedSession().Snap.Snap(screenPoint, projection, objectId, source, markers ?? RequireAdvancedSession().Markers.Values);
        LastInspection = CoordinateInspector.Inspect(result);
        Invalidate(GraphLayerKind.Trace);
        return result;
    }
    public GraphMathHandoff HandoffTrace(GraphTraceResult trace, Exactness exactness = Exactness.Approximate, string? parameterName = null) => RequireAdvancedSession().Handoff.ToCalculator(trace, exactness, parameterName);
    public IReadOnlyList<GraphFeatureMarker> AnalyzeRoots(string sourceId, Func<double, double> function, GraphAnalysisScope scope) => RegisterAnalysisMarkers(WithScope(Analysis.Roots(sourceId, function, scope), scope));
    public IReadOnlyList<GraphFeatureMarker> AnalyzeExtrema(string sourceId, Func<double, double> function, GraphAnalysisScope scope) => RegisterAnalysisMarkers(WithScope(Analysis.Extrema(sourceId, function, scope), scope));
    public IReadOnlyList<GraphFeatureMarker> AnalyzeIntersections(string leftId, Func<double, double> left, string rightId, Func<double, double> right, GraphAnalysisScope scope) => RegisterAnalysisMarkers(WithScope(Analysis.Intersections(leftId, left, rightId, right, scope), scope));
    public IReadOnlyList<GraphFeatureMarker> AnalyzeRoots(string plotId, GraphAnalysisScope scope)
    {
        var plot = RequirePlot(plotId);
        var markers = new List<GraphFeatureMarker>();
        foreach (var plotScope in IntersectPlotScopes(plot, scope))
        {
            var scopedMarkers = _exactRoots.TryFindRoots(PlotCollection.ResolveSource(plot), plot.IndependentVariable, plotScope.EffectiveInterval, out var exactRoots)
                ? exactRoots.Select((root, index) => new GraphFeatureMarker($"root-{plotId}-{index}", new(root.X, 0), "root", plotId, root.Provenance, root.IsExact, root.Multiplicity)).ToArray()
                : Analysis.Roots(plotId, CreatePlotFunction(plot), plotScope).ToArray();
            markers.AddRange(scopedMarkers.Select(marker => marker with
            {
                Coordinate = plot.Orientation == CartesianOrientation.YFromX ? marker.Coordinate : new(0, marker.Coordinate.X),
                Scope = plotScope
            }));
        }
        return RegisterAnalysisMarkers(markers);
    }
    public IReadOnlyList<GraphFeatureMarker> AnalyzeIntercepts(string plotId, GraphAnalysisScope scope)
    {
        var plot = RequirePlot(plotId);
        var roots = AnalyzeRoots(plotId, scope);
        var markers = plot.Orientation == CartesianOrientation.YFromX
            ? roots.Select(marker => marker with { Id = $"x-intercept-{plotId}-{marker.Id}", Kind = "x-intercept" }).ToList()
            : roots.Select(marker => marker with { Id = $"y-intercept-{plotId}-{marker.Id}", Kind = "y-intercept" }).ToList();
        var zeroScope = IntersectPlotScopes(plot, scope).FirstOrDefault(plotScope => plotScope.EffectiveInterval.Contains(0));
        if (zeroScope is not null)
        {
            var value = CreatePlotFunction(plot)(0);
            if (double.IsFinite(value))
            {
                var coordinate = plot.Orientation == CartesianOrientation.YFromX ? new GraphCoordinate(0, value) : new GraphCoordinate(value, 0);
                var axis = plot.Orientation == CartesianOrientation.YFromX ? "y" : "x";
                markers.Add(new GraphFeatureMarker($"{axis}-intercept-{plotId}", coordinate, $"{axis}-intercept", plotId, $"intercept:{axis}:{plotId}", IsExact: true, Scope: zeroScope));
            }
        }
        return RegisterAnalysisMarkers(markers);
    }
    public IReadOnlyList<GraphFeatureMarker> AnalyzeVisibleFeatures(string plotId)
    {
        var scope = VisibleAnalysisScope;
        var markers = AnalyzeRoots(plotId, scope)
            .Concat(AnalyzeExtrema(plotId, scope))
            .Concat(AnalyzeIntercepts(plotId, scope))
            .GroupBy(marker => $"{marker.Kind}:{marker.Coordinate.X:G12}:{marker.Coordinate.Y:G12}", StringComparer.Ordinal)
            .Select(group => group.First())
            .ToArray();
        return markers;
    }
    public IReadOnlyList<GraphFeatureMarker> AnalyzeExtrema(string plotId, GraphAnalysisScope scope)
    {
        var plot = RequirePlot(plotId);
        var markers = IntersectPlotScopes(plot, scope).SelectMany(plotScope => Analysis.Extrema(plotId, CreatePlotFunction(plot), plotScope).Select(marker => marker with
        {
            Coordinate = plot.Orientation == CartesianOrientation.YFromX ? marker.Coordinate : new(marker.Coordinate.Y, marker.Coordinate.X),
            Scope = plotScope
        })).ToArray();
        return RegisterAnalysisMarkers(markers);
    }
    public IReadOnlyList<GraphFeatureMarker> AnalyzeIntersections(string leftPlotId, string rightPlotId, GraphAnalysisScope scope)
    {
        if (!_plots.Any(plot => plot.Id == leftPlotId))
        {
            var advancedSession = RequireAdvancedSession();
            if (!advancedSession.PathSamples.TryGetValue(leftPlotId, out var leftPathSamples)) throw new KeyNotFoundException("The first intersection object is not a sampled Cartesian plot or graph path.");
            var leftPath = ToPathPolyline(leftPathSamples);
            if (_plots.Any(plot => plot.Id == rightPlotId))
            {
                if (!_geometry.TryGetValue(rightPlotId, out var rightGeometry)) throw new InvalidOperationException("The Cartesian plot must be sampled before intersecting a graph path.");
                return AnalyzePolylineIntersections(leftPlotId, leftPath, rightPlotId, rightGeometry, scope);
            }
            if (advancedSession.PathSamples.TryGetValue(rightPlotId, out var rightPathSamplesFromFirstBranch)) return AnalyzePolylineIntersections(leftPlotId, leftPath, rightPlotId, ToPathPolyline(rightPathSamplesFromFirstBranch), scope);
            if (advancedSession.Contours.TryGetValue(rightPlotId, out var rightContourFromFirstBranch)) return AnalyzePolylineIntersections(leftPlotId, leftPath, rightPlotId, new GraphPolyline(rightContourFromFirstBranch.Segments.SelectMany(segment => new[] { segment.Start, segment.End }).ToArray(), [], rightContourFromFirstBranch.Segments.Select(segment => (IReadOnlyList<GraphCoordinate>)[segment.Start, segment.End]).ToArray()), scope);
            throw new KeyNotFoundException("The second intersection object is not a registered graph object.");
        }
        var leftPlot = RequirePlot(leftPlotId);
        if (_plots.Any(plot => plot.Id == rightPlotId))
        {
            var rightPlot = RequirePlot(rightPlotId);
            if (leftPlot.Orientation != rightPlot.Orientation) throw new ArgumentException("Intersection analysis requires plots with the same natural parameter orientation.");
            var markers = IntersectPlotScopes(leftPlot, scope).SelectMany(leftScope => IntersectPlotScopes(rightPlot, scope)
                .Select(rightScope => IntersectScopes(leftScope, rightScope))
                .Where(commonScope => commonScope is not null)
                .SelectMany(commonScope => Analysis.Intersections(leftPlotId, CreatePlotFunction(leftPlot), rightPlotId, CreatePlotFunction(rightPlot), commonScope!)))
                .ToArray();
            if (leftPlot.Orientation == CartesianOrientation.XFromY) markers = markers.Select(marker => marker with { Coordinate = new(marker.Coordinate.Y, marker.Coordinate.X) }).ToArray();
            return RegisterAnalysisMarkers(markers);
        }
        var session = RequireAdvancedSession();
        if (session.PathSamples.TryGetValue(rightPlotId, out var rightPathSamples))
        {
            if (!_geometry.TryGetValue(leftPlotId, out var leftGeometry)) throw new InvalidOperationException("The Cartesian plot must be sampled before intersecting a graph path.");
            return AnalyzePolylineIntersections(leftPlotId, leftGeometry, rightPlotId, ToPathPolyline(rightPathSamples), scope);
        }
        if (!session.Contours.TryGetValue(rightPlotId, out var contour)) throw new KeyNotFoundException("The second intersection object is not a registered plot or implicit relation.");
        var contourSegments = contour.Segments.Select(segment => (IReadOnlyList<GraphCoordinate>)[segment.Start, segment.End]).ToArray();
        var contourPolyline = new GraphPolyline(contourSegments.SelectMany(segment => segment).ToArray(), [], contourSegments);
        if (!_geometry.TryGetValue(leftPlotId, out var geometry)) throw new InvalidOperationException("The explicit plot must be sampled before intersecting an implicit relation.");
        return RegisterAnalysisMarkers(WithScope(Analysis.Intersections(leftPlotId, geometry, rightPlotId, contourPolyline, scope), scope));
    }
    private IReadOnlyList<GraphFeatureMarker> AnalyzePolylineIntersections(string leftId, GraphPolyline left, string rightId, GraphPolyline right, GraphAnalysisScope scope) => RegisterAnalysisMarkers(WithScope(Analysis.Intersections(leftId, left, rightId, right, scope), scope));
    public IReadOnlyList<GraphFeatureMarker> AnalyzePathIntersections(string leftPathId, string rightPathId, GraphAnalysisScope scope)
    {
        var session = RequireAdvancedSession();
        if (!session.PathSamples.TryGetValue(leftPathId, out var leftSamples) || !session.PathSamples.TryGetValue(rightPathId, out var rightSamples)) throw new InvalidOperationException("Both paths must be sampled before intersection analysis.");
        var left = ToPathPolyline(leftSamples);
        var right = ToPathPolyline(rightSamples);
        return AnalyzePolylineIntersections(leftPathId, left, rightPathId, right, scope);
    }
    private static GraphPolyline ToPathPolyline(IReadOnlyList<GraphPathSample> samples)
    {
        var segments = new List<IReadOnlyList<GraphCoordinate>>();
        var current = new List<GraphCoordinate>();
        foreach (var sample in samples)
        {
            if (sample.Coordinate is not { } coordinate || !coordinate.IsFinite || sample.IsSegmentBreak)
            {
                if (current.Count > 0) { segments.Add(current.ToArray()); current.Clear(); }
                continue;
            }
            current.Add(coordinate);
        }
        if (current.Count > 0) segments.Add(current.ToArray());
        return new(segments.SelectMany(segment => segment).ToArray(), [], segments);
    }
    private static IReadOnlySet<int> SegmentBreakIndices(IReadOnlyList<IReadOnlyList<GraphCoordinate>> segments)
    {
        var breaks = new HashSet<int>();
        var offset = 0;
        foreach (var segment in segments)
        {
            if (offset > 0 && segment.Count > 0) breaks.Add(offset);
            offset += segment.Count;
        }
        return breaks;
    }
    public IReadOnlyList<GraphFeatureMarker> AnalyzePolylineRoots(string sourceId, GraphPolyline polyline, GraphAnalysisScope scope) => RegisterAnalysisMarkers(WithScope(Analysis.Roots(sourceId, polyline, scope), scope));
    public GraphAsymptoteAnalysis AnalyzeAsymptotes(string sourceId, Func<double, double> function, GraphAnalysisScope scope)
    {
        scope.Validate();
        var numerical = new GraphNumericalAnalysisService();
        var results = numerical.FindHorizontalAsymptotes(function, scope.EffectiveInterval).Concat(numerical.FindVerticalAsymptotes(function, scope.EffectiveInterval)).Concat(numerical.FindObliqueAsymptotes(function, scope.EffectiveInterval)).ToArray();
        var markers = results.Select((result, index) => new GraphFeatureMarker($"asymptote-{sourceId}-{index}", result.Kind.StartsWith("vertical", StringComparison.Ordinal) ? new(result.Value, 0) : new(0, result.Value), result.Verified ? "asymptote" : "asymptote-candidate", sourceId, result.Provenance, result.Verified, Scope: scope)).ToArray();
        var lines = results.Select(result => result.Kind.StartsWith("vertical", StringComparison.Ordinal)
            ? new GraphLineFeature(new(result.Value, 0), new(0, 1), result.Verified ? "asymptote" : "asymptote-candidate", result.Provenance)
            : new GraphLineFeature(new(0, result.Value), new(1, result.Slope ?? 0), result.Verified ? "asymptote" : "asymptote-candidate", result.Provenance)).ToArray();
        _asymptoteOverlays[sourceId] = new(sourceId, results, lines);
        RegisterAnalysisMarkers(markers);
        return new(results, markers, lines);
    }
    public GraphLimitResult AnalyzeLimit(string sourceId, Func<double, double> function, double point, GraphLimitDirection direction = GraphLimitDirection.TwoSided)
    {
        var result = new GraphNumericalAnalysisService().EstimateLimit(function, point, direction);
        if (result.Exists && result.Value is { } value && double.IsFinite(value)) RegisterAnalysisMarkers([new GraphFeatureMarker($"limit-{sourceId}-{point:G17}", new(point, value), "limit", sourceId, result.Provenance)]);
        return result;
    }
    public IReadOnlyList<DiscontinuityMarker> AnalyzeDiscontinuities(string sourceId, GraphPolyline polyline, GraphAnalysisScope scope)
    {
        scope.Validate(); var results = Analysis.Discontinuities(sourceId, polyline, scope); RegisterAnalysisMarkers(results.Select(item => item.Marker).ToArray()); return results;
    }
    public IReadOnlyList<DiscontinuityMarker> AnalyzeDiscontinuities(string plotId, GraphAnalysisScope scope)
    {
        scope.Validate();
        var plot = RequirePlot(plotId);
        if (plot.Orientation != CartesianOrientation.YFromX) throw new ArgumentException("Function discontinuity analysis requires a y=f(x) plot.", nameof(plotId));
        if (!_geometry.TryGetValue(plotId, out var geometry)) throw new InvalidOperationException("The plot must be sampled before discontinuity analysis.");

        var function = CreatePlotFunction(plot);
        var numerical = new GraphNumericalAnalysisService();
        var results = new List<DiscontinuityMarker>();

        // The breaks come from the exact analysis of the formula (the one graphpoint and derivgraph use): singular points and the zeros inside
        // every |u| and sign(u), each classified from its one-sided limits. A gap between rendered samples is never evidence of a break.
        var exactComplete = false;
        try
        {
            var parsed = new Parsing.MathExpressionParser().Parse(PlotCollection.ResolveSource(plot));
            if (parsed.IsSuccess && parsed.Expression is { } formula)
            {
                var (breaks, complete) = VoltaMathEngine.Graphing.Analysis.GraphAnalysisOperations.FunctionBreaks(formula, plot.IndependentVariable);
                exactComplete = complete;
                foreach (var point in breaks.Where(b => double.IsFinite(b.At) && scope.EffectiveInterval.Contains(b.At)))
                {
                    var kind = point.Kind switch
                    {
                        "infinite" => DiscontinuityKind.Infinite,
                        "jump" => DiscontinuityKind.Jump,
                        "removable" => DiscontinuityKind.Hole,
                        "oscillatory" => DiscontinuityKind.Oscillatory,
                        "endpoint" => DiscontinuityKind.Endpoint,
                        _ => DiscontinuityKind.Unresolved,
                    };
                    // The one-sided limits only place the marker vertically; the class above is the exact one.
                    var step = Math.Max(1e-8, 1e-6 * Math.Max(1, Math.Abs(point.At)));
                    var left = numerical.EstimateLimit(function, point.At, GraphLimitDirection.Left, step);
                    var right = numerical.EstimateLimit(function, point.At, GraphLimitDirection.Right, step);
                    double? leftLimit = left.Value is { } lv && double.IsFinite(lv) ? lv : null;
                    double? rightLimit = right.Value is { } rv && double.IsFinite(rv) ? rv : null;
                    var exact = kind != DiscontinuityKind.Unresolved;
                    var marker = new GraphFeatureMarker($"discontinuity-{plotId}-{point.At:G17}", new(point.At, leftLimit ?? rightLimit ?? 0), "discontinuity", plotId,
                        $"discontinuity:{kind}:{point.At:G17}:{(exact ? "exact" : "unresolved")}", IsExact: exact, Classification: kind.ToString());
                    results.Add(new(marker, kind, leftLimit, rightLimit));
                }
            }
        }
        catch (Exception exception) when (exception is VoltaMathEngine.Graphing.Analysis.GraphAnalysisRefusal or ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException or InvalidCastException)
        {
            exactComplete = false;
        }
        if (exactComplete)
        {
            RegisterAnalysisMarkers(results.Select(item => item.Marker).ToArray());
            return results;
        }

        // The exact search was not complete: gaps between samples are only candidates, each tested with one-sided limit estimates, labelled
        // numerical, and kept only where the exact analysis has not already placed a marker.
        var candidates = geometry.ContinuousSegments.Zip(geometry.ContinuousSegments.Skip(1))
            .Select(pair => (left: pair.First[^1], right: pair.Second[0]))
            .Where(pair => pair.left.IsFinite && pair.right.IsFinite && pair.left.X < pair.right.X && scope.EffectiveInterval.Contains((pair.left.X + pair.right.X) / 2))
            .Select(pair => (point: (pair.left.X + pair.right.X) / 2, step: Math.Max(1e-8, (pair.right.X - pair.left.X) / 4)))
            .GroupBy(item => Math.Round(item.point, 10))
            .Select(group => group.First())
            .ToArray();

        foreach (var candidate in candidates)
        {
            if (results.Any(r => Math.Abs(r.Marker.Coordinate.X - candidate.point) <= 2 * candidate.step + 1e-9)) continue;
            var left = numerical.EstimateLimit(function, candidate.point, GraphLimitDirection.Left, candidate.step);
            var right = numerical.EstimateLimit(function, candidate.point, GraphLimitDirection.Right, candidate.step);
            var kind = left.IsInfinite || right.IsInfinite
                ? DiscontinuityKind.Infinite
                : left.Exists && right.Exists && left.Value is { } leftValue && right.Value is { } rightValue
                    ? Math.Abs(leftValue - rightValue) <= 1e-5 * Math.Max(1, Math.Max(Math.Abs(leftValue), Math.Abs(rightValue))) ? DiscontinuityKind.Hole : DiscontinuityKind.Jump
                    : DiscontinuityKind.Unresolved;
            if (!left.Exists && !right.Exists && kind == DiscontinuityKind.Unresolved) continue;
            var y = left.Value is { } finiteLeft && double.IsFinite(finiteLeft) ? finiteLeft : right.Value is { } finiteRight && double.IsFinite(finiteRight) ? finiteRight : 0;
            var marker = new GraphFeatureMarker($"discontinuity-{plotId}-{candidate.point:G17}", new(candidate.point, y), "discontinuity", plotId, $"discontinuity:{kind}:{candidate.point:G17}:numerical", IsExact: false, Classification: kind.ToString());
            results.Add(new(marker, kind, left.Value is { } leftLimit && double.IsFinite(leftLimit) ? leftLimit : null, right.Value is { } rightLimit && double.IsFinite(rightLimit) ? rightLimit : null));
        }
        RegisterAnalysisMarkers(results.Select(item => item.Marker).ToArray());
        return results;
    }
    public GraphSegment BuildTangent(GraphCoordinate point, double slope) => Analysis.Tangent(point, slope);
    public GraphSegment BuildNormal(GraphCoordinate point, double slope) => Analysis.Normal(point, slope);
    public GraphCalculusResult BuildTangentAtPlot(string plotId, double parameter)
    {
        var geometry = _geometry.TryGetValue(plotId, out var polyline) ? polyline : throw new InvalidOperationException("The plot has not been sampled.");
        var plot = _plots.SingleOrDefault(item => item.Id == plotId) ?? throw new KeyNotFoundException("The graph plot is not registered.");
        if (!double.IsFinite(parameter)) return new(null, null, "calculus:invalid-parameter", false);
        if (TryEvaluateSymbolicDerivative(plot, parameter, out var symbolicPoint, out var symbolicSlope, out var symbolicVertical))
        {
            var segment = symbolicVertical
                ? new GraphSegment(new(symbolicPoint.X, symbolicPoint.Y - 1), new(symbolicPoint.X, symbolicPoint.Y + 1))
                : Analysis.Tangent(symbolicPoint, symbolicSlope);
            return new(segment, symbolicVertical ? null : symbolicSlope, symbolicVertical ? "calculus:symbolic-vertical-tangent" : "calculus:symbolic-derivative", true, symbolicVertical);
        }
        var index = Enumerable.Range(0, geometry.Points.Count).OrderBy(candidate => Math.Abs((plot.Orientation == CartesianOrientation.YFromX ? geometry.Points[candidate].X : geometry.Points[candidate].Y) - parameter)).First();
        if (index == 0 || index >= geometry.Points.Count - 1) return new(null, null, "calculus:derivative-boundary", false);
        var slope = new GraphCalculusAnalyzer().Derivative(geometry, index);
        return double.IsFinite(slope) ? new(Analysis.Tangent(geometry.Points[index], slope), slope, "calculus:numerical-centered-difference-fallback", true) : new(null, null, "calculus:derivative-undefined", false);
    }
    public GraphCalculusResult BuildNormalAtPlot(string plotId, double parameter)
    {
        var tangent = BuildTangentAtPlot(plotId, parameter);
        if (!tangent.IsDefined) return tangent;
        var point = TraceCoordinate(plotId, parameter);
        if (tangent.IsVertical) return new(new GraphSegment(new(point.X - 1, point.Y), new(point.X + 1, point.Y)), 0, "calculus:normal-from-vertical-tangent", true);
        return tangent.Slope is { } slope ? tangent with { Segment = Analysis.Normal(point, slope), Provenance = "calculus:normal-from-derivative" } : tangent;
    }
    public GraphCalculusResult BuildTangentAtPath(string pathId, double parameter)
    {
        var session = RequireAdvancedSession();
        if (!session.Paths.TryGetValue(pathId, out var path)) throw new KeyNotFoundException("The graph path is not registered.");
        var validParameter = double.IsFinite(parameter) && (path switch
        {
            ParametricCurveObject parametric => (parametric.DomainSemantics?.Intervals ?? [parametric.ParameterDomain]).Any(interval => interval.Contains(parameter)),
            PolarCurveObject polar => (polar.DomainSemantics?.Intervals ?? [polar.ParameterDomain]).Any(interval => interval.Contains(parameter)),
            _ => path.ParameterDomain.Contains(parameter)
        });
        if (!validParameter) return new(null, null, "calculus:path-parameter-out-of-domain", false);
        var span = Math.Max(1, path.ParameterDomain.Maximum - path.ParameterDomain.Minimum);
        var step = Math.Max(1e-6, span * 1e-5);
        var center = session.EvaluatePath(pathId, parameter);
        if (center.Coordinate is not { } point || !point.IsFinite) return new(null, null, "calculus:path-point-undefined", false);
        var left = session.EvaluatePath(pathId, parameter - step);
        var right = session.EvaluatePath(pathId, parameter + step);
        if (left.Coordinate is not { } leftPoint || right.Coordinate is not { } rightPoint || !leftPoint.IsFinite || !rightPoint.IsFinite) return new(null, null, "calculus:path-derivative-undefined", false);
        var dx = (rightPoint.X - leftPoint.X) / (2 * step);
        var dy = (rightPoint.Y - leftPoint.Y) / (2 * step);
        if (Math.Abs(dx) <= 1e-10)
            return new(new GraphSegment(new(point.X, point.Y - 1), new(point.X, point.Y + 1)), null, "calculus:path-vertical-tangent", true, true);
        var slope = dy / dx;
        return double.IsFinite(slope) ? new(Analysis.Tangent(point, slope), slope, "calculus:path-parametric-derivative", true) : new(null, null, "calculus:path-derivative-undefined", false);
    }
    public GraphCalculusResult BuildNormalAtPath(string pathId, double parameter)
    {
        var tangent = BuildTangentAtPath(pathId, parameter);
        if (!tangent.IsDefined) return tangent;
        var point = RequireAdvancedSession().EvaluatePath(pathId, parameter).Coordinate;
        if (point is not { } coordinate) return new(null, null, "calculus:path-point-undefined", false);
        return tangent.IsVertical ? new(new GraphSegment(new(coordinate.X - 1, coordinate.Y), new(coordinate.X + 1, coordinate.Y)), 0, "calculus:path-normal-from-vertical-tangent", true) : tangent with { Segment = Analysis.Normal(coordinate, tangent.Slope!.Value), Provenance = "calculus:path-normal-from-derivative" };
    }
    public CartesianPlotObject CreateDerivativeOverlay(string plotId)
    {
        var sourcePlot = _plots.SingleOrDefault(plot => plot.Id == plotId) ?? throw new KeyNotFoundException("The graph plot is not registered.");
        var prepared = _expressionService.Prepare(sourcePlot.Source, sourcePlot.IndependentVariable, sourcePlot.Context ?? new EvaluationContext(EvaluationIntent.Approximate), SymbolsForPlot(sourcePlot.Id));
        if (!prepared.IsSuccess || prepared.Expression is null) throw new InvalidOperationException(prepared.Diagnostic ?? "The derivative source could not be prepared.");
        var derivative = new SymbolicDifferentiator().Differentiate(prepared.Expression, sourcePlot.IndependentVariable);
        if (!derivative.IsSuccess || derivative.Expression is null) throw new InvalidOperationException(derivative.Diagnostic ?? "The derivative could not be established.");
        var derivativeSource = ExpressionSourceSerializer.Serialize(derivative.Expression);
        var derivativeId = $"{plotId}:derivative";
        return _plots.Any(plot => plot.Id == derivativeId) ? _plots.Single(plot => plot.Id == derivativeId) : AddPlot(derivativeSource, sourcePlot.Orientation, sourcePlot.Domain, sourcePlot.Context, sourcePlot.Presentation, symbols: _plotSymbols.TryGetValue(sourcePlot.Id, out var symbols) ? symbols : null, plotId: derivativeId);
    }
    private GraphCoordinate TraceCoordinate(string plotId, double parameter)
    {
        var plot = _plots.Single(item => item.Id == plotId); var point = _geometry[plotId].Points.OrderBy(candidate => Math.Abs((plot.Orientation == CartesianOrientation.YFromX ? candidate.X : candidate.Y) - parameter)).First(); return point;
    }
    private bool TryEvaluateSymbolicDerivative(CartesianPlotObject plot, double parameter, out GraphCoordinate point, out double slope, out bool vertical)
    {
        point = default; slope = double.NaN; vertical = false;
        try
        {
            var context = plot.Context ?? new EvaluationContext(EvaluationIntent.Approximate);
            var prepared = _expressionService.Prepare(plot.Source, plot.IndependentVariable, context, SymbolsForPlot(plot.Id));
            if (!prepared.IsSuccess || prepared.Expression is null) return false;
            var derivative = new SymbolicDifferentiator().Differentiate(prepared.Expression, plot.IndependentVariable);
            if (!derivative.IsSuccess || derivative.Expression is null) return false;
            var derivativeExpression = _expressionService.Prepare(ExpressionSourceSerializer.Serialize(derivative.Expression), plot.IndependentVariable, context, SymbolsForPlot(plot.Id));
            var derivativeValue = _expressionService.Evaluate(derivativeExpression, parameter);
            var originalValue = _expressionService.Evaluate(prepared, parameter);
            if (derivativeValue.Coordinate is not { } derivativePoint || originalValue.Coordinate is not { } originalPoint || !double.IsFinite(derivativePoint.Y) || !originalPoint.IsFinite) return false;
            var derivativeRate = plot.Orientation == CartesianOrientation.YFromX ? derivativePoint.Y : derivativePoint.X;
            if (plot.Orientation == CartesianOrientation.XFromY && Math.Abs(derivativeRate) <= 1e-12) { vertical = true; slope = double.PositiveInfinity; }
            else slope = plot.Orientation == CartesianOrientation.YFromX ? derivativeRate : 1 / derivativeRate;
            if (!vertical && !double.IsFinite(slope)) return false;
            point = originalPoint;
            return true;
        }
        catch (InvalidOperationException) { return false; }
        catch (ArgumentException) { return false; }
    }
    public GraphIntegralResult Integrate(Func<double, double> function, GraphAnalysisScope scope, bool absolute = false) => new GraphNumericalIntegrationService().Integrate(function, scope.EffectiveInterval, absolute);
    public GraphIntegralResult AreaBetween(Func<double, double> upper, Func<double, double> lower, GraphAnalysisScope scope) => Analysis.AreaBetween(upper, lower, scope);
    public GraphIntegralResult ArcLength(Func<double, double> function, GraphAnalysisScope scope) => new GraphNumericalIntegrationService().ArcLength(function, scope.EffectiveInterval);
    public GraphIntegralResult ArcLengthAtPlot(string plotId, GraphAnalysisScope scope)
    {
        scope.Validate();
        var plot = RequirePlot(plotId);
        var requested = scope.EffectiveInterval;
        var intervals = plot.DomainSet?.Intervals ?? (plot.Domain is { } domain ? [domain] : [requested]);
        var pieces = intervals
            .Select(interval => new GraphDomainInterval(Math.Max(interval.Minimum, requested.Minimum), Math.Min(interval.Maximum, requested.Maximum)))
            .Where(interval => interval.Minimum < interval.Maximum)
            .ToArray();
        if (pieces.Length == 0) return new(0, 0, true, $"arc-length:plot-empty-domain:{plotId}");
        var prepared = _expressionService.Prepare(plot.Source, plot.IndependentVariable, plot.Context ?? new EvaluationContext(EvaluationIntent.Approximate), SymbolsForPlot(plot.Id));
        GraphCoordinate Evaluate(double parameter)
        {
            var sample = _expressionService.Evaluate(prepared, parameter);
            return sample.Coordinate ?? new(double.NaN, double.NaN);
        }
        var integration = new GraphNumericalIntegrationService();
        var results = pieces.Select(piece => integration.ArcLength(Evaluate, piece)).ToArray();
        return new(results.Sum(result => result.Value), results.Sum(result => result.EstimatedError), results.All(result => result.IsComplete), $"arc-length:plot:{plotId}");
    }
    public GraphIntegralResult ArcLengthAtPath(string pathId, GraphAnalysisScope scope)
    {
        scope.Validate();
        var session = RequireAdvancedSession();
        if (!session.Paths.TryGetValue(pathId, out var path)) throw new KeyNotFoundException("The graph path is not registered.");
        var requested = scope.EffectiveInterval;
        var pathIntervals = path switch
        {
            ParametricCurveObject parametric => parametric.DomainSemantics?.Intervals ?? [parametric.ParameterDomain],
            PolarCurveObject polar => polar.DomainSemantics?.Intervals ?? [polar.ParameterDomain],
            _ => [path.ParameterDomain]
        };
        var integration = new GraphNumericalIntegrationService();
        var pieces = pathIntervals
            .Select(interval => new GraphDomainInterval(Math.Max(interval.Minimum, requested.Minimum), Math.Min(interval.Maximum, requested.Maximum)))
            .Where(interval => interval.Minimum < interval.Maximum)
            .ToArray();
        if (pieces.Length == 0) return new(0, 0, true, $"arc-length:path-empty-domain:{pathId}");
        GraphCoordinate Evaluate(double parameter)
        {
            var sample = session.EvaluatePath(pathId, parameter);
            return sample.Coordinate ?? new(double.NaN, double.NaN);
        }
        var results = pieces.Select(piece => integration.ArcLength(Evaluate, piece)).ToArray();
        return new(results.Sum(result => result.Value), results.Sum(result => result.EstimatedError), results.All(result => result.IsComplete), $"arc-length:path:{pathId}");
    }
    public GraphAreaOverlay CreateAreaOverlay(string plotId, GraphAnalysisScope scope, bool absolute = false)
    {
        scope.Validate();
        var plot = _plots.SingleOrDefault(item => item.Id == plotId) ?? throw new KeyNotFoundException("The graph plot is not registered.");
        if (plot.Orientation != CartesianOrientation.YFromX) throw new NotSupportedException("Area overlays require a y=f(x) plot.");
        var geometry = _geometry.TryGetValue(plotId, out var polyline) ? polyline : throw new InvalidOperationException("The plot has not been sampled.");
        var prepared = _expressionService.Prepare(plot.Source, plot.IndependentVariable, plot.Context ?? new EvaluationContext(EvaluationIntent.Approximate), SymbolsForPlot(plot.Id));
        if (!prepared.IsSuccess) throw new InvalidOperationException(prepared.Diagnostic ?? "The area source could not be prepared.");
        double Evaluate(double x)
        {
            var sample = _expressionService.Evaluate(prepared, x);
            if (sample.Coordinate is not { } coordinate || !coordinate.IsFinite) throw new InvalidOperationException("The selected area contains an undefined point.");
            return coordinate.Y;
        }
        var result = (absolute ? null : CalculusSignedArea(plot, scope.EffectiveInterval)) ?? new GraphNumericalIntegrationService().Integrate(Evaluate, scope.EffectiveInterval, absolute);
        var segments = geometry.ContinuousSegments.Select(segment => segment.Where(point => scope.EffectiveInterval.Contains(point.X) && point.IsFinite).OrderBy(point => point.X).ToArray()).Where(segment => segment.Length >= 2).ToArray();
        if (segments.Length == 0) throw new InvalidOperationException("The selected area has insufficient sampled geometry.");
        var boundaries = segments.SelectMany(points => BuildAreaBoundaries(points)).ToArray();
        if (boundaries.Length == 0) throw new InvalidOperationException("The selected area has insufficient sign-defined geometry.");
        var boundary = boundaries[0];
        var overlay = new GraphAreaOverlay($"area:{plotId}:{scope.EffectiveInterval.Minimum:G17}:{scope.EffectiveInterval.Maximum:G17}:{absolute}", plotId, scope, absolute, result, boundary, boundaries).Validate();
        _areaOverlays[overlay.Id] = overlay;
        Invalidate(GraphLayerKind.Analysis);
        return overlay;
    }
    /// <summary>
    /// The signed area from the calculus engine, so the shading and the calculator report one value. Null when the engine has no exact value for this
    /// integrand and range, in which case the caller falls back to its own numerical estimate.
    /// </summary>
    private static GraphIntegralResult? CalculusSignedArea(CartesianPlotObject plot, GraphDomainInterval interval)
    {
        try
        {
            var parsed = new Parsing.MathExpressionParser().Parse(plot.Source);
            if (parsed.Expression is not { } integrand) return null;
            var parser = new Parsing.MathExpressionParser();
            if (parser.Parse(interval.Minimum.ToString("R", System.Globalization.CultureInfo.InvariantCulture)).Expression is not { } lower
                || parser.Parse(interval.Maximum.ToString("R", System.Globalization.CultureInfo.InvariantCulture)).Expression is not { } upper) return null;
            var request = new Calculus.DefiniteIntegralRequest(integrand, plot.IndependentVariable, lower, upper);
            var link = Calculus.CalculusGraphBridge.AreaLink(plot.Id, Calculus.DefiniteIntegrator.Integrate(request), 0);
            if (!link.IsExact || !Calculus.DoubleFunction.TryCompile(link.Region.ExactValue!, "\u0001", out var value, out _)) return null;
            var area = value(0);
            return double.IsFinite(area) ? new(area, 0, true, link.Provenance) : null;
        }
        catch (Exception exception) when (exception is ArgumentException or NotSupportedException or InvalidOperationException) { return null; }
    }
    private static IReadOnlyList<IReadOnlyList<GraphCoordinate>> BuildAreaBoundaries(IReadOnlyList<GraphCoordinate> points)
    {
        var boundaries = new List<IReadOnlyList<GraphCoordinate>>();
        var current = new List<GraphCoordinate>();
        void CompleteBoundary()
        {
            if (current.Count < 2) return;
            boundaries.Add(current.Concat([new(current[^1].X, 0), new(current[0].X, 0)]).ToArray());
        }
        for (var index = 0; index < points.Count; index++)
        {
            var point = points[index];
            if (current.Count == 0) { current.Add(point); continue; }
            var previous = current[^1];
            if (previous.Y * point.Y < 0 && previous.Y != point.Y)
            {
                var ratio = previous.Y / (previous.Y - point.Y);
                var root = new GraphCoordinate(previous.X + ratio * (point.X - previous.X), 0);
                current.Add(root);
                CompleteBoundary();
                current.Clear();
                current.Add(root);
            }
            current.Add(point);
        }
        CompleteBoundary();
        return boundaries;
    }
    public GraphAreaOverlay CreateAreaBetweenOverlay(string leftPlotId, string rightPlotId, GraphAnalysisScope scope)
    {
        scope.Validate();
        var leftPlot = _plots.SingleOrDefault(item => item.Id == leftPlotId) ?? throw new KeyNotFoundException("The left graph plot is not registered.");
        var rightPlot = _plots.SingleOrDefault(item => item.Id == rightPlotId) ?? throw new KeyNotFoundException("The right graph plot is not registered.");
        if (leftPlot.Orientation != CartesianOrientation.YFromX || rightPlot.Orientation != CartesianOrientation.YFromX) throw new NotSupportedException("Area-between overlays require y=f(x) plots.");
        var left = _expressionService.Prepare(leftPlot.Source, leftPlot.IndependentVariable, leftPlot.Context ?? new EvaluationContext(EvaluationIntent.Approximate), SymbolsForPlot(leftPlot.Id));
        var right = _expressionService.Prepare(rightPlot.Source, rightPlot.IndependentVariable, rightPlot.Context ?? new EvaluationContext(EvaluationIntent.Approximate), SymbolsForPlot(rightPlot.Id));
        if (!left.IsSuccess || !right.IsSuccess) throw new InvalidOperationException("The area-between sources could not be prepared.");
        double Evaluate(GraphExpressionResult expression, double x)
        {
            var sample = _expressionService.Evaluate(expression, x);
            if (sample.Coordinate is not { } coordinate || !coordinate.IsFinite) throw new InvalidOperationException("The selected area contains an undefined point.");
            return coordinate.Y;
        }
        var result = new GraphNumericalIntegrationService().AreaBetween(x => Evaluate(left, x), x => Evaluate(right, x), scope.EffectiveInterval);
        var top = new List<GraphCoordinate>(); var bottom = new List<GraphCoordinate>();
        for (var index = 0; index < 128; index++)
        {
            var x = scope.EffectiveInterval.Minimum + (scope.EffectiveInterval.Maximum - scope.EffectiveInterval.Minimum) * index / 127;
            var leftY = Evaluate(left, x); var rightY = Evaluate(right, x);
            if (!double.IsFinite(leftY) || !double.IsFinite(rightY)) continue;
            if (leftY >= rightY) { top.Add(new(x, leftY)); bottom.Add(new(x, rightY)); }
            else { top.Add(new(x, rightY)); bottom.Add(new(x, leftY)); }
        }
        if (top.Count < 2) throw new InvalidOperationException("The selected plots do not share enough defined domain for an area overlay.");
        var boundary = top.Concat(bottom.AsEnumerable().Reverse()).ToArray();
        var overlay = new GraphAreaOverlay($"area-between:{leftPlotId}:{rightPlotId}:{scope.EffectiveInterval.Minimum:G17}:{scope.EffectiveInterval.Maximum:G17}", $"{leftPlotId}:{rightPlotId}", scope, true, result, boundary).Validate();
        _areaOverlays[overlay.Id] = overlay;
        Invalidate(GraphLayerKind.Analysis);
        return overlay;
    }
    public GraphAnalysisScope VisibleAnalysisScope => new(new(State.Viewport.MinimumX, State.Viewport.MaximumX), GraphAnalysisScopeKind.VisibleRange);
    public GraphAnalysisScope SelectedNeighborhoodScope(GraphCoordinate point, double radius = 1) { if (!point.IsFinite || !double.IsFinite(radius) || radius <= 0) throw new ArgumentOutOfRangeException(nameof(radius)); return new(new(point.X - radius, point.X + radius), GraphAnalysisScopeKind.SelectedNeighborhood, point); }
    private IReadOnlyList<GraphFeatureMarker> RegisterAnalysisMarkers(IReadOnlyList<GraphFeatureMarker> markers)
    {
        var session = RequireAdvancedSession();
        session.RegisterMarkers(markers);
        foreach (var marker in markers) session.Dependencies.Register(marker.SourceId, $"marker:{marker.Id}");
        Invalidate(GraphLayerKind.Analysis);
        return markers;
    }
    private static IReadOnlyList<GraphFeatureMarker> WithScope(IEnumerable<GraphFeatureMarker> markers, GraphAnalysisScope scope) => markers.Select(marker => marker with { Scope = scope }).ToArray();
    private static IReadOnlyList<GraphAnalysisScope> IntersectPlotScopes(CartesianPlotObject plot, GraphAnalysisScope requested)
    {
        requested.Validate();
        var domains = plot.DomainSet?.Intervals ?? (plot.Domain is { } domain ? [domain] : [requested.EffectiveInterval]);
        return domains.Select(domain => IntersectIntervals(requested.EffectiveInterval, domain))
            .Where(interval => interval is not null)
            .Select(interval => new GraphAnalysisScope(interval!, requested.Kind, requested.SelectedPoint))
            .ToArray();
    }
    private static GraphAnalysisScope? IntersectScopes(GraphAnalysisScope left, GraphAnalysisScope right)
    {
        var interval = IntersectIntervals(left.EffectiveInterval, right.EffectiveInterval);
        return interval is null ? null : new GraphAnalysisScope(interval, left.Kind, left.SelectedPoint);
    }
    private static GraphDomainInterval? IntersectIntervals(GraphDomainInterval left, GraphDomainInterval right)
    {
        left.Validate(); right.Validate();
        var minimum = Math.Max(left.Minimum, right.Minimum);
        var maximum = Math.Min(left.Maximum, right.Maximum);
        if (minimum > maximum) return null;
        var includeMinimum = (minimum != left.Minimum || left.IncludeMinimum) && (minimum != right.Minimum || right.IncludeMinimum);
        var includeMaximum = (maximum != left.Maximum || left.IncludeMaximum) && (maximum != right.Maximum || right.IncludeMaximum);
        if (minimum == maximum && !(includeMinimum && includeMaximum)) return null;
        return new GraphDomainInterval(minimum, maximum, includeMinimum, includeMaximum).Validate();
    }
    private CartesianPlotObject RequirePlot(string plotId) => _plots.SingleOrDefault(plot => plot.Id == plotId) ?? throw new KeyNotFoundException("The graph plot is not registered.");
    private static SymbolTable CreateModelSymbols(RegressionOverlay model)
    {
        var symbols = new SymbolTable();
        foreach (var parameter in model.Parameters)
            symbols.Define(new(parameter.Key, SymbolEntryKind.Variable, null, NumericValue.Approximate(parameter.Value), "regression-parameter", new HashSet<string>()));
        return symbols;
    }
    private Func<double, double> CreatePlotFunction(CartesianPlotObject plot)
    {
        var expression = _expressionService.Prepare(PlotCollection.ResolveSource(plot), plot.IndependentVariable, plot.Context ?? new EvaluationContext(EvaluationIntent.Approximate), SymbolsForPlot(plot.Id));
        if (!expression.IsSuccess) throw new InvalidOperationException(expression.Diagnostic ?? "The graph expression could not be prepared for analysis.");
        return parameter =>
        {
            var sample = _expressionService.Evaluate(expression, parameter);
            return sample.Coordinate is { } coordinate && coordinate.IsFinite ? (plot.Orientation == CartesianOrientation.YFromX ? coordinate.Y : coordinate.X) : double.NaN;
        };
    }
}
