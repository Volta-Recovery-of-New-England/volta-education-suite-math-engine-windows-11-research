using System.Collections.ObjectModel;
using VoltaMathEngine.Parsing;
using VoltaMathEngine.Application;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;
using System.Text.RegularExpressions;
using System.Text.Json.Serialization;

namespace VoltaMathEngine.Graphing;

public sealed class GraphSession : IDisposable
{
    private readonly MathExpressionParser _parser = new();
    private readonly ParametricPolarSampler _pathSampler;
    private readonly AdaptivePathSampler _adaptivePathSampler;
    private readonly ImplicitContourSampler _implicitSampler;
    private readonly Dictionary<string, GraphPathObject> _paths = new(StringComparer.Ordinal);
    private readonly Dictionary<string, GraphContour> _contours = new(StringComparer.Ordinal);
    private readonly Dictionary<string, ImplicitRelationPlotObject> _relations = new(StringComparer.Ordinal);
    private readonly Dictionary<string, IReadOnlyList<GraphPathSample>> _pathSamples = new(StringComparer.Ordinal);
    private readonly Dictionary<string, IReadOnlySet<string>> _pathDependencies = new(StringComparer.Ordinal);
    private readonly Dictionary<string, GraphParameterDefinition> _parameters = new(StringComparer.OrdinalIgnoreCase);
    private readonly Dictionary<string, GraphDataset> _datasets = new(StringComparer.Ordinal);
    private readonly Dictionary<string, GraphDataLayer> _dataLayers = new(StringComparer.Ordinal);
    private readonly Dictionary<string, RegressionOverlay> _models = new(StringComparer.Ordinal);
    private readonly Dictionary<string, GraphFeatureMarker> _markers = new(StringComparer.Ordinal);
    private readonly Dictionary<string, FitBandOverlay> _fitBands = new(StringComparer.Ordinal);
    private readonly Dictionary<string, ModelComparison> _comparisons = new(StringComparer.Ordinal);
    private readonly Dictionary<string, GraphRegion> _regions = new(StringComparer.Ordinal);
    private readonly Dictionary<string, IReadOnlyList<GraphCoordinate>> _regionSamples = new(StringComparer.Ordinal);
    private readonly Dictionary<string, RegionTrace> _regionTraces = new(StringComparer.Ordinal);
    private readonly Dictionary<string, IReadOnlyList<IReadOnlyList<GraphCoordinate>>> _regionCells = new(StringComparer.Ordinal);
    private readonly Dictionary<string, ConicFeatureOverlay> _conicOverlays = new(StringComparer.Ordinal);
    public GraphSession(IMathApplicationService application)
    {
        _pathSampler = new(application); _adaptivePathSampler = new(application); _implicitSampler = new(application);
        PlotCollection = new(); Trace = new(); TraceCatalog = new(); Snap = new(); Handoff = new(); Analysis = new(); OverlayBridge = new(); Dependencies = new(); Regions = new(application); RegionRenderer = new(application);
    }
    public GraphPlotCollection PlotCollection { get; }
    public GraphTraceCursor Trace { get; }
    public GraphTraceCatalog TraceCatalog { get; }
    public GraphSnapService Snap { get; }
    public GraphHandoffService Handoff { get; }
    public GraphAnalysisService Analysis { get; }
    public GraphOverlayBridge OverlayBridge { get; }
    public GraphDependencyInvalidator Dependencies { get; }
    public RegionInspector Regions { get; }
    public RegionRenderer RegionRenderer { get; }
    public IReadOnlyDictionary<string, GraphPathObject> Paths => new ReadOnlyDictionary<string, GraphPathObject>(_paths);
    public IReadOnlyDictionary<string, GraphContour> Contours => new ReadOnlyDictionary<string, GraphContour>(_contours);
    public IReadOnlyDictionary<string, ImplicitRelationPlotObject> Relations => new ReadOnlyDictionary<string, ImplicitRelationPlotObject>(_relations);
    public IReadOnlyDictionary<string, GraphDataset> Datasets => new ReadOnlyDictionary<string, GraphDataset>(_datasets);
    public IReadOnlyDictionary<string, GraphDataLayer> DataLayers => new ReadOnlyDictionary<string, GraphDataLayer>(_dataLayers);
    public IReadOnlyDictionary<string, RegressionOverlay> Models => new ReadOnlyDictionary<string, RegressionOverlay>(_models);
    public IReadOnlyDictionary<string, FitBandOverlay> FitBands => new ReadOnlyDictionary<string, FitBandOverlay>(_fitBands);
    public IReadOnlyDictionary<string, ModelComparison> Comparisons => new ReadOnlyDictionary<string, ModelComparison>(_comparisons);
    public IReadOnlyDictionary<string, GraphParameterDefinition> Parameters => new ReadOnlyDictionary<string, GraphParameterDefinition>(_parameters);
    public IReadOnlyDictionary<string, GraphRegion> RegionsCollection => new ReadOnlyDictionary<string, GraphRegion>(_regions);
    public IReadOnlyDictionary<string, IReadOnlyList<GraphCoordinate>> RegionSamples => new ReadOnlyDictionary<string, IReadOnlyList<GraphCoordinate>>(_regionSamples);
    /// <summary>Boundary segments and strictness for regions that were traced exactly; regions on the slow path have no entry.</summary>
    public IReadOnlyDictionary<string, RegionTrace> RegionTraces => new ReadOnlyDictionary<string, RegionTrace>(_regionTraces);
    public IReadOnlyDictionary<string, IReadOnlyList<IReadOnlyList<GraphCoordinate>>> RegionCells => new ReadOnlyDictionary<string, IReadOnlyList<IReadOnlyList<GraphCoordinate>>>(_regionCells);
    public IReadOnlyDictionary<string, ConicFeatureOverlay> ConicOverlays => new ReadOnlyDictionary<string, ConicFeatureOverlay>(_conicOverlays);
    public IReadOnlyDictionary<string, GraphFeatureMarker> Markers => new ReadOnlyDictionary<string, GraphFeatureMarker>(_markers);
    public IReadOnlyDictionary<string, IReadOnlyList<GraphPathSample>> PathSamples => new ReadOnlyDictionary<string, IReadOnlyList<GraphPathSample>>(_pathSamples);
    public ParametricCurveObject AddParametric(string id, string xSource, string ySource, GraphDomainInterval domain, GraphPresentationMetadata? presentation = null, EvaluationContext? context = null, SymbolTable? symbols = null) { var curve = new ParametricCurveObject(id, xSource, ySource, domain, presentation, null, context) { Symbols = symbols }; curve.Validate(); _paths.Add(id, curve); RegisterPathDependencies(id, symbols, xSource, ySource); return curve; }
    public bool RemovePath(string id)
    {
        var removed = _paths.Remove(id);
        _pathDependencies.Remove(id);
        _pathSamples.Remove(id);
        if (removed) Dependencies.Unregister(id);
        return removed;
    }
    /// <summary>Solves the equation typed as ode(...) or a two-equation trajectory(...) and registers the curve; the note is set when the solver stopped before the requested end.</summary>
    public (OdeCurveObject Curve, string? Note) AddOdeCurve(string id, string source, GraphPresentationMetadata? presentation = null, int? sampleCount = null)
    {
        var result = OdeCurve2D.TryBuild(source, sampleCount, DetailProfile);
        if (result.Samples is not { } samples) throw new ArgumentException(result.Error ?? "The differential equation could not be drawn.");
        var parameters = samples.Select(sample => sample.Parameter).ToArray();
        var curve = new OdeCurveObject(id, source, new GraphDomainInterval(parameters.Min(), parameters.Max()), presentation);
        curve.Validate(); _paths.Add(id, curve); RegisterPathDependencies(id, null, source); _pathSamples[id] = samples;
        return (curve, result.Note);
    }
    public PolarCurveObject AddPolar(string id, string radiusSource, GraphDomainInterval domain, GraphPresentationMetadata? presentation = null, EvaluationContext? context = null, SymbolTable? symbols = null) { var curve = new PolarCurveObject(id, radiusSource, domain, presentation, null, context) { Symbols = symbols }; curve.Validate(); _paths.Add(id, curve); RegisterPathDependencies(id, symbols, radiusSource); return curve; }
    public GraphContour AddImplicit(ImplicitRelationPlotObject relation, int? resolution = null, CancellationToken cancellationToken = default) { relation.Validate(); var contour = _implicitSampler.Sample(relation, resolution ?? DetailProfile.GridResolution, cancellationToken: cancellationToken); _relations[relation.Id] = relation; _contours[relation.Id] = contour; RegisterSymbolDependencies(relation.Id, relation.Symbols, relation.Source); return contour; }
    public async Task<GraphContour> AddImplicitAsync(ImplicitRelationPlotObject relation, int? resolution = null, CancellationToken cancellationToken = default)
    {
        relation.Validate();
        var snapshot = SnapshotRelationSymbols(relation);
        var grid = resolution ?? DetailProfile.GridResolution;
        var contour = await Task.Run(() => _implicitSampler.Sample(snapshot, grid, cancellationToken: cancellationToken), cancellationToken);
        cancellationToken.ThrowIfCancellationRequested();
        _relations[relation.Id] = relation;
        _contours[relation.Id] = contour;
        RegisterSymbolDependencies(relation.Id, relation.Symbols, relation.Source);
        return contour;
    }
    public async Task ReevaluateVisibleRelationsAsync(GraphViewport viewport, CancellationToken cancellationToken = default)
    {
        foreach (var relation in _relations.Values.Where(item => item.FollowViewport && item.Presentation?.IsVisible != false).ToArray())
        {
            var updated = relation with { XDomain = new(viewport.MinimumX, viewport.MaximumX), YDomain = new(viewport.MinimumY, viewport.MaximumY) };
            var snapshot = SnapshotRelationSymbols(updated);
            var grid = DetailProfile.GridResolution;
            var contour = await Task.Run(() => _implicitSampler.Sample(snapshot, grid, cancellationToken: cancellationToken), cancellationToken);
            cancellationToken.ThrowIfCancellationRequested();
            if (!_relations.TryGetValue(relation.Id, out var current) || !ReferenceEquals(current, relation)) continue;
            _relations[relation.Id] = updated;
            _contours[relation.Id] = contour;
        }
    }
    private static ImplicitRelationPlotObject SnapshotRelationSymbols(ImplicitRelationPlotObject relation)
    {
        if (relation.Symbols is null) return relation;
        var symbols = new SymbolTable();
        foreach (var entry in relation.Symbols.Entries) symbols.Define(entry, allowReassignment: true);
        return relation with { Symbols = symbols };
    }
    // Mirrors AddImplicit's side effects: an implicit relation added via AddImplicit
    // (e.g. a 3D-to-2D contour export) had no counterpart to undo it — it rendered
    // forever via GraphingSurface's direct iteration over Contours, with nothing in
    // PlotCollection/RemovePlot able to reach it.
    public bool RemoveImplicit(string id)
    {
        var removed = _relations.Remove(id);
        _contours.Remove(id);
        _conicOverlays.Remove(id);
        Dependencies.Unregister(id);
        return removed;
    }
    public ConicFeatureOverlay AnalyzeConic(string relationId)
    {
        if (!_relations.TryGetValue(relationId, out var relation)) throw new KeyNotFoundException("The implicit relation is not registered.");
        var recognition = new ConicAnalyzer().Recognize(relation.Source);
        var overlay = GraphConicIntegration.CreateOverlay(relationId, recognition);
        _conicOverlays[relationId] = overlay;
        RegisterMarkers(overlay.Markers);
        return overlay;
    }
    public bool SetPathPresentation(string id, GraphPresentationMetadata presentation)
    {
        presentation.Validate();
        if (!_paths.TryGetValue(id, out var path)) return false;
        _paths[id] = path with { Presentation = presentation };
        return true;
    }
    public bool SetRelationPresentation(string id, GraphPresentationMetadata presentation)
    {
        presentation.Validate();
        if (!_relations.TryGetValue(id, out var relation)) return false;
        _relations[id] = relation with { Presentation = presentation };
        return true;
    }
    public bool SetRegionPresentation(string id, GraphPresentationMetadata presentation)
    {
        presentation.Validate();
        if (!_regions.TryGetValue(id, out var region)) return false;
        _regions[id] = region with { Presentation = presentation };
        return true;
    }
    public bool SetModelPresentation(string id, GraphPresentationMetadata presentation)
    {
        presentation.Validate();
        if (!_models.TryGetValue(id, out var model)) return false;
        _models[id] = model with { Presentation = presentation };
        return true;
    }
    public bool SetDataLayerPresentation(string id, GraphPresentationMetadata presentation)
    {
        presentation.Validate();
        if (!_dataLayers.TryGetValue(id, out var layer)) return false;
        _dataLayers[id] = layer with { Presentation = presentation };
        return true;
    }
    private const int FastRegionResolution = 160;
    public IReadOnlyList<GraphCoordinate> AddRegion(GraphRegion region, int resolution = 64, CancellationToken cancellationToken = default)
    {
        region.Validate();
        _regions[region.Id] = region;
        if (RegionRenderer.Trace(region, Math.Max(resolution, FastRegionResolution), cancellationToken) is { } trace)
        {
            _regionTraces[region.Id] = trace;
            _regionCells[region.Id] = trace.Polygons;
            var fieldPoints = trace.Polygons.SelectMany(static polygon => polygon).Distinct().ToList();
            _regionSamples[region.Id] = fieldPoints;
            RegisterSymbolDependencies(region.Id, region.Symbols, region.Condition);
            return fieldPoints;
        }
        _regionTraces.Remove(region.Id);
        var points = RegionRenderer.Render(region, resolution, cancellationToken);
        _regionSamples[region.Id] = points;
        _regionCells[region.Id] = RegionRenderer.RenderCells(region, resolution, cancellationToken);
        RegisterSymbolDependencies(region.Id, region.Symbols, region.Condition);
        return points;
    }
    public bool RemoveRegion(string id)
    {
        var removed = _regions.Remove(id);
        _regionSamples.Remove(id);
        _regionCells.Remove(id);
        _regionTraces.Remove(id);
        Dependencies.Unregister(id);
        return removed;
    }
    public IReadOnlyList<GraphPathSample> SamplePath(string id, int count = 256, CancellationToken cancellationToken = default)
    {
        if (!_paths.TryGetValue(id, out var path)) throw new KeyNotFoundException("The graph path is not registered.");
        var variables = _parameters.ToDictionary(item => item.Key, item => item.Value.Value, StringComparer.OrdinalIgnoreCase);
        var samples = path switch { ParametricCurveObject parametric => _pathSampler.Sample(parametric, count: count, cancellationToken: cancellationToken, variables: variables), PolarCurveObject polar => _pathSampler.Sample(polar, count: count, cancellationToken: cancellationToken, variables: variables), OdeCurveObject ode => OdeCurve2D.Sample(ode, count, DetailProfile), _ => throw new InvalidOperationException("The graph path type is unsupported.") };
        _pathSamples[id] = samples; return samples;
    }
    public GraphPathSample EvaluatePath(string id, double parameter, CancellationToken cancellationToken = default)
    {
        if (!_paths.TryGetValue(id, out var path)) throw new KeyNotFoundException("The graph path is not registered.");
        var variables = _parameters.ToDictionary(item => item.Key, item => item.Value.Value, StringComparer.OrdinalIgnoreCase);
        var sample = path switch
        {
            ParametricCurveObject parametric => _pathSampler.Evaluate(parametric, parameter, variables: variables, cancellationToken: cancellationToken),
            PolarCurveObject polar => _pathSampler.Evaluate(polar, parameter, variables: variables, cancellationToken: cancellationToken),
            OdeCurveObject ode => OdeCurve2D.Sample(ode, null, DetailProfile).OrderBy(item => Math.Abs(item.Parameter - parameter)).FirstOrDefault() ?? new GraphPathSample(parameter, null),
            _ => throw new InvalidOperationException("The graph path type is unsupported.")
        };
        return sample;
    }
    /// <summary>
    /// How much work the 2D graph spends on what it draws. Setting it also sets <see cref="PathSamplingProfile"/> to the level's path sampling, and
    /// the next resampling of a path, relation or solved curve uses the new counts.
    /// </summary>
    public Graph2DDetailProfile DetailProfile
    {
        get => _detailProfile;
        set { _detailProfile = (value ?? throw new ArgumentNullException(nameof(value))).Validate(); PathSamplingProfile = _detailProfile.PathSampling(); }
    }
    private Graph2DDetailProfile _detailProfile = Graph2DDetailProfile.Balanced;

    /// <summary>The path sampling profile used when a caller does not pass one; follows <see cref="DetailProfile"/>.</summary>
    public GraphPathSamplingProfile PathSamplingProfile { get; set; } = new();
    public IReadOnlyList<GraphPathSample> SamplePathAdaptive(string id, GraphViewport viewport, GraphPathSamplingProfile? profile = null, CancellationToken cancellationToken = default)
    {
        if (!_paths.TryGetValue(id, out var path)) throw new KeyNotFoundException("The graph path is not registered.");
        var variables = _parameters.ToDictionary(item => item.Key, item => item.Value.Value, StringComparer.OrdinalIgnoreCase);
        var samples = path switch { ParametricCurveObject parametric => _adaptivePathSampler.Sample(parametric, viewport, profile ?? PathSamplingProfile, variables, cancellationToken), PolarCurveObject polar => _adaptivePathSampler.Sample(polar, viewport, profile ?? PathSamplingProfile, variables, cancellationToken), OdeCurveObject ode => OdeCurve2D.Sample(ode, null, DetailProfile), _ => throw new InvalidOperationException("The graph path type is unsupported.") };
        _pathSamples[id] = samples; return samples;
    }
    public void ReevaluateVisiblePaths(GraphViewport viewport, GraphPathSamplingProfile? profile = null, CancellationToken cancellationToken = default)
    {
        foreach (var pathId in _paths.Keys.ToArray())
        {
            cancellationToken.ThrowIfCancellationRequested();
            SamplePathAdaptive(pathId, viewport, profile, cancellationToken);
        }
    }
    public void DefineParameter(GraphParameterDefinition definition) { _parameters[definition.Validate().Name] = definition; Dependencies.Register(definition.Name, $"parameter:{definition.Name}"); }
    public SymbolTable CreateParameterSymbols()
    {
        var symbols = new SymbolTable();
        foreach (var definition in _parameters.Values) symbols.Define(new(definition.Name, SymbolEntryKind.Variable, null, NumericValue.Approximate(definition.Value), "graph-parameter", new HashSet<string>()));
        return symbols;
    }
    public bool TryGetParameter(string name, out GraphParameterDefinition? definition) => _parameters.TryGetValue(name, out definition);
    public void SetParameter(string name, double value) { if (!_parameters.TryGetValue(name, out var definition)) throw new KeyNotFoundException("The graph parameter is not defined."); _parameters[name] = (definition with { Value = value }).Validate(); InvalidateDependency(name); foreach (var pathId in _pathDependencies.Where(item => item.Value.Contains(name)).Select(item => item.Key).ToArray()) _pathSamples.Remove(pathId); }
    public IReadOnlyList<string> ReevaluatePathsForParameter(string name, GraphViewport viewport, CancellationToken cancellationToken = default)
    {
        var affected = _pathDependencies.Where(item => item.Value.Contains(name)).Select(item => item.Key).ToArray();
        foreach (var pathId in affected) { cancellationToken.ThrowIfCancellationRequested(); SamplePathAdaptive(pathId, viewport, cancellationToken: cancellationToken); }
        return affected;
    }
    public IReadOnlyList<string> PathsAffectedBy(string name) => _pathDependencies.Where(item => item.Value.Contains(name)).Select(item => item.Key).ToArray();
    public GraphDataLayer LinkDataset(GraphDataset dataset, string xRole = "x", string yRole = "y", GraphPresentationMetadata? presentation = null)
    {
        dataset.Validate();
        if (string.IsNullOrWhiteSpace(xRole) || string.IsNullOrWhiteSpace(yRole) || string.Equals(xRole, yRole, StringComparison.OrdinalIgnoreCase)) throw new ArgumentException("A linked dataset requires distinct x and y roles.");
        if (_datasets.ContainsKey(dataset.Id)) Dependencies.Invalidate(dataset.Id);
        var layer = OverlayBridge.LinkDataset(dataset, xRole, yRole, presentation);
        _datasets[dataset.Id] = dataset;
        _dataLayers[dataset.Id] = layer;
        return layer;
    }
    public GraphInvalidationResult UpdateDataset(GraphDataset dataset)
    {
        dataset.Validate();
        var staleModels = _models.Values.Where(model => model.DatasetId.Equals(dataset.Id, StringComparison.Ordinal)).ToArray();
        var staleIds = staleModels.Select(model => model.Id).ToHashSet(StringComparer.Ordinal);
        var staleModelNames = staleModels.Select(model => model.ModelId).ToHashSet(StringComparer.Ordinal);
        var existingLayer = _dataLayers.TryGetValue(dataset.Id, out var currentLayer) ? currentLayer : null;
        LinkDataset(dataset, existingLayer?.XRole ?? "x", existingLayer?.YRole ?? "y", existingLayer?.Presentation);
        foreach (var model in staleModels) _models.Remove(model.Id);
        foreach (var band in _fitBands.Values.Where(band => staleIds.Contains(band.ModelId) || staleModelNames.Contains(band.ModelId)).Select(band => band.Id).ToArray()) _fitBands.Remove(band);
        foreach (var comparison in _comparisons.Where(item => item.Value.DatasetId.Equals(dataset.Id, StringComparison.Ordinal) || item.Value.Models.Any(model => staleIds.Contains(model.Id))).Select(item => item.Key).ToArray()) _comparisons.Remove(comparison);
        var result = InvalidateDependency(dataset.Id);
        return new(result.InvalidatedPlotIds.Union(staleIds).ToHashSet(StringComparer.Ordinal), result.InvalidatedMarkerIds);
    }
    /// <summary>Removes a dataset with everything fitted to it: its layer, its models, their fit bands, comparisons over it, and markers drawn from it.</summary>
    /// <returns>The ids of the models removed with it, or null when no dataset has that id.</returns>
    public IReadOnlySet<string>? UnlinkDataset(string datasetId)
    {
        if (!_datasets.ContainsKey(datasetId)) return null;
        InvalidateDependency(datasetId);
        var modelIds = _models.Values.Where(model => model.DatasetId.Equals(datasetId, StringComparison.Ordinal)).Select(model => model.Id).ToHashSet(StringComparer.Ordinal);
        foreach (var modelId in modelIds) RemoveModel(modelId);
        foreach (var comparison in _comparisons.Where(item => item.Value.DatasetId.Equals(datasetId, StringComparison.Ordinal)).Select(item => item.Key).ToArray()) _comparisons.Remove(comparison);
        _datasets.Remove(datasetId);
        _dataLayers.Remove(datasetId);
        Dependencies.Unregister(datasetId);
        return modelIds;
    }
    /// <summary>Removes one fitted model with its fit bands and any comparison that includes it; the dataset stays.</summary>
    public bool RemoveModel(string id)
    {
        if (!_models.Remove(id, out var model)) return false;
        // A band may name the model by its overlay id or, when no other overlay still carries it, by its model name.
        var nameStillLinked = _models.Values.Any(other => other.ModelId.Equals(model.ModelId, StringComparison.Ordinal));
        foreach (var band in _fitBands.Values.Where(band => band.ModelId.Equals(id, StringComparison.Ordinal) || (!nameStillLinked && band.ModelId.Equals(model.ModelId, StringComparison.Ordinal))).Select(band => band.Id).ToArray()) _fitBands.Remove(band);
        foreach (var comparison in _comparisons.Where(item => item.Value.Models.Any(candidate => candidate.Id.Equals(id, StringComparison.Ordinal))).Select(item => item.Key).ToArray()) _comparisons.Remove(comparison);
        InvalidateMarkers(id);
        Dependencies.Unregister(id);
        return true;
    }
    public void LinkRegression(RegressionOverlay model) { if (!_datasets.TryGetValue(model.DatasetId, out var dataset)) throw new KeyNotFoundException("The regression dataset is not linked."); _models[model.Id] = OverlayBridge.LinkModel(dataset, model); Dependencies.Register(model.DatasetId, model.Id); }
    public RegressionOverlay LinkRegression(GraphRegressionModelContract model, string? overlayId = null, GraphPresentationMetadata? presentation = null)
    {
        if (!_datasets.TryGetValue(model.DatasetId, out var dataset)) throw new KeyNotFoundException("The regression dataset is not linked.");
        var overlay = OverlayBridge.LinkModel(dataset, model, overlayId, presentation);
        _models[overlay.Id] = overlay;
        Dependencies.Register(model.DatasetId, overlay.Id);
        return overlay;
    }
    public FitBandOverlay LinkFitBand(FitBandOverlay band)
    {
        var model = _models.Values.SingleOrDefault(candidate => candidate.ModelId.Equals(band.ModelId, StringComparison.Ordinal) || candidate.Id.Equals(band.ModelId, StringComparison.Ordinal));
        if (model is null) throw new KeyNotFoundException("The fit band model is not linked.");
        _fitBands[band.Id] = OverlayBridge.LinkFitBand(model, band); return band;
    }
    public bool SetFitBandPresentation(string bandId, GraphPresentationMetadata presentation)
    {
        ArgumentNullException.ThrowIfNull(presentation);
        if (!_fitBands.TryGetValue(bandId, out var band)) return false;
        _fitBands[bandId] = band with { Presentation = presentation.Validate() };
        return true;
    }
    public ModelComparison CompareModels(string comparisonId, string datasetId, IEnumerable<string> modelIds)
    {
        if (string.IsNullOrWhiteSpace(comparisonId)) throw new ArgumentException("Comparison identity is required.", nameof(comparisonId));
        var models = modelIds.Select(id => _models.TryGetValue(id, out var model) ? model : throw new KeyNotFoundException("The comparison model is not linked.")).ToArray();
        var comparison = OverlayBridge.CompareModels(datasetId, models); _comparisons[comparisonId] = comparison; return comparison;
    }
    public void RegisterMarkers(IEnumerable<GraphFeatureMarker> markers)
    {
        foreach (var marker in markers ?? throw new ArgumentNullException(nameof(markers)))
        {
            _markers[marker.Id] = marker;
            Dependencies.Register(marker.SourceId, $"marker:{marker.Id}");
        }
    }
    public void InvalidateMarkers(string sourceId)
    {
        foreach (var marker in _markers.Values.Where(marker =>
            marker.SourceId.Equals(sourceId, StringComparison.Ordinal) ||
            marker.SourceId.Split(':', StringSplitOptions.RemoveEmptyEntries).Contains(sourceId, StringComparer.Ordinal)).ToArray())
            _markers.Remove(marker.Id);
    }
    public GraphInvalidationResult InvalidateDependency(string sourceId)
    {
        var result = Dependencies.Invalidate(sourceId);
        foreach (var plotId in result.InvalidatedPlotIds) { _pathSamples.Remove(plotId); _contours.Remove(plotId); _regionSamples.Remove(plotId); _regionCells.Remove(plotId); _regionTraces.Remove(plotId); }
        foreach (var markerId in result.InvalidatedMarkerIds) _markers.Remove(markerId);
        InvalidateMarkers(sourceId); _conicOverlays.Remove(sourceId); return result;
    }
    public GraphAdvancedWorkspaceState CaptureWorkspaceState() => new(_paths.Values.ToArray(), _relations.Values.ToArray(), _parameters.Values.ToArray(), _datasets.Values.ToArray(), _models.Values.ToArray(), _markers.Values.ToArray(), _fitBands.Values.ToArray(), _comparisons.Select(item => new GraphModelComparisonState(item.Key, item.Value)).ToArray(), _regions.Values.ToArray(), _dataLayers.Values.ToArray(), _conicOverlays.Values.ToArray());
    public void RestoreWorkspaceState(GraphAdvancedWorkspaceState state)
    {
        ArgumentNullException.ThrowIfNull(state); _paths.Clear(); _pathDependencies.Clear(); _relations.Clear(); _contours.Clear(); _pathSamples.Clear(); _parameters.Clear(); _datasets.Clear(); _dataLayers.Clear(); _models.Clear(); _markers.Clear(); _fitBands.Clear(); _comparisons.Clear(); _regions.Clear(); _regionSamples.Clear(); _regionCells.Clear(); _regionTraces.Clear(); _conicOverlays.Clear();
        foreach (var path in state.Paths) { path.Validate(); _paths.Add(path.Id, path); RegisterPathDependencies(path.Id, path.Symbols, path switch { ParametricCurveObject parametric => [parametric.XSource, parametric.YSource], PolarCurveObject polar => [polar.RadiusSource], _ => [] }); }
        foreach (var relation in state.Relations) { relation.Validate(); _relations.Add(relation.Id, relation); RegisterSymbolDependencies(relation.Id, relation.Symbols, relation.Source); }
        foreach (var parameter in state.Parameters) DefineParameter(parameter);
        if (state.DataLayers is { Count: > 0 }) foreach (var layer in state.DataLayers) LinkDataset(layer.Dataset, layer.XRole, layer.YRole, layer.Presentation);
        else foreach (var dataset in state.Datasets ?? []) LinkDataset(dataset);
        foreach (var model in state.Models ?? []) LinkRegression(model);
        RegisterMarkers(state.Markers ?? []);
        foreach (var overlay in state.ConicOverlays ?? []) _conicOverlays[overlay.SourceId] = overlay;
        foreach (var band in state.FitBands ?? []) LinkFitBand(band);
        foreach (var comparison in state.Comparisons ?? []) _comparisons[comparison.Id] = OverlayBridge.CompareModels(comparison.Value.DatasetId, comparison.Value.Models);
        foreach (var region in state.Regions ?? []) AddRegion(region);
    }
    public IReadOnlyList<GraphLegendEntry> Legend()
    {
        var entries = new List<GraphLegendEntry>();
        entries.AddRange(PlotCollection.Plots.Select((plot, index) => new GraphLegendEntry(plot.Id, plot.Presentation?.Label ?? plot.Source, plot.Presentation?.IsVisible ?? true, index, plot.Presentation ?? new())));
        var order = entries.Count;
        entries.AddRange(_paths.Values.Select(path => new GraphLegendEntry(path.Id, path.Presentation?.Label ?? path.Source, path.Presentation?.IsVisible ?? true, order++, path.Presentation ?? new())));
        entries.AddRange(_relations.Values.Select(relation => new GraphLegendEntry(relation.Id, relation.Presentation?.Label ?? relation.Source, relation.Presentation?.IsVisible ?? true, order++, relation.Presentation ?? new())));
        entries.AddRange(_dataLayers.Values.Select(layer => new GraphLegendEntry(layer.Dataset.Id, layer.Presentation?.Label ?? layer.Dataset.Id, layer.Presentation?.IsVisible ?? true, order++, layer.Presentation ?? new())));
        entries.AddRange(_models.Values.Select(model => new GraphLegendEntry(model.Id, model.Presentation?.Label ?? model.ModelId, model.Presentation?.IsVisible ?? true, order++, model.Presentation ?? new())));
        entries.AddRange(_fitBands.Values.Select(band => new GraphLegendEntry(band.Id, band.Presentation?.Label ?? band.Id, band.Presentation?.IsVisible ?? true, order++, band.Presentation ?? new())));
        entries.AddRange(_regions.Values.Select(region => new GraphLegendEntry(region.Id, region.Presentation?.Label ?? region.Condition, region.Presentation?.IsVisible ?? true, order++, region.Presentation ?? new())));
        return entries;
    }
    public void Dispose() { _paths.Clear(); _pathDependencies.Clear(); _relations.Clear(); _contours.Clear(); _pathSamples.Clear(); _parameters.Clear(); _datasets.Clear(); _dataLayers.Clear(); _models.Clear(); _markers.Clear(); _fitBands.Clear(); _comparisons.Clear(); _regions.Clear(); _regionSamples.Clear(); _regionCells.Clear(); _regionTraces.Clear(); _conicOverlays.Clear(); }
    private void RegisterPathDependencies(string id, SymbolTable? symbols, params string[] sources)
    {
        var dependencies = sources.SelectMany(source => _parser.Parse(source).Expression?.TraversePreOrder().OfType<SymbolExpression>() ?? []).Select(symbol => symbol.Name)
            .Where(name => !name.Equals("x", StringComparison.OrdinalIgnoreCase) && !name.Equals("y", StringComparison.OrdinalIgnoreCase) && !name.Equals("t", StringComparison.OrdinalIgnoreCase) && !name.Equals("theta", StringComparison.OrdinalIgnoreCase) && !SymbolTable.BuiltInNames.Contains(name))
            .ToHashSet(StringComparer.OrdinalIgnoreCase);
        foreach (var function in sources.SelectMany(source => _parser.Parse(source).Expression?.TraversePreOrder().OfType<FunctionExpression>() ?? []))
            if (!SymbolTable.BuiltInNames.Contains(function.Name)) dependencies.Add(function.Name);
        foreach (var entry in symbols?.Entries ?? [])
            foreach (var dependency in entry.Dependencies.Where(name => !SymbolTable.BuiltInNames.Contains(name))) dependencies.Add(dependency);
        _pathDependencies[id] = dependencies;
        foreach (var dependency in dependencies) Dependencies.Register(dependency, id);
    }
    private void RegisterSymbolDependencies(string id, SymbolTable? symbols, params string[] sources)
    {
        var dependencies = sources.SelectMany(source => _parser.Parse(source).Expression?.TraversePreOrder().OfType<SymbolExpression>() ?? [])
            .Select(symbol => symbol.Name)
            .Where(name => !SymbolTable.BuiltInNames.Contains(name))
            .ToHashSet(StringComparer.OrdinalIgnoreCase);
        foreach (var entry in symbols?.Entries ?? [])
            foreach (var dependency in entry.Dependencies.Where(name => !SymbolTable.BuiltInNames.Contains(name))) dependencies.Add(dependency);
        foreach (var dependency in dependencies) Dependencies.Register(dependency, id);
    }
}
