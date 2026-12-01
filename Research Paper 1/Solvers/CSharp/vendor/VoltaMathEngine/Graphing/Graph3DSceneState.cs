using System.Collections.ObjectModel;
using System.Text.Json.Serialization;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Graphing;

public sealed record Graph3DSceneDefinition(string Id, Graph3DSceneObjectKind Kind, long Revision, [property: JsonConverter(typeof(Graph3DStringSetJsonConverter))] IReadOnlySet<string>? Dependencies = null, string? Expression = null, IReadOnlyList<string>? Components = null, IReadOnlyList<string>? Parameters = null, IReadOnlyList<Graph3DDomainInterval>? Domains = null, Graph3DMathematicalBound? Level = null, string? SourceObjectId = null, Graph3DSliceAxis? SliceAxis = null, Graph3DMathematicalBound? SliceValue = null, Graph3DPlane? Plane = null, IReadOnlyList<Graph3DSurfaceBranch>? Branches = null, string? SourceDatasetId = null, IReadOnlyList<string>? Columns = null, string? ModelId = null, string? Linked2DObjectId = null, [property: JsonConverter(typeof(Graph3DStringSetJsonConverter))] IReadOnlySet<string>? VisibleModelIds = null, Graph3DCoordinateSystemMetadata? CoordinateSystem = null)
{
    public bool? ProjectToBasePlane { get; init; }
    public string? SourceRevision { get; init; }
    public EvaluationContext? Context { get; init; }
    [JsonConverter(typeof(Graph3DStringSetJsonConverter))] public IReadOnlySet<string>? Capabilities { get; init; }
    public double? DisplayScale { get; init; }
    public bool? IsVisible { get; init; }
    public IReadOnlyList<string>? ModelIds { get; init; }
    public Graph3DSceneDefinition Validate() { if (string.IsNullOrWhiteSpace(Id) || !Enum.IsDefined(Kind) || Revision < 0) throw new ArgumentException("A 3D scene definition is invalid."); foreach (var domain in Domains ?? []) domain.Validate(); Level?.Validate(); SliceValue?.Validate(); Plane?.Validate(); Context?.Validate(); if (Capabilities?.Any(capability => string.IsNullOrWhiteSpace(capability)) == true) throw new ArgumentException("3D scene capabilities must be non-empty identifiers."); if (ModelIds?.Any(string.IsNullOrWhiteSpace) == true || ModelIds?.Distinct(StringComparer.Ordinal).Count() != ModelIds?.Count) throw new ArgumentException("Persisted model identities must be unique and non-empty."); (CoordinateSystem ?? Graph3DCoordinateSystemMetadata.Cartesian).Validate(); return this; }
    public static Graph3DSceneDefinition From(Graph3DImplicitSurface value) { value.Validate(); return new(value.Id, value.Kind, value.Revision, value.Dependencies, value.Expression, [value.Expression], null, [value.Domain.X, value.Domain.Y, value.Domain.Z], value.Level) { Context = value.Context }; }
    public static Graph3DSceneDefinition From(Graph3DVectorField value) { value.Validate(); return new(value.Id, value.Kind, value.Revision, value.Dependencies, null, [value.XExpression, value.YExpression, value.ZExpression], null, [value.Domain.X, value.Domain.Y, value.Domain.Z]) { Context = value.Context }; }
    public static Graph3DSceneDefinition From(Graph3DCoordinateSlice value) { value.Validate(); return new(value.Id, value.Kind, value.Revision, value.Dependencies, null, null, null, null, null, value.SourceObjectId, value.Axis, value.Value); }
    public static Graph3DSceneDefinition From(Graph3DPlaneSlice value) { value.Validate(); return new(Id: value.Id, Kind: value.Kind, Revision: value.Revision, Dependencies: value.Dependencies, SourceObjectId: value.SourceObjectId, Plane: value.Plane); }
    public static Graph3DSceneDefinition From(Graph3DPlaneObject value) { value.Validate(); return new(Id: value.Id, Kind: value.Kind, Revision: value.Revision, Dependencies: value.Dependencies, Plane: value.Plane); }
    public static Graph3DSceneDefinition From(Graph3DExplicitSurface value) { value.Validate(); return new(Id: value.Id, Kind: value.Kind, Revision: value.Revision, Dependencies: value.Dependencies, Expression: value.Expression, Components: [value.Expression], Domains: [value.Domain.X, value.Domain.Y], Branches: value.Branches, CoordinateSystem: value.CoordinateSystem) { Context = value.Context }; }
    public static Graph3DSceneDefinition From(Graph3DParametricCurve value) { value.Validate(); return new(Id: value.Id, Kind: value.Kind, Revision: value.Revision, Dependencies: value.Dependencies, Components: [value.XExpression, value.YExpression, value.ZExpression], Parameters: [value.Parameter], Domains: [value.Domain], CoordinateSystem: value.CoordinateSystem) { Context = value.Context }; }
    public static Graph3DSceneDefinition From(Graph3DParametricSurface value) { value.Validate(); return new(Id: value.Id, Kind: value.Kind, Revision: value.Revision, Dependencies: value.Dependencies, Components: [value.XExpression, value.YExpression, value.ZExpression], Parameters: [value.UParameter, value.VParameter], Domains: [value.Domain.X, value.Domain.Y], CoordinateSystem: value.CoordinateSystem) { Context = value.Context }; }
    public static Graph3DSceneDefinition From(Graph3DExplicitContour value) { value.Validate(); return new(Id: value.Id, Kind: value.Kind, Revision: value.Revision, Dependencies: value.Dependencies, SourceObjectId: value.SourceSurfaceId, Level: value.Level) { ProjectToBasePlane = value.ProjectToBasePlane }; }
    public static Graph3DSceneDefinition From(Graph3DPointCloud value) { value.Validate(); return new(Id: value.Id, Kind: value.Kind, Revision: value.Revision, Dependencies: value.Dependencies, SourceDatasetId: value.SourceDatasetId, Columns: [value.XColumn, value.YColumn, value.ZColumn]) { SourceRevision = value.SourceRevision }; }
    public static Graph3DSceneDefinition From(Graph3DFitSliceLink value) { value.Validate(); return new(Id: value.Id, Kind: Graph3DSceneObjectKind.Analysis, Revision: value.SourceRevision, Dependencies: value.Dependencies, Expression: value.Expression, Domains: value.Domain is null ? null : [value.Domain.X, value.Domain.Y, value.Domain.Z], SourceDatasetId: value.DatasetId, ModelId: value.ModelId, Linked2DObjectId: value.Linked2DObjectId, SliceAxis: value.Axis, SliceValue: value.Value); }
    public static Graph3DSceneDefinition From(Graph3DModelSurfaceComparison value) { value.Validate(); var dependencies = value.Models.SelectMany(model => model.Dependencies).Append(value.DatasetId).ToHashSet(StringComparer.Ordinal); return new(Id: value.Id, Kind: Graph3DSceneObjectKind.Analysis, Revision: 0, Dependencies: dependencies, SourceDatasetId: value.DatasetId, VisibleModelIds: value.VisibleModelIds) { ModelIds = value.Models.Select(model => model.ModelId).ToArray() }; }
    public static Graph3DSceneDefinition From(Graph3DResidualOverlay value) { value.Validate(); return new(Id: value.Id, Kind: Graph3DSceneObjectKind.Analysis, Revision: value.Revision, Dependencies: value.Dependencies, SourceDatasetId: value.DatasetId, ModelId: value.ModelId) { DisplayScale = value.DisplayScale, IsVisible = value.IsVisible }; }
}

public sealed record Graph3DClipPlane(string Id, Graph3DPlane Plane, bool IsEnabled = true)
{
    public Graph3DClipPlane Validate() { if (string.IsNullOrWhiteSpace(Id)) throw new ArgumentException("A 3D clip plane requires a stable identity."); return this with { Plane = Plane.Validate() }; }
}
public sealed record Graph3DSceneInteractionState([property: JsonConverter(typeof(Graph3DStringSetJsonConverter))] IReadOnlySet<string>? SelectedObjectIds = null, [property: JsonConverter(typeof(Graph3DStringSetJsonConverter))] IReadOnlySet<string>? ActiveSliceIds = null, IReadOnlyList<Graph3DClipPlane>? ClipPlanes = null, string? ActiveProbeId = null)
{
    public Graph3DSceneInteractionState Validate()
    {
        if (SelectedObjectIds?.Any(string.IsNullOrWhiteSpace) == true || ActiveSliceIds?.Any(string.IsNullOrWhiteSpace) == true || ClipPlanes?.Any(plane => plane.Validate() is null) == true || (ActiveProbeId is not null && string.IsNullOrWhiteSpace(ActiveProbeId))) throw new ArgumentException("3D scene interaction state contains an invalid identity or clip plane.");
        foreach (var plane in ClipPlanes ?? []) plane.Validate(); return this;
    }
}
public sealed record Graph3DWorkspaceState(Graph3DCamera Camera, IReadOnlyList<Graph3DSceneObjectContract> Objects, long PresentationRevision, IReadOnlyList<Graph3DSceneDefinition>? Definitions = null, Graph3DSceneInteractionState? Interaction = null, Graph3DEntryDocument? Entries = null);
public sealed record Graph3DSceneInvalidation(long SourceRevision, IReadOnlySet<string> InvalidatedObjectIds);
public sealed class Graph3DScene
{
    private readonly Dictionary<string, Graph3DSceneObjectContract> _objects = new(StringComparer.Ordinal);
    private readonly Dictionary<string, long> _objectRevisions = new(StringComparer.Ordinal);
    private readonly Dictionary<string, Graph3DSceneDefinition> _definitions = new(StringComparer.Ordinal);
    public Graph3DScene(Graph3DCamera? camera = null) { Camera = (camera ?? new()).Validate(); Interaction = new Graph3DSceneInteractionState().Validate(); }
    public Graph3DCamera Camera { get; private set; }
    public Graph3DSceneInteractionState Interaction { get; private set; }
    public long PresentationRevision { get; private set; }
    public IReadOnlyDictionary<string, Graph3DSceneObjectContract> Objects => new ReadOnlyDictionary<string, Graph3DSceneObjectContract>(_objects);
    public IReadOnlyDictionary<string, Graph3DSceneDefinition> Definitions => new ReadOnlyDictionary<string, Graph3DSceneDefinition>(_definitions);
    public void Add(Graph3DSceneObjectContract contract) { var validated = contract.Validate(); _objects[validated.Id] = validated; _objectRevisions[validated.Id] = validated.Revision; }
    public void AddDefinition(Graph3DSceneDefinition definition) { definition.Validate(); var persisted = definition with { Capabilities = definition.Capabilities ?? Graph3DCapabilityCatalog.For(definition.Kind) }; _definitions[persisted.Id] = persisted; Add(new Graph3DSceneObjectContract(persisted.Id, persisted.Kind, persisted.Revision, persisted.Dependencies, persisted.SourceRevision, IsImplemented: true) { CoordinateSystem = persisted.CoordinateSystem ?? Graph3DCoordinateSystemMetadata.Cartesian, Capabilities = persisted.Capabilities }); }
    public void AddDefinition(Graph3DImplicitSurface surface) => AddDefinition(Graph3DSceneDefinition.From(surface));
    public void AddDefinition(Graph3DVectorField field) => AddDefinition(Graph3DSceneDefinition.From(field));
    public void AddDefinition(Graph3DCoordinateSlice slice) => AddDefinition(Graph3DSceneDefinition.From(slice));
    public void AddDefinition(Graph3DPlaneSlice slice) => AddDefinition(Graph3DSceneDefinition.From(slice));
    public void AddDefinition(Graph3DPlaneObject plane) => AddDefinition(Graph3DSceneDefinition.From(plane));
    public void AddDefinition(Graph3DExplicitSurface surface) => AddDefinition(Graph3DSceneDefinition.From(surface));
    public void AddDefinition(Graph3DParametricCurve curve) => AddDefinition(Graph3DSceneDefinition.From(curve));
    public void AddDefinition(Graph3DParametricSurface surface) => AddDefinition(Graph3DSceneDefinition.From(surface));
    public void AddDefinition(Graph3DExplicitContour contour) => AddDefinition(Graph3DSceneDefinition.From(contour));
    public void AddDefinition(Graph3DPointCloud cloud) => AddDefinition(Graph3DSceneDefinition.From(cloud));
    public void AddDefinition(Graph3DFitSliceLink link) => AddDefinition(Graph3DSceneDefinition.From(link));
    public void AddDefinition(Graph3DModelSurfaceComparison comparison) => AddDefinition(Graph3DSceneDefinition.From(comparison));
    public void AddDefinition(Graph3DResidualOverlay overlay) => AddDefinition(Graph3DSceneDefinition.From(overlay));
    /// <summary>Removes the object and its definition. Objects that depend on it keep their dependency, so they can be reported as stale rather than silently relinked.</summary>
    public bool Remove(string id) { if (!_objects.Remove(id)) return false; _objectRevisions.Remove(id); _definitions.Remove(id); if (Interaction.SelectedObjectIds?.Contains(id) == true || Interaction.ActiveSliceIds?.Contains(id) == true) { Interaction = Interaction with { SelectedObjectIds = Interaction.SelectedObjectIds?.Where(value => value != id).ToHashSet(StringComparer.Ordinal), ActiveSliceIds = Interaction.ActiveSliceIds?.Where(value => value != id).ToHashSet(StringComparer.Ordinal) }; PresentationRevision++; } return true; }
    public long ChangeSource(string id) => ChangeSourceWithInvalidation(id).SourceRevision;
    public Graph3DSceneInvalidation ChangeSourceWithInvalidation(string id)
    {
        if (!_objects.TryGetValue(id, out _)) throw new KeyNotFoundException($"3D scene object '{id}' was not found.");
        var invalidated = new HashSet<string>(StringComparer.Ordinal); var pending = new Queue<string>([id]); long sourceRevision = 0;
        while (pending.Count > 0)
        {
            var currentId = pending.Dequeue(); if (!invalidated.Add(currentId)) continue;
            var current = _objects[currentId]; var revision = _objectRevisions[currentId] + 1; _objectRevisions[currentId] = revision; _objects[currentId] = current with { Revision = revision }; if (currentId == id) sourceRevision = revision;
            if (_definitions.TryGetValue(currentId, out var definition)) _definitions[currentId] = definition with { Revision = revision };
            foreach (var dependent in _objects.Values.Where(value => value.Dependencies?.Contains(currentId) == true).Select(value => value.Id)) pending.Enqueue(dependent);
        }
        return new(sourceRevision, invalidated);
    }
    public IReadOnlySet<string> DependentsOf(string sourceId) => _objects.Values.Where(value => value.Dependencies?.Contains(sourceId) == true).Select(value => value.Id).ToHashSet(StringComparer.Ordinal);
    public void SetCamera(Graph3DCamera camera) { Camera = camera.Validate(); PresentationRevision++; }
    public void SetSelection(IEnumerable<string> objectIds) { ArgumentNullException.ThrowIfNull(objectIds); var selected = objectIds.ToHashSet(StringComparer.Ordinal); if (selected.Any(id => !_objects.ContainsKey(id))) throw new KeyNotFoundException("A selected 3D scene object does not exist."); Interaction = Interaction with { SelectedObjectIds = selected }; PresentationRevision++; }
    public void SetActiveSlices(IEnumerable<string> sliceIds) { ArgumentNullException.ThrowIfNull(sliceIds); var active = sliceIds.ToHashSet(StringComparer.Ordinal); if (active.Any(id => !_objects.TryGetValue(id, out var value) || value.Kind != Graph3DSceneObjectKind.Slice)) throw new KeyNotFoundException("An active 3D slice does not exist."); Interaction = Interaction with { ActiveSliceIds = active }; PresentationRevision++; }
    public void SetClipPlanes(IEnumerable<Graph3DClipPlane> planes) { ArgumentNullException.ThrowIfNull(planes); var validated = planes.Select(plane => plane.Validate()).GroupBy(plane => plane.Id, StringComparer.Ordinal).Select(group => group.Last()).ToArray(); Interaction = Interaction with { ClipPlanes = validated }; PresentationRevision++; }
    public void SetActiveProbe(string? probeId) { if (probeId is not null && string.IsNullOrWhiteSpace(probeId)) throw new ArgumentException("An active probe identity must be non-empty."); Interaction = Interaction with { ActiveProbeId = probeId }; PresentationRevision++; }
    public Graph3DWorkspaceState Capture() => new(Camera, _objects.Values.ToArray(), PresentationRevision, _definitions.Values.ToArray(), Interaction);
    public void Restore(Graph3DWorkspaceState state) { ArgumentNullException.ThrowIfNull(state); Camera = state.Camera.Validate(); _objects.Clear(); _objectRevisions.Clear(); _definitions.Clear(); foreach (var value in state.Objects) { var validated = value.Validate(); _objects[validated.Id] = validated; _objectRevisions[validated.Id] = validated.Revision; } foreach (var definition in state.Definitions ?? []) { definition.Validate(); _definitions[definition.Id] = definition with { Capabilities = definition.Capabilities ?? Graph3DCapabilityCatalog.For(definition.Kind) }; } Interaction = (state.Interaction ?? new Graph3DSceneInteractionState()).Validate(); if ((Interaction.SelectedObjectIds ?? Enumerable.Empty<string>()).Any(id => !_objects.ContainsKey(id)) || (Interaction.ActiveSliceIds ?? Enumerable.Empty<string>()).Any(id => !_objects.TryGetValue(id, out var value) || value.Kind != Graph3DSceneObjectKind.Slice)) throw new ArgumentException("Persisted 3D interaction state references an unavailable scene object."); PresentationRevision = state.PresentationRevision; }
}

public sealed record Graph3DLinkResolution(string DefinitionId, bool IsResolved, IReadOnlySet<string> MissingSourceIds, string Status, IReadOnlyList<GraphDiagnostic> Diagnostics);
public sealed class Graph3DSceneLinkResolver
{
    public IReadOnlyList<Graph3DLinkResolution> Resolve(Graph3DWorkspaceState state, IEnumerable<string> availableSourceIds)
    {
        ArgumentNullException.ThrowIfNull(state); ArgumentNullException.ThrowIfNull(availableSourceIds); var available = availableSourceIds.ToHashSet(StringComparer.Ordinal); return (state.Definitions ?? []).Select(definition =>
        {
            var required = new[] { definition.SourceDatasetId, definition.ModelId, definition.SourceObjectId, definition.Linked2DObjectId }.Where(value => !string.IsNullOrWhiteSpace(value)).Cast<string>().Concat(definition.ModelIds ?? []).Concat(definition.Dependencies ?? Enumerable.Empty<string>()).ToHashSet(StringComparer.Ordinal);
            bool IsAvailable(string id) => available.Contains(id) || id.StartsWith("model:", StringComparison.Ordinal) && available.Contains(id["model:".Length..]);
            var missing = required.Where(value => !IsAvailable(value)).ToHashSet(StringComparer.Ordinal); var resolved = missing.Count == 0; var diagnostics = resolved ? Array.Empty<GraphDiagnostic>() : [new GraphDiagnostic(GraphDiagnosticKind.DomainExhausted, "graph3d.broken-link", "A persisted 3D definition references a source that is no longer available.")]; return new Graph3DLinkResolution(definition.Id, resolved, missing, resolved ? "resolved" : "broken", diagnostics);
        }).ToArray();
    }
}
