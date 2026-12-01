using System.Text.Json;
using System.Text.Json.Serialization;
using System.Globalization;

namespace VoltaMathEngine.Geometry;

public enum GeometryToolKind { Select, Point, PointOnObject, Line, Segment, Ray, Circle, Arc, Conic, Parabola, Hyperbola, Polygon, Triangle, Circumcircle, Ellipse, RegularPolygon, TriangleCenter, TriangleConstruction, Angle, Parallel, Perpendicular, Midpoint, PerpendicularBisector, AngleBisector, Measure, Transform, Constraint, Locus }
public enum GeometryToolPhase { Idle, AwaitingFirstInput, AwaitingSecondInput, AwaitingThirdInput, Completed, Cancelled }

public sealed record GeometryToolState(GeometryToolKind Tool, GeometryToolPhase Phase, IReadOnlyList<string> InputIds, string? PreviewDefinition = null)
{
    public static GeometryToolState Idle => new GeometryToolState(GeometryToolKind.Select, GeometryToolPhase.Idle, Array.Empty<string>());
    public GeometryToolState Begin(GeometryToolKind tool) => new GeometryToolState(tool, GeometryToolPhase.AwaitingFirstInput, Array.Empty<string>());
    public GeometryToolState AcceptInput(string id)
    {
        if (string.IsNullOrWhiteSpace(id)) throw new ArgumentException("A tool input requires an object identity.", nameof(id));
        var inputs = InputIds.Concat(new[] { id }).ToArray();
        var phase = inputs.Length switch { 1 => GeometryToolPhase.AwaitingSecondInput, 2 => GeometryToolPhase.AwaitingThirdInput, _ => GeometryToolPhase.Completed };
        return new GeometryToolState(Tool, phase, inputs);
    }
    public GeometryToolState Cancel() => new GeometryToolState(Tool, GeometryToolPhase.Cancelled, InputIds, null);
}

public sealed record GeometryWorkspaceSnapshot(
    IReadOnlyList<GeometryConstructionObject> Objects,
    GeometryViewport Viewport,
    IReadOnlyList<string> Selection,
    GeometryToolState ToolState,
    long Revision)
{
    public GeometryWorkspaceSnapshot Validate()
    {
        if (Objects is null || Viewport is null || Selection is null || ToolState is null || Revision < 0) throw new ArgumentException("A geometry workspace snapshot is incomplete.");
        Viewport.Validate();
        foreach (var item in Objects) item.Validate();
        return this;
    }
}

public sealed record GeometryCoordinateInspection(GeometryCoordinate Coordinate, IReadOnlyList<string> ObjectIds, string Provenance);

public sealed class GeometryWorkspace
{
    private readonly GeometryDependencyGraph _graph = new GeometryDependencyGraph();
    private readonly Dictionary<string, GeometryCoordinate> _freePoints = new(StringComparer.Ordinal);
    private readonly List<string> _selection = new();
    private GeometryViewport _viewport;
    private long _revision;

    public GeometryWorkspace(GeometryViewport? viewport = null) => _viewport = (viewport ?? new GeometryViewport(GeometryCoordinate.Approximate(0, 0), 80)).Validate();
    public GeometryDependencyGraph ConstructionGraph => _graph;
    public GeometryViewport Viewport => _viewport;
    public IReadOnlyList<string> Selection => _selection;
    internal IReadOnlyCollection<string> StateObjectIds() => _graph.Objects.Keys.ToArray();
    public GeometryToolState ToolState { get; private set; } = GeometryToolState.Idle;
    public long Revision => _revision;

    public GeometryOperationResult AddFreePoint(string id, GeometryCoordinate coordinate, string? label = null)
    {
        coordinate.Validate();
        if (_freePoints.ContainsKey(id)) return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.InvalidDefinition, "duplicate-identity", "A point identity is already present.", new[] { id }));
        var result = AddObject(new GeometryConstructionObject(new GeometryIdentity(id, label), GeometryObjectKind.Point, GeometryFreedom.Free, new HashSet<string>(StringComparer.Ordinal), new GeometryDefinition($"({coordinate.X.ToString("G17", CultureInfo.InvariantCulture)},{coordinate.Y.ToString("G17", CultureInfo.InvariantCulture)})")));
        if (result.IsSuccess) _freePoints[id] = coordinate;
        return result;
    }

    public GeometryOperationResult AddConstruction(GeometryConstructionObject construction) => AddObject(construction);
    public GeometryOperationResult AddPointOnObject(GeometryPointOnObject construction, GeometryCoordinate coordinate)
    {
        construction.Validate(); coordinate.Validate();
        return AddObject(new GeometryConstructionObject(new GeometryIdentity(construction.Id), GeometryObjectKind.Point, GeometryFreedom.Derived, new[] { construction.ParentId }, new GeometryDefinition($"point-on-{construction.ObjectKind.ToString().ToLowerInvariant()}({construction.ParentId};t={construction.Parameter:G17})")));
    }

    public GeometryOperationResult MoveFreePoint(string id, GeometryCoordinate coordinate)
    {
        coordinate.Validate();
        if (!_freePoints.ContainsKey(id)) return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.InvalidDefinition, "not-free-point", "Only free points can be moved directly.", new[] { id }));
        _freePoints[id] = coordinate;
        _revision = checked(_revision + 1);
        return _graph.InvalidateDependents(id);
    }

    public bool TryGetFreePoint(string id, out GeometryCoordinate coordinate) => _freePoints.TryGetValue(id, out coordinate);

    public GeometryOperationResult UpdateConstruction(GeometryConstructionObject construction)
    {
        var result = _graph.Update(construction);
        if (result.IsSuccess) _revision = checked(_revision + 1);
        return result;
    }

    public GeometryOperationResult DetachToFreePoint(string id)
    {
        if (!_graph.Objects.TryGetValue(id, out var source))
            return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "detach-source-missing", "The object to detach is unavailable.", new[] { id }));
        if (source.Freedom == GeometryFreedom.Free && source.Kind == GeometryObjectKind.Point)
            return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.InvalidDefinition, "already-free-point", "The selected point is already free.", new[] { id }));
        if (source.Definition.Parameters is null || !source.Definition.Parameters.TryGetValue("x", out var xText) || !source.Definition.Parameters.TryGetValue("y", out var yText) || !double.TryParse(xText, System.Globalization.NumberStyles.Float, System.Globalization.CultureInfo.InvariantCulture, out var x) || !double.TryParse(yText, System.Globalization.NumberStyles.Float, System.Globalization.CultureInfo.InvariantCulture, out var y))
            return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.UnsupportedOperation, "detach-no-coordinate", "Only derived point snapshots with finite coordinates can be detached.", new[] { id }));
        var coordinate = GeometryCoordinate.Approximate(x, y);
        var parameters = new Dictionary<string, string>(StringComparer.Ordinal) { ["x"] = x.ToString("G17", System.Globalization.CultureInfo.InvariantCulture), ["y"] = y.ToString("G17", System.Globalization.CultureInfo.InvariantCulture), ["detached-from"] = source.Definition.Expression };
        var candidate = source with { Kind = GeometryObjectKind.Point, Freedom = GeometryFreedom.Free, Dependencies = Array.Empty<string>(), Definition = new GeometryDefinition($"({parameters["x"]},{parameters["y"]})", parameters), Validity = GeometryValidity.Valid, Revision = checked(source.Revision + 1) };
        var result = _graph.Update(candidate);
        if (result.IsSuccess) { _freePoints[id] = coordinate; _revision = checked(_revision + 1); }
        return result;
    }
    public GeometryOperationResult Remove(string id, bool cascade = false)
    {
        var result = _graph.Remove(id, cascade);
        if (result.IsSuccess) { _freePoints.Remove(id); _selection.Remove(id); _revision = checked(_revision + 1); }
        return result;
    }

    public void SetViewport(GeometryViewport viewport) { _viewport = viewport.Validate() with { Revision = checked(_viewport.Revision + 1) }; _revision = checked(_revision + 1); }
    public void SetSelection(IEnumerable<string> ids) { _selection.Clear(); _selection.AddRange(ids.Where(id => _graph.Objects.ContainsKey(id)).Distinct(StringComparer.Ordinal)); }
    public void BeginTool(GeometryToolKind tool) => ToolState = ToolState.Begin(tool);
    public void AcceptToolInput(string id) => ToolState = ToolState.AcceptInput(id);
    public void CancelTool() => ToolState = ToolState.Cancel();
    public void CompleteTool() => ToolState = new GeometryToolState(ToolState.Tool, GeometryToolPhase.Completed, ToolState.InputIds, ToolState.PreviewDefinition);

    public GeometryCoordinateInspection InspectCoordinate(double screenX, double screenY, double width, double height)
    {
        var coordinate = new GeometryCoordinateTransform(_viewport).ToWorld(screenX, screenY, width, height);
        var nearby = _freePoints.Where(pair => Distance(pair.Value, coordinate) <= 10 / (_viewport.PixelsPerWorldUnit * _viewport.DeviceScale)).Select(pair => pair.Key).ToArray();
        return new GeometryCoordinateInspection(coordinate, nearby, "viewport inverse transform");
    }

    public GeometryWorkspaceSnapshot Snapshot() => new GeometryWorkspaceSnapshot(_graph.Objects.Values.ToArray(), _viewport, _selection.ToArray(), ToolState, _revision).Validate();
    public void Restore(GeometryWorkspaceSnapshot snapshot)
    {
        snapshot.Validate(); _graph.Load(snapshot.Objects); _freePoints.Clear(); foreach (var item in snapshot.Objects.Where(item => item.Kind == GeometryObjectKind.Point && item.Freedom == GeometryFreedom.Free)) if (TryParsePoint(item.Definition.Expression, out var coordinate)) _freePoints[item.Identity.Id] = coordinate; _viewport = snapshot.Viewport; _selection.Clear(); _selection.AddRange(snapshot.Selection); ToolState = snapshot.ToolState; _revision = snapshot.Revision;
    }
    public string Serialize(JsonSerializerOptions? options = null) => JsonSerializer.Serialize(Snapshot(), options ?? DefaultJsonOptions);
    public static GeometryWorkspace FromJson(string json, JsonSerializerOptions? options = null)
    {
        var snapshot = JsonSerializer.Deserialize<GeometryWorkspaceSnapshot>(json, options ?? DefaultJsonOptions) ?? throw new JsonException("Geometry workspace JSON produced no snapshot.");
        snapshot.Validate();
        var workspace = new GeometryWorkspace(snapshot.Viewport);
        workspace.Restore(snapshot);
        return workspace;
    }

    internal GeometryOperationResult AddImportedConstruction(GeometryConstructionObject construction)
    {
        var result = AddObject(construction);
        if (result.IsSuccess && construction.Kind == GeometryObjectKind.Point && construction.Freedom == GeometryFreedom.Free && TryParsePoint(construction.Definition.Expression, out var coordinate))
            _freePoints[construction.Identity.Id] = coordinate;
        return result;
    }

    private GeometryOperationResult AddObject(GeometryConstructionObject construction)
    {
        var result = _graph.Add(construction);
        if (result.IsSuccess) _revision = checked(_revision + 1);
        return result;
    }
    private static double Distance(GeometryCoordinate a, GeometryCoordinate b) => Math.Sqrt((a.X - b.X) * (a.X - b.X) + (a.Y - b.Y) * (a.Y - b.Y));
    private static bool TryParsePoint(string expression, out GeometryCoordinate coordinate)
    {
        coordinate = default;
        var text = expression.Trim().TrimStart('(').TrimEnd(')');
        var parts = text.Split(',', StringSplitOptions.TrimEntries);
        return parts.Length == 2 && double.TryParse(parts[0], System.Globalization.NumberStyles.Float, System.Globalization.CultureInfo.InvariantCulture, out var x) && double.TryParse(parts[1], System.Globalization.NumberStyles.Float, System.Globalization.CultureInfo.InvariantCulture, out var y) && (coordinate = GeometryCoordinate.Approximate(x, y)).IsFinite;
    }
    private static JsonSerializerOptions DefaultJsonOptions => new JsonSerializerOptions { WriteIndented = true, Converters = { new JsonStringEnumConverter() } };
}

public sealed record GeometryArc(GeometryCoordinate Center, double Radius, double StartRadians, double SweepRadians)
{
    public GeometryArc Validate()
    {
        Center.Validate();
        if (!double.IsFinite(Radius) || Radius <= 0 || !double.IsFinite(StartRadians) || !double.IsFinite(SweepRadians) || Math.Abs(SweepRadians) > 2 * Math.PI) throw new ArgumentException("An arc requires a positive radius and finite angular bounds.");
        return this;
    }
    public GeometryCoordinate PointAt(double fraction) { Validate(); if (!double.IsFinite(fraction)) throw new ArgumentException("Arc interpolation must be finite."); var angle = StartRadians + SweepRadians * fraction; return GeometryCoordinate.Approximate(Center.X + Radius * Math.Cos(angle), Center.Y + Radius * Math.Sin(angle)); }
}

public static class GeometryConstructionService
{
    public const int MaximumRegularPolygonSides = 1_000_000;
    public static GeometryPoint Midpoint(GeometryPoint first, GeometryPoint second) => new GeometryPoint($"midpoint({first.Id},{second.Id})", GeometryCoordinate.Approximate((first.Coordinate.X + second.Coordinate.X) / 2, (first.Coordinate.Y + second.Coordinate.Y) / 2));
    public static GeometryLine PerpendicularBisector(GeometryPoint first, GeometryPoint second) => new GeometryAnalyticService().PerpendicularThrough($"bisector({first.Id},{second.Id})", new GeometryLine("segment", second.Coordinate.Y - first.Coordinate.Y, first.Coordinate.X - second.Coordinate.X, 0), Midpoint(first, second)).Value!;
    public static GeometryPoint Centroid(IReadOnlyList<GeometryPoint> vertices)
    {
        if (vertices is null || vertices.Count == 0) throw new ArgumentException("A centroid requires vertices.");
        return new GeometryPoint("centroid", GeometryCoordinate.Approximate(vertices.Average(point => point.Coordinate.X), vertices.Average(point => point.Coordinate.Y)));
    }
    public static IReadOnlyList<GeometryPoint> RegularPolygon(GeometryCoordinate center, double radius, int sides, double rotation = 0)
    {
        center.Validate(); if (!double.IsFinite(radius) || radius <= 0 || sides is < 3 or > MaximumRegularPolygonSides || !double.IsFinite(rotation)) throw new ArgumentException("A regular polygon requires a positive radius, 3 to 1,000,000 sides, and a finite rotation.");
        return Enumerable.Range(0, sides).Select(index => { var angle = rotation + index * 2 * Math.PI / sides; return new GeometryPoint($"regular-{index + 1}", GeometryCoordinate.Approximate(center.X + radius * Math.Cos(angle), center.Y + radius * Math.Sin(angle))); }).ToArray();
    }
}
