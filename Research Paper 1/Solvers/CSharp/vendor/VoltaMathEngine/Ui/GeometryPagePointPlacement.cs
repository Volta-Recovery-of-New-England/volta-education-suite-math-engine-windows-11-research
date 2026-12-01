using VoltaMathEngine.Geometry;

namespace VoltaMathEngine.Ui;

/// <summary>The nearest position on one geometry object to a world coordinate.</summary>
/// <param name="Id">The object's identity.</param>
/// <param name="IsPoint">True when the object is a point (free or derived) rather than a curve or region boundary.</param>
/// <param name="Nearest">The closest position on the object, as drawn on the canvas.</param>
/// <param name="Distance">The world distance from the queried coordinate to <paramref name="Nearest"/>.</param>
/// <param name="AttachKind">The point-on-object kind that can follow this object, or null when the object cannot carry an attached point.</param>
/// <param name="AttachParameter">The intrinsic parameter of <paramref name="Nearest"/> for <paramref name="AttachKind"/>.</param>
/// <param name="CanAttach">False when <paramref name="AttachKind"/> exists but cannot represent <paramref name="Nearest"/>.</param>
public sealed record GeometryObjectProjection(string Id, bool IsPoint, GeometryCoordinate Nearest, double Distance, GeometryPointOnObjectKind? AttachKind, double AttachParameter, bool CanAttach);

/// <summary>The point a tool receives for one canvas press or typed coordinate.</summary>
/// <param name="PointId">The free point to use as the tool's next input, or null when none could be resolved.</param>
/// <param name="Created">True when <paramref name="PointId"/> was created for this input rather than reused.</param>
/// <param name="Result">The outcome; on failure it carries the diagnostic shown to the user.</param>
/// <param name="HistoryDepth">The undo depth before this input changed the workspace.</param>
public sealed record GeometryToolPointResolution(string? PointId, bool Created, GeometryOperationResult Result, int HistoryDepth);

public sealed partial class GeometryPage
{
    /// <summary>The canvas hit radius, in device-independent pixels, used for selecting and snapping.</summary>
    public const double HitPixels = 12;

    // Rendered extents of the open conics; hit-testing and snapping cover exactly what is drawn.
    private const double ParabolaChordHalfWidth = 8;
    private const double HyperbolaParameterHalfRange = 3;

    /// <summary>Converts a distance in device-independent pixels to world units for the current viewport.</summary>
    public double PixelsToWorld(double pixels) => pixels / (Workspace.Viewport.PixelsPerWorldUnit * Workspace.Viewport.DeviceScale);

    /// <summary>Selects every object within <paramref name="worldTolerance"/> of a world coordinate, nearest first.</summary>
    public GeometryCoordinateInspection SelectAtWorld(GeometryCoordinate coordinate, double worldTolerance)
    {
        ObjectDisposedException.ThrowIf(_disposed, this);
        var candidates = ProjectOntoObjects(coordinate, worldTolerance).Select(projection => projection.Id).ToArray();
        var inspection = new GeometryCoordinateInspection(coordinate, candidates, "viewport inverse transform");
        Workspace.SetSelection(candidates);
        Refresh("select", null);
        return inspection;
    }

    /// <summary>Projects a world coordinate onto every object within <paramref name="worldTolerance"/>, nearest first.</summary>
    public IReadOnlyList<GeometryObjectProjection> ProjectOntoObjects(GeometryCoordinate coordinate, double worldTolerance)
    {
        ObjectDisposedException.ThrowIf(_disposed, this);
        return Workspace.ConstructionGraph.Objects.Values
            .Select(construction => TryProjectOntoObject(construction, coordinate, out var projection) ? projection : null)
            .Where(projection => projection is not null && projection.Distance <= worldTolerance)
            .Select(projection => projection!)
            .OrderBy(projection => projection.Distance)
            .ThenBy(projection => projection.Id, StringComparer.Ordinal)
            .ToArray();
    }

    /// <summary>
    /// Resolves the free point a tool should take for a press or typed coordinate. An unused free
    /// point within reach is reused. Otherwise a new free point is created: on a nearby derived
    /// point, on the nearest position of a nearby curve when <paramref name="snapToObjects"/> is
    /// set, or at the coordinate itself.
    /// </summary>
    public GeometryToolPointResolution ResolveToolPoint(GeometryCoordinate coordinate, double worldTolerance, bool snapToObjects = true)
    {
        ObjectDisposedException.ThrowIf(_disposed, this);
        var depth = _history.UndoDepth;
        try { coordinate.Validate(); }
        catch (ArgumentException exception) { return Refused(new GeometryDiagnostic(GeometryDiagnosticKind.InvalidCoordinate, "tool-point-invalid", exception.Message), depth); }

        var used = Workspace.ToolState.InputIds;
        var hits = ProjectOntoObjects(coordinate, worldTolerance);
        var freeHits = hits.Where(hit => hit.IsPoint && Workspace.TryGetFreePoint(hit.Id, out _)).ToArray();
        if (freeHits.FirstOrDefault(hit => !used.Contains(hit.Id, StringComparer.Ordinal)) is { } reusable)
            return new GeometryToolPointResolution(reusable.Id, false, GeometryOperationResult.Success(), depth);
        if (freeHits.Length > 0)
            return Refused(new GeometryDiagnostic(GeometryDiagnosticKind.InvalidDefinition, "tool-point-already-used", $"{freeHits[0].Id} is already part of this construction. Choose a different point.", new[] { freeHits[0].Id }), depth);

        var target = coordinate;
        if (hits.FirstOrDefault(hit => hit.IsPoint) is { } derivedPoint) target = derivedPoint.Nearest;
        else if (snapToObjects && hits.Count > 0) target = hits[0].Nearest;

        var id = NextPointId();
        var added = AddPoint(id, target);
        return added.IsSuccess
            ? new GeometryToolPointResolution(id, true, added, depth)
            : new GeometryToolPointResolution(null, false, added, depth);
    }

    /// <summary>
    /// Runs the construction that consumes a resolved point, so one press is one undo step: a
    /// point created for this press is merged into the construction's undo step on success and
    /// removed again on failure.
    /// </summary>
    public GeometryOperationResult CompleteWithPoint(GeometryToolPointResolution resolution, Func<GeometryOperationResult> construction)
    {
        ArgumentNullException.ThrowIfNull(resolution);
        ArgumentNullException.ThrowIfNull(construction);
        var result = construction();
        if (!resolution.Created) return result;
        if (result.IsSuccess)
        {
            _history.CollapseSince(resolution.HistoryDepth);
            return result;
        }
        _history.RevertTo(resolution.HistoryDepth);
        RefreshAllGraphLinks();
        Refresh("tool-point-reverted", result.Diagnostics.Count > 0 ? result.Diagnostics[0].Message : null);
        return result;
    }

    /// <summary>Removes a point created for the current input when the tool cannot use it.</summary>
    public void DiscardCreatedPoint(GeometryToolPointResolution resolution, string message)
    {
        ArgumentNullException.ThrowIfNull(resolution);
        if (resolution.Created) { _history.RevertTo(resolution.HistoryDepth); RefreshAllGraphLinks(); }
        Refresh("tool-point-reverted", message);
    }

    /// <summary>Reports a tool input that could not be used, without changing the workspace.</summary>
    public void ReportToolInputProblem(string message) => Refresh("tool-input-refused", message);

    /// <summary>Places a free point with the Point tool at an exact world coordinate.</summary>
    public GeometryOperationResult AddPointAt(GeometryCoordinate coordinate)
    {
        ObjectDisposedException.ThrowIf(_disposed, this);
        var id = NextPointId();
        var result = AddPoint(id, coordinate);
        if (result.IsSuccess) { Workspace.AcceptToolInput(id); Workspace.CompleteTool(); Refresh("point-tool", null); }
        return result;
    }

    /// <summary>Attaches a point to the nearest supported object within <paramref name="worldTolerance"/> of a world coordinate.</summary>
    public GeometryOperationResult AddPointOnObjectAt(GeometryCoordinate coordinate, double worldTolerance)
    {
        ObjectDisposedException.ThrowIf(_disposed, this);
        if (!double.IsFinite(worldTolerance) || worldTolerance <= 0)
            return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.InvalidCoordinate, "point-on-object-tolerance-invalid", "The point-on-object hit tolerance must be finite and positive."));
        var selected = ProjectOntoObjects(coordinate, worldTolerance).FirstOrDefault(projection => projection.AttachKind is not null);
        if (selected is null)
        {
            var missing = new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "point-on-object-hit-missing", "No supported geometry object was found at the requested canvas position.");
            Refresh("point-on-object-tool", missing.Message);
            return GeometryOperationResult.Failure(missing);
        }
        if (!selected.CanAttach)
        {
            var unsupported = new GeometryDiagnostic(GeometryDiagnosticKind.InvalidDefinition, "point-on-object-position-unsupported", "A point can't be attached to this half of a hyperbola branch yet. Attach it to the other half of the branch.", new[] { selected.Id });
            Refresh("point-on-object-tool", unsupported.Message);
            return GeometryOperationResult.Failure(unsupported);
        }
        return AddPointOnObject(NextPointId(), selected.AttachKind!.Value, selected.Id, selected.AttachParameter);
    }

    private GeometryToolPointResolution Refused(GeometryDiagnostic diagnostic, int depth)
    {
        Refresh("tool-input-refused", diagnostic.Message);
        return new GeometryToolPointResolution(null, false, GeometryOperationResult.Failure(diagnostic), depth);
    }

    private string NextPointId()
    {
        var used = new HashSet<string>(Workspace.StateObjectIds(), StringComparer.Ordinal);
        foreach (var id in Workspace.ConstructionGraph.Objects.Keys) used.Add(id);
        var index = 1;
        string candidate;
        do { candidate = $"P{index++}"; } while (used.Contains(candidate));
        return candidate;
    }

    private bool TryProjectOntoObject(GeometryConstructionObject construction, GeometryCoordinate coordinate, out GeometryObjectProjection projection)
    {
        projection = null!;
        var id = construction.Identity.Id;
        try
        {
            if (TryReadCoordinate(id, out var point))
            {
                projection = new GeometryObjectProjection(id, true, point, Distance(coordinate, point), null, 0, false);
                return true;
            }
            if (TryReadLine(id, out var line))
            {
                var direction = line.Direction.Normalize();
                var denominator = line.A * line.A + line.B * line.B;
                var anchor = GeometryCoordinate.Approximate(-line.A * line.C / denominator, -line.B * line.C / denominator);
                var parameter = GeometryVector.Dot(new GeometryVector(coordinate.X - anchor.X, coordinate.Y - anchor.Y), direction);
                var nearest = GeometryCoordinate.Approximate(anchor.X + parameter * direction.X, anchor.Y + parameter * direction.Y);
                projection = Curve(id, coordinate, nearest, GeometryPointOnObjectKind.Line, parameter);
                return true;
            }
            if (TryReadCircle(id, out var circle))
            {
                var dx = coordinate.X - circle.Center.Coordinate.X;
                var dy = coordinate.Y - circle.Center.Coordinate.Y;
                var angle = GeometryMath.Hypot(dx, dy) > double.Epsilon ? Math.Atan2(dy, dx) : 0;
                var nearest = GeometryCoordinate.Approximate(circle.Center.Coordinate.X + circle.Radius * Math.Cos(angle), circle.Center.Coordinate.Y + circle.Radius * Math.Sin(angle));
                projection = Curve(id, coordinate, nearest, GeometryPointOnObjectKind.Circle, angle);
                return true;
            }
            if (TryReadSegment(id, out var segment))
            {
                var vector = segment.Vector;
                var lengthSquared = GeometryVector.Dot(vector, vector);
                var parameter = lengthSquared <= double.Epsilon ? 0 : Math.Clamp(GeometryVector.Dot(new GeometryVector(coordinate.X - segment.Start.Coordinate.X, coordinate.Y - segment.Start.Coordinate.Y), vector) / lengthSquared, 0, 1);
                var nearest = GeometryCoordinate.Approximate(segment.Start.Coordinate.X + parameter * vector.X, segment.Start.Coordinate.Y + parameter * vector.Y);
                projection = Curve(id, coordinate, nearest, GeometryPointOnObjectKind.Segment, parameter);
                return true;
            }
            if (TryReadRay(id, out var ray))
            {
                var direction = ray.Direction.Normalize();
                var parameter = Math.Max(0, GeometryVector.Dot(new GeometryVector(coordinate.X - ray.Origin.Coordinate.X, coordinate.Y - ray.Origin.Coordinate.Y), direction));
                var nearest = GeometryCoordinate.Approximate(ray.Origin.Coordinate.X + parameter * direction.X, ray.Origin.Coordinate.Y + parameter * direction.Y);
                projection = Curve(id, coordinate, nearest, GeometryPointOnObjectKind.Ray, parameter);
                return true;
            }
            if (TryReadPolygon(id, out var polygon))
            {
                var nearest = NearestOnPolyline(coordinate, polygon.Vertices.Select(vertex => vertex.Coordinate).ToArray(), true);
                if (nearest is null) return false;
                projection = Curve(id, coordinate, nearest.Value, null, 0);
                return true;
            }
            if (TryReadArc(id, out var arc))
            {
                projection = Curve(id, coordinate, NearestOnArc(coordinate, arc), null, 0);
                return true;
            }
            if (TryReadEllipse(id, out var ellipse))
            {
                var parameter = NearestParameter(coordinate, ellipse.PointAt, 0, 2 * Math.PI, 96);
                projection = Curve(id, coordinate, ellipse.PointAt(parameter), GeometryPointOnObjectKind.Ellipse, parameter);
                return true;
            }
            if (TryReadParabola(id, out var parabola))
            {
                // The point-on-object parameter u places a point 2·p·u along the tangent from the vertex, where 2·p is the focus-directrix distance.
                var focusToDirectrix = parabola.FocalParameter;
                var halfRange = ParabolaChordHalfWidth / focusToDirectrix;
                GeometryCoordinate At(double parameter) => new GeometryPointOnObject($"{id}:projection", GeometryPointOnObjectKind.Parabola, id, parameter).Evaluate(parabola);
                var nearestParameter = NearestParameter(coordinate, At, -halfRange, halfRange, 96);
                projection = Curve(id, coordinate, At(nearestParameter), GeometryPointOnObjectKind.Parabola, nearestParameter);
                return true;
            }
            if (TryReadHyperbola(id, out var hyperbola))
            {
                var best = (Distance: double.PositiveInfinity, Branch: 1, Parameter: 0d, Point: default(GeometryCoordinate));
                foreach (var branch in new[] { -1, 1 })
                {
                    var cos = Math.Cos(hyperbola.RotationRadians);
                    var sin = Math.Sin(hyperbola.RotationRadians);
                    GeometryCoordinate At(double parameter)
                    {
                        var localX = branch * hyperbola.TransverseAxis * Math.Cosh(parameter);
                        var localY = hyperbola.ConjugateAxis * Math.Sinh(parameter);
                        return GeometryCoordinate.Approximate(hyperbola.Center.Coordinate.X + localX * cos - localY * sin, hyperbola.Center.Coordinate.Y + localX * sin + localY * cos);
                    }
                    var parameter = NearestParameter(coordinate, At, -HyperbolaParameterHalfRange, HyperbolaParameterHalfRange, 72);
                    var candidate = At(parameter);
                    var distance = Distance(coordinate, candidate);
                    if (distance < best.Distance) best = (distance, branch, parameter, candidate);
                }
                // Attached hyperbola points encode the branch in the parameter's sign, so only the half with a non-negative local parameter is representable.
                var representable = best.Parameter > 0 || best.Parameter == 0 && best.Branch > 0;
                projection = new GeometryObjectProjection(id, false, best.Point, best.Distance, GeometryPointOnObjectKind.Hyperbola, best.Branch * best.Parameter, representable);
                return true;
            }
            if (construction.Kind == GeometryObjectKind.Locus && TryParameter(construction, "count", out var countValue))
            {
                var points = new List<GeometryCoordinate>((int)countValue);
                for (var index = 1; index <= (int)countValue; index++)
                {
                    if (!TryParameter(construction, $"x{index}", out var x) || !TryParameter(construction, $"y{index}", out var y)) return false;
                    points.Add(GeometryCoordinate.Approximate(x, y));
                }
                var nearest = NearestOnPolyline(coordinate, points, false);
                if (nearest is null) return false;
                projection = Curve(id, coordinate, nearest.Value, null, 0);
                return true;
            }
        }
        catch (ArgumentException)
        {
            return false;
        }
        return false;
    }

    private static GeometryObjectProjection Curve(string id, GeometryCoordinate query, GeometryCoordinate nearest, GeometryPointOnObjectKind? attachKind, double parameter) =>
        new(id, false, nearest, Distance(query, nearest), attachKind, parameter, attachKind is not null);

    private static double Distance(GeometryCoordinate first, GeometryCoordinate second) => GeometryMath.Hypot(first.X - second.X, first.Y - second.Y);

    private static GeometryCoordinate NearestOnArc(GeometryCoordinate coordinate, GeometryArc arc)
    {
        var dx = coordinate.X - arc.Center.X;
        var dy = coordinate.Y - arc.Center.Y;
        var sweep = Math.Abs(arc.SweepRadians);
        if (GeometryMath.Hypot(dx, dy) > double.Epsilon)
        {
            var angle = Math.Atan2(dy, dx);
            var travelled = arc.SweepRadians >= 0 ? angle - arc.StartRadians : arc.StartRadians - angle;
            travelled -= 2 * Math.PI * Math.Floor(travelled / (2 * Math.PI));
            if (travelled <= sweep) return arc.PointAt(sweep <= double.Epsilon ? 0 : travelled / sweep);
        }
        var start = arc.PointAt(0);
        var end = arc.PointAt(1);
        return Distance(coordinate, start) <= Distance(coordinate, end) ? start : end;
    }

    private static GeometryCoordinate? NearestOnPolyline(GeometryCoordinate coordinate, IReadOnlyList<GeometryCoordinate> vertices, bool closed)
    {
        if (vertices.Count < 2) return null;
        GeometryCoordinate? best = null;
        var bestDistance = double.PositiveInfinity;
        var edges = closed ? vertices.Count : vertices.Count - 1;
        for (var index = 0; index < edges; index++)
        {
            var start = vertices[index];
            var end = vertices[(index + 1) % vertices.Count];
            var vector = new GeometryVector(end.X - start.X, end.Y - start.Y);
            var lengthSquared = GeometryVector.Dot(vector, vector);
            var parameter = lengthSquared <= double.Epsilon ? 0 : Math.Clamp(GeometryVector.Dot(new GeometryVector(coordinate.X - start.X, coordinate.Y - start.Y), vector) / lengthSquared, 0, 1);
            var nearest = GeometryCoordinate.Approximate(start.X + parameter * vector.X, start.Y + parameter * vector.Y);
            var distance = Distance(coordinate, nearest);
            if (distance < bestDistance) { bestDistance = distance; best = nearest; }
        }
        return best;
    }

    /// <summary>
    /// Finds the curve parameter in [<paramref name="lower"/>, <paramref name="upper"/>] nearest to
    /// a coordinate: dense sampling locates the basin, then golden-section search refines it to
    /// near machine precision within the neighbouring sample interval.
    /// </summary>
    private static double NearestParameter(GeometryCoordinate coordinate, Func<double, GeometryCoordinate> curve, double lower, double upper, int samples)
    {
        double DistanceAt(double parameter) => Distance(coordinate, curve(parameter));
        var step = (upper - lower) / samples;
        var bestIndex = 0;
        var bestDistance = double.PositiveInfinity;
        for (var index = 0; index <= samples; index++)
        {
            var distance = DistanceAt(lower + index * step);
            if (distance < bestDistance) { bestDistance = distance; bestIndex = index; }
        }
        var left = Math.Max(lower, lower + (bestIndex - 1) * step);
        var right = Math.Min(upper, lower + (bestIndex + 1) * step);
        var ratio = (Math.Sqrt(5) - 1) / 2;
        var first = right - ratio * (right - left);
        var second = left + ratio * (right - left);
        var firstDistance = DistanceAt(first);
        var secondDistance = DistanceAt(second);
        for (var iteration = 0; iteration < 80 && right - left > 1e-15 * Math.Max(1, Math.Abs(left)); iteration++)
        {
            if (firstDistance <= secondDistance)
            {
                right = second; second = first; secondDistance = firstDistance;
                first = right - ratio * (right - left); firstDistance = DistanceAt(first);
            }
            else
            {
                left = first; first = second; firstDistance = secondDistance;
                second = left + ratio * (right - left); secondDistance = DistanceAt(second);
            }
        }
        var refined = (left + right) / 2;
        var sampled = lower + bestIndex * step;
        return DistanceAt(refined) <= bestDistance ? refined : sampled;
    }
}
