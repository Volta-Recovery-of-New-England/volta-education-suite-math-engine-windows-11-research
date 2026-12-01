using System.Globalization;
using VoltaMathEngine.Application;
using VoltaMathEngine.Geometry;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Ui;

public sealed partial class GeometryPage
{
    public GeometryOperationResult AddPoint(string id, GeometryCoordinate coordinate, string? label = null) => Apply(() => Workspace.AddFreePoint(id, coordinate, label), "add-point");
    public GeometryOperationResult AddConstruction(GeometryConstructionObject construction) => Apply(() => Workspace.AddConstruction(construction), "add-construction");
    public GeometryOperationResult AddPointOnObject(GeometryPointOnObject construction, GeometryCoordinate coordinate) => Apply(() => Workspace.AddPointOnObject(construction, coordinate), "add-point-on-object");

    public GeometryOperationResult AddPointOnObject(string id, GeometryPointOnObjectKind objectKind, string parentId, double parameter)
    {
        var construction = new GeometryPointOnObject(id, objectKind, parentId, parameter);
        try { construction.Validate(); }
        catch (ArgumentException exception) { return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.InvalidDefinition, "point-on-object-invalid", exception.Message, new[] { id, parentId })); }
        if (!TryEvaluatePointOnObject(construction, out var coordinate))
            return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "point-on-object-parent-missing", "The selected parent object is unavailable or does not match the requested point-on-object kind.", new[] { id, parentId }));
        var parameters = new Dictionary<string, string>(StringComparer.Ordinal)
        {
            ["x"] = coordinate.X.ToString("G17", CultureInfo.InvariantCulture),
            ["y"] = coordinate.Y.ToString("G17", CultureInfo.InvariantCulture),
            ["parameter"] = parameter.ToString("G17", CultureInfo.InvariantCulture),
            ["parent-kind"] = objectKind.ToString()
        };
        return AddDerivedConstruction(new GeometryConstructionObject(new GeometryIdentity(id), GeometryObjectKind.Point, GeometryFreedom.Derived, new[] { parentId }, new GeometryDefinition($"point-on-{objectKind.ToString().ToLowerInvariant()}({parentId};t={parameter:G17})", parameters)), "point-on-object-tool");
    }

    public GeometryOperationResult MovePoint(string id, GeometryCoordinate coordinate) { var result = Apply(() => { var moved = Workspace.MoveFreePoint(id, coordinate); return moved.IsSuccess ? RecomputeDependents(id) : moved; }, "move-point"); if (result.IsSuccess) RefreshGraphLinksForSource(id); return result; }
    public GeometryDragResult TryConstrainedDrag(string id, GeometryCoordinate coordinate, GeometryConstraintSystem system, int? branch = null)
    {
        var result = new GeometryConstrainedDragService().TryMove(id, coordinate, system, branch);
        if (result.Applied && result.Points.TryGetValue(id, out var applied)) { _history.Execute(() => Workspace.MoveFreePoint(id, applied)); RefreshGraphLinksForSource(id); }
        Refresh("constrained-drag", result.Resolution == GeometryDragResolution.Applied ? null : (result.Diagnostics.Count > 0 ? result.Diagnostics[0].Message : result.Provenance));
        return result;
    }
    public GeometryCoordinateInspection InspectCoordinate(double screenX, double screenY, double width, double height)
    {
        ObjectDisposedException.ThrowIf(_disposed, this);
        return Workspace.InspectCoordinate(screenX, screenY, width, height);
    }

    public GeometryOperationResult AddPointAtScreen(double screenX, double screenY, double width, double height)
    {
        ObjectDisposedException.ThrowIf(_disposed, this);
        return AddPointAt(Workspace.InspectCoordinate(screenX, screenY, width, height).Coordinate);
    }
    public GeometryOperationResult AddPointOnObjectAtScreen(double screenX, double screenY, double width, double height, double pixelTolerance = 14)
    {
        ObjectDisposedException.ThrowIf(_disposed, this);
        if (!double.IsFinite(pixelTolerance) || pixelTolerance <= 0)
            return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.InvalidCoordinate, "point-on-object-tolerance-invalid", "The point-on-object hit tolerance must be finite and positive."));
        var coordinate = new GeometryCoordinateTransform(Workspace.Viewport).ToWorld(screenX, screenY, width, height);
        return AddPointOnObjectAt(coordinate, PixelsToWorld(pixelTolerance));
    }
    public GeometryOperationResult AcceptToolObject(string id)
    {
        ObjectDisposedException.ThrowIf(_disposed, this);
        if (!Workspace.ConstructionGraph.Objects.ContainsKey(id)) return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.InvalidDefinition, "unknown-identity", "The selected geometry object does not exist.", new[] { id }));
        Workspace.AcceptToolInput(id);
        Refresh("tool-input", null);
        return GeometryOperationResult.Success();
    }

    public GeometryOperationResult AddLineThroughPoints(string firstId, string secondId)
    {
        if (!Workspace.TryGetFreePoint(firstId, out var first) || !Workspace.TryGetFreePoint(secondId, out var second)) return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "line-point-missing", "A line construction requires two available points.", new[] { firstId, secondId }));
        var line = new GeometryAnalyticService().LineThrough(NextConstructionId("L"), new GeometryPoint(firstId, first), new GeometryPoint(secondId, second));
        if (!line.IsSuccess || line.Value is not { } value) return GeometryOperationResult.Failure(line.Diagnostics.ToArray());
        var parameters = new Dictionary<string, string>(StringComparer.Ordinal) { ["a"] = value.A.ToString("G17", CultureInfo.InvariantCulture), ["b"] = value.B.ToString("G17", CultureInfo.InvariantCulture), ["c"] = value.C.ToString("G17", CultureInfo.InvariantCulture) };
        var result = AddConstruction(new GeometryConstructionObject(new GeometryIdentity(value.Id), GeometryObjectKind.Line, GeometryFreedom.Derived, new[] { firstId, secondId }, new GeometryDefinition(value.SourceExpression ?? $"through({firstId},{secondId})", parameters)));
        if (result.IsSuccess) { Workspace.CompleteTool(); Refresh("line-tool", null); }
        return result;
    }
    public GeometryOperationResult AddApproximateLine(string id, GeometryCoordinate first, GeometryCoordinate second)
    {
        first.Validate();
        second.Validate();
        var dx = second.X - first.X;
        var dy = second.Y - first.Y;
        if (GeometryMath.Hypot(dx, dy) <= double.Epsilon)
            return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.DegenerateObject, "line-zero-direction", "An approximate line requires two distinct canvas positions.", new[] { id }));

        var parameters = new Dictionary<string, string>(StringComparer.Ordinal)
        {
            ["a"] = dy.ToString("G17", CultureInfo.InvariantCulture),
            ["b"] = (-dx).ToString("G17", CultureInfo.InvariantCulture),
            ["c"] = (dx * first.Y - dy * first.X).ToString("G17", CultureInfo.InvariantCulture),
            ["approximate"] = bool.TrueString
        };
        var result = AddConstruction(new GeometryConstructionObject(new GeometryIdentity(id), GeometryObjectKind.Line, GeometryFreedom.Free, Array.Empty<string>(), new GeometryDefinition($"approximate-line(({first.X:G17},{first.Y:G17}),({second.X:G17},{second.Y:G17}))", parameters)));
        if (result.IsSuccess) { Workspace.CompleteTool(); Refresh("approximate-line-tool", null); }
        return result;
    }
    public GeometryOperationResult AddApproximateLineThroughPoints(string firstId, string secondId)
    {
        if (!Workspace.TryGetFreePoint(firstId, out var first) || !Workspace.TryGetFreePoint(secondId, out var second))
            return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "approximate-line-point-missing", "An approximate line requires two available points.", new[] { firstId, secondId }));
        var dx = second.X - first.X;
        var dy = second.Y - first.Y;
        if (GeometryMath.Hypot(dx, dy) <= double.Epsilon)
            return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.DegenerateObject, "line-zero-direction", "An approximate line requires two distinct points.", new[] { firstId, secondId }));
        var value = new GeometryLine(NextConstructionId("L"), dy, -dx, dx * first.Y - dy * first.X).Validate();
        var parameters = new Dictionary<string, string>(StringComparer.Ordinal)
        {
            ["a"] = value.A.ToString("G17", CultureInfo.InvariantCulture),
            ["b"] = value.B.ToString("G17", CultureInfo.InvariantCulture),
            ["c"] = value.C.ToString("G17", CultureInfo.InvariantCulture),
            ["approximate"] = bool.TrueString
        };
        var result = AddConstruction(new GeometryConstructionObject(new GeometryIdentity(value.Id), GeometryObjectKind.Line, GeometryFreedom.Derived, new[] { firstId, secondId }, new GeometryDefinition($"approximate-line({firstId},{secondId})", parameters)));
        if (result.IsSuccess) { Workspace.CompleteTool(); Refresh("approximate-line-tool", null); }
        return result;
    }
    public GeometryOperationResult AddCircleFromPoints(string centerId, string edgeId)
    {
        if (!Workspace.TryGetFreePoint(centerId, out var center) || !Workspace.TryGetFreePoint(edgeId, out var edge)) return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "circle-point-missing", "A circle construction requires a center and edge point.", new[] { centerId, edgeId }));
        var circle = new GeometryCircle(NextConstructionId("C"), new GeometryPoint(centerId, center), GeometryMath.Hypot(edge.X - center.X, edge.Y - center.Y));
        if (circle.Radius <= double.Epsilon) return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.DegenerateObject, "circle-zero-radius", "A circle requires distinct center and edge points.", new[] { centerId, edgeId }));
        var parameters = new Dictionary<string, string>(StringComparer.Ordinal) { ["cx"] = center.X.ToString("G17", CultureInfo.InvariantCulture), ["cy"] = center.Y.ToString("G17", CultureInfo.InvariantCulture), ["r"] = circle.Radius.ToString("G17", CultureInfo.InvariantCulture) };
        var result = AddConstruction(new GeometryConstructionObject(new GeometryIdentity(circle.Id), GeometryObjectKind.Circle, GeometryFreedom.Derived, new[] { centerId, edgeId }, new GeometryDefinition($"circle({centerId},{edgeId})", parameters)));
        if (result.IsSuccess) { Workspace.CompleteTool(); Refresh("circle-tool", null); }
        return result;
    }
    public GeometryOperationResult AddArcFromCircleAndPoints(string circleId, string startPointId, string endPointId, bool counterClockwise = true)
    {
        if (!TryReadCircle(circleId, out var circle) || !Workspace.TryGetFreePoint(startPointId, out var start) || !Workspace.TryGetFreePoint(endPointId, out var end))
            return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "arc-input-missing", "An arc requires an available circle and two endpoint points.", new[] { circleId, startPointId, endPointId }));
        var tolerance = 1e-10 * Math.Max(1, circle.Radius);
        var startDistance = GeometryMath.Hypot(start.X - circle.Center.Coordinate.X, start.Y - circle.Center.Coordinate.Y);
        var endDistance = GeometryMath.Hypot(end.X - circle.Center.Coordinate.X, end.Y - circle.Center.Coordinate.Y);
        if (Math.Abs(startDistance - circle.Radius) > tolerance || Math.Abs(endDistance - circle.Radius) > tolerance)
            return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.InvalidDefinition, "arc-endpoint-off-circle", "Arc endpoints must lie on the source circle.", new[] { circleId, startPointId, endPointId }));
        var startRadians = Math.Atan2(start.Y - circle.Center.Coordinate.Y, start.X - circle.Center.Coordinate.X);
        var endRadians = Math.Atan2(end.Y - circle.Center.Coordinate.Y, end.X - circle.Center.Coordinate.X);
        var sweep = endRadians - startRadians;
        if (counterClockwise) { while (sweep < 0) sweep += 2 * Math.PI; }
        else { while (sweep > 0) sweep -= 2 * Math.PI; }
        if (Math.Abs(sweep) <= 1e-12)
            return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.InvalidDefinition, "arc-full-turn-ambiguous", "Distinct arc endpoints are required; use a dedicated full-circle construction for a full turn.", new[] { startPointId, endPointId }));
        var id = NextConstructionId("A");
        var parameters = new Dictionary<string, string>(StringComparer.Ordinal)
        {
            ["cx"] = circle.Center.Coordinate.X.ToString("G17", CultureInfo.InvariantCulture),
            ["cy"] = circle.Center.Coordinate.Y.ToString("G17", CultureInfo.InvariantCulture),
            ["r"] = circle.Radius.ToString("G17", CultureInfo.InvariantCulture),
            ["start"] = startRadians.ToString("G17", CultureInfo.InvariantCulture),
            ["sweep"] = sweep.ToString("G17", CultureInfo.InvariantCulture)
        };
        return AddDerivedConstruction(new GeometryConstructionObject(new GeometryIdentity(id), GeometryObjectKind.Arc, GeometryFreedom.Derived, new[] { circleId, startPointId, endPointId }, new GeometryDefinition($"arc({circleId},{startPointId},{endPointId},{(counterClockwise ? "ccw" : "cw")})", parameters)), "arc-tool");
    }

    public GeometryOperationResult AddSegmentThroughPoints(string firstId, string secondId)
    {
        if (!Workspace.TryGetFreePoint(firstId, out var first) || !Workspace.TryGetFreePoint(secondId, out var second)) return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "segment-point-missing", "A segment construction requires two available points.", new[] { firstId, secondId }));
        var segment = new GeometrySegment(NextConstructionId("S"), new GeometryPoint(firstId, first), new GeometryPoint(secondId, second));
        if (segment.Length <= double.Epsilon) return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.DegenerateObject, "segment-zero-length", "A segment requires distinct endpoints.", new[] { firstId, secondId }));
        var parameters = new Dictionary<string, string>(StringComparer.Ordinal) { ["x1"] = first.X.ToString("G17", CultureInfo.InvariantCulture), ["y1"] = first.Y.ToString("G17", CultureInfo.InvariantCulture), ["x2"] = second.X.ToString("G17", CultureInfo.InvariantCulture), ["y2"] = second.Y.ToString("G17", CultureInfo.InvariantCulture) };
        var result = AddConstruction(new GeometryConstructionObject(new GeometryIdentity(segment.Id), GeometryObjectKind.Segment, GeometryFreedom.Derived, new[] { firstId, secondId }, new GeometryDefinition($"segment({firstId},{secondId})", parameters)));
        if (result.IsSuccess) { Workspace.CompleteTool(); Refresh("segment-tool", null); }
        return result;
    }

    public GeometryOperationResult AddRayThroughPoints(string originId, string edgeId)
    {
        if (!Workspace.TryGetFreePoint(originId, out var origin) || !Workspace.TryGetFreePoint(edgeId, out var edge)) return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "ray-point-missing", "A ray construction requires two available points.", new[] { originId, edgeId }));
        var direction = new GeometryVector(edge.X - origin.X, edge.Y - origin.Y);
        if (direction.Length <= double.Epsilon) return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.DegenerateObject, "ray-zero-direction", "A ray requires distinct origin and edge points.", new[] { originId, edgeId }));
        var ray = new GeometryRay(NextConstructionId("R"), new GeometryPoint(originId, origin), direction);
        var parameters = new Dictionary<string, string>(StringComparer.Ordinal) { ["ox"] = origin.X.ToString("G17", CultureInfo.InvariantCulture), ["oy"] = origin.Y.ToString("G17", CultureInfo.InvariantCulture), ["dx"] = direction.X.ToString("G17", CultureInfo.InvariantCulture), ["dy"] = direction.Y.ToString("G17", CultureInfo.InvariantCulture) };
        var result = AddConstruction(new GeometryConstructionObject(new GeometryIdentity(ray.Id), GeometryObjectKind.Ray, GeometryFreedom.Derived, new[] { originId, edgeId }, new GeometryDefinition($"ray({originId},{edgeId})", parameters)));
        if (result.IsSuccess) { Workspace.CompleteTool(); Refresh("ray-tool", null); }
        return result;
    }
    public GeometryOperationResult AddPolygonFromPoints(IReadOnlyList<string> pointIds)
    {
        if (pointIds is null || pointIds.Count < 3) return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.InvalidDefinition, "polygon-point-count", "A polygon construction requires at least three points.", pointIds ?? Array.Empty<string>()));
        var points = new List<GeometryPoint>(pointIds.Count);
        foreach (var pointId in pointIds)
        {
            if (!Workspace.TryGetFreePoint(pointId, out var coordinate)) return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "polygon-point-missing", "A polygon construction requires available points.", pointIds));
            points.Add(new GeometryPoint(pointId, coordinate));
        }
        GeometryPolygon polygon;
        try { polygon = new GeometryPolygon(NextConstructionId("G"), points).Validate(); }
        catch (ArgumentException exception) { return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.DegenerateObject, "polygon-invalid", exception.Message, pointIds)); }
        var parameters = new Dictionary<string, string>(StringComparer.Ordinal) { ["count"] = points.Count.ToString(CultureInfo.InvariantCulture) };
        for (var index = 0; index < points.Count; index++)
        {
            parameters[$"x{index + 1}"] = points[index].Coordinate.X.ToString("G17", CultureInfo.InvariantCulture);
            parameters[$"y{index + 1}"] = points[index].Coordinate.Y.ToString("G17", CultureInfo.InvariantCulture);
        }
        var result = AddConstruction(new GeometryConstructionObject(new GeometryIdentity(polygon.Id), GeometryObjectKind.Polygon, GeometryFreedom.Derived, pointIds.ToArray(), new GeometryDefinition($"polygon({string.Join(",", pointIds)})", parameters)));
        if (result.IsSuccess) { Workspace.CompleteTool(); Refresh("polygon-tool", null); }
        return result;
    }
    public GeometryOperationResult AddTriangleFromPoints(string firstId, string secondId, string thirdId)
    {
        if (!TryGetTriangle(firstId, secondId, thirdId, out var triangle, out var failure)) return failure!;
        var id = NextConstructionId("G");
        var parameters = new Dictionary<string, string>(StringComparer.Ordinal)
        {
            ["count"] = "3",
            ["x1"] = triangle.A.Coordinate.X.ToString("G17", CultureInfo.InvariantCulture),
            ["y1"] = triangle.A.Coordinate.Y.ToString("G17", CultureInfo.InvariantCulture),
            ["x2"] = triangle.B.Coordinate.X.ToString("G17", CultureInfo.InvariantCulture),
            ["y2"] = triangle.B.Coordinate.Y.ToString("G17", CultureInfo.InvariantCulture),
            ["x3"] = triangle.C.Coordinate.X.ToString("G17", CultureInfo.InvariantCulture),
            ["y3"] = triangle.C.Coordinate.Y.ToString("G17", CultureInfo.InvariantCulture)
        };
        var result = AddConstruction(new GeometryConstructionObject(new GeometryIdentity(id), GeometryObjectKind.Triangle, GeometryFreedom.Derived, new[] { firstId, secondId, thirdId }, new GeometryDefinition($"triangle({firstId},{secondId},{thirdId})", parameters)));
        if (result.IsSuccess) { Workspace.CompleteTool(); Refresh("triangle-tool", null); }
        return result;
    }
    public GeometryOperationResult AddAngleFromPoints(string firstId, string vertexId, string secondId, bool directed = false)
    {
        if (!Workspace.TryGetFreePoint(firstId, out var first) || !Workspace.TryGetFreePoint(vertexId, out var vertex) || !Workspace.TryGetFreePoint(secondId, out var second)) return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "angle-point-missing", "An angle construction requires three available points.", new[] { firstId, vertexId, secondId }));
        var angle = new GeometryMeasurementService().Angle($"angle({firstId},{vertexId},{secondId})", new GeometryPoint(vertexId, vertex), new GeometryPoint(firstId, first), new GeometryPoint(secondId, second), directed);
        if (!angle.IsSuccess || angle.Value is not { } value) return GeometryOperationResult.Failure(angle.Diagnostics.ToArray());
        var parameters = new Dictionary<string, string>(StringComparer.Ordinal) { ["vx"] = vertex.X.ToString("G17", CultureInfo.InvariantCulture), ["vy"] = vertex.Y.ToString("G17", CultureInfo.InvariantCulture), ["x1"] = first.X.ToString("G17", CultureInfo.InvariantCulture), ["y1"] = first.Y.ToString("G17", CultureInfo.InvariantCulture), ["x2"] = second.X.ToString("G17", CultureInfo.InvariantCulture), ["y2"] = second.Y.ToString("G17", CultureInfo.InvariantCulture), ["radians"] = value.Radians.ToString("G17", CultureInfo.InvariantCulture), ["directed"] = directed.ToString(CultureInfo.InvariantCulture) };
        var id = NextConstructionId("A");
        var result = AddConstruction(new GeometryConstructionObject(new GeometryIdentity(id), GeometryObjectKind.Measurement, GeometryFreedom.Derived, new[] { firstId, vertexId, secondId }, new GeometryDefinition(value.Provenance, parameters)));
        if (result.IsSuccess) { Workspace.CompleteTool(); Refresh("angle-tool", null); }
        return result;
    }
    public GeometryOperationResult AddRegularPolygonFromCenterAndPoint(string centerId, string edgeId, int sides, double rotation = 0)
    {
        if (!Workspace.TryGetFreePoint(centerId, out var center) || !Workspace.TryGetFreePoint(edgeId, out var edge)) return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "regular-polygon-point-missing", "A regular polygon requires a center and edge point.", new[] { centerId, edgeId }));
        if (sides is < 3 or > GeometryConstructionService.MaximumRegularPolygonSides || !double.IsFinite(rotation)) return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.InvalidDefinition, "regular-polygon-parameters", "A regular polygon requires 3 to 1,000,000 sides and a finite rotation.", new[] { centerId, edgeId }));
        var radius = GeometryMath.Hypot(edge.X - center.X, edge.Y - center.Y);
        if (radius <= double.Epsilon) return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.DegenerateObject, "regular-polygon-zero-radius", "A regular polygon requires distinct center and edge points.", new[] { centerId, edgeId }));
        var effectiveRotation = Math.Atan2(edge.Y - center.Y, edge.X - center.X);
        var vertices = GeometryConstructionService.RegularPolygon(GeometryCoordinate.Approximate(center.X, center.Y), radius, sides, effectiveRotation);
        var id = NextConstructionId("G");
        var parameters = new Dictionary<string, string>(StringComparer.Ordinal) { ["count"] = sides.ToString(CultureInfo.InvariantCulture), ["center-x"] = center.X.ToString("G17", CultureInfo.InvariantCulture), ["center-y"] = center.Y.ToString("G17", CultureInfo.InvariantCulture), ["radius"] = radius.ToString("G17", CultureInfo.InvariantCulture), ["rotation"] = effectiveRotation.ToString("G17", CultureInfo.InvariantCulture) };
        for (var index = 0; index < vertices.Count; index++) { parameters[$"x{index + 1}"] = vertices[index].Coordinate.X.ToString("G17", CultureInfo.InvariantCulture); parameters[$"y{index + 1}"] = vertices[index].Coordinate.Y.ToString("G17", CultureInfo.InvariantCulture); }
        var result = AddConstruction(new GeometryConstructionObject(new GeometryIdentity(id), GeometryObjectKind.Polygon, GeometryFreedom.Derived, new[] { centerId, edgeId }, new GeometryDefinition($"regular-polygon({centerId},{edgeId},{sides})", parameters)));
        if (result.IsSuccess) { Workspace.CompleteTool(); Refresh("regular-polygon-tool", null); }
        return result;
    }

    public GeometryOperationResult AddTriangleCenterFromPoints(string firstId, string secondId, string thirdId, string centerKind)
    {
        if (!Workspace.TryGetFreePoint(firstId, out var first) || !Workspace.TryGetFreePoint(secondId, out var second) || !Workspace.TryGetFreePoint(thirdId, out var third)) return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "triangle-point-missing", "A triangle center requires three available points.", new[] { firstId, secondId, thirdId }));
        if (string.IsNullOrWhiteSpace(centerKind)) return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.InvalidDefinition, "triangle-center-kind", "A triangle center requires a named center kind.", new[] { firstId, secondId, thirdId }));
        GeometryPoint center;
        try
        {
            var triangle = new GeometryTriangle("triangle", new GeometryPoint(firstId, first), new GeometryPoint(secondId, second), new GeometryPoint(thirdId, third)).Validate();
            center = centerKind.Trim().ToLowerInvariant() switch
            {
                "centroid" => new GeometryMeasurementService().Centroid(triangle),
                "incenter" => new GeometryMeasurementService().Incenter(triangle),
                "orthocenter" => new GeometryMeasurementService().Orthocenter(triangle),
                "circumcenter" => new GeometryMeasurementService().Circumcenter(triangle),
                "nine-point-center" => new GeometryMeasurementService().NinePointCenter(triangle),
                _ => throw new ArgumentException("The triangle center kind is not supported.")
            };
        }
        catch (ArgumentException exception) { return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.DegenerateObject, "triangle-center-invalid", exception.Message, new[] { firstId, secondId, thirdId })); }
        var id = NextConstructionId("T");
        var parameters = new Dictionary<string, string>(StringComparer.Ordinal) { ["x"] = center.Coordinate.X.ToString("G17", CultureInfo.InvariantCulture), ["y"] = center.Coordinate.Y.ToString("G17", CultureInfo.InvariantCulture), ["center-kind"] = centerKind.Trim().ToLowerInvariant() };
        var result = AddConstruction(new GeometryConstructionObject(new GeometryIdentity(id), GeometryObjectKind.Derived, GeometryFreedom.Derived, new[] { firstId, secondId, thirdId }, new GeometryDefinition($"triangle-center({centerKind.Trim().ToLowerInvariant()},{firstId},{secondId},{thirdId})", parameters)));
        if (result.IsSuccess) { Workspace.CompleteTool(); Refresh("triangle-center-tool", null); }
        return result;
    }
}
