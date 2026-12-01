using System.Globalization;
using VoltaMathEngine.Application;
using VoltaMathEngine.Geometry;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Ui;

public sealed partial class GeometryPage
{
    public GeometryOperationResult AddRotationTransformation(string centerId, double radians)
    {
        if (!Workspace.TryGetFreePoint(centerId, out var center) || !double.IsFinite(radians))
            return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.InvalidDefinition, "rotation-transform-invalid", "A rotation transformation requires an available center and finite angle.", new[] { centerId }));
        return AddTransformationObject(new GeometryTransformationService().Rotation(center, radians), new[] { centerId });
    }

    public GeometryOperationResult AddReflectionTransformation(string mirrorId)
    {
        if (!TryReadLine(mirrorId, out var mirror))
            return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "reflection-transform-missing", "A reflection transformation requires an available mirror line.", new[] { mirrorId }));
        return AddTransformationObject(new GeometryTransformationService().Reflection(mirror), new[] { mirrorId });
    }

    public GeometryOperationResult AddDilationTransformation(string centerId, double factor)
    {
        if (!Workspace.TryGetFreePoint(centerId, out var center) || !double.IsFinite(factor))
            return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.InvalidDefinition, "dilation-transform-invalid", "A dilation transformation requires an available center and finite factor.", new[] { centerId }));
        return AddTransformationObject(new GeometryTransformationService().Dilation(center, factor), new[] { centerId });
    }

    public GeometryOperationResult AddAffineTransformation(double m11, double m12, double m21, double m22, double tx, double ty)
    {
        var transform = new GeometryAffineTransform(m11, m12, m21, m22, tx, ty, "affine").Validate();
        return AddTransformationObject(transform, Array.Empty<string>());
    }

    public GeometryOperationResult AddTransformedLine(string sourceId, string transformationId)
    {
        if (!TryReadTransform(transformationId, out var transform) || !TryReadLine(sourceId, out var source))
            return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "transformed-line-missing", "A transformed line requires available source and transformation objects.", new[] { sourceId, transformationId }));
        var inverse = transform.Inverse();
        if (!inverse.IsSuccess)
            return GeometryOperationResult.Failure(inverse.Diagnostics.ToArray());
        var anchor = Math.Abs(source.B) > Math.Abs(source.A)
            ? GeometryCoordinate.Approximate(0, -source.C / source.B)
            : GeometryCoordinate.Approximate(-source.C / source.A, 0);
        var transformedFirst = transform.Apply(anchor);
        var direction = source.Direction;
        var transformedSecond = transform.Apply(GeometryCoordinate.Approximate(anchor.X + direction.X, anchor.Y + direction.Y));
        var id = NextConstructionId("Y");
        var line = new GeometryAnalyticService().LineThrough(id, new GeometryPoint($"{id}:a", transformedFirst), new GeometryPoint($"{id}:b", transformedSecond));
        if (!line.IsSuccess || line.Value is not { } value) return GeometryOperationResult.Failure(line.Diagnostics.ToArray());
        var parameters = new Dictionary<string, string>(StringComparer.Ordinal) { ["a"] = value.A.ToString("G17", CultureInfo.InvariantCulture), ["b"] = value.B.ToString("G17", CultureInfo.InvariantCulture), ["c"] = value.C.ToString("G17", CultureInfo.InvariantCulture), ["provenance"] = $"transform({transformationId},{sourceId})" };
        return AddTransformedConstruction(new GeometryConstructionObject(new GeometryIdentity(id), GeometryObjectKind.Line, GeometryFreedom.Derived, new[] { sourceId, transformationId }, new GeometryDefinition($"transform({transformationId},{sourceId})", parameters)));
    }

    public GeometryOperationResult AddTransformedSegment(string sourceId, string transformationId)
    {
        if (!TryReadTransform(transformationId, out var transform) || !TryReadSegment(sourceId, out var source))
            return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "transformed-segment-missing", "A transformed segment requires available source and transformation objects.", new[] { sourceId, transformationId }));
        var start = transform.Apply(source.Start.Coordinate);
        var end = transform.Apply(source.End.Coordinate);
        var id = NextConstructionId("Y");
        var parameters = new Dictionary<string, string>(StringComparer.Ordinal) { ["x1"] = start.X.ToString("G17", CultureInfo.InvariantCulture), ["y1"] = start.Y.ToString("G17", CultureInfo.InvariantCulture), ["x2"] = end.X.ToString("G17", CultureInfo.InvariantCulture), ["y2"] = end.Y.ToString("G17", CultureInfo.InvariantCulture), ["provenance"] = $"transform({transformationId},{sourceId})" };
        return AddTransformedConstruction(new GeometryConstructionObject(new GeometryIdentity(id), GeometryObjectKind.Segment, GeometryFreedom.Derived, new[] { sourceId, transformationId }, new GeometryDefinition($"transform({transformationId},{sourceId})", parameters)));
    }

    public GeometryOperationResult AddTransformedRay(string sourceId, string transformationId)
    {
        if (!TryReadTransform(transformationId, out var transform) || !TryReadRay(sourceId, out var source))
            return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "transformed-ray-missing", "A transformed ray requires available source and transformation objects.", new[] { sourceId, transformationId }));
        var origin = transform.Apply(source.Origin.Coordinate);
        var direction = ApplyLinear(transform, source.Direction);
        if (direction.Length <= double.Epsilon)
            return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.DegenerateObject, "transformed-ray-degenerate", "The transformation collapses the ray direction.", new[] { sourceId, transformationId }));
        var id = NextConstructionId("Y");
        var parameters = new Dictionary<string, string>(StringComparer.Ordinal) { ["ox"] = origin.X.ToString("G17", CultureInfo.InvariantCulture), ["oy"] = origin.Y.ToString("G17", CultureInfo.InvariantCulture), ["dx"] = direction.X.ToString("G17", CultureInfo.InvariantCulture), ["dy"] = direction.Y.ToString("G17", CultureInfo.InvariantCulture), ["provenance"] = $"transform({transformationId},{sourceId})" };
        return AddTransformedConstruction(new GeometryConstructionObject(new GeometryIdentity(id), GeometryObjectKind.Ray, GeometryFreedom.Derived, new[] { sourceId, transformationId }, new GeometryDefinition($"transform({transformationId},{sourceId})", parameters)));
    }

    public GeometryOperationResult AddTransformedCircleAsConic(string sourceId, string transformationId)
    {
        if (!TryReadTransform(transformationId, out var transform) || !TryReadCircle(sourceId, out var source))
            return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "transformed-conic-missing", "A transformed conic requires available source and transformation objects.", new[] { sourceId, transformationId }));
        var quadratic = new GeometryQuadraticConic(1, 0, 1, -2 * source.Center.Coordinate.X, -2 * source.Center.Coordinate.Y, source.Center.Coordinate.X * source.Center.Coordinate.X + source.Center.Coordinate.Y * source.Center.Coordinate.Y - source.Radius * source.Radius, $"circle({sourceId})");
        var transformed = new GeometryAffineConicService().Transform(quadratic, transform);
        if (!transformed.IsSuccess || transformed.Value is not { } value) return GeometryOperationResult.Failure(transformed.Diagnostics.ToArray());
        var classification = new GeometryConicClassifier().Classify(value);
        var parameters = new Dictionary<string, string>(StringComparer.Ordinal)
        {
            ["a"] = value.A.ToString("G17", CultureInfo.InvariantCulture), ["b"] = value.B.ToString("G17", CultureInfo.InvariantCulture), ["c"] = value.C.ToString("G17", CultureInfo.InvariantCulture),
            ["d"] = value.D.ToString("G17", CultureInfo.InvariantCulture), ["e"] = value.E.ToString("G17", CultureInfo.InvariantCulture), ["f"] = value.F.ToString("G17", CultureInfo.InvariantCulture),
            ["classification"] = classification.Kind.ToString(), ["degenerate"] = classification.IsDegenerate.ToString(), ["provenance"] = value.SourceExpression
        };
        if (classification.Center is { } center) { parameters["center-x"] = center.X.ToString("G17", CultureInfo.InvariantCulture); parameters["center-y"] = center.Y.ToString("G17", CultureInfo.InvariantCulture); }
        var id = NextConstructionId("Q");
        var result = AddConstruction(new GeometryConstructionObject(new GeometryIdentity(id), GeometryObjectKind.Conic, GeometryFreedom.Derived, new[] { sourceId, transformationId }, new GeometryDefinition(value.SourceExpression, parameters)));
        if (result.IsSuccess) { Workspace.CompleteTool(); Refresh("transformed-conic-tool", null); }
        return result;
    }
    public GeometryOperationResult AddTransformedConicAsConic(string sourceId, string transformationId)
    {
        if (!TryReadTransform(transformationId, out var transform) || !TryReadConicQuadratic(sourceId, out var source))
            return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "transformed-conic-missing", "A transformed conic requires an available supported conic and transformation.", new[] { sourceId, transformationId }));
        var transformed = new GeometryAffineConicService().Transform(source, transform);
        if (!transformed.IsSuccess || transformed.Value is not { } value) return GeometryOperationResult.Failure(transformed.Diagnostics.ToArray());
        return AddTransformedQuadraticConic(value, sourceId, transformationId);
    }
    public GeometryOperationResult AddTransformedCircle(string sourceId, string transformationId)
    {
        if (!TryReadTransform(transformationId, out var transform) || !TryReadCircle(sourceId, out var source))
            return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "transformed-circle-missing", "A transformed circle requires available source and transformation objects.", new[] { sourceId, transformationId }));
        var first = new GeometryVector(transform.M11, transform.M21);
        var second = new GeometryVector(transform.M12, transform.M22);
        var scale = first.Length;
        if (scale <= double.Epsilon || Math.Abs(first.Length - second.Length) > 1e-10 * Math.Max(1, scale) || Math.Abs(GeometryVector.Dot(first, second)) > 1e-10 * Math.Max(1, scale * scale))
            return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.UnsupportedOperation, "circle-transform-not-similarity", "A general affine transformation maps a circle to a conic; use a conic result for non-similarity transforms.", new[] { sourceId, transformationId }));
        var center = transform.Apply(source.Center.Coordinate);
        var id = NextConstructionId("Y");
        var parameters = new Dictionary<string, string>(StringComparer.Ordinal) { ["cx"] = center.X.ToString("G17", CultureInfo.InvariantCulture), ["cy"] = center.Y.ToString("G17", CultureInfo.InvariantCulture), ["r"] = (source.Radius * scale).ToString("G17", CultureInfo.InvariantCulture), ["provenance"] = $"transform({transformationId},{sourceId})" };
        return AddTransformedConstruction(new GeometryConstructionObject(new GeometryIdentity(id), GeometryObjectKind.Circle, GeometryFreedom.Derived, new[] { sourceId, transformationId }, new GeometryDefinition($"transform({transformationId},{sourceId})", parameters)));
    }

    public GeometryOperationResult AddTransformedPolygon(string sourceId, string transformationId)
    {
        if (!TryReadTransform(transformationId, out var transform) || !TryReadPolygon(sourceId, out var source))
            return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "transformed-polygon-missing", "A transformed polygon requires available source and transformation objects.", new[] { sourceId, transformationId }));
        var transformed = source.Vertices.Select(point => new GeometryPoint($"{sourceId}:{point.Id}", transform.Apply(point.Coordinate))).ToArray();
        try { new GeometryPolygon("transformed", transformed).Validate(); }
        catch (ArgumentException exception) { return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.DegenerateObject, "transformed-polygon-invalid", exception.Message, new[] { sourceId, transformationId })); }
        var id = NextConstructionId("Y");
        var parameters = new Dictionary<string, string>(StringComparer.Ordinal) { ["count"] = transformed.Length.ToString(CultureInfo.InvariantCulture), ["provenance"] = $"transform({transformationId},{sourceId})" };
        for (var index = 0; index < transformed.Length; index++) { parameters[$"x{index + 1}"] = transformed[index].Coordinate.X.ToString("G17", CultureInfo.InvariantCulture); parameters[$"y{index + 1}"] = transformed[index].Coordinate.Y.ToString("G17", CultureInfo.InvariantCulture); }
        var transformedKind = Workspace.ConstructionGraph.Objects.TryGetValue(sourceId, out var sourceConstruction) && sourceConstruction.Kind == GeometryObjectKind.Triangle ? GeometryObjectKind.Triangle : GeometryObjectKind.Polygon; return AddTransformedConstruction(new GeometryConstructionObject(new GeometryIdentity(id), transformedKind, GeometryFreedom.Derived, new[] { sourceId, transformationId }, new GeometryDefinition($"transform({transformationId},{sourceId})", parameters)));
    }

    private GeometryOperationResult AddTransformedConstruction(GeometryConstructionObject construction)
    {
        var result = AddConstruction(construction);
        if (result.IsSuccess) { Workspace.CompleteTool(); Refresh("transformation-tool", null); }
        return result;
    }

    private static GeometryVector ApplyLinear(GeometryAffineTransform transform, GeometryVector vector) =>
        new(transform.M11 * vector.X + transform.M12 * vector.Y, transform.M21 * vector.X + transform.M22 * vector.Y);
}
