namespace VoltaMathEngine.Geometry;

public sealed record GeometryClassicalConstructionResult<T>(T? Value, bool IsSuccess, IReadOnlyList<GeometryDiagnostic> Diagnostics)
{
    public static GeometryClassicalConstructionResult<T> Success(T value) => new(value, true, Array.Empty<GeometryDiagnostic>());
    public static GeometryClassicalConstructionResult<T> Failure(params GeometryDiagnostic[] diagnostics) => new(default, false, diagnostics);
}

public sealed class GeometryClassicalConstructionService
{
    public GeometryClassicalConstructionResult<GeometryLine> AngleBisector(GeometryPoint vertex, GeometryPoint first, GeometryPoint second, bool useInternal = true)
    {
        vertex.Validate(); first.Validate(); second.Validate(); var left = new GeometryVector(first.Coordinate.X - vertex.Coordinate.X, first.Coordinate.Y - vertex.Coordinate.Y); var right = new GeometryVector(second.Coordinate.X - vertex.Coordinate.X, second.Coordinate.Y - vertex.Coordinate.Y); if (left.Length <= 1e-12 || right.Length <= 1e-12) return GeometryClassicalConstructionResult<GeometryLine>.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.DegenerateObject, "zero-angle-arm", "An angle bisector requires two nonzero rays.")); var firstUnit = left.Normalize(); var secondUnit = right.Normalize(); var direction = useInternal ? firstUnit + secondUnit : firstUnit - secondUnit; if (direction.Length <= 1e-12) return GeometryClassicalConstructionResult<GeometryLine>.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.DegenerateObject, "opposite-bisector", "The requested angle bisector is undefined for the selected rays.")); var normal = new GeometryVector(-direction.Y, direction.X); return GeometryClassicalConstructionResult<GeometryLine>.Success(new GeometryLine($"angle-bisector({vertex.Id},{first.Id},{second.Id})", normal.X, normal.Y, -(normal.X * vertex.Coordinate.X + normal.Y * vertex.Coordinate.Y), $"angle-bisector({vertex.Id},{first.Id},{second.Id})").Validate());
    }
    public GeometryClassicalConstructionResult<GeometryCircle> Circumcircle(GeometryTriangle triangle)
    {
        triangle.Validate(); var measurement = new GeometryMeasurementService(); var center = measurement.Circumcenter(triangle); var radius = GeometryMath.Hypot(center.Coordinate.X - triangle.A.Coordinate.X, center.Coordinate.Y - triangle.A.Coordinate.Y); return GeometryClassicalConstructionResult<GeometryCircle>.Success(new GeometryCircle($"{triangle.Id}:circumcircle", center, radius, $"circumradius({triangle.Id})").Validate());
    }
    public GeometryClassicalConstructionResult<GeometryCircle> Incircle(GeometryTriangle triangle)
    {
        triangle.Validate(); var measurement = new GeometryMeasurementService(); var center = measurement.Incenter(triangle); var sideA = triangle.C.Coordinate.Y - triangle.B.Coordinate.Y; var sideB = triangle.B.Coordinate.X - triangle.C.Coordinate.X; var side = new GeometryLine("side-a", sideA, sideB, -(sideA * triangle.B.Coordinate.X + sideB * triangle.B.Coordinate.Y)); var radius = Math.Abs(side.Residual(center.Coordinate)) / GeometryMath.Hypot(side.A, side.B); return GeometryClassicalConstructionResult<GeometryCircle>.Success(new GeometryCircle($"{triangle.Id}:incircle", center, radius, $"inradius({triangle.Id})").Validate());
    }
    public GeometryClassicalConstructionResult<GeometryLine> Altitude(GeometryPoint vertex, GeometryPoint first, GeometryPoint second)
    {
        vertex.Validate(); first.Validate(); second.Validate();
        var side = new GeometryLine($"side({first.Id},{second.Id})", second.Coordinate.Y - first.Coordinate.Y, first.Coordinate.X - second.Coordinate.X, 0);
        var result = new GeometryAnalyticService().PerpendicularThrough($"altitude({vertex.Id},{first.Id},{second.Id})", side, vertex);
        return result.IsSuccess && result.Value is { } line
            ? GeometryClassicalConstructionResult<GeometryLine>.Success(line)
            : GeometryClassicalConstructionResult<GeometryLine>.Failure(result.Diagnostics.ToArray());
    }

    public GeometryClassicalConstructionResult<GeometryCircle> NinePointCircle(GeometryTriangle triangle)
    {
        triangle.Validate();
        var measurement = new GeometryMeasurementService();
        var center = measurement.NinePointCenter(triangle);
        var circumcenter = measurement.Circumcenter(triangle);
        var radius = GeometryMath.Hypot(circumcenter.Coordinate.X - triangle.A.Coordinate.X, circumcenter.Coordinate.Y - triangle.A.Coordinate.Y) / 2;
        return GeometryClassicalConstructionResult<GeometryCircle>.Success(new GeometryCircle($"{triangle.Id}:nine-point-circle", center, radius, $"nine-point-radius({triangle.Id})").Validate());
    }
    public GeometryClassicalConstructionResult<GeometryLine> Median(GeometryPoint vertex, GeometryPoint first, GeometryPoint second)
    {
        vertex.Validate(); first.Validate(); second.Validate(); var midpoint = GeometryConstructionService.Midpoint(first, second); return new GeometryAnalyticService().LineThrough($"median({vertex.Id},{first.Id},{second.Id})", vertex, midpoint) is { IsSuccess: true, Value: { } line } ? GeometryClassicalConstructionResult<GeometryLine>.Success(line) : GeometryClassicalConstructionResult<GeometryLine>.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.DegenerateObject, "median-degenerate", "A median could not be constructed from coincident inputs."));
    }
}

public sealed record GeometryRelationshipResult(bool IsProven, string Relationship, double Residual, string Provenance);

public sealed class GeometryRelationshipService
{
    public GeometryRelationshipResult Parallel(GeometryLine first, GeometryLine second, double tolerance = 1e-10) { first.Validate(); second.Validate(); var residual = GeometryVector.Cross(first.Direction, second.Direction); return new GeometryRelationshipResult(Math.Abs(residual) <= tolerance, "parallel", residual, $"parallel({first.Id},{second.Id})"); }
    public GeometryRelationshipResult Perpendicular(GeometryLine first, GeometryLine second, double tolerance = 1e-10) { first.Validate(); second.Validate(); var residual = GeometryVector.Dot(first.Direction, second.Direction); return new GeometryRelationshipResult(Math.Abs(residual) <= tolerance, "perpendicular", residual, $"perpendicular({first.Id},{second.Id})"); }
    public GeometryRelationshipResult EqualLength(GeometrySegment first, GeometrySegment second, double tolerance = 1e-10) { first.Validate(); second.Validate(); var residual = first.Length - second.Length; return new GeometryRelationshipResult(Math.Abs(residual) <= tolerance * Math.Max(1, Math.Max(first.Length, second.Length)), "equal-length", residual, $"equal-length({first.Id},{second.Id})"); }
    public GeometryRelationshipResult CompareAngles(GeometryAngle first, GeometryAngle second, double tolerance = 1e-10)
    {
        if (!double.IsFinite(first.Radians) || !double.IsFinite(second.Radians) || !double.IsFinite(tolerance) || tolerance < 0) throw new ArgumentException("Angle relationship inputs must be finite and tolerance must be nonnegative.");
        var equalResidual = first.Radians - second.Radians;
        var complementaryResidual = first.Radians + second.Radians - Math.PI / 2;
        var supplementaryResidual = first.Radians + second.Radians - Math.PI;
        var scale = Math.Max(1, Math.Max(Math.Abs(first.Radians), Math.Abs(second.Radians)));
        if (Math.Abs(equalResidual) <= tolerance * scale) return new GeometryRelationshipResult(true, "congruent-angle", equalResidual, $"congruent-angle({first.Provenance},{second.Provenance})");
        if (Math.Abs(complementaryResidual) <= tolerance * scale) return new GeometryRelationshipResult(true, "complementary-angle", complementaryResidual, $"complementary-angle({first.Provenance},{second.Provenance})");
        if (Math.Abs(supplementaryResidual) <= tolerance * scale) return new GeometryRelationshipResult(true, "supplementary-angle", supplementaryResidual, $"supplementary-angle({first.Provenance},{second.Provenance})");
        return new GeometryRelationshipResult(false, "unclassified-angle-relationship", Math.Min(Math.Abs(equalResidual), Math.Min(Math.Abs(complementaryResidual), Math.Abs(supplementaryResidual))), $"angle-relationship({first.Provenance},{second.Provenance})");
    }

}