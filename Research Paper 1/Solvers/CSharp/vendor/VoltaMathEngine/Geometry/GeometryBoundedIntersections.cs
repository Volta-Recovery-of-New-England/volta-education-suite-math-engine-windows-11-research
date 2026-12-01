namespace VoltaMathEngine.Geometry;

public sealed class GeometryBoundedIntersectionService
{
    public GeometryAnalyticResult<GeometryIntersection> SegmentSegment(GeometrySegment first, GeometrySegment second, double tolerance = 1e-10)
    {
        first.Validate(); second.Validate(); var firstLine = Line(first); var secondLine = Line(second); var result = new GeometryAnalyticService().Intersect(firstLine, secondLine, tolerance); if (result.Value is null) return result;
        if (result.Value.Kind == GeometryIntersectionKind.Point) return result.Value.Points.Count == 1 && first.Contains(result.Value.Points[0].Coordinate, tolerance) && second.Contains(result.Value.Points[0].Coordinate, tolerance) ? result : GeometryAnalyticResult<GeometryIntersection>.Success(GeometryIntersection.None($"segment-segment({first.Id},{second.Id})"));
        if (result.Value.Kind != GeometryIntersectionKind.Coincident) return result;
        var candidates = new[] { first.Start, first.End, second.Start, second.End }.Where(point => first.Contains(point.Coordinate, tolerance) && second.Contains(point.Coordinate, tolerance)).DistinctBy(point => point.Coordinate).ToArray(); return GeometryAnalyticResult<GeometryIntersection>.Success(candidates.Length switch { 0 => GeometryIntersection.None($"segment-segment({first.Id},{second.Id})"), 1 => new GeometryIntersection(GeometryIntersectionKind.Point, candidates, $"segment-segment({first.Id},{second.Id})"), _ => new GeometryIntersection(GeometryIntersectionKind.Overlap, candidates, $"segment-segment({first.Id},{second.Id})") });
    }
    public GeometryAnalyticResult<GeometryIntersection> RayLine(GeometryRay ray, GeometryLine line, double tolerance = 1e-10)
    {
        ray.Validate(); line.Validate(); var result = new GeometryAnalyticService().Intersect(Line(ray), line, tolerance); if (result.Value is null || result.Value.Kind != GeometryIntersectionKind.Point) return result; return ray.Contains(result.Value.Points[0].Coordinate, tolerance) ? result : GeometryAnalyticResult<GeometryIntersection>.Success(GeometryIntersection.None($"ray-line({ray.Id},{line.Id})"));
    }
    public GeometryAnalyticResult<GeometryIntersection> SegmentRay(GeometrySegment segment, GeometryRay ray, double tolerance = 1e-10)
    {
        segment.Validate(); ray.Validate(); var result = new GeometryAnalyticService().Intersect(Line(segment), Line(ray), tolerance); if (result.Value is null || result.Value.Kind != GeometryIntersectionKind.Point) return result; return segment.Contains(result.Value.Points[0].Coordinate, tolerance) && ray.Contains(result.Value.Points[0].Coordinate, tolerance) ? result : GeometryAnalyticResult<GeometryIntersection>.Success(GeometryIntersection.None($"segment-ray({segment.Id},{ray.Id})"));
    }
    private static GeometryLine Line(GeometrySegment segment) => new GeometryLine($"line:{segment.Id}", segment.Start.Coordinate.Y - segment.End.Coordinate.Y, segment.End.Coordinate.X - segment.Start.Coordinate.X, -(segment.Start.Coordinate.Y - segment.End.Coordinate.Y) * segment.Start.Coordinate.X - (segment.End.Coordinate.X - segment.Start.Coordinate.X) * segment.Start.Coordinate.Y).Validate();
    private static GeometryLine Line(GeometryRay ray) { var direction = ray.Direction; return new GeometryLine($"line:{ray.Id}", -direction.Y, direction.X, direction.Y * ray.Origin.Coordinate.X - direction.X * ray.Origin.Coordinate.Y).Validate(); }
}