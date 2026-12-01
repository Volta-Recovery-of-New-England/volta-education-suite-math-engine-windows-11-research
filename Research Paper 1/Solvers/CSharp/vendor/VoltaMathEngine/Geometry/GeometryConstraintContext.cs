namespace VoltaMathEngine.Geometry;

public sealed record GeometryConstraintContext(
    IReadOnlyDictionary<string, GeometryCoordinate> Points,
    IReadOnlyDictionary<string, GeometryLine> Lines,
    IReadOnlyDictionary<string, GeometrySegment> Segments,
    IReadOnlyDictionary<string, GeometryCircle> Circles)
{
    public GeometryConstraintContext Validate()
    {
        if (Points is null || Lines is null || Segments is null || Circles is null)
            throw new ArgumentException("A geometry constraint context requires all object maps.");
        foreach (var point in Points.Values) point.Validate();
        foreach (var line in Lines.Values) line.Validate();
        foreach (var segment in Segments.Values) segment.Validate();
        foreach (var circle in Circles.Values) circle.Validate();
        return this;
    }

    public static GeometryConstraintContext FromPoints(IReadOnlyDictionary<string, GeometryCoordinate> points) =>
        new(points, new Dictionary<string, GeometryLine>(StringComparer.Ordinal), new Dictionary<string, GeometrySegment>(StringComparer.Ordinal), new Dictionary<string, GeometryCircle>(StringComparer.Ordinal));
}