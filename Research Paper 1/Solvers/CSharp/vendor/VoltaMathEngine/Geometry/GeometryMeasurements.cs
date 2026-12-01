using VoltaMathEngine.Numerics;
namespace VoltaMathEngine.Geometry;

public sealed record GeometryTriangle(string Id, GeometryPoint A, GeometryPoint B, GeometryPoint C)
{
    public GeometryTriangle Validate()
    {
        if (string.IsNullOrWhiteSpace(Id)) throw new ArgumentException("A triangle requires a stable identity.", nameof(Id));
        A.Validate(); B.Validate(); C.Validate();
        var first = new GeometryVector(B.Coordinate.X - A.Coordinate.X, B.Coordinate.Y - A.Coordinate.Y);
        var second = new GeometryVector(C.Coordinate.X - A.Coordinate.X, C.Coordinate.Y - A.Coordinate.Y);
        // Collinear means the sine of the angle at A is negligible, so the test does not depend on the size of the triangle.
        if (Math.Abs(GeometryVector.Cross(first, second)) <= 1e-12 * first.Length * second.Length) throw new ArgumentException("A triangle cannot have collinear vertices.");
        return this;
    }
    public IReadOnlyList<GeometryPoint> Vertices => new[] { A, B, C };
    public double Area => Math.Abs((B.Coordinate.X - A.Coordinate.X) * (C.Coordinate.Y - A.Coordinate.Y) - (B.Coordinate.Y - A.Coordinate.Y) * (C.Coordinate.X - A.Coordinate.X)) / 2;
    public double Perimeter => GeometryMath.Hypot(B.Coordinate.X - A.Coordinate.X, B.Coordinate.Y - A.Coordinate.Y) + GeometryMath.Hypot(C.Coordinate.X - B.Coordinate.X, C.Coordinate.Y - B.Coordinate.Y) + GeometryMath.Hypot(A.Coordinate.X - C.Coordinate.X, A.Coordinate.Y - C.Coordinate.Y);
}

public sealed record GeometryLocus(string Id, string Definition, IReadOnlyList<GeometryCoordinate> Samples, string Provenance)
{
    public GeometryLocus Validate()
    {
        if (string.IsNullOrWhiteSpace(Id) || string.IsNullOrWhiteSpace(Definition) || string.IsNullOrWhiteSpace(Provenance) || Samples is null || Samples.Any(sample => !sample.IsFinite)) throw new ArgumentException("A locus requires identity, definition, provenance, and finite samples.");
        return this;
    }
}

public sealed class GeometryMeasurementService
{
    public GeometryAnalyticResult<GeometryAngle> Angle(string provenance, GeometryPoint vertex, GeometryPoint first, GeometryPoint second, bool directed = false)
    {
        vertex.Validate(); first.Validate(); second.Validate();
        var left = new GeometryVector(first.Coordinate.X - vertex.Coordinate.X, first.Coordinate.Y - vertex.Coordinate.Y); var right = new GeometryVector(second.Coordinate.X - vertex.Coordinate.X, second.Coordinate.Y - vertex.Coordinate.Y);
        var coordinateScale = new[] { vertex.Coordinate.X, vertex.Coordinate.Y, first.Coordinate.X, first.Coordinate.Y, second.Coordinate.X, second.Coordinate.Y }.Max(value => Math.Abs(value));
        if (left.Length <= 1e-12 * coordinateScale || right.Length <= 1e-12 * coordinateScale) return GeometryAnalyticResult<GeometryAngle>.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.DegenerateObject, "zero-angle-arm", "An angle arm cannot have zero length."));
        var radians = Math.Atan2(GeometryVector.Cross(left, right), GeometryVector.Dot(left, right));
        if (!directed && radians < 0) radians = -radians;
        return GeometryAnalyticResult<GeometryAngle>.Success(new GeometryAngle(radians, directed, $"angle({first.Id},{vertex.Id},{second.Id})"));
    }
    public GeometryAnalyticResult<GeometryMeasurement> DistanceToLine(string id, GeometryPoint point, GeometryLine line)
    {
        point.Validate(); line.Validate();
        var value = Math.Abs(line.Residual(point.Coordinate)) / GeometryMath.Hypot(line.A, line.B);
        return GeometryAnalyticResult<GeometryMeasurement>.Success(new GeometryMeasurement(id, $"distance({point.Id},{line.Id})", value, Exactness.Approximate, new HashSet<string> { point.Id, line.Id }, "point-line-distance").Validate());
    }
    public GeometryAnalyticResult<GeometryMeasurement> ArcLength(string id, GeometryArc arc)
    {
        arc.Validate(); return GeometryAnalyticResult<GeometryMeasurement>.Success(new GeometryMeasurement(id, $"{arc.Radius:G17}*abs({arc.SweepRadians:G17})", arc.Radius * Math.Abs(arc.SweepRadians), Exactness.Approximate, new HashSet<string>(), "arc-length").Validate());
    }
    public GeometryAnalyticResult<GeometryMeasurement> SectorArea(string id, GeometryArc arc)
    {
        arc.Validate(); return GeometryAnalyticResult<GeometryMeasurement>.Success(new GeometryMeasurement(id, $"0.5*{arc.Radius:G17}^2*abs({arc.SweepRadians:G17})", 0.5 * arc.Radius * arc.Radius * Math.Abs(arc.SweepRadians), Exactness.Approximate, new HashSet<string>(), "sector-area").Validate());
    }    public GeometryAnalyticResult<GeometryMeasurement> CircleArea(string id, GeometryCircle circle)
    {
        circle.Validate(); return GeometryAnalyticResult<GeometryMeasurement>.Success(new GeometryMeasurement(id, $"pi*{circle.Id}.r^2", Math.PI * circle.Radius * circle.Radius, Exactness.Approximate, new HashSet<string> { circle.Id }, "circle-area").Validate());
    }
    public GeometryAnalyticResult<GeometryMeasurement> CircleCircumference(string id, GeometryCircle circle)
    {
        circle.Validate(); return GeometryAnalyticResult<GeometryMeasurement>.Success(new GeometryMeasurement(id, $"2*pi*{circle.Id}.r", 2 * Math.PI * circle.Radius, Exactness.Approximate, new HashSet<string> { circle.Id }, "circle-circumference").Validate());
    }
    public GeometryPoint Centroid(GeometryTriangle triangle) => GeometryConstructionService.Centroid(triangle.Validate().Vertices);
    public GeometryPoint Incenter(GeometryTriangle triangle)
    {
        triangle.Validate(); var sideA = GeometryMath.Hypot(triangle.B.Coordinate.X - triangle.C.Coordinate.X, triangle.B.Coordinate.Y - triangle.C.Coordinate.Y); var sideB = GeometryMath.Hypot(triangle.A.Coordinate.X - triangle.C.Coordinate.X, triangle.A.Coordinate.Y - triangle.C.Coordinate.Y); var sideC = GeometryMath.Hypot(triangle.A.Coordinate.X - triangle.B.Coordinate.X, triangle.A.Coordinate.Y - triangle.B.Coordinate.Y); var perimeter = sideA + sideB + sideC; return new GeometryPoint($"{triangle.Id}:incenter", GeometryCoordinate.Approximate((sideA * triangle.A.Coordinate.X + sideB * triangle.B.Coordinate.X + sideC * triangle.C.Coordinate.X) / perimeter, (sideA * triangle.A.Coordinate.Y + sideB * triangle.B.Coordinate.Y + sideC * triangle.C.Coordinate.Y) / perimeter));
    }
    public GeometryPoint Orthocenter(GeometryTriangle triangle)
    {
        triangle.Validate(); var altitudeFromA = new GeometryAnalyticService().PerpendicularThrough($"{triangle.Id}:altitude-a", new GeometryLine("bc", triangle.C.Coordinate.Y - triangle.B.Coordinate.Y, triangle.B.Coordinate.X - triangle.C.Coordinate.X, 0), triangle.A); var altitudeFromB = new GeometryAnalyticService().PerpendicularThrough($"{triangle.Id}:altitude-b", new GeometryLine("ac", triangle.C.Coordinate.Y - triangle.A.Coordinate.Y, triangle.A.Coordinate.X - triangle.C.Coordinate.X, 0), triangle.B); var intersection = new GeometryAnalyticService().Intersect(altitudeFromA.Value!, altitudeFromB.Value!); if (!intersection.IsSuccess || intersection.Value!.Points.Count != 1) throw new ArgumentException("The orthocenter is undefined for this triangle."); return intersection.Value.Points[0] with { Id = $"{triangle.Id}:orthocenter" };
    }
    public GeometryPoint NinePointCenter(GeometryTriangle triangle)
    {
        triangle.Validate(); var circumcenter = Circumcenter(triangle); var orthocenter = Orthocenter(triangle); return new GeometryPoint($"{triangle.Id}:nine-point-center", GeometryCoordinate.Approximate((circumcenter.Coordinate.X + orthocenter.Coordinate.X) / 2, (circumcenter.Coordinate.Y + orthocenter.Coordinate.Y) / 2));
    }    public GeometryPoint Circumcenter(GeometryTriangle triangle)
    {
        triangle.Validate();
        // Work relative to vertex A so a small triangle far from the origin keeps its precision.
        var bx = triangle.B.Coordinate.X - triangle.A.Coordinate.X; var by = triangle.B.Coordinate.Y - triangle.A.Coordinate.Y;
        var cx = triangle.C.Coordinate.X - triangle.A.Coordinate.X; var cy = triangle.C.Coordinate.Y - triangle.A.Coordinate.Y;
        var determinant = 2 * (bx * cy - by * cx);
        if (determinant == 0) throw new ArgumentException("A circumcenter is undefined for a degenerate triangle.");
        var bLength = bx * bx + by * by; var cLength = cx * cx + cy * cy;
        var ux = (cy * bLength - by * cLength) / determinant; var uy = (bx * cLength - cx * bLength) / determinant;
        return new GeometryPoint($"{triangle.Id}:circumcenter", GeometryCoordinate.Approximate(triangle.A.Coordinate.X + ux, triangle.A.Coordinate.Y + uy));
    }
    public GeometryLocus SampleCircleLocus(string id, GeometryCoordinate center, double radius, int samples = 64)
    {
        center.Validate(); if (!double.IsFinite(radius) || radius <= 0 || samples < 3) throw new ArgumentException("A circle locus requires a positive radius and at least three samples."); var points = Enumerable.Range(0, samples).Select(index => { var angle = 2 * Math.PI * index / samples; return GeometryCoordinate.Approximate(center.X + radius * Math.Cos(angle), center.Y + radius * Math.Sin(angle)); }).ToArray(); return new GeometryLocus(id, $"distance((x,y),({center.X},{center.Y}))={radius}", points, "sampled-circle-locus").Validate();
    }
}