using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Geometry;

public sealed record GeometryAnalyticResult<T>(T? Value, bool IsSuccess, IReadOnlyList<GeometryDiagnostic> Diagnostics)
{
    public static GeometryAnalyticResult<T> Success(T value) => new(value, true, []);
    public static GeometryAnalyticResult<T> Failure(params GeometryDiagnostic[] diagnostics) => new(default, false, diagnostics);
}

public readonly record struct GeometryVector(double X, double Y)
{
    public double Length => GeometryMath.Hypot(X, Y);
    public bool IsFinite => double.IsFinite(X) && double.IsFinite(Y);
    public GeometryVector Normalize()
    {
        var length = Length;
        if (!double.IsFinite(length) || length <= double.Epsilon) throw new InvalidOperationException("A zero vector has no direction.");
        return new(X / length, Y / length);
    }
    public static GeometryVector operator +(GeometryVector left, GeometryVector right) => new(left.X + right.X, left.Y + right.Y);
    public static GeometryVector operator -(GeometryVector left, GeometryVector right) => new(left.X - right.X, left.Y - right.Y);
    public static GeometryVector operator *(GeometryVector value, double scale) => new(value.X * scale, value.Y * scale);
    public static double Dot(GeometryVector left, GeometryVector right) => left.X * right.X + left.Y * right.Y;
    public static double Cross(GeometryVector left, GeometryVector right) => left.X * right.Y - left.Y * right.X;
}

public sealed record GeometryPoint(string Id, GeometryCoordinate Coordinate)
{
    public GeometryPoint Validate()
    {
        if (string.IsNullOrWhiteSpace(Id)) throw new ArgumentException("A point requires a stable identity.", nameof(Id));
        Coordinate.Validate();
        return this;
    }
}

public sealed record GeometryLine(string Id, double A, double B, double C, string? SourceExpression = null)
{
    public GeometryLine Validate()
    {
        if (string.IsNullOrWhiteSpace(Id) || !double.IsFinite(A) || !double.IsFinite(B) || !double.IsFinite(C) || GeometryMath.Hypot(A, B) <= double.Epsilon)
            throw new ArgumentException("A line requires finite nonzero coefficients and a stable identity.");
        return this;
    }

    public double Residual(GeometryCoordinate point) => A * point.X + B * point.Y + C;
    public bool Contains(GeometryCoordinate point, double tolerance = 1e-10) => Math.Abs(Residual(point)) / GeometryMath.Hypot(A, B) <= tolerance;
    public GeometryVector Direction => new(B, -A);
}

public sealed record GeometrySegment(string Id, GeometryPoint Start, GeometryPoint End)
{
    public GeometrySegment Validate()
    {
        if (string.IsNullOrWhiteSpace(Id)) throw new ArgumentException("A segment requires a stable identity.", nameof(Id));
        Start.Validate(); End.Validate();
        return this;
    }
    public GeometryVector Vector => new(End.Coordinate.X - Start.Coordinate.X, End.Coordinate.Y - Start.Coordinate.Y);
    public double Length => Vector.Length;
    public bool Contains(GeometryCoordinate point, double tolerance = 1e-10)
    {
        var delta = new GeometryVector(point.X - Start.Coordinate.X, point.Y - Start.Coordinate.Y);
        var length = Vector.Length;
        if (length <= tolerance) return delta.Length <= tolerance;
        var distanceToLine = Math.Abs(GeometryVector.Cross(Vector, delta)) / length;
        var along = GeometryVector.Dot(delta, Vector) / length;
        return distanceToLine <= tolerance && along >= -tolerance && along <= length + tolerance;
    }
}

public sealed record GeometryRay(string Id, GeometryPoint Origin, GeometryVector Direction)
{
    public GeometryRay Validate()
    {
        if (string.IsNullOrWhiteSpace(Id) || !Direction.IsFinite || Direction.Length <= double.Epsilon) throw new ArgumentException("A ray requires a finite nonzero direction and a stable identity.", nameof(Direction));
        Origin.Validate();
        return this;
    }
    public bool Contains(GeometryCoordinate point, double tolerance = 1e-10)
    {
        var delta = new GeometryVector(point.X - Origin.Coordinate.X, point.Y - Origin.Coordinate.Y);
        var directionLength = Direction.Length;
        return Math.Abs(GeometryVector.Cross(Direction, delta)) / directionLength <= tolerance && GeometryVector.Dot(delta, Direction) / directionLength >= -tolerance;
    }
}

public sealed record GeometryCircle(string Id, GeometryPoint Center, double Radius, string? RadiusExpression = null)
{
    public GeometryCircle Validate()
    {
        if (string.IsNullOrWhiteSpace(Id) || !double.IsFinite(Radius) || Radius < 0) throw new ArgumentException("A circle requires a finite nonnegative radius and a stable identity.", nameof(Radius));
        Center.Validate();
        return this;
    }
    public double Residual(GeometryCoordinate point) => GeometryMath.Hypot(point.X - Center.Coordinate.X, point.Y - Center.Coordinate.Y) - Radius;
    public bool Contains(GeometryCoordinate point, double tolerance = 1e-10) => Math.Abs(Residual(point)) <= tolerance * Math.Max(1, Radius);
}

public enum GeometryIntersectionKind { None, Point, TwoPoints, FourPoints, MultiplePoints, Coincident, Overlap, Contained, Disjoint, Tangent }

public sealed record GeometryIntersection(GeometryIntersectionKind Kind, IReadOnlyList<GeometryPoint> Points, string Provenance, IReadOnlyDictionary<string, string>? Metadata = null)
{
    public static GeometryIntersection None(string provenance) => new(GeometryIntersectionKind.None, [], provenance);
}

public sealed record GeometryAngle(double Radians, bool IsDirected, string Provenance)
{
    public double Degrees => Radians * 180 / Math.PI;
}

public sealed record GeometryMeasurement(string Id, string Expression, double? ApproximateValue, Exactness Exactness, IReadOnlySet<string> Dependencies, string Provenance, GeometryValidity Validity = GeometryValidity.Valid)
{
    public GeometryMeasurement Validate()
    {
        if (string.IsNullOrWhiteSpace(Id) || string.IsNullOrWhiteSpace(Expression) || string.IsNullOrWhiteSpace(Provenance)) throw new ArgumentException("A measurement requires identity, expression, and provenance.");
        if (ApproximateValue is { } value && !double.IsFinite(value)) throw new ArgumentException("A measurement approximation must be finite.");
        return this;
    }
}

public sealed class GeometryAnalyticService
{
    public GeometryAnalyticResult<GeometryLine> LineThrough(string id, GeometryPoint first, GeometryPoint second)
    {
        first.Validate(); second.Validate();
        var dx = second.Coordinate.X - first.Coordinate.X;
        var dy = second.Coordinate.Y - first.Coordinate.Y;
        if (GeometryMath.Hypot(dx, dy) <= double.Epsilon) return GeometryAnalyticResult<GeometryLine>.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.DegenerateObject, "coincident-points", "A line cannot be constructed from coincident points.", [first.Id, second.Id]));
        return GeometryAnalyticResult<GeometryLine>.Success(new GeometryLine(id, -dy, dx, dy * first.Coordinate.X - dx * first.Coordinate.Y, $"through({first.Id},{second.Id})").Validate());
    }

    public GeometryAnalyticResult<GeometryLine> ParallelThrough(string id, GeometryLine source, GeometryPoint point)
    {
        source.Validate(); point.Validate();
        return GeometryAnalyticResult<GeometryLine>.Success(new GeometryLine(id, source.A, source.B, -(source.A * point.Coordinate.X + source.B * point.Coordinate.Y), $"parallel({source.Id},{point.Id})").Validate());
    }

    public GeometryAnalyticResult<GeometryLine> PerpendicularThrough(string id, GeometryLine source, GeometryPoint point)
    {
        source.Validate(); point.Validate();
        return GeometryAnalyticResult<GeometryLine>.Success(new GeometryLine(id, source.B, -source.A, -(source.B * point.Coordinate.X - source.A * point.Coordinate.Y), $"perpendicular({source.Id},{point.Id})").Validate());
    }

    public GeometryAnalyticResult<GeometryIntersection> Intersect(GeometryLine left, GeometryLine right, double tolerance = 1e-12)
    {
        left.Validate();
        right.Validate();
        var determinant = left.A * right.B - right.A * left.B;
        var scale = Math.Max(GeometryMath.Hypot(left.A, left.B) * GeometryMath.Hypot(right.A, right.B), double.Epsilon);
        var normalizedDeterminant = Math.Abs(determinant) / scale;
        var conditioning = normalizedDeterminant <= tolerance
            ? "singular"
            : normalizedDeterminant <= Math.Sqrt(tolerance)
                ? "ill-conditioned"
                : "well-conditioned";
        var metadata = new Dictionary<string, string>(StringComparer.Ordinal)
        {
            ["determinant"] = determinant.ToString("G17", System.Globalization.CultureInfo.InvariantCulture),
            ["normalized-determinant"] = normalizedDeterminant.ToString("G17", System.Globalization.CultureInfo.InvariantCulture),
            ["conditioning"] = conditioning
        };
        var provenance = $"line-line({left.Id},{right.Id})";
        if (normalizedDeterminant <= tolerance)
        {
            var leftNorm = GeometryMath.Hypot(left.A, left.B);
            var rightNorm = GeometryMath.Hypot(right.A, right.B);
            var sign = left.A * right.A + left.B * right.B >= 0 ? 1 : -1;
            var coincident = Math.Abs(left.C / leftNorm - sign * right.C / rightNorm) <= tolerance * Math.Max(1, Math.Max(Math.Abs(left.C / leftNorm), Math.Abs(right.C / rightNorm)));
            metadata["classification"] = coincident ? "coincident" : "parallel";
            return GeometryAnalyticResult<GeometryIntersection>.Success(new GeometryIntersection(coincident ? GeometryIntersectionKind.Coincident : GeometryIntersectionKind.None, [], provenance, metadata));
        }
        var x = (left.B * right.C - right.B * left.C) / determinant;
        var y = (right.A * left.C - left.A * right.C) / determinant;
        metadata["classification"] = "point";
        return GeometryAnalyticResult<GeometryIntersection>.Success(new GeometryIntersection(GeometryIntersectionKind.Point, [new GeometryPoint($"{left.Id}:{right.Id}", GeometryCoordinate.Approximate(x, y))], provenance, metadata));
    }
    public GeometryAnalyticResult<GeometryIntersection> Intersect(GeometryLine line, GeometryCircle circle, double tolerance = 1e-12)
    {
        line.Validate();
        circle.Validate();
        var norm = GeometryMath.Hypot(line.A, line.B);
        var provenance = $"line-circle({line.Id},{circle.Id})";
        var signed = line.Residual(circle.Center.Coordinate) / norm;
        var distance = Math.Abs(signed);
        var radius = circle.Radius;
        var gap = radius - distance;
        var normalizedGap = Math.Abs(gap) / (radius > 0 ? radius : 1);
        var metadata = new Dictionary<string, string>(StringComparer.Ordinal)
        {
            ["center-distance"] = distance.ToString("G17", System.Globalization.CultureInfo.InvariantCulture),
            ["normalized-tangency-gap"] = normalizedGap.ToString("G17", System.Globalization.CultureInfo.InvariantCulture),
            ["conditioning"] = normalizedGap <= Math.Sqrt(tolerance) ? "near-tangent" : "well-conditioned"
        };
        GeometryIntersection Create(GeometryIntersectionKind kind, IReadOnlyList<GeometryPoint> points, string classification)
        {
            metadata["classification"] = classification;
            return new GeometryIntersection(kind, points, provenance, new Dictionary<string, string>(metadata, StringComparer.Ordinal));
        }

        var lengthTolerance = tolerance * radius;
        if (gap < -lengthTolerance)
            return GeometryAnalyticResult<GeometryIntersection>.Success(Create(GeometryIntersectionKind.None, [], "disjoint"));
        var foot = new GeometryCoordinate(circle.Center.Coordinate.X - line.A * signed / norm, circle.Center.Coordinate.Y - line.B * signed / norm);
        var half = Math.Sqrt(Math.Max(0, gap) * (radius + distance));
        var direction = line.Direction.Normalize();
        if (gap <= lengthTolerance)
            return GeometryAnalyticResult<GeometryIntersection>.Success(Create(GeometryIntersectionKind.Tangent, [new GeometryPoint($"{line.Id}:{circle.Id}:tangent", foot)], "tangent"));
        var first = new GeometryCoordinate(foot.X + direction.X * half, foot.Y + direction.Y * half);
        var second = new GeometryCoordinate(foot.X - direction.X * half, foot.Y - direction.Y * half);
        return GeometryAnalyticResult<GeometryIntersection>.Success(Create(GeometryIntersectionKind.TwoPoints, [new GeometryPoint($"{line.Id}:{circle.Id}:0", first), new GeometryPoint($"{line.Id}:{circle.Id}:1", second)], "secant"));
    }
    public GeometryAnalyticResult<GeometryMeasurement> Distance(string id, GeometryPoint first, GeometryPoint second)
    {
        first.Validate(); second.Validate();
        var value = GeometryMath.Hypot(second.Coordinate.X - first.Coordinate.X, second.Coordinate.Y - first.Coordinate.Y);
        return GeometryAnalyticResult<GeometryMeasurement>.Success(new GeometryMeasurement(id, $"distance({first.Id},{second.Id})", value, first.Coordinate.Exactness == Exactness.Exact && second.Coordinate.Exactness == Exactness.Exact ? Exactness.Exact : Exactness.Approximate, new HashSet<string> { first.Id, second.Id }, "euclidean-distance").Validate());
    }

    public GeometryAnalyticResult<GeometryMeasurement> PolygonArea(string id, IReadOnlyList<GeometryPoint> vertices)
    {
        if (vertices is null || vertices.Count < 3) return GeometryAnalyticResult<GeometryMeasurement>.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.DegenerateObject, "too-few-vertices", "A polygon area requires at least three vertices."));
        vertices = vertices.Select(vertex => vertex.Validate()).ToArray();
        var sum = 0d;
        for (var i = 0; i < vertices.Count; i++) { var current = vertices[i].Coordinate; var next = vertices[(i + 1) % vertices.Count].Coordinate; sum += current.X * next.Y - next.X * current.Y; }
        var dependencies = vertices.Select(vertex => vertex.Id).ToHashSet(StringComparer.Ordinal);
        return GeometryAnalyticResult<GeometryMeasurement>.Success(new GeometryMeasurement(id, $"signed-area({string.Join(',', dependencies)})", sum / 2, vertices.All(vertex => vertex.Coordinate.Exactness == Exactness.Exact) ? Exactness.Exact : Exactness.Approximate, dependencies, "shoelace-formula").Validate());
    }
}
internal static class GeometryMath
{
    /// <summary>Euclidean norm of (x, y) that neither overflows nor underflows when the result is representable.</summary>
    public static double Hypot(double x, double y)
    {
        x = Math.Abs(x);
        y = Math.Abs(y);
        if (double.IsInfinity(x) || double.IsInfinity(y)) return double.PositiveInfinity;
        var big = Math.Max(x, y);
        if (double.IsNaN(big)) return double.NaN;
        if (big == 0) return 0;
        if (big < 1e150 && big > 1e-150) return Math.Sqrt(x * x + y * y);
        var ratio = Math.Min(x, y) / big;
        return big * Math.Sqrt(1 + ratio * ratio);
    }

    /// <summary>Scales (A, B, C) so the normal (A, B) has unit length; the result describes the same line.</summary>
    public static (double A, double B, double C) UnitLine(GeometryLine line)
    {
        var norm = Hypot(line.A, line.B);
        return (line.A / norm, line.B / norm, line.C / norm);
    }
}
