namespace VoltaMathEngine.Geometry;

public sealed record GeometryAffineTransform(double M11, double M12, double M21, double M22, double Tx, double Ty, string Provenance)
{
    public GeometryAffineTransform Validate()
    {
        if (new[] { M11, M12, M21, M22, Tx, Ty }.Any(value => !double.IsFinite(value)) || string.IsNullOrWhiteSpace(Provenance)) throw new ArgumentException("An affine transformation requires finite entries and provenance.");
        return this;
    }
    public double Determinant => M11 * M22 - M12 * M21;
    public GeometryCoordinate Apply(GeometryCoordinate point)
    {
        point.Validate();
        return GeometryCoordinate.Approximate(M11 * point.X + M12 * point.Y + Tx, M21 * point.X + M22 * point.Y + Ty);
    }
    public GeometryAffineTransform Compose(GeometryAffineTransform next) => new GeometryAffineTransform(next.M11 * M11 + next.M12 * M21, next.M11 * M12 + next.M12 * M22, next.M21 * M11 + next.M22 * M21, next.M21 * M12 + next.M22 * M22, next.M11 * Tx + next.M12 * Ty + next.Tx, next.M21 * Tx + next.M22 * Ty + next.Ty, $"{next.Provenance}∘{Provenance}").Validate();
    public GeometryAnalyticResult<GeometryAffineTransform> Inverse(double tolerance = 1e-12)
    {
        var scale = Math.Max(GeometryMath.Hypot(M11, M12) * GeometryMath.Hypot(M21, M22), double.Epsilon);
        if (Math.Abs(Determinant) / scale <= tolerance) return GeometryAnalyticResult<GeometryAffineTransform>.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.DegenerateObject, "singular-transform", "A singular affine transformation has no inverse."));
        var determinant = Determinant;
        return GeometryAnalyticResult<GeometryAffineTransform>.Success(new GeometryAffineTransform(M22 / determinant, -M12 / determinant, -M21 / determinant, M11 / determinant, (M12 * Ty - M22 * Tx) / determinant, (M21 * Tx - M11 * Ty) / determinant, $"inverse({Provenance})").Validate());
    }
}

public sealed class GeometryAffineConicService
{
    public GeometryAnalyticResult<GeometryQuadraticConic> Transform(GeometryQuadraticConic conic, GeometryAffineTransform transform)
    {
        conic.Validate(); transform.Validate();
        var inverse = transform.Inverse();
        if (!inverse.IsSuccess || inverse.Value is not { } value)
            return GeometryAnalyticResult<GeometryQuadraticConic>.Failure(inverse.Diagnostics.ToArray());
        var h = new[,]
        {
            { conic.A, conic.B / 2, conic.D / 2 },
            { conic.B / 2, conic.C, conic.E / 2 },
            { conic.D / 2, conic.E / 2, conic.F }
        };
        var t = new[,]
        {
            { value.M11, value.M12, value.Tx },
            { value.M21, value.M22, value.Ty },
            { 0d, 0d, 1d }
        };
        var transformed = Multiply(Transpose(t), Multiply(h, t));
        var result = new GeometryQuadraticConic(transformed[0, 0], 2 * transformed[0, 1], transformed[1, 1], 2 * transformed[0, 2], 2 * transformed[1, 2], transformed[2, 2], $"transform({transform.Provenance},{conic.SourceExpression})").Validate();
        return GeometryAnalyticResult<GeometryQuadraticConic>.Success(result);
    }

    private static double[,] Transpose(double[,] matrix) => new[,] { { matrix[0, 0], matrix[1, 0], matrix[2, 0] }, { matrix[0, 1], matrix[1, 1], matrix[2, 1] }, { matrix[0, 2], matrix[1, 2], matrix[2, 2] } };
    private static double[,] Multiply(double[,] left, double[,] right)
    {
        var result = new double[3, 3];
        for (var row = 0; row < 3; row++) for (var column = 0; column < 3; column++) for (var index = 0; index < 3; index++) result[row, column] += left[row, index] * right[index, column];
        return result;
    }
}
public sealed class GeometryTransformationService
{
    public GeometryAffineTransform Translation(double x, double y) => new GeometryAffineTransform(1, 0, 0, 1, x, y, "translation").Validate();
    public GeometryAffineTransform Rotation(GeometryCoordinate center, double radians)
    {
        center.Validate();
        var cos = Math.Cos(radians); var sin = Math.Sin(radians);
        return new GeometryAffineTransform(cos, -sin, sin, cos, center.X - cos * center.X + sin * center.Y, center.Y - sin * center.X - cos * center.Y, "rotation").Validate();
    }
    public GeometryAffineTransform Reflection(GeometryLine mirror)
    {
        mirror.Validate();
        var norm = Math.Sqrt(mirror.A * mirror.A + mirror.B * mirror.B);
        var a = mirror.A / norm; var b = mirror.B / norm;
        return new GeometryAffineTransform(1 - 2 * a * a, -2 * a * b, -2 * a * b, 1 - 2 * b * b, -2 * mirror.C * a / norm, -2 * mirror.C * b / norm, "reflection").Validate();
    }
    public GeometryAffineTransform Dilation(GeometryCoordinate center, double factor)
    {
        center.Validate();
        if (!double.IsFinite(factor)) throw new ArgumentException("A dilation factor must be finite.", nameof(factor));
        return new GeometryAffineTransform(factor, 0, 0, factor, center.X * (1 - factor), center.Y * (1 - factor), "dilation").Validate();
    }
}

public enum GeometryConstraintKind { Coincident, Incident, FixedDistance, Parallel, Perpendicular, EqualLength, AngleEquality, Tangent, FixedCoordinate }

public sealed record GeometryConstraint(string Id, GeometryConstraintKind Kind, IReadOnlyList<string> OperandIds, string Expression)
{
    public GeometryConstraint Validate()
    {
        if (string.IsNullOrWhiteSpace(Id) || string.IsNullOrWhiteSpace(Expression) || OperandIds is null || OperandIds.Count == 0 || OperandIds.Any(string.IsNullOrWhiteSpace)) throw new ArgumentException("A geometry constraint requires identity, operands, and a mathematical expression.");
        return this;
    }
}

public enum GeometryConstraintResolution { Satisfied, Violated, Underdetermined, Inconsistent, Unavailable }

public sealed record GeometryConstraintResult(GeometryConstraint Constraint, GeometryConstraintResolution Resolution, double? Residual, string Provenance);

public sealed record GeometryPolygon(string Id, IReadOnlyList<GeometryPoint> Vertices, bool AllowSelfIntersection = false)
{
    public GeometryPolygon Validate()
    {
        if (string.IsNullOrWhiteSpace(Id) || Vertices is null || Vertices.Count < 3 || Vertices.Any(vertex => vertex is null)) throw new ArgumentException("A polygon requires at least three vertices and a stable identity.");
        foreach (var vertex in Vertices) vertex.Validate();
        if (Vertices.Select(vertex => vertex.Coordinate).Distinct().Count() != Vertices.Count) throw new ArgumentException("A polygon cannot contain repeated vertices.");
        if (!AllowSelfIntersection && HasSelfIntersection()) throw new ArgumentException("A simple polygon cannot self-intersect.");
        return this;
    }
    public double SignedArea => Enumerable.Range(0, Vertices.Count).Sum(index => { var a = Vertices[index].Coordinate; var b = Vertices[(index + 1) % Vertices.Count].Coordinate; return a.X * b.Y - b.X * a.Y; }) / 2;
    public double Perimeter => Enumerable.Range(0, Vertices.Count).Sum(index => { var a = Vertices[index].Coordinate; var b = Vertices[(index + 1) % Vertices.Count].Coordinate; return Math.Sqrt((a.X - b.X) * (a.X - b.X) + (a.Y - b.Y) * (a.Y - b.Y)); });
    public bool IsClockwise => SignedArea < 0;
    public IReadOnlyList<IReadOnlyList<GeometryPoint>> Triangulate()
    {
        Validate();
        if (AllowSelfIntersection) throw new InvalidOperationException("Self-intersecting polygons require explicit winding decomposition.");
        var remaining = Vertices.ToList(); var triangles = new List<IReadOnlyList<GeometryPoint>>();
        var guard = 0;
        while (remaining.Count > 3 && guard++ < Vertices.Count * Vertices.Count)
        {
            var found = false;
            for (var i = 0; i < remaining.Count; i++)
            {
                var previous = remaining[(i + remaining.Count - 1) % remaining.Count]; var current = remaining[i]; var next = remaining[(i + 1) % remaining.Count];
                var cross = GeometryVector.Cross(new(next.Coordinate.X - current.Coordinate.X, next.Coordinate.Y - current.Coordinate.Y), new(previous.Coordinate.X - current.Coordinate.X, previous.Coordinate.Y - current.Coordinate.Y));
                if ((IsClockwise ? cross < 0 : cross > 0) && !remaining.Where((_, index) => index != i && index != (i + remaining.Count - 1) % remaining.Count && index != (i + 1) % remaining.Count).Any(point => PointInTriangle(point.Coordinate, previous.Coordinate, current.Coordinate, next.Coordinate)))
                { triangles.Add([previous, current, next]); remaining.RemoveAt(i); found = true; break; }
            }
            if (!found) throw new InvalidOperationException("The polygon could not be triangulated without violating its validity contract.");
        }
        triangles.Add(remaining);
        return triangles;
    }
    private bool HasSelfIntersection()
    {
        for (var i = 0; i < Vertices.Count; i++) for (var j = i + 1; j < Vertices.Count; j++)
        {
            if (Math.Abs(i - j) <= 1 || (i == 0 && j == Vertices.Count - 1)) continue;
            if (SegmentsIntersect(Vertices[i].Coordinate, Vertices[(i + 1) % Vertices.Count].Coordinate, Vertices[j].Coordinate, Vertices[(j + 1) % Vertices.Count].Coordinate)) return true;
        }
        return false;
    }
    private static bool PointInTriangle(GeometryCoordinate point, GeometryCoordinate a, GeometryCoordinate b, GeometryCoordinate c)
    {
        var ab = GeometryVector.Cross(new(b.X - a.X, b.Y - a.Y), new(point.X - a.X, point.Y - a.Y)); var bc = GeometryVector.Cross(new(c.X - b.X, c.Y - b.Y), new(point.X - b.X, point.Y - b.Y)); var ca = GeometryVector.Cross(new(a.X - c.X, a.Y - c.Y), new(point.X - c.X, point.Y - c.Y)); return (ab >= 0 && bc >= 0 && ca >= 0) || (ab <= 0 && bc <= 0 && ca <= 0);
    }
    private static bool SegmentsIntersect(GeometryCoordinate a, GeometryCoordinate b, GeometryCoordinate c, GeometryCoordinate d)
    {
        static int Orientation(GeometryCoordinate p, GeometryCoordinate q, GeometryCoordinate r)
        {
            var first = new GeometryVector(q.X - p.X, q.Y - p.Y);
            var second = new GeometryVector(r.X - p.X, r.Y - p.Y);
            var cross = GeometryVector.Cross(first, second);
            var tolerance = 1e-12 * Math.Max(1, first.Length * second.Length);
            return cross > tolerance ? 1 : cross < -tolerance ? -1 : 0;
        }

        static bool OnSegment(GeometryCoordinate start, GeometryCoordinate point, GeometryCoordinate end)
            => point.X >= Math.Min(start.X, end.X) && point.X <= Math.Max(start.X, end.X)
                && point.Y >= Math.Min(start.Y, end.Y) && point.Y <= Math.Max(start.Y, end.Y);

        var firstC = Orientation(a, b, c);
        var firstD = Orientation(a, b, d);
        var secondA = Orientation(c, d, a);
        var secondB = Orientation(c, d, b);
        if (firstC != firstD && secondA != secondB && firstC != 0 && firstD != 0 && secondA != 0 && secondB != 0) return true;
        return firstC == 0 && OnSegment(a, c, b)
            || firstD == 0 && OnSegment(a, d, b)
            || secondA == 0 && OnSegment(c, a, d)
            || secondB == 0 && OnSegment(c, b, d);
    }
}