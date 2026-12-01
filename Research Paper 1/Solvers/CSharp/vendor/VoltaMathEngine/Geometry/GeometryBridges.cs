using VoltaMathEngine.Graphing;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Geometry;

public sealed record GeometryGraphHandoff(string SourceId, GraphCoordinate Coordinate, Exactness Exactness, string Provenance, long SourceRevision)
{
    public GeometryGraphHandoff Validate()
    {
        if (string.IsNullOrWhiteSpace(SourceId) || !double.IsFinite(Coordinate.X) || !double.IsFinite(Coordinate.Y) || SourceRevision < 0) throw new ArgumentException("A graph handoff requires a finite coordinate and source revision.");
        return this;
    }
}

public sealed class GeometryGraphBridge
{
    public GeometryGraphHandoff ToGraph(string sourceId, GeometryCoordinate coordinate, long sourceRevision = 0)
    {
        coordinate.Validate();
        return new GeometryGraphHandoff(sourceId, new GraphCoordinate(coordinate.X, coordinate.Y), coordinate.Exactness, $"geometry-to-graph:{sourceId}", sourceRevision).Validate();
    }
    public GeometryCoordinate ToGeometry(GraphCoordinate coordinate, Exactness exactness = Exactness.Approximate)
    {
        if (!double.IsFinite(coordinate.X) || !double.IsFinite(coordinate.Y)) throw new ArgumentException("Graph coordinates must be finite.", nameof(coordinate));
        return exactness == Exactness.Exact ? GeometryCoordinate.Exact(coordinate.X, coordinate.Y, coordinate.X.ToString("G17"), coordinate.Y.ToString("G17")) : GeometryCoordinate.Approximate(coordinate.X, coordinate.Y);
    }
}

public sealed class GeometryConstraintService
{
    public GeometryConstraintResult Evaluate(GeometryConstraint constraint, IReadOnlyDictionary<string, GeometryCoordinate> points, double tolerance = 1e-9) =>
        Evaluate(constraint, GeometryConstraintContext.FromPoints(points), tolerance);

    public GeometryConstraintResult Evaluate(GeometryConstraint constraint, GeometryConstraintContext context, double tolerance = 1e-9)
    {
        constraint.Validate();
        context.Validate();
        var missing = constraint.OperandIds.Where(id => !context.Points.ContainsKey(id) && !context.Lines.ContainsKey(id) && !context.Segments.ContainsKey(id) && !context.Circles.ContainsKey(id)).ToArray();
        if (missing.Length > 0) return new GeometryConstraintResult(constraint, GeometryConstraintResolution.Unavailable, null, "missing operand: " + string.Join(",", missing));
        var residual = constraint.Kind switch
        {
            GeometryConstraintKind.Coincident when TryPoints(constraint, context, out var coincidentPoints) && coincidentPoints.Length >= 2 => Distance(coincidentPoints[0], coincidentPoints[1]),
            GeometryConstraintKind.FixedDistance when TryPoints(constraint, context, out var distancePoints) && distancePoints.Length >= 2 && TryNumber(constraint.Expression, out var expectedDistance) => Distance(distancePoints[0], distancePoints[1]) - expectedDistance,
            GeometryConstraintKind.FixedCoordinate when TryPoints(constraint, context, out var coordinatePoints) && coordinatePoints.Length >= 1 && TryCoordinateConstraint(constraint.Expression, coordinatePoints[0], out var coordinateResidual) => coordinateResidual,
            GeometryConstraintKind.Incident when TryIncident(constraint, context, out var incidentResidual) => incidentResidual,
            GeometryConstraintKind.Parallel when TryLines(constraint, context, out var parallelLines) && parallelLines.Length >= 2 => GeometryVector.Cross(parallelLines[0].Direction, parallelLines[1].Direction),
            GeometryConstraintKind.Perpendicular when TryLines(constraint, context, out var perpendicularLines) && perpendicularLines.Length >= 2 => GeometryVector.Dot(perpendicularLines[0].Direction, perpendicularLines[1].Direction),
            GeometryConstraintKind.EqualLength when TryEqualLength(constraint, context, out var equalLengthResidual) => equalLengthResidual,
            GeometryConstraintKind.AngleEquality when TryAngleEquality(constraint, context, out var angleResidual) => angleResidual,
            GeometryConstraintKind.Tangent when TryTangency(constraint, context, out var tangentResidual) => tangentResidual,
            _ => double.NaN
        };
        if (!double.IsFinite(residual))
            return new GeometryConstraintResult(constraint, GeometryConstraintResolution.Underdetermined, null, "constraint requires supported typed operands and a complete expression");
        var normalizedTolerance = tolerance * Math.Max(1, Math.Abs(residual));
        return new GeometryConstraintResult(constraint, Math.Abs(residual) <= normalizedTolerance ? GeometryConstraintResolution.Satisfied : GeometryConstraintResolution.Violated, residual, $"numeric-residual:{constraint.Kind}");
    }

    private static bool TryPoints(GeometryConstraint constraint, GeometryConstraintContext context, out GeometryCoordinate[] points)
    {
        points = constraint.OperandIds.Where(context.Points.ContainsKey).Select(id => context.Points[id]).ToArray();
        return points.Length == constraint.OperandIds.Count;
    }

    private static bool TryLines(GeometryConstraint constraint, GeometryConstraintContext context, out GeometryLine[] lines)
    {
        lines = constraint.OperandIds.Where(context.Lines.ContainsKey).Select(id => context.Lines[id]).ToArray();
        return lines.Length == constraint.OperandIds.Count;
    }

    private static bool TryNumber(string expression, out double value) =>
        double.TryParse(expression.Trim(), System.Globalization.NumberStyles.Float, System.Globalization.CultureInfo.InvariantCulture, out value) && double.IsFinite(value);

    private static bool TryCoordinateConstraint(string expression, GeometryCoordinate point, out double residual)
    {
        residual = double.NaN;
        var text = expression.Trim();
        var axis = "x";
        var expectedText = text;
        var equals = text.IndexOf('=');
        if (equals >= 0)
        {
            axis = text[..equals].Trim().ToLowerInvariant();
            expectedText = text[(equals + 1)..].Trim();
        }
        if (!TryNumber(expectedText, out var expected)) return false;
        residual = axis == "y" ? point.Y - expected : point.X - expected;
        return axis is "x" or "y";
    }

    private static bool TryIncident(GeometryConstraint constraint, GeometryConstraintContext context, out double residual)
    {
        residual = double.NaN;
        if (constraint.OperandIds.Count != 2 || !context.Points.TryGetValue(constraint.OperandIds[0], out var point)) return false;
        var objectId = constraint.OperandIds[1];
        if (context.Lines.TryGetValue(objectId, out var line)) { residual = line.Residual(point) / Math.Max(1, GeometryMath.Hypot(line.A, line.B)); return true; }
        if (context.Segments.TryGetValue(objectId, out var segment)) { residual = PointToSegmentDistance(point, segment); return true; }
        if (context.Circles.TryGetValue(objectId, out var circle)) { residual = circle.Residual(point); return true; }
        return false;
    }

    private static bool TryEqualLength(GeometryConstraint constraint, GeometryConstraintContext context, out double residual)
    {
        residual = double.NaN;
        if (constraint.OperandIds.Count == 2 && context.Segments.TryGetValue(constraint.OperandIds[0], out var firstSegment) && context.Segments.TryGetValue(constraint.OperandIds[1], out var secondSegment))
        { residual = firstSegment.Length - secondSegment.Length; return true; }
        if (constraint.OperandIds.Count == 4 && TryPoints(constraint, context, out var points))
        { residual = Distance(points[0], points[1]) - Distance(points[2], points[3]); return true; }
        return false;
    }

    private static bool TryAngleEquality(GeometryConstraint constraint, GeometryConstraintContext context, out double residual)
    {
        residual = double.NaN;
        if (constraint.OperandIds.Count != 6 || !TryPoints(constraint, context, out var points)) return false;
        var first = Angle(points[0], points[1], points[2]);
        var second = Angle(points[3], points[4], points[5]);
        residual = NormalizeAngle(first - second);
        return true;
    }

    private static bool TryTangency(GeometryConstraint constraint, GeometryConstraintContext context, out double residual)
    {
        residual = double.NaN;
        if (constraint.OperandIds.Count != 2) return false;
        if (context.Lines.TryGetValue(constraint.OperandIds[0], out var line) && context.Circles.TryGetValue(constraint.OperandIds[1], out var circle))
        { residual = Math.Abs(line.Residual(circle.Center.Coordinate)) / Math.Max(1, GeometryMath.Hypot(line.A, line.B)) - circle.Radius; return true; }
        if (context.Circles.TryGetValue(constraint.OperandIds[0], out var first) && context.Circles.TryGetValue(constraint.OperandIds[1], out var second))
        {
            var centerDistance = Distance(first.Center.Coordinate, second.Center.Coordinate);
            residual = Math.Min(Math.Abs(centerDistance - first.Radius - second.Radius), Math.Abs(centerDistance - Math.Abs(first.Radius - second.Radius)));
            return true;
        }
        return false;
    }

    private static double Angle(GeometryCoordinate first, GeometryCoordinate vertex, GeometryCoordinate second) =>
        Math.Atan2(second.Y - vertex.Y, second.X - vertex.X) - Math.Atan2(first.Y - vertex.Y, first.X - vertex.X);

    private static double NormalizeAngle(double radians)
    {
        while (radians > Math.PI) radians -= 2 * Math.PI;
        while (radians < -Math.PI) radians += 2 * Math.PI;
        return radians;
    }

    private static double PointToSegmentDistance(GeometryCoordinate point, GeometrySegment segment)
    {
        var vector = segment.Vector;
        var lengthSquared = GeometryVector.Dot(vector, vector);
        if (lengthSquared <= double.Epsilon) return Distance(point, segment.Start.Coordinate);
        var delta = new GeometryVector(point.X - segment.Start.Coordinate.X, point.Y - segment.Start.Coordinate.Y);
        var parameter = Math.Clamp(GeometryVector.Dot(delta, vector) / lengthSquared, 0, 1);
        return Distance(point, GeometryCoordinate.Approximate(segment.Start.Coordinate.X + parameter * vector.X, segment.Start.Coordinate.Y + parameter * vector.Y));
    }

    private static double Distance(GeometryCoordinate first, GeometryCoordinate second) => GeometryMath.Hypot(first.X - second.X, first.Y - second.Y);
}