namespace VoltaMathEngine.Geometry;

public sealed record GeometrySymmetryResult(bool IsProven, string SymmetryKind, double Residual, string Provenance);

public sealed class GeometrySymmetryService
{
    public GeometrySymmetryResult PointSymmetry(GeometryCoordinate first, GeometryCoordinate second, GeometryCoordinate center, double tolerance = 1e-10)
    {
        first.Validate(); second.Validate(); center.Validate(); var residual = GeometryMath.Hypot(first.X + second.X - 2 * center.X, first.Y + second.Y - 2 * center.Y); return new GeometrySymmetryResult(residual <= tolerance, "point", residual, "point-symmetry");
    }
    public GeometrySymmetryResult ReflectionSymmetry(IReadOnlyList<GeometryPoint> points, GeometryLine mirror, double tolerance = 1e-9)
    {
        mirror.Validate(); if (points is null || points.Count == 0) throw new ArgumentException("Reflection symmetry requires points.", nameof(points)); var norm = GeometryMath.Hypot(mirror.A, mirror.B); var residual = 0d; foreach (var point in points) { point.Validate(); var signed = mirror.Residual(point.Coordinate) / (norm * norm); var reflected = GeometryCoordinate.Approximate(point.Coordinate.X - 2 * mirror.A * signed, point.Coordinate.Y - 2 * mirror.B * signed); var nearest = points.Min(candidate => GeometryMath.Hypot(candidate.Coordinate.X - reflected.X, candidate.Coordinate.Y - reflected.Y)); residual = Math.Max(residual, nearest); } return new GeometrySymmetryResult(residual <= tolerance, "reflection", residual, $"reflection-symmetry({mirror.Id})");
    }
    public GeometrySymmetryResult RotationalSymmetry(IReadOnlyList<GeometryPoint> points, GeometryCoordinate center, int order, double tolerance = 1e-9)
    {
        if (points is null || points.Count == 0 || order < 2) throw new ArgumentException("Rotational symmetry requires points and order at least two."); center.Validate(); foreach (var point in points) point.Validate(); var angle = 2 * Math.PI / order; var cos = Math.Cos(angle); var sin = Math.Sin(angle); var residual = 0d; foreach (var point in points) { var dx = point.Coordinate.X - center.X; var dy = point.Coordinate.Y - center.Y; var rotated = GeometryCoordinate.Approximate(center.X + dx * cos - dy * sin, center.Y + dx * sin + dy * cos); residual = Math.Max(residual, points.Min(candidate => GeometryMath.Hypot(candidate.Coordinate.X - rotated.X, candidate.Coordinate.Y - rotated.Y))); } return new GeometrySymmetryResult(residual <= tolerance, "rotational", residual, $"rotational-symmetry(order={order})");
    }
}