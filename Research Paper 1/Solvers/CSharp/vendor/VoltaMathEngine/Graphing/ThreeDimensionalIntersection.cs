using System;
using System.Linq;
using System.Threading;
using VoltaMathEngine.Graphing;

namespace VoltaMathEngine.Graphing;

public enum Graph3DIntersectionTopology { NoIntersection, DiscretePoints, CoincidentOrUnderdetermined }
public sealed record Graph3DIntersectionPoint(Graph3DPoint Position, string LeftSourceId, string RightSourceId, long LeftRevision, long RightRevision, string Provenance);
public sealed record Graph3DIntersectionGeometry(IReadOnlyList<Graph3DIntersectionPoint> Points, IReadOnlyList<GraphDiagnostic> Diagnostics, long LeftRevision, long RightRevision, Graph3DIntersectionTopology Topology = Graph3DIntersectionTopology.DiscretePoints);
public sealed record Graph3DIntersectionCurve(string LeftSourceId, string RightSourceId, IReadOnlyList<IReadOnlyList<Graph3DPoint>> Segments, Graph3DIntersectionTopology Topology, string Method, IReadOnlyList<GraphDiagnostic> Diagnostics, long LeftRevision, long RightRevision);
public sealed record Graph3DSphereSurface(string Id, Graph3DPoint Center, double Radius, long Revision = 0)
{
    public Graph3DSphereSurface Validate() { if (string.IsNullOrWhiteSpace(Id) || !Center.IsFinite || !double.IsFinite(Radius) || Radius <= 0 || Revision < 0) throw new ArgumentException("An analytic sphere requires finite center, positive radius, and valid revision."); return this; }
}
public sealed class Graph3DAnalyticIntersectionService
{
    public Graph3DIntersectionCurve SpherePlane(Graph3DSphereSurface sphere, Graph3DPlane plane, int maximumSamples = 256)
    {
        sphere.Validate(); var normalizedPlane = plane.Validate(); ValidateSamples(maximumSamples); var distance = Graph3DVector.Dot(sphere.Center - normalizedPlane.Point, normalizedPlane.Normal); var radiusSquared = sphere.Radius * sphere.Radius - distance * distance; if (radiusSquared < -1e-10) return Empty(sphere.Id, "plane", sphere.Revision, 0, "analytic-sphere-plane"); var center = sphere.Center - normalizedPlane.Normal * distance; if (Math.Abs(radiusSquared) <= 1e-10) return Point(sphere.Id, "plane", center, sphere.Revision, 0, "analytic-sphere-plane"); return Circle(sphere.Id, "plane", center, normalizedPlane.Normal, Math.Sqrt(radiusSquared), sphere.Revision, 0, "analytic-sphere-plane", maximumSamples);
    }
    public Graph3DIntersectionCurve SphereSphere(Graph3DSphereSurface left, Graph3DSphereSurface right, int maximumSamples = 256)
    {
        left.Validate(); right.Validate(); ValidateSamples(maximumSamples); var delta = right.Center - left.Center; var distance = delta.Length; if (distance <= 1e-10) return Math.Abs(left.Radius - right.Radius) <= 1e-10 ? Coincident(left.Id, right.Id, left.Revision, right.Revision) : Empty(left.Id, right.Id, left.Revision, right.Revision, "analytic-sphere-sphere"); if (distance > left.Radius + right.Radius + 1e-10 || distance < Math.Abs(left.Radius - right.Radius) - 1e-10) return Empty(left.Id, right.Id, left.Revision, right.Revision, "analytic-sphere-sphere"); var normal = delta.Normalize(); var offset = (left.Radius * left.Radius - right.Radius * right.Radius + distance * distance) / (2 * distance); var circleRadiusSquared = left.Radius * left.Radius - offset * offset; var center = left.Center + normal * offset; if (circleRadiusSquared <= 1e-10) return Point(left.Id, right.Id, center, left.Revision, right.Revision, "analytic-sphere-sphere"); return Circle(left.Id, right.Id, center, normal, Math.Sqrt(circleRadiusSquared), left.Revision, right.Revision, "analytic-sphere-sphere", maximumSamples);
    }
    private static Graph3DIntersectionCurve Circle(string leftId, string rightId, Graph3DPoint center, Graph3DVector normal, double radius, long leftRevision, long rightRevision, string method, int samples) { var helper = Math.Abs(normal.X) < .9 ? new Graph3DVector(1, 0, 0) : new Graph3DVector(0, 1, 0); var first = Graph3DVector.Cross(normal, helper).Normalize(); var second = Graph3DVector.Cross(normal, first).Normalize(); var points = Enumerable.Range(0, samples).Select(index => center + first * (radius * Math.Cos(2 * Math.PI * index / samples)) + second * (radius * Math.Sin(2 * Math.PI * index / samples))).ToArray(); return new(leftId, rightId, [points], Graph3DIntersectionTopology.DiscretePoints, method, [], leftRevision, rightRevision); }
    private static Graph3DIntersectionCurve Point(string leftId, string rightId, Graph3DPoint point, long leftRevision, long rightRevision, string method) => new(leftId, rightId, [[point]], Graph3DIntersectionTopology.DiscretePoints, method, [], leftRevision, rightRevision);
    private static Graph3DIntersectionCurve Empty(string leftId, string rightId, long leftRevision, long rightRevision, string method) => new(leftId, rightId, [], Graph3DIntersectionTopology.NoIntersection, method, [], leftRevision, rightRevision);
    private static Graph3DIntersectionCurve Coincident(string leftId, string rightId, long leftRevision, long rightRevision) => new(leftId, rightId, [], Graph3DIntersectionTopology.CoincidentOrUnderdetermined, "analytic-sphere-sphere", [new(GraphDiagnosticKind.UnsupportedValue, "graph3d.coincident-spheres", "Coincident spheres have an underdetermined intersection and no discrete curve was produced.")], leftRevision, rightRevision);
    private static void ValidateSamples(int samples) { if (samples < 8 || samples > 4096) throw new ArgumentOutOfRangeException(nameof(samples)); }
}
public sealed class Graph3DIntersectionCurveBuilder
{
    public Graph3DIntersectionCurve Build(Graph3DIntersectionGeometry geometry, int maximumPointLinks = 16_384)
    {
        ArgumentNullException.ThrowIfNull(geometry); if (maximumPointLinks < 1) throw new ArgumentOutOfRangeException(nameof(maximumPointLinks)); var diagnostics = geometry.Diagnostics.ToList(); var firstPoint = geometry.Points.Count > 0 ? geometry.Points[0] : null; if (geometry.Topology != Graph3DIntersectionTopology.DiscretePoints || geometry.Points.Count < 2) { if (geometry.Topology == Graph3DIntersectionTopology.DiscretePoints && geometry.Points.Count < 2) diagnostics.Add(new(GraphDiagnosticKind.InsufficientConfidence, "graph3d.intersection-curve-insufficient-points", "A bounded intersection curve requires at least two distinct points.")); return new(firstPoint?.LeftSourceId ?? string.Empty, firstPoint?.RightSourceId ?? string.Empty, [], geometry.Topology, geometry.Topology == Graph3DIntersectionTopology.CoincidentOrUnderdetermined ? "underdetermined" : "none", diagnostics, geometry.LeftRevision, geometry.RightRevision); }
        var remaining = geometry.Points.Select(point => point.Position).Where(point => point.IsFinite).Distinct().ToList(); var segments = new List<IReadOnlyList<Graph3DPoint>>(); var links = 0;
        while (remaining.Count >= 2)
        {
            var path = new List<Graph3DPoint>(); var current = remaining.OrderBy(point => point.X).ThenBy(point => point.Y).ThenBy(point => point.Z).First(); remaining.Remove(current); path.Add(current);
            while (remaining.Count > 0 && links++ < maximumPointLinks) { var next = remaining.OrderBy(point => (point - current).Length).ThenBy(point => point.X).ThenBy(point => point.Y).ThenBy(point => point.Z).First(); var distance = (next - current).Length; if (!double.IsFinite(distance) || distance > PathBreakThreshold(geometry.Points)) break; remaining.Remove(next); path.Add(next); current = next; }
            if (path.Count >= 2) segments.Add(path);
        }
        if (links >= maximumPointLinks) diagnostics.Add(new(GraphDiagnosticKind.BudgetExhausted, "graph3d.intersection-curve-budget", "The bounded intersection-curve ordering budget was exhausted.")); return new(geometry.Points[0].LeftSourceId, geometry.Points[0].RightSourceId, segments, Graph3DIntersectionTopology.DiscretePoints, "geometry-guided-nearest-neighbor", diagnostics, geometry.LeftRevision, geometry.RightRevision);
    }
    private static double PathBreakThreshold(IReadOnlyList<Graph3DIntersectionPoint> points) { var finite = points.Select(point => point.Position).Where(point => point.IsFinite).ToArray(); if (finite.Length <= 2) return double.PositiveInfinity; var extent = Math.Max(finite.Max(point => point.X) - finite.Min(point => point.X), Math.Max(finite.Max(point => point.Y) - finite.Min(point => point.Y), finite.Max(point => point.Z) - finite.Min(point => point.Z))); return Math.Max(extent * .5, 1e-8); }
}
public sealed class Graph3DMeshIntersectionAnalyzer
{
    public Graph3DGenerationResult<Graph3DIntersectionGeometry> Intersect(Graph3DMesh left, string leftSourceId, Graph3DMesh right, string rightSourceId, int maximumTrianglePairs = 16_384, CancellationToken cancellationToken = default)
    {
        ArgumentNullException.ThrowIfNull(left); ArgumentNullException.ThrowIfNull(right); if (string.IsNullOrWhiteSpace(leftSourceId) || string.IsNullOrWhiteSpace(rightSourceId)) throw new ArgumentException("Surface intersection analysis requires source identities."); if (maximumTrianglePairs < 1) throw new ArgumentOutOfRangeException(nameof(maximumTrianglePairs));
        var diagnostics = new List<GraphDiagnostic>(); var points = new List<Graph3DIntersectionPoint>(); var pairs = 0; var topology = Graph3DIntersectionTopology.NoIntersection;
        foreach (var leftTriangle in left.Triangles)
        {
            cancellationToken.ThrowIfCancellationRequested(); var leftVertices = Triangle(left, leftTriangle); if (leftVertices is null) continue;
            foreach (var rightTriangle in right.Triangles)
            {
                cancellationToken.ThrowIfCancellationRequested(); if (++pairs > maximumTrianglePairs) { diagnostics.Add(new(GraphDiagnosticKind.BudgetExhausted, "graph3d.intersection-budget", "The bounded surface-intersection triangle-pair budget was exhausted deterministically.")); goto Finished; }
                var rightVertices = Triangle(right, rightTriangle); if (rightVertices is null) continue;
                if (CoplanarOverlapping(leftVertices.Value, rightVertices.Value)) { topology = Graph3DIntersectionTopology.CoincidentOrUnderdetermined; continue; }
                foreach (var edge in Edges(leftVertices.Value)) if (SegmentTriangle(edge.Start, edge.End, rightVertices.Value.A, rightVertices.Value.B, rightVertices.Value.C, out var point)) Add(point);
                foreach (var edge in Edges(rightVertices.Value)) if (SegmentTriangle(edge.Start, edge.End, leftVertices.Value.A, leftVertices.Value.B, leftVertices.Value.C, out var point)) Add(point);
            }
        }
    Finished:
        if (topology == Graph3DIntersectionTopology.CoincidentOrUnderdetermined) diagnostics.Add(new(GraphDiagnosticKind.UnsupportedValue, "graph3d.coincident-intersection", "The selected surfaces overlap or are coincident; a discrete intersection curve is underdetermined and was not fabricated."));
        else if (points.Count > 0) topology = Graph3DIntersectionTopology.DiscretePoints;
        else diagnostics.Add(new(GraphDiagnosticKind.InsufficientConfidence, "graph3d.no-intersection", "No finite triangle-mesh intersection points were identified within the bounded analysis profile."));
        return new(new Graph3DIntersectionGeometry(points, diagnostics, left.SourceRevision, right.SourceRevision, topology), diagnostics, Math.Max(left.SourceRevision, right.SourceRevision), true);

        void Add(Graph3DPoint point)
        {
            if (!point.IsFinite || points.Any(existing => (existing.Position - point).Length <= 1e-7)) return;
            points.Add(new(point, leftSourceId, rightSourceId, left.SourceRevision, right.SourceRevision, $"mesh-intersection:{leftSourceId}:{rightSourceId}"));
        }
    }
    private static (Graph3DPoint A, Graph3DPoint B, Graph3DPoint C)? Triangle(Graph3DMesh mesh, (int A, int B, int C) triangle)
    {
        if ((uint)triangle.A >= (uint)mesh.Vertices.Count || (uint)triangle.B >= (uint)mesh.Vertices.Count || (uint)triangle.C >= (uint)mesh.Vertices.Count) return null;
        var a = mesh.Vertices[triangle.A].Position; var b = mesh.Vertices[triangle.B].Position; var c = mesh.Vertices[triangle.C].Position; return a.IsFinite && b.IsFinite && c.IsFinite ? (a, b, c) : null;
    }
    private static IEnumerable<(Graph3DPoint Start, Graph3DPoint End)> Edges((Graph3DPoint A, Graph3DPoint B, Graph3DPoint C) triangle) => [(triangle.A, triangle.B), (triangle.B, triangle.C), (triangle.C, triangle.A)];
    private static bool CoplanarOverlapping((Graph3DPoint A, Graph3DPoint B, Graph3DPoint C) left, (Graph3DPoint A, Graph3DPoint B, Graph3DPoint C) right)
    {
        const double epsilon = 1e-8; var normal = Graph3DVector.Cross(left.B - left.A, left.C - left.A); var rightNormal = Graph3DVector.Cross(right.B - right.A, right.C - right.A); if (normal.Length <= epsilon || rightNormal.Length <= epsilon || Graph3DVector.Cross(normal, rightNormal).Length > epsilon * normal.Length * rightNormal.Length) return false; if (Math.Abs(Graph3DVector.Dot(normal, right.A - left.A)) > epsilon * Math.Max(1, normal.Length)) return false;
        var dropX = Math.Abs(normal.X) >= Math.Abs(normal.Y) && Math.Abs(normal.X) >= Math.Abs(normal.Z);
        var dropY = !dropX && Math.Abs(normal.Y) >= Math.Abs(normal.Z);
        (double X, double Y) Project(Graph3DPoint point) => dropX ? (point.Y, point.Z) : dropY ? (point.X, point.Z) : (point.X, point.Y);
        var first = new[] { Project(left.A), Project(left.B), Project(left.C) };
        var second = new[] { Project(right.A), Project(right.B), Project(right.C) };
        foreach (var triangle in new[] { first, second })
        for (var index = 0; index < 3; index++)
        {
            var start = triangle[index]; var end = triangle[(index + 1) % 3]; var axisX = -(end.Y - start.Y); var axisY = end.X - start.X;
            var leftProjection = first.Select(point => point.X * axisX + point.Y * axisY).ToArray();
            var rightProjection = second.Select(point => point.X * axisX + point.Y * axisY).ToArray();
            var axisLength = Math.Sqrt(axisX * axisX + axisY * axisY);
            if (leftProjection.Min() > rightProjection.Max() + epsilon * axisLength || rightProjection.Min() > leftProjection.Max() + epsilon * axisLength) return false;
        }
        return true;
    }
    private static bool SegmentTriangle(Graph3DPoint start, Graph3DPoint end, Graph3DPoint a, Graph3DPoint b, Graph3DPoint c, out Graph3DPoint point)
    {
        const double epsilon = 1e-10; point = default; var direction = end - start; var edge1 = b - a; var edge2 = c - a; var p = Graph3DVector.Cross(direction, edge2); var determinant = Graph3DVector.Dot(edge1, p); if (Math.Abs(determinant) <= epsilon) return false; var inverse = 1 / determinant; var offset = start - a; var u = Graph3DVector.Dot(offset, p) * inverse; if (u < -epsilon || u > 1 + epsilon) return false; var q = Graph3DVector.Cross(offset, edge1); var v = Graph3DVector.Dot(direction, q) * inverse; if (v < -epsilon || u + v > 1 + epsilon) return false; var t = Graph3DVector.Dot(edge2, q) * inverse; if (t < -epsilon || t > 1 + epsilon) return false; point = start + direction * t; return point.IsFinite;
    }
}
