using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Graphing;

public sealed class GraphAnalysisService
{
    private readonly GraphNumericalAnalysisService _numerical = new();
    public IReadOnlyList<GraphFeatureMarker> Roots(string sourceId, Func<double, double> function, GraphAnalysisScope scope)
        => _numerical.FindRoots(function, scope.EffectiveInterval).Select((root, index) => new GraphFeatureMarker($"root-{sourceId}-{index}", new(root.X, 0), "root", sourceId, root.Provenance, root.IsExact, root.Multiplicity)).ToArray();
    public IReadOnlyList<GraphFeatureMarker> Extrema(string sourceId, Func<double, double> function, GraphAnalysisScope scope)
        => _numerical.FindExtrema(function, scope.EffectiveInterval).Select((extremum, index) => new GraphFeatureMarker($"extremum-{sourceId}-{index}", extremum.Coordinate, "extremum", sourceId, extremum.Provenance, extremum.IsExact, Classification: extremum.Classification)).ToArray();
    public IReadOnlyList<GraphFeatureMarker> Intersections(string leftId, Func<double, double> left, string rightId, Func<double, double> right, GraphAnalysisScope scope)
        => _numerical.FindIntersections(left, right, scope.EffectiveInterval).Select((root, index) => new GraphFeatureMarker($"intersection-{leftId}-{rightId}-{index}", new(root.X, left(root.X)), "intersection", $"{leftId}:{rightId}", root.Provenance, root.IsExact, root.Multiplicity)).ToArray();
    public IReadOnlyList<GraphFeatureMarker> Roots(string sourceId, GraphPolyline polyline, GraphAnalysisScope scope) => polyline.Points.Where(point => scope.EffectiveInterval.Contains(point.X) && Math.Abs(point.Y) <= 1e-5).Select((point, index) => new GraphFeatureMarker($"root-{sourceId}-{index}", point, "root", sourceId, $"root:{sourceId}:{point.X:G17}")).ToArray();
    public IReadOnlyList<GraphFeatureMarker> Extrema(string sourceId, GraphPolyline polyline, GraphAnalysisScope scope)
    {
        var markers = new List<GraphFeatureMarker>();
        foreach (var segment in polyline.ContinuousSegments)
        {
            var points = segment.Where(point => scope.EffectiveInterval.Contains(point.X)).ToArray();
            var finiteDeltas = points.Zip(points.Skip(1)).Where(pair => pair.First.IsFinite && pair.Second.IsFinite).Select(pair => pair.Second.Y - pair.First.Y).ToArray();
            var hasPositiveDirection = finiteDeltas.Any(delta => delta > 1e-12);
            var hasNegativeDirection = finiteDeltas.Any(delta => delta < -1e-12);
            if (!hasPositiveDirection || !hasNegativeDirection) continue;
            for (var i = 1; i < points.Length - 1; i++)
            {
                var leftDelta = points[i].Y - points[i - 1].Y;
                var rightDelta = points[i + 1].Y - points[i].Y;
                var tolerance = 1e-12 * Math.Max(1, Math.Max(Math.Abs(points[i - 1].Y), Math.Max(Math.Abs(points[i].Y), Math.Abs(points[i + 1].Y))));
                var isMaximum = leftDelta > tolerance && rightDelta <= tolerance;
                var isMinimum = leftDelta < -tolerance && rightDelta >= -tolerance;
                if (isMaximum || isMinimum) markers.Add(new($"extremum-{sourceId}-{markers.Count}", points[i], "extremum", sourceId, $"extremum:{sourceId}:{points[i].X:G17}"));
            }
        }
        return markers;
    }
    public GraphSegment Tangent(GraphCoordinate point, double slope) { if (!point.IsFinite || !double.IsFinite(slope)) throw new ArgumentException("Tangent input is invalid."); return new(point with { X = point.X - 1, Y = point.Y - slope }, point with { X = point.X + 1, Y = point.Y + slope }); }
    public GraphSegment Normal(GraphCoordinate point, double slope) => slope == 0 ? new(new(point.X, point.Y - 1), new(point.X, point.Y + 1)) : Tangent(point, -1 / slope);
    public double SignedArea(GraphPolyline polyline, GraphAnalysisScope scope) => Integrate(polyline, scope, absolute: false);
    public double AbsoluteArea(GraphPolyline polyline, GraphAnalysisScope scope) => Integrate(polyline, scope, absolute: true);
    public GraphIntegralResult AreaBetween(Func<double, double> upper, Func<double, double> lower, GraphAnalysisScope scope) => new GraphNumericalIntegrationService().AreaBetween(upper, lower, scope.EffectiveInterval);
    public double ArcLength(GraphPolyline polyline, GraphAnalysisScope scope) => polyline.ContinuousSegments.Sum(segment => segment.Zip(segment.Skip(1)).Where(pair => scope.EffectiveInterval.Contains(pair.First.X) && scope.EffectiveInterval.Contains(pair.Second.X) && pair.First.IsFinite && pair.Second.IsFinite).Sum(pair => Math.Sqrt(Math.Pow(pair.Second.X - pair.First.X, 2) + Math.Pow(pair.Second.Y - pair.First.Y, 2))));
    public IReadOnlyList<GraphFeatureMarker> Intersections(string leftId, GraphPolyline left, string rightId, GraphPolyline right, GraphAnalysisScope scope)
    {
        ArgumentNullException.ThrowIfNull(left); ArgumentNullException.ThrowIfNull(right); scope.Validate();
        var points = new List<GraphCoordinate>();
        foreach (var leftSegment in left.ContinuousSegments)
            foreach (var rightSegment in right.ContinuousSegments)
                for (var leftIndex = 1; leftIndex < leftSegment.Count; leftIndex++)
                    for (var rightIndex = 1; rightIndex < rightSegment.Count; rightIndex++)
                        if (TryIntersect(leftSegment[leftIndex - 1], leftSegment[leftIndex], rightSegment[rightIndex - 1], rightSegment[rightIndex], out var intersection) && scope.EffectiveInterval.Contains(intersection.X) && !points.Any(point => Math.Abs(point.X - intersection.X) <= 1e-8 && Math.Abs(point.Y - intersection.Y) <= 1e-8)) points.Add(intersection);
        var markers = points.OrderBy(point => point.X).ThenBy(point => point.Y).Select((point, index) => new GraphFeatureMarker($"intersection-{leftId}-{rightId}-{index}", point, "intersection", $"{leftId}:{rightId}", $"intersection:{leftId}:{rightId}:{point.X:G17}")).ToArray();
        return markers;
    }
    public IReadOnlyList<DiscontinuityMarker> Discontinuities(string sourceId, GraphPolyline polyline, GraphAnalysisScope scope)
    {
        ArgumentNullException.ThrowIfNull(polyline); scope.Validate();
        var markers = new List<DiscontinuityMarker>();
        foreach (var segment in polyline.ContinuousSegments)
        for (var index = 1; index < segment.Count; index++)
        {
            var previous = segment[index - 1]; var current = segment[index];
            if ((!double.IsFinite(previous.X) && !double.IsFinite(current.X)) || (!scope.EffectiveInterval.Contains(current.X) && !scope.EffectiveInterval.Contains(previous.X))) continue;
            var hasInfiniteValue = !double.IsFinite(previous.Y) || !double.IsFinite(current.Y);
            var hasLargeFiniteGap = double.IsFinite(previous.Y) && double.IsFinite(current.Y) && Math.Abs(current.Y - previous.Y) > 100;
            if (!hasInfiniteValue && !hasLargeFiniteGap) continue;
            var x = double.IsFinite(current.X) ? current.X : previous.X;
            if (!double.IsFinite(x)) continue;
            var coordinate = double.IsFinite(current.Y) ? current : double.IsFinite(previous.Y) ? previous : new GraphCoordinate(x, 0);
            var kind = hasInfiniteValue ? DiscontinuityKind.Infinite : DiscontinuityKind.Jump;
            var point = new GraphFeatureMarker($"discontinuity-{index}", coordinate, "discontinuity", sourceId, $"discontinuity:{sourceId}:{x:G17}");
            markers.Add(new(point, kind, double.IsFinite(previous.Y) ? previous.Y : null, double.IsFinite(current.Y) ? current.Y : null));
        }
        var segments = polyline.ContinuousSegments;
        for (var index = 1; index < segments.Count; index++)
        {
            var leftSegment = segments[index - 1]; var rightSegment = segments[index];
            if (leftSegment.Count == 0 || rightSegment.Count == 0) continue;
            var left = leftSegment[^1]; var right = rightSegment[0];
            if (!left.IsFinite || !right.IsFinite || Math.Abs(left.X - right.X) > 1e-8 || !scope.EffectiveInterval.Contains((left.X + right.X) / 2)) continue;
            var coordinate = new GraphCoordinate((left.X + right.X) / 2, (left.Y + right.Y) / 2);
            var isHole = Math.Abs(left.Y - right.Y) <= 1e-6;
            var kind = isHole ? DiscontinuityKind.Hole : DiscontinuityKind.Jump;
            var kindName = isHole ? "hole" : "jump";
            var point = new GraphFeatureMarker($"discontinuity-{kindName}-{index}", coordinate, "discontinuity", sourceId, $"discontinuity-{kindName}:{sourceId}:{coordinate.X:G17}");
            if (!markers.Any(existing => existing.Marker.Id == point.Id)) markers.Add(new(point, kind, left.Y, right.Y));
        }
        var boundaryTolerance = 1e-8;
        foreach (var point in polyline.ContinuousSegments.SelectMany(segment => segment).Where(point => point.IsFinite))
        {
            var atOpenBoundary = (!scope.EffectiveInterval.IncludeMinimum && Math.Abs(point.X - scope.EffectiveInterval.Minimum) <= boundaryTolerance) ||
                (!scope.EffectiveInterval.IncludeMaximum && Math.Abs(point.X - scope.EffectiveInterval.Maximum) <= boundaryTolerance);
            if (!atOpenBoundary) continue;
            var marker = new GraphFeatureMarker($"discontinuity-endpoint-{point.X:G17}", point, "discontinuity", sourceId, $"discontinuity-endpoint:{sourceId}:{point.X:G17}");
            if (!markers.Any(existing => existing.Marker.Id == marker.Id)) markers.Add(new(marker, DiscontinuityKind.Endpoint, null, null));
        }
        return markers;
    }
    public GraphSegment DerivativeOverlay(GraphPolyline polyline, int index)
    {
        if (index <= 0 || index >= polyline.Points.Count - 1) throw new ArgumentOutOfRangeException(nameof(index));
        var left = polyline.Points[index - 1]; var right = polyline.Points[index + 1]; var slope = (right.Y - left.Y) / (right.X - left.X); return Tangent(polyline.Points[index], slope);
    }
    public double AreaBetween(GraphPolyline left, GraphPolyline right, GraphAnalysisScope scope)
    {
        scope.Validate();
        var total = 0d;
        foreach (var leftSegment in left.ContinuousSegments)
            foreach (var rightSegment in right.ContinuousSegments)
                foreach (var leftPair in leftSegment.Zip(leftSegment.Skip(1)))
                    foreach (var rightPair in rightSegment.Zip(rightSegment.Skip(1)))
                    {
                        if (!leftPair.First.IsFinite || !leftPair.Second.IsFinite || !rightPair.First.IsFinite || !rightPair.Second.IsFinite) continue;
                        var leftMinimum = Math.Min(leftPair.First.X, leftPair.Second.X);
                        var leftMaximum = Math.Max(leftPair.First.X, leftPair.Second.X);
                        var rightMinimum = Math.Min(rightPair.First.X, rightPair.Second.X);
                        var rightMaximum = Math.Max(rightPair.First.X, rightPair.Second.X);
                        var minimum = Math.Max(scope.EffectiveInterval.Minimum, Math.Max(leftMinimum, rightMinimum));
                        var maximum = Math.Min(scope.EffectiveInterval.Maximum, Math.Min(leftMaximum, rightMaximum));
                        if (minimum >= maximum) continue;
                        var leftAtMinimum = Interpolate(leftPair.First, leftPair.Second, minimum);
                        var leftAtMaximum = Interpolate(leftPair.First, leftPair.Second, maximum);
                        var rightAtMinimum = Interpolate(rightPair.First, rightPair.Second, minimum);
                        var rightAtMaximum = Interpolate(rightPair.First, rightPair.Second, maximum);
                        total += IntegrateAbsoluteLinear(leftAtMinimum.Y - rightAtMinimum.Y, leftAtMaximum.Y - rightAtMaximum.Y, maximum - minimum);
                    }
        return total;
    }
    private static double Integrate(GraphPolyline polyline, GraphAnalysisScope scope, bool absolute)
    {
        ArgumentNullException.ThrowIfNull(polyline); scope.Validate(); var total = 0d;
        foreach (var segment in polyline.ContinuousSegments)
        foreach (var pair in segment.Zip(segment.Skip(1)))
        {
            if (!pair.First.IsFinite || !pair.Second.IsFinite || pair.First.X == pair.Second.X) continue;
            var minimum = Math.Max(Math.Min(pair.First.X, pair.Second.X), scope.EffectiveInterval.Minimum);
            var maximum = Math.Min(Math.Max(pair.First.X, pair.Second.X), scope.EffectiveInterval.Maximum);
            if (minimum >= maximum) continue;
            var firstY = Interpolate(pair.First, pair.Second, minimum).Y;
            var secondY = Interpolate(pair.First, pair.Second, maximum).Y;
            var width = maximum - minimum;
            var area = absolute ? IntegrateAbsoluteLinear(firstY, secondY, width) : width * (firstY + secondY) / 2;
            total += pair.Second.X < pair.First.X ? -area : area;
        }
        return total;
    }
    private static double IntegrateAbsoluteLinear(double first, double second, double width)
    {
        var firstMagnitude = Math.Abs(first); var secondMagnitude = Math.Abs(second);
        if (first == 0 || second == 0 || Math.Sign(first) == Math.Sign(second)) return width * (firstMagnitude + secondMagnitude) / 2;
        var magnitude = firstMagnitude + secondMagnitude;
        return magnitude == 0 ? 0 : width * (firstMagnitude * firstMagnitude + secondMagnitude * secondMagnitude) / (2 * magnitude);
    }
    private static GraphCoordinate Interpolate(GraphCoordinate first, GraphCoordinate second, double x)
    {
        var ratio = second.X == first.X ? 0 : (x - first.X) / (second.X - first.X);
        return new(x, first.Y + (second.Y - first.Y) * ratio);
    }
    private static bool TryIntersect(GraphCoordinate a, GraphCoordinate b, GraphCoordinate c, GraphCoordinate d, out GraphCoordinate point)
    {
        point = default;
        if (!a.IsFinite || !b.IsFinite || !c.IsFinite || !d.IsFinite) return false;
        var rx = b.X - a.X; var ry = b.Y - a.Y; var sx = d.X - c.X; var sy = d.Y - c.Y; var denominator = rx * sy - ry * sx;
        if (Math.Abs(denominator) <= 1e-14) return false;
        var qx = c.X - a.X; var qy = c.Y - a.Y; var t = (qx * sy - qy * sx) / denominator; var u = (qx * ry - qy * rx) / denominator;
        if (t < -1e-12 || t > 1 + 1e-12 || u < -1e-12 || u > 1 + 1e-12) return false;
        point = new(a.X + t * rx, a.Y + t * ry);
        return point.IsFinite;
    }
}
