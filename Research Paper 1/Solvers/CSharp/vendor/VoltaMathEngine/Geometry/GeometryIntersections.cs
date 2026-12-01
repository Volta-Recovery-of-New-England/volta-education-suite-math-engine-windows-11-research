using System.Globalization;

namespace VoltaMathEngine.Geometry;

public sealed class GeometryIntersectionService
{
    public GeometryAnalyticResult<GeometryIntersection> CircleCircle(GeometryCircle first, GeometryCircle second, double tolerance = 1e-12)
    {
        first.Validate();
        second.Validate();
        var dx = second.Center.Coordinate.X - first.Center.Coordinate.X;
        var dy = second.Center.Coordinate.Y - first.Center.Coordinate.Y;
        var distance = GeometryMath.Hypot(dx, dy);
        var radiusDifference = Math.Abs(first.Radius - second.Radius);
        var radiusSum = first.Radius + second.Radius;
        var lengthTolerance = tolerance * radiusSum;
        var radiusScale = radiusSum > 0 ? radiusSum : 1;
        var tangencyGap = Math.Min(Math.Abs(distance - radiusSum), Math.Abs(distance - radiusDifference));
        var normalizedGap = tangencyGap / radiusScale;
        var metadata = new Dictionary<string, string>(StringComparer.Ordinal)
        {
            ["center-distance"] = distance.ToString("G17", System.Globalization.CultureInfo.InvariantCulture),
            ["normalized-tangency-gap"] = normalizedGap.ToString("G17", System.Globalization.CultureInfo.InvariantCulture),
            ["conditioning"] = distance <= lengthTolerance
                ? "singular"
                : normalizedGap <= Math.Sqrt(tolerance)
                    ? "near-tangent"
                    : "well-conditioned"
        };
        var provenance = $"circle-circle({first.Id},{second.Id})";
        GeometryIntersection Create(GeometryIntersectionKind kind, IReadOnlyList<GeometryPoint> points, string classification)
        {
            metadata["classification"] = classification;
            return new GeometryIntersection(kind, points, provenance, new Dictionary<string, string>(metadata, StringComparer.Ordinal));
        }

        if (distance <= lengthTolerance && radiusDifference <= lengthTolerance)
            return GeometryAnalyticResult<GeometryIntersection>.Success(Create(GeometryIntersectionKind.Coincident, [], "coincident"));
        if (distance > radiusSum + lengthTolerance)
            return GeometryAnalyticResult<GeometryIntersection>.Success(Create(GeometryIntersectionKind.None, [], "disjoint"));
        if (distance < radiusDifference - lengthTolerance || distance <= lengthTolerance)
            return GeometryAnalyticResult<GeometryIntersection>.Success(Create(GeometryIntersectionKind.None, [], "contained"));
        var a = (first.Radius * first.Radius - second.Radius * second.Radius + distance * distance) / (2 * distance);
        var baseX = first.Center.Coordinate.X + a * dx / distance;
        var baseY = first.Center.Coordinate.Y + a * dy / distance;
        if (tangencyGap <= lengthTolerance)
            return GeometryAnalyticResult<GeometryIntersection>.Success(Create(GeometryIntersectionKind.Tangent, [new GeometryPoint($"{first.Id}:{second.Id}:tangent", GeometryCoordinate.Approximate(baseX, baseY))], "tangent"));
        var h = Math.Sqrt(Math.Max(0, (radiusSum - distance) * (radiusSum + distance) * (distance - radiusDifference) * (distance + radiusDifference) / (4 * distance * distance)));
        var offsetX = -dy * h / distance;
        var offsetY = dx * h / distance;
        return GeometryAnalyticResult<GeometryIntersection>.Success(Create(GeometryIntersectionKind.TwoPoints, [new GeometryPoint($"{first.Id}:{second.Id}:0", GeometryCoordinate.Approximate(baseX + offsetX, baseY + offsetY)), new GeometryPoint($"{first.Id}:{second.Id}:1", GeometryCoordinate.Approximate(baseX - offsetX, baseY - offsetY))], "secant"));
    }
    private static GeometryLine SegmentCarrier(GeometrySegment segment)
    {
        var a = segment.End.Coordinate.Y - segment.Start.Coordinate.Y;
        var b = segment.Start.Coordinate.X - segment.End.Coordinate.X;
        return new GeometryLine($"segment-line:{segment.Id}", a, b, -(a * segment.Start.Coordinate.X + b * segment.Start.Coordinate.Y));
    }
    public GeometryAnalyticResult<GeometryIntersection> SegmentLine(GeometrySegment segment, GeometryLine line, double tolerance = 1e-10)
    {
        segment.Validate(); line.Validate(); var result = new GeometryAnalyticService().Intersect(line, SegmentCarrier(segment)); if (!result.IsSuccess) return result; if (result.Value!.Kind == GeometryIntersectionKind.Coincident) return GeometryAnalyticResult<GeometryIntersection>.Success(new GeometryIntersection(GeometryIntersectionKind.Overlap, new[] { segment.Start, segment.End }, $"segment-line({segment.Id},{line.Id})")); if (result.Value.Points.Count == 0) return result; var point = result.Value.Points[0]; return GeometryAnalyticResult<GeometryIntersection>.Success(segment.Contains(point.Coordinate, tolerance) && line.Contains(point.Coordinate, tolerance) ? result.Value with { Provenance = $"segment-line({segment.Id},{line.Id})" } : GeometryIntersection.None($"segment-line({segment.Id},{line.Id})"));
    }
}

public sealed record GeometryEquationInspection(string SourceId, string Equation, GeometryGraphRepresentation Representation, string Provenance, long Revision)
{
    public GeometryEquationInspection Validate()
    {
        if (string.IsNullOrWhiteSpace(SourceId) || string.IsNullOrWhiteSpace(Equation) || string.IsNullOrWhiteSpace(Provenance) || Revision < 0)
            throw new ArgumentException("A geometry equation inspection is incomplete.");
        return this;
    }
}
public sealed class GeometryEquationInspector
{
    public string Line(GeometryLine line) { line.Validate(); return $"{line.A:G17}x + {line.B:G17}y + {line.C:G17} = 0"; }
    public string Circle(GeometryCircle circle) { circle.Validate(); return $"(x - {circle.Center.Coordinate.X:G17})^2 + (y - {circle.Center.Coordinate.Y:G17})^2 = {circle.Radius:G17}^2"; }
    public string Quadratic(GeometryQuadraticConic conic) { conic.Validate(); return $"{conic.A:G17}x^2 + {conic.B:G17}xy + {conic.C:G17}y^2 + {conic.D:G17}x + {conic.E:G17}y + {conic.F:G17} = 0"; }
    public string Ellipse(GeometryEllipse ellipse)
    {
        ellipse.Validate();
        var cos = Math.Cos(ellipse.RotationRadians).ToString("G17"); var sin = Math.Sin(ellipse.RotationRadians).ToString("G17");
        return $"(({cos}(x - {ellipse.Center.Coordinate.X:G17}) + {sin}(y - {ellipse.Center.Coordinate.Y:G17}))/{ellipse.SemiMajorAxis:G17})^2 + (({-double.Parse(sin, CultureInfo.InvariantCulture):G17}(x - {ellipse.Center.Coordinate.X:G17}) + {cos}(y - {ellipse.Center.Coordinate.Y:G17}))/{ellipse.SemiMinorAxis:G17})^2 = 1";
    }
    public string Parabola(GeometryParabola parabola)
    {
        parabola.Validate();
        var norm = GeometryMath.Hypot(parabola.Directrix.A, parabola.Directrix.B);
        return $"sqrt((x - {parabola.Focus.Coordinate.X:G17})^2 + (y - {parabola.Focus.Coordinate.Y:G17})^2) = abs({parabola.Directrix.A:G17}x + {parabola.Directrix.B:G17}y + {parabola.Directrix.C:G17})/{norm:G17}";
    }
    public string Hyperbola(GeometryHyperbola hyperbola)
    {
        hyperbola.Validate();
        var cos = Math.Cos(hyperbola.RotationRadians).ToString("G17"); var sin = Math.Sin(hyperbola.RotationRadians).ToString("G17");
        return $"(({cos}(x - {hyperbola.Center.Coordinate.X:G17}) + {sin}(y - {hyperbola.Center.Coordinate.Y:G17}))/{hyperbola.TransverseAxis:G17})^2 - (({-double.Parse(sin, CultureInfo.InvariantCulture):G17}(x - {hyperbola.Center.Coordinate.X:G17}) + {cos}(y - {hyperbola.Center.Coordinate.Y:G17}))/{hyperbola.ConjugateAxis:G17})^2 = 1";
    }
}
