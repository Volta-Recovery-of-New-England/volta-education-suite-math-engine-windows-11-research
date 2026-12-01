using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Geometry;

public sealed class GeometryConicIntersectionService
{
    public GeometryAnalyticResult<GeometryIntersection> ConicConic(GeometryEllipse first, GeometryEllipse second, double tolerance = 1e-12)
    {
        first.Validate();
        second.Validate();
        var provenance = $"conic-conic({first.Id},{second.Id})";
        if (first.IsCircle && second.IsCircle)
        {
            var circles = new GeometryIntersectionService().CircleCircle(
                new GeometryCircle(first.Id, first.Center, first.SemiMajorAxis),
                new GeometryCircle(second.Id, second.Center, second.SemiMajorAxis),
                tolerance);
            return circles.IsSuccess && circles.Value is { } value
                ? GeometryAnalyticResult<GeometryIntersection>.Success(value with { Provenance = provenance })
                : GeometryAnalyticResult<GeometryIntersection>.Failure(circles.Diagnostics.ToArray());
        }

        var axisScale = Math.Max(Math.Max(first.SemiMajorAxis, first.SemiMinorAxis), Math.Max(second.SemiMajorAxis, second.SemiMinorAxis));
        var sameCenter = GeometryMath.Hypot(first.Center.Coordinate.X - second.Center.Coordinate.X, first.Center.Coordinate.Y - second.Center.Coordinate.Y) <= tolerance * axisScale;
        var sameRotation = Math.Abs(Math.Sin(first.RotationRadians - second.RotationRadians)) <= tolerance || first.IsCircle || second.IsCircle;
        var singularMetadata = new Dictionary<string, string>(StringComparer.Ordinal)
        {
            ["solver"] = "ellipse-parameter-sampling",
            ["conditioning"] = "singular",
            ["root-count"] = "0"
        };
        if (sameCenter && sameRotation)
        {
            if (Math.Abs(first.SemiMajorAxis - second.SemiMajorAxis) <= tolerance * Math.Max(first.SemiMajorAxis, second.SemiMajorAxis)
                && Math.Abs(first.SemiMinorAxis - second.SemiMinorAxis) <= tolerance * Math.Max(first.SemiMinorAxis, second.SemiMinorAxis))
            {
                singularMetadata["classification"] = "coincident";
                return GeometryAnalyticResult<GeometryIntersection>.Success(new GeometryIntersection(GeometryIntersectionKind.Coincident, [], provenance, singularMetadata));
            }
            return ConcentricAligned(first, second, tolerance, provenance);
        }

        var roots = new NumericalRootFindingService().FindRoots(parameter => ResidualOnSecond(first, second, parameter), 0, 2 * Math.PI, 2049, Math.Max(tolerance, 1e-10));
        var points = roots.Select((root, index) => new GeometryPoint($"{first.Id}:{second.Id}:{index}", first.PointAt(root.X))).ToArray();
        if (points.Length == 0)
        {
            var metadata = new Dictionary<string, string>(singularMetadata, StringComparer.Ordinal)
            {
                ["conditioning"] = "sampled",
                ["classification"] = "none"
            };
            return GeometryAnalyticResult<GeometryIntersection>.Success(new GeometryIntersection(GeometryIntersectionKind.None, [], provenance + ":sampled-parameter-window", metadata));
        }
        if (points.Length > 4)
            return GeometryAnalyticResult<GeometryIntersection>.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.UnsupportedOperation, "ellipse-ellipse-intersection", "The ellipse-pair solver could not resolve the requested finite intersection.", new[] { first.Id, second.Id }));
        var kind = points.Length switch
        {
            1 => GeometryIntersectionKind.Tangent,
            2 => GeometryIntersectionKind.TwoPoints,
            4 => GeometryIntersectionKind.FourPoints,
            _ => GeometryIntersectionKind.MultiplePoints
        };
        var resultMetadata = new Dictionary<string, string>(StringComparer.Ordinal)
        {
            ["solver"] = "ellipse-parameter-sampling",
            ["root-count"] = points.Length.ToString(System.Globalization.CultureInfo.InvariantCulture),
            ["classification"] = kind.ToString(),
            ["conditioning"] = points.Length == 1 ? "tangent-candidate" : "sampled"
        };
        return GeometryAnalyticResult<GeometryIntersection>.Success(new GeometryIntersection(kind, points, provenance + ":sampled-parameter-window", resultMetadata));
    }
    public GeometryAnalyticResult<GeometryIntersection> CircleCircle(GeometryCircle first, GeometryCircle second, double tolerance = 1e-12)
    {
        first.Validate(); second.Validate();
        var result = new GeometryIntersectionService().CircleCircle(first, second, tolerance);
        return result.IsSuccess && result.Value is { } value
            ? GeometryAnalyticResult<GeometryIntersection>.Success(value with { Provenance = $"conic-conic({first.Id},{second.Id})" })
            : GeometryAnalyticResult<GeometryIntersection>.Failure(result.Diagnostics.ToArray());
    }
    public GeometryAnalyticResult<GeometryIntersection> ConicConic(GeometryParabola first, GeometryParabola second, double tolerance = 1e-10)
    {
        first.Validate(); second.Validate();
        var provenance = $"conic-conic({first.Id},{second.Id})";
        var parameterLimit = ParabolaParameterLimit(first, second);
        var roots = FindParameterRoots(parameter => ParabolaResidual(second, ParabolaPointAt(first, parameter)), -parameterLimit, parameterLimit, tolerance);
        return BuildParametricIntersection(first.Id, second.Id, roots, parameter => ParabolaPointAt(first, parameter), provenance, "parabola-parabola");
    }

    public GeometryAnalyticResult<GeometryIntersection> ConicConic(GeometryParabola first, GeometryHyperbola second, double tolerance = 1e-10)
    {
        first.Validate(); second.Validate();
        var provenance = $"conic-conic({first.Id},{second.Id})";
        var roots = FindParameterRoots(parameter => HyperbolaResidual(second, ParabolaPointAt(first, parameter)), -32, 32, tolerance);
        return BuildParametricIntersection(first.Id, second.Id, roots, parameter => ParabolaPointAt(first, parameter), provenance, "parabola-hyperbola");
    }

    public GeometryAnalyticResult<GeometryIntersection> ConicConic(GeometryHyperbola first, GeometryHyperbola second, double tolerance = 1e-10)
    {
        first.Validate(); second.Validate();
        var provenance = $"conic-conic({first.Id},{second.Id})";
        var points = new List<GeometryPoint>();
        for (var branch = -1; branch <= 1; branch += 2)
        {
            var roots = FindParameterRoots(parameter => HyperbolaResidual(second, HyperbolaPointAt(first, branch, parameter)), -8, 8, tolerance);
            points.AddRange(roots.Select((parameter, index) => new GeometryPoint($"{first.Id}:{second.Id}:{branch}:{index}", HyperbolaPointAt(first, branch, parameter))));
        }
        return ClassifyParametricPoints(points, provenance, "hyperbola-hyperbola");
    }
    public GeometryAnalyticResult<GeometryIntersection> LineParabola(GeometryLine line, GeometryParabola parabola, double tolerance = 1e-12)
    {
        line.Validate(); parabola.Validate();
        var (lineA, lineB, lineC) = GeometryMath.UnitLine(line);
        var basePoint = new GeometryCoordinate(-lineC * lineA, -lineC * lineB);
        var directionX = lineB;
        var directionY = -lineA;
        var focusDeltaX = basePoint.X - parabola.Focus.Coordinate.X;
        var focusDeltaY = basePoint.Y - parabola.Focus.Coordinate.Y;
        var directrixNorm = GeometryMath.Hypot(parabola.Directrix.A, parabola.Directrix.B);
        var directrixAtBase = parabola.Directrix.Residual(basePoint) / directrixNorm;
        var directrixDirection = (parabola.Directrix.A * directionX + parabola.Directrix.B * directionY) / directrixNorm;
        var quadratic = 1 - directrixDirection * directrixDirection;
        var linear = 2 * (focusDeltaX * directionX + focusDeltaY * directionY) - 2 * directrixAtBase * directrixDirection;
        var constant = focusDeltaX * focusDeltaX + focusDeltaY * focusDeltaY - directrixAtBase * directrixAtBase;
        var magnitudes = new QuadraticMagnitudes(
            1 + directrixDirection * directrixDirection,
            2 * (Math.Abs(focusDeltaX * directionX) + Math.Abs(focusDeltaY * directionY) + Math.Abs(directrixAtBase * directrixDirection)),
            focusDeltaX * focusDeltaX + focusDeltaY * focusDeltaY + directrixAtBase * directrixAtBase);
        return FromQuadratic((lineA, lineB, lineC), line.Id, quadratic, linear, constant, magnitudes, $"line-parabola({line.Id},{parabola.Id})", tolerance);
    }

    public GeometryAnalyticResult<GeometryIntersection> LineHyperbola(GeometryLine line, GeometryHyperbola hyperbola, double tolerance = 1e-12)
    {
        line.Validate(); hyperbola.Validate();
        var (lineA, lineB, lineC) = GeometryMath.UnitLine(line);
        var basePoint = new GeometryCoordinate(-lineC * lineA, -lineC * lineB);
        var directionX = lineB;
        var directionY = -lineA;
        var cos = Math.Cos(hyperbola.RotationRadians);
        var sin = Math.Sin(hyperbola.RotationRadians);
        var offsetX = basePoint.X - hyperbola.Center.Coordinate.X;
        var offsetY = basePoint.Y - hyperbola.Center.Coordinate.Y;
        var localBaseX = offsetX * cos + offsetY * sin;
        var localBaseY = -offsetX * sin + offsetY * cos;
        var localDirectionX = directionX * cos + directionY * sin;
        var localDirectionY = -directionX * sin + directionY * cos;
        var aSquared = hyperbola.TransverseAxis * hyperbola.TransverseAxis;
        var bSquared = hyperbola.ConjugateAxis * hyperbola.ConjugateAxis;
        var quadratic = localDirectionX * localDirectionX / aSquared - localDirectionY * localDirectionY / bSquared;
        var linear = 2 * localBaseX * localDirectionX / aSquared - 2 * localBaseY * localDirectionY / bSquared;
        var constant = localBaseX * localBaseX / aSquared - localBaseY * localBaseY / bSquared - 1;
        var magnitudes = new QuadraticMagnitudes(
            localDirectionX * localDirectionX / aSquared + localDirectionY * localDirectionY / bSquared,
            2 * Math.Abs(localBaseX * localDirectionX) / aSquared + 2 * Math.Abs(localBaseY * localDirectionY) / bSquared,
            localBaseX * localBaseX / aSquared + localBaseY * localBaseY / bSquared + 1);
        return FromQuadratic((lineA, lineB, lineC), line.Id, quadratic, linear, constant, magnitudes, $"line-hyperbola({line.Id},{hyperbola.Id})", tolerance);
    }

    public GeometryAnalyticResult<GeometryIntersection> LineEllipse(GeometryLine line, GeometryEllipse ellipse, double tolerance = 1e-12)
    {
        line.Validate(); ellipse.Validate();
        var cos = Math.Cos(ellipse.RotationRadians);
        var sin = Math.Sin(ellipse.RotationRadians);
        var center = ellipse.Center.Coordinate;
        var provenance = $"line-ellipse({line.Id},{ellipse.Id})";
        // Unit normal: the line's scale cannot influence the classification, and the local offset is a true signed distance.
        var (unitA, unitB, unitC) = GeometryMath.UnitLine(line);
        var a = unitA * cos + unitB * sin;
        var b = -unitA * sin + unitB * cos;
        var c = unitA * center.X + unitB * center.Y + unitC;
        var baseLocal = new GeometryCoordinate(-c * a, -c * b);
        var directionX = -b;
        var directionY = a;
        var inverseMajor = 1 / (ellipse.SemiMajorAxis * ellipse.SemiMajorAxis);
        var inverseMinor = 1 / (ellipse.SemiMinorAxis * ellipse.SemiMinorAxis);
        // f(t) = quadratic*t^2 + 2*half*t + constant is the ellipse equation (minus one) along base + t*direction.
        var quadratic = directionX * directionX * inverseMajor + directionY * directionY * inverseMinor;
        var half = baseLocal.X * directionX * inverseMajor + baseLocal.Y * directionY * inverseMinor;
        var constant = baseLocal.X * baseLocal.X * inverseMajor + baseLocal.Y * baseLocal.Y * inverseMinor - 1;
        // Dimensionless: how far the line's closest approach (in ellipse-normalised units) lies inside (+) or outside (-) the curve.
        var depth = half * half / quadratic - constant;
        GeometryCoordinate ToWorld(double parameter)
        {
            var localX = baseLocal.X + directionX * parameter;
            var localY = baseLocal.Y + directionY * parameter;
            return GeometryCoordinate.Approximate(center.X + localX * cos - localY * sin, center.Y + localX * sin + localY * cos);
        }
        if (depth < -tolerance) return GeometryAnalyticResult<GeometryIntersection>.Success(GeometryIntersection.None(provenance));
        var midpoint = -half / quadratic;
        if (depth <= tolerance) return GeometryAnalyticResult<GeometryIntersection>.Success(new GeometryIntersection(GeometryIntersectionKind.Tangent, new[] { new GeometryPoint($"{line.Id}:{ellipse.Id}:tangent", ToWorld(midpoint)) }, provenance));
        var reach = Math.Sqrt(depth / quadratic);
        return GeometryAnalyticResult<GeometryIntersection>.Success(new GeometryIntersection(GeometryIntersectionKind.TwoPoints, new[] { new GeometryPoint($"{line.Id}:{ellipse.Id}:0", ToWorld(midpoint + reach)), new GeometryPoint($"{line.Id}:{ellipse.Id}:1", ToWorld(midpoint - reach)) }, provenance));
    }

    /// <summary>
    /// Closed-form intersection of two concentric ellipses whose axes are parallel. With X = x^2 and Y = y^2 in the shared axis frame
    /// the two equations are linear, so the contact set is (+-sqrt(X), +-sqrt(Y)) whenever X and Y are nonnegative.
    /// </summary>
    private static GeometryAnalyticResult<GeometryIntersection> ConcentricAligned(GeometryEllipse first, GeometryEllipse second, double tolerance, string provenance)
    {
        var rotation = first.IsCircle ? second.RotationRadians : first.RotationRadians;
        var inverseA1 = 1 / (first.SemiMajorAxis * first.SemiMajorAxis);
        var inverseB1 = 1 / (first.SemiMinorAxis * first.SemiMinorAxis);
        var inverseA2 = 1 / (second.SemiMajorAxis * second.SemiMajorAxis);
        var inverseB2 = 1 / (second.SemiMinorAxis * second.SemiMinorAxis);
        var metadata = new Dictionary<string, string>(StringComparer.Ordinal)
        {
            ["solver"] = "concentric-closed-form",
            ["conditioning"] = "well-conditioned"
        };
        GeometryAnalyticResult<GeometryIntersection> Result(GeometryIntersectionKind kind, IReadOnlyList<GeometryPoint> points, string conditioning)
        {
            metadata["root-count"] = points.Count.ToString(System.Globalization.CultureInfo.InvariantCulture);
            metadata["classification"] = points.Count == 0 ? "none" : kind.ToString();
            metadata["conditioning"] = conditioning;
            return GeometryAnalyticResult<GeometryIntersection>.Success(new GeometryIntersection(kind, points, provenance, new Dictionary<string, string>(metadata, StringComparer.Ordinal)));
        }

        var determinant = inverseA1 * inverseB2 - inverseB1 * inverseA2;
        if (Math.Abs(determinant) <= tolerance * (inverseA1 * inverseB2 + inverseB1 * inverseA2))
            return Result(GeometryIntersectionKind.None, [], "singular");
        var xSquared = (inverseB2 - inverseB1) / determinant;
        var ySquared = (inverseA1 - inverseA2) / determinant;
        var xScale = Math.Max(first.SemiMajorAxis, second.SemiMajorAxis);
        var yScale = Math.Max(first.SemiMinorAxis, second.SemiMinorAxis);
        var xTolerance = tolerance * xScale * xScale;
        var yTolerance = tolerance * yScale * yScale;
        if (xSquared < -xTolerance || ySquared < -yTolerance)
            return Result(GeometryIntersectionKind.None, [], "well-conditioned");
        var onYAxis = xSquared <= xTolerance;
        var onXAxis = ySquared <= yTolerance;
        var x = onYAxis ? 0 : Math.Sqrt(xSquared);
        var y = onXAxis ? 0 : Math.Sqrt(ySquared);
        var cos = Math.Cos(rotation);
        var sin = Math.Sin(rotation);
        var center = first.Center.Coordinate;
        var locals = new List<(double X, double Y)>();
        foreach (var signX in onYAxis ? new[] { 1.0 } : new[] { 1.0, -1.0 })
            foreach (var signY in onXAxis ? new[] { 1.0 } : new[] { 1.0, -1.0 })
                locals.Add((signX * x, signY * y));
        if (onXAxis && onYAxis)
            return Result(GeometryIntersectionKind.None, [], "singular");
        var points = locals
            .Select((local, index) => new GeometryPoint($"{first.Id}:{second.Id}:{index}", GeometryCoordinate.Approximate(center.X + local.X * cos - local.Y * sin, center.Y + local.X * sin + local.Y * cos)))
            .ToArray();
        // Two contacts mean the ellipses touch at the ends of a shared axis (a tangent pair); four contacts are transversal crossings.
        return Result(points.Length == 4 ? GeometryIntersectionKind.FourPoints : GeometryIntersectionKind.TwoPoints, points, points.Length == 4 ? "well-conditioned" : "tangent-contact");
    }

    private static GeometryCoordinate ParabolaPointAt(GeometryParabola parabola, double parameter)
    {
        var normalLength = GeometryMath.Hypot(parabola.Directrix.A, parabola.Directrix.B);
        var signedDistance = parabola.Directrix.Residual(parabola.Focus.Coordinate) / normalLength;
        var normal = new GeometryVector(parabola.Directrix.A / normalLength, parabola.Directrix.B / normalLength);
        var axis = normal * Math.Sign(signedDistance);
        var tangent = new GeometryVector(-axis.Y, axis.X);
        var foot = new GeometryCoordinate(parabola.Focus.Coordinate.X - parabola.Directrix.A * parabola.Directrix.Residual(parabola.Focus.Coordinate) / (normalLength * normalLength), parabola.Focus.Coordinate.Y - parabola.Directrix.B * parabola.Directrix.Residual(parabola.Focus.Coordinate) / (normalLength * normalLength));
        var focalDistance = Math.Abs(signedDistance);
        var vertex = new GeometryCoordinate((parabola.Focus.Coordinate.X + foot.X) / 2, (parabola.Focus.Coordinate.Y + foot.Y) / 2);
        var focalParameter = focalDistance / 2;
        return GeometryCoordinate.Approximate(vertex.X + axis.X * focalParameter * parameter * parameter + tangent.X * 2 * focalParameter * parameter, vertex.Y + axis.Y * focalParameter * parameter * parameter + tangent.Y * 2 * focalParameter * parameter);
    }

    private static double ParabolaParameterLimit(GeometryParabola first, GeometryParabola second)
    {
        var firstVertex = ParabolaPointAt(first, 0);
        var secondVertex = ParabolaPointAt(second, 0);
        var vertexSeparation = GeometryMath.Hypot(firstVertex.X - secondVertex.X, firstVertex.Y - secondVertex.Y);
        var focalScale = Math.Min(first.FocalParameter, second.FocalParameter);
        var geometryScale = vertexSeparation / focalScale * 2;
        return Math.Max(32, Math.Min(Math.Sqrt(double.MaxValue) / 4, geometryScale));
    }

    private static GeometryCoordinate HyperbolaPointAt(GeometryHyperbola hyperbola, int branch, double parameter)
    {
        var localX = branch * hyperbola.TransverseAxis * Math.Cosh(parameter);
        var localY = hyperbola.ConjugateAxis * Math.Sinh(parameter);
        var cos = Math.Cos(hyperbola.RotationRadians);
        var sin = Math.Sin(hyperbola.RotationRadians);
        return GeometryCoordinate.Approximate(hyperbola.Center.Coordinate.X + localX * cos - localY * sin, hyperbola.Center.Coordinate.Y + localX * sin + localY * cos);
    }

    private static double ParabolaResidual(GeometryParabola parabola, GeometryCoordinate point)
    {
        var dx = point.X - parabola.Focus.Coordinate.X;
        var dy = point.Y - parabola.Focus.Coordinate.Y;
        var normalLength = GeometryMath.Hypot(parabola.Directrix.A, parabola.Directrix.B);
        var directrixResidual = parabola.Directrix.Residual(point);
        return dx * dx + dy * dy - directrixResidual * directrixResidual / (normalLength * normalLength);
    }

    private static double HyperbolaResidual(GeometryHyperbola hyperbola, GeometryCoordinate point)
    {
        var dx = point.X - hyperbola.Center.Coordinate.X;
        var dy = point.Y - hyperbola.Center.Coordinate.Y;
        var cos = Math.Cos(hyperbola.RotationRadians);
        var sin = Math.Sin(hyperbola.RotationRadians);
        var localX = dx * cos + dy * sin;
        var localY = -dx * sin + dy * cos;
        return localX * localX / (hyperbola.TransverseAxis * hyperbola.TransverseAxis) - localY * localY / (hyperbola.ConjugateAxis * hyperbola.ConjugateAxis) - 1;
    }

    private static IReadOnlyList<double> FindParameterRoots(Func<double, double> function, double minimum, double maximum, double tolerance)
        => new NumericalRootFindingService().FindRoots(function, minimum, maximum, 4097, tolerance).Select(root => root.X).ToArray();

    private static GeometryAnalyticResult<GeometryIntersection> BuildParametricIntersection(string firstId, string secondId, IReadOnlyList<double> roots, Func<double, GeometryCoordinate> pointAt, string provenance, string operation)
    {
        var points = roots.Select((parameter, index) => new GeometryPoint($"{firstId}:{secondId}:{index}", pointAt(parameter))).ToArray();
        return ClassifyParametricPoints(points, provenance, operation);
    }

    private static GeometryAnalyticResult<GeometryIntersection> ClassifyParametricPoints(IReadOnlyList<GeometryPoint> points, string provenance, string operation)
    {
        var windowedProvenance = provenance + ":bounded-parameter-window";
        var metadata = new Dictionary<string, string>(StringComparer.Ordinal)
        {
            ["solver"] = "bounded-parameter-window",
            ["root-count"] = points.Count.ToString(System.Globalization.CultureInfo.InvariantCulture),
            ["conditioning"] = points.Count == 1 ? "tangent-candidate" : "sampled"
        };
        if (points.Count == 0)
        {
            metadata["classification"] = "none";
            return GeometryAnalyticResult<GeometryIntersection>.Success(new GeometryIntersection(GeometryIntersectionKind.None, [], windowedProvenance, metadata));
        }
        if (points.Count > 4)
            return GeometryAnalyticResult<GeometryIntersection>.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.DegenerateObject, operation + "-conditioning", "The bounded conic-pair solver produced more than four intersections.", points.Select(point => point.Id).ToArray()));
        var kind = points.Count switch { 1 => GeometryIntersectionKind.Tangent, 2 => GeometryIntersectionKind.TwoPoints, 4 => GeometryIntersectionKind.FourPoints, _ => GeometryIntersectionKind.MultiplePoints };
        metadata["classification"] = kind.ToString();
        return GeometryAnalyticResult<GeometryIntersection>.Success(new GeometryIntersection(kind, points, windowedProvenance, metadata));
    }
    /// <summary>Sums of the absolute values of the terms behind each quadratic coefficient; they set the scale for relative tests.</summary>
    private readonly record struct QuadraticMagnitudes(double Quadratic, double Linear, double Constant);

    private static GeometryAnalyticResult<GeometryIntersection> FromQuadratic((double A, double B, double C) unitLine, string lineId, double quadratic, double linear, double constant, QuadraticMagnitudes magnitudes, string provenance, double tolerance)
    {
        var roots = new List<double>();
        var discriminant = double.NaN;
        var metadata = new Dictionary<string, string>(StringComparer.Ordinal)
        {
            ["quadratic-coefficient"] = quadratic.ToString("G17", System.Globalization.CultureInfo.InvariantCulture),
            ["linear-coefficient"] = linear.ToString("G17", System.Globalization.CultureInfo.InvariantCulture),
            ["constant-coefficient"] = constant.ToString("G17", System.Globalization.CultureInfo.InvariantCulture)
        };
        var discriminantScale = magnitudes.Linear * magnitudes.Linear + 4 * magnitudes.Quadratic * magnitudes.Constant;
        GeometryIntersection Create(GeometryIntersectionKind kind, IReadOnlyList<GeometryPoint> points, string classification)
        {
            metadata["classification"] = classification;
            metadata["root-count"] = points.Count.ToString(System.Globalization.CultureInfo.InvariantCulture);
            if (double.IsFinite(discriminant))
            {
                metadata["discriminant"] = discriminant.ToString("G17", System.Globalization.CultureInfo.InvariantCulture);
                metadata["conditioning"] = Math.Abs(discriminant) <= Math.Sqrt(tolerance) * discriminantScale ? "near-tangent" : "well-conditioned";
            }
            else
                metadata["conditioning"] = "linear-or-degenerate";
            return new GeometryIntersection(kind, points, provenance, new Dictionary<string, string>(metadata, StringComparer.Ordinal));
        }

        if (Math.Abs(quadratic) <= tolerance * magnitudes.Quadratic)
        {
            if (Math.Abs(linear) <= tolerance * magnitudes.Linear)
                return GeometryAnalyticResult<GeometryIntersection>.Success(Math.Abs(constant) <= tolerance * magnitudes.Constant
                    ? Create(GeometryIntersectionKind.Coincident, [], "coincident")
                    : Create(GeometryIntersectionKind.None, [], "none"));
            roots.Add(-constant / linear);
        }
        else
        {
            discriminant = linear * linear - 4 * quadratic * constant;
            if (discriminant < -tolerance * discriminantScale)
                return GeometryAnalyticResult<GeometryIntersection>.Success(Create(GeometryIntersectionKind.None, [], "none"));
            if (Math.Abs(discriminant) <= tolerance * discriminantScale)
                roots.Add(-linear / (2 * quadratic));
            else
            {
                var root = Math.Sqrt(discriminant);
                roots.Add((-linear - root) / (2 * quadratic));
                roots.Add((-linear + root) / (2 * quadratic));
            }
        }
        // The parameter runs along the unit direction (B, -A) from the foot of the perpendicular from the origin.
        var points = roots.Select((parameter, index) => new GeometryPoint($"{lineId}:{index}", GeometryCoordinate.Approximate(-unitLine.C * unitLine.A + parameter * unitLine.B, -unitLine.C * unitLine.B - parameter * unitLine.A))).ToArray();
        var kind = points.Length switch { 0 => GeometryIntersectionKind.None, 1 => GeometryIntersectionKind.Tangent, 2 => GeometryIntersectionKind.TwoPoints, _ => GeometryIntersectionKind.MultiplePoints };
        return GeometryAnalyticResult<GeometryIntersection>.Success(Create(kind, points, kind.ToString().ToLowerInvariant()));
    }
    private static double ResidualOnSecond(GeometryEllipse first, GeometryEllipse second, double parameter)
    {
        var point = first.PointAt(parameter);
        var dx = point.X - second.Center.Coordinate.X;
        var dy = point.Y - second.Center.Coordinate.Y;
        var cos = Math.Cos(second.RotationRadians);
        var sin = Math.Sin(second.RotationRadians);
        var localX = dx * cos + dy * sin;
        var localY = -dx * sin + dy * cos;
        return localX * localX / (second.SemiMajorAxis * second.SemiMajorAxis) + localY * localY / (second.SemiMinorAxis * second.SemiMinorAxis) - 1;
    }    }
