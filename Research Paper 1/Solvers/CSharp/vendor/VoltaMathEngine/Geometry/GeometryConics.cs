namespace VoltaMathEngine.Geometry;

public enum GeometryConicKind { Circle, Ellipse, Parabola, Hyperbola, Point, LinePair, Empty, Unknown }

public sealed record GeometryEllipse(string Id, GeometryPoint Center, double SemiMajorAxis, double SemiMinorAxis, double RotationRadians = 0)
{
    public GeometryEllipse Validate()
    {
        if (string.IsNullOrWhiteSpace(Id) || !double.IsFinite(SemiMajorAxis) || !double.IsFinite(SemiMinorAxis) || SemiMajorAxis <= 0 || SemiMinorAxis <= 0)
            throw new ArgumentException("An ellipse requires positive finite semiaxes and a stable identity.");
        Center.Validate();
        if (!double.IsFinite(RotationRadians)) throw new ArgumentException("An ellipse rotation must be finite.", nameof(RotationRadians));
        return this;
    }

    public bool IsCircle => Math.Abs(SemiMajorAxis - SemiMinorAxis) <= 1e-12 * LongerAxis;
    private double LongerAxis => Math.Max(SemiMajorAxis, SemiMinorAxis);
    private double ShorterAxis => Math.Min(SemiMajorAxis, SemiMinorAxis);
    public double Eccentricity => Math.Sqrt(Math.Max(0, 1 - ShorterAxis / LongerAxis * (ShorterAxis / LongerAxis)));
    public double FocalDistance => Math.Sqrt(Math.Max(0, (LongerAxis - ShorterAxis) * (LongerAxis + ShorterAxis)));
    public IReadOnlyList<GeometryPoint> Foci
    {
        get
        {
            var distance = FocalDistance;
            var direction = SemiMajorAxis >= SemiMinorAxis ? RotationRadians : RotationRadians + Math.PI / 2;
            var axis = new GeometryVector(Math.Cos(direction), Math.Sin(direction)) * distance;
            return [new GeometryPoint($"{Id}:focus:0", GeometryCoordinate.Approximate(Center.Coordinate.X - axis.X, Center.Coordinate.Y - axis.Y)), new GeometryPoint($"{Id}:focus:1", GeometryCoordinate.Approximate(Center.Coordinate.X + axis.X, Center.Coordinate.Y + axis.Y))];
        }
    }

    public GeometryCoordinate PointAt(double parameter)
    {
        if (!double.IsFinite(parameter)) throw new ArgumentException("An ellipse parameter must be finite.", nameof(parameter));
        var localX = SemiMajorAxis * Math.Cos(parameter);
        var localY = SemiMinorAxis * Math.Sin(parameter);
        var cos = Math.Cos(RotationRadians); var sin = Math.Sin(RotationRadians);
        return GeometryCoordinate.Approximate(Center.Coordinate.X + localX * cos - localY * sin, Center.Coordinate.Y + localX * sin + localY * cos);
    }
}

public sealed record GeometryParabola(string Id, GeometryPoint Focus, GeometryLine Directrix, double RotationRadians = 0)
{
    public GeometryParabola Validate()
    {
        if (string.IsNullOrWhiteSpace(Id) || !double.IsFinite(RotationRadians)) throw new ArgumentException("A parabola requires a stable identity and finite rotation.");
        Focus.Validate(); Directrix.Validate();
        var focus = Focus.Coordinate;
        var residualScale = Math.Abs(Directrix.A * focus.X) + Math.Abs(Directrix.B * focus.Y) + Math.Abs(Directrix.C);
        if (Math.Abs(Directrix.Residual(focus)) <= 1e-12 * residualScale) throw new ArgumentException("A parabola focus cannot lie on its directrix.");
        return this;
    }

    public double FocalParameter => Math.Abs(Directrix.Residual(Focus.Coordinate)) / GeometryMath.Hypot(Directrix.A, Directrix.B);
    public bool SatisfiesFocusDirectrix(GeometryCoordinate point, double tolerance = 1e-9)
    {
        var distanceToFocus = GeometryMath.Hypot(point.X - Focus.Coordinate.X, point.Y - Focus.Coordinate.Y);
        var distanceToDirectrix = Math.Abs(Directrix.Residual(point)) / GeometryMath.Hypot(Directrix.A, Directrix.B);
        return Math.Abs(distanceToFocus - distanceToDirectrix) <= tolerance * Math.Max(distanceToFocus, distanceToDirectrix);
    }
}

public sealed record GeometryHyperbola(string Id, GeometryPoint Center, double TransverseAxis, double ConjugateAxis, double RotationRadians = 0)
{
    public GeometryHyperbola Validate()
    {
        if (string.IsNullOrWhiteSpace(Id) || !double.IsFinite(TransverseAxis) || !double.IsFinite(ConjugateAxis) || TransverseAxis <= 0 || ConjugateAxis <= 0 || !double.IsFinite(RotationRadians))
            throw new ArgumentException("A hyperbola requires positive finite axes and a stable identity.");
        Center.Validate();
        return this;
    }

    public double Eccentricity => Math.Sqrt(1 + ConjugateAxis / TransverseAxis * (ConjugateAxis / TransverseAxis));
    public double FocalDistance => GeometryMath.Hypot(TransverseAxis, ConjugateAxis);
    public IReadOnlyList<GeometryVector> AsymptoteDirections
    {
        get
        {
            var cos = Math.Cos(RotationRadians); var sin = Math.Sin(RotationRadians);
            var first = new GeometryVector(TransverseAxis * cos - ConjugateAxis * sin, TransverseAxis * sin + ConjugateAxis * cos);
            var second = new GeometryVector(TransverseAxis * cos + ConjugateAxis * sin, TransverseAxis * sin - ConjugateAxis * cos);
            return [first, second];
        }
    }

    public bool SatisfiesFocusDifference(GeometryCoordinate point, double tolerance = 1e-9)
    {
        var axis = new GeometryVector(Math.Cos(RotationRadians), Math.Sin(RotationRadians)) * FocalDistance;
        var left = GeometryMath.Hypot(point.X - Center.Coordinate.X + axis.X, point.Y - Center.Coordinate.Y + axis.Y);
        var right = GeometryMath.Hypot(point.X - Center.Coordinate.X - axis.X, point.Y - Center.Coordinate.Y - axis.Y);
        return Math.Abs(Math.Abs(left - right) - 2 * TransverseAxis) <= tolerance * Math.Max(TransverseAxis, Math.Max(left, right));
    }
}

public sealed record GeometryQuadraticConic(double A, double B, double C, double D, double E, double F, string SourceExpression)
{
    public GeometryQuadraticConic Validate()
    {
        if (string.IsNullOrWhiteSpace(SourceExpression) || new[] { A, B, C, D, E, F }.Any(value => !double.IsFinite(value))) throw new ArgumentException("A quadratic conic requires finite coefficients and source provenance.");
        if (Math.Abs(A) + Math.Abs(B) + Math.Abs(C) + Math.Abs(D) + Math.Abs(E) + Math.Abs(F) <= double.Epsilon) throw new ArgumentException("A quadratic conic cannot have all-zero coefficients.");
        return this;
    }
}

public sealed record GeometryConicClassification(GeometryConicKind Kind, bool IsDegenerate, GeometryCoordinate? Center, string Provenance, IReadOnlyList<GeometryDiagnostic> Diagnostics);

public sealed class GeometryConicClassifier
{
    /// <summary>
    /// Classifies the locus. Coefficients are first divided by the largest coefficient magnitude, and the shape tests then use
    /// tolerances relative to the quadratic part, so multiplying the whole equation by any nonzero scalar never changes the result.
    /// </summary>
    public GeometryConicClassification Classify(GeometryQuadraticConic conic, double tolerance = 1e-12)
    {
        conic.Validate();
        var largest = Math.Max(Math.Max(Math.Max(Math.Abs(conic.A), Math.Abs(conic.B)), Math.Max(Math.Abs(conic.C), Math.Abs(conic.D))), Math.Max(Math.Abs(conic.E), Math.Abs(conic.F)));
        var a = conic.A / largest; var b = conic.B / largest; var c = conic.C / largest; var d = conic.D / largest; var e = conic.E / largest; var f = conic.F / largest;
        var quadraticScale = Math.Max(Math.Abs(a), Math.Max(Math.Abs(b), Math.Abs(c)));
        if (quadraticScale <= tolerance)
        {
            var kind = GeometryMath.Hypot(d, e) <= tolerance ? GeometryConicKind.Empty : GeometryConicKind.LinePair;
            return new GeometryConicClassification(kind, true, null, "quadratic-classification:linear-degenerate", Array.Empty<GeometryDiagnostic>());
        }
        var discriminant = (b * b - 4 * a * c) / (quadraticScale * quadraticScale);
        var determinant = -discriminant;
        GeometryCoordinate? center = null;
        if (Math.Abs(determinant) > tolerance)
        {
            var rawDeterminant = 4 * a * c - b * b;
            center = GeometryCoordinate.Approximate((b * e - 2 * c * d) / rawDeterminant, (b * d - 2 * a * e) / rawDeterminant);
        }
        if (Math.Abs(discriminant) <= tolerance) return new GeometryConicClassification(GeometryConicKind.Parabola, false, null, "quadratic-classification:parabola", Array.Empty<GeometryDiagnostic>());
        var (valueAtCenter, valueScale) = center is { } centerPoint ? ValueAt(a, b, c, d, e, f, centerPoint.X, centerPoint.Y) : (f, Math.Abs(f));
        var onLocus = Math.Abs(valueAtCenter) <= tolerance * valueScale;
        if (discriminant > tolerance)
        {
            var kind = onLocus ? GeometryConicKind.LinePair : GeometryConicKind.Hyperbola;
            return new GeometryConicClassification(kind, onLocus, center, onLocus ? "quadratic-classification:line-pair" : "quadratic-classification:hyperbola", Array.Empty<GeometryDiagnostic>());
        }
        if (onLocus) return new GeometryConicClassification(GeometryConicKind.Point, true, center, "quadratic-classification:point", Array.Empty<GeometryDiagnostic>());
        var positiveDefinite = a + c > 0;
        var real = positiveDefinite ? valueAtCenter < 0 : valueAtCenter > 0;
        if (!real) return new GeometryConicClassification(GeometryConicKind.Empty, true, center, "quadratic-classification:empty", Array.Empty<GeometryDiagnostic>());
        var circle = Math.Abs(a - c) <= tolerance * quadraticScale && Math.Abs(b) <= tolerance * quadraticScale;
        return new GeometryConicClassification(circle ? GeometryConicKind.Circle : GeometryConicKind.Ellipse, false, center, circle ? "quadratic-classification:circle" : "quadratic-classification:ellipse", Array.Empty<GeometryDiagnostic>());
    }

    private static (double Value, double Scale) ValueAt(double a, double b, double c, double d, double e, double f, double x, double y)
    {
        var terms = new[] { a * x * x, b * x * y, c * y * y, d * x, e * y, f };
        return (terms.Sum(), terms.Sum(Math.Abs));
    }
}
