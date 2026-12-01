namespace VoltaMathEngine.Geometry;

public enum GeometryPointOnObjectKind { Line, Segment, Ray, Circle, Ellipse, Parabola, Hyperbola }

public sealed record GeometryPointOnObject(string Id, GeometryPointOnObjectKind ObjectKind, string ParentId, double Parameter, GeometryFreedom Freedom = GeometryFreedom.Derived)
{
    public GeometryPointOnObject Validate()
    {
        if (string.IsNullOrWhiteSpace(Id) || string.IsNullOrWhiteSpace(ParentId) || Id == ParentId || !double.IsFinite(Parameter)) throw new ArgumentException("A point-on-object construction requires distinct identities and a finite intrinsic parameter.");
        if (ObjectKind is GeometryPointOnObjectKind.Segment or GeometryPointOnObjectKind.Ray && (Parameter < 0 || ObjectKind == GeometryPointOnObjectKind.Segment && Parameter > 1)) throw new ArgumentOutOfRangeException(nameof(Parameter));
        return this;
    }

    public GeometryCoordinate Evaluate(GeometryLine line)
    {
        Validate(); line.Validate(); if (ObjectKind != GeometryPointOnObjectKind.Line) throw new ArgumentException("The parent kind does not match the point-on-object kind.");
        var direction = line.Direction.Normalize(); var anchor = GeometryCoordinate.Approximate(-line.A * line.C / (line.A * line.A + line.B * line.B), -line.B * line.C / (line.A * line.A + line.B * line.B));
        return GeometryCoordinate.Approximate(anchor.X + direction.X * Parameter, anchor.Y + direction.Y * Parameter);
    }
    public GeometryCoordinate Evaluate(GeometrySegment segment)
    {
        Validate(); segment.Validate(); if (ObjectKind != GeometryPointOnObjectKind.Segment) throw new ArgumentException("The parent kind does not match the point-on-object kind.");
        return GeometryCoordinate.Approximate(segment.Start.Coordinate.X + segment.Vector.X * Parameter, segment.Start.Coordinate.Y + segment.Vector.Y * Parameter);
    }
    public GeometryCoordinate Evaluate(GeometryRay ray)
    {
        Validate(); ray.Validate(); if (ObjectKind != GeometryPointOnObjectKind.Ray) throw new ArgumentException("The parent kind does not match the point-on-object kind.");
        var direction = ray.Direction.Normalize(); return GeometryCoordinate.Approximate(ray.Origin.Coordinate.X + direction.X * Parameter, ray.Origin.Coordinate.Y + direction.Y * Parameter);
    }
    public GeometryCoordinate Evaluate(GeometryCircle circle)
    {
        Validate(); circle.Validate(); if (ObjectKind != GeometryPointOnObjectKind.Circle) throw new ArgumentException("The parent kind does not match the point-on-object kind.");
        return GeometryCoordinate.Approximate(circle.Center.Coordinate.X + circle.Radius * Math.Cos(Parameter), circle.Center.Coordinate.Y + circle.Radius * Math.Sin(Parameter));
    }
    public GeometryCoordinate Evaluate(GeometryEllipse ellipse)
    {
        Validate(); ellipse.Validate(); if (ObjectKind != GeometryPointOnObjectKind.Ellipse) throw new ArgumentException("The parent kind does not match the point-on-object kind.");
        return ellipse.PointAt(Parameter);
    }
    public GeometryCoordinate Evaluate(GeometryParabola parabola)
    {
        Validate(); parabola.Validate(); if (ObjectKind != GeometryPointOnObjectKind.Parabola) throw new ArgumentException("The parent kind does not match the point-on-object kind.");
        var normalLength = GeometryMath.Hypot(parabola.Directrix.A, parabola.Directrix.B);
        var signedDistance = parabola.Directrix.Residual(parabola.Focus.Coordinate) / normalLength;
        var normal = new GeometryVector(parabola.Directrix.A / normalLength, parabola.Directrix.B / normalLength);
        var axis = normal * Math.Sign(signedDistance);
        var tangent = new GeometryVector(-axis.Y, axis.X);
        var foot = GeometryCoordinate.Approximate(parabola.Focus.Coordinate.X - parabola.Directrix.A * parabola.Directrix.Residual(parabola.Focus.Coordinate) / (normalLength * normalLength), parabola.Focus.Coordinate.Y - parabola.Directrix.B * parabola.Directrix.Residual(parabola.Focus.Coordinate) / (normalLength * normalLength));
        var vertex = new GeometryCoordinate((parabola.Focus.Coordinate.X + foot.X) / 2, (parabola.Focus.Coordinate.Y + foot.Y) / 2);
        var focalParameter = Math.Abs(signedDistance) / 2;
        return GeometryCoordinate.Approximate(vertex.X + axis.X * focalParameter * Parameter * Parameter + tangent.X * 2 * focalParameter * Parameter, vertex.Y + axis.Y * focalParameter * Parameter * Parameter + tangent.Y * 2 * focalParameter * Parameter);
    }

    public GeometryCoordinate Evaluate(GeometryHyperbola hyperbola)
    {
        Validate(); hyperbola.Validate(); if (ObjectKind != GeometryPointOnObjectKind.Hyperbola) throw new ArgumentException("The parent kind does not match the point-on-object kind.");
        var branch = Parameter < 0 ? -1 : 1;
        var localParameter = Math.Abs(Parameter);
        var localX = branch * hyperbola.TransverseAxis * Math.Cosh(localParameter);
        var localY = hyperbola.ConjugateAxis * Math.Sinh(localParameter);
        var cos = Math.Cos(hyperbola.RotationRadians);
        var sin = Math.Sin(hyperbola.RotationRadians);
        return GeometryCoordinate.Approximate(hyperbola.Center.Coordinate.X + localX * cos - localY * sin, hyperbola.Center.Coordinate.Y + localX * sin + localY * cos);
    }
}

public sealed record GeometryDerivedPointState(string Id, string ParentId, GeometryPointOnObjectKind ParentKind, double Parameter, GeometryCoordinate Coordinate, string Provenance)
{
    public GeometryDerivedPointState Validate()
    {
        if (string.IsNullOrWhiteSpace(Id) || string.IsNullOrWhiteSpace(ParentId) || !double.IsFinite(Parameter) || !Coordinate.IsFinite || string.IsNullOrWhiteSpace(Provenance)) throw new ArgumentException("A derived point state is incomplete.");
        return this;
    }
}

public static class GeometryPointOnObjectService
{
    public static GeometryDerivedPointState Create(GeometryPointOnObject construction, GeometryCoordinate coordinate) => new GeometryDerivedPointState(construction.Validate().Id, construction.ParentId, construction.ObjectKind, construction.Parameter, coordinate.Validate(), $"point-on-{construction.ObjectKind.ToString().ToLowerInvariant()}({construction.ParentId};t={construction.Parameter:G17})").Validate();
}