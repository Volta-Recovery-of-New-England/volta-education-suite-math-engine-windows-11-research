using VoltaMathEngine.Graphing;

using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Geometry;

public enum GeometryObjectKind { Point, Line, Segment, Ray, Circle, Arc, Conic, Polygon, Triangle, Transformation, Locus, Measurement, Constraint, Derived }

public enum GeometryValidity { Valid, Invalid, Unresolved }

public enum GeometryFreedom { Free, Derived }

public enum GeometryDiagnosticKind { InvalidDefinition, MissingDependency, CyclicDependency, UnsupportedOperation, DegenerateObject, InvalidCoordinate, InvalidViewport }

public sealed record GeometryDiagnostic(GeometryDiagnosticKind Kind, string Code, string Message, IReadOnlyList<string>? ObjectIds = null);

public sealed record GeometryIdentity(string Id, string? Label = null)
{
    public GeometryIdentity Validate()
    {
        if (string.IsNullOrWhiteSpace(Id)) throw new ArgumentException("A geometry object requires a stable identity.", nameof(Id));
        return this;
    }
}

public sealed record GeometryDefinition(string Expression, IReadOnlyDictionary<string, string>? Parameters = null)
{
    public GeometryDefinition Validate()
    {
        if (string.IsNullOrWhiteSpace(Expression)) throw new ArgumentException("A geometry definition requires a mathematical expression.", nameof(Expression));
        return this;
    }
}

public sealed record GeometryPresentationMetadata(string? Label = null, bool IsVisible = true, int ZIndex = 0);

public sealed record GeometryConstructionObject(
    GeometryIdentity Identity,
    GeometryObjectKind Kind,
    GeometryFreedom Freedom,
    IReadOnlyCollection<string> Dependencies,
    GeometryDefinition Definition,
    GeometryValidity Validity = GeometryValidity.Valid,
    GeometryPresentationMetadata? Presentation = null,
    long Revision = 0)
{
    public GeometryConstructionObject Validate()
    {
        Identity.Validate();
        Definition.Validate();
        if (Revision < 0) throw new ArgumentOutOfRangeException(nameof(Revision));
        if (Dependencies is null || Dependencies.Any(string.IsNullOrWhiteSpace)) throw new ArgumentException("Geometry dependencies must use stable object identities.", nameof(Dependencies));
        return this with { Presentation = Presentation ?? new GeometryPresentationMetadata() };
    }
}

public sealed record GeometryOperationResult(bool IsSuccess, IReadOnlyList<GeometryDiagnostic> Diagnostics)
{
    public static GeometryOperationResult Success() => new(true, []);
    public static GeometryOperationResult Failure(params GeometryDiagnostic[] diagnostics) => new(false, diagnostics);
}

public readonly record struct GeometryCoordinate(double X, double Y, Exactness Exactness = Exactness.Approximate, string? XSource = null, string? YSource = null)
{
    public bool IsFinite => double.IsFinite(X) && double.IsFinite(Y);

    public GeometryCoordinate Validate()
    {
        if (!IsFinite) throw new ArgumentException("Geometry coordinates must be finite.");
        if (Exactness == Exactness.Exact && (string.IsNullOrWhiteSpace(XSource) || string.IsNullOrWhiteSpace(YSource)))
            throw new ArgumentException("Exact geometry coordinates must retain source expressions.");
        return this;
    }

    public static GeometryCoordinate Approximate(double x, double y) => new GeometryCoordinate(x, y).Validate();

    public static GeometryCoordinate Exact(double x, double y, string xSource, string ySource) => new GeometryCoordinate(x, y, Exactness.Exact, xSource, ySource).Validate();
}

public sealed record GeometryViewport(GeometryCoordinate Center, double PixelsPerWorldUnit, double DeviceScale = 1, long Revision = 0)
{
    public GeometryViewport Validate()
    {
        Center.Validate();
        if (!double.IsFinite(PixelsPerWorldUnit) || PixelsPerWorldUnit <= 0) throw new ArgumentOutOfRangeException(nameof(PixelsPerWorldUnit));
        if (!double.IsFinite(DeviceScale) || DeviceScale <= 0) throw new ArgumentOutOfRangeException(nameof(DeviceScale));
        if (Revision < 0) throw new ArgumentOutOfRangeException(nameof(Revision));
        return this;
    }
}

public sealed class GeometryCoordinateTransform
{
    public GeometryCoordinateTransform(GeometryViewport viewport) => Viewport = viewport.Validate();

    public GeometryViewport Viewport { get; private set; }

    public void UpdateViewport(GeometryViewport viewport) => Viewport = viewport.Validate();

    public GraphProjection CreateProjection(double width, double height)
    {
        if (!double.IsFinite(width) || !double.IsFinite(height) || width <= 0 || height <= 0)
            throw new ArgumentOutOfRangeException(nameof(width));
        var scale = Viewport.PixelsPerWorldUnit * Viewport.DeviceScale;
        var halfWidth = width / (2 * scale);
        var halfHeight = height / (2 * scale);
        return new GraphViewport(
            Viewport.Center.X - halfWidth,
            Viewport.Center.X + halfWidth,
            Viewport.Center.Y - halfHeight,
            Viewport.Center.Y + halfHeight,
            PreserveAspect: true,
            ShowAxes: true,
            Scale: scale).CreateProjection(new GraphSize(width, height));
    }

    public (double X, double Y) ToScreen(GeometryCoordinate world, double width, double height)
    {
        world.Validate();
        if (!double.IsFinite(width) || !double.IsFinite(height) || width < 0 || height < 0) throw new ArgumentOutOfRangeException(nameof(width));
        if (width == 0 || height == 0)
        {
            var scale = Viewport.PixelsPerWorldUnit * Viewport.DeviceScale;
            return (width / 2 + (world.X - Viewport.Center.X) * scale, height / 2 - (world.Y - Viewport.Center.Y) * scale);
        }
        var screen = CreateProjection(width, height).ToScreen(new GraphCoordinate(world.X, world.Y));
        return (screen.X, screen.Y);
    }

    public GeometryCoordinate ToWorld(double screenX, double screenY, double width, double height)
    {
        if (!double.IsFinite(screenX) || !double.IsFinite(screenY) || !double.IsFinite(width) || !double.IsFinite(height) || width < 0 || height < 0)
            throw new ArgumentException("Screen coordinates and canvas dimensions must be finite.");
        if (width == 0 || height == 0)
        {
            var scale = Viewport.PixelsPerWorldUnit * Viewport.DeviceScale;
            return GeometryCoordinate.Approximate(Viewport.Center.X + (screenX - width / 2) / scale, Viewport.Center.Y - (screenY - height / 2) / scale);
        }
        var world = CreateProjection(width, height).ToWorld(new GraphScreenPoint(screenX, screenY));
        return GeometryCoordinate.Approximate(world.X, world.Y);
    }
}
