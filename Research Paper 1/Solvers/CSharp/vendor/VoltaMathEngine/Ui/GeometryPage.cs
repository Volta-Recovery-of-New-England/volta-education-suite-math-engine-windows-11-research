using System.Globalization;
using VoltaMathEngine.Application;
using VoltaMathEngine.Geometry;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Ui;

public sealed record GeometryPageState(GeometryWorkspaceSnapshot Workspace, string? LastDiagnostic, string? LastCommand);

public sealed partial class GeometryPage : IDisposable
{
    public const string RouteId = "geometry";
    private readonly GeometryWorkspaceHistory _history;
    private bool _disposed;
    private readonly Dictionary<string, GeometryGraphLink> _graphLinks = new(StringComparer.Ordinal);
    public GeometryPage(GeometryWorkspace? workspace = null)
    {
        Workspace = workspace ?? new GeometryWorkspace();
        _history = new GeometryWorkspaceHistory(Workspace);
        State = new GeometryPageState(Workspace.Snapshot(), null, null);
        Commands = new UiCommandSurface();
        RegisterCommands();
    }
    public GeometryWorkspace Workspace { get; }
    public GeometryPageState State { get; private set; }
    public UiCommandSurface Commands { get; }
    public GeometryWorkspaceHistory History => _history;
    public IReadOnlyDictionary<string, GeometryGraphLink> GraphLinks => _graphLinks;
    public event Action<GeometryGraphLink>? GraphLinkChanged;
    public event Action<GeometryPageState>? StateChanged;
    public MathDocument? LastSavedDocument { get; private set; }

    public void Register(ViewRouter router, NavigationState navigation)
    {
        ArgumentNullException.ThrowIfNull(router); ArgumentNullException.ThrowIfNull(navigation);
        navigation.SetRouteAvailability(RouteId, NavigationAvailability.Available);
        router.Register(new RouteDefinition(RouteId, _ => this));
    }
    public RouteResult Open(ViewRouter router, NavigationState navigation)
    {
        ArgumentNullException.ThrowIfNull(router); ArgumentNullException.ThrowIfNull(navigation);
        var result = router.Navigate(RouteId);
        if (result.IsSuccess) navigation.Open(RouteId);
        return result;
    }


    public GeometryOperationResult AddTranslatedPoint(string sourceId, double dx, double dy)
    {
        if (!Workspace.TryGetFreePoint(sourceId, out var source) || !double.IsFinite(dx) || !double.IsFinite(dy)) return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.InvalidDefinition, "translation-input-invalid", "A translation requires an available point and finite offsets.", new[] { sourceId }));
        return AddTransformedPoint(sourceId, new GeometryTransformationService().Translation(dx, dy), new[] { sourceId }, $"translate({sourceId},{dx.ToString("G17", CultureInfo.InvariantCulture)},{dy.ToString("G17", CultureInfo.InvariantCulture)})");
    }

    public GeometryOperationResult AddRotatedPoint(string sourceId, string centerId, double radians)
    {
        if (!Workspace.TryGetFreePoint(sourceId, out var source) || !Workspace.TryGetFreePoint(centerId, out var center) || !double.IsFinite(radians)) return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.InvalidDefinition, "rotation-input-invalid", "A rotation requires available source and center points plus a finite angle.", new[] { sourceId, centerId }));
        return AddTransformedPoint(sourceId, new GeometryTransformationService().Rotation(GeometryCoordinate.Approximate(center.X, center.Y), radians), new[] { sourceId, centerId }, $"rotate({sourceId},{centerId},{radians.ToString("G17", CultureInfo.InvariantCulture)})");
    }

    public GeometryOperationResult AddDilatedPoint(string sourceId, string centerId, double factor)
    {
        if (!Workspace.TryGetFreePoint(sourceId, out var source) || !Workspace.TryGetFreePoint(centerId, out var center) || !double.IsFinite(factor)) return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.InvalidDefinition, "dilation-input-invalid", "A dilation requires available source and center points plus a finite factor.", new[] { sourceId, centerId }));
        return AddTransformedPoint(sourceId, new GeometryTransformationService().Dilation(GeometryCoordinate.Approximate(center.X, center.Y), factor), new[] { sourceId, centerId }, $"dilate({sourceId},{centerId},{factor.ToString("G17", CultureInfo.InvariantCulture)})");
    }

    private GeometryOperationResult AddTransformedPoint(string sourceId, GeometryAffineTransform transform, IReadOnlyCollection<string> dependencies, string expression)
    {
        if (!Workspace.TryGetFreePoint(sourceId, out var source)) return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "transformation-source-missing", "A transformation requires an available source point.", dependencies.ToArray()));
        var coordinate = transform.Apply(source);
        var id = NextConstructionId("X");
        var parameters = new Dictionary<string, string>(StringComparer.Ordinal) { ["x"] = coordinate.X.ToString("G17", CultureInfo.InvariantCulture), ["y"] = coordinate.Y.ToString("G17", CultureInfo.InvariantCulture), ["provenance"] = transform.Provenance };
        var result = AddConstruction(new GeometryConstructionObject(new GeometryIdentity(id), GeometryObjectKind.Derived, GeometryFreedom.Derived, dependencies.ToArray(), new GeometryDefinition(expression, parameters)));
        if (result.IsSuccess) { Workspace.CompleteTool(); Refresh("transformation-tool", null); }
        return result;
    }

    public GeometryOperationResult AddCircleLocusFromCenter(string centerId, double radius, int samples = 64)
    {
        if (!Workspace.TryGetFreePoint(centerId, out var center) || !double.IsFinite(radius) || radius <= 0 || samples < 3) return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.InvalidDefinition, "circle-locus-input-invalid", "A circle locus requires an available center, positive radius, and at least three samples.", new[] { centerId }));
        var locus = new GeometryMeasurementService().SampleCircleLocus(NextConstructionId("L"), GeometryCoordinate.Approximate(center.X, center.Y), radius, samples);
        var parameters = new Dictionary<string, string>(StringComparer.Ordinal) { ["count"] = locus.Samples.Count.ToString(CultureInfo.InvariantCulture), ["radius"] = radius.ToString("G17", CultureInfo.InvariantCulture), ["center-x"] = center.X.ToString("G17", CultureInfo.InvariantCulture), ["center-y"] = center.Y.ToString("G17", CultureInfo.InvariantCulture), ["source-id"] = centerId, ["parameter-start"] = "0", ["parameter-end"] = (2 * Math.PI).ToString("G17", CultureInfo.InvariantCulture), ["sample-cache"] = "separate-from-definition" };
        for (var index = 0; index < locus.Samples.Count; index++) { parameters[$"x{index + 1}"] = locus.Samples[index].X.ToString("G17", CultureInfo.InvariantCulture); parameters[$"y{index + 1}"] = locus.Samples[index].Y.ToString("G17", CultureInfo.InvariantCulture); }
        var result = AddConstruction(new GeometryConstructionObject(new GeometryIdentity(locus.Id), GeometryObjectKind.Locus, GeometryFreedom.Derived, new[] { centerId }, new GeometryDefinition(locus.Definition, parameters)));
        if (result.IsSuccess) { Workspace.CompleteTool(); Refresh("locus-tool", null); }
        return result;
    }

    public GeometryOperationResult ResampleCircleLocus(string locusId, int samples)
    {
        if (!Workspace.ConstructionGraph.Objects.TryGetValue(locusId, out var construction) || construction.Kind != GeometryObjectKind.Locus || construction.Definition.Parameters is null || !TryParameter(construction, "radius", out var radius) || !TryParameter(construction, "center-x", out var centerX) || !TryParameter(construction, "center-y", out var centerY) || samples < 3)
            return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.InvalidDefinition, "locus-resample-invalid", "A circle locus resample requires a valid locus definition and at least three samples.", new[] { locusId }));
        var sourceId = construction.Definition.Parameters.TryGetValue("source-id", out var storedSourceId) ? storedSourceId : construction.Dependencies.FirstOrDefault();
        if (sourceId is not null && Workspace.TryGetFreePoint(sourceId, out var currentCenter)) { centerX = currentCenter.X; centerY = currentCenter.Y; }
        var locus = new GeometryMeasurementService().SampleCircleLocus(locusId, GeometryCoordinate.Approximate(centerX, centerY), radius, samples);
        var parameters = new Dictionary<string, string>(construction.Definition.Parameters, StringComparer.Ordinal)
        {
            ["count"] = samples.ToString(CultureInfo.InvariantCulture),
            ["sample-cache"] = "separate-from-definition", ["center-x"] = centerX.ToString("G17", CultureInfo.InvariantCulture), ["center-y"] = centerY.ToString("G17", CultureInfo.InvariantCulture)
        };
        for (var index = 0; index < locus.Samples.Count; index++) { parameters[$"x{index + 1}"] = locus.Samples[index].X.ToString("G17", CultureInfo.InvariantCulture); parameters[$"y{index + 1}"] = locus.Samples[index].Y.ToString("G17", CultureInfo.InvariantCulture); }
        return Apply(() => Workspace.UpdateConstruction(construction with { Definition = new GeometryDefinition(locus.Definition, parameters), Validity = GeometryValidity.Valid, Revision = checked(construction.Revision + 1) }), "locus-resample");
    }

    public GeometryOperationResult DetachToFreePoint(string id) => Apply(() => Workspace.DetachToFreePoint(id), "detach-point");
    public GeometryOperationResult AddIntersectionPoints(string firstId, string secondId)
    {
        var intersection = ComputeIntersection(firstId, secondId);
        if (!intersection.IsSuccess || intersection.Value is not { } value) return GeometryOperationResult.Failure(intersection.Diagnostics.ToArray());
        foreach (var (point, index) in value.Points.Select((point, index) => (point, index)))
        {
            var id = NextConstructionId("I");
            var parameters = new Dictionary<string, string>(StringComparer.Ordinal) { ["x"] = point.Coordinate.X.ToString("G17", CultureInfo.InvariantCulture), ["y"] = point.Coordinate.Y.ToString("G17", CultureInfo.InvariantCulture), ["provenance"] = value.Provenance, ["intersection-kind"] = value.Kind.ToString(), ["multiplicity"] = value.Kind == GeometryIntersectionKind.Tangent ? "2" : "1", ["intersection-index"] = index.ToString(CultureInfo.InvariantCulture) };
            if (value.Metadata is not null)
                foreach (var metadata in value.Metadata)
                    parameters[$"intersection-{metadata.Key}"] = metadata.Value;
            var added = AddConstruction(new GeometryConstructionObject(new GeometryIdentity(id), GeometryObjectKind.Derived, GeometryFreedom.Derived, new[] { firstId, secondId }, new GeometryDefinition($"intersection({firstId},{secondId})", parameters)));
            if (!added.IsSuccess) return added;
        }
        Workspace.CompleteTool();
        Refresh("intersection-tool", value.Points.Count == 0 ? value.Provenance : null);
        return GeometryOperationResult.Success();
    }

    private GeometryAnalyticResult<GeometryIntersection> ComputeIntersection(string firstId, string secondId)
    {
        if (TryReadLine(firstId, out var firstLine) && TryReadLine(secondId, out var secondLine)) return new GeometryAnalyticService().Intersect(firstLine, secondLine);
        if (TryReadSegment(firstId, out var firstSegment) && TryReadSegment(secondId, out var secondSegment)) return new GeometryBoundedIntersectionService().SegmentSegment(firstSegment, secondSegment);
        if (TryReadSegment(firstId, out firstSegment) && TryReadRay(secondId, out var secondRay)) return new GeometryBoundedIntersectionService().SegmentRay(firstSegment, secondRay);
        if (TryReadRay(firstId, out var firstRay) && TryReadSegment(secondId, out secondSegment)) return new GeometryBoundedIntersectionService().SegmentRay(secondSegment, firstRay);
        if (TryReadRay(firstId, out firstRay) && TryReadLine(secondId, out secondLine)) return new GeometryBoundedIntersectionService().RayLine(firstRay, secondLine);
        if (TryReadLine(firstId, out firstLine) && TryReadRay(secondId, out firstRay)) return new GeometryBoundedIntersectionService().RayLine(firstRay, firstLine);
        if (TryReadLine(firstId, out firstLine) && TryReadCircle(secondId, out var secondCircle)) return new GeometryAnalyticService().Intersect(firstLine, secondCircle);
        if (TryReadLine(secondId, out var reverseLine) && TryReadCircle(firstId, out var reverseCircle)) return new GeometryAnalyticService().Intersect(reverseLine, reverseCircle);
        if (TryReadSegment(firstId, out firstSegment) && TryReadCircle(secondId, out secondCircle)) return RestrictIntersection(new GeometryAnalyticService().Intersect(SupportingLine(firstSegment), secondCircle), point => firstSegment.Contains(point), $"segment-circle({firstId},{secondId})");
        if (TryReadSegment(secondId, out secondSegment) && TryReadCircle(firstId, out reverseCircle)) return RestrictIntersection(new GeometryAnalyticService().Intersect(SupportingLine(secondSegment), reverseCircle), point => secondSegment.Contains(point), $"segment-circle({secondId},{firstId})");
        if (TryReadRay(firstId, out firstRay) && TryReadCircle(secondId, out secondCircle)) return RestrictIntersection(new GeometryAnalyticService().Intersect(SupportingLine(firstRay), secondCircle), point => firstRay.Contains(point), $"ray-circle({firstId},{secondId})");
        if (TryReadRay(secondId, out var reverseRay) && TryReadCircle(firstId, out reverseCircle)) return RestrictIntersection(new GeometryAnalyticService().Intersect(SupportingLine(reverseRay), reverseCircle), point => reverseRay.Contains(point), $"ray-circle({secondId},{firstId})");
        if (TryReadLine(firstId, out firstLine) && TryReadEllipse(secondId, out var secondEllipse)) return new GeometryConicIntersectionService().LineEllipse(firstLine, secondEllipse);
        if (TryReadLine(secondId, out reverseLine) && TryReadEllipse(firstId, out var reverseEllipse)) return new GeometryConicIntersectionService().LineEllipse(reverseLine, reverseEllipse);
        if (TryReadLine(firstId, out firstLine) && TryReadParabola(secondId, out var secondParabola)) return new GeometryConicIntersectionService().LineParabola(firstLine, secondParabola);
        if (TryReadLine(secondId, out reverseLine) && TryReadParabola(firstId, out var reverseParabola)) return new GeometryConicIntersectionService().LineParabola(reverseLine, reverseParabola);
        if (TryReadLine(firstId, out firstLine) && TryReadHyperbola(secondId, out var secondHyperbola)) return new GeometryConicIntersectionService().LineHyperbola(firstLine, secondHyperbola);
        if (TryReadLine(secondId, out reverseLine) && TryReadHyperbola(firstId, out var reverseHyperbola)) return new GeometryConicIntersectionService().LineHyperbola(reverseLine, reverseHyperbola);
        if (TryReadEllipse(firstId, out var firstEllipse) && TryReadEllipse(secondId, out var ellipsePairRight)) return new GeometryConicIntersectionService().ConicConic(firstEllipse, ellipsePairRight);
        if (TryReadParabola(firstId, out var firstParabola) && TryReadParabola(secondId, out var parabolaPairRight)) return new GeometryConicIntersectionService().ConicConic(firstParabola, parabolaPairRight);
        if (TryReadParabola(firstId, out firstParabola) && TryReadHyperbola(secondId, out var parabolaHyperbolaRight)) return new GeometryConicIntersectionService().ConicConic(firstParabola, parabolaHyperbolaRight);
        if (TryReadHyperbola(firstId, out var firstHyperbola) && TryReadParabola(secondId, out secondParabola)) return new GeometryConicIntersectionService().ConicConic(secondParabola, firstHyperbola);
        if (TryReadHyperbola(firstId, out firstHyperbola) && TryReadHyperbola(secondId, out var secondHyperbolaPair)) return new GeometryConicIntersectionService().ConicConic(firstHyperbola, secondHyperbolaPair);
        if (TryReadCircle(firstId, out var firstCircle) && TryReadCircle(secondId, out var secondCircleForIntersection)) return new GeometryIntersectionService().CircleCircle(firstCircle, secondCircleForIntersection);
        return GeometryAnalyticResult<GeometryIntersection>.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.UnsupportedOperation, "intersection-pair-unsupported", "The selected geometry pair does not have a supported intersection construction.", new[] { firstId, secondId }));
    }
    private static GeometryAnalyticResult<GeometryIntersection> RestrictIntersection(GeometryAnalyticResult<GeometryIntersection> result, Func<GeometryCoordinate, bool> contains, string provenance)
    {
        if (!result.IsSuccess || result.Value is not { } value) return result;
        var points = value.Points.Where(point => contains(point.Coordinate)).ToArray();
        var kind = points.Length switch { 0 => GeometryIntersectionKind.None, 1 when value.Kind == GeometryIntersectionKind.Tangent => GeometryIntersectionKind.Tangent, 1 => GeometryIntersectionKind.Point, 2 => GeometryIntersectionKind.TwoPoints, _ => GeometryIntersectionKind.MultiplePoints };
        return GeometryAnalyticResult<GeometryIntersection>.Success(new GeometryIntersection(kind, points, provenance));
    }

    private static GeometryLine SupportingLine(GeometrySegment segment) =>
        new GeometryLine($"support:{segment.Id}", segment.Start.Coordinate.Y - segment.End.Coordinate.Y, segment.End.Coordinate.X - segment.Start.Coordinate.X, -(segment.Start.Coordinate.Y - segment.End.Coordinate.Y) * segment.Start.Coordinate.X - (segment.End.Coordinate.X - segment.Start.Coordinate.X) * segment.Start.Coordinate.Y).Validate();

    private static GeometryLine SupportingLine(GeometryRay ray)
    {
        var direction = ray.Direction;
        return new GeometryLine($"support:{ray.Id}", -direction.Y, direction.X, direction.Y * ray.Origin.Coordinate.X - direction.X * ray.Origin.Coordinate.Y).Validate();
    }

    public GeometryOperationResult AddParallelLineThroughPoint(string sourceLineId, string pointId)
    {
        if (!TryReadLine(sourceLineId, out var source) || !Workspace.TryGetFreePoint(pointId, out var point))
            return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "parallel-source-missing", "A parallel construction requires an available source line and point.", new[] { sourceLineId, pointId }));
        var result = new GeometryAnalyticService().ParallelThrough(NextConstructionId("L"), source, new GeometryPoint(pointId, point));
        return AddDerivedLine(result, new[] { sourceLineId, pointId }, $"parallel({sourceLineId},{pointId})");
    }

    public GeometryOperationResult AddPerpendicularLineThroughPoint(string sourceLineId, string pointId)
    {
        if (!TryReadLine(sourceLineId, out var source) || !Workspace.TryGetFreePoint(pointId, out var point))
            return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "perpendicular-source-missing", "A perpendicular construction requires an available source line and point.", new[] { sourceLineId, pointId }));
        var result = new GeometryAnalyticService().PerpendicularThrough(NextConstructionId("L"), source, new GeometryPoint(pointId, point));
        return AddDerivedLine(result, new[] { sourceLineId, pointId }, $"perpendicular({sourceLineId},{pointId})");
    }

    public GeometryOperationResult AddMidpoint(string firstId, string secondId)
    {
        if (!Workspace.TryGetFreePoint(firstId, out var first) || !Workspace.TryGetFreePoint(secondId, out var second))
            return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "midpoint-point-missing", "A midpoint requires two available points.", new[] { firstId, secondId }));
        var midpoint = GeometryConstructionService.Midpoint(new GeometryPoint(firstId, first), new GeometryPoint(secondId, second));
        var id = NextConstructionId("D");
        var parameters = new Dictionary<string, string>(StringComparer.Ordinal) { ["x"] = midpoint.Coordinate.X.ToString("G17", CultureInfo.InvariantCulture), ["y"] = midpoint.Coordinate.Y.ToString("G17", CultureInfo.InvariantCulture), ["provenance"] = $"midpoint({firstId},{secondId})" };
        return AddDerivedConstruction(new GeometryConstructionObject(new GeometryIdentity(id), GeometryObjectKind.Derived, GeometryFreedom.Derived, new[] { firstId, secondId }, new GeometryDefinition($"midpoint({firstId},{secondId})", parameters)), "midpoint-tool");
    }

    public GeometryOperationResult AddPerpendicularBisector(string firstId, string secondId)
    {
        if (!Workspace.TryGetFreePoint(firstId, out var first) || !Workspace.TryGetFreePoint(secondId, out var second))
            return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "bisector-point-missing", "A perpendicular bisector requires two available points.", new[] { firstId, secondId }));
        if (GeometryMath.Hypot(second.X - first.X, second.Y - first.Y) <= double.Epsilon)
            return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.DegenerateObject, "bisector-zero-length", "A perpendicular bisector requires distinct points.", new[] { firstId, secondId }));
        var midpoint = GeometryConstructionService.Midpoint(new GeometryPoint(firstId, first), new GeometryPoint(secondId, second));
        var baseLine = new GeometryLine("segment", second.Y - first.Y, first.X - second.X, 0);
        var result = new GeometryAnalyticService().PerpendicularThrough(NextConstructionId("L"), baseLine, midpoint);
        return AddDerivedLine(result, new[] { firstId, secondId }, $"perpendicular-bisector({firstId},{secondId})");
    }

    public GeometryOperationResult AddAngleBisector(string firstId, string vertexId, string secondId, bool internalBisector = true)
    {
        if (!Workspace.TryGetFreePoint(firstId, out var first) || !Workspace.TryGetFreePoint(vertexId, out var vertex) || !Workspace.TryGetFreePoint(secondId, out var second))
            return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "angle-bisector-point-missing", "An angle bisector requires three available points.", new[] { firstId, vertexId, secondId }));
        var result = new GeometryClassicalConstructionService().AngleBisector(new GeometryPoint(vertexId, vertex), new GeometryPoint(firstId, first), new GeometryPoint(secondId, second), internalBisector);
        return AddDerivedLine(result, new[] { firstId, vertexId, secondId }, $"angle-bisector({firstId},{vertexId},{secondId})");
    }

    public GeometryOperationResult AddSegmentDivisionPoint(string firstId, string secondId, double fraction)
    {
        if (!Workspace.TryGetFreePoint(firstId, out var first) || !Workspace.TryGetFreePoint(secondId, out var second))
            return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "segment-division-point-missing", "A segment division requires two available endpoints.", new[] { firstId, secondId }));
        if (!double.IsFinite(fraction) || fraction < 0 || fraction > 1)
            return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.InvalidDefinition, "segment-division-domain", "A segment division parameter must lie between zero and one.", new[] { firstId, secondId }));
        var id = NextConstructionId("D");
        var parameters = new Dictionary<string, string>(StringComparer.Ordinal) { ["fraction"] = fraction.ToString("G17", CultureInfo.InvariantCulture), ["x"] = (first.X + fraction * (second.X - first.X)).ToString("G17", CultureInfo.InvariantCulture), ["y"] = (first.Y + fraction * (second.Y - first.Y)).ToString("G17", CultureInfo.InvariantCulture), ["provenance"] = $"segment-division({firstId},{secondId};t={fraction:G17})" };
        return AddDerivedConstruction(new GeometryConstructionObject(new GeometryIdentity(id), GeometryObjectKind.Derived, GeometryFreedom.Derived, new[] { firstId, secondId }, new GeometryDefinition($"segment-division({firstId},{secondId};t={fraction:G17})", parameters)), "segment-division-tool");
    }
    public GeometryOperationResult AddTriangleMedian(string vertexId, string firstOppositeId, string secondOppositeId)
    {
        if (!Workspace.TryGetFreePoint(vertexId, out var vertex) || !Workspace.TryGetFreePoint(firstOppositeId, out var first) || !Workspace.TryGetFreePoint(secondOppositeId, out var second))
            return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "median-point-missing", "A triangle median requires three available points.", new[] { vertexId, firstOppositeId, secondOppositeId }));
        var result = new GeometryClassicalConstructionService().Median(new GeometryPoint(vertexId, vertex), new GeometryPoint(firstOppositeId, first), new GeometryPoint(secondOppositeId, second));
        return AddDerivedLine(result, new[] { vertexId, firstOppositeId, secondOppositeId }, $"median({vertexId},{firstOppositeId},{secondOppositeId})");
    }

    public GeometryOperationResult AddTriangleAltitude(string vertexId, string firstOppositeId, string secondOppositeId)
    {
        if (!Workspace.TryGetFreePoint(vertexId, out var vertex) || !Workspace.TryGetFreePoint(firstOppositeId, out var first) || !Workspace.TryGetFreePoint(secondOppositeId, out var second))
            return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "altitude-point-missing", "A triangle altitude requires three available points.", new[] { vertexId, firstOppositeId, secondOppositeId }));
        var result = new GeometryClassicalConstructionService().Altitude(new GeometryPoint(vertexId, vertex), new GeometryPoint(firstOppositeId, first), new GeometryPoint(secondOppositeId, second));
        return AddDerivedLine(result, new[] { vertexId, firstOppositeId, secondOppositeId }, $"altitude({vertexId},{firstOppositeId},{secondOppositeId})");
    }
    public GeometryOperationResult AddTriangleCircumcircle(string firstId, string secondId, string thirdId)
    {
        if (!TryGetTriangle(firstId, secondId, thirdId, out var triangle, out var failure)) return failure!;
        var result = new GeometryClassicalConstructionService().Circumcircle(triangle);
        if (!result.IsSuccess || result.Value is not { } circle) return GeometryOperationResult.Failure(result.Diagnostics.ToArray());
        var id = NextConstructionId("C");
        var parameters = new Dictionary<string, string>(StringComparer.Ordinal) { ["cx"] = circle.Center.Coordinate.X.ToString("G17", CultureInfo.InvariantCulture), ["cy"] = circle.Center.Coordinate.Y.ToString("G17", CultureInfo.InvariantCulture), ["r"] = circle.Radius.ToString("G17", CultureInfo.InvariantCulture), ["provenance"] = circle.RadiusExpression ?? circle.Id };
        return AddDerivedConstruction(new GeometryConstructionObject(new GeometryIdentity(id), GeometryObjectKind.Circle, GeometryFreedom.Derived, new[] { firstId, secondId, thirdId }, new GeometryDefinition($"circumcircle({firstId},{secondId},{thirdId})", parameters)), "circumcircle-tool");
    }

    public GeometryOperationResult AddTriangleNinePointCircle(string firstId, string secondId, string thirdId)
    {
        if (!TryGetTriangle(firstId, secondId, thirdId, out var triangle, out var failure)) return failure!;
        var result = new GeometryClassicalConstructionService().NinePointCircle(triangle);
        if (!result.IsSuccess || result.Value is not { } circle) return GeometryOperationResult.Failure(result.Diagnostics.ToArray());
        var id = NextConstructionId("C");
        var parameters = new Dictionary<string, string>(StringComparer.Ordinal) { ["cx"] = circle.Center.Coordinate.X.ToString("G17", CultureInfo.InvariantCulture), ["cy"] = circle.Center.Coordinate.Y.ToString("G17", CultureInfo.InvariantCulture), ["r"] = circle.Radius.ToString("G17", CultureInfo.InvariantCulture), ["provenance"] = circle.RadiusExpression ?? circle.Id };
        return AddDerivedConstruction(new GeometryConstructionObject(new GeometryIdentity(id), GeometryObjectKind.Circle, GeometryFreedom.Derived, new[] { firstId, secondId, thirdId }, new GeometryDefinition($"nine-point-circle({firstId},{secondId},{thirdId})", parameters)), "nine-point-circle-tool");
    }
    public GeometryOperationResult AddTriangleIncircle(string firstId, string secondId, string thirdId)
    {
        if (!TryGetTriangle(firstId, secondId, thirdId, out var triangle, out var failure)) return failure!;
        var result = new GeometryClassicalConstructionService().Incircle(triangle);
        if (!result.IsSuccess || result.Value is not { } circle) return GeometryOperationResult.Failure(result.Diagnostics.ToArray());
        var id = NextConstructionId("C");
        var parameters = new Dictionary<string, string>(StringComparer.Ordinal) { ["cx"] = circle.Center.Coordinate.X.ToString("G17", CultureInfo.InvariantCulture), ["cy"] = circle.Center.Coordinate.Y.ToString("G17", CultureInfo.InvariantCulture), ["r"] = circle.Radius.ToString("G17", CultureInfo.InvariantCulture), ["provenance"] = circle.RadiusExpression ?? circle.Id };
        return AddDerivedConstruction(new GeometryConstructionObject(new GeometryIdentity(id), GeometryObjectKind.Circle, GeometryFreedom.Derived, new[] { firstId, secondId, thirdId }, new GeometryDefinition($"incircle({firstId},{secondId},{thirdId})", parameters)), "incircle-tool");
    }

    private GeometryOperationResult AddDerivedLine(GeometryClassicalConstructionResult<GeometryLine> result, IReadOnlyCollection<string> dependencies, string expression)
    {
        if (!result.IsSuccess || result.Value is not { } line) return GeometryOperationResult.Failure(result.Diagnostics.ToArray());
        var id = line.Id.StartsWith("L", StringComparison.Ordinal) ? line.Id : NextConstructionId("L");
        line = line with { Id = id };
        var parameters = new Dictionary<string, string>(StringComparer.Ordinal) { ["a"] = line.A.ToString("G17", CultureInfo.InvariantCulture), ["b"] = line.B.ToString("G17", CultureInfo.InvariantCulture), ["c"] = line.C.ToString("G17", CultureInfo.InvariantCulture), ["provenance"] = line.SourceExpression ?? line.Id };
        return AddDerivedConstruction(new GeometryConstructionObject(new GeometryIdentity(line.Id), GeometryObjectKind.Line, GeometryFreedom.Derived, dependencies.ToArray(), new GeometryDefinition(expression, parameters)), "classical-line-tool");
    }

    private GeometryOperationResult AddDerivedLine(GeometryAnalyticResult<GeometryLine> result, IReadOnlyCollection<string> dependencies, string expression)
    {
        if (!result.IsSuccess || result.Value is not { } line) return GeometryOperationResult.Failure(result.Diagnostics.ToArray());
        var id = line.Id.StartsWith("L", StringComparison.Ordinal) ? line.Id : NextConstructionId("L");
        line = line with { Id = id };
        var parameters = new Dictionary<string, string>(StringComparer.Ordinal) { ["a"] = line.A.ToString("G17", CultureInfo.InvariantCulture), ["b"] = line.B.ToString("G17", CultureInfo.InvariantCulture), ["c"] = line.C.ToString("G17", CultureInfo.InvariantCulture), ["provenance"] = line.SourceExpression ?? line.Id };
        return AddDerivedConstruction(new GeometryConstructionObject(new GeometryIdentity(line.Id), GeometryObjectKind.Line, GeometryFreedom.Derived, dependencies.ToArray(), new GeometryDefinition(expression, parameters)), "classical-line-tool");
    }

    private GeometryOperationResult AddDerivedConstruction(GeometryConstructionObject construction, string command)
    {
        var result = AddConstruction(construction);
        if (result.IsSuccess) { Workspace.CompleteTool(); Refresh(command, null); }
        return result;
    }

    private bool TryGetTriangle(string firstId, string secondId, string thirdId, out GeometryTriangle triangle, out GeometryOperationResult? failure)
    {
        triangle = null!;
        failure = null;
        if (!Workspace.TryGetFreePoint(firstId, out var first) || !Workspace.TryGetFreePoint(secondId, out var second) || !Workspace.TryGetFreePoint(thirdId, out var third))
        {
            failure = GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "triangle-point-missing", "A triangle construction requires three available points.", new[] { firstId, secondId, thirdId }));
            return false;
        }
        try { triangle = new GeometryTriangle("triangle", new GeometryPoint(firstId, first), new GeometryPoint(secondId, second), new GeometryPoint(thirdId, third)).Validate(); return true; }
        catch (ArgumentException exception) { failure = GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.DegenerateObject, "triangle-invalid", exception.Message, new[] { firstId, secondId, thirdId })); return false; }
    }
    public GeometryOperationResult AddPointLineDistanceMeasurement(string pointId, string lineId)
    {
        if (!Workspace.TryGetFreePoint(pointId, out var point) || !TryReadLine(lineId, out var line))
            return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "point-line-distance-missing", "A point-to-line distance requires an available point and line.", new[] { pointId, lineId }));
        var measurement = new GeometryMeasurementService().DistanceToLine(NextConstructionId("M"), new GeometryPoint(pointId, point), line);
        return AddLinkedMeasurement(measurement, new[] { pointId, lineId });
    }

    public GeometryOperationResult AddPointSegmentDistanceMeasurement(string pointId, string segmentId)
    {
        if (!Workspace.TryGetFreePoint(pointId, out var point) || !TryReadSegment(segmentId, out var segment))
            return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "point-segment-distance-missing", "A point-to-segment distance requires an available point and segment.", new[] { pointId, segmentId }));
        var vector = segment.Vector;
        var lengthSquared = GeometryVector.Dot(vector, vector);
        var delta = new GeometryVector(point.X - segment.Start.Coordinate.X, point.Y - segment.Start.Coordinate.Y);
        var parameter = lengthSquared <= double.Epsilon ? 0 : Math.Clamp(GeometryVector.Dot(delta, vector) / lengthSquared, 0, 1);
        var nearest = GeometryCoordinate.Approximate(segment.Start.Coordinate.X + parameter * vector.X, segment.Start.Coordinate.Y + parameter * vector.Y);
        var value = GeometryMath.Hypot(point.X - nearest.X, point.Y - nearest.Y);
        var measurement = new GeometryMeasurement(NextConstructionId("M"), $"distance({pointId},{segmentId})", value, Exactness.Approximate, new HashSet<string> { pointId, segmentId }, "point-segment-distance").Validate();
        return AddMeasurementObject(measurement, new[] { pointId, segmentId });
    }

    public GeometryOperationResult AddSegmentLengthMeasurement(string segmentId)
    {
        if (!TryReadSegment(segmentId, out var segment))
            return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "segment-length-missing", "A segment length requires an available segment.", new[] { segmentId }));
        var measurement = new GeometryMeasurement(NextConstructionId("M"), $"length({segmentId})", segment.Length, Exactness.Approximate, new HashSet<string> { segmentId }, "segment-length").Validate();
        return AddMeasurementObject(measurement, new[] { segmentId });
    }

    public GeometryOperationResult AddConicMeasurement(string conicId, string metric)
    {
        var normalized = metric.Trim().ToLowerInvariant();
        GeometryMeasurement? measurement = null;
        if (TryReadEllipse(conicId, out var ellipse))
        {
            measurement = normalized switch
            {
                "eccentricity" => new GeometryMeasurement(NextConstructionId("M"), $"eccentricity({conicId})", ellipse.Eccentricity, Exactness.Approximate, new HashSet<string> { conicId }, "ellipse-eccentricity").Validate(),
                "focal-distance" => new GeometryMeasurement(NextConstructionId("M"), $"focal-distance({conicId})", ellipse.FocalDistance, Exactness.Approximate, new HashSet<string> { conicId }, "ellipse-focal-distance").Validate(),
                "semi-major" => new GeometryMeasurement(NextConstructionId("M"), $"semi-major({conicId})", ellipse.SemiMajorAxis, Exactness.Approximate, new HashSet<string> { conicId }, "ellipse-semi-major").Validate(),
                "semi-minor" => new GeometryMeasurement(NextConstructionId("M"), $"semi-minor({conicId})", ellipse.SemiMinorAxis, Exactness.Approximate, new HashSet<string> { conicId }, "ellipse-semi-minor").Validate(),
                _ => null
            };
        }
        else if (TryReadParabola(conicId, out var parabola) && normalized == "focal-parameter")
            measurement = new GeometryMeasurement(NextConstructionId("M"), $"focal-parameter({conicId})", parabola.FocalParameter, Exactness.Approximate, new HashSet<string> { conicId }, "parabola-focal-parameter").Validate();
        else if (TryReadHyperbola(conicId, out var hyperbola))
        {
            measurement = normalized switch
            {
                "eccentricity" => new GeometryMeasurement(NextConstructionId("M"), $"eccentricity({conicId})", hyperbola.Eccentricity, Exactness.Approximate, new HashSet<string> { conicId }, "hyperbola-eccentricity").Validate(),
                "focal-distance" => new GeometryMeasurement(NextConstructionId("M"), $"focal-distance({conicId})", hyperbola.FocalDistance, Exactness.Approximate, new HashSet<string> { conicId }, "hyperbola-focal-distance").Validate(),
                "transverse-axis" => new GeometryMeasurement(NextConstructionId("M"), $"transverse-axis({conicId})", hyperbola.TransverseAxis, Exactness.Approximate, new HashSet<string> { conicId }, "hyperbola-transverse-axis").Validate(),
                "conjugate-axis" => new GeometryMeasurement(NextConstructionId("M"), $"conjugate-axis({conicId})", hyperbola.ConjugateAxis, Exactness.Approximate, new HashSet<string> { conicId }, "hyperbola-conjugate-axis").Validate(),
                _ => null
            };
        }
        if (measurement is null)
            return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.UnsupportedOperation, "conic-measurement-unsupported", "The requested conic measure is unavailable for the selected construction.", new[] { conicId }));
        return AddMeasurementObject(measurement, new[] { conicId });
    }
    public GeometryOperationResult AddTranslationTransformation(double dx, double dy)
    {
        if (!double.IsFinite(dx) || !double.IsFinite(dy)) return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.InvalidDefinition, "translation-transform-invalid", "A translation transformation requires finite offsets."));
        return AddTransformationObject(new GeometryTransformationService().Translation(dx, dy), Array.Empty<string>());
    }

    public GeometryOperationResult ComposeTransformations(string firstId, string secondId)
    {
        if (!TryReadTransform(firstId, out var first) || !TryReadTransform(secondId, out var second)) return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "transformation-missing", "Transformation composition requires two available transformations.", new[] { firstId, secondId }));
        return AddTransformationObject(first.Compose(second), new[] { firstId, secondId });
    }

    public GeometryOperationResult AddInverseTransformation(string transformationId)
    {
        if (!TryReadTransform(transformationId, out var transform)) return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "transformation-missing", "An inverse requires an available transformation.", new[] { transformationId }));
        var inverse = transform.Inverse();
        if (!inverse.IsSuccess || inverse.Value is not { } value) return GeometryOperationResult.Failure(inverse.Diagnostics.ToArray());
        return AddTransformationObject(value, new[] { transformationId });
    }

    public GeometryOperationResult AddTransformedPointByTransformation(string sourceId, string transformationId)
    {
        if (!TryReadTransform(transformationId, out var transform)) return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "transformation-missing", "A transformed point requires an available transformation.", new[] { transformationId }));
        return AddTransformedPoint(sourceId, transform, new[] { sourceId, transformationId }, $"apply({transformationId},{sourceId})");
    }

    private GeometryOperationResult AddTransformationObject(GeometryAffineTransform transform, IReadOnlyCollection<string> dependencies)
    {
        var id = NextConstructionId("Z");
        var parameters = new Dictionary<string, string>(StringComparer.Ordinal) { ["m11"] = transform.M11.ToString("G17", CultureInfo.InvariantCulture), ["m12"] = transform.M12.ToString("G17", CultureInfo.InvariantCulture), ["m21"] = transform.M21.ToString("G17", CultureInfo.InvariantCulture), ["m22"] = transform.M22.ToString("G17", CultureInfo.InvariantCulture), ["tx"] = transform.Tx.ToString("G17", CultureInfo.InvariantCulture), ["ty"] = transform.Ty.ToString("G17", CultureInfo.InvariantCulture), ["provenance"] = transform.Provenance };
        var result = AddConstruction(new GeometryConstructionObject(new GeometryIdentity(id), GeometryObjectKind.Transformation, dependencies.Count == 0 ? GeometryFreedom.Free : GeometryFreedom.Derived, dependencies.ToArray(), new GeometryDefinition(transform.Provenance, parameters)));
        if (result.IsSuccess) { Workspace.CompleteTool(); Refresh("transformation-object-tool", null); }
        return result;
    }

    private bool TryReadTransform(string id, out GeometryAffineTransform transform)
    {
        transform = null!;
        if (!Workspace.ConstructionGraph.Objects.TryGetValue(id, out var construction) || construction.Kind != GeometryObjectKind.Transformation || !TryParameter(construction, "m11", out var m11) || !TryParameter(construction, "m12", out var m12) || !TryParameter(construction, "m21", out var m21) || !TryParameter(construction, "m22", out var m22) || !TryParameter(construction, "tx", out var tx) || !TryParameter(construction, "ty", out var ty) || construction.Definition.Parameters is null || !construction.Definition.Parameters.TryGetValue("provenance", out var provenance)) return false;
        transform = new GeometryAffineTransform(m11, m12, m21, m22, tx, ty, provenance).Validate();
        return true;
    }

    private static bool TryParameter(GeometryConstructionObject construction, string key, out double value)
    {
        value = 0;
        return construction.Definition.Parameters is not null && construction.Definition.Parameters.TryGetValue(key, out var text) && double.TryParse(text, NumberStyles.Float, CultureInfo.InvariantCulture, out value) && double.IsFinite(value);
    }

    private string NextConstructionId(string prefix)
    {
        var index = 1;
        while (Workspace.ConstructionGraph.Objects.ContainsKey($"{prefix}{index}")) index++;
        return $"{prefix}{index}";
    }
    public GeometryCoordinateInspection SelectAt(double screenX, double screenY, double width, double height)
    {
        ObjectDisposedException.ThrowIf(_disposed, this);
        var coordinate = new GeometryCoordinateTransform(Workspace.Viewport).ToWorld(screenX, screenY, width, height);
        return SelectAtWorld(coordinate, PixelsToWorld(HitPixels));
    }

    private void RegisterCommands()
    {
        Commands.Register(new UiCommandDescriptor("geometry.cancel-tool", "Cancel tool", null, "Escape", () => Workspace.ToolState.Phase != GeometryToolPhase.Idle, _ => { CancelTool(); return Task.FromResult(new PipelineCommandResult(true)); }));
        Commands.Register(new UiCommandDescriptor("geometry.save", "Save", null, "Ctrl+S", () => true, _ => { SaveDocument(); return Task.FromResult(new PipelineCommandResult(true)); }));
        Commands.Register(new UiCommandDescriptor("geometry.undo", "Undo", null, "Ctrl+Z", () => _history.CanUndo, _ => { _history.Undo(); RefreshAllGraphLinks(); Refresh("undo", null); return Task.FromResult(new PipelineCommandResult(true)); }));
        Commands.Register(new UiCommandDescriptor("geometry.redo", "Redo", null, "Ctrl+Y", () => _history.CanRedo, _ => { _history.Redo(); RefreshAllGraphLinks(); Refresh("redo", null); return Task.FromResult(new PipelineCommandResult(true)); }));
    }
    private GeometryOperationResult Apply(Func<GeometryOperationResult> operation, string command)
    {
        ObjectDisposedException.ThrowIf(_disposed, this);
        var result = _history.Execute(operation);
        Refresh(command, result.IsSuccess ? null : (result.Diagnostics.Count > 0 ? result.Diagnostics[0].Message : null));
        return result;
    }
    private void Refresh(string command, string? diagnostic)
    {
        State = new GeometryPageState(Workspace.Snapshot(), diagnostic, command);
        StateChanged?.Invoke(State);
    }
    public void Dispose() => _disposed = true;
}
