using System.Globalization;
using VoltaMathEngine.Application;
using VoltaMathEngine.Geometry;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Ui;

public sealed partial class GeometryPage
{
    public GeometryOperationResult AddDistanceMeasurement(string firstId, string secondId)
    {
        if (!Workspace.TryGetFreePoint(firstId, out var first) || !Workspace.TryGetFreePoint(secondId, out var second)) return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "distance-point-missing", "A distance measurement requires two available points.", new[] { firstId, secondId }));
        var measurement = new GeometryAnalyticService().Distance(NextConstructionId("M"), new GeometryPoint(firstId, first), new GeometryPoint(secondId, second));
        return AddLinkedMeasurement(measurement, new[] { firstId, secondId });
    }

    public GeometryOperationResult AddPolygonAreaMeasurement(IReadOnlyList<string> pointIds)
    {
        if (!TryGetPoints(pointIds, "polygon-area-point-missing", "A polygon area measurement requires available points.", out var points, out var failure)) return failure!;
        var polygon = new GeometryPolygon("measurement-polygon", points).Validate();
        var measurement = new GeometryAnalyticService().PolygonArea(NextConstructionId("M"), points);
        if (!measurement.IsSuccess || measurement.Value is not { } value) return GeometryOperationResult.Failure(measurement.Diagnostics.ToArray());
        return AddMeasurementObject(value with { ApproximateValue = Math.Abs(value.ApproximateValue ?? 0), Expression = $"area({string.Join(",", pointIds)})", Provenance = "polygon-area" }, pointIds);
    }

    public GeometryOperationResult AddPolygonPerimeterMeasurement(IReadOnlyList<string> pointIds)
    {
        if (!TryGetPoints(pointIds, "polygon-perimeter-point-missing", "A polygon perimeter measurement requires available points.", out var points, out var failure)) return failure!;
        var polygon = new GeometryPolygon("measurement-polygon", points).Validate();
        var value = polygon.Perimeter;
        var measurement = new GeometryMeasurement(NextConstructionId("M"), $"perimeter({string.Join(",", pointIds)})", value, Exactness.Approximate, pointIds.ToHashSet(StringComparer.Ordinal), "polygon-perimeter").Validate();
        return AddMeasurementObject(measurement, pointIds);
    }

    public GeometryOperationResult AddArcLengthMeasurement(string arcId)
    {
        if (!TryReadArc(arcId, out var arc)) return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "arc-measurement-missing", "An arc length measurement requires an available arc.", new[] { arcId }));
        var result = new GeometryMeasurementService().ArcLength(NextConstructionId("M"), arc);
        return AddLinkedMeasurement(result, new[] { arcId });
    }

    public GeometryOperationResult AddArcSectorAreaMeasurement(string arcId)
    {
        if (!TryReadArc(arcId, out var arc)) return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "arc-sector-missing", "A sector area measurement requires an available arc.", new[] { arcId }));
        var result = new GeometryMeasurementService().SectorArea(NextConstructionId("M"), arc);
        return AddLinkedMeasurement(result, new[] { arcId });
    }
    public GeometryOperationResult AddArcCentralAngleMeasurement(string arcId)
    {
        if (!TryReadArc(arcId, out var arc)) return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "arc-angle-missing", "A central-angle measurement requires an available arc.", new[] { arcId }));
        var measurement = new GeometryMeasurement(NextConstructionId("M"), $"central-angle({arcId})", Math.Abs(arc.SweepRadians), Exactness.Approximate, new HashSet<string> { arcId }, "arc-central-angle").Validate();
        return AddMeasurementObject(measurement, new[] { arcId });
    }
    public GeometryOperationResult AddCircleMetricMeasurement(string circleId, string metric)
    {
        if (!Workspace.ConstructionGraph.Objects.TryGetValue(circleId, out var construction) || construction.Kind != GeometryObjectKind.Circle || construction.Definition.Parameters is null || !TryParameter(construction, "cx", out var cx) || !TryParameter(construction, "cy", out var cy) || !TryParameter(construction, "r", out var radius)) return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "circle-measurement-missing", "A circle metric requires an available circle construction.", new[] { circleId }));
        var circle = new GeometryCircle(circleId, new GeometryPoint($"{circleId}:center", GeometryCoordinate.Approximate(cx, cy)), radius);
        var service = new GeometryMeasurementService();
        var normalized = metric.Trim().ToLowerInvariant();
        var measurement = normalized switch
        {
            "area" => service.CircleArea(NextConstructionId("M"), circle),
            "circumference" => service.CircleCircumference(NextConstructionId("M"), circle),
            "radius" => GeometryAnalyticResult<GeometryMeasurement>.Success(new GeometryMeasurement(NextConstructionId("M"), $"radius({circleId})", circle.Radius, Exactness.Approximate, new HashSet<string> { circleId }, "circle-radius").Validate()),
            "diameter" => GeometryAnalyticResult<GeometryMeasurement>.Success(new GeometryMeasurement(NextConstructionId("M"), $"diameter({circleId})", 2 * circle.Radius, Exactness.Approximate, new HashSet<string> { circleId }, "circle-diameter").Validate()),
            _ => GeometryAnalyticResult<GeometryMeasurement>.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.InvalidDefinition, "circle-metric-kind", "The circle metric kind is not supported.", new[] { circleId }))
        };
        return AddLinkedMeasurement(measurement, new[] { circleId });
    }

    private GeometryOperationResult AddLinkedMeasurement(GeometryAnalyticResult<GeometryMeasurement> result, IReadOnlyCollection<string> dependencies)
    {
        if (!result.IsSuccess || result.Value is not { } value) return GeometryOperationResult.Failure(result.Diagnostics.ToArray());
        return AddMeasurementObject(value, dependencies);
    }

    private GeometryOperationResult AddMeasurementObject(GeometryMeasurement measurement, IReadOnlyCollection<string> dependencies)
    {
        var parameters = new Dictionary<string, string>(StringComparer.Ordinal) { ["value"] = (measurement.ApproximateValue ?? double.NaN).ToString("G17", CultureInfo.InvariantCulture), ["exactness"] = measurement.Exactness.ToString(), ["provenance"] = measurement.Provenance };
        var result = AddConstruction(new GeometryConstructionObject(new GeometryIdentity(measurement.Id), GeometryObjectKind.Measurement, GeometryFreedom.Derived, dependencies.ToArray(), new GeometryDefinition(measurement.Expression, parameters)));
        if (result.IsSuccess) { Workspace.CompleteTool(); Refresh("measurement-tool", null); }
        return result;
    }

    private bool TryGetPoints(IReadOnlyList<string> pointIds, string diagnosticCode, string message, out List<GeometryPoint> points, out GeometryOperationResult? failure)
    {
        points = new List<GeometryPoint>();
        failure = null;
        if (pointIds is null || pointIds.Count < 3) { failure = GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.InvalidDefinition, "polygon-point-count", "A polygon measurement requires at least three points.", pointIds ?? Array.Empty<string>())); return false; }
        foreach (var pointId in pointIds)
        {
            if (!Workspace.TryGetFreePoint(pointId, out var coordinate)) { failure = GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, diagnosticCode, message, pointIds)); return false; }
            points.Add(new GeometryPoint(pointId, coordinate));
        }
        return true;
    }
}
