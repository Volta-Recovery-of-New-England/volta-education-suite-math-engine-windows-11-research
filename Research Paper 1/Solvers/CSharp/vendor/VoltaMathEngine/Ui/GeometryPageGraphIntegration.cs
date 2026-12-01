using System.Globalization;
using VoltaMathEngine.Application;
using VoltaMathEngine.Geometry;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Ui;

public sealed partial class GeometryPage
{
    public GeometryAnalyticResult<GeometryGraphLink> CreateGraphLink(string sourceId)
    {
        var export = ExportToGraph(sourceId);
        if (!export.IsSuccess || export.Value is not { } value)
            return GeometryAnalyticResult<GeometryGraphLink>.Failure(export.Diagnostics.ToArray());
        var link = new GeometryGraphLink($"graph-link:{sourceId}", sourceId, GeometryGraphLinkStatus.Resolved, value, null, value.Revision).Validate(); _graphLinks[link.LinkId] = link; GraphLinkChanged?.Invoke(link); return GeometryAnalyticResult<GeometryGraphLink>.Success(link);
    }

    /// <summary>
    /// Forgets every graph link from the given geometry object, so later edits to that object no longer reach the graph. Returns true when a
    /// link was removed.
    /// </summary>
    public bool RemoveGraphLinks(string sourceId)
    {
        var removed = false;
        foreach (var linkId in _graphLinks.Values.Where(link => string.Equals(link.SourceId, sourceId, StringComparison.Ordinal)).Select(link => link.LinkId).ToArray())
            removed |= _graphLinks.Remove(linkId);
        return removed;
    }

    public GeometryAnalyticResult<GeometryGraphLink> RefreshGraphLink(GeometryGraphLink link)
    {
        try { link.Validate(); }
        catch (ArgumentException exception)
        {
            return GeometryAnalyticResult<GeometryGraphLink>.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.InvalidDefinition, "graph-link-invalid", exception.Message, new[] { link?.SourceId ?? string.Empty }));
        }
        var export = ExportToGraph(link.SourceId);
        if (export.IsSuccess && export.Value is { } value)
        {
            var refreshed = (link with { Status = GeometryGraphLinkStatus.Resolved, Export = value, Diagnostic = null, SourceRevision = value.Revision }).Validate();
            _graphLinks[refreshed.LinkId] = refreshed;
            GraphLinkChanged?.Invoke(refreshed);
            return GeometryAnalyticResult<GeometryGraphLink>.Success(refreshed);
        }
        var diagnostic = export.Diagnostics.Count > 0 ? export.Diagnostics[0].Code : "graph-source-unavailable";
        var broken = (link with { Status = GeometryGraphLinkStatus.Broken, Diagnostic = diagnostic, SourceRevision = Workspace.Revision }).Validate(); _graphLinks[broken.LinkId] = broken; GraphLinkChanged?.Invoke(broken); return GeometryAnalyticResult<GeometryGraphLink>.Success(broken);
    }

    public GeometryAnalyticResult<GeometryGraphExport> ExportToGraph(string sourceId)
    {
        if (!Workspace.ConstructionGraph.Objects.TryGetValue(sourceId, out var construction))
            return GeometryAnalyticResult<GeometryGraphExport>.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.MissingDependency, "graph-source-missing", "The requested geometry source is unavailable.", new[] { sourceId }));
        try
        {
            var service = new GeometryGraphExportService();
            return construction.Kind switch
            {
                GeometryObjectKind.Line when TryReadLine(sourceId, out var line) => GeometryAnalyticResult<GeometryGraphExport>.Success(service.Export(line, Workspace.Revision) with { SourceId = sourceId, Dependencies = construction.Dependencies.ToArray() }),
                GeometryObjectKind.Circle when TryReadCircle(sourceId, out var circle) => GeometryAnalyticResult<GeometryGraphExport>.Success(service.Export(circle, Workspace.Revision) with { SourceId = sourceId, Dependencies = construction.Dependencies.ToArray() }),
                GeometryObjectKind.Arc when TryReadArc(sourceId, out var arc) => GeometryAnalyticResult<GeometryGraphExport>.Success(new GeometryGraphExport(sourceId, GeometryGraphRepresentation.Parametric, construction.Definition.Expression, $"geometry-arc:{sourceId}", construction.Dependencies.ToArray(), Workspace.Revision).Validate()),
                GeometryObjectKind.Locus => GeometryAnalyticResult<GeometryGraphExport>.Success(new GeometryGraphExport(sourceId, GeometryGraphRepresentation.Parametric, construction.Definition.Expression, $"geometry-locus:{sourceId}", construction.Dependencies.ToArray(), Workspace.Revision).Validate()),
                GeometryObjectKind.Conic when TryReadQuadratic(construction, out var quadratic) => GeometryAnalyticResult<GeometryGraphExport>.Success(service.Export(quadratic, Workspace.Revision) with { SourceId = sourceId, Dependencies = construction.Dependencies.ToArray() }),
                GeometryObjectKind.Conic when TryReadEllipse(sourceId, out var ellipse) => GeometryAnalyticResult<GeometryGraphExport>.Success(service.Export(ellipse, Workspace.Revision) with { SourceId = sourceId, Dependencies = construction.Dependencies.ToArray() }),
                GeometryObjectKind.Conic when TryReadParabola(sourceId, out var parabola) => GeometryAnalyticResult<GeometryGraphExport>.Success(service.Export(parabola, Workspace.Revision) with { SourceId = sourceId, Dependencies = construction.Dependencies.ToArray() }),
                GeometryObjectKind.Conic when TryReadHyperbola(sourceId, out var hyperbola) => GeometryAnalyticResult<GeometryGraphExport>.Success(service.Export(hyperbola, Workspace.Revision) with { SourceId = sourceId, Dependencies = construction.Dependencies.ToArray() }),
                GeometryObjectKind.Conic => GeometryAnalyticResult<GeometryGraphExport>.Success(new GeometryGraphExport(sourceId, GeometryGraphRepresentation.Parametric, construction.Definition.Expression, $"geometry-conic:{sourceId}", construction.Dependencies.ToArray(), Workspace.Revision).Validate()),
                _ => GeometryAnalyticResult<GeometryGraphExport>.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.UnsupportedOperation, "graph-export-unsupported", "The selected geometry type has no supported graph export.", new[] { sourceId }))
            };
        }
        catch (ArgumentException exception) { return GeometryAnalyticResult<GeometryGraphExport>.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.InvalidDefinition, "graph-export-invalid", exception.Message, new[] { sourceId })); }
    }

    public GeometryOperationResult ImportGraphToGeometry(GeometryGraphExport export)
    {
        try { export.Validate(); }
        catch (ArgumentException exception) { return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.InvalidDefinition, "graph-import-invalid", exception.Message, new[] { export?.SourceId ?? string.Empty })); }
        if (export.Representation == GeometryGraphRepresentation.Unsupported)
            return GeometryOperationResult.Failure(new GeometryDiagnostic(GeometryDiagnosticKind.UnsupportedOperation, "graph-import-unsupported", "Unsupported graph representations cannot become geometry constructions.", new[] { export.SourceId }));
        var importService = new GeometryGraphImportService();
        if (export.Representation == GeometryGraphRepresentation.Parametric)
        {
            var ellipse = importService.TryParseParametricEllipse(export.SourceId, export.Source);
            if (ellipse.IsSuccess && ellipse.Value is { } parsedEllipse)
            {
                var ellipseParameters = new Dictionary<string, string>(StringComparer.Ordinal)
                {
                    ["cx"] = parsedEllipse.Center.Coordinate.X.ToString("G17", CultureInfo.InvariantCulture),
                    ["cy"] = parsedEllipse.Center.Coordinate.Y.ToString("G17", CultureInfo.InvariantCulture),
                    ["a"] = parsedEllipse.SemiMajorAxis.ToString("G17", CultureInfo.InvariantCulture),
                    ["b"] = parsedEllipse.SemiMinorAxis.ToString("G17", CultureInfo.InvariantCulture),
                    ["rotation"] = parsedEllipse.RotationRadians.ToString("G17", CultureInfo.InvariantCulture),
                    ["representation"] = export.Representation.ToString(),
                    ["source"] = export.Source,
                    ["provenance"] = export.Provenance,
                    ["revision"] = export.Revision.ToString(CultureInfo.InvariantCulture)
                };
                ApplyGraphDomains(ellipseParameters, export);
                var ellipseResult = AddConstruction(new GeometryConstructionObject(new GeometryIdentity(export.SourceId), GeometryObjectKind.Conic, GeometryFreedom.Free, Array.Empty<string>(), new GeometryDefinition(export.Source, ellipseParameters)));
                if (ellipseResult.IsSuccess) { Workspace.CompleteTool(); Refresh("graph-import", null); }
                return ellipseResult;
            }
            var parabola = importService.TryParseParametricParabola(export.SourceId, export.Source);
            if (parabola.IsSuccess && parabola.Value is { } parsedParabola)
            {
                var parabolaParameters = new Dictionary<string, string>(StringComparer.Ordinal)
                {
                    ["fx"] = parsedParabola.Focus.Coordinate.X.ToString("G17", CultureInfo.InvariantCulture),
                    ["fy"] = parsedParabola.Focus.Coordinate.Y.ToString("G17", CultureInfo.InvariantCulture),
                    ["a"] = parsedParabola.Directrix.A.ToString("G17", CultureInfo.InvariantCulture),
                    ["b"] = parsedParabola.Directrix.B.ToString("G17", CultureInfo.InvariantCulture),
                    ["c"] = parsedParabola.Directrix.C.ToString("G17", CultureInfo.InvariantCulture),
                    ["rotation"] = parsedParabola.RotationRadians.ToString("G17", CultureInfo.InvariantCulture),
                    ["representation"] = export.Representation.ToString(),
                    ["source"] = export.Source,
                    ["provenance"] = export.Provenance,
                    ["revision"] = export.Revision.ToString(CultureInfo.InvariantCulture)
                };
                ApplyGraphDomains(parabolaParameters, export);
                var parabolaResult = AddConstruction(new GeometryConstructionObject(new GeometryIdentity(export.SourceId), GeometryObjectKind.Conic, GeometryFreedom.Free, Array.Empty<string>(), new GeometryDefinition(export.Source, parabolaParameters)));
                if (parabolaResult.IsSuccess) { Workspace.CompleteTool(); Refresh("graph-import", null); }
                return parabolaResult;
            }
            var hyperbola = importService.TryParseParametricHyperbola(export.SourceId, export.Source);
            if (hyperbola.IsSuccess && hyperbola.Value is { } parsedHyperbola)
            {
                var hyperbolaParameters = new Dictionary<string, string>(StringComparer.Ordinal)
                {
                    ["cx"] = parsedHyperbola.Center.Coordinate.X.ToString("G17", CultureInfo.InvariantCulture),
                    ["cy"] = parsedHyperbola.Center.Coordinate.Y.ToString("G17", CultureInfo.InvariantCulture),
                    ["a"] = parsedHyperbola.TransverseAxis.ToString("G17", CultureInfo.InvariantCulture),
                    ["b"] = parsedHyperbola.ConjugateAxis.ToString("G17", CultureInfo.InvariantCulture),
                    ["rotation"] = parsedHyperbola.RotationRadians.ToString("G17", CultureInfo.InvariantCulture),
                    ["representation"] = export.Representation.ToString(),
                    ["source"] = export.Source,
                    ["provenance"] = export.Provenance,
                    ["revision"] = export.Revision.ToString(CultureInfo.InvariantCulture)
                };
                ApplyGraphDomains(hyperbolaParameters, export);
                var hyperbolaResult = AddConstruction(new GeometryConstructionObject(new GeometryIdentity(export.SourceId), GeometryObjectKind.Conic, GeometryFreedom.Free, Array.Empty<string>(), new GeometryDefinition(export.Source, hyperbolaParameters)));
                if (hyperbolaResult.IsSuccess) { Workspace.CompleteTool(); Refresh("graph-import", null); }
                return hyperbolaResult;
            }
        }
        if (export.Representation == GeometryGraphRepresentation.Implicit)
        {
            var circle = importService.TryParseImplicitCircle(export.SourceId, export.Source);
            if (circle.IsSuccess && circle.Value is { } parsedCircle)
            {
                var circleParameters = new Dictionary<string, string>(StringComparer.Ordinal)
                {
                    ["cx"] = parsedCircle.Center.Coordinate.X.ToString("G17", CultureInfo.InvariantCulture),
                    ["cy"] = parsedCircle.Center.Coordinate.Y.ToString("G17", CultureInfo.InvariantCulture),
                    ["r"] = parsedCircle.Radius.ToString("G17", CultureInfo.InvariantCulture),
                    ["representation"] = export.Representation.ToString(),
                    ["source"] = export.Source,
                    ["provenance"] = export.Provenance,
                    ["revision"] = export.Revision.ToString(CultureInfo.InvariantCulture)
                };
                ApplyGraphDomains(circleParameters, export);
                var circleResult = AddConstruction(new GeometryConstructionObject(new GeometryIdentity(export.SourceId), GeometryObjectKind.Circle, GeometryFreedom.Free, Array.Empty<string>(), new GeometryDefinition($"graph-reference({export.SourceId})", circleParameters)));
                if (circleResult.IsSuccess) { Workspace.CompleteTool(); Refresh("graph-import", null); }
                return circleResult;
            }
            var quadratic = importService.TryParseImplicitQuadratic(export.SourceId, export.Source);
            if (quadratic.IsSuccess && quadratic.Value is { } parsedQuadratic)
            {
                var quadraticParameters = new Dictionary<string, string>(StringComparer.Ordinal)
                {
                    ["a"] = parsedQuadratic.A.ToString("G17", CultureInfo.InvariantCulture),
                    ["b"] = parsedQuadratic.B.ToString("G17", CultureInfo.InvariantCulture),
                    ["c"] = parsedQuadratic.C.ToString("G17", CultureInfo.InvariantCulture),
                    ["d"] = parsedQuadratic.D.ToString("G17", CultureInfo.InvariantCulture),
                    ["e"] = parsedQuadratic.E.ToString("G17", CultureInfo.InvariantCulture),
                    ["f"] = parsedQuadratic.F.ToString("G17", CultureInfo.InvariantCulture),
                    ["representation"] = export.Representation.ToString(),
                    ["source"] = export.Source,
                    ["provenance"] = export.Provenance,
                    ["revision"] = export.Revision.ToString(CultureInfo.InvariantCulture)
                };
                ApplyGraphDomains(quadraticParameters, export);
                var quadraticResult = AddConstruction(new GeometryConstructionObject(new GeometryIdentity(export.SourceId), GeometryObjectKind.Conic, GeometryFreedom.Free, Array.Empty<string>(), new GeometryDefinition(export.Source, quadraticParameters)));
                if (quadraticResult.IsSuccess) { Workspace.CompleteTool(); Refresh("graph-import", null); }
                return quadraticResult;
            }
        }
        if (export.Representation == GeometryGraphRepresentation.Cartesian)
        {
            var line = importService.TryParseCartesianLine(export.SourceId, export.Source);
            if (!line.IsSuccess || line.Value is not { } parsedLine) return GeometryOperationResult.Failure(line.Diagnostics.ToArray());
            var lineParameters = new Dictionary<string, string>(StringComparer.Ordinal)
            {
                ["a"] = parsedLine.A.ToString("G17", CultureInfo.InvariantCulture),
                ["b"] = parsedLine.B.ToString("G17", CultureInfo.InvariantCulture),
                ["c"] = parsedLine.C.ToString("G17", CultureInfo.InvariantCulture),
                ["representation"] = export.Representation.ToString(),
                ["source"] = export.Source,
                ["provenance"] = export.Provenance,
                ["revision"] = export.Revision.ToString(CultureInfo.InvariantCulture)
            };
            ApplyGraphDomains(lineParameters, export);
            var lineResult = AddConstruction(new GeometryConstructionObject(new GeometryIdentity(export.SourceId), GeometryObjectKind.Line, GeometryFreedom.Free, Array.Empty<string>(), new GeometryDefinition($"graph-reference({export.SourceId})", lineParameters)));
            if (lineResult.IsSuccess) { Workspace.CompleteTool(); Refresh("graph-import", null); }
            return lineResult;
        }
        var parameters = new Dictionary<string, string>(StringComparer.Ordinal) { ["representation"] = export.Representation.ToString(), ["source"] = export.Source, ["provenance"] = export.Provenance, ["revision"] = export.Revision.ToString(CultureInfo.InvariantCulture) };
        ApplyGraphDomains(parameters, export);
        var result = AddConstruction(new GeometryConstructionObject(new GeometryIdentity(export.SourceId), GeometryObjectKind.Conic, export.Dependencies.Count == 0 ? GeometryFreedom.Free : GeometryFreedom.Derived, export.Dependencies.ToArray(), new GeometryDefinition($"graph-reference({export.SourceId})", parameters)));
        if (result.IsSuccess) { Workspace.CompleteTool(); Refresh("graph-import", null); }
        return result;
    }
    private static void ApplyGraphDomains(Dictionary<string, string> parameters, GeometryGraphExport export)
    {
        if (export.Domain is { } domain)
        {
            parameters["domain-min"] = domain.Minimum.ToString("G17", CultureInfo.InvariantCulture);
            parameters["domain-max"] = domain.Maximum.ToString("G17", CultureInfo.InvariantCulture);
            parameters["domain-include-min"] = domain.IncludeMinimum.ToString();
            parameters["domain-include-max"] = domain.IncludeMaximum.ToString();
        }
        if (export.XDomain is { } xDomain)
        {
            parameters["x-domain-min"] = xDomain.Minimum.ToString("G17", CultureInfo.InvariantCulture);
            parameters["x-domain-max"] = xDomain.Maximum.ToString("G17", CultureInfo.InvariantCulture);
            parameters["x-domain-include-min"] = xDomain.IncludeMinimum.ToString();
            parameters["x-domain-include-max"] = xDomain.IncludeMaximum.ToString();
        }
        if (export.YDomain is { } yDomain)
        {
            parameters["y-domain-min"] = yDomain.Minimum.ToString("G17", CultureInfo.InvariantCulture);
            parameters["y-domain-max"] = yDomain.Maximum.ToString("G17", CultureInfo.InvariantCulture);
            parameters["y-domain-include-min"] = yDomain.IncludeMinimum.ToString();
            parameters["y-domain-include-max"] = yDomain.IncludeMaximum.ToString();
        }
    }
}
