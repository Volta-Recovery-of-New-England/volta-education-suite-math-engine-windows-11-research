namespace VoltaMathEngine.Graphing;

public sealed class Graph3DPresentationRefiner
{
    public Graph3DPresentationGeometry Project(Graph3DMesh mesh, Graph3DProjection projection, long presentationRevision, CancellationToken cancellationToken = default)
    {
        ArgumentNullException.ThrowIfNull(mesh); ArgumentNullException.ThrowIfNull(projection); var projected = new List<Graph3DProjectedVertex>(mesh.Vertices.Count);
        foreach (var vertex in mesh.Vertices) { cancellationToken.ThrowIfCancellationRequested(); var screen = projection.ToScreen(vertex.Position); projected.Add(new(vertex, screen.X, screen.Y, screen.Depth, screen.IsVisible)); }
        return new(projected, mesh.SourceRevision, presentationRevision, mesh.Diagnostics);
    }

    public Graph3DPresentationRefinementResult Refine(Graph3DMesh mesh, Graph3DProjection projection, long presentationRevision, Graph3DDetailProfile profile, Func<Graph3DPoint, Graph3DMeshVertex?>? supplementalSampler = null, CancellationToken cancellationToken = default)
    {
        ArgumentNullException.ThrowIfNull(mesh); ArgumentNullException.ThrowIfNull(projection); var settings = profile.Validate(); var projected = new List<Graph3DProjectedVertex>(mesh.Vertices.Count + settings.MaximumSupplementalSamples); var diagnostics = mesh.Diagnostics.ToList(); var projectedError = false; var supplementalCount = 0; var budgetExhausted = false;
        foreach (var vertex in mesh.Vertices) { cancellationToken.ThrowIfCancellationRequested(); var screen = projection.ToScreen(vertex.Position); projected.Add(new(vertex, screen.X, screen.Y, screen.Depth, screen.IsVisible)); }
        foreach (var triangle in mesh.Triangles)
        {
            cancellationToken.ThrowIfCancellationRequested(); if ((uint)triangle.A >= (uint)mesh.Vertices.Count || (uint)triangle.B >= (uint)mesh.Vertices.Count || (uint)triangle.C >= (uint)mesh.Vertices.Count) continue;
            var a = projection.ToScreen(mesh.Vertices[triangle.A].Position); var b = projection.ToScreen(mesh.Vertices[triangle.B].Position); var c = projection.ToScreen(mesh.Vertices[triangle.C].Position); if (!a.IsVisible && !b.IsVisible && !c.IsVisible) continue;
            var edge = Math.Max(ScreenDistance(a, b), Math.Max(ScreenDistance(b, c), ScreenDistance(c, a))); if (!double.IsFinite(edge) || edge <= settings.ProjectedErrorPixels) continue; projectedError = true;
            if (supplementalSampler is null) continue; if (supplementalCount >= settings.MaximumSupplementalSamples) { budgetExhausted = true; continue; }
            var first = mesh.Vertices[triangle.A].Position; var second = mesh.Vertices[triangle.B].Position; var third = mesh.Vertices[triangle.C].Position; var position = new Graph3DPoint((first.X + second.X + third.X) / 3, (first.Y + second.Y + third.Y) / 3, (first.Z + second.Z + third.Z) / 3); var supplemental = supplementalSampler(position); if (supplemental is not { } vertex || !vertex.Position.IsFinite) continue;
            var screen = projection.ToScreen(vertex.Position); projected.Add(new(vertex, screen.X, screen.Y, screen.Depth, screen.IsVisible)); supplementalCount++;
        }
        if (budgetExhausted) diagnostics.Add(new(GraphDiagnosticKind.BudgetExhausted, "graph3d.presentation-budget", "The bounded presentation-refinement budget was exhausted without changing mathematical geometry."));
        return new(new(projected, mesh.SourceRevision, presentationRevision, diagnostics), new(projectedError, supplementalCount, budgetExhausted));
        static double ScreenDistance((double X, double Y, double Depth, bool IsVisible) left, (double X, double Y, double Depth, bool IsVisible) right) => double.IsFinite(left.X) && double.IsFinite(left.Y) && double.IsFinite(right.X) && double.IsFinite(right.Y) ? Math.Sqrt(Math.Pow(left.X - right.X, 2) + Math.Pow(left.Y - right.Y, 2)) : double.PositiveInfinity;
    }
}

public sealed class Graph3DRenderLayerComposer
{
    public Graph3DRenderState Compose(Graph3DPresentationGeometry geometry, Graph3DRenderLayerKind kind = Graph3DRenderLayerKind.Geometry, int zIndex = 0)
    {
        ArgumentNullException.ThrowIfNull(geometry); var ordered = geometry.Vertices.OrderByDescending(vertex => vertex.Depth).ToArray(); var layer = new Graph3DRenderLayer(kind, zIndex, ordered, geometry.SourceRevision); return new([layer], geometry.Diagnostics, geometry.PresentationRevision);
    }
    public Graph3DRenderState Compose(IEnumerable<Graph3DRenderLayer> layers, IEnumerable<GraphDiagnostic>? diagnostics = null, long presentationRevision = 0)
    {
        ArgumentNullException.ThrowIfNull(layers); return new(layers.OrderBy(layer => layer.ZIndex).ThenBy(layer => layer.Kind).ToArray(), (diagnostics ?? []).ToArray(), presentationRevision);
    }

    public Graph3DRenderLineLayer ComposeContours(Graph3DContourGeometry geometry, Graph3DRenderLayerKind kind = Graph3DRenderLayerKind.Analysis, int zIndex = 0)
    {
        ArgumentNullException.ThrowIfNull(geometry); var segments = geometry.Segments.Where(segment => segment.Count >= 2).SelectMany(segment => segment.Zip(segment.Skip(1), (left, right) => new Graph3DLineSegment(left.Position, right.Position, 0, left.SourceId ?? string.Empty))).OrderByDescending(segment => segment.Depth).ToArray(); return new(kind, zIndex, segments, geometry.SourceRevision);
    }

    public Graph3DRenderLineLayer ComposeCurve(Graph3DPolyline geometry, Graph3DRenderLayerKind kind = Graph3DRenderLayerKind.Geometry, int zIndex = 0)
    {
        ArgumentNullException.ThrowIfNull(geometry); var sourceSegments = geometry.Segments ?? new[] { geometry.Vertices }; var segments = sourceSegments.Where(segment => segment.Count >= 2).SelectMany(segment => segment.Zip(segment.Skip(1), (left, right) => new Graph3DLineSegment(left.Position, right.Position, 0, left.SourceId ?? string.Empty))).ToArray(); return new(kind, zIndex, segments, geometry.SourceRevision);
    }

    public Graph3DRenderLineLayer ComposeIntersection(Graph3DIntersectionCurve geometry, Graph3DRenderLayerKind kind = Graph3DRenderLayerKind.Analysis, int zIndex = 5)
    {
        ArgumentNullException.ThrowIfNull(geometry); var sourceId = $"{geometry.LeftSourceId}:{geometry.RightSourceId}"; var segments = geometry.Segments.Where(segment => segment.Count >= 2).SelectMany(segment => segment.Zip(segment.Skip(1), (left, right) => new Graph3DLineSegment(left, right, 0, sourceId))).ToArray(); return new(kind, zIndex, segments, Math.Max(geometry.LeftRevision, geometry.RightRevision));
    }

    public Graph3DRenderLineLayer ComposeVectorGlyphs(IEnumerable<Graph3DVectorGlyph> glyphs, Graph3DRenderLayerKind kind = Graph3DRenderLayerKind.Data, int zIndex = 0)
    {
        ArgumentNullException.ThrowIfNull(glyphs); var segments = glyphs.Select(glyph => new Graph3DLineSegment(glyph.Start, glyph.End, 0, glyph.SourceId)).ToArray(); return new(kind, zIndex, segments, 0);
    }

    public Graph3DRenderLineLayer ComposeAxes(Graph3DAxisGridGeometry geometry, int zIndex = -100)
    {
        ArgumentNullException.ThrowIfNull(geometry); return new(Graph3DRenderLayerKind.Grid, zIndex, geometry.Segments, 0);
    }

    public Graph3DRenderLineLayer ComposeResidualVectors(Graph3DResidualVectorGeometry geometry, Graph3DRenderLayerKind kind = Graph3DRenderLayerKind.Analysis, int zIndex = 0)
    {
        ArgumentNullException.ThrowIfNull(geometry); var segments = geometry.Vectors.Select(vector => new Graph3DLineSegment(vector.Observed, vector.Predicted, 0, $"{vector.ModelId}:{vector.RowId}")).ToArray(); return new(kind, zIndex, segments, geometry.SourceRevision);
    }

    public Graph3DRenderState Compose(IEnumerable<Graph3DRenderLayer> layers, IEnumerable<Graph3DRenderLineLayer> lineLayers, IEnumerable<GraphDiagnostic>? diagnostics = null, long presentationRevision = 0)
    {
        ArgumentNullException.ThrowIfNull(layers); ArgumentNullException.ThrowIfNull(lineLayers); return new(layers.OrderBy(layer => layer.ZIndex).ThenBy(layer => layer.Kind).ToArray(), (diagnostics ?? []).ToArray(), presentationRevision, lineLayers.OrderBy(layer => layer.ZIndex).ThenBy(layer => layer.Kind).ToArray());
    }
}
