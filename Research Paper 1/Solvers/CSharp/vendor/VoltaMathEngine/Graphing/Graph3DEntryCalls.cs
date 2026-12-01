using VoltaMathEngine.CrossDimensional;
using VoltaMathEngine.DifferentialGeometry;
using VoltaMathEngine.MinimalSurfaces;
using VoltaMathEngine.Polytopes;

namespace VoltaMathEngine.Graphing;

/// <summary>One set of lines an entry draws, with its own colour as #RRGGBB (null for the entry's colour) and whether it is drawn dashed.</summary>
public sealed record Graph3DEntryLineLayer(string Name, string? ColorHex, Graph3DPolyline Lines, bool Dashed = false);

/// <summary>One set of marked points an entry draws, with its own colour as #RRGGBB (null for the entry's colour).</summary>
public sealed record Graph3DEntryPointLayer(string Name, string? ColorHex, IReadOnlyList<Graph3DPoint> Points);

/// <summary>What a call entry draws: a mesh, coloured line and point layers, the mesh colouring, and the call's own message. A null mesh with no
/// lines or points is a refusal, and the message says why.</summary>
public sealed record Graph3DEntryCallScene(Graph3DMesh? Mesh, IReadOnlyList<Graph3DEntryLineLayer> Lines, IReadOnlyList<Graph3DEntryPointLayer> Points, string Message)
{
    public Graph3DColorField? Colors { get; init; }
    public IReadOnlyList<string>? RegionPalette { get; init; }
    public bool IsRefused => Mesh is not { Triangles.Count: > 0 } && !Lines.Any(static l => l.Lines.Vertices.Count > 1) && !Points.Any(static p => p.Points.Count > 0);
}

/// <summary>
/// The calls the 3D page draws from its own builders, taken as entries: polytopes, minimal surfaces, streamlines, stream tubes and ribbons, curvature
/// overlays and loci, surface analyses, differential-equation trajectories and dynamics. Each is built by the same engine code as the typed input, so an
/// entry and the typed call draw the same thing; grid and sample counts come from the page's detail profile, and without one the calculator's own.
/// </summary>
public static class Graph3DEntryCalls
{
    /// <summary>Whether the text is one of these calls, without building it.</summary>
    public static bool IsCall(string? text)
        => !string.IsNullOrWhiteSpace(text) && (PolyhedronScene.IsSolidCall(text) || MinimalSurfaceScene.IsSurfaceCall(text) || StreamlineVisual3D.IsSurface(text)
            || StreamlineVisual3D.IsLines(text) || SurfaceCurvatureScene.IsOverlayCall(text) || SurfaceAnalysisScene.IsCall(text)
            || OdeTrajectory.IsTrajectory(text) || DynamicsVisual.IsDynamics(text));

    /// <summary>The drawing of the call, or null when the text is not one of these calls.</summary>
    public static Graph3DEntryCallScene? Build(string text, Graph3DDetailProfile? profile = null)
    {
        if (!IsCall(text)) return null;
        text = text.Trim();
        // The same order the page tries them in, so a call that two builders could read is drawn the same way in an entry and in the typed input.
        if (PolyhedronScene.IsSolidCall(text) && PolyhedronScene.TryBuild(text) is { } solid) return MeshOnly(solid.Mesh, solid.Message);
        if (MinimalSurfaceScene.TryBuild(text) is { } minimal) return MeshOnly(minimal.Mesh, minimal.Message);
        if (StreamlineVisual3D.TryBuildSurface(text) is { } stream) return MeshOnly(stream.Mesh, stream.Message);
        if (SurfaceCurvatureScene.TryBuild(text, profile) is { } curvature)
        {
            IReadOnlyList<Graph3DEntryLineLayer> lines = curvature.Loci is { Count: > 0 } loci
                ? [.. loci.Select(static l => new Graph3DEntryLineLayer(l.Name, l.ColorHex, l.Lines))]
                : curvature.Directions is { } directions ? [new Graph3DEntryLineLayer("Principal directions", null, directions)] : [];
            return new(curvature.Mesh, curvature.Mesh is null ? [] : lines, [], curvature.Message) { Colors = curvature.Colors };
        }
        if (SurfaceAnalysisScene.TryBuild(text, profile) is { } analysis)
            return new(analysis.Mesh, [.. analysis.Lines.Select(static l => new Graph3DEntryLineLayer(l.Name, l.ColorHex, l.Lines, l.Dashed))],
                [.. analysis.Points.Select(static p => new Graph3DEntryPointLayer(p.Name, p.ColorHex, p.Points))], analysis.Message) { RegionPalette = analysis.RegionPalette };
        var path = DynamicsVisual.IsDynamics(text) ? DynamicsVisual.TryBuild3D(text)
            : StreamlineVisual3D.IsLines(text) ? StreamlineVisual3D.TryBuildLines(text)
            : OdeTrajectory.TryBuild(text, profile?.MaximumCurveSamples);
        if (path.Curve is not { } curve) return new(null, [], [], path.Error ?? "The call could not be drawn.");
        return new(null, [new Graph3DEntryLineLayer("Path", null, curve)], [], path.Note ?? "Drawn as the numerical path of the system.");
    }

    private static Graph3DEntryCallScene MeshOnly(Graph3DMesh? mesh, string message) => new(mesh, [], [], message);
}
