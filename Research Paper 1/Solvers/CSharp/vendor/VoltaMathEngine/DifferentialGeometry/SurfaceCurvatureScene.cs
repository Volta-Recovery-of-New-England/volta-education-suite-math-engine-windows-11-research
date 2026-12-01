using System.Globalization;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Graphing;
using VoltaMathEngine.Parsing;

namespace VoltaMathEngine.DifferentialGeometry;

/// <summary>What the 3D page draws for a curvoverlay call: the surface mesh and the principal-direction segments, or no mesh and the refusal.</summary>
public sealed record SurfaceCurvatureSceneResult(Graph3DMesh? Mesh, Graph3DPolyline? Directions, string Message)
{
    /// <summary>The colour of each mesh vertex by its curvature value, with the map, range and legend; null when there is no mesh.</summary>
    public Graph3DColorField? Colors { get; init; }

    /// <summary>For curvloci: each locus as its own layer with its own colour, in drawing order; null for curvoverlay.</summary>
    public IReadOnlyList<SurfaceLocusLayer>? Loci { get; init; }
}

/// <summary>One locus of a curvloci drawing (parabolic curves, asymptotic curves, or the umbilics of one Darboux type), with its colour as #RRGGBB.</summary>
public sealed record SurfaceLocusLayer(string Name, string ColorHex, Graph3DPolyline Lines);

/// <summary>
/// Turns a curvoverlay call into the mesh the 3D page draws, from the same grid the calculator call reports, so the drawing and the stated ranges
/// describe one sampling. Each vertex carries its parameters (u, v) and its curvature value as <see cref="Graph3DMeshVertex.Parameter"/>; a missing
/// value stays null, never 0, and every triangle that touches such a vertex is left out, so the surface shows a gap there. Vertices whose position
/// is not finite are left out of the mesh. The values are also turned into vertex colours: a signed quantity on a diverging map centred at zero, so a
/// change of sign is a change of hue, and a one-signed quantity on a sequential map; the legend gives the range.
/// </summary>
public static class SurfaceCurvatureScene
{
    public const string SourceId = "surface-curvature";

    /// <summary>Whether the input starts with a curvoverlay call, without building it.</summary>
    public static bool IsOverlayCall(string? input)
    {
        if (string.IsNullOrWhiteSpace(input)) return false;
        var head = input.TrimStart();
        var open = head.IndexOf('(');
        return open > 0 && head[..open].Trim() is "curvoverlay" or "curvloci";
    }

    /// <summary>Null when the input is not a curvoverlay call; otherwise the mesh and segments, or the refusal.</summary>
    /// <summary>
    /// Colours of the loci, from the Okabe–Ito palette so they stay apart for colour-blind readers, and chosen away from the blue and red ends of the K
    /// shading underneath: parabolic curves yellow, asymptotic curves bluish green, umbilics by Darboux type (star orange, lemon reddish purple, monstar
    /// white, a non-generic index or an undecided type grey).
    /// </summary>
    public const string ParabolicColor = "#F0E442", AsymptoticColor = "#009E73", StarColor = "#E69F00", LemonColor = "#CC79A7", MonstarColor = "#FFFFFF", UndecidedUmbilicColor = "#999999";

    /// <summary>Null when the input is not a curvoverlay call; otherwise the mesh and segments, or the refusal. The detail profile sets the loci grid, step count and ring samples; a size typed into the call wins.</summary>
    public static SurfaceCurvatureSceneResult? TryBuild(string? input, Graph3DDetailProfile? profile = null)
    {
        if (!IsOverlayCall(input)) return null;
        ExpressionNode? node;
        try { node = new MathExpressionParser().Parse(input!).Expression; }
        catch (Exception) { return null; }
        if (node is FunctionExpression { Name: "curvloci" } lociCall) return BuildLoci(lociCall, profile);
        if (node is not FunctionExpression { Name: "curvoverlay" } call) return new(null, null, $"{SurfaceGeometryCodes.InvalidArgument}: curvoverlay could not be read.");
        try
        {
            var grid = SurfaceGeometryOperations.BuildOverlay(call);
            var n = grid.Size;
            var map = new int[n * n];
            var vertices = new List<Graph3DMeshVertex>();
            for (var index = 0; index < n * n; index++)
            {
                if (grid.Positions[index] is not { } p) { map[index] = -1; continue; }
                map[index] = vertices.Count;
                vertices.Add(new Graph3DMeshVertex(new Graph3DPoint(p[0], p[1], p[2]), grid.Us[index / n], grid.Vs[index % n], grid.Values[index], SourceId));
            }
            var triangles = new List<(int A, int B, int C)>();
            bool Present(int index) => grid.Values[index] is not null && map[index] >= 0;
            for (var i = 0; i + 1 < n; i++)
                for (var j = 0; j + 1 < n; j++)
                {
                    int a = i * n + j, b = (i + 1) * n + j, c = (i + 1) * n + j + 1, d = i * n + j + 1;
                    if (Present(a) && Present(b) && Present(c)) triangles.Add((map[a], map[b], map[c]));
                    if (Present(a) && Present(c) && Present(d)) triangles.Add((map[a], map[c], map[d]));
                }
            if (triangles.Count == 0)
                return new(null, null, $"{SurfaceGeometryCodes.NonRegular}: no grid cell has three regular corners, so there is no surface to draw.");
            var mesh = new Graph3DMesh(vertices, triangles, [], [], 0);
            Graph3DPolyline? directions = null;
            if (grid.Segments.Count > 0)
            {
                var segments = grid.Segments.Select(s => (IReadOnlyList<Graph3DMeshVertex>)
                [
                    new Graph3DMeshVertex(new Graph3DPoint(s.From[0], s.From[1], s.From[2]), Parameter: 0, SourceId: SourceId),
                    new Graph3DMeshVertex(new Graph3DPoint(s.To[0], s.To[1], s.To[2]), Parameter: 1, SourceId: SourceId),
                ]).ToList();
                directions = new Graph3DPolyline([.. segments.SelectMany(static s => s)], [], 0, segments);
            }
            var colors = Graph3DColorMap.Build(grid.Label, [.. vertices.Select(static v => v.Parameter)]);
            var message = string.Create(CultureInfo.InvariantCulture,
                $"{grid.Label} on a {n} × {n} grid: true range [{SurfaceGeometryOperations.G(grid.Minimum)}, {SurfaceGeometryOperations.G(grid.Maximum)}], {grid.Missing} missing vertices drawn as gaps{(grid.Segments.Count > 0 ? $", {grid.Segments.Count} principal-direction segments" : "")}; coloured on a {(colors.Map == Graph3DColorMapKind.Diverging ? "diverging map centred at 0" : "sequential map")} over [{Graph3DColorMap.Format(colors.Minimum)}, {Graph3DColorMap.Format(colors.Maximum)}]");
            return new(mesh, directions, message) { Colors = colors };
        }
        catch (SurfaceGeometryRefusal stop) { return new(null, null, $"{stop.Code}: {stop.Message}"); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            return new(null, null, $"refused: {ex.Message}");
        }
    }

    /// <summary>
    /// The surface shaded by K (a diverging map centred at 0, so elliptic and hyperbolic regions take opposite hues), with the parabolic curves,
    /// asymptotic curves, the merge marks on the parabolic curves and a three-axis cross at each isolated umbilic drawn over it as lines.
    /// </summary>
    private static SurfaceCurvatureSceneResult BuildLoci(FunctionExpression call, Graph3DDetailProfile? profile)
    {
        try
        {
            var loci = SurfaceGeometryOperations.BuildLoci(call, profile is null ? null : SurfaceGeometryOperations.LociDetail.For(profile));
            var n = loci.Size;
            var map = new int[n * n];
            var vertices = new List<Graph3DMeshVertex>();
            for (var index = 0; index < n * n; index++)
            {
                if (loci.Positions[index] is not { } p) { map[index] = -1; continue; }
                map[index] = vertices.Count;
                vertices.Add(new Graph3DMeshVertex(new Graph3DPoint(p[0], p[1], p[2]), loci.Us[index / n], loci.Vs[index % n], loci.Gaussian[index], SourceId));
            }
            var triangles = new List<(int A, int B, int C)>();
            bool Present(int index) => loci.Gaussian[index] is not null && map[index] >= 0;
            for (var i = 0; i + 1 < n; i++)
                for (var j = 0; j + 1 < n; j++)
                {
                    int a = i * n + j, b = (i + 1) * n + j, c = (i + 1) * n + j + 1, d = i * n + j + 1;
                    if (Present(a) && Present(b) && Present(c)) triangles.Add((map[a], map[b], map[c]));
                    if (Present(a) && Present(c) && Present(d)) triangles.Add((map[a], map[c], map[d]));
                }
            if (triangles.Count == 0)
                return new(null, null, $"{SurfaceGeometryCodes.NonRegular}: no grid cell has three regular corners, so there is no surface to draw.");
            var mesh = new Graph3DMesh(vertices, triangles, [], [], 0);
            Graph3DMeshVertex V(double[] p) => new(new Graph3DPoint(p[0], p[1], p[2]), SourceId: SourceId);
            Graph3DPolyline? Layer(List<IReadOnlyList<Graph3DMeshVertex>> part) => part.Count > 0 ? new Graph3DPolyline([.. part.SelectMany(static p => p)], [], 0, part) : null;
            var parabolic = new List<IReadOnlyList<Graph3DMeshVertex>>();
            parabolic.AddRange(loci.Parabolic.Select(s => (IReadOnlyList<Graph3DMeshVertex>)[V(s.From), V(s.To)]));
            parabolic.AddRange(loci.MergeTicks.Select(s => (IReadOnlyList<Graph3DMeshVertex>)[V(s.From), V(s.To)]));
            var asymptotic = loci.Asymptotic.Select(curve => (IReadOnlyList<Graph3DMeshVertex>)[.. curve.Select(V)]).ToList();
            var byType = new Dictionary<string, List<IReadOnlyList<Graph3DMeshVertex>>>(StringComparer.Ordinal);
            var arm = 0.03 * loci.Length;
            foreach (var umbilic in loci.Umbilics.Where(static x => x.Position.All(double.IsFinite)))
            {
                var type = umbilic.Type?.Darboux ?? (umbilic.Type?.Index is not null ? "non-generic" : "undecided");
                if (!byType.TryGetValue(type, out var marks)) byType[type] = marks = [];
                for (var axis = 0; axis < 3; axis++)
                {
                    double[] from = [.. umbilic.Position], to = [.. umbilic.Position];
                    from[axis] -= arm;
                    to[axis] += arm;
                    marks.Add([V(from), V(to)]);
                }
            }
            var layers = new List<SurfaceLocusLayer>();
            if (Layer(parabolic) is { } parabolicLines) layers.Add(new("parabolic curves", ParabolicColor, parabolicLines));
            if (Layer(asymptotic) is { } asymptoticLines) layers.Add(new("asymptotic curves", AsymptoticColor, asymptoticLines));
            foreach (var (type, color) in new[] { ("star", StarColor), ("lemon", LemonColor), ("monstar", MonstarColor), ("non-generic", UndecidedUmbilicColor), ("undecided", UndecidedUmbilicColor) })
                if (byType.TryGetValue(type, out var marks) && Layer(marks) is { } umbilicLines) layers.Add(new($"{type} umbilics", color, umbilicLines));
            var lines = parabolic.Concat(asymptotic).Concat(byType.Values.SelectMany(static m => m)).ToList();
            Graph3DPolyline? drawn = Layer(lines);
            var colors = Graph3DColorMap.Build("K", [.. vertices.Select(static v => v.Parameter)], Graph3DColorMapKind.Diverging);
            var message = string.Create(CultureInfo.InvariantCulture,
                $"{(loci.TotallyUmbilic ? "umbilic everywhere" : $"{loci.Umbilics.Count} isolated umbilic{(loci.Umbilics.Count == 1 ? "" : "s")}")}, {(loci.FlatEverywhere ? "K = 0 everywhere" : $"{loci.ParabolicPieces} parabolic piece{(loci.ParabolicPieces == 1 ? "" : "s")}")}, {loci.Asymptotic.Count} asymptotic curve{(loci.Asymptotic.Count == 1 ? "" : "s")} on a {n} × {n} grid; shaded by K on a diverging map centred at 0; {string.Join(", ", layers.Select(static l => $"{l.Name} {l.ColorHex}"))}");
            return new(mesh, drawn, message) { Colors = colors, Loci = layers };
        }
        catch (SurfaceGeometryRefusal stop) { return new(null, null, $"{stop.Code}: {stop.Message}"); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            return new(null, null, $"refused: {ex.Message}");
        }
    }
}
