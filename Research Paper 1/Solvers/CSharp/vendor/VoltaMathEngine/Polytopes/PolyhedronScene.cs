using VoltaMathEngine.Graphing;
using VoltaMathEngine.Parsing;

namespace VoltaMathEngine.Polytopes;

/// <summary>What the 3D page draws for a polytope call: the mesh, or no mesh and the refusal, with a line for the status bar either way.</summary>
public sealed record PolyhedronSceneResult(Graph3DMesh? Mesh, string Message, IReadOnlyList<long> FVector);

/// <summary>
/// Turns a 3-polytope into the triangle mesh the 3D page draws. Each facet is walked around its boundary in exact arithmetic, oriented so its normal
/// points out of the solid, and fanned from its first vertex. The facet polygons are kept as the mesh's patches (closed, first vertex repeated), which
/// the probe uses to find the nearest face. The page's rasterizer outlines every triangle, so the fan diagonals of facets with more than three
/// vertices are drawn as thin lines too. Vertices are repeated per facet so each facet is shaded flat. Only the conversion of the exact coordinates
/// to doubles for display is inexact.
/// </summary>
public static class PolyhedronScene
{
    /// <summary>The mesh source id the 3D page gives a drawn polytope.</summary>
    public const string SourceId = "polytope";

    /// <summary>
    /// Reads input such as polyfamily(dodecahedron), polytope(vector(…)), polypolar(cube) or minkowski(cube, octahedron). Returns null when the
    /// input is not one of those calls, so the page can treat it as a surface; otherwise the mesh, or the refusal when the polytope cannot be built
    /// or is not a solid in space.
    /// </summary>
    public static PolyhedronSceneResult? TryBuild(string input)
    {
        if (!IsSolidCall(input)) return null;
        Expressions.ExpressionNode? node;
        try { node = new MathExpressionParser().Parse(input).Expression; }
        catch (Exception) { return null; }
        if (node is null || PolytopeOperations.ReadSolid(node) is not { } read) return null;
        if (read.Polytope is not { } p) return new(null, read.Refusal ?? "The polytope could not be built.", []);
        try
        {
            var mesh = Build(p, out var f);
            return new(mesh, $"Polyhedron with {f[0]} vertices, {f[1]} edges and {f[2]} faces (exact; drawn in floating point)", f);
        }
        catch (PolytopeRefusal ex) { return new(null, $"{ex.Code}: {ex.Message}", []); }
    }


    /// <summary>The outward-oriented, facet-fanned mesh of a full-dimensional polytope in three-dimensional space.</summary>
    internal static Graph3DMesh Build(ExactPolytope p, out long[] fVector)
    {
        if (p.Ambient != 3 || p.Dimension != 3)
            throw new PolytopeRefusal(PolytopeCodes.Dimension, p.Ambient != 3
                ? $"Only polytopes in three-dimensional space can be drawn as solids; this one lies in {p.Ambient} dimensions (a Schlegel diagram or a projection draws it in space)."
                : $"This polytope is {p.Dimension}-dimensional, so it has no interior to draw as a solid.");
        var onFacets = Enumerable.Range(0, p.Vertices.Length).Select(v => Enumerable.Range(0, p.Facets.Count).Where(f => p.Incidence[f].Contains(v)).ToHashSet()).ToArray();
        bool Edge(int u, int v) => onFacets[u].Count(onFacets[v].Contains) >= 2;

        var vertices = new List<Graph3DMeshVertex>();
        var triangles = new List<(int A, int B, int C)>();
        var patches = new List<IReadOnlyList<Graph3DMeshVertex>>();
        var edges = new HashSet<(int, int)>();
        for (var f = 0; f < p.Facets.Count; f++)
        {
            var ring = Ring(p.Incidence[f], Edge);
            var a = p.Facets[f].A;
            // Any three consecutive vertices of a convex polygon turn the same way, so one exact triple product fixes the orientation of the walk.
            var turn = ExactLinear.Dot(a, Cross(Sub(p.Vertices[ring[1]], p.Vertices[ring[0]]), Sub(p.Vertices[ring[2]], p.Vertices[ring[0]])));
            if (turn.IsZero) throw new PolytopeRefusal(PolytopeCodes.DiamondViolated, $"Facet {f + 1} has three consecutive boundary vertices on a line.");
            if (turn.Sign < 0) ring.Reverse();
            for (var i = 0; i < ring.Count; i++) edges.Add((Math.Min(ring[i], ring[(i + 1) % ring.Count]), Math.Max(ring[i], ring[(i + 1) % ring.Count])));
            var first = vertices.Count;
            var polygon = ring.Select(v => new Graph3DMeshVertex(new Graph3DPoint(p.Vertices[v][0].ToDouble(), p.Vertices[v][1].ToDouble(), p.Vertices[v][2].ToDouble()), SourceId: SourceId)).ToArray();
            vertices.AddRange(polygon);
            patches.Add([.. polygon, polygon[0]]);
            for (var i = 1; i + 1 < ring.Count; i++) triangles.Add((first, first + i, first + i + 1));
        }
        fVector = [p.Vertices.Length, edges.Count, p.Facets.Count];
        if (fVector[0] - fVector[1] + fVector[2] != 2)
            throw new PolytopeRefusal(PolytopeCodes.EulerViolated, $"The drawn boundary has {fVector[0]} vertices, {fVector[1]} edges and {fVector[2]} faces, which fails V − E + F = 2.");
        return new Graph3DMesh(vertices, triangles, patches, [], 0);
    }

    /// <summary>The vertices of a facet in boundary order: in a 3-polytope each vertex of a facet has exactly two neighbours along it.</summary>
    private static List<int> Ring(int[] facet, Func<int, int, bool> edge)
    {
        var ring = new List<int> { facet[0] };
        var previous = -1;
        while (true)
        {
            var current = ring[^1];
            var next = facet.Where(v => v != current && v != previous && edge(current, v)).ToArray();
            var candidates = facet.Where(v => v != current && edge(current, v)).ToArray();
            if (candidates.Length != 2) throw new PolytopeRefusal(PolytopeCodes.DiamondViolated, "A facet vertex does not have exactly two neighbours along the facet.");
            var step = previous < 0 ? candidates[0] : next.Single();
            if (step == ring[0]) break;
            if (ring.Contains(step)) throw new PolytopeRefusal(PolytopeCodes.DiamondViolated, "A facet boundary does not close into one cycle.");
            previous = current;
            ring.Add(step);
        }
        if (ring.Count != facet.Length || ring.Count < 3) throw new PolytopeRefusal(PolytopeCodes.DiamondViolated, "A facet boundary does not pass through every vertex of the facet.");
        return ring;
    }

    /// <summary>Whether the input starts with one of the calls that name a single polytope, without building it.</summary>
    public static bool IsSolidCall(string? input)
    {
        if (string.IsNullOrWhiteSpace(input)) return false;
        var head = input.TrimStart();
        var open = head.IndexOf('(');
        return open > 0 && PolytopeOperations.SolidCalls.Contains(head[..open].Trim());
    }

    private static Q5[] Sub(Q5[] x, Q5[] y) => [x[0] - y[0], x[1] - y[1], x[2] - y[2]];
    private static Q5[] Cross(Q5[] x, Q5[] y) => [x[1] * y[2] - x[2] * y[1], x[2] * y[0] - x[0] * y[2], x[0] * y[1] - x[1] * y[0]];
}
