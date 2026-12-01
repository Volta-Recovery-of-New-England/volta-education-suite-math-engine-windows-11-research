using VoltaMathEngine.Graphing;

namespace VoltaMathEngine.CrossDimensional;

/// <summary>
/// A triangle mesh of the zero set F(x, y, z) = 0 in a box by marching tetrahedra: the box is cut into n³ cubes, each cube into six tetrahedra
/// along a main diagonal (the Freudenthal split, so neighbouring cubes agree on shared faces), and each tetrahedron whose corners change sign holds one
/// triangle or two. A corner value of exactly zero counts as positive, a consistent symbolic perturbation, so every cut is a proper crossing.
/// Vertices sit on grid edges found by bisection and are shared between triangles by edge, so the mesh is welded and its Euler characteristic
/// V − E + F is meaningful. The mesh is a numerical picture: a feature thinner than a cube can be missed or joined, and the result says so.
/// </summary>
public static class ImplicitMesher
{
    /// <summary>Corner offsets of the unit cube, indexed by bits (x = 1, y = 2, z = 4).</summary>
    private static readonly (int X, int Y, int Z)[] Corner = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (1, 1, 0), (0, 0, 1), (1, 0, 1), (0, 1, 1), (1, 1, 1)];

    /// <summary>The six tetrahedra around the diagonal 0–7, each a path 0 → one axis → two axes → 7.</summary>
    private static readonly int[][] Tetrahedra = [[0, 1, 3, 7], [0, 1, 5, 7], [0, 2, 3, 7], [0, 2, 6, 7], [0, 4, 5, 7], [0, 4, 6, 7]];

    /// <summary>The mesh with its combinatorial counts. <see cref="BoundaryEdges"/> is zero exactly when the surface closes up inside the box.</summary>
    public sealed record ImplicitMesh(Graph3DMesh Mesh, int Vertices, int Edges, int Faces, int BoundaryEdges, int NonManifoldEdges, int Components, int EulerCharacteristic, int NonFiniteCorners);

    public static ImplicitMesh Build(Func<double, double, double, double> f, (double Lo, double Hi) xRange, (double Lo, double Hi) yRange, (double Lo, double Hi) zRange, int n)
    {
        if (n < 2 || n > 160) throw new ArgumentOutOfRangeException(nameof(n), "The grid must have between 2 and 160 cells per side.");
        var stride = n + 1;
        double X(int i) => xRange.Lo + (xRange.Hi - xRange.Lo) * i / n;
        double Y(int j) => yRange.Lo + (yRange.Hi - yRange.Lo) * j / n;
        double Z(int k) => zRange.Lo + (zRange.Hi - zRange.Lo) * k / n;
        var values = new double[stride * stride * stride];
        var nonFinite = 0;
        for (var k = 0; k <= n; k++)
            for (var j = 0; j <= n; j++)
                for (var i = 0; i <= n; i++)
                {
                    var value = f(X(i), Y(j), Z(k));
                    if (!double.IsFinite(value)) { nonFinite++; value = double.NaN; }
                    values[(k * stride + j) * stride + i] = value;
                }
        bool Positive(int index) => values[index] >= 0;
        var vertexOf = new Dictionary<(int, int), int>();
        var vertices = new List<Graph3DMeshVertex>();
        (double, double, double) Position(int index) { var i = index % stride; var j = index / stride % stride; var k = index / (stride * stride); return (X(i), Y(j), Z(k)); }
        int Vertex(int a, int b)
        {
            var key = a < b ? (a, b) : (b, a);
            if (vertexOf.TryGetValue(key, out var existing)) return existing;
            var (ax, ay, az) = Position(key.Item1); var (bx, by, bz) = Position(key.Item2);
            double fa = values[key.Item1], lo = 0, hi = 1;
            var aPositive = fa >= 0;
            for (var step = 0; step < 40; step++)
            {
                var mid = (lo + hi) / 2;
                var fm = f(ax + (bx - ax) * mid, ay + (by - ay) * mid, az + (bz - az) * mid);
                if (!double.IsFinite(fm)) break;
                if (fm >= 0 == aPositive) lo = mid; else hi = mid;
            }
            var t = (lo + hi) / 2;
            vertices.Add(new(new(ax + (bx - ax) * t, ay + (by - ay) * t, az + (bz - az) * t)));
            vertexOf[key] = vertices.Count - 1;
            return vertices.Count - 1;
        }
        var triangles = new List<(int A, int B, int C)>();
        var corners = new int[8];
        for (var k = 0; k < n; k++)
            for (var j = 0; j < n; j++)
                for (var i = 0; i < n; i++)
                {
                    var skip = false;
                    for (var c = 0; c < 8; c++)
                    {
                        corners[c] = ((k + Corner[c].Z) * stride + j + Corner[c].Y) * stride + i + Corner[c].X;
                        if (double.IsNaN(values[corners[c]])) skip = true;
                    }
                    if (skip) continue;
                    foreach (var tet in Tetrahedra)
                    {
                        var inside = tet.Where(c => Positive(corners[c])).Select(c => corners[c]).ToArray();
                        var outside = tet.Where(c => !Positive(corners[c])).Select(c => corners[c]).ToArray();
                        if (inside.Length == 0 || outside.Length == 0) continue;
                        if (inside.Length == 1 || outside.Length == 1)
                        {
                            var (lone, rest) = inside.Length == 1 ? (inside[0], outside) : (outside[0], inside);
                            triangles.Add((Vertex(lone, rest[0]), Vertex(lone, rest[1]), Vertex(lone, rest[2])));
                        }
                        else
                        {
                            var p = Vertex(inside[0], outside[0]); var q = Vertex(inside[0], outside[1]);
                            var r = Vertex(inside[1], outside[1]); var s = Vertex(inside[1], outside[0]);
                            triangles.Add((p, q, r));
                            triangles.Add((p, r, s));
                        }
                    }
                }
        // Combinatorics: edges by vertex pair, components by union-find over shared vertices.
        var edgeUse = new Dictionary<(int, int), int>();
        void Use(int a, int b) { var key = a < b ? (a, b) : (b, a); edgeUse[key] = edgeUse.GetValueOrDefault(key) + 1; }
        var parent = Enumerable.Range(0, vertices.Count).ToArray();
        int Find(int a) { while (parent[a] != a) { parent[a] = parent[parent[a]]; a = parent[a]; } return a; }
        foreach (var (a, b, c) in triangles)
        {
            Use(a, b); Use(b, c); Use(c, a);
            parent[Find(a)] = Find(b); parent[Find(b)] = Find(c);
        }
        var used = triangles.SelectMany(static t => new[] { t.A, t.B, t.C }).Distinct().ToList();
        var components = used.Select(Find).Distinct().Count();
        var boundary = edgeUse.Count(static e => e.Value == 1);
        var nonManifold = edgeUse.Count(static e => e.Value > 2);
        var diagnostics = new List<GraphDiagnostic>();
        if (boundary > 0) diagnostics.Add(new(GraphDiagnosticKind.InsufficientConfidence, "surface-meets-box", $"The surface reaches the edge of the box along {boundary} mesh edges, so it is cut open there."));
        if (nonFinite > 0) diagnostics.Add(new(GraphDiagnosticKind.EvaluationFailure, "non-finite", $"{nonFinite} grid corners are not finite; their cubes are left out."));
        var mesh = new Graph3DMesh(vertices, triangles, [], diagnostics, 0);
        var euler = used.Count - edgeUse.Count + triangles.Count;
        return new(mesh, used.Count, edgeUse.Count, triangles.Count, boundary, nonManifold, components, euler, nonFinite);
    }
}
