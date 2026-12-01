using System.Numerics;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.MinimalSurfaces;

/// <summary>
/// A triangle mesh of a surface with the exact unit normal at each triangle's parameter centroid. When <see cref="Shared"/> is given (the nodal frame),
/// drawn points that are one surface vertex share an index, and the check compares the area-weighted vertex normal of the mesh with the exact normal at
/// that vertex, <see cref="ExactVertexNormals"/>, instead of each triangle's own normal.
/// </summary>
internal sealed record SurfaceMesh(
    string Title,
    List<double[]> Points,
    List<(int A, int B, int C)> Triangles,
    List<double[]> ExactNormals,
    bool Oriented,
    int? ExpectedEuler,
    double? ReferenceArea,
    string ReferenceText,
    int? KnownEuler = null,
    int[]? Shared = null,
    List<double[]>? ExactVertexNormals = null)
{
    internal double Area()
    {
        double total = 0;
        foreach (var (a, b, c) in Triangles) total += 0.5 * Length(TriangleCross(a, b, c));
        return total;
    }

    internal double[] TriangleCross(int a, int b, int c)
        => MinimalSurfaceOperations.Cross(Sub(Points[b], Points[a]), Sub(Points[c], Points[a]));

    /// <summary>The smallest agreement between triangle normals and exact normals: signed after fixing the overall orientation, or unsigned.</summary>
    internal double NormalAgreement()
    {
        if (Shared is not null && ExactVertexNormals is not null) return VertexNormalAgreement(Shared, ExactVertexNormals);
        var dots = new double[Triangles.Count];
        double sum = 0;
        for (var k = 0; k < Triangles.Count; k++)
        {
            var (a, b, c) = Triangles[k];
            var n = TriangleCross(a, b, c);
            var length = Length(n);
            dots[k] = length == 0 ? double.NaN : MinimalSurfaceOperations.Dot(n, ExactNormals[k]) / length;
            if (!double.IsNaN(dots[k])) sum += dots[k];
        }
        var sign = sum < 0 ? -1 : 1;
        var minimum = 1.0;
        foreach (var d in dots) if (!double.IsNaN(d)) minimum = Math.Min(minimum, Oriented ? sign * d : Math.Abs(d));
        return minimum;
    }

    /// <summary>
    /// The smallest agreement between the mesh's vertex normals (the sum of the incident triangles' normals weighted by area, so built from the mesh
    /// geometry alone) and the exact unit normals at the vertices, signed after fixing the overall orientation.
    /// </summary>
    private double VertexNormalAgreement(int[] shared, List<double[]> exact)
    {
        var sums = new double[exact.Count][];
        for (var k = 0; k < Triangles.Count; k++)
        {
            var (a, b, c) = Triangles[k];
            var n = TriangleCross(a, b, c);
            foreach (var v in new[] { shared[a], shared[b], shared[c] })
            {
                var s = sums[v] ??= new double[3];
                s[0] += n[0]; s[1] += n[1]; s[2] += n[2];
            }
        }
        var dots = new List<double>();
        for (var v = 0; v < sums.Length; v++)
        {
            if (sums[v] is not { } s || Length(s) == 0) continue;
            dots.Add(MinimalSurfaceOperations.Dot(s, exact[v]) / Length(s));
        }
        var sign = dots.Sum() < 0 ? -1 : 1;
        return dots.Count == 0 ? double.NaN : dots.Min(d => Oriented ? sign * d : Math.Abs(d));
    }

    /// <summary>V − E + F of the triangulation, counting each undirected edge once.</summary>
    internal int Euler()
    {
        if (KnownEuler is { } known) return known;
        var edges = new HashSet<(int, int)>();
        var used = new HashSet<int>();
        foreach (var (a, b, c) in Triangles)
        {
            used.Add(a); used.Add(b); used.Add(c);
            edges.Add((Math.Min(a, b), Math.Max(a, b)));
            edges.Add((Math.Min(b, c), Math.Max(b, c)));
            edges.Add((Math.Min(a, c), Math.Max(a, c)));
        }
        return used.Count - edges.Count + Triangles.Count;
    }

    internal double[] Box()
    {
        double[] lo = [double.MaxValue, double.MaxValue, double.MaxValue], hi = [double.MinValue, double.MinValue, double.MinValue];
        foreach (var p in Points) for (var i = 0; i < 3; i++) { lo[i] = Math.Min(lo[i], p[i]); hi[i] = Math.Max(hi[i], p[i]); }
        return [lo[0], hi[0], lo[1], hi[1], lo[2], hi[2]];
    }

    private static double[] Sub(double[] a, double[] b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    private static double Length(double[] a) => Math.Sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]);

    /// <summary>
    /// A polar grid r = r₁ + (r₂ − r₁)i/n, θ = 2πj/m with two triangles per cell; a centre fan when r₁ = 0; closed in θ when <paramref name="wrap"/>,
    /// otherwise a strip whose last column is a separate copy of θ = 2π.
    /// </summary>
    internal static (List<double[]> Points, List<(int, int, int)> Triangles, List<double[]> Normals) Polar(
        double r1, double r2, int n, int m, bool wrap, Func<int, int, double[]> position, Func<double, double, double[]> normal)
    {
        var points = new List<double[]>();
        var triangles = new List<(int, int, int)>();
        var normals = new List<double[]>();
        var columns = wrap ? m : m + 1;
        var fan = r1 == 0;
        int Index(int i, int j) => fan ? (i == 0 ? 0 : 1 + (i - 1) * columns + j % columns) : i * columns + j % columns;
        if (fan) points.Add(position(0, 0));
        for (var i = fan ? 1 : 0; i <= n; i++) for (var j = 0; j < columns; j++) points.Add(position(i, j));
        double R(int i) => r1 + (r2 - r1) * i / n;
        double T(int j) => 2 * Math.PI * j / m;
        for (var i = 0; i < n; i++)
            for (var j = 0; j < m; j++)
            {
                int j1 = wrap ? (j + 1) % m : j + 1;
                double rc = (R(i) + R(i + 1)) / 2, tc = (T(j) + T(j + 1)) / 2;
                if (fan && i == 0)
                {
                    triangles.Add((0, Index(1, j), Index(1, j1)));
                    normals.Add(normal((2 * R(1)) / 3, tc));
                    continue;
                }
                triangles.Add((Index(i, j), Index(i + 1, j), Index(i + 1, j1)));
                normals.Add(normal(rc, tc));
                triangles.Add((Index(i, j), Index(i + 1, j1), Index(i, j1)));
                normals.Add(normal(rc, tc));
            }
        return (points, triangles, normals);
    }
}

internal static partial class MinimalSurfaceOperations
{
    internal const int MaximumMeshRings = 512;

    /// <summary>Builds the mesh a minmesh call asks for, or throws the refusal.</summary>
    internal static SurfaceMesh BuildMesh(FunctionExpression call)
    {
        if (call.Arguments.Any(a => Name(a) is "animate" or "animation" or "morph" or "play"))
            throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.Animation, "Animated meshes (a morph through the associate family or a moving parameter) are not produced; minmesh draws one static surface.");
        var head = Name(call.Arguments[0]);
        switch (head)
        {
            case "tpms":
            {
                if (call.Arguments.Length is not (2 or 3)) throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.InvalidArgument, "Use minmesh(tpms, P) or minmesh(tpms, P, n) with P, D or G and a grid size n.");
                var kind = ReadNodal(call.Arguments[1]);
                var n = call.Arguments.Length == 3 ? Integer(call.Arguments[2], "grid size n", 4, MaximumTpmsGrid) : DefaultNodalGrid(kind);
                return NodalMesh(kind, n);
            }
            case "delaunay":
            {
                if (call.Arguments.Length != 4) throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.InvalidArgument, "Use minmesh(delaunay, H, c, n).");
                var h = Real(call.Arguments[1], "mean curvature H");
                var c = Real(call.Arguments[2], "first integral c");
                var n = Integer(call.Arguments[3], "profile count n", 2, int.MaxValue);
                Cap(n);
                return DelaunayMesh(h, c, n);
            }
        }
        if (head is not null && ClassicalCatalog.Find(head) is { } surface)
        {
            if (call.Arguments.Length != 4) throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.InvalidArgument, $"Use minmesh({head}, r1, r2, n).");
            var (r1, r2, n) = Annulus(call, 1);
            return WeierstrassMesh(surface.Name, surface.Data, r1, r2, n, surface);
        }
        if (head is not null && ClassicalCatalog.Unverified.Contains(head))
            throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.DataUnverified, $"The Weierstrass data of {head} are not offered, so it cannot be meshed.");
        if (call.Arguments.Length != 5)
            throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.InvalidArgument, "Use minmesh(g, f, r1, r2, n), minmesh(catenoid, r1, r2, n), minmesh(tpms, P, n) or minmesh(delaunay, H, c, n).");
        var g = QExpression.Parse(call.Arguments[0], "z", "Gauss map g");
        var f = QExpression.Parse(call.Arguments[1], "z", "height differential f");
        var (a, b, rings) = Annulus(call, 2);
        return WeierstrassMesh("the given data", new WeierstrassData(g, f), a, b, rings, null);
    }

    private static void Cap(int n)
    {
        if (n > MaximumMeshRings)
            throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.MeshCapExceeded, $"n = {n} asks for {n} × {2 * n} cells; at most {MaximumMeshRings} × {2 * MaximumMeshRings} are built.");
    }

    private static (double R1, double R2, int N) Annulus(FunctionExpression call, int start)
    {
        var r1 = Real(call.Arguments[start], "inner radius r1");
        var r2 = Real(call.Arguments[start + 1], "outer radius r2");
        if (r1 < 0 || r2 <= r1) throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.InvalidArgument, "The radii must satisfy 0 ≤ r1 < r2.");
        var n = Integer(call.Arguments[start + 2], "ring count n", 2, int.MaxValue);
        Cap(n);
        return (r1, r2, n);
    }

    private static SurfaceMesh WeierstrassMesh(string title, WeierstrassData data, double r1, double r2, int n, ClassicalSurface? surface)
    {
        var m = 2 * n;
        var inner = r1 * Math.Cos(Math.PI / m);
        foreach (var (pole, _) in data.Poles())
            if (pole.Magnitude <= r2 * (1 + 1e-12) && pole.Magnitude >= inner * (1 - 1e-12))
                throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.DomainContainsEnd, $"The pole {G(pole)} of Φ (an end of the surface) lies in the annulus {G(r1)} ≤ |z| ≤ {G(r2)}, where the surface is not defined.");
        var branch = data.BranchLocus;
        if (branch.Degree >= 1)
            foreach (var point in branch.Roots())
                if (point.Magnitude <= r2 * (1 + 1e-12) && point.Magnitude >= inner * (1 - 1e-12))
                    throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.DomainContainsBranchPoint, $"Φ vanishes at {G(point)} in the annulus, a branch point where the surface is not immersed and the normal is undefined.");
        double R(int i) => r1 + (r2 - r1) * i / n;
        double T(int j) => 2 * Math.PI * j / m;
        // The real period of Φ around the origin decides whether the annulus closes up.
        double[] loop = [0, 0, 0];
        for (var j = 0; j < m; j++)
        {
            var (piece, _, _) = data.Integrate(Complex.FromPolarCoordinates(r1 > 0 ? r1 : R(1), T(j)), Complex.FromPolarCoordinates(r1 > 0 ? r1 : R(1), T(j + 1)));
            for (var k = 0; k < 3; k++) loop[k] += piece[k].Real;
        }
        var wrap = loop.Max(Math.Abs) <= 1e-9 * Math.Max(1, r2);
        double[][,] grid = [new double[n + 1, m + 1], new double[n + 1, m + 1], new double[n + 1, m + 1]];
        if (surface is not null)
        {
            var helicoid = surface.Name == "helicoid";
            Complex Chart(int i, int j) => helicoid ? new Complex(Math.Log(R(i)), T(j)) : Complex.FromPolarCoordinates(R(i), T(j));
            var baseChart = helicoid ? Complex.Zero : surface.Base;
            var at0 = surface.ClosedForm(baseChart);
            Parallel.For(0, n + 1, i =>
            {
                for (var j = 0; j <= m; j++)
                {
                    var x = surface.ClosedForm(Chart(i, j));
                    for (var k = 0; k < 3; k++) grid[k][i, j] = (x[k] - at0[k]).Real;
                }
            });
        }
        else
        {
            // Cumulative path integrals: around the inner circle first, then out along each ray.
            var first = r1 > 0 ? 0 : 1;
            for (var j = 0; j < m; j++)
            {
                var (piece, _, _) = data.Integrate(Complex.FromPolarCoordinates(R(first), T(j)), Complex.FromPolarCoordinates(R(first), T(j + 1)));
                for (var k = 0; k < 3; k++) grid[k][first, j + 1] = grid[k][first, j] + piece[k].Real;
            }
            if (first == 1)
            {
                var (toCentre, _, _) = data.Integrate(R(1), Complex.Zero);
                for (var k = 0; k < 3; k++) grid[k][0, 0] = toCentre[k].Real;
            }
            Parallel.For(0, m + 1, j =>
            {
                for (var i = first; i < n; i++)
                {
                    var (piece, _, _) = data.Integrate(Complex.FromPolarCoordinates(R(i), T(j)), Complex.FromPolarCoordinates(R(i + 1), T(j)));
                    for (var k = 0; k < 3; k++) grid[k][i + 1, j] = grid[k][i, j] + piece[k].Real;
                }
            });
        }
        var (points, triangles, normals) = SurfaceMesh.Polar(r1, r2, n, m, wrap,
            (i, j) => [grid[0][i, j], grid[1][i, j], grid[2][i, j]],
            (r, t) => WeierstrassData.Normal(data.GaussAt(Complex.FromPolarCoordinates(r, t))));
        var area = AnnulusArea(data, r1, r2);
        var expected = wrap && r1 > 0 ? 0 : 1;
        return new SurfaceMesh($"minimal surface from {title} over {G(r1)} ≤ |z| ≤ {G(r2)}{(wrap ? "" : ", cut open along θ = 0 because Φ has a real period around 0")}",
            points, triangles, normals, true, expected, area, "∫∫ ¼(|g| + 1/|g|)²|f|² du dv by Gauss–Legendre in r and the trapezoid rule in θ");
    }

    private static double AnnulusArea(WeierstrassData data, double r1, double r2)
    {
        double previous = double.NaN;
        for (int panels = 8, angles = 128; panels <= 256; panels *= 2, angles *= 2)
        {
            var value = Quadrature.Integrate(r =>
            {
                double ring = 0;
                for (var j = 0; j < angles; j++) ring += data.AreaDensity(Complex.FromPolarCoordinates(r, 2 * Math.PI * (j + 0.5) / angles));
                return r * ring * 2 * Math.PI / angles;
            }, r1, r2, panels, 16);
            if (!double.IsNaN(previous) && Math.Abs(value - previous) <= 1e-10 * Math.Abs(value)) return value;
            previous = value;
        }
        return previous;
    }

    /// <summary>
    /// The grid used when none is given: the linear interpolant's normals err by O(h) times the curvature of f over |∇f|, which is largest for D, so each
    /// surface gets the coarsest power-of-two-or-half grid whose vertex normals are within the 0.99 agreement (P 32, gyroid 48, D 64).
    /// </summary>
    internal static int DefaultNodalGrid(NodalKind kind) => kind switch { NodalKind.SchwarzP => 32, NodalKind.Gyroid => 48, _ => 64 };

    private static SurfaceMesh NodalMesh(NodalKind kind, int n)
    {
        var raw = new List<(double[][] Points, long[] Edges)>();
        var measured = NodalSurfaces.Measure(kind, n, 0, raw);
        var h = 2 * Math.PI / n;
        // Mesh vertices are the grid edges that are cut, so the identification across the periodic cell is exact; this gives the Euler characteristic
        // of the surface in the 3-torus. The drawn mesh keeps each triangle's own coordinates so triangles across the cell boundary are not stretched.
        var keys = new Dictionary<long, int>();
        int Key(long edge) { if (!keys.TryGetValue(edge, out var index)) { index = keys.Count; keys[edge] = index; } return index; }
        // For the vertex normals, points are one vertex when they are one point of the torus. Where a grid value is zero to rounding, every edge at
        // that grid point is cut at the point itself, so several edge keys share a position and each holds only part of the vertex's star.
        var places = new Dictionary<(long, long, long), int>();
        var vertexNormals = new List<double[]>();
        var bins = (long)n * 1_000_000;
        long Bin(double x) { var q = (long)Math.Round(x / h * 1_000_000); return ((q % bins) + bins) % bins; }
        int Place(double[] at)
        {
            var key = (Bin(at[0]), Bin(at[1]), Bin(at[2]));
            if (!places.TryGetValue(key, out var index))
            {
                index = places.Count; places[key] = index;
                var g = NodalSurfaces.Gradient(kind, at[0], at[1], at[2]);
                var l = Math.Sqrt(Dot(g, g));
                vertexNormals.Add([g[0] / l, g[1] / l, g[2] / l]);
            }
            return index;
        }
        var points = new List<double[]>();
        var shared = new List<int>();
        var triangles = new List<(int, int, int)>();
        var normals = new List<double[]>();
        var edges = new HashSet<(int, int)>();
        foreach (var (t, cut) in raw)
        {
            var a = Key(cut[0]); var b = Key(cut[1]); var c = Key(cut[2]);
            edges.Add((Math.Min(a, b), Math.Max(a, b))); edges.Add((Math.Min(b, c), Math.Max(b, c))); edges.Add((Math.Min(a, c), Math.Max(a, c)));
            // A triangle cut at a grid value within rounding of the level has no reliable plane; it still counts for the topology but not the drawing.
            var cross = Cross(Sub3(t[1], t[0]), Sub3(t[2], t[0]));
            if (Math.Sqrt(Dot(cross, cross)) <= 1e-9 * h * h) continue;
            var first = points.Count;
            points.Add(t[0]); points.Add(t[1]); points.Add(t[2]);
            shared.Add(Place(t[0])); shared.Add(Place(t[1])); shared.Add(Place(t[2]));
            triangles.Add((first, first + 1, first + 2));
            var centroid = new double[3];
            for (var k = 0; k < 3; k++) centroid[k] = (t[0][k] + t[1][k] + t[2][k]) / 3;
            var gradient = NodalSurfaces.Gradient(kind, centroid[0], centroid[1], centroid[2]);
            var length = Math.Sqrt(Dot(gradient, gradient));
            normals.Add([gradient[0] / length, gradient[1] / length, gradient[2] / length]);
        }
        var faces = raw.Count;
        var used = keys.Count;
        return new SurfaceMesh($"nodal {NodalSurfaces.Title(kind)} surface {NodalSurfaces.Formula(kind)} = 0 on the cell [0, 2π]³, identified periodically for the Euler count; the expected V − E + F = 2 − 2g uses the genus g = 3 (P), 9 (D) and 5 (gyroid) of these surfaces in one cubic cell", points, triangles, normals, true,
            kind switch { NodalKind.SchwarzP => -4, NodalKind.SchwarzD => -16, _ => -8 }, measured.Area, "the marching-tetrahedra measure of the same grid", used - edges.Count + faces,
            [.. shared], vertexNormals);
    }

    private static SurfaceMesh DelaunayMesh(double h, double c, int n)
    {
        if (h <= 0) throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.InvalidArgument, "minmesh(delaunay, H, c, n) needs H > 0; for H = 0 use minmesh(catenoid, r1, r2, n).");
        var disc = 1 - 4 * h * c;
        if (disc < 0) throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.NoRealProfile, $"4Hc = {G(4 * h * c)} > 1, so there is no profile.");
        var m = 2 * n;
        Func<double, (double X, double R, double A)> profile;
        double length; int expected; double area; string title;
        if (c == 0)
        {
            length = Math.PI / h;
            profile = s => { var phi = s * h; return (-Math.Cos(phi) / h, Math.Sin(phi) / h, Math.PI / 2 - phi); };
            expected = 2; area = 4 * Math.PI / (h * h); title = $"sphere of radius {G(1 / h)}";
        }
        else if (disc == 0)
        {
            var r = 0.5 / h;
            length = 1 / h;
            profile = s => (s, r, 0);
            expected = 0; area = 2 * Math.PI * r * length; title = $"cylinder of radius {G(r)}, length {G(length)}";
        }
        else
        {
            var ode = DelaunayProfile.Integrate(h, c);
            if (!ode.Closed) throw new MinimalSurfaceRefusal(MinimalSurfaceCodes.IntegrationDrift, ode.Problem ?? "The profile did not close.");
            var samples = ode.Samples;
            length = samples[^1][0];
            profile = s => DelaunayProfile.Interpolate(samples, s);
            expected = 0; area = DelaunayProfile.QuadratureArea(h, c);
            title = $"{(c < 0 ? "nodoid" : "unduloid")} with H = {G(h)}, c = {G(c)}, one period";
        }
        var nodes = Enumerable.Range(0, n + 1).Select(i => profile(length * i / n)).ToArray();
        var points = new List<double[]>();
        var triangles = new List<(int, int, int)>();
        var normals = new List<double[]>();
        var sphere = c == 0;
        // Rows 0 and n of the sphere are the poles, one vertex each.
        var index = new int[n + 1, m];
        for (var i = 0; i <= n; i++)
        {
            if (sphere && (i == 0 || i == n)) { var p = points.Count; points.Add([nodes[i].X, 0, 0]); for (var j = 0; j < m; j++) index[i, j] = p; continue; }
            for (var j = 0; j < m; j++)
            {
                var t = 2 * Math.PI * j / m;
                index[i, j] = points.Count;
                points.Add([nodes[i].X, nodes[i].R * Math.Cos(t), nodes[i].R * Math.Sin(t)]);
            }
        }
        double[] Normal(double s, double t) { var (_, _, a) = profile(s); return [-Math.Sin(a), Math.Cos(a) * Math.Cos(t), Math.Cos(a) * Math.Sin(t)]; }
        for (var i = 0; i < n; i++)
            for (var j = 0; j < m; j++)
            {
                var j1 = (j + 1) % m;
                var sc = length * (i + 0.5) / n; var tc = 2 * Math.PI * (j + 0.5) / m;
                var (a, b, cc, d) = (index[i, j], index[i + 1, j], index[i + 1, j1], index[i, j1]);
                if (b != cc) { triangles.Add((a, b, cc)); normals.Add(Normal(sc, tc)); }
                if (a != d) { triangles.Add((a, cc, d)); normals.Add(Normal(sc, tc)); }
            }
        return new SurfaceMesh($"Delaunay surface: {title}", points, triangles, normals, true, expected, area,
            sphere || disc == 0 ? "the closed form" : "2π∫ r ds over one period by Gauss–Legendre");
    }

    private static SymbolicResult Mesh(FunctionExpression call)
    {
        var mesh = BuildMesh(call);
        var area = mesh.Area();
        var agreement = mesh.NormalAgreement();
        var euler = mesh.Euler();
        var box = mesh.Box();
        var notes = new List<string>();
        var normalsOk = agreement > 0.99;
        var which = mesh.Shared is null ? "triangle normal" : "area-weighted vertex normal";
        var eulerOk = mesh.ExpectedEuler is not { } e || e == euler;
        notes.Add(normalsOk && eulerOk
            ? $"{MinimalSurfaceCodes.MeshOk}: {mesh.Triangles.Count} triangles on {mesh.Points.Count} vertices; every {which} is within the 0.99 agreement of the exact normal and the Euler characteristic is as expected."
            : $"{mesh.Triangles.Count} triangles on {mesh.Points.Count} vertices.");
        if (!normalsOk)
            notes.Add($"{MinimalSurfaceCodes.NormalMismatch}: the smallest agreement of the {which}s with the exact normals is {G(agreement)}, below 0.99; refine n.");
        if (!eulerOk)
            notes.Add($"{MinimalSurfaceCodes.EulerUnexpected}: V − E + F = {euler}, but {mesh.ExpectedEuler} was expected.");
        notes.Add($"Surface: {mesh.Title}.");
        notes.Add(mesh.ReferenceArea is { } reference
            ? $"Mesh area {G(area)}; the surface area from {mesh.ReferenceText} is {G(reference)}, relative difference {G(Math.Abs(area - reference) / reference)}."
            : $"Mesh area {G(area)}.");
        notes.Add($"Normal agreement {(mesh.Shared is null ? "" : "of the area-weighted vertex normals, each triangle oriented toward the positive side of the sampled values, ")}{(mesh.Oriented ? "(oriented)" : "(up to sign)")}: smallest {G(agreement)}; V − E + F = {euler}{(mesh.ExpectedEuler is { } x ? $" (expected {x})" : " (no reference value)")}.");
        notes.Add($"Bounding box: x ∈ [{G(box[0])}, {G(box[1])}], y ∈ [{G(box[2])}, {G(box[3])}], z ∈ [{G(box[4])}, {G(box[5])}].");
        return Report(MeshName, Vector(Num(area), Num(euler), Num(agreement), Vector(box)), ApproximationStatus.Numerical, notes);
    }
}
