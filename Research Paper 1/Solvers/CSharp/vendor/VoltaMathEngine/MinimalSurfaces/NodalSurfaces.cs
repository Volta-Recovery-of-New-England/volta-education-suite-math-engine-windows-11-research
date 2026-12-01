namespace VoltaMathEngine.MinimalSurfaces;

/// <summary>The nodal (first Fourier mode) approximations of the Schwarz P, Schwarz D and gyroid surfaces on the cell [0, 2π)³.</summary>
internal enum NodalKind { SchwarzP, SchwarzD, Gyroid }

/// <summary>
/// Marching tetrahedra on a periodic N³ grid, every cube split into the six Kuhn tetrahedra around its main diagonal, with linear interpolation of the
/// crossing points. The area of the level set f = t and the volume of {f &lt; t} are summed tetrahedron by tetrahedron: a triangle where one vertex
/// is on its own side, a quadrilateral (area ½|d₁ × d₂|) where two are, and the volumes from the cut corner or the three-tetrahedron split.
/// </summary>
internal static class NodalSurfaces
{
    internal static string Formula(NodalKind kind) => kind switch
    {
        NodalKind.SchwarzP => "cos x + cos y + cos z",
        NodalKind.SchwarzD => "sin x sin y sin z + sin x cos y cos z + cos x sin y cos z + cos x cos y sin z",
        _ => "sin x cos y + sin y cos z + sin z cos x",
    };

    internal static string Title(NodalKind kind) => kind switch { NodalKind.SchwarzP => "Schwarz P", NodalKind.SchwarzD => "Schwarz D", _ => "gyroid" };

    internal static double Value(NodalKind kind, double x, double y, double z)
    {
        switch (kind)
        {
            case NodalKind.SchwarzP: return Math.Cos(x) + Math.Cos(y) + Math.Cos(z);
            case NodalKind.SchwarzD:
                double sx = Math.Sin(x), sy = Math.Sin(y), sz = Math.Sin(z), cx = Math.Cos(x), cy = Math.Cos(y), cz = Math.Cos(z);
                return sx * sy * sz + sx * cy * cz + cx * sy * cz + cx * cy * sz;
            default: return Math.Sin(x) * Math.Cos(y) + Math.Sin(y) * Math.Cos(z) + Math.Sin(z) * Math.Cos(x);
        }
    }

    internal static double[] Gradient(NodalKind kind, double x, double y, double z)
    {
        double sx = Math.Sin(x), sy = Math.Sin(y), sz = Math.Sin(z), cx = Math.Cos(x), cy = Math.Cos(y), cz = Math.Cos(z);
        return kind switch
        {
            NodalKind.SchwarzP => [-sx, -sy, -sz],
            NodalKind.SchwarzD => [cx * sy * sz + cx * cy * cz - sx * sy * cz - sx * cy * sz, sx * cy * sz - sx * sy * cz + cx * cy * cz - cx * sy * sz, sx * sy * cz - sx * cy * sz - cx * sy * sz + cx * cy * cz],
            _ => [cx * cy - sz * sx, -sx * sy + cy * cz, -sy * sz + cz * cx],
        };
    }

    /// <summary>
    /// The coarea estimate of the area of f = t: ∫ δ_ε(f − t) |∇f| dV over the cell with the Gaussian δ_ε(s) = e^(−s²/2ε²)/(ε√(2π)), summed over the
    /// vertices of the periodic n³ grid with the analytic gradient, for each ε given. The smoothed integral equals the area of the nearby level sets
    /// averaged with weight δ_ε, so it differs from the area at t by a multiple of ε² to leading order. No mesh is involved.
    /// </summary>
    internal static double[] CoareaAreas(NodalKind kind, double t, int n, params double[] widths)
    {
        var h = 2 * Math.PI / n;
        var sin = new double[n];
        var cos = new double[n];
        for (var i = 0; i < n; i++) { sin[i] = Math.Sin(i * h); cos[i] = Math.Cos(i * h); }
        var inverse = widths.Select(e => 1 / (e * Math.Sqrt(2 * Math.PI))).ToArray();
        var halfInverseSquare = widths.Select(e => 1 / (2 * e * e)).ToArray();
        var sums = new double[n, widths.Length];
        Parallel.For(0, n, i =>
        {
            double sx = sin[i], cx = cos[i];
            var local = new double[widths.Length];
            for (var j = 0; j < n; j++)
            {
                double sy = sin[j], cy = cos[j];
                for (var k = 0; k < n; k++)
                {
                    double sz = sin[k], cz = cos[k], f, gx, gy, gz;
                    switch (kind)
                    {
                        case NodalKind.SchwarzP:
                            f = cx + cy + cz; gx = -sx; gy = -sy; gz = -sz;
                            break;
                        case NodalKind.SchwarzD:
                            f = sx * sy * sz + sx * cy * cz + cx * sy * cz + cx * cy * sz;
                            gx = cx * sy * sz + cx * cy * cz - sx * sy * cz - sx * cy * sz;
                            gy = sx * cy * sz - sx * sy * cz + cx * cy * cz - cx * sy * sz;
                            gz = sx * sy * cz - sx * cy * sz - cx * sy * sz + cx * cy * cz;
                            break;
                        default:
                            f = sx * cy + sy * cz + sz * cx;
                            gx = cx * cy - sz * sx; gy = -sx * sy + cy * cz; gz = -sy * sz + cz * cx;
                            break;
                    }
                    var s = f - t;
                    var gradient = Math.Sqrt(gx * gx + gy * gy + gz * gz);
                    for (var w = 0; w < local.Length; w++) local[w] += inverse[w] * Math.Exp(-s * s * halfInverseSquare[w]) * gradient;
                }
            }
            for (var w = 0; w < local.Length; w++) sums[i, w] = local[w];
        });
        var volume = h * h * h;
        return [.. Enumerable.Range(0, widths.Length).Select(w => Enumerable.Range(0, n).Sum(i => sums[i, w]) * volume)];
    }

    /// <summary>The vertex offsets of the six Kuhn tetrahedra: (0,0,0), then one axis at a time in each order, ending at (1,1,1).</summary>
    internal static readonly int[][][] Kuhn = BuildKuhn();

    private static int[][][] BuildKuhn()
    {
        int[][] orders = [[0, 1, 2], [0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]];
        return [.. orders.Select(order =>
        {
            var vertices = new int[4][];
            var c = new int[3];
            vertices[0] = [.. c];
            for (var k = 0; k < 3; k++) { c[order[k]] = 1; vertices[k + 1] = [.. c]; }
            return vertices;
        })];
    }

    /// <summary>Area of the level set and volume fraction of {f &lt; t} in one cell, and the smallest and largest vertex values.</summary>
    /// <summary>
    /// When <paramref name="triangles"/> is given, each triangle is added with the grid edge of each of its corners, as a key that is the same for every
    /// tetrahedron sharing that edge of the periodic grid; the keys identify the mesh vertices exactly, whatever the rounding of the cut points.
    /// </summary>
    internal static (double Area, double VolumeFraction, double Min, double Max) Measure(NodalKind kind, int n, double t, List<(double[][] Points, long[] Edges)>? triangles = null)
    {
        var h = 2 * Math.PI / n;
        var values = new double[n, n, n];
        Parallel.For(0, n, i => { for (var j = 0; j < n; j++) for (var k = 0; k < n; k++) values[i, j, k] = Value(kind, i * h, j * h, k * h) - t; });
        double min = double.MaxValue, max = double.MinValue;
        foreach (var v in values) { min = Math.Min(min, v); max = Math.Max(max, v); }
        var areas = new double[n];
        var volumes = new double[n];
        var collected = triangles is null ? null : new List<(double[][], long[])>[n];
        var vertices = (long)n * n * n;
        Parallel.For(0, n, i =>
        {
            double area = 0, volume = 0;
            var local = collected is null ? null : collected[i] = [];
            var p = new double[4][];
            var f = new double[4];
            var ids = new long[4];
            for (var j = 0; j < n; j++)
                for (var k = 0; k < n; k++)
                    foreach (var tet in Kuhn)
                    {
                        for (var m = 0; m < 4; m++)
                        {
                            var o = tet[m];
                            p[m] = [(i + o[0]) * h, (j + o[1]) * h, (k + o[2]) * h];
                            int a = (i + o[0]) % n, b = (j + o[1]) % n, c = (k + o[2]) % n;
                            f[m] = values[a, b, c];
                            ids[m] = ((long)a * n + b) * n + c;
                        }
                        Tetrahedron(p, f, ids, vertices, h * h * h / 6, ref area, ref volume, local);
                    }
            areas[i] = area; volumes[i] = volume;
        });
        if (triangles is not null && collected is not null) foreach (var list in collected) triangles.AddRange(list);
        var cell = Math.Pow(2 * Math.PI, 3);
        return (areas.Sum(), volumes.Sum() / cell, min + t, max + t);
    }

    private static double[] Cut(double[] a, double[] b, double fa, double fb)
    {
        var lambda = fa / (fa - fb);
        return [a[0] + lambda * (b[0] - a[0]), a[1] + lambda * (b[1] - a[1]), a[2] + lambda * (b[2] - a[2])];
    }

    private static double[] Sub(double[] a, double[] b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];

    /// <summary>The gradient of the linear interpolant of the four values on a Kuhn tetrahedron, whose consecutive vertices differ along one axis.</summary>
    private static double[] LinearGradient(double[][] p, double[] f)
    {
        var g = new double[3];
        for (var m = 0; m < 3; m++)
            for (var axis = 0; axis < 3; axis++)
            {
                var step = p[m + 1][axis] - p[m][axis];
                if (step != 0) g[axis] = (f[m + 1] - f[m]) / step;
            }
        return g;
    }

    private static double Norm(double[] a) => Math.Sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]);

    private static double TetVolume(double[] a, double[] b, double[] c, double[] d)
        => Math.Abs(MinimalSurfaceOperations.Dot(Sub(b, a), MinimalSurfaceOperations.Cross(Sub(c, a), Sub(d, a)))) / 6;

    private static long Edge(long[] ids, long count, int a, int b) => Math.Min(ids[a], ids[b]) * count + Math.Max(ids[a], ids[b]);

    private static void Tetrahedron(double[][] p, double[] f, long[] ids, long count, double fullVolume, ref double area, ref double volume, List<(double[][], long[])>? triangles)
    {
        var negatives = 0;
        for (var m = 0; m < 4; m++) if (f[m] < 0) negatives++;
        if (negatives == 0) return;
        if (negatives == 4) { volume += fullVolume; return; }
        if (negatives is 1 or 3)
        {
            var lone = -1;
            for (var m = 0; m < 4; m++) if (f[m] < 0 == (negatives == 1)) { lone = m; break; }
            var cut = new double[3][];
            var keys = new long[3];
            var corner = fullVolume;
            var c = 0;
            for (var m = 0; m < 4; m++)
            {
                if (m == lone) continue;
                corner *= f[lone] / (f[lone] - f[m]);
                keys[c] = Edge(ids, count, lone, m);
                cut[c++] = Cut(p[lone], p[m], f[lone], f[m]);
            }
            area += 0.5 * Norm(MinimalSurfaceOperations.Cross(Sub(cut[1], cut[0]), Sub(cut[2], cut[0])));
            volume += negatives == 1 ? corner : fullVolume - corner;
            if (triangles is not null)
            {
                // Oriented along the gradient of the linear interpolant of the grid values, toward the positive side.
                var toward = LinearGradient(p, f);
                if (MinimalSurfaceOperations.Dot(MinimalSurfaceOperations.Cross(Sub(cut[1], cut[0]), Sub(cut[2], cut[0])), toward) < 0)
                {
                    (cut[1], cut[2]) = (cut[2], cut[1]);
                    (keys[1], keys[2]) = (keys[2], keys[1]);
                }
                triangles.Add((cut, keys));
            }
            return;
        }
        int a = -1, b = -1, cc = -1, d = -1;
        for (var m = 0; m < 4; m++)
        {
            if (f[m] < 0) { if (a < 0) a = m; else b = m; }
            else { if (cc < 0) cc = m; else d = m; }
        }
        var pac = Cut(p[a], p[cc], f[a], f[cc]);
        var pad = Cut(p[a], p[d], f[a], f[d]);
        var pbc = Cut(p[b], p[cc], f[b], f[cc]);
        var pbd = Cut(p[b], p[d], f[b], f[d]);
        area += 0.5 * Norm(MinimalSurfaceOperations.Cross(Sub(pbd, pac), Sub(pbc, pad)));
        volume += TetVolume(p[a], p[b], pbc, pbd) + TetVolume(p[a], pac, pbc, pbd) + TetVolume(p[a], pac, pbd, pad);
        if (triangles is not null)
        {
            long kac = Edge(ids, count, a, cc), kad = Edge(ids, count, a, d), kbc = Edge(ids, count, b, cc), kbd = Edge(ids, count, b, d);
            // The quadrilateral pac, pbc, pbd, pad is planar; both halves are oriented toward the positive vertices c and d.
            var toward = LinearGradient(p, f);
            // The quadrilateral's own normal, from its diagonals, stays well defined when one half is degenerate.
            if (MinimalSurfaceOperations.Dot(MinimalSurfaceOperations.Cross(Sub(pbd, pac), Sub(pad, pbc)), toward) >= 0)
            {
                triangles.Add(([pac, pbc, pbd], [kac, kbc, kbd]));
                triangles.Add(([pac, pbd, pad], [kac, kbd, kad]));
            }
            else
            {
                triangles.Add(([pac, pbd, pbc], [kac, kbd, kbc]));
                triangles.Add(([pac, pad, pbd], [kac, kad, kbd]));
            }
        }
    }
}
