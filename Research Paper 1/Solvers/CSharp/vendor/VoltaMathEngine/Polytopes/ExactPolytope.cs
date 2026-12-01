using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Polytopes;

/// <summary>An inequality a·x ≤ b. For a rational polytope a and b are coprime integers.</summary>
internal sealed record Halfspace(Q5[] A, Q5 B)
{
    public override string ToString() => $"({ExactLinear.Key(A)})·x ≤ {B}";
}

/// <summary>
/// An exact convex polytope with both descriptions. Vertices are the extreme points in lexicographic order; facets are canonical inequalities
/// (primitive integer when rational), valid on the affine hull, which is given by its equations when the polytope is not full-dimensional.
/// Both conversions are exhaustive: a facet is a hyperplane through d affinely independent points with every point on one side, and a vertex is a
/// basic solution that satisfies every inequality. Each enumeration is capped at <see cref="SubsetCap"/> subsets.
/// </summary>
internal sealed class ExactPolytope
{
    internal const long SubsetCap = 3_000_000;

    private ExactPolytope(int ambient, int dimension, Q5[][] vertices, List<Halfspace> facets, List<Halfspace> equations, List<string> notes)
    {
        Ambient = ambient; Dimension = dimension; Vertices = vertices; Facets = facets; Equations = equations; Notes = notes;
        Incidence = facets.Select(f => Enumerable.Range(0, vertices.Length).Where(i => ExactLinear.Dot(f.A, vertices[i]) == f.B).ToArray()).ToArray();
    }

    public int Ambient { get; }
    public int Dimension { get; }
    public Q5[][] Vertices { get; }
    public List<Halfspace> Facets { get; }
    public List<Halfspace> Equations { get; }
    public List<string> Notes { get; }
    /// <summary>The vertex indices on each facet.</summary>
    public int[][] Incidence { get; }
    public bool IsFullDimensional => Dimension == Ambient;
    public bool IsRational => Vertices.All(v => v.All(x => x.IsRational));

    public bool Contains(IReadOnlyList<Q5> x)
        => Facets.All(f => ExactLinear.Dot(f.A, x) <= f.B) && Equations.All(e => ExactLinear.Dot(e.A, x) == e.B);

    public bool InInterior(IReadOnlyList<Q5> x)
        => IsFullDimensional && Facets.All(f => ExactLinear.Dot(f.A, x) < f.B);

    public Q5[] Centroid()
    {
        var c = new Q5[Ambient];
        for (var j = 0; j < Ambient; j++) { var s = Q5.Zero; foreach (var v in Vertices) s += v[j]; c[j] = s / Q5.Of(Vertices.Length); }
        return c;
    }

    // ---- V to H ---------------------------------------------------------------------------------------------------------------------------------

    public static ExactPolytope FromVertices(IReadOnlyList<Q5[]> input)
    {
        if (input.Count == 0) throw new PolytopeRefusal(PolytopeCodes.Empty, "No points were given.");
        var n = input[0].Length;
        if (input.Any(p => p.Length != n)) throw new PolytopeRefusal(PolytopeCodes.InvalidArgument, "Every point needs the same number of coordinates.");
        var notes = new List<string>();
        var points = new List<Q5[]>();
        var seen = new HashSet<string>();
        foreach (var p in input) if (seen.Add(ExactLinear.Key(p))) points.Add(p);

        // The affine hull: the pivot columns of the difference matrix are coordinates that project the hull injectively.
        var p0 = points[0];
        var diffs = points.Skip(1).Select(p => ExactLinear.Sub(p, p0)).ToList();
        var reduced = ExactLinear.Copy(diffs);
        var pivots = diffs.Count == 0 ? [] : ExactLinear.Reduce(reduced, n);
        var k = pivots.Count;
        var equations = new List<Halfspace>();
        foreach (var normal in ExactLinear.NullSpace(diffs, n))
        {
            var a = ExactLinear.Primitive(normal);
            equations.Add(new(a, ExactLinear.Dot(a, p0)));
        }
        var projected = points.Select(p => pivots.Select(c => p[c]).ToArray()).ToList();

        var facetsLow = new List<(Q5[] C, Q5 B)>();
        if (k == 1)
        {
            int lo = 0, hi = 0;
            for (var i = 1; i < projected.Count; i++) { if (projected[i][0] < projected[lo][0]) lo = i; if (projected[i][0] > projected[hi][0]) hi = i; }
            facetsLow.Add(([Q5.One], projected[hi][0]));
            facetsLow.Add(([-Q5.One], -projected[lo][0]));
        }
        else if (k >= 2)
        {
            var count = ExactLinear.Binomial(projected.Count, k);
            if (count > SubsetCap) throw new PolytopeRefusal(PolytopeCodes.SizeCapExceeded, $"Facet enumeration would examine {count} subsets of {k} points; the cap is {SubsetCap}.");
            var keys = new HashSet<string>();
            foreach (var subset in ExactLinear.Subsets(projected.Count, k))
            {
                var rows = subset.Select(i => projected[i].Append(Q5.One).ToArray()).ToList();
                var ns = ExactLinear.NullSpace(rows, k + 1);
                if (ns.Count != 1) continue;
                var c = ns[0][..k];
                var b = -ns[0][k];
                int pos = 0, neg = 0;
                foreach (var q in projected)
                {
                    var s = (ExactLinear.Dot(c, q) - b).Sign;
                    if (s > 0) pos++; else if (s < 0) neg++;
                    if (pos > 0 && neg > 0) break;
                }
                if (pos > 0 && neg > 0) continue;
                if (pos > 0) { c = c.Select(x => -x).ToArray(); b = -b; }
                var prim = ExactLinear.Primitive([.. c, b]);
                if (keys.Add(ExactLinear.Key(prim))) facetsLow.Add((prim[..k], prim[k]));
            }
        }

        // Vertices: points whose tight facet normals span the projected space.
        var vertices = new List<Q5[]>();
        for (var i = 0; i < points.Count; i++)
        {
            if (k == 0) { vertices.Add(points[i]); continue; }
            var tight = facetsLow.Where(f => ExactLinear.Dot(f.C, projected[i]) == f.B).Select(f => f.C).ToList();
            if (ExactLinear.Rank(tight, k) == k) vertices.Add(points[i]);
        }
        if (vertices.Count < points.Count) notes.Add($"{PolytopeCodes.NonextremeInputDropped}: {points.Count - vertices.Count} of {points.Count} points are not vertices.");
        if (k < n) notes.Add($"{PolytopeCodes.DegenerateDimension}:{k}: the points span a {k}-dimensional affine subspace of R^{n}.");
        vertices.Sort(ExactLinear.CompareLex);
        var facets = facetsLow.Select(f =>
        {
            var a = Enumerable.Repeat(Q5.Zero, n).ToArray();
            for (var j = 0; j < k; j++) a[pivots[j]] = f.C[j];
            return new Halfspace(a, f.B);
        }).OrderBy(f => ExactLinear.Key(f.A), StringComparer.Ordinal).ToList();
        return new ExactPolytope(n, k, [.. vertices], facets, equations, notes);
    }

    // ---- H to V ---------------------------------------------------------------------------------------------------------------------------------

    public static ExactPolytope FromInequalities(IReadOnlyList<Halfspace> rows)
    {
        if (rows.Count == 0) throw new PolytopeRefusal(PolytopeCodes.Unbounded, "No inequalities were given, so the solution set is all of space.");
        var n = rows[0].A.Length;
        if (rows.Any(r => r.A.Length != n)) throw new PolytopeRefusal(PolytopeCodes.InvalidArgument, "Every inequality needs the same number of coefficients.");
        if (!Feasible(rows)) throw new PolytopeRefusal(PolytopeCodes.Empty, "The inequalities have no common solution (Fourier–Motzkin elimination ends in 0 ≤ b with b < 0).");
        if (RecessionWitness(rows) is { } ray)
            throw new PolytopeRefusal(PolytopeCodes.Unbounded, $"The solution set contains the ray along ({ExactLinear.Key(ray)}), which satisfies every inequality with right side 0." +
                (rows.Count < n + 1 ? $" With {rows.Count} inequalities in R^{n} this was certain: a bounded set needs normals that positively span R^{n}, so at least {n + 1} of them." : ""));
        var vertices = BasicSolutions(rows.Select(r => r.A).ToList(), rows.Select(r => r.B).ToList(), rows);
        if (vertices.Count == 0) throw new PolytopeRefusal(PolytopeCodes.Empty, "The inequalities have no common solution.");
        var polytope = FromVertices(vertices);
        var redundant = rows.Count - polytope.Facets.Count - 2 * polytope.Equations.Count;
        if (polytope.IsFullDimensional && redundant > 0) polytope.Notes.Add($"{redundant} of the {rows.Count} inequalities are redundant or repeated and define no facet.");
        return polytope;
    }

    /// <summary>The points that solve n of the systems' equations uniquely and satisfy every inequality.</summary>
    private static List<Q5[]> BasicSolutions(List<Q5[]> a, List<Q5> b, IReadOnlyList<Halfspace> check)
    {
        var n = a[0].Length;
        var count = ExactLinear.Binomial(a.Count, n);
        if (count > SubsetCap) throw new PolytopeRefusal(PolytopeCodes.SizeCapExceeded, $"Vertex enumeration would examine {count} subsets of {n} inequalities; the cap is {SubsetCap}.");
        var keys = new HashSet<string>();
        var result = new List<Q5[]>();
        foreach (var subset in ExactLinear.Subsets(a.Count, n))
        {
            var x = ExactLinear.Solve(subset.Select(i => a[i]).ToList(), subset.Select(i => b[i]).ToList());
            if (x is null || !check.All(r => ExactLinear.Dot(r.A, x) <= r.B)) continue;
            if (keys.Add(ExactLinear.Key(x))) result.Add(x);
        }
        return result;
    }

    /// <summary>
    /// The box-cone test: the polyhedron is bounded exactly when its recession cone {y : A y ≤ 0} is {0}. The cone meets the box [−1, 1]^n in a
    /// polytope whose vertices are found exactly; a nonzero vertex is a witness ray.
    /// </summary>
    internal static Q5[]? RecessionWitness(IReadOnlyList<Halfspace> rows)
    {
        var n = rows[0].A.Length;
        var cone = rows.Select(r => new Halfspace(r.A, Q5.Zero)).ToList();
        for (var j = 0; j < n; j++)
        {
            var e = Enumerable.Repeat(Q5.Zero, n).ToArray(); e[j] = Q5.One;
            cone.Add(new(e, Q5.One));
            cone.Add(new(e.Select(x => -x).ToArray(), Q5.One));
        }
        foreach (var v in BasicSolutions(cone.Select(r => r.A).ToList(), cone.Select(r => r.B).ToList(), cone))
            if (v.Any(x => !x.IsZero)) return ExactLinear.Primitive(v);
        return null;
    }

    /// <summary>Fourier–Motzkin elimination: the system is feasible exactly when the constraints left after eliminating every variable read 0 ≤ b with b ≥ 0.</summary>
    internal static bool Feasible(IReadOnlyList<Halfspace> rows)
    {
        var current = rows.Select(r => (A: (Q5[])r.A.Clone(), r.B)).ToList();
        var n = rows[0].A.Length;
        for (var j = 0; j < n; j++)
        {
            var pos = current.Where(r => r.A[j].Sign > 0).ToList();
            var neg = current.Where(r => r.A[j].Sign < 0).ToList();
            var next = current.Where(r => r.A[j].IsZero).ToList();
            if ((long)pos.Count * neg.Count + next.Count > SubsetCap) throw new PolytopeRefusal(PolytopeCodes.SizeCapExceeded, "Fourier–Motzkin elimination exceeded the size cap.");
            foreach (var p in pos)
                foreach (var q in neg)
                {
                    var sp = Q5.One / p.A[j];
                    var sq = Q5.One / (-q.A[j]);
                    var a = p.A.Select((x, i) => x * sp + q.A[i] * sq).ToArray();
                    a[j] = Q5.Zero;
                    next.Add((a, p.B * sp + q.B * sq));
                }
            var keys = new HashSet<string>();
            current = [.. next.Where(r => keys.Add(ExactLinear.Key(r.A.Append(r.B))))];
        }
        return current.All(r => r.B.Sign >= 0);
    }

    // ---- face lattice ---------------------------------------------------------------------------------------------------------------------------

    internal const int LatticeCap = 200_000;

    /// <summary>
    /// Every face as its vertex set: the facets closed under intersection, plus the empty face and the polytope. Dimensions come from the affine
    /// rank of each vertex set, independently of the closure, so the Euler and diamond checks test the closure.
    /// </summary>
    public FaceLattice Lattice()
    {
        if (Vertices.Length > 64) throw new PolytopeRefusal(PolytopeCodes.LatticeSizeCap, $"The lattice is computed for at most 64 vertices; this polytope has {Vertices.Length}.");
        var all = Vertices.Length == 64 ? ulong.MaxValue : (1UL << Vertices.Length) - 1;
        var faces = new HashSet<ulong> { all, 0UL };
        var facetMasks = Incidence.Select(Mask).ToArray();
        var queue = new Queue<ulong>();
        foreach (var f in facetMasks) if (faces.Add(f)) queue.Enqueue(f);
        if (Dimension == 0) faces.Remove(0UL);
        while (queue.Count > 0)
        {
            var f = queue.Dequeue();
            foreach (var g in facetMasks)
            {
                var h = f & g;
                if (h != 0 && faces.Add(h))
                {
                    if (faces.Count > LatticeCap) throw new PolytopeRefusal(PolytopeCodes.LatticeSizeCap, $"The face lattice has more than {LatticeCap} faces.");
                    queue.Enqueue(h);
                }
            }
        }
        if (Dimension == 0) faces.Add(0UL);
        var list = faces.Select(m => (Mask: m, Dim: m == 0 ? -1 : AffineRank(m))).OrderBy(x => x.Dim).ThenBy(x => x.Mask).ToList();
        return new FaceLattice(Dimension, Vertices.Length, list);
    }

    private static ulong Mask(int[] set) { ulong m = 0; foreach (var i in set) m |= 1UL << i; return m; }

    private int AffineRank(ulong mask)
    {
        var idx = Enumerable.Range(0, Vertices.Length).Where(i => (mask >> i & 1) != 0).ToList();
        var p0 = Vertices[idx[0]];
        return ExactLinear.Rank(idx.Skip(1).Select(i => ExactLinear.Sub(Vertices[i], p0)).ToList(), Ambient);
    }
}

/// <summary>The faces of a polytope as vertex bitmasks with dimensions, from the empty face (dimension −1) to the polytope.</summary>
internal sealed record FaceLattice(int Dimension, int VertexCount, IReadOnlyList<(ulong Mask, int Dim)> Faces)
{
    /// <summary>f_0, …, f_{d−1}.</summary>
    public long[] FVector => Enumerable.Range(0, Math.Max(Dimension, 0)).Select(k => (long)Faces.Count(f => f.Dim == k)).ToArray();

    public IEnumerable<(int A, int B)> Edges => Faces.Where(f => f.Dim == 1).Select(f => (Bits(f.Mask)[0], Bits(f.Mask)[1]));

    public static int[] Bits(ulong mask) => Enumerable.Range(0, 64).Where(i => (mask >> i & 1) != 0).ToArray();

    /// <summary>Raises euler-violated unless Σ (−1)^k f_k over k = 0..d−1 equals 1 − (−1)^d.</summary>
    public static void CheckEuler(int d, IReadOnlyList<long> f)
    {
        long sum = 0;
        for (var k = 0; k < f.Count; k++) sum += (k % 2 == 0 ? 1 : -1) * f[k];
        var expected = 1 - (d % 2 == 0 ? 1 : -1);
        if (sum != expected) throw new PolytopeRefusal(PolytopeCodes.EulerViolated, $"The alternating sum of ({string.Join(", ", f)}) is {sum}, not 1 − (−1)^{d} = {expected}.");
    }

    /// <summary>Raises diamond-violated unless every interval [F, G] with dim G − dim F = 2 has exactly two faces strictly between.</summary>
    public static void CheckDiamond(IReadOnlyList<(ulong Mask, int Dim)> faces)
    {
        var byDim = faces.GroupBy(f => f.Dim).ToDictionary(g => g.Key, g => g.Select(x => x.Mask).ToArray());
        foreach (var (low, dim) in faces)
        {
            if (!byDim.TryGetValue(dim + 2, out var tops) || !byDim.TryGetValue(dim + 1, out var mids)) continue;
            foreach (var top in tops)
            {
                if ((low & top) != low) continue;
                var between = mids.Count(m => (low & m) == low && (m & top) == m);
                if (between != 2) throw new PolytopeRefusal(PolytopeCodes.DiamondViolated, $"An interval of length two from a {dim}-face has {between} middle faces instead of 2.");
            }
        }
    }

    public void Check() { CheckEuler(Dimension, FVector); if (Faces.Count <= 20_000) CheckDiamond(Faces); }

    /// <summary>Vertex adjacency lists of the graph (the 1-skeleton).</summary>
    public List<int>[] Graph()
    {
        var adj = Enumerable.Range(0, VertexCount).Select(_ => new List<int>()).ToArray();
        foreach (var (a, b) in Edges) { adj[a].Add(b); adj[b].Add(a); }
        return adj;
    }

    public bool IsSimplicial => Faces.Where(f => f.Dim == Dimension - 1).All(f => Bits(f.Mask).Length == Dimension);

    /// <summary>
    /// The largest k for which the polytope is k-neighborly: every set of k vertices is the vertex set of a proper face (necessarily a
    /// (k − 1)-simplex). Counted by the faces of dimension k − 1 with exactly k vertices, which must number C(n, k). Every polytope is
    /// 1-neighborly; neighborly means ⌊d/2⌋-neighborly.
    /// </summary>
    public int Neighborliness
    {
        get
        {
            var k = 1;
            while (k + 1 <= Dimension && Faces.Count(f => f.Dim == k && System.Numerics.BitOperations.PopCount(f.Mask) == k + 1) == ExactLinear.Binomial(VertexCount, k + 1)) k++;
            return k;
        }
    }
    public bool IsSimple => Graph().All(n => n.Count == Dimension);
}
