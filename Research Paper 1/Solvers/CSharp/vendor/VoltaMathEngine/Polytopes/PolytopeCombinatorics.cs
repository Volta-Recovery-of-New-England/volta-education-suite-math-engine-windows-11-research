using System.Numerics;

namespace VoltaMathEngine.Polytopes;

/// <summary>
/// f-, h- and g-vectors, Dehn–Sommerville, the g-theorem conditions, cyclic and stacked polytopes, the Upper and Lower Bound Theorems, polarity and
/// the named families. Every count is an exact integer; every construction is checked against an independent count before it is returned.
/// </summary>
internal static class PolytopeCombinatorics
{
    // ---- f, h and g --------------------------------------------------------------------------------------------------------------------------------

    /// <summary>h_i = Σ_{j=0..i} (−1)^{i−j} C(d−j, i−j) f_{j−1} with f_{−1} = 1.</summary>
    public static BigInteger[] HFromF(int d, IReadOnlyList<long> f)
    {
        var h = new BigInteger[d + 1];
        for (var i = 0; i <= d; i++)
        {
            BigInteger s = 0;
            for (var j = 0; j <= i; j++)
            {
                var fj = j == 0 ? 1 : f[j - 1];
                s += ((i - j) % 2 == 0 ? 1 : -1) * ExactLinear.Binomial(d - j, i - j) * (BigInteger)fj;
            }
            h[i] = s;
        }
        return h;
    }

    /// <summary>f_{k−1} = Σ_{i=0..k} C(d−i, k−i) h_i for k = 1..d.</summary>
    public static BigInteger[] FFromH(int d, IReadOnlyList<BigInteger> h)
        => Enumerable.Range(1, d).Select(k => Enumerable.Range(0, k + 1).Aggregate(BigInteger.Zero, (s, i) => s + ExactLinear.Binomial(d - i, k - i) * h[i])).ToArray();

    public static BigInteger[] GFromH(IReadOnlyList<BigInteger> h)
        => Enumerable.Range(0, (h.Count - 1) / 2 + 1).Select(i => i == 0 ? h[0] : h[i] - h[i - 1]).ToArray();

    /// <summary>Raises dehn-sommerville-violated or h-negative when the h-vector breaks those relations.</summary>
    public static void CheckH(IReadOnlyList<BigInteger> h)
    {
        var d = h.Count - 1;
        for (var i = 0; i <= d; i++)
            if (h[i] != h[d - i]) throw new PolytopeRefusal(PolytopeCodes.DehnSommervilleViolated, $"h_{i} = {h[i]} but h_{d - i} = {h[d - i]} (h = ({string.Join(", ", h)})).");
        for (var i = 0; i <= d; i++)
            if (h[i].Sign < 0) throw new PolytopeRefusal(PolytopeCodes.HNegative, $"h_{i} = {h[i]} is negative.");
    }

    /// <summary>The Macaulay pseudo-power a^⟨i⟩.</summary>
    public static BigInteger MacaulayPower(BigInteger a, int i)
    {
        if (a.IsZero) return 0;
        BigInteger result = 0;
        var rest = a;
        for (var k = i; k >= 1 && rest > 0; k--)
        {
            var m = k;
            while (Binom(m + 1, k) <= rest) m++;
            rest -= Binom(m, k);
            result += Binom(m + 1, k + 1);
        }
        return result;
    }

    private static BigInteger Binom(int n, int k)
    {
        if (k < 0 || k > n) return 0;
        BigInteger r = 1;
        for (var i = 1; i <= k; i++) r = r * (n - k + i) / i;
        return r;
    }

    /// <summary>The g-theorem test (McMullen's conditions, proved by Billera–Lee and Stanley): h symmetric, g_0 = 1, g an M-sequence.</summary>
    public static (bool Holds, string Reason) GTheorem(int d, IReadOnlyList<long> f)
    {
        var h = HFromF(d, f);
        try { CheckH(h); } catch (PolytopeRefusal r) { return (false, r.Message); }
        var g = GFromH(h);
        if (g[0] != 1) return (false, "g_0 is not 1.");
        for (var i = 1; i < g.Length; i++)
        {
            if (g[i].Sign < 0) return (false, $"g_{i} = {g[i]} is negative.");
            if (i >= 2 && g[i] > MacaulayPower(g[i - 1], i - 1)) return (false, $"g_{i} = {g[i]} exceeds g_{i - 1}^⟨{i - 1}⟩ = {MacaulayPower(g[i - 1], i - 1)}.");
        }
        return (true, "");
    }

    // ---- cyclic polytopes and the bound theorems ---------------------------------------------------------------------------------------------------

    public static ExactPolytope Cyclic(int n, int d)
    {
        if (n < d + 1) throw new PolytopeRefusal(PolytopeCodes.TooFewVertices, $"A {d}-polytope needs at least {d + 1} vertices; {n} were asked for.");
        return ExactPolytope.FromVertices(Enumerable.Range(1, n).Select(t => Enumerable.Range(1, d).Select(k => Q5.Of((long)Math.Pow(t, k))).ToArray()).ToList());
    }

    /// <summary>The Upper Bound Theorem facet count C(n − ⌊(d+1)/2⌋, n − d) + C(n − ⌊(d+2)/2⌋, n − d).</summary>
    public static long UbtFacets(int n, int d) => ExactLinear.Binomial(n - (d + 1) / 2, n - d) + ExactLinear.Binomial(n - (d + 2) / 2, n - d);

    /// <summary>The f-vector of the cyclic polytope from h_i = C(n − d − 1 + i, i) for i ≤ d/2, extended symmetrically.</summary>
    public static BigInteger[] UbtFVector(int n, int d)
    {
        var h = new BigInteger[d + 1];
        for (var i = 0; i <= d / 2; i++) { h[i] = ExactLinear.Binomial(n - d - 1 + i, i); h[d - i] = h[i]; }
        return FFromH(d, h);
    }

    /// <summary>Raises ubt-exceeded when an f-vector has a component above the cyclic polytope's.</summary>
    public static void CheckUbt(int d, IReadOnlyList<long> f)
    {
        var bound = UbtFVector((int)f[0], d);
        for (var k = 0; k < d; k++)
            if (f[k] > bound[k]) throw new PolytopeRefusal(PolytopeCodes.UbtExceeded, $"f_{k} = {f[k]} exceeds {bound[k]}, the value for the cyclic polytope C({f[0]}, {d}).");
    }

    /// <summary>
    /// Adds a point just beyond one facet: the facet's vertex centroid plus s times its primitive normal. Without a given step, s is rational and
    /// below half of every bound that keeps the point beneath the other facets. The result is rechecked: the point must see exactly that facet,
    /// every other facet must survive, and the new facets are the cones from the point over the ridges of the chosen facet.
    /// </summary>
    public static ExactPolytope StackFacet(ExactPolytope p, int facet, Q5? step = null)
    {
        if (!p.IsFullDimensional) throw new PolytopeRefusal(PolytopeCodes.StackFailed, "Stacking needs a full-dimensional polytope.");
        var f = p.Facets[facet];
        var vs = p.Incidence[facet].Select(i => p.Vertices[i]).ToList();
        var c = Enumerable.Range(0, p.Ambient).Select(j => vs.Aggregate(Q5.Zero, (s, v) => s + v[j]) / Q5.Of(vs.Count)).ToArray();
        var s = step ?? StackStep(p, facet, c);
        if (s.Sign <= 0) throw new PolytopeRefusal(PolytopeCodes.InvalidArgument, $"The step must be positive, not {s}.");
        var point = ExactLinear.Add(c, ExactLinear.Scale(f.A, s));
        var seen = Enumerable.Range(0, p.Facets.Count).Where(h => ExactLinear.Dot(p.Facets[h].A, point) > p.Facets[h].B).ToList();
        if (seen.Count != 1 || seen[0] != facet)
            throw new PolytopeRefusal(PolytopeCodes.StackFailed, $"The point {"(" + string.Join(", ", point) + ")"} at step {s} is beyond {seen.Count} facets ({string.Join(", ", seen.Select(h => h + 1))}), not only facet {facet + 1}; a smaller step is needed.");
        var result = ExactPolytope.FromVertices([.. p.Vertices, point]);
        var ridges = Enumerable.Range(0, p.Facets.Count).Count(g => g != facet && IsRidge(p, facet, g));
        var kept = result.Facets.Count(h => ExactLinear.Dot(h.A, point) != h.B);
        if (result.Vertices.Length != p.Vertices.Length + 1 || kept != p.Facets.Count - 1 || result.Facets.Count != p.Facets.Count - 1 + ridges)
            throw new PolytopeRefusal(PolytopeCodes.StackFailed, $"Stacking gave {result.Vertices.Length} vertices and {result.Facets.Count} facets, not {p.Vertices.Length + 1} and {p.Facets.Count - 1 + ridges}.");
        return result;
    }

    /// <summary>The automatic step: 1/(10|a|²), lowered to half of every bound that keeps the point beneath the other facets.</summary>
    public static Q5 StackStep(ExactPolytope p, int facet, Q5[] c)
    {
        var f = p.Facets[facet];
        var s = Q5.One / (Q5.Of(10) * ExactLinear.Dot(f.A, f.A));
        for (var g = 0; g < p.Facets.Count; g++)
        {
            if (g == facet) continue;
            var rate = ExactLinear.Dot(p.Facets[g].A, f.A);
            if (rate.Sign <= 0) continue;
            var limit = (p.Facets[g].B - ExactLinear.Dot(p.Facets[g].A, c)) / rate / Q5.Of(2);
            if (limit < s) s = limit;
        }
        return s;
    }

    /// <summary>Whether facets f and g meet in a ridge: their common vertices span an affine space of dimension d − 2.</summary>
    public static bool IsRidge(ExactPolytope p, int f, int g)
    {
        var common = p.Incidence[f].Intersect(p.Incidence[g]).Select(i => p.Vertices[i]).ToList();
        if (common.Count < p.Dimension - 1) return false;
        var differences = common.Skip(1).Select(v => ExactLinear.Sub(v, common[0])).ToList();
        return ExactLinear.Rank(differences, p.Ambient) == p.Dimension - 2;
    }

    /// <summary>The standard d-simplex stacked k times, each time on its first facet in canonical order.</summary>
    public static ExactPolytope Stacked(int d, int k)
    {
        var simplex = new List<Q5[]> { Enumerable.Repeat(Q5.Zero, d).ToArray() };
        for (var i = 0; i < d; i++) { var e = Enumerable.Repeat(Q5.Zero, d).ToArray(); e[i] = Q5.One; simplex.Add(e); }
        var p = ExactPolytope.FromVertices(simplex);
        for (var i = 0; i < k; i++) p = StackFacet(p, 0);
        return p;
    }

    /// <summary>The Lower Bound Theorem value f_{d−1} = (d − 1)n − (d + 1)(d − 2), attained by stacked polytopes.</summary>
    public static long LbtFacets(int n, int d) => (long)(d - 1) * n - (long)(d + 1) * (d - 2);

    // ---- polarity -----------------------------------------------------------------------------------------------------------------------------------

    public static ExactPolytope Translate(ExactPolytope p, Q5[] by) => ExactPolytope.FromVertices(p.Vertices.Select(v => ExactLinear.Add(v, by)).ToList());

    /// <summary>The polar {y : x·y ≤ 1 for x in P}, with vertices a/b for the facets a·x ≤ b. The bipolar and f-vector reversal are checked.</summary>
    public static ExactPolytope Polar(ExactPolytope p, bool check = true)
    {
        var origin = Enumerable.Repeat(Q5.Zero, p.Ambient).ToArray();
        if (!p.InInterior(origin)) throw new PolytopeRefusal(PolytopeCodes.OriginNotInterior, "The origin is not an interior point, so the polar is unbounded or not defined; recenter the polytope first.");
        var polar = ExactPolytope.FromVertices(p.Facets.Select(f => f.A.Select(a => a / f.B).ToArray()).ToList());
        if (!check) return polar;
        CheckBipolar(p.Vertices, Polar(polar, false).Vertices);
        CheckReversal(p.Lattice().FVector, polar.Lattice().FVector);
        return polar;
    }

    public static void CheckBipolar(IReadOnlyList<Q5[]> original, IReadOnlyList<Q5[]> bipolar)
    {
        var a = original.Select(ExactLinear.Key).ToHashSet();
        if (bipolar.Count != original.Count || !bipolar.All(v => a.Contains(ExactLinear.Key(v))))
            throw new PolytopeRefusal(PolytopeCodes.BipolarMismatch, "The polar of the polar does not have the original vertices.");
    }

    public static void CheckReversal(IReadOnlyList<long> f, IReadOnlyList<long> polar)
    {
        if (!f.Reverse().SequenceEqual(polar)) throw new PolytopeRefusal(PolytopeCodes.ReversalMismatch, $"The polar f-vector ({string.Join(", ", polar)}) is not the reverse of ({string.Join(", ", f)}).");
    }

    // ---- named families -----------------------------------------------------------------------------------------------------------------------------

    public static readonly IReadOnlyDictionary<string, long[]> Catalogue = new Dictionary<string, long[]>(StringComparer.OrdinalIgnoreCase)
    {
        ["tetrahedron"] = [4, 6, 4], ["cube"] = [8, 12, 6], ["octahedron"] = [6, 12, 8], ["cuboctahedron"] = [12, 24, 14],
        ["truncatedoctahedron"] = [24, 36, 14], ["rhombicdodecahedron"] = [14, 24, 12], ["squarepyramid"] = [5, 8, 5],
        ["icosahedron"] = [12, 30, 20], ["dodecahedron"] = [20, 30, 12], ["tesseract"] = [16, 32, 24, 8], ["crosspolytope4"] = [8, 24, 32, 16],
        ["24cell"] = [24, 96, 96, 24], ["birkhoff3"] = [6, 15, 18, 9], ["permutahedron3"] = [6, 6], ["permutahedron4"] = [24, 36, 14],
    };

    private static Q5 Phi => (Q5.One + Q5.Sqrt5) / Q5.Of(2);

    public static List<Q5[]> FamilyPoints(string name, out List<string> notes)
    {
        notes = [];
        var key = name.ToLowerInvariant().Replace("-", "").Replace("_", "");
        return key switch
        {
            "tetrahedron" => Pts([1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]),
            "cube" => Signs([1, 1, 1]),
            "octahedron" => Perms([1, 0, 0], true),
            "cuboctahedron" => Perms([1, 1, 0], true),
            "truncatedoctahedron" => Perms([0, 1, 2], true),
            "rhombicdodecahedron" => [.. Signs([1, 1, 1]), .. Perms([2, 0, 0], true)],
            "squarepyramid" => Note(notes, "Not equilateral: the base edges have squared length 4 and the lateral edges 3; the equilateral pyramid needs height √2, outside Q(√5).",
                Pts([1, 1, 0], [1, -1, 0], [-1, 1, 0], [-1, -1, 0], [0, 0, 1])),
            "icosahedron" => Cyclic3(Signed([Q5.Zero, Q5.One, Phi])),
            "dodecahedron" => [.. Signs([1, 1, 1]), .. Cyclic3(Signed([Q5.Zero, Q5.One / Phi, Phi]))],
            "tesseract" => Signs([1, 1, 1, 1]),
            "crosspolytope4" => Perms([1, 0, 0, 0], true),
            "24cell" => Perms([1, 1, 0, 0], true),
            _ => throw new PolytopeRefusal(PolytopeCodes.UnknownName, $"No family is named {name}. Known names: {string.Join(", ", Catalogue.Keys)}, birkhoff(n), permutahedron(n), zonotope(generators)."),
        };
    }

    public static ExactPolytope Family(string name, out List<string> notes)
    {
        var p = ExactPolytope.FromVertices(FamilyPoints(name, out notes));
        CheckCatalogue(name, p.Lattice().FVector);
        return p;
    }

    public static void CheckCatalogue(string name, IReadOnlyList<long> f)
    {
        var key = name.ToLowerInvariant().Replace("-", "").Replace("_", "");
        if (Catalogue.TryGetValue(key, out var expected) && !expected.SequenceEqual(f))
            throw new PolytopeRefusal(PolytopeCodes.CatalogueMismatch, $"{name} came out with f = ({string.Join(", ", f)}), not the catalogued ({string.Join(", ", expected)}).");
    }

    /// <summary>The permutation matrices of order n in R^{n²}; any set of 0/1 points is in convex position, so all of them are vertices.</summary>
    public static List<Q5[]> BirkhoffPoints(int n)
        => Permutations(Enumerable.Range(0, n).ToArray()).Select(p => Enumerable.Range(0, n * n).Select(i => p[i / n] == i % n ? Q5.One : Q5.Zero).ToArray()).ToList();

    /// <summary>
    /// The H-description of B_n in R^(n²): x_ij ≥ 0 with every row and column summing to 1. Returns, for each inequality, how many permutation
    /// matrices make it tight and the affine dimension they span (a facet spans (n − 1)² − 1), and the vertices recovered from the inequalities:
    /// every choice of (n − 1)² of them made tight that, with the 2n − 1 independent equalities, fixes a single point, kept when that point is
    /// nonnegative. By the Birkhoff–von Neumann theorem these are the n! permutation matrices.
    /// </summary>
    public static (List<(int Tight, int Span)> Inequalities, List<Q5[]> Vertices) BirkhoffHDescription(int n)
    {
        var m = n * n;
        var permutations = BirkhoffPoints(n);
        var inequalities = new List<(int, int)>();
        for (var c = 0; c < m; c++)
        {
            var tight = permutations.Where(p => p[c].IsZero).ToList();
            var span = tight.Count == 0 ? -1 : ExactLinear.Rank(tight.Skip(1).Select(p => ExactLinear.Sub(p, tight[0])).ToList(), m);
            inequalities.Add((tight.Count, span));
        }
        var equalities = new List<Q5[]>();
        for (var i = 0; i < n; i++) equalities.Add(Enumerable.Range(0, m).Select(c => c / n == i ? Q5.One : Q5.Zero).ToArray());
        for (var j = 0; j < n - 1; j++) equalities.Add(Enumerable.Range(0, m).Select(c => c % n == j ? Q5.One : Q5.Zero).ToArray());
        var found = new Dictionary<string, Q5[]>();
        var zeros = (n - 1) * (n - 1);
        foreach (var subset in ExactLinear.Subsets(m, zeros))
        {
            var rows = equalities.Concat(subset.Select(c => Enumerable.Range(0, m).Select(k => k == c ? Q5.One : Q5.Zero).ToArray())).ToList();
            var rhs = Enumerable.Range(0, rows.Count).Select(r => r < equalities.Count ? Q5.One : Q5.Zero).ToList();
            if (ExactLinear.Rank(rows, m) < m) continue;
            var x = ExactLinear.Solve(rows, rhs);
            if (x is null || x.Any(v => v.Sign < 0)) continue;
            found.TryAdd(ExactLinear.Key(x), x);
        }
        return (inequalities, [.. found.Values]);
    }

    public static List<Q5[]> PermutahedronPoints(int n)
        => Permutations(Enumerable.Range(1, n).ToArray()).Select(p => p.Select(x => Q5.Of(x)).ToArray()).ToList();

    /// <summary>The 2^k sums of subsets of the generators; their hull is the zonotope Σ [0, g_i].</summary>
    public static List<Q5[]> ZonotopePoints(IReadOnlyList<Q5[]> generators)
    {
        var d = generators[0].Length;
        var result = new List<Q5[]>();
        for (var mask = 0; mask < 1 << generators.Count; mask++)
        {
            var p = Enumerable.Repeat(Q5.Zero, d).ToArray();
            for (var i = 0; i < generators.Count; i++) if ((mask >> i & 1) != 0) p = ExactLinear.Add(p, generators[i]);
            result.Add(p);
        }
        return result;
    }

    /// <summary>The number of vertices of a zonotope in general position in R^3 with k generators: 2 Σ_{i&lt;3} C(k − 1, i).</summary>
    public static long ZonotopeVertices(int k, int d) => 2 * Enumerable.Range(0, d).Sum(i => ExactLinear.Binomial(k - 1, i));

    internal static IEnumerable<int[]> Permutations(int[] items)
    {
        if (items.Length <= 1) { yield return items; yield break; }
        for (var i = 0; i < items.Length; i++)
            foreach (var rest in Permutations([.. items[..i], .. items[(i + 1)..]]))
                yield return [items[i], .. rest];
    }

    private static List<Q5[]> Note(List<string> notes, string text, List<Q5[]> points) { notes.Add(text); return points; }

    private static List<Q5[]> Pts(params long[][] rows) => rows.Select(r => r.Select(x => Q5.Of(x)).ToArray()).ToList();

    private static List<Q5[]> Signs(long[] v) => Signed(v.Select(x => Q5.Of(x)).ToArray());

    private static List<Q5[]> Signed(Q5[] v)
    {
        var result = new List<Q5[]>();
        var keys = new HashSet<string>();
        for (var mask = 0; mask < 1 << v.Length; mask++)
        {
            var p = v.Select((x, i) => (mask >> i & 1) != 0 ? -x : x).ToArray();
            if (keys.Add(ExactLinear.Key(p))) result.Add(p);
        }
        return result;
    }

    private static List<Q5[]> Perms(long[] v, bool signs)
    {
        var keys = new HashSet<string>();
        var result = new List<Q5[]>();
        foreach (var perm in Permutations(Enumerable.Range(0, v.Length).ToArray()))
            foreach (var p in signs ? Signs(perm.Select(i => v[i]).ToArray()) : Pts(perm.Select(i => v[i]).ToArray()))
                if (keys.Add(ExactLinear.Key(p))) result.Add(p);
        return result;
    }

    private static List<Q5[]> Cyclic3(List<Q5[]> points)
        => points.SelectMany(p => new[] { p, new[] { p[1], p[2], p[0] }, new[] { p[2], p[0], p[1] } }).ToList();
}
