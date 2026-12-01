using System.Numerics;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Polytopes;

/// <summary>
/// Lattice points and subdivisions: Ehrhart polynomials and quasi-polynomials by exact counting and interpolation (checked by the leading
/// coefficient, an extra value and reciprocity), h*-vectors, Brion's formula for unimodular simple polytopes, triangulations of convex polygons
/// with GKZ vectors and the secondary polytope, the Kuhn triangulation, and shellings found by backtracking search.
/// </summary>
internal static class PolytopeEnumeration
{
    internal const long PointCap = 20_000_000;

    // ---- lattice points --------------------------------------------------------------------------------------------------------------------------

    /// <summary>The number of lattice points in tP (interior only when asked), counted over the bounding box with the facet inequalities.</summary>
    public static long Count(ExactPolytope p, long t, bool interior = false)
    {
        if (!p.IsFullDimensional || !p.IsRational) throw new PolytopeRefusal(PolytopeCodes.InvalidArgument, "Lattice points are counted for full-dimensional rational polytopes.");
        var d = p.Ambient;
        var lo = new BigInteger[d];
        var hi = new BigInteger[d];
        for (var j = 0; j < d; j++)
        {
            var min = p.Vertices.Min(v => v[j].A) * new Rational(t, 1);
            var max = p.Vertices.Max(v => v[j].A) * new Rational(t, 1);
            lo[j] = Ceil(min); hi[j] = Floor(max);
            if (lo[j] > hi[j]) return 0;
        }
        BigInteger box = 1;
        for (var j = 0; j < d; j++) box *= hi[j] - lo[j] + 1;
        if (box > PointCap) throw new PolytopeRefusal(PolytopeCodes.SizeCapExceeded, $"Counting would test {box} points; the cap is {PointCap}.");
        var a = p.Facets.Select(f => f.A.Select(x => (long)x.A.Numerator).ToArray()).ToArray();
        var b = p.Facets.Select(f => (long)f.B.A.Numerator * t).ToArray();
        var x = lo.Select(v => (long)v).ToArray();
        long count = 0;
        while (true)
        {
            var inside = true;
            for (var i = 0; i < a.Length && inside; i++)
            {
                long s = 0;
                for (var j = 0; j < d; j++) s += a[i][j] * x[j];
                inside = interior ? s < b[i] : s <= b[i];
            }
            if (inside) count++;
            var k = 0;
            while (k < d && x[k] == (long)hi[k]) { x[k] = (long)lo[k]; k++; }
            if (k == d) break;
            x[k]++;
        }
        return count;
    }

    private static BigInteger Floor(Rational r) => BigInteger.Divide(r.Numerator - (r.Numerator.Sign < 0 ? r.Denominator - 1 : 0), r.Denominator);
    private static BigInteger Ceil(Rational r) => -Floor(-r);

    public sealed record Ehrhart(Q5[] Coefficients, long[] Values, BigInteger[] HStar, long[] InteriorValues, Q5 Volume);

    /// <summary>
    /// The Ehrhart polynomial of a lattice polytope from L(0..d), checked at t = d + 1, against the volume as leading coefficient, and by Ehrhart–
    /// Macdonald reciprocity L(−t) = (−1)^d L°(t) for t = 1..d + 1. h*_j = Σ_{i≤j} (−1)^{j−i} C(d+1, j−i) L(i).
    /// </summary>
    public static Ehrhart Polynomial(ExactPolytope p, int extra = 3)
    {
        if (!p.IsFullDimensional || !p.IsRational) throw new PolytopeRefusal(PolytopeCodes.InvalidArgument, "The Ehrhart polynomial is computed for full-dimensional rational polytopes.");
        if (p.Vertices.Any(v => v.Any(x => !x.A.Denominator.IsOne)))
            throw new PolytopeRefusal(PolytopeCodes.NonLatticePolytope, "A vertex is not a lattice point, so the Ehrhart function is a quasi-polynomial; use the quasi-polynomial call.");
        var d = p.Ambient;
        var values = Enumerable.Range(0, d + 1 + extra).Select(t => t == 0 ? 1 : Count(p, t)).ToArray();
        var c = PolytopeGeometry.Interpolate(Enumerable.Range(0, d + 1).Select(t => Q5.Of(t)).ToArray(), values[..(d + 1)].Select(v => Q5.Of(v)).ToArray());
        for (var t = d + 1; t < values.Length; t++)
            if (PolytopeGeometry.Evaluate(c, Q5.Of(t)) != Q5.Of(values[t])) throw new PolytopeRefusal(PolytopeCodes.PeriodNotDetermined, $"The fitted polynomial misses the count at t = {t}.");
        var volume = PolytopeGeometry.Volume(p);
        CheckLeading(c[d], volume);
        var interior = Enumerable.Range(1, d + 1).Select(t => Count(p, t, true)).ToArray();
        CheckReciprocity(c, d, interior);
        var hstar = new BigInteger[d + 1];
        for (var j = 0; j <= d; j++)
            for (var i = 0; i <= j; i++) hstar[j] += ((j - i) % 2 == 0 ? 1 : -1) * ExactLinear.Binomial(d + 1, j - i) * (BigInteger)values[i];
        return new Ehrhart(c, values, hstar, interior, volume);
    }

    public static void CheckLeading(Q5 leading, Q5 volume)
    {
        if (leading != volume) throw new PolytopeRefusal(PolytopeCodes.LeadingCoefficientMismatch, $"The leading coefficient {leading} is not the volume {volume}.");
    }

    public static void CheckReciprocity(Q5[] c, int d, IReadOnlyList<long> interior)
    {
        for (var t = 1; t <= interior.Count; t++)
        {
            var reflected = PolytopeGeometry.Evaluate(c, Q5.Of(-t)) * Q5.Of(d % 2 == 0 ? 1 : -1);
            if (reflected != Q5.Of(interior[t - 1])) throw new PolytopeRefusal(PolytopeCodes.ReciprocityViolated, $"(−1)^{d} L(−{t}) = {reflected}, but tP has {interior[t - 1]} interior points.");
        }
    }

    /// <summary>
    /// The Ehrhart quasi-polynomial of a rational polytope: the period divides q, the least common denominator of the vertices; each residue class
    /// r mod q gets its own polynomial from d + 1 counts, checked by one more. Fewer values than that is period-not-determined.
    /// </summary>
    public static (int Period, long[] Values, Q5[][] Constituents) QuasiPolynomial(ExactPolytope p, int valueCount)
    {
        if (!p.IsFullDimensional || !p.IsRational) throw new PolytopeRefusal(PolytopeCodes.InvalidArgument, "The quasi-polynomial is computed for full-dimensional rational polytopes.");
        var q = (int)p.Vertices.SelectMany(v => v).Aggregate(BigInteger.One, (l, x) => l / BigInteger.GreatestCommonDivisor(l, x.A.Denominator) * x.A.Denominator);
        var d = p.Ambient;
        var needed = q * (d + 2);
        if (valueCount < needed) throw new PolytopeRefusal(PolytopeCodes.PeriodNotDetermined, $"With denominator {q} in dimension {d}, {needed} values (t = 0..{needed - 1}) are needed to determine and check every constituent; {valueCount} were asked for.");
        var values = Enumerable.Range(0, valueCount).Select(t => t == 0 ? 1L : Count(p, t)).ToArray();
        var constituents = new Q5[q][];
        for (var r = 0; r < q; r++)
        {
            var ts = Enumerable.Range(0, valueCount).Where(t => t % q == r).ToArray();
            var c = PolytopeGeometry.Interpolate(ts[..(d + 1)].Select(t => Q5.Of(t)).ToArray(), ts[..(d + 1)].Select(t => Q5.Of(values[t])).ToArray());
            foreach (var t in ts[(d + 1)..])
                if (PolytopeGeometry.Evaluate(c, Q5.Of(t)) != Q5.Of(values[t])) throw new PolytopeRefusal(PolytopeCodes.PeriodNotDetermined, $"The constituent for t ≡ {r} (mod {q}) misses the count at t = {t}.");
            constituents[r] = c;
        }
        return (q, values, constituents);
    }

    // ---- Brion ----------------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// Brion's formula Σ_{x ∈ P ∩ Z^d} z^x = Σ_v z^v Π_i 1/(1 − z^{w_i}) for a simple lattice polytope whose vertex cones, spanned by the primitive edge
    /// directions w_i, are unimodular. Returns the formula's value and the direct sum.
    /// </summary>
    public static (Rational Brion, Rational Direct) Brion(ExactPolytope p, Rational[] z)
    {
        if (!p.IsFullDimensional || !p.IsRational || p.Vertices.Any(v => v.Any(x => !x.A.Denominator.IsOne)))
            throw new PolytopeRefusal(PolytopeCodes.NonLatticePolytope, "Brion's formula is evaluated here for full-dimensional lattice polytopes.");
        var d = p.Ambient;
        var graph = d == 1 ? [[1], [0]] : p.Lattice().Graph();
        var total = Rational.Zero;
        for (var v = 0; v < p.Vertices.Length; v++)
        {
            if (graph[v].Count != d) throw new PolytopeRefusal(PolytopeCodes.NonunimodularBrion, $"Vertex {v} has {graph[v].Count} edges; the polytope is not simple.");
            var w = graph[v].Select(u => ExactLinear.Primitive(ExactLinear.Sub(p.Vertices[u], p.Vertices[v]))).ToList();
            if (ExactLinear.Determinant(w).Abs != Q5.One) throw new PolytopeRefusal(PolytopeCodes.NonunimodularBrion, $"The cone at vertex {v} is not unimodular.");
            var term = Monomial(z, p.Vertices[v]);
            foreach (var wi in w)
            {
                var denominator = Rational.One - Monomial(z, wi);
                if (denominator.Numerator.IsZero) throw new PolytopeRefusal(PolytopeCodes.InvalidArgument, "The evaluation point is a pole of a vertex-cone term (z^w = 1).");
                term = term / denominator;
            }
            total += term;
        }
        var direct = Rational.Zero;
        foreach (var x in LatticePoints(p)) direct += Monomial(z, x);
        return (total, direct);
    }

    private static Rational Monomial(Rational[] z, Q5[] exponent)
    {
        var r = Rational.One;
        for (var j = 0; j < z.Length; j++)
        {
            var e = (int)exponent[j].A.Numerator;
            var factor = e >= 0 ? z[j] : Rational.One / z[j];
            for (var k = 0; k < Math.Abs(e); k++) r *= factor;
        }
        return r;
    }

    private static IEnumerable<Q5[]> LatticePoints(ExactPolytope p)
    {
        var d = p.Ambient;
        var lo = Enumerable.Range(0, d).Select(j => (long)p.Vertices.Min(v => v[j].A).Numerator).ToArray();
        var hi = Enumerable.Range(0, d).Select(j => (long)p.Vertices.Max(v => v[j].A).Numerator).ToArray();
        var x = (long[])lo.Clone();
        while (true)
        {
            var point = x.Select(v => Q5.Of(v)).ToArray();
            if (p.Contains(point)) yield return point;
            var k = 0;
            while (k < d && x[k] == hi[k]) { x[k] = lo[k]; k++; }
            if (k == d) yield break;
            x[k]++;
        }
    }

    // ---- triangulations ---------------------------------------------------------------------------------------------------------------------------

    /// <summary>Every triangulation of a convex polygon with vertices 0..n−1 in cyclic order, as triangle lists (the triangle on edge 0–(n−1) splits the rest).</summary>
    public static List<List<(int, int, int)>> PolygonTriangulations(int n)
    {
        var memo = new Dictionary<(int, int), List<List<(int, int, int)>>>();
        List<List<(int, int, int)>> Of(int i, int j)
        {
            if (j - i < 2) return [[]];
            if (memo.TryGetValue((i, j), out var cached)) return cached;
            var result = new List<List<(int, int, int)>>();
            for (var k = i + 1; k < j; k++)
                foreach (var left in Of(i, k))
                    foreach (var right in Of(k, j))
                        result.Add([.. left, (i, k, j), .. right]);
            memo[(i, j)] = result;
            return result;
        }
        return Of(0, n - 1);
    }

    /// <summary>The GKZ vector of a triangulation: φ_i is the sum of the doubled areas of the triangles at point i.</summary>
    public static Q5[] Gkz(IReadOnlyList<Q5[]> points, IEnumerable<(int A, int B, int C)> triangles)
    {
        var phi = Enumerable.Repeat(Q5.Zero, points.Count).ToArray();
        foreach (var (a, b, c) in triangles)
        {
            var area2 = (PolytopeGeometry.SimplexVolume([points[a], points[b], points[c]]) * Q5.Of(2));
            phi[a] += area2; phi[b] += area2; phi[c] += area2;
        }
        return phi;
    }

    /// <summary>The points (x, x²) for x = 0..n−1, in convex position and in cyclic order.</summary>
    public static List<Q5[]> Parabola(int n) => Enumerable.Range(0, n).Select(x => new[] { Q5.Of(x), Q5.Of((long)x * x) }).ToList();

    /// <summary>The Kuhn triangulation of [0,1]^d: one simplex 0 → e_π(1) → e_π(1)+e_π(2) → … for each permutation π.</summary>
    public static List<Q5[][]> Kuhn(int d)
        => PolytopeCombinatorics.Permutations(Enumerable.Range(0, d).ToArray()).Select(perm =>
        {
            var s = new Q5[d + 1][];
            s[0] = Enumerable.Repeat(Q5.Zero, d).ToArray();
            for (var i = 0; i < d; i++) { s[i + 1] = (Q5[])s[i].Clone(); s[i + 1][perm[i]] = Q5.One; }
            return s;
        }).ToList();

    // ---- shellings -------------------------------------------------------------------------------------------------------------------------------

    internal const long ShellingSteps = 2_000_000;

    /// <summary>
    /// A shelling order of a pure simplicial complex, by depth-first search: facet F may follow when F ∩ (earlier facets) is a nonempty union of
    /// codimension-one faces of F. The restriction sizes give the h-vector: h_k counts facets whose restriction face has k vertices.
    /// </summary>
    public static (int[] Order, BigInteger[] H) Shelling(IReadOnlyList<int[]> facets)
    {
        var m = facets.Count;
        var d = facets[0].Length;
        var sets = facets.Select(f => f.ToHashSet()).ToArray();
        var order = new List<int>();
        var used = new bool[m];
        long steps = 0;
        bool Fits(int f)
        {
            if (order.Count == 0) return true;
            // Each earlier intersection must lie in a codimension-one face F − v that is itself inside some earlier facet.
            var ridges = sets[f].Where(v => order.Any(g => sets[f].Count(sets[g].Contains) == d - 1 && !sets[g].Contains(v))).ToHashSet();
            if (ridges.Count == 0) return false;
            foreach (var g in order)
            {
                var common = sets[f].Where(sets[g].Contains).ToHashSet();
                if (!ridges.Any(v => !common.Contains(v))) return false;
            }
            return true;
        }
        bool Search()
        {
            if (order.Count == m) return true;
            if (++steps > ShellingSteps) throw new PolytopeRefusal(PolytopeCodes.SizeCapExceeded, $"The shelling search exceeded {ShellingSteps} steps.");
            for (var f = 0; f < m; f++)
            {
                if (used[f] || !Fits(f)) continue;
                used[f] = true; order.Add(f);
                if (Search()) return true;
                used[f] = false; order.RemoveAt(order.Count - 1);
            }
            return false;
        }
        if (!Search()) throw new PolytopeRefusal(PolytopeCodes.NoShellingFound, "No order of the facets is a shelling; the search was exhaustive.");
        var h = new BigInteger[d + 1];
        for (var i = 0; i < m; i++)
        {
            var f = order[i];
            var restriction = sets[f].Count(v => order.Take(i).Any(g => sets[f].Count(sets[g].Contains) == d - 1 && !sets[g].Contains(v)));
            h[restriction]++;
        }
        return ([.. order], h);
    }
}
