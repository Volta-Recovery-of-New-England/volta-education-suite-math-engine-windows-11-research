using System.Numerics;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Polytopes;

/// <summary>
/// Graph questions about polytopes: vertex connectivity (Balinski), planarity by the Demoucron–Malgrange–Pertuiset face-embedding algorithm,
/// Steinitz's necessary conditions, exact Tutte embeddings with a crossing check, infinitesimal rigidity of bar frameworks and the Dehn invariant.
/// </summary>
internal static class PolytopeGraphs
{
    public static List<int>[] Adjacency(int n, IEnumerable<(int A, int B)> edges)
    {
        var adj = Enumerable.Range(0, n).Select(_ => new List<int>()).ToArray();
        foreach (var (a, b) in edges) { if (a == b || adj[a].Contains(b)) continue; adj[a].Add(b); adj[b].Add(a); }
        return adj;
    }

    private static bool ConnectedWithout(List<int>[] adj, HashSet<int> removed)
    {
        var start = Enumerable.Range(0, adj.Length).FirstOrDefault(v => !removed.Contains(v), -1);
        if (start < 0) return true;
        var seen = new HashSet<int> { start };
        var stack = new Stack<int>([start]);
        while (stack.Count > 0) foreach (var u in adj[stack.Pop()]) if (!removed.Contains(u) && seen.Add(u)) stack.Push(u);
        return seen.Count + removed.Count == adj.Length;
    }

    /// <summary>The vertex connectivity: the least number of vertices whose removal disconnects the graph (n − 1 for a complete graph), by exhaustive search.</summary>
    public static int Connectivity(List<int>[] adj)
    {
        var n = adj.Length;
        for (var k = 0; k < n - 1; k++)
        {
            if (ExactLinear.Binomial(n, k) > ExactPolytope.SubsetCap) throw new PolytopeRefusal(PolytopeCodes.SizeCapExceeded, "The connectivity search exceeds the subset cap.");
            foreach (var s in ExactLinear.Subsets(n, k)) if (!ConnectedWithout(adj, [.. s])) return k;
        }
        return n - 1;
    }

    public static void CheckBalinski(int d, int connectivity)
    {
        if (connectivity < d) throw new PolytopeRefusal(PolytopeCodes.BalinskiViolated, $"The graph is {connectivity}-connected, but the graph of a {d}-polytope is at least {d}-connected.");
    }

    /// <summary>Planarity of a 2-connected graph by the Demoucron–Malgrange–Pertuiset algorithm; null when the graph is not 2-connected.</summary>
    public static bool? IsPlanar(List<int>[] adj)
    {
        var n = adj.Length;
        var edgeCount = adj.Sum(a => a.Count) / 2;
        if (n < 3) return true;
        if (Connectivity(adj) < 2) return null;
        if (edgeCount > 3 * n - 6) return false;
        var cycle = FindCycle(adj);
        var embedded = new HashSet<(int, int)>();
        void Mark(int a, int b) { embedded.Add((a, b)); embedded.Add((b, a)); }
        for (var i = 0; i < cycle.Count; i++) Mark(cycle[i], cycle[(i + 1) % cycle.Count]);
        var inH = new HashSet<int>(cycle);
        var faces = new List<List<int>> { new(cycle), new(cycle) };
        while (embedded.Count / 2 < edgeCount)
        {
            var fragments = Fragments(adj, inH, embedded);
            List<int>? chosenPath = null;
            int chosenFace = -1;
            var best = int.MaxValue;
            foreach (var (attach, path) in fragments)
            {
                var admissible = Enumerable.Range(0, faces.Count).Where(f => attach.All(faces[f].Contains)).ToList();
                if (admissible.Count == 0) return false;
                if (admissible.Count < best) { best = admissible.Count; chosenPath = path; chosenFace = admissible[0]; }
            }
            var face = faces[chosenFace];
            var path0 = chosenPath!;
            int a = path0[0], b = path0[^1];
            var ia = face.IndexOf(a);
            var ib = face.IndexOf(b);
            var seg1 = new List<int>();
            for (var i = ia; ; i = (i + 1) % face.Count) { seg1.Add(face[i]); if (i == ib) break; }
            var seg2 = new List<int>();
            for (var i = ib; ; i = (i + 1) % face.Count) { seg2.Add(face[i]); if (i == ia) break; }
            var inner = path0.Skip(1).Take(path0.Count - 2).ToList();
            var f1 = new List<int>(seg1); f1.AddRange(Enumerable.Reverse(inner));
            var f2 = new List<int>(seg2); f2.AddRange(inner);
            faces[chosenFace] = f1;
            faces.Add(f2);
            for (var i = 0; i + 1 < path0.Count; i++) Mark(path0[i], path0[i + 1]);
            foreach (var v in path0) inH.Add(v);
        }
        return true;
    }

    private static List<int> FindCycle(List<int>[] adj)
    {
        // A cycle through vertex 0 and two of its neighbors, joined by a shortest path avoiding 0 (exists in a 2-connected graph).
        int s = adj[0][0], t = adj[0][1];
        var prev = new Dictionary<int, int> { [s] = -1 };
        var queue = new Queue<int>([s]);
        while (queue.Count > 0)
        {
            var v = queue.Dequeue();
            if (v == t) break;
            foreach (var u in adj[v]) if (u != 0 && !prev.ContainsKey(u)) { prev[u] = v; queue.Enqueue(u); }
        }
        var path = new List<int>();
        for (var v = t; v != -1; v = prev[v]) path.Add(v);
        path.Add(0);
        return path;
    }

    private static List<(HashSet<int> Attach, List<int> Path)> Fragments(List<int>[] adj, HashSet<int> inH, HashSet<(int, int)> embedded)
    {
        var result = new List<(HashSet<int>, List<int>)>();
        for (var a = 0; a < adj.Length; a++)
            foreach (var b in adj[a])
                if (a < b && inH.Contains(a) && inH.Contains(b) && !embedded.Contains((a, b))) result.Add(([a, b], [a, b]));
        var seen = new HashSet<int>();
        for (var v = 0; v < adj.Length; v++)
        {
            if (inH.Contains(v) || seen.Contains(v)) continue;
            var comp = new HashSet<int> { v };
            var stack = new Stack<int>([v]);
            while (stack.Count > 0) foreach (var u in adj[stack.Pop()]) if (!inH.Contains(u) && comp.Add(u)) stack.Push(u);
            seen.UnionWith(comp);
            var attach = comp.SelectMany(x => adj[x]).Where(inH.Contains).ToHashSet();
            // A path from one attachment through the component to another.
            var start = attach.First();
            var first = adj[start].First(comp.Contains);
            var prev = new Dictionary<int, int> { [first] = -1 };
            var queue = new Queue<int>([first]);
            int end = -1, last = -1;
            while (queue.Count > 0 && end < 0)
            {
                var x = queue.Dequeue();
                foreach (var u in adj[x])
                {
                    if (inH.Contains(u) && u != start) { end = u; last = x; break; }
                    if (comp.Contains(u) && !prev.ContainsKey(u)) { prev[u] = x; queue.Enqueue(u); }
                }
            }
            var path = new List<int> { end };
            for (var x = last; x != -1; x = prev[x]) path.Add(x);
            path.Add(start);
            path.Reverse();
            result.Add((attach, path));
        }
        return result;
    }

    /// <summary>Steinitz: the graph of a 3-polytope is exactly a simple planar 3-connected graph. Returns the connectivity when both conditions hold.</summary>
    public static int SteinitzNecessary(List<int>[] adj)
    {
        var k = Connectivity(adj);
        if (k < 3) throw new PolytopeRefusal(PolytopeCodes.Not3Connected, $"The graph is {k}-connected, not 3-connected.");
        if (IsPlanar(adj) != true) throw new PolytopeRefusal(PolytopeCodes.Nonplanar, "The graph is not planar.");
        return k;
    }

    /// <summary>
    /// The Tutte embedding: the outer cycle is fixed at the given points and every other vertex is the average of its neighbors, solved exactly.
    /// The outer polygon must be strictly convex, and no two edges of the drawing may cross or share an interior point.
    /// </summary>
    public static Q5[][] Tutte(List<int>[] adj, IReadOnlyList<int> outer, IReadOnlyList<Q5[]> outerPoints)
    {
        var n = adj.Length;
        var m = outer.Count;
        for (var i = 0; i < m; i++)
        {
            var turn = Cross(outerPoints[i], outerPoints[(i + 1) % m], outerPoints[(i + 2) % m]);
            var first = Cross(outerPoints[0], outerPoints[1], outerPoints[2]);
            if (turn.IsZero || turn.Sign != first.Sign) throw new PolytopeRefusal(PolytopeCodes.OuterFaceNotConvex, "The outer cycle is not placed as a strictly convex polygon.");
        }
        var interior = Enumerable.Range(0, n).Where(v => !outer.Contains(v)).ToList();
        var index = interior.Select((v, i) => (v, i)).ToDictionary(x => x.v, x => x.i);
        var pos = new Q5[n][];
        for (var i = 0; i < m; i++) pos[outer[i]] = outerPoints[i];
        for (var axis = 0; axis < 2; axis++)
        {
            var rows = interior.Select(_ => Enumerable.Repeat(Q5.Zero, interior.Count).ToArray()).ToList();
            var rhs = interior.Select(_ => Q5.Zero).ToList();
            foreach (var v in interior)
            {
                var r = index[v];
                rows[r][r] = Q5.Of(adj[v].Count);
                foreach (var u in adj[v])
                {
                    if (index.TryGetValue(u, out var c)) rows[r][c] -= Q5.One;
                    else rhs[r] += pos[u][axis];
                }
            }
            var sol = interior.Count == 0 ? [] : ExactLinear.Solve(rows, rhs) ?? throw new PolytopeRefusal(PolytopeCodes.TutteCheckFailed, "The Tutte system is singular; the graph is not connected to the outer cycle.");
            foreach (var v in interior) { pos[v] ??= new Q5[2]; pos[v][axis] = sol[index[v]]; }
        }
        CheckDrawing(adj, pos);
        return pos;
    }

    private static Q5 Cross(Q5[] a, Q5[] b, Q5[] c) => (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);

    /// <summary>Raises tutte-check-failed when two vertices coincide or two edges without a common end meet, or two edges with a common end overlap.</summary>
    public static void CheckDrawing(List<int>[] adj, IReadOnlyList<Q5[]> pos)
    {
        var keys = new HashSet<string>();
        if (!pos.All(p => keys.Add(ExactLinear.Key(p)))) throw new PolytopeRefusal(PolytopeCodes.TutteCheckFailed, "Two vertices are drawn at the same point.");
        var edges = Enumerable.Range(0, adj.Length).SelectMany(a => adj[a].Where(b => a < b).Select(b => (a, b))).ToList();
        for (var i = 0; i < edges.Count; i++)
            for (var j = i + 1; j < edges.Count; j++)
            {
                var (a, b) = edges[i];
                var (c, d) = edges[j];
                var shared = a == c || a == d || b == c || b == d;
                if (Meet(pos[a], pos[b], pos[c], pos[d], shared))
                    throw new PolytopeRefusal(PolytopeCodes.TutteCheckFailed, $"Edges {a}–{b} and {c}–{d} cross in the drawing.");
            }
    }

    private static bool Meet(Q5[] p, Q5[] q, Q5[] r, Q5[] s, bool shared)
    {
        var d1 = Cross(p, q, r).Sign;
        var d2 = Cross(p, q, s).Sign;
        var d3 = Cross(r, s, p).Sign;
        var d4 = Cross(r, s, q).Sign;
        if (shared)
        {
            // Two edges from one vertex overlap only when collinear and pointing the same way.
            if (d1 != 0 || d2 != 0) return false;
            var common = ExactLinear.Key(p) == ExactLinear.Key(r) || ExactLinear.Key(p) == ExactLinear.Key(s) ? p : q;
            var u = ExactLinear.Sub(ExactLinear.Key(common) == ExactLinear.Key(p) ? q : p, common);
            var v = ExactLinear.Sub(ExactLinear.Key(common) == ExactLinear.Key(r) ? s : r, common);
            return ExactLinear.Dot(u, v).Sign > 0;
        }
        if (d1 * d2 < 0 && d3 * d4 < 0) return true;
        bool On(Q5[] a, Q5[] b, Q5[] x) => x[0] >= Min(a[0], b[0]) && x[0] <= Max(a[0], b[0]) && x[1] >= Min(a[1], b[1]) && x[1] <= Max(a[1], b[1]);
        return (d1 == 0 && On(p, q, r)) || (d2 == 0 && On(p, q, s)) || (d3 == 0 && On(r, s, p)) || (d4 == 0 && On(r, s, q));
    }

    private static Q5 Min(Q5 a, Q5 b) => a < b ? a : b;
    private static Q5 Max(Q5 a, Q5 b) => a > b ? a : b;

    // ---- rigidity -------------------------------------------------------------------------------------------------------------------------------

    /// <summary>The rank of the rigidity matrix and the rank of a rigid framework, dn − d(d+1)/2, both exact over Q(√5).</summary>
    public static (int Rank, int Needed) Rigidity(IReadOnlyList<Q5[]> joints, IEnumerable<(int A, int B)> bars)
    {
        var d = joints[0].Length;
        var n = joints.Count;
        var span = ExactLinear.Rank(joints.Skip(1).Select(p => ExactLinear.Sub(p, joints[0])).ToList(), d);
        if (span < d) throw new PolytopeRefusal(PolytopeCodes.DegenerateFramework, $"The joints span a {span}-dimensional affine subspace, not all of R^{d}.");
        var rows = bars.Select(e =>
        {
            var row = Enumerable.Repeat(Q5.Zero, d * n).ToArray();
            for (var k = 0; k < d; k++)
            {
                var diff = joints[e.A][k] - joints[e.B][k];
                row[e.A * d + k] = diff;
                row[e.B * d + k] = -diff;
            }
            return row;
        }).ToList();
        return (ExactLinear.Rank(rows, d * n), d * n - d * (d + 1) / 2);
    }

    // ---- the Dehn invariant -------------------------------------------------------------------------------------------------------------------

    public sealed record DehnResult(bool? IsZero, IReadOnlyList<(Rational Cos, int Edges)> Classes, string Detail);

    /// <summary>
    /// The Dehn invariant Σ ℓ_e ⊗ θ_e in R ⊗ (R/πQ) of a 3-polytope. Each dihedral angle has cos θ = −n₁·n₂ / (|n₁||n₂|); a rational cosine in
    /// {0, ±1/2, ±1} means θ ∈ πQ (Niven), so the edge contributes nothing. Other rational cosines are grouped by |cos θ|, with θ and π − θ opposite
    /// in R/πQ. Edge lengths √(ℓ²) are split by square-free part, which are independent over Q. One class with a nonzero coefficient gives D ≠ 0;
    /// two or more give rational-multiple-undecided.
    /// </summary>
    public static DehnResult Dehn(ExactPolytope p)
    {
        if (p.Ambient != 3 || !p.IsFullDimensional) throw new PolytopeRefusal(PolytopeCodes.Dimension, "The Dehn invariant is computed for full-dimensional polytopes in R^3.");
        var lattice = p.Lattice();
        var classes = new Dictionary<Rational, Dictionary<BigInteger, Rational>>();
        var counts = new Dictionary<Rational, int>();
        foreach (var (a, b) in lattice.Edges)
        {
            var facets = Enumerable.Range(0, p.Facets.Count).Where(f => p.Incidence[f].Contains(a) && p.Incidence[f].Contains(b)).ToList();
            var n1 = p.Facets[facets[0]].A;
            var n2 = p.Facets[facets[1]].A;
            var dot = ExactLinear.Dot(n1, n2);
            var cos2 = dot * dot / (ExactLinear.Dot(n1, n1) * ExactLinear.Dot(n2, n2));
            if (!cos2.IsRational || Q5.RationalSqrt(cos2.A) is not { } absCos)
                throw new PolytopeRefusal(PolytopeCodes.IrrationalCos, $"The dihedral angle at edge {a}–{b} has cos² θ = {cos2}, so cos θ is not rational.");
            var cos = dot.Sign > 0 ? -absCos : absCos;
            counts[cos] = counts.GetValueOrDefault(cos) + 1;
            if (absCos.Numerator.IsZero || absCos == new Rational(1, 2) || absCos == Rational.One) continue;
            var sign = cos.Numerator.Sign > 0 ? Rational.One : -Rational.One;
            var length2 = ExactLinear.Dot(ExactLinear.Sub(p.Vertices[a], p.Vertices[b]), ExactLinear.Sub(p.Vertices[a], p.Vertices[b]));
            if (!length2.IsRational) throw new PolytopeRefusal(PolytopeCodes.AlgebraicField, "An edge length is not the square root of a rational.");
            var (kernel, coefficient) = SquareFree(length2.A);
            if (!classes.TryGetValue(absCos, out var byKernel)) classes[absCos] = byKernel = [];
            byKernel[kernel] = byKernel.GetValueOrDefault(kernel, Rational.Zero) + sign * coefficient;
        }
        var live = classes.Where(c => c.Value.Values.Any(v => !v.Numerator.IsZero)).Select(c => c.Key).ToList();
        var list = counts.OrderBy(c => c.Key).Select(c => (c.Key, c.Value)).ToList();
        if (live.Count == 0) return new(true, list, "Every dihedral angle is a rational multiple of π, or the contributions cancel, so D = 0.");
        if (live.Count == 1) return new(false, list, $"The angle with |cos θ| = {live[0]} is not a rational multiple of π and has a nonzero length coefficient, so D ≠ 0.");
        throw new PolytopeRefusal(PolytopeCodes.RationalMultipleUndecided, $"{live.Count} angle classes are irrational multiples of π; whether they are rationally dependent is not decided.");
    }

    /// <summary>√(p/q) = c·√s with s square-free and c rational.</summary>
    public static (BigInteger Kernel, Rational Coefficient) SquareFree(Rational value)
    {
        var m = value.Numerator * value.Denominator;
        BigInteger kernel = 1, outside = 1;
        for (BigInteger f = 2; f * f <= m; f++)
        {
            if (f > 1_000_000) throw new PolytopeRefusal(PolytopeCodes.SizeCapExceeded, "The edge length is too large to factor.");
            while (m % (f * f) == 0) { m /= f * f; outside *= f; }
            if (m % f == 0) { m /= f; kernel *= f; }
        }
        kernel *= m;
        return (kernel, new Rational(outside, value.Denominator));
    }
}
