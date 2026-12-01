using System.Collections.Immutable;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.PolynomialOptimization;

/// <summary>The correlative sparsity structure: the graph edges, the fill-in of the chordal extension, the maximal cliques and the running intersection verdict.</summary>
public sealed record SparsityStructure(
    ImmutableArray<(int, int)> Edges,
    ImmutableArray<(int, int)> Fill,
    ImmutableArray<ImmutableArray<int>> Cliques,
    bool RunningIntersection,
    ImmutableArray<int>? Order);

/// <summary>The sparse and dense lower bounds at one order, with the local value and the comparison status.</summary>
public sealed record SparseResult(
    string Status,
    SparsityStructure Structure,
    double? Sparse,
    Rational? SparseExact,
    double? Dense,
    Rational? DenseExact,
    double? Local,
    ImmutableArray<int> SparseBlockSizes,
    int DenseBlockSize,
    string Detail);

/// <summary>
/// Correlative sparsity for the moment–SOS hierarchy (Waki, Kim, Kojima and Muramatsu; Laurent §8): the variable graph, a greedy minimum-degree
/// chordal extension (not a minimum fill-in), its maximal cliques, the running intersection property, and the sparse relaxation compared with the
/// dense one. Convergence of the sparse hierarchy is cited (Laurent Thm 8.9) and needs every clique's module Archimedean, which is not decided here.
/// </summary>
public static class Sparsity
{
    /// <summary>The largest clique count for which every ordering is searched for the running intersection property.</summary>
    public const int OrderingSearchCap = 8;

    /// <summary>The comparison slack: a sparse value above the dense one by less than this is solver noise.</summary>
    public const double ComparisonSlack = 2e-7;

    /// <summary>The correlative sparsity graph of f and the generators, its chordal extension and its maximal cliques.</summary>
    public static SparsityStructure Structure(ExactPolynomial f, IEnumerable<ExactPolynomial> generators)
    {
        var n = f.Variables;
        var adjacency = Enumerable.Range(0, n).Select(_ => new HashSet<int>()).ToArray();
        void Couple(IEnumerable<int> vars)
        {
            var list = vars.Distinct().ToList();
            foreach (var i in list) foreach (var j in list) if (i != j) adjacency[i].Add(j);
        }
        foreach (var m in f.Terms.Keys) Couple(Enumerable.Range(0, n).Where(i => m[i] > 0));
        foreach (var g in generators) Couple(Enumerable.Range(0, n).Where(i => g.Terms.Keys.Any(m => m[i] > 0)));
        var edges = Pairs(adjacency);

        // Greedy minimum-degree elimination: the order is a perfect elimination order of the extension.
        var work = adjacency.Select(static s => new HashSet<int>(s)).ToArray();
        var alive = new HashSet<int>(Enumerable.Range(0, n));
        var fill = new List<(int, int)>();
        var raw = new List<HashSet<int>>();
        var eliminated = new List<int>();
        while (alive.Count > 0)
        {
            var v = alive.OrderBy(u => work[u].Count).ThenBy(static u => u).First();
            var neighbours = work[v].ToList();
            foreach (var a in neighbours)
                foreach (var b in neighbours)
                    if (a < b && !work[a].Contains(b)) { work[a].Add(b); work[b].Add(a); fill.Add((a, b)); }
            raw.Add([v, .. neighbours]);
            foreach (var a in neighbours) work[a].Remove(v);
            alive.Remove(v);
            eliminated.Add(v);
        }
        var maximal = raw.Where((c, i) => !raw.Where((d, j) => j != i && (d.Count > c.Count || d.Count == c.Count && j < i)).Any(d => c.IsSubsetOf(d))).ToList();
        // Reverse elimination order of the clique creators gives a running intersection order for a chordal graph.
        maximal.Reverse();
        var cliques = maximal.Select(static c => c.OrderBy(static v => v).ToImmutableArray()).ToImmutableArray();
        var order = RunningIntersectionOrder(cliques);
        return new(edges, [.. fill], cliques, order is not null, order);
    }

    private static ImmutableArray<(int, int)> Pairs(HashSet<int>[] adjacency)
    {
        var list = new List<(int, int)>();
        for (var i = 0; i < adjacency.Length; i++) foreach (var j in adjacency[i]) if (i < j) list.Add((i, j));
        return [.. list.OrderBy(static p => p.Item1).ThenBy(static p => p.Item2)];
    }

    /// <summary>
    /// An ordering of the cliques with Iₖ ∩ (I₁ ∪ … ∪ Iₖ₋₁) ⊆ Iⱼ for some j &lt; k at every step; every ordering is searched up to
    /// <see cref="OrderingSearchCap"/> cliques, beyond that only the given order is checked. Null when none is found.
    /// </summary>
    public static ImmutableArray<int>? RunningIntersectionOrder(IReadOnlyList<ImmutableArray<int>> cliques)
    {
        var p = cliques.Count;
        bool Holds(IReadOnlyList<int> order)
        {
            var union = new HashSet<int>();
            for (var k = 0; k < order.Count; k++)
            {
                var current = cliques[order[k]];
                if (k > 0)
                {
                    var meet = current.Where(union.Contains).ToList();
                    if (!Enumerable.Range(0, k).Any(j => meet.All(cliques[order[j]].Contains))) return false;
                }
                union.UnionWith(current);
            }
            return true;
        }
        var identity = Enumerable.Range(0, p).ToArray();
        if (Holds(identity)) return [.. identity];
        if (p > OrderingSearchCap) return null;
        foreach (var permutation in Permutations(identity))
            if (Holds(permutation)) return [.. permutation];
        return null;
    }

    private static IEnumerable<int[]> Permutations(int[] items)
    {
        var a = (int[])items.Clone();
        var c = new int[a.Length];
        yield return (int[])a.Clone();
        var i = 0;
        while (i < a.Length)
        {
            if (c[i] < i)
            {
                if (i % 2 == 0) (a[0], a[i]) = (a[i], a[0]); else (a[c[i]], a[i]) = (a[i], a[c[i]]);
                yield return (int[])a.Clone();
                c[i]++;
                i = 0;
            }
            else { c[i] = 0; i++; }
        }
    }

    /// <summary>
    /// The sparse relaxation at order t: one Gram block per clique on its own monomials, each generator in every clique that contains its variables;
    /// compared with the dense relaxation and a local value. Exact lower bounds are confirmed at rationals just below the numeric values.
    /// </summary>
    public static SparseResult Relax(ExactPolynomial f, SemialgebraicSet set, int order, bool compareDense = true)
    {
        var minimum = MomentHierarchy.MinimumOrder(f, set);
        if (order < minimum)
            throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.InvalidArgument, $"the order must be at least {minimum} for this objective and set");
        var n = set.Variables;
        var generators = QuadraticModules.Generators(set, preordering: false);
        var structure = Structure(f, generators);
        if (!structure.RunningIntersection)
            return new(PolynomialOptimizationCodes.SparseNoRip, structure, null, null, null, null, null, [], 0,
                "the cliques have no running intersection ordering, so the sparse hierarchy has no convergence guarantee; use the dense relaxation");
        var sparseBlocks = new List<GramBlock>();
        var one = ExactPolynomial.Constant(n, Rational.One);
        foreach (var clique in structure.Cliques)
        {
            var inClique = new HashSet<int>(clique);
            bool Inside(Monomial m) => Enumerable.Range(0, n).All(i => m[i] == 0 || inClique.Contains(i));
            sparseBlocks.Add(new(one, [.. Monomial.UpTo(n, order).Where(Inside)]));
            foreach (var g in generators)
            {
                if (!g.Terms.Keys.All(Inside)) continue;
                var room = order - (g.Degree + 1) / 2;
                if (room >= 0) sparseBlocks.Add(new(g, [.. Monomial.UpTo(n, room).Where(Inside)]));
            }
        }
        var sparse = QuadraticModules.LowerBound(f, n, [.. sparseBlocks]);
        (double? Value, Rational? Exact, string Note) dense = (null, null, "not computed");
        var denseSize = (int)Monomial.CountUpTo(n, order);
        if (compareDense) dense = QuadraticModules.LowerBound(f, n, QuadraticModules.Blocks(n, generators, order));
        var local = NumericKernels.LocalMinimum(f, set, 2, 24, 17)?.Value;
        var sizes = sparseBlocks.Where(static b => b.IsPure).Select(static b => b.Size).ToImmutableArray();
        string status;
        string comparison;
        if (sparse.Value is { } s && dense.Value is { } d)
        {
            status = s < d - ComparisonSlack ? PolynomialOptimizationCodes.SparseWeaker : PolynomialOptimizationCodes.SparseOk;
            comparison = s < d - ComparisonSlack
                ? $"the sparse bound {s:G10} is strictly weaker than the dense bound {d:G10}"
                : $"the sparse bound {s:G10} equals the dense bound {d:G10} within {ComparisonSlack:G1} (mathematically sparse ≤ dense)";
        }
        else if (sparse.Value is { } only)
        {
            status = PolynomialOptimizationCodes.SparseOk;
            comparison = $"sparse bound {only:G10}; dense: {dense.Note}";
        }
        else
        {
            status = PolynomialOptimizationCodes.NotConverged;
            comparison = $"sparse: {sparse.Note}";
        }
        return new(status, structure, sparse.Value, sparse.Exact, dense.Value, dense.Exact, local, sizes, denseSize,
            $"{comparison}; {structure.Cliques.Length} clique(s), fill-in {structure.Fill.Length} edge(s); convergence of the sparse hierarchy needs each clique's module Archimedean (Laurent Thm 8.9), which is cited, not decided");
    }
}
