namespace VoltaMathEngine.LinearAlgebra.Sparse;

/// <summary>The fill-reducing orderings this engine has. Each is named for the algorithm it really runs.</summary>
public enum SparseOrderingKind { Natural, ReverseCuthillMcKee, MinimumDegree, ApproximateMinimumDegree, NestedDissection }

/// <summary>An ordering, its name, and the symmetric pattern it was computed on. Order[k] is the original index placed at position k.</summary>
public sealed record SparseOrdering(SparseOrderingKind Kind, string Name, int[] Order, string Pattern);

/// <summary>
/// Fill-reducing orderings on the symmetric pattern of A + Aᵀ.
/// Reverse Cuthill–McKee (George and Liu) reduces the bandwidth, starting each component from a pseudo-peripheral node.
/// Minimum degree eliminates, at each step, a node of least degree in the explicit elimination graph, ties going to the lowest index.
/// It keeps the elimination graph itself rather than a quotient graph, so it is the plain minimum-degree rule.
/// Approximate minimum degree (Amestoy, Davis and Duff, 1996) works on the quotient graph: an eliminated node becomes an element, elements reached
/// from the pivot are absorbed, nodes with the same quotient-graph adjacency are merged into supervariables, and each degree is replaced by the
/// Amestoy–Davis–Duff upper bound. It does not do aggressive absorption or dense-row removal.
/// Nested dissection (George, 1973) splits each connected piece at the middle level of a breadth-first level structure from a pseudo-peripheral node,
/// orders the two halves recursively and the separator last, and orders pieces of at most <see cref="SparseOrderings.DissectionLeafSize"/> nodes by
/// approximate minimum degree.
/// </summary>
public static class SparseOrderings
{
    /// <summary>Nested dissection stops splitting at this many nodes and orders the piece by approximate minimum degree.</summary>
    public const int DissectionLeafSize = 64;

    public static string NameOf(SparseOrderingKind kind) => kind switch
    {
        SparseOrderingKind.Natural => "natural",
        SparseOrderingKind.ReverseCuthillMcKee => "reverse Cuthill–McKee",
        SparseOrderingKind.ApproximateMinimumDegree => "approximate minimum degree (quotient graph)",
        SparseOrderingKind.NestedDissection => "nested dissection (level-structure separators)",
        _ => "minimum degree (explicit elimination graph)",
    };

    public static SparseOrdering Compute(CsrMatrix a, SparseOrderingKind kind)
    {
        if (!a.IsSquare) throw new ArgumentException("An ordering needs a square matrix.", nameof(a));
        var adjacency = SymmetricPattern(a);
        var order = kind switch
        {
            SparseOrderingKind.Natural => Enumerable.Range(0, a.Rows).ToArray(),
            SparseOrderingKind.ReverseCuthillMcKee => ReverseCuthillMcKee(adjacency),
            SparseOrderingKind.ApproximateMinimumDegree => ApproximateMinimumDegree(adjacency),
            SparseOrderingKind.NestedDissection => NestedDissection(adjacency),
            _ => MinimumDegree(adjacency),
        };
        return new(kind, NameOf(kind), order, "A + Aᵀ, diagonal ignored");
    }

    /// <summary>The off-diagonal neighbours of each node in the pattern of A + Aᵀ, sorted.</summary>
    internal static int[][] SymmetricPattern(CsrMatrix a)
    {
        var sets = new SortedSet<int>[a.Rows];
        for (var i = 0; i < a.Rows; i++) sets[i] = [];
        var ptr = a.PointerArray;
        var col = a.ColumnArray;
        for (var i = 0; i < a.Rows; i++)
            for (var p = ptr[i]; p < ptr[i + 1]; p++)
            {
                var j = col[p];
                if (j == i) continue;
                sets[i].Add(j);
                sets[j].Add(i);
            }
        return [.. sets.Select(static s => s.ToArray())];
    }

    internal static int[] ReverseCuthillMcKee(int[][] adjacency)
    {
        var n = adjacency.Length;
        var visited = new bool[n];
        var order = new List<int>(n);
        for (var seed = 0; seed < n; seed++)
        {
            if (visited[seed]) continue;
            var start = PseudoPeripheral(adjacency, seed);
            var queue = new Queue<int>();
            queue.Enqueue(start);
            visited[start] = true;
            while (queue.Count > 0)
            {
                var v = queue.Dequeue();
                order.Add(v);
                foreach (var w in adjacency[v].Where(w => !visited[w]).OrderBy(w => adjacency[w].Length).ThenBy(static w => w))
                {
                    visited[w] = true;
                    queue.Enqueue(w);
                }
            }
        }
        order.Reverse();
        return [.. order];
    }

    /// <summary>George and Liu's pseudo-peripheral node: breadth-first search from the last level's least-degree node until the eccentricity stops growing.</summary>
    private static int PseudoPeripheral(int[][] adjacency, int start)
    {
        var (levels, last) = Levels(adjacency, start);
        while (true)
        {
            var candidate = last.OrderBy(w => adjacency[w].Length).ThenBy(static w => w).First();
            var (next, nextLast) = Levels(adjacency, candidate);
            if (next <= levels) return start;
            (start, levels, last) = (candidate, next, nextLast);
        }
    }

    private static (int Depth, List<int> Last) Levels(int[][] adjacency, int start)
    {
        var depth = new Dictionary<int, int> { [start] = 0 };
        var level = new List<int> { start };
        var count = 0;
        while (true)
        {
            var next = new List<int>();
            foreach (var v in level)
                foreach (var w in adjacency[v])
                    if (depth.TryAdd(w, count + 1)) next.Add(w);
            if (next.Count == 0) return (count, level);
            level = next;
            count++;
        }
    }

    internal static int[] MinimumDegree(int[][] adjacency)
    {
        var n = adjacency.Length;
        var graph = adjacency.Select(static a => new HashSet<int>(a)).ToArray();
        var eliminated = new bool[n];
        var order = new int[n];
        for (var step = 0; step < n; step++)
        {
            var best = -1;
            for (var v = 0; v < n; v++)
                if (!eliminated[v] && (best < 0 || graph[v].Count < graph[best].Count)) best = v;
            order[step] = best;
            eliminated[best] = true;
            var neighbours = graph[best].ToArray();
            foreach (var u in neighbours)
            {
                graph[u].Remove(best);
                foreach (var w in neighbours)
                    if (w != u) graph[u].Add(w);
            }
            graph[best].Clear();
        }
        return order;
    }

    /// <summary>
    /// Approximate minimum degree on the quotient graph. Each uneliminated supervariable i keeps the variables it is still joined to directly (A_i),
    /// the elements it belongs to (E_i), a weight (how many original nodes it stands for) and an upper bound on its external degree. Eliminating the
    /// pivot p turns it into an element whose variable list L_p is A_p together with the lists of the elements in E_p, and absorbs those elements. For
    /// each i in L_p the bound is min(n − k − |i|, d_i + |L_p \ i|, |A_i \ i| + |L_p \ i| + Σ |L_e \ L_p|) over the other elements e of i, with
    /// |L_e \ L_p| found by one pass over L_p. An element with L_e ⊆ L_p is absorbed into p. Variables of L_p with the same A and E afterwards are
    /// indistinguishable and are merged; a supervariable is ordered as a block. Ties go to the lowest index.
    /// </summary>
    internal static int[] ApproximateMinimumDegree(int[][] adjacency)
    {
        var n = adjacency.Length;
        var direct = new HashSet<int>[n];
        var elements = new HashSet<int>[n];
        var list = new List<int>?[n];
        var members = new List<int>[n];
        var weight = new int[n];
        var degree = new int[n];
        var alive = new bool[n];
        var isElement = new bool[n];
        var queue = new SortedSet<(int Degree, int Node)>();
        for (var i = 0; i < n; i++)
        {
            direct[i] = [.. adjacency[i]];
            elements[i] = [];
            members[i] = [i];
            weight[i] = 1;
            degree[i] = adjacency[i].Length;
            alive[i] = true;
            queue.Add((degree[i], i));
        }

        var order = new List<int>(n);
        var remaining = n;
        var external = new Dictionary<int, int>();
        while (queue.Count > 0)
        {
            var (_, p) = queue.Min;
            queue.Remove(queue.Min);
            order.AddRange(members[p]);
            remaining -= weight[p];
            alive[p] = false;

            var pivotList = new HashSet<int>();
            foreach (var v in direct[p])
                if (alive[v]) pivotList.Add(v);
            foreach (var e in elements[p])
            {
                if (!isElement[e]) continue;
                foreach (var v in list[e]!)
                    if (alive[v]) pivotList.Add(v);
                isElement[e] = false;
                list[e] = null;
            }
            direct[p].Clear();
            elements[p].Clear();
            isElement[p] = true;
            list[p] = [.. pivotList];
            var pivotWeight = 0;
            foreach (var v in pivotList) pivotWeight += weight[v];

            foreach (var i in pivotList)
            {
                direct[i].Remove(p);
                direct[i].ExceptWith(pivotList);
                direct[i].RemoveWhere(v => !alive[v]);
                elements[i].RemoveWhere(e => !isElement[e]);
                elements[i].Add(p);
            }

            external.Clear();
            foreach (var i in pivotList)
                foreach (var e in elements[i])
                {
                    if (e == p) continue;
                    if (!external.TryGetValue(e, out var w))
                    {
                        list[e]!.RemoveAll(v => !alive[v]);
                        w = 0;
                        foreach (var v in list[e]!) w += weight[v];
                    }
                    external[e] = w - weight[i];
                }
            foreach (var (e, w) in external)
                if (w <= 0)
                {
                    isElement[e] = false;
                    list[e] = null;
                }

            foreach (var i in pivotList)
            {
                elements[i].RemoveWhere(e => !isElement[e]);
                var directWeight = 0;
                foreach (var v in direct[i]) directWeight += weight[v];
                var outside = 0;
                foreach (var e in elements[i])
                    if (e != p) outside += external[e];
                var others = pivotWeight - weight[i];
                var bound = Math.Min(remaining - weight[i], Math.Min(degree[i] + others, directWeight + others + outside));
                queue.Remove((degree[i], i));
                degree[i] = Math.Max(bound, 0);
            }

            MergeIndistinguishable(pivotList, direct, elements, members, weight, degree, alive);
            foreach (var i in pivotList)
                if (alive[i]) queue.Add((degree[i], i));
        }
        return [.. order];
    }

    private static void MergeIndistinguishable(HashSet<int> pivotList, HashSet<int>[] direct, HashSet<int>[] elements, List<int>[] members, int[] weight, int[] degree, bool[] alive)
    {
        var buckets = new Dictionary<long, List<int>>();
        foreach (var i in pivotList.Order())
        {
            long hash = 0;
            foreach (var v in direct[i]) hash += v + 1;
            foreach (var e in elements[i]) hash += (long)(e + 1) * 1_000_003;
            if (!buckets.TryGetValue(hash, out var bucket)) buckets[hash] = bucket = [];
            bucket.Add(i);
        }
        foreach (var bucket in buckets.Values)
            for (var a = 0; a < bucket.Count; a++)
            {
                var i = bucket[a];
                if (!alive[i]) continue;
                for (var b = a + 1; b < bucket.Count; b++)
                {
                    var j = bucket[b];
                    if (!alive[j] || !direct[i].SetEquals(direct[j]) || !elements[i].SetEquals(elements[j])) continue;
                    weight[i] += weight[j];
                    degree[i] = Math.Max(degree[i] - weight[j], 0);
                    members[i].AddRange(members[j]);
                    alive[j] = false;
                    foreach (var v in direct[j]) direct[v].Remove(j);
                    direct[j].Clear();
                    elements[j].Clear();
                }
            }
    }

    /// <summary>
    /// Nested dissection. A piece of the graph is split into its connected components. A component larger than the leaf size is cut at the middle level
    /// m of a level structure rooted at a pseudo-peripheral node of the component; separator nodes with no neighbour beyond level m are moved to the
    /// near side, which keeps the cut a separator. The near side, then the far side, are ordered recursively, and the separator goes last.
    /// </summary>
    internal static int[] NestedDissection(int[][] adjacency)
    {
        var n = adjacency.Length;
        var order = new List<int>(n);
        var inPiece = new int[n];
        Array.Fill(inPiece, -1);
        var stamp = 0;
        var stack = new Stack<(int[] Nodes, bool Emit)>();
        stack.Push((Enumerable.Range(0, n).ToArray(), false));
        while (stack.Count > 0)
        {
            var (nodes, emit) = stack.Pop();
            if (emit)
            {
                order.AddRange(nodes);
                continue;
            }
            if (nodes.Length <= DissectionLeafSize)
            {
                order.AddRange(LeafOrder(adjacency, nodes));
                continue;
            }
            var id = ++stamp;
            foreach (var v in nodes) inPiece[v] = id;
            var components = Components(adjacency, nodes, inPiece, id);
            if (components.Count > 1)
            {
                for (var c = components.Count - 1; c >= 0; c--) stack.Push((components[c], false));
                continue;
            }
            var (near, far, separator) = Bisect(adjacency, nodes, inPiece, id);
            if (separator is null)
            {
                order.AddRange(LeafOrder(adjacency, nodes));
                continue;
            }
            stack.Push((separator, true));
            stack.Push((far, false));
            stack.Push((near, false));
        }
        return [.. order];
    }

    private static int[] LeafOrder(int[][] adjacency, int[] nodes)
    {
        var local = new Dictionary<int, int>(nodes.Length);
        for (var k = 0; k < nodes.Length; k++) local[nodes[k]] = k;
        var sub = new int[nodes.Length][];
        for (var k = 0; k < nodes.Length; k++)
            sub[k] = [.. adjacency[nodes[k]].Where(local.ContainsKey).Select(w => local[w])];
        return [.. ApproximateMinimumDegree(sub).Select(k => nodes[k])];
    }

    private static List<int[]> Components(int[][] adjacency, int[] nodes, int[] inPiece, int id)
    {
        var seen = new HashSet<int>();
        var result = new List<int[]>();
        foreach (var seed in nodes)
        {
            if (!seen.Add(seed)) continue;
            var component = new List<int> { seed };
            for (var k = 0; k < component.Count; k++)
                foreach (var w in adjacency[component[k]])
                    if (inPiece[w] == id && seen.Add(w)) component.Add(w);
            result.Add([.. component]);
        }
        return result;
    }

    private static (int[] Near, int[] Far, int[]? Separator) Bisect(int[][] adjacency, int[] nodes, int[] inPiece, int id)
    {
        int Degree(int v) => adjacency[v].Count(w => inPiece[w] == id);
        var start = nodes.Min();
        var levels = LevelsWithin(adjacency, start, inPiece, id);
        while (true)
        {
            var candidate = levels[^1].OrderBy(Degree).ThenBy(static w => w).First();
            var next = LevelsWithin(adjacency, candidate, inPiece, id);
            if (next.Count <= levels.Count) break;
            levels = next;
        }
        if (levels.Count < 3) return ([], [], null);
        var middle = levels.Count / 2;
        var level = new Dictionary<int, int>(nodes.Length);
        for (var k = 0; k < levels.Count; k++)
            foreach (var v in levels[k]) level[v] = k;
        var near = new List<int>();
        var far = new List<int>();
        var separator = new List<int>();
        for (var k = 0; k < middle; k++) near.AddRange(levels[k]);
        for (var k = middle + 1; k < levels.Count; k++) far.AddRange(levels[k]);
        foreach (var v in levels[middle])
        {
            if (adjacency[v].Any(w => inPiece[w] == id && level[w] == middle + 1)) separator.Add(v);
            else near.Add(v);
        }
        return ([.. near], [.. far], [.. separator]);
    }

    private static List<List<int>> LevelsWithin(int[][] adjacency, int start, int[] inPiece, int id)
    {
        var seen = new HashSet<int> { start };
        var levels = new List<List<int>> { new() { start } };
        while (true)
        {
            var next = new List<int>();
            foreach (var v in levels[^1])
                foreach (var w in adjacency[v])
                    if (inPiece[w] == id && seen.Add(w)) next.Add(w);
            if (next.Count == 0) return levels;
            levels.Add(next);
        }
    }
}
