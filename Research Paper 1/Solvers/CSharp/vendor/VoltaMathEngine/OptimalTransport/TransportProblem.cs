using VoltaMathEngine.Numerics;
using System.Collections.Immutable;
using VoltaMathEngine.NumericalMethods;

namespace VoltaMathEngine.OptimalTransport;

/// <summary>
/// The exact solution of a discrete Kantorovich problem: min ⟨C, P⟩ over P ≥ 0 with row sums a and column sums b. Every number is an exact
/// rational; the plan is a vertex of the transport polytope and the potentials satisfy f₁ = 0.
/// </summary>
internal sealed record TransportSolution(
    Rational Value,
    Rational[,] Plan,
    Rational[] F,
    Rational[] G,
    ImmutableArray<(int Row, int Column)> Support,
    bool Certified,
    bool PlanUnique,
    bool? DualUnique,
    bool SupportIsForest,
    int Pivots)
{
    internal int Rows => Plan.GetLength(0);
    internal int Columns => Plan.GetLength(1);

    /// <summary>The source atoms the plan splits between two or more targets.</summary>
    internal IEnumerable<int> SplitSources => Enumerable.Range(0, Rows).Where(i => Enumerable.Range(0, Columns).Count(j => Plan[i, j] > Rational.Zero) > 1);
}

/// <summary>
/// The discrete Kantorovich problem solved by the engine's exact simplex method, with its certificate checked again in exact arithmetic and exact
/// tests for uniqueness of the plan and of the potentials. No network-flow or assignment algorithm is used.
/// </summary>
internal static class TransportProblem
{
    /// <summary>The largest number of plan entries the exact solver accepts; the simplex method takes at most 60 variables.</summary>
    internal const int MaximumCells = LinearProgramming.MaximumVariables;

    internal static void CheckMeasures(IReadOnlyList<Rational> a, IReadOnlyList<Rational> b)
    {
        if (a.Count == 0 || b.Count == 0) throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, "Each measure needs at least one atom.");
        for (var i = 0; i < a.Count; i++) if (a[i] < Rational.Zero) throw new TransportRefusal(OptimalTransportCodes.NegativeWeight, $"Weight {i + 1} of the first measure is negative.");
        for (var j = 0; j < b.Count; j++) if (b[j] < Rational.Zero) throw new TransportRefusal(OptimalTransportCodes.NegativeWeight, $"Weight {j + 1} of the second measure is negative.");
        var ma = Sum(a);
        var mb = Sum(b);
        if (ma != mb) throw new TransportRefusal(OptimalTransportCodes.MarginalMismatch, $"The first measure has mass {ma} and the second has mass {mb}; a transport plan needs equal masses.");
        if (ma == Rational.Zero) throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, "Both measures have mass 0.");
    }

    internal static Rational Sum(IEnumerable<Rational> values) => values.Aggregate(Rational.Zero, (s, v) => s + v);

    /// <summary>Solves the problem and certifies the answer. Throws a refusal for a size above the cap or a solver failure.</summary>
    internal static TransportSolution Solve(IReadOnlyList<Rational> a, IReadOnlyList<Rational> b, Rational[,] cost, bool testUniqueness = true)
    {
        CheckMeasures(a, b);
        int n = a.Count, m = b.Count;
        if (cost.GetLength(0) != n || cost.GetLength(1) != m)
            throw new TransportRefusal(OptimalTransportCodes.InvalidArgument, $"The cost matrix is {cost.GetLength(0)}×{cost.GetLength(1)} but the measures have {n} and {m} atoms.");
        if (n * m > MaximumCells)
            throw new TransportRefusal(OptimalTransportCodes.SizeCapExceeded, $"The plan has {n}×{m} = {n * m} entries; the exact solver accepts at most {MaximumCells}.");

        var objective = new Rational[n * m];
        for (var i = 0; i < n; i++) for (var j = 0; j < m; j++) objective[i * m + j] = cost[i, j];
        var constraints = MarginalConstraints(a, b);
        var lp = LinearProgramming.Minimize(objective, constraints);
        if (lp.Status == LpStatus.ResourceLimit) throw new TransportRefusal(OptimalTransportCodes.IterationLimit, lp.Diagnostic ?? "The simplex method reached its pivot limit.");
        if (lp.Status != LpStatus.Optimal) throw new TransportRefusal(OptimalTransportCodes.LpStatus(lp.Status), $"The simplex method returned status {(int)lp.Status} ({lp.Status}): {lp.Diagnostic}");

        var plan = new Rational[n, m];
        for (var i = 0; i < n; i++) for (var j = 0; j < m; j++) plan[i, j] = lp.X[i * m + j];
        var f = new Rational[n];
        var g = new Rational[m];
        for (var i = 0; i < n; i++) f[i] = lp.Duals[i];
        for (var j = 0; j < m; j++) g[j] = lp.Duals[n + j];
        var shift = f[0];
        for (var i = 0; i < n; i++) f[i] -= shift;
        for (var j = 0; j < m; j++) g[j] += shift;

        var support = ImmutableArray.CreateBuilder<(int, int)>();
        for (var i = 0; i < n; i++) for (var j = 0; j < m; j++) if (plan[i, j] > Rational.Zero) support.Add((i, j));
        var certified = Certify(a, b, cost, plan, f, g, out var value);
        if (!certified) throw new TransportRefusal(OptimalTransportCodes.ResidualAboveTolerance, "The plan and potentials returned by the simplex method failed the exact optimality check.");

        var forest = IsForest(n, m, support);
        var unique = !testUniqueness || PlanIsUnique(a, b, cost, plan, f, g, forest);
        bool? dualUnique = testUniqueness ? DualIsUnique(n, m, cost, f, g, support) : null;
        return new TransportSolution(value, plan, f, g, support.ToImmutable(), certified, unique, dualUnique, forest, lp.Pivots);
    }

    internal static List<LpConstraint> MarginalConstraints(IReadOnlyList<Rational> a, IReadOnlyList<Rational> b, int width = -1, int offset = 0)
    {
        int n = a.Count, m = b.Count;
        if (width < 0) width = n * m;
        var constraints = new List<LpConstraint>(n + m);
        for (var i = 0; i < n; i++)
        {
            var row = Enumerable.Repeat(Rational.Zero, width).ToArray();
            for (var j = 0; j < m; j++) row[offset + i * m + j] = Rational.One;
            constraints.Add(new([.. row], LpRelation.Equal, a[i]));
        }
        for (var j = 0; j < m; j++)
        {
            var column = Enumerable.Repeat(Rational.Zero, width).ToArray();
            for (var i = 0; i < n; i++) column[offset + i * m + j] = Rational.One;
            constraints.Add(new([.. column], LpRelation.Equal, b[j]));
        }
        return constraints;
    }

    /// <summary>
    /// The exact optimality certificate: P ≥ 0 with the right marginals, f_i + g_j ≤ C_ij everywhere, equality wherever P_ij &gt; 0, and
    /// ⟨C, P⟩ = Σ f_i a_i + Σ g_j b_j. Any wrong plan or wrong potential fails one of these.
    /// </summary>
    internal static bool Certify(IReadOnlyList<Rational> a, IReadOnlyList<Rational> b, Rational[,] cost, Rational[,] plan, Rational[] f, Rational[] g, out Rational value)
    {
        int n = a.Count, m = b.Count;
        value = Rational.Zero;
        var dual = Rational.Zero;
        for (var i = 0; i < n; i++) dual += f[i] * a[i];
        for (var j = 0; j < m; j++) dual += g[j] * b[j];
        for (var i = 0; i < n; i++)
        {
            var row = Rational.Zero;
            for (var j = 0; j < m; j++)
            {
                if (plan[i, j] < Rational.Zero) return false;
                if (f[i] + g[j] > cost[i, j]) return false;
                if (plan[i, j] > Rational.Zero && f[i] + g[j] != cost[i, j]) return false;
                row += plan[i, j];
                value += cost[i, j] * plan[i, j];
            }
            if (row != a[i]) return false;
        }
        for (var j = 0; j < m; j++)
        {
            var column = Rational.Zero;
            for (var i = 0; i < n; i++) column += plan[i, j];
            if (column != b[j]) return false;
        }
        return value == dual;
    }

    /// <summary>Whether the support, as edges of the bipartite graph on rows and columns, has no cycle. A vertex of the transport polytope does.</summary>
    internal static bool IsForest(int n, int m, IEnumerable<(int Row, int Column)> support)
    {
        var parent = Enumerable.Range(0, n + m).ToArray();
        int Find(int x) { while (parent[x] != x) x = parent[x] = parent[parent[x]]; return x; }
        foreach (var (i, j) in support)
        {
            int r = Find(i), s = Find(n + j);
            if (r == s) return false;
            parent[r] = s;
        }
        return true;
    }

    /// <summary>The largest plan for which the range of every entry over the optimal face is computed (two exact linear programs per cell).</summary>
    internal const int FaceRangeCells = 16;

    /// <summary>
    /// The smallest and largest value of each entry P_ij over all optimal plans. Every optimal plan lives on the cells of zero reduced cost
    /// C_ij − f_i − g_j for the optimal potentials, and every plan there with marginals a and b is optimal, so each range is a pair of exact
    /// linear programs over those cells; every other entry is 0 in every optimal plan.
    /// </summary>
    internal static (Rational Low, Rational High)[,] FaceRanges(IReadOnlyList<Rational> a, IReadOnlyList<Rational> b, Rational[,] cost, Rational[] f, Rational[] g)
    {
        int n = a.Count, m = b.Count;
        var tight = new List<(int Row, int Column)>();
        for (var i = 0; i < n; i++) for (var j = 0; j < m; j++) if (cost[i, j] == f[i] + g[j]) tight.Add((i, j));
        var constraints = new List<LpConstraint>();
        for (var i = 0; i < n; i++) constraints.Add(new([.. tight.Select(c => c.Row == i ? Rational.One : Rational.Zero)], LpRelation.Equal, a[i]));
        for (var j = 0; j < m; j++) constraints.Add(new([.. tight.Select(c => c.Column == j ? Rational.One : Rational.Zero)], LpRelation.Equal, b[j]));
        var ranges = new (Rational, Rational)[n, m];
        for (var i = 0; i < n; i++) for (var j = 0; j < m; j++) ranges[i, j] = (Rational.Zero, Rational.Zero);
        for (var k = 0; k < tight.Count; k++)
        {
            var direction = tight.Select((_, t) => t == k ? Rational.One : Rational.Zero).ToArray();
            var low = LinearProgramming.Minimize(direction, constraints);
            var high = LinearProgramming.Maximize(direction, constraints);
            if (low.Status != LpStatus.Optimal || high.Status != LpStatus.Optimal) throw new TransportRefusal(OptimalTransportCodes.IterationLimit, "The range over the optimal face did not finish.");
            ranges[tight[k].Row, tight[k].Column] = (low.Objective, high.Objective);
        }
        return ranges;
    }

    /// <summary>
    /// Every optimal plan vanishes where the reduced cost C_ij − f_i − g_j is positive. With Z the cells of zero reduced cost outside the support,
    /// the plan is unique exactly when the largest total mass any feasible plan on the zero-reduced-cost cells can put on Z is 0 and the support is
    /// a forest (so no other plan has the same support). The maximum is found by a second exact linear program.
    /// </summary>
    private static bool PlanIsUnique(IReadOnlyList<Rational> a, IReadOnlyList<Rational> b, Rational[,] cost, Rational[,] plan, Rational[] f, Rational[] g, bool forest)
    {
        if (!forest) return false;
        int n = a.Count, m = b.Count;
        var tight = new List<(int Row, int Column)>();
        for (var i = 0; i < n; i++) for (var j = 0; j < m; j++) if (cost[i, j] == f[i] + g[j]) tight.Add((i, j));
        if (tight.All(c => plan[c.Row, c.Column] > Rational.Zero)) return true;
        var objective = tight.Select(c => plan[c.Row, c.Column] > Rational.Zero ? Rational.Zero : Rational.One).ToArray();
        var constraints = new List<LpConstraint>();
        for (var i = 0; i < n; i++) constraints.Add(new([.. tight.Select(c => c.Row == i ? Rational.One : Rational.Zero)], LpRelation.Equal, a[i]));
        for (var j = 0; j < m; j++) constraints.Add(new([.. tight.Select(c => c.Column == j ? Rational.One : Rational.Zero)], LpRelation.Equal, b[j]));
        var lp = LinearProgramming.Maximize(objective, constraints);
        if (lp.Status != LpStatus.Optimal) throw new TransportRefusal(OptimalTransportCodes.IterationLimit, "The uniqueness test did not finish: " + lp.Diagnostic);
        return lp.Objective == Rational.Zero;
    }

    /// <summary>
    /// By complementary slackness every optimal pair of potentials is tight on the support of any one optimal plan. The support splits rows and columns into components; one
    /// component is pinned by f₁ = 0 and each other may shift by s (f up, g down) as long as every reduced cost stays non-negative. Those
    /// constraints s_k − s_l ≤ r form a difference system, and the potentials are unique exactly when every shortest path in it, both ways, is 0.
    /// </summary>
    private static bool DualIsUnique(int n, int m, Rational[,] cost, Rational[] f, Rational[] g, IEnumerable<(int Row, int Column)> support)
    {
        var parent = Enumerable.Range(0, n + m).ToArray();
        int Find(int x) { while (parent[x] != x) x = parent[x] = parent[parent[x]]; return x; }
        foreach (var (i, j) in support) parent[Find(i)] = Find(n + j);
        var roots = Enumerable.Range(0, n + m).Select(Find).Distinct().ToList();
        if (roots.Count == 1) return true;
        var index = roots.Select((r, k) => (r, k)).ToDictionary(p => p.r, p => p.k);
        var k0 = index[Find(0)];
        var count = roots.Count;
        // dist[u, v]: the least total reduced cost of a path u → v; an edge l → k with weight r encodes s_k ≤ s_l + r.
        var dist = new Rational?[count, count];
        for (var u = 0; u < count; u++) dist[u, u] = Rational.Zero;
        for (var i = 0; i < n; i++)
            for (var j = 0; j < m; j++)
            {
                int k = index[Find(i)], l = index[Find(n + j)];
                if (k == l) continue;
                var r = cost[i, j] - f[i] - g[j];
                // f_i + s_k + g_j − s_l ≤ C_ij  ⇔  s_k − s_l ≤ r: an edge l → k.
                if (dist[l, k] is not { } d || r < d) dist[l, k] = r;
            }
        for (var w = 0; w < count; w++)
            for (var u = 0; u < count; u++)
                for (var v = 0; v < count; v++)
                    if (dist[u, w] is { } x && dist[w, v] is { } y && (dist[u, v] is not { } z || x + y < z)) dist[u, v] = x + y;
        for (var k = 0; k < count; k++)
        {
            if (k == k0) continue;
            if (dist[k0, k] is not { } up || up != Rational.Zero) return false;
            if (dist[k, k0] is not { } down || down != Rational.Zero) return false;
        }
        return true;
    }
}
