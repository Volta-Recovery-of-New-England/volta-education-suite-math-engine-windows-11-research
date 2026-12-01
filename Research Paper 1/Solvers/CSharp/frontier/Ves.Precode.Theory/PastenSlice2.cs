using System.Diagnostics;
using System.Globalization;
using System.Numerics;
using VoltaMathEngine.NumberTheory.Lattices;
using VoltaMathEngine.NumberTheory.Research.R10;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.NumberTheory.Research.Theory;

/// <summary>
/// [SLICE2 = copy of Ves.Precode.Frontier/PastenSlice.cs with a second, LP-free range oracle; see DualRanges below.
/// R106S_MODE=lp (original exact simplex per node), dual (precomputed dual vertices), check (both, asserted equal).]
/// R10.6 slice certifier: exact minimal max-norm of a Pasten derivation, by decomposing the derivation lattice along the
/// Wronskian and solving each slice with an exact-rational LP branch and bound.
///
/// Setup (all exact integers). With lin_p = c_p(a) + c_p(b) - c_p(c) and w_p = a c_p(b) - b c_p(a), the derivations are the
/// integer x with lin.x = 0, and W(x) = w.x. Column-Hermite reduction of the 2 x r matrix [lin; w] by a unimodular U gives
/// [lin; w] U = [[h11, 0, 0..], [h21, h22, 0..]], so every kernel vector is x = k x0 + B y (x0 = U e2, B = the last r - 2
/// columns of U, y in Z^(r-2)) and W(x) = k Dx with Dx = |h22|, the exact Wronskian gcd. W != 0 means k != 0, and x -> -x
/// lets us take k >= 1. The slices k are searched separately: the W = 0 sublattice is never enumerated.
///
/// Slice lower bound (LP duality): for any real t, W = (w - t lin).x, so |W| &lt;= ||x||_inf ||w - t lin||_1 and
/// ||x||_inf &gt;= k Dx / L1, L1 = min_t ||w - t lin||_1 (attained at a breakpoint t = w_p / lin_p). Slices with
/// ceil(k Dx / L1) &gt;= best are skipped. (Numerically this equals Laniewski-Muller's Cor. 4.3 bound on all 70 triples
/// tested so far; the gain comes from the exact integer search, not the relaxation.)
///
/// Slice search: does some y in Z^(r-2) satisfy |k x0 + B y|_inf &lt;= m? Depth-first over y_{d-1}, ..., y_0; at each
/// level the range of y_j is the exact min and max of y_j over the polytope with the deeper coordinates real (two-phase
/// simplex, Bland's rule, exact rationals), so no integer point is ever lost and nothing is approximated. The slice
/// minimum is found by galloping then bisection over m (feasibility is monotone in m). Every reported derivation is
/// rechecked exactly: additivity, W != 0, and max-norm.
/// </summary>
internal static class PastenSlice2
{
    public static void Run(string[] args)
    {
        var items = new List<string>();
        foreach (string s in args)
        {
            if (File.Exists(s))
            {
                items.AddRange(File.ReadAllLines(s).Select(l => l.Trim()).Where(l => l.Length > 0 && !l.StartsWith('#')));
            }
            else
            {
                items.Add(s);
            }
        }

        Console.WriteLine($"R10.6 slice certifier SLICE2 mode={Mode} (exact branch and bound over Wronskian slices): {items.Count} triples");
        foreach (string item in items)
        {
            var parts = item.Split('+', '\t', ' ');
            var t = new PastenTriple(BigInteger.Parse(parts[0], CultureInfo.InvariantCulture), BigInteger.Parse(parts[1], CultureInfo.InvariantCulture));
            var sw = Stopwatch.StartNew();
            string line;
            Deadline = Stopwatch.GetTimestamp() + (long)(TimeoutSeconds * Stopwatch.Frequency);
            try
            {
                line = Certify(t);
            }
            catch (TimeoutException e)
            {
                line = $"TIMEOUT after {TimeoutSeconds} s ({e.Message}); not certified";
            }

            Console.WriteLine($"  {t.A} + {t.B} = {t.C}: X = {t.Quality:F4}, primes {t.Primes.Count}; {line}; {sw.Elapsed.TotalSeconds:F1} s");
        }
    }

    private static readonly double TimeoutSeconds = double.TryParse(Environment.GetEnvironmentVariable("R106S_TIMEOUT"), NumberStyles.Float, CultureInfo.InvariantCulture, out double ts) ? ts : 600;
    internal static long Deadline = long.MaxValue;

    /// <summary>One search node: node budget, global deadline, and (hybrid time mode) the per-attempt time budget.</summary>
    private static void Tick(Slices s, long k, long m)
    {
        s.Nodes++;
        if (s.Nodes > s.NodeLimit)
        {
            throw new NodeBudgetException();
        }

        if ((s.Nodes & 255) == 0)
        {
            CheckClock(s, $"{s.Nodes} nodes, slice k = {k}, m = {m}");
        }
    }

    /// <summary>Deadline and time-budget check for work that is not counted in nodes (order construction, ranking).</summary>
    private static void CheckClock(Slices? s, string where)
    {
        long now = Stopwatch.GetTimestamp();
        if (now > Deadline)
        {
            throw new TimeoutException(where);
        }

        if (s is not null && now > s.TimeLimit)
        {
            s.TimeHit = true;
            throw new NodeBudgetException();
        }
    }

    /// <summary>Global deadline only (callers without a Slices, e.g. DynRanges table construction).</summary>
    internal static void CheckDeadline(string where)
    {
        if (Stopwatch.GetTimestamp() > Deadline)
        {
            throw new TimeoutException(where);
        }
    }
    private static readonly string Mode = (Environment.GetEnvironmentVariable("R106S_MODE") ?? "dual").ToLowerInvariant();

    private sealed class Slices
    {
        public required BigInteger[] X0 { get; init; }
        public required BigInteger[][] B { get; set; }   // rows = basis vectors of the W = 0 sublattice (current level order)
        public BigInteger[][] B0 = Array.Empty<BigInteger[]>();   // LLL order
        public List<(int[] P, DualRanges D)>? Cands;
        public long NodeLimit = long.MaxValue;
        public long OuterLimit = long.MaxValue;
        public long TimeLimit = long.MaxValue;   // hybrid time mode: Stopwatch timestamp ending the current attempt
        public bool TimeHit;                      // set when TimeLimit fired (an outer abort, never an adaptive inner one)
        public List<string> HybridWins = new();
        public long BudgetAborts;
        public long FastFallbacks;
        public long AbortedNodes;
        public List<string> Switches = new();
        public required BigInteger Dx { get; init; }
        public required Rational L1 { get; init; }
        public long Nodes;
        public long Lps;
        public DualRanges? Dual;
        public DynRanges? Dyn;
    }

    private static string Certify(PastenTriple t)
    {
        var s = Build(t);
        int r = t.Primes.Count;
        long best = long.MaxValue;
        BigInteger[]? bestX = null;
        long bestK = 0;
        var log = new List<string>();
        for (long k = 1; ; k++)
        {
            long lbk = CeilDiv(k * s.Dx * s.L1.Denominator, s.L1.Numerator);
            if (lbk >= best)
            {
                log.Add($"slices k >= {k}: LP bound {lbk} >= {best}");
                break;
            }

            var (m, x) = SliceMin(s, k, lbk, best);
            if (x is not null)
            {
                best = m;
                bestX = x;
                bestK = k;
                log.Add($"k={k}: min {m}");
            }
            else
            {
                log.Add($"k={k}: none below {best}");
            }
        }

        // Independent exact recheck of the reported derivation.
        long[] xl = bestX!.Select(v => (long)v).ToArray();
        BigInteger w = t.Wronskian(xl);
        if (!t.IsAdditive(xl) || w.IsZero || xl.Max(v => Math.Abs(v)) != best || BigInteger.Abs(w) != bestK * s.Dx)
        {
            throw new InvalidOperationException($"recheck failed for {t.A} + {t.B}");
        }

        return $"CERTIFIED minimal norm {best} (exact slice branch and bound; |W| = {bestK} x Dx, Dx = {s.Dx}; LP bound {CeilDiv(s.Dx * s.L1.Denominator, s.L1.Numerator)}, mode {Mode}; "
               + $"{s.Lps} range evaluations, {s.Nodes} nodes; precompute {s.Dual?.Describe ?? (s.Dyn is null ? "none" : $"dynamic tables {s.Dyn.Tables}, dual vertices {s.Dyn.Vertices}")}; order {PermUsed}{OrderNote}; native fallbacks {s.FastFallbacks}; budget aborts {s.BudgetAborts} ({s.AbortedNodes} nodes, included above); hybrid winners [{string.Join("", s.HybridWins)}]; switches [{string.Join(" | ", s.Switches)}]; {string.Join("; ", log)}), derivation ({string.Join(", ", xl)}), |W| = {BigInteger.Abs(w)}";
    }

    private static long CeilDiv(BigInteger p, BigInteger q)
    {
        BigInteger d = BigInteger.DivRem(p, q, out BigInteger rem);
        return (long)(d + (rem.Sign > 0 ? 1 : 0));
    }

    private static Slices Build(PastenTriple t)
    {
        int r = t.Primes.Count;
        var lin = new BigInteger[r];
        var w = new BigInteger[r];
        for (int i = 0; i < r; i++)
        {
            var e = new long[r];
            e[i] = 1;
            // psi(n) for the unit derivation e_i is c_i(n); W(e_i) = a c_i(b) - b c_i(a).
            BigInteger ca = Term(t.A, t.Primes[i]), cb = Term(t.B, t.Primes[i]), cc = Term(t.C, t.Primes[i]);
            lin[i] = ca + cb - cc;
            w[i] = (t.A * cb) - (t.B * ca);
            if (w[i] != t.Wronskian(e))
            {
                throw new InvalidOperationException("Wronskian coefficient mismatch");
            }
        }

        // Column Hermite reduction of [lin; w] with the unimodular U tracked (columns of U are lattice vectors).
        var M = new[] { (BigInteger[])lin.Clone(), (BigInteger[])w.Clone() };
        var U = new BigInteger[r][];
        for (int i = 0; i < r; i++)
        {
            U[i] = new BigInteger[r];
            U[i][i] = 1;
        }

        for (int row = 0; row < 2; row++)
        {
            int piv = row;
            while (true)
            {
                var nz = Enumerable.Range(piv, r - piv).Where(j => !M[row][j].IsZero).ToList();
                if (nz.Count <= 1)
                {
                    break;
                }

                int j0 = nz.MinBy(j => BigInteger.Abs(M[row][j]));
                foreach (int j in nz.Where(j => j != j0))
                {
                    BigInteger q = BigInteger.Divide(M[row][j], M[row][j0]);
                    for (int z = 0; z < 2; z++)
                    {
                        M[z][j] -= q * M[z][j0];
                    }

                    for (int z = 0; z < r; z++)
                    {
                        U[z][j] -= q * U[z][j0];
                    }
                }
            }

            int first = Enumerable.Range(piv, r - piv).First(j => !M[row][j].IsZero);
            for (int z = 0; z < 2; z++)
            {
                (M[z][piv], M[z][first]) = (M[z][first], M[z][piv]);
            }

            for (int z = 0; z < r; z++)
            {
                (U[z][piv], U[z][first]) = (U[z][first], U[z][piv]);
            }
        }

        BigInteger h22 = M[1][1];
        int sign = h22.Sign;
        var x0 = Enumerable.Range(0, r).Select(p => sign * U[p][1]).ToArray();
        var basis = Enumerable.Range(2, r - 2).Select(j => Enumerable.Range(0, r).Select(p => U[p][j]).ToArray()).ToArray();
        if (basis.Length > 0)
        {
            basis = Lll.Reduce(basis).Value!.Basis;
        }

        BigInteger dx = BigInteger.Abs(h22);
        if (Dot(lin, x0) != 0 || Dot(w, x0) != dx || basis.Any(v => Dot(lin, v) != 0 || Dot(w, v) != 0))
        {
            throw new InvalidOperationException("slice decomposition check failed");
        }

        // L1 = min over t of ||w - t lin||_1 (convex, piecewise linear: the minimum is at a breakpoint).
        Rational? l1 = null;
        for (int i = 0; i < r; i++)
        {
            if (lin[i].IsZero)
            {
                continue;
            }

            var tt = new Rational(w[i], lin[i]);
            Rational sum = Rational.Zero;
            for (int p = 0; p < r; p++)
            {
                Rational v = new Rational(w[p], 1) - (tt * new Rational(lin[p], 1));
                sum += v < Rational.Zero ? -v : v;
            }

            if (l1 is null || sum < l1.Value)
            {
                l1 = sum;
            }
        }

        var b0 = basis;
        if (basis.Length > 1 && Perm != "adaptive")
        {
            basis = Reorder(basis, x0, (double)dx * (double)l1!.Value.Denominator / (double)l1!.Value.Numerator,
                CeilDiv(dx * l1!.Value.Denominator, l1!.Value.Numerator));
        }

        var sl = new Slices { X0 = x0, B = basis, B0 = b0, Dx = dx, L1 = l1!.Value };
        if (Dvo && basis.Length > 0)
        {
            sl.Dyn = new DynRanges(x0, b0);
            PermUsed = "dynamic (first-fail)";
        }

        if (!DvoOnly && Mode != "lp" && basis.Length > 0)
        {
            sl.Dual = new DualRanges(x0, basis);
        }

        return sl;
    }

    /// <summary>
    /// Level order of the basis (any order of a lattice basis is a basis, and DualRanges needs no triangular form, so the
    /// certificate is unaffected; only the search tree changes). R106S_PERM: unset = LLL order, "rev", "seedN" (random
    /// permutation, experiments), or a comma list i_0,...,i_{d-1} (level j uses LLL vector i_j).
    /// </summary>
    private static BigInteger[][] Reorder(BigInteger[][] basis, BigInteger[] x0, double mEst, long mLb)
    {
        string pe = Perm;
        int d = basis.Length;
        int[] idx = Enumerable.Range(0, d).ToArray();
        if (pe == "lll")
        {
            return basis;
        }
        else if (pe == "knuth")
        {
            idx = KnuthOrder(basis, x0, mLb, out OrderNote);
        }
        else if (pe == "auto")
        {
            idx = AutoOrder(basis, mEst, out OrderNote);
        }
        else if (pe == "rev")
        {
            Array.Reverse(idx);
        }
        else if (pe.StartsWith("seed", StringComparison.Ordinal))
        {
            new Random(int.Parse(pe[4..], CultureInfo.InvariantCulture)).Shuffle(idx);
        }
        else
        {
            idx = pe.Split(',').Select(v => int.Parse(v, CultureInfo.InvariantCulture)).ToArray();
        }

        PermUsed = string.Join(",", idx);
        return idx.Select(i => basis[i]).ToArray();
    }

    private static string PermUsed = "lll";
    private static readonly bool NoFast = Environment.GetEnvironmentVariable("R106S_NOFAST") == "1";
    private static readonly string Perm = Environment.GetEnvironmentVariable("R106S_PERM") ?? "adaptive";
    private static readonly long AdaptBudget = long.TryParse(Environment.GetEnvironmentVariable("R106S_BUDGET"), out long ab) ? ab : 2_000_000;

    private sealed class NodeBudgetException : Exception
    {
    }

    /// <summary>
    /// Adaptive level order (default, R106S_PERM=adaptive). Each feasibility question (k, m) is first tried in the current
    /// order with a node budget (R106S_BUDGET, default 2*10^6). If the budget runs out, the attempt is discarded (its
    /// nodes stay counted), Knuth's estimator ranks the candidate orders on the tree of THIS (k, m), and the question is
    /// answered from scratch, with no budget, in the best order, which is kept for later questions. Every answer is
    /// produced by a complete exact search in some basis order, so correctness is unaffected.
    /// </summary>
    private static BigInteger[]? FeasibleA(Slices s, long k, long m)
    {
        int d = s.B.Length;
        if (s.Dyn is not null && DvoOnly)
        {
            return FeasibleDyn(s, k, m);
        }

        if (s.Dyn is not null && !InHybrid)
        {
            return FeasibleHybrid(s, k, m);
        }

        if (Perm != "adaptive" || d < 2 || Mode == "lp")
        {
            return Feasible(s, k, m);
        }

        long start = s.Nodes;
        s.NodeLimit = Math.Min(s.Nodes + AdaptBudget, s.OuterLimit);
        try
        {
            return Feasible(s, k, m);
        }
        catch (NodeBudgetException) when (s.Nodes <= s.OuterLimit && !s.TimeHit)
        {
            s.BudgetAborts++;
            s.AbortedNodes += s.Nodes - start;
        }
        finally
        {
            s.NodeLimit = s.OuterLimit;
        }

        if (s.Cands is null)
        {
            s.Cands = CandidateOrders(d).Select(p =>
            {
                CheckClock(s, $"building candidate orders, slice k = {k}, m = {m}");
                return (p, new DualRanges(s.X0, p.Select(i => s.B0[i]).ToArray()));
            }).ToList();
            if (PermUsed == "lll")
            {
                s.Dual = s.Cands[0].D;   // same basis and order as the one in use
            }
        }

        double bestEst = double.PositiveInfinity, curEst = double.NaN;
        (int[] P, DualRanges D) best = s.Cands[0];
        foreach (var c in s.Cands)
        {
            CheckClock(s, $"ranking candidate orders, slice k = {k}, m = {m}");
            double est = KnuthEstimate(c.D, d, k, m);
            if (ReferenceEquals(c.D, s.Dual))
            {
                curEst = est;
            }

            if (est < bestEst)
            {
                bestEst = est;
                best = c;
            }
        }

        if (!ReferenceEquals(best.D, s.Dual))
        {
            s.B = best.P.Select(i => s.B0[i]).ToArray();
            s.Dual = best.D;
            PermUsed = string.Join(",", best.P);
        }

        s.Switches.Add($"(k={k}, m={m}): order {string.Join(",", best.P)} est {bestEst:E2} (current {curEst:E2})");
        return Feasible(s, k, m);
    }

    private static readonly string DvoMode = Environment.GetEnvironmentVariable("R106S_DVO") ?? "";
    private static readonly bool Dvo = DvoMode is "1" or "hybrid";
    private static readonly bool DvoOnly = DvoMode == "1";
    private static readonly long HybridStart = long.TryParse(Environment.GetEnvironmentVariable("R106S_HSTART"), out long hs) ? hs : 20_000;
    private static readonly long DvoWeight = long.TryParse(Environment.GetEnvironmentVariable("R106S_DVOW"), out long dw) ? dw : 10;
    [ThreadStatic] private static bool InHybrid;

    /// <summary>
    /// Portfolio of two exact searches (R106S_DVO=hybrid): static/adaptive order (FeasibleA) and dynamic first-fail
    /// order (FeasibleDyn). Rounds t = 0, 1, ...: dynamic with node budget B_t / w, then static/adaptive with budget B_t,
    /// B_t = B_0 4^t, each attempt from scratch (aborted nodes stay counted). Whichever finishes first answers, and both
    /// are complete exact searches, so the answer is exact. If the faster strategy needs N nodes (weighted), the
    /// total is at most about (1 + 1 + 1/3) * 4 N plus the other strategy's equal share: a constant factor of the
    /// better strategy, per feasibility question.
    /// </summary>
    private static BigInteger[]? FeasibleHybrid(Slices s, long k, long m)
    {
        // Time mode (R106S_HTIME = seconds for round 0): each round gives both strategies the same wall-clock budget
        // tau_t = tau_0 4^t, so the split reflects real cost per node (dynamic nodes cost more than native static ones)
        // instead of a fixed weight. Node mode (default) is reproducible node for node; time mode is not (answers are).
        long tau = HybridTime > 0 ? Math.Max(1, (long)(HybridTime * Stopwatch.Frequency)) : 0;
        for (long budget = HybridStart; ; budget = budget > long.MaxValue / 8 ? long.MaxValue / 2 : budget * 4,
             tau = tau > long.MaxValue / 8 ? long.MaxValue / 2 : tau * 4)
        {
            long start = s.Nodes;
            if (tau > 0)
            {
                s.TimeLimit = Stopwatch.GetTimestamp() + tau;
            }
            else
            {
                s.NodeLimit = s.Nodes + Math.Max(1, budget / DvoWeight);
            }

            try
            {
                var x = FeasibleDyn(s, k, m);
                s.HybridWins.Add("D");
                return x;
            }
            catch (NodeBudgetException)
            {
                s.BudgetAborts++;
                s.AbortedNodes += s.Nodes - start;
            }
            finally
            {
                s.NodeLimit = long.MaxValue;
                s.TimeLimit = long.MaxValue;
                s.TimeHit = false;
            }

            // Static/adaptive order with an outer budget: adaptive's own 2e6 inner budget and Knuth switch still apply.
            start = s.Nodes;
            InHybrid = true;
            if (tau > 0)
            {
                s.TimeLimit = Stopwatch.GetTimestamp() + tau;
            }
            else
            {
                s.OuterLimit = s.Nodes + budget;
            }

            try
            {
                var x = FeasibleA(s, k, m);
                s.HybridWins.Add("S");
                return x;
            }
            catch (NodeBudgetException) when (s.Nodes > s.OuterLimit || s.TimeHit)
            {
                s.BudgetAborts++;
                s.AbortedNodes += s.Nodes - start;
            }
            finally
            {
                InHybrid = false;
                s.OuterLimit = long.MaxValue;
                s.NodeLimit = long.MaxValue;
                s.TimeLimit = long.MaxValue;
                s.TimeHit = false;
            }
        }
    }

    private static readonly double HybridTime = double.TryParse(Environment.GetEnvironmentVariable("R106S_HTIME"), NumberStyles.Float, CultureInfo.InvariantCulture, out double ht) ? ht : 0;

    /// <summary>
    /// Dynamic variable ordering (R106S_DVO=1). At every node the exact range of every free y_j is computed by Lemma D
    /// for the free set (DynRanges), and the search branches on the variable with the fewest integer values
    /// (first-fail; ties to the lowest index). Values are visited centre-out. Emptiness can only occur at the root
    /// (circuit test) or as an empty integer range; every child is entered with its value inside an exact projection
    /// range, so the remaining real polytope is non-empty, exactly as in the static search. Exactness is unaffected by
    /// the order: every branch is a complete exact search.
    /// </summary>
    private static BigInteger[]? FeasibleDyn(Slices s, long k, long m)
    {
        var dr = s.Dyn!;
        int d = dr.D;
        s.Nodes++;
        if (!dr.RootOk(k, m))
        {
            return null;
        }

        var y = new BigInteger[d];
        if (!NoFast)
        {
            long startNodes = s.Nodes;
            var yl = new long[d];
            var fixedIdx = new int[d];
            int nFixed = 0;
            bool? ok;
            try
            {
                ok = FastDfs((1 << d) - 1);
            }
            catch (OverflowException)
            {
                ok = null;
            }

            if (ok is bool found)
            {
                if (!found)
                {
                    return null;
                }

                for (int j = 0; j < d; j++)
                {
                    y[j] = yl[j];
                }

                goto assemble;
            }

            s.FastFallbacks++;
            s.Nodes = startNodes;   // the BigInteger search below recounts the same tree

            // Native dynamic search: same ranges (RangeFast is exact or signals), same choice rule, same value order,
            // hence the same tree. null = some table does not fit native widths (caller reruns on BigInteger).
            bool? FastDfs(int free)
            {
                Tick(s, k, m);
                int bj = -1;
                long bl = 0, bh = 0;
                for (int j = 0; j < d; j++)
                {
                    if (((free >> j) & 1) == 0)
                    {
                        continue;
                    }

                    s.Lps++;
                    bool? r = dr.RangeFast(free & ~(1 << j), j, k, m, yl, fixedIdx, nFixed, out long l, out long h);
                    if (r is null)
                    {
                        return null;
                    }

                    if (r == false)
                    {
                        return false;
                    }

                    if (bj < 0 || (Int128)h - l < (Int128)bh - bl)
                    {
                        bj = j;
                        bl = l;
                        bh = h;
                        if (bl == bh)
                        {
                            break;
                        }
                    }
                }

                int rest = free & ~(1 << bj);
                long mid = (long)(((Int128)bl + bh) >> 1);
                fixedIdx[nFixed++] = bj;
                for (long off = 0; ; off++)
                {
                    bool any = false;
                    for (int side = 0; side < (off == 0 ? 1 : 2); side++)
                    {
                        Int128 v128 = side == 0 ? (Int128)mid + off : (Int128)mid - off;
                        if (v128 < bl || v128 > bh)
                        {
                            continue;
                        }

                        any = true;
                        yl[bj] = (long)v128;
                        if (rest == 0)
                        {
                            return true;
                        }

                        bool? sub = FastDfs(rest);
                        if (sub is null)
                        {
                            return null;
                        }

                        if (sub == true)
                        {
                            return true;
                        }
                    }

                    if (!any)
                    {
                        break;
                    }
                }

                nFixed--;
                yl[bj] = 0;
                return false;
            }
        }

        if (!Dfs((1 << d) - 1))
        {
            return null;
        }

    assemble:

        var x = s.X0.Select(v => k * v).ToArray();
        for (int j = 0; j < d; j++)
        {
            for (int p = 0; p < x.Length; p++)
            {
                x[p] += y[j] * dr.Basis[j][p];
            }
        }

        if (x.Any(v => BigInteger.Abs(v) > m))
        {
            throw new InvalidOperationException("leaf outside the box: dynamic range error");
        }

        return x;

        bool Dfs(int free)
        {
            Tick(s, k, m);

            int bj = -1;
            BigInteger bl = 0, bh = 0;
            for (int j = 0; j < d; j++)
            {
                if (((free >> j) & 1) == 0)
                {
                    continue;
                }

                s.Lps++;
                if (!dr.Range(free & ~(1 << j), j, k, m, y, out BigInteger l, out BigInteger h))
                {
                    return false;
                }

                if (bj < 0 || h - l < bh - bl)
                {
                    bj = j;
                    bl = l;
                    bh = h;
                    if (bl == bh)
                    {
                        break;
                    }
                }
            }

            int rest = free & ~(1 << bj);
            BigInteger mid = Floor(new Rational(bl + bh, 2));
            for (BigInteger off = 0; ; off++)
            {
                bool any = false;
                foreach (BigInteger v in off.IsZero ? new[] { mid } : new[] { mid + off, mid - off })
                {
                    if (v < bl || v > bh)
                    {
                        continue;
                    }

                    any = true;
                    y[bj] = v;
                    if (rest == 0 || Dfs(rest))
                    {
                        return true;
                    }
                }

                if (!any)
                {
                    break;
                }
            }

            y[bj] = 0;
            return false;
        }
    }

    private static List<int[]> CandidateOrders(int d)
    {
        var cands = new List<int[]> { Enumerable.Range(0, d).ToArray() };
        long fact = 1;
        for (int i = 2; i <= d; i++)
        {
            fact *= i;
        }

        if (fact <= KnuthCands)
        {
            cands.AddRange(Perms(d).Where(p => !p.SequenceEqual(cands[0])));
            return cands;
        }

        var rng0 = new Random(12345);
        var seen = new HashSet<string> { string.Join(",", cands[0]) };
        while (cands.Count < KnuthCands)
        {
            var p = Enumerable.Range(0, d).ToArray();
            rng0.Shuffle(p);
            if (seen.Add(string.Join(",", p)))
            {
                cands.Add(p);
            }
        }

        return cands;
    }

    private static double KnuthEstimate(DualRanges dr, int d, long k, long m)
    {
        var rng = new Random(777);
        double sum = 0;
        var y = new BigInteger[d];
        for (int t = 0; t < KnuthProbes; t++)
        {
            Array.Clear(y);
            double w = 1;
            for (int j = d - 1; j >= 0; j--)
            {
                sum += w;
                var (lo, hi) = dr.Range(j, k, m, y, j == d - 1);
                if (lo > hi || j == 0)
                {
                    break;
                }

                BigInteger cnt = hi - lo + 1;
                w *= (double)cnt;
                y[j] = lo + (cnt < long.MaxValue ? rng.NextInt64((long)cnt) : (BigInteger)(rng.NextDouble() * (double)cnt));
            }
        }

        return sum / KnuthProbes;
    }
    private static string OrderNote = "";

    /// <summary>
    /// Level order minimising the width-product estimate of the tree size, sum_j prod_{i >= j} 2 m g(S_i, b_i), where
    /// S_i = {vectors at levels below i} and g(S, b) = min{ ||f||_1 : f.s = 0 (s in S), f.b = 1 } = 1 / dist_inf(b, span S)
    /// (LP duality), so 2 m g is the width of the real range of y_i (Lemma D). g is computed over the basic solutions in
    /// floating point: this only chooses an order and never affects exactness. All d! orders are scored (d &lt;= 8).
    /// </summary>
    private static int[] AutoOrder(BigInteger[][] basis, double m, out string note)
    {
        int d = basis.Length, r = basis[0].Length;
        var B = basis.Select(v => v.Select(x => (double)x).ToArray()).ToArray();
        var g = new double[1 << d, d];
        for (int mask = 0; mask < (1 << d); mask++)
        {
            for (int b = 0; b < d; b++)
            {
                if ((mask >> b & 1) == 0)
                {
                    g[mask, b] = MinL1(B, mask, b, r);
                }
            }
        }

        double bestCost = double.PositiveInfinity, lllCost = 0;
        int[] best = Enumerable.Range(0, d).ToArray();
        var cur = new int[d];
        int full = (1 << d) - 1;
        void Rec(int placed, int level, double prod, double cost)
        {
            if (cost >= bestCost)
            {
                return;
            }

            if (level < 0)
            {
                bestCost = cost;
                best = (int[])cur.Clone();
                return;
            }

            for (int b = 0; b < d; b++)
            {
                if ((placed >> b & 1) == 0)
                {
                    int s = full & ~placed & ~(1 << b);
                    double p2 = prod * 2 * m * g[s, b];
                    cur[level] = b;
                    Rec(placed | (1 << b), level - 1, p2, cost + p2);
                }
            }
        }

        {
            double prod = 1;
            for (int j = d - 1; j >= 0; j--)
            {
                prod *= 2 * m * g[(1 << j) - 1, j];
                lllCost += prod;
            }
        }

        Rec(0, d - 1, 1, 0);
        note = $" (auto: estimate {bestCost:E2} vs LLL order {lllCost:E2})";
        return best;
    }

    private static readonly int KnuthProbes = int.TryParse(Environment.GetEnvironmentVariable("R106S_PROBES"), out int kp) ? kp : 1000;
    private static readonly int KnuthCands = int.TryParse(Environment.GetEnvironmentVariable("R106S_CANDS"), out int kc) ? kc : 120;

    /// <summary>
    /// Order selection by Knuth's (1975) unbiased tree-size estimator on the ACTUAL slice-1 tree at the LP lower bound
    /// m = ceil(Dx / L1): a probe walks from the root choosing a uniform random value in each exact range (Lemma D) and
    /// multiplies the branching counts. Candidates: the LLL order, then all orders if d! &lt;= R106S_CANDS, else random
    /// ones (fixed seed, reproducible). Only the order is chosen here; the search that follows is exact for any order.
    /// </summary>
    private static int[] KnuthOrder(BigInteger[][] basis, BigInteger[] x0, long m, out string note)
    {
        int d = basis.Length;
        var cands = new List<int[]> { Enumerable.Range(0, d).ToArray() };
        long fact = 1;
        for (int i = 2; i <= d; i++)
        {
            fact *= i;
        }

        if (fact <= KnuthCands)
        {
            foreach (var p in Perms(d))
            {
                if (!p.SequenceEqual(cands[0]))
                {
                    cands.Add(p);
                }
            }
        }
        else
        {
            var rng0 = new Random(12345);
            var seen = new HashSet<string> { string.Join(",", cands[0]) };
            while (cands.Count < KnuthCands)
            {
                var p = Enumerable.Range(0, d).ToArray();
                rng0.Shuffle(p);
                if (seen.Add(string.Join(",", p)))
                {
                    cands.Add(p);
                }
            }
        }

        double bestEst = double.PositiveInfinity, lllEst = 0;
        int[] best = cands[0];
        foreach (var p in cands)
        {
            CheckDeadline("initial Knuth order selection");
            var dr = new DualRanges(x0, p.Select(i => basis[i]).ToArray());
            var rng = new Random(777);
            double sum = 0;
            var y = new BigInteger[d];
            for (int t = 0; t < KnuthProbes; t++)
            {
                Array.Clear(y);
                double w = 1;
                for (int j = d - 1; j >= 0; j--)
                {
                    sum += w;
                    var (lo, hi) = dr.Range(j, 1, m, y, j == d - 1);
                    if (lo > hi || j == 0)
                    {
                        break;
                    }

                    BigInteger cnt = hi - lo + 1;
                    w *= (double)cnt;
                    y[j] = lo + (cnt < int.MaxValue ? rng.NextInt64((long)cnt) : (BigInteger)(rng.NextDouble() * (double)cnt));
                }
            }

            double est = sum / KnuthProbes;
            if (ReferenceEquals(p, cands[0]))
            {
                lllEst = est;
            }

            if (est < bestEst)
            {
                bestEst = est;
                best = p;
            }
        }

        note = $" (knuth: {cands.Count} orders x {KnuthProbes} probes at m = {m}; estimate {bestEst:E2} vs LLL order {lllEst:E2})";
        return best;
    }

    private static IEnumerable<int[]> Perms(int n)
    {
        var a = Enumerable.Range(0, n).ToArray();
        IEnumerable<int[]> Rec(int i)
        {
            if (i == n)
            {
                yield return (int[])a.Clone();
                yield break;
            }

            for (int j = i; j < n; j++)
            {
                (a[i], a[j]) = (a[j], a[i]);
                foreach (var p in Rec(i + 1))
                {
                    yield return p;
                }

                (a[i], a[j]) = (a[j], a[i]);
            }
        }

        return Rec(0);
    }

    private static double MinL1(double[][] B, int mask, int b, int r)
    {
        var rows = Enumerable.Range(0, B.Length).Where(i => (mask >> i & 1) != 0).Append(b).ToArray();
        int n = rows.Length;
        double best = double.PositiveInfinity;
        foreach (var cols in DualRanges.Subsets(r, n))
        {
            // Solve sum_c f_c B[row][cols[c]] = e_last(row) for f (n x n).
            var a = new double[n, n + 1];
            for (int i = 0; i < n; i++)
            {
                for (int c = 0; c < n; c++)
                {
                    a[i, c] = B[rows[i]][cols[c]];
                }

                a[i, n] = i == n - 1 ? 1 : 0;
            }

            bool sing = false;
            for (int c = 0; c < n && !sing; c++)
            {
                int pv = c;
                for (int i = c + 1; i < n; i++)
                {
                    if (Math.Abs(a[i, c]) > Math.Abs(a[pv, c]))
                    {
                        pv = i;
                    }
                }

                if (Math.Abs(a[pv, c]) < 1e-9)
                {
                    sing = true;
                    break;
                }

                for (int t = 0; t <= n; t++)
                {
                    (a[c, t], a[pv, t]) = (a[pv, t], a[c, t]);
                }

                for (int i = 0; i < n; i++)
                {
                    if (i != c)
                    {
                        double q = a[i, c] / a[c, c];
                        for (int t = c; t <= n; t++)
                        {
                            a[i, t] -= q * a[c, t];
                        }
                    }
                }
            }

            if (sing)
            {
                continue;
            }

            double l1 = 0;
            for (int c = 0; c < n; c++)
            {
                l1 += Math.Abs(a[c, n] / a[c, c]);
            }

            best = Math.Min(best, l1);
        }

        return best;
    }

    /// <summary>Least m in [lo, best - 1] with a slice-k derivation of max-norm m, or (best, null) if none.</summary>
    private static (long, BigInteger[]?) SliceMin(Slices s, long k, long lo, long best)
    {
        long cap = best == long.MaxValue ? long.MaxValue : best - 1;
        long infeasible = lo - 1;   // largest m known infeasible
        BigInteger[]? found = null;
        long foundM = 0;
        long step = 1;
        long m = lo;
        while (true)
        {
            if (m > cap)
            {
                m = cap;
            }

            if (m <= infeasible)
            {
                return (best, null);
            }

            var x = FeasibleA(s, k, m);
            if (x is not null)
            {
                found = x;
                foundM = x.Max(v => (long)BigInteger.Abs(v));   // the witness may be shorter than m
                break;
            }

            infeasible = m;
            if (m == cap)
            {
                return (best, null);
            }

            m = infeasible + step;
            step *= 2;
        }

        // Bisection on (infeasible, foundM].
        while (foundM - infeasible > 1)
        {
            long mid = infeasible + ((foundM - infeasible) / 2);
            var x = FeasibleA(s, k, mid);
            if (x is not null)
            {
                found = x;
                foundM = x.Max(v => (long)BigInteger.Abs(v));
            }
            else
            {
                infeasible = mid;
            }
        }

        return (foundM, found);
    }

    /// <summary>A vector x = k x0 + B y with |x|_inf &lt;= m, or null if the exact branch and bound proves there is none.</summary>
    private static BigInteger[]? Feasible(Slices s, long k, long m)
    {
        int r = s.X0.Length, d = s.B.Length;
        if (d == 0)
        {
            var x = s.X0.Select(v => k * v).ToArray();
            return x.All(v => BigInteger.Abs(v) <= m) ? x : null;
        }

        // Constraints G y <= h: rows (B^T)_p and -(B^T)_p.
        var g = new Rational[2 * r][];
        var h = new Rational[2 * r];
        for (int p = 0; p < (Mode == "dual" ? 0 : r); p++)
        {
            g[2 * p] = new Rational[d];
            g[(2 * p) + 1] = new Rational[d];
            for (int j = 0; j < d; j++)
            {
                g[2 * p][j] = new Rational(s.B[j][p], 1);
                g[(2 * p) + 1][j] = new Rational(-s.B[j][p], 1);
            }

            h[2 * p] = new Rational(m - (k * s.X0[p]), 1);
            h[(2 * p) + 1] = new Rational(m + (k * s.X0[p]), 1);
        }

        var y = new BigInteger[d];
        if (Mode == "dual" && !NoFast && s.Dual!.FastOk)
        {
            var yl = new long[d];
            long startNodes = s.Nodes;
            DualRanges.Prepared? pr = null;
            try
            {
                pr = s.Dual.Prepare(k, m);
                if (!FastDfs(d - 1))
                {
                    return null;
                }

                for (int j = 0; j < d; j++)
                {
                    y[j] = yl[j];
                }

                return Assemble();
            }
            catch (OverflowException ex)
            {
                if (s.FastFallbacks == 0 && Environment.GetEnvironmentVariable("R106S_DEBUG") == "1")
                {
                    Console.Error.WriteLine($"fallback k={k} m={m}: {ex.StackTrace}");
                }

                s.FastFallbacks++;
                s.Nodes = startNodes;   // the BigInteger search below recounts the same tree
            }

            // Native search (same ranges, same order, same tree) in Int128/long with checked arithmetic.
            bool FastDfs(int j)
            {
                Tick(s, k, m);

                s.Lps++;
                if (!DualRanges.RangeP(pr!, j, d, yl, out long lo, out long hi))
                {
                    return false;
                }

                long mid = (long)(((Int128)lo + hi) >> 1);
                for (long off = 0; ; off++)
                {
                    bool any = false;
                    for (int side = 0; side < (off == 0 ? 1 : 2); side++)
                    {
                        long v = checked(side == 0 ? mid + off : mid - off);
                        if (v < lo || v > hi)
                        {
                            continue;
                        }

                        any = true;
                        yl[j] = v;
                        if (j == 0 || FastDfs(j - 1))
                        {
                            return true;
                        }
                    }

                    if (!any)
                    {
                        break;
                    }
                }

                yl[j] = 0;
                return false;
            }
        }

        return Dfs(d - 1) ? Assemble() : null;

        BigInteger[] Assemble()
        {
            var x = s.X0.Select(v => k * v).ToArray();
            for (int j = 0; j < d; j++)
            {
                for (int p = 0; p < r; p++)
                {
                    x[p] += y[j] * s.B[j][p];
                }
            }

            if (x.Any(v => BigInteger.Abs(v) > m))
            {
                throw new InvalidOperationException("leaf outside the box: LP range error");
            }

            return x;
        }

        bool Dfs(int j)
        {
            Tick(s, k, m);

            // Reduced system over y_0..y_j with y_{j+1..} fixed.
            var hh = new Rational[2 * r];
            for (int i = 0; i < (Mode == "dual" ? 0 : 2 * r); i++)
            {
                Rational v = h[i];
                for (int l = j + 1; l < d; l++)
                {
                    v -= g[i][l] * new Rational(y[l], 1);
                }

                hh[i] = v;
            }

            s.Lps++;
            BigInteger lo, hi;
            if (Mode == "lp" || Mode == "check")
            {
                if (!Lp.Range(g, hh, j + 1, out Rational min, out Rational max))
                {
                    lo = 1;
                    hi = 0;
                }
                else
                {
                    lo = Ceil(min);
                    hi = Floor(max);
                }

                if (Mode == "check")
                {
                    var (dl, dh) = s.Dual!.Range(j, k, m, y, j == d - 1);
                    bool emptyA = lo > hi, emptyB = dl > dh;
                    if (emptyA != emptyB || (!emptyA && (dl != lo || dh != hi)))
                    {
                        throw new InvalidOperationException($"dual range mismatch at level {j}: lp [{lo},{hi}] dual [{dl},{dh}]");
                    }
                }
            }
            else
            {
                (lo, hi) = s.Dual!.Range(j, k, m, y, j == d - 1);
            }

            if (lo > hi)
            {
                return false;
            }

            // Centre-out order: a witness is usually near the middle of the range.
            BigInteger mid = Floor(new Rational(lo + hi, 2));
            for (BigInteger off = 0; ; off++)
            {
                bool any = false;
                foreach (BigInteger v in off.IsZero ? new[] { mid } : new[] { mid + off, mid - off })
                {
                    if (v < lo || v > hi)
                    {
                        continue;
                    }

                    any = true;
                    y[j] = v;
                    if (j == 0 || Dfs(j - 1))
                    {
                        return true;
                    }
                }

                if (!any)
                {
                    break;
                }
            }

            y[j] = 0;
            return false;
        }
    }

    private static BigInteger Floor(Rational q) => BigInteger.DivRem(q.Numerator, q.Denominator, out BigInteger rem) - (rem.Sign < 0 ? 1 : 0);

    private static BigInteger Ceil(Rational q) => -Floor(-q);

    private static BigInteger Dot(BigInteger[] u, BigInteger[] v)
    {
        BigInteger s = 0;
        for (int i = 0; i < u.Length; i++)
        {
            s += u[i] * v[i];
        }

        return s;
    }

    private static BigInteger Term(BigInteger n, BigInteger p)
    {
        int v = 0;
        BigInteger m = n;
        while ((m % p).IsZero)
        {
            m /= p;
            v++;
        }

        return n * v / p;
    }

    /// <summary>
    /// Exact two-phase simplex (Bland's rule) for the range of z_{n-1} over {z in R^n : G z &lt;= h}, z free (z = p - q).
    /// The polytope is bounded here (B has full column rank and the box is bounded); unboundedness is reported as an error.
    /// </summary>
    private static class Lp
    {
        public static bool Range(Rational[][] g, Rational[] h, int n, out Rational min, out Rational max)
        {
            min = max = Rational.Zero;
            int mRows = g.Length;
            int nArt = h.Count(v => v < Rational.Zero);
            int nVar = (2 * n) + mRows + nArt;
            var a = new Rational[mRows + 1][];
            var basis = new int[mRows];
            int art = (2 * n) + mRows;
            for (int i = 0; i < mRows; i++)
            {
                a[i] = new Rational[nVar + 1];
                for (int c = 0; c <= nVar; c++)
                {
                    a[i][c] = Rational.Zero;
                }

                bool neg = h[i] < Rational.Zero;
                Rational sgn = neg ? -Rational.One : Rational.One;
                for (int j = 0; j < n; j++)
                {
                    a[i][j] = sgn * g[i][j];
                    a[i][n + j] = -(sgn * g[i][j]);
                }

                a[i][(2 * n) + i] = sgn;
                a[i][nVar] = sgn * h[i];
                if (neg)
                {
                    a[i][art] = Rational.One;
                    basis[i] = art++;
                }
                else
                {
                    basis[i] = (2 * n) + i;
                }
            }

            a[mRows] = new Rational[nVar + 1];
            int firstArt = (2 * n) + mRows;
            if (nArt > 0)
            {
                // Phase 1: maximise -sum(art).
                var cost = new Rational[nVar];
                for (int c = 0; c < nVar; c++)
                {
                    cost[c] = c >= firstArt ? -Rational.One : Rational.Zero;
                }

                Price(a, basis, cost, nVar);
                Iterate(a, basis, nVar, nVar);
                if (a[mRows][nVar] < Rational.Zero)
                {
                    return false;   // infeasible
                }

                // Drive zero-level artificials out of the basis.
                for (int i = 0; i < mRows; i++)
                {
                    if (basis[i] >= firstArt)
                    {
                        int e = Enumerable.Range(0, firstArt).FirstOrDefault(c => a[i][c] != Rational.Zero, -1);
                        if (e >= 0)
                        {
                            Pivot(a, basis, i, e, nVar);
                        }
                    }
                }
            }

            var a2 = a.Select(row => (Rational[])row.Clone()).ToArray();
            var b2 = (int[])basis.Clone();
            max = Optimise(a, basis, n, nVar, firstArt, Rational.One);
            min = -Optimise(a2, b2, n, nVar, firstArt, -Rational.One);
            return true;
        }

        private static Rational Optimise(Rational[][] a, int[] basis, int n, int nVar, int firstArt, Rational dir)
        {
            var cost = new Rational[nVar];
            for (int c = 0; c < nVar; c++)
            {
                cost[c] = Rational.Zero;
            }

            cost[n - 1] = dir;
            cost[(2 * n) - 1] = -dir;
            Price(a, basis, cost, nVar);
            Iterate(a, basis, nVar, firstArt);
            return a[^1][nVar];
        }

        private static void Price(Rational[][] a, int[] basis, Rational[] cost, int nVar)
        {
            int mRows = basis.Length;
            var obj = a[mRows];
            for (int c = 0; c <= nVar; c++)
            {
                Rational v = c < nVar ? -cost[c] : Rational.Zero;
                for (int i = 0; i < mRows; i++)
                {
                    Rational cb = cost[basis[i]];
                    if (cb != Rational.Zero && a[i][c] != Rational.Zero)
                    {
                        v += cb * a[i][c];
                    }
                }

                obj[c] = v;
            }
        }

        /// <summary>Primal simplex on columns [0, allowed); Bland's rule.</summary>
        private static void Iterate(Rational[][] a, int[] basis, int nVar, int allowed)
        {
            int mRows = basis.Length;
            var obj = a[mRows];
            while (true)
            {
                int e = -1;
                for (int c = 0; c < allowed; c++)
                {
                    if (obj[c] < Rational.Zero)
                    {
                        e = c;
                        break;
                    }
                }

                if (e < 0)
                {
                    return;
                }

                int lv = -1;
                Rational bestRatio = Rational.Zero;
                for (int i = 0; i < mRows; i++)
                {
                    if (a[i][e] > Rational.Zero)
                    {
                        Rational ratio = a[i][nVar] / a[i][e];
                        if (lv < 0 || ratio < bestRatio || (ratio == bestRatio && basis[i] < basis[lv]))
                        {
                            lv = i;
                            bestRatio = ratio;
                        }
                    }
                }

                if (lv < 0)
                {
                    throw new InvalidOperationException("LP unbounded (the slice polytope should be bounded)");
                }

                Pivot(a, basis, lv, e, nVar);
            }
        }

        private static void Pivot(Rational[][] a, int[] basis, int row, int col, int nVar)
        {
            Rational pv = a[row][col];
            for (int c = 0; c <= nVar; c++)
            {
                if (a[row][c] != Rational.Zero)
                {
                    a[row][c] /= pv;
                }
            }

            for (int i = 0; i < a.Length; i++)
            {
                if (i == row || a[i][col] == Rational.Zero)
                {
                    continue;
                }

                Rational f = a[i][col];
                for (int c = 0; c <= nVar; c++)
                {
                    if (a[row][c] != Rational.Zero)
                    {
                        a[i][c] -= f * a[row][c];
                    }
                }
            }

            basis[row] = col;
        }
    }
}

/// <summary>
/// LP-free exact range oracle for the slice branch and bound (R10.6 theory, 2026-11-30).
///
/// At level j the original code solves, by exact simplex, max/min y_j over
/// {y_0..y_j real : |p' + sum_{i&lt;=j} y_i b_i|_inf &lt;= m}, p' = k x0 + sum_{i&gt;j} y_i b_i. For any f with f.b_i = 0 (i &lt; j)
/// and f.b_j = 1 one has f.x = f.p' + y_j and |f.x| &lt;= m ||f||_1, so y_j lies in [-m||f||_1 - f.p', m||f||_1 - f.p'].
/// By LP duality the exact range is the intersection of these intervals, and the dual optimum is attained at a basic
/// solution of B_{&lt;=j}^T f = e_j, i.e. at f_S = (B_{&lt;=j,S})^{-T} e_j for a column set S of size j+1 with B_{&lt;=j,S}
/// nonsingular. These finitely many f_S (at most C(r, j+1) per level) depend only on the basis, so they are computed
/// once per triple, exactly, as integer vectors F with positive denominator D (f = F/D, cofactor formula). Emptiness of
/// the whole polytope (possible only at the root, since every deeper level is entered with y_{j+1} inside an exact
/// projection range) is decided by the circuits of B^T (f.b_i = 0 for all i): feasible iff |f.(k x0)| &lt;= m ||f||_1 for
/// all of them and the root interval is non-empty. Per node this costs O(|F_j| d) integer operations instead of a
/// rational two-phase simplex; the ranges, and therefore the search tree and node count, are identical (asserted in
/// R106S_MODE=check).
/// </summary>
internal sealed class DualRanges
{
    private readonly int d;
    private readonly List<(BigInteger D, BigInteger N1, BigInteger Fx0, BigInteger[] Fb)>[] levels;
    private readonly List<(BigInteger N1, BigInteger Fx0)> root = new();

    public string Describe { get; }

    public DualRanges(BigInteger[] x0, BigInteger[][] b)
    {
        int r = x0.Length;
        d = b.Length;
        levels = new List<(BigInteger, BigInteger, BigInteger, BigInteger[])>[d];
        for (int j = 0; j < d; j++)
        {
            var seen = new HashSet<string>();
            var list = new List<(BigInteger, BigInteger, BigInteger, BigInteger[])>();
            foreach (var S in Subsets(r, j + 1))
            {
                PastenSlice2.CheckDeadline("building dual tables");
                // A[i][s] = b_i[S_s], i = 0..j.  F_s = cofactor (j, s) of A, D = det A, so A F = D e_j.
                var A = new BigInteger[j + 1][];
                for (int i = 0; i <= j; i++)
                {
                    A[i] = S.Select(p => b[i][p]).ToArray();
                }

                BigInteger det = Det(A);
                if (det.IsZero)
                {
                    continue;
                }

                var F = new BigInteger[r];
                for (int s2 = 0; s2 <= j; s2++)
                {
                    BigInteger c = Det(Minor(A, j, s2));
                    F[S[s2]] = ((j + s2) % 2 == 0) ? c : -c;
                }

                if (det.Sign < 0)
                {
                    det = -det;
                    for (int p = 0; p < r; p++)
                    {
                        F[p] = -F[p];
                    }
                }

                BigInteger gg = det;
                foreach (var v in F)
                {
                    gg = BigInteger.GreatestCommonDivisor(gg, v);
                }

                if (gg > 1)
                {
                    det /= gg;
                    for (int p = 0; p < r; p++)
                    {
                        F[p] /= gg;
                    }
                }

                for (int i = 0; i <= j; i++)
                {
                    if (Dot(F, b[i]) != (i == j ? det : BigInteger.Zero))
                    {
                        throw new InvalidOperationException("dual vertex check failed");
                    }
                }

                if (!seen.Add(string.Join(",", F) + "/" + det))
                {
                    continue;
                }

                BigInteger n1 = 0;
                foreach (var v in F)
                {
                    n1 += BigInteger.Abs(v);
                }

                list.Add((det, n1, Dot(F, x0), b.Select(bi => Dot(F, bi)).ToArray()));
            }

            levels[j] = list;
        }

        // Circuits of B^T: f.b_i = 0 for all i, support of size d+1 (f_s = (-1)^s det of the d x d minor).
        var seenR = new HashSet<string>();
        foreach (var S in Subsets(r, d + 1))
        {
            PastenSlice2.CheckDeadline("building root circuits");
            var A = new BigInteger[d][];
            for (int i = 0; i < d; i++)
            {
                A[i] = S.Select(p => b[i][p]).ToArray();
            }

            var F = new BigInteger[r];
            bool nz = false;
            for (int s2 = 0; s2 <= d; s2++)
            {
                BigInteger c = Det(DropCol(A, s2));
                F[S[s2]] = (s2 % 2 == 0) ? c : -c;
                nz |= !c.IsZero;
            }

            if (!nz)
            {
                continue;
            }

            BigInteger gg = 0;
            foreach (var v in F)
            {
                gg = BigInteger.GreatestCommonDivisor(gg, v);
            }

            for (int p = 0; p < r; p++)
            {
                F[p] /= gg;
            }

            if (F.First(v => !v.IsZero).Sign < 0)
            {
                for (int p = 0; p < r; p++)
                {
                    F[p] = -F[p];
                }
            }

            for (int i = 0; i < d; i++)
            {
                if (!Dot(F, b[i]).IsZero)
                {
                    throw new InvalidOperationException("root circuit check failed");
                }
            }

            if (!seenR.Add(string.Join(",", F)))
            {
                continue;
            }

            BigInteger n1 = 0;
            foreach (var v in F)
            {
                n1 += BigInteger.Abs(v);
            }

            root.Add((n1, Dot(F, x0)));
        }

        BuildFast();
        Describe = $"dual vertices per level [{string.Join(",", levels.Select(l => l.Count))}], root circuits {root.Count}";
    }

    public (BigInteger Lo, BigInteger Hi) Range(int j, long k, long m, BigInteger[] y, bool isRoot)
    {
        if (isRoot)
        {
            foreach (var (n1, fx0) in root)
            {
                if (BigInteger.Abs(k * fx0) > m * n1)
                {
                    return (1, 0);
                }
            }
        }

        BigInteger lo = 0, hi = 0;
        bool first = true;
        foreach (var (dd, n1, fx0, fb) in levels[j])
        {
            BigInteger t = k * fx0;
            for (int i = j + 1; i < d; i++)
            {
                if (!y[i].IsZero)
                {
                    t += y[i] * fb[i];
                }
            }

            BigInteger mn = m * n1;
            BigInteger l = CeilDiv(-mn - t, dd), h = FloorDiv(mn - t, dd);
            if (first || l > lo)
            {
                lo = l;
            }

            if (first || h < hi)
            {
                hi = h;
            }

            first = false;
            if (lo > hi)
            {
                return (1, 0);
            }
        }

        return (lo, hi);
    }

    private static BigInteger FloorDiv(BigInteger p, BigInteger q)
    {
        BigInteger d0 = BigInteger.DivRem(p, q, out BigInteger rem);
        return rem.Sign < 0 ? d0 - 1 : d0;
    }

    private static BigInteger CeilDiv(BigInteger p, BigInteger q) => -FloorDiv(-p, q);

    private (long D, long N1, Int128 Fx0, long[] Fb)[][]? fast;
    private (long N1, Int128 Fx0)[]? fastRoot;

    public bool FastOk => fast is not null;

    private void BuildFast()
    {
        BigInteger lim64 = BigInteger.One << 62, lim128 = BigInteger.One << 120;
        bool ok = levels.All(l => l.All(e => e.D < lim64 && e.N1 < lim64 && BigInteger.Abs(e.Fx0) < lim128 && e.Fb.All(v => BigInteger.Abs(v) < lim64)))
                  && root.All(e => e.N1 < lim64 && BigInteger.Abs(e.Fx0) < lim128);
        if (!ok)
        {
            return;
        }

        fast = levels.Select(l => l.Select(e => ((long)e.D, (long)e.N1, (Int128)e.Fx0, e.Fb.Select(v => (long)v).ToArray())).ToArray()).ToArray();
        fastRoot = root.Select(e => ((long)e.N1, (Int128)e.Fx0)).ToArray();
    }

    /// <summary>Per-(k, m) constants: k F.x0 and m ||F||_1 for every dual vertex, and the root emptiness test.</summary>
    public sealed class Prepared
    {
        public required Int128[][] Base;
        public required Int128[][] Mn;
        public required long[][] Dd;
        public required long[][][] Fb;
        public required bool RootEmpty;
    }

    public Prepared Prepare(long k, long m)
    {
        checked
        {
            bool empty = fastRoot!.Any(e => Int128.Abs(k * e.Fx0) > (Int128)m * e.N1);
            Int128[]? Safe(Func<Int128[]> f)
            {
                try
                {
                    return f();
                }
                catch (OverflowException)
                {
                    return null;   // raised again only if this level is actually used
                }
            }

            return new Prepared
            {
                Base = fast!.Select(l => Safe(() => l.Select(e => k * e.Fx0).ToArray())!).ToArray(),
                Mn = fast!.Select(l => Safe(() => l.Select(e => (Int128)m * e.N1).ToArray())!).ToArray(),
                Dd = fast!.Select(l => l.Select(e => e.D).ToArray()).ToArray(),
                Fb = fast!.Select(l => l.Select(e => e.Fb).ToArray()).ToArray(),
                RootEmpty = empty,
            };
        }
    }

    /// <summary>RangeFast with the per-(k, m) constants hoisted; long x long products by Math.BigMul (exact).</summary>
    public static bool RangeP(Prepared pr, int j, int d, long[] y, out long lo, out long hi)
    {
        checked
        {
            lo = 1;
            hi = 0;
            if (j == d - 1 && pr.RootEmpty)
            {
                return false;
            }

            var bs = pr.Base[j];
            var mns = pr.Mn[j];
            if (bs is null || mns is null)
            {
                throw new OverflowException();
            }

            var dds = pr.Dd[j];
            var fbs = pr.Fb[j];
            Int128 l0 = 0, h0 = 0;
            for (int f = 0; f < bs.Length; f++)
            {
                Int128 t = bs[f];
                var fb = fbs[f];
                for (int i = j + 1; i < d; i++)
                {
                    long yi = y[i];
                    if (yi != 0)
                    {
                        long hiw = Math.BigMul(yi, fb[i], out long low);
                        t += new Int128(unchecked((ulong)hiw), unchecked((ulong)low));
                    }
                }

                Int128 mn = mns[f];
                Int128 l = -FloorDiv128(mn + t, dds[f]), h = FloorDiv128(mn - t, dds[f]);
                if (f == 0 || l > l0)
                {
                    l0 = l;
                }

                if (f == 0 || h < h0)
                {
                    h0 = h;
                }

                if (l0 > h0)
                {
                    return false;
                }
            }

            lo = (long)l0;
            hi = (long)h0;
            return true;
        }
    }

    /// <summary>Same as Range in Int128 with checked arithmetic (OverflowException => caller falls back). False = empty.</summary>
    public bool RangeFast(int j, long k, long m, long[] y, bool isRoot, out long lo, out long hi)
    {
        checked
        {
            lo = 1;
            hi = 0;
            if (isRoot)
            {
                foreach (var (n1, fx0) in fastRoot!)
                {
                    Int128 t0 = k * fx0;
                    if (Int128.Abs(t0) > (Int128)m * n1)
                    {
                        return false;
                    }
                }
            }

            Int128 l0 = 0, h0 = 0;
            bool first = true;
            foreach (var (dd, n1, fx0, fb) in fast![j])
            {
                Int128 t = k * fx0;
                for (int i = j + 1; i < d; i++)
                {
                    if (y[i] != 0)
                    {
                        t += (Int128)y[i] * fb[i];
                    }
                }

                Int128 mn = (Int128)m * n1;
                Int128 l = -FloorDiv128(mn + t, dd), h = FloorDiv128(mn - t, dd);
                if (first || l > l0)
                {
                    l0 = l;
                }

                if (first || h < h0)
                {
                    h0 = h;
                }

                first = false;
                if (l0 > h0)
                {
                    return false;
                }
            }

            lo = (long)l0;
            hi = (long)h0;
            return true;
        }
    }

    private static Int128 FloorDiv128(Int128 p, long q)
    {
        if (q == 1)
        {
            return p;
        }

        if (p >= long.MinValue && p <= long.MaxValue)
        {
            long pl = (long)p;
            long d1 = Math.DivRem(pl, q, out long r1);
            return r1 < 0 ? d1 - 1 : d1;
        }

        var (d0, r0) = Int128.DivRem(p, q);
        return r0 < 0 ? d0 - 1 : d0;
    }

    private static BigInteger Dot(BigInteger[] u, BigInteger[] v)
    {
        BigInteger s = 0;
        for (int i = 0; i < u.Length; i++)
        {
            if (!u[i].IsZero)
            {
                s += u[i] * v[i];
            }
        }

        return s;
    }

    internal static IEnumerable<int[]> Subsets(int n, int kk)
    {
        if (kk > n)
        {
            yield break;
        }

        var idx = Enumerable.Range(0, kk).ToArray();
        while (true)
        {
            yield return (int[])idx.Clone();
            int i = kk - 1;
            while (i >= 0 && idx[i] == n - kk + i)
            {
                i--;
            }

            if (i < 0)
            {
                yield break;
            }

            idx[i]++;
            for (int t = i + 1; t < kk; t++)
            {
                idx[t] = idx[t - 1] + 1;
            }
        }
    }

    private static BigInteger[][] Minor(BigInteger[][] a, int row, int col) =>
        a.Where((_, i) => i != row).Select(rw => rw.Where((_, c) => c != col).ToArray()).ToArray();

    private static BigInteger[][] DropCol(BigInteger[][] a, int col) =>
        a.Select(rw => rw.Where((_, c) => c != col).ToArray()).ToArray();

    /// <summary>Exact integer determinant (Bareiss fraction-free elimination).</summary>
    private static BigInteger Det(BigInteger[][] a0)
    {
        int n = a0.Length;
        if (n == 0)
        {
            return 1;
        }

        var a = a0.Select(rw => (BigInteger[])rw.Clone()).ToArray();
        BigInteger prev = 1;
        int sign = 1;
        for (int c = 0; c < n - 1; c++)
        {
            if (a[c][c].IsZero)
            {
                int sw = -1;
                for (int i = c + 1; i < n; i++)
                {
                    if (!a[i][c].IsZero)
                    {
                        sw = i;
                        break;
                    }
                }

                if (sw < 0)
                {
                    return 0;
                }

                (a[c], a[sw]) = (a[sw], a[c]);
                sign = -sign;
            }

            for (int i = c + 1; i < n; i++)
            {
                for (int jj = c + 1; jj < n; jj++)
                {
                    a[i][jj] = ((a[i][jj] * a[c][c]) - (a[i][c] * a[c][jj])) / prev;
                }
            }

            prev = a[c][c];
        }

        return sign * a[n - 1][n - 1];
    }
}
