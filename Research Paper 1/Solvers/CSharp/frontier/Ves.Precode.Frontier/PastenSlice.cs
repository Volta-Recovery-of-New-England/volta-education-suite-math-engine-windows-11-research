using System.Diagnostics;
using System.Globalization;
using System.Numerics;
using VoltaMathEngine.NumberTheory.Lattices;
using VoltaMathEngine.NumberTheory.Research.R10;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.NumberTheory.Research.Frontier;

/// <summary>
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
internal static class PastenSlice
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

        Console.WriteLine($"R10.6 slice certifier (exact LP branch and bound over Wronskian slices): {items.Count} triples");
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
    private static long Deadline = long.MaxValue;

    private sealed class Slices
    {
        public required BigInteger[] X0 { get; init; }
        public required BigInteger[][] B { get; init; }   // rows = basis vectors of the W = 0 sublattice
        public required BigInteger Dx { get; init; }
        public required Rational L1 { get; init; }
        public long Nodes;
        public long Lps;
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

        long lmLb = (long)PastenBracket.LowerBound(t, out string how);
        return $"CERTIFIED minimal norm {best} (exact slice branch and bound; |W| = {bestK} x Dx, Dx = {s.Dx}; LP bound {CeilDiv(s.Dx * s.L1.Denominator, s.L1.Numerator)}, {how} {lmLb}; "
               + $"{s.Lps} LPs, {s.Nodes} nodes; {string.Join("; ", log)}), derivation ({string.Join(", ", xl)}), |W| = {BigInteger.Abs(w)}";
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

        return new Slices { X0 = x0, B = basis, Dx = dx, L1 = l1!.Value };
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

            var x = Feasible(s, k, m);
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
            var x = Feasible(s, k, mid);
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
        for (int p = 0; p < r; p++)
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
            s.Nodes++;
            if ((s.Nodes & 255) == 0 && Stopwatch.GetTimestamp() > Deadline)
            {
                throw new TimeoutException($"{s.Nodes} nodes, slice k = {k}, m = {m}");
            }

            // Reduced system over y_0..y_j with y_{j+1..} fixed.
            var hh = new Rational[2 * r];
            for (int i = 0; i < 2 * r; i++)
            {
                Rational v = h[i];
                for (int l = j + 1; l < d; l++)
                {
                    v -= g[i][l] * new Rational(y[l], 1);
                }

                hh[i] = v;
            }

            s.Lps++;
            if (!Lp.Range(g, hh, j + 1, out Rational min, out Rational max))
            {
                return false;
            }

            BigInteger lo = Ceil(min), hi = Floor(max);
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
