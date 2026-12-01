using System.Numerics;

namespace VoltaMathEngine.NumberTheory.Research.Theory;

/// <summary>
/// Lemma D for an arbitrary set of fixed variables (R10.6 theory, dynamic variable ordering, 2026-11-30).
/// For a free set U and j in U, the exact real range of y_j over
/// {y_U : |k x0 + sum_(i not in U) y_i b_i + sum_(i in U) y_i b_i|_inf &lt;= m}
/// is the intersection over the basic solutions f of {f.b_i = 0 (i in U minus j), f.b_j = 1} of
/// [-m||f||_1 - f.p', m||f||_1 - f.p'], p' = k x0 + sum_(i not in U) y_i b_i. The proof of Lemma D never used the
/// level order, so it applies verbatim. Tables are keyed by (U minus j, j), built lazily and memoised (at most d 2^(d-1)).
/// Each basic solution comes from one fraction-free (Bareiss) solve A F = det e_last.
/// </summary>
internal sealed class DynRanges
{
    private readonly int r;
    private readonly BigInteger[] x0;
    private readonly BigInteger[][] b;
    private readonly Dictionary<int, Entry[]> cache = new();
    private readonly List<(BigInteger N1, BigInteger Fx0)> root = new();

    internal readonly record struct Entry(BigInteger D, BigInteger N1, BigInteger Fx0, BigInteger[] Fb);

    public int D { get; }

    public int Tables => cache.Count;

    public long Vertices { get; private set; }

    public BigInteger[][] Basis => b;

    public DynRanges(BigInteger[] x0, BigInteger[][] b)
    {
        this.x0 = x0;
        this.b = b;
        r = x0.Length;
        D = b.Length;
        var seenR = new HashSet<string>();
        foreach (var S in DualRanges.Subsets(r, D + 1))
        {
            var F = new BigInteger[r];
            bool nz = false;
            for (int s2 = 0; s2 <= D; s2++)
            {
                var A = new BigInteger[D][];
                for (int i = 0; i < D; i++)
                {
                    A[i] = S.Where((_, c) => c != s2).Select(p => b[i][p]).ToArray();
                }

                BigInteger c0 = Det(A);
                F[S[s2]] = (s2 % 2 == 0) ? c0 : -c0;
                nz |= !c0.IsZero;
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

            for (int i = 0; i < D; i++)
            {
                if (!Dot(F, b[i]).IsZero)
                {
                    throw new InvalidOperationException("root circuit check failed");
                }
            }

            if (seenR.Add(string.Join(",", F)))
            {
                root.Add((F.Aggregate(BigInteger.Zero, (a, v) => a + BigInteger.Abs(v)), Dot(F, x0)));
            }
        }
    }

    /// <summary>Emptiness test of the full polytope (circuits of B^T); deeper nodes are non-empty by construction.</summary>
    public bool RootOk(long k, long m)
    {
        foreach (var (n1, fx0) in root)
        {
            if (BigInteger.Abs(k * fx0) > m * n1)
            {
                return false;
            }
        }

        return true;
    }

    public Entry[] Table(int others, int j)
    {
        int key = (others << 5) | j;
        if (cache.TryGetValue(key, out var tab))
        {
            return tab;
        }

        var rows = Enumerable.Range(0, D).Where(i => ((others >> i) & 1) != 0).Append(j).ToArray();
        int n = rows.Length;
        var seen = new HashSet<string>();
        var list = new List<Entry>();
        foreach (var S in DualRanges.Subsets(r, n))
        {
            PastenSlice2.CheckDeadline("building dynamic tables");
            var a = new BigInteger[n][];
            for (int i = 0; i < n; i++)
            {
                a[i] = new BigInteger[n + 1];
                for (int c = 0; c < n; c++)
                {
                    a[i][c] = b[rows[i]][S[c]];
                }

                a[i][n] = i == n - 1 ? BigInteger.One : BigInteger.Zero;
            }

            if (!BareissSolve(a, n, out BigInteger det, out BigInteger[] sol))
            {
                continue;
            }

            var F = new BigInteger[r];
            for (int c = 0; c < n; c++)
            {
                F[S[c]] = sol[c];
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

            var fb = b.Select(bi => Dot(F, bi)).ToArray();
            for (int i = 0; i < n; i++)
            {
                if (fb[rows[i]] != (i == n - 1 ? det : BigInteger.Zero))
                {
                    throw new InvalidOperationException("dynamic dual vertex check failed");
                }
            }

            if (!seen.Add(string.Join(",", F) + "/" + det))
            {
                continue;
            }

            list.Add(new Entry(det, F.Aggregate(BigInteger.Zero, (acc, v) => acc + BigInteger.Abs(v)), Dot(F, x0), fb));
        }

        tab = list.ToArray();
        Vertices += tab.Length;
        cache[key] = tab;
        BigInteger lim62 = BigInteger.One << 62, lim120 = BigInteger.One << 120;
        bool fits = tab.All(e => e.D < lim62 && e.N1 < lim62 && BigInteger.Abs(e.Fx0) < lim120
                                 && e.Fb.All(v => BigInteger.Abs(v) < lim62));
        fastArr ??= new FastTable?[(1 << D) << 5];
        fastArr[key] = fits ? new FastTable(tab) : null;
        fastBuilt ??= new bool[(1 << D) << 5];
        fastBuilt[key] = true;
        return tab;
    }

    /// <summary>Native copy of one table; k F.x0 and m ||F||_1 are cached for the current (k, m).</summary>
    private sealed class FastTable
    {
        public readonly int Count;
        public readonly long[] Dd, N1;
        public readonly Int128[] Fx0;
        public readonly long[][] Fb;
        public readonly bool AllD1;
        public long K = long.MinValue, M = long.MinValue;
        public Int128[] KFx0 = Array.Empty<Int128>(), MN1 = Array.Empty<Int128>();

        public FastTable(Entry[] tab)
        {
            Count = tab.Length;
            Dd = tab.Select(e => (long)e.D).ToArray();
            N1 = tab.Select(e => (long)e.N1).ToArray();
            Fx0 = tab.Select(e => (Int128)e.Fx0).ToArray();
            Fb = tab.Select(e => e.Fb.Select(v => (long)v).ToArray()).ToArray();
            AllD1 = Dd.All(v => v == 1);
        }

        public void Prepare(long k, long m)
        {
            if (k == K && m == M)
            {
                return;
            }

            checked
            {
                var a = new Int128[Count];
                var c = new Int128[Count];
                for (int i = 0; i < Count; i++)
                {
                    a[i] = (Int128)k * Fx0[i];
                    c[i] = Math.BigMul(m, N1[i]);
                }

                KFx0 = a;
                MN1 = c;
                K = k;
                M = m;
            }
        }
    }

    private FastTable?[]? fastArr;
    private bool[]? fastBuilt;

    /// <summary>
    /// Native version of <see cref="Range"/> (same exact range): checked Int128 arithmetic over the FIXED variables only
    /// (F.b_i = 0 for i in others by construction, and i = j is the variable itself). Returns null if the table does not
    /// fit native widths; throws OverflowException if an intermediate overflows (the caller then uses Range).
    /// </summary>
    public bool? RangeFast(int others, int j, long k, long m, long[] y, int[] fixedIdx, int nFixed, out long lo, out long hi)
    {
        lo = 0;
        hi = 0;
        int key = (others << 5) | j;
        if (fastBuilt is null || !fastBuilt[key])
        {
            Table(others, j);
        }

        var tab = fastArr![key];
        if (tab is null)
        {
            return null;
        }

        if (tab.Count == 0)
        {
            throw new InvalidOperationException("empty dual table");
        }

        tab.Prepare(k, m);
        checked
        {
            Int128 l0 = Int128.MinValue, h0 = Int128.MaxValue;
            var kfx = tab.KFx0;
            var mn1 = tab.MN1;
            for (int e = 0; e < tab.Count; e++)
            {
                Int128 t = kfx[e];
                long[] fb = tab.Fb[e];
                for (int q = 0; q < nFixed; q++)
                {
                    int i = fixedIdx[q];
                    t += Math.BigMul(y[i], fb[i]);
                }

                Int128 mn = mn1[e];
                Int128 l, h;
                long dd = tab.Dd[e];
                if (dd == 1)
                {
                    l = -(mn + t);
                    h = mn - t;
                }
                else
                {
                    l = -FloorDiv128(mn + t, dd);
                    h = FloorDiv128(mn - t, dd);
                }

                if (l > l0)
                {
                    l0 = l;
                }

                if (h < h0)
                {
                    h0 = h;
                }

                if (l0 > h0)
                {
                    return false;
                }
            }

            lo = (long)l0;   // checked: a range outside long throws and the caller falls back
            hi = (long)h0;
            return true;
        }
    }

    private static Int128 FloorDiv128(Int128 p, long q)
    {
        if (p >= long.MinValue && p <= long.MaxValue)
        {
            long pl = (long)p;
            long d1 = Math.DivRem(pl, q, out long r1);
            return r1 < 0 ? d1 - 1 : d1;
        }

        var (d0, r0) = Int128.DivRem(p, q);
        return r0 < 0 ? d0 - 1 : d0;
    }

    /// <summary>Exact integer range of y_j with the variables in <paramref name="others"/> projected out and the rest fixed in y
    /// (entries of y for free variables must be 0). Returns false if the range is empty.</summary>
    public bool Range(int others, int j, long k, long m, BigInteger[] y, out BigInteger lo, out BigInteger hi)
    {
        lo = 0;
        hi = 0;
        bool first = true;
        foreach (var e in Table(others, j))
        {
            BigInteger t = k * e.Fx0;
            for (int i = 0; i < D; i++)
            {
                if (i != j && !y[i].IsZero)
                {
                    t += y[i] * e.Fb[i];
                }
            }

            BigInteger mn = m * e.N1;
            BigInteger l = -FloorDiv(mn + t, e.D), h = FloorDiv(mn - t, e.D);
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
                return false;
            }
        }

        if (first)
        {
            throw new InvalidOperationException("empty dual table");
        }

        return true;
    }

    private static BigInteger FloorDiv(BigInteger p, BigInteger q)
    {
        BigInteger d0 = BigInteger.DivRem(p, q, out BigInteger rem);
        return rem.Sign < 0 ? d0 - 1 : d0;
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

    /// <summary>
    /// Fraction-free solve of the n x n system a[.][0..n-1] with right-hand side a[.][n]. Returns false if singular;
    /// otherwise det = the final Bareiss pivot (+-det A) and sol = det * A^-1 rhs, an integer vector.
    /// </summary>
    private static bool BareissSolve(BigInteger[][] a, int n, out BigInteger det, out BigInteger[] sol)
    {
        BigInteger prev = 1;
        for (int c = 0; c < n; c++)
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
                    det = 0;
                    sol = Array.Empty<BigInteger>();
                    return false;
                }

                (a[c], a[sw]) = (a[sw], a[c]);
            }

            for (int i = c + 1; i < n; i++)
            {
                for (int jj = c + 1; jj <= n; jj++)
                {
                    a[i][jj] = ((a[i][jj] * a[c][c]) - (a[i][c] * a[c][jj])) / prev;
                }

                a[i][c] = 0;
            }

            prev = a[c][c];
        }

        det = a[n - 1][n - 1];
        sol = new BigInteger[n];
        for (int i = n - 1; i >= 0; i--)
        {
            BigInteger v = det * a[i][n];
            for (int c = i + 1; c < n; c++)
            {
                v -= a[i][c] * sol[c];
            }

            sol[i] = v / a[i][i];
        }

        return true;
    }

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
