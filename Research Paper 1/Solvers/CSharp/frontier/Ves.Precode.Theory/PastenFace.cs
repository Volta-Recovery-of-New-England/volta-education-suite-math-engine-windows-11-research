using System.Numerics;
using VoltaMathEngine.NumberTheory.Research.Core;
using VoltaMathEngine.NumberTheory.Research.R10;

namespace VoltaMathEngine.NumberTheory.Research.Theory;

/// <summary>
/// R10.6 theory: the LP dual of the minimal-norm problem and its optimal face, in exact integer arithmetic.
/// Notation follows Laniewski-Muller (arXiv:2610.26490): lin_p = c_p(a) + c_p(b) - c_p(c), w_p = a c_p(b) - b c_p(a),
/// c_p(n) = n v_p(n) / p; M = min ||x||_inf over integer x with lin.x = 0 and w.x != 0; the Wronskians are Delta*Z.
/// For any real t, lin.x = 0 implies w.x = sum r_i x_i with r_i = w_i - t lin_i. L1(t) = sum |r_i| is convex piecewise
/// linear with breakpoints t in {-b, 0, a}, so r is an integer vector at every candidate t; min L1 = ab*sigma and
/// L* = Delta / min L1 (L-M Cor. 4.3 / Prop. 4.4). With s_i = sign r_i and d_i = N - s_i x_i in [0, 2N], a point of norm
/// at most N in slice k satisfies sum_{r_i != 0} |r_i| d_i = N L1 - k Delta  (*). Every step below is exact.
/// Factorization and the final witness checks (additivity, Wronskian) use the VES:ME R10 PastenTriple.
/// </summary>
public sealed class PastenFace
{
    public PastenFace(BigInteger a, BigInteger b)
    {
        Triple = new PastenTriple(a, b);
        A = a;
        B = b;
        C = a + b;
        int r = Triple.Primes.Count;
        Lin = new BigInteger[r];
        W = new BigInteger[r];
        Side = new char[r];
        for (int i = 0; i < r; i++)
        {
            BigInteger p = Triple.Primes[i];
            BigInteger ca = Coeff(A, p), cb = Coeff(B, p), cc = Coeff(C, p);
            Lin[i] = ca + cb - cc;
            W[i] = (A * cb) - (B * ca);
            Side[i] = !ca.IsZero ? 'a' : !cb.IsZero ? 'b' : 'c';
        }

        BigInteger g1 = BigInteger.Zero, d = BigInteger.Zero;
        for (int i = 0; i < r; i++)
        {
            g1 = BigInteger.GreatestCommonDivisor(g1, Lin[i]);
            for (int j = i + 1; j < r; j++)
            {
                d = BigInteger.GreatestCommonDivisor(d, (Lin[i] * W[j]) - (Lin[j] * W[i]));
            }
        }

        Delta = d / g1;
        var cands = new[] { -B, BigInteger.Zero, A };
        var vals = cands.Select(L1).ToArray();
        L1Min = vals.Min();
        Optimal = cands.Where((t, k) => vals[k] == L1Min).ToArray();
        TStar = Optimal[0];
        R = Enumerable.Range(0, r).Select(i => W[i] - (TStar * Lin[i])).ToArray();
        LStar = new BigRational(Delta, L1Min);
    }

    public PastenTriple Triple { get; }
    public BigInteger A { get; }
    public BigInteger B { get; }
    public BigInteger C { get; }
    public BigInteger[] Lin { get; }
    public BigInteger[] W { get; }
    public char[] Side { get; }
    public BigInteger Delta { get; }
    public BigInteger L1Min { get; }
    public BigInteger[] Optimal { get; }
    public BigInteger TStar { get; }
    public BigInteger[] R { get; }
    public BigRational LStar { get; }

    /// <summary>The factor whose primes carry r_i = 0 at the optimal breakpoint (t*=0: c, t*=a: b, t*=-b: a).</summary>
    public char Interior => TStar.IsZero ? 'c' : TStar == A ? 'b' : 'a';

    public int[] J => Enumerable.Range(0, R.Length).Where(i => R[i].IsZero).ToArray();

    public static BigInteger Ceil(BigRational q) => FloorDiv(q.Numerator + q.Denominator - 1, q.Denominator);

    public BigInteger L1(BigInteger t)
    {
        BigInteger s = BigInteger.Zero;
        for (int i = 0; i < Lin.Length; i++)
        {
            s += BigInteger.Abs(W[i] - (t * Lin[i]));
        }

        return s;
    }

    private static BigInteger Coeff(BigInteger n, BigInteger p)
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

    public static BigInteger FloorDiv(BigInteger x, BigInteger y)
    {
        BigInteger q = BigInteger.DivRem(x, y, out BigInteger rem);
        return (!rem.IsZero && ((rem.Sign < 0) != (y.Sign < 0))) ? q - 1 : q;
    }

    public static BigInteger CeilDiv(BigInteger x, BigInteger y) => -FloorDiv(-x, y);

    private static (BigInteger G, BigInteger S, BigInteger T) ExtGcd(BigInteger x, BigInteger y)
    {
        BigInteger s0 = 1, s1 = 0, t0 = 0, t1 = 1;
        while (!y.IsZero)
        {
            BigInteger q = BigInteger.Divide(x, y);
            (x, y) = (y, x - (q * y));
            (s0, s1) = (s1, s0 - (q * s1));
            (t0, t1) = (t1, t0 - (q * t1));
        }

        return (x, s0, t0);
    }

    /// <summary>Integer y with |y_j| &lt;= n and sum coef_j y_j = target, or null if none exists (exact, complete).</summary>
    public static long[]? Feasible(BigInteger[] coef, BigInteger target, long n, ref long work)
    {
        work++;
        if (coef.Length == 0)
        {
            return target.IsZero ? Array.Empty<long>() : null;
        }

        if (coef.Length == 1)
        {
            BigInteger q = BigInteger.DivRem(target, coef[0], out BigInteger rem);
            return rem.IsZero && BigInteger.Abs(q) <= n ? new[] { (long)q } : null;
        }

        if (coef.Length == 2)
        {
            BigInteger p = coef[0], q = coef[1];
            var (g, s, t) = ExtGcd(BigInteger.Abs(p), BigInteger.Abs(q));
            if (!(target % g).IsZero)
            {
                return null;
            }

            BigInteger y1 = s * p.Sign * (target / g), y2 = t * q.Sign * (target / g);
            BigInteger u1 = q / g, u2 = -p / g;
            BigInteger lo = BigInteger.MinusOne << 4000, hi = BigInteger.One << 4000;
            foreach (var (y, u) in new[] { (y1, u1), (y2, u2) })
            {
                // -n <= y + j u <= n
                if (u.Sign > 0)
                {
                    lo = BigInteger.Max(lo, CeilDiv(-n - y, u));
                    hi = BigInteger.Min(hi, FloorDiv(n - y, u));
                }
                else
                {
                    lo = BigInteger.Max(lo, CeilDiv(n - y, u));
                    hi = BigInteger.Min(hi, FloorDiv(-n - y, u));
                }
            }

            return lo <= hi ? new[] { (long)(y1 + (lo * u1)), (long)(y2 + (lo * u2)) } : null;
        }

        int k = 0;
        for (int j = 1; j < coef.Length; j++)
        {
            if (BigInteger.Abs(coef[j]) > BigInteger.Abs(coef[k]))
            {
                k = j;
            }
        }

        var rest = coef.Where((_, j) => j != k).ToArray();
        BigInteger reach = n * rest.Aggregate(BigInteger.Zero, (acc, x) => acc + BigInteger.Abs(x));
        BigInteger gr = rest.Aggregate(BigInteger.Zero, BigInteger.GreatestCommonDivisor);
        for (long y = -n; y <= n; y++)
        {
            BigInteger rem = target - (coef[k] * y);
            if (BigInteger.Abs(rem) <= reach && (rem % gr).IsZero)
            {
                var sub = Feasible(rest, rem, n, ref work);
                if (sub != null)
                {
                    var res = new long[coef.Length];
                    for (int j = 0, m = 0; j < coef.Length; j++)
                    {
                        res[j] = j == k ? y : sub[m++];
                    }

                    return res;
                }
            }
        }

        return null;
    }

    /// <summary>
    /// Vertex criterion: an integer point of the LP-optimal face at norm exactly n (x_i = n sign r_i off J, |x_J| &lt;= n,
    /// lin.x = 0). Returns the full derivation or null. Only meaningful when n * L1Min == Delta (then w.x = Delta).
    /// </summary>
    public long[]? VertexPoint(long n)
    {
        int[] j = J;
        var x = new long[R.Length];
        BigInteger target = BigInteger.Zero;
        for (int i = 0; i < R.Length; i++)
        {
            if (!R[i].IsZero)
            {
                x[i] = R[i].Sign * n;
                target -= Lin[i] * x[i];
            }
        }

        long work = 0;
        var y = Feasible(j.Select(i => Lin[i]).ToArray(), target, n, ref work);
        if (y == null)
        {
            return null;
        }

        for (int q = 0; q < j.Length; q++)
        {
            x[j[q]] = y[q];
        }

        return x;
    }

    /// <summary>
    /// Exact minimal norm by enumerating (*), shell by shell from ceil(L*). Complete: any integer x of norm &lt;= N in a
    /// slice k >= 1 yields d in [0, 2N]^I solving (*) (slices k &lt;= -1 are the negatives). Returns null on budget.
    /// </summary>
    public (long N, long K, long[] X, long Work)? ExactMinimum(long nMax, long budget, out string note)
    {
        int[] jj = J;
        int[] ii = Enumerable.Range(0, R.Length).Where(i => !R[i].IsZero).ToArray();
        var rr = ii.Select(i => BigInteger.Abs(R[i])).ToArray();
        var order = Enumerable.Range(0, ii.Length).OrderByDescending(q => rr[q]).ToArray();
        var suff = new BigInteger[order.Length + 1];
        for (int q = order.Length - 1; q >= 0; q--)
        {
            suff[q] = BigInteger.GreatestCommonDivisor(suff[q + 1], rr[order[q]]);
        }

        var linJ = jj.Select(i => Lin[i]).ToArray();
        long work = 0;
        long n = (long)Ceil(LStar);
        var d = new long[ii.Length];
        while (n <= nMax)
        {
            long kMax = (long)(n * L1Min / Delta);
            for (long k = 1; k <= kMax; k++)
            {
                long[]? hit = null;
                bool Rec(int q, BigInteger rem)
                {
                    if (++work > budget)
                    {
                        throw new OperationCanceledException();
                    }

                    if (q == order.Length)
                    {
                        if (!rem.IsZero)
                        {
                            return false;
                        }

                        var x = new long[R.Length];
                        BigInteger target = BigInteger.Zero;
                        for (int t = 0; t < ii.Length; t++)
                        {
                            x[ii[t]] = R[ii[t]].Sign * (n - d[t]);
                            target -= Lin[ii[t]] * x[ii[t]];
                        }

                        var y = Feasible(linJ, target, n, ref work);
                        if (y == null)
                        {
                            return false;
                        }

                        for (int t = 0; t < jj.Length; t++)
                        {
                            x[jj[t]] = y[t];
                        }

                        hit = x;
                        return true;
                    }

                    int i = order[q];
                    if (!suff[q].IsZero && !(rem % suff[q]).IsZero)
                    {
                        return false;
                    }

                    long top = (long)BigInteger.Min(2 * n, rem / rr[i]);
                    for (long v = 0; v <= top; v++)
                    {
                        d[i] = v;
                        if (Rec(q + 1, rem - (v * rr[i])))
                        {
                            return true;
                        }
                    }

                    d[i] = 0;
                    return false;
                }

                try
                {
                    if (Rec(0, (n * L1Min) - (k * Delta)))
                    {
                        note = string.Empty;
                        return (n, k, hit!, work);
                    }
                }
                catch (OperationCanceledException)
                {
                    note = $"budget exceeded at N={n}, k={k}";
                    return null;
                }
            }

            n++;
        }

        note = "nMax reached";
        return null;
    }

    /// <summary>Independent check through the VES:ME PastenTriple: additive, Wronskian = k Delta != 0, norm as claimed.</summary>
    public bool Verify(long[] x, long norm, long k) =>
        Triple.IsAdditive(x) && Triple.Wronskian(x) == k * Delta && !Triple.Wronskian(x).IsZero && x.Max(Math.Abs) == norm;
}
