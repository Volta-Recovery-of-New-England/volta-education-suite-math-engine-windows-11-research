using System.Numerics;
using VoltaMathEngine.NumberTheory.Research.Core;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.NumberTheory.Lattices;

/// <summary>
/// Q15.4 production-mode enumeration of all lattice vectors in a max-norm box |x_p| &lt;= m (Fincke-Pohst with
/// Schnorr-Euchner-style nesting over an LLL-reduced basis, Q15.4 section 2 "floating-point mode with error bounds and
/// exact final verification").
/// Pruning, all in double precision with safety margins (a branch is cut only when it is outside by a clear margin;
/// borderline branches are kept, so the enumeration stays exhaustive):
///   (1) the Euclidean ball |x|^2 &lt;= r m^2 that contains the box;
///   (2) per coordinate: at depth i the vector is x = u + w, with u fixed by the chosen coefficients and w in the span of
///       the first i Gram-Schmidt vectors with |w|^2 &lt;= T (the remaining radius), so |w_p| &lt;= sqrt(T P_i[p]) where
///       P_i[p] is the squared norm of the projection of e_p onto that span; cut if |u_p| &gt; m + sqrt(T P_i[p]).
/// Every leaf vector is recomputed in exact integers and its max-norm checked exactly before the visitor sees it.
/// Symmetry: only vectors whose highest-index nonzero coefficient is positive are visited (v and -v are one class).
/// The box bound may shrink during the run (boxBound is re-read at every node), which keeps exhaustiveness for the
/// final bound. The visitor must be thread-safe.
/// </summary>
public static class BoxEnumeration
{
    private const double Rel = 1e-9;

    public static ResearchResult<long> VisitBoxParallel(BigInteger[][] generators, Func<long> boxBound, Action<BigInteger[]> visit, long budget = 50_000_000_000)
    {
        ArgumentNullException.ThrowIfNull(visit);
        ArgumentNullException.ThrowIfNull(boxBound);
        var red = Lll.Reduce(generators).Value ?? throw new ArgumentException("Lattice rank is above the Q15.3 LLL limit (resource-limited).");
        BigInteger[][] b = red.Basis;
        int n = b.Length, dim = b[0].Length;
        if (b.SelectMany(row => row).Any(v => BigInteger.Abs(v) > (BigInteger.One << 50)))
        {
            return ResearchResult<long>.Limited("Q15.4 box enumeration: reduced basis entries exceed the double-precision range");
        }

        // Double Gram-Schmidt: bstar[j], normsq[j], mu[k, j].
        var bd = b.Select(row => row.Select(v => (double)v).ToArray()).ToArray();
        var bstar = new double[n][];
        var normsq = new double[n];
        var mu = new double[n, n];
        for (int i = 0; i < n; i++)
        {
            bstar[i] = (double[])bd[i].Clone();
            for (int j = 0; j < i; j++)
            {
                double dot = 0;
                for (int p = 0; p < dim; p++)
                {
                    dot += bd[i][p] * bstar[j][p];
                }

                mu[i, j] = dot / normsq[j];
                for (int p = 0; p < dim; p++)
                {
                    bstar[i][p] -= mu[i, j] * bstar[j][p];
                }
            }

            double s = 0;
            for (int p = 0; p < dim; p++)
            {
                s += bstar[i][p] * bstar[i][p];
            }

            normsq[i] = s;
        }

        // proj[i][p] = |projection of e_p onto span(b*_0 .. b*_{i-1})|^2.
        var proj = new double[n + 1][];
        proj[0] = new double[dim];
        for (int i = 1; i <= n; i++)
        {
            proj[i] = (double[])proj[i - 1].Clone();
            for (int p = 0; p < dim; p++)
            {
                proj[i][p] += bstar[i - 1][p] * bstar[i - 1][p] / normsq[i - 1];
            }
        }

        long total = 0;
        bool ok = true;
        int top = n - 1;
        double m0 = boxBound();
        double r2top = dim * m0 * m0 * (1 + Rel) + 1e-6;
        double stop = Math.Sqrt(r2top / normsq[top]);
        var tops = new List<long>();
        for (long v = 0; v <= (long)Math.Floor(stop + 1e-9); v++)
        {
            tops.Add(v);   // symmetry: highest coefficient >= 0
        }

        long share = Math.Max(1_000_000, budget);
        Parallel.ForEach(tops, new ParallelOptions { MaxDegreeOfParallelism = Environment.ProcessorCount }, yTop =>
        {
            var y = new long[n];
            var u = new double[n + 1][];
            for (int i = 0; i <= n; i++)
            {
                u[i] = new double[dim];
            }

            long count = 0;
            y[top] = yTop;
            double t = yTop;   // top GS coordinate t_top = y_top (no higher coefficients)
            for (int p = 0; p < dim; p++)
            {
                u[top][p] = t * bstar[top][p];
            }

            double part = normsq[top] * t * t;
            bool sub = Descend(top, part, yTop != 0);
            Interlocked.Add(ref total, count);
            if (!sub)
            {
                ok = false;
            }

            // Depth i has been fixed (y[i], u[i] set, part = partial squared length). Recurse into level i - 1.
            bool Descend(int i, double partial, bool nonzeroAbove)
            {
                if (++count > share)
                {
                    return false;
                }

                long m = boxBound();
                double r2 = dim * (double)m * m * (1 + Rel) + 1e-6;
                double rem = r2 - partial;
                if (rem < 0)
                {
                    return true;
                }

                // Coordinate pruning at depth i: x = u[i] + w, w in span(b*_0..b*_{i-1}), |w|^2 <= rem.
                for (int p = 0; p < dim; p++)
                {
                    double slack = Math.Sqrt(rem * proj[i][p]) * (1 + Rel) + 1e-6;
                    if (Math.Abs(u[i][p]) > m + slack)
                    {
                        return true;
                    }
                }

                if (i == 0)
                {
                    if (!nonzeroAbove)
                    {
                        return true;   // zero vector
                    }

                    var vec = new BigInteger[dim];
                    for (int k = 0; k < n; k++)
                    {
                        if (y[k] != 0)
                        {
                            for (int p = 0; p < dim; p++)
                            {
                                vec[p] += y[k] * b[k][p];
                            }
                        }
                    }

                    foreach (BigInteger v in vec)
                    {
                        if (BigInteger.Abs(v) > m)
                        {
                            return true;
                        }
                    }

                    visit(vec);
                    return true;
                }

                int j = i - 1;
                double c = 0;
                for (int k = j + 1; k < n; k++)
                {
                    c -= mu[k, j] * y[k];
                }

                double s = Math.Sqrt(rem / normsq[j]) * (1 + Rel) + 1e-9;
                long lo = (long)Math.Ceiling(c - s), hi = (long)Math.Floor(c + s);
                if (!nonzeroAbove)
                {
                    lo = Math.Max(lo, 0);   // symmetry: first nonzero (from the top) coefficient positive
                }

                for (long yj = lo; yj <= hi; yj++)
                {
                    double tj = yj - c;
                    double next = partial + (normsq[j] * tj * tj);
                    if (next > r2)
                    {
                        continue;
                    }

                    y[j] = yj;
                    for (int p = 0; p < dim; p++)
                    {
                        u[j][p] = u[i][p] + (tj * bstar[j][p]);
                    }

                    if (!Descend(j, next, nonzeroAbove || yj != 0))
                    {
                        return false;
                    }
                }

                y[j] = 0;
                return true;
            }
        });

        return ok
            ? ResearchResult<long>.Exact(total, $"Q15.4 box enumeration (float pruning with margins, exact leaves), {total} nodes")
            : ResearchResult<long>.Limited("Q15.4 box enumeration: node budget exhausted");
    }
}
