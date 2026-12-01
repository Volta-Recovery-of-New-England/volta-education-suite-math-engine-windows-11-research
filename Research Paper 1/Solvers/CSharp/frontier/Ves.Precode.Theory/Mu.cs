using System.Globalization;
using System.Numerics;
using VoltaMathEngine.NumberTheory.Lattices;
using VoltaMathEngine.NumberTheory.Research.R10;

namespace VoltaMathEngine.NumberTheory.Research.Theory;

/// <summary>
/// Exact l_inf successive minima lambda_1..lambda_{n-1} of Lambda_0 = {x : lin.x = 0, w.x = 0} (rank n-1 = r-2), for the
/// test of Corollary B' (M &lt;= L* + (1/2) sum lambda_i(Lambda_0)). Uses the VES:ME Q15.4 box enumeration (exhaustive for
/// |x_p| &lt;= R, every leaf rechecked exactly) with R doubled until n-1 independent vectors are found.
/// Successive minima by the greedy rule over vectors sorted by norm (matroid property). To bound memory, for each norm
/// value only a basis of the span of the vectors of that norm is kept (enough for the greedy rule).
/// Independence is decided exactly (fraction-free Gaussian elimination over Z).
/// </summary>
public static class Mu
{
    public static string Run(PastenFace face, long budget, long rCap)
    {
        PastenTriple t = face.Triple;
        int r = t.Primes.Count, need = r - 2;
        if (need < 1)
        {
            return "na\t\t\t";
        }

        var kernel = IntegerLinearAlgebra.Kernel(IntegerMatrix.FromRows(new[] { face.Lin, face.W }, r)).Value!.ToArray();
        if (kernel.Length != need)
        {
            return "rank?\t\t\t";
        }

        long totalNodes = 0;
        for (long R = 4; R <= rCap; R *= 2)
        {
            var buckets = new SortedDictionary<long, List<BigInteger[]>>();
            var gate = new object();
            long rr = R;
            var res = BoxEnumeration.VisitBoxParallel(kernel, () => rr, vec =>
            {
                long norm = (long)vec.Max(BigInteger.Abs);
                if (norm > rr || norm == 0)
                {
                    return;
                }

                if (!t.IsAdditive(vec.Select(z => (long)z).ToArray()) || !t.Wronskian(vec.Select(z => (long)z).ToArray()).IsZero)
                {
                    throw new InvalidOperationException("vector outside Lambda_0");
                }

                lock (gate)
                {
                    if (!buckets.TryGetValue(norm, out var list))
                    {
                        buckets[norm] = list = new List<BigInteger[]>();
                    }

                    if (list.Count < need && Independent(list, vec))
                    {
                        list.Add(vec);
                    }
                }
            }, budget - totalNodes);
            if (!res.HasValue)
            {
                return $"budget\t\t\tR={R}";
            }

            totalNodes += res.Value;
            var chosen = new List<BigInteger[]>();
            var minima = new List<long>();
            foreach (var (norm, list) in buckets)
            {
                foreach (var v in list)
                {
                    if (chosen.Count < need && Independent(chosen, v))
                    {
                        chosen.Add(v);
                        minima.Add(norm);
                    }
                }
            }

            if (minima.Count == need)
            {
                long sum = minima.Sum();
                return string.Join('\t', "ok", string.Join(',', minima), sum.ToString(CultureInfo.InvariantCulture), totalNodes);
            }
        }

        return $"rcap\t\t\t{totalNodes}";
    }

    /// <summary>Exact test: is v outside the Q-span of the rows of basis? (fraction-free elimination)</summary>
    private static bool Independent(List<BigInteger[]> basis, BigInteger[] v)
    {
        var rows = basis.Select(x => (BigInteger[])x.Clone()).Append((BigInteger[])v.Clone()).ToList();
        int m = rows.Count, d = v.Length, rank = 0;
        for (int col = 0; col < d && rank < m; col++)
        {
            int piv = -1;
            for (int i = rank; i < m; i++)
            {
                if (!rows[i][col].IsZero)
                {
                    piv = i;
                    break;
                }
            }

            if (piv < 0)
            {
                continue;
            }

            (rows[rank], rows[piv]) = (rows[piv], rows[rank]);
            for (int i = rank + 1; i < m; i++)
            {
                if (rows[i][col].IsZero)
                {
                    continue;
                }

                BigInteger f = rows[i][col], g = rows[rank][col];
                for (int k = 0; k < d; k++)
                {
                    rows[i][k] = (rows[i][k] * g) - (rows[rank][k] * f);
                }

                BigInteger h = 0;
                foreach (var z in rows[i])
                {
                    h = BigInteger.GreatestCommonDivisor(h, z);
                }

                if (h > 1)
                {
                    for (int k = 0; k < d; k++)
                    {
                        rows[i][k] /= h;
                    }
                }
            }

            rank++;
        }

        return rank == m;
    }
}
