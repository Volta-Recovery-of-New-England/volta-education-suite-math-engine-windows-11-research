using System.Numerics;
using VoltaMathEngine.NumberTheory.Research.Core;

namespace VoltaMathEngine.NumberTheory.Research.R13;

/// <summary>
/// R13.1 section 4(d): batch tables f(1..X), H(1..X) by a smallest-prime-factor sieve and a signature cache.
/// Values are exact ("proven"); index 0 is unused.
/// </summary>
public sealed class FactorizationTable
{
    private FactorizationTable(long[] unordered, long[] ordered, int distinctSignatures)
    {
        Unordered = unordered;
        Ordered = ordered;
        DistinctSignatures = distinctSignatures;
    }

    public long[] Unordered { get; }
    public long[] Ordered { get; }
    public int DistinctSignatures { get; }
    public int Limit => Unordered.Length - 1;

    public static FactorizationTable Build(int limit)
    {
        if (limit < 1)
        {
            throw new ArgumentOutOfRangeException(nameof(limit));
        }

        int[] spf = PrimeSieve.SmallestPrimeFactors(limit);
        var f = new long[limit + 1];
        var h = new long[limit + 1];
        var cache = new Dictionary<ExponentSignature, (long F, long H)>();
        var exps = new List<int>(16);
        for (int n = 1; n <= limit; n++)
        {
            exps.Clear();
            int m = n;
            while (m > 1)
            {
                int p = spf[m];
                int e = 0;
                while (m % p == 0)
                {
                    m /= p;
                    e++;
                }

                exps.Add(e);
            }

            var s = new ExponentSignature(exps);
            if (!cache.TryGetValue(s, out var v))
            {
                BigInteger fv = FactorizationCounts.Unordered(s).Value;
                BigInteger hv = FactorizationCounts.Ordered(s).Value;
                v = ((long)fv, (long)hv);
                cache[s] = v;
            }

            f[n] = v.F;
            h[n] = v.H;
        }

        return new FactorizationTable(f, h, cache.Count);
    }
}

/// <summary>
/// R13.2 Dirichlet-series identities, as coefficient sieves (independent routes for the R13.1 tables):
/// sum f(n) n^-s = prod_{k &gt;= 2} (1 - k^-s)^-1 and sum H(n) n^-s = 1 / (2 - zeta(s)).
/// </summary>
public static class DirichletCoefficients
{
    /// <summary>Coefficients 1..N of prod_{k=2}^{N} (1 - k^-s)^-1 (factors k &gt; N do not affect n &lt;= N).</summary>
    public static long[] UnorderedEulerProduct(int limit)
    {
        var c = new long[limit + 1];
        c[1] = 1;
        for (int k = 2; k <= limit; k++)
        {
            // Multiply by 1/(1 - k^-s): c[n] += c[n/k] for n = k, 2k, ... in increasing order.
            for (int n = k; n <= limit; n += k)
            {
                c[n] = checked(c[n] + c[n / k]);
            }
        }

        return c;
    }

    /// <summary>Coefficients of 1/(2 - zeta(s)): H(1) = 1 and H(n) = sum_{d | n, d &lt; n} H(d), sieved forward.</summary>
    public static long[] OrderedInverse(int limit)
    {
        var h = new long[limit + 1];
        h[1] = 1;
        for (int d = 1; d <= limit; d++)
        {
            // h[d] is final here: all proper divisors of d are smaller than d.
            for (int m = 2 * d; m <= limit; m += d)
            {
                h[m] = checked(h[m] + h[d]);
            }
        }

        return h;
    }

    /// <summary>Checks (2 - zeta(s)) * sum H(n) n^-s = 1 coefficientwise up to N.</summary>
    public static bool OrderedIdentityHolds(long[] h)
    {
        ArgumentNullException.ThrowIfNull(h);
        int limit = h.Length - 1;
        var conv = new long[limit + 1];
        for (int d = 1; d <= limit; d++)
        {
            for (int m = d; m <= limit; m += d)
            {
                conv[m] = checked(conv[m] + h[d]);
            }
        }

        for (int n = 1; n <= limit; n++)
        {
            long lhs = checked((2 * h[n]) - conv[n]);
            if (lhs != (n == 1 ? 1 : 0))
            {
                return false;
            }
        }

        return true;
    }
}
