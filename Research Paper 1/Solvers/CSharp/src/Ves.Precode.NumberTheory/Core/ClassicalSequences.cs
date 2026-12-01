using System.Numerics;

namespace VoltaMathEngine.NumberTheory.Research.Core;

/// <summary>Exact classical counting sequences used as specialization fixtures.</summary>
public static class ClassicalSequences
{
    /// <summary>Partition numbers p(0..n) by Euler's pentagonal-number recurrence.</summary>
    public static BigInteger[] PartitionNumbers(int n)
    {
        var p = new BigInteger[n + 1];
        p[0] = BigInteger.One;
        for (int m = 1; m <= n; m++)
        {
            BigInteger s = BigInteger.Zero;
            for (int k = 1; ; k++)
            {
                int g1 = k * ((3 * k) - 1) / 2;
                if (g1 > m)
                {
                    break;
                }

                int sign = (k % 2 == 1) ? 1 : -1;
                s += sign * p[m - g1];
                int g2 = k * ((3 * k) + 1) / 2;
                if (g2 <= m)
                {
                    s += sign * p[m - g2];
                }
            }

            p[m] = s;
        }

        return p;
    }

    /// <summary>Bell numbers B_0..B_n by the Bell triangle.</summary>
    public static BigInteger[] BellNumbers(int n)
    {
        var bell = new BigInteger[n + 1];
        bell[0] = BigInteger.One;
        var row = new List<BigInteger> { BigInteger.One };
        for (int m = 1; m <= n; m++)
        {
            var next = new List<BigInteger> { row[^1] };
            foreach (BigInteger v in row)
            {
                next.Add(next[^1] + v);
            }

            row = next;
            bell[m] = row[0];
        }

        return bell;
    }

    /// <summary>Binomial coefficient C(n, k); 0 outside 0 &lt;= k &lt;= n.</summary>
    public static BigInteger Binomial(long n, long k)
    {
        if (k < 0 || n < 0 || k > n)
        {
            return BigInteger.Zero;
        }

        k = Math.Min(k, n - k);
        BigInteger r = BigInteger.One;
        for (long i = 1; i <= k; i++)
        {
            r = r * (n - k + i) / i;
        }

        return r;
    }

    public static BigInteger Factorial(int n)
    {
        BigInteger r = BigInteger.One;
        for (int i = 2; i <= n; i++)
        {
            r *= i;
        }

        return r;
    }

    /// <summary>All partitions of n as multiplicity maps part -> count (n = 0 gives one empty map).</summary>
    public static IEnumerable<Dictionary<int, int>> Partitions(int n)
    {
        foreach (int[] p in PartitionsNonIncreasing(n, n))
        {
            var map = new Dictionary<int, int>();
            foreach (int part in p)
            {
                map[part] = map.GetValueOrDefault(part) + 1;
            }

            yield return map;
        }
    }

    /// <summary>Partitions of n into parts &lt;= maxPart, as non-increasing arrays.</summary>
    public static IEnumerable<int[]> PartitionsNonIncreasing(int n, int maxPart)
    {
        if (n == 0)
        {
            yield return Array.Empty<int>();
            yield break;
        }

        for (int first = Math.Min(n, maxPart); first >= 1; first--)
        {
            foreach (int[] rest in PartitionsNonIncreasing(n - first, first))
            {
                var p = new int[rest.Length + 1];
                p[0] = first;
                rest.CopyTo(p, 1);
                yield return p;
            }
        }
    }
}
