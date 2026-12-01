namespace VoltaMathEngine.NumberTheory.Research.Core;

/// <summary>Prime tables. Stand-in for Q11 prime tables, which are not built in the precode tree.</summary>
public static class PrimeSieve
{
    /// <summary>All primes &lt;= limit by the sieve of Eratosthenes.</summary>
    public static int[] PrimesUpTo(int limit)
    {
        if (limit < 2)
        {
            return Array.Empty<int>();
        }

        var composite = new bool[limit + 1];
        var primes = new List<int>();
        for (int i = 2; i <= limit; i++)
        {
            if (composite[i])
            {
                continue;
            }

            primes.Add(i);
            for (long j = (long)i * i; j <= limit; j += i)
            {
                composite[j] = true;
            }
        }

        return primes.ToArray();
    }

    /// <summary>The first <paramref name="count"/> primes.</summary>
    public static int[] FirstPrimes(int count)
    {
        int limit = 16;
        while (true)
        {
            int[] p = PrimesUpTo(limit);
            if (p.Length >= count)
            {
                return p[..count];
            }

            limit *= 2;
        }
    }

    /// <summary>Smallest-prime-factor table for 0..limit (spf[1] = 1, spf[0] = 0).</summary>
    public static int[] SmallestPrimeFactors(int limit)
    {
        var spf = new int[limit + 1];
        if (limit >= 1)
        {
            spf[1] = 1;
        }

        for (int i = 2; i <= limit; i++)
        {
            if (spf[i] != 0)
            {
                continue;
            }

            spf[i] = i;
            for (long j = (long)i * i; j <= limit; j += i)
            {
                if (spf[j] == 0)
                {
                    spf[j] = i;
                }
            }
        }

        return spf;
    }
}
