using System.Numerics;

namespace VoltaMathEngine.NumberTheory.Research.Core;

/// <summary>Outcome of a big-integer factorization attempt.</summary>
/// <param name="Factors">(prime, exponent) pairs with increasing primes, or null when the budget ran out.</param>
/// <param name="Certified">
/// True when every prime factor was proved prime: deterministic Miller-Rabin with the first 13 prime bases is exact for
/// n &lt; 3.317e24. Larger factors pass a probable-prime test only, and then this is false.
/// </param>
public sealed record BigFactorization(IReadOnlyList<(BigInteger Prime, int Exponent)>? Factors, bool Certified);

/// <summary>
/// Factorization of arbitrary positive integers. Stand-in for the Q2 factorization engine (not built): trial division,
/// then Pollard rho (Brent) under an iteration budget. Q2's certified primality proofs are not reproduced, so factors
/// above 3.317e24 are reported as uncertified.
/// </summary>
public static class BigIntegerFactorizer
{
    private static readonly int[] MrBases = { 2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41 };
    private static readonly BigInteger DeterministicLimit = BigInteger.Parse("3317044064679887385961981", System.Globalization.CultureInfo.InvariantCulture);
    private static readonly int[] SmallPrimes = PrimeSieve.PrimesUpTo(1000);

    /// <summary>Miller-Rabin with 13 bases; returns (isProbablePrime, proven).</summary>
    public static (bool Prime, bool Proven) IsPrime(BigInteger n)
    {
        if (n < 2)
        {
            return (false, true);
        }

        if (n <= ulong.MaxValue)
        {
            return (IntegerFactorizer.IsPrime((ulong)n), true);
        }

        foreach (int p in SmallPrimes)
        {
            if (n % p == 0)
            {
                return (false, true);
            }
        }

        BigInteger d = n - 1;
        int s = 0;
        while (d.IsEven)
        {
            d >>= 1;
            s++;
        }

        foreach (int a in MrBases)
        {
            BigInteger x = BigInteger.ModPow(a, d, n);
            if (x.IsOne || x == n - 1)
            {
                continue;
            }

            bool composite = true;
            for (int r = 1; r < s; r++)
            {
                x = BigInteger.ModPow(x, 2, n);
                if (x == n - 1)
                {
                    composite = false;
                    break;
                }
            }

            if (composite)
            {
                return (false, true);
            }
        }

        return (true, n < DeterministicLimit);
    }

    public static BigFactorization Factorize(BigInteger n, long rhoBudget = 4_000_000)
    {
        if (n.Sign <= 0)
        {
            throw new ArgumentOutOfRangeException(nameof(n));
        }

        if (n <= ulong.MaxValue)
        {
            var small = IntegerFactorizer.Factorize((ulong)n).Select(pe => ((BigInteger)pe.Prime, pe.Exponent)).ToArray();
            return new BigFactorization(small, true);
        }

        var counts = new SortedDictionary<BigInteger, int>();
        foreach (int p in SmallPrimes)
        {
            while (n % p == 0)
            {
                counts[p] = counts.GetValueOrDefault(p) + 1;
                n /= p;
            }
        }

        bool certified = true;
        var stack = new Stack<BigInteger>();
        if (!n.IsOne)
        {
            stack.Push(n);
        }

        while (stack.Count > 0)
        {
            BigInteger m = stack.Pop();
            if (m <= ulong.MaxValue)
            {
                foreach (var (p, e) in IntegerFactorizer.Factorize((ulong)m))
                {
                    counts[p] = counts.GetValueOrDefault(p) + e;
                }

                continue;
            }

            var (prime, proven) = IsPrime(m);
            if (prime)
            {
                certified &= proven;
                counts[m] = counts.GetValueOrDefault(m) + 1;
                continue;
            }

            BigInteger? d = PollardBrent(m, rhoBudget);
            if (d is null)
            {
                return new BigFactorization(null, false);
            }

            stack.Push(d.Value);
            stack.Push(m / d.Value);
        }

        return new BigFactorization(counts.Select(kv => (kv.Key, kv.Value)).ToArray(), certified);
    }

    private static BigInteger? PollardBrent(BigInteger n, long budget)
    {
        long spent = 0;
        for (int c = 1; c < 50 && spent < budget; c++)
        {
            BigInteger y = 2, x = 2, g = BigInteger.One, q = BigInteger.One, ys = 2;
            long r = 1;
            const int block = 128;
            while (g.IsOne && spent < budget)
            {
                x = y;
                for (long i = 0; i < r; i++)
                {
                    y = ((y * y) + c) % n;
                }

                long k = 0;
                while (k < r && g.IsOne)
                {
                    ys = y;
                    long lim = Math.Min(block, r - k);
                    for (long i = 0; i < lim; i++)
                    {
                        y = ((y * y) + c) % n;
                        q = q * BigInteger.Abs(x - y) % n;
                    }

                    g = BigInteger.GreatestCommonDivisor(q, n);
                    k += block;
                    spent += lim;
                }

                r *= 2;
            }

            if (g == n)
            {
                do
                {
                    ys = ((ys * ys) + c) % n;
                    g = BigInteger.GreatestCommonDivisor(BigInteger.Abs(x - ys), n);
                }
                while (g.IsOne);
            }

            if (!g.IsOne && g != n)
            {
                return g;
            }
        }

        return null;
    }
}
