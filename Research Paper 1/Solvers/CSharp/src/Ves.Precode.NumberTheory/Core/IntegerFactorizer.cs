namespace VoltaMathEngine.NumberTheory.Research.Core;

/// <summary>
/// Factorization of 64-bit integers. Stand-in for the Q2 factorization engine, which is not built in the precode tree:
/// deterministic Miller-Rabin with the first twelve prime bases (exact for every n &lt; 3.3e24, so for all ulong) and
/// Pollard rho with Brent's cycle detection.
/// </summary>
public static class IntegerFactorizer
{
    private static readonly ulong[] Bases = { 2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37 };

    public static bool IsPrime(ulong n)
    {
        if (n < 2)
        {
            return false;
        }

        foreach (ulong p in Bases)
        {
            if (n % p == 0)
            {
                return n == p;
            }
        }

        ulong d = n - 1;
        int s = 0;
        while ((d & 1) == 0)
        {
            d >>= 1;
            s++;
        }

        foreach (ulong a in Bases)
        {
            ulong x = PowMod(a, d, n);
            if (x == 1 || x == n - 1)
            {
                continue;
            }

            bool composite = true;
            for (int r = 1; r < s; r++)
            {
                x = MulMod(x, x, n);
                if (x == n - 1)
                {
                    composite = false;
                    break;
                }
            }

            if (composite)
            {
                return false;
            }
        }

        return true;
    }

    /// <summary>Prime factorization as (prime, exponent) pairs with increasing primes. Factorize(1) is empty.</summary>
    public static IReadOnlyList<(ulong Prime, int Exponent)> Factorize(ulong n)
    {
        if (n == 0)
        {
            throw new ArgumentOutOfRangeException(nameof(n), "0 has no factorization.");
        }

        var counts = new SortedDictionary<ulong, int>();
        foreach (ulong p in new ulong[] { 2, 3, 5, 7, 11, 13 })
        {
            while (n % p == 0)
            {
                counts[p] = counts.GetValueOrDefault(p) + 1;
                n /= p;
            }
        }

        var stack = new Stack<ulong>();
        if (n > 1)
        {
            stack.Push(n);
        }

        while (stack.Count > 0)
        {
            ulong m = stack.Pop();
            if (IsPrime(m))
            {
                counts[m] = counts.GetValueOrDefault(m) + 1;
                continue;
            }

            ulong d = PollardBrent(m);
            stack.Push(d);
            stack.Push(m / d);
        }

        return counts.Select(kv => (kv.Key, kv.Value)).ToArray();
    }

    private static ulong PollardBrent(ulong n)
    {
        if (n % 2 == 0)
        {
            return 2;
        }

        for (ulong c = 1; ; c++)
        {
            ulong y = 2, x = 2, g = 1, q = 1, ys = 2;
            int r = 1;
            const int block = 128;
            while (g == 1)
            {
                x = y;
                for (int i = 0; i < r; i++)
                {
                    y = Step(y, c, n);
                }

                int k = 0;
                while (k < r && g == 1)
                {
                    ys = y;
                    int lim = Math.Min(block, r - k);
                    for (int i = 0; i < lim; i++)
                    {
                        y = Step(y, c, n);
                        q = MulMod(q, x > y ? x - y : y - x, n);
                    }

                    g = Gcd(q, n);
                    k += block;
                }

                r *= 2;
            }

            if (g == n)
            {
                do
                {
                    ys = Step(ys, c, n);
                    g = Gcd(x > ys ? x - ys : ys - x, n);
                }
                while (g == 1);
            }

            if (g != n)
            {
                return g;
            }
        }
    }

    private static ulong Step(ulong y, ulong c, ulong n) => (ulong)((((UInt128)y * y) + c) % n);

    public static ulong MulMod(ulong a, ulong b, ulong m) => (ulong)((UInt128)a * b % m);

    public static ulong PowMod(ulong b, ulong e, ulong m)
    {
        ulong r = 1 % m;
        b %= m;
        while (e > 0)
        {
            if ((e & 1) == 1)
            {
                r = MulMod(r, b, m);
            }

            b = MulMod(b, b, m);
            e >>= 1;
        }

        return r;
    }

    public static ulong Gcd(ulong a, ulong b)
    {
        while (b != 0)
        {
            (a, b) = (b, a % b);
        }

        return a;
    }

    /// <summary>All divisors of n in increasing order.</summary>
    public static ulong[] Divisors(ulong n)
    {
        var divs = new List<ulong> { 1 };
        foreach (var (p, e) in Factorize(n))
        {
            int count = divs.Count;
            ulong pk = 1;
            for (int k = 1; k <= e; k++)
            {
                pk *= p;
                for (int i = 0; i < count; i++)
                {
                    divs.Add(divs[i] * pk);
                }
            }
        }

        divs.Sort();
        return divs.ToArray();
    }
}
