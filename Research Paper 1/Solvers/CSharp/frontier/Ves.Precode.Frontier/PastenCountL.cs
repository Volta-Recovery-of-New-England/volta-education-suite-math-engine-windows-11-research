using System.Diagnostics;
using System.Globalization;

namespace VoltaMathEngine.NumberTheory.Research.Frontier;

/// <summary>
/// R10.6E-count: exact |L| = #{n &lt;= N : rad(n) &lt;= R} and #{a &lt;= N/2 : rad(a) &lt;= T0} WITHOUT sieving to N, so the
/// enumerator's memory is known before it runs (8 bytes per entry, plus List growth). Every such n is uniquely
/// prod p_i^(e_i) with distinct primes, e_i &gt;= 1; a DFS over primes in increasing order with prod p_i &lt;= R and
/// n &lt;= N visits each exactly once. Args: N qMin T0 [T0 ...]. Bounds are computed exactly as in R10.6E.
/// </summary>
internal static class PastenCountL
{
    public static void Run(string[] args)
    {
        long n = long.Parse(args[0], CultureInfo.InvariantCulture);
        double qMin = double.Parse(args[1], CultureInfo.InvariantCulture);
        long tmax = (long)(Math.Pow(n, 1.0 / qMin) / 2 * (1 + 1e-12)) + 1;
        for (int ai = 2; ai < args.Length; ai++)
        {
            long t0 = long.Parse(args[ai], CultureInfo.InvariantCulture);
            long lb = (tmax / t0) + 1;
            var sw = Stopwatch.StartNew();
            long cl = Count(n, lb), ca = Count(n / 2, t0);
            Console.WriteLine($"N = {n}, q = {qMin}, Tmax = {tmax}, T0 = {t0}: |L| (rad <= {lb}) = {cl}, a-list (a <= N/2, rad <= T0) = {ca}; " +
                              $"packed {8.0 * (cl + ca) / (1L << 30):F2} GiB ({sw.Elapsed.TotalSeconds:F1} s)");
        }
    }

    public static long Count(long n, long r)
    {
        int[] pr = Primes((int)Math.Min(r, int.MaxValue - 1));
        long total = 1;   // n = 1
        object lk = new();
        Parallel.For(0, pr.Length, () => 0L, (i, _, loc) =>
        {
            long p = pr[i];
            if (p > n)
            {
                return loc;
            }

            for (long v = p; ; v *= p)
            {
                loc += Rec(i + 1, v, p, n, r, pr);
                if (v > n / p)
                {
                    break;
                }
            }

            return loc;
        }, loc => { lock (lk) { total += loc; } });
        return total;
    }

    // Counts the current value v plus all extensions by larger primes.
    private static long Rec(int idx, long v, long rad, long n, long r, int[] pr)
    {
        long c = 1;
        for (int i = idx; i < pr.Length; i++)
        {
            long p = pr[i];
            if (rad > r / p || v > n / p)
            {
                break;
            }

            for (long w = v * p; ; w *= p)
            {
                c += Rec(i + 1, w, rad * p, n, r, pr);
                if (w > n / p)
                {
                    break;
                }
            }
        }

        return c;
    }

    private static int[] Primes(int limit)
    {
        var comp = new bool[limit + 1];
        var list = new List<int>();
        for (int i = 2; i <= limit; i++)
        {
            if (!comp[i])
            {
                list.Add(i);
                for (long j = (long)i * i; j <= limit; j += i)
                {
                    comp[j] = true;
                }
            }
        }

        return list.ToArray();
    }
}
