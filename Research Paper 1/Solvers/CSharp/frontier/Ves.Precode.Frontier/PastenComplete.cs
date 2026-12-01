using System.Diagnostics;
using System.Globalization;

namespace VoltaMathEngine.NumberTheory.Research.Frontier;

/// <summary>
/// R10.6 complete triple list: every abc triple a + b = c (a &lt; b, gcd(a, b) = 1) with c &lt;= N and quality
/// X = log c / log rad(abc) &gt;= qMin. Unlike the smooth-number search (R10.6W), nothing is assumed about the shape of a,
/// b or c, so the list is complete for its bounds.
///
/// Method. rad(n) for all n &lt;= N by a sieve (n is prime exactly when rad(n) is still 1 when the sieve reaches it).
/// X &gt;= qMin is rad(a) rad(b) rad(c) &lt;= c^(1/qMin) =: R(c). For each c set T = R(c) / rad(c); a must satisfy
/// rad(a) &lt;= T / rad(b) &lt;= T. The candidates a &lt; c/2 are taken from buckets [2^i, 2^(i+1)) sorted by radical, so each
/// c only reads the a with rad(a) &lt;= T. Every hit is rechecked with exact integer arithmetic (rad product against the
/// integer bound) and its quality recomputed. Option --brute N0 compares against a plain double loop for c &lt;= N0.
/// Arguments: N, qMin, output tsv [--brute N0].
/// </summary>
internal static class PastenComplete
{
    public static void Run(string[] args)
    {
        long n = long.Parse(args[0], CultureInfo.InvariantCulture);
        double qMin = double.Parse(args[1], CultureInfo.InvariantCulture);
        string outPath = args[2];
        int bi = Array.IndexOf(args, "--brute");
        long brute = bi >= 0 ? long.Parse(args[bi + 1], CultureInfo.InvariantCulture) : 0;
        var sw = Stopwatch.StartNew();

        var rad = new uint[n + 1];
        Array.Fill(rad, 1u);
        for (long p = 2; p <= n; p++)
        {
            if (rad[p] == 1)
            {
                for (long m = p; m <= n; m += p)
                {
                    rad[m] *= (uint)p;
                }
            }
        }

        Console.WriteLine($"radical sieve to {n}: {sw.Elapsed.TotalSeconds:F1} s");

        long half = n / 2;
        int nb = 0;
        while ((1L << nb) <= half)
        {
            nb++;
        }

        var bucketA = new uint[nb][];
        var bucketR = new uint[nb][];
        for (int i = 0; i < nb; i++)
        {
            long lo = 1L << i, hi = Math.Min((1L << (i + 1)) - 1, half);
            var arr = new uint[hi - lo + 1];
            var key = new uint[arr.Length];
            for (long a = lo; a <= hi; a++)
            {
                arr[a - lo] = (uint)a;
                key[a - lo] = rad[a];
            }

            Array.Sort(key, arr);
            bucketA[i] = arr;
            bucketR[i] = key;
        }

        Console.WriteLine($"buckets: {sw.Elapsed.TotalSeconds:F1} s");

        double inv = 1.0 / qMin;
        var hits = new System.Collections.Concurrent.ConcurrentBag<(long A, long B, double Q)>();
        long work = 0;
        Parallel.For(3L, n + 1, () => 0L, (c, _, local) =>
        {
            double rc = rad[c];
            double tf = Math.Pow(c, inv) * (1 + 1e-12) / rc;
            if (tf < 2)
            {
                return local;
            }

            uint tcap = tf >= uint.MaxValue ? uint.MaxValue : (uint)tf;
            long aMax = (c - 1) / 2;
            for (int i = 0; i < nb && (1L << i) <= aMax; i++)
            {
                uint[] keys = bucketR[i], vals = bucketA[i];
                int end = UpperBound(keys, tcap);
                local += end;
                for (int j = 0; j < end; j++)
                {
                    long a = vals[j];
                    if (a > aMax)
                    {
                        continue;
                    }

                    long b = c - a;
                    double prod = (double)keys[j] * rad[b];
                    if (prod > tf)
                    {
                        continue;
                    }

                    if (System.Numerics.BigInteger.GreatestCommonDivisor(a, b) != 1)
                    {
                        continue;
                    }

                    double q = Math.Log(c) / Math.Log(prod * rc);
                    if (q >= qMin - 1e-9)
                    {
                        hits.Add((a, b, q));
                    }
                }
            }

            return local;
        }, local => Interlocked.Add(ref work, local));

        // Exact recheck: rad(abc)^qMin <= c is tested on the rational qMin = num/den as rad^num <= c^den.
        var (qn, qd) = ToFraction(qMin);
        var list = hits.Where(h =>
        {
            var r3 = (System.Numerics.BigInteger)rad[h.A] * rad[h.B] * rad[h.A + h.B];
            return System.Numerics.BigInteger.Pow(r3, qn) <= System.Numerics.BigInteger.Pow(h.A + h.B, qd);
        }).OrderBy(h => h.A + h.B).ThenBy(h => h.A).ToList();
        Console.WriteLine($"enumeration: {sw.Elapsed.TotalSeconds:F1} s, {work} candidate reads; {hits.Count} float hits, {list.Count} exact hits with c <= {n}, X >= {qMin}");

        if (brute > 0)
        {
            var bset = new HashSet<(long, long)>();
            for (long c = 3; c <= brute; c++)
            {
                for (long a = 1; 2 * a < c; a++)
                {
                    long b = c - a;
                    if (System.Numerics.BigInteger.GreatestCommonDivisor(a, b) != 1)
                    {
                        continue;
                    }

                    var r3 = (System.Numerics.BigInteger)rad[a] * rad[b] * rad[c];
                    if (System.Numerics.BigInteger.Pow(r3, qn) <= System.Numerics.BigInteger.Pow(c, qd))
                    {
                        bset.Add((a, b));
                    }
                }
            }

            var fset = list.Where(h => h.A + h.B <= brute).Select(h => (h.A, h.B)).ToHashSet();
            Console.WriteLine($"brute-force check c <= {brute}: brute {bset.Count}, fast {fset.Count}, {(bset.SetEquals(fset) ? "IDENTICAL" : "MISMATCH")}");
            if (!bset.SetEquals(fset))
            {
                throw new InvalidOperationException("complete-list mismatch");
            }
        }

        File.WriteAllLines(outPath, list.Select(h => FormattableString.Invariant($"{h.A}\t{h.B}\t{h.Q:R}")));
        Console.WriteLine($"wrote {outPath}");
    }

    private static (int, int) ToFraction(double q)
    {
        for (int d = 1; d <= 1000; d++)
        {
            double num = q * d;
            if (Math.Abs(num - Math.Round(num)) < 1e-9)
            {
                return ((int)Math.Round(num), d);
            }
        }

        throw new ArgumentException("qMin must be a simple decimal");
    }

    private static int UpperBound(uint[] keys, uint t)
    {
        int lo = 0, hi = keys.Length;
        while (lo < hi)
        {
            int mid = (lo + hi) >>> 1;
            if (keys[mid] <= t)
            {
                lo = mid + 1;
            }
            else
            {
                hi = mid;
            }
        }

        return lo;
    }
}
