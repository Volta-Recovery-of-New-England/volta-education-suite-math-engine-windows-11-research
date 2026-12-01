using System.Diagnostics;
using System.Globalization;
using System.Numerics;

namespace VoltaMathEngine.NumberTheory.Research.Frontier;

/// <summary>
/// R10.6 complete triple list, segmented (R10.6D): every a + b = c (a &lt; b, gcd = 1) with c &lt;= N and
/// X = log c / log rad(abc) &gt;= qMin, for N beyond what one radical array holds.
///
/// Same condition as R10.6C: rad(a) rad(b) rad(c) &lt;= c^(1/qMin) =: R(c), T(c) = R(c)/rad(c), rad(a) &lt;= T(c).
/// Differences:
///  * rad is computed block by block (segmented sieve with primes up to sqrt(N); the cofactor left after removing
///    those primes is 1 or a single prime).
///  * a-candidates: every a &lt;= N/2 with rad(a) &lt;= Tmax = N^(1/qMin)/2 (rad(b) rad(c) &gt;= 2), stored in buckets
///    [2^i, 2^(i+1)) as packed words (rad(a) &lt;&lt; 36) | a, sorted (so by rad). Blocks are processed in increasing c, and a bucket is sorted as soon as the sieve has
///    passed its upper end; every a &lt;= c/2 lies in a completed bucket when c is processed (2^(i+1) &lt;= 2a &lt; c).
///  * rad(b), b = c - a: read from the current and previous block when b falls there, otherwise by trial division that
///    stops as soon as rad(b) is known to exceed U = T(c)/rad(a) (all prime factors of b divide rad(b) &lt;= U).
/// Every hit is rechecked with exact integers. Arguments: N, qMin, output tsv [block log2, default 26].
/// </summary>
internal static class PastenCompleteSeg
{
    public static void Run(string[] args)
    {
        long n = long.Parse(args[0], CultureInfo.InvariantCulture);
        double qMin = double.Parse(args[1], CultureInfo.InvariantCulture);
        string outPath = args[2];
        int lg = args.Length > 3 ? int.Parse(args[3], CultureInfo.InvariantCulture) : 26;
        long S = 1L << lg;
        var sw = Stopwatch.StartNew();
        double inv = 1.0 / qMin;
        long tmax = (long)(Math.Pow(n, inv) / 2 * (1 + 1e-12)) + 1;
        if (tmax > uint.MaxValue)
        {
            throw new ArgumentException("N too large for uint radicals of a");
        }

        int sq = (int)Math.Sqrt(n) + 2;
        var primes = SmallPrimes(sq);
        Console.WriteLine($"R10.6D: N = {n}, qMin = {qMin}, block 2^{lg}, Tmax = {tmax}, {primes.Length} sieving primes");

        // Buckets of a-candidates.
        long half = n / 2;
        int nb = 0;
        while ((1L << nb) <= half)
        {
            nb++;
        }

        // Each candidate is packed as (rad(a) << ABits) | a, so sorting the packed words sorts by rad(a) (then a).
        if (half >= 1L << ABits || tmax >= 1L << (64 - ABits))
        {
            throw new ArgumentException("N too large for the packed (rad, a) layout");
        }

        var bA = new List<ulong>[nb];
        var fA = new ulong[nb][];
        var sorted = new bool[nb];
        for (int i = 0; i < nb; i++)
        {
            bA[i] = new List<ulong>();
        }

        long prevLo = -1;
        ulong[]? prevRad = null;
        var hits = new System.Collections.Concurrent.ConcurrentBag<(long A, long B)>();

        // Checkpoint: hits are appended to <out>.hits after each block, and <out>.ckpt holds the last c whose pair
        // search is complete (written after the hits file is flushed). On restart, blocks up to that c are re-sieved
        // only to rebuild the a-candidate buckets (no pair search), and the saved hits with c <= ckpt are reloaded.
        string hitsPath = outPath + ".hits", ckptPath = outPath + ".ckpt";
        long resumeTo = 0;
        if (File.Exists(ckptPath))
        {
            var ck = File.ReadAllText(ckptPath).Trim().Split('\t');
            if (long.Parse(ck[0], CultureInfo.InvariantCulture) != n || ck[1] != qMin.ToString("R", CultureInfo.InvariantCulture) || int.Parse(ck[2], CultureInfo.InvariantCulture) != lg)
            {
                throw new InvalidOperationException("checkpoint is for different arguments");
            }

            resumeTo = long.Parse(ck[3], CultureInfo.InvariantCulture);
            var kept = new List<string>();
            foreach (var line in File.Exists(hitsPath) ? File.ReadAllLines(hitsPath) : Array.Empty<string>())
            {
                var f = line.Split('\t');
                if (f.Length != 2 || !long.TryParse(f[0], out long ha) || !long.TryParse(f[1], out long hb))
                {
                    continue;   // torn last line
                }

                if (ha + hb <= resumeTo)
                {
                    hits.Add((ha, hb));
                    kept.Add(line);
                }
            }

            File.WriteAllLines(hitsPath, kept);
            Console.WriteLine($"  resuming: pair search complete to c = {resumeTo}, {hits.Count} saved hits");
        }
        else
        {
            File.WriteAllText(hitsPath, "");
        }

        using var hitsOut = new StreamWriter(hitsPath, append: true);
        long work = 0, trial = 0, aCount = 0;
        for (long lo = 1; lo <= n; lo += S)
        {
            long len = Math.Min(S, n - lo + 1);
            ulong[] rad = SegRad(lo, len, primes);

            // Append a-candidates from this block (a <= half, rad <= tmax), then sort completed buckets.
            for (long i = 0; i < len; i++)
            {
                long a = lo + i;
                if (a > half)
                {
                    break;
                }

                if (rad[i] <= (ulong)tmax)
                {
                    int bi = 63 - BitOperations.LeadingZeroCount((ulong)a);
                    bA[bi].Add((rad[i] << ABits) | (ulong)a);
                    aCount++;
                }
            }

            long sieved = lo + len - 1;
            for (int i = 0; i < nb; i++)
            {
                if (!sorted[i] && ((1L << (i + 1)) - 1 <= sieved || sieved >= half))
                {
                    fA[i] = bA[i].ToArray();
                    bA[i] = null!;
                    Array.Sort(fA[i]);
                    sorted[i] = true;
                }
            }

            if (lo + len - 1 <= resumeTo)
            {
                prevLo = lo;
                prevRad = rad;
                continue;
            }

            if (lo <= resumeTo)
            {
                throw new InvalidOperationException("checkpoint not on a block boundary");
            }

            var blockHits = new System.Collections.Concurrent.ConcurrentBag<(long A, long B)>();
            long curLo = lo;
            ulong[] cur = rad;
            ulong[]? prv = prevRad;
            long pLo = prevLo;
            Parallel.For(0L, len, () => (0L, 0L), (ci, _, loc) =>
            {
                long c = curLo + ci;
                if (c < 3)
                {
                    return loc;
                }

                double rc = cur[ci];
                double tf = Math.Pow(c, inv) * (1 + 1e-12) / rc;
                if (tf < 2)
                {
                    return loc;
                }

                uint tcap = tf >= (1L << (64 - ABits)) - 1 ? (uint)((1L << (64 - ABits)) - 1) : (uint)tf;
                long aMax = (c - 1) / 2;
                for (int i = 0; i < nb && (1L << i) <= aMax; i++)
                {
                    if (!sorted[i])
                    {
                        throw new InvalidOperationException("bucket not complete");
                    }

                    ulong[] vals = fA[i];
                    int end = UpperBound(vals, ((ulong)tcap << ABits) | AMask);
                    loc.Item1 += end;
                    for (int j = 0; j < end; j++)
                    {
                        long a = (long)(vals[j] & AMask);
                        ulong ra = vals[j] >> ABits;
                        if (a > aMax)
                        {
                            continue;
                        }

                        long b = c - a;
                        double ub = tf / ra;   // rad(b) must be <= ub
                        if (ub < 2)
                        {
                            continue;
                        }

                        ulong rb;
                        if (b >= curLo)
                        {
                            rb = cur[b - curLo];
                        }
                        else if (prv is not null && b >= pLo)
                        {
                            rb = prv[b - pLo];
                        }
                        else
                        {
                            loc.Item2++;
                            rb = RadAtMost((ulong)b, ub >= ulong.MaxValue ? ulong.MaxValue : (ulong)ub, primes);
                            if (rb == 0)
                            {
                                continue;
                            }
                        }

                        if ((double)rb > ub || BigInteger.GreatestCommonDivisor(a, b) != 1)
                        {
                            continue;
                        }

                        blockHits.Add((a, b));
                    }
                }

                return loc;
            }, loc =>
            {
                Interlocked.Add(ref work, loc.Item1);
                Interlocked.Add(ref trial, loc.Item2);
            });

            foreach (var h in blockHits)
            {
                hits.Add(h);
                hitsOut.WriteLine(FormattableString.Invariant($"{h.A}\t{h.B}"));
            }

            hitsOut.Flush();
            string tmp = ckptPath + ".tmp";
            File.WriteAllText(tmp, FormattableString.Invariant($"{n}\t{qMin:R}\t{lg}\t{sieved}"));
            File.Move(tmp, ckptPath, overwrite: true);

            prevLo = lo;
            prevRad = rad;
            if (((lo - 1) / S) % 16 == 15 || lo + S > n)
            {
                Console.WriteLine($"  sieved to {sieved}: {sw.Elapsed.TotalSeconds:F0} s, {aCount} a-candidates, {work} reads, {trial} trial divisions, {hits.Count} hits");
            }
        }

        var (qn, qd) = ToFraction(qMin);
        var list = new List<(long A, long B, double Q)>();
        foreach (var (a, b) in hits)
        {
            long c = a + b;
            BigInteger r3 = ExactRad(a) * ExactRad(b) * ExactRad(c);
            if (BigInteger.Pow(r3, qn) <= BigInteger.Pow(c, qd))
            {
                list.Add((a, b, Math.Log(c) / BigInteger.Log(r3)));
            }
        }

        list = list.OrderBy(h => h.A + h.B).ThenBy(h => h.A).ToList();
        File.WriteAllLines(outPath, list.Select(h => FormattableString.Invariant($"{h.A}\t{h.B}\t{h.Q:R}")));
        Console.WriteLine($"done: {sw.Elapsed.TotalSeconds:F0} s; {hits.Count} float hits, {list.Count} exact hits with c <= {n}, X >= {qMin}; wrote {outPath}");
    }

    private static ulong[] SegRad(long lo, long len, int[] primes)
    {
        var rad = new ulong[len];
        var rem = new ulong[len];
        int chunks = Environment.ProcessorCount * 4;
        long cs = (len + chunks - 1) / chunks;
        Parallel.For(0, chunks, k =>
        {
            long s0 = k * cs, s1 = Math.Min(len, s0 + cs);
            for (long i = s0; i < s1; i++)
            {
                rem[i] = (ulong)(lo + i);
                rad[i] = 1;
            }

            foreach (int p in primes)
            {
                long first = ((lo + s0 + p - 1) / p * p) - lo;
                for (long i = first; i < s1; i += p)
                {
                    rad[i] *= (ulong)p;
                    ulong r = rem[i] / (ulong)p;
                    while (r % (ulong)p == 0)
                    {
                        r /= (ulong)p;
                    }

                    rem[i] = r;
                }
            }

            for (long i = s0; i < s1; i++)
            {
                if (rem[i] > 1)
                {
                    rad[i] *= rem[i];
                }
            }
        });
        return rad;
    }

    /// <summary>rad(b) if it is at most u, else 0. Every prime of b divides rad(b), so primes above u/found end the search.</summary>
    private static ulong RadAtMost(ulong b, ulong u, int[] primes)
    {
        ulong found = 1, r = b;
        foreach (int pi in primes)
        {
            ulong p = (ulong)pi;
            if (p * p > r)
            {
                break;
            }

            if (r % p == 0)
            {
                found *= p;
                if (found > u)
                {
                    return 0;
                }

                r /= p;
                while (r % p == 0)
                {
                    r /= p;
                }
            }
            else if (found * p > u)
            {
                return 0;   // r > 1 still has a prime factor >= p
            }
        }

        if (r > 1)
        {
            if (r > u / found)
            {
                return 0;
            }

            found *= r;
        }

        return found <= u ? found : 0;
    }

    private static BigInteger ExactRad(long v)
    {
        BigInteger r = 1;
        long m = v;
        for (long p = 2; p * p <= m; p++)
        {
            if (m % p == 0)
            {
                r *= p;
                while (m % p == 0)
                {
                    m /= p;
                }
            }
        }

        return m > 1 ? r * m : r;
    }

    private static int[] SmallPrimes(int limit)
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

    private const int ABits = 36;
    private const ulong AMask = (1UL << ABits) - 1;

    private static int UpperBound(ulong[] keys, ulong t)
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
