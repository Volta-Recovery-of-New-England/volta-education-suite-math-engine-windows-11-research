using System.Diagnostics;
using System.Globalization;
using System.Numerics;

namespace VoltaMathEngine.NumberTheory.Research.Frontier;

/// <summary>
/// R10.6 complete triple list, radical-split enumerator (R10.6E, 2026-11-30): every a + b = c (a &lt; b, gcd = 1) with
/// c &lt;= N and X = log c / log rad(abc) &gt;= qMin, in memory O(#{n &lt;= N : rad(n) &lt;= ~sqrt(Tmax)}) instead of
/// O(#{a &lt;= N/2 : rad(a) &lt;= Tmax}) (R10.6D).
///
/// Condition (as R10.6C/D): rad(a) rad(b) &lt;= T(c) := c^(1/qMin) / rad(c) &lt;= Tmax := N^(1/qMin) / 2.
/// Split lemma. Fix an integer threshold T0 &gt;= 1. Every hit has either
///   (A) rad(a) &lt;= T0, or
///   (B) rad(a) &gt; T0, and then rad(b) &lt; T(c)/T0 &lt;= Tmax/T0 and rad(c) &lt;= c^(1/qMin)/(rad(a) rad(b)) &lt; Tmax/T0 (rad(b) &gt;= 2).
/// The cases are disjoint. Part A runs block by block over all c exactly as R10.6D, but its a-list holds only
/// rad(a) &lt;= T0. Part B runs after the sieve over the list L = {n &lt;= N : rad(n) &lt;= Tmax/T0}: for c in L and b in L with
/// c/2 &lt; b &lt; c and rad(b) &lt;= T(c)/T0, rad(a) of a = c - b is found by bounded trial division and kept only if
/// T0 &lt; rad(a) &lt;= T(c)/rad(b). With T0 ~ sqrt(Tmax) both lists hold numbers of radical about sqrt(Tmax) only.
/// Every hit is rechecked with exact integers. Arguments: N, qMin, output tsv [block log2 = 26] [T0 = ceil(sqrt(Tmax))].
/// </summary>
internal static class PastenCompleteSplit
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
        long t0 = args.Length > 4 ? long.Parse(args[4], CultureInfo.InvariantCulture) : (long)Math.Ceiling(Math.Sqrt(tmax));
        long lb = (tmax / t0) + 1;   // rad bound of the list L
        int sq = (int)Math.Sqrt(n) + 2;
        var primes = SmallPrimes(sq);

        long half = n / 2;
        int vb = 64 - BitOperations.LeadingZeroCount((ulong)n);   // value bits (N < 2^vb)
        ulong vmask = (1UL << vb) - 1;
        if (vb > 56 || Math.Max(t0, lb) >= 1L << (64 - vb))
        {
            throw new ArgumentException("N too large for the packed (rad, value) layout");
        }

        Console.WriteLine($"R10.6E: N = {n}, qMin = {qMin}, block 2^{lg}, Tmax = {tmax}, T0 = {t0}, L radical bound {lb}, {primes.Length} sieving primes, {vb} value bits");

        int nb = 0;
        while ((1L << nb) <= n)
        {
            nb++;
        }

        var bA = new List<ulong>[nb];
        var fA = new ulong[nb][];
        var sorted = new bool[nb];
        var cntA = new int[nb][];
        var listL = new List<ulong>();   // packed (rad << vb) | u, rad(u) <= lb, in increasing u
        for (int i = 0; i < nb; i++)
        {
            bA[i] = new List<ulong>();
        }

        long prevLo = -1;
        ulong[]? prevRad = null;
        var hits = new System.Collections.Concurrent.ConcurrentBag<(long A, long B)>();

        string hitsPath = outPath + ".hits", ckptPath = outPath + ".ckpt";
        long resumeTo = 0;
        if (File.Exists(ckptPath))
        {
            var ck = File.ReadAllText(ckptPath).Trim().Split('\t');
            if (long.Parse(ck[0], CultureInfo.InvariantCulture) != n || ck[1] != qMin.ToString("R", CultureInfo.InvariantCulture) || int.Parse(ck[2], CultureInfo.InvariantCulture) != lg
                || long.Parse(ck[4], CultureInfo.InvariantCulture) != t0)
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
                    continue;
                }

                if (ha + hb <= resumeTo)
                {
                    hits.Add((ha, hb));
                    kept.Add(line);
                }
            }

            File.WriteAllLines(hitsPath, kept);
            Console.WriteLine($"  resuming: part A complete to c = {resumeTo}, {hits.Count} saved hits (part B always reruns)");
        }
        else
        {
            File.WriteAllText(hitsPath, "");
        }

        using var hitsOut = new StreamWriter(hitsPath, append: true);
        long work = 0, trial = 0, aCount = 0;
        double sieveSec = 0;
        for (long lo = 1; lo <= n; lo += S)
        {
            long len = Math.Min(S, n - lo + 1);
            long ts0 = Stopwatch.GetTimestamp();
            ulong[] rad = Rad(lo, len, primes);
            sieveSec += Stopwatch.GetElapsedTime(ts0).TotalSeconds;

            for (long i = 0; i < len; i++)
            {
                long a = lo + i;
                ulong ra = rad[i];
                if (a <= half && ra <= (ulong)t0)
                {
                    int bi = 63 - BitOperations.LeadingZeroCount((ulong)a);
                    bA[bi].Add((ra << vb) | (ulong)a);
                    aCount++;
                }

                if (ra <= (ulong)lb)
                {
                    listL.Add((ra << vb) | (ulong)a);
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
                    if (PrefixCount)
                    {
                        // cntA[i][r] = number of entries with rad <= r (r <= T0); equals UpperBound(fA[i], (r << vb) | vmask)
                        // because the keys are (rad << vb) | a sorted, so rad is non-decreasing along the array.
                        var cnt = new int[t0 + 1];
                        ulong[] fa = fA[i];
                        int k = 0;
                        for (long r = 0; r <= t0; r++)
                        {
                            while (k < fa.Length && (fa[k] >> vb) <= (ulong)r)
                            {
                                k++;
                            }

                            cnt[r] = k;
                        }

                        cntA[i] = cnt;
                    }

                    sorted[i] = true;
                }
            }

            if (sieved <= resumeTo)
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

                double tf = Math.Pow(c, inv) * (1 + 1e-12) / cur[ci];
                if (tf < 2)
                {
                    return loc;
                }

                ulong tcap = tf >= t0 ? (ulong)t0 : (ulong)tf;
                long aMax = (c - 1) / 2;
                for (int i = 0; i < nb && (1L << i) <= aMax; i++)
                {
                    if (!sorted[i])
                    {
                        throw new InvalidOperationException("bucket not complete");
                    }

                    ulong[] vals = fA[i];
                    int end = PrefixCount ? cntA[i][tcap] : UpperBound(vals, (tcap << vb) | vmask);
                    loc.Item1 += end;
                    for (int j = 0; j < end; j++)
                    {
                        long a = (long)(vals[j] & vmask);
                        ulong ra = vals[j] >> vb;
                        if (a > aMax)
                        {
                            continue;
                        }

                        long b = c - a;
                        double ub = tf / ra;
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
            File.WriteAllText(tmp, FormattableString.Invariant($"{n}\t{qMin:R}\t{lg}\t{sieved}\t{t0}"));
            File.Move(tmp, ckptPath, overwrite: true);

            prevLo = lo;
            prevRad = rad;
            if (((lo - 1) / S) % 16 == 15 || lo + S > n)
            {
                Console.WriteLine($"  A: sieved to {sieved}: {sw.Elapsed.TotalSeconds:F0} s (sieve {sieveSec:F0} s), {aCount} a-candidates, |L| = {listL.Count}, {work} reads, {trial} trial divisions, {hits.Count} hits");
            }
        }

        prevRad = null;
        fA = null!;

        // Part B over L. Buckets [2^i, 2^(i+1)) of L sorted by rad.
        long tb0 = Stopwatch.GetTimestamp();
        var bL = new List<ulong>[nb];
        for (int i = 0; i < nb; i++)
        {
            bL[i] = new List<ulong>();
        }

        foreach (ulong w in listL)
        {
            bL[63 - BitOperations.LeadingZeroCount(w & vmask)].Add(w);
        }

        var fL = bL.Select(l => { var arr = l.ToArray(); Array.Sort(arr); return arr; }).ToArray();
        bL = null!;
        long workB = 0, trialB = 0, hitsB = 0;
        var partB = new System.Collections.Concurrent.ConcurrentBag<(long A, long B)>();
        var cs = listL.ToArray();
        listL = null!;
        Parallel.For(0, cs.Length, () => (0L, 0L), (ci, _, loc) =>
        {
            long c = (long)(cs[ci] & vmask);
            ulong rc = cs[ci] >> vb;
            if (c < 3)
            {
                return loc;
            }

            double tf = Math.Pow(c, inv) * (1 + 1e-12) / rc;
            double bcap = tf / t0;   // rad(b) < T(c)/T0
            if (bcap < 2)
            {
                return loc;
            }

            ulong cap = bcap >= lb ? (ulong)lb : (ulong)bcap;
            long bMin = (c / 2) + 1;   // b > c/2  (b > a)
            for (int i = 63 - BitOperations.LeadingZeroCount((ulong)bMin); i < nb && (1L << i) < c; i++)
            {
                ulong[] vals = fL[i];
                int end = UpperBound(vals, (cap << vb) | vmask);
                loc.Item1 += end;
                for (int j = 0; j < end; j++)
                {
                    long b = (long)(vals[j] & vmask);
                    if (b < bMin || b >= c)
                    {
                        continue;
                    }

                    ulong rb = vals[j] >> vb;
                    double ua = tf / rb;   // rad(a) <= T(c)/rad(b), and rad(a) > T0
                    if (ua <= t0)
                    {
                        continue;
                    }

                    long a = c - b;
                    loc.Item2++;
                    ulong ra = RadAtMost((ulong)a, ua >= ulong.MaxValue ? ulong.MaxValue : (ulong)ua, primes);
                    if (ra == 0 || ra <= (ulong)t0 || (double)ra > ua || BigInteger.GreatestCommonDivisor(a, b) != 1)
                    {
                        continue;
                    }

                    partB.Add((a, b));
                }
            }

            return loc;
        }, loc =>
        {
            Interlocked.Add(ref workB, loc.Item1);
            Interlocked.Add(ref trialB, loc.Item2);
        });

        foreach (var h in partB)
        {
            hits.Add(h);
            hitsB++;
        }

        Console.WriteLine($"  B: |L| = {cs.Length}, {workB} reads, {trialB} trial divisions, {hitsB} hits, {Stopwatch.GetElapsedTime(tb0).TotalSeconds:F0} s");

        var (qn, qd) = ToFraction(qMin);
        var list = new List<(long A, long B, double Q)>();
        foreach (var (a, b) in hits.Distinct())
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
        Console.WriteLine($"done: {sw.Elapsed.TotalSeconds:F0} s (sieve {sieveSec:F0} s); {hits.Count} float hits ({hitsB} from part B), {list.Count} exact hits with c <= {n}, X >= {qMin}; wrote {outPath}");
    }

    // Part A bucket bounds by a prefix-count table instead of a binary search per (c, bucket). Same counts, so the same
    // reads and hits; R106E_PREFIX=0 restores the binary search.
    private static readonly bool PrefixCount = Environment.GetEnvironmentVariable("R106E_PREFIX") != "0";
    private static readonly bool OldSieve = Environment.GetEnvironmentVariable("R106E_OLDSIEVE") == "1";
    private static readonly bool SieveCheck = Environment.GetEnvironmentVariable("R106E_SIEVECHECK") == "1";

    private static ulong[] Rad(long lo, long len, int[] primes)
    {
        if (OldSieve)
        {
            return SegRad(lo, len, primes);
        }

        var r2 = SegRad2(lo, len, primes);
        if (SieveCheck && !r2.AsSpan().SequenceEqual(SegRad(lo, len, primes)))
        {
            throw new InvalidOperationException($"sieve mismatch in block at {lo}");
        }

        return r2;
    }

    /// <summary>
    /// Division-free segmented radical sieve. For every prime power p^e &lt;= hi with p &lt;= sqrt(N): sm[i] *= p, and for
    /// e = 1 also rad[i] *= p. Then sm[i] is the sqrt(N)-smooth part of n = lo + i, the cofactor n / sm[i] is 1 or one prime,
    /// and rad = rad_small * cofactor. One division per entry instead of one per (entry, prime factor, exponent).
    /// Primes below 2^16 (about 92% of all hits) are sieved in cache-sized sub-blocks with running offsets.
    /// </summary>
    private static ulong[] SegRad2(long lo, long len, int[] primes)
    {
        var rad = new ulong[len];
        var sm = new ulong[len];
        long hiV = lo + len - 1;
        var smallPp = new List<(long Pe, ulong P, bool First)>();
        var largePp = new List<(long Pe, ulong P, bool First)>();
        foreach (int pi in primes)
        {
            long p = pi;
            if (p > hiV)
            {
                break;
            }

            var dst = p < 65536 ? smallPp : largePp;
            for (long pe = p; pe <= hiV; pe = pe > hiV / p ? hiV + 1 : pe * p)
            {
                dst.Add((pe, (ulong)p, pe == p));
            }
        }

        var sPp = smallPp.ToArray();
        var lPp = largePp.ToArray();
        int chunks = Environment.ProcessorCount * 4;
        long cs = (len + chunks - 1) / chunks;
        const int Sub = 1 << 15;
        Parallel.For(0, chunks, k =>
        {
            long s0 = k * cs, s1 = Math.Min(len, s0 + cs);
            if (s0 >= s1)
            {
                return;
            }

            Array.Fill(rad, 1UL, (int)s0, (int)(s1 - s0));
            Array.Fill(sm, 1UL, (int)s0, (int)(s1 - s0));
            var next = new long[sPp.Length];
            for (int t = 0; t < sPp.Length; t++)
            {
                long pe = sPp[t].Pe;
                next[t] = ((lo + s0 + pe - 1) / pe * pe) - lo;
            }

            for (long b0 = s0; b0 < s1; b0 += Sub)
            {
                long b1 = Math.Min(s1, b0 + Sub);
                for (int t = 0; t < sPp.Length; t++)
                {
                    long i = next[t];
                    long pe = sPp[t].Pe;
                    ulong p = sPp[t].P;
                    if (sPp[t].First)
                    {
                        for (; i < b1; i += pe)
                        {
                            rad[i] *= p;
                            sm[i] *= p;
                        }
                    }
                    else
                    {
                        for (; i < b1; i += pe)
                        {
                            sm[i] *= p;
                        }
                    }

                    next[t] = i;
                }
            }

            foreach (var (pe, p, first) in lPp)
            {
                long i = ((lo + s0 + pe - 1) / pe * pe) - lo;
                if (first)
                {
                    for (; i < s1; i += pe)
                    {
                        rad[i] *= p;
                        sm[i] *= p;
                    }
                }
                else
                {
                    for (; i < s1; i += pe)
                    {
                        sm[i] *= p;
                    }
                }
            }

            for (long i = s0; i < s1; i++)
            {
                ulong cof = (ulong)(lo + i) / sm[i];
                if (cof > 1)
                {
                    rad[i] *= cof;
                }
            }
        });
        return rad;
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

    private static readonly bool OldRad = Environment.GetEnvironmentVariable("R106E_OLDRAD") == "1";
    private static readonly bool RadCheck = Environment.GetEnvironmentVariable("R106E_RADCHECK") == "1";

    /// <summary>rad(b) if rad(b) &lt;= u, else 0.</summary>
    private static ulong RadAtMost(ulong b, ulong u, int[] primes)
    {
        if (OldRad)
        {
            return RadAtMostOld(b, u, primes);
        }

        ulong v = RadAtMostPP(b, u, primes);
        if (RadCheck && v != RadAtMostOld(b, u, primes))
        {
            throw new InvalidOperationException($"RadAtMost mismatch b={b} u={u}");
        }

        return v;
    }

    /// <summary>
    /// Trial division with the prime-power shortcut. At a prime p not dividing the cofactor r (all prime factors of r
    /// are &gt;= p) with budget U = u / found: if p &gt; U, rad(b) &gt; u. If p^2 &gt; U, r can carry at most one more distinct
    /// prime (two would give rad &gt;= p^2 &gt; U), so rad(b) &lt;= u iff r = q^e with q &lt;= U; such a q is then prime (a composite
    /// q with prime factors &gt;= p has q &gt;= p^2 &gt; U). This stops trial division near sqrt(U) instead of U.
    /// </summary>
    private static readonly double PpCost = double.TryParse(Environment.GetEnvironmentVariable("R106E_PPCOST"), NumberStyles.Float, CultureInfo.InvariantCulture, out double pc) ? pc : 30;

    private static ulong RadAtMostPP(ulong b, ulong u, int[] primes)
    {
        ulong found = 1, r = b;
        bool skipPP = false;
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

                continue;
            }

            ulong uu = u / found;
            if (p > uu)
            {
                return 0;
            }

            if (!skipPP && p * p > uu)
            {
                // r >= p^2 > uu, so e >= 2; q in [p, uu] forces e in [ln r / ln uu, ln r / ln p]. Use the shortcut only when
                // those few root tests are clearly cheaper than trial division by the primes in (p, uu] (about
                // (uu - p) / ln uu of them); otherwise finish by plain trial division (same answer either way).
                double lr = Math.Log(r);
                int eLo = Math.Max(2, (int)Math.Ceiling(lr / Math.Log(uu) - 1e-9));
                int eHi = (int)Math.Floor(lr / Math.Log(p) + 1e-9);
                double trialLeft = (uu - p) / Math.Log(uu);
                if ((eHi - eLo + 1) * PpCost < trialLeft)
                {
                    ulong q = PrimePowerBase(r, p, eLo, eHi);
                    return q != 0 && q <= uu ? found * q : 0;
                }

                skipPP = true;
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

    /// <summary>Some q with q^e = r (e &gt;= 1) and q &gt;= p, smallest such q found over e, or 0 if none (r &gt; 1).</summary>
    private static ulong PrimePowerBase(ulong r, ulong p, int eLo, int eHi)
    {
        // Smallest q >= p with q^e = r for some e in [eLo, eHi], or 0. Larger e gives smaller q, so scan e downward.
        for (int e = eHi; e >= eLo; e--)
        {
            ulong q0 = (ulong)Math.Round(Math.Pow(r, 1.0 / e));
            for (ulong q = q0 > 0 ? q0 - 1 : 0; q <= q0 + 1; q++)
            {
                if (q >= p && IPow(q, e) == r)
                {
                    return q;
                }
            }
        }

        return 0;
    }

    private static ulong IPow(ulong q, int e)
    {
        ulong v = 1;
        for (int i = 0; i < e; i++)
        {
            if (q != 0 && v > ulong.MaxValue / q)
            {
                return 0;
            }

            v *= q;
        }

        return v;
    }

    private static ulong RadAtMostOld(ulong b, ulong u, int[] primes)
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
                return 0;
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
