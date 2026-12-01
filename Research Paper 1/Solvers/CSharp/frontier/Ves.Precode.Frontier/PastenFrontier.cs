using System.Numerics;
using VoltaMathEngine.NumberTheory.Lattices;
using VoltaMathEngine.NumberTheory.Research.Core;
using VoltaMathEngine.NumberTheory.Research.R10;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.NumberTheory.Research.Frontier;

/// <summary>
/// R10.6 frontier: certified minimal Pasten-derivation norms for many abc triples through the E8 route the spec names
/// (Q15.2 integer kernel of the additivity form; Q15.4 exact enumeration). A derivation with max-norm N has squared
/// Euclidean norm at most r N^2, so enumerating that ball is exhaustive for max-norm N; the first N at which the ball
/// holds an independent (W != 0) derivation of max-norm &lt;= N certifies the minimum. Nothing here bears on abc.
/// </summary>
internal static class PastenFrontier
{
    public static void Run(string[] args)
    {
        int top = args.Length > 0 ? int.Parse(args[0]) : 40;
        int skip = args.Length > 1 ? int.Parse(args[1]) : 0;   // resume: skip triples already certified
        Console.WriteLine("R10.6 frontier: certified minimal derivation norms via E8 (kernel lattice + exact enumeration)");

        // Reproduce the five Laniewski-Muller triples first (minimal norms 4, 6, 20, 23, and 601 for 2 + 3^10 109 = 23^5).
        var known = new (BigInteger A, BigInteger B, long Norm)[]
        {
            (1, 80, 4), (3, 125, 6), (1, 2400, 20), (1, 4374, 23), (2, BigInteger.Pow(3, 10) * 109, 601),
        };
        foreach (var (a, b, norm) in skip == 0 ? known : Array.Empty<(BigInteger, BigInteger, long)>())
        {
            var res = MinimalNorm(a, b, out string detail);
            Console.WriteLine($"  L-M check {a} + {b}: {detail} (paper: {norm}) {(res == norm ? "MATCH" : "MISMATCH")}");
        }

        // Candidate triples 1 + b = c with b or c 13-smooth, c < 10^12, ranked by quality X = log c / log rad(abc).
        int[] primes = { 2, 3, 5, 7, 11, 13 };
        var smooth = new List<long> { 1 };
        foreach (int p in primes)
        {
            int count = smooth.Count;
            for (int i = 0; i < count; i++)
            {
                long v = smooth[i];
                while ((v *= p) < 1_000_000_000_000L)
                {
                    smooth.Add(v);
                }
            }
        }

        var cands = new List<(double Q, BigInteger A, BigInteger B)>();
        foreach (long s in smooth.Where(s => s > 2))
        {
            foreach (var (a, b) in new[] { (1L, s - 1), (1L, s) })
            {
                if (b < 1 || BigInteger.GreatestCommonDivisor(a, b) != 1)
                {
                    continue;
                }

                var t = new PastenTriple(a, b);
                if (t.Quality > 1.3)
                {
                    cands.Add((t.Quality, a, b));
                }
            }
        }

        var best = cands.DistinctBy(x => (x.A, x.B)).OrderByDescending(x => x.Q).Take(top).ToList();
        Console.WriteLine($"{cands.Count} candidate triples with quality > 1.3 (1 + b = c, b or c 13-smooth, c < 10^12); certifying the top {best.Count}:");
        foreach (var (q, a, b) in best.Skip(skip))
        {
            var t = new PastenTriple(a, b);
            long n = MinimalNorm(a, b, out string detail);
            double lhs = n > 0 ? BigInteger.Log(t.C) - BigInteger.Log(t.Radical) : double.NaN;
            Console.WriteLine($"  {a} + {b} = {t.C}: X = {q:F4}, primes {t.Primes.Count}; {detail}; log(c/rad) = {lhs:F3}, log N = {Math.Log(Math.Max(n, 1)):F3}");
        }
    }

    /// <summary>
    /// Wide run: triples a + b = c with a small and smooth (a &lt;= aMax), and b or c P-smooth up to cMax, ranked by quality;
    /// the top K are certified in parallel across all cores (one triple per core; each enumeration streams, so memory
    /// stays flat). Arguments: K, cMax exponent (10^e), largest smooth prime, aMax, minimum quality.
    /// </summary>
    public static void RunWide(string[] args)
    {
        int top = args.Length > 0 ? int.Parse(args[0]) : 120;
        int cExp = args.Length > 1 ? int.Parse(args[1]) : 15;
        int pMax = args.Length > 2 ? int.Parse(args[2]) : 19;
        int aMax = args.Length > 3 ? int.Parse(args[3]) : 64;
        double qMin = args.Length > 4 ? double.Parse(args[4], System.Globalization.CultureInfo.InvariantCulture) : 1.4;
        long cMax = (long)Math.Pow(10, cExp);
        int[] primes = PrimeSieve.PrimesUpTo(pMax);
        var smooth = new List<long> { 1 };
        foreach (int p in primes)
        {
            int count = smooth.Count;
            for (int i = 0; i < count; i++)
            {
                long v = smooth[i];
                while (v <= cMax / p)
                {
                    v *= p;
                    smooth.Add(v);
                }
            }
        }

        smooth.Sort();
        long[] smallA = smooth.Where(a => a <= aMax).ToArray();
        Console.WriteLine($"R10.6 wide run: {smooth.Count} {pMax}-smooth numbers <= 10^{cExp}; a in {smallA.Length} smooth values <= {aMax}; quality >= {qMin}; certifying the top {top} on {Environment.ProcessorCount} cores");

        static ulong Rad(ulong n)
        {
            ulong r = 1;
            foreach (var (p, _) in IntegerFactorizer.Factorize(n))
            {
                r *= p;
            }

            return r;
        }

        string cache = Path.Combine("runs", "frontier", FormattableString.Invariant($"triples_c1e{cExp}_p{pMax}_a{aMax}_q{qMin}.tsv"));
        var found = new System.Collections.Concurrent.ConcurrentDictionary<(long, long), double>();
        if (File.Exists(cache))
        {
            foreach (string ln in File.ReadLines(cache))
            {
                var f3 = ln.Split('	');
                found[(long.Parse(f3[0], System.Globalization.CultureInfo.InvariantCulture), long.Parse(f3[1], System.Globalization.CultureInfo.InvariantCulture))] = double.Parse(f3[2], System.Globalization.CultureInfo.InvariantCulture);
            }

            Console.WriteLine($"loaded {found.Count} triples from cache {cache} (phase 1 skipped)");
        }
        else
        {
            Parallel.ForEach(smooth.Where(s => s >= 2), s =>
            {
                ulong radS = Rad((ulong)s);
                foreach (long a in smallA)
                {
                    foreach (var (x, y) in new[] { (a, s), (a, s - a) })   // a + s = c (b smooth), or a + (s - a) = s (c smooth)
                    {
                        if (y < 1 || x + y > cMax || BigInteger.GreatestCommonDivisor(x, y) != 1)
                        {
                            continue;
                        }

                        long c = x + y;
                        ulong other = y == s ? (ulong)c : (ulong)y;
                        double rad = Rad((ulong)x) * (double)radS * Rad(other);
                        double q = Math.Log(c) / Math.Log(rad);
                        if (q >= qMin)
                        {
                            var key = x <= y ? (x, y) : (y, x);
                            found.TryAdd(key, q);
                        }
                    }
                }
            });
            File.WriteAllLines(cache, found.Select(kv => FormattableString.Invariant($"{kv.Key.Item1}	{kv.Key.Item2}	{kv.Value:R}")));
            Console.WriteLine($"cached {found.Count} triples to {cache}");
        }

        var best = found.OrderByDescending(kv => kv.Value).Take(top).ToList();
        if (args.Length > 5 && Directory.Exists(args[5]))
        {
            // Skip triples already certified in archived outputs (resume).
            var already = new HashSet<(long, long)>();
            foreach (string f in Directory.GetFiles(args[5], "r10_6*.out"))
            {
                foreach (System.Text.RegularExpressions.Match mt in System.Text.RegularExpressions.Regex.Matches(ReadShared(f), @"(\d+) \+ (\d+) = \d+[^
]*certified minimal norm"))
                {
                    already.Add((long.Parse(mt.Groups[1].Value, System.Globalization.CultureInfo.InvariantCulture), long.Parse(mt.Groups[2].Value, System.Globalization.CultureInfo.InvariantCulture)));
                }
            }

            int before = best.Count;
            best = best.Where(kv => !already.Contains(kv.Key)).ToList();
            Console.WriteLine($"resume: skipping {before - best.Count} triples already certified in {args[5]}; remaining: {string.Join("; ", best.Select(kv => $"{kv.Key.Item1} + {kv.Key.Item2}"))}");
        }
        Console.WriteLine($"{found.Count} triples with quality >= {qMin}; top quality {best.FirstOrDefault().Value:F4}");
        var gate = new object();
        int done = 0;
        Parallel.ForEach(best, new ParallelOptions { MaxDegreeOfParallelism = Environment.ProcessorCount }, kv =>
        {
            var (a, b) = kv.Key;
            var t = new PastenTriple(a, b);
            var sw = System.Diagnostics.Stopwatch.StartNew();
            long n = MinimalNorm(a, b, out string detail);
            lock (gate)
            {
                done++;
                Console.WriteLine($"  [{done}/{best.Count}] {a} + {b} = {t.C}: X = {kv.Value:F4}, primes {t.Primes.Count}; {detail}; {sw.Elapsed.TotalSeconds:F0} s");
            }
        });
    }

    /// <summary>
    /// Regression: recompute every triple in the verified table (runs/frontier/r10_6_table.md) with the box certifier
    /// and compare norms; prints per-triple time.
    /// </summary>
    public static void RunRegression(string[] args)
    {
        string table = args.Length > 0 ? args[0] : Path.Combine("runs", "frontier", "r10_6_table.md");
        int ok = 0, bad = 0;
        double totalSeconds = 0;
        foreach (string line in File.ReadLines(table).Skip(2))
        {
            var cells = line.Split('|', StringSplitOptions.TrimEntries | StringSplitOptions.RemoveEmptyEntries);
            var tri = cells[0].Split(new[] { '+', '=' }, StringSplitOptions.TrimEntries);
            BigInteger a = BigInteger.Parse(tri[0], System.Globalization.CultureInfo.InvariantCulture);
            BigInteger b = BigInteger.Parse(tri[1], System.Globalization.CultureInfo.InvariantCulture);
            long expected = long.Parse(cells[3], System.Globalization.CultureInfo.InvariantCulture);
            var sw = System.Diagnostics.Stopwatch.StartNew();
            long got = MinimalNormBox(a, b, out string detail);
            totalSeconds += sw.Elapsed.TotalSeconds;
            bool match = got == expected;
            ok += match ? 1 : 0;
            bad += match ? 0 : 1;
            Console.WriteLine($"  {(match ? "MATCH" : "MISMATCH")} {cells[0]}: expected {expected}, box {got} ({sw.Elapsed.TotalSeconds:F1} s) {detail}");
        }

        Console.WriteLine($"regression: {ok} match, {bad} mismatch, total box time {totalSeconds:F1} s");
    }

    /// <summary>Selects the certifier: box (default, refined) or ball (original).</summary>
    public static bool UseBall { get; set; }

    private static long MinimalNorm(BigInteger a, BigInteger b, out string detail) =>
        UseBall ? MinimalNormBall(a, b, out detail) : MinimalNormBox(a, b, out detail);

    /// <summary>
    /// Refined certifier: max-norm box enumeration (BoxEnumeration) with a bound that starts at m and shrinks to k - 1
    /// whenever an independent derivation of max-norm k is found; when the run ends, every lattice vector of max-norm
    /// at most best - 1 has been visited, so best is the certified minimum. If nothing is found, m doubles.
    /// </summary>
    private static long MinimalNormBox(BigInteger a, BigInteger b, out string detail)
    {
        var t = new PastenTriple(a, b);
        int r = t.Primes.Count;
        var lin = new BigInteger[r];
        for (int i = 0; i < r; i++)
        {
            var e = new long[r];
            e[i] = 1;
            lin[i] = Coefficient(t, e);
        }

        var kernel = IntegerLinearAlgebra.Kernel(IntegerMatrix.FromRows(new[] { lin }, r)).Value!.ToArray();

        // Bound growth with the fast parallel box search itself: 8, 16, 32, ... (2x steps keep the total within about
        // twice the final level); each level shrinks to k - 1 as soon as a derivation of max-norm k appears.
        long m0 = long.MaxValue;
        long start = 8;
        for (long m = start; m <= (1L << 40); m *= 2)
        {
            long bound = m;
            long[]? bestX = null;
            BigInteger bestW = 0;
            var gate = new object();
            var res = BoxEnumeration.VisitBoxParallel(kernel, () => Volatile.Read(ref bound), vec =>
            {
                long norm = MaxAbs(vec);
                long[] x = vec.Select(z => (long)z).ToArray();
                if (norm > Volatile.Read(ref bound) || !t.IsAdditive(x))
                {
                    return;
                }

                BigInteger w = t.Wronskian(x);
                if (w.IsZero)
                {
                    return;
                }

                lock (gate)
                {
                    if (norm <= bound)
                    {
                        bestX = x;
                        bestW = w;
                        Volatile.Write(ref bound, norm - 1);
                    }
                }
            });
            if (!res.HasValue)
            {
                detail = $"budget exhausted at box bound {m}";
                return -1;
            }

            if (bestX is not null)
            {
                long best = bound + 1;
                detail = $"certified minimal norm {best} (box enumeration, start bound {m} from probe {(m0 == long.MaxValue ? 0 : m0)}, {res.Value} nodes), derivation ({string.Join(", ", bestX)}), |W| = {BigInteger.Abs(bestW)}";
                return best;
            }
        }

        detail = "no independent derivation found up to the box bound";
        return -1;
    }

    /// <summary>Original certifier (bound-first, then one exhaustive Euclidean ball r m0^2).</summary>
    private static long MinimalNormBall(BigInteger a, BigInteger b, out string detail)
    {
        var t = new PastenTriple(a, b);
        int r = t.Primes.Count;
        // Additivity form: lin_p = c_p(a) + c_p(b) - c_p(c); derivations = integer kernel of the 1 x r matrix lin.
        var lin = new BigInteger[r];
        for (int i = 0; i < r; i++)
        {
            var e = new long[r];
            e[i] = 1;
            lin[i] = Coefficient(t, e);
        }

        var kernel = IntegerLinearAlgebra.Kernel(IntegerMatrix.FromRows(new[] { lin }, r)).Value!.ToArray();
        // Phase A (upper bound): grow a Euclidean ball until it holds an independent derivation; m0 = its best max-norm.
        long m0 = long.MaxValue;
        for (long rad2 = 16L * r; m0 == long.MaxValue && rad2 < (1L << 60); rad2 *= 2)
        {
            var probe = Enumeration.VisitWithinNorm(kernel, new Rational(rad2, 1), (vec, _) =>
            {
                long norm = MaxAbs(vec);
                if (norm < m0)
                {
                    long[] x = vec.Select(z => (long)z).ToArray();
                    if (t.IsAdditive(x) && !t.Wronskian(x).IsZero)
                    {
                        m0 = norm;
                    }
                }
            }, 2_000_000_000);
            if (!probe.HasValue)
            {
                detail = $"budget exhausted while bounding (radius^2 {rad2})";
                return -1;
            }
        }

        if (m0 == long.MaxValue)
        {
            detail = "no independent derivation found while bounding";
            return -1;
        }

        // Phase B (certificate): one exhaustive ball of squared radius r m0^2, split across all cores. Every derivation of
        // max-norm <= m0 lies in it, so the smallest max-norm found there is the certified minimum.
        long bestNorm = m0 + 1;
        long[]? bestX = null;
        BigInteger bestW = 0;
        var gate = new object();
        var ball = Enumeration.VisitWithinNormParallel(kernel, new Rational(r * m0 * m0, 1), (vec, _) =>
        {
            long norm = MaxAbs(vec);
            if (norm > m0 || norm >= Volatile.Read(ref bestNorm))
            {
                return;
            }

            long[] x = vec.Select(z => (long)z).ToArray();
            if (!t.IsAdditive(x))
            {
                return;
            }

            BigInteger w = t.Wronskian(x);
            if (w.IsZero)
            {
                return;
            }

            lock (gate)
            {
                if (norm < bestNorm)
                {
                    bestNorm = norm;
                    bestX = x;
                    bestW = w;
                }
            }
        }, 20_000_000_000);
        if (!ball.HasValue || bestX is null)
        {
            detail = $"certificate enumeration failed at bound {m0}";
            return -1;
        }

        detail = $"certified minimal norm {bestNorm} (upper bound {m0}; exhaustive ball r m0^2, {ball.Value} lattice vectors), derivation ({string.Join(", ", bestX)}), |W| = {BigInteger.Abs(bestW)}";
        return bestNorm;
    }

    private static string ReadShared(string path)
    {
        using var fs = new FileStream(path, FileMode.Open, FileAccess.Read, FileShare.ReadWrite | FileShare.Delete);
        using var rd = new StreamReader(fs);
        return rd.ReadToEnd();
    }

    private static long MaxAbs(BigInteger[] vec)
    {
        long m = 0;
        foreach (BigInteger z in vec)
        {
            m = Math.Max(m, (long)BigInteger.Abs(z));
        }

        return m;
    }

    /// <summary>psi(a) + psi(b) - psi(c) for the unit vector e (the additivity defect, linear in x).</summary>
    private static BigInteger Coefficient(PastenTriple t, long[] e)
    {
        // The additivity defect is linear; recover it from the Wronskian-free identity using IsAdditive on scaled vectors:
        // defect(e) = psiA(e) + psiB(e) - psiC(e). PastenTriple exposes only IsAdditive and Wronskian, so compute directly.
        int i = Array.IndexOf(e, 1L);
        BigInteger p = t.Primes[i];
        return Term(t.A, p) + Term(t.B, p) - Term(t.C, p);
    }

    private static BigInteger Term(BigInteger n, BigInteger p)
    {
        int v = 0;
        BigInteger m = n;
        while ((m % p).IsZero)
        {
            m /= p;
            v++;
        }

        return n * v / p;
    }
}
