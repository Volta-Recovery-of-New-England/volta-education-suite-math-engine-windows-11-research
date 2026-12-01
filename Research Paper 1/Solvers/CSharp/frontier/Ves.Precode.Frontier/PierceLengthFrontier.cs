using VoltaMathEngine.NumberTheory.Research.R16;

namespace VoltaMathEngine.NumberTheory.Research.Frontier;

/// <summary>
/// R16.2 frontier data (novelty objective: average and maximum Pierce lengths as evidence on the true order).
/// Exact per-b values ("proven" counts) for every b up to B; aggregate shapes, fits and sampled means are "heuristic".
/// Length definition: Ahn's, steps of r -&gt; b mod r from r = a to 0 (R16.2 section 3), via PierceLength.Length.
/// </summary>
internal static class PierceLengthFrontier
{
    public static void Run(string[] args)
    {
        int bmax = args.Length > 0 ? int.Parse(args[0]) : 100_000;
        Console.WriteLine($"R16.2 frontier: exhaustive Pierce lengths L(a/b), 1 <= a <= b, for every b <= {bmax}");
        var total = new long[bmax + 1];
        var maxLen = new int[bmax + 1];
        var argMax = new long[bmax + 1];
        Parallel.For(2, bmax + 1, b =>
        {
            long s = 0;
            int best = 0;
            long at = 1;
            for (long a = 1; a <= b; a++)
            {
                int steps = 0;
                long r = a;
                while (r != 0)
                {
                    r = b % r;
                    steps++;
                }

                s += steps;
                if (steps > best)
                {
                    best = steps;
                    at = a;
                }
            }

            total[b] = s;
            maxLen[b] = best;
            argMax[b] = at;
        });

        // Spot-check the inner loop against the library definition.
        var rng = new Random(162);
        for (int i = 0; i < 2000; i++)
        {
            int b = rng.Next(2, bmax + 1);
            int a = rng.Next(1, b + 1);
            if (PierceLength.Length(a, b) > maxLen[b])
            {
                throw new InvalidOperationException("inner loop disagrees with PierceLength.Length");
            }
        }

        Console.WriteLine("decade summary (exact averages aggregated over b in the decade; heuristic shape comparison):");
        Console.WriteLine("  b range            mean Lbar(b)   mean sqrt(2 ln b)   mean ln b   max L (at b, a)");
        for (int lo = 10; lo <= bmax; lo *= 10)
        {
            int hi = Math.Min(bmax, (lo * 10) - 1);
            double sumAvg = 0, sumSqrt = 0, sumLn = 0;
            int bestL = 0, bestB = 0;
            for (int b = lo; b <= hi; b++)
            {
                sumAvg += (double)total[b] / b;
                sumSqrt += Math.Sqrt(2 * Math.Log(b));
                sumLn += Math.Log(b);
                if (maxLen[b] > bestL)
                {
                    bestL = maxLen[b];
                    bestB = b;
                }
            }

            int cnt = hi - lo + 1;
            Console.WriteLine($"  [{lo}, {hi}]".PadRight(21) + $"{sumAvg / cnt,10:F4}   {sumSqrt / cnt,14:F4}   {sumLn / cnt,10:F4}   {bestL} (b = {bestB}, a = {argMax[bestB]})");
        }

        // Least-squares fits of Lbar(b) on [bmax/10, bmax]: alpha sqrt(ln b) + beta, and alpha ln b + beta (heuristic).
        FitAndReport(total, bmax / 10, bmax, x => Math.Sqrt(Math.Log(x)), "sqrt(ln b)");
        FitAndReport(total, bmax / 10, bmax, Math.Log, "ln b");
        FitAndReport(total, bmax / 10, bmax, x => Math.Log(Math.Log(x)), "ln ln b");

        // Records of the maximum length over b (exact) with log(max L)/log b vs the Chase-Pandey exponent 19/59 = 0.322.
        Console.WriteLine("record-setters of max_a L(a/b) (exact; exponent column heuristic, cf. Chase-Pandey 19/59 = 0.3220 upper exponent):");
        int rec = 0;
        for (int b = 2; b <= bmax; b++)
        {
            if (maxLen[b] > rec)
            {
                rec = maxLen[b];
                Console.WriteLine($"  b = {b}: max L = {rec} at a = {argMax[b]}; log(max L)/log b = {Math.Log(rec) / Math.Log(b):F4}");
            }
        }

        // Sampled means for large b (heuristic): 400 random b in [X, 2X), 2500 uniform a each, so no single b's
        // factorization dominates (a fixed power of 10 is highly composite and biases the mean low).
        Console.WriteLine("sampled means for large b (400 random b in [X, 2X), 2500 uniform a each; heuristic):");
        foreach (long x in new long[] { 100_000, 1_000_000, 10_000_000, 100_000_000, 1_000_000_000, 10_000_000_000 })
        {
            double s = 0, s2 = 0;
            const int bs = 400, per = 2500;
            for (int i = 0; i < bs; i++)
            {
                long b = rng.NextInt64(x, 2 * x);
                double sb = 0;
                for (int j = 0; j < per; j++)
                {
                    long a = rng.NextInt64(1, b + 1);
                    int steps = 0;
                    long r = a;
                    while (r != 0)
                    {
                        r = b % r;
                        steps++;
                    }

                    sb += steps;
                }

                double mb = sb / per;
                s += mb;
                s2 += mb * mb;
            }

            double mean = s / bs, se = Math.Sqrt(((s2 / bs) - (mean * mean)) / bs);
            double lnx = Math.Log(1.5 * x);
            Console.WriteLine($"  b ~ [{x}, {2 * x}): mean {mean:F4} +- {se:F4} (1 s.e. over b); sqrt(2 ln b) = {Math.Sqrt(2 * lnx):F4}; ln b = {lnx:F4}; mean / ln b = {mean / lnx:F4}; Ahn explicit bound {PierceLength.AhnExplicitBound(lnx).Value:F3} (cited-only)");
        }
    }

    private static void FitAndReport(long[] total, int lo, int hi, Func<double, double> f, string name)
    {
        double sx = 0, sy = 0, sxx = 0, sxy = 0;
        int n = 0;
        for (int b = lo; b <= hi; b++)
        {
            double x = f(b), y = (double)total[b] / b;
            sx += x;
            sy += y;
            sxx += x * x;
            sxy += x * y;
            n++;
        }

        double alpha = ((n * sxy) - (sx * sy)) / ((n * sxx) - (sx * sx));
        double beta = (sy - (alpha * sx)) / n;
        double rss = 0;
        for (int b = lo; b <= hi; b++)
        {
            double r = ((double)total[b] / b) - ((alpha * f(b)) + beta);
            rss += r * r;
        }

        Console.WriteLine($"fit on b in [{lo}, {hi}] (heuristic): Lbar(b) ~ {alpha:F4} * {name} + {beta:F4}; rms residual {Math.Sqrt(rss / n):F4}");
    }
}
