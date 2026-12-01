using VoltaMathEngine.NumberTheory.Research.Core;

namespace VoltaMathEngine.NumberTheory.Research.R15;

/// <summary>
/// R15.2 stability (Altman, arXiv:1606.03635): n is stable if ||3^k n|| = ||n|| + 3k for all k; the stable complexity is
/// lim_k (||3^k n|| - 3k). Altman's K(n) algorithm (Theorem 1.5: computable, no explicit bound) is not transcribed, so
/// stability itself is never asserted here: only instability detection ("detection-only") and upper bounds.
/// </summary>
public static class Stability
{
    /// <summary>
    /// Smallest k with ||3^k n|| &lt; ||n|| + 3k among 3^k n &lt;= table limit. A positive k proves n unstable;
    /// null means no instability was detected in range, which proves nothing.
    /// </summary>
    public static ResearchResult<int?> DetectInstability(ComplexityTable table, int n)
    {
        ArgumentNullException.ThrowIfNull(table);
        long m = 3L * n;
        for (int k = 1; m <= table.Limit; k++, m *= 3)
        {
            if (table[(int)m] < table[n] + (3 * k))
            {
                return new ResearchResult<int?>(k, ResearchStatus.DetectionOnly, "instability detected (exact)", Array.Empty<string>());
            }
        }

        return new ResearchResult<int?>(null, ResearchStatus.DetectionOnly, "no instability detected in range (not a stability proof)", Array.Empty<string>());
    }

    /// <summary>
    /// Upper bound on the stable complexity: min over 3^k n &lt;= limit of ||3^k n|| - 3k (the sequence is non-increasing
    /// because ||3m|| &lt;= ||m|| + 3).
    /// </summary>
    public static ResearchResult<int> StableComplexityUpperBound(ComplexityTable table, int n)
    {
        ArgumentNullException.ThrowIfNull(table);
        int best = table[n];
        long m = 3L * n;
        for (int k = 1; m <= table.Limit; k++, m *= 3)
        {
            best = Math.Min(best, table[(int)m] - (3 * k));
        }

        return new ResearchResult<int>(best, ResearchStatus.Proven, "upper bound on ||n||_st from the table range",
            new[] { "monotonicity of ||3^k n|| - 3k from ||3m|| <= ||m|| + 3: " + SpecLabels.DerivedReviewerCheck });
    }
}

/// <summary>R15.3: finite-range statistics of ||n|| / ln n. All outputs are "heuristic": finite data does not bear on the lim sup.</summary>
public static class ComplexityRatioStatistics
{
    /// <summary>max ||n|| / ln n over from &lt;= n &lt;= to (from &gt;= 2), with the argmax.</summary>
    public static ResearchResult<(double Ratio, int At)> MaxRatio(ComplexityTable table, int from, int to)
    {
        ArgumentNullException.ThrowIfNull(table);
        double best = 0;
        int at = from;
        for (int n = Math.Max(2, from); n <= to; n++)
        {
            double r = table[n] / Math.Log(n);
            if (r > best)
            {
                best = r;
                at = n;
            }
        }

        return new ResearchResult<(double, int)>((best, at), ResearchStatus.Heuristic, $"max ||n||/ln n on [{from}, {to}]", Array.Empty<string>());
    }

    /// <summary>Histogram of ||n|| / ln n over 2 &lt;= n &lt;= to in bins of the given width starting at 2.7.</summary>
    public static ResearchResult<int[]> RatioHistogram(ComplexityTable table, int to, double binWidth, int bins)
    {
        ArgumentNullException.ThrowIfNull(table);
        var h = new int[bins];
        for (int n = 2; n <= to; n++)
        {
            int b = (int)Math.Floor(((table[n] / Math.Log(n)) - 2.7) / binWidth);
            h[Math.Clamp(b, 0, bins - 1)]++;
        }

        return new ResearchResult<int[]>(h, ResearchStatus.Heuristic, "empirical distribution of ||n||/ln n", Array.Empty<string>());
    }
}

/// <summary>
/// R15.4 Guy's question ||2^a 3^b|| = 2a + 3b. Altman 2018 Theorem 1.6 (a &lt;= 48, all b) is "cited-only" until
/// reproduced via S_s (not built). This class checks the identity directly on a table range ("bounded-search complete").
/// </summary>
public static class GuyQuestion
{
    /// <summary>2 - 3 log3 2: the defect of 2^a 3^b is a times this constant when the identity holds.</summary>
    public static double DefectPerFactorOfTwo => 2 - (3 * Math.Log(2) / Math.Log(3));

    /// <summary>Checks every 2^a 3^b &lt;= table limit (a + b &gt;= 1); returns the number of pairs and any counterexample.</summary>
    public static ResearchResult<(int Pairs, (int A, int B)? Counterexample)> CheckRange(ComplexityTable table)
    {
        ArgumentNullException.ThrowIfNull(table);
        int pairs = 0;
        for (int a = 0; (1L << a) <= table.Limit; a++)
        {
            long v = 1L << a;
            for (int b = 0; v <= table.Limit; b++, v *= 3)
            {
                if (a + b == 0)
                {
                    continue;
                }

                pairs++;
                if (table[(int)v] != (2 * a) + (3 * b))
                {
                    return new ResearchResult<(int, (int, int)?)>((pairs, (a, b)), ResearchStatus.Proven, "counterexample (exact)", Array.Empty<string>());
                }
            }
        }

        return new ResearchResult<(int, (int, int)?)>((pairs, null), ResearchStatus.BoundedSearchComplete,
            $"identity verified for all 2^a 3^b <= {table.Limit}", Array.Empty<string>());
    }
}
