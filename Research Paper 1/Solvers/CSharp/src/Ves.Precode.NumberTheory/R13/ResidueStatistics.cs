using VoltaMathEngine.NumberTheory.Research.Core;

namespace VoltaMathEngine.NumberTheory.Research.R13;

/// <summary>
/// R13.4 empirical distribution tools. Counts are exact; any reading of them as densities is "heuristic".
/// Pollack's density theorem (PAMS 140 (2012) 3793-3803) is "cited-only": the paper is unread, so no density value
/// is returned by this class.
/// </summary>
public static class ResidueStatistics
{
    /// <summary>Counts of f(n) mod m over 1 &lt;= n &lt;= limit (exact counts).</summary>
    public static ResearchResult<long[]> ResidueCounts(long[] values, int limit, int modulus)
    {
        ArgumentNullException.ThrowIfNull(values);
        if (modulus < 1 || limit >= values.Length)
        {
            throw new ArgumentOutOfRangeException(nameof(modulus));
        }

        var counts = new long[modulus];
        for (int n = 1; n <= limit; n++)
        {
            counts[values[n] % modulus]++;
        }

        return ResearchResult<long[]>.Exact(counts, $"residue counts mod {modulus}, n <= {limit}");
    }

    /// <summary>Proportion of n &lt;= limit with f(n) odd: "heuristic" (no density claim).</summary>
    public static ResearchResult<double> OddProportion(long[] values, int limit)
    {
        long odd = ResidueCounts(values, limit, 2).Value![1];
        return new ResearchResult<double>((double)odd / limit, ResearchStatus.Heuristic,
            $"proportion of odd f(n), n <= {limit}; no density claim", Array.Empty<string>());
    }

    /// <summary>Mean and variance of log f(n) over 1 &lt;= n &lt;= limit (R13.4 section 4(b), "heuristic").</summary>
    public static ResearchResult<(double Mean, double Variance)> LogMoments(long[] values, int limit)
    {
        ArgumentNullException.ThrowIfNull(values);
        double s = 0, s2 = 0;
        for (int n = 1; n <= limit; n++)
        {
            double l = Math.Log(values[n]);
            s += l;
            s2 += l * l;
        }

        double mean = s / limit;
        return new ResearchResult<(double, double)>((mean, (s2 / limit) - (mean * mean)), ResearchStatus.Heuristic,
            $"empirical moments of log f(n), n <= {limit}", Array.Empty<string>());
    }

    /// <summary>The literature value of the odd density: "cited-only", no value (Pollack 2012 not read).</summary>
    public static ResearchResult<double?> PollackOddDensity() =>
        new(null, ResearchStatus.CitedOnly,
            "Pollack, PAMS 140 (2012) 3793-3803: density exists; ~57% reported in search summaries; full text unread",
            Array.Empty<string>());
}
