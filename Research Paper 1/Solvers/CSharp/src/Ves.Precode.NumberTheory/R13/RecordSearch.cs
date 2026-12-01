using System.Numerics;
using VoltaMathEngine.NumberTheory.Research.Core;

namespace VoltaMathEngine.NumberTheory.Research.R13;

/// <summary>Which count a record search maximizes.</summary>
public enum FactorizationCountKind
{
    Unordered,
    Ordered,
}

/// <summary>
/// R13.3: record-setters (strict records) of f(n) (OEIS A033833) and H(n), by signature search and by brute force.
/// </summary>
public static class RecordSearch
{
    /// <summary>The R13.3 section 4(d) lemma the signature search relies on (status per the finalized spec).</summary>
    public const string NonIncreasingExponentLemma =
        "R13.3 non-increasing-exponent lemma for record-setters: " + SpecLabels.DerivedReviewerCheck;

    /// <summary>
    /// All n &lt;= X whose exponents are non-increasing on consecutive primes 2, 3, 5, ..., with their signatures,
    /// sorted by n (R13.3 section 2).
    /// </summary>
    public static IReadOnlyList<(BigInteger N, ExponentSignature Signature)> CandidateSignatures(BigInteger limit)
    {
        var output = new List<(BigInteger, ExponentSignature)>();
        int[] primes = PrimeSieve.FirstPrimes(400);
        var exps = new List<int>();
        Recurse(0, int.MaxValue, BigInteger.One);
        output.Sort((a, b) => a.Item1.CompareTo(b.Item1));
        return output;

        void Recurse(int i, int maxExponent, BigInteger n)
        {
            output.Add((n, new ExponentSignature(exps)));
            if (i >= primes.Length)
            {
                throw new InvalidOperationException("Prime table exhausted; raise the table size.");
            }

            BigInteger m = n;
            for (int e = 1; e <= maxExponent; e++)
            {
                m *= primes[i];
                if (m > limit)
                {
                    break;
                }

                exps.Add(e);
                Recurse(i + 1, e, m);
                exps.RemoveAt(exps.Count - 1);
            }
        }
    }

    /// <summary>
    /// Records of f or H up to X by signature search. Status: "bounded-search complete" only once the
    /// non-increasing-exponent lemma is reviewed; until then the result is "partial" and carries the lemma as a condition.
    /// </summary>
    public static ResearchResult<IReadOnlyList<BigInteger>> BySignatureSearch(BigInteger limit, FactorizationCountKind kind)
    {
        var records = new List<BigInteger>();
        BigInteger best = BigInteger.Zero;
        foreach (var (n, s) in CandidateSignatures(limit))
        {
            var r = kind == FactorizationCountKind.Unordered ? FactorizationCounts.Unordered(s) : FactorizationCounts.Ordered(s);
            if (!r.HasValue)
            {
                return ResearchResult<IReadOnlyList<BigInteger>>.Limited("R13.3 signature search");
            }

            if (r.Value > best)
            {
                best = r.Value;
                records.Add(n);
            }
        }

        return new ResearchResult<IReadOnlyList<BigInteger>>(
            records, ResearchStatus.Partial, "R13.3 signature search up to " + limit, new[] { NonIncreasingExponentLemma });
    }

    /// <summary>Records by exhaustive scan of a table (index 1..limit): "bounded-search complete", no lemma needed.</summary>
    public static ResearchResult<IReadOnlyList<long>> ByExhaustiveScan(long[] table)
    {
        ArgumentNullException.ThrowIfNull(table);
        var records = new List<long>();
        long best = 0;
        for (int n = 1; n < table.Length; n++)
        {
            if (table[n] > best)
            {
                best = table[n];
                records.Add(n);
            }
        }

        return new ResearchResult<IReadOnlyList<long>>(
            records, ResearchStatus.BoundedSearchComplete, "R13.3 exhaustive scan to " + (table.Length - 1), Array.Empty<string>());
    }
}

/// <summary>
/// R13.3 / Klazar-Luca (math/0505352, section 1, citing Chor-Lemke-Mador): H(n) &lt; n^rho with rho = zeta^-1(2).
/// The theorem is "cited-only"; this class computes rho numerically and tests the inequality on a range ("heuristic":
/// double precision, not a certified enclosure).
/// </summary>
public static class OrderedFactorizationBound
{
    /// <summary>Riemann zeta for real s &gt; 1 by Euler-Maclaurin (N = 20 terms, 6 Bernoulli corrections); double precision.</summary>
    public static double Zeta(double s)
    {
        if (s <= 1)
        {
            throw new ArgumentOutOfRangeException(nameof(s), "Real s > 1 required.");
        }

        const int n = 20;
        double sum = 0;
        for (int k = 1; k < n; k++)
        {
            sum += Math.Pow(k, -s);
        }

        double nn = n;
        sum += Math.Pow(nn, 1 - s) / (s - 1) + (0.5 * Math.Pow(nn, -s));
        double[] b2k = { 1.0 / 6, -1.0 / 30, 1.0 / 42, -1.0 / 30, 5.0 / 66, -691.0 / 2730 };
        double rising = s;          // s (s+1) ... (s + 2k - 2)
        double fact = 2;            // (2k)!
        double power = Math.Pow(nn, -s - 1);
        for (int k = 1; k <= b2k.Length; k++)
        {
            sum += b2k[k - 1] / fact * rising * power;
            rising *= (s + (2 * k) - 1) * (s + (2 * k));
            fact *= ((2 * k) + 1) * ((2 * k) + 2);
            power /= nn * nn;
        }

        return sum;
    }

    /// <summary>rho = zeta^-1(2) by bisection on [1.5, 2] (zeta decreasing on s &gt; 1).</summary>
    public static ResearchResult<double> Rho()
    {
        double lo = 1.5, hi = 2.0;
        for (int i = 0; i < 100; i++)
        {
            double mid = (lo + hi) / 2;
            if (Zeta(mid) > 2)
            {
                lo = mid;
            }
            else
            {
                hi = mid;
            }
        }

        return new ResearchResult<double>((lo + hi) / 2, ResearchStatus.Heuristic, "bisection on Euler-Maclaurin zeta (double)", Array.Empty<string>());
    }

    /// <summary>Tests H(n) &lt; n^rho for 2 &lt;= n &lt;= limit on a table; returns (holds, max H(n)/n^rho).</summary>
    public static ResearchResult<(bool Holds, double MaxRatio)> Check(long[] ordered, double rho)
    {
        ArgumentNullException.ThrowIfNull(ordered);
        bool holds = true;
        double max = 0;
        for (int n = 2; n < ordered.Length; n++)
        {
            double ratio = ordered[n] / Math.Pow(n, rho);
            holds &= ratio < 1;
            max = Math.Max(max, ratio);
        }

        return new ResearchResult<(bool, double)>((holds, max), ResearchStatus.Heuristic,
            "double-precision check of the cited bound H(n) < n^rho", Array.Empty<string>());
    }
}
