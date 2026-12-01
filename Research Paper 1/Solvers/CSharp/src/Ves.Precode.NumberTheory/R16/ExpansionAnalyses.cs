using System.Numerics;
using VoltaMathEngine.NumberTheory.Research.Core;

namespace VoltaMathEngine.NumberTheory.Research.R16;

/// <summary>
/// R16.2: length of finite Pierce expansions, exactly Ahn's definition (arXiv:2610.26594): the number of steps of
/// r -&gt; b mod r from r = a to 0, for 1 &lt;= a &lt;= b. Lengths and averages are exact ("proven"); growth comparisons are
/// "heuristic". Ahn's and Chase-Pandey's theorems are "cited-only".
/// </summary>
public static class PierceLength
{
    public static int Length(long a, long b)
    {
        if (a < 1 || a > b)
        {
            throw new ArgumentOutOfRangeException(nameof(a), "1 <= a <= b required.");
        }

        int steps = 0;
        long r = a;
        while (r != 0)
        {
            r = b % r;
            steps++;
        }

        return steps;
    }

    /// <summary>Exact average length over 1 &lt;= a &lt;= b (optionally only a coprime to b, the reduced-fraction variant).</summary>
    public static ResearchResult<BigRational> AverageLength(long b, bool reducedOnly = false)
    {
        long total = 0, count = 0;
        for (long a = 1; a <= b; a++)
        {
            if (reducedOnly && (long)BigInteger.GreatestCommonDivisor(a, b) != 1)
            {
                continue;
            }

            total += Length(a, b);
            count++;
        }

        return ResearchResult<BigRational>.Exact(new BigRational(total, count), $"exact average Pierce length, b = {b}");
    }

    /// <summary>Maximum length max_{1 &lt;= a &lt;= b} L(a/b) with an argmax (exact).</summary>
    public static ResearchResult<(int Length, long At)> MaxLength(long b)
    {
        int best = 0;
        long at = 1;
        for (long a = 1; a <= b; a++)
        {
            int l = Length(a, b);
            if (l > best)
            {
                best = l;
                at = a;
            }
        }

        return ResearchResult<(int, long)>.Exact((best, at), $"exact maximum Pierce length, b = {b}");
    }

    /// <summary>
    /// Ahn's explicit lower bound sqrt(2 log b) - 3 (log b)^(1/4) - 11 on the average length (cited-only). Its value is
    /// negative until log b ~ 267.6, so it is vacuous in any computable range (R16.2 section 7 audit note).
    /// </summary>
    public static ResearchResult<double> AhnExplicitBound(double logB) =>
        new(Math.Sqrt(2 * logB) - (3 * Math.Pow(logB, 0.25)) - 11, ResearchStatus.CitedOnly,
            "Ahn, arXiv:2610.26594 (bound transcribed; proof not reproduced)", Array.Empty<string>());

    /// <summary>The value of log b where Ahn's explicit bound turns positive (bisection, double precision).</summary>
    public static double AhnBoundPositivityThreshold()
    {
        double lo = 1, hi = 2000;
        for (int i = 0; i < 200; i++)
        {
            double mid = (lo + hi) / 2;
            if (AhnExplicitBound(mid).Value < 0)
            {
                lo = mid;
            }
            else
            {
                hi = mid;
            }
        }

        return hi;
    }

    /// <summary>Chase-Pandey (arXiv:2211.08374) maximum-length exponent 1/3 - 2/177 = 19/59 (exact constant; theorem cited-only).</summary>
    public static ResearchResult<BigRational> ChasePandeyExponent() =>
        new(new BigRational(1, 3) - new BigRational(2, 177), ResearchStatus.CitedOnly,
            "Chase-Pandey, arXiv:2211.08374: max length << b^(19/59 + eps)", Array.Empty<string>());
}

/// <summary>
/// R16.3 tail bounds and enclosures. The bounds are derived from the definitions and labeled for reviewer check in the
/// spec, so every result carries that condition.
/// </summary>
public static class ExpansionBounds
{
    private static readonly string[] Derived = { "R16.3 tail-bound derivation: " + SpecLabels.DerivedReviewerCheck };

    private static BigInteger Product(IReadOnlyList<BigInteger> q, int count)
    {
        BigInteger p = BigInteger.One;
        for (int i = 0; i < count; i++)
        {
            p *= q[i];
        }

        return p;
    }

    /// <summary>
    /// Bound on |x - S_N| from the first N + 1 digits: Engel 1/(q1..qN (q_{N+1} - 1)) (strict for irrational x);
    /// Pierce 1/(q1..q_{N+1}); second Ostrogradsky 1/q_{N+1} (alternating, decreasing terms).
    /// </summary>
    public static ResearchResult<BigRational> TailBound(IReadOnlyList<BigInteger> digits, int n, ExpansionKind kind)
    {
        ArgumentNullException.ThrowIfNull(digits);
        if (n < 0 || n >= digits.Count)
        {
            throw new ArgumentOutOfRangeException(nameof(n), "Need the (N+1)-th digit.");
        }

        BigRational bound = kind switch
        {
            ExpansionKind.Engel => new BigRational(BigInteger.One, Product(digits, n) * (digits[n] - 1)),
            ExpansionKind.Pierce => new BigRational(BigInteger.One, Product(digits, n + 1)),
            _ => new BigRational(BigInteger.One, digits[n]),
        };
        return new ResearchResult<BigRational>(bound, ResearchStatus.Proven, $"{kind} tail bound after {n} terms", Derived);
    }

    /// <summary>
    /// Enclosure of x from its first N digits alone (q_{N+1} unknown): Engel uses q_{N+1} &gt;= q_N, so
    /// S_N &lt;= x &lt;= S_N + 1/(q1..qN (q_N - 1)); Pierce uses q_{N+1} &gt;= q_N + 1, so |x - S_N| &lt;= 1/(q1..qN (q_N + 1));
    /// second Ostrogradsky uses q_{N+1} &gt;= q_N (q_N + 1).
    /// </summary>
    public static ResearchResult<(BigRational Lo, BigRational Hi)> EnclosureFromPrefix(IReadOnlyList<BigInteger> digits, ExpansionKind kind)
    {
        ArgumentNullException.ThrowIfNull(digits);
        int n = digits.Count;
        if (n == 0)
        {
            return new ResearchResult<(BigRational, BigRational)>((BigRational.Zero, BigRational.One), ResearchStatus.Proven, "no digits", Derived);
        }

        BigRational s = SeriesExpansion.Reconstruct(digits, kind);
        BigInteger last = digits[n - 1];
        BigRational width = kind switch
        {
            ExpansionKind.Engel => last > 1 ? new BigRational(BigInteger.One, Product(digits, n) * (last - 1)) : BigRational.One,
            ExpansionKind.Pierce => new BigRational(BigInteger.One, Product(digits, n) * (last + 1)),
            _ => new BigRational(BigInteger.One, last * (last + 1)),
        };
        (BigRational lo, BigRational hi) = kind == ExpansionKind.Engel || n % 2 == 0
            ? (s, s + width)
            : (s - width, s);
        return new ResearchResult<(BigRational, BigRational)>((lo, hi), ResearchStatus.Proven, $"{kind} enclosure from {n} digits", Derived);
    }

    /// <summary>Smallest N with TailBound(N) &lt;= epsilon, given enough digits; null if the digits run out first.</summary>
    public static int? TruncationLength(IReadOnlyList<BigInteger> digits, ExpansionKind kind, BigRational epsilon)
    {
        ArgumentNullException.ThrowIfNull(digits);
        for (int n = 0; n < digits.Count; n++)
        {
            if (TailBound(digits, n, kind).Value <= epsilon)
            {
                return n;
            }
        }

        return null;
    }
}

/// <summary>
/// R16.4 Monte Carlo consistency fixtures ("heuristic"): mean (1/n) log q_n for Engel and Pierce digits of random
/// rationals with large denominators, against the a.e. limit 1 (Levy; Shallit, as cited by Ahn 2610.00946 section 1).
/// Limit laws for the second Ostrogradsky series are novelty objectives and are not implemented.
/// </summary>
public static class DigitGrowthMonteCarlo
{
    public static ResearchResult<(double Engel, double Pierce, int Samples)> MeanLogGrowth(int n, int samples, int denominatorBits, int seed)
    {
        var rng = new Random(seed);
        double sumE = 0, sumP = 0;
        int used = 0;
        for (int i = 0; i < samples; i++)
        {
            BigInteger b = RandomBits(rng, denominatorBits) | BigInteger.One;
            BigInteger a = (RandomBits(rng, denominatorBits + 8) % (b - 1)) + 1;
            var x = new BigRational(a, b);
            var de = SeriesExpansion.Prefix(x, ExpansionKind.Engel, n);
            var dp = SeriesExpansion.Prefix(x, ExpansionKind.Pierce, n);
            if (de.Count == n && dp.Count == n)
            {
                sumE += BigInteger.Log(de[n - 1]) / n;
                sumP += BigInteger.Log(dp[n - 1]) / n;
                used++;
            }
        }

        return new ResearchResult<(double, double, int)>((sumE / used, sumP / used, used), ResearchStatus.Heuristic,
            $"Monte Carlo, seed {seed}, {denominatorBits}-bit denominators", Array.Empty<string>());
    }

    private static BigInteger RandomBits(Random rng, int bits)
    {
        var bytes = new byte[(bits / 8) + 2];
        rng.NextBytes(bytes);
        bytes[^1] = 0;
        return new BigInteger(bytes) >> (((bytes.Length - 1) * 8) - bits);
    }
}
