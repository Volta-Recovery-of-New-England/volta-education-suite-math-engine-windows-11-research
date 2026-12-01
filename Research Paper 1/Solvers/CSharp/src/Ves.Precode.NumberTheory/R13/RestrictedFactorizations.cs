using System.Numerics;
using VoltaMathEngine.NumberTheory.Research.Core;

namespace VoltaMathEngine.NumberTheory.Research.R13;

/// <summary>Restriction parameters for R13.1 section 4(c) / R13.2 section 4(d).</summary>
public sealed record FactorizationRestriction
{
    /// <summary>Only distinct parts (g-type counts).</summary>
    public bool DistinctParts { get; init; }

    /// <summary>Allowed parts, as a predicate on the part's exponent vector (aligned with the signature order). Null = all parts &gt; 1.</summary>
    public Func<IReadOnlyList<int>, bool>? AllowedPart { get; init; }
}

/// <summary>
/// R13.1 restricted counts: factorizations into exactly k parts, into distinct parts, and into parts from a set S.
/// Computed by a part-count-tracking knapsack over the exponent box (restricted-part generating functions,
/// R13.2 section 4(d); Group 16 stand-in). Status "proven" (exact), or "resource-limited" above the box budget.
/// </summary>
public static class RestrictedFactorizations
{
    /// <summary>
    /// Counts by number of parts: element k is the number of restricted factorizations with exactly k parts
    /// (k = 0..Omega). Element 0 is 1 only for the empty signature (n = 1).
    /// </summary>
    public static ResearchResult<BigInteger[]> CountByParts(
        ExponentSignature signature, FactorizationRestriction restriction, long maxBoxVolume = FactorizationCounts.DefaultMaxBoxVolume)
    {
        ArgumentNullException.ThrowIfNull(signature);
        ArgumentNullException.ThrowIfNull(restriction);
        const string provenance = "R13.1 restricted knapsack over the exponent box (Group 16 stand-in)";
        if (signature.BoxVolume() > maxBoxVolume)
        {
            return ResearchResult<BigInteger[]>.Limited(provenance);
        }

        int omega = signature.Weight;
        if (signature.Length == 0)
        {
            return ResearchResult<BigInteger[]>.Exact(new[] { BigInteger.One }, provenance);
        }

        var box = new ExponentBox(signature.Exponents);
        var dp = new BigInteger[omega + 1][];
        for (int k = 0; k <= omega; k++)
        {
            dp[k] = new BigInteger[box.Volume];
        }

        dp[0][0] = BigInteger.One;
        for (int vi = 1; vi < box.Volume; vi++)
        {
            int[] v = box.Coordinates(vi);
            if (restriction.AllowedPart is not null && !restriction.AllowedPart(v))
            {
                continue;
            }

            int[] targets = box.UpperSubBox(v).ToArray();
            if (restriction.DistinctParts)
            {
                // 0/1 knapsack: descending x and descending k so each part is used at most once.
                for (int t = targets.Length - 1; t >= 0; t--)
                {
                    int xi = targets[t];
                    for (int k = omega - 1; k >= 0; k--)
                    {
                        dp[k + 1][xi] += dp[k][xi - vi];
                    }
                }
            }
            else
            {
                // Unbounded knapsack: ascending x, so dp[.][x - v] already includes uses of v.
                foreach (int xi in targets)
                {
                    for (int k = omega - 1; k >= 0; k--)
                    {
                        dp[k + 1][xi] += dp[k][xi - vi];
                    }
                }
            }
        }

        var byParts = new BigInteger[omega + 1];
        for (int k = 0; k <= omega; k++)
        {
            byParts[k] = dp[k][box.Volume - 1];
        }

        return ResearchResult<BigInteger[]>.Exact(byParts, provenance);
    }

    /// <summary>
    /// Restricted counts for a concrete n with the allowed set given on part values (for example "parts in S" or
    /// "largest part &lt;= m"). The predicate receives the divisor value d &gt; 1.
    /// </summary>
    public static ResearchResult<BigInteger[]> CountByParts(ulong n, bool distinctParts, Func<ulong, bool>? allowedPartValue)
    {
        var factors = IntegerFactorizer.Factorize(n).OrderByDescending(pe => pe.Exponent).ToArray();
        var signature = new ExponentSignature(factors.Select(pe => pe.Exponent));
        Func<IReadOnlyList<int>, bool>? allowed = null;
        if (allowedPartValue is not null)
        {
            allowed = v =>
            {
                ulong d = 1;
                for (int i = 0; i < v.Count; i++)
                {
                    for (int j = 0; j < v[i]; j++)
                    {
                        d = checked(d * factors[i].Prime);
                    }
                }

                return allowedPartValue(d);
            };
        }

        return CountByParts(signature, new FactorizationRestriction { DistinctParts = distinctParts, AllowedPart = allowed });
    }
}
