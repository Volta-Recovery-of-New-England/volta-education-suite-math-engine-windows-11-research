using System.Collections.Concurrent;
using System.Numerics;
using VoltaMathEngine.NumberTheory.Research.Core;

namespace VoltaMathEngine.NumberTheory.Research.R13;

/// <summary>
/// R13.1 / R13.2: unordered factorization counts f(n) (A001055) and ordered counts H(n) (A074206).
/// Conventions (R13.1 section 3): f(1) = H(1) = 1, factors are &gt; 1.
/// Status: exact values are "proven" given a factorization; boxes above the budget return "resource-limited".
/// </summary>
public static class FactorizationCounts
{
    /// <summary>Default budget on the exponent-box volume prod (e_i + 1).</summary>
    public const long DefaultMaxBoxVolume = 4_000_000;

    private static readonly ConcurrentDictionary<ExponentSignature, BigInteger> UnorderedCache = new();
    private static readonly ConcurrentDictionary<ExponentSignature, BigInteger> OrderedCache = new();

    /// <summary>
    /// f by vector partitions of the exponent vector (R13.2 section 1): the coefficient of x^s in
    /// prod_{v != 0, v &lt;= s} (1 - x^v)^{-1}, computed by the in-place forward unbounded knapsack over the box.
    /// This truncated multivariate series stands in for Group 16 (formal power series; not built, label dangling).
    /// </summary>
    public static ResearchResult<BigInteger> Unordered(ExponentSignature signature, long maxBoxVolume = DefaultMaxBoxVolume)
    {
        ArgumentNullException.ThrowIfNull(signature);
        const string provenance = "R13.2 vector-partition knapsack over the exponent box (Group 16 stand-in)";
        if (signature.BoxVolume() > maxBoxVolume)
        {
            return ResearchResult<BigInteger>.Limited(provenance);
        }

        BigInteger value = UnorderedCache.GetOrAdd(signature, VectorPartitionCount);
        return ResearchResult<BigInteger>.Exact(value, provenance);
    }

    /// <summary>f(n) for a 64-bit n (factorization by the Q2 stand-in).</summary>
    public static ResearchResult<BigInteger> Unordered(ulong n) => Unordered(ExponentSignature.Of(n));

    private static BigInteger VectorPartitionCount(ExponentSignature signature)
    {
        if (signature.Length == 0)
        {
            return BigInteger.One;
        }

        var box = new ExponentBox(signature.Exponents);
        try
        {
            var a = new long[box.Volume];
            a[0] = 1;
            for (int vi = 1; vi < box.Volume; vi++)
            {
                int[] v = box.Coordinates(vi);
                foreach (int xi in box.UpperSubBox(v))
                {
                    a[xi] = checked(a[xi] + a[xi - vi]);
                }
            }

            return a[box.Volume - 1];
        }
        catch (OverflowException)
        {
            var a = new BigInteger[box.Volume];
            a[0] = BigInteger.One;
            for (int vi = 1; vi < box.Volume; vi++)
            {
                int[] v = box.Coordinates(vi);
                foreach (int xi in box.UpperSubBox(v))
                {
                    a[xi] += a[xi - vi];
                }
            }

            return a[box.Volume - 1];
        }
    }

    /// <summary>
    /// R13.1 section 2 divisor recursion f(n, m) = sum_{d | n, 2 &lt;= d &lt;= m} f(n/d, d): factorizations of n whose
    /// largest part is at most m (so f(n) = f(n, n)). Independent route used for cross-validation and bounded parts.
    /// </summary>
    public static BigInteger UnorderedWithLargestPartAtMost(ulong n, ulong maxPart)
    {
        var memo = new Dictionary<(ulong, ulong), BigInteger>();
        return Recurse(n, maxPart);

        BigInteger Recurse(ulong m, ulong bound)
        {
            if (m == 1)
            {
                return BigInteger.One;
            }

            if (memo.TryGetValue((m, bound), out BigInteger cached))
            {
                return cached;
            }

            BigInteger s = BigInteger.Zero;
            foreach (ulong d in IntegerFactorizer.Divisors(m))
            {
                if (d >= 2 && d <= bound)
                {
                    s += Recurse(m / d, d);
                }
            }

            memo[(m, bound)] = s;
            return s;
        }
    }

    /// <summary>
    /// Ordered factorizations into exactly k parts &gt; 1: the number of k-tuples of nonzero vectors summing to s, by
    /// inclusion-exclusion over empty parts: sum_j (-1)^j C(k, j) prod_i C(e_i + k - j - 1, e_i).
    /// </summary>
    public static BigInteger OrderedWithParts(ExponentSignature signature, int k)
    {
        ArgumentNullException.ThrowIfNull(signature);
        if (k < 0)
        {
            return BigInteger.Zero;
        }

        if (k == 0)
        {
            return signature.Length == 0 ? BigInteger.One : BigInteger.Zero;
        }

        BigInteger total = BigInteger.Zero;
        for (int j = 0; j <= k; j++)
        {
            int m = k - j;
            BigInteger term;
            if (m == 0)
            {
                term = signature.Length == 0 ? BigInteger.One : BigInteger.Zero;
            }
            else
            {
                term = BigInteger.One;
                foreach (int e in signature.Exponents)
                {
                    term *= ClassicalSequences.Binomial(e + m - 1, e);
                }
            }

            BigInteger c = ClassicalSequences.Binomial(k, j) * term;
            total += (j % 2 == 0) ? c : -c;
        }

        return total;
    }

    /// <summary>H by summing <see cref="OrderedWithParts"/> over 1 &lt;= k &lt;= Omega (H(1) = 1).</summary>
    public static ResearchResult<BigInteger> Ordered(ExponentSignature signature)
    {
        ArgumentNullException.ThrowIfNull(signature);
        BigInteger value = OrderedCache.GetOrAdd(signature, s =>
        {
            if (s.Length == 0)
            {
                return BigInteger.One;
            }

            BigInteger h = BigInteger.Zero;
            for (int k = 1; k <= s.Weight; k++)
            {
                h += OrderedWithParts(s, k);
            }

            return h;
        });
        return ResearchResult<BigInteger>.Exact(value, "R13.1 ordered count, inclusion-exclusion over k-tuples");
    }

    /// <summary>H(n) for a 64-bit n.</summary>
    public static ResearchResult<BigInteger> Ordered(ulong n) => Ordered(ExponentSignature.Of(n));

    /// <summary>
    /// Independent route for H: the recursion H(x) = sum over proper sub-vectors t &lt; x of H(t) (R13.1 section 2), run
    /// over the box with prefix sums S(x) = sum_{t &lt;= x} H(t): H(x) = sum_{J != empty} (-1)^{|J|+1} S(x - e_J), S(x) = 2H(x).
    /// </summary>
    public static ResearchResult<BigInteger> OrderedByBoxRecursion(ExponentSignature signature, long maxBoxVolume = DefaultMaxBoxVolume)
    {
        ArgumentNullException.ThrowIfNull(signature);
        const string provenance = "R13.1 ordered recursion over the exponent box";
        if (signature.BoxVolume() > maxBoxVolume)
        {
            return ResearchResult<BigInteger>.Limited(provenance);
        }

        if (signature.Length == 0)
        {
            return ResearchResult<BigInteger>.Exact(BigInteger.One, provenance);
        }

        var box = new ExponentBox(signature.Exponents);
        int r = box.Rank;
        var prefix = new BigInteger[box.Volume];
        prefix[0] = BigInteger.One;
        BigInteger last = BigInteger.One;
        for (int xi = 1; xi < box.Volume; xi++)
        {
            int[] x = box.Coordinates(xi);
            BigInteger h = BigInteger.Zero;
            for (int mask = 1; mask < (1 << r); mask++)
            {
                int offset = 0;
                bool inside = true;
                for (int i = 0; i < r; i++)
                {
                    if ((mask & (1 << i)) != 0)
                    {
                        if (x[i] == 0)
                        {
                            inside = false;
                            break;
                        }

                        offset += box.Strides[i];
                    }
                }

                if (!inside)
                {
                    continue;
                }

                BigInteger s = prefix[xi - offset];
                h += (BigInteger.PopCount(mask) % 2 == 1) ? s : -s;
            }

            prefix[xi] = 2 * h;
            last = h;
        }

        return ResearchResult<BigInteger>.Exact(last, provenance);
    }
}
