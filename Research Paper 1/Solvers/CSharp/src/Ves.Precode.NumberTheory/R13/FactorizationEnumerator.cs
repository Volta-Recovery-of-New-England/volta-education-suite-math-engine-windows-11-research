using VoltaMathEngine.NumberTheory.Research.Core;

namespace VoltaMathEngine.NumberTheory.Research.R13;

/// <summary>R13.1 section 8: explicit enumeration of factorizations (independent brute-force route).</summary>
public static class FactorizationEnumerator
{
    /// <summary>All factorizations of n into parts in [2, maxPart], each as a non-increasing array. n = 1 yields one empty factorization.</summary>
    public static IEnumerable<ulong[]> Unordered(ulong n, ulong? maxPart = null)
    {
        ulong bound = maxPart ?? n;
        if (n == 1)
        {
            yield return Array.Empty<ulong>();
            yield break;
        }

        foreach (ulong d in IntegerFactorizer.Divisors(n))
        {
            if (d < 2 || d > bound)
            {
                continue;
            }

            foreach (ulong[] rest in Unordered(n / d, d))
            {
                var t = new ulong[rest.Length + 1];
                t[0] = d;
                rest.CopyTo(t, 1);
                yield return t;
            }
        }
    }

    /// <summary>All ordered factorizations of n into parts &gt; 1.</summary>
    public static IEnumerable<ulong[]> Ordered(ulong n)
    {
        if (n == 1)
        {
            yield return Array.Empty<ulong>();
            yield break;
        }

        foreach (ulong d in IntegerFactorizer.Divisors(n))
        {
            if (d < 2)
            {
                continue;
            }

            foreach (ulong[] rest in Ordered(n / d))
            {
                var t = new ulong[rest.Length + 1];
                t[0] = d;
                rest.CopyTo(t, 1);
                yield return t;
            }
        }
    }
}
