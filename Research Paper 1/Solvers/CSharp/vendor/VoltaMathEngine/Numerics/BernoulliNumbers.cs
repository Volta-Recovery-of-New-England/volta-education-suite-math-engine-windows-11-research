using System.Numerics;

namespace VoltaMathEngine.Numerics;

/// <summary>
/// Exact Bernoulli numbers B_n as rationals, with the convention B_1 = −1/2 (the generating function t/(e^t − 1)). Computed from the recurrence
/// Σ_{k=0}^{m} C(m+1, k) B_k = 0 for m ≥ 1 and cached. Every odd index above 1 is exactly zero. Indices above <see cref="MaximumIndex"/> are refused rather
/// than computed, because the numerators grow faster than the engine's other exact routes can use.
/// </summary>
internal static class BernoulliNumbers
{
    internal const int MaximumIndex = 400;

    private static readonly object Gate = new();
    private static readonly List<Rational> Cache = [Rational.One];

    /// <summary>B_n, or null when n is negative or above <see cref="MaximumIndex"/>.</summary>
    internal static Rational? Exact(int n)
    {
        if (n < 0 || n > MaximumIndex) return null;
        if (n > 1 && n % 2 == 1) return Rational.Zero;
        lock (Gate)
        {
            while (Cache.Count <= n) Cache.Add(Next(Cache.Count));
            return Cache[n];
        }
    }

    /// <summary>B_m from B_0 … B_{m−1}: B_m = −(1/(m+1)) Σ_{k=0}^{m−1} C(m+1, k) B_k.</summary>
    private static Rational Next(int m)
    {
        if (m > 1 && m % 2 == 1) return Rational.Zero;
        var total = Rational.Zero;
        BigInteger binomial = 1; // C(m+1, 0)
        for (var k = 0; k < m; k++)
        {
            if (Cache[k] != Rational.Zero) total += new Rational(binomial, 1) * Cache[k];
            binomial = binomial * (m + 1 - k) / (k + 1);
        }
        return -total / new Rational(m + 1, 1);
    }
}
