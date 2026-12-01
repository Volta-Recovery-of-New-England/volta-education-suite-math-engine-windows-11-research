using System.Numerics;
using VoltaMathEngine.NumberTheory.Research.Core;

namespace VoltaMathEngine.NumberTheory.Research.R13;

/// <summary>
/// R13.5: Sprittulla, "Unordered factorizations with k parts", J. Integer Seq. 23 (2020), arXiv:1907.07364.
/// Theorem 1 (eqs. 1.3-1.7) and Lemma 5 (eqs. 2.13-2.16), as transcribed at finalization (28 Nov 2026):
///   F_k(n) = sum_{alpha in P_k} h(beta) prod_j nu_beta(e_j),  G_k(n) = sum_{alpha in P_k} h(beta) (-1)^theta(beta) prod_j nu_beta(e_j),
///   beta_i = multiplicity of part i in alpha, h(beta) = 1 / prod_i (i^beta_i beta_i!), theta(beta) = sum_i (1 + i) beta_i,
///   nu_beta(0) = 1, nu_beta(1) = beta_1, nu_beta(m) = (gamma(m) + sum_{k &lt; m} gamma(k) nu_beta(m - k)) / m,
///   gamma(m) = sum_{d | m} d beta_d.
///   F_k counts k-factorizations with parts &gt;= 1, so f_k = F_k - F_{k-1}; g_k = sum_{i=1}^{k} (-1)^{k-i} G_i;
///   f = F_Omega; g = sum_{i &gt;= 0} G_{Omega - 2i}.
/// Status: values inside the finalization fixture range (Omega &lt;= 9, omega &lt;= 4), where the formulas were reproduced
/// against brute force, are "proven"; outside it they rest on the cited theorem and are "cited-only".
/// </summary>
public static class SprittullaFormulas
{
    public const int FixtureMaxWeight = 9;
    public const int FixtureMaxLength = 4;

    /// <summary>(F_k, G_k) of Theorem 1 for the exponent signature e and k &gt;= 0 (F_0 = G_0 = 1 by the empty partition).</summary>
    public static (BigRational F, BigRational G) Theorem1(ExponentSignature signature, int k)
    {
        ArgumentNullException.ThrowIfNull(signature);
        BigRational f = BigRational.Zero, g = BigRational.Zero;
        foreach (Dictionary<int, int> beta in ClassicalSequences.Partitions(k))
        {
            BigInteger hDen = BigInteger.One;
            int theta = 0;
            foreach (var (i, b) in beta)
            {
                hDen *= BigInteger.Pow(i, b) * ClassicalSequences.Factorial(b);
                theta += (1 + i) * b;
            }

            var h = new BigRational(BigInteger.One, hDen);
            var nu = NuTable(beta, signature.Exponents.DefaultIfEmpty(0).Max());
            BigRational product = BigRational.One;
            foreach (int e in signature.Exponents)
            {
                product *= nu[e];
            }

            f += h * product;
            g += (theta % 2 == 0) ? h * product : -(h * product);
        }

        return (f, g);
    }

    /// <summary>nu_beta(0..maxM) by recursion (1.7).</summary>
    private static BigRational[] NuTable(Dictionary<int, int> beta, int maxM)
    {
        var gamma = new BigInteger[maxM + 1];
        for (int m = 1; m <= maxM; m++)
        {
            for (int d = 1; d <= m; d++)
            {
                if (m % d == 0)
                {
                    gamma[m] += d * beta.GetValueOrDefault(d);
                }
            }
        }

        var nu = new BigRational[maxM + 1];
        nu[0] = BigRational.One;
        if (maxM >= 1)
        {
            nu[1] = beta.GetValueOrDefault(1);
        }

        for (int m = 2; m <= maxM; m++)
        {
            BigRational s = gamma[m];
            for (int k = 1; k < m; k++)
            {
                s += gamma[k] * nu[m - k];
            }

            nu[m] = s / m;
        }

        return nu;
    }

    private static ResearchStatus StatusFor(ExponentSignature s) =>
        s.Weight <= FixtureMaxWeight && s.Length <= FixtureMaxLength ? ResearchStatus.Proven : ResearchStatus.CitedOnly;

    private static ResearchResult<BigInteger> Wrap(ExponentSignature s, BigRational value, string what) =>
        new(value.ToIntegerExact(), StatusFor(s), "Sprittulla 2020 " + what, Array.Empty<string>());

    /// <summary>f_k(n) = F_k - F_{k-1} for n &gt; 1 (number of factorizations into exactly k parts &gt; 1).</summary>
    public static ResearchResult<BigInteger> KPartFactorizations(ExponentSignature signature, int k)
    {
        ArgumentNullException.ThrowIfNull(signature);
        if (signature.Length == 0)
        {
            return Wrap(signature, k == 0 ? BigRational.One : BigRational.Zero, "(n = 1)");
        }

        BigRational prev = k >= 1 ? (k - 1 == 0 ? BigRational.Zero : Theorem1(signature, k - 1).F) : BigRational.Zero;
        BigRational cur = k == 0 ? BigRational.Zero : Theorem1(signature, k).F;
        return Wrap(signature, cur - prev, "Thm 1 + Lemma 5: f_k = F_k - F_{k-1}");
    }

    /// <summary>g_k(n) = sum_{i=1}^{k} (-1)^{k-i} G_i (factorizations into exactly k distinct parts &gt; 1), n &gt; 1.</summary>
    public static ResearchResult<BigInteger> DistinctKPartFactorizations(ExponentSignature signature, int k)
    {
        ArgumentNullException.ThrowIfNull(signature);
        if (signature.Length == 0)
        {
            return Wrap(signature, k == 0 ? BigRational.One : BigRational.Zero, "(n = 1)");
        }

        BigRational s = BigRational.Zero;
        for (int i = 1; i <= k; i++)
        {
            BigRational gi = Theorem1(signature, i).G;
            s += ((k - i) % 2 == 0) ? gi : -gi;
        }

        return Wrap(signature, s, "Thm 1 + Lemma 5: g_k");
    }

    /// <summary>f(n) = F_Omega(n).</summary>
    public static ResearchResult<BigInteger> Unordered(ExponentSignature signature)
    {
        ArgumentNullException.ThrowIfNull(signature);
        return Wrap(signature, signature.Length == 0 ? BigRational.One : Theorem1(signature, signature.Weight).F, "Lemma 5: f = F_Omega");
    }

    /// <summary>g(n) = sum_{i &gt;= 0} G_{Omega - 2i}, over Omega - 2i &gt;= 1 (factorizations into distinct parts), n &gt; 1.</summary>
    public static ResearchResult<BigInteger> Distinct(ExponentSignature signature)
    {
        ArgumentNullException.ThrowIfNull(signature);
        if (signature.Length == 0)
        {
            return Wrap(signature, BigRational.One, "(n = 1)");
        }

        BigRational s = BigRational.Zero;
        for (int j = signature.Weight; j >= 1; j -= 2)
        {
            s += Theorem1(signature, j).G;
        }

        return Wrap(signature, s, "Lemma 5: g = sum G_{Omega - 2i}");
    }
}
