using System.Numerics;
using VoltaMathEngine.NumberTheory.Research.Core;

namespace VoltaMathEngine.NumberTheory.Research.R16;

/// <summary>A catalogued literature result (R16.5 contract (a)); always "cited-only".</summary>
public sealed record CatalogueEntry(string Source, string Statement, string Conventions)
{
    /// <summary>Every catalogue entry is cited-only (fixed; R16.5 makes no new-result claims).</summary>
    public static ResearchStatus Status => ResearchStatus.CitedOnly;
}

/// <summary>
/// R16.5 (cite and verify only): cross-expansion digit transformations with identity checks. No new-result claims.
/// Convention hazard (2610.00946 section 2.2): Moroz's Pierce digits are one larger than the traditional ones.
/// </summary>
public static class CrossExpansion
{
    /// <summary>
    /// Ahn's Theta (arXiv:2610.00946, eq. (1.2)): Engel word e -&gt; Pierce word p with p_n = e_n + n - 2 (n 1-based).
    /// </summary>
    public static BigInteger[] Theta(IReadOnlyList<BigInteger> engel)
    {
        ArgumentNullException.ThrowIfNull(engel);
        return engel.Select((e, i) => e + i + 1 - 2).ToArray();
    }

    /// <summary>Inverse of Theta: e_n = p_n - n + 2.</summary>
    public static BigInteger[] ThetaInverse(IReadOnlyList<BigInteger> pierce)
    {
        ArgumentNullException.ThrowIfNull(pierce);
        return pierce.Select((p, i) => p - (i + 1) + 2).ToArray();
    }

    /// <summary>Moroz's T: Engel word to modified-Engel / Moroz-Pierce digits m_n = e_n + n - 1.</summary>
    public static BigInteger[] MorozT(IReadOnlyList<BigInteger> engel)
    {
        ArgumentNullException.ThrowIfNull(engel);
        return engel.Select((e, i) => e + i + 1 - 1).ToArray();
    }

    /// <summary>Moroz's F followed by the convention shift to traditional Pierce digits: p_n = m_n - 1.</summary>
    public static BigInteger[] MorozFToTraditionalPierce(IReadOnlyList<BigInteger> m)
    {
        ArgumentNullException.ThrowIfNull(m);
        return m.Select(v => v - 1).ToArray();
    }

    /// <summary>
    /// Eq. (2.1) of 2610.00946: y = r(sigma) + (-1)^k z / (sigma_1 ... sigma_k) with r(sigma) the Pierce partial sum of
    /// the word sigma (length k) and 1/(p+1) &lt; z &lt; 1/p, p &gt; sigma_k; then the Pierce digits of y begin sigma, p.
    /// </summary>
    public static BigRational CylinderPoint(IReadOnlyList<BigInteger> sigma, BigRational z)
    {
        ArgumentNullException.ThrowIfNull(sigma);
        BigRational r = SeriesExpansion.Reconstruct(sigma, ExpansionKind.Pierce);
        BigInteger product = sigma.Aggregate(BigInteger.One, (a, b) => a * b);
        BigRational shift = z / new BigRational(product);
        return sigma.Count % 2 == 0 ? r + shift : r - shift;
    }

    /// <summary>Catalogue of verified literature statements (all "cited-only").</summary>
    public static IReadOnlyList<CatalogueEntry> Catalogue { get; } = new[]
    {
        new CatalogueEntry("Moroz, JMAA 565 (2027) 130926 (arXiv:2510.03373)",
            "Fractal equivalence principle for positive and alternating Perron expansions; quasi-equivalence principles for classical and modified Engel and for Pierce expansions.",
            "Moroz Pierce digits = traditional + 1"),
        new CatalogueEntry("Moroz [15, Thms 4.1, 4.5], as cited in Ahn arXiv:2610.00946 section 1",
            "F (modified Engel to Pierce) preserves Hausdorff dimension; T does so under additional digit-growth conditions.",
            "Moroz notation"),
        new CatalogueEntry("Moroz [13, Thm 5.1], as cited in Ahn arXiv:2610.00946 section 1",
            "F preserves Lebesgue measure.",
            "Moroz notation"),
        new CatalogueEntry("Ahn, arXiv:2610.00946, eq. (1.2) and abstract",
            "Theta: p_n = e_n + n - 2 induces a homeomorphism from the irrationals in (0, 1) onto the complement of a countable dense set (Baire-category transfer); Theta = F o T.",
            "traditional Engel and Pierce digits"),
    };
}
