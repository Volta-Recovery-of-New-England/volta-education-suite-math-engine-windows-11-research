namespace VoltaMathEngine.Groebner;

/// <summary>A pair (i, j), i &lt; j, of positions in a basis, numbered from 1 in reports.</summary>
public readonly record struct BasisPair(int I, int J)
{
    public override string ToString() => $"({I + 1}, {J + 1})";
}

/// <summary>The verdict of Buchberger's characterization, with the witnesses and the pairs skipped by a criterion.</summary>
public sealed record CriterionReport(bool IsBasis, IReadOnlyList<(BasisPair Pair, GbPolynomial Remainder)> Witnesses, IReadOnlyList<BasisPair> Skipped, int Tested, IReadOnlyList<int> ZeroEntries);

/// <summary>A Gröbner basis from Buchberger's algorithm: not minimal, not reduced; the pairs processed and the elements added.</summary>
public sealed record BuchbergerResult(IReadOnlyList<GbPolynomial> Basis, int PairsProcessed, int Added, IReadOnlyList<BasisPair> Skipped, bool UnitShortcut);

/// <summary>
/// Buchberger's characterization, Buchberger's algorithm with the normal pair-selection strategy, and the reduced basis. The only pair-skipping rule
/// is the product criterion (coprime leading monomials), and only when the caller enables it; every skipped pair is reported.
/// </summary>
public static class Buchberger
{
    /// <summary>All pairs (i, j) with i &lt; j of nonzero entries; the smaller index comes first.</summary>
    public static IReadOnlyList<BasisPair> Pairs(IReadOnlyList<GbPolynomial> basis)
    {
        var pairs = new List<BasisPair>();
        for (var j = 0; j < basis.Count; j++)
            for (var i = 0; i < j; i++)
                if (!basis[i].IsZero && !basis[j].IsZero) pairs.Add(new(i, j));
        return pairs;
    }

    /// <summary>
    /// Whether G is a Gröbner basis: every S(gᵢ, gⱼ), i &lt; j, reduces to 0 modulo G. Witness mode stops at the first nonzero remainder; audit mode
    /// collects all. A true verdict is returned only after every pair outside the reported skip set reduced to 0.
    /// </summary>
    public static CriterionReport Check(GbRing ring, IReadOnlyList<GbPolynomial> basis, GroebnerBudget budget, bool product, bool audit)
    {
        var witnesses = new List<(BasisPair, GbPolynomial)>();
        var skipped = new List<BasisPair>();
        var zeros = Enumerable.Range(0, basis.Count).Where(i => basis[i].IsZero).ToList();
        var divisors = basis.Where(static g => !g.IsZero).ToList();
        var tested = 0;
        foreach (var pair in Pairs(basis))
        {
            var (f, g) = (basis[pair.I], basis[pair.J]);
            if (product && GbRing.Coprime(f.LeadingMonomial, g.LeadingMonomial))
            {
                skipped.Add(pair);
                budget.Skipped();
                continue;
            }
            budget.BeforePair(GbRing.Lcm(f.LeadingMonomial, g.LeadingMonomial).Degree);
            tested++;
            var r = ring.Remainder(ring.SPolynomial(f, g), divisors, budget);
            if (r.IsZero) continue;
            witnesses.Add((pair, r));
            if (!audit) break;
        }
        return new(witnesses.Count == 0, witnesses, skipped, tested, zeros);
    }

    /// <summary>
    /// Buchberger's algorithm. G ← F; take pairs by the normal strategy (smallest lcm degree first, ties by index); reduce S by G; append a nonzero
    /// remainder and queue its pairs. Every added element is a remainder of an S-polynomial, so the ideal is unchanged.
    /// </summary>
    public static BuchbergerResult Run(GbRing ring, IReadOnlyList<GbPolynomial> generators, GroebnerBudget budget, bool product)
    {
        var basis = generators.Where(static g => !g.IsZero).ToList();
        if (basis.Any(static g => g.IsConstant))
        {
            budget.Added(1, 0);
            return new([ring.One], 0, 0, [], true);
        }
        foreach (var g in basis) budget.Added(basis.Count, g.Degree);
        var queue = new SortedSet<(int Degree, int I, int J)>();
        var skipped = new List<BasisPair>();
        void Queue(int j)
        {
            for (var i = 0; i < j; i++)
            {
                if (product && GbRing.Coprime(basis[i].LeadingMonomial, basis[j].LeadingMonomial))
                {
                    skipped.Add(new(i, j));
                    budget.Skipped();
                    continue;
                }
                queue.Add((GbRing.Lcm(basis[i].LeadingMonomial, basis[j].LeadingMonomial).Degree, i, j));
            }
        }
        for (var j = 1; j < basis.Count; j++) Queue(j);
        var processed = 0;
        var added = 0;
        while (queue.Count > 0)
        {
            var next = queue.Min;
            queue.Remove(next);
            budget.BeforePair(next.Degree);
            processed++;
            var r = ring.Remainder(ring.SPolynomial(basis[next.I], basis[next.J]), basis, budget);
            if (r.IsZero) continue;
            if (r.IsConstant)
            {
                budget.Added(basis.Count + 1, 0);
                return new([ring.One], processed, added + 1, skipped, true);
            }
            basis.Add(r);
            added++;
            budget.Added(basis.Count, r.Degree);
            Queue(basis.Count - 1);
        }
        return new(basis, processed, added, skipped, false);
    }

    /// <summary>
    /// The reduced basis of a Gröbner basis: drop elements whose leading monomial is divisible by another's, make monic, replace each element by its
    /// remainder modulo the others, and sort by leading monomial, largest first. The zero ideal gives the empty list and the unit ideal {1}.
    /// </summary>
    public static IReadOnlyList<GbPolynomial> Reduce(GbRing ring, IReadOnlyList<GbPolynomial> basis, GroebnerBudget budget)
    {
        var items = basis.Where(static g => !g.IsZero).Select(ring.Monic).ToList();
        var minimal = new List<GbPolynomial>();
        for (var i = 0; i < items.Count; i++)
        {
            var lm = items[i].LeadingMonomial;
            var dropped = false;
            for (var j = 0; j < items.Count && !dropped; j++)
            {
                if (i == j) continue;
                var other = items[j].LeadingMonomial;
                // Of two equal leading monomials, keep the first.
                if (other.Divides(lm) && (!other.Equals(lm) || j < i)) dropped = true;
            }
            if (!dropped) minimal.Add(items[i]);
        }
        var reduced = new List<GbPolynomial>(minimal);
        for (var i = 0; i < reduced.Count; i++)
        {
            var others = reduced.Where((_, k) => k != i).ToList();
            var lead = reduced[i];
            var head = ring.Constant(lead.LeadingCoefficient);
            var tail = new GbPolynomial(lead.Monomials[1..], lead.Coefficients[1..]);
            var rest = ring.Remainder(tail, others, budget);
            reduced[i] = ring.Add(ring.MulTerm(head, Numerics.Rational.One, lead.LeadingMonomial), rest);
        }
        reduced.Sort((a, b) => ring.Order.Compare(b.LeadingMonomial, a.LeadingMonomial));
        return reduced;
    }

    /// <summary>Buchberger's algorithm followed by the reduction: the reduced Gröbner basis of ⟨F⟩, a function of the ideal and the order alone.</summary>
    public static IReadOnlyList<GbPolynomial> ReducedBasis(GbRing ring, IReadOnlyList<GbPolynomial> generators, GroebnerBudget budget, bool product = false)
        => Reduce(ring, Run(ring, generators, budget, product).Basis, budget);
}
