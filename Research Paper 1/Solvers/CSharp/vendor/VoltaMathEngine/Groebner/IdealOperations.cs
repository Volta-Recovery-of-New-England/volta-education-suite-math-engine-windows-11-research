using VoltaMathEngine.Numerics;
using VoltaMathEngine.PolynomialOptimization;

namespace VoltaMathEngine.Groebner;

public sealed record MembershipReport(bool Member, GbPolynomial NormalForm, IReadOnlyList<GbPolynomial> Basis);

public sealed record ComparisonReport(string Verdict, bool FirstInSecond, bool SecondInFirst, IReadOnlyList<GbPolynomial> FirstBasis, IReadOnlyList<GbPolynomial> SecondBasis,
    IReadOnlyList<(int Index, GbPolynomial NormalForm)> FirstWitnesses, IReadOnlyList<(int Index, GbPolynomial NormalForm)> SecondWitnesses);

public sealed record DimensionReport(int Dimension, bool Empty, bool ZeroDimensional, IReadOnlyList<int> IndependentSet, long? QuotientDimension, bool EnumerationCapped,
    IReadOnlyList<Monomial>? StandardMonomials, IReadOnlyList<GbPolynomial> Basis);

public sealed record ResultantCheck(GbPolynomial Resultant, bool FreeOfVariable, bool GeneratorsInIdeal, bool MemberOfEliminationIdeal, IReadOnlyList<GbPolynomial> EliminationBasis,
    bool ExtraneousFactorPossible, string ExtraneousReason);

/// <summary>Ideal membership and comparison, elimination, resultants and dimension, all read off reduced Gröbner bases.</summary>
public static class IdealOperations
{
    /// <summary>The most standard monomials counted before the count is reported as capped.</summary>
    public const int StandardMonomialCap = 20_000;

    public static MembershipReport Member(GbRing ring, GbPolynomial f, IReadOnlyList<GbPolynomial> generators, GroebnerBudget budget, bool product = false)
    {
        var basis = Buchberger.ReducedBasis(ring, generators, budget, product);
        var nf = ring.Remainder(f, basis, budget);
        return new(nf.IsZero, nf, basis);
    }

    /// <summary>
    /// ⟨F⟩ ⊆ ⟨H⟩ exactly when every generator of F reduces to 0 modulo a Gröbner basis of ⟨H⟩. Equal reduced bases give equal; otherwise the two
    /// inclusions decide strictly-contained, strictly-contains or incomparable, with each failing generator and its normal form.
    /// </summary>
    public static ComparisonReport Compare(GbRing ring, IReadOnlyList<GbPolynomial> first, IReadOnlyList<GbPolynomial> second, GroebnerBudget budget, bool product = false)
    {
        var a = Buchberger.ReducedBasis(ring, first, budget, product);
        var b = Buchberger.ReducedBasis(ring, second, budget, product);
        var firstWitnesses = new List<(int, GbPolynomial)>();
        var secondWitnesses = new List<(int, GbPolynomial)>();
        for (var i = 0; i < first.Count; i++)
        {
            var nf = ring.Remainder(first[i], b, budget);
            if (!nf.IsZero) firstWitnesses.Add((i, nf));
        }
        for (var i = 0; i < second.Count; i++)
        {
            var nf = ring.Remainder(second[i], a, budget);
            if (!nf.IsZero) secondWitnesses.Add((i, nf));
        }
        var same = a.Count == b.Count && a.Zip(b).All(p => ring.Equal(p.First, p.Second));
        bool ab = firstWitnesses.Count == 0, ba = secondWitnesses.Count == 0;
        if (same != (ab && ba))
            throw new InvalidOperationException("the reduced bases and the two-way membership test disagree");
        var verdict = ab && ba ? "equal" : ab ? "strictly-contained" : ba ? "strictly-contains" : "incomparable";
        return new(verdict, ab, ba, a, b, firstWitnesses, secondWitnesses);
    }

    /// <summary>
    /// The elimination ideal I ∩ K[x_{k+1}, …, x_n]: the elements of a reduced basis for an elimination order (lex or a block order whose first block
    /// is x1..xk) that are free of x1..xk. The ring's order must be such an order.
    /// </summary>
    public static (IReadOnlyList<GbPolynomial> Elimination, IReadOnlyList<GbPolynomial> Basis) Eliminate(GbRing ring, IReadOnlyList<GbPolynomial> generators, int k, GroebnerBudget budget, bool product = false)
    {
        var basis = Buchberger.ReducedBasis(ring, generators, budget, product);
        return ([.. basis.Where(g => GbRing.FreeOfFirst(g, k))], basis);
    }

    /// <summary>
    /// The dimension from the leading monomials of a reduced basis: the largest set S of variables such that no leading monomial involves only
    /// variables of S. For a zero-dimensional ideal the standard monomials (those divisible by no leading monomial) are counted: the quotient dimension.
    /// </summary>
    public static DimensionReport Dimension(GbRing ring, IReadOnlyList<GbPolynomial> generators, GroebnerBudget budget, bool product = false)
    {
        var basis = Buchberger.ReducedBasis(ring, generators, budget, product);
        return DimensionOf(ring, basis);
    }

    public static DimensionReport DimensionOf(GbRing ring, IReadOnlyList<GbPolynomial> basis)
    {
        var n = ring.Variables;
        if (basis.Count == 1 && basis[0].IsConstant)
            return new(-1, true, false, [], 0, false, [], basis);
        var leads = basis.Select(static g => g.LeadingMonomial).ToList();
        var best = new List<int>();
        for (var mask = 0; mask < 1 << n; mask++)
        {
            var size = System.Numerics.BitOperations.PopCount((uint)mask);
            if (size <= best.Count) continue;
            if (leads.Any(m => Enumerable.Range(0, n).All(i => m[i] == 0 || (mask & (1 << i)) != 0))) continue;
            best = [.. Enumerable.Range(0, n).Where(i => (mask & (1 << i)) != 0)];
        }
        if (best.Count > 0)
            return new(best.Count, false, false, best, null, false, null, basis);
        var (standard, capped) = StandardMonomials(n, leads, StandardMonomialCap);
        return new(0, false, true, [], capped ? null : standard.Count, capped, capped ? null : standard, basis);
    }

    /// <summary>The monomials divisible by no leading monomial, for a zero-dimensional ideal, sorted by grevlex; capped.</summary>
    public static (IReadOnlyList<Monomial> Monomials, bool Capped) StandardMonomials(int n, IReadOnlyList<Monomial> leads, int cap)
    {
        var bound = new int[n];
        for (var i = 0; i < n; i++)
        {
            var pure = leads.Where(m => m[i] > 0 && Enumerable.Range(0, n).All(j => j == i || m[j] == 0)).Select(m => m[i]).DefaultIfEmpty(-1).Min();
            if (pure < 0) throw new InvalidOperationException("the ideal is not zero-dimensional");
            bound[i] = pure;
        }
        var result = new List<Monomial>();
        var exponent = new int[n];
        bool capped = false;
        void Walk(int i)
        {
            if (capped) return;
            if (i == n)
            {
                var m = new Monomial(exponent);
                if (leads.Any(l => l.Divides(m))) return;
                if (result.Count >= cap) { capped = true; return; }
                result.Add(m);
                return;
            }
            for (var e = 0; e < bound[i]; e++)
            {
                exponent[i] = e;
                Walk(i + 1);
            }
            exponent[i] = 0;
        }
        Walk(0);
        var grevlex = MonomialOrder.Grevlex(n);
        result.Sort(grevlex.Compare);
        return (result, capped);
    }

    // ---- resultants --------------------------------------------------------------------------------------------------------------------------------

    /// <summary>The coefficients of p as a polynomial in x_v, highest degree first: coefficient polynomials in the other variables.</summary>
    public static IReadOnlyList<ExactPolynomial> CoefficientsIn(ExactPolynomial p, int v)
    {
        var degree = p.Terms.Keys.Select(m => m[v]).DefaultIfEmpty(0).Max();
        var parts = new List<KeyValuePair<Monomial, Rational>>[degree + 1];
        for (var d = 0; d <= degree; d++) parts[d] = [];
        foreach (var (m, c) in p.Terms)
        {
            var e = m.Exponents.ToArray();
            var d = e[v];
            e[v] = 0;
            parts[d].Add(new(new Monomial(e), c));
        }
        return [.. Enumerable.Range(0, degree + 1).Reverse().Select(d => new ExactPolynomial(p.Variables, parts[d]))];
    }

    /// <summary>
    /// Res_x(f, g) as the determinant of the Sylvester matrix, by fraction-free Bareiss elimination over K[other variables] with exact division.
    /// A common factor of positive degree in x gives 0.
    /// </summary>
    public static ExactPolynomial Resultant(ExactPolynomial f, ExactPolynomial g, int v, GroebnerBudget budget)
    {
        var n = f.Variables;
        var a = CoefficientsIn(f, v);
        var b = CoefficientsIn(g, v);
        int m = a.Count - 1, k = b.Count - 1;
        if (f.IsZero || g.IsZero) return ExactPolynomial.Zero(n);
        if (m == 0 && k == 0) return ExactPolynomial.Constant(n, Rational.One);
        if (m == 0) return a[0].Power(k);
        if (k == 0) return b[0].Power(m);
        var size = m + k;
        var s = new ExactPolynomial[size, size];
        for (var i = 0; i < size; i++) for (var j = 0; j < size; j++) s[i, j] = ExactPolynomial.Zero(n);
        for (var i = 0; i < k; i++) for (var j = 0; j <= m; j++) s[i, i + j] = a[j];
        for (var i = 0; i < m; i++) for (var j = 0; j <= k; j++) s[k + i, i + j] = b[j];
        return Bareiss(s, size, budget);
    }

    private static ExactPolynomial Bareiss(ExactPolynomial[,] s, int size, GroebnerBudget budget)
    {
        var n = s[0, 0].Variables;
        var ring = new GbRing(n, MonomialOrder.Lex(n), CoefficientField.Rationals);
        var previous = ExactPolynomial.Constant(n, Rational.One);
        var sign = Rational.One;
        for (var c = 0; c < size - 1; c++)
        {
            if (s[c, c].IsZero)
            {
                var swap = Enumerable.Range(c + 1, size - c - 1).FirstOrDefault(r => !s[r, c].IsZero, -1);
                if (swap < 0) return ExactPolynomial.Zero(n);
                for (var j = 0; j < size; j++) (s[c, j], s[swap, j]) = (s[swap, j], s[c, j]);
                sign = -sign;
            }
            for (var i = c + 1; i < size; i++)
                for (var j = c + 1; j < size; j++)
                {
                    budget.Step();
                    var numerator = s[c, c].Multiply(s[i, j]).Subtract(s[i, c].Multiply(s[c, j]));
                    s[i, j] = ExactQuotient(ring, numerator, previous, budget);
                }
            previous = s[c, c];
            for (var i = c + 1; i < size; i++) s[i, c] = ExactPolynomial.Zero(n);
        }
        return s[size - 1, size - 1].Scale(sign);
    }

    /// <summary>a / b when b divides a exactly (the Bareiss step guarantees it); a nonzero remainder is an internal error.</summary>
    private static ExactPolynomial ExactQuotient(GbRing ring, ExactPolynomial a, ExactPolynomial b, GroebnerBudget budget)
    {
        if (b.IsZero) throw new InvalidOperationException("Bareiss division by zero");
        var d = ring.Divide(ring.FromExact(a), [ring.FromExact(b)], budget);
        if (!d.Remainder.IsZero) throw new InvalidOperationException("a Bareiss step did not divide exactly");
        return ring.ToExact(d.Quotients[0]);
    }

    /// <summary>
    /// Res_x(f, g) against a Gröbner basis: f and g must lie in ⟨F⟩; the resultant must lie in the elimination ideal ⟨F⟩ ∩ K[other variables]. An
    /// extraneous factor is possible exactly when the leading coefficients of f and g in x have a common zero over the algebraic closure, that is,
    /// when the reduced basis of the ideal they generate is not {1}.
    /// </summary>
    public static ResultantCheck CheckResultant(GbRing lexRing, ExactPolynomial f, ExactPolynomial g, IReadOnlyList<GbPolynomial> generators, GroebnerBudget budget)
    {
        // The ring is lex with the eliminated variable first.
        var r = Resultant(f, g, 0, budget);
        var resultant = lexRing.FromExact(r);
        var free = GbRing.FreeOfFirst(resultant, 1);
        var (elimination, basis) = Eliminate(lexRing, generators, 1, budget);
        var inIdeal = lexRing.Remainder(lexRing.FromExact(f), basis, budget).IsZero && lexRing.Remainder(lexRing.FromExact(g), basis, budget).IsZero;
        var member = free && lexRing.Remainder(resultant, elimination, budget).IsZero;
        var lf = CoefficientsIn(f, 0)[0];
        var lg = CoefficientsIn(g, 0)[0];
        bool possible;
        string reason;
        if (lf.Degree == 0 || lg.Degree == 0)
        {
            possible = false;
            reason = "a leading coefficient in the eliminated variable is a nonzero constant, so the leading coefficients have no common zero";
        }
        else
        {
            var lc = Buchberger.ReducedBasis(lexRing, [lexRing.FromExact(lf), lexRing.FromExact(lg)], budget);
            possible = !(lc.Count == 1 && lc[0].IsConstant);
            reason = possible
                ? "the leading coefficients in the eliminated variable have a common zero (their reduced basis is not {1}), where the resultant can vanish without a common root"
                : "the leading coefficients in the eliminated variable generate the unit ideal, so they have no common zero";
        }
        return new(resultant, free, inIdeal, member, elimination, possible, reason);
    }
}
