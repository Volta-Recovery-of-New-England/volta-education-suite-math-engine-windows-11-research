using System.Numerics;
using VoltaMathEngine.NumberTheory.Research.Core;

namespace VoltaMathEngine.NumberTheory.Research.R10;

/// <summary>A(n) for one n with the antiderivatives found.</summary>
public sealed record AntiderivativeSet(long N, IReadOnlyList<long> Solutions);

/// <summary>
/// R10.3: antiderivatives x &gt;= 2 with x' = n (0 and 1 excluded; A(1) is infinite and not handled).
/// Both methods rely on the R10.3 elementary bound x' &gt;= 2 sqrt(x) for composite x (so x &lt;= n^2/4), which the
/// spec labels "derived, reviewer-check required"; results carry that condition.
/// </summary>
public static class Antiderivatives
{
    public const string CompositeBound = "R10.3 bound x' >= 2 sqrt(x) for composite x: " + SpecLabels.DerivedReviewerCheck;

    /// <summary>
    /// Forward-sieve bucketing (R10.3 section 4(a)): x' for all x &lt;= N^2/4, bucketed by value 2..N.
    /// Returns, for each n in 2..N, the sorted antiderivatives.
    /// </summary>
    public static ResearchResult<IReadOnlyList<AntiderivativeSet>> ForwardTable(int limit)
    {
        long xmax = (long)limit * limit / 4;
        if (xmax > int.MaxValue - 1)
        {
            return ResearchResult<IReadOnlyList<AntiderivativeSet>>.Limited("R10.3 forward table: N^2/4 exceeds the sieve range");
        }

        long[] d = ArithmeticDerivative.Table((int)xmax);
        var buckets = new List<long>[limit + 1];
        for (long x = 2; x <= xmax; x++)
        {
            long v = d[x];
            if (v >= 2 && v <= limit)
            {
                (buckets[v] ??= new List<long>()).Add(x);
            }
        }

        var sets = Enumerable.Range(2, limit - 1)
            .Select(n => new AntiderivativeSet(n, (IReadOnlyList<long>?)buckets[n] ?? Array.Empty<long>()))
            .ToArray();
        return new ResearchResult<IReadOnlyList<AntiderivativeSet>>(sets, ResearchStatus.Proven, $"R10.3 forward bucketing, x <= {xmax}", new[] { CompositeBound });
    }

    /// <summary>
    /// Inverse search for one n &gt;= 2 (R10.3 section 4(b)), independent of the sieve: depth-first over multisets of
    /// primes in non-decreasing order, using (x p)' = x + p x', which increases with p and along every branch.
    /// </summary>
    public static ResearchResult<AntiderivativeSet> InverseSearch(long n)
    {
        if (n < 2 || n > 50_000_000)
        {
            throw new ArgumentOutOfRangeException(nameof(n));
        }

        int[] primes = PrimeSieve.PrimesUpTo((int)n);
        var found = new List<long>();
        for (int i = 0; i < primes.Length; i++)
        {
            Extend(primes[i], 1, i);   // x = p, x' = 1
        }

        found.Sort();
        return new ResearchResult<AntiderivativeSet>(new AntiderivativeSet(n, found), ResearchStatus.Proven, "R10.3 inverse search", new[] { CompositeBound });

        void Extend(long x, long dx, int minIndex)
        {
            for (int j = minIndex; j < primes.Length; j++)
            {
                long p = primes[j];
                BigInteger next = x + ((BigInteger)p * dx);
                if (next > n)
                {
                    break;
                }

                long y = x * p;
                long dy = (long)next;
                if (dy == n)
                {
                    found.Add(y);
                }

                Extend(y, dy, j);
            }
        }
    }
}

/// <summary>
/// R10.4 arithmetic differential equations: bounded searches over N, and the logarithmic-derivative equation
/// x' = a x over Q (ld(x) = a) with the derived squarefree-denominator criterion ("derived, reviewer-check required").
/// Exponent-lattice computations use explicit kernel generators in place of Q15/E8 (not built).
/// </summary>
public static class ArithmeticDifferentialEquations
{
    public const string LdCriterion = "R10.4 ld(x) = a criterion and kernel structure: " + SpecLabels.DerivedReviewerCheck;

    /// <summary>All 2 &lt;= x &lt;= limit satisfying predicate(x, x', x'') (x'' computed when x' &lt;= limit, else long.MinValue).</summary>
    public static ResearchResult<IReadOnlyList<long>> BoundedSearch(int limit, Func<long, long, long, bool> predicate)
    {
        ArgumentNullException.ThrowIfNull(predicate);
        long[] d = ArithmeticDerivative.Table(limit);
        var hits = new List<long>();
        for (long x = 2; x <= limit; x++)
        {
            long d1 = d[x];
            long d2 = d1 >= 0 && d1 <= limit ? d[d1] : long.MinValue;
            if (predicate(x, d1, d2))
            {
                hits.Add(x);
            }
        }

        return new ResearchResult<IReadOnlyList<long>>(hits, ResearchStatus.BoundedSearchComplete, $"R10.4 bounded search, 2 <= x <= {limit}", Array.Empty<string>());
    }

    /// <summary>
    /// Solves ld(x) = a over Q. Solvable iff the denominator of a is squarefree. A particular solution comes from partial
    /// fractions over the primes of the denominator, with the integer remainder m absorbed by e_2 += 2m.
    /// The general solution over a finite prime set P is particular + {e : e_p = p f_p, sum f_p = 0}, generated by
    /// p^p / q^q. Returns null exponents when unsolvable (status "proven" either way, under the derived criterion).
    /// </summary>
    public static ResearchResult<IReadOnlyDictionary<BigInteger, BigInteger>?> SolveLogDerivative(BigRational a)
    {
        var condition = new[] { LdCriterion };
        var denFactors = a.Denominator.IsOne
            ? Array.Empty<(BigInteger Prime, int Exponent)>()
            : BigIntegerFactorizer.Factorize(a.Denominator).Factors ?? throw new InvalidOperationException("Denominator factorization failed.");
        if (denFactors.Any(pe => pe.Exponent > 1))
        {
            return new ResearchResult<IReadOnlyDictionary<BigInteger, BigInteger>?>(null, ResearchStatus.Proven, "unsolvable: denominator not squarefree", condition);
        }

        var e = new Dictionary<BigInteger, BigInteger>();
        BigRational rest = a;
        foreach (var (p, _) in denFactors)
        {
            BigInteger cofactor = a.Denominator / p;
            // e_p = numerator * cofactor^{-1} mod p, so that a - e_p/p has no p in the denominator.
            BigInteger inv = BigInteger.ModPow(((cofactor % p) + p) % p, p - 2, p);
            BigInteger ep = (((a.Numerator % p) + p) % p) * inv % p;
            if (ep.IsZero)
            {
                continue;
            }

            e[p] = ep;
            rest -= new BigRational(ep, p);
        }

        BigInteger m = rest.ToIntegerExact();
        if (!m.IsZero)
        {
            e[2] = e.GetValueOrDefault(2) + (2 * m);
        }

        foreach (BigInteger key in e.Where(kv => kv.Value.IsZero).Select(kv => kv.Key).ToList())
        {
            e.Remove(key);
        }

        return new ResearchResult<IReadOnlyDictionary<BigInteger, BigInteger>?>(e, ResearchStatus.Proven, "particular solution of ld(x) = a", condition);
    }

    /// <summary>x = prod p^{e_p} as a rational.</summary>
    public static BigRational FromExponents(IReadOnlyDictionary<BigInteger, BigInteger> exponents)
    {
        ArgumentNullException.ThrowIfNull(exponents);
        BigRational x = BigRational.One;
        foreach (var (p, ep) in exponents)
        {
            BigInteger power = BigInteger.Pow(p, (int)BigInteger.Abs(ep));
            x *= ep.Sign >= 0 ? new BigRational(power) : new BigRational(BigInteger.One, power);
        }

        return x;
    }

    /// <summary>Kernel generators of ld over the prime set P: the exponent vectors of p^p / q0^q0 for p in P \ {q0}.</summary>
    public static IReadOnlyList<IReadOnlyDictionary<BigInteger, BigInteger>> KernelGenerators(IReadOnlyList<BigInteger> primes)
    {
        ArgumentNullException.ThrowIfNull(primes);
        var gens = new List<IReadOnlyDictionary<BigInteger, BigInteger>>();
        for (int i = 1; i < primes.Count; i++)
        {
            gens.Add(new Dictionary<BigInteger, BigInteger> { [primes[i]] = primes[i], [primes[0]] = -primes[0] });
        }

        return gens;
    }
}
