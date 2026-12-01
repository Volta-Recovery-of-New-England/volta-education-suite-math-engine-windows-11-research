using System.Numerics;
using VoltaMathEngine.NumberTheory.Research.Core;

namespace VoltaMathEngine.NumberTheory.Research.R10;

/// <summary>A set of primes S stored explicitly as finite or cofinite (R10.1 section 3).</summary>
public sealed class PrimeSet
{
    private readonly HashSet<BigInteger> _listed;

    private PrimeSet(IEnumerable<BigInteger> listed, bool cofinite)
    {
        _listed = new HashSet<BigInteger>(listed);
        IsCofinite = cofinite;
    }

    /// <summary>True when S is all primes except the listed ones.</summary>
    public bool IsCofinite { get; }

    public static PrimeSet Finite(IEnumerable<BigInteger> primes) => new(primes, false);

    public static PrimeSet AllExcept(IEnumerable<BigInteger> primes) => new(primes, true);

    public bool Contains(BigInteger p) => IsCofinite ? !_listed.Contains(p) : _listed.Contains(p);
}

/// <summary>
/// R10.1: the arithmetic derivative n' (p' = 1, Leibniz; A003415), partial derivatives d_p(n) = v_p(n) n / p
/// (Emmons-Xiao), subderivatives D_S = sum_{p in S} d_p (Merikoski-Haukkanen-Tossavainen), the logarithmic derivative
/// ld(n) = sum v_p(n)/p, and extensions to Z ((-n)' = -n') and Q (quotient rule). Conventions: 0' = 1' = 0.
/// Values are "proven" given a certified factorization; an incomplete or uncertified factorization is reported.
/// </summary>
public static class ArithmeticDerivative
{
    private static ResearchResult<T> FromFactorization<T>(BigInteger n, Func<IReadOnlyList<(BigInteger Prime, int Exponent)>, T> f, string what)
    {
        if (n.IsZero || BigInteger.Abs(n).IsOne)
        {
            return ResearchResult<T>.Exact(f(Array.Empty<(BigInteger, int)>()), what);
        }

        BigFactorization fac = BigIntegerFactorizer.Factorize(BigInteger.Abs(n));
        if (fac.Factors is null)
        {
            return ResearchResult<T>.Limited(what + ": factorization budget exhausted");
        }

        var r = ResearchResult<T>.Exact(f(fac.Factors), what);
        return fac.Certified ? r : r with { Conditions = new[] { "factorization uses probable primes above 3.317e24 (Q2 certificates not built)" } };
    }

    /// <summary>n' for n in Z.</summary>
    public static ResearchResult<BigInteger> Derivative(BigInteger n) =>
        FromFactorization(n, fs => n.Sign * fs.Aggregate(BigInteger.Zero, (s, pe) => s + (BigInteger.Abs(n) / pe.Prime * pe.Exponent)), "R10.1 n'");

    /// <summary>Partial derivative d_p(n) = v_p(n) n / p.</summary>
    public static ResearchResult<BigInteger> Partial(BigInteger n, BigInteger p) =>
        FromFactorization(n, fs => fs.Where(pe => pe.Prime == p).Select(pe => n / p * pe.Exponent).FirstOrDefault(), "R10.1 partial derivative");

    /// <summary>Subderivative D_S(n) = sum_{p in S} d_p(n).</summary>
    public static ResearchResult<BigInteger> Subderivative(BigInteger n, PrimeSet s)
    {
        ArgumentNullException.ThrowIfNull(s);
        return FromFactorization(n, fs => fs.Where(pe => s.Contains(pe.Prime)).Aggregate(BigInteger.Zero, (acc, pe) => acc + (n / pe.Prime * pe.Exponent)), "R10.1 subderivative");
    }

    /// <summary>Logarithmic derivative ld(n) = n'/n = sum v_p(n)/p for n != 0 (completely additive).</summary>
    public static ResearchResult<BigRational> LogDerivative(BigInteger n)
    {
        if (n.IsZero)
        {
            throw new ArgumentOutOfRangeException(nameof(n), "ld(0) is undefined.");
        }

        return FromFactorization(n, fs => fs.Aggregate(BigRational.Zero, (s, pe) => s + new BigRational(pe.Exponent, pe.Prime)), "R10.1 ld");
    }

    /// <summary>Derivative of a rational: (a/b)' = (a'b - ab')/b^2.</summary>
    public static ResearchResult<BigRational> Derivative(BigRational x)
    {
        var da = Derivative(x.Numerator);
        var db = Derivative(x.Denominator);
        if (!da.HasValue || !db.HasValue)
        {
            return ResearchResult<BigRational>.Limited("R10.1 rational derivative");
        }

        var value = new BigRational((da.Value * x.Denominator) - (x.Numerator * db.Value), x.Denominator * x.Denominator);
        return new ResearchResult<BigRational>(value, ResearchStatus.Proven, "R10.1 quotient rule", da.Conditions.Concat(db.Conditions).ToArray());
    }

    /// <summary>Table of n' for 0 &lt;= n &lt;= limit by a smallest-prime-factor sieve: (p m)' = m + p m'.</summary>
    public static long[] Table(int limit)
    {
        int[] spf = PrimeSieve.SmallestPrimeFactors(limit);
        var d = new long[limit + 1];
        for (int n = 2; n <= limit; n++)
        {
            int p = spf[n];
            int m = n / p;
            d[n] = m == 1 ? 1 : checked(m + (p * d[m]));
        }

        return d;
    }
}
