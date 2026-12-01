using System.Numerics;
using VoltaMathEngine.NumberTheory.Research.Core;

namespace VoltaMathEngine.NumberTheory.Research.R10;

/// <summary>A Pasten derivation for a triple: integer values x_p on the primes p | abc, with its Wronskian.</summary>
public sealed record PastenDerivation(IReadOnlyList<BigInteger> Primes, IReadOnlyList<long> Values, BigInteger Wronskian)
{
    public long Norm => Values.Max(v => Math.Abs(v));
}

/// <summary>
/// R10.6 (definitions transcribed at finalization from Pasten arXiv:2106.16165 and Laniewski-Muller arXiv:2610.26490):
/// a derivation on the coprime triple a + b = c is psi(n) = sum_p (n v_p(n) / p) x_p over the primes p | abc; its norm
/// is max |x_p|; it must be additive, psi(a) + psi(b) = psi(c), and independent, W = a psi(b) - b psi(a) != 0.
/// Minimal norms are certified by exhaustive enumeration of norm shells. This is a stand-in for the Q15 SVP route
/// (Q15 not built). Nothing here bears on the abc conjecture.
/// </summary>
public sealed class PastenTriple
{
    public PastenTriple(BigInteger a, BigInteger b)
    {
        if (a.Sign <= 0 || b.Sign <= 0 || !BigInteger.GreatestCommonDivisor(a, b).IsOne)
        {
            throw new ArgumentException("A coprime triple a + b = c with a, b >= 1 is required (degenerate triples are rejected).");
        }

        A = a;
        B = b;
        C = a + b;
        var fac = BigIntegerFactorizer.Factorize(A * B * C);
        Primes = fac.Factors?.Select(pe => pe.Prime).ToArray() ?? throw new InvalidOperationException("Factorization of abc failed.");
        Radical = Primes.Aggregate(BigInteger.One, (x, p) => x * p);
        CoeffA = Coefficients(A);
        CoeffB = Coefficients(B);
        CoeffC = Coefficients(C);
    }

    public BigInteger A { get; }
    public BigInteger B { get; }
    public BigInteger C { get; }
    public IReadOnlyList<BigInteger> Primes { get; }
    public BigInteger Radical { get; }
    private BigInteger[] CoeffA { get; }
    private BigInteger[] CoeffB { get; }
    private BigInteger[] CoeffC { get; }

    /// <summary>Quality X = log c / log rad(abc) (double; display only).</summary>
    public double Quality => BigInteger.Log(C) / BigInteger.Log(Radical);

    private BigInteger[] Coefficients(BigInteger n)
    {
        var c = new BigInteger[Primes.Count];
        for (int i = 0; i < Primes.Count; i++)
        {
            BigInteger p = Primes[i];
            int v = 0;
            BigInteger m = n;
            while ((m % p).IsZero)
            {
                m /= p;
                v++;
            }

            c[i] = n * v / p;
        }

        return c;
    }

    private static BigInteger Psi(BigInteger[] coeff, IReadOnlyList<long> x)
    {
        BigInteger s = BigInteger.Zero;
        for (int i = 0; i < coeff.Length; i++)
        {
            s += coeff[i] * x[i];
        }

        return s;
    }

    public bool IsAdditive(IReadOnlyList<long> x) => Psi(CoeffA, x) + Psi(CoeffB, x) == Psi(CoeffC, x);

    public BigInteger Wronskian(IReadOnlyList<long> x) => (A * Psi(CoeffB, x)) - (B * Psi(CoeffA, x));

    /// <summary>
    /// Minimal-norm derivation by exhaustive search over the shells max |x_p| = N for N = 1..maxNorm. The first hit is a
    /// certified minimum ("proven"); if none is found the result is "resource-limited".
    /// </summary>
    public ResearchResult<PastenDerivation> MinimalDerivation(int maxNorm)
    {
        int r = Primes.Count;
        var x = new long[r];
        for (int norm = 1; norm <= maxNorm; norm++)
        {
            long total = 1;
            for (int i = 0; i < r; i++)
            {
                total = checked(total * ((2 * norm) + 1));
            }

            for (long code = 0; code < total; code++)
            {
                long t = code;
                bool onShell = false;
                for (int i = r - 1; i >= 0; i--)
                {
                    x[i] = (t % ((2 * norm) + 1)) - norm;
                    t /= (2 * norm) + 1;
                    onShell |= Math.Abs(x[i]) == norm;
                }

                if (!onShell || !IsAdditive(x))
                {
                    continue;
                }

                BigInteger w = Wronskian(x);
                if (!w.IsZero)
                {
                    return ResearchResult<PastenDerivation>.Exact(new PastenDerivation(Primes, (long[])x.Clone(), w),
                        $"exhaustive shell search (Q15 stand-in), minimal norm {norm}");
                }
            }
        }

        return ResearchResult<PastenDerivation>.Limited($"no derivation with norm <= {maxNorm}");
    }
}
