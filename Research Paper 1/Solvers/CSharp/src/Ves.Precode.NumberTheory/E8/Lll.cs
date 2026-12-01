using System.Numerics;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.NumberTheory.Research.Core;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.NumberTheory.Lattices;

/// <summary>An LLL-reduced basis (rows) with the transform from the input generators: Basis = Transform * Generators.</summary>
public sealed record LllResult(BigInteger[][] Basis, BigInteger[][] Transform, IReadOnlyList<BigInteger[]> Relations, Rational Delta);

/// <summary>
/// Q15.3 LLL reduction. The reference implementation of the spec, integral LLL in the style of de Weger (Cohen, A Course
/// in Computational Algebraic Number Theory, Alg. 2.6.7), runs on exact integer Gram-Schmidt data d_i, lambda_ij.
/// Dependent generators are handled by an HNF pass (Q15.1) that returns the relations, then LLL on the basis; the
/// spec's MLLL variant is not implemented. The output is verified independently in exact rational arithmetic
/// (size reduction and the Lovasz condition) and by an exact unimodular transform. The L^2 floating-point production
/// algorithm and BKZ-lite are not implemented.
/// </summary>
public static class Lll
{
    public static readonly Rational DefaultDelta = new(99, 100);

    /// <summary>
    /// Rank limit for the exact integral LLL. Measured 2026-11-28 with entries up to 1000: rank 20 in 3.7 s, rank 30 over
    /// 60 s. Larger ranks need the L^2 floating-point algorithm, which is not built, so they return resource-limited.
    /// </summary>
    public const int MaximumRank = 20;

    public static ResearchResult<LllResult> Reduce(BigInteger[][] generators, Rational? delta = null)
    {
        ArgumentNullException.ThrowIfNull(generators);
        Rational dl = delta ?? DefaultDelta;
        if (dl <= new Rational(1, 4) || dl >= Rational.One)
        {
            throw new ArgumentOutOfRangeException(nameof(delta), "delta must lie in (1/4, 1).");
        }

        int g = generators.Length;
        int dim = generators.Length == 0 ? 0 : generators[0].Length;
        if (g == 0 || dim == 0)
        {
            throw new ArgumentException("Empty generator set.", nameof(generators));
        }

        // HNF pass: independent basis rows H = U_top G, relations U_bottom G = 0.
        var (h, u, piv) = NormalForms.RowHermite(generators, dim);
        int n = piv.Count;
        if (n > MaximumRank)
        {
            return ResearchResult<LllResult>.Limited($"Q15.3 LLL: rank {n} above the measured limit {MaximumRank} (L^2 not built)");
        }

        var basis = h.Take(n).Select(r => (BigInteger[])r.Clone()).ToArray();
        var transform = u.Take(n).Select(r => (BigInteger[])r.Clone()).ToArray();
        var relations = u.Skip(n).ToArray();
        if (n > 0)
        {
            ReduceIndependent(basis, transform, dl.Numerator, dl.Denominator);
        }

        var product = IntegerMatrix.Multiply(transform, generators, dim);
        if (!IntegerMatrix.Equal(product, basis))
        {
            throw new InvalidOperationException("Q15.3 verification failed: transform does not map generators to the basis (release-blocking).");
        }

        if (!IsReduced(basis, dl))
        {
            throw new InvalidOperationException("Q15.3 verification failed: output is not LLL-reduced (release-blocking).");
        }

        if (!SpansSameLattice(generators, basis))
        {
            throw new InvalidOperationException("Q15.3 verification failed: output basis does not span the input lattice (release-blocking).");
        }

        return ResearchResult<LllResult>.Exact(new LllResult(basis, transform, relations, dl),
            $"Q15.3 integral LLL (de Weger/Cohen 2.6.7), delta = {dl}; verified reducedness in exact rationals, Basis = T G, and lattice equality (every generator is an integer combination of the basis)");
    }

    /// <summary>
    /// Lattice equality check (Q15.3 section 2): the basis rows lie in the generator lattice (each is checked to be an
    /// integer combination of the generators) and every generator is an integer combination of the basis rows, via the
    /// Q15.2 Smith-form solver. Independent of the reduction arithmetic.
    /// </summary>
    public static bool SpansSameLattice(BigInteger[][] generators, BigInteger[][] basis)
    {
        ArgumentNullException.ThrowIfNull(generators);
        ArgumentNullException.ThrowIfNull(basis);
        if (basis.Length == 0)
        {
            return generators.All(g => g.All(x => x.IsZero));
        }

        int dim = basis[0].Length;
        var basisT = IntegerMatrix.FromRows(IntegerMatrix.Transpose(basis, dim), basis.Length);
        var genT = IntegerMatrix.FromRows(IntegerMatrix.Transpose(generators, dim), generators.Length);
        return generators.All(g => IntegerLinearAlgebra.Solve(basisT, g).Value!.Solvable)
               && basis.All(b => IntegerLinearAlgebra.Solve(genT, b).Value!.Solvable);
    }

    public static ResearchResult<LllResult> Reduce(ExactMatrix generators, Rational? delta = null) =>
        Reduce(IntegerMatrix.ToRows(generators), delta);

    /// <summary>In-place integral LLL on linearly independent rows (Cohen Alg. 2.6.7), delta = p/q.</summary>
    private static void ReduceIndependent(BigInteger[][] b, BigInteger[][] h, BigInteger p, BigInteger q)
    {
        int n = b.Length;
        var d = new BigInteger[n + 1];          // d[0] = 1, d[i] = det of Gram of b_1..b_i (1-based)
        var lam = new BigInteger[n + 1, n + 1];
        d[0] = BigInteger.One;
        int k = 2, kmax = 1;
        d[1] = IntegerMatrix.Dot(b[0], b[0]);
        if (n == 1)
        {
            return;
        }

        while (k <= n)
        {
            if (k > kmax)
            {
                kmax = k;
                for (int j = 1; j <= k; j++)
                {
                    BigInteger uu = IntegerMatrix.Dot(b[k - 1], b[j - 1]);
                    for (int i = 1; i <= j - 1; i++)
                    {
                        uu = ((d[i] * uu) - (lam[k, i] * lam[j, i])) / d[i - 1];
                    }

                    if (j < k)
                    {
                        lam[k, j] = uu;
                    }
                    else
                    {
                        d[k] = uu;
                        if (uu.IsZero)
                        {
                            throw new InvalidOperationException("LLL input rows are dependent (HNF pass failed).");
                        }
                    }
                }
            }

            Red(k, k - 1);
            if (q * d[k] * d[k - 2] < (p * d[k - 1] * d[k - 1]) - (q * lam[k, k - 1] * lam[k, k - 1]))
            {
                Swap(k);
                k = Math.Max(2, k - 1);
            }
            else
            {
                for (int l = k - 2; l >= 1; l--)
                {
                    Red(k, l);
                }

                k++;
            }
        }

        void Red(int kk, int l)
        {
            if (BigInteger.Abs(2 * lam[kk, l]) > d[l])
            {
                BigInteger r = IntegerMatrix.RoundDiv(lam[kk, l], d[l]);
                IntegerMatrix.AddMultiple(b, kk - 1, l - 1, -r);
                IntegerMatrix.AddMultiple(h, kk - 1, l - 1, -r);
                lam[kk, l] -= r * d[l];
                for (int i = 1; i <= l - 1; i++)
                {
                    lam[kk, i] -= r * lam[l, i];
                }
            }
        }

        void Swap(int kk)
        {
            (b[kk - 1], b[kk - 2]) = (b[kk - 2], b[kk - 1]);
            (h[kk - 1], h[kk - 2]) = (h[kk - 2], h[kk - 1]);
            for (int j = 1; j <= kk - 2; j++)
            {
                (lam[kk, j], lam[kk - 1, j]) = (lam[kk - 1, j], lam[kk, j]);
            }

            BigInteger l = lam[kk, kk - 1];
            BigInteger bb = ((d[kk - 2] * d[kk]) + (l * l)) / d[kk - 1];
            for (int i = kk + 1; i <= kmax; i++)
            {
                BigInteger t = lam[i, kk];
                lam[i, kk] = ((d[kk] * lam[i, kk - 1]) - (l * t)) / d[kk - 1];
                lam[i, kk - 1] = ((bb * t) + (l * lam[i, kk])) / d[kk];
            }

            d[kk - 1] = bb;
        }
    }

    /// <summary>Exact rational Gram-Schmidt: returns (mu, |b_i*|^2).</summary>
    public static (Rational[,] Mu, Rational[] Norms) GramSchmidt(BigInteger[][] b)
    {
        int n = b.Length, m = b[0].Length;
        var star = new Rational[n][];
        var mu = new Rational[n, n];
        var norms = new Rational[n];
        for (int i = 0; i < n; i++)
        {
            star[i] = b[i].Select(x => new Rational(x, 1)).ToArray();
            for (int j = 0; j < i; j++)
            {
                Rational dot = Rational.Zero;
                for (int c = 0; c < m; c++)
                {
                    dot += new Rational(b[i][c], 1) * star[j][c];
                }

                mu[i, j] = dot / norms[j];
                for (int c = 0; c < m; c++)
                {
                    star[i][c] -= mu[i, j] * star[j][c];
                }
            }

            Rational nn = Rational.Zero;
            for (int c = 0; c < m; c++)
            {
                nn += star[i][c] * star[i][c];
            }

            norms[i] = nn;
        }

        return (mu, norms);
    }

    /// <summary>Independent exact check of LLL-reducedness with parameter delta.</summary>
    public static bool IsReduced(BigInteger[][] b, Rational delta)
    {
        if (b.Length == 0)
        {
            return true;
        }

        var (mu, norms) = GramSchmidt(b);
        var half = new Rational(1, 2);
        for (int i = 0; i < b.Length; i++)
        {
            for (int j = 0; j < i; j++)
            {
                Rational a = mu[i, j] < Rational.Zero ? -mu[i, j] : mu[i, j];
                if (a > half)
                {
                    return false;
                }
            }

            if (i > 0 && delta * norms[i - 1] > norms[i] + (mu[i, i - 1] * mu[i, i - 1] * norms[i - 1]))
            {
                return false;
            }
        }

        return true;
    }
}
