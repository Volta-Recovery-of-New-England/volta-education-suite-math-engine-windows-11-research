using System.Numerics;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.NumberTheory.Research.Core;

namespace VoltaMathEngine.NumberTheory.Lattices;

/// <summary>Which Hermite convention a result uses (recorded on every result, Q15.1 section 1).</summary>
public enum HermiteConvention
{
    /// <summary>H = U A, row echelon, positive pivots, entries above each pivot in [0, pivot), zero rows last.</summary>
    Row,

    /// <summary>H = A V, the transpose of the row form of A^T: column echelon, entries left of each pivot in [0, pivot).</summary>
    Column,
}

public sealed record HermiteResult(ExactMatrix H, ExactMatrix Transform, int Rank, HermiteConvention Convention, IReadOnlyList<int> PivotColumns);

public sealed record SmithResult(ExactMatrix D, ExactMatrix Left, ExactMatrix Right, IReadOnlyList<BigInteger> InvariantFactors, int Rank)
{
    /// <summary>Cokernel Z^m / A Z^n = Z^(m - r) + sum Z/d_i Z: free rank and the nontrivial invariant factors.</summary>
    public (int FreeRank, IReadOnlyList<BigInteger> Torsion) Cokernel => (D.Rows - Rank, InvariantFactors.Where(d => !d.IsOne).ToArray());
}

/// <summary>
/// Q15.1 Hermite and Smith normal forms with unimodular transforms over arbitrary-size integers. Algorithm: elimination
/// with extended-gcd 2x2 unimodular row (and column) operations in the Kannan-Bachem style, reducing above each pivot as
/// it is created. The modular-determinant method of Domich-Kannan-Trotter is not implemented, and results record that.
/// Every result is verified exactly (U A = H, U A V = D, |det U| = |det V| = 1 through Group O) before it is returned;
/// a failed verification throws (release-blocking).
/// </summary>
public static class NormalForms
{
    private const string HnfAlgorithm = "Euclidean column elimination (rounded quotients), reduction above pivots; modular DKT not used";

    /// <summary>Row-style HNF on raw rows: returns (H, U, pivot columns) with U A = H.</summary>
    internal static (BigInteger[][] H, BigInteger[][] U, List<int> Pivots) RowHermite(BigInteger[][] a, int columns)
    {
        int m = a.Length;
        var h = IntegerMatrix.Clone(a);
        var u = IntegerMatrix.Identity(m);
        var pivots = new List<int>();
        int row = 0;
        for (int col = 0; col < columns && row < m; col++)
        {
            // Euclidean elimination in this column: move the smallest nonzero entry to the pivot row, subtract rounded
            // quotients of it from the other rows, repeat until one nonzero entry remains. The multipliers are quotients,
            // which keeps entry growth far below repeated extended-gcd combinations.
            while (true)
            {
                int best = -1;
                for (int i = row; i < m; i++)
                {
                    if (!h[i][col].IsZero && (best < 0 || BigInteger.Abs(h[i][col]) < BigInteger.Abs(h[best][col])))
                    {
                        best = i;
                    }
                }

                if (best < 0)
                {
                    break;
                }

                if (best != row)
                {
                    (h[row], h[best]) = (h[best], h[row]);
                    (u[row], u[best]) = (u[best], u[row]);
                }

                BigInteger p = h[row][col];
                bool others = false;
                for (int i = row + 1; i < m; i++)
                {
                    BigInteger b = h[i][col];
                    if (b.IsZero)
                    {
                        continue;
                    }

                    BigInteger q = IntegerMatrix.RoundDiv(b, p);
                    IntegerMatrix.AddMultiple(h, i, row, -q);
                    IntegerMatrix.AddMultiple(u, i, row, -q);
                    others |= !h[i][col].IsZero;
                }

                if (!others)
                {
                    break;
                }
            }

            BigInteger pivot = h[row][col];
            if (pivot.IsZero)
            {
                continue;
            }

            if (pivot.Sign < 0)
            {
                IntegerMatrix.NegateRow(h, row);
                IntegerMatrix.NegateRow(u, row);
                pivot = -pivot;
            }

            for (int k = 0; k < row; k++)
            {
                BigInteger q = IntegerMatrix.FloorDiv(h[k][col], pivot);
                IntegerMatrix.AddMultiple(h, k, row, -q);
                IntegerMatrix.AddMultiple(u, k, row, -q);
            }

            pivots.Add(col);
            row++;
        }

        return (h, u, pivots);
    }

    /// <summary>Hermite normal form with transform, in the requested convention.</summary>
    public static ResearchResult<HermiteResult> Hermite(ExactMatrix a, HermiteConvention convention = HermiteConvention.Row)
    {
        ArgumentNullException.ThrowIfNull(a);
        if (a.Rows > IntegerMatrix.MaximumDimension || a.Columns > IntegerMatrix.MaximumDimension)
        {
            return ResearchResult<HermiteResult>.Limited("Q15.1 HNF: dimension above the manifest limit");
        }

        BigInteger[][] rows = IntegerMatrix.ToRows(a);
        if (convention == HermiteConvention.Row)
        {
            var (h, u, piv) = RowHermite(rows, a.Columns);
            if (!IntegerMatrix.Equal(IntegerMatrix.Multiply(u, rows, a.Columns), h) || !IntegerMatrix.IsUnimodular(u))
            {
                throw new InvalidOperationException("Q15.1 verification failed: U A != H or U not unimodular (release-blocking).");
            }

            return ResearchResult<HermiteResult>.Exact(
                new HermiteResult(IntegerMatrix.FromRows(h, a.Columns), IntegerMatrix.FromRows(u, a.Rows), piv.Count, convention, piv),
                $"Q15.1 row HNF, {HnfAlgorithm}; verified U A = H, |det U| = 1");
        }

        BigInteger[][] t = IntegerMatrix.Transpose(rows, a.Columns);
        var (ht, ut, pivT) = RowHermite(t, a.Rows);
        BigInteger[][] hc = IntegerMatrix.Transpose(ht, a.Rows);
        BigInteger[][] v = IntegerMatrix.Transpose(ut, a.Columns);
        if (!IntegerMatrix.Equal(IntegerMatrix.Multiply(rows, v, a.Columns), hc) || !IntegerMatrix.IsUnimodular(v))
        {
            throw new InvalidOperationException("Q15.1 verification failed: A V != H or V not unimodular (release-blocking).");
        }

        return ResearchResult<HermiteResult>.Exact(
            new HermiteResult(IntegerMatrix.FromRows(hc, a.Columns), IntegerMatrix.FromRows(v, a.Columns), pivT.Count, convention, pivT),
            $"Q15.1 column HNF (transpose of the row form of A^T), {HnfAlgorithm}; verified A V = H, |det V| = 1");
    }

    /// <summary>Smith normal form D = U A V with the divisibility chain d_1 | d_2 | ... | d_r.</summary>
    public static ResearchResult<SmithResult> Smith(ExactMatrix a)
    {
        ArgumentNullException.ThrowIfNull(a);
        if (a.Rows > IntegerMatrix.MaximumDimension || a.Columns > IntegerMatrix.MaximumDimension)
        {
            return ResearchResult<SmithResult>.Limited("Q15.1 SNF: dimension above the manifest limit");
        }

        int m = a.Rows, n = a.Columns;
        BigInteger[][] orig = IntegerMatrix.ToRows(a);
        // SNF by alternating row-HNF (left transform) and column-HNF (right transform, via the transpose) until the
        // matrix is diagonal; each pass uses the Euclidean HNF, which keeps entries small. Then the divisibility chain
        // is enforced on diagonal pairs with the exact 2x2 transforms L diag(a, b) R = diag(g, ab/g).
        var d = IntegerMatrix.Clone(orig);
        var u = IntegerMatrix.Identity(m);
        var vt = IntegerMatrix.Identity(n);   // V^T: column operations on D are row operations on V^T
        for (int pass = 0; ; pass++)
        {
            var (h1, u1, _) = RowHermite(d, n);
            d = h1;
            u = IntegerMatrix.Multiply(u1, u, m);
            if (IsDiagonal(d, m, n))
            {
                break;
            }

            var (h2, w, _) = RowHermite(IntegerMatrix.Transpose(d, n), m);
            d = IntegerMatrix.Transpose(h2, m);
            vt = IntegerMatrix.Multiply(w, vt, n);
            if (IsDiagonal(d, m, n))
            {
                break;
            }

            if (pass > 10_000)
            {
                throw new InvalidOperationException("Q15.1 SNF did not converge (internal error).");
            }
        }

        int r = 0;
        while (r < Math.Min(m, n) && !d[r][r].IsZero)
        {
            r++;
        }

        bool fixedChain = false;
        while (!fixedChain)
        {
            fixedChain = true;
            for (int i = 0; i < r; i++)
            {
                for (int j = i + 1; j < r; j++)
                {
                    BigInteger x = d[i][i], y = d[j][j];
                    if ((y % x).IsZero)
                    {
                        continue;
                    }

                    fixedChain = false;
                    var (g, s, t) = IntegerMatrix.ExtendedGcd(x, y);
                    BigInteger xg = x / g, yg = y / g;
                    // Rows: L = [[s, t], [-y/g, x/g]] on rows i, j of D and U.
                    IntegerMatrix.Combine(d, i, j, s, t, -yg, xg);
                    IntegerMatrix.Combine(u, i, j, s, t, -yg, xg);
                    // Columns: R = [[1, -t y/g], [1, s x/g]] on columns i, j of D; V^T rows get R^T.
                    CombineColumns(d, i, j, BigInteger.One, BigInteger.One, -t * yg, s * xg);
                    IntegerMatrix.Combine(vt, i, j, BigInteger.One, BigInteger.One, -t * yg, s * xg);
                }
            }
        }

        for (int i = 0; i < r; i++)
        {
            if (d[i][i].Sign < 0)
            {
                IntegerMatrix.NegateRow(d, i);
                IntegerMatrix.NegateRow(u, i);
            }
        }

        BigInteger[][] v = IntegerMatrix.Transpose(vt, n);
        bool ok = IntegerMatrix.Equal(IntegerMatrix.Multiply(IntegerMatrix.Multiply(u, orig, n), v, n), d)
                  && IntegerMatrix.IsUnimodular(u) && IntegerMatrix.IsUnimodular(v);
        var factors = Enumerable.Range(0, r).Select(i => d[i][i]).ToArray();
        for (int i = 0; i + 1 < r; i++)
        {
            ok &= (factors[i + 1] % factors[i]).IsZero;
        }

        if (!ok)
        {
            throw new InvalidOperationException("Q15.1 verification failed: U A V != D, a transform is not unimodular, or the chain fails (release-blocking).");
        }

        return ResearchResult<SmithResult>.Exact(
            new SmithResult(IntegerMatrix.FromRows(d, n), IntegerMatrix.FromRows(u, m), IntegerMatrix.FromRows(v, n), factors, r),
            "Q15.1 SNF, alternating Euclidean row/column HNF passes then 2x2 gcd/lcm chain repair; verified U A V = D, both transforms unimodular, chain d_i | d_{i+1}");
    }

    private static bool IsDiagonal(BigInteger[][] d, int m, int n)
    {
        for (int i = 0; i < m; i++)
        {
            for (int j = 0; j < n; j++)
            {
                if (i != j && !d[i][j].IsZero)
                {
                    return false;
                }
            }
        }

        return true;
    }

    private static void SwapColumns(BigInteger[][] m, int a, int b)
    {
        if (a == b)
        {
            return;
        }

        foreach (BigInteger[] row in m)
        {
            (row[a], row[b]) = (row[b], row[a]);
        }
    }

    private static void CombineColumns(BigInteger[][] m, int i, int j, BigInteger s, BigInteger t, BigInteger u, BigInteger v)
    {
        foreach (BigInteger[] row in m)
        {
            BigInteger x = row[i], y = row[j];
            row[i] = (s * x) + (t * y);
            row[j] = (u * x) + (v * y);
        }
    }
}
