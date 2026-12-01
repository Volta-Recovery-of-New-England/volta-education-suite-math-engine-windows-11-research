using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.LinearAlgebra;

/// <summary>
/// Closed-form results for the decomposition operations when every matrix entry is rational: LU, the pseudo-inverse and least squares stay
/// rational, and the Cholesky factor carries a square root only where a pivot is not a perfect square. Each returns null when the exact form
/// is not available, and the numerical path answers instead.
/// </summary>
internal static class ExactDecompositions
{
    private static ExpressionNode Matrix(Rational[][] rows)
        => new MatrixExpression(rows.Length, rows.Length == 0 ? 0 : rows[0].Length, [.. rows.SelectMany(static r => r.Select(static v => Ex.Rat(v)))]);

    private static Rational Abs(Rational v) => v < Rational.Zero ? -v : v;

    /// <summary>PA = LU with the largest entry in the column as the pivot, matching the numerical routine. Null for a singular matrix.</summary>
    internal static ExpressionNode? Lu(ExactMatrix a, string factor)
    {
        if (!a.IsSquare || a.Rows == 0) return null;
        var n = a.Rows;
        var u = a.ToArrays();
        var l = new Rational[n][];
        for (var i = 0; i < n; i++) l[i] = Enumerable.Repeat(Rational.Zero, n).ToArray();
        var perm = Enumerable.Range(0, n).ToArray();
        for (var k = 0; k < n; k++)
        {
            var pivot = k;
            for (var r = k + 1; r < n; r++) if (Abs(u[r][k]) > Abs(u[pivot][k])) pivot = r;
            if (u[pivot][k] == Rational.Zero) return null;
            if (pivot != k) { (u[k], u[pivot]) = (u[pivot], u[k]); (l[k], l[pivot]) = (l[pivot], l[k]); (perm[k], perm[pivot]) = (perm[pivot], perm[k]); }
            for (var r = k + 1; r < n; r++)
            {
                var multiplier = u[r][k] / u[k][k];
                l[r][k] = multiplier;
                for (var c = k; c < n; c++) u[r][c] -= multiplier * u[k][c];
            }
        }
        for (var i = 0; i < n; i++) l[i][i] = Rational.One;
        return factor switch
        {
            "L" => Matrix(l),
            "U" => Matrix(u),
            _ => Matrix(Enumerable.Range(0, n).Select(i => Enumerable.Range(0, n).Select(j => perm[i] == j ? Rational.One : Rational.Zero).ToArray()).ToArray())
        };
    }

    /// <summary>The Moore-Penrose inverse from a full-rank factorization A = C F, so that pinv(A) = Fᵀ (F Fᵀ)⁻¹ (Cᵀ C)⁻¹ Cᵀ.</summary>
    internal static ExactMatrix? PseudoInverse(ExactMatrix a)
    {
        if (a.Rows == 0 || a.Columns == 0) return null;
        var reduction = a.ReducedRowEchelon();
        var rank = reduction.Rank;
        if (rank == 0) return ExactMatrix.Zero(a.Columns, a.Rows);
        var c = new ExactMatrix(a.Rows, rank, Enumerable.Range(0, a.Rows).SelectMany(i => reduction.PivotColumns.Select(j => a[i, j])));
        var f = new ExactMatrix(rank, a.Columns, Enumerable.Range(0, rank).SelectMany(i => Enumerable.Range(0, a.Columns).Select(j => reduction.Matrix[i, j])));
        var left = (c.Transpose() * c).Inverse();
        var right = (f * f.Transpose()).Inverse();
        if (!left.IsOk || !right.IsOk) return null;
        return f.Transpose() * right.Value! * left.Value! * c.Transpose();
    }

    internal static ExpressionNode? LeastSquares(ExactMatrix a, Rational[] b)
    {
        if (b.Length != a.Rows || PseudoInverse(a) is not { } pinv) return null;
        var x = pinv * new ExactMatrix(b.Length, 1, b);
        return Ex.Fn("vector", Enumerable.Range(0, x.Rows).Select(i => Ex.Rat(x[i, 0])).ToArray());
    }

    /// <summary>A = M D Mᵀ with M unit lower triangular and D diagonal. Null unless A is symmetric positive definite.</summary>
    internal static (ExactMatrix M, Rational[] D)? Ldl(ExactMatrix a)
    {
        if (!a.IsSquare || a.Rows == 0 || !a.IsSymmetric()) return null;
        var n = a.Rows;
        var m = new Rational[n][];
        var d = new Rational[n];
        for (var i = 0; i < n; i++) { m[i] = new Rational[n]; Array.Fill(m[i], Rational.Zero); }
        for (var j = 0; j < n; j++)
        {
            var dj = a[j, j];
            for (var k = 0; k < j; k++) dj -= m[j][k] * m[j][k] * d[k];
            if (dj <= Rational.Zero) return null;
            d[j] = dj;
            m[j][j] = Rational.One;
            for (var i = j + 1; i < n; i++)
            {
                var s = a[i, j];
                for (var k = 0; k < j; k++) s -= m[i][k] * m[j][k] * d[k];
                m[i][j] = s / dj;
            }
        }
        return (ExactMatrix.FromRows(m), d);
    }

    /// <summary>L of A = L Lᵀ: column j of M from the rational factorization is scaled by the square root of D[j].</summary>
    internal static ExpressionNode? Cholesky(ExactMatrix a)
    {
        if (Ldl(a) is not var (factor, d)) return null;
        var n = a.Rows;
        var entries = new ExpressionNode[n * n];
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
            {
                var coefficient = factor[i, j];
                if (j > i || coefficient == Rational.Zero) { entries[i * n + j] = Ex.Int(0); continue; }
                var root = ExactSurdSpectrum.SquareRoot(d[j]);
                entries[i * n + j] = coefficient == Rational.One ? root
                    : Ex.TryRational(root, out var rootValue) ? Ex.Rat(coefficient * rootValue)
                    : Ex.Mul(Ex.Rat(coefficient), root);
            }
        return new MatrixExpression(n, n, entries);
    }
}
