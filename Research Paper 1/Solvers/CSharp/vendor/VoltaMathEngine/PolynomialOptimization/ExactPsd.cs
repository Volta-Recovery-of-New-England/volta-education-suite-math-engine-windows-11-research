using System.Collections.Immutable;

using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.PolynomialOptimization;

/// <summary>The verdict of an exact LDLᵀ test of a symmetric rational matrix.</summary>
public enum PsdVerdict { PositiveDefinite, PositiveSemidefinite, NotPositiveSemidefinite }

/// <summary>
/// The pivots of an exact symmetric elimination with the result. <see cref="FailedAt"/> is the step at which a negative pivot, or a zero pivot with a
/// nonzero entry in its column, showed that the matrix is not positive semidefinite (−1 when it did not fail).
/// </summary>
public sealed record LdlResult(PsdVerdict Verdict, ImmutableArray<Rational> Pivots, int FailedAt, int Rank)
{
    public Rational? MinimumPivot => Pivots.IsEmpty ? null : Pivots.Min();
}

/// <summary>Exact positive (semi)definiteness of symmetric rational matrices by LDLᵀ without pivoting.</summary>
public static class ExactPsd
{
    /// <summary>
    /// Runs Gaussian elimination on the symmetric matrix in its given order. A negative pivot proves the matrix indefinite. A zero pivot is allowed
    /// only when the rest of its column is zero, because a positive semidefinite matrix with a zero diagonal entry has that whole row and column zero;
    /// otherwise the 2×2 minor with that entry is negative. All pivots positive means positive definite.
    /// </summary>
    public static LdlResult Ldl(Rational[,] matrix)
    {
        var n = matrix.GetLength(0);
        if (matrix.GetLength(1) != n) throw new ArgumentException("the matrix is not square");
        for (var i = 0; i < n; i++)
            for (var j = i + 1; j < n; j++)
                if (matrix[i, j] != matrix[j, i]) throw new ArgumentException("the matrix is not symmetric");
        var a = (Rational[,])matrix.Clone();
        var pivots = ImmutableArray.CreateBuilder<Rational>(n);
        var zero = false;
        var rank = 0;
        for (var k = 0; k < n; k++)
        {
            var p = a[k, k];
            if (p < Rational.Zero) return new(PsdVerdict.NotPositiveSemidefinite, pivots.ToImmutable(), k, rank);
            if (p == Rational.Zero)
            {
                for (var i = k + 1; i < n; i++)
                    if (a[i, k] != Rational.Zero) return new(PsdVerdict.NotPositiveSemidefinite, pivots.ToImmutable(), k, rank);
                pivots.Add(p);
                zero = true;
                continue;
            }
            pivots.Add(p);
            rank++;
            for (var i = k + 1; i < n; i++)
            {
                if (a[i, k] == Rational.Zero) continue;
                var factor = a[i, k] / p;
                for (var j = k + 1; j <= i; j++)
                {
                    if (a[k, j] == Rational.Zero) continue;
                    a[i, j] -= factor * a[k, j];
                    a[j, i] = a[i, j];
                }
            }
        }
        return new(zero ? PsdVerdict.PositiveSemidefinite : PsdVerdict.PositiveDefinite, pivots.ToImmutable(), -1, rank);
    }

    /// <summary>The exact rank of a rational matrix.</summary>
    public static int Rank(Rational[,] matrix)
    {
        var rows = matrix.GetLength(0);
        var cols = matrix.GetLength(1);
        var a = (Rational[,])matrix.Clone();
        var rank = 0;
        for (var c = 0; c < cols && rank < rows; c++)
        {
            var pivot = -1;
            for (var r = rank; r < rows; r++) if (a[r, c] != Rational.Zero) { pivot = r; break; }
            if (pivot < 0) continue;
            for (var j = 0; j < cols; j++) (a[rank, j], a[pivot, j]) = (a[pivot, j], a[rank, j]);
            for (var r = rank + 1; r < rows; r++)
            {
                if (a[r, c] == Rational.Zero) continue;
                var f = a[r, c] / a[rank, c];
                for (var j = c; j < cols; j++) a[r, j] -= f * a[rank, j];
            }
            rank++;
        }
        return rank;
    }

    /// <summary>The exact determinant of a square rational matrix.</summary>
    public static Rational Determinant(Rational[,] matrix)
    {
        var n = matrix.GetLength(0);
        var a = (Rational[,])matrix.Clone();
        var det = Rational.One;
        for (var c = 0; c < n; c++)
        {
            var pivot = -1;
            for (var r = c; r < n; r++) if (a[r, c] != Rational.Zero) { pivot = r; break; }
            if (pivot < 0) return Rational.Zero;
            if (pivot != c)
            {
                for (var j = 0; j < n; j++) (a[c, j], a[pivot, j]) = (a[pivot, j], a[c, j]);
                det = -det;
            }
            det *= a[c, c];
            for (var r = c + 1; r < n; r++)
            {
                if (a[r, c] == Rational.Zero) continue;
                var f = a[r, c] / a[c, c];
                for (var j = c; j < n; j++) a[r, j] -= f * a[c, j];
            }
        }
        return det;
    }

    /// <summary>
    /// Solves the square system exactly; null when it is singular. Used for the restricted KKT systems of copositivity and for multipliers.
    /// </summary>
    public static Rational[]? Solve(Rational[,] matrix, Rational[] rhs)
    {
        var n = matrix.GetLength(0);
        var a = new Rational[n, n + 1];
        for (var i = 0; i < n; i++)
        {
            for (var j = 0; j < n; j++) a[i, j] = matrix[i, j];
            a[i, n] = rhs[i];
        }
        for (var c = 0; c < n; c++)
        {
            var pivot = -1;
            for (var r = c; r < n; r++) if (a[r, c] != Rational.Zero) { pivot = r; break; }
            if (pivot < 0) return null;
            for (var j = 0; j <= n; j++) (a[c, j], a[pivot, j]) = (a[pivot, j], a[c, j]);
            for (var r = 0; r < n; r++)
            {
                if (r == c || a[r, c] == Rational.Zero) continue;
                var f = a[r, c] / a[c, c];
                for (var j = c; j <= n; j++) a[r, j] -= f * a[c, j];
            }
        }
        var x = new Rational[n];
        for (var i = 0; i < n; i++) x[i] = a[i, n] / a[i, i];
        return x;
    }
}
