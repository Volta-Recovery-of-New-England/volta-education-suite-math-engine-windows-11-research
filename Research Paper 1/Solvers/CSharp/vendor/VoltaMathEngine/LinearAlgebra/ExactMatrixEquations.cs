using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.LinearAlgebra;

/// <summary>
/// Exact solutions of the linear matrix equations AX + XB = C (Sylvester) and AᵀP + PA = −Q (continuous Lyapunov) over the rationals. The equation is
/// vectorized column by column into (I ⊗ A + Bᵀ ⊗ I) vec X = vec C and solved by exact elimination. The solution is unique exactly when no eigenvalue
/// of A and eigenvalue of −B coincide, that is when λᵢ(A) + μⱼ(B) ≠ 0 for every pair; otherwise the answer is a refusal that says so, never a
/// least-squares or rounded substitute. Every returned solution has been substituted back with a zero residual.
/// </summary>
internal static class ExactMatrixEquations
{
    /// <summary>The largest number of unknowns (rows of X times columns of X) the vectorized system is formed for.</summary>
    internal const int KroneckerDimensionLimit = 256;

    internal const string SylvesterMethod = "exact Sylvester solve by Kronecker vectorization";
    internal const string LyapunovMethod = "exact continuous Lyapunov solve by Kronecker vectorization";

    /// <summary>The unique X with AX + XB = C, where A is n × n, B is m × m and C is n × m.</summary>
    internal static LinearOutcome<ExactMatrix> Sylvester(ExactMatrix a, ExactMatrix b, ExactMatrix c) => Solve(a, b, c, SylvesterMethod);

    /// <summary>The unique P with AᵀP + PA = −Q. For a symmetric Q the unique P is symmetric, since Pᵀ solves the same equation.</summary>
    internal static LinearOutcome<ExactMatrix> ContinuousLyapunov(ExactMatrix a, ExactMatrix q)
    {
        ArgumentNullException.ThrowIfNull(a);
        ArgumentNullException.ThrowIfNull(q);
        if (!a.IsSquare) return LinearOutcome<ExactMatrix>.Fail(LinearStatus.NotSquare, LyapunovMethod, "A must be square.");
        if (q.Rows != a.Rows || q.Columns != a.Columns)
            return LinearOutcome<ExactMatrix>.Fail(LinearStatus.DimensionMismatch, LyapunovMethod, $"Q must be {a.Rows} x {a.Rows} to match A.");
        return Solve(a.Transpose(), a, new Rational(-1, 1) * q, LyapunovMethod);
    }

    private static LinearOutcome<ExactMatrix> Solve(ExactMatrix a, ExactMatrix b, ExactMatrix c, string method)
    {
        ArgumentNullException.ThrowIfNull(a);
        ArgumentNullException.ThrowIfNull(b);
        ArgumentNullException.ThrowIfNull(c);
        if (!a.IsSquare || !b.IsSquare) return LinearOutcome<ExactMatrix>.Fail(LinearStatus.NotSquare, method, "The coefficient matrices must be square.");
        var (n, m) = (a.Rows, b.Rows);
        if (c.Rows != n || c.Columns != m)
            return LinearOutcome<ExactMatrix>.Fail(LinearStatus.DimensionMismatch, method, $"The right-hand side must be {n} x {m}.");
        var size = (long)n * m;
        if (size > KroneckerDimensionLimit)
            return LinearOutcome<ExactMatrix>.Fail(LinearStatus.ResourceLimit, method,
                $"The vectorized system has {size} unknowns; the exact matrix-equation solver forms it for at most {KroneckerDimensionLimit}.");

        // Unknown index of X[i, j] in column-major order is i + j·n. Row (i, j) of the system is (AX)[i, j] + (XB)[i, j] = C[i, j].
        var k = (int)size;
        var entries = new Rational[k * k];
        Array.Fill(entries, Rational.Zero);
        var rhs = new Rational[k];
        for (var j = 0; j < m; j++)
            for (var i = 0; i < n; i++)
            {
                var row = i + j * n;
                rhs[row] = c[i, j];
                for (var t = 0; t < n; t++) entries[row * k + (t + j * n)] += a[i, t];
                for (var t = 0; t < m; t++) entries[row * k + (i + t * n)] += b[t, j];
            }
        var solution = new ExactMatrix(k, k, entries).Solve(rhs);
        switch (solution.Kind)
        {
            case SolutionKind.Parameterized:
                return LinearOutcome<ExactMatrix>.Fail(LinearStatus.Singular, method,
                    "The equation has no unique solution: some eigenvalue λ of the first coefficient and μ of the second satisfy λ + μ = 0. " +
                    $"The system is consistent with a {solution.FreeBasis.Length}-dimensional family of solutions.");
            case SolutionKind.Inconsistent:
                return LinearOutcome<ExactMatrix>.Fail(LinearStatus.Singular, method,
                    "The equation has no unique solution: some eigenvalue λ of the first coefficient and μ of the second satisfy λ + μ = 0, " +
                    "and for this right-hand side the equation has no solution at all.");
        }
        var x = new ExactMatrix(n, m, Enumerable.Range(0, n * m).Select(index => solution.Particular[index / m + index % m * n]));
        var residual = a * x + x * b - c;
        for (var i = 0; i < n; i++)
            for (var j = 0; j < m; j++)
                if (residual[i, j] != Rational.Zero)
                    throw new InvalidOperationException("The exact matrix-equation solution failed its own substitution check.");
        return LinearOutcome<ExactMatrix>.Ok(x, method, LinearExactness.Exact);
    }
}
