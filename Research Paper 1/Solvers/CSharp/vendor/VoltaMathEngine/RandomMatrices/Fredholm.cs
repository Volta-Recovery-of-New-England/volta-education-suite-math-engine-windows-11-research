using VoltaMathEngine.FunctionSpaces;
using VoltaMathEngine.PolynomialOptimization;

namespace VoltaMathEngine.RandomMatrices;

/// <summary>
/// Fredholm determinants det(I − K) on an interval by Bornemann's method: the m-point Gauss–Legendre rule turns K into the matrix
/// A = (√wᵢ K(xᵢ, xⱼ) √wⱼ), and det(I − A) converges to the Fredholm determinant exponentially fast in m when K is analytic near the interval.
/// For a symmetric kernel A is symmetric, and one eigendecomposition gives the determinant Π(1 − μ), the trace Σμ, the second moment Σμ² and the positivity check.
/// The node count doubles from 10 until two levels agree; the last difference is reported as the error estimate.
/// </summary>
internal static class Fredholm
{
    internal const int StartNodes = 10;
    internal const int MaximumNodes = 200;

    /// <summary>Below this the determinant is mostly rounding in the eigenvalues closest to 1.</summary>
    internal const double CancellationFloor = 1e-10;

    internal sealed record Level(int Nodes, double Determinant, double[]? Eigenvalues);

    internal sealed record Result(
        double Determinant,
        int Nodes,
        double ErrorEstimate,
        bool Converged,
        bool Symmetric,
        double[]? Eigenvalues,
        double? AlgebraicRate,
        IReadOnlyList<Level> Levels)
    {
        internal double Trace => Eigenvalues?.Sum() ?? double.NaN;
        internal double TraceOfSquare => Eigenvalues?.Sum(m => m * m) ?? double.NaN;
    }

    /// <summary>The matrix A of the m-point rule, or a refusal when the kernel has no finite value at a node.</summary>
    internal static double[,] Matrix(Func<double, double, double> kernel, double a, double b, int m)
    {
        var (x, w) = IntegralSupport.GaussLegendre(m, a, b);
        var root = w.Select(Math.Sqrt).ToArray();
        var matrix = new double[m, m];
        for (var i = 0; i < m; i++)
        {
            var diagonal = kernel(x[i], x[i]);
            if (!double.IsFinite(diagonal))
                throw new RandomMatrixRefusal(RandomMatrixCodes.DiagonalMissing, $"The kernel has no finite value on the diagonal at x = {x[i]:G6}; give a kernel defined at x = y, or its limit there.");
            for (var j = 0; j < m; j++)
            {
                var v = i == j ? diagonal : kernel(x[i], x[j]);
                if (!double.IsFinite(v)) throw new RandomMatrixRefusal(RandomMatrixCodes.InvalidArgument, $"The kernel is not finite at ({x[i]:G6}, {x[j]:G6}).");
                matrix[i, j] = root[i] * v * root[j];
            }
        }
        return matrix;
    }

    internal static bool IsSymmetric(double[,] a)
    {
        var n = a.GetLength(0);
        var scale = 0.0;
        for (var i = 0; i < n; i++) for (var j = 0; j < n; j++) scale = Math.Max(scale, Math.Abs(a[i, j]));
        for (var i = 0; i < n; i++)
            for (var j = i + 1; j < n; j++)
                if (Math.Abs(a[i, j] - a[j, i]) > 1e-13 * Math.Max(scale, 1e-300)) return false;
        return true;
    }

    /// <summary>det(I − A) for one level: by eigenvalues when A is symmetric, by LU with partial pivoting otherwise.</summary>
    internal static Level Evaluate(double[,] a)
    {
        var n = a.GetLength(0);
        if (IsSymmetric(a))
        {
            var mu = NumericKernels.SymmetricEigen(a).Values;
            var det = 1.0;
            foreach (var v in mu) det *= 1 - v;
            return new Level(n, det, mu);
        }
        var m = new double[n, n];
        for (var i = 0; i < n; i++) for (var j = 0; j < n; j++) m[i, j] = (i == j ? 1 : 0) - a[i, j];
        return new Level(n, LuDeterminant(m), null);
    }

    internal static double LuDeterminant(double[,] m)
    {
        var n = m.GetLength(0);
        var det = 1.0;
        for (var k = 0; k < n; k++)
        {
            var pivot = k;
            for (var i = k + 1; i < n; i++) if (Math.Abs(m[i, k]) > Math.Abs(m[pivot, k])) pivot = i;
            if (m[pivot, k] == 0) return 0;
            if (pivot != k)
            {
                for (var j = 0; j < n; j++) (m[k, j], m[pivot, j]) = (m[pivot, j], m[k, j]);
                det = -det;
            }
            det *= m[k, k];
            for (var i = k + 1; i < n; i++)
            {
                var f = m[i, k] / m[k, k];
                if (f == 0) continue;
                for (var j = k; j < n; j++) m[i, j] -= f * m[k, j];
            }
        }
        return det;
    }

    /// <summary>
    /// Doubles the node count from <paramref name="start"/> until two successive determinants differ by at most the tolerance (absolute, and relative
    /// to the determinant when it is above 1), or the cap is reached. When the cap is reached and the last differences fall by a steady factor 2^p per
    /// doubling, the convergence is algebraic of order p and the rate is returned.
    /// </summary>
    internal static Result Determinant(Func<double, double, double> kernel, double a, double b, int start = StartNodes, int cap = MaximumNodes, double tolerance = 1e-14)
    {
        if (!(b > a)) throw new RandomMatrixRefusal(RandomMatrixCodes.InvalidArgument, "The interval must have a < b.");
        var levels = new List<Level>();
        var m = Math.Min(start, cap);
        while (true)
        {
            var level = Evaluate(Matrix(kernel, a, b, m));
            levels.Add(level);
            if (levels.Count >= 2)
            {
                var difference = Math.Abs(level.Determinant - levels[^2].Determinant);
                if (difference <= tolerance * Math.Max(1, Math.Abs(level.Determinant)))
                    return new Result(level.Determinant, m, difference, true, level.Eigenvalues is not null, level.Eigenvalues, null, levels);
            }
            if (m >= cap) break;
            m = Math.Min(2 * m, cap);
        }
        var last = levels[^1];
        var error = Math.Abs(last.Determinant - levels[^2].Determinant);
        return new Result(last.Determinant, last.Nodes, error, false, last.Eigenvalues is not null, last.Eigenvalues, AlgebraicRate(levels), levels);
    }

    /// <summary>The order p when the differences between successive levels shrink by a steady factor 2^p (for doubling node counts), else null.</summary>
    internal static double? AlgebraicRate(IReadOnlyList<Level> levels)
    {
        if (levels.Count < 4) return null;
        var d = new List<(double Difference, double Ratio)>();
        for (var i = 1; i < levels.Count; i++)
            d.Add((Math.Abs(levels[i].Determinant - levels[i - 1].Determinant), (double)levels[i].Nodes / levels[i - 1].Nodes));
        // Use the two last full doublings.
        var full = d.Where(x => Math.Abs(x.Ratio - 2) < 1e-12).ToList();
        if (full.Count < 3) return null;
        var (e1, e2, e3) = (full[^3].Difference, full[^2].Difference, full[^1].Difference);
        if (e2 <= 0 || e3 <= 0) return null;
        var p1 = Math.Log2(e1 / e2);
        var p2 = Math.Log2(e2 / e3);
        if (p1 < 0.5 || p2 < 0.5 || p1 > 12 || p2 > 12) return null;
        return Math.Abs(p1 - p2) <= 0.35 * Math.Max(p1, p2) ? p2 : null;
    }
}
