namespace VoltaMathEngine.LinearAlgebra;

/// <summary>Eigenvalues of a symmetric tridiagonal matrix in ascending order, with either every eigenvector (columns) or only their first components.</summary>
public sealed record TridiagonalEigen(double[] Values, double[] FirstComponents, double[][]? Vectors, int Iterations);

/// <summary>
/// The implicit QL algorithm with Wilkinson-type shifts for a symmetric tridiagonal matrix. Tracking only the first row of the eigenvector matrix costs
/// O(n²) in all, which is what Gauss quadrature from a Jacobi matrix needs (the weights are the squared first components); tracking every eigenvector
/// costs O(n³).
/// </summary>
public static class SymmetricTridiagonal
{
    /// <summary>
    /// Diagonal <paramref name="diagonal"/> (length n) and off-diagonal <paramref name="offDiagonal"/> (length n − 1). Returns null when an eigenvalue
    /// needs more than the iteration limit, which does not happen for finite input in practice but is reported rather than ignored.
    /// </summary>
    public static TridiagonalEigen? Solve(IReadOnlyList<double> diagonal, IReadOnlyList<double> offDiagonal, bool vectors = false, int maximumIterationsPerValue = 60)
    {
        ArgumentNullException.ThrowIfNull(diagonal);
        ArgumentNullException.ThrowIfNull(offDiagonal);
        var n = diagonal.Count;
        if (n == 0 || offDiagonal.Count != n - 1) throw new ArgumentException("A symmetric tridiagonal matrix of size n needs n diagonal and n − 1 off-diagonal entries.");
        var d = diagonal.ToArray();
        var e = new double[n];
        for (var i = 0; i < n - 1; i++) e[i] = offDiagonal[i];
        // z holds the rows of the eigenvector matrix that are tracked: all of them, or the first only.
        var rows = vectors ? n : 1;
        var z = new double[rows][];
        for (var r = 0; r < rows; r++) { z[r] = new double[n]; z[r][r] = 1; }
        var total = 0;
        for (var l = 0; l < n; l++)
        {
            var iterations = 0;
            int m;
            do
            {
                for (m = l; m < n - 1; m++)
                {
                    var dd = Math.Abs(d[m]) + Math.Abs(d[m + 1]);
                    if (Math.Abs(e[m]) <= 2.220446049250313e-16 * dd || dd + Math.Abs(e[m]) == dd) break;
                }
                if (m == l) break;
                if (++iterations > maximumIterationsPerValue) return null;
                total++;
                var g = (d[l + 1] - d[l]) / (2 * e[l]);
                var r = Hypot(g, 1);
                g = d[m] - d[l] + e[l] / (g + (g >= 0 ? r : -r));
                double s = 1, c = 1, p = 0;
                var i = m - 1;
                var underflow = false;
                for (; i >= l; i--)
                {
                    var f = s * e[i];
                    var b = c * e[i];
                    r = Hypot(f, g);
                    e[i + 1] = r;
                    if (r == 0)
                    {
                        d[i + 1] -= p;
                        e[m] = 0;
                        underflow = true;
                        break;
                    }
                    s = f / r;
                    c = g / r;
                    g = d[i + 1] - p;
                    r = (d[i] - g) * s + 2 * c * b;
                    p = s * r;
                    d[i + 1] = g + p;
                    g = c * r - b;
                    for (var k = 0; k < rows; k++)
                    {
                        var zk = z[k];
                        f = zk[i + 1];
                        zk[i + 1] = s * zk[i] + c * f;
                        zk[i] = c * zk[i] - s * f;
                    }
                }
                if (underflow) continue;
                d[l] -= p;
                e[l] = g;
                e[m] = 0;
            }
            while (m != l);
        }
        var order = Enumerable.Range(0, n).OrderBy(i => d[i]).ToArray();
        var values = order.Select(i => d[i]).ToArray();
        var first = order.Select(i => z[0][i]).ToArray();
        double[][]? columns = null;
        if (vectors)
        {
            columns = new double[n][];
            for (var k = 0; k < n; k++)
            {
                columns[k] = new double[n];
                for (var r = 0; r < n; r++) columns[k][r] = z[r][order[k]];
            }
        }
        return new(values, first, columns, total);
    }

    private static double Hypot(double x, double y)
    {
        double ax = Math.Abs(x), ay = Math.Abs(y);
        var big = Math.Max(ax, ay);
        if (big == 0) return 0;
        var ratio = Math.Min(ax, ay) / big;
        return big * Math.Sqrt(1 + ratio * ratio);
    }
}
