using System.Collections.Immutable;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.PolynomialOptimization;

/// <summary>Small dense floating-point kernels for this area: a symmetric eigensolver, least squares and a penalty-based local minimizer.</summary>
internal static class NumericKernels
{
    /// <summary>The largest generator violation a local-search point may have and still count as numerically feasible.</summary>
    public const double FeasibilityTolerance = 1e-8;

    /// <summary>Eigenvalues (descending) and eigenvectors (columns) of a symmetric matrix by cyclic Jacobi rotations.</summary>
    public static (double[] Values, double[,] Vectors) SymmetricEigen(double[,] matrix)
    {
        var n = matrix.GetLength(0);
        var a = new double[n, n];
        var v = new double[n, n];
        for (var i = 0; i < n; i++)
        {
            v[i, i] = 1;
            for (var j = 0; j < n; j++) a[i, j] = 0.5 * (matrix[i, j] + matrix[j, i]);
        }
        var scale = 0.0;
        for (var i = 0; i < n; i++) for (var j = 0; j < n; j++) scale += a[i, j] * a[i, j];
        scale = Math.Max(Math.Sqrt(scale), 1e-300);
        for (var sweep = 0; sweep < 100; sweep++)
        {
            var off = 0.0;
            for (var p = 0; p < n; p++) for (var q = p + 1; q < n; q++) off += a[p, q] * a[p, q];
            if (Math.Sqrt(off) <= 1e-16 * scale) break;
            for (var p = 0; p < n; p++)
                for (var q = p + 1; q < n; q++)
                {
                    if (Math.Abs(a[p, q]) < 1e-300) continue;
                    var theta = (a[q, q] - a[p, p]) / (2 * a[p, q]);
                    var t = (theta >= 0 ? 1 : -1) / (Math.Abs(theta) + Math.Sqrt(theta * theta + 1));
                    var c = 1 / Math.Sqrt(t * t + 1);
                    var s = t * c;
                    for (var k = 0; k < n; k++) { var (x, y) = (a[k, p], a[k, q]); a[k, p] = c * x - s * y; a[k, q] = s * x + c * y; }
                    for (var k = 0; k < n; k++) { var (x, y) = (a[p, k], a[q, k]); a[p, k] = c * x - s * y; a[q, k] = s * x + c * y; }
                    for (var k = 0; k < n; k++) { var (x, y) = (v[k, p], v[k, q]); v[k, p] = c * x - s * y; v[k, q] = s * x + c * y; }
                }
        }
        var order = Enumerable.Range(0, n).OrderByDescending(i => a[i, i]).ToArray();
        var values = order.Select(i => a[i, i]).ToArray();
        var vectors = new double[n, n];
        for (var c = 0; c < n; c++) for (var r = 0; r < n; r++) vectors[r, c] = v[r, order[c]];
        return (values, vectors);
    }

    /// <summary>The least-squares solution of A x ≈ b by the normal equations with a small ridge; adequate for the few well-conditioned refits here.</summary>
    public static double[] LeastSquares(double[,] a, double[] b)
    {
        var m = a.GetLength(0);
        var n = a.GetLength(1);
        var ata = new double[n, n];
        var atb = new double[n];
        for (var i = 0; i < n; i++)
        {
            for (var j = 0; j < n; j++) { var s = 0.0; for (var k = 0; k < m; k++) s += a[k, i] * a[k, j]; ata[i, j] = s; }
            var t = 0.0;
            for (var k = 0; k < m; k++) t += a[k, i] * b[k];
            atb[i] = t;
        }
        return Solve(ata, atb) ?? new double[n];
    }

    /// <summary>Gaussian elimination with partial pivoting; null when singular.</summary>
    public static double[]? Solve(double[,] matrix, double[] rhs)
    {
        var n = rhs.Length;
        var a = (double[,])matrix.Clone();
        var b = (double[])rhs.Clone();
        for (var c = 0; c < n; c++)
        {
            var p = c;
            for (var r = c + 1; r < n; r++) if (Math.Abs(a[r, c]) > Math.Abs(a[p, c])) p = r;
            if (Math.Abs(a[p, c]) < 1e-14) return null;
            if (p != c)
            {
                for (var j = 0; j < n; j++) (a[c, j], a[p, j]) = (a[p, j], a[c, j]);
                (b[c], b[p]) = (b[p], b[c]);
            }
            for (var r = c + 1; r < n; r++)
            {
                var f = a[r, c] / a[c, c];
                if (f == 0) continue;
                for (var j = c; j < n; j++) a[r, j] -= f * a[c, j];
                b[r] -= f * b[c];
            }
        }
        var x = new double[n];
        for (var i = n - 1; i >= 0; i--)
        {
            var s = b[i];
            for (var j = i + 1; j < n; j++) s -= a[i, j] * x[j];
            x[i] = s / a[i, i];
        }
        return x;
    }

    /// <summary>The inverse of a square matrix by Gauss–Jordan with partial pivoting; null when singular.</summary>
    public static double[,]? Inverse(double[,] matrix)
    {
        var n = matrix.GetLength(0);
        var inv = new double[n, n];
        for (var c = 0; c < n; c++)
        {
            var e = new double[n];
            e[c] = 1;
            var x = Solve(matrix, e);
            if (x is null) return null;
            for (var r = 0; r < n; r++) inv[r, c] = x[r];
        }
        return inv;
    }

    /// <summary>
    /// A deterministic multistart local search for min f on K: each start runs Nelder–Mead on f plus a quadratic penalty for violated generators, with
    /// the penalty raised between rounds. Only points that pass the float membership test are returned. This is a heuristic upper value, never a bound.
    /// </summary>
    public static (double Value, double[] Point)? LocalMinimum(ExactPolynomial f, SemialgebraicSet set, double radius, int starts, int seed, IEnumerable<double[]>? seeds = null)
    {
        var n = set.Variables;
        var random = new Random(seed);
        var g = set.Inequalities;
        var h = set.Equations;
        (double, double[])? best = null;
        var initial = (seeds ?? []).Select(static s => (double[])s.Clone()).ToList();
        for (var s = 0; s < starts; s++) initial.Add([.. Enumerable.Range(0, n).Select(_ => radius * (2 * random.NextDouble() - 1))]);
        foreach (var start in initial)
        {
            var x = start;
            foreach (var weight in new[] { 1e2, 1e4, 1e6, 1e8, 1e10, 1e12 })
            {
                double Penalized(double[] p)
                {
                    var v = f.Evaluate(p);
                    foreach (var gi in g) { var gv = gi.Evaluate(p); if (gv < 0) v += weight * gv * gv; }
                    foreach (var hi in h) { var hv = hi.Evaluate(p); v += weight * hv * hv; }
                    return v;
                }
                x = NelderMead(Penalized, x, Math.Max(1e-3, 0.1 * radius), 4000);
            }
            if (g.Any(gi => gi.Evaluate(x) < -FeasibilityTolerance) || h.Any(hi => Math.Abs(hi.Evaluate(x)) > FeasibilityTolerance)) continue;
            var value = f.Evaluate(x);
            if (best is null || value < best.Value.Item1) best = (value, x);
        }
        return best;
    }

    private static double[] NelderMead(Func<double[], double> f, double[] start, double step, int iterations)
    {
        var n = start.Length;
        if (n == 0) return start;
        var simplex = new double[n + 1][];
        var values = new double[n + 1];
        simplex[0] = (double[])start.Clone();
        for (var i = 0; i < n; i++)
        {
            simplex[i + 1] = (double[])start.Clone();
            simplex[i + 1][i] += step;
        }
        for (var i = 0; i <= n; i++) values[i] = f(simplex[i]);
        for (var iter = 0; iter < iterations; iter++)
        {
            var order = Enumerable.Range(0, n + 1).OrderBy(i => values[i]).ToArray();
            simplex = [.. order.Select(i => simplex[i])];
            values = [.. order.Select(i => values[i])];
            var spread = 0.0;
            for (var i = 1; i <= n; i++) for (var j = 0; j < n; j++) spread = Math.Max(spread, Math.Abs(simplex[i][j] - simplex[0][j]));
            if (spread < 1e-13 && Math.Abs(values[n] - values[0]) < 1e-15) break;
            var centroid = new double[n];
            for (var i = 0; i < n; i++) for (var j = 0; j < n; j++) centroid[j] += simplex[i][j] / n;
            double[] Along(double t) => [.. Enumerable.Range(0, n).Select(j => centroid[j] + t * (simplex[n][j] - centroid[j]))];
            var reflected = Along(-1);
            var fr = f(reflected);
            if (fr < values[0])
            {
                var expanded = Along(-2);
                var fe = f(expanded);
                (simplex[n], values[n]) = fe < fr ? (expanded, fe) : (reflected, fr);
            }
            else if (fr < values[n - 1]) (simplex[n], values[n]) = (reflected, fr);
            else
            {
                var contracted = fr < values[n] ? Along(-0.5) : Along(0.5);
                var fc = f(contracted);
                if (fc < Math.Min(fr, values[n])) (simplex[n], values[n]) = (contracted, fc);
                else
                    for (var i = 1; i <= n; i++)
                    {
                        for (var j = 0; j < n; j++) simplex[i][j] = simplex[0][j] + 0.5 * (simplex[i][j] - simplex[0][j]);
                        values[i] = f(simplex[i]);
                    }
            }
        }
        var bestIndex = Array.IndexOf(values, values.Min());
        return simplex[bestIndex];
    }

    public static ImmutableArray<double> ToDoubles(IEnumerable<Rational> values) => [.. values.Select(static v => v.ToDouble())];
}
