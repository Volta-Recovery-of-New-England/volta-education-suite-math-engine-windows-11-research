using System.Collections.Immutable;
using System.Numerics;

namespace VoltaMathEngine.LinearAlgebra;

/// <summary>
/// The real Schur form A = Q T Qᵀ of a real square matrix: Q orthogonal and T quasi upper triangular. T is block upper triangular with 1 by 1 blocks (real
/// eigenvalues) and 2 by 2 blocks (a complex conjugate pair) on the diagonal; a 2 by 2 block with real eigenvalues is always reduced to two 1 by 1 blocks.
/// </summary>
public sealed record RealSchurForm(DenseMatrix Q, DenseMatrix T)
{
    /// <summary>The diagonal blocks of T as (start index, size).</summary>
    public ImmutableArray<(int Start, int Size)> Blocks
    {
        get
        {
            var blocks = ImmutableArray.CreateBuilder<(int, int)>();
            for (var i = 0; i < T.Rows;)
            {
                var size = i + 1 < T.Rows && T[i + 1, i] != 0 ? 2 : 1;
                blocks.Add((i, size));
                i += size;
            }
            return blocks.ToImmutable();
        }
    }

    /// <summary>The eigenvalues read from the diagonal blocks, in block order.</summary>
    public Complex[] Eigenvalues()
    {
        var values = new List<Complex>();
        foreach (var (start, size) in Blocks)
        {
            if (size == 1) { values.Add(T[start, start]); continue; }
            var (a, b, c, d) = (T[start, start], T[start, start + 1], T[start + 1, start], T[start + 1, start + 1]);
            var mean = (a + d) / 2;
            var imaginary = Math.Sqrt(Math.Max(-((a - d) / 2 * ((a - d) / 2) + b * c), 0));
            values.Add(new Complex(mean, imaginary));
            values.Add(new Complex(mean, -imaginary));
        }
        return [.. values];
    }
}

public static partial class DenseSpectral
{
    /// <summary>
    /// The real Schur form by Householder reduction to Hessenberg form followed by the Francis implicit double shift QR iteration with bulge chasing, exceptional
    /// shifts at iterations 10 and 20 of a block, and deflation when a subdiagonal entry is within rounding of its neighbours. Every transformation is
    /// applied across the whole matrix and accumulated into Q, so the result is a genuine factorization of the input.
    /// </summary>
    public static LinearOutcome<RealSchurForm> RealSchur(DenseMatrix a)
    {
        var exponent = a.IsSquare ? ScaleExponent(a.ToArrays().SelectMany(static r => r)) : 0;
        if (exponent == 0) return RealSchurCore(a);
        var core = RealSchurCore(Math.ScaleB(1.0, -exponent) * a);
        return core.IsOk ? core with { Value = new RealSchurForm(core.Value!.Q, Math.ScaleB(1.0, exponent) * core.Value.T) } : core;
    }

    private static LinearOutcome<RealSchurForm> RealSchurCore(DenseMatrix a)
    {
        const string method = "real-schur-francis-double-shift";
        if (!a.IsSquare) return LinearOutcome<RealSchurForm>.Fail(LinearStatus.NotSquare, method, "The Schur form needs a square matrix.");
        var n = a.Rows;
        if (n == 0) return LinearOutcome<RealSchurForm>.Fail(LinearStatus.InvalidArgument, method, "The Schur form needs a nonempty matrix.");
        if (n > LinearResourceProfile.Standard.MaximumDimension)
            return LinearOutcome<RealSchurForm>.Fail(LinearStatus.ResourceLimit, method, $"The Schur form supports dimensions up to {LinearResourceProfile.Standard.MaximumDimension}.");
        var h = new double[n, n];
        var q = new double[n, n];
        for (var i = 0; i < n; i++) { q[i, i] = 1; for (var j = 0; j < n; j++) h[i, j] = a[i, j]; }
        var scale = Math.Max(a.FrobeniusNorm(), 1e-300);
        if (!double.IsFinite(scale)) return LinearOutcome<RealSchurForm>.Fail(LinearStatus.InvalidArgument, method, "The matrix has a nonfinite entry.");

        Hessenberg(h, q, n);

        const double eps = 2.220446049250313e-16;
        var hi = n - 1;
        var iterations = 0;
        var total = 0;
        while (hi >= 0)
        {
            var l = hi;
            while (l > 0)
            {
                var local = Math.Abs(h[l - 1, l - 1]) + Math.Abs(h[l, l]);
                if (local == 0) local = scale;
                if (Math.Abs(h[l, l - 1]) <= eps * local) { h[l, l - 1] = 0; break; }
                l--;
            }
            if (l == hi) { hi--; iterations = 0; continue; }
            if (l == hi - 1) { Standardize(h, q, n, hi - 1); hi -= 2; iterations = 0; continue; }
            if (++iterations > 30 || ++total > 30 * n * 4)
                return LinearOutcome<RealSchurForm>.Fail(LinearStatus.NoConvergence, method, "The QR iteration did not converge within its bound.");
            FrancisStep(h, q, n, l, hi, iterations);
        }

        for (var i = 0; i < n; i++) for (var j = 0; j < i - 1; j++) h[i, j] = 0;
        var qm = new DenseMatrix(n, n, Flatten(q, n));
        var tm = new DenseMatrix(n, n, Flatten(h, n));
        var residual = (a - qm * tm * qm.Transpose()).FrobeniusNorm() / scale;
        return LinearOutcome<RealSchurForm>.Ok(new(qm, tm), method, LinearExactness.Numerical, residual);
    }

    private static IEnumerable<double> Flatten(double[,] m, int n)
    {
        for (var i = 0; i < n; i++) for (var j = 0; j < n; j++) yield return m[i, j];
    }

    /// <summary>Applies the reflector I - 2 u uᵀ / (uᵀu) of the vector u on indices start..start+u.Length-1 to rows (from column <c>fromColumn</c> on), columns (rows 0..<c>toRow</c>) and Q.</summary>
    private static void Reflect(double[,] h, double[,] q, int n, int start, double[] u, int fromColumn, int toRow)
    {
        var norm = 0.0;
        foreach (var v in u) norm += v * v;
        if (norm == 0) return;
        var m = u.Length;
        for (var j = fromColumn; j < n; j++)
        {
            var dot = 0.0;
            for (var i = 0; i < m; i++) dot += u[i] * h[start + i, j];
            dot = 2 * dot / norm;
            for (var i = 0; i < m; i++) h[start + i, j] -= dot * u[i];
        }
        for (var r = 0; r <= toRow; r++)
        {
            var dot = 0.0;
            for (var i = 0; i < m; i++) dot += u[i] * h[r, start + i];
            dot = 2 * dot / norm;
            for (var i = 0; i < m; i++) h[r, start + i] -= dot * u[i];
        }
        for (var r = 0; r < n; r++)
        {
            var dot = 0.0;
            for (var i = 0; i < m; i++) dot += u[i] * q[r, start + i];
            dot = 2 * dot / norm;
            for (var i = 0; i < m; i++) q[r, start + i] -= dot * u[i];
        }
    }

    private static double[]? ReflectorFor(double[] x)
    {
        var peak = 0.0;
        foreach (var v in x) peak = Math.Max(peak, Math.Abs(v));
        if (peak == 0 || !double.IsFinite(peak)) return null;
        var scaled = new double[x.Length];
        for (var i = 0; i < x.Length; i++) scaled[i] = x[i] / peak;
        var tail = 0.0;
        for (var i = 1; i < scaled.Length; i++) tail += scaled[i] * scaled[i];
        if (tail == 0) return null;
        var norm = Math.Sqrt(scaled[0] * scaled[0] + tail);
        var u = scaled;
        u[0] += scaled[0] >= 0 ? norm : -norm;
        return u;
    }

    private static void Hessenberg(double[,] h, double[,] q, int n)
    {
        for (var k = 0; k < n - 2; k++)
        {
            var x = new double[n - k - 1];
            for (var i = 0; i < x.Length; i++) x[i] = h[k + 1 + i, k];
            var u = ReflectorFor(x);
            if (u is null) continue;
            Reflect(h, q, n, k + 1, u, k, n - 1);
            for (var i = k + 2; i < n; i++) h[i, k] = 0;
        }
    }

    private static void FrancisStep(double[,] h, double[,] q, int n, int l, int hi, int iteration)
    {
        double s, t;
        if (iteration is 10 or 20)
        {
            var w = Math.Abs(h[hi, hi - 1]) + Math.Abs(h[hi - 1, hi - 2]);
            s = 1.5 * w;
            t = w * w;
        }
        else
        {
            s = h[hi - 1, hi - 1] + h[hi, hi];
            t = h[hi - 1, hi - 1] * h[hi, hi] - h[hi - 1, hi] * h[hi, hi - 1];
        }
        var x = h[l, l] * h[l, l] + h[l, l + 1] * h[l + 1, l] - s * h[l, l] + t;
        var y = h[l + 1, l] * (h[l, l] + h[l + 1, l + 1] - s);
        var z = h[l + 1, l] * h[l + 2, l + 1];
        for (var k = l; k <= hi - 2; k++)
        {
            var u = ReflectorFor([x, y, z]);
            if (u is not null) Reflect(h, q, n, k, u, k == l ? l : k - 1, Math.Min(k + 3, hi));
            if (k > l) { h[k + 1, k - 1] = 0; if (k + 2 <= hi) h[k + 2, k - 1] = 0; }
            if (k < hi - 2) { x = h[k + 1, k]; y = h[k + 2, k]; z = h[k + 3, k]; }
            else { x = h[k + 1, k]; y = h[k + 2, k]; }
        }
        var last = ReflectorFor([x, y]);
        if (last is not null) Reflect(h, q, n, hi - 1, last, hi - 2, hi);
        if (hi - 2 >= l) h[hi, hi - 2] = 0;
    }

    /// <summary>Reduces the 2 by 2 block at <c>k</c> to upper triangular form when its eigenvalues are real; a complex pair is left as the block.</summary>
    private static void Standardize(double[,] h, double[,] q, int n, int k)
    {
        var (a, b, c, d) = (h[k, k], h[k, k + 1], h[k + 1, k], h[k + 1, k + 1]);
        if (c == 0) return;
        var p = 0.5 * (a - d);
        var discriminant = p * p + b * c;
        if (discriminant < 0) return;
        var z = p + (p >= 0 ? 1 : -1) * Math.Sqrt(discriminant);
        var r = double.Hypot(z, c);
        if (r == 0) return;
        var (cs, sn) = (z / r, c / r);
        for (var j = k; j < n; j++)
        {
            var (x, y) = (h[k, j], h[k + 1, j]);
            h[k, j] = cs * x + sn * y;
            h[k + 1, j] = -sn * x + cs * y;
        }
        for (var i = 0; i <= k + 1; i++)
        {
            var (x, y) = (h[i, k], h[i, k + 1]);
            h[i, k] = cs * x + sn * y;
            h[i, k + 1] = -sn * x + cs * y;
        }
        for (var i = 0; i < n; i++)
        {
            var (x, y) = (q[i, k], q[i, k + 1]);
            q[i, k] = cs * x + sn * y;
            q[i, k + 1] = -sn * x + cs * y;
        }
        h[k + 1, k] = 0;
    }
}
