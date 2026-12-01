using System.Numerics;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.DifferentialEquations.Dynamics;

/// <summary>A solution of a defining system found by the scan. <see cref="Exact"/> is set only when the equations vanish exactly at a rational point near it.</summary>
internal sealed record ScanRoot(double[] Values, Rational[]? Exact, double Residual);

/// <param name="NotIsolated">True when the scan found so many distinct solutions that they are probably not isolated points; no root is then reported.</param>
internal sealed record ScanResult(IReadOnlyList<ScanRoot> Roots, bool NotIsolated, string Detail);

/// <summary>
/// Multi-start damped Newton (Levenberg–Marquardt) on a polynomial system, used when the exact solver cannot finish a bifurcation defining system.
/// Starts are spread over a box with a fixed seed, so the scan is repeatable. A converged point is a numerical solution only; it becomes exact when
/// a nearby rational point with small denominators makes every equation vanish exactly. The scan never shows that it found every solution.
/// </summary>
internal static class BifurcationScan
{
    internal const int Starts = 800;
    internal const double Box = 6;
    private const int Iterations = 200;
    private const int MaximumDistinct = 24;
    private const long MaximumDenominator = 10_000;

    /// <summary>A polynomial compiled to coefficient and exponent arrays over a fixed variable order.</summary>
    private sealed class Compiled
    {
        private readonly double[] _coefficients;
        private readonly int[][] _powers;

        internal Compiled(SparsePolynomial polynomial, IReadOnlyList<string> unknowns)
        {
            var terms = polynomial.Terms.ToList();
            _coefficients = [.. terms.Select(static t => t.Value.ToDouble())];
            _powers = [.. terms.Select(t => unknowns.Select(u => t.Key.Exponents.FirstOrDefault(e => e.Key.Equals(u, StringComparison.OrdinalIgnoreCase)).Value).ToArray())];
        }

        /// <summary>The value and the sum of the absolute values of the terms, the scale against which the value is small.</summary>
        internal (double Value, double Scale) Evaluate(double[] z)
        {
            double value = 0, scale = 0;
            for (var t = 0; t < _coefficients.Length; t++)
            {
                var term = _coefficients[t];
                var powers = _powers[t];
                for (var k = 0; k < powers.Length; k++)
                    for (var p = 0; p < powers[k]; p++) term *= z[k];
                value += term;
                scale += Math.Abs(term);
            }
            return (value, scale);
        }
    }

    internal static ScanResult Scan(IReadOnlyList<SparsePolynomial> equations, IReadOnlyList<string> unknowns)
    {
        var m = unknowns.Count;
        var f = equations.Select(e => new Compiled(e, unknowns)).ToArray();
        var df = equations.Select(e => unknowns.Select(u => new Compiled(e.Derivative(u), unknowns)).ToArray()).ToArray();
        var random = new Random(20_261_114);
        var roots = new List<ScanRoot>();
        for (var s = 0; s < Starts; s++)
        {
            var z = new double[m];
            for (var k = 0; k < m; k++) z[k] = (2 * random.NextDouble() - 1) * Box;
            if (!TrySolve(f, df, z, out var residual)) continue;
            var index = roots.FindIndex(r => Close(r.Values, z));
            if (index < 0) roots.Add(new ScanRoot(z, null, residual));
            else if (residual < roots[index].Residual) roots[index] = new ScanRoot(z, null, residual);
            if (roots.Count > MaximumDistinct)
                return new([], true, $"the scan found more than {MaximumDistinct} distinct solutions, which suggests they are not isolated points, so none is reported");
        }
        var exact = roots.Select(r => r with { Exact = Snap(equations, unknowns, r.Values) }).OrderBy(static r => r.Values[0]).ToList();
        var exactCount = exact.Count(static r => r.Exact is not null);
        return new(exact, false,
            $"damped Newton from {Starts} fixed-seed starts in the box |z| ≤ {Box} converged to {exact.Count} distinct solution(s), {exactCount} of them exact rational points; " +
            "a scan cannot show that it found every solution, and solutions far outside the box are unlikely to be reached");
    }

    private static bool Close(double[] a, double[] b)
    {
        var size = b.Max(static v => Math.Abs(v));
        return a.Zip(b).All(p => Math.Abs(p.First - p.Second) <= 1e-6 * (1 + size));
    }

    /// <summary>Levenberg–Marquardt from z, in place. Converged means every equation is small against the size of its own terms.</summary>
    private static bool TrySolve(Compiled[] f, Compiled[][] df, double[] z, out double residual)
    {
        var m = z.Length;
        var k = f.Length;
        var lambda = 1e-3;
        var r = new double[k];
        double Norm(double[] point, double[] into, out bool small)
        {
            double sum = 0;
            small = true;
            for (var i = 0; i < k; i++)
            {
                var (value, scale) = f[i].Evaluate(point);
                into[i] = value;
                sum += value * value;
                if (Math.Abs(value) > 1e-11 * (1 + scale)) small = false;
            }
            return sum;
        }
        var norm = Norm(z, r, out var converged);
        residual = Math.Sqrt(norm);
        var trial = new double[m];
        var rTrial = new double[k];
        for (var iteration = 0; iteration < Iterations && norm > 0; iteration++)
        {
            var j = new double[k, m];
            for (var i = 0; i < k; i++)
                for (var c = 0; c < m; c++) j[i, c] = df[i][c].Evaluate(z).Value;
            var jtj = new double[m, m];
            var jtr = new double[m];
            for (var a = 0; a < m; a++)
            {
                for (var i = 0; i < k; i++) jtr[a] += j[i, a] * r[i];
                for (var b = 0; b < m; b++)
                    for (var i = 0; i < k; i++) jtj[a, b] += j[i, a] * j[i, b];
            }
            var accepted = false;
            for (var attempt = 0; attempt < 30 && !accepted; attempt++)
            {
                var system = (double[,])jtj.Clone();
                for (var a = 0; a < m; a++) system[a, a] += lambda * (1 + jtj[a, a]);
                var step = SolveSymmetric(system, jtr);
                if (step is null) { lambda *= 10; continue; }
                var stepSize = 0.0;
                for (var a = 0; a < m; a++) { trial[a] = z[a] - step[a]; stepSize = Math.Max(stepSize, Math.Abs(step[a])); }
                if (trial.Any(static v => !double.IsFinite(v) || Math.Abs(v) > 1e6)) return false;
                var trialNorm = Norm(trial, rTrial, out var trialSmall);
                if (trialNorm < norm)
                {
                    Array.Copy(trial, z, m);
                    Array.Copy(rTrial, r, k);
                    norm = trialNorm;
                    converged = trialSmall;
                    lambda = Math.Max(lambda / 5, 1e-300);
                    accepted = true;
                    if (stepSize <= 1e-15 * (1 + z.Max(static v => Math.Abs(v)))) { residual = Math.Sqrt(norm); return converged; }
                }
                else lambda *= 4;
            }
            if (!accepted) break;
        }
        residual = Math.Sqrt(norm);
        return converged;
    }

    /// <summary>Gaussian elimination with partial pivoting; null when the matrix is numerically singular.</summary>
    private static double[]? SolveSymmetric(double[,] a, double[] b)
    {
        var n = b.Length;
        var m = (double[,])a.Clone();
        var x = (double[])b.Clone();
        for (var c = 0; c < n; c++)
        {
            var pivot = c;
            for (var r = c + 1; r < n; r++) if (Math.Abs(m[r, c]) > Math.Abs(m[pivot, c])) pivot = r;
            if (Math.Abs(m[pivot, c]) < 1e-300 || !double.IsFinite(m[pivot, c])) return null;
            if (pivot != c)
            {
                for (var k = 0; k < n; k++) (m[c, k], m[pivot, k]) = (m[pivot, k], m[c, k]);
                (x[c], x[pivot]) = (x[pivot], x[c]);
            }
            for (var r = c + 1; r < n; r++)
            {
                var factor = m[r, c] / m[c, c];
                if (factor == 0) continue;
                for (var k = c; k < n; k++) m[r, k] -= factor * m[c, k];
                x[r] -= factor * x[c];
            }
        }
        for (var r = n - 1; r >= 0; r--)
        {
            var sum = x[r];
            for (var k = r + 1; k < n; k++) sum -= m[r, k] * x[k];
            x[r] = sum / m[r, r];
        }
        return x.All(double.IsFinite) ? x : null;
    }

    /// <summary>The rational point with small denominators nearest the root, kept only if every equation vanishes there exactly.</summary>
    private static Rational[]? Snap(IReadOnlyList<SparsePolynomial> equations, IReadOnlyList<string> unknowns, double[] values)
    {
        var point = new Rational[values.Length];
        for (var k = 0; k < values.Length; k++)
        {
            if (BestRational(values[k]) is not { } q) return null;
            point[k] = q;
        }
        var map = new Dictionary<string, Rational>(StringComparer.OrdinalIgnoreCase);
        for (var k = 0; k < unknowns.Count; k++) map[unknowns[k]] = point[k];
        return equations.All(e => PolynomialVectorField.Evaluate(e, map) == Rational.Zero) ? point : null;
    }

    /// <summary>A continued-fraction convergent within 1e-7 of the value whose denominator is at most <see cref="MaximumDenominator"/>.</summary>
    private static Rational? BestRational(double value)
    {
        if (!double.IsFinite(value) || Math.Abs(value) > 1e9) return null;
        var tolerance = 1e-7 * (1 + Math.Abs(value));
        if (Math.Abs(value) <= tolerance) return Rational.Zero;
        BigInteger h0 = 0, h1 = 1, k0 = 1, k1 = 0;
        var x = value;
        for (var step = 0; step < 40; step++)
        {
            var a = Math.Floor(x);
            var ai = new BigInteger(a);
            (h0, h1) = (h1, ai * h1 + h0);
            (k0, k1) = (k1, ai * k1 + k0);
            if (k1 > MaximumDenominator) return null;
            if (Math.Abs((double)h1 / (double)k1 - value) <= tolerance) return new Rational(h1, k1);
            var fraction = x - a;
            if (fraction < 1e-12) return null;
            x = 1 / fraction;
        }
        return null;
    }
}
