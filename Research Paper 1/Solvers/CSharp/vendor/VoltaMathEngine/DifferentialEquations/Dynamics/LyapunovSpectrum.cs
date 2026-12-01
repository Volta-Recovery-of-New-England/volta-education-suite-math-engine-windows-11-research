using System.Collections.Immutable;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.NumericalMethods;

namespace VoltaMathEngine.DifferentialEquations.Dynamics;

/// <summary>
/// A Lyapunov spectrum estimate. It is always an estimate: finite-time averages along one floating-point orbit say nothing rigorous about the
/// limit. <see cref="Converged"/> only means the running averages moved by less than the tolerance over the last quarter of the run; the full
/// history of running averages is returned so the caller can judge the convergence for themself.
/// </summary>
internal sealed record LyapunovSpectrumEstimate(
    ImmutableArray<double> Exponents,
    ImmutableArray<ImmutableArray<double>> History,
    int Renormalizations,
    double Spread,
    double Tolerance,
    bool Converged,
    DynamicsDisposition Disposition,
    AmpStatus Status,
    string Detail)
{
    internal double Sum => Exponents.Sum();
}

/// <summary>
/// Benettin's method: a frame of tangent vectors is carried along the orbit by the exact (symbolically differentiated) Jacobian and
/// re-orthonormalized by QR; the exponents are the time averages of the logarithms of the diagonal of R. Maps use the Jacobian at each iterate;
/// flows integrate the variational equations alongside the state with the adaptive Dormand-Prince integrator.
/// </summary>
internal static class LyapunovSpectrum
{
    private const int HistoryLength = 400;

    internal static LyapunovSpectrumEstimate ForMap(PolynomialVectorField map, IReadOnlyList<double> start, int iterations, int transient = 1000, double tolerance = 1e-3)
    {
        if (map.Parameters.Length > 0) return Refused($"the map still contains the parameter {map.Parameters[0]}", tolerance);
        if (start.Count != map.Dimension || iterations < 8 || transient < 0) return Refused("the start point must match the dimension and at least 8 iterations are needed", tolerance);
        var step = map.CompileDouble();
        var jacobian = map.CompileJacobianDouble();
        var n = map.Dimension;
        var state = start.ToArray();
        for (var i = 0; i < transient; i++)
        {
            state = step(state);
            if (!Finite(state)) return NonFinite($"the orbit left every bounded set during the transient (iterate {i + 1})", tolerance);
        }

        var frame = Identity(n);
        var sums = new double[n];
        var history = new List<ImmutableArray<double>>();
        var stride = Math.Max(1, iterations / HistoryLength);
        for (var k = 1; k <= iterations; k++)
        {
            var advanced = Multiply(jacobian(state), frame);
            if (!Reorthonormalize(advanced, sums, out frame, out var failure)) return NonFinite($"QR re-orthonormalization failed at iterate {k}: {failure}", tolerance);
            state = step(state);
            if (!Finite(state)) return NonFinite($"the orbit left every bounded set at iterate {k}", tolerance);
            if (k % stride == 0 || k == iterations) history.Add([.. sums.Select(s => s / k)]);
        }
        return Conclude(sums.Select(s => s / iterations).ToArray(), history, iterations, tolerance, "Benettin QR along the map orbit with the exact Jacobian");
    }

    internal static LyapunovSpectrumEstimate ForFlow(
        PolynomialVectorField field, IReadOnlyList<double> start, double duration, double interval = 0.5, double transient = 50, double tolerance = 1e-2)
    {
        if (field.Parameters.Length > 0) return Refused($"the vector field still contains the parameter {field.Parameters[0]}", tolerance);
        if (start.Count != field.Dimension || !(interval > 0) || !(duration >= 8 * interval) || !(transient >= 0))
            return Refused("the start point must match the dimension, the interval must be positive and the duration at least eight intervals", tolerance);
        var rhs = field.CompileDouble();
        var jacobian = field.CompileJacobianDouble();
        var n = field.Dimension;
        var options = new OdeOptions(new NumericalTolerance(1e-10, 1e-10), MaximumSteps: 200_000);

        var state = start.ToArray();
        if (transient > 0)
        {
            var warm = OdeSolver.Solve((_, y) => rhs(y), 0, state, transient, OdeMethod.AdaptiveRk45, options);
            if (!warm.Complete) return NonFinite($"the transient integration stopped early ({warm.Termination}: {warm.Diagnostic})", tolerance);
            state = warm.Final;
        }

        double[] Augmented(double t, double[] y)
        {
            var x = y[..n];
            var dx = rhs(x);
            var j = jacobian(x);
            var result = new double[n + n * n];
            Array.Copy(dx, result, n);
            for (var row = 0; row < n; row++)
                for (var column = 0; column < n; column++)
                {
                    var total = 0.0;
                    for (var k = 0; k < n; k++) total += j[row, k] * y[n + k * n + column];
                    result[n + row * n + column] = total;
                }
            return result;
        }

        var frame = Identity(n);
        var sums = new double[n];
        var history = new List<ImmutableArray<double>>();
        var chunks = (int)Math.Round(duration / interval);
        var stride = Math.Max(1, chunks / HistoryLength);
        for (var c = 1; c <= chunks; c++)
        {
            var y = new double[n + n * n];
            Array.Copy(state, y, n);
            for (var row = 0; row < n; row++) for (var column = 0; column < n; column++) y[n + row * n + column] = frame[row, column];
            var run = OdeSolver.Solve(Augmented, 0, y, interval, OdeMethod.AdaptiveRk45, options);
            if (!run.Complete) return NonFinite($"the variational integration stopped in interval {c} ({run.Termination}: {run.Diagnostic})", tolerance);
            var end = run.Final;
            state = end[..n];
            var advanced = new double[n, n];
            for (var row = 0; row < n; row++) for (var column = 0; column < n; column++) advanced[row, column] = end[n + row * n + column];
            if (!Reorthonormalize(advanced, sums, out frame, out var failure)) return NonFinite($"QR re-orthonormalization failed in interval {c}: {failure}", tolerance);
            if (c % stride == 0 || c == chunks) history.Add([.. sums.Select(s => s / (c * interval))]);
        }
        return Conclude(sums.Select(s => s / (chunks * interval)).ToArray(), history, chunks, tolerance,
            "Benettin QR with the variational equations integrated by adaptive Dormand-Prince 5(4)");
    }

    private static LyapunovSpectrumEstimate Conclude(double[] exponents, List<ImmutableArray<double>> history, int renormalizations, double tolerance, string route)
    {
        var reference = history[Math.Max(0, (3 * history.Count) / 4 - 1)];
        var spread = exponents.Select((value, i) => Math.Abs(value - reference[i])).Max();
        var converged = history.Count >= 4 && spread <= tolerance;
        var ordered = exponents.OrderDescending().ToImmutableArray();
        var detail = converged
            ? $"{route}; the running averages moved by {spread:G3} over the last quarter of the run (tolerance {tolerance:G3})"
            : $"{route}; the running averages still moved by {spread:G3} over the last quarter of the run, above the tolerance {tolerance:G3}";
        return new(ordered, [.. history.Select(static h => h.OrderDescending().ToImmutableArray())], renormalizations, spread, tolerance, converged,
            converged ? DynamicsDisposition.Proven : DynamicsDisposition.Unverified, AmpStatus.Estimate, detail);
    }

    private static bool Reorthonormalize(double[,] advanced, double[] sums, out double[,] frame, out string? failure)
    {
        var n = advanced.GetLength(0);
        frame = advanced;
        var rows = Enumerable.Range(0, n).Select(i => Enumerable.Range(0, n).Select(j => advanced[i, j]).ToArray()).ToArray();
        var qr = DenseMatrix.FromRows(rows).QrDecomposition();
        if (!qr.IsOk) { failure = qr.Diagnostic; return false; }
        var (q, r) = (qr.Value!.Q, qr.Value!.R);
        var next = new double[n, n];
        for (var i = 0; i < n; i++)
        {
            var diagonal = Math.Abs(r[i, i]);
            if (!(diagonal > 0) || !double.IsFinite(diagonal)) { failure = $"diagonal entry {i + 1} of R is {r[i, i]}"; return false; }
            sums[i] += Math.Log(diagonal);
            for (var j = 0; j < n; j++) next[j, i] = q[j, i];
        }
        frame = next;
        failure = null;
        return true;
    }

    private static double[,] Multiply(double[,] a, double[,] b)
    {
        var n = a.GetLength(0);
        var result = new double[n, n];
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
            {
                var total = 0.0;
                for (var k = 0; k < n; k++) total += a[i, k] * b[k, j];
                result[i, j] = total;
            }
        return result;
    }

    private static double[,] Identity(int n)
    {
        var identity = new double[n, n];
        for (var i = 0; i < n; i++) identity[i, i] = 1;
        return identity;
    }

    private static bool Finite(double[] values) => values.All(double.IsFinite);

    private static LyapunovSpectrumEstimate Refused(string detail, double tolerance) =>
        new([], [], 0, double.NaN, tolerance, false, DynamicsDisposition.Refused, AmpStatus.Estimate, detail);

    private static LyapunovSpectrumEstimate NonFinite(string detail, double tolerance) =>
        new([], [], 0, double.NaN, tolerance, false, DynamicsDisposition.Unverified, AmpStatus.Estimate, detail);
}
