using System.Collections.Immutable;
using System.Numerics;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.NumericalMethods;

namespace VoltaMathEngine.DifferentialEquations.Dynamics;

internal enum OrbitStability { Stable, Unstable, NonHyperbolic, Undecided }

/// <summary>
/// Floquet data of a caller-supplied periodic orbit: the monodromy matrix from the variational equations, its eigenvalues (the multipliers) and
/// the exponents ln(μ)/T. Everything here is floating point and labeled numerical; the closure residual and the distance of the trivial
/// multiplier from 1 are returned so the caller can see how well the supplied orbit and period actually close.
/// </summary>
internal sealed record FloquetResult(
    ImmutableArray<Complex> Multipliers,
    ImmutableArray<Complex> Exponents,
    double[,] Monodromy,
    double ClosureResidual,
    double TrivialMultiplierError,
    OrbitStability Stability,
    DynamicsDisposition Disposition,
    AmpStatus Status,
    string Detail);

/// <summary>
/// A periodic orbit found by single shooting, with its Floquet data. <see cref="EarlierReturn"/> is an observation from sampling the orbit, not a
/// proof: when it is true the period found may be a multiple of the least period, and <see cref="EarlierReturnTime"/> is where the orbit came back.
/// </summary>
internal sealed record PeriodicOrbitResult(
    ImmutableArray<double> Point,
    double Period,
    NumericalStatus NewtonStatus,
    int Iterations,
    double Residual,
    bool EarlierReturn,
    double EarlierReturnTime,
    FloquetResult? Floquet,
    DynamicsDisposition Disposition,
    AmpStatus Status,
    string Detail);

/// <summary>
/// Monodromy and Floquet multipliers for an orbit the caller supplies (a point on it and its period), and periodic orbits located by single
/// shooting from a guess, with the Newton steps taken by the nonlinear-system provider.
/// </summary>
internal static class FloquetAnalysis
{
    internal const double ClosureTolerance = 1e-6;
    internal const double UnitCircleBand = 1e-6;

    internal static FloquetResult Analyze(PolynomialVectorField field, IReadOnlyList<double> pointOnOrbit, double period)
    {
        if (field.Parameters.Length > 0) return Fail(DynamicsDisposition.Refused, $"the vector field still contains the parameter {field.Parameters[0]}");
        if (pointOnOrbit.Count != field.Dimension || !(period > 0) || !double.IsFinite(period))
            return Fail(DynamicsDisposition.Refused, "the point must match the dimension and the period must be positive and finite");
        return AnalyzeFlow(field.CompileDouble(), field.CompileJacobianDouble(), pointOnOrbit, period);
    }

    private static FloquetResult AnalyzeFlow(Func<double[], double[]> rhs, Func<double[], double[,]> jacobian, IReadOnlyList<double> pointOnOrbit, double period)
    {
        var n = pointOnOrbit.Count;
        if (Norm(rhs([.. pointOnOrbit])) < 1e-12)
            return Fail(DynamicsDisposition.Refused, "the supplied point is an equilibrium, not a point on a periodic orbit");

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

        var start = new double[n + n * n];
        for (var i = 0; i < n; i++) { start[i] = pointOnOrbit[i]; start[n + i * n + i] = 1; }
        var run = OdeSolver.Solve(Augmented, 0, start, period, OdeMethod.AdaptiveRk45, new OdeOptions(new NumericalTolerance(1e-11, 1e-11), MaximumSteps: 400_000));
        if (!run.Complete) return Fail(DynamicsDisposition.Unverified, $"the variational integration stopped early ({run.Termination}: {run.Diagnostic})");

        var end = run.Final;
        var closure = Math.Sqrt(Enumerable.Range(0, n).Sum(i => Math.Pow(end[i] - pointOnOrbit[i], 2))) / Math.Max(1, Norm([.. pointOnOrbit]));
        var monodromy = new double[n, n];
        for (var row = 0; row < n; row++) for (var column = 0; column < n; column++) monodromy[row, column] = end[n + row * n + column];
        if (closure > ClosureTolerance)
            return Fail(DynamicsDisposition.Refused, $"the trajectory from the supplied point does not close after the supplied period (relative residual {closure:G3}); this is not a periodic orbit with that period")
                with { ClosureResidual = closure, Monodromy = monodromy };

        var rows = Enumerable.Range(0, n).Select(i => Enumerable.Range(0, n).Select(j => monodromy[i, j]).ToArray()).ToArray();
        var eigen = DenseSpectral.Eigenvalues(DenseMatrix.FromRows(rows));
        if (!eigen.IsOk) return Fail(DynamicsDisposition.Unverified, $"the monodromy eigenvalues failed: {eigen.Diagnostic}") with { ClosureResidual = closure, Monodromy = monodromy };

        return Classify([.. eigen.Value!], monodromy, closure, period, "monodromy from the variational equations (adaptive Dormand-Prince 5(4))");
    }

    internal static FloquetResult Classify(IEnumerable<Complex> eigenvalues, double[,] monodromy, double closure, double period, string route)
    {
        var multipliers = eigenvalues.OrderBy(m => Complex.Abs(m - Complex.One)).ToImmutableArray();
        var trivialError = Complex.Abs(multipliers[0] - Complex.One);
        var exponents = multipliers.Select(m => Complex.Log(m) / period).ToImmutableArray();
        var nontrivial = multipliers.Skip(1).ToList();
        var onCircle = nontrivial.Count(m => Math.Abs(m.Magnitude - 1) <= UnitCircleBand);
        var stability = trivialError > 1e-4 ? OrbitStability.Undecided
            : onCircle > 0 ? OrbitStability.NonHyperbolic
            : nontrivial.All(static m => m.Magnitude < 1) ? OrbitStability.Stable
            : OrbitStability.Unstable;
        var detail = stability switch
        {
            OrbitStability.Undecided => $"no multiplier is within 1e-4 of the trivial multiplier 1 (closest {trivialError:G3}); the integration is not accurate enough to classify",
            OrbitStability.NonHyperbolic => $"{onCircle} nontrivial multiplier(s) lie on the unit circle, so linear stability does not decide; the orbit may belong to a continuous family",
            OrbitStability.Stable => "every nontrivial multiplier lies strictly inside the unit circle",
            _ => "a nontrivial multiplier lies outside the unit circle",
        };
        return new(multipliers, exponents, monodromy, closure, trivialError, stability, DynamicsDisposition.Proven, AmpStatus.Numerical,
            $"{route}; {detail}");
    }

    /// <summary>
    /// Finds a periodic orbit near a guessed point and period by single shooting: Newton on φ_T(x₀) − x₀ = 0 together with the phase condition
    /// f(x̄)·(x₀ − x̄) = 0 through the guess x̄, with the monodromy from the variational equations as the Jacobian. A converged run is rejected when it
    /// collapsed onto an equilibrium (a trivial solution of the shooting equations); the orbit is then sampled for an earlier return, and its Floquet
    /// data are computed by <see cref="Analyze"/>.
    /// </summary>
    internal static PeriodicOrbitResult FindPeriodicOrbit(PolynomialVectorField field, IReadOnlyList<double> guessPoint, double guessPeriod)
    {
        ArgumentNullException.ThrowIfNull(field);
        ArgumentNullException.ThrowIfNull(guessPoint);
        PeriodicOrbitResult Stop(DynamicsDisposition disposition, string detail, NumericalOutcome<double[]>? newton = null) =>
            new(newton?.Value is { } v ? [.. v[..^1]] : [], newton?.Value is { } w ? w[^1] : double.NaN, newton?.Status ?? NumericalStatus.InvalidArgument,
                newton?.Iterations ?? 0, newton?.Residual ?? double.NaN, false, double.NaN, null, disposition, AmpStatus.Numerical, detail);
        if (field.Parameters.Length > 0) return Stop(DynamicsDisposition.Refused, $"the vector field still contains the parameter {field.Parameters[0]}");
        var n = field.Dimension;
        if (guessPoint.Count != n || guessPoint.Any(static v => !double.IsFinite(v)) || !(guessPeriod > 0) || !double.IsFinite(guessPeriod))
            return Stop(DynamicsDisposition.Refused, "the guess must have one finite coordinate per state variable and a positive finite period");
        var rhs = field.CompileDouble();
        var jacobian = field.CompileJacobianDouble();
        var anchor = guessPoint.ToArray();
        var normal = rhs(anchor);
        if (Norm(normal) <= 1e-12 * Math.Max(1, Norm(anchor)))
            return Stop(DynamicsDisposition.Refused, "the guessed point is an equilibrium, so it fixes no phase and lies on no periodic orbit");

        var forward = Shoot(rhs, jacobian, anchor, normal, guessPeriod, reversed: false);
        if (forward.Disposition == DynamicsDisposition.Proven) return forward;

        // A repelling cycle cannot be reached by shooting forward from a guess off it: the flow leaves the cycle, and from outside it may escape to
        // infinity before the guessed period. Under x' = -f(x) the same closed curve, with the same period, attracts, so the shooting is repeated
        // backward in time. Its monodromy is the inverse of the forward one at the same point, and the multipliers are the reciprocals.
        double[] Reversed(double[] x) => [.. rhs(x).Select(static v => -v)];
        double[,] ReversedJacobian(double[] x)
        {
            var j = jacobian(x);
            var result = new double[n, n];
            for (var r = 0; r < n; r++) for (var c = 0; c < n; c++) result[r, c] = -j[r, c];
            return result;
        }
        var backward = Shoot(Reversed, ReversedJacobian, anchor, [.. normal.Select(static v => -v)], guessPeriod, reversed: true);
        if (backward.Disposition == DynamicsDisposition.Proven) return backward;
        return forward with { Detail = $"{forward.Detail}; shooting backward in time did not find an orbit either ({backward.Detail})" };
    }

    private static PeriodicOrbitResult Shoot(Func<double[], double[]> rhs, Func<double[], double[,]> jacobian, double[] anchor, double[] normal, double guessPeriod, bool reversed)
    {
        PeriodicOrbitResult Stop(DynamicsDisposition disposition, string detail, NumericalOutcome<double[]>? newton = null) =>
            new(newton?.Value is { } v ? [.. v[..^1]] : [], newton?.Value is { } w ? w[^1] : double.NaN, newton?.Status ?? NumericalStatus.InvalidArgument,
                newton?.Iterations ?? 0, newton?.Residual ?? double.NaN, false, double.NaN, null, disposition, AmpStatus.Numerical, detail);
        var n = anchor.Length;
        var system = new PeriodicShooting.System(rhs, jacobian, anchor, normal);
        var newton = NonlinearSystems.Newton(system.Residual, system.Jacobian, [.. anchor, guessPeriod], ShootingTolerance, ShootingBudget);
        var shooting = $"single shooting{(reversed ? " backward in time (on x' = -f(x))" : "")}, {newton.Method} on the closure and phase residual ({newton.Status} after {newton.Iterations} iterations, residual {newton.Residual:G3})";
        if (!newton.Converged) return Stop(DynamicsDisposition.Unverified, $"{shooting} did not converge: {newton.Diagnostic}", newton);

        var point = newton.Value![..n];
        var period = newton.Value[n];
        if (!(period > 1e-6 * guessPeriod))
            return Stop(DynamicsDisposition.Failed, $"{shooting} converged to the period {period:G3}, which collapsed towards zero; no periodic orbit was found", newton);
        if (Norm(rhs(point)) <= 1e-8 * Math.Max(1, Norm(point)))
            return Stop(DynamicsDisposition.Failed, $"{shooting} converged to an equilibrium, a trivial solution of the shooting equations; no periodic orbit was found", newton);

        var (earlier, time, _) = PeriodicShooting.EarlierReturn(rhs, point, period);
        var floquet = AnalyzeFlow(rhs, jacobian, point, period);
        if (reversed && floquet.Disposition == DynamicsDisposition.Proven) floquet = Reverse(floquet, period);
        var returnNote = earlier
            ? $"; the sampled orbit returns near its start at t = {time:G6}, so {period:G10} may be a multiple of the least period"
            : "; no earlier return was seen in 800 samples (an observation, not a proof of least period)";
        var disposition = floquet.Disposition == DynamicsDisposition.Proven ? DynamicsDisposition.Proven : DynamicsDisposition.Unverified;
        return new([.. point], period, newton.Status, newton.Iterations, newton.Residual, earlier, earlier ? time : double.NaN, floquet, disposition, AmpStatus.Numerical,
            $"{shooting}{returnNote}; Floquet: {floquet.Detail}");
    }

    /// <summary>Floquet data of x' = f(x) from those of x' = -f(x) at the same point: the monodromy is inverted and each multiplier is replaced by its reciprocal.</summary>
    private static FloquetResult Reverse(FloquetResult backward, double period)
    {
        var inverse = Invert(backward.Monodromy);
        if (inverse is null) return Fail(DynamicsDisposition.Unverified, "the backward monodromy is singular, so the forward multipliers cannot be recovered");
        return Classify(backward.Multipliers.Select(static m => Complex.One / m), inverse, backward.ClosureResidual, period,
            "monodromy from the variational equations of x' = -f(x) (adaptive Dormand-Prince 5(4)), inverted; the multipliers are the reciprocals of the backward ones");
    }

    private static double[,]? Invert(double[,] matrix)
    {
        var n = matrix.GetLength(0);
        var a = new double[n, 2 * n];
        for (var r = 0; r < n; r++) { for (var c = 0; c < n; c++) a[r, c] = matrix[r, c]; a[r, n + r] = 1; }
        for (var c = 0; c < n; c++)
        {
            var pivot = c;
            for (var r = c + 1; r < n; r++) if (Math.Abs(a[r, c]) > Math.Abs(a[pivot, c])) pivot = r;
            if (!(Math.Abs(a[pivot, c]) > 1e-300)) return null;
            for (var k = 0; k < 2 * n; k++) (a[c, k], a[pivot, k]) = (a[pivot, k], a[c, k]);
            var scale = a[c, c];
            for (var k = 0; k < 2 * n; k++) a[c, k] /= scale;
            for (var r = 0; r < n; r++)
            {
                if (r == c || a[r, c] == 0) continue;
                var factor = a[r, c];
                for (var k = 0; k < 2 * n; k++) a[r, k] -= factor * a[c, k];
            }
        }
        var result = new double[n, n];
        for (var r = 0; r < n; r++) for (var c = 0; c < n; c++) result[r, c] = a[r, n + c];
        return result;
    }

    /// <summary>The shooting residual is trusted to about a hundred times the integration tolerance.</summary>
    private static readonly NumericalTolerance ShootingTolerance = new(1e-9, 1e-9);
    private static readonly NumericalBudget ShootingBudget = new(40, 400);

    private static double Norm(double[] values) => Math.Sqrt(values.Sum(static v => v * v));

    private static FloquetResult Fail(DynamicsDisposition disposition, string detail) =>
        new([], [], new double[0, 0], double.NaN, double.NaN, OrbitStability.Undecided, disposition, AmpStatus.Numerical, detail);
}
