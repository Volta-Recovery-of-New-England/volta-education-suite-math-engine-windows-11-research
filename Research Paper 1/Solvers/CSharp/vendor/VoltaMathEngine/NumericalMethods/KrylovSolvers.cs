using VoltaMathEngine.LinearAlgebra.Sparse;

namespace VoltaMathEngine.NumericalMethods;

/// <summary>Which side the preconditioner is applied on. Right keeps the residual GMRES minimizes equal to the true residual; left minimizes M⁻¹ times it.</summary>
public enum PreconditionerSide { Right, Left }

/// <summary>
/// A Krylov run on an operator: the outcome, the products it took, and the preconditioner record. TrueRelativeResidual is ‖b − A x‖/‖b‖ recomputed from
/// the returned x, whatever residual the iteration itself tracked.
/// </summary>
public sealed record KrylovResult(
    NumericalOutcome<double[]> Outcome,
    PreconditionerSide Side,
    string Preconditioner,
    int MatrixProducts,
    int PreconditionerApplications,
    double TrueRelativeResidual);

/// <summary>
/// Krylov solvers that need only the product v ↦ A v, so A can be sparse or never formed at all, with an optional preconditioner. This is the preconditioner
/// slot of the iterative solvers: <see cref="IterativeSolvers.Gmres"/> and <see cref="IterativeSolvers.ConjugateGradient"/> on a dense matrix run the same
/// code with no preconditioner. Convergence is judged on the relative residual; with a left preconditioner the tracked residual is the preconditioned one,
/// so the true residual is recomputed at the end and a run whose true residual misses the tolerance is not reported as converged.
/// </summary>
public static class KrylovSolvers
{
    public static KrylovResult Gmres(
        Func<double[], double[]> apply,
        IReadOnlyList<double> b,
        NumericalTolerance tolerance,
        NumericalBudget budget,
        int restart = 30,
        IReadOnlyList<double>? start = null,
        IPreconditioner? preconditioner = null,
        PreconditionerSide side = PreconditionerSide.Right,
        string? preconditionerName = null)
    {
        const string method = "gmres";
        if (Validate(b, tolerance, budget, start, preconditioner) is { } problem)
            return new(NumericalOutcome<double[]>.Refused(NumericalStatus.InvalidArgument, method, problem, tolerance), side, Name(preconditioner, preconditionerName), 0, 0, double.NaN);
        return GmresCore(apply, b, tolerance, budget, restart, start, preconditioner, side, Name(preconditioner, preconditionerName), method);
    }

    public static KrylovResult ConjugateGradient(
        Func<double[], double[]> apply,
        IReadOnlyList<double> b,
        NumericalTolerance tolerance,
        NumericalBudget budget,
        IReadOnlyList<double>? start = null,
        IPreconditioner? preconditioner = null,
        string? preconditionerName = null)
    {
        var method = preconditioner is null ? "conjugate gradient" : "preconditioned conjugate gradient";
        if (Validate(b, tolerance, budget, start, preconditioner) is { } problem)
            return new(NumericalOutcome<double[]>.Refused(NumericalStatus.InvalidArgument, method, problem, tolerance), PreconditionerSide.Left, Name(preconditioner, preconditionerName), 0, 0, double.NaN);
        return CgCore(apply, b, tolerance, budget, start, preconditioner, Name(preconditioner, preconditionerName), method);
    }

    private static string Name(IPreconditioner? preconditioner, string? name) => preconditioner is null ? "none" : name ?? "supplied";

    private static string? Validate(IReadOnlyList<double> b, NumericalTolerance tolerance, NumericalBudget budget, IReadOnlyList<double>? start, IPreconditioner? preconditioner)
    {
        if (Outcomes.Validate(tolerance, budget) is { } problem) return problem;
        if (b.Any(static v => !double.IsFinite(v))) return "The right-hand side contains a value that is not finite.";
        if (start is not null && start.Count != b.Count) return "The starting vector must have one entry per row.";
        return preconditioner is not null && preconditioner.Dimension != b.Count ? "The preconditioner's dimension does not match the system." : null;
    }

    private static double Norm(IReadOnlyList<double> v) { var s = 0.0; for (var i = 0; i < v.Count; i++) s += v[i] * v[i]; return Math.Sqrt(s); }

    private static double Dot(double[] u, double[] v) { var s = 0.0; for (var i = 0; i < u.Length; i++) s += u[i] * v[i]; return s; }

    private static double Relative(Func<double[], double[]> apply, double[] x, IReadOnlyList<double> b)
    {
        var ax = apply(x);
        var r = 0.0;
        for (var i = 0; i < b.Count; i++) r += (b[i] - ax[i]) * (b[i] - ax[i]);
        var scale = Norm(b);
        return Math.Sqrt(r) / (scale == 0 ? 1 : scale);
    }

    private static KrylovResult Finish(Func<double[], double[]> trueApply, double[] x, IReadOnlyList<double> b, string method, int iterations, bool done, List<IterationRecord> history, NumericalTolerance tolerance, PreconditionerSide side, string preconditioner, int products, int applications, string? failure = null, NumericalStatus failureStatus = NumericalStatus.MaxIterations)
    {
        var residual = Relative(trueApply, x, b);
        var met = done && tolerance.Met(residual, 0);
        var status = met ? NumericalStatus.Converged : done ? NumericalStatus.Stagnated : failureStatus;
        var message = met ? null : failure ?? (side == PreconditionerSide.Left && done
            ? "The preconditioned residual met the tolerance, but the recomputed true residual did not."
            : "The recomputed residual did not meet the tolerance.");
        return new(new(status, x, method, iterations, iterations, residual, NumericalErrorKind.Estimate, residual, [.. history], tolerance, message), side, preconditioner, products, applications, residual);
    }

    /// <summary>Restarted GMRES with Arnoldi and Givens rotations (Saad and Schultz), right or left preconditioned.</summary>
    internal static KrylovResult GmresCore(Func<double[], double[]> apply, IReadOnlyList<double> b, NumericalTolerance tolerance, NumericalBudget budget, int restart, IReadOnlyList<double>? start, IPreconditioner? preconditioner, PreconditionerSide side, string preconditionerName, string method)
    {
        var n = b.Count;
        var products = 0;
        var applications = 0;
        double[] A(double[] v) { products++; return apply(v); }
        double[] M(double[] v) { if (preconditioner is null) return v; applications++; return preconditioner.Apply(v); }
        var left = preconditioner is not null && side == PreconditionerSide.Left;
        var right = preconditioner is not null && side == PreconditionerSide.Right;
        var m = Math.Clamp(restart, 1, Math.Max(1, n));
        var x = start is null ? new double[n] : [.. start];
        var scale = left ? Norm(M([.. b])) : Norm(b);
        if (scale == 0) scale = 1;
        var history = new List<IterationRecord>();
        var total = 0;
        KrylovResult Done(bool done, string? failure = null, NumericalStatus status = NumericalStatus.MaxIterations)
            => Finish(apply, x, b, method, total, done, history, tolerance, side, preconditionerName, products, applications, failure, status);
        if (n == 0) return Done(true);
        while (total < budget.MaximumIterations)
        {
            var ax = A(x);
            var r = new double[n];
            for (var i = 0; i < n; i++) r[i] = b[i] - ax[i];
            if (left) r = M(r);
            var beta = Norm(r);
            if (beta / scale <= tolerance.Threshold(0)) return Done(true);
            var v = new List<double[]> { r.Select(t => t / beta).ToArray() };
            var h = new double[m + 1, m];
            double[] cs = new double[m], sn = new double[m], g = new double[m + 1];
            g[0] = beta;
            var used = 0;
            for (var j = 0; j < m && total < budget.MaximumIterations; j++)
            {
                total++; used = j + 1;
                var w = right ? A(M(v[j])) : A(v[j]);
                if (left) w = M(w);
                for (var i = 0; i <= j; i++) { h[i, j] = Dot(w, v[i]); for (var t = 0; t < n; t++) w[t] -= h[i, j] * v[i][t]; }
                h[j + 1, j] = Norm(w);
                if (h[j + 1, j] > 1e-300) v.Add(w.Select(t => t / h[j + 1, j]).ToArray());
                for (var i = 0; i < j; i++) { var temp = cs[i] * h[i, j] + sn[i] * h[i + 1, j]; h[i + 1, j] = -sn[i] * h[i, j] + cs[i] * h[i + 1, j]; h[i, j] = temp; }
                var denominator = Math.Sqrt(h[j, j] * h[j, j] + h[j + 1, j] * h[j + 1, j]);
                if (denominator == 0) return Done(false, "The Arnoldi process broke down on a singular system.", NumericalStatus.Singular);
                cs[j] = h[j, j] / denominator; sn[j] = h[j + 1, j] / denominator;
                h[j, j] = denominator; h[j + 1, j] = 0;
                g[j + 1] = -sn[j] * g[j]; g[j] = cs[j] * g[j];
                var estimate = Math.Abs(g[j + 1]) / scale;
                history.Add(new(total, x.Length > 0 ? x[0] : 0, estimate, estimate));
                if (estimate <= tolerance.Threshold(0) || v.Count <= j + 1) break;
            }
            var y = new double[used];
            for (var i = used - 1; i >= 0; i--)
            {
                var s = g[i];
                for (var k = i + 1; k < used; k++) s -= h[i, k] * y[k];
                y[i] = s / h[i, i];
            }
            if (right)
            {
                var combination = new double[n];
                for (var i = 0; i < used; i++) for (var t = 0; t < n; t++) combination[t] += y[i] * v[i][t];
                var correction = M(combination);
                for (var t = 0; t < n; t++) x[t] += correction[t];
            }
            else
            {
                for (var i = 0; i < used; i++) for (var t = 0; t < n; t++) x[t] += y[i] * v[i][t];
            }
        }
        var final = Relative(apply, x, b);
        return Done(tolerance.Met(final, 0), "The iteration limit was reached.");
    }

    /// <summary>
    /// Conjugate gradients, preconditioned when M is given (Saad, Algorithm 9.1). A and M must be symmetric positive definite; a direction of
    /// non-positive curvature, or rᵀM⁻¹r ≤ 0, stops the run and says which.
    /// </summary>
    internal static KrylovResult CgCore(Func<double[], double[]> apply, IReadOnlyList<double> b, NumericalTolerance tolerance, NumericalBudget budget, IReadOnlyList<double>? start, IPreconditioner? preconditioner, string preconditionerName, string method)
    {
        var n = b.Count;
        var products = 0;
        var applications = 0;
        double[] A(double[] v) { products++; return apply(v); }
        double[] M(double[] v) { if (preconditioner is null) return v; applications++; return preconditioner.Apply(v); }
        var x = start is null ? new double[n] : [.. start];
        var ax0 = A(x);
        var r = new double[n];
        for (var i = 0; i < n; i++) r[i] = b[i] - ax0[i];
        var z = M(r);
        var p = (double[])z.Clone();
        var rz = Dot(r, z);
        var rr = Dot(r, r);
        var history = new List<IterationRecord>();
        var scale = Norm(b) is var nb && nb == 0 ? 1 : nb;
        KrylovResult Done(int iterations, bool done, string? failure = null, NumericalStatus status = NumericalStatus.MaxIterations)
            => Finish(apply, x, b, method, iterations, done, history, tolerance, PreconditionerSide.Left, preconditionerName, products, applications, failure, status);
        for (var k = 1; k <= Math.Min(budget.MaximumIterations, 10 * n + 10); k++)
        {
            if (Math.Sqrt(rr) / scale <= tolerance.Threshold(0)) return Done(k - 1, true);
            if (preconditioner is not null && !(rz > 0)) return Done(k - 1, false, "The preconditioner is not positive definite: rᵀM⁻¹r was not positive.", NumericalStatus.Unsupported);
            var ap = A(p);
            var curvature = Dot(p, ap);
            if (curvature <= 0) return Done(k, false, "The matrix is not positive definite: a search direction had non-positive curvature.", NumericalStatus.Unsupported);
            var alpha = rz / curvature;
            if (!double.IsFinite(alpha)) return Done(k, false, "The step length overflowed: the matrix is singular or nearly so.", NumericalStatus.Singular);
            for (var i = 0; i < n; i++) { x[i] += alpha * p[i]; r[i] -= alpha * ap[i]; }
            var next = Dot(r, r);
            history.Add(new(k, x.Length > 0 ? x[0] : 0, Math.Sqrt(next) / scale, Math.Sqrt(next) / scale));
            z = M(r);
            var nextRz = preconditioner is null ? next : Dot(r, z);
            var beta = nextRz / rz;
            rz = nextRz;
            rr = next;
            for (var i = 0; i < n; i++) p[i] = z[i] + beta * p[i];
        }
        return Done(history.Count, Math.Sqrt(rr) / scale <= tolerance.Threshold(0), "The iteration limit was reached.");
    }
}
