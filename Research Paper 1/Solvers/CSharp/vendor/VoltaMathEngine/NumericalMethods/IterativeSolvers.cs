using VoltaMathEngine.LinearAlgebra;

namespace VoltaMathEngine.NumericalMethods;

/// <summary>
/// Iterative solvers for A x = b. Convergence is judged on the relative residual ||b - A x|| / ||b||, which is recomputed from the iterate rather than
/// carried along, so the figure reported is the one the caller could check.
/// </summary>
public static class IterativeSolvers
{
    private static string? Check(DenseMatrix a, IReadOnlyList<double> b, NumericalTolerance tolerance, NumericalBudget budget)
    {
        if (Outcomes.Validate(tolerance, budget) is { } problem) return problem;
        if (!a.IsSquare) return "The matrix must be square.";
        if (a.Rows != b.Count) return "The right-hand side must have one entry per row.";
        for (var i = 0; i < a.Rows; i++) for (var j = 0; j < a.Columns; j++) if (!double.IsFinite(a[i, j])) return "The matrix contains a value that is not finite.";
        return b.Any(static v => !double.IsFinite(v)) ? "The right-hand side contains a value that is not finite." : null;
    }

    private static double Norm(IReadOnlyList<double> v) => Math.Sqrt(v.Sum(static x => x * x));

    private static double Dot(double[] u, double[] v) { var s = 0.0; for (var i = 0; i < u.Length; i++) s += u[i] * v[i]; return s; }

    private static double RelativeResidual(DenseMatrix a, double[] x, IReadOnlyList<double> b)
    {
        var ax = a.Multiply(x);
        var r = 0.0;
        for (var i = 0; i < b.Count; i++) r += (b[i] - ax[i]) * (b[i] - ax[i]);
        var scale = Norm(b);
        return Math.Sqrt(r) / (scale == 0 ? 1 : scale);
    }

    private static NumericalOutcome<double[]> Finish(DenseMatrix a, double[] x, IReadOnlyList<double> b, string method, int iterations, bool done, List<IterationRecord> history, NumericalTolerance tolerance, string? failure = null, NumericalStatus failureStatus = NumericalStatus.MaxIterations)
    {
        var residual = RelativeResidual(a, x, b);
        var met = done && tolerance.Met(residual, 0);
        var status = met ? NumericalStatus.Converged : done ? NumericalStatus.Stagnated : failureStatus;
        var message = met ? null : failure ?? "The recomputed residual did not meet the tolerance.";
        return new(status, x, method, iterations, iterations, residual, NumericalErrorKind.Estimate, residual, [.. history], tolerance, message);
    }

    /// <summary>Jacobi iteration. Converges for strictly diagonally dominant matrices; for others it may diverge, and the run says so.</summary>
    public static NumericalOutcome<double[]> Jacobi(DenseMatrix a, IReadOnlyList<double> b, NumericalTolerance tolerance, NumericalBudget budget, IReadOnlyList<double>? start = null)
        => Stationary(a, b, tolerance, budget, start, gaussSeidel: false);

    public static NumericalOutcome<double[]> GaussSeidel(DenseMatrix a, IReadOnlyList<double> b, NumericalTolerance tolerance, NumericalBudget budget, IReadOnlyList<double>? start = null)
        => Stationary(a, b, tolerance, budget, start, gaussSeidel: true);

    private static NumericalOutcome<double[]> Stationary(DenseMatrix a, IReadOnlyList<double> b, NumericalTolerance tolerance, NumericalBudget budget, IReadOnlyList<double>? start, bool gaussSeidel)
    {
        var method = gaussSeidel ? "gauss-seidel" : "jacobi";
        if (Check(a, b, tolerance, budget) is { } problem) return NumericalOutcome<double[]>.Refused(NumericalStatus.InvalidArgument, method, problem, tolerance);
        var n = a.Rows;
        for (var i = 0; i < n; i++) if (a[i, i] == 0) return NumericalOutcome<double[]>.Refused(NumericalStatus.Singular, method, $"Row {i} has a zero diagonal entry; reorder the equations first.", tolerance);
        if (start is not null && start.Count != n) return NumericalOutcome<double[]>.Refused(NumericalStatus.InvalidArgument, method, "The starting vector must have one entry per row.", tolerance);
        var dominant = Enumerable.Range(0, n).All(i => Math.Abs(a[i, i]) > Enumerable.Range(0, n).Where(j => j != i).Sum(j => Math.Abs(a[i, j])));
        var x = start is null ? new double[n] : [.. start];
        var history = new List<IterationRecord>();
        for (var k = 1; k <= budget.MaximumIterations; k++)
        {
            var next = gaussSeidel ? x : new double[n];
            for (var i = 0; i < n; i++)
            {
                var sum = b[i];
                for (var j = 0; j < n; j++) if (j != i) sum -= a[i, j] * x[j];
                next[i] = sum / a[i, i];
            }
            x = next;
            if (x.Any(static v => !double.IsFinite(v))) return Finish(a, x, b, method, k, false, history, tolerance, "The iterate overflowed; the method diverges for this matrix.", NumericalStatus.Diverged);
            var relative = RelativeResidual(a, x, b);
            history.Add(new(k, x.Length > 0 ? x[0] : 0, relative, relative));
            if (tolerance.Met(relative, 0)) return Finish(a, x, b, method, k, true, history, tolerance);
        }
        return Finish(a, x, b, method, budget.MaximumIterations, false, history, tolerance, dominant ? "The iteration limit was reached." : "The iteration limit was reached; the matrix is not strictly diagonally dominant, so convergence was never guaranteed.");
    }

    /// <summary>Conjugate gradient for symmetric positive definite systems. A matrix that fails the symmetry test is refused, not used anyway.</summary>
    public static NumericalOutcome<double[]> ConjugateGradient(DenseMatrix a, IReadOnlyList<double> b, NumericalTolerance tolerance, NumericalBudget budget, IReadOnlyList<double>? start = null)
    {
        const string method = "conjugate gradient";
        if (Check(a, b, tolerance, budget) is { } problem) return NumericalOutcome<double[]>.Refused(NumericalStatus.InvalidArgument, method, problem, tolerance);
        if (!a.IsSymmetric()) return NumericalOutcome<double[]>.Refused(NumericalStatus.Unsupported, method, "Conjugate gradient needs a symmetric matrix.", tolerance);
        return KrylovSolvers.CgCore(a.Multiply, b, tolerance, budget, start, null, "none", method).Outcome;
    }

    /// <summary>GMRES with restarts, built on Arnoldi and Givens rotations. Works for general nonsingular systems.</summary>
    public static NumericalOutcome<double[]> Gmres(DenseMatrix a, IReadOnlyList<double> b, NumericalTolerance tolerance, NumericalBudget budget, int restart = 30, IReadOnlyList<double>? start = null)
    {
        const string method = "gmres";
        if (Check(a, b, tolerance, budget) is { } problem) return NumericalOutcome<double[]>.Refused(NumericalStatus.InvalidArgument, method, problem, tolerance);
        return KrylovSolvers.GmresCore(a.Multiply, b, tolerance, budget, restart, start, null, PreconditionerSide.Right, "none", method).Outcome;
    }

    /// <summary>Solves with LU, then repeatedly solves for the correction to the recomputed residual. Reports whether refinement improved the answer.</summary>
    public static NumericalOutcome<double[]> IterativeRefinement(DenseMatrix a, IReadOnlyList<double> b, NumericalTolerance tolerance, NumericalBudget budget)
    {
        const string method = "iterative refinement";
        if (Check(a, b, tolerance, budget) is { } problem) return NumericalOutcome<double[]>.Refused(NumericalStatus.InvalidArgument, method, problem, tolerance);
        var lu = a.LuDecomposition();
        if (!lu.IsOk) return NumericalOutcome<double[]>.Refused(NumericalStatus.Singular, method, lu.Diagnostic ?? "The matrix is singular to working precision.", tolerance);
        var first = lu.Value!.Solve(a, b);
        if (!first.IsOk) return NumericalOutcome<double[]>.Refused(NumericalStatus.Singular, method, first.Diagnostic ?? "The solve failed.", tolerance);
        var x = first.Value!;
        var history = new List<IterationRecord>();
        var before = RelativeResidual(a, x, b);
        var current = before;
        for (var k = 1; k <= Math.Min(budget.MaximumIterations, 10); k++)
        {
            if (tolerance.Met(current, 0)) break;
            var r = b.Zip(a.Multiply(x), static (bi, ai) => bi - ai).ToArray();
            var correction = lu.Value.Solve(a, r);
            if (!correction.IsOk) break;
            var candidate = x.Zip(correction.Value!, static (xi, di) => xi + di).ToArray();
            var improved = RelativeResidual(a, candidate, b);
            history.Add(new(k, 0, improved, improved));
            if (improved >= current) break;
            x = candidate; current = improved;
        }
        var condition = DenseSpectral.ConditionNumber(a);
        var unreliable = condition * 2.220446049250313e-16 >= 1;
        var note = (unreliable ? $"The condition number is about {condition:G3}, so double-precision refinement cannot be trusted: a small residual does not mean a small error in x. " : "")
            + (current < before ? $"Refinement reduced the relative residual from {before:G3} to {current:G3}." : "Refinement did not improve the relative residual.");
        var done = tolerance.Met(current, 0) && !unreliable;
        return new(done ? NumericalStatus.Converged : NumericalStatus.Stagnated, x, method, history.Count, history.Count + 1, current, NumericalErrorKind.Estimate, current, [.. history], tolerance, note);
    }

    /// <summary>The quality report for a candidate solution: residuals, backward error and the condition number of the system.</summary>
    public static SolveQuality Quality(DenseMatrix a, IReadOnlyList<double> x, IReadOnlyList<double> b)
    {
        var ax = a.Multiply(x);
        var residual = Norm(b.Zip(ax, static (bi, ai) => bi - ai).ToArray());
        var denominator = a.NormInfinity() * x.Max(static v => Math.Abs(v)) + b.Max(static v => Math.Abs(v));
        var backward = denominator == 0 ? 0 : b.Zip(ax, static (bi, ai) => Math.Abs(bi - ai)).Max() / denominator;
        var condition = DenseSpectral.ConditionNumber(a);
        return new(residual, residual / (Norm(b) == 0 ? 1 : Norm(b)), backward, condition, condition > 1e8 ? "The system is ill-conditioned: expect to lose about " + Math.Floor(Math.Log10(condition)) + " digits." : null);
    }
}

public sealed record SolveQuality(double ResidualNorm, double RelativeResidual, double BackwardError, double ConditionNumber, string? Warning);
