using VoltaMathEngine.LinearAlgebra;

namespace VoltaMathEngine.NumericalMethods;

/// <summary>
/// Newton's method for square nonlinear systems F(x) = 0 with F : Rⁿ → Rⁿ. Each step solves J(x)·Δ = −F(x) by LU with partial pivoting and then
/// backtracks on ‖F‖ (halving the step until the residual decreases sufficiently), so a poor start does not throw the iterate away. Without an
/// analytic Jacobian a central-difference Jacobian is used and the method name and diagnostic say so.
/// </summary>
/// <remarks>
/// Convergence is claimed on one of two criteria, and the diagnostic names which one held:
/// <list type="bullet">
/// <item>residual: ‖F(x)‖₂ ≤ <c>tolerance.Absolute + tolerance.Relative·‖F(x₀)‖₂</c>;</item>
/// <item>step: a full (undamped) Newton step with ‖Δ‖₂ ≤ <c>tolerance.Absolute + tolerance.Relative·‖x‖₂</c> that did not increase the residual.</item>
/// </list>
/// A damped step is never taken as convergence however small it is. History rows record, per iteration, the accepted damping factor (Value), the
/// norm of the full Newton step (Error) and ‖F‖₂ before the step (Residual). Evaluations count calls of F, including those made by finite
/// differences; calls of an analytic Jacobian are not counted against the evaluation budget.
/// </remarks>
public static class NonlinearSystems
{
    /// <summary>Dense LU limits the dimension; beyond this a sparse or matrix-free solver is needed.</summary>
    public const int MaximumDimension = 1024;

    private const double SufficientDecrease = 1e-4;
    private const int MaximumHalvings = 30;

    /// <summary>The central-difference step factor, the cube root of machine epsilon (as in the scalar Newton method).</summary>
    private const double DifferenceStep = 6.055454452393343e-6;

    public static NumericalOutcome<double[]> Newton(Func<double[], double[]> residual, Func<double[], double[,]>? jacobian, double[] start,
        NumericalTolerance tolerance, NumericalBudget budget)
    {
        ArgumentNullException.ThrowIfNull(residual);
        ArgumentNullException.ThrowIfNull(start);
        var finiteDifference = jacobian is null;
        var method = finiteDifference ? "newton-system (central-difference jacobian)" : "newton-system";
        if (Outcomes.Validate(tolerance, budget) is { } problem) return NumericalOutcome<double[]>.Refused(NumericalStatus.InvalidArgument, method, problem, tolerance);
        if (start.Length == 0 || start.Any(static v => !double.IsFinite(v)))
            return NumericalOutcome<double[]>.Refused(NumericalStatus.InvalidArgument, method, "The starting point must be non-empty and finite.", tolerance);
        if (start.Length > MaximumDimension)
            return NumericalOutcome<double[]>.Refused(NumericalStatus.Unsupported, method, $"The dense Newton solver is limited to {MaximumDimension} unknowns.", tolerance);

        var n = start.Length;
        var counter = new VectorProbe(residual, n, budget.MaximumEvaluations);
        var history = new List<IterationRecord>();
        var x = (double[])start.Clone();
        var label = finiteDifference ? " The Jacobian was formed by central differences, so it is accurate to roughly 1e-10 relative; supply an analytic Jacobian for full accuracy." : "";
        NumericalOutcome<double[]> Finish(NumericalStatus status, double error, double residualNorm, string diagnostic) =>
            new(status, (double[])x.Clone(), method, history.Count, counter.Count, error, double.IsFinite(error) ? NumericalErrorKind.Estimate : NumericalErrorKind.None,
                residualNorm, [.. history], tolerance, diagnostic + label);

        double[] fx;
        try { fx = counter.Eval(x); }
        catch (BudgetExceededException) { return Finish(NumericalStatus.EvaluationLimit, double.NaN, double.NaN, "The evaluation limit was reached before the first residual."); }
        catch (NonFiniteValueException) { return Finish(NumericalStatus.NonFinite, double.NaN, double.NaN, "The residual is not finite at the starting point."); }
        catch (DimensionException e) { return Finish(NumericalStatus.InvalidArgument, double.NaN, double.NaN, e.Message); }

        var norm = Norm(fx);
        var residualThreshold = tolerance.Threshold(norm);
        var lastStep = double.NaN;
        try
        {
            for (var iteration = 1; iteration <= budget.MaximumIterations; iteration++)
            {
                if (norm <= residualThreshold)
                    return Finish(NumericalStatus.Converged, lastStep, norm, $"The residual norm {norm:G3} met the residual criterion {residualThreshold:G3}.");

                var j = finiteDifference ? CentralDifferenceJacobianColumns(counter, x) : CheckedJacobian(jacobian!, x, n);
                if (j is null) return Finish(NumericalStatus.NonFinite, lastStep, norm, "The Jacobian is not finite, or not n × n, at the current iterate.");
                var matrix = new DenseMatrix(n, n, Flatten(j));
                var lu = matrix.LuDecomposition(LinearTolerance.PrecisionFloor);
                if (!lu.IsOk)
                    return Finish(NumericalStatus.Singular, lastStep, norm, "The Jacobian is singular at the current iterate, so the Newton step is undefined: " + lu.Diagnostic);
                var solved = lu.Value!.Solve(matrix, fx.Select(static v => -v).ToArray());
                if (!solved.IsOk || solved.Value!.Any(static v => !double.IsFinite(v)))
                    return Finish(NumericalStatus.Singular, lastStep, norm, "The Newton step could not be solved for: " + (solved.Diagnostic ?? "non-finite step"));
                var step = solved.Value!;
                var stepNorm = Norm(step);
                lastStep = stepNorm;

                // backtracking on the residual norm; a non-finite trial is a rejected step, not an error
                var alpha = 1.0;
                double[]? accepted = null;
                double[]? acceptedResidual = null;
                var acceptedNorm = double.NaN;
                for (var halving = 0; halving <= MaximumHalvings; halving++)
                {
                    var trial = new double[n];
                    for (var i = 0; i < n; i++) trial[i] = x[i] + alpha * step[i];
                    var ft = counter.TryEval(trial);
                    if (ft is not null)
                    {
                        var tn = Norm(ft);
                        if (tn <= (1 - SufficientDecrease * alpha) * norm || (alpha == 1 && tolerance.Met(stepNorm, Norm(x)) && tn <= norm))
                        {
                            accepted = trial; acceptedResidual = ft; acceptedNorm = tn;
                            break;
                        }
                    }
                    alpha /= 2;
                }
                history.Add(new(iteration, accepted is null ? 0 : alpha, stepNorm, norm));
                if (accepted is null)
                    return Finish(NumericalStatus.Stagnated, stepNorm, norm,
                        "No damped step reduced the residual norm; the iterate may be near a local minimum of ‖F‖ that is not a root, or the Jacobian may be inaccurate.");
                var full = alpha == 1;
                var previousNorm = norm;
                x = accepted; fx = acceptedResidual!; norm = acceptedNorm;
                if (norm <= residualThreshold)
                    return Finish(NumericalStatus.Converged, stepNorm, norm, $"The residual norm {norm:G3} met the residual criterion {residualThreshold:G3}.");
                if (full && tolerance.Met(stepNorm, Norm(x)) && norm <= previousNorm)
                    return Finish(NumericalStatus.Converged, stepNorm, norm, $"A full Newton step of norm {stepNorm:G3} met the step criterion {tolerance.Threshold(Norm(x)):G3} without increasing the residual.");
            }
        }
        catch (BudgetExceededException) { return Finish(NumericalStatus.EvaluationLimit, lastStep, norm, "The evaluation limit was reached before either convergence criterion was met."); }
        catch (NonFiniteValueException) { return Finish(NumericalStatus.NonFinite, lastStep, norm, "The residual was not finite while forming the finite-difference Jacobian."); }
        catch (DimensionException e) { return Finish(NumericalStatus.InvalidArgument, lastStep, norm, e.Message); }
        return Finish(NumericalStatus.MaxIterations, lastStep, norm, "The iteration limit was reached before either convergence criterion was met.");
    }

    /// <summary>
    /// The central-difference Jacobian of <paramref name="residual"/> at <paramref name="x"/>, column by column; the residual may be rectangular. Null when
    /// a value is not finite. Exposed so callers that border a Jacobian (continuation, extended systems) difference with the same step rule.
    /// </summary>
    public static double[,]? FiniteDifferenceJacobian(Func<double[], double[]> residual, double[] x)
    {
        ArgumentNullException.ThrowIfNull(residual);
        ArgumentNullException.ThrowIfNull(x);
        try
        {
            var probe = new VectorProbe(residual, -1, int.MaxValue);
            return CentralDifferenceJacobianColumns(probe, x);
        }
        catch (Exception e) when (e is NonFiniteValueException or DimensionException) { return null; }
    }

    private static double[,] CentralDifferenceJacobianColumns(VectorProbe probe, double[] x)
    {
        var n = x.Length;
        double[,]? j = null;
        var work = (double[])x.Clone();
        for (var column = 0; column < n; column++)
        {
            var h = DifferenceStep * Math.Max(1, Math.Abs(x[column]));
            work[column] = x[column] + h;
            var up = probe.Eval(work);
            work[column] = x[column] - h;
            var down = probe.Eval(work);
            work[column] = x[column];
            j ??= new double[up.Length, n];
            var width = (x[column] + h) - (x[column] - h);
            for (var row = 0; row < up.Length; row++) j[row, column] = (up[row] - down[row]) / width;
        }
        return j!;
    }

    private static double[,]? CheckedJacobian(Func<double[], double[,]> jacobian, double[] x, int n)
    {
        var j = jacobian((double[])x.Clone());
        if (j is null || j.GetLength(0) != n || j.GetLength(1) != n) return null;
        foreach (var v in j) if (!double.IsFinite(v)) return null;
        return j;
    }

    private static IEnumerable<double> Flatten(double[,] m)
    {
        for (var i = 0; i < m.GetLength(0); i++)
            for (var k = 0; k < m.GetLength(1); k++) yield return m[i, k];
    }

    private static double Norm(double[] v)
    {
        var scale = 0.0;
        foreach (var t in v) scale = Math.Max(scale, Math.Abs(t));
        if (scale == 0 || !double.IsFinite(scale)) return scale;
        var sum = 0.0;
        foreach (var t in v) { var r = t / scale; sum += r * r; }
        return scale * Math.Sqrt(sum);
    }

    private sealed class DimensionException(string message) : Exception(message);

    /// <summary>Counts residual evaluations against the budget and rejects non-finite or wrongly sized values.</summary>
    private sealed class VectorProbe(Func<double[], double[]> function, int dimension, int limit)
    {
        public int Count { get; private set; }

        public double[] Eval(double[] x)
        {
            if (++Count > limit) throw new BudgetExceededException();
            var y = function((double[])x.Clone());
            if (y is null || (dimension >= 0 && y.Length != dimension))
                throw new DimensionException($"The residual must return {dimension} values, one per unknown, for a square system.");
            foreach (var v in y) if (!double.IsFinite(v)) throw new NonFiniteValueException(double.NaN);
            return y;
        }

        /// <summary>A trial point whose residual is not finite returns null; the budget and dimension checks still throw.</summary>
        public double[]? TryEval(double[] x)
        {
            try { return Eval(x); }
            catch (NonFiniteValueException) { return null; }
        }
    }
}
