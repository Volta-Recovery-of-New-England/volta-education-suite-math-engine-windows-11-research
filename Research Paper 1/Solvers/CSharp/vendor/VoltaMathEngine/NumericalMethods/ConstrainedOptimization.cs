using System.Collections.Immutable;
using VoltaMathEngine.LinearAlgebra;

namespace VoltaMathEngine.NumericalMethods;

/// <summary>Constraints written as g(x) &lt;= 0 and h(x) = 0, with optional box bounds. Violation is measured the same way everywhere.</summary>
public sealed class ConstraintSet
{
    public ImmutableArray<Func<double[], double>> Inequalities { get; init; } = [];
    public ImmutableArray<Func<double[], double>> Equalities { get; init; } = [];
    public double[]? Lower { get; init; }
    public double[]? Upper { get; init; }

    /// <summary>The largest amount by which any constraint or bound is broken at x. Zero means feasible.</summary>
    public double Violation(double[] x)
    {
        var worst = 0.0;
        foreach (var g in Inequalities) worst = Math.Max(worst, g(x));
        foreach (var h in Equalities) worst = Math.Max(worst, Math.Abs(h(x)));
        for (var i = 0; i < x.Length; i++)
        {
            if (Lower is not null) worst = Math.Max(worst, Lower[i] - x[i]);
            if (Upper is not null) worst = Math.Max(worst, x[i] - Upper[i]);
        }
        return double.IsNaN(worst) ? double.PositiveInfinity : worst;
    }

    public bool IsFeasible(double[] x, double tolerance) => Violation(x) <= tolerance;

    public double[] Project(double[] x) => x.Select((v, i) => Math.Clamp(v, Lower is null ? double.NegativeInfinity : Lower[i], Upper is null ? double.PositiveInfinity : Upper[i])).ToArray();

    public string? Validate(int dimension)
    {
        if (Lower is not null && Lower.Length != dimension) return "The lower bounds must have one entry per variable.";
        if (Upper is not null && Upper.Length != dimension) return "The upper bounds must have one entry per variable.";
        if (Lower is not null && Upper is not null && Lower.Zip(Upper, static (l, u) => l > u).Any(static bad => bad)) return "A lower bound exceeds its upper bound; the feasible set is empty.";
        return null;
    }
}

/// <summary>Constrained minimization by projection (box bounds) and exterior penalty (general constraints), with an independent feasibility and optimality check.</summary>
public static class ConstrainedOptimizers
{
    private static double Norm(double[] v) => Math.Sqrt(v.Sum(static t => t * t));

    /// <summary>Projected gradient for box-bounded problems. Stationarity is the size of the projected gradient step, which is zero exactly at a constrained stationary point.</summary>
    public static NumericalOutcome<OptimumPoint> ProjectedGradient(Func<double[], double> f, Func<double[], double[]>? gradient, ConstraintSet bounds, double[] start, NumericalTolerance tolerance, NumericalBudget budget)
    {
        const string method = "projected gradient";
        if (Outcomes.Validate(tolerance, budget) is { } problem) return NumericalOutcome<OptimumPoint>.Refused(NumericalStatus.InvalidArgument, method, problem, tolerance);
        if (start.Length == 0 || start.Any(static v => !double.IsFinite(v))) return NumericalOutcome<OptimumPoint>.Refused(NumericalStatus.InvalidArgument, method, "The starting point must be non-empty and finite.", tolerance);
        if (bounds.Validate(start.Length) is { } boundProblem) return NumericalOutcome<OptimumPoint>.Refused(NumericalStatus.Infeasible, method, boundProblem, tolerance);
        if (bounds.Inequalities.Length + bounds.Equalities.Length > 0) return NumericalOutcome<OptimumPoint>.Refused(NumericalStatus.Unsupported, method, "Projection handles box bounds only; use the penalty method for general constraints.", tolerance);
        var grad = gradient ?? (x => FiniteDifferences.Gradient(f, x).Value ?? Enumerable.Repeat(double.NaN, x.Length).ToArray());
        var x = bounds.Project(start);
        var history = new List<IterationRecord>();
        var fx = f(x);
        var evaluations = 1;
        if (!double.IsFinite(fx)) return NumericalOutcome<OptimumPoint>.Refused(NumericalStatus.NonFinite, method, "The objective is not finite at the projected starting point.", tolerance);
        for (var k = 1; k <= budget.MaximumIterations; k++)
        {
            var g = grad(x);
            var stationarity = Norm(bounds.Project(x.Zip(g, static (xi, gi) => xi - gi).ToArray()).Zip(x, static (a, b) => a - b).ToArray());
            history.Add(new(k, fx, stationarity, stationarity));
            if (!double.IsFinite(stationarity)) return Finish(f, grad, x, method, k, evaluations, false, history, tolerance, "The gradient is not finite.", NumericalStatus.NonFinite, bounds);
            if (tolerance.Met(stationarity, 0)) return Finish(f, grad, x, method, k, evaluations, true, history, tolerance, null, NumericalStatus.Converged, bounds);
            var step = 1.0;
            var accepted = false;
            for (var halving = 0; halving < 60; halving++)
            {
                var trial = bounds.Project(x.Zip(g, (xi, gi) => xi - step * gi).ToArray());
                var ft = f(trial); evaluations++;
                if (evaluations > budget.MaximumEvaluations) return Finish(f, grad, x, method, k, evaluations, false, history, tolerance, "The evaluation limit was reached.", NumericalStatus.EvaluationLimit, bounds);
                var decrease = g.Zip(x.Zip(trial, static (a, b) => a - b), static (gi, di) => gi * di).Sum();
                if (double.IsFinite(ft) && ft <= fx - 1e-4 * decrease) { x = trial; fx = ft; accepted = true; break; }
                step /= 2;
            }
            if (!accepted) return Finish(f, grad, x, method, k, evaluations, false, history, tolerance, "No projected step gave a sufficient decrease.", NumericalStatus.Stagnated, bounds);
        }
        return Finish(f, grad, x, method, budget.MaximumIterations, evaluations, false, history, tolerance, "The iteration limit was reached.", NumericalStatus.MaxIterations, bounds);
    }

    private static NumericalOutcome<OptimumPoint> Finish(Func<double[], double> f, Func<double[], double[]> grad, double[] x, string method, int iterations, int evaluations, bool converged, List<IterationRecord> history, NumericalTolerance tolerance, string? failure, NumericalStatus failureStatus, ConstraintSet constraints)
    {
        var g = grad(x);
        var violation = constraints.Violation(x);
        var point = new OptimumPoint(x, f(x), g, Norm(g));
        var note = converged ? $"A constrained stationary point. Largest constraint violation: {violation:G3}." : failure;
        return new(converged ? NumericalStatus.Converged : failureStatus, point, method, iterations, evaluations, history.Count > 0 ? history[^1].Error : double.NaN, NumericalErrorKind.Estimate, violation, [.. history], tolerance, note);
    }

    /// <summary>
    /// Quadratic exterior penalty: minimize f + (mu/2) * (sum of squared violations) for increasing mu, warm-starting each round. The result is
    /// checked against the constraints afterwards and is reported as infeasible if the violation is above <paramref name="feasibilityTolerance"/>.
    /// </summary>
    public static NumericalOutcome<OptimumPoint> Penalty(Func<double[], double> f, Func<double[], double[]>? gradient, ConstraintSet constraints, double[] start, double feasibilityTolerance, NumericalTolerance tolerance, NumericalBudget budget)
    {
        const string method = "quadratic penalty";
        if (Outcomes.Validate(tolerance, budget) is { } problem) return NumericalOutcome<OptimumPoint>.Refused(NumericalStatus.InvalidArgument, method, problem, tolerance);
        if (!(feasibilityTolerance > 0) || start.Length == 0 || start.Any(static v => !double.IsFinite(v))) return NumericalOutcome<OptimumPoint>.Refused(NumericalStatus.InvalidArgument, method, "The feasibility tolerance must be positive and the starting point finite and non-empty.", tolerance);
        if (constraints.Validate(start.Length) is { } boundProblem) return NumericalOutcome<OptimumPoint>.Refused(NumericalStatus.Infeasible, method, boundProblem, tolerance);
        var x = (double[])start.Clone();
        var history = new List<IterationRecord>();
        var mu = 10.0;
        var evaluations = 0;
        for (var round = 1; round <= 12; round++)
        {
            var current = mu;
            double Penalized(double[] p)
            {
                var value = f(p);
                var sum = 0.0;
                foreach (var g in constraints.Inequalities) { var v = Math.Max(0, g(p)); sum += v * v; }
                foreach (var h in constraints.Equalities) { var v = h(p); sum += v * v; }
                for (var i = 0; i < p.Length; i++)
                {
                    if (constraints.Lower is not null) { var v = Math.Max(0, constraints.Lower[i] - p[i]); sum += v * v; }
                    if (constraints.Upper is not null) { var v = Math.Max(0, p[i] - constraints.Upper[i]); sum += v * v; }
                }
                return value + current / 2 * sum;
            }
            var inner = Optimizers.Bfgs(Penalized, null, x, new NumericalTolerance(Math.Max(1e-9, tolerance.Absolute), 0), budget);
            if (inner.Value is null) return NumericalOutcome<OptimumPoint>.Refused(inner.Status, method, "The inner minimization failed: " + inner.Diagnostic, tolerance);
            evaluations += inner.Evaluations;
            x = inner.Value.X;
            var violation = constraints.Violation(x);
            history.Add(new(round, f(x), violation, violation));
            if (violation <= feasibilityTolerance)
            {
                var g = (gradient ?? (p => FiniteDifferences.Gradient(f, p).Value!))(x);
                return new(NumericalStatus.Converged, new OptimumPoint(x, f(x), g, Norm(g)), method, round, evaluations, violation, NumericalErrorKind.Estimate, violation, [.. history], tolerance,
                    $"Feasible to {violation:G3} with penalty weight {mu:G3}. The objective is slightly below the true constrained optimum unless the constraints are active at it exactly; check optimality with the KKT report.");
            }
            mu *= 10;
        }
        return new(NumericalStatus.Infeasible, new OptimumPoint(x, f(x), [], double.NaN), method, history.Count, evaluations, history[^1].Error, NumericalErrorKind.Estimate, history[^1].Residual, [.. history], tolerance,
            "The penalty weight reached 1e12 without the constraints being satisfied to the feasibility tolerance; the problem may be infeasible.");
    }
}

/// <summary>First-order optimality check. Multipliers for the active constraints are fitted by least squares and the residuals are reported as they are.</summary>
public static class KktConditions
{
    public sealed record Report(bool Stationary, bool PrimalFeasible, bool DualFeasible, bool ComplementarySlack, double StationarityResidual, double PrimalViolation, ImmutableArray<double> InequalityMultipliers, ImmutableArray<double> EqualityMultipliers, string? Diagnostic)
    {
        public bool Satisfied => Stationary && PrimalFeasible && DualFeasible && ComplementarySlack;
    }

    public static Report Verify(Func<double[], double> f, ConstraintSet constraints, double[] x, double tolerance)
    {
        var gradient = FiniteDifferences.Gradient(f, x).Value;
        if (gradient is null) return new(false, false, false, false, double.NaN, double.NaN, [], [], "The objective gradient could not be formed at this point.");
        var violation = constraints.Violation(x);
        var active = new List<(int Index, double[] Gradient)>();
        for (var i = 0; i < constraints.Inequalities.Length; i++)
            if (Math.Abs(constraints.Inequalities[i](x)) <= tolerance) active.Add((i, FiniteDifferences.Gradient(constraints.Inequalities[i], x).Value!));
        var equalityGradients = constraints.Equalities.Select(h => FiniteDifferences.Gradient(h, x).Value!).ToList();
        var columns = active.Select(static a => a.Gradient).Concat(equalityGradients).ToList();
        var multipliers = new double[columns.Count];
        var residual = Norm(gradient);
        if (columns.Count > 0)
        {
            var system = DenseMatrix.FromColumns(columns);
            var fit = DenseSpectral.LeastSquaresSvd(system, gradient.Select(static v => -v).ToArray());
            if (fit.Value is null) return new(false, violation <= tolerance, false, false, double.NaN, violation, [], [], fit.Diagnostic ?? "The multipliers could not be fitted.");
            multipliers = fit.Value.Estimate;
            var combined = new double[x.Length];
            for (var c = 0; c < columns.Count; c++) for (var i = 0; i < x.Length; i++) combined[i] += multipliers[c] * columns[c][i];
            residual = Norm(gradient.Zip(combined, static (a, b) => a + b).ToArray());
        }
        var inequalityMultipliers = Enumerable.Repeat(0.0, constraints.Inequalities.Length).ToArray();
        for (var a = 0; a < active.Count; a++) inequalityMultipliers[active[a].Index] = multipliers[a];
        var equalityMultipliers = multipliers.Skip(active.Count).ToArray();
        var dualFeasible = inequalityMultipliers.All(m => m >= -tolerance);
        var slack = constraints.Inequalities.Select((g, i) => Math.Abs(inequalityMultipliers[i] * g(x))).All(v => v <= tolerance);
        var scale = Math.Max(1, Norm(gradient));
        return new(residual <= tolerance * scale, violation <= tolerance, dualFeasible, slack, residual, violation, [.. inequalityMultipliers], [.. equalityMultipliers],
            constraints.Lower is not null || constraints.Upper is not null ? "Box bounds are checked for feasibility but their multipliers are not part of this report." : null);
    }

    private static double Norm(double[] v) => Math.Sqrt(v.Sum(static t => t * t));
}
