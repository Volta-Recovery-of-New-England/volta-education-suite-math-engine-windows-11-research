using System.Collections.Immutable;
using System.Globalization;

namespace VoltaMathEngine.Optimization.QuasiNewton;

/// <summary>
/// Line-search quasi-Newton minimization: L-BFGS (the two-loop direction from the last m curvature pairs on the base γI, γ = sᵀy/yᵀy of the newest
/// pair) and full-memory BFGS (a dense inverse Hessian, scaled by sᵀy/yᵀy before its first update). Both use the same strong Wolfe search, the same
/// pair admission test and the same termination rules, so their runs are comparable. When the search fails the run restarts once along −∇f with the
/// memory cleared, and stops if that fails too.
/// Termination, after each accepted step and in this order: ‖∇f‖∞ ≤ τ_g (the only exit that claims first-order stationarity), then the relative
/// decrease over the window, then the step size. Iteration and evaluation limits and line-search failure are reported where they happen and are
/// never labelled stationary. A stationary point may be a saddle: nothing here classifies it.
/// Bound-constrained minimization (L-BFGS-B) is in LimitedMemoryBfgsBounded.cs and shares the pair test, the search and the termination order.
/// </summary>
internal static partial class LimitedMemoryBfgs
{
    internal const string LimitedName = "lbfgs";
    internal const string DenseName = "bfgs";
    internal const string BoundedName = "lbfgsb";

    /// <summary>Full-memory BFGS stores an n × n matrix, so it is limited to this many variables, as the engine's other BFGS is.</summary>
    internal const int DenseLimit = 256;

    /// <summary>The largest memory accepted; more pairs than this are never stored.</summary>
    internal const int MemoryLimit = 1 << 20;

    internal static QuasiNewtonResult Minimize(Func<double[], ObjectiveValue?>? objective, double[] start, QuasiNewtonOptions options)
        => Run(LimitedName, objective, start, options);

    internal static QuasiNewtonResult MinimizeDense(Func<double[], ObjectiveValue?>? objective, double[] start, QuasiNewtonOptions options)
        => Run(DenseName, objective, start, options);

    /// <summary>Why the bounds are not usable, or null: each pair must have ℓᵢ ≤ uᵢ, neither may be NaN, and ℓᵢ may not be +∞ nor uᵢ −∞.</summary>
    internal static string? BoundsProblem(double[] lower, double[] upper, int n)
    {
        if (lower.Length != n || upper.Length != n) return $"give one lower and one upper bound per variable ({n} each)";
        for (var i = 0; i < n; i++)
        {
            if (double.IsNaN(lower[i]) || double.IsNaN(upper[i])) return $"bound {i + 1} is not a number";
            if (lower[i] > upper[i]) return $"the bounds are infeasible: ℓ{Sub(i + 1)} = {Format(lower[i])} > u{Sub(i + 1)} = {Format(upper[i])}";
            if (double.IsPositiveInfinity(lower[i]) || double.IsNegativeInfinity(upper[i])) return $"the bounds are infeasible: coordinate {i + 1} has no finite value between them";
        }
        return null;
    }

    /// <summary>The projection of x onto the box [ℓ, u], coordinate by coordinate.</summary>
    internal static double[] Project(double[] x, double[] lower, double[] upper)
    {
        var p = new double[x.Length];
        for (var i = 0; i < x.Length; i++) p[i] = Math.Min(Math.Max(x[i], lower[i]), upper[i]);
        return p;
    }

    /// <summary>‖P(x − g) − x‖∞, which vanishes exactly at a first-order stationary point of min f on the box.</summary>
    internal static double ProjectedGradientNorm(double[] x, double[] g, double[] lower, double[] upper)
    {
        var norm = 0.0;
        for (var i = 0; i < x.Length; i++) norm = Math.Max(norm, Math.Abs(Math.Min(Math.Max(x[i] - g[i], lower[i]), upper[i]) - x[i]));
        return norm;
    }

    internal static double InfinityNorm(double[] v)
    {
        var norm = 0.0;
        foreach (var t in v) norm = Math.Max(norm, Math.Abs(t));
        return norm;
    }

    internal static string? StartProblem(double[] start)
        => start.Length == 0 || start.Any(static v => !double.IsFinite(v)) ? "the starting point must be non-empty and finite" : null;

    private static QuasiNewtonResult Run(string method, Func<double[], ObjectiveValue?>? objective, double[] start, QuasiNewtonOptions options)
    {
        if (objective is null) return QuasiNewtonResult.Refusal(method, QuasiNewtonCodes.GradientRequired, "the method needs the gradient of the objective, and none was supplied; it does not fall back to finite differences", options);
        if (options.Problem() is { } problem) return QuasiNewtonResult.Refusal(method, QuasiNewtonCodes.InvalidOption, problem, options);
        if (options.Bounded) return QuasiNewtonResult.Refusal(method, QuasiNewtonCodes.InvalidOption, $"{method} is unconstrained; bounds need the bounded method", options);
        if (StartProblem(start) is { } bad) return QuasiNewtonResult.Refusal(method, QuasiNewtonCodes.InvalidStart, bad, options);
        var n = start.Length;
        var dense = method == DenseName;
        if (dense && n > DenseLimit) return QuasiNewtonResult.Refusal(method, QuasiNewtonCodes.Dimension, $"BFGS stores a dense {n} × {n} matrix and is limited to {DenseLimit} variables; use L-BFGS", options);

        var evaluations = 0;
        ObjectiveValue? Eval(double[] point)
        {
            evaluations++;
            var value = objective(point);
            return value is { } v && double.IsFinite(v.F) && v.G.Length == n && v.G.All(double.IsFinite) ? v : null;
        }

        var notes = new List<string>();
        var trace = new List<QuasiNewtonIteration>();
        var x = (double[])start.Clone();
        var first = Eval(x);
        var history = new CurvatureHistory(n, dense ? 1 : options.Memory, options.CurvatureEpsilon);
        if (first is not { } v0)
            return Finish(method, StopReason.NonFinite, x, double.NaN, [], 0, evaluations, history, 0, options, trace, notes, "the objective or its gradient is not finite at the starting point");
        var f = v0.F;
        var g = v0.G;
        double[,]? h = null;
        var denseScaled = false;
        if (dense)
        {
            h = new double[n, n];
            for (var i = 0; i < n; i++) h[i, i] = 1;
        }
        var restarts = 0;
        var values = new List<double> { f };
        if (options.RecordIterates) trace.Add(new(0, f, InfinityNorm(g), 0, (double[])x.Clone()));
        if (InfinityNorm(g) <= options.GradientTolerance)
            return Finish(method, StopReason.GradientNorm, x, f, g, 0, evaluations, history, restarts, options, trace, notes, "the gradient norm at the start is already below the tolerance");

        for (var k = 1; ; k++)
        {
            if (k > options.MaximumIterations)
                return Finish(method, StopReason.IterationLimit, x, f, g, k - 1, evaluations, history, restarts, options, trace, notes, $"the iteration limit of {options.MaximumIterations} was reached before the gradient norm met the tolerance");
            if (evaluations >= options.MaximumEvaluations)
                return Finish(method, StopReason.EvaluationLimit, x, f, g, k - 1, evaluations, history, restarts, options, trace, notes, $"the evaluation limit of {options.MaximumEvaluations} was reached before the gradient norm met the tolerance");

            var d = dense ? DenseDirection(h!, g) : LimitedMemoryDirection.Direction(g, history);
            var steepest = (dense ? !denseScaled : history.Count == 0);
            if (!(LimitedMemoryDirection.Dot(g, d) < 0))
            {
                // H is positive definite in exact arithmetic; a rounding loss of descent is treated like a failed search.
                notes.Add($"At iteration {k} the quasi-Newton direction was not a descent direction, so the memory was cleared and −∇f used.");
                Reset();
                d = Negate(g);
                steepest = true;
            }
            var search = Search(d);
            if (!search.Found && search.Failure == WolfeFailure.Budget)
                return Finish(method, StopReason.EvaluationLimit, x, f, g, k - 1, evaluations, history, restarts, options, trace, notes, $"the evaluation limit of {options.MaximumEvaluations} was reached during a line search");
            if (!search.Found)
            {
                if (steepest)
                    return Finish(method, StopReason.LineSearchFailure, x, f, g, k - 1, evaluations, history, restarts, options, trace, notes, $"the Wolfe search along −∇f failed at iteration {k}: {search.Detail}");
                restarts++;
                notes.Add($"At iteration {k} the Wolfe search failed ({search.Detail}); the memory was cleared and the search restarted once along −∇f.");
                Reset();
                search = Search(Negate(g));
                if (!search.Found && search.Failure == WolfeFailure.Budget)
                    return Finish(method, StopReason.EvaluationLimit, x, f, g, k - 1, evaluations, history, restarts, options, trace, notes, $"the evaluation limit of {options.MaximumEvaluations} was reached during a line search");
                if (!search.Found)
                    return Finish(method, StopReason.LineSearchFailure, x, f, g, k - 1, evaluations, history, restarts, options, trace, notes, $"the Wolfe search failed at iteration {k}, and so did the restart along −∇f: {search.Detail}");
            }

            var s = new double[n];
            var y = new double[n];
            for (var i = 0; i < n; i++) { s[i] = search.X[i] - x[i]; y[i] = search.G[i] - g[i]; }
            var admitted = history.Update(s, y) == PairAdmission.Admitted;
            if (dense && admitted)
            {
                if (!denseScaled)
                {
                    var gamma = LimitedMemoryDirection.Dot(s, y) / LimitedMemoryDirection.Dot(y, y);
                    for (var i = 0; i < n; i++) for (var j = 0; j < n; j++) h![i, j] = i == j ? gamma : 0;
                    denseScaled = true;
                }
                DenseUpdate(h!, s, y);
            }
            x = search.X;
            f = search.F;
            g = search.G;
            values.Add(f);
            var gnorm = InfinityNorm(g);
            trace.Add(new(k, f, gnorm, search.Alpha, options.RecordIterates ? (double[])x.Clone() : null));

            if (gnorm <= options.GradientTolerance)
                return Finish(method, StopReason.GradientNorm, x, f, g, k, evaluations, history, restarts, options, trace, notes, "the gradient norm is below the tolerance");
            if (values.Count > options.DecreaseWindow)
            {
                var old = values[^(options.DecreaseWindow + 1)];
                var scale = Math.Max(Math.Abs(old), Math.Abs(f));
                var decrease = old - f;
                if (decrease <= options.DecreaseTolerance * scale)
                    return Finish(method, StopReason.RelativeDecrease, x, f, g, k, evaluations, history, restarts, options, trace, notes,
                        $"f decreased by {Format(decrease)} over the last {options.DecreaseWindow} steps, relative {Format(scale > 0 ? decrease / scale : 0)}, at most τ_f; the gradient norm {Format(gnorm)} has not met the tolerance");
            }
            if (InfinityNorm(s) <= options.StepTolerance * InfinityNorm(x))
                return Finish(method, StopReason.SmallStep, x, f, g, k, evaluations, history, restarts, options, trace, notes,
                    $"the step {Format(InfinityNorm(s))} is at most τ_x relative to the point; the gradient norm {Format(gnorm)} has not met the tolerance");
        }

        WolfeOutcome Search(double[] direction)
        {
            var remaining = options.MaximumEvaluations - evaluations;
            return WolfeLineSearch.Search(Eval, x, f, g, direction, options.C1, options.C2, options.LineSearchEvaluations, remaining);
        }

        void Reset()
        {
            history.Clear();
            if (dense)
            {
                for (var i = 0; i < n; i++) for (var j = 0; j < n; j++) h![i, j] = i == j ? 1 : 0;
                denseScaled = false;
            }
        }
    }

    internal static double[] Negate(double[] g) => [.. g.Select(static t => -t)];

    private static double[] DenseDirection(double[,] h, double[] g)
    {
        var n = g.Length;
        var d = new double[n];
        for (var i = 0; i < n; i++)
        {
            var sum = 0.0;
            for (var j = 0; j < n; j++) sum += h[i, j] * g[j];
            d[i] = -sum;
        }
        return d;
    }

    /// <summary>H ← (I − ρsyᵀ)H(I − ρysᵀ) + ρssᵀ, written as H + (1 + ρyᵀHy)ρssᵀ − ρ(Hysᵀ + syᵀH).</summary>
    private static void DenseUpdate(double[,] h, double[] s, double[] y)
    {
        var n = s.Length;
        var rho = 1 / LimitedMemoryDirection.Dot(s, y);
        var hy = new double[n];
        for (var i = 0; i < n; i++) { var sum = 0.0; for (var j = 0; j < n; j++) sum += h[i, j] * y[j]; hy[i] = sum; }
        var yhy = LimitedMemoryDirection.Dot(y, hy);
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
                h[i, j] += (1 + rho * yhy) * rho * s[i] * s[j] - rho * (hy[i] * s[j] + s[i] * hy[j]);
    }

    private static QuasiNewtonResult Finish(string method, StopReason reason, double[] x, double f, double[] g, int iterations, int evaluations, CurvatureHistory history, int restarts,
        QuasiNewtonOptions options, List<QuasiNewtonIteration> trace, List<string> notes, string detail, double? projectedGradientNorm = null)
    {
        var gnorm = g.Length == 0 ? double.NaN : InfinityNorm(g);
        var attempts = history.Admitted + history.Skipped;
        var pairStatus = history.Skipped > 0 && history.Skipped >= options.SkipFraction * attempts ? QuasiNewtonStatus.Conditional : QuasiNewtonStatus.Numerical;
        var status = QuasiNewtonStatusRules.Weakest(StopReasons.Status(reason), pairStatus);
        var all = new List<string>(notes);
        if (history.Skipped > 0)
            all.Add(pairStatus == QuasiNewtonStatus.Conditional
                ? $"{history.Skipped} of {attempts} curvature pairs failed sᵀy > ε‖s‖‖y‖ and were skipped, at least {Format(options.SkipFraction)} of them; under a Wolfe search that signals rounding or a step that is not a Wolfe step, so the result is conditional."
                : $"{history.Skipped} of {attempts} curvature pairs failed sᵀy > ε‖s‖‖y‖ and were skipped.");
        if (reason == StopReason.ProjectedGradientNorm)
            all.Add("A point where the projected gradient vanishes satisfies the first-order conditions on the box; it may be a minimum or a saddle point of the bounded problem, and this method does not classify it.");
        else if (StopReasons.IsStationary(reason))
            all.Add("A point where the gradient vanishes may be a minimum, a saddle point or a maximum; this method does not classify it.");
        return new(method, status, null, x, f, g, gnorm, projectedGradientNorm, new(reason, gnorm, iterations, evaluations, history.Skipped, history.Admitted, restarts),
            method == DenseName ? 0 : options.Memory, method == DenseName ? 0 : history.Count, options, [.. trace], [.. all], detail);
    }

    internal static string Format(double v) => v.ToString("G6", CultureInfo.InvariantCulture);

    internal static string Point(double[] x) => "(" + string.Join(", ", x.Select(static v => v.ToString("G10", CultureInfo.InvariantCulture))) + ")";

    private static string Sub(int i) => string.Concat(i.ToString(CultureInfo.InvariantCulture).Select(static c => (char)('₀' + (c - '0'))));
}
