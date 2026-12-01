namespace VoltaMathEngine.Optimization.QuasiNewton;

internal enum WolfeFailure
{
    /// <summary>gᵀd ≥ 0, so no positive step can decrease f to first order; refused before any evaluation.</summary>
    NotDescent,
    /// <summary>The search used its own evaluation cap without finding a step.</summary>
    EvaluationCap,
    /// <summary>The run's overall evaluation budget ran out during the search.</summary>
    Budget,
    /// <summary>The bracket shrank to the rounding level of the step without a step meeting both conditions.</summary>
    IntervalCollapsed,
    /// <summary>The direction or the starting values are not finite.</summary>
    NonFinite,
}

/// <summary>A step found by the search, or the reason none was found. Evaluations counts every trial, successful or not.</summary>
internal sealed record WolfeOutcome(bool Found, double Alpha, double[] X, double F, double[] G, int Evaluations, WolfeFailure? Failure, string Detail);

/// <summary>
/// A line search for the strong Wolfe conditions along a descent direction d (gᵀd &lt; 0):
/// sufficient decrease f(x + αd) ≤ f(x) + c₁αgᵀd and curvature |∇f(x + αd)ᵀd| ≤ c₂|gᵀd|, with 0 &lt; c₁ &lt; c₂ &lt; 1.
/// The strong form implies the weak curvature condition ∇f(x + αd)ᵀd ≥ c₂gᵀd, which is what makes sᵀy &gt; 0 for the pair the step produces.
/// The unit step is tried first. The search brackets by doubling and then zooms by safeguarded cubic interpolation (bisection when the cubic is
/// not usable). A trial where f or its gradient is not finite is treated as too long. Each trial costs one value and one gradient evaluation.
/// A bound-constrained run passes the largest step that keeps x + αd feasible: the first trial and the doubling stop there, and a step at that limit
/// that meets sufficient decrease while f is still falling is accepted, since no longer step is allowed.
/// </summary>
internal static class WolfeLineSearch
{
    private const double Expansion = 2;

    internal static WolfeOutcome Search(Func<double[], ObjectiveValue?> objective, double[] x, double f0, double[] g0, double[] d, double c1, double c2, int maxEvaluations, int? budget = null, double maxStep = double.PositiveInfinity)
    {
        if (!(c1 > 0 && c1 < c2 && c2 < 1)) throw new ArgumentOutOfRangeException(nameof(c1), "The Wolfe constants need 0 < c1 < c2 < 1.");
        var dphi0 = LimitedMemoryDirection.Dot(g0, d);
        if (!double.IsFinite(dphi0) || !double.IsFinite(f0) || d.Any(static v => !double.IsFinite(v)))
            return Fail(WolfeFailure.NonFinite, 0, "the direction, the value or the slope at the start is not finite");
        if (dphi0 >= 0) return Fail(WolfeFailure.NotDescent, 0, $"the direction is not a descent direction (gᵀd = {dphi0:G6} ≥ 0)");
        var cap = Math.Min(maxEvaluations, budget ?? int.MaxValue);
        var capKind = budget is { } b && b < maxEvaluations ? WolfeFailure.Budget : WolfeFailure.EvaluationCap;
        var evaluations = 0;
        var n = x.Length;

        Trial? Evaluate(double alpha)
        {
            if (evaluations >= cap) return null;
            evaluations++;
            var point = new double[n];
            for (var i = 0; i < n; i++) point[i] = x[i] + alpha * d[i];
            var value = objective(point);
            if (value is not { } v || !double.IsFinite(v.F) || v.G.Length != n || v.G.Any(static t => !double.IsFinite(t))) return new(alpha, point, double.PositiveInfinity, null, double.NaN);
            return new(alpha, point, v.F, v.G, LimitedMemoryDirection.Dot(v.G, d));
        }

        bool Armijo(Trial t) => t.F <= f0 + c1 * t.Alpha * dphi0;
        bool Curvature(Trial t) => Math.Abs(t.Slope) <= -c2 * dphi0;
        WolfeOutcome Success(Trial t) => new(true, t.Alpha, t.X, t.F, t.G!, evaluations, null, "both strong Wolfe conditions hold");

        var previous = new Trial(0, x, f0, g0, dphi0);
        if (!(maxStep > 0)) return Fail(WolfeFailure.NonFinite, 0, "the largest allowed step is not positive");
        var alpha = Math.Min(1.0, maxStep);
        for (var i = 1; ; i++)
        {
            var trial = Evaluate(alpha);
            if (trial is null) return Fail(capKind, evaluations, capKind == WolfeFailure.Budget ? "the run's evaluation budget ran out during the line search" : $"no step met the strong Wolfe conditions within {cap} evaluations");
            if (trial.G is null || !Armijo(trial) || (i > 1 && trial.F >= previous.F)) return Zoom(previous, trial);
            if (Curvature(trial)) return Success(trial);
            if (trial.Slope >= 0) return Zoom(trial, previous);
            if (alpha >= maxStep) return new(true, trial.Alpha, trial.X, trial.F, trial.G!, evaluations, null, "sufficient decrease holds at the largest feasible step, where the search stops");
            previous = trial;
            alpha = Math.Min(alpha * Expansion, maxStep);
            if (!double.IsFinite(alpha)) return Fail(WolfeFailure.NonFinite, evaluations, "the step length overflowed while f kept decreasing");
        }

        // lo satisfies sufficient decrease and has the lowest f seen; the minimizer of φ lies between lo and hi.
        WolfeOutcome Zoom(Trial lo, Trial hi)
        {
            while (true)
            {
                var width = Math.Abs(hi.Alpha - lo.Alpha);
                if (width <= 4 * double.Epsilon || width <= 2.220446049250313e-16 * Math.Max(lo.Alpha, hi.Alpha))
                    return Fail(WolfeFailure.IntervalCollapsed, evaluations, $"the bracket around α = {lo.Alpha:G6} shrank to the rounding level without a step meeting both conditions");
                var alphaJ = Interpolate(lo, hi);
                var trial = Evaluate(alphaJ);
                if (trial is null) return Fail(capKind, evaluations, capKind == WolfeFailure.Budget ? "the run's evaluation budget ran out during the line search" : $"no step met the strong Wolfe conditions within {cap} evaluations");
                if (trial.G is null || !Armijo(trial) || trial.F >= lo.F) { hi = trial; continue; }
                if (Curvature(trial)) return Success(trial);
                if (trial.Slope * (hi.Alpha - lo.Alpha) >= 0) hi = lo;
                lo = trial;
            }
        }
    }

    /// <summary>
    /// The minimizer of the cubic through (lo, φ, φ′) and (hi, φ, φ′), kept at least a tenth of the bracket from each end; the midpoint when hi has no
    /// finite value or slope, or the cubic has no real minimizer there.
    /// </summary>
    private static double Interpolate(Trial lo, Trial hi)
    {
        var a = lo.Alpha;
        var b = hi.Alpha;
        var mid = (a + b) / 2;
        var left = Math.Min(a, b);
        var right = Math.Max(a, b);
        var margin = 0.1 * (right - left);
        if (hi.G is null || !double.IsFinite(hi.F) || !double.IsFinite(hi.Slope)) return mid;
        var d1 = lo.Slope + hi.Slope - 3 * (lo.F - hi.F) / (a - b);
        var radicand = d1 * d1 - lo.Slope * hi.Slope;
        if (!(radicand >= 0) || !double.IsFinite(radicand)) return mid;
        var d2 = Math.Sign(b - a) * Math.Sqrt(radicand);
        var denominator = hi.Slope - lo.Slope + 2 * d2;
        if (denominator == 0 || !double.IsFinite(denominator)) return mid;
        var alpha = b - (b - a) * (hi.Slope + d2 - d1) / denominator;
        if (!double.IsFinite(alpha) || alpha < left + margin || alpha > right - margin) return mid;
        return alpha;
    }

    private static WolfeOutcome Fail(WolfeFailure failure, int evaluations, string detail) => new(false, double.NaN, [], double.NaN, [], evaluations, failure, detail);

    private sealed record Trial(double Alpha, double[] X, double F, double[]? G, double Slope);
}
