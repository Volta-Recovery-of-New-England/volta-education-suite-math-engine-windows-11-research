using System.Collections.Immutable;
using System.Globalization;
using VoltaMathEngine.NumericalMethods;

namespace VoltaMathEngine.Optimization.Nonlinear;

/// <summary>How the trust-region subproblem min gᵀp + ½pᵀBp subject to ‖p‖ ≤ Δ is solved.</summary>
internal enum TrustSubproblem
{
    /// <summary>The exact minimizer, from the secular equation in the eigenbasis of B, with the hard case handled explicitly.</summary>
    MoreSorensen,
    /// <summary>Conjugate gradients from p = 0, stopped at the boundary, on negative curvature or when the residual is small.</summary>
    SteihaugToint,
    /// <summary>The dogleg path from the Cauchy point to the Newton point; defined only for a positive definite B.</summary>
    Dogleg,
}

/// <summary>Where B comes from.</summary>
internal enum TrustHessian
{
    /// <summary>The Hessian from automatic differentiation at every accepted point.</summary>
    Exact,
    /// <summary>A BFGS approximation, updated only when the curvature condition sᵀy &gt; 0 holds, so it stays positive definite.</summary>
    Bfgs,
}

/// <summary>What the result claims about the final point. A claim never goes beyond what the solver and the Hessian source support.</summary>
internal enum TrustClaim
{
    None,
    /// <summary>The gradient is below the tolerance.</summary>
    FirstOrder,
    /// <summary>First order, and the smallest Hessian eigenvalue is within the curvature tolerance of 0: the necessary conditions hold, sufficiency is undecided.</summary>
    SecondOrderNecessary,
    /// <summary>First order, and the Hessian is positive definite beyond the curvature tolerance: a strict local minimum, numerically.</summary>
    SecondOrderSufficient,
}

internal sealed record TrustRegionOptions
{
    internal TrustSubproblem Subproblem { get; init; } = TrustSubproblem.MoreSorensen;
    internal TrustHessian Hessian { get; init; } = TrustHessian.Exact;
    internal double InitialRadius { get; init; } = 1;
    internal double MaximumRadius { get; init; } = 1e6;
    /// <summary>A step is accepted when ρ exceeds η; η lies in [0, 1/4).</summary>
    internal double Eta { get; init; } = 0.1;
    /// <summary>The gradient test is ‖∇f‖ ≤ GradientTolerance · max(1, |f|).</summary>
    internal double GradientTolerance { get; init; } = 1e-10;
    /// <summary>The curvature test compares the smallest Hessian eigenvalue with CurvatureTolerance · max(1, ‖H‖_F).</summary>
    internal double CurvatureTolerance { get; init; } = 1e-8;
    internal int MaximumIterations { get; init; } = 500;
    internal int MaximumEvaluations { get; init; } = 20_000;
}

/// <summary>A solution of the subproblem: the step, the decrease the model predicts, whether it lies on the boundary, the multiplier, and what happened.</summary>
internal sealed record TrustStep(double[] P, double Predicted, bool Boundary, double Lambda, string? Event);

internal sealed record TrustIteration(int Iteration, double F, double GradientNorm, double Radius, double Rho, bool Accepted, string? Event);

internal sealed record TrustRegionResult(
    NumericalStatus Status,
    double[] X,
    double F,
    double[] Gradient,
    double GradientNorm,
    double GradientThreshold,
    double? SmallestEigenvalue,
    double CurvatureThreshold,
    TrustClaim Claim,
    string Solver,
    bool SaddleStart,
    ImmutableArray<string> Flags,
    ImmutableArray<TrustIteration> History,
    int Iterations,
    int Evaluations,
    ImmutableArray<string> Notes,
    string Detail)
{
    internal bool Converged => Status == NumericalStatus.Converged;
}

/// <summary>Solvers for the trust-region subproblem min m(p) = gᵀp + ½pᵀBp subject to ‖p‖ ≤ Δ.</summary>
internal static class TrustSubproblems
{
    internal static TrustStep Solve(TrustSubproblem kind, double[][] b, double[] g, double delta) => kind switch
    {
        TrustSubproblem.Dogleg => Dogleg(b, g, delta),
        TrustSubproblem.SteihaugToint => Steihaug(b, g, delta),
        _ => MoreSorensen(b, g, delta),
    };

    internal static double ModelDecrease(double[][] b, double[] g, double[] p) => -(Dense.Dot(g, p) + 0.5 * Dense.Dot(p, Dense.Times(b, p)));

    private static TrustStep Make(double[][] b, double[] g, double[] p, double delta, double lambda, string? note)
        => new(p, ModelDecrease(b, g, p), Dense.Norm(p) >= delta * (1 - 1e-9), lambda, note);

    /// <summary>
    /// The dogleg path. It needs B positive definite, so that the Newton point exists and the path is monotone; otherwise the Cauchy point along −g is
    /// taken and the event says so.
    /// </summary>
    internal static TrustStep Dogleg(double[][] b, double[] g, double delta)
    {
        var n = g.Length;
        var gnorm = Dense.Norm(g);
        if (gnorm == 0) return Make(b, g, new double[n], delta, 0, "the gradient is zero, so the dogleg path is the single point p = 0");
        var gbg = Dense.Dot(g, Dense.Times(b, g));
        var factor = Dense.Cholesky(b);
        if (factor is null) return Make(b, g, Cauchy(g, gnorm, gbg, delta), delta, 0, "B is not positive definite, so the dogleg path is not defined; the Cauchy point was taken");
        var newton = Dense.Scale(Dense.CholeskySolve(factor, g), -1);
        return Make(b, g, DoglegPoint(newton, Dense.Scale(g, -gnorm * gnorm / gbg), g, delta), delta, 0, null);
    }

    /// <summary>
    /// The point where the dogleg path from 0 through the Cauchy point to the Newton point leaves the ball ‖p‖ ≤ Δ: the Newton point when it lies inside,
    /// the steepest-descent step of length Δ when the Cauchy point lies outside, and otherwise cauchy + τ(newton − cauchy) with ‖·‖ = Δ, τ in [0, 1].
    /// The caller supplies both points, so B need not be formed.
    /// </summary>
    internal static double[] DoglegPoint(double[] newton, double[] cauchy, double[] g, double delta)
    {
        if (Dense.Norm(newton) <= delta) return newton;
        var cnorm = Dense.Norm(cauchy);
        if (cnorm >= delta) return Dense.Scale(g, -delta / Dense.Norm(g));
        var d = Dense.Add(newton, cauchy, -1);
        var a = Dense.Dot(d, d);
        var bb = 2 * Dense.Dot(cauchy, d);
        var c = cnorm * cnorm - delta * delta;
        var tau = (-bb + Math.Sqrt(bb * bb - 4 * a * c)) / (2 * a);
        return Dense.Add(cauchy, d, tau);
    }

    private static double[] Cauchy(double[] g, double gnorm, double gbg, double delta)
    {
        var tau = gbg <= 0 ? 1 : Math.Min(1, gnorm * gnorm * gnorm / (delta * gbg));
        return Dense.Scale(g, -tau * delta / gnorm);
    }

    /// <summary>Steihaug–Toint truncated conjugate gradients from p = 0.</summary>
    internal static TrustStep Steihaug(double[][] b, double[] g, double delta)
    {
        var n = g.Length;
        var gnorm = Dense.Norm(g);
        var p = new double[n];
        if (gnorm == 0) return Make(b, g, p, delta, 0, "the gradient is zero, so conjugate gradients stop at p = 0");
        var tolerance = Math.Min(0.5, Math.Sqrt(gnorm)) * gnorm;
        var r = (double[])g.Clone();
        var d = Dense.Scale(g, -1);
        for (var j = 0; j < 2 * n + 10; j++)
        {
            var bd = Dense.Times(b, d);
            var curvature = Dense.Dot(d, bd);
            if (curvature <= 0)
            {
                // Negative curvature: go to the boundary along d, choosing the end with the smaller model value.
                var (t1, t2) = BoundaryRoots(p, d, delta);
                var p1 = Dense.Add(p, d, t1);
                var p2 = Dense.Add(p, d, t2);
                var pick = ModelDecrease(b, g, p1) >= ModelDecrease(b, g, p2) ? p1 : p2;
                return Make(b, g, pick, delta, 0, "negative curvature found by conjugate gradients; the step goes to the boundary");
            }
            var rr = Dense.Dot(r, r);
            var alpha = rr / curvature;
            var next = Dense.Add(p, d, alpha);
            if (Dense.Norm(next) >= delta)
            {
                var (_, t) = BoundaryRoots(p, d, delta);
                return Make(b, g, Dense.Add(p, d, t), delta, 0, null);
            }
            p = next;
            r = Dense.Add(r, bd, alpha);
            var rnew = Dense.Dot(r, r);
            if (Math.Sqrt(rnew) <= tolerance) return Make(b, g, p, delta, 0, null);
            d = Dense.Add(Dense.Scale(r, -1), d, rnew / rr);
        }
        return Make(b, g, p, delta, 0, null);
    }

    /// <summary>The two values of τ with ‖p + τd‖ = Δ, smaller first.</summary>
    private static (double, double) BoundaryRoots(double[] p, double[] d, double delta)
    {
        var a = Dense.Dot(d, d);
        var b = 2 * Dense.Dot(p, d);
        var c = Dense.Dot(p, p) - delta * delta;
        var root = Math.Sqrt(Math.Max(0, b * b - 4 * a * c));
        return ((-b - root) / (2 * a), (-b + root) / (2 * a));
    }

    /// <summary>
    /// The exact subproblem solution of Moré and Sorensen: p(λ) = −(B + λI)⁻¹g with B + λI positive semidefinite, λ ≥ 0 and λ(Δ − ‖p‖) = 0. It is computed
    /// in the eigenbasis of B, where ‖p(λ)‖² = Σ γᵢ²/(λᵢ + λ)² with γᵢ = qᵢᵀg, and λ solves 1/Δ − 1/‖p(λ)‖ = 0 by safeguarded Newton steps. In the hard
    /// case g has no component along the eigenvectors of the smallest eigenvalue λ₁ ≤ 0 and ‖p(−λ₁)‖ &lt; Δ; then no λ &gt; −λ₁ reaches the boundary, and
    /// the step is p(−λ₁) + τq₁ with τ chosen so that ‖p‖ = Δ.
    /// </summary>
    internal static TrustStep MoreSorensen(double[][] b, double[] g, double delta)
    {
        var n = g.Length;
        if (Dense.SymmetricEigen(b) is not var (values, vectors)) return Make(b, g, new double[n], delta, 0, "the eigendecomposition of B failed");
        var gamma = new double[n];
        for (var i = 0; i < n; i++) gamma[i] = Dense.Dot(Dense.Column(vectors, i), g);
        var scale = Math.Max(1, values.Max(Math.Abs));
        var gnorm = Dense.Norm(g);
        var lowest = values[0];

        double[] P(double lambda)
        {
            var p = new double[n];
            for (var i = 0; i < n; i++)
            {
                var denominator = values[i] + lambda;
                if (denominator == 0) continue;
                var c = -gamma[i] / denominator;
                for (var k = 0; k < n; k++) p[k] += c * vectors[k][i];
            }
            return p;
        }

        // Interior: B positive definite and the Newton step inside the region.
        if (lowest > 1e-14 * scale)
        {
            var newton = P(0);
            if (Dense.Norm(newton) <= delta) return Make(b, g, newton, delta, 0, null);
        }

        var floor = Math.Max(0, -lowest);
        var tied = Enumerable.Range(0, n).Where(i => values[i] <= lowest + 1e-10 * scale).ToArray();
        var orthogonal = tied.All(i => Math.Abs(gamma[i]) <= 1e-12 * Math.Max(1, gnorm));
        if (lowest <= 1e-14 * scale && orthogonal)
        {
            // Candidate hard case: p(−λ₁) from the other eigenvectors only.
            var p = new double[n];
            for (var i = 0; i < n; i++)
            {
                if (tied.Contains(i)) continue;
                var c = -gamma[i] / (values[i] - lowest);
                for (var k = 0; k < n; k++) p[k] += c * vectors[k][i];
            }
            var pn = Dense.Norm(p);
            if (pn <= delta)
            {
                var q = Dense.Column(vectors, tied[0]);
                var tau = Math.Sqrt(Math.Max(0, delta * delta - pn * pn));
                return Make(b, g, Dense.Add(p, q, tau), delta, -lowest, "hard case: the gradient is orthogonal to the eigenvectors of the smallest eigenvalue, so the step adds a multiple of one of them to reach the boundary");
            }
        }

        // Boundary: find λ > floor with ‖p(λ)‖ = Δ. ‖p(λ)‖ decreases in λ; at hi = floor + ‖g‖/Δ it is at most Δ.
        var lo = floor;
        var hi = floor + gnorm / delta + 1e-300;
        var lambda = hi;
        for (var iteration = 0; iteration < 200; iteration++)
        {
            var p = P(lambda);
            var pn = Dense.Norm(p);
            if (Math.Abs(pn - delta) <= 1e-12 * delta) break;
            if (pn > delta) lo = lambda; else hi = lambda;
            // Newton step on φ(λ) = 1/Δ − 1/‖p(λ)‖, with φ′(λ) = −Σ γᵢ²/(λᵢ + λ)³ / ‖p‖³.
            var derivative = 0.0;
            for (var i = 0; i < n; i++) { var dd = values[i] + lambda; if (dd != 0) derivative += gamma[i] * gamma[i] / (dd * dd * dd); }
            var phi = 1 / delta - 1 / pn;
            var next = derivative > 0 ? lambda - phi * pn * pn * pn / -derivative : double.NaN;
            lambda = double.IsFinite(next) && next > lo && next < hi ? next : (lo + hi) / 2;
            if (hi - lo <= 1e-15 * Math.Max(1, hi)) break;
        }
        return Make(b, g, P(lambda), delta, lambda, null);
    }
}

/// <summary>
/// Unconstrained minimization by trust-region steps. Each iteration solves the subproblem for the model m(p) = f + gᵀp + ½pᵀBp in ‖p‖ ≤ Δ, compares the
/// actual decrease with the predicted one through ρ, accepts the step when ρ &gt; η, shrinks Δ to a quarter when ρ &lt; 1/4 and doubles it, up to the
/// maximum radius, when ρ &gt; 3/4 and the step is on the boundary. A trial point where the objective is not defined is a rejected step. The result is
/// local: it names the solver, reports the first- and second-order residuals, and claims second-order conditions only with the exact Hessian, the
/// Moré–Sorensen solver and no non-differentiable operation at the final point.
/// </summary>
internal static class TrustRegion
{
    internal static string SolverName(TrustRegionOptions options) => (options.Subproblem switch
    {
        TrustSubproblem.Dogleg => "dogleg",
        TrustSubproblem.SteihaugToint => "Steihaug–Toint conjugate gradients",
        _ => "Moré–Sorensen",
    }) + (options.Hessian == TrustHessian.Exact ? " with the exact Hessian from automatic differentiation" : " with a BFGS Hessian approximation");

    internal static TrustRegionResult Minimize(AdObjective objective, double[] start, TrustRegionOptions? options = null)
    {
        options ??= new TrustRegionOptions();
        var solver = SolverName(options);
        var n = objective.Dimension;
        var history = new List<TrustIteration>();
        var notes = new List<string>();

        TrustRegionResult Refuse(string why) => new(NumericalStatus.InvalidArgument, start, double.NaN, [], double.NaN, double.NaN, null, double.NaN, TrustClaim.None, solver, false, [], [], 0, objective.Evaluations, [], why);

        if (start.Length != n || start.Any(static v => !double.IsFinite(v))) return Refuse("the starting point must have one finite coordinate per variable");
        if (!(options.Eta >= 0 && options.Eta < 0.25)) return Refuse("η must lie in [0, 1/4)");
        if (!(options.InitialRadius > 0) || !(options.MaximumRadius >= options.InitialRadius)) return Refuse("the radii must satisfy 0 < Δ₀ ≤ Δ̂");
        var current = objective.Evaluate(start);
        if (current is null) return Refuse("the objective is not defined at the starting point");

        var exact = options.Hessian == TrustHessian.Exact;
        double[][]? B = exact ? objective.Hessian(current.X) : Dense.Identity(n);
        if (B is null) return Refuse("the Hessian is not finite at the starting point");
        var delta = options.InitialRadius;
        var saddleStart = Dense.Norm(current.Gradient) <= Threshold(options, current.F);
        if (saddleStart) notes.Add($"The gradient is zero at the start ({Format(Dense.Norm(current.Gradient))}): the start is itself a stationary point.");
        var atMaximum = 0;

        for (var k = 1; k <= options.MaximumIterations; k++)
        {
            var gnorm = Dense.Norm(current.Gradient);
            var threshold = Threshold(options, current.F);
            if (gnorm <= threshold)
            {
                // With the exact Hessian and the exact subproblem solver, a stationary point with negative curvature is not a stopping point: the
                // subproblem step leaves it along a direction of negative curvature.
                var escape = exact && options.Subproblem == TrustSubproblem.MoreSorensen && Dense.SymmetricEigen(B) is var (values, _) && values[0] < -CurvatureThreshold(options, B);
                if (!escape) return Finish(NumericalStatus.Converged, current, objective, options, solver, saddleStart, history, notes, k - 1, "the gradient is below the tolerance");
            }
            if (objective.Evaluations > options.MaximumEvaluations)
                return Finish(NumericalStatus.EvaluationLimit, current, objective, options, solver, saddleStart, history, notes, k - 1, $"the evaluation limit of {options.MaximumEvaluations} was reached");

            var step = TrustSubproblems.Solve(options.Subproblem, B, current.Gradient, delta);
            if (!(step.Predicted > 0))
            {
                history.Add(new(k, current.F, gnorm, delta, double.NaN, false, step.Event ?? "the model predicts no decrease"));
                return Finish(NumericalStatus.Stagnated, current, objective, options, solver, saddleStart, history, notes, k,
                    $"the model predicts no decrease from this point ({step.Event ?? "the step is zero"}), but the gradient norm {Format(gnorm)} is above the tolerance {Format(threshold)}");
            }

            var trial = objective.Evaluate(Dense.Add(current.X, step.P));
            double rho;
            string? note = step.Event;
            var rounding = false;
            var noise = RoundingLevel * Math.Max(1, Math.Abs(current.F));
            if (trial is null) { rho = double.NegativeInfinity; note = Join(note, "rejected: the objective is not defined at the trial point"); }
            else if (step.Predicted <= noise && Math.Abs(current.F - trial.F) <= noise)
            {
                // Both decreases are at the level of rounding in f, so their ratio means nothing. The step is judged by the gradient instead: it is
                // accepted when the gradient norm falls. At a kink the gradient norm does not fall, so the radius still collapses there.
                rounding = true;
                rho = Dense.Norm(trial.Gradient) < gnorm ? 1 : 0;
                note = Join(note, "the decrease is below the rounding level of f, so the step was judged by the gradient norm");
            }
            else rho = (current.F - trial.F) / step.Predicted;

            var stepNorm = Dense.Norm(step.P);
            if (rho < 0.25) delta = Math.Min(delta / 4, stepNorm / 4);
            else if (rho > 0.75 && step.Boundary && !rounding) delta = Math.Min(2 * delta, options.MaximumRadius);

            var accepted = trial is not null && rho > options.Eta;
            history.Add(new(k, accepted ? trial!.F : current.F, gnorm, delta, rho, accepted, note));
            if (accepted)
            {
                if (exact)
                {
                    var next = objective.Hessian(trial!.X);
                    if (next is null)
                    {
                        notes.Add($"The Hessian was not finite at the accepted point {Point(trial.X)}.");
                        return Finish(NumericalStatus.NonFinite, trial, objective, options, solver, saddleStart, history, notes, k, "the Hessian is not finite at the last point");
                    }
                    B = next;
                }
                else B = BfgsUpdate(B, step.P, Dense.Add(trial!.Gradient, current.Gradient, -1));
                atMaximum = step.Boundary && Math.Abs(stepNorm - options.MaximumRadius) <= 1e-9 * options.MaximumRadius && rho > 0.75 ? atMaximum + 1 : 0;
                current = trial;
                if (atMaximum >= 5 || current.F < -1e150)
                    return Finish(NumericalStatus.Diverged, current, objective, options, solver, saddleStart, history, notes, k,
                        "the objective kept decreasing as predicted along steps of the maximum radius; it appears to be unbounded below");
            }
            if (delta < 1e-15 * Math.Max(1, Dense.Norm(current.X)))
                return Finish(NumericalStatus.Stagnated, current, objective, options, solver, saddleStart, history, notes, k,
                    $"the trust radius collapsed to {Format(delta)} without meeting the gradient tolerance; the model does not describe the objective at any smaller scale, which happens at a kink or where the objective is noisy");
        }
        return Finish(NumericalStatus.MaxIterations, current, objective, options, solver, saddleStart, history, notes, options.MaximumIterations, $"the iteration limit of {options.MaximumIterations} was reached");
    }

    /// <summary>A change in f below this multiple of max(1, |f|) cannot be told from rounding.</summary>
    private const double RoundingLevel = 1e-14;

    private static double Threshold(TrustRegionOptions options, double f) => options.GradientTolerance * Math.Max(1, Math.Abs(f));

    private static double CurvatureThreshold(TrustRegionOptions options, double[][] h) => options.CurvatureTolerance * Math.Max(1, Dense.Frobenius(h));

    /// <summary>The BFGS update of B, skipped when sᵀy ≤ 0 so that B stays positive definite.</summary>
    private static double[][] BfgsUpdate(double[][] b, double[] s, double[] y)
    {
        var sy = Dense.Dot(s, y);
        if (!(sy > 1e-12 * Dense.Norm(s) * Dense.Norm(y))) return b;
        var bs = Dense.Times(b, s);
        var sbs = Dense.Dot(s, bs);
        if (!(sbs > 0)) return b;
        var n = s.Length;
        var next = Dense.Zero(n, n);
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
                next[i][j] = b[i][j] + y[i] * y[j] / sy - bs[i] * bs[j] / sbs;
        return next;
    }

    private static TrustRegionResult Finish(NumericalStatus status, AdPoint point, AdObjective objective, TrustRegionOptions options, string solver, bool saddleStart, List<TrustIteration> history, List<string> notes, int iterations, string reason)
    {
        var gnorm = Dense.Norm(point.Gradient);
        var threshold = Threshold(options, point.F);
        // The Hessian at the final point is always computed for the report; whether it supports a claim depends on the solver and the Hessian source.
        var hessian = objective.Hessian(point.X);
        double? smallest = hessian is not null && Dense.SymmetricEigen(hessian) is var (values, _) ? values[0] : null;
        var curvature = hessian is null ? double.NaN : CurvatureThreshold(options, hessian);
        var claim = TrustClaim.None;
        var supportsSecondOrder = options.Hessian == TrustHessian.Exact && options.Subproblem == TrustSubproblem.MoreSorensen && point.Flags.IsEmpty;
        if (status == NumericalStatus.Converged)
        {
            claim = TrustClaim.FirstOrder;
            if (supportsSecondOrder && smallest is { } s)
                claim = s > curvature ? TrustClaim.SecondOrderSufficient : s >= -curvature ? TrustClaim.SecondOrderNecessary : TrustClaim.FirstOrder;
        }
        var lines = new List<string>(notes)
        {
            $"Solver: {solver}; {iterations} iteration(s), {objective.Evaluations} evaluation(s) of the program.",
            $"First order: ‖∇f‖ = {Format(gnorm)} against the tolerance {Format(threshold)}.",
        };
        if (smallest is { } lowest)
            lines.Add($"Second order: the smallest eigenvalue of the automatic-differentiation Hessian at the point is {Format(lowest)}, against the curvature tolerance {Format(curvature)}.");
        if (!point.Flags.IsEmpty)
            lines.Add($"Non-differentiable at the point: {string.Join("; ", point.Flags)}. The derivatives there follow a convention, so no second-order claim is made.");
        if (status == NumericalStatus.Converged && !supportsSecondOrder && point.Flags.IsEmpty)
            lines.Add(options.Hessian != TrustHessian.Exact
                ? "Second-order conditions are not claimed: the model used a BFGS approximation, not the Hessian."
                : $"Second-order conditions are not claimed: the {(options.Subproblem == TrustSubproblem.Dogleg ? "dogleg" : "Steihaug–Toint")} solver stops at the first boundary or curvature event and does not solve the subproblem exactly, so it can stop at a saddle.");
        if (status == NumericalStatus.Converged && smallest is { } neg && neg < -curvature)
            lines.Add("The Hessian has a negative eigenvalue at the point, so it is a saddle point, not a minimum.");
        var rejected = history.Count(static h => !h.Accepted);
        if (rejected > 0) lines.Add($"{rejected} trial step(s) were rejected and the radius reduced.");
        if (history.Any(static h => double.IsNegativeInfinity(h.Rho)))
            lines.Add("At least one trial point was outside the domain of the objective; such a step counts as rejected and the radius is reduced.");
        return new(status, point.X, point.F, point.Gradient, gnorm, threshold, smallest, curvature, claim, solver, saddleStart, point.Flags, [.. history], iterations, objective.Evaluations, [.. lines], reason);
    }

    private static string? Join(string? a, string b) => a is null ? b : $"{a}; {b}";

    internal static string Format(double value) => value.ToString("G6", CultureInfo.InvariantCulture);

    internal static string Point(IReadOnlyList<double> x) => $"({string.Join(", ", x.Select(static v => v.ToString("G10", CultureInfo.InvariantCulture)))})";
}
