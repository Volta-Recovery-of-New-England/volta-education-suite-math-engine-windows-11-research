using System.Collections.Immutable;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Optimization.Conic;
using Ex = VoltaMathEngine.Calculus.Ex;

namespace VoltaMathEngine.Optimization.Nonlinear;

/// <summary>Where the SQP method takes the Hessian of the Lagrangian from.</summary>
internal enum SqpHessian
{
    /// <summary>A BFGS approximation with Powell's damping, which keeps it positive definite.</summary>
    Bfgs,
    /// <summary>The automatic-differentiation Hessian of the Lagrangian, shifted by a multiple of the identity when it is not positive definite.</summary>
    Exact,
}

internal sealed record ConstrainedOptions
{
    internal SqpHessian Hessian { get; init; } = SqpHessian.Bfgs;
    /// <summary>The KKT test: the largest constraint violation, the stationarity ‖∇f − Jᵀλ‖∞ / max(1, ‖∇f‖∞) and the complementarity are all at most this.</summary>
    internal double Tolerance { get; init; } = 1e-9;
    /// <summary>The first weight ν of the ℓ₁ merit function and of the elastic subproblem, or the first penalty ρ of the augmented Lagrangian.</summary>
    internal double InitialPenalty { get; init; } = 10;
    internal int MaximumIterations { get; init; } = 200;
    internal int MaximumEvaluations { get; init; } = 20_000;
}

internal sealed record ConstrainedIteration(int Iteration, double F, double Violation, double Stationarity, double Penalty, double Step, string? Event);

/// <summary>
/// What the active constraints look like at the final point: the active set (|cᵢ| ≤ 10⁻⁷ for an inequality), the numerical rank of the active gradients
/// from the SVD with threshold 10⁻⁸ · σ_max · max(k, n), the smallest singular value, the rank of the equality gradients, and the active inequalities whose
/// multiplier is within 10⁻⁷ · max(1, ‖λ‖∞) of zero.
/// </summary>
internal sealed record ConstraintQualification(ImmutableArray<int> Active, int Rank, double SmallestSingular, int EqualityRank, int EqualityCount, ImmutableArray<int> Degenerate)
{
    internal bool Licq => Rank == Active.Length;
    internal bool RedundantEqualities => EqualityRank < EqualityCount;
}

/// <summary>
/// The answer of a constrained method. <see cref="Multipliers"/> has one entry per constraint, equalities first and then inequalities, in the convention
/// of L = f − λᵀc_E − μᵀc_I with c_I ≥ 0 and μ ≥ 0, so that ∇f = Jᵀλ at a KKT point.
/// </summary>
internal sealed record ConstrainedResult(
    NumericalStatus Status, string Method, double[] X, double F, double[] Multipliers, double Violation, double Stationarity, double Complementarity,
    ConstraintQualification? Qualification, ImmutableArray<string> Flags, ImmutableArray<ConstrainedIteration> History, int Iterations, int Evaluations,
    ImmutableArray<string> Notes, string Detail);

/// <summary>A smooth problem minimize f subject to c_E = 0 and c_I ≥ 0, with every derivative from automatic differentiation.</summary>
internal sealed class ConstrainedProblem
{
    internal ConstrainedProblem(ExpressionNode f, IReadOnlyList<ExpressionNode> equalities, IReadOnlyList<ExpressionNode> inequalities, IReadOnlyList<string> variables)
    {
        F = f;
        Equalities = [.. equalities];
        Inequalities = [.. inequalities];
        Variables = [.. variables];
        Objective = new AdObjective(f, variables);
        Constraints = new AdResiduals([.. equalities, .. inequalities], variables);
    }

    internal ExpressionNode F { get; }
    internal ImmutableArray<ExpressionNode> Equalities { get; }
    internal ImmutableArray<ExpressionNode> Inequalities { get; }
    internal ImmutableArray<string> Variables { get; }
    internal AdObjective Objective { get; }
    internal AdResiduals Constraints { get; }
    internal int E => Equalities.Length;
    internal int I => Inequalities.Length;
    internal int M => E + I;
    internal int N => Variables.Length;
    internal int Evaluations => Objective.Evaluations + Constraints.Evaluations;

    internal (AdPoint F, ResidualPoint C)? Evaluate(double[] x)
    {
        var f = Objective.Evaluate(x);
        var c = f is null ? null : Constraints.Evaluate(x);
        return f is null || c is null ? null : (f, c);
    }

    /// <summary>The ℓ₁ violation Σ |c_E| + Σ max(0, −c_I).</summary>
    internal double Violation(IReadOnlyList<double> c)
    {
        var sum = 0.0;
        for (var i = 0; i < M; i++) sum += i < E ? Math.Abs(c[i]) : Math.Max(0, -c[i]);
        return sum;
    }

    /// <summary>The largest violation of any constraint.</summary>
    internal double MaxViolation(IReadOnlyList<double> c)
    {
        var worst = 0.0;
        for (var i = 0; i < M; i++) worst = Math.Max(worst, i < E ? Math.Abs(c[i]) : -c[i]);
        return worst;
    }

    /// <summary>The ℓ₁ violation of the linearization c + J d.</summary>
    internal double LinearViolation(IReadOnlyList<double> c, double[][] j, IReadOnlyList<double> d)
    {
        var sum = 0.0;
        for (var i = 0; i < M; i++)
        {
            var v = c[i] + Dense.Dot(j[i], d);
            sum += i < E ? Math.Abs(v) : Math.Max(0, -v);
        }
        return sum;
    }

    /// <summary>∇f − Jᵀλ.</summary>
    internal static double[] LagrangianGradient(double[] g, double[][] j, IReadOnlyList<double> lambda)
    {
        var r = (double[])g.Clone();
        for (var i = 0; i < j.Length; i++)
            for (var k = 0; k < r.Length; k++) r[k] -= lambda[i] * j[i][k];
        return r;
    }
}

/// <summary>
/// Sequential quadratic programming and the augmented Lagrangian method for minimize f subject to c_E = 0 and c_I ≥ 0.
/// <para>
/// Every SQP subproblem is the elastic quadratic program minimize ½dᵀBd + ∇fᵀd + ν Σ (vᵢ + wᵢ + tⱼ) subject to c_E + J_E d = v − w and c_I + J_I d ≥ −t with
/// v, w, t ≥ 0, which is always feasible, so an inconsistent linearization needs no separate phase. It is solved by the conic interior-point solver
/// through the exact quadratic-program reformulation, with the data converted to rationals without rounding. The solver gives d; the active set is read
/// from d, and d and the multipliers are then recomputed from the equality-constrained KKT system of that active set, dropping a constraint whose
/// multiplier comes out negative. The KKT residual of the subproblem at the result is checked, and a residual above 10⁻⁶ of the data stops the method
/// as a breakdown. B is damped BFGS (Powell) or the automatic-differentiation Hessian of the Lagrangian shifted to be positive definite. The step is
/// accepted by an Armijo test on the ℓ₁ merit function f + ν Σ |violation|, with ν kept above 1.05 ‖λ‖∞; when the full step is rejected, a second-order
/// correction, the minimum-norm step back onto the linearized active constraints at x + d, is tried before backtracking (the Maratos effect).
/// </para>
/// <para>
/// The augmented Lagrangian method minimizes L_ρ = f − λᵀc_E + (ρ/2)‖c_E‖² + Σ (max(0, μⱼ − ρ cⱼ)² − μⱼ²)/(2ρ) over the inequalities, which is the slack
/// form with the slacks eliminated in closed form, by the trust-region method with the exact Hessian; it then updates λ ← λ − ρ c_E and
/// μ ← max(0, μ − ρ c_I), and multiplies ρ by 10 when the violation has not fallen to a quarter.
/// </para>
/// <para>
/// When the violation stays positive, the method checks whether the point is a stationary point of the ℓ₁ violation: the linear program
/// minimize ‖(c + J d)⁻‖₁ over ‖d‖∞ ≤ 1 cannot reduce the violation of the linearization. Such a point is reported as infeasible-stationary, never as
/// an optimum.
/// </para>
/// </summary>
internal static class ConstrainedMethods
{
    internal const string SqpMethod = "sequential quadratic programming";
    internal const string AugmentedMethod = "augmented Lagrangian (method of multipliers)";
    private const double ActiveTolerance = 1e-7;

    private sealed record QpStep(double[] D, double[] Multipliers, bool Elastic, double LinearViolation, double Residual, int[] Active, string? Failure)
    {
        /// <summary>Why the conic solver did not give the step, when the active-set refinement from the constraints active at x found it instead.</summary>
        internal string? Fallback { get; init; }
    }

    // ---- sequential quadratic programming --------------------------------------------------------------------------------------------------------

    internal static ConstrainedResult Sqp(ConstrainedProblem problem, double[] start, ConstrainedOptions? options = null)
    {
        options ??= new ConstrainedOptions();
        var method = $"{SqpMethod} with {(options.Hessian == SqpHessian.Bfgs ? "damped BFGS" : "the exact Hessian of the Lagrangian")}";
        if (Invalid(problem, start) is { } invalid) return Refused(method, start, invalid);
        var x = (double[])start.Clone();
        if (problem.Evaluate(x) is not { } point) return Refused(method, start, "f or a constraint has no finite value or derivative at the starting point");
        var n = problem.N;
        var m = problem.M;
        var b = Dense.Identity(n);
        var lambda = new double[m];
        var nu = options.InitialPenalty;
        var history = new List<ConstrainedIteration>();
        var notes = new List<string>();
        var events = new HashSet<string>(StringComparer.Ordinal);
        var flags = new HashSet<string>(point.F.Flags.Concat(point.C.Flags), StringComparer.Ordinal);

        for (var k = 1; k <= options.MaximumIterations; k++)
        {
            if (problem.Evaluations > options.MaximumEvaluations)
                return Finish(problem, NumericalStatus.EvaluationLimit, method, x, point, lambda, history, flags, notes, events, "the evaluation budget ran out before the KKT conditions held");
            var g = point.F.Gradient;
            var c = point.C.R;
            var j = point.C.J;
            if (options.Hessian == SqpHessian.Exact)
            {
                var exact = ExactHessian(problem, x, lambda);
                if (exact is null) return Finish(problem, NumericalStatus.NonFinite, method, x, point, lambda, history, flags, notes, events, "the Hessian of the Lagrangian is not finite at the current point");
                b = exact.Value.B;
                if (exact.Value.Shift > 0 && events.Add("shift")) notes.Add($"The Hessian of the Lagrangian was not positive definite at an iterate and was shifted by τI, first with τ = {TrustRegion.Format(exact.Value.Shift)}, so that the subproblem is convex.");
            }

            var qp = Subproblem(problem, b, g, c, j, nu);
            if (qp.Failure is { } failure)
                return Finish(problem, NumericalStatus.Singular, method, x, point, lambda, history, flags, notes, events, $"breakdown: {failure}");
            if (qp.Fallback is { } fallback && events.Add("fallback"))
                notes.Add($"The conic solver did not finish a subproblem ({fallback}); the active-set refinement from the constraints active at the current point found a step that satisfies the KKT conditions of the subproblem, which is then its solution because B is positive definite.");
            var normLambda = Dense.NormInf(qp.Multipliers);
            // The elastic multipliers are ±ν by construction, so they do not raise ν; the elastic branch below does.
            if (!qp.Elastic && nu <= 1.05 * normLambda) nu = Math.Max(2 * nu, 1.5 * normLambda);

            var stationarity = Stationarity(g, j, qp.Multipliers);
            var violation = problem.MaxViolation(c);
            var complementarity = Complementarity(problem, c, qp.Multipliers);
            var dualOk = Enumerable.Range(problem.E, problem.I).All(i => qp.Multipliers[i] >= -options.Tolerance);
            history.Add(new(k, point.F.F, violation, stationarity, nu, Dense.Norm(qp.D), qp.Elastic ? "elastic" : null));
            if (!qp.Elastic && stationarity <= options.Tolerance && violation <= options.Tolerance && complementarity <= options.Tolerance && dualOk)
                return Finish(problem, NumericalStatus.Converged, method, x, point, qp.Multipliers, history, flags, notes, events,
                    $"the KKT conditions hold to {TrustRegion.Format(options.Tolerance)} after {k - 1} steps");

            if (qp.Elastic)
            {
                if (events.Add("elastic")) notes.Add("At least one linearization of the constraints was inconsistent, and the elastic subproblem took a step that reduces the violation instead.");
                if (FeasibilityStationary(problem, c, j) is { } stuck)
                    return Finish(problem, NumericalStatus.Infeasible, method, x, point, lambda, history, flags, notes, events, stuck);
                nu = Math.Min(10 * nu, 1e10);
            }

            var phi = point.F.F + nu * problem.Violation(c);
            var slope = Dense.Dot(g, qp.D) + nu * (problem.LinearViolation(c, j, qp.D) - problem.Violation(c));
            var rounding = 1e-13 * (1 + Math.Abs(phi));
            if (Dense.Norm(qp.D) <= 1e-15 * (1 + Dense.Norm(x)) || !(slope < rounding))
                return Finish(problem, NumericalStatus.Stagnated, method, x, point, qp.Multipliers, history, flags, notes, events,
                    $"the step d is not a descent direction of the ℓ₁ merit function (slope {TrustRegion.Format(slope)}), so no further progress can be measured");
            if (slope > -rounding)
            {
                // The predicted decrease is below the rounding level of the merit function, so it cannot be measured; the full step is taken when it
                // does not raise the merit function above that level.
                var near = Dense.Add(x, qp.D);
                if (problem.Evaluate(near) is not { } nearPoint || Merit(nearPoint, nu, problem) > phi + rounding)
                    return Finish(problem, NumericalStatus.Stagnated, method, x, point, qp.Multipliers, history, flags, notes, events,
                        $"the predicted decrease of the ℓ₁ merit function is at its rounding level (slope {TrustRegion.Format(slope)}) and the full step raises it, so no further progress can be measured");
                if (options.Hessian == SqpHessian.Bfgs)
                    DampedBfgs(b, qp.D, Dense.Add(ConstrainedProblem.LagrangianGradient(nearPoint.F.Gradient, nearPoint.C.J, qp.Multipliers), ConstrainedProblem.LagrangianGradient(g, j, qp.Multipliers), -1));
                x = near;
                point = nearPoint;
                lambda = qp.Multipliers;
                continue;
            }

            double[]? next = null;
            (AdPoint F, ResidualPoint C)? nextPoint = null;
            var trial = Dense.Add(x, qp.D);
            if (problem.Evaluate(trial) is { } full && Merit(full, nu, problem) <= phi + 1e-4 * slope) { next = trial; nextPoint = full; }
            else if (Correction(problem, x, qp, j, problem.Evaluate(trial)) is { } corrected && problem.Evaluate(corrected) is { } soc && Merit(soc, nu, problem) <= phi + 1e-4 * slope)
            {
                next = corrected;
                nextPoint = soc;
                if (events.Add("soc")) notes.Add("The full step was rejected by the merit function and a second-order correction was accepted instead (the Maratos effect).");
                history[^1] = history[^1] with { Event = "second-order correction" };
            }
            else
            {
                for (var alpha = 0.5; alpha >= 1e-10; alpha /= 2)
                {
                    var t = Dense.Add(x, qp.D, alpha);
                    if (problem.Evaluate(t) is { } p && Merit(p, nu, problem) <= phi + 1e-4 * alpha * slope) { next = t; nextPoint = p; break; }
                }
            }
            if (next is null || nextPoint is null)
                return Finish(problem, NumericalStatus.Stagnated, method, x, point, qp.Multipliers, history, flags, notes, events, "no step along d reduced the ℓ₁ merit function enough");
            foreach (var flag in nextPoint.Value.F.Flags.Concat(nextPoint.Value.C.Flags)) flags.Add(flag);

            if (options.Hessian == SqpHessian.Bfgs)
            {
                var s = Dense.Add(next, x, -1);
                var y = Dense.Add(ConstrainedProblem.LagrangianGradient(nextPoint.Value.F.Gradient, nextPoint.Value.C.J, qp.Multipliers), ConstrainedProblem.LagrangianGradient(g, j, qp.Multipliers), -1);
                DampedBfgs(b, s, y);
            }
            var moved = Dense.Norm(Dense.Add(next, x, -1));
            x = next;
            point = nextPoint.Value;
            lambda = qp.Multipliers;
            if (moved <= 1e-15 * (1 + Dense.Norm(x)))
                return Finish(problem, NumericalStatus.Stagnated, method, x, point, lambda, history, flags, notes, events, "the accepted step is at the rounding level of x");
        }
        return Finish(problem, NumericalStatus.MaxIterations, method, x, point, lambda, history, flags, notes, events, $"the iteration budget of {options.MaximumIterations} ran out before the KKT conditions held");
    }

    /// <summary>
    /// The quadratic subproblem: minimize gᵀd + ½dᵀBd subject to c_E + J_E d = 0 and c_I + J_I d ≥ 0. With equalities only, its KKT system is solved
    /// directly. With inequalities, the conic solver finds d and so the active set; when the linearization is inconsistent, the elastic subproblem, with
    /// the violations penalized by ν, is solved instead. The step is then polished on its active set, and its KKT residual is checked.
    /// </summary>
    private static QpStep Subproblem(ConstrainedProblem problem, double[][] b, double[] g, double[] c, double[][] j, double nu)
    {
        var e = problem.E;
        var i = problem.I;
        var scale = Math.Max(1, problem.Violation(c));
        if (i == 0)
        {
            var all = Enumerable.Range(0, e).ToList();
            if (SolveKkt(b, g, c, j, all) is ({ } dk, { } lk) && problem.LinearViolation(c, j, dk) <= 1e-8 * scale)
                return Checked(problem, b, g, c, j, dk, lk, all);
        }
        else
        {
            var (plain, why) = ConicStep(problem, b, g, c, j, nu, elastic: false);
            if (plain is { } d0)
            {
                var seed = Enumerable.Range(0, problem.M).Where(r => r < e || c[r] + Dense.Dot(j[r], d0) <= 1e-6 * (1 + Math.Abs(c[r]))).ToList();
                if (Refine(problem, b, g, c, j, seed) is { } refined) return refined;
                return Failed("the active set of the conic solution of the subproblem could not be confirmed by its KKT system");
            }
            if (why is not null)
            {
                // B is positive definite, so a point that satisfies the KKT conditions of the subproblem is its solution, however it was found.
                var seed = Enumerable.Range(0, problem.M).Where(r => r < e || c[r] <= 1e-6 * (1 + Math.Abs(c[r]))).ToList();
                if (Refine(problem, b, g, c, j, seed) is { } refined) return refined with { Fallback = why };
                return Failed(why);
            }
        }

        var (step, refusal) = ConicStep(problem, b, g, c, j, nu, elastic: true);
        if (step is not { } d) return Failed(refusal ?? "the elastic subproblem has no solution");
        var linear = problem.LinearViolation(c, j, d);
        // The elastic multipliers of the violated linearized constraints are ±ν.
        var violated = new double[problem.M];
        for (var r = 0; r < problem.M; r++)
        {
            var v = c[r] + Dense.Dot(j[r], d);
            violated[r] = r < e ? (Math.Abs(v) > 1e-8 * scale ? -Math.Sign(v) * nu : 0) : (v < -1e-8 * scale ? nu : 0);
        }
        return new(d, violated, linear > 1e-8 * scale, linear, double.NaN, [], null);
    }

    private static QpStep Failed(string why) => new([], [], false, double.NaN, double.NaN, [], why);

    /// <summary>
    /// Solves the subproblem with the conic solver. The plain form returns no step and no reason when the linearization is inconsistent, so that the
    /// elastic form can be tried.
    /// </summary>
    private static (double[]? D, string? Failure) ConicStep(ConstrainedProblem problem, double[][] b, double[] g, double[] c, double[][] j, double nu, bool elastic)
    {
        var n = problem.N;
        var e = problem.E;
        var i = problem.I;
        var total = elastic ? n + 2 * e + i : n;
        var p = new Rational[total * total];
        Array.Fill(p, Rational.Zero);
        for (var r = 0; r < n; r++)
            for (var s = 0; s < n; s++) p[r * total + s] = ConicVerifier.Dyadic(r <= s ? b[r][s] : b[s][r]);
        var q = new Rational[total];
        for (var r = 0; r < total; r++) q[r] = r < n ? ConicVerifier.Dyadic(g[r]) : ConicVerifier.Dyadic(nu);

        var aRows = new List<Rational[]>();
        var aRhs = new List<Rational>();
        for (var r = 0; r < e; r++)
        {
            var row = Zeros(total);
            for (var s = 0; s < n; s++) row[s] = ConicVerifier.Dyadic(j[r][s]);
            if (elastic) { row[n + r] = -Rational.One; row[n + e + r] = Rational.One; }
            aRows.Add(row);
            aRhs.Add(-ConicVerifier.Dyadic(c[r]));
        }
        var gRows = new List<Rational[]>();
        var gRhs = new List<Rational>();
        for (var r = 0; r < i; r++)
        {
            var row = Zeros(total);
            for (var s = 0; s < n; s++) row[s] = -ConicVerifier.Dyadic(j[e + r][s]);
            if (elastic) row[n + 2 * e + r] = -Rational.One;
            gRows.Add(row);
            gRhs.Add(ConicVerifier.Dyadic(c[e + r]));
        }
        for (var r = n; r < total; r++)
        {
            var row = Zeros(total);
            row[r] = -Rational.One;
            gRows.Add(row);
            gRhs.Add(Rational.Zero);
        }
        var (reformulation, refusal) = ConicReformulation.Qp(
            new ExactMatrix(total, total, p), q, Rational.Zero,
            new ExactMatrix(gRows.Count, total, gRows.SelectMany(static row => row)), gRhs,
            e > 0 ? new ExactMatrix(e, total, aRows.SelectMany(static row => row)) : null, e > 0 ? aRhs : null);
        if (reformulation is null) return (null, $"the quadratic subproblem was refused: {refusal}");
        var (solution, solverRefusal) = ConicSolver.Solve(reformulation.Model);
        if (solution is null) return (null, $"the conic solver refused the subproblem: {solverRefusal}");
        if (!elastic && solution.Outcome == ConicOutcome.PrimalInfeasible) return (null, null);
        if (solution.Outcome != ConicOutcome.Optimal)
            return (null, $"the conic solver did not solve the {(elastic ? "elastic " : "")}subproblem ({solution.Outcome}, {solution.Stop}): {solution.Detail}");
        var z = reformulation.MapBack([.. solution.X.Select(ConicVerifier.Dyadic)]).Select(ConicSolver.ToDouble).ToArray();
        return (z[..n], null);
    }

    /// <summary>
    /// Confirms the active set found by the conic solver: the KKT system of the active set is solved, an inequality with a negative multiplier is
    /// released and a violated one is added, for at most a few rounds. Every accepted step satisfies the KKT conditions of the subproblem.
    /// </summary>
    private static QpStep? Refine(ConstrainedProblem problem, double[][] b, double[] g, double[] c, double[][] j, List<int> active)
    {
        var e = problem.E;
        for (var round = 0; round <= 2 * problem.I + 2; round++)
        {
            var (dp, lp) = SolveKkt(b, g, c, j, active);
            if (dp is null || lp is null) return null;
            var negative = active.Where(r => r >= e).Select(r => (Index: r, Value: lp[active.IndexOf(r)])).Where(static t => t.Value < -1e-10).ToList();
            if (negative.Count > 0) { active.Remove(negative.MinBy(static t => t.Value).Index); continue; }
            var outside = Enumerable.Range(e, problem.I).Where(r => !active.Contains(r))
                .Select(r => (Index: r, Value: c[r] + Dense.Dot(j[r], dp))).Where(t => t.Value < -1e-9 * (1 + Math.Abs(c[t.Index]))).ToList();
            if (outside.Count > 0) { active.Add(outside.MinBy(static t => t.Value).Index); active.Sort(); continue; }
            return Checked(problem, b, g, c, j, dp, lp, active);
        }
        return null;
    }

    private static QpStep Checked(ConstrainedProblem problem, double[][] b, double[] g, double[] c, double[][] j, double[] d, double[] activeMultipliers, List<int> active)
    {
        var multipliers = new double[problem.M];
        for (var a = 0; a < active.Count; a++) multipliers[active[a]] = activeMultipliers[a];
        var residual = Dense.NormInf(Dense.Add(Dense.Times(b, d), ConstrainedProblem.LagrangianGradient(g, j, multipliers)));
        var size = Math.Max(1, Math.Max(Dense.NormInf(g), Dense.Frobenius(b) * Dense.NormInf(d)));
        if (residual > 1e-6 * size)
            return Failed($"the KKT residual of the quadratic subproblem at its computed solution is {TrustRegion.Format(residual)}, above 10⁻⁶ of the data ({TrustRegion.Format(size)})");
        return new(d, multipliers, false, problem.LinearViolation(c, j, d), residual, [.. active], null);
    }

    /// <summary>Solves [B −Aᵀ; A 0][d; λ] = [−g; −c_A] by the SVD least-squares routine.</summary>
    private static (double[]? D, double[]? Lambda) SolveKkt(double[][] b, double[] g, double[] c, double[][] j, List<int> active)
    {
        var n = g.Length;
        var k = active.Count;
        var size = n + k;
        var matrix = new double[size * size];
        var rhs = new double[size];
        for (var r = 0; r < n; r++)
        {
            for (var s = 0; s < n; s++) matrix[r * size + s] = b[r][s];
            for (var a = 0; a < k; a++) matrix[r * size + n + a] = -j[active[a]][r];
            rhs[r] = -g[r];
        }
        for (var a = 0; a < k; a++)
        {
            for (var s = 0; s < n; s++) matrix[(n + a) * size + s] = j[active[a]][s];
            rhs[n + a] = -c[active[a]];
        }
        var fit = DenseSpectral.LeastSquaresSvd(new DenseMatrix(size, size, matrix), rhs);
        if (fit.Value is not { } solution || solution.ResidualNorm > 1e-9 * Math.Max(1, Dense.Norm(rhs))) return (null, null);
        return (solution.Estimate[..n], solution.Estimate[n..]);
    }

    /// <summary>The minimum-norm step d̂ with A d̂ = −c_A(x + d) for the active set of the subproblem, so that x + d + d̂ is back on the linearized constraints.</summary>
    private static double[]? Correction(ConstrainedProblem problem, double[] x, QpStep qp, double[][] j, (AdPoint F, ResidualPoint C)? full)
    {
        if (full is not { } at || qp.Active.Length == 0 || qp.Elastic) return null;
        var rows = qp.Active.Select(a => j[a]).ToArray();
        var target = qp.Active.Select(a => -at.C.R[a]).ToArray();
        var fit = DenseSpectral.LeastSquaresSvd(DenseMatrix.FromRows(rows), target);
        return fit.Value is { } solution ? Dense.Add(Dense.Add(x, qp.D), solution.Estimate) : null;
    }

    private static double Merit((AdPoint F, ResidualPoint C) p, double nu, ConstrainedProblem problem) => p.F.F + nu * problem.Violation(p.C.R);

    /// <summary>
    /// Powell's damped BFGS update: with r = θy + (1 − θ)Bs, where θ = 1 when sᵀy ≥ 0.2 sᵀBs and θ = 0.8 sᵀBs/(sᵀBs − sᵀy) otherwise, so sᵀr ≥ 0.2 sᵀBs
    /// and B stays positive definite.
    /// </summary>
    internal static void DampedBfgs(double[][] b, double[] s, double[] y)
    {
        var bs = Dense.Times(b, s);
        var sbs = Dense.Dot(s, bs);
        if (!(sbs > 0)) return;
        var sy = Dense.Dot(s, y);
        var theta = sy >= 0.2 * sbs ? 1 : 0.8 * sbs / (sbs - sy);
        var r = Dense.Add(Dense.Scale(y, theta), bs, 1 - theta);
        var sr = Dense.Dot(s, r);
        if (!(sr > 0)) return;
        var n = s.Length;
        for (var a = 0; a < n; a++)
            for (var c = 0; c < n; c++) b[a][c] += -bs[a] * bs[c] / sbs + r[a] * r[c] / sr;
        for (var a = 0; a < n; a++)
            for (var c = a + 1; c < n; c++) b[a][c] = b[c][a] = (b[a][c] + b[c][a]) / 2;
    }

    /// <summary>∇²f − Σ λᵢ ∇²cᵢ from automatic differentiation, shifted by the smallest τ in {0, 10⁻⁸, 10⁻⁷, ...} · max(1, ‖H‖_F) that makes it positive definite.</summary>
    private static (double[][] B, double Shift)? ExactHessian(ConstrainedProblem problem, double[] x, double[] lambda)
    {
        var h = problem.Objective.Hessian(x);
        var s = problem.Constraints.SecondOrderTerm(x, lambda);
        if (h is null || s is null) return null;
        var n = problem.N;
        var b = Dense.Zero(n, n);
        for (var a = 0; a < n; a++)
            for (var c = 0; c < n; c++) b[a][c] = h[a][c] - s[a][c];
        if (Dense.Cholesky(b) is not null) return (b, 0);
        var size = Math.Max(1, Dense.Frobenius(b));
        for (var tau = 1e-8; tau <= 1e8; tau *= 10)
        {
            var shifted = b.Select((row, a) => row.Select((v, c) => a == c ? v + tau * size : v).ToArray()).ToArray();
            if (Dense.Cholesky(shifted) is not null) return (shifted, tau * size);
        }
        return null;
    }

    // ---- augmented Lagrangian -----------------------------------------------------------------------------------------------------------------

    internal static ConstrainedResult AugmentedLagrangian(ConstrainedProblem problem, double[] start, ConstrainedOptions? options = null)
    {
        options ??= new ConstrainedOptions();
        const string method = AugmentedMethod;
        if (Invalid(problem, start) is { } invalid) return Refused(method, start, invalid);
        var x = (double[])start.Clone();
        if (problem.Evaluate(x) is not { } point) return Refused(method, start, "f or a constraint has no finite value or derivative at the starting point");
        var m = problem.M;
        var lambda = new double[m];
        var rho = options.InitialPenalty;
        var previous = double.PositiveInfinity;
        var history = new List<ConstrainedIteration>();
        var notes = new List<string> { "Each subproblem is minimized by the trust-region method with the exact Hessian; the inequalities enter through max(0, μ − ρc)², so no bounds are needed." };
        var events = new HashSet<string>(StringComparer.Ordinal);
        var flags = new HashSet<string>(point.F.Flags.Concat(point.C.Flags), StringComparer.Ordinal);
        var inner = 0;
        for (var k = 1; k <= options.MaximumIterations; k++)
        {
            var objective = new AdObjective(Augmented(problem, lambda, rho), problem.Variables);
            var run = TrustRegion.Minimize(objective, x, new TrustRegionOptions { GradientTolerance = 1e-12, MaximumIterations = 500, MaximumEvaluations = Math.Max(1, options.MaximumEvaluations - problem.Evaluations - inner) });
            inner += run.Evaluations;
            if (run.Status is NumericalStatus.MaxIterations or NumericalStatus.EvaluationLimit)
                return Finish(problem, NumericalStatus.EvaluationLimit, method, x, point, lambda, history, flags, notes, events, $"the budget ran out inside subproblem {k} ({run.Detail})", inner);
            if (run.Status == NumericalStatus.Diverged)
            {
                if (events.Add("unbounded")) notes.Add("A subproblem was unbounded below, so ρ was increased before it was solved again.");
                rho *= 10;
                if (rho > 1e10) return Finish(problem, NumericalStatus.Unbounded, method, x, point, lambda, history, flags, notes, events, "the subproblems stay unbounded below as ρ grows, so the problem may be unbounded", inner);
                continue;
            }
            if (run.X.Any(static v => !double.IsFinite(v)) || problem.Evaluate(run.X) is not { } next)
                return Finish(problem, NumericalStatus.NonFinite, method, x, point, lambda, history, flags, notes, events, "the subproblem ended at a point where f or a constraint is not finite", inner);
            x = run.X;
            point = next;
            foreach (var flag in run.Flags) flags.Add(flag);
            var c = point.C.R;
            for (var i = 0; i < m; i++) lambda[i] = i < problem.E ? lambda[i] - rho * c[i] : Math.Max(0, lambda[i] - rho * c[i]);
            var violation = problem.MaxViolation(c);
            var stationarity = Stationarity(point.F.Gradient, point.C.J, lambda);
            history.Add(new(k, point.F.F, violation, stationarity, rho, double.NaN, run.Converged ? null : run.Status.ToString()));
            if (violation <= options.Tolerance && stationarity <= options.Tolerance && Complementarity(problem, c, lambda) <= options.Tolerance)
                return Finish(problem, NumericalStatus.Converged, method, x, point, lambda, history, flags, notes, events, $"the KKT conditions hold to {TrustRegion.Format(options.Tolerance)} after {k} subproblems", inner);
            if (problem.Evaluations + inner > options.MaximumEvaluations)
                return Finish(problem, NumericalStatus.EvaluationLimit, method, x, point, lambda, history, flags, notes, events, "the evaluation budget ran out before the KKT conditions held", inner);
            if (violation > 0.25 * previous) rho *= 10;
            previous = violation;
            if (rho > 1e10)
            {
                if (SquaredFeasibilityStationary(problem, c, point.C.J) is { } stuck)
                    return Finish(problem, NumericalStatus.Infeasible, method, x, point, lambda, history, flags, notes, events, stuck, inner);
                return Finish(problem, NumericalStatus.Stagnated, method, x, point, lambda, history, flags, notes, events, "ρ passed 10¹⁰ without the violation falling to the tolerance", inner);
            }
        }
        return Finish(problem, NumericalStatus.MaxIterations, method, x, point, lambda, history, flags, notes, events, $"the budget of {options.MaximumIterations} subproblems ran out before the KKT conditions held", inner);
    }

    /// <summary>L_ρ as an expression, with the current multipliers and penalty written in as numbers.</summary>
    internal static ExpressionNode Augmented(ConstrainedProblem problem, IReadOnlyList<double> lambda, double rho)
    {
        var terms = new List<ExpressionNode> { problem.F };
        var r = NumericalOperations.Number(rho);
        for (var i = 0; i < problem.M; i++)
        {
            var c = i < problem.E ? problem.Equalities[i] : problem.Inequalities[i - problem.E];
            var l = NumericalOperations.Number(lambda[i]);
            if (i < problem.E)
            {
                terms.Add(Ex.Neg(Ex.Mul(l, c)));
                terms.Add(Ex.Mul(Ex.Div(r, Ex.Int(2)), Ex.Pow(c, Ex.Int(2))));
            }
            else
            {
                var shifted = Ex.Fn("max", [Ex.Int(0), Ex.Sub(l, Ex.Mul(r, c))]);
                terms.Add(Ex.Div(Ex.Sub(Ex.Pow(shifted, Ex.Int(2)), Ex.Pow(l, Ex.Int(2))), Ex.Mul(Ex.Int(2), r)));
            }
        }
        return terms.Aggregate(static (a, t) => Ex.Add(a, t));
    }

    // ---- shared -----------------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// Whether x is a stationary point of the ℓ₁ violation: the linear program minimize Σ (vᵢ + wᵢ) + Σ tⱼ subject to c_E + J_E d = v − w,
    /// c_I + J_I d ≥ −t, v, w, t ≥ 0 and −1 ≤ dₖ ≤ 1, solved by the conic solver through the same exact reformulation, cannot reduce the violation of the
    /// linearization below (1 − 10⁻⁸) times the violation at x. Returns the report, or null when the violation can still be reduced.
    /// </summary>
    /// <summary>
    /// The test the augmented Lagrangian method needs: as ρ grows, its subproblems minimize ½‖v‖², where v is c_E with the violated part of c_I, so an
    /// infeasible problem ends at a stationary point of ½‖v‖², where Σ vᵢ∇cᵢ = 0. That point need not be stationary for the ℓ₁ violation.
    /// </summary>
    private static string? SquaredFeasibilityStationary(ConstrainedProblem problem, double[] c, double[][] j)
    {
        var v = c.Select((value, r) => r < problem.E ? value : Math.Min(0, value)).ToArray();
        var size = Dense.NormInf(v);
        if (size <= 1e-9) return null;
        var gradient = new double[problem.N];
        var rows = 1.0;
        for (var r = 0; r < problem.M; r++)
        {
            for (var s = 0; s < problem.N; s++) gradient[s] += v[r] * j[r][s];
            rows = Math.Max(rows, Dense.NormInf(j[r]));
        }
        var norm = Dense.NormInf(gradient);
        if (norm > 1e-6 * size * rows) return null;
        return $"infeasible-stationary: the constraints are violated by {TrustRegion.Format(problem.Violation(c))} in the ℓ₁ sense, and the gradient Σ vᵢ∇cᵢ of half the squared violation is {TrustRegion.Format(norm)}, so the point is a stationary point of the squared violation and the problem is locally infeasible here; no optimum is reported";
    }

    private static string? FeasibilityStationary(ConstrainedProblem problem, double[] c, double[][] j)
    {
        var violation = problem.Violation(c);
        if (violation <= 1e-9) return null;
        var n = problem.N;
        var e = problem.E;
        var i = problem.I;
        var total = n + 2 * e + i;
        var q = new Rational[total];
        for (var r = 0; r < total; r++) q[r] = r < n ? Rational.Zero : Rational.One;
        var aRows = new List<Rational[]>();
        var aRhs = new List<Rational>();
        for (var r = 0; r < e; r++)
        {
            var row = Zeros(total);
            for (var s = 0; s < n; s++) row[s] = ConicVerifier.Dyadic(j[r][s]);
            row[n + r] = -Rational.One;
            row[n + e + r] = Rational.One;
            aRows.Add(row);
            aRhs.Add(-ConicVerifier.Dyadic(c[r]));
        }
        var gRows = new List<Rational[]>();
        var gRhs = new List<Rational>();
        for (var r = 0; r < i; r++)
        {
            var row = Zeros(total);
            for (var s = 0; s < n; s++) row[s] = -ConicVerifier.Dyadic(j[e + r][s]);
            row[n + 2 * e + r] = -Rational.One;
            gRows.Add(row);
            gRhs.Add(ConicVerifier.Dyadic(c[e + r]));
        }
        for (var r = 0; r < total; r++)
        {
            if (r < n)
            {
                var up = Zeros(total);
                up[r] = Rational.One;
                gRows.Add(up);
                gRhs.Add(Rational.One);
            }
            var down = Zeros(total);
            down[r] = -Rational.One;
            gRows.Add(down);
            gRhs.Add(r < n ? Rational.One : Rational.Zero);
        }
        var (reformulation, _) = ConicReformulation.Qp(
            ExactMatrix.Zero(total, total), q, Rational.Zero,
            new ExactMatrix(gRows.Count, total, gRows.SelectMany(static row => row)), gRhs,
            e > 0 ? new ExactMatrix(e, total, aRows.SelectMany(static row => row)) : null, e > 0 ? aRhs : null);
        if (reformulation is null) return null;
        var (solution, _) = ConicSolver.Solve(reformulation.Model);
        if (solution is null || solution.Outcome != ConicOutcome.Optimal) return null;
        var z = reformulation.MapBack([.. solution.X.Select(ConicVerifier.Dyadic)]).Select(ConicSolver.ToDouble).ToArray();
        var best = problem.LinearViolation(c, j, z[..n]);
        if (best < (1 - 1e-8) * violation - 1e-12) return null;
        return $"infeasible-stationary: the constraints are violated by {TrustRegion.Format(violation)} in the ℓ₁ sense, and the best step of length at most 1 in each coordinate leaves the linearized violation at {TrustRegion.Format(best)}, so the point is a stationary point of the violation and the problem is locally infeasible here; no optimum is reported";
    }

    private static ConstrainedResult Finish(
        ConstrainedProblem problem, NumericalStatus status, string method, double[] x, (AdPoint F, ResidualPoint C) point, double[] lambda,
        List<ConstrainedIteration> history, HashSet<string> flags, List<string> notes, HashSet<string> events, string detail, int extraEvaluations = 0)
    {
        var c = point.C.R;
        var j = point.C.J;
        var qualification = Qualify(problem, c, j, lambda);
        var all = new List<string>(notes);
        if (!qualification.Licq)
            all.Add($"LICQ fails: the {qualification.Active.Length} active constraint gradients have numerical rank {qualification.Rank} (smallest singular value {TrustRegion.Format(qualification.SmallestSingular)}), so the multipliers are not unique or may not exist.");
        if (qualification.RedundantEqualities)
            all.Add($"The equality constraint gradients have rank {qualification.EqualityRank} of {qualification.EqualityCount}: an equality is redundant, so the Jacobian is rank-deficient.");
        if (qualification.Degenerate.Length > 0)
            all.Add($"Strict complementarity fails: active inequality {string.Join(", ", qualification.Degenerate.Select(a => a - problem.E + 1))} has multiplier zero.");
        if (flags.Count > 0) all.Add($"Automatic differentiation flagged: {string.Join("; ", flags)}.");
        return new(status, method, x, point.F.F, lambda, problem.MaxViolation(c), Stationarity(point.F.Gradient, j, lambda), Complementarity(problem, c, lambda),
            qualification, [.. flags], [.. history], history.Count, problem.Evaluations + extraEvaluations, [.. all], detail);
    }

    internal static ConstraintQualification Qualify(ConstrainedProblem problem, double[] c, double[][] j, IReadOnlyList<double> lambda)
    {
        var active = Enumerable.Range(0, problem.M).Where(i => i < problem.E || Math.Abs(c[i]) <= ActiveTolerance).ToImmutableArray();
        var (rank, smallest) = Rank([.. active.Select(a => j[a])], problem.N);
        var (equalityRank, _) = Rank([.. Enumerable.Range(0, problem.E).Select(a => j[a])], problem.N);
        var size = Math.Max(1, Dense.NormInf(lambda));
        var degenerate = active.Where(a => a >= problem.E && Math.Abs(lambda[a]) <= ActiveTolerance * size).ToImmutableArray();
        return new(active, rank, smallest, equalityRank, problem.E, degenerate);
    }

    private static (int Rank, double Smallest) Rank(double[][] rows, int n)
    {
        if (rows.Length == 0) return (0, double.NaN);
        var svd = DenseSpectral.SingularValueDecomposition(DenseMatrix.FromRows(rows));
        if (svd.Value is not { } value) return (0, double.NaN);
        var sigma = value.SingularValues.OrderByDescending(static v => v).ToArray();
        var count = Math.Min(rows.Length, n);
        var values = sigma.Take(count).Concat(Enumerable.Repeat(0.0, Math.Max(0, count - sigma.Length))).ToArray();
        var threshold = 1e-8 * Math.Max(values[0], 1e-300) * Math.Max(rows.Length, n);
        return (values.Count(v => v > threshold), rows.Length > n ? 0 : values[^1]);
    }

    private static double Stationarity(double[] g, double[][] j, IReadOnlyList<double> lambda) =>
        Dense.NormInf(ConstrainedProblem.LagrangianGradient(g, j, lambda)) / Math.Max(1, Dense.NormInf(g));

    private static double Complementarity(ConstrainedProblem problem, double[] c, IReadOnlyList<double> lambda)
    {
        var worst = 0.0;
        for (var i = problem.E; i < problem.M; i++) worst = Math.Max(worst, Math.Abs(lambda[i] * c[i]));
        return worst;
    }

    private static string? Invalid(ConstrainedProblem problem, double[] start)
    {
        if (problem.N == 0) return "there are no variables";
        if (problem.M == 0) return "there are no constraints; use trustmin for an unconstrained problem";
        if (start.Length != problem.N) return $"the starting point has {start.Length} entries for {problem.N} variables";
        if (start.Any(static v => !double.IsFinite(v))) return "the starting point must be finite";
        return null;
    }

    private static ConstrainedResult Refused(string method, double[] start, string why) =>
        new(NumericalStatus.InvalidArgument, method, start, double.NaN, [], double.NaN, double.NaN, double.NaN, null, [], [], 0, 0, [], why);

    private static Rational[] Zeros(int count)
    {
        var row = new Rational[count];
        Array.Fill(row, Rational.Zero);
        return row;
    }
}
