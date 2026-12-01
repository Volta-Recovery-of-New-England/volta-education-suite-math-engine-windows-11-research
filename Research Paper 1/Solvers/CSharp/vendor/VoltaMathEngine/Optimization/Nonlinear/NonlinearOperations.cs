using System.Collections.Immutable;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Calculus.AutoDiff;
using VoltaMathEngine.Calculus.Variations;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.Optimization.Convex;
using VoltaMathEngine.Symbolics;
using Ex = VoltaMathEngine.Calculus.Ex;

namespace VoltaMathEngine.Optimization.Nonlinear;

/// <summary>
/// Calculator calls for local nonlinear optimization with derivatives from automatic differentiation. trustmin(f, vector(x, y), vector(a, b)) runs a
/// trust-region method from (a, b); an optional fourth argument picks the subproblem solver (moresorensen, steihaug or dogleg) and a fifth the Hessian
/// (exact or bfgs). A converged point is then checked exactly: when a rounding of it makes the symbolic gradient exactly zero, the exact Hessian decides
/// whether it is a strict local minimum. Otherwise the answer stays numerical, and its second-order claim is the one the solver supports.
/// lsqfit fits parameters by nonlinear least squares, from residuals or from a model and data with optional weights, and reports the covariance hook.
/// sqp and auglag find a local minimum subject to equality and inequality constraints, and the point they reach is checked exactly as a KKT point.
/// </summary>
internal static class NonlinearOperations
{
    internal const string TrustName = "trust-region-minimum";

    internal const string FitName = "least-squares-fit";

    internal const string SqpName = "sequential-quadratic-programming";

    internal const string AugmentedName = "augmented-lagrangian";

    internal static ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =>
    [
        (TrustName, "A local minimum by a trust-region method with automatic-differentiation derivatives: trustmin(f, vector(x, y), vector(a, b)), optionally with moresorensen, steihaug or dogleg and then exact or bfgs", (e, _) => Guard(e, TrustName, Trust)),
        (FitName, "Nonlinear least squares by Levenberg–Marquardt: lsqfit(vector(r1, r2, ...), vector(b1, b2), vector(start)) for residuals, or lsqfit(model, t, vector(t1, ...), vector(y1, ...), vector(b1, b2), vector(start)[, vector(w1, ...)]) for data", (e, _) => Guard(e, FitName, Fit)),
        (SqpName, "A local minimum subject to constraints by sequential quadratic programming: sqp(f, vector(x+y=1, x^2+y^2<=4), vector(x, y), vector(a, b)), optionally with bfgs or exact for the Hessian of the Lagrangian", (e, _) => Guard(e, SqpName, call => Constrained(call, true))),
        (AugmentedName, "A local minimum subject to constraints by the augmented Lagrangian method: auglag(f, vector(x+y=1, x^2+y^2<=4), vector(x, y), vector(a, b))", (e, _) => Guard(e, AugmentedName, call => Constrained(call, false))),
    ];

    private static SymbolicResult Guard(ExpressionNode expression, string operation, Func<FunctionExpression, SymbolicResult> handler)
    {
        try { return expression is FunctionExpression call ? handler(call) : SymbolicResult.Failed($"The {operation} operation expects a call.", operation); }
        catch (AdException ex) { return VariationsOperations.Report(operation, VariationsOperations.Symbol("none"), VariationsDisposition.Refused, AmpStatus.Formal, [], ex.Message); }
        catch (VariationsStop stop) { return VariationsOperations.Report(operation, VariationsOperations.Symbol("none"), stop.Disposition, AmpStatus.Formal, [], stop.Message); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            return SymbolicResult.Failed($"refused: {ex.Message}", operation);
        }
    }

    private static SymbolicResult Trust(FunctionExpression call)
    {
        if (call.Name != "trustmin" || call.Arguments.Length is < 3 or > 5)
            return SymbolicResult.Failed($"The {TrustName} operation expects trustmin with 3 to 5 arguments.", TrustName);
        var variables = AutoDiffOperations.Names(call.Arguments[1], "variables");
        var start = AutoDiffOperations.Numbers(call.Arguments[2], "starting point", variables.Length);
        var options = new TrustRegionOptions();
        if (call.Arguments.Length >= 4)
            options = options with
            {
                Subproblem = Word(call.Arguments[3]) switch
                {
                    "moresorensen" => TrustSubproblem.MoreSorensen,
                    "steihaug" => TrustSubproblem.SteihaugToint,
                    "dogleg" => TrustSubproblem.Dogleg,
                    _ => throw new AdException("The fourth argument names the subproblem solver: moresorensen, steihaug or dogleg."),
                },
            };
        if (call.Arguments.Length == 5)
            options = options with
            {
                Hessian = Word(call.Arguments[4]) switch
                {
                    "exact" => TrustHessian.Exact,
                    "bfgs" => TrustHessian.Bfgs,
                    _ => throw new AdException("The fifth argument names the Hessian: exact or bfgs."),
                },
            };
        var f = call.Arguments[0];
        var result = TrustRegion.Minimize(new AdObjective(f, variables), start, options);
        return TrustAnswer(f, variables, result);
    }

    private static SymbolicResult Fit(FunctionExpression call)
    {
        if (call.Name != "lsqfit" || call.Arguments.Length is not (3 or 6 or 7))
            return SymbolicResult.Failed($"The {FitName} operation expects lsqfit with 3 arguments for residuals, or 6 or 7 for a model and data.", FitName);
        var notes = new List<string>();
        IReadOnlyList<ExpressionNode> residuals;
        string[] parameters;
        double[] start;
        if (call.Arguments.Length == 3)
        {
            residuals = AutoDiffOperations.Items(call.Arguments[0]);
            parameters = AutoDiffOperations.Names(call.Arguments[1], "parameters");
            start = AutoDiffOperations.Numbers(call.Arguments[2], "starting point", parameters.Length);
            notes.Add("The residuals are as given and are not weighted.");
        }
        else
        {
            var model = call.Arguments[0];
            if (call.Arguments[1] is not SymbolExpression { Name: var t }) throw new AdException("The second argument names the independent variable of the model.");
            var ts = Data(call.Arguments[2], "values of the independent variable");
            var ys = Data(call.Arguments[3], "observed values");
            if (ys.Length != ts.Length) throw new AdException($"There are {ts.Length} values of {t} and {ys.Length} observed values; give one of each per observation.");
            parameters = AutoDiffOperations.Names(call.Arguments[4], "parameters");
            if (parameters.Contains(t, StringComparer.Ordinal)) throw new AdException($"{t} is the independent variable and cannot also be a parameter.");
            start = AutoDiffOperations.Numbers(call.Arguments[5], "starting point", parameters.Length);
            double[]? weights = null;
            if (call.Arguments.Length == 7)
            {
                weights = Data(call.Arguments[6], "weights");
                if (weights.Length != ts.Length) throw new AdException($"There are {ts.Length} observations and {weights.Length} weights; give one weight per observation.");
                if (weights.Any(static w => !(w > 0))) throw new AdException("Every weight must be positive.");
            }
            var built = new List<ExpressionNode>();
            for (var i = 0; i < ts.Length; i++)
            {
                var r = Ex.Sub(Ex.Substitute(model, t, NumericalOperations.Number(ts[i])), NumericalOperations.Number(ys[i]));
                built.Add(weights is null ? r : Ex.Mul(NumericalOperations.Number(Math.Sqrt(weights[i])), r));
            }
            residuals = built;
            notes.Add(weights is null
                ? $"The residuals are rᵢ = f({t}ᵢ, θ) − yᵢ for {ts.Length} observations, unweighted."
                : $"The residuals are rᵢ = √wᵢ (f({t}ᵢ, θ) − yᵢ) for {ts.Length} observations, so S is the weighted sum Σ wᵢ (f({t}ᵢ, θ) − yᵢ)², and s² estimates the variance of an observation of weight 1.");
        }
        var result = LeastSquaresSolver.Fit(new AdResiduals(residuals, parameters), start);
        return FitAnswer(parameters, result, notes);
    }

    private static SymbolicResult Constrained(FunctionExpression call, bool sqp)
    {
        var operation = sqp ? SqpName : AugmentedName;
        if (call.Name != (sqp ? "sqp" : "auglag") || call.Arguments.Length < 4 || call.Arguments.Length > (sqp ? 5 : 4))
            return SymbolicResult.Failed(sqp ? $"The {operation} operation expects sqp with 4 or 5 arguments." : $"The {operation} operation expects auglag with 4 arguments.", operation);
        var variables = AutoDiffOperations.Names(call.Arguments[2], "variables");
        var start = AutoDiffOperations.Numbers(call.Arguments[3], "starting point", variables.Length);
        var equalities = new List<ExpressionNode>();
        var inequalities = new List<ExpressionNode>();
        foreach (var node in AutoDiffOperations.Items(call.Arguments[1]))
        {
            if (node is not BinaryExpression { Operator: "=" or "==" or "<=" or ">=" or "<" or ">" } relation)
                throw new AdException("Each constraint must be a relation such as x+y=1, x^2+y^2<=4 or x>=0.");
            switch (relation.Operator)
            {
                case "<" or ">":
                    throw new AdException("A strict inequality has no minimum on its boundary, where a constrained minimum usually lies; write it with <= or >=.");
                case "=" or "==":
                    equalities.Add(Ex.Sub(relation.Left, relation.Right));
                    break;
                case ">=":
                    inequalities.Add(Ex.Sub(relation.Left, relation.Right));
                    break;
                default:
                    inequalities.Add(Ex.Sub(relation.Right, relation.Left));
                    break;
            }
        }
        var options = new ConstrainedOptions();
        if (call.Arguments.Length == 5)
            options = options with
            {
                Hessian = Word(call.Arguments[4]) switch
                {
                    "bfgs" => SqpHessian.Bfgs,
                    "exact" => SqpHessian.Exact,
                    _ => throw new AdException("The fifth argument names the Hessian of the Lagrangian: bfgs or exact."),
                },
            };
        var problem = new ConstrainedProblem(call.Arguments[0], equalities, inequalities, variables);
        var result = sqp ? ConstrainedMethods.Sqp(problem, start, options) : ConstrainedMethods.AugmentedLagrangian(problem, start, options);
        return ConstrainedAnswer(operation, problem, result);
    }

    internal static SymbolicResult ConstrainedAnswer(string operation, ConstrainedProblem problem, ConstrainedResult result)
    {
        if (result.Status == NumericalStatus.InvalidArgument)
            return VariationsOperations.Report(operation, VariationsOperations.Symbol("none"), VariationsDisposition.Refused, AmpStatus.Formal, [], result.Detail);
        var notes = new List<string> { $"Method: {result.Method}.", "The constraints are written c(x) = 0 for each equality and c(x) ≥ 0 for each inequality, in the order given, and the multipliers satisfy ∇f = Σ λᵢ ∇cᵢ with λᵢ ≥ 0 for each inequality." };
        notes.AddRange(result.Notes);
        var numeric = Ex.Fn("vector", [.. result.X.Select(NumericalOperations.Number)]);
        var at = TrustRegion.Point(result.X);
        var kkt = new VariationsCondition("KKT conditions", result.Status == NumericalStatus.Converged ? VariationsDisposition.Proven : VariationsDisposition.Unverified, AmpStatus.Numerical,
            $"stationarity {TrustRegion.Format(result.Stationarity)}, violation {TrustRegion.Format(result.Violation)}, complementarity {TrustRegion.Format(result.Complementarity)} at {at} with multipliers {TrustRegion.Point(result.Multipliers)}");
        switch (result.Status)
        {
            case NumericalStatus.MaxIterations or NumericalStatus.EvaluationLimit:
                return VariationsOperations.Report(operation, numeric, VariationsDisposition.ResourceLimited, AmpStatus.Numerical, [kkt],
                    $"{result.Detail}; the last point is {at}, where the KKT conditions were not shown to hold", notes);
            case NumericalStatus.Infeasible:
                notes.Add("Infeasibility is local: another starting point may reach a feasible region.");
                return VariationsOperations.Report(operation, VariationsOperations.Symbol("none"), VariationsDisposition.Unverified, AmpStatus.Numerical,
                    [new("infeasible-stationary", VariationsDisposition.Unverified, AmpStatus.Numerical, result.Detail)], $"{result.Detail}; the last point is {at}", notes);
            case NumericalStatus.Unbounded:
                return VariationsOperations.Report(operation, VariationsOperations.Symbol("unbounded"), VariationsDisposition.Unverified, AmpStatus.Numerical, [kkt],
                    $"{result.Detail}; the last point is {at} with f = {TrustRegion.Format(result.F)}", notes);
            case NumericalStatus.Converged:
                break;
            default:
                return VariationsOperations.Report(operation, numeric, VariationsDisposition.Unverified, AmpStatus.Numerical, [kkt], $"{result.Detail}; the last point is {at}", notes);
        }

        var exact = ExactKktPoint.Check(problem.F, problem.Equalities, problem.Inequalities, problem.Variables, result.X, result.Multipliers);
        notes.Insert(0, $"Exact check: {exact.Detail}.");
        if (exact.Kind == KktKind.Undecided)
            return VariationsOperations.Report(operation, numeric, VariationsDisposition.Unverified, AmpStatus.Numerical, [kkt],
                $"{result.Detail}. The point {at} is numerical: no rounding of it is an exact KKT point", notes);

        var point = Ex.Fn("vector", [.. exact.Point.Select(static r => (ExpressionNode)Ex.Rat(r))]);
        var where = $"({string.Join(", ", exact.Point.Select(ConvexText.Number))})";
        var multipliers = exact.Multipliers.IsDefaultOrEmpty ? null : $"({string.Join(", ", exact.Multipliers.Select(ConvexText.Number))})";
        var feasible = new VariationsCondition("feasible", VariationsDisposition.Proven, AmpStatus.Exact, $"every constraint holds exactly at {where}, which is {TrustRegion.Format(exact.Distance)} from the numerical point");
        notes.Add("Only local optimality is examined: nothing here shows that the point is a global minimum.");
        switch (exact.Kind)
        {
            case KktKind.StrictLocalMinimum:
                return VariationsOperations.Report(operation, point, VariationsDisposition.Proven, AmpStatus.Exact,
                [
                    feasible,
                    new("KKT point", VariationsDisposition.Proven, AmpStatus.Exact, $"∇f = Σ λᵢ ∇cᵢ exactly with λ = {multipliers}"),
                    new("LICQ", VariationsDisposition.Proven, AmpStatus.Exact, $"the {exact.Active.Length} active constraint gradients are linearly independent"),
                    new("strict local minimum (local)", VariationsDisposition.Proven, AmpStatus.Exact, $"the exact Hessian of the Lagrangian is positive definite on the critical directions, inertia {exact.ReducedInertia}"),
                ], $"{where} is a strict local minimum (local), with multipliers {multipliers}", notes);
            case KktKind.NotLocalMinimum:
                return VariationsOperations.Report(operation, point, VariationsDisposition.Failed, AmpStatus.Exact,
                [
                    feasible,
                    new("KKT point", VariationsDisposition.Proven, AmpStatus.Exact, $"∇f = Σ λᵢ ∇cᵢ exactly with λ = {multipliers}"),
                    new("local minimum", VariationsDisposition.Failed, AmpStatus.Exact, $"with strict complementarity the critical directions form a subspace, and the exact Hessian of the Lagrangian has a negative direction on it, inertia {exact.ReducedInertia}"),
                ], $"{where} is a KKT point but not a local minimum", notes);
            case KktKind.LicqFails:
                return VariationsOperations.Report(operation, point, VariationsDisposition.Unknown, AmpStatus.Exact,
                [
                    feasible,
                    new("LICQ", VariationsDisposition.Failed, AmpStatus.Exact, $"the {exact.Active.Length} active constraint gradients have rank {exact.Rank}"),
                    new("KKT point", multipliers is null ? VariationsDisposition.Unknown : VariationsDisposition.Proven, AmpStatus.Exact,
                        multipliers is null ? "no nonnegative multipliers were found exactly" : $"one solution is λ = {multipliers}; the multipliers are not unique"),
                ], $"{where} is feasible, but LICQ fails there, so the second-order test is not applied", notes);
            default:
                return VariationsOperations.Report(operation, point, VariationsDisposition.Unknown, AmpStatus.Exact,
                [
                    feasible,
                    new("KKT point", VariationsDisposition.Proven, AmpStatus.Exact, $"∇f = Σ λᵢ ∇cᵢ exactly with λ = {multipliers}"),
                    new("local minimum", VariationsDisposition.Unknown, AmpStatus.Exact, $"the second-order test does not decide, inertia {exact.ReducedInertia?.ToString() ?? "not computed"}"),
                ], $"{where} is an exact KKT point, but the second-order test cannot decide whether it is a local minimum", notes);
        }
    }

    private static double[] Data(ExpressionNode node, string what)
    {
        var items = AutoDiffOperations.Items(node);
        if (items.Count == 0) throw new AdException($"Give at least one of the {what}.");
        var values = new double[items.Count];
        for (var i = 0; i < items.Count; i++)
            if (!NumericalOperations.TryConstant(items[i], out values[i]) || !double.IsFinite(values[i])) throw new AdException($"Each of the {what} must be a finite number.");
        return values;
    }

    internal static SymbolicResult FitAnswer(IReadOnlyList<string> parameters, LeastSquaresResult result, IEnumerable<string> leading)
    {
        if (result.Status == NumericalStatus.InvalidArgument)
            return VariationsOperations.Report(FitName, VariationsOperations.Symbol("none"), VariationsDisposition.Refused, AmpStatus.Formal, [], result.Detail);
        var notes = new List<string>(leading);
        notes.AddRange(result.Notes);
        var estimate = Ex.Fn("vector", [.. result.X.Select(NumericalOperations.Number)]);
        var named = string.Join(", ", parameters.Select((p, i) => $"{p} = {result.X[i].ToString("G12", System.Globalization.CultureInfo.InvariantCulture)}"));
        var conditions = new List<VariationsCondition>
        {
            new("first order", result.Cosine <= new LeastSquaresOptions().CosineTolerance || result.ResidualNorm == 0 ? VariationsDisposition.Proven : VariationsDisposition.Unverified, AmpStatus.Numerical,
                $"Jᵀr = {TrustRegion.Point(result.Gradient)}; the largest cosine between r and a column of J is {TrustRegion.Format(result.Cosine)}"),
        };
        var parts = new List<string> { $"{named}; ‖r‖ = {TrustRegion.Format(result.ResidualNorm)}, S = ‖r‖² = {TrustRegion.Format(result.SumOfSquares)}" };
        if (result.Jacobian is { } j)
        {
            conditions.Add(new("identifiable", j.Rank == parameters.Count ? VariationsDisposition.Proven : VariationsDisposition.Failed, AmpStatus.Numerical,
                $"J has rank {j.Rank} of {parameters.Count}; condition number {TrustRegion.Format(j.Condition)}, or {TrustRegion.Format(j.ScaledCondition)} with unit columns"));
            if (j.Variance is { } s2) parts.Add($"s² = {TrustRegion.Format(s2)} with {j.DegreesOfFreedom} degrees of freedom");
            if (j.StandardErrors is { } se) parts.Add($"standard errors {string.Join(", ", parameters.Select((p, i) => $"{p}: {se[i].ToString("G10", System.Globalization.CultureInfo.InvariantCulture)}"))}");
            if (j.Covariance is { } cov) parts.Add($"covariance [{string.Join("; ", cov.Select(static row => string.Join(", ", row.Select(TrustRegion.Format))))}]");
            notes.Add(j.CovarianceNote);
        }
        var detail = string.Join("; ", parts);
        return result.Status switch
        {
            NumericalStatus.MaxIterations or NumericalStatus.EvaluationLimit =>
                VariationsOperations.Report(FitName, estimate, VariationsDisposition.ResourceLimited, AmpStatus.Numerical, conditions, $"{result.Detail}; the last estimate is {detail}", notes),
            NumericalStatus.Converged =>
                VariationsOperations.Report(FitName, estimate, VariationsDisposition.Unverified, AmpStatus.Numerical, conditions, $"{result.Detail}. The estimate is numerical: {detail}", notes),
            _ => VariationsOperations.Report(FitName, estimate, VariationsDisposition.Unverified, AmpStatus.Numerical, conditions, $"{result.Detail}; the last estimate is {detail}", notes),
        };
    }

    private static string? Word(ExpressionNode node) => node is SymbolExpression { Name: var name } ? name.ToLowerInvariant() : null;

    internal static SymbolicResult TrustAnswer(ExpressionNode f, IReadOnlyList<string> variables, TrustRegionResult result)
    {
        var notes = new List<string>(result.Notes);
        var numeric = Ex.Fn("vector", [.. result.X.Select(NumericalOperations.Number)]);
        var at = TrustRegion.Point(result.X);
        var firstOrder = new VariationsCondition("first order", result.GradientNorm <= result.GradientThreshold ? VariationsDisposition.Proven : VariationsDisposition.Unverified, AmpStatus.Numerical,
            $"‖∇f‖ = {TrustRegion.Format(result.GradientNorm)} at {at}, tolerance {TrustRegion.Format(result.GradientThreshold)}");
        switch (result.Status)
        {
            case NumericalStatus.InvalidArgument:
                return VariationsOperations.Report(TrustName, VariationsOperations.Symbol("none"), VariationsDisposition.Refused, AmpStatus.Formal, [], result.Detail);
            case NumericalStatus.MaxIterations or NumericalStatus.EvaluationLimit:
                return VariationsOperations.Report(TrustName, numeric, VariationsDisposition.ResourceLimited, AmpStatus.Numerical, [firstOrder],
                    $"{result.Detail}; the last point is {at}, where it was not shown to be stationary", notes);
            case NumericalStatus.Diverged:
                return VariationsOperations.Report(TrustName, VariationsOperations.Symbol("unbounded"), VariationsDisposition.Unverified, AmpStatus.Numerical, [firstOrder],
                    $"{result.Detail}; the last point is {at} with f = {TrustRegion.Format(result.F)}", notes);
            case NumericalStatus.Converged:
                break;
            default:
                return VariationsOperations.Report(TrustName, numeric, VariationsDisposition.Unverified, AmpStatus.Numerical, [firstOrder], $"{result.Detail}; the last point is {at}", notes);
        }

        var exact = ExactStationaryPoint.Check(f, variables, result.X);
        if (exact.Kind != StationaryKind.Undecided)
        {
            var point = Ex.Fn("vector", [.. exact.Point.Select(static r => (ExpressionNode)Ex.Rat(r))]);
            var where = $"({string.Join(", ", exact.Point.Select(ConvexText.Number))})";
            var stationary = new VariationsCondition("stationary", VariationsDisposition.Proven, AmpStatus.Exact, $"the symbolic gradient is exactly zero at {where}, which is {TrustRegion.Format(exact.Distance)} from the numerical point");
            notes.Insert(0, $"Exact check: {exact.Detail}.");
            switch (exact.Kind)
            {
                case StationaryKind.StrictLocalMinimum:
                    notes.Add("The minimum is local: nothing here shows that it is the global minimum.");
                    return VariationsOperations.Report(TrustName, point, VariationsDisposition.Proven, AmpStatus.Exact,
                        [stationary, new("strict local minimum", VariationsDisposition.Proven, AmpStatus.Exact, $"the exact Hessian at {where} is positive definite, inertia {exact.Inertia}")],
                        exact.Detail, notes);
                case StationaryKind.NegativeDirection:
                    return VariationsOperations.Report(TrustName, point, VariationsDisposition.Failed, AmpStatus.Exact,
                        [stationary, new("local minimum", VariationsDisposition.Failed, AmpStatus.Exact, $"the exact Hessian at {where} has a negative direction, inertia {exact.Inertia}; the point is a saddle point or a maximum")],
                        exact.Detail, notes);
                default:
                    return VariationsOperations.Report(TrustName, point, VariationsDisposition.Unknown, AmpStatus.Exact,
                        [stationary, new("local minimum", VariationsDisposition.Unknown, AmpStatus.Exact, $"the exact Hessian at {where} is positive semidefinite and singular, inertia {exact.Inertia}")],
                        $"the point {where} is exactly stationary, but the second-order test cannot decide whether it is a minimum", notes);
            }
        }

        notes.Add($"Exact check: {exact.Detail}.");
        var claim = result.Claim switch
        {
            TrustClaim.SecondOrderSufficient => "the gradient is below the tolerance and the Hessian is positive definite beyond the curvature tolerance, so numerically the point is a strict local minimum",
            TrustClaim.SecondOrderNecessary => "the gradient is below the tolerance and the smallest Hessian eigenvalue is within the curvature tolerance of zero: the necessary conditions for a minimum hold, and sufficiency is undecided",
            _ when result.SmallestEigenvalue is { } s && s < -result.CurvatureThreshold => "the gradient is below the tolerance, but the Hessian has a negative eigenvalue, so the point is a saddle point, not a minimum",
            _ => "the gradient is below the tolerance; only the first-order condition is claimed",
        };
        return VariationsOperations.Report(TrustName, numeric, VariationsDisposition.Unverified, AmpStatus.Numerical, [firstOrder], $"{claim}. The point {at} is numerical", notes);
    }
}
