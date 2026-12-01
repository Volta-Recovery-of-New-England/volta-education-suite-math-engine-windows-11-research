using System.Collections.Immutable;
using System.Numerics;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Calculus.AutoDiff;
using VoltaMathEngine.Calculus.Variations;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Optimization.Conic;
using VoltaMathEngine.Optimization.Convex;
using VoltaMathEngine.Optimization.Nonlinear;
using VoltaMathEngine.Symbolics;
using Ex = VoltaMathEngine.Calculus.Ex;

namespace VoltaMathEngine.Optimization.Proximal;

/// <summary>
/// Calculator calls for proximal operators and splitting methods. prox(g, v[, t]) evaluates prox_{tg}(v) for a function g of the registry, written as
/// zero, l1(λ), l2(λ), linf(λ), nuclear(λ), box(lo, hi), ball(r), l1ball(r), simplex(r), spectralball(r), psd or quadratic(Q[, q]); the answer is exact
/// when it can be computed in rationals and is checked against the optimality condition (v − x)/t ∈ ∂g(x) either way. ista and fista minimize f + g from a
/// starting point, with f an expression differentiated automatically; a convergence rate is stated only when its hypotheses are proven exactly. admm
/// minimizes f(x) + g(z) subject to x = z.
/// </summary>
internal static class ProximalOperations
{
    internal const string ProxName = "proximal-operator";

    internal const string IstaName = "proximal-gradient";

    internal const string FistaName = "accelerated-proximal-gradient";

    internal const string AdmmName = "alternating-direction-method-of-multipliers";

    /// <summary>The largest number of variables for which the convexity of f and the Lipschitz constant are certified symbolically.</summary>
    internal const int CertificationLimit = 6;

    internal static ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =>
    [
        (ProxName, "The proximal operator prox_{tg}(v) of a closed convex function: prox(l1(1), vector(3, -1/2, 2), 1/2), with g one of zero, l1(λ), l2(λ), linf(λ), nuclear(λ), box(lo, hi), ball(r), l1ball(r), simplex(r), spectralball(r), psd or quadratic(Q, q)", (e, _) => Guard(e, ProxName, Prox)),
        (IstaName, "A minimum of f + g by the proximal gradient method (ISTA): ista(f, g, vector(x, y), vector(a, b)), optionally with a Lipschitz constant L for ∇f and then a fixed step t", (e, _) => Guard(e, IstaName, call => Gradient(call, ProxGradientMethod.Ista))),
        (FistaName, "A minimum of f + g by the accelerated proximal gradient method (FISTA): fista(f, g, vector(x, y), vector(a, b)), optionally with a Lipschitz constant L for ∇f and then a fixed step t", (e, _) => Guard(e, FistaName, call => Gradient(call, ProxGradientMethod.Fista))),
        (AdmmName, "A minimum of f(x) + g(z) subject to x = z by ADMM: admm(f, g, vector(x, y), vector(a, b)), optionally with the penalty ρ", (e, _) => Guard(e, AdmmName, AdmmCall)),
    ];

    private static SymbolicResult Guard(ExpressionNode expression, string operation, Func<FunctionExpression, SymbolicResult> handler)
    {
        try { return expression is FunctionExpression call ? handler(call) : SymbolicResult.Failed($"The {operation} operation expects a call.", operation); }
        catch (AdException ex) { return VariationsOperations.Report(operation, VariationsOperations.Symbol("none"), VariationsDisposition.Refused, AmpStatus.Formal, [], ex.Message); }
        catch (ProxStop stop) { return VariationsOperations.Report(operation, VariationsOperations.Symbol("none"), VariationsDisposition.Refused, AmpStatus.Formal, [], stop.Message); }
        catch (VariationsStop stop) { return VariationsOperations.Report(operation, VariationsOperations.Symbol("none"), stop.Disposition, AmpStatus.Formal, [], stop.Message); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            return SymbolicResult.Failed($"refused: {ex.Message}", operation);
        }
    }

    // ---- prox ---------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult Prox(FunctionExpression call)
    {
        if (call.Name != "prox" || call.Arguments.Length is not (2 or 3))
            return SymbolicResult.Failed($"The {ProxName} operation expects prox with 2 or 3 arguments: prox(g, v) or prox(g, v, t).", ProxName);
        var (values, exactValues, shape) = Argument(call.Arguments[1], "point v");
        var g = Parse(call.Arguments[0], shape.Size);
        CheckShape(g, shape);
        var (t, exactT) = call.Arguments.Length == 3 ? Scalar(call.Arguments[2], "step t") : (1.0, Rational.One);
        if (!(t > 0)) throw new AdException("The step t must be positive.");
        var notes = new List<string> { $"g is {g.Text}.", $"prox_{{tg}}(v) = argmin_x (g(x) + ‖x − v‖²/(2t)) is {g.Rule}." };

        if (ProximalRegistry.HasExactProx(g) && exactValues is not null && exactT is { } rt)
        {
            var x = ProximalRegistry.ExactProx(g, exactValues, rt);
            var failure = ProximalRegistry.ExactOptimality(g, exactValues, x, rt);
            var answer = Answer([.. x.Select(static r => (ExpressionNode)Ex.Rat(r))], shape);
            if (failure is not null)
                return VariationsOperations.Report(ProxName, answer, VariationsDisposition.Failed, AmpStatus.Exact,
                    [new("optimality", VariationsDisposition.Failed, AmpStatus.Exact, failure)], $"the computed point fails the optimality condition: {failure}", notes);
            return VariationsOperations.Report(ProxName, answer, VariationsDisposition.Proven, AmpStatus.Exact,
                [VariationsCondition.Exact("optimality", "(v − x)/t ∈ ∂g(x) holds exactly, checked through the dual norm or the support function and not through the prox formula; since g is convex, this makes x the unique minimizer")],
                "prox_{tg}(v) computed and checked in exact arithmetic", notes);
        }

        var result = ProximalRegistry.Prox(g, values, t, shape);
        var residual = ProximalRegistry.OptimalityResidual(g, values, result, t, shape);
        var numericAnswer = Answer([.. result.Select(NumericalOperations.Number)], shape);
        var conditions = new List<VariationsCondition>();
        var passed = residual <= ProximalRegistry.Tolerance;
        // The residual is measured in floating point, so even a residual within the tolerance is evidence for the optimality condition, not a proof of it.
        var measured = $"the relative residual of (v − x)/t ∈ ∂g(x), measured in floating point through the dual norm or the support function and not through the prox formula, is {TrustRegion.Format(residual)}";
        conditions.Add(new("optimality", VariationsDisposition.Unverified, AmpStatus.Numerical, passed
            ? $"{measured}, within the tolerance {TrustRegion.Format(ProximalRegistry.Tolerance)}; a floating-point residual within tolerance is numerical evidence, not a proof"
            : $"{measured}, above the tolerance {TrustRegion.Format(ProximalRegistry.Tolerance)}, so the check did not pass"));
        if (ProximalRegistry.Conjugate(g, shape.Size) is { } conj)
        {
            var moreau = ProximalRegistry.MoreauResidual(g, conj.Conjugate, values, t, shape);
            notes.Add($"Moreau's decomposition v = prox_{{tg}}(v) + t·prox_{{g*/t}}(v/t), with g* {conj.Conjugate.Text}, holds to a relative residual of {TrustRegion.Format(moreau)}; " +
                (conj.Independent ? "the two proxes come from separate formulas, so this is an independent check."
                    : g.Kind is ProxKind.Linf or ProxKind.L1Ball ? "the prox of ℓ∞ is computed as v minus the projection onto an ℓ₁ ball, so this check is circular and is not evidence; the optimality check is the one that counts."
                    : "the two proxes share a computation, so this is a consistency check, not an independent one."));
        }
        return passed
            ? VariationsOperations.Report(ProxName, numericAnswer, VariationsDisposition.Proven, AmpStatus.Numerical, conditions, "prox_{tg}(v) computed in floating point and checked against the optimality condition", notes)
            : VariationsOperations.Report(ProxName, numericAnswer, VariationsDisposition.Unverified, AmpStatus.Numerical, conditions, $"the optimality residual {TrustRegion.Format(residual)} is above the tolerance", notes);
    }

    // ---- ista and fista ----------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult Gradient(FunctionExpression call, ProxGradientMethod method)
    {
        var (operation, callName) = method == ProxGradientMethod.Ista ? (IstaName, "ista") : (FistaName, "fista");
        if (call.Name != callName || call.Arguments.Length is < 4 or > 6)
            return SymbolicResult.Failed($"The {operation} operation expects {callName} with 4 to 6 arguments: {callName}(f, g, vector(x, y), vector(a, b)[, L[, t]]).", operation);
        var f = call.Arguments[0];
        var variables = AutoDiffOperations.Names(call.Arguments[2], "variables");
        var start = AutoDiffOperations.Numbers(call.Arguments[3], "starting point", variables.Length);
        var n = variables.Length;
        var g = Parse(call.Arguments[1], n);
        var shape = VariableShape(g, n);
        var objective = new AdObjective(f, variables);
        var notes = new List<string> { $"g is {g.Text}, and its proximal operator is {g.Rule}." };

        // The Lipschitz constant L of ∇f: as given, or estimated from the Hessian at the starting point and rounded up to a multiple of 1/1024.
        Rational lipschitz;
        if (call.Arguments.Length >= 5)
        {
            var (value, exact) = Scalar(call.Arguments[4], "Lipschitz constant L");
            if (!(value > 0)) throw new AdException("The Lipschitz constant L must be positive.");
            lipschitz = exact ?? ConicVerifier.Dyadic(value);
        }
        else
        {
            var hessian = objective.Hessian(start) ?? throw new AdException("The Hessian of f could not be evaluated at the starting point, so L cannot be estimated; give L as the fifth argument.");
            var largest = (Dense.SymmetricEigen(hessian) ?? throw new ProxStop("the eigendecomposition of the Hessian did not converge")).Values[^1];
            lipschitz = new Rational(new BigInteger(Math.Max(1, Math.Ceiling(largest * 1024 * (1 + 1e-9)))), 1024);
            notes.Add($"L = {ConvexText.Number(lipschitz)} is the largest eigenvalue of the Hessian of f at the starting point, rounded up; it is a Lipschitz constant of ∇f only if the certificate below proves it.");
        }
        var lValue = ProximalRegistry.ToDouble(lipschitz);

        Rational? step = null;
        if (call.Arguments.Length == 6)
        {
            var (value, exact) = Scalar(call.Arguments[5], "step t");
            if (!(value > 0)) throw new AdException("The step t must be positive.");
            step = exact ?? ConicVerifier.Dyadic(value);
        }

        var certificate = Certify(f, variables, lipschitz, g);
        var options = new ProxGradientOptions(Shape: shape);
        string mode;
        Rational? fixedStep = null;
        if (step is { } given) { fixedStep = given; mode = $"a fixed step t = {ConvexText.Number(given)}"; }
        else if (certificate.Lipschitz) { fixedStep = Rational.One / lipschitz; mode = $"the fixed step t = 1/L = {ConvexText.Number(Rational.One / lipschitz)}"; }
        else mode = $"backtracking from t = 1/L = {TrustRegion.Format(1 / lValue)}, halving t until the sufficient-decrease test of Beck and Teboulle holds";
        options = fixedStep is { } fs ? options with { Step = ProximalRegistry.ToDouble(fs) } : options with { InitialStep = 1 / lValue };
        notes.Add($"The run used {mode}.");

        var result = ProximalGradient.Minimize(SmoothPart.From(objective), g, start, method, options);
        var conditions = new List<VariationsCondition>(certificate.Conditions) { RateCondition(method, certificate, lipschitz, fixedStep) };
        var at = TrustRegion.Point(result.X);
        var summary = $"{result.Iterations} iterations, F = f + g = {TrustRegion.Format(result.Objective)} at {at}, fixed-point residual {TrustRegion.Format(result.Residual)}" +
            (result.Backtracks > 0 ? $", {result.Backtracks} halvings of the step to t = {TrustRegion.Format(result.Step)}" : "");
        if (method == ProxGradientMethod.Fista) notes.Add("FISTA is not a descent method: F can rise from one iteration to the next.");
        notes.Add("The answer is numerical: the fixed-point residual is small, but nothing here bounds the distance from x to a minimizer.");
        var answer = Ex.Fn("vector", [.. result.X.Select(NumericalOperations.Number)]);
        return result.Status switch
        {
            NumericalStatus.Converged => VariationsOperations.Report(operation, answer, VariationsDisposition.Unverified, AmpStatus.Numerical, conditions, $"converged numerically: {summary}", notes),
            NumericalStatus.MaxIterations => VariationsOperations.Report(operation, answer, VariationsDisposition.ResourceLimited, AmpStatus.Numerical, conditions, $"{result.Detail}; {summary}", notes),
            NumericalStatus.InvalidArgument => VariationsOperations.Report(operation, VariationsOperations.Symbol("none"), VariationsDisposition.Refused, AmpStatus.Formal, [], result.Detail),
            _ => VariationsOperations.Report(operation, VariationsOperations.Symbol("none"), VariationsDisposition.Unverified, AmpStatus.Numerical, conditions, $"{result.Detail}; the last point is {at}", notes),
        };
    }

    /// <summary>What was proven about f, g and L, and whether the hypotheses of the convergence rates hold.</summary>
    internal sealed record Certificate(bool Convex, bool Lipschitz, bool GConvex, string? Reason, ImmutableArray<VariationsCondition> Conditions);

    /// <summary>
    /// Proves exactly, for at most <see cref="CertificationLimit"/> variables, that f is convex and that (L/2)‖x‖² − f is convex, which together say that
    /// ∇f is Lipschitz with constant L. The functions of the registry are convex by construction; a quadratic g is certified the same way as f.
    /// </summary>
    internal static Certificate Certify(ExpressionNode f, IReadOnlyList<string> variables, Rational lipschitz, ProxFunction g)
    {
        var conditions = new List<VariationsCondition>();
        var gConvex = true;
        if (g.Kind == ProxKind.Quadratic)
        {
            gConvex = g.Q is { } q && Dense.SymmetricEigen(q) is { } eigen && eigen.Values[0] >= -1e-12 * (1 + Dense.Frobenius(q));
            conditions.Add(new("g convex", gConvex ? VariationsDisposition.Proven : VariationsDisposition.Failed, AmpStatus.Numerical,
                gConvex ? "the smallest eigenvalue of Q is nonnegative to rounding" : "Q has a negative eigenvalue, so g is not convex"));
        }
        else conditions.Add(VariationsCondition.Exact("g convex", $"{g.Text} is closed, proper and convex"));

        if (variables.Count > CertificationLimit)
        {
            const string reason = "the convexity of f and the Lipschitz constant are certified only for up to 6 variables";
            conditions.Add(new("f convex", VariationsDisposition.Unknown, AmpStatus.Formal, reason));
            return new(false, false, gConvex, reason, [.. conditions]);
        }
        var domain = ConvexDomain.Box([.. variables.Select(VariableRange.Whole)]);
        var (report, refusal) = Convexity.Certify(f, domain);
        var convex = report is { Convex.IsProven: true };
        conditions.Add(new("f convex", convex ? VariationsDisposition.Proven : report?.Convex.Disposition ?? VariationsDisposition.Unknown, report?.Convex.Status ?? AmpStatus.Formal,
            report?.Convex.Detail ?? refusal ?? "the convexity certificate did not decide"));
        if (!convex) return new(false, false, gConvex, "f is not proven convex", [.. conditions]);

        ExpressionNode squares = Ex.Rat(Rational.Zero);
        foreach (var v in variables) squares = Ex.Add(squares, Ex.Pow(new SymbolExpression(v), Ex.Rat(new Rational(2, 1))));
        var shifted = Ex.Sub(Ex.Mul(Ex.Rat(lipschitz / new Rational(2, 1)), squares), f);
        var (upper, upperRefusal) = Convexity.Certify(shifted, domain);
        var lipschitzProven = upper is { Convex.IsProven: true };
        conditions.Add(new("∇f Lipschitz with constant L", lipschitzProven ? VariationsDisposition.Proven : upper?.Convex.Disposition ?? VariationsDisposition.Unknown, upper?.Convex.Status ?? AmpStatus.Formal,
            lipschitzProven ? $"(L/2)‖x‖² − f is convex with L = {ConvexText.Number(lipschitz)}, so ∇f is Lipschitz with constant L" : $"(L/2)‖x‖² − f with L = {ConvexText.Number(lipschitz)} is not proven convex: {upper?.Convex.Detail ?? upperRefusal}"));
        return new(true, lipschitzProven, gConvex, lipschitzProven ? null : "L is not proven to be a Lipschitz constant of ∇f", [.. conditions]);
    }

    /// <summary>
    /// The rate O(1/k) for ISTA and O(1/k²) for FISTA in F(x_k) − F* (Parikh and Boyd, §4.2 and §4.3) holds when f and g are convex, ∇f is Lipschitz with
    /// constant L and the step is fixed with t ≤ 1/L. It is stated only when all of these are proven; otherwise the condition says which one is missing.
    /// </summary>
    internal static VariationsCondition RateCondition(ProxGradientMethod method, Certificate certificate, Rational lipschitz, Rational? step)
    {
        var rate = method == ProxGradientMethod.Ista ? "O(1/k)" : "O(1/k²)";
        const string name = "convergence rate";
        if (!certificate.GConvex) return new(name, VariationsDisposition.Unknown, AmpStatus.Formal, "g is not convex, so no rate is claimed");
        if (certificate.Reason is { } reason) return new(name, VariationsDisposition.Unknown, AmpStatus.Formal, $"{reason}, so no rate is claimed");
        if (step is not { } t) return new(name, VariationsDisposition.Unknown, AmpStatus.Formal, "the step was found by backtracking, so no rate is claimed");
        var product = t * lipschitz;
        if (product > new Rational(2, 1))
            return new(name, VariationsDisposition.Unknown, AmpStatus.Formal, $"the step t = {ConvexText.Number(t)} is above 2/L, where the method may diverge; no rate is claimed");
        if (product > Rational.One)
            return new(name, VariationsDisposition.Unknown, AmpStatus.Formal, $"the step t = {ConvexText.Number(t)} is above 1/L = {ConvexText.Number(Rational.One / lipschitz)}, so no rate is claimed");
        return VariationsCondition.Exact(name, $"f and g are convex, ∇f is Lipschitz with constant L = {ConvexText.Number(lipschitz)} and the fixed step t = {ConvexText.Number(t)} is at most 1/L, so F(x_k) − F* is {rate} (Parikh and Boyd, Proximal Algorithms, §{(method == ProxGradientMethod.Ista ? "4.2" : "4.3")}); the rate bounds F, not the distance to a minimizer");
    }

    // ---- admm ---------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult AdmmCall(FunctionExpression call)
    {
        if (call.Name != "admm" || call.Arguments.Length is < 4 or > 5)
            return SymbolicResult.Failed($"The {AdmmName} operation expects admm with 4 or 5 arguments: admm(f, g, vector(x, y), vector(a, b)[, ρ]).", AdmmName);
        var f = call.Arguments[0];
        var variables = AutoDiffOperations.Names(call.Arguments[2], "variables");
        var start = AutoDiffOperations.Numbers(call.Arguments[3], "starting point", variables.Length);
        var n = variables.Length;
        var g = Parse(call.Arguments[1], n);
        var shape = VariableShape(g, n);
        var rho = 1.0;
        if (call.Arguments.Length == 5)
        {
            (rho, _) = Scalar(call.Arguments[4], "penalty ρ");
            if (!(rho > 0)) throw new AdException("The penalty ρ must be positive.");
        }
        var objective = new AdObjective(f, variables);
        var result = Admm.Solve(Admm.Split(objective, g, shape), start, start, new AdmmOptions(Rho: rho));
        var certificate = Certify(f, variables, Rational.One, g);
        var conditions = certificate.Conditions.Where(static c => c.Name is "f convex" or "g convex").ToList();
        conditions.Add(new("convergence", VariationsDisposition.Unknown, AmpStatus.Formal, certificate.Convex && certificate.GConvex
            ? "f and g are closed, proper and convex, so the residuals tend to 0 and the objective to its optimal value when the Lagrangian has a saddle point (Boyd and others, §3.2); whether it has one is not checked"
            : "f or g is not proven convex, and then ADMM is a heuristic with no convergence guarantee"));
        var notes = new List<string>
        {
            $"g is {g.Text}. The splitting is min f(x) + g(z) subject to x − z = 0; the x-update minimizes f(x) + (ρ/2)‖x − z + u‖² by damped Newton steps, and the z-update is prox_{{g/ρ}}(x + u), which is {g.Rule}.",
            $"x = {TrustRegion.Point(result.X)}, z = {TrustRegion.Point(result.Z)}; the answer is z, which lies in the domain of g.",
            $"The final penalty is ρ = {TrustRegion.Format(result.Rho)} after {result.RhoChanges} changes by residual balancing.",
            "The answer is numerical: small residuals do not bound the distance to a minimizer.",
        };
        var answer = Ex.Fn("vector", [.. result.Z.Select(NumericalOperations.Number)]);
        var summary = $"{result.Iterations} iterations, f(x) + g(z) = {TrustRegion.Format(result.Objective)}, primal residual {TrustRegion.Format(result.PrimalResidual)}, dual residual {TrustRegion.Format(result.DualResidual)}";
        return result.Status switch
        {
            NumericalStatus.Converged => VariationsOperations.Report(AdmmName, answer, VariationsDisposition.Unverified, AmpStatus.Numerical, conditions, $"converged numerically: {summary}", notes),
            NumericalStatus.MaxIterations => VariationsOperations.Report(AdmmName, answer, VariationsDisposition.ResourceLimited, AmpStatus.Numerical, conditions, result.Detail, notes),
            NumericalStatus.InvalidArgument => VariationsOperations.Report(AdmmName, VariationsOperations.Symbol("none"), VariationsDisposition.Refused, AmpStatus.Formal, [], result.Detail),
            _ => VariationsOperations.Report(AdmmName, VariationsOperations.Symbol("none"), VariationsDisposition.Unverified, AmpStatus.Numerical, conditions, result.Detail, notes),
        };
    }

    // ---- parsing ------------------------------------------------------------------------------------------------------------------------------

    /// <summary>Reads a descriptor of g. The dimension is used to expand scalar box bounds.</summary>
    internal static ProxFunction Parse(ExpressionNode node, int dimension)
    {
        switch (node)
        {
            case SymbolExpression { Name: var word }:
                return word.ToLowerInvariant() switch
                {
                    "zero" => new(ProxKind.Zero, 0, Rational.Zero),
                    "psd" => new(ProxKind.Psd, 0, Rational.Zero),
                    "l0" => throw L0(),
                    _ => throw new AdException(Unsupported(word)),
                };
            case FunctionExpression { Name: var name, Arguments: var args }:
            {
                var lower = name.ToLowerInvariant();
                if (lower == "l0") throw L0();
                switch (lower)
                {
                    case "l1" or "l2" or "linf" or "nuclear" or "ball" or "l1ball" or "simplex" or "spectralball":
                    {
                        if (args.Length != 1) throw new AdException($"{name} takes one argument.");
                        var (value, exact) = Scalar(args[0], lower is "l1" or "l2" or "linf" or "nuclear" ? "weight λ" : "radius r");
                        if (!(value >= 0)) throw new AdException($"The argument of {name} must be nonnegative.");
                        if (lower == "simplex" && !(value > 0)) throw new AdException("The simplex needs a positive total r.");
                        var kind = lower switch
                        {
                            "l1" => ProxKind.L1,
                            "l2" => ProxKind.L2,
                            "linf" => ProxKind.Linf,
                            "nuclear" => ProxKind.Nuclear,
                            "ball" => ProxKind.Ball,
                            "l1ball" => ProxKind.L1Ball,
                            "simplex" => ProxKind.Simplex,
                            _ => ProxKind.SpectralBall,
                        };
                        return new(kind, value, exact);
                    }
                    case "box":
                    {
                        if (args.Length != 2) throw new AdException("box takes two arguments, the lower and the upper bounds.");
                        var (lo, exactLo) = Bounds(args[0], dimension, "lower bound");
                        var (hi, exactHi) = Bounds(args[1], dimension, "upper bound");
                        for (var i = 0; i < lo.Length; i++)
                            if (!(lo[i] <= hi[i])) throw new AdException($"The lower bound {TrustRegion.Format(lo[i])} is above the upper bound {TrustRegion.Format(hi[i])}.");
                        return new(ProxKind.Box, 0, null, lo, hi, exactLo, exactHi);
                    }
                    case "quadratic":
                    {
                        if (args.Length is not (1 or 2)) throw new AdException("quadratic takes Q and optionally q.");
                        if (args[0] is not MatrixExpression m || m.Rows != m.Columns) throw new AdException("Q must be a square matrix, written as [[a, b], [c, d]].");
                        var q = new double[m.Rows][];
                        for (var i = 0; i < m.Rows; i++)
                        {
                            q[i] = new double[m.Rows];
                            for (var j = 0; j < m.Rows; j++)
                                if (!NumericalOperations.TryConstant(m[i, j], out q[i][j])) throw new AdException("Every entry of Q must be a number.");
                        }
                        for (var i = 0; i < m.Rows; i++)
                            for (var j = 0; j < i; j++)
                                if (Math.Abs(q[i][j] - q[j][i]) > 1e-12 * (1 + Math.Abs(q[i][j]))) throw new AdException("Q must be symmetric.");
                        var linear = args.Length == 2 ? AutoDiffOperations.Numbers(args[1], "vector q", m.Rows) : new double[m.Rows];
                        return new(ProxKind.Quadratic, 0, null, Q: q, Linear: linear);
                    }
                    default:
                        throw new AdException(Unsupported(name));
                }
            }
            default:
                throw new AdException("The function g must be one of zero, l1(λ), l2(λ), linf(λ), nuclear(λ), box(lo, hi), ball(r), l1ball(r), simplex(r), spectralball(r), psd or quadratic(Q, q).");
        }
    }

    private static VariationsStop L0() => new(VariationsDisposition.Refused,
        "ℓ₀ is not convex, and its proximal operator, hard thresholding, is set-valued where |vᵢ| = √(2tλ); it is not in the registry of convex functions");

    private static string Unsupported(string name) =>
        $"{name} is not in the registry of proximal operators: g must be one of zero, l1(λ), l2(λ), linf(λ), nuclear(λ), box(lo, hi), ball(r), l1ball(r), simplex(r), spectralball(r), psd or quadratic(Q, q).";

    private static void CheckShape(ProxFunction g, ProxShape shape)
    {
        if (g.Dimension is { } d && d != shape.Size) throw new AdException($"g is defined on {d} variables, but v has {shape.Size} entries.");
        if (g.Kind == ProxKind.Psd && shape.Rows != shape.Columns) throw new AdException("The positive semidefinite cone holds square matrices; give v as a square matrix.");
    }

    /// <summary>The shape of the variables: a column for the vector functions, and a k × k matrix, row by row, for the matrix functions.</summary>
    private static ProxShape VariableShape(ProxFunction g, int n)
    {
        if (g.Dimension is { } d && d != n) throw new AdException($"g is defined on {d} variables, but there are {n} variables.");
        if (!g.IsMatrix) return ProxShape.Vector(n);
        var k = (int)Math.Round(Math.Sqrt(n));
        if (k * k != n) throw new AdException($"{g.Text} acts on a square matrix, so the number of variables must be a square; they are read row by row.");
        return new(k, k);
    }

    /// <summary>A vector or a matrix of numbers, with its rational entries when every entry is rational.</summary>
    private static (double[] Values, Rational[]? Exact, ProxShape Shape) Argument(ExpressionNode node, string what)
    {
        IReadOnlyList<ExpressionNode> entries;
        ProxShape shape;
        if (node is MatrixExpression m) { entries = m.Children; shape = new(m.Rows, m.Columns); }
        else { entries = AutoDiffOperations.Items(node); shape = ProxShape.Vector(entries.Count); }
        var values = new double[entries.Count];
        var exact = new Rational[entries.Count];
        var allExact = true;
        for (var i = 0; i < entries.Count; i++)
        {
            if (!NumericalOperations.TryConstant(entries[i], out values[i])) throw new AdException($"Each entry of the {what} must be a number.");
            if (Ex.TryRational(entries[i], out var r)) exact[i] = r; else allExact = false;
        }
        return (values, allExact ? exact : null, shape);
    }

    private static (double Value, Rational? Exact) Scalar(ExpressionNode node, string what)
    {
        if (!NumericalOperations.TryConstant(node, out var value) || !double.IsFinite(value)) throw new AdException($"The {what} must be a finite number.");
        return (value, Ex.TryRational(node, out var r) ? r : null);
    }

    private static (double[] Values, Rational[]? Exact) Bounds(ExpressionNode node, int dimension, string what)
    {
        if (node is FunctionExpression { Name: "vector" })
        {
            var (values, exact, shape) = Argument(node, what);
            if (shape.Size != dimension) throw new AdException($"The {what} has {shape.Size} entries, but there are {dimension} variables.");
            return (values, exact);
        }
        var (value, r) = Scalar(node, what);
        return ([.. Enumerable.Repeat(value, dimension)], r is { } e ? [.. Enumerable.Repeat(e, dimension)] : null);
    }

    private static ExpressionNode Answer(IReadOnlyList<ExpressionNode> entries, ProxShape shape) =>
        shape.Columns == 1 ? Ex.Fn("vector", [.. entries]) : new MatrixExpression(shape.Rows, shape.Columns, entries);
}
