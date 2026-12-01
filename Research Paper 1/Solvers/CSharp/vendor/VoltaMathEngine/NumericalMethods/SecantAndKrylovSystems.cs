using System.Collections.Immutable;
using System.Globalization;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.LinearAlgebra.Sparse;
using static VoltaMathEngine.NumericalMethods.GlobalizedNewton;

namespace VoltaMathEngine.NumericalMethods;

/// <summary>
/// Broyden's method ("good" update) for F(x) = 0. It keeps an approximate inverse Jacobian H, starting from the true Jacobian at the first point, and after
/// each step s with residual change y applies the rank-one update B₊ = B + (y − Bs)sᵀ/(sᵀs) to H by the Sherman–Morrison formula,
/// H₊ = H + (s − Hy)(sᵀH)/(sᵀHy), so no linear system is solved after the first. The step −HF is damped by backtracking on ‖F‖. When no damped step
/// reduces ‖F‖, the true Jacobian is evaluated again once; if that does not help either, the run stops with SecantStagnation. A secant method converges
/// superlinearly at best, so its rate is never reported as quadratic.
/// </summary>
public static class BroydenMethod
{
    public static SystemSolveResult Solve(NonlinearSystem system, IReadOnlyList<double> start, SystemSolveOptions? options = null)
    {
        options ??= new();
        const string method = "Broyden's method (good update, Sherman–Morrison inverse) with backtracking on ‖F‖";
        var n = system.Dimension;
        if (start.Count != n) return Refuse(SystemStatus.InvalidArgument, method, $"The starting point needs {n} entries.");
        if (n > options.MaximumDenseDimension)
            return Refuse(SystemStatus.Unsupported, method, string.Create(CultureInfo.InvariantCulture,
                $"{SparseCodes.ResourceLimited}: Broyden's method keeps a dense inverse of order {n}, above the limit of {options.MaximumDenseDimension}; use the Jacobian-free Newton–Krylov method."));
        var counter = new Counter(system.Residual);
        var x = start.ToArray();
        var f = counter.Eval(x);
        if (f is null) return Refuse(SystemStatus.NonFinite, method, "F has no finite value at the starting point.");
        var notes = new List<string>(system.Notes) { $"Initial Jacobian: {system.JacobianSource}; later ones are secant updates." };
        var history = ImmutableArray.CreateBuilder<SystemIteration>();
        var steps = new List<double>();
        var jacobians = 0;
        var refreshes = 0;
        var x0Norm = Norm(x);
        var h = Inverse(system, x, f, ref jacobians);
        if (h is null) return Refuse(SystemStatus.SingularJacobian, method, "The Jacobian at the starting point is singular or not finite, so Broyden's method has no first inverse; start elsewhere or use Newton's method.");
        var fresh = true;
        for (var iteration = 0; ; iteration++)
        {
            var fnorm = Norm(f);
            if (iteration >= options.MaximumIterations || counter.Count >= options.MaximumEvaluations)
                return Finish(SystemStatus.BudgetExhausted, x, f, double.NaN, iteration, string.Create(CultureInfo.InvariantCulture,
                    $"The budget of {options.MaximumIterations} iterations or {options.MaximumEvaluations} evaluations ran out with ‖F‖ = {fnorm:G6}."));
            if (fnorm == 0) return Finish(SystemStatus.Converged, x, f, 0, iteration, "F is exactly zero at the point.");
            var p = Scale(Times(h, f), -1);
            var pnorm = Norm(p);
            if (MaxAbs(f) <= options.ResidualTolerance && pnorm <= options.StepTolerance * (1 + Norm(x)))
            {
                steps.Add(pnorm);
                var polished = Add(x, p, 1);
                var fp = counter.Eval(polished);
                return fp is not null && Norm(fp) <= fnorm
                    ? Finish(SystemStatus.Converged, polished, fp, pnorm, iteration + 1, Converged(fp, pnorm).Replace("Newton correction", "quasi-Newton correction", StringComparison.Ordinal))
                    : Finish(SystemStatus.Converged, x, f, pnorm, iteration, Converged(f, pnorm).Replace("Newton correction", "quasi-Newton correction", StringComparison.Ordinal));
            }
            var cap = options.MaximumStepFactor * Math.Max(1, Norm(x));
            if (pnorm > cap) { p = Scale(p, cap / pnorm); pnorm = cap; }
            double[]? next = null, fnext = null;
            var alpha = 1.0;
            // The full step is always tried, even when it is already below the step tolerance; only its fractions are cut off there.
            for (var tries = 0; tries < 30 && (tries == 0 || alpha * pnorm > options.StepTolerance * (1 + Norm(x))) && counter.Count < options.MaximumEvaluations; tries++, alpha *= 0.5)
            {
                var trial = Add(x, p, alpha);
                var ft = counter.Eval(trial);
                if (ft is not null && Norm(ft) <= (1 - options.ArmijoConstant * alpha) * fnorm && Norm(ft) < fnorm) { (next, fnext) = (trial, ft); break; }
            }
            if (next is null || fnext is null)
            {
                if (!fresh)
                {
                    refreshes++;
                    var again = Inverse(system, x, f, ref jacobians);
                    if (again is not null) { h = again; fresh = true; iteration--; continue; }
                }
                var gradient = TrueGradient(system, x, f);
                var stationary = gradient is not null && RelativeGradient(gradient, x, 0.5 * fnorm * fnorm) <= 1e-6;
                return Finish(stationary ? SystemStatus.NonRootMinimum : SystemStatus.SecantStagnation, x, f, pnorm, iteration, stationary
                    ? NonRoot(fnorm, Norm(gradient!))
                    : string.Create(CultureInfo.InvariantCulture,
                        $"Secant stagnation: no damped step reduces ‖F‖ = {fnorm:G6}, even after the Jacobian was evaluated again at the current point."));
            }
            var s = Add(next, x, -1);
            var y = Add(fnext, f, -1);
            var hy = Times(h, y);
            var sth = TransposeTimes(h, s);
            var denominator = Dot(s, hy);
            fresh = false;
            if (Math.Abs(denominator) <= 1e-12 * Norm(s) * Norm(hy) || !double.IsFinite(denominator))
            {
                // The update would divide by almost nothing; start again from the true Jacobian rather than build a nearly singular approximation.
                refreshes++;
                h = Inverse(system, next, fnext, ref jacobians) ?? h;
                fresh = true;
            }
            else
            {
                var u = Add(s, hy, -1);
                for (var i = 0; i < n; i++)
                {
                    var ui = u[i] / denominator;
                    for (var j = 0; j < n; j++) h[i][j] += ui * sth[j];
                }
            }
            var taken = Norm(s);
            steps.Add(taken);
            x = next;
            f = fnext;
            history.Add(new(iteration + 1, Norm(f), taken, alpha, null));
            if (Norm(x) > 1e12 * (1 + x0Norm))
                return Finish(SystemStatus.Diverged, x, f, double.NaN, iteration + 1, string.Create(CultureInfo.InvariantCulture,
                    $"The iterates are running off to infinity (‖x‖ = {Norm(x):G6}) while ‖F‖ decreases to {Norm(f):G6}."));
        }

        SystemSolveResult Finish(SystemStatus status, double[] point, double[] residual, double error, int iterations, string message)
        {
            var (rate, order, ratio) = status is SystemStatus.Converged or SystemStatus.BudgetExhausted
                ? ConvergenceRate.Classify(steps, ConvergenceRate.Floor(point))
                : ("undetermined", (double?)null, (double?)null);
            // A secant method is superlinear at best; an order estimate near 2 from a few steps does not make it quadratic.
            if (rate == "quadratic") rate = "superlinear";
            var all = new List<string>(notes);
            if (refreshes > 0) all.Add(string.Create(CultureInfo.InvariantCulture, $"The true Jacobian was evaluated again {refreshes} time(s) after the secant approximation stopped giving descent."));
            all.Add(KantorovichNote);
            return new(status, point, method, iterations, counter.Count, jacobians, Norm(residual), error, double.NaN, null, rate, order, ratio, history.ToImmutable(), [.. all], message);
        }
    }

    private static double[][]? Inverse(NonlinearSystem system, double[] x, double[] f, ref int jacobians)
    {
        var n = system.Dimension;
        double[][]? rows = null;
        if (system.DenseJacobian is { } dense) rows = dense(x);
        else if (system.SparseJacobian is { } sparse && sparse(x) is { } j) rows = [.. Enumerable.Range(0, n).Select(i => Enumerable.Range(0, n).Select(k => j[i, k]).ToArray())];
        else if (system.JacobianProduct is { } product)
        {
            var columns = new double[n][];
            for (var k = 0; k < n; k++)
            {
                var unit = new double[n];
                unit[k] = 1;
                if (product(x, unit) is not { } column) return null;
                columns[k] = column;
            }
            rows = [.. Enumerable.Range(0, n).Select(i => Enumerable.Range(0, n).Select(k => columns[k][i]).ToArray())];
        }
        jacobians++;
        if (rows is null || rows.Any(static r => r.Any(static v => !double.IsFinite(v)))) return null;
        var a = DenseMatrix.FromRows(rows);
        var lu = a.LuDecomposition(LinearTolerance.Standard);
        if (!lu.IsOk) return null;
        var inverse = new double[n][];
        for (var i = 0; i < n; i++) inverse[i] = new double[n];
        for (var k = 0; k < n; k++)
        {
            var unit = new double[n];
            unit[k] = 1;
            var solved = lu.Value!.Solve(a, unit);
            if (!solved.IsOk) return null;
            for (var i = 0; i < n; i++) inverse[i][k] = solved.Value![i];
        }
        return inverse;
    }

    internal static double[]? TrueGradient(NonlinearSystem system, double[] x, double[] f)
    {
        if (system.TransposeProduct is { } vjp) return vjp(x, f);
        if (system.SparseJacobian is { } sparse) return sparse(x)?.MultiplyTransposed(f);
        if (system.DenseJacobian is { } dense && dense(x) is { } rows)
        {
            var g = new double[x.Length];
            for (var i = 0; i < rows.Length; i++)
                for (var j = 0; j < x.Length; j++) g[j] += rows[i][j] * f[i];
            return g;
        }
        return null;
    }

    private static double[] Times(double[][] a, double[] v)
    {
        var r = new double[a.Length];
        for (var i = 0; i < a.Length; i++) r[i] = Dot(a[i], v);
        return r;
    }

    private static double[] TransposeTimes(double[][] a, double[] v)
    {
        var r = new double[a[0].Length];
        for (var i = 0; i < a.Length; i++)
            for (var j = 0; j < r.Length; j++) r[j] += a[i][j] * v[i];
        return r;
    }
}

public enum ForcingTerm { Constant, EisenstatWalker1, EisenstatWalker2 }

public enum JacobianProductMode { Automatic, FiniteDifference }

/// <summary>
/// Options for the Jacobian-free Newton–Krylov method. The forcing term ηₖ sets how accurately each Newton system is solved: ‖F + Js‖ ≤ ηₖ‖F‖.
/// Eisenstat–Walker choice 1 is |‖Fₖ‖ − ‖Fₖ₋₁ + Jₖ₋₁sₖ₋₁‖| / ‖Fₖ₋₁‖, safeguarded by ηₖ₋₁^((1+√5)/2) when that exceeds 0.1; choice 2 is
/// γ(‖Fₖ‖/‖Fₖ₋₁‖)^α with γ = 0.9 and α = 2, safeguarded by γηₖ₋₁^α when that exceeds 0.1; both are capped at MaximumForcing. A constant forcing term
/// gives linear convergence only. Products come from automatic differentiation when the system offers them, otherwise from forward differences.
/// The preconditioner, when named, is built from the system's sparse Jacobian every PreconditionerRefresh outer iterations.
/// RequirePreconditionerAbove refuses an unpreconditioned run on more unknowns than it names.
/// </summary>
public sealed record NewtonKrylovOptions(
    ForcingTerm Forcing = ForcingTerm.EisenstatWalker2,
    double InitialForcing = 0.5,
    double MaximumForcing = 0.9,
    JacobianProductMode Products = JacobianProductMode.Automatic,
    PreconditionerKind? Preconditioner = null,
    PreconditionerSide Side = PreconditionerSide.Right,
    int PreconditionerRefresh = 1,
    int Restart = 30,
    int MaximumInnerIterations = 2000,
    int? RequirePreconditionerAbove = null,
    double ResidualTolerance = 1e-10,
    double StepTolerance = 1e-10,
    int MaximumIterations = 100,
    int MaximumEvaluations = 1_000_000,
    double ArmijoConstant = 1e-4);

/// <summary>
/// The Jacobian-free Newton–Krylov method for F(x) = 0. Each Newton system J s = −F is solved by restarted GMRES from a zero initial guess, using only
/// products Jv: from automatic differentiation, or from the forward difference (F(x + εv) − F(x))/ε with ε = √ε_mach·(1 + ‖x‖)/‖v‖. After GMRES the true
/// linear residual ‖F + Js‖ is recomputed with one more product and compared with ηₖ‖F‖, so a left preconditioner, whose GMRES residual is the
/// preconditioned one, cannot make a step look more accurate than it is. The step is damped by Armijo backtracking on ½‖F‖² with slope Fᵀ(Js).
/// </summary>
public static class NewtonKrylov
{
    internal const string NoPreconditionerCode = "unsupported:jfnk-no-preconditioner-large";

    /// <summary>Forward-difference products are accurate to about √ε_mach, so a smaller forcing term would ask GMRES for accuracy the products cannot give.</summary>
    internal const double FiniteDifferenceForcingFloor = 1e-6;

    public static SystemSolveResult Solve(NonlinearSystem system, IReadOnlyList<double> start, NewtonKrylovOptions? options = null)
    {
        options ??= new();
        var n = system.Dimension;
        var useAd = options.Products == JacobianProductMode.Automatic && system.JacobianProduct is not null;
        var productMethod = useAd ? "automatic differentiation (one forward sweep per product)" : "forward differences (F(x + εv) − F(x))/ε";
        var forcingName = options.Forcing switch
        {
            ForcingTerm.Constant => string.Create(CultureInfo.InvariantCulture, $"constant η = {options.InitialForcing:G3}"),
            ForcingTerm.EisenstatWalker1 => "Eisenstat–Walker choice 1",
            _ => "Eisenstat–Walker choice 2 (γ = 0.9, α = 2)",
        };
        var method = "Jacobian-free Newton–Krylov (restarted GMRES, " + forcingName + ") with Armijo backtracking on ½‖F‖²";
        SystemSolveResult Refused(SystemStatus status, string message) => Refuse(status, method, message) with { ProductMethod = productMethod, Forcing = forcingName };
        if (start.Count != n) return Refused(SystemStatus.InvalidArgument, $"The starting point needs {n} entries.");
        if (options.Preconditioner is null && options.RequirePreconditionerAbove is { } limit && n > limit)
            return Refused(SystemStatus.Unsupported, string.Create(CultureInfo.InvariantCulture,
                $"{NoPreconditionerCode}: {n} unknowns is above {limit}, where an unpreconditioned Krylov solve is not allowed; name a preconditioner."));
        // A preconditioner is built from the Jacobian matrix: the sparse one when the system gives it, otherwise the dense one stored sparsely.
        var preconditionerJacobian = system.SparseJacobian ?? (system.DenseJacobian is { } dense ? x => dense(x) is { } rows ? Compressed(rows) : null : null);
        if (options.Preconditioner is not null && preconditionerJacobian is null)
            return Refused(SystemStatus.Unsupported, "A preconditioner is built from the Jacobian matrix, and this system gives none; run without one or give the Jacobian.");
        if (!(options.InitialForcing is > 0 and < 1) || !(options.MaximumForcing is > 0 and < 1))
            return Refused(SystemStatus.InvalidArgument, "The forcing terms must lie strictly between 0 and 1.");
        var counter = new Counter(system.Residual);
        var x = start.ToArray();
        var f = counter.Eval(x);
        if (f is null) return Refused(SystemStatus.NonFinite, "F has no finite value at the starting point.");
        var notes = new List<string>(system.Notes) { "Jacobian products: " + productMethod + "." };
        var history = ImmutableArray.CreateBuilder<SystemIteration>();
        var steps = new List<double>();
        var inner = 0;
        var products = 0;
        var preconditionerBuilds = 0;
        double? lastEpsilon = null;
        var floored = false;
        var safeguarded = false;
        var oversolved = 0;
        var inexactMisses = 0;
        IPreconditioner? preconditioner = null;
        string? preconditionerName = null;
        var x0Norm = Norm(x);
        var eta = options.InitialForcing;
        var previousNorm = double.NaN;
        var previousLinear = double.NaN;
        var phiGolden = (1 + Math.Sqrt(5)) / 2;

        for (var iteration = 0; ; iteration++)
        {
            var fnorm = Norm(f);
            if (iteration >= options.MaximumIterations || counter.Count >= options.MaximumEvaluations)
                return Finish(SystemStatus.BudgetExhausted, x, f, double.NaN, iteration, string.Create(CultureInfo.InvariantCulture,
                    $"The budget of {options.MaximumIterations} iterations or {options.MaximumEvaluations} evaluations ran out with ‖F‖ = {fnorm:G6}."));
            if (fnorm == 0) return Finish(SystemStatus.Converged, x, f, 0, iteration, "F is exactly zero at the point.");

            if (iteration > 0)
            {
                switch (options.Forcing)
                {
                    case ForcingTerm.EisenstatWalker1:
                        {
                            var next = Math.Abs(fnorm - previousLinear) / previousNorm;
                            var guard = Math.Pow(eta, phiGolden);
                            eta = guard > 0.1 ? Math.Max(next, guard) : next;
                            break;
                        }
                    case ForcingTerm.EisenstatWalker2:
                        {
                            var next = 0.9 * Math.Pow(fnorm / previousNorm, 2);
                            var guard = 0.9 * eta * eta;
                            eta = guard > 0.1 ? Math.Max(next, guard) : next;
                            break;
                        }
                }
                eta = Math.Min(eta, options.MaximumForcing);
            }
            // Do not solve more accurately than the residual tolerance can use (Kelley's safeguard against oversolving the last steps).
            var useful = 0.5 * options.ResidualTolerance / fnorm;
            if (options.Forcing != ForcingTerm.Constant && eta < useful) { eta = Math.Min(options.MaximumForcing, useful); safeguarded = true; }
            if (!useAd && eta < FiniteDifferenceForcingFloor) { eta = FiniteDifferenceForcingFloor; floored = true; }

            if (options.Preconditioner is { } kind && (preconditioner is null || iteration % Math.Max(1, options.PreconditionerRefresh) == 0))
            {
                var matrix = preconditionerJacobian!(x);
                if (matrix is null) return Finish(SystemStatus.NonFinite, x, f, double.NaN, iteration, "The Jacobian for the preconditioner has no finite value at the current point.");
                var built = Preconditioners.Build(matrix, kind);
                preconditionerBuilds++;
                if (built.Preconditioner is null)
                    return Finish(SystemStatus.InnerSolverFailed, x, f, double.NaN, iteration, "The preconditioner could not be built: " + built.Report.Describe() + ".");
                preconditioner = built.Preconditioner;
                preconditionerName = built.Report.Describe() + ", built from " + system.JacobianSource
                    + (options.PreconditionerRefresh > 1 ? string.Create(CultureInfo.InvariantCulture, $", rebuilt every {options.PreconditionerRefresh} outer iterations") : ", rebuilt every outer iteration");
            }

            var fx = f;
            var xx = x;
            var failedProduct = false;
            double[] Apply(double[] v)
            {
                products++;
                if (useAd)
                {
                    var jv = system.JacobianProduct!(xx, v);
                    if (jv is null || jv.Any(static t => !double.IsFinite(t))) { failedProduct = true; return new double[n]; }
                    return jv;
                }
                var vnorm = Norm(v);
                if (vnorm == 0) return new double[n];
                var epsilon = Math.Sqrt(2.220446049250313e-16) * (1 + Norm(xx)) / vnorm;
                lastEpsilon = epsilon;
                var shifted = counter.Eval(Add(xx, v, epsilon));
                if (shifted is null) { failedProduct = true; return new double[n]; }
                return Scale(Add(shifted, fx, -1), 1 / epsilon);
            }
            var krylov = KrylovSolvers.Gmres(Apply, Scale(f, -1), new NumericalTolerance(eta, 0), new NumericalBudget(options.MaximumInnerIterations, int.MaxValue),
                options.Restart, null, preconditioner, options.Side, preconditionerName);
            inner += krylov.Outcome.Iterations;
            if (failedProduct)
                return Finish(SystemStatus.NonFinite, x, f, double.NaN, iteration, "A Jacobian product left the domain of F during the inner solve.");
            var p = krylov.Outcome.Value;
            if (p is null || p.Any(static v => !double.IsFinite(v)))
                return Finish(SystemStatus.InnerSolverFailed, x, f, double.NaN, iteration, "GMRES returned no usable step: " + (krylov.Outcome.Diagnostic ?? krylov.Outcome.Status.ToString()) + ".");
            var jp = Apply(p);
            var linear = Add(f, jp, 1);
            var trueRelative = Norm(linear) / fnorm;
            var slope = Dot(f, jp);
            if (trueRelative > eta * (1 + 1e-6)) inexactMisses++;
            if (eta * fnorm < 0.1 * options.ResidualTolerance) oversolved++;
            if (!(slope < 0))
            {
                // A step that meets ‖F + Js‖ ≤ η‖F‖ with η < 1 is always a descent direction, so GMRES missed η here. Near a minimum of ½‖F‖² that is not a
                // root the Jacobian is nearly singular and this is expected; tell the two apart with JᵀF when the system can give it.
                var gradient = BroydenMethod.TrueGradient(system, x, f);
                var failure = string.Create(CultureInfo.InvariantCulture,
                    $"after {krylov.Outcome.Iterations} inner iterations the step is not a descent direction (‖F + Js‖/‖F‖ = {trueRelative:G3} against η = {eta:G3})");
                if (gradient is null)
                    return Finish(SystemStatus.Stagnated, x, f, double.NaN, iteration, string.Create(CultureInfo.InvariantCulture,
                        $"Stagnated at ‖F‖ = {fnorm:G6}: {failure}. Without Jᵀ this system cannot tell a local minimum of ½‖F‖² from a failed inner solve."));
                if (RelativeGradient(gradient, x, 0.5 * fnorm * fnorm) <= 1e-6)
                    return Finish(SystemStatus.NonRootMinimum, x, f, double.NaN, iteration, NonRoot(fnorm, Norm(gradient)));
                return Finish(SystemStatus.InnerSolverFailed, x, f, double.NaN, iteration, "GMRES failed: " + failure + ".");
            }
            var pnorm = Norm(p);
            if (MaxAbs(f) <= options.ResidualTolerance && pnorm <= options.StepTolerance * (1 + Norm(x)))
            {
                steps.Add(pnorm);
                var polished = Add(x, p, 1);
                var fp = counter.Eval(polished);
                return fp is not null && Norm(fp) <= fnorm
                    ? Finish(SystemStatus.Converged, polished, fp, pnorm, iteration + 1, Message(fp, pnorm))
                    : Finish(SystemStatus.Converged, x, f, pnorm, iteration, Message(f, pnorm));
            }
            var cap = 100 * Math.Max(1, Norm(x));
            if (pnorm > cap) { p = Scale(p, cap / pnorm); jp = Scale(jp, cap / pnorm); slope *= cap / pnorm; pnorm = cap; }
            var phi = 0.5 * fnorm * fnorm;
            double[]? accepted = null, faccepted = null;
            var alpha = 1.0;
            for (var first = true; (first || alpha * pnorm > options.StepTolerance * (1 + Norm(x))) && counter.Count < options.MaximumEvaluations; first = false)
            {
                var trial = Add(x, p, alpha);
                var ft = counter.Eval(trial);
                if (ft is not null)
                {
                    var phiT = 0.5 * Dot(ft, ft);
                    if (phiT < phi && phiT <= phi + options.ArmijoConstant * alpha * slope) { (accepted, faccepted) = (trial, ft); break; }
                    var denominator = 2 * (phiT - phi - alpha * slope);
                    alpha = Math.Clamp(denominator > 0 ? -slope * alpha * alpha / denominator : 0.5 * alpha, 0.1 * alpha, 0.5 * alpha);
                }
                else alpha *= 0.5;
            }
            if (accepted is null || faccepted is null)
            {
                var gradient = BroydenMethod.TrueGradient(system, x, f);
                if (gradient is null)
                    return Finish(SystemStatus.Stagnated, x, f, pnorm, iteration, string.Create(CultureInfo.InvariantCulture,
                        $"No acceptable step was found from ‖F‖ = {fnorm:G6}. Without Jᵀ this system cannot tell a local minimum of ½‖F‖² from stagnation."));
                var stationary = RelativeGradient(gradient, x, phi) <= 1e-6;
                return Finish(stationary ? SystemStatus.NonRootMinimum : SystemStatus.Stagnated, x, f, pnorm, iteration, stationary
                    ? NonRoot(fnorm, Norm(gradient))
                    : string.Create(CultureInfo.InvariantCulture, $"No acceptable step was found from ‖F‖ = {fnorm:G6} and ‖JᵀF‖ = {Norm(gradient):G6}; the line search shrank to the step tolerance."));
            }
            // Eisenstat–Walker choice 1 needs the linear residual of the step actually taken: F + αJp = (1 − α)F + α(F + Jp).
            previousLinear = Norm(Add(f, jp, alpha));
            previousNorm = fnorm;
            var taken = Norm(Add(accepted, x, -1));
            steps.Add(taken);
            x = accepted;
            f = faccepted;
            history.Add(new(iteration + 1, Norm(f), taken, alpha, null, eta, krylov.Outcome.Iterations));
            if (Norm(x) > 1e12 * (1 + x0Norm))
                return Finish(SystemStatus.Diverged, x, f, double.NaN, iteration + 1, string.Create(CultureInfo.InvariantCulture,
                    $"The iterates are running off to infinity (‖x‖ = {Norm(x):G6}) while ‖F‖ decreases to {Norm(f):G6}."));
        }

        static CsrMatrix? Compressed(double[][] rows)
        {
            var coo = new CooMatrix(rows.Length, rows.Length);
            for (var i = 0; i < rows.Length; i++)
                for (var j = 0; j < rows[i].Length; j++)
                {
                    if (!double.IsFinite(rows[i][j])) return null;
                    if (rows[i][j] != 0) coo.Add(i, j, rows[i][j]);
                }
            return coo.ToCsr();
        }

        string Message(double[] residual, double correction) => string.Create(CultureInfo.InvariantCulture,
            $"Converged: ‖F‖∞ = {MaxAbs(residual):G3} and the last inexact Newton correction has length {correction:G3}.");

        SystemSolveResult Finish(SystemStatus status, double[] point, double[] residual, double error, int iterations, string message)
        {
            var (rate, order, ratio) = status is SystemStatus.Converged or SystemStatus.BudgetExhausted
                ? ConvergenceRate.Classify(steps, ConvergenceRate.Floor(point))
                : ("undetermined", (double?)null, (double?)null);
            var all = new List<string>(notes);
            all.Add(string.Create(CultureInfo.InvariantCulture,
                $"{inner} GMRES iterations over {iterations} Newton iterations ({products} Jacobian products, restart {options.Restart}, zero initial guess)."));
            all.Add(preconditionerName is null
                ? "No preconditioner."
                : string.Create(CultureInfo.InvariantCulture, $"Preconditioner, {(options.Side == PreconditionerSide.Right ? "right" : "left")}: {preconditionerName}; built {preconditionerBuilds} time(s)."));
            if (options.Forcing == ForcingTerm.Constant)
                all.Add(string.Create(CultureInfo.InvariantCulture,
                    $"The forcing term stays at η = {options.InitialForcing:G3} and does not tend to zero, so convergence is only linear, with ratio at most about η, not superlinear."));
            if (lastEpsilon is { } e) all.Add(string.Create(CultureInfo.InvariantCulture, $"Forward-difference step ε = √ε_mach·(1 + ‖x‖)/‖v‖; the last one was {e:G3}."));
            if (floored) all.Add(string.Create(CultureInfo.InvariantCulture,
                $"The forcing term was held at {FiniteDifferenceForcingFloor:G1} or above, because forward-difference products are accurate only to about √ε_mach."));
            if (safeguarded) all.Add("The forcing term was raised near the end so that GMRES did not solve more accurately than the residual tolerance needs.");
            if (oversolved > 0) all.Add(string.Create(CultureInfo.InvariantCulture,
                $"Oversolving: in {oversolved} Newton iteration(s) the inner solve asked for a linear residual far below the residual tolerance, which costs GMRES iterations without improving the root."));
            if (inexactMisses > 0) all.Add(string.Create(CultureInfo.InvariantCulture,
                $"In {inexactMisses} Newton iteration(s) GMRES stopped before the recomputed ‖F + Js‖ met ηₖ‖F‖; the step was still a descent direction and was used."));
            all.Add(KantorovichNote);
            return new(status, point, method, iterations, counter.Count, 0, Norm(residual), error, double.NaN, null, rate, order, ratio, history.ToImmutable(), [.. all], message)
            {
                InnerIterations = inner,
                Preconditioner = preconditionerName ?? "none",
                PreconditionerSide = preconditionerName is null ? null : options.Side == PreconditionerSide.Right ? "right" : "left",
                ProductMethod = productMethod,
                DifferenceStep = lastEpsilon,
                Forcing = forcingName,
            };
        }
    }
}
