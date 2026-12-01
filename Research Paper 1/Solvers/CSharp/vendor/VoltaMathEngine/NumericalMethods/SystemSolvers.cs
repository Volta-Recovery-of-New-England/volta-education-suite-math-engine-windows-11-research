using System.Collections.Immutable;
using System.Globalization;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.LinearAlgebra.Sparse;
using VoltaMathEngine.Optimization.Nonlinear;

namespace VoltaMathEngine.NumericalMethods;

/// <summary>
/// A square nonlinear system F(x) = 0. The residual returns null where F has no finite value. A Jacobian comes dense, sparse, or only as products J(x)v;
/// a solver that needs a form the system does not have refuses rather than building one silently.
/// </summary>
public sealed class NonlinearSystem
{
    public NonlinearSystem(int dimension, Func<double[], double[]?> residual, string jacobianSource,
        Func<double[], double[][]?>? denseJacobian = null, Func<double[], CsrMatrix?>? sparseJacobian = null, Func<double[], double[], double[]?>? jacobianProduct = null)
    {
        if (dimension < 1) throw new ArgumentOutOfRangeException(nameof(dimension), "A system has at least one unknown.");
        Dimension = dimension;
        Residual = residual;
        JacobianSource = jacobianSource;
        DenseJacobian = denseJacobian;
        SparseJacobian = sparseJacobian;
        JacobianProduct = jacobianProduct;
    }

    public int Dimension { get; }

    public Func<double[], double[]?> Residual { get; }

    public string JacobianSource { get; }

    public Func<double[], double[][]?>? DenseJacobian { get; }

    public Func<double[], CsrMatrix?>? SparseJacobian { get; }

    public Func<double[], double[], double[]?>? JacobianProduct { get; }

    /// <summary>The product J(x)ᵀw, when the system can form it without the matrix (a reverse sweep for automatic differentiation).</summary>
    public Func<double[], double[], double[]?>? TransposeProduct { get; init; }

    /// <summary>Notes the system adds to every result, such as how a complex system was written in real form.</summary>
    public ImmutableArray<string> Notes { get; init; } = [];
}

public enum SystemGlobalization { LineSearch, TrustRegion }

/// <summary>
/// How a run on F(x) = 0 ended. Converged needs both the residual and the step test. NonRootMinimum is a stationary point of ½‖F‖² where F is not zero.
/// SingularJacobian names the rank when it is known. SecantStagnation and InnerSolverFailed belong to the secant and Newton–Krylov methods.
/// </summary>
public enum SystemStatus
{
    Converged,
    NonRootMinimum,
    SingularJacobian,
    BudgetExhausted,
    Stagnated,
    Diverged,
    NonFinite,
    InvalidArgument,
    Unsupported,
    SecantStagnation,
    InnerSolverFailed,
}

/// <summary>
/// Options for the system solvers. Convergence needs ‖F‖∞ ≤ ResidualTolerance and a last correction no longer than StepTolerance·(1 + ‖x‖).
/// MaximumDenseDimension caps the dense Jacobian; larger systems need a sparse Jacobian or the Jacobian-free method.
/// </summary>
public sealed record SystemSolveOptions(
    SystemGlobalization Globalization = SystemGlobalization.LineSearch,
    double ResidualTolerance = 1e-10,
    double StepTolerance = 1e-10,
    double GradientTolerance = 1e-10,
    int MaximumIterations = 100,
    int MaximumEvaluations = 10_000,
    double ArmijoConstant = 1e-4,
    double MaximumStepFactor = 100,
    int MaximumDenseDimension = NonlinearSystems.MaximumDimension);

public sealed record SystemIteration(int Iteration, double ResidualNorm, double StepNorm, double Damping, int? Rank, double? Forcing = null, int InnerIterations = 0);

/// <summary>
/// The result of a run on F(x) = 0. Point is the root when converged and otherwise the last iterate. ErrorEstimate is the size of the last Newton correction.
/// Rate is the observed convergence ("quadratic", "superlinear", "linear" with its ratio, or "undetermined"), read from the last step lengths.
/// The Kantorovich hypotheses are never checked, so convergence is observed, not proven; KantorovichVerified is always false and the notes say so.
/// </summary>
public sealed record SystemSolveResult(
    SystemStatus Status,
    double[]? Point,
    string Method,
    int Iterations,
    int ResidualEvaluations,
    int JacobianEvaluations,
    double ResidualNorm,
    double ErrorEstimate,
    double GradientNorm,
    int? Rank,
    string Rate,
    double? ObservedOrder,
    double? LinearRatio,
    ImmutableArray<SystemIteration> History,
    ImmutableArray<string> Notes,
    string Message)
{
    public bool Converged => Status == SystemStatus.Converged;

    public bool KantorovichVerified => false;

    public int InnerIterations { get; init; }

    public string? Preconditioner { get; init; }

    public string? PreconditionerSide { get; init; }

    public string? ProductMethod { get; init; }

    public double? DifferenceStep { get; init; }

    public string? Forcing { get; init; }
}

/// <summary>
/// Newton's method for F(x) = 0 made global by an Armijo backtracking line search on φ = ½‖F‖² or by Powell's dogleg trust region.
/// The Newton step comes from LU of a dense Jacobian or sparse LU of a sparse one; when the dense Jacobian is singular, the step is the minimum-norm
/// least-squares step through the SVD and the rank is reported. The dogleg works from J itself: the Newton point from the factorization and the Cauchy
/// point −(‖g‖²/‖Jg‖²)g with g = JᵀF, so JᵀJ is never formed, and the predicted reduction is ½‖F‖² − ½‖F + Jp‖².
/// </summary>
public static class GlobalizedNewton
{
    internal const string KantorovichNote = "The Kantorovich hypotheses were not checked, so convergence is observed in the iterates, not proven from the starting point.";

    public static SystemSolveResult Solve(NonlinearSystem system, IReadOnlyList<double> start, SystemSolveOptions? options = null)
    {
        options ??= new();
        var n = system.Dimension;
        var method = "Newton's method with " + (options.Globalization == SystemGlobalization.LineSearch ? "Armijo backtracking on ½‖F‖²" : "Powell's dogleg trust region");
        if (start.Count != n) return Refuse(SystemStatus.InvalidArgument, method, $"The starting point needs {n} entries.");
        if (system.SparseJacobian is null && system.DenseJacobian is null)
            return Refuse(SystemStatus.Unsupported, method, "Newton's method needs a Jacobian; this system gives only products, so use the Jacobian-free Newton–Krylov method.");
        if (system.SparseJacobian is null && n > options.MaximumDenseDimension)
            return Refuse(SystemStatus.Unsupported, method, string.Create(CultureInfo.InvariantCulture,
                $"{SparseCodes.ResourceLimited}: a dense Jacobian of order {n} is above the limit of {options.MaximumDenseDimension}; give a sparse Jacobian or use the Jacobian-free Newton–Krylov method."));
        var counter = new Counter(system.Residual);
        var x = start.ToArray();
        var f = counter.Eval(x);
        if (f is null) return Refuse(SystemStatus.NonFinite, method, "F has no finite value at the starting point.");
        var history = ImmutableArray.CreateBuilder<SystemIteration>();
        var notes = new List<string>(system.Notes) { $"Jacobian: {system.JacobianSource}." };
        var steps = new List<double>();
        var full = new List<bool>();
        var jacobians = 0;
        int? rank = null;
        var radius = double.NaN;
        var x0Norm = Norm(x);
        for (var iteration = 0; ; iteration++)
        {
            var fnorm = Norm(f);
            if (iteration >= options.MaximumIterations || counter.Count >= options.MaximumEvaluations)
                return Finish(SystemStatus.BudgetExhausted, x, f, double.NaN, double.NaN, iteration, string.Create(CultureInfo.InvariantCulture,
                    $"The budget of {options.MaximumIterations} iterations or {options.MaximumEvaluations} evaluations ran out with ‖F‖ = {fnorm:G6}."));
            if (fnorm == 0) return Finish(SystemStatus.Converged, x, f, 0, 0, iteration, "F is exactly zero at the point.");
            var lin = Linearize(system, x, f, options);
            jacobians++;
            if (lin.Failure is { } failure) return Finish(lin.FailureStatus, x, f, double.NaN, double.NaN, iteration, failure);
            rank = lin.Rank;
            if (lin.Note is { } note && !notes.Contains(note)) notes.Add(note);
            var g = lin.Transpose(f);
            var gnorm = Norm(g);
            var p = lin.Newton!;
            var pnorm = Norm(p);
            var phi = 0.5 * fnorm * fnorm;
            var relativeGradient = RelativeGradient(g, x, phi);
            if (MaxAbs(f) <= options.ResidualTolerance && pnorm <= options.StepTolerance * (1 + Norm(x)))
            {
                var polished = Add(x, p, 1);
                var fp = counter.Eval(polished);
                if (fp is not null && Norm(fp) <= fnorm)
                {
                    steps.Add(pnorm);
                    full.Add(true);
                    history.Add(new(iteration + 1, Norm(fp), pnorm, 1, rank));
                    return Finish(SystemStatus.Converged, polished, fp, pnorm, gnorm, iteration + 1, Converged(fp, pnorm));
                }
                steps.Add(pnorm);
                full.Add(true);
                return Finish(SystemStatus.Converged, x, f, pnorm, gnorm, iteration, Converged(f, pnorm));
            }
            // A small relative gradient alone is not enough near a root, where ½‖F‖² is small too; the Newton model must also predict no real decrease.
            // At any such point J is singular, since JᵀF = 0 with F ≠ 0; the status is SingularJacobian only when the rank is also deficient at a nearby
            // point, so the singularity belongs to the system rather than to the limit point alone, whichever path reached it.
            var cap0 = options.MaximumStepFactor * Math.Max(1, Norm(x));
            var modelRatio = Norm(Add(f, lin.Multiply(pnorm > cap0 ? Scale(p, cap0 / pnorm) : p), 1)) / fnorm;
            if (relativeGradient <= options.GradientTolerance && MaxAbs(f) > options.ResidualTolerance && modelRatio >= 0.5)
                return lin.Rank is { } deficient && deficient < n && RankNearby(system, x, options, counter) is { } nearby && nearby < n
                    ? Finish(SystemStatus.SingularJacobian, x, f, pnorm, gnorm, iteration, string.Create(CultureInfo.InvariantCulture,
                        $"The Jacobian has rank {deficient} of {n} and the point is a least-squares solution, not a root: ‖JᵀF‖ = {gnorm:G3} while ‖F‖ = {fnorm:G6}."))
                    : Finish(SystemStatus.NonRootMinimum, x, f, pnorm, gnorm, iteration, NonRoot(fnorm, gnorm, lin.Rank, n));
            if (lin.Rank is { } r && r < n && pnorm == 0)
                return Finish(SystemStatus.SingularJacobian, x, f, double.NaN, gnorm, iteration, string.Create(CultureInfo.InvariantCulture,
                    $"The Jacobian has rank {r} of {n} and F lies outside its range, so no step reduces ‖F‖ = {fnorm:G6} to first order."));

            double[]? next = null;
            double[]? fnext = null;
            double damping;
            var fullStep = false;
            var newtonNorm = pnorm;
            if (options.Globalization == SystemGlobalization.LineSearch)
            {
                var cap = options.MaximumStepFactor * Math.Max(1, Norm(x));
                if (pnorm > cap)
                {
                    p = Scale(p, cap / pnorm);
                    pnorm = cap;
                }
                var slope = Dot(g, p);
                if (slope >= 0)
                {
                    // A least-squares step from a rank-deficient Jacobian can fail to be a descent direction; fall back to steepest descent.
                    p = Scale(g, -Math.Min(1, cap / Math.Max(gnorm, 1e-300)));
                    pnorm = Norm(p);
                    slope = Dot(g, p);
                }
                var alpha = 1.0;
                while (true)
                {
                    if (alpha * pnorm <= options.StepTolerance * (1 + Norm(x)) || counter.Count >= options.MaximumEvaluations) break;
                    var trial = Add(x, p, alpha);
                    var ft = counter.Eval(trial);
                    if (ft is not null)
                    {
                        var phiT = 0.5 * Dot(ft, ft);
                        // Strict decrease as well: where the Armijo term is below the rounding of φ, the bound alone accepts steps that change nothing.
                        if (phiT < phi && phiT <= phi + options.ArmijoConstant * alpha * slope)
                        {
                            (next, fnext) = (trial, ft);
                            break;
                        }
                        var denominator = 2 * (phiT - phi - alpha * slope);
                        var model = denominator > 0 ? -slope * alpha * alpha / denominator : 0.5 * alpha;
                        alpha = Math.Clamp(model, 0.1 * alpha, 0.5 * alpha);
                    }
                    else alpha *= 0.5;
                }
                damping = alpha;
                fullStep = alpha == 1 && pnorm == newtonNorm;
            }
            else
            {
                if (double.IsNaN(radius)) radius = Math.Min(pnorm, options.MaximumStepFactor * Math.Max(1, x0Norm));
                var jg = lin.Multiply(g);
                var jgg = Dot(jg, jg);
                var cauchy = jgg > 0 ? Scale(g, -gnorm * gnorm / jgg) : Scale(g, 0);
                while (true)
                {
                    if (radius <= options.StepTolerance * (1 + Norm(x)) || counter.Count >= options.MaximumEvaluations) break;
                    var step = jgg > 0 ? TrustSubproblems.DoglegPoint(p, cauchy, g, radius) : Norm(p) <= radius ? p : Scale(p, radius / Norm(p));
                    var snorm = Norm(step);
                    var linear = Add(f, lin.Multiply(step), 1);
                    var predicted = phi - 0.5 * Dot(linear, linear);
                    var trial = Add(x, step, 1);
                    var ft = counter.Eval(trial);
                    var actual = ft is null ? double.NegativeInfinity : phi - 0.5 * Dot(ft, ft);
                    var rho = predicted > 0 ? actual / predicted : double.NegativeInfinity;
                    if (rho < 0.25) radius = 0.25 * snorm;
                    else if (rho > 0.75 && snorm >= 0.99 * radius) radius = Math.Min(2 * radius, 1e10 * Math.Max(1, x0Norm));
                    if (rho > 1e-4 && ft is not null)
                    {
                        (next, fnext) = (trial, ft);
                        p = step;
                        pnorm = snorm;
                        break;
                    }
                }
                damping = radius;
                fullStep = pnorm >= (1 - 1e-12) * newtonNorm;
            }
            if (next is null || fnext is null)
            {
                var stationary = relativeGradient <= 1e-6;
                return Finish(stationary ? SystemStatus.NonRootMinimum : SystemStatus.Stagnated, x, f, pnorm, gnorm, iteration, stationary
                    ? NonRoot(fnorm, gnorm, lin.Rank, n)
                    : string.Create(CultureInfo.InvariantCulture,
                        $"No acceptable step was found from a point with ‖F‖ = {fnorm:G6} and ‖JᵀF‖ = {gnorm:G6}; the {(options.Globalization == SystemGlobalization.LineSearch ? "line search" : "trust region")} shrank to the step tolerance."));
            }
            var taken = Norm(Add(next, x, -1));
            steps.Add(taken);
            full.Add(fullStep);
            x = next;
            f = fnext;
            history.Add(new(iteration + 1, Norm(f), taken, damping, rank));
            if (Norm(x) > 1e12 * (1 + x0Norm))
                return Finish(SystemStatus.Diverged, x, f, double.NaN, double.NaN, iteration + 1, string.Create(CultureInfo.InvariantCulture,
                    $"The iterates are running off to infinity (‖x‖ = {Norm(x):G6}) while ‖F‖ decreases to {Norm(f):G6}, so F approaches zero only at infinity along this path."));
        }

        SystemSolveResult Finish(SystemStatus status, double[] point, double[] residual, double error, double gnorm, int iterations, string message)
        {
            // A rate describes convergence to a root, so it is read only for runs that converged or were still converging when the budget ran out.
            var (rate, order, ratio) = status is SystemStatus.Converged or SystemStatus.BudgetExhausted
                ? ConvergenceRate.Classify(steps, ConvergenceRate.Floor(point))
                : ("undetermined", (double?)null, (double?)null);
            var all = new List<string>(notes);
            // Steady linear shrinking means a singular Jacobian at the root only when the steps are undamped Newton steps; damped steps shrink for other reasons.
            if (ratio is { } q && full.Count >= 4 && full.Skip(full.Count - 4).All(static b => b)) all.Add(string.Create(CultureInfo.InvariantCulture,
                $"The steps shrink linearly with ratio {q:F3}, not quadratically: the signature of a singular Jacobian at the root, such as a multiple root."));
            all.Add(KantorovichNote);
            return new(status, point, method, iterations, counter.Count, jacobians, Norm(residual), error, gnorm, rank, rate, order, ratio, history.ToImmutable(), [.. all], message);
        }
    }

    /// <summary>The rank of the Jacobian at a fixed small perturbation of x, or null when it cannot be evaluated there.</summary>
    private static int? RankNearby(NonlinearSystem system, double[] x, SystemSolveOptions options, Counter counter)
    {
        var shifted = new double[x.Length];
        for (var i = 0; i < x.Length; i++) shifted[i] = x[i] + 1e-6 * (1 + Math.Abs(x[i])) * (1 + 0.37 * (i % 5));
        var f = counter.Eval(shifted);
        return f is null ? null : Linearize(system, shifted, f, options) is { Failure: null } lin ? lin.Rank : null;
    }

    internal static string Converged(double[] f, double correction) => string.Create(CultureInfo.InvariantCulture,
        $"Converged: ‖F‖∞ = {MaxAbs(f):G3} and the last Newton correction has length {correction:G3}.");

    internal static string NonRoot(double fnorm, double gnorm, int? rank = null, int n = 0) => string.Create(CultureInfo.InvariantCulture,
        $"A local minimum of ½‖F‖² that is not a root: ‖JᵀF‖ = {gnorm:G3} is at the gradient tolerance while ‖F‖ = {fnorm:G6} stays away from zero{(rank is { } r && r < n ? FormattableString.Invariant($", and the Jacobian there has rank {r} of {n}") : "")}. Another starting point may reach a root.");

    internal static SystemSolveResult Refuse(SystemStatus status, string method, string message)
        => new(status, null, method, 0, 0, 0, double.NaN, double.NaN, double.NaN, null, "undetermined", null, null, [], [], message);

    /// <summary>The Dennis–Schnabel relative gradient max |gᵢ|·max(|xᵢ|, 1) / max(φ, 1), which does not depend on the scale of F or x.</summary>
    internal static double RelativeGradient(double[] g, double[] x, double phi)
    {
        var worst = 0.0;
        for (var i = 0; i < g.Length; i++) worst = Math.Max(worst, Math.Abs(g[i]) * Math.Max(Math.Abs(x[i]), 1));
        return worst / Math.Max(phi, 1);
    }

    internal sealed record Linearization(
        double[]? Newton,
        int? Rank,
        Func<double[], double[]> Multiply,
        Func<double[], double[]> Transpose,
        string? Note,
        string? Failure = null,
        SystemStatus FailureStatus = SystemStatus.SingularJacobian);

    internal static Linearization Linearize(NonlinearSystem system, double[] x, double[] f, SystemSolveOptions options)
    {
        var n = system.Dimension;
        var minusF = Scale(f, -1);
        if (system.SparseJacobian is { } sparse)
        {
            var j = sparse(x);
            if (j is null || j.Rows != n || j.Columns != n || j.Values.ToArray().Any(static v => !double.IsFinite(v)))
                return new(null, null, static v => v, static v => v, null, "The Jacobian has no finite value at the current point.", SystemStatus.NonFinite);
            var lu = SparseLu.Factor(j);
            if (lu.IsOk) return new(lu.Factor!.Solve(minusF), n, j.Multiply, j.MultiplyTransposed, "Linear solves: " + lu.Statistics!.Method + ".");
            if (n > options.MaximumDenseDimension)
                return new(null, null, j.Multiply, j.MultiplyTransposed, null, "The sparse Jacobian is singular and too large for a rank-revealing dense factorization: " + lu.Message);
            return DenseLinearization(j.ToDense(), minusF, "Linear solves: sparse LU, with the SVD where the Jacobian is singular.");
        }
        var rows = system.DenseJacobian!(x);
        if (rows is null || rows.Length != n || rows.Any(r => r.Length != n || r.Any(static v => !double.IsFinite(v))))
            return new(null, null, static v => v, static v => v, null, "The Jacobian has no finite value at the current point.", SystemStatus.NonFinite);
        return DenseLinearization(DenseMatrix.FromRows(rows), minusF, "Linear solves: LU with partial pivoting, with the SVD where the Jacobian is singular.");
    }

    private static Linearization DenseLinearization(DenseMatrix a, double[] minusF, string note)
    {
        var n = a.Rows;
        var lu = a.LuDecomposition(LinearTolerance.PrecisionFloor);
        if (lu.IsOk && lu.Value!.Solve(a, minusF) is { IsOk: true } solved && solved.Value!.All(double.IsFinite))
        {
            var residual = Add(a.Multiply(solved.Value!), minusF, -1);
            if (Norm(residual) <= 1e-8 * Math.Max(Norm(minusF), 1e-300))
                return new(solved.Value, n, v => a.Multiply(v), v => a.Transpose().Multiply(v), note);
        }
        var ls = DenseSpectral.LeastSquaresSvd(a, minusF, LinearTolerance.Standard);
        var rank = DenseSpectral.NumericalRank(a, LinearTolerance.Standard);
        var step = ls.IsOk ? ls.Value!.Estimate : new double[n];
        return new(step, rank.IsOk ? rank.Value : null, v => a.Multiply(v), v => a.Transpose().Multiply(v), note);
    }

    internal sealed class Counter(Func<double[], double[]?> f)
    {
        public int Count { get; private set; }

        public double[]? Eval(double[] x)
        {
            Count++;
            double[]? value;
            try { value = f(x); }
            catch (Exception ex) when (ex is ArithmeticException or ArgumentException or InvalidOperationException or Calculus.AutoDiff.AdException) { value = null; }
            return value is not null && value.All(double.IsFinite) ? value : null;
        }
    }

    internal static double Dot(double[] a, double[] b)
    {
        var s = 0.0;
        for (var i = 0; i < a.Length; i++) s += a[i] * b[i];
        return s;
    }

    internal static double Norm(double[] a) => Math.Sqrt(Dot(a, a));

    internal static double MaxAbs(double[] a) => a.Length == 0 ? 0 : a.Max(Math.Abs);

    internal static double[] Scale(double[] a, double s) => [.. a.Select(v => v * s)];

    internal static double[] Add(double[] a, double[] b, double s)
    {
        var c = new double[a.Length];
        for (var i = 0; i < a.Length; i++) c[i] = a[i] + s * b[i];
        return c;
    }
}

/// <summary>
/// Reads the convergence rate from the last step lengths sₖ, ignoring steps at or below the rounding floor, where they measure arithmetic error rather than
/// convergence. Three successive ratios sₖ₊₁/sₖ that agree within 25% and lie in (0.02, 0.98) mean linear convergence with that ratio. Otherwise the order
/// log(sₖ₊₂/sₖ₊₁)/log(sₖ₊₁/sₖ) of the last steps decides: at least 1.8 is quadratic, at least 1.2 superlinear.
/// </summary>
public static class ConvergenceRate
{
    /// <summary>The step length below which a step is rounding noise: a thousand units in the last place of the iterate.</summary>
    public static double Floor(double[]? point) => 1e3 * 2.220446049250313e-16 * (1 + (point is null ? 0 : GlobalizedNewton.Norm(point)));

    public static (string Rate, double? Order, double? LinearRatio) Classify(IReadOnlyList<double> steps, double floor = 0)
    {
        var s = steps.Where(v => v > floor && double.IsFinite(v)).ToArray();
        if (s.Length < 3) return ("undetermined", null, null);
        if (s.Length >= 4)
        {
            var ratios = Enumerable.Range(s.Length - 4, 3).Select(i => s[i + 1] / s[i]).ToArray();
            if (ratios.All(static r => r is > 0.02 and < 0.98) && ratios.Max() / ratios.Min() <= 1.25)
            {
                var mean = ratios.Average();
                return (string.Create(CultureInfo.InvariantCulture, $"linear (ratio {mean:F3})"), 1, mean);
            }
        }
        var orders = new List<double>();
        for (var i = 0; i + 2 < s.Length; i++)
        {
            var a = Math.Log(s[i + 1] / s[i]);
            var b = Math.Log(s[i + 2] / s[i + 1]);
            if (a < -1e-3 && double.IsFinite(b)) orders.Add(b / a);
        }
        if (orders.Count == 0) return ("undetermined", null, null);
        // Both of the last two orders must clear a threshold, so an irregular linear sequence whose orders alternate is not read as superlinear.
        var order = orders.Skip(Math.Max(0, orders.Count - 2)).Min();
        return order >= 1.8 ? ("quadratic", order, null) : order >= 1.2 ? ("superlinear", order, null) : ("undetermined", order, null);
    }
}
