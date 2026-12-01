using System.Collections.Immutable;
using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.DifferentialEquations;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.SpecialFunctions.Named;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Transforms;
using VoltaMathEngine.Ui;

namespace VoltaMathEngine.FunctionSpaces;

/// <summary>Which method solves a Volterra equation of the second kind: chosen from the kernel, or asked for.</summary>
public enum VolterraRoute
{
    Automatic,
    Ode,
    Laplace,
    Numerical,
}

/// <summary>The data of a Volterra equation of the second kind u(x) = f(x) + ∫ₐˣ K(x, t) u(t) dt.</summary>
public sealed record VolterraProblem(ExpressionNode Kernel, string X, string T, ExpressionNode Forcing, double Lower, ExpressionNode? LowerNode = null);

/// <summary>
/// A solution of a Volterra or Abel equation: a closed form when an exact route succeeded, the resolvent kernel R(x − t) when the Laplace route found it,
/// and the value at the evaluation point when one was given, with the convergence record of a step method.
/// </summary>
public sealed record VolterraSolution(
    string Route,
    ExpressionNode? ClosedForm,
    ExpressionNode? Resolvent,
    Complex? Value,
    ImmutableArray<int> Levels,
    ImmutableArray<double> Differences,
    double ObservedRate,
    double ErrorEstimate,
    double Residual);

/// <summary>
/// Volterra integral equations of the second kind u = f + ∫ₐˣ K(x, t) u(t) dt, and Abel equations. A kernel A(x)B(t) is converted to the initial value
/// problem w′ = A B w + B f, w(a) = 0 and handed to the ODE provider; a convolution kernel k(x − t) is solved through the Laplace provider with
/// ũ = f̃/(1 − k̃), and its resolvent R̃ = k̃/(1 − k̃) is inverted too; any other continuous kernel is solved by the trapezoidal step method, and a kernel
/// g(x, t)(x − t)^p with −1 &lt; p &lt; 0 by product integration on a graded mesh with the weight integrated exactly. Volterra equations have no characteristic
/// values, so there is no resonance case. The Abel equation of the first kind ∫₀ˣ u(t)(x − t)^(−α) dt = f(x) is inverted as u = D^μ f/Γ(μ) with
/// μ = 1 − α, and the Abel equation of the second kind u + λ J^μ u = f is solved with Mittag-Leffler functions. No result is certified.
/// </summary>
public static class VolterraEquations
{
    /// <summary>The step counts of the trapezoidal levels for a continuous kernel.</summary>
    public static readonly ImmutableArray<int> StepLevels = [10, 20, 40, 80, 160, 320, 640, 1280];

    /// <summary>The step counts of the product-integration levels for a weakly singular kernel.</summary>
    public static readonly ImmutableArray<int> ProductLevels = [16, 32, 64, 128, 256, 512];

    private const double GeometricTolerance = 1e-13;

    private const double ResidualTolerance = 1e-8;

    /// <summary>A step whose diagonal factor 1 − w K(x, x) is below this in modulus cannot be solved for u at its node.</summary>
    private const double SingularStep = 1e-12;

    private sealed record Compiled(Func<double, double, Complex> Kernel, Func<double, Complex> Forcing);

    /// <summary>A factor (x − t)^p of the kernel with −1 &lt; p &lt; 0, the remaining factor g(x, t) as written and compiled.</summary>
    internal sealed record WeakSingularity(double Exponent, ExpressionNode? ExactExponent, ExpressionNode SmoothNode, Func<double, double, Complex> Smooth);

    // ---- second kind ------------------------------------------------------------------------------------------------------------------------------

    /// <summary>Solves u(x) = f(x) + ∫ₐˣ K(x, t) u(t) dt; the value at <paramref name="point"/> is computed when it is given, and a step method needs it.</summary>
    public static IntegralOutcome<VolterraSolution> SolveSecondKind(VolterraProblem problem, double? point = null, VolterraRoute route = VolterraRoute.Automatic)
    {
        try
        {
            var c = Validate(problem, point);
            var singular = Singularity(problem.Kernel, problem.X, problem.T);
            var failures = new List<string>();
            if (route is VolterraRoute.Automatic or VolterraRoute.Ode && singular is null)
            {
                var ode = TryOde(problem, c, point, failures);
                if (ode is not null) return ode;
                if (route == VolterraRoute.Ode) throw new IntegralRefusal(FunctionSpaceCodes.UnsupportedKernel, failures[^1]);
            }
            else if (route == VolterraRoute.Ode)
                throw new IntegralRefusal(FunctionSpaceCodes.UnsupportedKernel, "The ODE route needs a kernel A(x)B(t), and a kernel with the factor (x − t)^p is not of that form.");
            if (route is VolterraRoute.Automatic && singular is null || route == VolterraRoute.Laplace)
            {
                var laplace = TryLaplace(problem, c, singular, point, failures);
                if (laplace is not null) return laplace;
                if (route == VolterraRoute.Laplace)
                    throw new IntegralRefusal(failures[^1].StartsWith(FunctionSpaceCodes.LaplaceInversionFailed, StringComparison.Ordinal) ? FunctionSpaceCodes.LaplaceInversionFailed : FunctionSpaceCodes.UnsupportedKernel, Sentence(failures[^1]));
            }
            if (point is not { } x0)
            {
                var inversion = failures.FirstOrDefault(static f => f.StartsWith(FunctionSpaceCodes.LaplaceInversionFailed, StringComparison.Ordinal));
                if (inversion is not null)
                    throw new IntegralRefusal(FunctionSpaceCodes.LaplaceInversionFailed, Sentence(inversion) + " The numerical fallback needs an evaluation point x0.");
                throw new IntegralRefusal(FunctionSpaceCodes.InvalidArgument, "No exact route applies to this kernel, so the step method is used, and it needs an evaluation point x0.");
            }
            return Numerical(problem, c, singular, x0, failures);
        }
        catch (IntegralRefusal refusal)
        {
            return IntegralOutcome<VolterraSolution>.Refuse(refusal.Code, refusal.Message);
        }
    }

    /// <summary>The message of a failure note without its leading code.</summary>
    private static string Sentence(string note)
    {
        var colon = note.IndexOf(": ", StringComparison.Ordinal);
        return colon > 0 && !note[..colon].Contains(' ', StringComparison.Ordinal) ? note[(colon + 2)..] : note;
    }

    private static Compiled Validate(VolterraProblem problem, double? point)
    {
        if (problem.X == problem.T) throw new IntegralRefusal(FunctionSpaceCodes.InvalidArgument, "The two variables of the kernel must be different names.");
        if (!double.IsFinite(problem.Lower)) throw new IntegralRefusal(FunctionSpaceCodes.InvalidArgument, "The lower limit a must be a finite real number.");
        if (point is { } p && !(p >= problem.Lower && double.IsFinite(p)))
            throw new IntegralRefusal(FunctionSpaceCodes.InvalidArgument, "The evaluation point must be a finite number at or above the lower limit a.");
        if (Ex.Mentions(problem.Forcing, problem.T))
            throw new IntegralRefusal(FunctionSpaceCodes.InvalidArgument, $"The right-hand side f may depend only on {problem.X}.");
        var kernel = IntegralSupport.TryCompile2(problem.Kernel, problem.X, problem.T)
            ?? throw new IntegralRefusal(FunctionSpaceCodes.UnsupportedKernel, "The kernel could not be evaluated as a function of its two variables.");
        var forcing = IntegralSupport.TryCompile(problem.Forcing, problem.X)
            ?? throw new IntegralRefusal(FunctionSpaceCodes.InvalidArgument, "The right-hand side could not be evaluated as a function of the variable.");
        return new(kernel, forcing);
    }

    // ---- exact routes -----------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// A kernel A(x)B(t): with w(x) = ∫ₐˣ B(t)u(t) dt the equation is u = f + A w, so w′ = B u = A B w + B f with w(a) = 0, a first-order linear IVP
    /// solved by the ODE provider; then u = f + A w, checked by substitution into the integral equation.
    /// </summary>
    private static IntegralOutcome<VolterraSolution>? TryOde(VolterraProblem p, Compiled c, double? point, List<string> failures)
    {
        var terms = FredholmEquations.Separate(p.Kernel, p.X, p.T);
        if (terms is not { Count: 1 })
        {
            failures.Add("The ODE route needs a kernel written as one product A(x)B(t).");
            return null;
        }
        var (a, b) = terms[0];
        var bx = Ex.Substitute(b, p.T, Ex.Sym(p.X));
        var coefficient = Ex.SimplifyKeeping(Ex.Neg(Ex.Mul(a, bx)), []);
        var source = Ex.SimplifyKeeping(Ex.Mul(bx, p.Forcing), []);
        var lower = p.LowerNode ?? NumericalOperations.Number(p.Lower);
        var ode = OdeOperations.EvaluateLinear(Ex.Fn("odelinear", coefficient, source, Ex.Sym(p.X), lower, Ex.Int(0)));
        if (!ode.IsSuccess || ode.Expression is null)
        {
            failures.Add($"The ODE route did not give a closed form: {ode.Diagnostic}");
            return null;
        }
        var u = Ex.SimplifyKeeping(Ex.Add(p.Forcing, Ex.Mul(a, ode.Expression)), []);
        var notes = new List<string>
        {
            $"Route: conversion to the initial value problem w′ = A(x)B(x) w + B(x) f(x), w(a) = 0, with w(x) = ∫ₐˣ B(t) u(t) dt and u = f + A w, where A(x) = {ReadableMathFormatter.Format(a)} and B(t) = {ReadableMathFormatter.Format(b)}; the IVP was solved by the ODE provider.",
        };
        if (ode.ValidityConditions.Count > 0)
            notes.Add($"The ODE provider's closed form holds where {string.Join(" and ", ode.ValidityConditions.Select(ReadableMathFormatter.Format))}.");
        return Exact(p, c, null, u, null, "conversion to an ODE, exact", point, notes);
    }

    /// <summary>
    /// A convolution kernel K(x, t) = k(x − t), recognized by comparing K(x, t) with K(a + x − t, a) at sample points: by the convolution theorem
    /// ũ = f̃/(1 − k̃), and the resolvent R with u = f + ∫ R(x − t) f(t) dt has R̃ = k̃/(1 − k̃). Both are inverted by the Laplace provider; the equation is
    /// shifted to start at 0 when a ≠ 0.
    /// </summary>
    private static IntegralOutcome<VolterraSolution>? TryLaplace(VolterraProblem p, Compiled c, WeakSingularity? singular, double? point, List<string> failures)
    {
        var a = p.Lower;
        foreach (var (x, t) in new[] { (0.7, 0.2), (1.3, 0.4), (2.1, 1.7), (0.9, 0.9), (1.6, 0.1), (3.2, 0.5) })
        {
            var direct = c.Kernel(a + x, a + t);
            var shifted = c.Kernel(a + x - t, a);
            if (!IntegralSupport.IsFinite(direct) && singular is not null) continue;
            if (!(Complex.Abs(direct - shifted) <= 1e-12 * Math.Max(1, Complex.Abs(direct))))
            {
                failures.Add($"{FunctionSpaceCodes.UnsupportedKernel}: the Laplace route needs a convolution kernel k({p.X} − {p.T}), and this kernel is not one.");
                return null;
            }
        }
        var lowerNode = p.LowerNode ?? NumericalOperations.Number(a);
        var shift = a != 0;
        var k = Ex.SimplifyKeeping(Ex.Substitute(Ex.Substitute(p.Kernel, p.T, lowerNode), p.X, shift ? Ex.Add(lowerNode, Ex.Sym(p.X)) : Ex.Sym(p.X)), []);
        var f = shift ? Ex.SimplifyKeeping(Ex.Substitute(p.Forcing, p.X, Ex.Add(Ex.Sym(p.X), lowerNode)), []) : p.Forcing;
        var s = new[] { "s", "p", "q", "r" }.First(n => n != p.X && n != p.T && !Ex.FreeSymbols(p.Kernel).Contains(n) && !Ex.FreeSymbols(p.Forcing).Contains(n));
        var context = new SymbolicContext(AssumptionContext.Empty);
        var kTilde = Transform(TransformOperations.Laplace, Ex.Fn("laplace", k, Ex.Sym(p.X), Ex.Sym(s)), context);
        var fTilde = Transform(TransformOperations.Laplace, Ex.Fn("laplace", f, Ex.Sym(p.X), Ex.Sym(s)), context);
        if (!kTilde.IsSuccess || !fTilde.IsSuccess)
        {
            failures.Add($"{FunctionSpaceCodes.LaplaceInversionFailed}: the Laplace provider has no transform of the {(kTilde.IsSuccess ? "right-hand side" : "kernel")}: {(kTilde.IsSuccess ? fTilde : kTilde).Diagnostic}");
            return null;
        }
        var denominator = Ex.Sub(Ex.Int(1), kTilde.Expression!);
        var uTilde = Ex.SimplifyKeeping(Ex.Div(fTilde.Expression!, denominator), []);
        var inverse = Transform(TransformOperations.InverseLaplace, Ex.Fn("invlaplace", uTilde, Ex.Sym(s), Ex.Sym(p.X)), context);
        if (!inverse.IsSuccess || inverse.Expression is null)
        {
            failures.Add($"{FunctionSpaceCodes.LaplaceInversionFailed}: the Laplace provider could not invert ũ({s}) = {ReadableMathFormatter.Format(uTilde)}: {inverse.Diagnostic}");
            return null;
        }
        var u = inverse.Expression;
        ExpressionNode? resolvent = null;
        var rTilde = Ex.SimplifyKeeping(Ex.Div(kTilde.Expression!, denominator), []);
        var r = Transform(TransformOperations.InverseLaplace, Ex.Fn("invlaplace", rTilde, Ex.Sym(s), Ex.Sym(p.X)), context);
        var notes = new List<string>
        {
            $"Route: Laplace transform of the convolution kernel k({p.X}) = {ReadableMathFormatter.Format(k)}{(shift ? $", after the shift {p.X} → {p.X} + a" : "")}; ũ({s}) = f̃({s})/(1 − k̃({s})) = {ReadableMathFormatter.Format(uTilde)}, inverted by the Laplace provider.",
        };
        if (r.IsSuccess && r.Expression is not null)
        {
            resolvent = r.Expression;
            notes.Add($"Resolvent kernel: R({p.X}) = {ReadableMathFormatter.Format(resolvent)} from R̃ = k̃/(1 − k̃), so u({p.X}) = f({p.X}) + ∫ₐ^{p.X} R({p.X} − {p.T}) f({p.T}) d{p.T}.");
        }
        else notes.Add($"Resolvent kernel: the Laplace provider could not invert R̃ = k̃/(1 − k̃) = {ReadableMathFormatter.Format(rTilde)}, so no resolvent is given.");
        if (shift) u = Ex.SimplifyKeeping(Ex.Substitute(u, p.X, Ex.Sub(Ex.Sym(p.X), lowerNode)), []);
        return Exact(p, c, singular, u, resolvent, "Laplace transform, exact", point, notes);
    }

    private static SymbolicResult Transform(string operation, ExpressionNode call, SymbolicContext context)
        => TransformOperations.All.First(op => op.Name == operation).Handler(call, context);

    /// <summary>A closed form from an exact route, checked by substituting it into the integral equation with independent adaptive quadrature.</summary>
    private static IntegralOutcome<VolterraSolution> Exact(VolterraProblem p, Compiled c, WeakSingularity? singular, ExpressionNode u, ExpressionNode? resolvent,
        string route, double? point, List<string> notes)
    {
        var status = ApproximationStatus.Exact;
        var compiled = IntegralSupport.TryCompile(u, p.X);
        var residual = compiled is null ? double.NaN : Residual(c, singular, p.Lower, compiled, point);
        if (double.IsFinite(residual) && residual <= ResidualTolerance)
            notes.Add($"Residual check: substituting the closed form into the integral equation by independent adaptive quadrature leaves at most {IntegralSupport.G(residual)} (relative) at x = a + 0.3, a + 0.7, a + 1.3{(point is null ? "" : " and the evaluation point")}.");
        else
        {
            status = ApproximationStatus.Unverified;
            notes.Add(double.IsFinite(residual)
                ? $"Residual check: substituting the closed form into the integral equation leaves {IntegralSupport.G(residual)} (relative), above {IntegralSupport.G(ResidualTolerance)}, so the closed form is not confirmed."
                : "Residual check: the closed form could not be substituted into the integral equation numerically, so it is not confirmed.");
        }
        Complex? value = null;
        if (point is { } x0)
        {
            value = compiled?.Invoke(x0);
            if (value is not { } v || !IntegralSupport.IsFinite(v))
                throw new IntegralRefusal(FunctionSpaceCodes.InvalidArgument, $"The solution is not finite at {IntegralSupport.G(x0)}.");
        }
        notes.Add(FredholmEquations.RigorousNote);
        return IntegralOutcome<VolterraSolution>.Ok(new(route, u, resolvent, value, [], [], double.NaN, 0, residual), status, notes);
    }

    /// <summary>
    /// The largest |u(x) − f(x) − ∫ₐˣ K(x, t) u(t) dt| / max(1, |u(x)|) at x = a + 0.3, a + 0.7, a + 1.3 and the evaluation point, by adaptive
    /// Gauss–Kronrod quadrature, or tanh-sinh quadrature with the weight (x − t)^p formed from the distance for a weakly singular kernel.
    /// </summary>
    private static double Residual(Compiled c, WeakSingularity? singular, double a, Func<double, Complex> u, double? point)
    {
        var points = new List<double> { a + 0.3, a + 0.7, a + 1.3 };
        if (point is { } x0 && x0 > a) points.Add(x0);
        var worst = 0.0;
        foreach (var x in points)
        {
            var integral = singular is null
                ? IntegralSupport.Integrate(t => c.Kernel(x, t) * u(t), a, x)
                : IntegralSupport.IntegrateSingular((t, _, toRight) => singular.Smooth(x, t) * Math.Pow(toRight, singular.Exponent) * u(t), a, x);
            var ux = u(x);
            var r = Complex.Abs(ux - c.Forcing(x) - integral) / Math.Max(1, Complex.Abs(ux));
            if (!double.IsFinite(r)) return double.NaN;
            worst = Math.Max(worst, r);
        }
        return worst;
    }

    // ---- step methods -----------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The trapezoidal step method with N equal steps from a to x0, returning u at x0: u₀ = f(a) and, at step i,
    /// uᵢ = (f(xᵢ) + h[K(xᵢ, x₀)u₀/2 + Σⱼ₌₁^(i−1) K(xᵢ, xⱼ)uⱼ]) / (1 − h K(xᵢ, xᵢ)/2). Null when a step is singular (h K(xᵢ, xᵢ)/2 = 1).
    /// </summary>
    public static IntegralOutcome<Complex?> TrapezoidValue(VolterraProblem problem, double x0, int steps)
    {
        try
        {
            if (steps < 1 || steps > 20000) return IntegralOutcome<Complex?>.Refuse(FunctionSpaceCodes.ResourceLimited, "The trapezoidal step method takes from 1 to 20000 steps.");
            var c = Validate(problem, x0);
            var nodes = Trapezoid(c, problem.Lower, x0, steps);
            return IntegralOutcome<Complex?>.Ok(nodes?[^1], ApproximationStatus.Numerical, []);
        }
        catch (IntegralRefusal refusal)
        {
            return IntegralOutcome<Complex?>.Refuse(refusal.Code, refusal.Message);
        }
    }

    private static Complex[]? Trapezoid(Compiled c, double a, double x0, int n)
    {
        var h = (x0 - a) / n;
        var x = Enumerable.Range(0, n + 1).Select(i => i == n ? x0 : a + i * h).ToArray();
        var u = new Complex[n + 1];
        u[0] = Finite(c.Forcing(a), a);
        for (var i = 1; i <= n; i++)
        {
            var sum = 0.5 * Kernel(c, x[i], x[0]) * u[0];
            for (var j = 1; j < i; j++) sum += Kernel(c, x[i], x[j]) * u[j];
            var diagonal = 1 - 0.5 * h * Kernel(c, x[i], x[i]);
            if (Complex.Abs(diagonal) < SingularStep) return null;
            u[i] = (Finite(c.Forcing(x[i]), x[i]) + h * sum) / diagonal;
        }
        return u;
    }

    private static Complex Kernel(Compiled c, double x, double t)
    {
        var k = c.Kernel(x, t);
        return IntegralSupport.IsFinite(k) ? k : throw new IntegralRefusal(FunctionSpaceCodes.UnsupportedKernel, $"The kernel is not finite at ({IntegralSupport.G(x)}, {IntegralSupport.G(t)}).");
    }

    private static Complex Finite(Complex value, double x)
        => IntegralSupport.IsFinite(value) ? value : throw new IntegralRefusal(FunctionSpaceCodes.InvalidArgument, $"The right-hand side is not finite at {IntegralSupport.G(x)}.");

    /// <summary>The grading exponent r of the mesh tₖ = a + (x0 − a)(k/N)^r for the weight (x − t)^p: 2/(1 + p), the exponent that restores order 2 for a solution behaving like (x − a)^(1+p), at most 4.</summary>
    internal static double Grading(double p) => Math.Min(2 / (1 + p), 4);

    /// <summary>The graded mesh of N steps from a to x0.</summary>
    internal static double[] GradedMesh(double a, double x0, int n, double r)
        => [.. Enumerable.Range(0, n + 1).Select(k => k == n ? x0 : a + (x0 - a) * Math.Pow((double)k / n, r))];

    /// <summary>
    /// Product integration on the graded mesh: g(xᵢ, t)u(t) is replaced by its piecewise linear interpolant and the weight (xᵢ − t)^p is integrated
    /// exactly against each hat function, in the distance s = xᵢ − t; then uᵢ(1 − ωᵢᵢ g(xᵢ, xᵢ)) = f(xᵢ) + Σₖ₍ᵢ ωᵢₖ g(xᵢ, tₖ) uₖ. Null when a step is singular.
    /// </summary>
    private static Complex[]? Product(Compiled c, WeakSingularity singular, double[] mesh)
    {
        var n = mesh.Length - 1;
        var u = new Complex[n + 1];
        u[0] = Finite(c.Forcing(mesh[0]), mesh[0]);
        for (var i = 1; i <= n; i++)
        {
            var omega = HatWeights(mesh, i, singular.Exponent);
            var sum = Complex.Zero;
            for (var k = 0; k < i; k++) sum += omega[k] * Smooth(singular, mesh[i], mesh[k]) * u[k];
            var diagonal = 1 - omega[i] * Smooth(singular, mesh[i], mesh[i]);
            if (Complex.Abs(diagonal) < SingularStep) return null;
            u[i] = (Finite(c.Forcing(mesh[i]), mesh[i]) + sum) / diagonal;
        }
        return u;
    }

    private static Complex Smooth(WeakSingularity singular, double x, double t)
    {
        var g = singular.Smooth(x, t);
        return IntegralSupport.IsFinite(g) ? g : throw new IntegralRefusal(FunctionSpaceCodes.UnsupportedKernel, $"The factor beside (x − t)^p is not finite at ({IntegralSupport.G(x)}, {IntegralSupport.G(t)}).");
    }

    /// <summary>
    /// ωₖ = ∫ from mesh[0] to mesh[i] of (mesh[i] − t)^p φₖ(t) dt for the hat functions φₖ of the mesh. On a panel [l, r] with s₁ = xᵢ − r and
    /// s₂ = xᵢ − l, the left hat is (s − s₁)/h and the right hat (s₂ − s)/h, so the weights come from I₀ = ∫ s^p ds and I₁ = ∫ s^(p+1) ds over [s₁, s₂].
    /// </summary>
    internal static double[] HatWeights(double[] mesh, int i, double p)
    {
        var weights = new double[i + 1];
        var x = mesh[i];
        var mu = p + 1;
        for (var k = 0; k < i; k++)
        {
            var h = mesh[k + 1] - mesh[k];
            if (h <= 0) continue;
            var s1 = x - mesh[k + 1];
            var s2 = x - mesh[k];
            var i0 = (Math.Pow(s2, mu) - Math.Pow(s1, mu)) / mu;
            var i1 = (Math.Pow(s2, mu + 1) - Math.Pow(s1, mu + 1)) / (mu + 1);
            weights[k] += (i1 - s1 * i0) / h;
            weights[k + 1] += (s2 * i0 - i1) / h;
        }
        return weights;
    }

    /// <summary>
    /// The step method at doubling resolutions, until successive values at x0 agree to rounding or the levels run out, with the convergence record and a
    /// residual check of the finest piecewise linear solution by independent quadrature.
    /// </summary>
    private static IntegralOutcome<VolterraSolution> Numerical(VolterraProblem p, Compiled c, WeakSingularity? singular, double x0, List<string> failures)
    {
        var a = p.Lower;
        var notes = new List<string>();
        foreach (var failure in failures.Where(static f => f.StartsWith(FunctionSpaceCodes.LaplaceInversionFailed, StringComparison.Ordinal))) notes.Add(failure + " The step method is used instead.");
        if (x0 == a)
        {
            var value = Finite(c.Forcing(a), a);
            notes.Insert(0, "Route: at the lower limit the integral vanishes, so u(a) = f(a).");
            notes.Add(FredholmEquations.RigorousNote);
            return IntegralOutcome<VolterraSolution>.Ok(new("lower limit", null, null, value, [], [], double.NaN, 0, 0), ApproximationStatus.Numerical, notes);
        }
        var levels = new List<int>();
        var differences = new List<double>();
        var skipped = new List<int>();
        Complex? previous = null;
        Complex[]? finest = null;
        double[]? finestMesh = null;
        var geometric = false;
        var r = singular is null ? 1 : Grading(singular.Exponent);
        foreach (var n in singular is null ? StepLevels : ProductLevels)
        {
            var mesh = singular is null ? [.. Enumerable.Range(0, n + 1).Select(i => i == n ? x0 : a + i * (x0 - a) / n)] : GradedMesh(a, x0, n, r);
            var values = singular is null ? Trapezoid(c, a, x0, n) : Product(c, singular, mesh);
            if (values is null) { skipped.Add(n); previous = null; continue; }
            var current = values[^1];
            if (!IntegralSupport.IsFinite(current))
                throw new IntegralRefusal(FunctionSpaceCodes.ResourceLimited, $"The step method overflowed at {n} steps; the solution grows beyond the double range before x0.");
            if (previous is { } prior && levels.Count > 0 && levels[^1] * 2 == n) differences.Add(Complex.Abs(current - prior));
            else differences.Clear();
            levels.Add(n);
            previous = current;
            finest = values;
            finestMesh = mesh;
            if (differences.Count >= 2 && differences[^1] <= GeometricTolerance * Math.Max(1, Complex.Abs(current))) { geometric = true; break; }
        }
        if (finest is null)
            throw new IntegralRefusal(FunctionSpaceCodes.InvalidArgument, "Every step of the step method was singular, so the kernel or its data are not usable as given.");
        var route = singular is null
            ? "trapezoidal step method on a uniform mesh"
            : $"product trapezoid rule for the factor (x − t)^{IntegralSupport.G(singular.Exponent)} on a graded mesh tₖ = a + (x0 − a)(k/N)^{IntegralSupport.G(r)}";
        notes.Insert(0, $"Route: {route}, at {string.Join(", ", levels)} steps; the value is the finest level's.");
        if (skipped.Count > 0)
            notes.Add($"Singular step: at {string.Join(", ", skipped)} steps the diagonal factor 1 − w K(x, x) of a step vanished, so that level was skipped. A Volterra equation of the second kind has no characteristic values, so this comes from the step size and the kernel, not from the equation.");
        var record = IntegralSupport.Classify(differences, geometric, "values at x0");
        var status = record.Stalled ? ApproximationStatus.Unverified : ApproximationStatus.Estimate;
        notes.Add(record.Note);
        var u = Interpolant(finestMesh!, finest);
        var scale = Math.Max(1, Complex.Abs(finest[^1]));
        var residual = MeshResidual(c, singular, finestMesh!, u, x0) / scale;
        var tolerance = Math.Max(ResidualTolerance, 10 * (double.IsFinite(record.Estimate) ? record.Estimate : 0) / scale);
        if (!double.IsFinite(residual))
        {
            status = ApproximationStatus.Unverified;
            notes.Add("Residual check: the independent quadrature of the equation did not finish, so the residual could not be checked.");
        }
        else if (residual > tolerance)
        {
            status = ApproximationStatus.Unverified;
            notes.Add($"Residual check: substituting the piecewise linear solution into the equation at x0 by independent quadrature leaves {IntegralSupport.G(residual)} (relative), above the tolerance {IntegralSupport.G(tolerance)}.");
        }
        else notes.Add($"Residual check: substituting the piecewise linear solution into the equation at x0 by independent quadrature leaves {IntegralSupport.G(residual)} (relative).");
        notes.Add(FredholmEquations.RigorousNote);
        return IntegralOutcome<VolterraSolution>.Ok(new(route, null, null, finest[^1], [.. levels], [.. differences], record.Rate, record.Estimate, residual), status, notes);
    }

    private static Func<double, Complex> Interpolant(double[] mesh, Complex[] values) => t =>
    {
        var k = Array.BinarySearch(mesh, t);
        if (k >= 0) return values[k];
        k = ~k;
        if (k <= 0) return values[0];
        if (k >= mesh.Length) return values[^1];
        var w = (t - mesh[k - 1]) / (mesh[k] - mesh[k - 1]);
        return values[k - 1] * (1 - w) + values[k] * w;
    };

    /// <summary>|u(x0) − f(x0) − ∫ₐ^x0 K(x0, t) u(t) dt| for the piecewise linear u, integrated panel by panel (tanh-sinh on each panel for a weak singularity).</summary>
    private static double MeshResidual(Compiled c, WeakSingularity? singular, double[] mesh, Func<double, Complex> u, double x0)
    {
        var integral = Complex.Zero;
        // Panels are grouped eight at a time so the quadrature count stays moderate; a group's breaks are its interior mesh points.
        for (var k = 0; k + 1 < mesh.Length; k += 8)
        {
            var end = Math.Min(k + 8, mesh.Length - 1);
            var lo = mesh[k];
            var hi = mesh[end];
            if (singular is null)
                integral += IntegralSupport.Integrate(t => c.Kernel(x0, t) * u(t), lo, hi, mesh[(k + 1)..end]);
            else
                for (var j = k; j < end; j++)
                {
                    // The distance x0 − t is formed from the distance to the panel's right end, so it stays exact as t approaches x0.
                    var gap = x0 - mesh[j + 1];
                    integral += IntegralSupport.IntegrateSingular((t, _, toRight) => singular.Smooth(x0, t) * Math.Pow(toRight + gap, singular.Exponent) * u(t), mesh[j], mesh[j + 1]);
                }
        }
        return Complex.Abs(u(x0) - c.Forcing(x0) - integral);
    }

    // ---- weak singularities -----------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// Finds a factor (x − t)^p of the kernel, written (x − t)^p, sqrt(x − t), abs(x − t)^p or in a denominator. A p ≤ −1 is not integrable and is refused;
    /// a p in (−1, 0) returns the singularity with the remaining factor; any other kernel returns null.
    /// </summary>
    internal static WeakSingularity? Singularity(ExpressionNode kernel, string x, string t)
    {
        var factors = new List<(ExpressionNode Factor, bool Denominator)>();
        Flatten(kernel, false, factors);
        var exponent = 0.0;
        Rational? exact = Rational.Zero;
        var found = false;
        var rest = new List<ExpressionNode>();
        foreach (var (factor, denominator) in factors)
        {
            if (DistancePower(factor, x, t) is { } power)
            {
                exponent += denominator ? -power.Value : power.Value;
                exact = exact is { } e && power.Exact is { } q ? (denominator ? e - q : e + q) : null;
                found = true;
            }
            else rest.Add(denominator ? Ex.Div(Ex.Int(1), factor) : factor);
        }
        if (!found || exponent >= 0) return null;
        if (exponent <= -1)
            throw new IntegralRefusal(FunctionSpaceCodes.UnsupportedKernel,
                $"The kernel has the factor ({x} − {t})^{IntegralSupport.G(exponent)}, which is not integrable; product integration needs an exponent above −1.");
        var smooth = rest.Count == 0 ? Ex.Int(1) : rest.Aggregate(Ex.Mul);
        var g = IntegralSupport.TryCompile2(smooth, x, t)
            ?? throw new IntegralRefusal(FunctionSpaceCodes.UnsupportedKernel, $"The factor of the kernel beside ({x} − {t})^{IntegralSupport.G(exponent)} could not be evaluated.");
        return new(exponent, exact is { } r ? Ex.Rat(r) : null, smooth, g);
    }

    private static void Flatten(ExpressionNode node, bool denominator, List<(ExpressionNode, bool)> factors)
    {
        switch (node)
        {
            case BinaryExpression { Operator: "*" } product:
                Flatten(product.Left, denominator, factors);
                Flatten(product.Right, denominator, factors);
                break;
            case BinaryExpression { Operator: "/" } quotient:
                Flatten(quotient.Left, denominator, factors);
                Flatten(quotient.Right, !denominator, factors);
                break;
            default:
                factors.Add((node, denominator));
                break;
        }
    }

    private static (double Value, Rational? Exact)? DistancePower(ExpressionNode node, string x, string t)
    {
        static bool IsDistance(ExpressionNode n, string x, string t)
            => n is BinaryExpression { Operator: "-", Left: SymbolExpression l, Right: SymbolExpression r } && l.Name == x && r.Name == t
               || n is FunctionExpression { Name: "abs", Arguments: [BinaryExpression { Operator: "-", Left: SymbolExpression al, Right: SymbolExpression ar }] }
                  && ((al.Name == x && ar.Name == t) || (al.Name == t && ar.Name == x));
        if (IsDistance(node, x, t)) return (1, Rational.One);
        if (node is FunctionExpression { Name: "sqrt", Arguments: [var inner] } && IsDistance(inner, x, t)) return (0.5, new Rational(1, 2));
        if (node is BinaryExpression { Operator: "^" } power && IsDistance(power.Left, x, t) && NumericalOperations.TryConstant(power.Right, out var p))
            return (p, Ex.TryRational(Ex.SimplifyKeeping(power.Right, []), out var q) ? q : null);
        return null;
    }

    // ---- Abel equations ---------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The Abel equation of the first kind ∫₀ˣ u(t)(x − t)^(−α) dt = f(x), 0 &lt; α &lt; 1. It reads Γ(μ) J^μ u = f with μ = 1 − α, so u = D^μ f/Γ(μ), the
    /// Riemann–Liouville derivative. For a sum of powers f = Σ c x^β with rational α the inversion is exact, D^μ x^β = Γ(β + 1)/Γ(β + 1 − μ) x^(β−μ); an
    /// exponent β ≤ μ − 1 has no integrable solution and is refused with <see cref="FunctionSpaceCodes.FSmoothnessFailed"/>. Any other f is inverted at
    /// x0 by quadrature of D^μ f(x) = [f(0) x^(−μ) + ∫₀ˣ (x − t)^(−μ) f′(t) dt]/Γ(1 − μ), which needs f finite at 0 and differentiable.
    /// </summary>
    public static IntegralOutcome<VolterraSolution> SolveAbel(ExpressionNode f, string x, ExpressionNode alphaNode, double? point)
    {
        try
        {
            if (!NumericalOperations.TryConstant(alphaNode, out var alpha) || !(alpha > 0 && alpha < 1))
                throw new IntegralRefusal(FunctionSpaceCodes.InvalidArgument, "The exponent α of the Abel kernel (x − t)^(−α) must be a real number with 0 < α < 1.");
            if (point is { } p0 && !(p0 > 0 && double.IsFinite(p0)))
                throw new IntegralRefusal(FunctionSpaceCodes.InvalidArgument, "The evaluation point must be a positive number.");
            if (Ex.FreeSymbols(f).Any(s => s != x && s != "pi" && s != "e"))
                throw new IntegralRefusal(FunctionSpaceCodes.InvalidArgument, $"The right-hand side f may depend only on {x}.");
            var mu = 1 - alpha;
            var notes = new List<string>();
            if (Ex.TryRational(Ex.SimplifyKeeping(alphaNode, []), out var alphaExact) && FractionalCalculus.PowerSum(f, x) is { } terms)
                return AbelPowers(f, x, alpha, Rational.One - alphaExact, terms, point, notes);
            if (point is not { } x0)
                throw new IntegralRefusal(FunctionSpaceCodes.InvalidArgument, "The inversion is exact only for a sum of powers of x with a rational α; any other f needs an evaluation point x0.");
            return AbelNumerical(f, x, alpha, mu, x0, notes);
        }
        catch (IntegralRefusal refusal)
        {
            return IntegralOutcome<VolterraSolution>.Refuse(refusal.Code, refusal.Message);
        }
    }

    private static IntegralOutcome<VolterraSolution> AbelPowers(ExpressionNode f, string x, double alpha, Rational mu, List<PowerTerm> terms, double? point, List<string> notes)
    {
        foreach (var term in terms)
            if (term.Exponent <= mu - Rational.One)
                throw new IntegralRefusal(FunctionSpaceCodes.FSmoothnessFailed,
                    $"f has the term {x}^{Ex.Rat(term.Exponent)} with exponent at most μ − 1 = {Ex.Rat(mu - Rational.One)}, so f is not Γ(μ) J^μ u for any integrable u: the inversion would give a multiple of {x}^{Ex.Rat(term.Exponent - mu)}, which is not integrable at 0, or zero.");
        var derivative = FractionalCalculus.RiemannLiouvillePowers(terms, x, mu)!;
        var u = Ex.SimplifyKeeping(Ex.Div(derivative, FractionalCalculus.GammaNode(mu)), []);
        notes.Add($"Route: Abel inversion u = D^μ f/Γ(μ) with μ = 1 − α = {Ex.Rat(mu)}, by D^μ {x}^β = Γ(β + 1)/Γ(β + 1 − μ) {x}^(β−μ) on each term of f.");
        if (terms.Any(term => term.Exponent < mu))
            notes.Add($"Behaviour at 0: f has a term {x}^β with β < μ (f(0) ≠ 0 when β = 0), so u is unbounded at 0 like {x}^(β − μ); it is integrable, as the equation needs, but not continuous there. With f(0) = 0 and f smooth u is bounded.");
        var compiled = IntegralSupport.TryCompile(u, x);
        var residual = compiled is null ? double.NaN : AbelResidual(compiled, f, x, alpha, point);
        var status = ApproximationStatus.Exact;
        if (double.IsFinite(residual) && residual <= ResidualTolerance)
            notes.Add($"Residual check: ∫₀ˣ u(t)(x − t)^(−α) dt by independent tanh-sinh quadrature matches f to {IntegralSupport.G(residual)} (relative) at x = 0.3, 0.7, 1.3{(point is null ? "" : " and the evaluation point")}.");
        else
        {
            status = ApproximationStatus.Unverified;
            notes.Add($"Residual check: ∫₀ˣ u(t)(x − t)^(−α) dt does not match f within {IntegralSupport.G(ResidualTolerance)} (relative difference {IntegralSupport.G(residual)}), so the inversion is not confirmed.");
        }
        Complex? value = null;
        if (point is { } x0)
        {
            value = compiled?.Invoke(x0);
            if (value is not { } v || !IntegralSupport.IsFinite(v)) throw new IntegralRefusal(FunctionSpaceCodes.InvalidArgument, $"The solution is not finite at {IntegralSupport.G(x0)}.");
        }
        notes.Add(FredholmEquations.RigorousNote);
        return IntegralOutcome<VolterraSolution>.Ok(new("Abel inversion, exact", u, null, value, [], [], double.NaN, 0, residual), status, notes);
    }

    /// <summary>The largest relative |∫₀ˣ u(t)(x − t)^(−α) dt − f(x)| at x = 0.3, 0.7, 1.3 and the evaluation point, by tanh-sinh quadrature.</summary>
    private static double AbelResidual(Func<double, Complex> u, ExpressionNode f, string x, double alpha, double? point)
    {
        var forcing = IntegralSupport.TryCompile(f, x);
        if (forcing is null) return double.NaN;
        var points = new List<double> { 0.3, 0.7, 1.3 };
        if (point is { } p) points.Add(p);
        var worst = 0.0;
        foreach (var xi in points)
        {
            var integral = IntegralSupport.IntegrateSingular((t, _, toRight) => u(t) * Math.Pow(toRight, -alpha), 0, xi);
            var fx = forcing(xi);
            var r = Complex.Abs(integral - fx) / Math.Max(1, Complex.Abs(fx));
            if (!double.IsFinite(r)) return double.NaN;
            worst = Math.Max(worst, r);
        }
        return worst;
    }

    private static IntegralOutcome<VolterraSolution> AbelNumerical(ExpressionNode f, string x, double alpha, double mu, double x0, List<string> notes)
    {
        var forcing = IntegralSupport.TryCompile(f, x)
            ?? throw new IntegralRefusal(FunctionSpaceCodes.InvalidArgument, "The right-hand side could not be evaluated as a function of the variable.");
        var f0 = forcing(0);
        if (!IntegralSupport.IsFinite(f0))
            throw new IntegralRefusal(FunctionSpaceCodes.FSmoothnessFailed, "f is not finite at 0, so it is not a fractional integral of an integrable function and the inversion formula does not apply.");
        var derivativeNode = FractionalCalculus.Differentiate(f, x)
            ?? throw new IntegralRefusal(FunctionSpaceCodes.FSmoothnessFailed, "The calculus provider has no derivative of f, and the inversion D^μ f needs f′.");
        var derivative = IntegralSupport.TryCompile(derivativeNode, x)
            ?? throw new IntegralRefusal(FunctionSpaceCodes.FSmoothnessFailed, "The derivative of f could not be evaluated, and the inversion D^μ f needs f′.");
        for (var k = 1; k <= 32; k++)
        {
            var t = x0 * k / 32.0;
            if (!IntegralSupport.IsFinite(derivative(t)) || !IntegralSupport.IsFinite(forcing(t)))
                throw new IntegralRefusal(FunctionSpaceCodes.FSmoothnessFailed, $"f or f′ is not finite at {IntegralSupport.G(t)}, so f is not absolutely continuous on [0, x0] and the inversion formula does not apply.");
        }
        var gammaMu = VoltaMathEngine.SpecialFunctions.RealSpecialFunctions.Gamma(mu);
        Complex U(double t) => FractionalCalculus.RiemannLiouvilleDerivative(forcing, derivative, mu, t) / gammaMu;
        var value = U(x0);
        if (!IntegralSupport.IsFinite(value))
            throw new IntegralRefusal(FunctionSpaceCodes.ResourceLimited, "The quadrature of the inversion formula did not finish.");
        notes.Add($"Route: Abel inversion u = D^μ f/Γ(μ) with μ = 1 − α = {IntegralSupport.G(mu)}, by tanh-sinh quadrature of D^μ f(x) = [f(0) x^(−μ) + ∫₀ˣ (x − t)^(−μ) f′(t) dt]/Γ(1 − μ), with f′ from the calculus provider.");
        if (Complex.Abs(f0) > 0)
            notes.Add("Behaviour at 0: f(0) ≠ 0, so u is unbounded at 0 like f(0) x^(−μ)/(Γ(1 − μ)Γ(μ)); it is integrable, as the equation needs, but not continuous there.");
        var integral = IntegralSupport.IntegrateSingular((t, _, toRight) => U(t) * Math.Pow(toRight, -alpha), 0, x0);
        var fx = forcing(x0);
        var residual = Complex.Abs(integral - fx) / Math.Max(1, Complex.Abs(fx));
        var status = ApproximationStatus.Numerical;
        if (double.IsFinite(residual) && residual <= 1e-7)
            notes.Add($"Residual check: ∫₀^x0 u(t)(x0 − t)^(−α) dt by independent tanh-sinh quadrature matches f(x0) to {IntegralSupport.G(residual)} (relative).");
        else
        {
            status = ApproximationStatus.Unverified;
            notes.Add($"Residual check: ∫₀^x0 u(t)(x0 − t)^(−α) dt does not match f(x0) within 1e-07 (relative difference {IntegralSupport.G(residual)}), so the value is not confirmed.");
        }
        notes.Add(FredholmEquations.RigorousNote);
        return IntegralOutcome<VolterraSolution>.Ok(new("Abel inversion by quadrature", null, null, value, [], [], double.NaN, double.NaN, residual), status, notes);
    }

    /// <summary>
    /// The Abel equation of the second kind u + λ J^μ u = f, μ &gt; 0, that is u(x) + (λ/Γ(μ)) ∫₀ˣ (x − t)^(μ−1) u(t) dt = f(x). For a sum of powers
    /// f = Σ c x^β, β &gt; −1, the solution is Σ c Γ(β + 1) x^β E_{μ,β+1}(−λ x^μ), from the series Σ (−λ)ⁿ J^(nμ) f; its values come from the Mittag-Leffler
    /// provider. Any other f is solved at x0 as a Volterra equation with the kernel −λ (x − t)^(μ−1)/Γ(μ), by product integration on a graded mesh.
    /// </summary>
    public static IntegralOutcome<VolterraSolution> SolveAbelSecondKind(ExpressionNode f, string x, ExpressionNode muNode, ExpressionNode lambdaNode, double? point)
    {
        try
        {
            if (!NumericalOperations.TryConstant(muNode, out var mu) || !(mu > 0))
                throw new IntegralRefusal(FunctionSpaceCodes.InvalidArgument, "The order μ must be a positive real number.");
            if (!NumericalOperations.TryConstant(lambdaNode, out var lambda))
                throw new IntegralRefusal(FunctionSpaceCodes.InvalidArgument, "The coefficient λ must be a real number.");
            if (point is { } p0 && !(p0 >= 0 && double.IsFinite(p0)))
                throw new IntegralRefusal(FunctionSpaceCodes.InvalidArgument, "The evaluation point must be a number at or above 0.");
            if (Ex.FreeSymbols(f).Any(s => s != x && s != "pi" && s != "e"))
                throw new IntegralRefusal(FunctionSpaceCodes.InvalidArgument, $"The right-hand side f may depend only on {x}.");
            if (FractionalCalculus.PowerSum(f, x) is { } terms && terms.All(static term => IntegralSupport.Constant(term.Coefficient) is not null))
                return AbelSecondPowers(f, x, mu, muNode, lambda, lambdaNode, terms, point);
            if (point is not { } x0)
                throw new IntegralRefusal(FunctionSpaceCodes.InvalidArgument, "The solution is in closed form only for a sum of powers of x; any other f needs an evaluation point x0.");
            var t = x == "t" ? "s" : "t";
            var kernel = Ex.Mul(NumericalOperations.Number(-lambda / VoltaMathEngine.SpecialFunctions.RealSpecialFunctions.Gamma(mu)), Ex.Pow(Ex.Sub(Ex.Sym(x), Ex.Sym(t)), Ex.SimplifyKeeping(Ex.Sub(muNode, Ex.Int(1)), [])));
            var outcome = SolveSecondKind(new VolterraProblem(kernel, x, t, f, 0, Ex.Int(0)), x0, VolterraRoute.Numerical);
            if (outcome.IsRefused) return outcome;
            var notes = new List<string> { $"Equation: u + λ J^μ u = f is the Volterra equation with kernel −λ ({x} − {t})^(μ−1)/Γ(μ), μ = {IntegralSupport.G(mu)}, λ = {IntegralSupport.G(lambda)}." };
            notes.AddRange(outcome.Notes);
            return outcome with { Notes = [.. notes] };
        }
        catch (IntegralRefusal refusal)
        {
            return IntegralOutcome<VolterraSolution>.Refuse(refusal.Code, refusal.Message);
        }
    }

    private static IntegralOutcome<VolterraSolution> AbelSecondPowers(ExpressionNode f, string x, double mu, ExpressionNode muNode, double lambda, ExpressionNode lambdaNode,
        List<PowerTerm> terms, double? point)
    {
        foreach (var term in terms)
            if (term.Exponent <= -Rational.One)
                throw new IntegralRefusal(FunctionSpaceCodes.FSmoothnessFailed, $"f has the term {x}^{Ex.Rat(term.Exponent)}, which is not integrable at 0, so J^μ f is not defined.");
        var argument = Ex.Neg(Ex.Mul(lambdaNode, Ex.Pow(Ex.Sym(x), muNode)));
        ExpressionNode closed = Ex.Int(0);
        foreach (var term in terms)
        {
            var beta1 = term.Exponent + Rational.One;
            var piece = Ex.Mul(Ex.Mul(term.Coefficient, FractionalCalculus.GammaNode(beta1)), Ex.Fn("spml", muNode, Ex.Rat(beta1), argument));
            closed = Ex.Add(closed, term.Exponent == Rational.Zero ? piece : Ex.Mul(piece, Ex.Pow(Ex.Sym(x), Ex.Rat(term.Exponent))));
        }
        closed = Ex.SimplifyKeeping(closed, []);
        var statuses = new List<ApproximationStatus>();
        (Complex Value, string? Refusal) U(double t)
        {
            var sum = Complex.Zero;
            foreach (var term in terms)
            {
                var beta = FractionalCalculus.ToDouble(term.Exponent);
                var ml = MittagLefflerFunction.Value(mu, beta + 1, -lambda * Math.Pow(t, mu));
                if (ml.IsRefusal) return (Complex.Zero, ml.Refusal);
                lock (statuses) statuses.Add(ml.Status);
                sum += IntegralSupport.Constant(term.Coefficient)!.Value * VoltaMathEngine.SpecialFunctions.RealSpecialFunctions.Gamma(beta + 1) * (beta == 0 ? 1 : Math.Pow(t, beta)) * ml.Value;
            }
            return (sum, null);
        }
        Complex Checked(double t)
        {
            var (value, refusal) = U(t);
            return refusal is null ? value : throw new IntegralRefusal(FunctionSpaceCodes.ResourceLimited, $"The Mittag-Leffler provider refused a value at {IntegralSupport.G(t)}: {refusal}");
        }
        var notes = new List<string>
        {
            $"Route: u = Σ c Γ(β + 1) {x}^β E_{{μ,β+1}}(−λ {x}^μ) over the terms c {x}^β of f, the sum of the series Σ (−λ)ⁿ J^(nμ) f; values from the Mittag-Leffler provider.",
            $"Behaviour at 0: u has fractional powers of {x} (E_{{μ,β+1}}(−λ {x}^μ) = 1/Γ(β + 1) − λ {x}^μ/Γ(μ + β + 1) + …), which is why a numerical solve of this equation uses a graded mesh.",
        };
        var forcing = IntegralSupport.TryCompile(f, x)
            ?? throw new IntegralRefusal(FunctionSpaceCodes.InvalidArgument, "The right-hand side could not be evaluated as a function of the variable.");
        var gammaMu = VoltaMathEngine.SpecialFunctions.RealSpecialFunctions.Gamma(mu);
        var points = new List<double> { 0.3, 0.7, 1.3 };
        if (point is { } pp && pp > 0) points.Add(pp);
        var residual = 0.0;
        foreach (var xi in points)
        {
            var integral = IntegralSupport.IntegrateSingular((t, _, toRight) => Checked(t) * Math.Pow(toRight, mu - 1), 0, xi);
            var ux = Checked(xi);
            var r = Complex.Abs(ux + lambda / gammaMu * integral - forcing(xi)) / Math.Max(1, Complex.Abs(ux));
            residual = double.IsFinite(r) ? Math.Max(residual, r) : double.NaN;
            if (double.IsNaN(residual)) break;
        }
        var status = ApproximationStatus.Exact;
        if (double.IsFinite(residual) && residual <= ResidualTolerance)
            notes.Add($"Residual check: substituting the solution into u + λ J^μ u = f by independent tanh-sinh quadrature leaves at most {IntegralSupport.G(residual)} (relative) at x = 0.3, 0.7, 1.3{(point is null ? "" : " and the evaluation point")}.");
        else
        {
            status = ApproximationStatus.Unverified;
            notes.Add($"Residual check: substituting the solution into the equation leaves {IntegralSupport.G(residual)} (relative), above {IntegralSupport.G(ResidualTolerance)}, so it is not confirmed.");
        }
        Complex? value = null;
        if (point is { } x0)
        {
            statuses.Clear();
            value = Checked(x0);
            status = ApproximationStatuses.Weakest([status, ApproximationStatus.Numerical, .. statuses]);
        }
        notes.Add(FredholmEquations.RigorousNote);
        return IntegralOutcome<VolterraSolution>.Ok(new("Mittag-Leffler solution of the Abel equation of the second kind", closed, null, value, [], [], double.NaN, 0, residual), status, notes);
    }
}
