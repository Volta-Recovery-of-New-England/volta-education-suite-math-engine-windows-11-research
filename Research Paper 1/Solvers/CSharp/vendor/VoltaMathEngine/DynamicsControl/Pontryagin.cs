using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Variations;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.LinearAlgebra;

namespace VoltaMathEngine.DynamicsControl;

internal enum ControlLawKind
{
    Stationary,
    Saturated,
    BangBang,
}

/// <summary>
/// The necessary conditions of the minimum principle for x′ = f(x, u), cost ∫L dt: the Hamiltonian H = L + λᵀf, the adjoint equations λ′ = −H_x,
/// and the control that minimizes H. For a bang-bang law <see cref="Switching"/> is σ = H_u and u = umin where σ &gt; 0, umax where σ &lt; 0.
/// </summary>
internal sealed record PmpConditions(
    ExpressionNode Hamiltonian,
    string[] X,
    string U,
    string[] Lambda,
    ExpressionNode[] F,
    ExpressionNode L,
    ExpressionNode[] Adjoint,
    ControlLawKind Kind,
    ExpressionNode? Control,
    ExpressionNode? Switching,
    double? Umin,
    double? Umax,
    bool GlobalMinimizer,
    string Route);

internal sealed record PmpExtremal(double[] Lambda0, double Cost, double[] FinalState, double TerminalError, double HamiltonianVariation, double[] Times, double[][] States, double[] Controls, int Switches, bool BoundActive, double? CoarseCost, double Time, bool Continued);

internal sealed record MinimumTimeExtremal(double Time, double[] Lambda0, double CostMultiplier, double[] SwitchTimes, double[] Controls, double TerminalError, double HamiltonianVariation, bool Abnormal);

/// <summary>
/// Pontryagin's minimum principle in the cost form: symbolic necessary conditions, shooting on λ(0) for fixed-time problems with a fixed or free end,
/// and the linear minimum-time problem to the origin with a bounded scalar control, where the extremals are bang-bang and are simulated exactly by
/// matrix exponentials. Every result is a necessary condition, never a proof of optimality.
/// </summary>
internal static class Pontryagin
{
    internal const int ShootingSteps = 2000;

    internal static PmpConditions Conditions(ExpressionNode l, ExpressionNode f, ExpressionNode x, ExpressionNode u, double? umin, double? umax)
    {
        var xs = DynamicsSupport.Variables(x, "state variables");
        var us = DynamicsSupport.Variables(u, "control");
        if (us.Length != 1) throw new DynamicsStop(DynamicsControlCodes.ResourceLimited, "one scalar control is supported; for several controls with a quadratic cost use lqr or hjbcheck.");
        var uname = us[0];
        var fs = DynamicsSupport.Items(f);
        if (fs.Length != xs.Length) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, $"there are {fs.Length} equations for {xs.Length} state variables.");
        if (xs.Contains(uname)) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "the control must not also be a state variable.");
        if (xs.Length > 6) throw new DynamicsStop(DynamicsControlCodes.ResourceLimited, "at most 6 state variables are supported.");
        var allowed = xs.Append(uname).ToHashSet(StringComparer.Ordinal);
        var free = fs.Append(l).SelectMany(Ex.FreeSymbols).Where(s => !allowed.Contains(s)).Distinct().ToArray();
        if (free.Length > 0)
            throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, $"the cost and the dynamics must depend on the state and the control only; {string.Join(", ", free)} is neither. Time-dependent problems are not supported.");
        if (umin is { } lo && umax is { } hi && !(lo < hi)) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "the lower control bound must be below the upper one.");
        var lambda = xs.Length == 1 ? new[] { "λ" } : xs.Select((_, i) => $"λ{i + 1}").ToArray();
        if (lambda.Any(allowed.Contains)) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "the names λ, λ1, ... are reserved for the adjoint variables.");
        var h = VariationalAlgebra.Simplify(lambda.Select((name, i) => Ex.Mul(Ex.Sym(name), fs[i])).Aggregate(l, Ex.Add));
        var adjoint = xs.Select(name => VariationalAlgebra.Simplify(Ex.Neg(VariationalAlgebra.D(h, name)))).ToArray();
        var hu = VariationalAlgebra.Simplify(VariationalAlgebra.D(h, uname));
        if (VariationalAlgebra.IsIdenticallyZero(hu) == true)
            throw new DynamicsStop(DynamicsControlCodes.UnsupportedSingularArc, "the Hamiltonian does not depend on the control, so the minimum condition determines no control at all.");
        var huu = VariationalAlgebra.Simplify(VariationalAlgebra.D(hu, uname));
        var bounded = umin is not null && umax is not null;
        if (VariationalAlgebra.IsIdenticallyZero(huu) == true)
        {
            if (!bounded)
                throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "the Hamiltonian is affine in the control, so without bounds umin ≤ u ≤ umax its minimum is −∞.");
            return new(h, xs, uname, lambda, fs, l, adjoint, ControlLawKind.BangBang, null, hu, umin, umax, true,
                "H is affine in u, so it is minimized at a bound: u = umin where σ = ∂H/∂u > 0 and u = umax where σ < 0. Where σ vanishes on an interval the condition gives no control (a singular arc).");
        }
        var quadratic = !Ex.Mentions(huu, uname);
        var curvature = double.NaN;
        var constant = quadratic && NumericalConstant(huu, out curvature);
        if (quadratic)
        {
            var stationary = VariationalAlgebra.Smaller(VariationalAlgebra.Simplify(Ex.Neg(Ex.Div(VariationalAlgebra.Substitute(hu, [uname], [Ex.Int(0)]), huu))));
            if (constant && curvature > 0)
                return new(h, xs, uname, lambda, fs, l, adjoint, bounded ? ControlLawKind.Saturated : ControlLawKind.Stationary, stationary, null, umin, umax, true,
                    bounded
                        ? $"H is quadratic in u with ∂²H/∂u² = {DynamicsSupport.G(curvature)} > 0, so its minimum over [umin, umax] is the stationary point clipped to the bounds."
                        : $"H is quadratic in u with ∂²H/∂u² = {DynamicsSupport.G(curvature)} > 0, so the stationary point ∂H/∂u = 0 is its global minimum.");
            if (constant && bounded)
            {
                // A concave quadratic is least at one of the two bounds: H(umin) − H(umax) = (umin − umax)·∂H/∂u at the midpoint.
                var middle = Ex.Div(Ex.Add(DynamicsSupport.Num(umin!.Value), DynamicsSupport.Num(umax!.Value)), Ex.Int(2));
                var sigma = VariationalAlgebra.Simplify(VariationalAlgebra.Substitute(hu, [uname], [middle]));
                return new(h, xs, uname, lambda, fs, l, adjoint, ControlLawKind.BangBang, null, sigma, umin, umax, true,
                    $"H is quadratic in u with ∂²H/∂u² = {DynamicsSupport.G(curvature)} < 0, so it is concave and its minimum over [umin, umax] is at a bound: comparing the two, u = umin where σ = ∂H/∂u at the midpoint u = {DynamicsSupport.G((umin.Value + umax.Value) / 2)} is positive and u = umax where it is negative.");
            }
            if (constant)
                throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "the Hamiltonian is concave in the control and has no bounds, so its minimum over u is −∞.");
            if (!bounded)
                return new(h, xs, uname, lambda, fs, l, adjoint, ControlLawKind.Stationary, stationary, null, null, null, false,
                    $"H is quadratic in u with ∂²H/∂u² = {VariationalAlgebra.Text(huu)}, which depends on the state or the adjoint; the stationary point is the minimum only where that is positive.");
        }
        throw new DynamicsStop(DynamicsControlCodes.ResourceLimited, "the minimum of the Hamiltonian over u is found in closed form only when H is affine in u (bang-bang with bounds) or quadratic in u with a constant curvature.");
    }

    private static bool NumericalConstant(ExpressionNode node, out double value)
    {
        value = double.NaN;
        if (Ex.FreeSymbols(node).Count > 0) return false;
        try { value = DynamicsSupport.Number(node, "curvature"); }
        catch (DynamicsStop) { return false; }
        return double.IsFinite(value);
    }

    /// <summary>The control law as a function of (x, λ).</summary>
    internal static Func<double[], double> ControlFunction(PmpConditions c)
    {
        string[] names = [.. c.X, .. c.Lambda];
        switch (c.Kind)
        {
            case ControlLawKind.BangBang:
            {
                var sigma = DynamicsSupport.Compile(c.Switching!, names, "the switching function");
                var (lo, hi) = (c.Umin!.Value, c.Umax!.Value);
                return v =>
                {
                    var s = sigma(v);
                    return s > 0 ? lo : s < 0 ? hi : (lo + hi) / 2;
                };
            }
            case ControlLawKind.Saturated:
            {
                var u = DynamicsSupport.Compile(c.Control!, names, "the control law");
                var (lo, hi) = (c.Umin!.Value, c.Umax!.Value);
                return v => Math.Clamp(u(v), lo, hi);
            }
            default:
                return DynamicsSupport.Compile(c.Control!, names, "the control law");
        }
    }

    /// <summary>
    /// Shooting on λ(0): the state and adjoint equations with the minimizing control are integrated by classical Runge–Kutta with a fixed number of
    /// steps, and Newton's method with a finite-difference Jacobian drives x(T) to the target, or λ(T) to ∇Φ(x(T)) for a free end with terminal cost
    /// Φ. With a free final time T is an unknown too, fixed by H = 0 (H is constant along an autonomous extremal, so it is imposed at t = 0). Several
    /// starts are tried; when none converges, continuation from an easy problem (a short horizon for a free end, a near target for a fixed one) is
    /// tried. Every converged extremal is returned, cheapest first.
    /// </summary>
    internal static IReadOnlyList<PmpExtremal> Shoot(PmpConditions c, double[] x0, double[]? target, ExpressionNode? terminalCost, double? fixedEnd)
    {
        if (fixedEnd is { } given && (!(given > 0) || !double.IsFinite(given))) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "the final time must be positive.");
        var freeTime = fixedEnd is null;
        var n = c.X.Length;
        string[] xu = [.. c.X, c.U];
        string[] xlu = [.. c.X, .. c.Lambda, c.U];
        var f = c.F.Select(e => DynamicsSupport.Compile(e, xu, "the dynamics")).ToArray();
        var cost = DynamicsSupport.Compile(c.L, xu, "the running cost");
        var adjoint = c.Adjoint.Select(e => DynamicsSupport.Compile(e, xlu, "an adjoint equation")).ToArray();
        var hamiltonian = DynamicsSupport.Compile(c.Hamiltonian, xlu, "the Hamiltonian");
        var control = ControlFunction(c);
        var switching = c.Switching is null ? null : DynamicsSupport.Compile(c.Switching, [.. c.X, .. c.Lambda], "the switching function");
        Func<double[], double>? phi = null;
        Func<double[], double>[]? phiGradient = null;
        if (terminalCost is not null)
        {
            var extra = Ex.FreeSymbols(terminalCost).Where(name => !c.X.Contains(name)).ToArray();
            if (extra.Length > 0) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, $"the terminal cost must depend on the state only; {string.Join(", ", extra)} is not a state variable.");
            phi = DynamicsSupport.Compile(terminalCost, c.X, "the terminal cost");
            phiGradient = c.X.Select(name => DynamicsSupport.Compile(VariationalAlgebra.Simplify(VariationalAlgebra.D(terminalCost, name)), c.X, "the gradient of the terminal cost")).ToArray();
        }

        double[] Field(double[] y) => FieldWith(y, control(y[..(2 * n)]));

        double[] FieldWith(double[] y, double u)
        {
            double[] point = [.. y[..(2 * n)], u];
            double[] xpoint = [.. y[..n], u];
            var r = new double[2 * n + 1];
            for (var i = 0; i < n; i++)
            {
                r[i] = f[i](xpoint);
                r[n + i] = adjoint[i](point);
            }
            r[2 * n] = cost(xpoint);
            return r;
        }

        double[] Frozen(double[] y, double u, double tau)
        {
            var k1 = FieldWith(y, u);
            var k2 = FieldWith(y.Select((v, i) => v + tau / 2 * k1[i]).ToArray(), u);
            var k3 = FieldWith(y.Select((v, i) => v + tau / 2 * k2[i]).ToArray(), u);
            var k4 = FieldWith(y.Select((v, i) => v + tau * k3[i]).ToArray(), u);
            return y.Select((v, i) => v + tau / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i])).ToArray();
        }

        double Sigma(double[] y) => switching!(y[..(2 * n)]);

        double Side(double s) => s > 0 ? c.Umin!.Value : c.Umax!.Value;

        // One step of a bang-bang extremal: the control is frozen on each piece, and a sign change of σ inside the step is located by the Illinois
        // method, so each piece is integrated to fourth order and the end state depends smoothly on λ(0) between changes in the number of switches.
        double[] BangStep(double[] y, double h)
        {
            var s0 = Sigma(y);
            if (s0 == 0)
            {
                var middle = Frozen(y, control(y[..(2 * n)]), h);
                var sm = Sigma(middle);
                if (sm == 0) return middle;
                var sided = Frozen(y, Side(sm), h);
                return Math.Sign(Sigma(sided)) == Math.Sign(sm) ? sided : middle;
            }
            var u0 = Side(s0);
            var y1 = Frozen(y, u0, h);
            var s1 = Sigma(y1);
            if (!double.IsFinite(s1) || s1 == 0 || Math.Sign(s1) == Math.Sign(s0)) return y1;
            double a = 0, ga = s0, b = h, gb = s1;
            var side = 0;
            for (var iteration = 0; iteration < 200 && b - a > 1e-15 * h; iteration++)
            {
                var tau = (a * gb - b * ga) / (gb - ga);
                if (!(tau > a && tau < b)) tau = (a + b) / 2;
                var g = Sigma(Frozen(y, u0, tau));
                if (g == 0) { a = b = tau; break; }
                if (Math.Sign(g) == Math.Sign(ga))
                {
                    (a, ga) = (tau, g);
                    if (side == -1) gb /= 2;
                    side = -1;
                }
                else
                {
                    (b, gb) = (tau, g);
                    if (side == 1) ga /= 2;
                    side = 1;
                }
            }
            var t = (a + b) / 2;
            return Frozen(Frozen(y, u0, t), Side(s1), h - t);
        }

        (double[] Final, double[] Times, double[][] States, double[] Controls, double HVariation, int Switches, bool Active, double SingularFraction) Run(double[] lambda0, double end, int steps, bool record)
        {
            var h = end / steps;
            double[] y = [.. x0, .. lambda0, 0];
            var times = new List<double>();
            var states = new List<double[]>();
            var controls = new List<double>();
            var sample = new SortedSet<int>(Enumerable.Range(0, 11).Select(i => (int)Math.Round(i * steps / 10.0)));
            double hmin = double.PositiveInfinity, hmax = double.NegativeInfinity;
            var switches = 0;
            var active = false;
            var singular = 0;
            double? previous = null;
            for (var k = 0; k <= steps; k++)
            {
                if (k > 0)
                {
                    if (switching is null)
                    {
                        var k1 = Field(y);
                        var k2 = Field(y.Select((v, i) => v + h / 2 * k1[i]).ToArray());
                        var k3 = Field(y.Select((v, i) => v + h / 2 * k2[i]).ToArray());
                        var k4 = Field(y.Select((v, i) => v + h * k3[i]).ToArray());
                        for (var i = 0; i < y.Length; i++) y[i] += h / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
                    }
                    else
                        y = BangStep(y, h);
                    if (!y.All(double.IsFinite)) return (y, [], [], [], double.NaN, 0, false, 0);
                }
                if (!record) continue;
                var xl = y[..(2 * n)];
                var u = control(xl);
                var hv = hamiltonian([.. xl, u]);
                hmin = Math.Min(hmin, hv);
                hmax = Math.Max(hmax, hv);
                if (c.Kind == ControlLawKind.Saturated && (u <= c.Umin!.Value || u >= c.Umax!.Value)) active = true;
                if (switching is not null)
                {
                    var s = switching(xl);
                    if (Math.Abs(s) <= 1e-7 * (1 + DynamicsSupport.MaxAbs(xl))) singular++;
                    if (previous is { } p && p != 0 && s != 0 && Math.Sign(p) != Math.Sign(s)) switches++;
                    if (s != 0) previous = s;
                }
                if (sample.Contains(k))
                {
                    times.Add(k * h);
                    states.Add(y[..n]);
                    controls.Add(u);
                }
            }
            return (y, [.. times], [.. states], [.. controls], hmax - hmin, switches, active, singular / (double)(steps + 1));
        }

        double TerminalCost(double[] final) => phi is null ? 0 : phi(final[..n]);

        // z is λ(0), followed by T when the final time is free.
        double[] Residual(double[] z, double end, double[]? aim)
        {
            if (freeTime) end = z[n];
            var r = new double[z.Length];
            if (!(end > 0) || !double.IsFinite(end))
            {
                Array.Fill(r, double.NaN);
                return r;
            }
            var lambda0 = z[..n];
            var final = Run(lambda0, end, ShootingSteps, false).Final;
            for (var i = 0; i < n; i++)
                r[i] = aim is null ? final[n + i] - (phiGradient is null ? 0 : phiGradient[i](final[..n])) : final[i] - aim[i];
            if (freeTime)
            {
                double[] xl = [.. x0, .. lambda0];
                r[n] = hamiltonian([.. xl, control(xl)]);
            }
            return r;
        }

        var scaleTarget = 1 + DynamicsSupport.MaxAbs(x0.Concat(target ?? []));
        var stalls = new List<double[]>();

        (double[] Z, double[] R, bool Converged) Newton(double[] start, double end, double[]? aim)
        {
            var z = (double[])start.Clone();
            var r = Residual(z, end, aim);
            for (var iteration = 0; iteration < 60 && r.All(double.IsFinite); iteration++)
            {
                var norm = DynamicsSupport.MaxAbs(r);
                if (norm <= 1e-11 * scaleTarget) return (z, r, true);
                var m = z.Length;
                var jacobian = new double[m, m];
                for (var j = 0; j < m; j++)
                {
                    var d = 1e-6 * (1 + Math.Abs(z[j]));
                    var plus = (double[])z.Clone();
                    var minus = (double[])z.Clone();
                    plus[j] += d;
                    minus[j] -= d;
                    var rp = Residual(plus, end, aim);
                    var rm = Residual(minus, end, aim);
                    for (var i = 0; i < m; i++) jacobian[i, j] = (rp[i] - rm[i]) / (2 * d);
                }
                var step = DynamicsSupport.Solve(jacobian, r);
                if (step is null) break;
                var t = 1.0;
                var improved = false;
                for (var halving = 0; halving < 30; halving++, t /= 2)
                {
                    var trial = z.Select((v, i) => v - t * step[i]).ToArray();
                    var rt = Residual(trial, end, aim);
                    if (rt.All(double.IsFinite) && DynamicsSupport.MaxAbs(rt) < norm)
                    {
                        (z, r, improved) = (trial, rt, true);
                        break;
                    }
                }
                if (!improved) break;
            }
            var converged = r.All(double.IsFinite) && DynamicsSupport.MaxAbs(r) <= 1e-11 * scaleTarget;
            if (!converged && r.All(double.IsFinite)) stalls.Add(z);
            return (z, r, converged);
        }

        var lambdaStarts = new List<double[]> { new double[n] };
        foreach (var scale in new[] { 1.0, -1.0, 5.0, -5.0 })
            for (var i = 0; i < n; i++)
            {
                var v = new double[n];
                v[i] = scale;
                lambdaStarts.Add(v);
            }
        lambdaStarts.Add(Enumerable.Repeat(1.0, n).ToArray());
        lambdaStarts.Add(Enumerable.Repeat(-1.0, n).ToArray());
        var starts = freeTime
            ? lambdaStarts.SelectMany(l => new[] { 0.5, 1.0, 2.0, 4.0 }.Select(t => (double[])[.. l, t])).ToList()
            : lambdaStarts;

        var found = new List<PmpExtremal>();
        var horizon = fixedEnd ?? double.NaN;

        void Accept(double[] z, double[] r, bool continued)
        {
            var lambda = z[..n];
            var end = freeTime ? z[n] : horizon;
            if (found.Any(e => DynamicsSupport.MaxAbs(e.Lambda0.Select((v, i) => v - lambda[i])) <= 1e-6 * (1 + DynamicsSupport.MaxAbs(lambda)) && Math.Abs(e.Time - end) <= 1e-6 * (1 + end))) return;
            var run = Run(lambda, end, ShootingSteps, true);
            if (switching is not null && run.SingularFraction > 0.01)
                throw new DynamicsStop(DynamicsControlCodes.UnsupportedSingularArc, $"the switching function σ = {VariationalAlgebra.Text(c.Switching!)} stays at zero on {DynamicsSupport.G(100 * run.SingularFraction)}% of the interval along the extremal found, so the minimum condition gives no control there (a singular arc).");
            var coarseRun = Run(lambda, end, ShootingSteps / 2, false).Final;
            found.Add(new(lambda, run.Final[2 * n] + TerminalCost(run.Final), run.Final[..n], DynamicsSupport.MaxAbs(r), run.HVariation, run.Times, run.States, run.Controls, run.Switches, run.Active, coarseRun[2 * n] + TerminalCost(coarseRun), end, continued));
        }

        foreach (var start in starts)
        {
            var (z, r, converged) = Newton(start, horizon, target);
            if (converged) Accept(z, r, false);
        }

        if (found.Count == 0)
        {
            // Continuation: march from an easy problem to the one posed, starting each stage from the previous solution.
            const int stages = 8;
            foreach (var first in starts.Take(freeTime ? 4 : 1))
            {
                var z = (double[])first.Clone();
                var ok = true;
                double[] r = [];
                for (var stage = 1; stage <= stages && ok; stage++)
                {
                    var s = stage / (double)stages;
                    var end = target is null && !freeTime ? horizon * s : horizon;
                    var aim = target?.Select((v, i) => x0[i] + s * (v - x0[i])).ToArray();
                    (z, r, ok) = Newton(z, end, aim);
                }
                if (ok)
                {
                    Accept(z, r, true);
                    break;
                }
            }
        }

        if (found.Count == 0 && switching is not null)
        {
            // A jump in the shooting map where Newton's method stalled: the end state changes by a finite amount for an arbitrarily small change of
            // λ(0). For a control affine in u this happens where the extremal reaches σ = 0 without crossing it and stays near it, as on a singular arc.
            foreach (var z in stalls)
                for (var j = 0; j < n; j++)
                {
                    double Gap(double relative)
                    {
                        var d = relative * (1 + Math.Abs(z[j]));
                        var plus = (double[])z.Clone();
                        var minus = (double[])z.Clone();
                        plus[j] += d;
                        minus[j] -= d;
                        var rp = Residual(plus, horizon, target);
                        var rm = Residual(minus, horizon, target);
                        return rp.Zip(rm, (a, b) => Math.Abs(a - b)).Max();
                    }
                    var wide = Gap(1e-5);
                    var narrow = Gap(1e-9);
                    if (double.IsFinite(narrow) && narrow > 1e-3 * scaleTarget && narrow > 0.5 * wide)
                        throw new DynamicsStop(DynamicsControlCodes.UnsupportedSingularArc, $"no extremal was found, and the shooting map jumps by {DynamicsSupport.G(narrow)} at λ(0) = ({string.Join(", ", z[..n].Select(DynamicsSupport.G))}) for a change of λ(0) below 10⁻⁸. For a control affine in u that is the signature of an extremal that reaches σ = {VariationalAlgebra.Text(c.Switching!)} = 0 and stays near it, a singular arc, where the minimum condition gives no control.");
                }
        }

        if (found.Count == 0)
            throw new DynamicsStop(DynamicsControlCodes.DidNotConverge, $"shooting on λ(0){(freeTime ? " and T" : "")} did not meet the {(target is null ? "free-end condition" : "terminal condition")}{(freeTime ? " and H = 0" : "")} from any of {starts.Count} starts, nor by continuation.");
        return found.OrderBy(static e => e.Cost).ToList();
    }

    // ---- linear minimum time ------------------------------------------------------------------------------------------------------------------------

    internal static bool Controllable(double[,] a, double[,] b)
    {
        var n = a.GetLength(0);
        var columns = new List<double[]>();
        var v = Enumerable.Range(0, n).Select(i => b[i, 0]).ToArray();
        for (var k = 0; k < n; k++)
        {
            columns.Add(v);
            v = Enumerable.Range(0, n).Select(i => Enumerable.Range(0, n).Sum(j => a[i, j] * v[j])).ToArray();
        }
        var matrix = new double[n, n];
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
                matrix[i, j] = columns[j][i];
        var scale = DynamicsSupport.MaxAbs(columns.SelectMany(static c => c));
        return scale > 0 && DynamicsSupport.Solve(matrix, new double[n], 1e-10) is not null;
    }

    private static double[,] Exp(double[,] m, double t)
    {
        var n = m.GetLength(0);
        var scaled = new double[n, n];
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
                scaled[i, j] = m[i, j] * t;
        var result = DenseSpectral.Exponential(DynamicsSupport.Dense(scaled));
        if (!result.IsOk) throw new DynamicsStop(DynamicsControlCodes.DidNotConverge, "a matrix exponential failed.");
        return DynamicsSupport.Array2(result.Value!.Value);
    }

    private static double[] Apply(double[,] m, double[] v)
        => Enumerable.Range(0, m.GetLength(0)).Select(i => Enumerable.Range(0, v.Length).Sum(j => m[i, j] * v[j])).ToArray();

    /// <summary>Exact flow of x′ = Ax + Bu over a time span with u constant: the exponential of the augmented matrix [[A, Bu], [0, 0]].</summary>
    internal static double[] Flow(double[,] a, double[,] b, double[] x, double u, double span)
    {
        var n = x.Length;
        if (span == 0) return (double[])x.Clone();
        var augmented = new double[n + 1, n + 1];
        for (var i = 0; i < n; i++)
        {
            for (var j = 0; j < n; j++) augmented[i, j] = a[i, j];
            augmented[i, n] = b[i, 0] * u;
        }
        return Apply(Exp(augmented, span), [.. x, 1])[..n];
    }

    /// <summary>Piecewise-constant control: the values in order, changing at the given increasing times; returns the state at the end time.</summary>
    internal static double[] Simulate(double[,] a, double[,] b, double[] x0, double[] controls, double[] switches, double end)
    {
        var x = (double[])x0.Clone();
        var t = 0.0;
        for (var k = 0; k < controls.Length; k++)
        {
            var next = k < switches.Length ? Math.Min(switches[k], end) : end;
            x = Flow(a, b, x, controls[k], next - t);
            t = next;
            if (t >= end) break;
        }
        return x;
    }

    private const int SwitchSamples = 4000;

    /// <summary>The switching times of σ(t) = (e^(−Aᵀt)λ0)ᵀB on [0, T], from sign changes on a grid refined by bisection, and the control on each piece.</summary>
    private static (double[] Switches, double[] Controls) Structure(double[,] a, double[,] b, double[] lambda0, double end, double umax)
    {
        var n = lambda0.Length;
        var at = new double[n, n];
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
                at[i, j] = -a[j, i];
        double Sigma(double[] lambda) => Enumerable.Range(0, n).Sum(i => lambda[i] * b[i, 0]);
        double SigmaAt(double t) => Sigma(Apply(Exp(at, t), lambda0));
        var step = Exp(at, end / SwitchSamples);
        var lambda = (double[])lambda0.Clone();
        var previous = Sigma(lambda);
        var previousTime = 0.0;
        var switches = new List<double>();
        var signs = new List<int>();
        for (var k = 1; k <= SwitchSamples; k++)
        {
            lambda = Apply(step, lambda);
            var t = end * k / SwitchSamples;
            var s = Sigma(lambda);
            if (signs.Count == 0 && previous != 0) signs.Add(Math.Sign(previous));
            if (signs.Count == 0 && s != 0) signs.Add(Math.Sign(s));
            if (signs.Count > 0 && s != 0 && Math.Sign(s) != signs[^1])
            {
                double lo = previousTime, hi = t;
                var sl = SigmaAt(lo);
                for (var i = 0; i < 80 && hi - lo > 1e-15 * (1 + end); i++)
                {
                    var mid = (lo + hi) / 2;
                    var sm = SigmaAt(mid);
                    if (Math.Sign(sm) == Math.Sign(sl) && sm != 0) (lo, sl) = (mid, sm);
                    else hi = mid;
                }
                switches.Add((lo + hi) / 2);
                signs.Add(Math.Sign(s));
            }
            previous = s;
            previousTime = t;
        }
        if (signs.Count == 0) signs.Add(1);
        return ([.. switches], signs.Select(sign => -umax * sign).ToArray());
    }

    /// <summary>
    /// Extremals of the minimum-time problem x′ = Ax + Bu, |u| ≤ umax, from x0 to the origin. The adjoint is normalized by |λ(0)| = 1, and the
    /// multiplier of the cost then follows from the free-time condition H ≡ 0: λ_0 = −λ(0)ᵀ(Ax0 + Bu(0)). It must be nonnegative; when it is zero the
    /// extremal is abnormal. Newton's method on (λ(0), T) with exact simulation runs from several starts.
    /// </summary>
    internal static IReadOnlyList<MinimumTimeExtremal> MinimumTime(double[,] a, double[,] b, double[] x0, double umax)
    {
        var n = x0.Length;
        double[] Residual(double[] z)
        {
            var lambda0 = z[..n];
            var end = z[n];
            if (!(end > 0) || end > 1e6) return Enumerable.Repeat(double.NaN, n + 1).ToArray();
            var (switches, controls) = Structure(a, b, lambda0, end, umax);
            var x = Simulate(a, b, x0, controls, switches, end);
            return [.. x, lambda0.Sum(static v => v * v) - 1];
        }
        var starts = new List<double[]>();
        var directions = new List<double[]>();
        if (n == 2)
            for (var k = 0; k < 16; k++)
                directions.Add([Math.Cos(2 * Math.PI * (k + 0.5) / 16), Math.Sin(2 * Math.PI * (k + 0.5) / 16)]);
        else
        {
            var random = new Random(12345);
            for (var k = 0; k < 24; k++)
            {
                var v = Enumerable.Range(0, n).Select(_ => random.NextDouble() * 2 - 1).ToArray();
                var norm = Math.Sqrt(v.Sum(static e => e * e));
                directions.Add(v.Select(e => e / norm).ToArray());
            }
        }
        var scale = DynamicsSupport.MaxAbs(x0) / umax;
        foreach (var d in directions)
            foreach (var t in new[] { 0.5, 1, 2, 4 })
                starts.Add([.. d, t * Math.Max(1, Math.Sqrt(scale) + scale / 4)]);
        var found = new List<MinimumTimeExtremal>();
        var tolerance = 1e-10 * (1 + DynamicsSupport.MaxAbs(x0));
        foreach (var start in starts)
        {
            var z = (double[])start.Clone();
            var r = Residual(z);
            var converged = false;
            for (var iteration = 0; iteration < 40 && r.All(double.IsFinite); iteration++)
            {
                var norm = DynamicsSupport.MaxAbs(r);
                if (norm <= tolerance)
                {
                    converged = true;
                    break;
                }
                var jacobian = new double[n + 1, n + 1];
                var bad = false;
                for (var j = 0; j <= n && !bad; j++)
                {
                    var d = 1e-7 * (1 + Math.Abs(z[j]));
                    var plus = (double[])z.Clone();
                    var minus = (double[])z.Clone();
                    plus[j] += d;
                    minus[j] -= d;
                    var rp = Residual(plus);
                    var rm = Residual(minus);
                    if (!rp.All(double.IsFinite) || !rm.All(double.IsFinite)) bad = true;
                    for (var i = 0; i <= n; i++) jacobian[i, j] = (rp[i] - rm[i]) / (2 * d);
                }
                if (bad) break;
                var step = DynamicsSupport.Solve(jacobian, r);
                if (step is null) break;
                var improved = false;
                var s = 1.0;
                for (var halving = 0; halving < 30; halving++, s /= 2)
                {
                    var trial = z.Select((v, i) => v - s * step[i]).ToArray();
                    var rt = Residual(trial);
                    if (rt.All(double.IsFinite) && DynamicsSupport.MaxAbs(rt) < norm)
                    {
                        (z, r, improved) = (trial, rt, true);
                        break;
                    }
                }
                if (!improved) break;
            }
            if (!converged) continue;
            var end = z[n];
            if (found.Any(e => Math.Abs(e.Time - end) <= 1e-7 * (1 + end))) continue;
            if (Classify(a, b, x0, z[..n], end, umax, DynamicsSupport.MaxAbs(r[..n])) is { } extremal) found.Add(extremal);
        }
        return found.OrderBy(static e => e.Time).ToList();
    }

    /// <summary>The largest cost multiplier still counted as zero, which makes the extremal abnormal.</summary>
    internal const double AbnormalTolerance = 1e-8;

    /// <summary>
    /// Classifies a converged minimum-time extremal from its unit initial adjoint λ(0) and final time: the cost multiplier λ_0 = −λ(0)ᵀ(Ax0 + Bu(0))
    /// from H ≡ 0, null when it is negative, which the minimum principle excludes, and abnormal when it is zero within <see cref="AbnormalTolerance"/>.
    /// An abnormal extremal satisfies the conditions with the cost dropped; it is still an extremal, not a singular arc, so it is kept and flagged.
    /// </summary>
    internal static MinimumTimeExtremal? Classify(double[,] a, double[,] b, double[] x0, double[] lambda0, double end, double umax, double terminalError)
    {
        var n = x0.Length;
        var (switches, controls) = Structure(a, b, lambda0, end, umax);
        var ax = Apply(a, x0);
        var multiplier = -Enumerable.Range(0, n).Sum(i => lambda0[i] * (ax[i] + b[i, 0] * controls[0]));
        if (multiplier < -AbnormalTolerance) return null;
        var abnormal = Math.Abs(multiplier) <= AbnormalTolerance;
        // H(t) = λ_0 + λ(t)ᵀ(Ax + Bu) along the extremal, sampled after each piece starts; it must stay zero.
        var variation = HamiltonianVariation(a, b, x0, lambda0, multiplier, controls, switches, end);
        return new(end, lambda0, multiplier, switches, controls, terminalError, variation, abnormal);
    }

    private static double HamiltonianVariation(double[,] a, double[,] b, double[] x0, double[] lambda0, double multiplier, double[] controls, double[] switches, double end)
    {
        var n = x0.Length;
        var at = new double[n, n];
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
                at[i, j] = -a[j, i];
        var worst = 0.0;
        for (var k = 0; k <= 20; k++)
        {
            var t = end * k / 20;
            var piece = switches.Count(s => s <= t);
            var x = Simulate(a, b, x0, controls, switches, t);
            var lambda = Apply(Exp(at, t), lambda0);
            var ax = Apply(a, x);
            var h = multiplier + Enumerable.Range(0, n).Sum(i => lambda[i] * (ax[i] + b[i, 0] * controls[Math.Min(piece, controls.Length - 1)]));
            worst = Math.Max(worst, Math.Abs(h));
        }
        return worst;
    }
}
