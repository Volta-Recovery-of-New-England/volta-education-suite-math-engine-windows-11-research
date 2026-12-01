using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Variations;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.Solving;
using static VoltaMathEngine.DynamicsControl.DynamicsSupport;

namespace VoltaMathEngine.DynamicsControl;

/// <summary>The result of substituting a candidate value function into the HJB equation.</summary>
/// <param name="Residual">V_t + min_u [L + ∇V · f], simplified; zero exactly when V solves the equation.</param>
/// <param name="Verified">True when the residual is identically zero, false when it is decided nonzero, null when the identity test is undecided.</param>
/// <param name="Minimizer">The minimizing control u*(x) for each control variable.</param>
/// <param name="GlobalMinimizer">True when u* is shown to be the global minimizer of the Hamiltonian for every x; otherwise the check is conditional on it.</param>
internal sealed record HjbCheck(ExpressionNode Residual, bool? Verified, ExpressionNode[] Minimizer, bool GlobalMinimizer, string MinimizerRoute);

/// <summary>The grid solution of the one-dimensional Bellman iteration.</summary>
internal sealed record ValueIterationResult(double[] Grid, double[] Values, int Sweeps, double FinalChange, double TimeStep, int Controls);

/// <summary>
/// Dynamic programming for x′ = f(x, u) with running cost L(x, u). A candidate value function is checked by symbolic substitution into the
/// Hamilton–Jacobi–Bellman equation V_t + min_u [L + ∇V · f] = 0, with the minimum found in closed form; a one-state problem can also be solved on a
/// grid by value iteration. Both need a smooth V: a non-smooth one needs viscosity solutions, which are not computed.
/// </summary>
internal static class HamiltonJacobiBellman
{
    private static readonly HashSet<string> NonSmooth = new(StringComparer.OrdinalIgnoreCase) { "abs", "sign", "max", "min", "floor", "ceil", "round", "heaviside", "hside", "frac" };

    /// <summary>The largest number of controls whose stationarity system is solved in closed form.</summary>
    internal const int MaximumControls = 3;

    internal static HjbCheck Check(ExpressionNode v, ExpressionNode l, ExpressionNode[] f, string[] x, string[] u, string? t)
    {
        if (f.Length != x.Length) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "the dynamics must have one component for each state variable.");
        if (u.Intersect(x).Any() || (t is not null && (x.Contains(t) || u.Contains(t)))) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "the state, control and time variables must be different names.");
        if (IsNonSmooth(v))
            throw new DynamicsStop(DynamicsControlCodes.UnsupportedViscosity, "V is not differentiable everywhere, so it can only be a viscosity solution, and viscosity solutions are not checked here.");
        if (u.Any(name => Ex.Mentions(v, name))) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "the value function cannot depend on the control.");

        var hamiltonian = l;
        for (var i = 0; i < x.Length; i++) hamiltonian = Ex.Add(hamiltonian, Ex.Mul(VariationalAlgebra.D(v, x[i]), f[i]));
        hamiltonian = VariationalAlgebra.Simplify(hamiltonian);
        var (minimizer, global, route) = Minimize(hamiltonian, u);
        var reduced = VariationalAlgebra.Substitute(hamiltonian, u, minimizer);
        if (t is not null) reduced = Ex.Add(VariationalAlgebra.D(v, t), reduced);
        var residual = VariationalAlgebra.Simplify(reduced);
        residual = VariationalAlgebra.Smaller(residual);
        var verified = VariationalAlgebra.IsIdenticallyZero(residual);
        if (verified == true) residual = Ex.Int(0);
        return new(residual, verified, minimizer, global, route);
    }

    internal static bool IsNonSmooth(ExpressionNode node)
        => node.TraversePreOrder().Any(n => n is PiecewiseExpression || n is FunctionExpression fn && NonSmooth.Contains(fn.Name));

    /// <summary>
    /// The minimizer of H over the controls. When H is quadratic in u the stationarity system M u = −c is linear; with a constant positive definite
    /// Hessian M the stationary point is the global minimum. A Hessian that depends on the state leaves the minimum conditional on its definiteness.
    /// A single control with H not quadratic is solved by the equation solver and is conditional too.
    /// </summary>
    private static (ExpressionNode[] Minimizer, bool Global, string Route) Minimize(ExpressionNode h, string[] u)
    {
        var m = u.Length;
        if (m > MaximumControls) throw new DynamicsStop(DynamicsControlCodes.ResourceLimited, $"more than {MaximumControls} controls are not minimized in closed form.");
        var gradient = u.Select(name => VariationalAlgebra.D(h, name)).ToArray();
        var hessian = new ExpressionNode[m, m];
        var quadratic = true;
        for (var i = 0; i < m; i++)
            for (var j = 0; j < m; j++)
            {
                hessian[i, j] = VariationalAlgebra.Simplify(VariationalAlgebra.D(gradient[i], u[j]));
                if (u.Any(name => Ex.Mentions(hessian[i, j], name))) quadratic = false;
            }
        if (quadratic)
        {
            if (Enumerable.Range(0, m * m).All(k => VariationalAlgebra.IsIdenticallyZero(hessian[k / m, k % m]) == true))
            {
                if (gradient.All(g => VariationalAlgebra.IsIdenticallyZero(g) == true)) return (u.Select(_ => Ex.Int(0)).ToArray(), true, "the Hamiltonian does not depend on the control");
                throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "the Hamiltonian is affine in the control, so without bounds on u its minimum is −∞; a cost strictly convex in u is needed.");
            }
            var zeros = u.Select(_ => Ex.Int(0)).ToArray();
            var c = gradient.Select(g => VariationalAlgebra.Simplify(VariationalAlgebra.Substitute(g, u, zeros))).ToArray();
            var solution = SolveLinear(hessian, c.Select(Ex.Neg).ToArray());
            var constant = Enumerable.Range(0, m * m).All(k => Ex.FreeSymbols(hessian[k / m, k % m]).All(Solving.SolverRequest.IsConstantName));
            if (constant)
            {
                var values = new double[m, m];
                for (var i = 0; i < m; i++)
                    for (var j = 0; j < m; j++)
                        values[i, j] = Number(hessian[i, j], "Hessian entry");
                var eigen = DenseSpectral.SymmetricEigenSystem(Dense(values));
                if (!eigen.IsOk || eigen.Value!.Values.Min() <= 0)
                    throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "the Hamiltonian is not strictly convex in the control, so the stationary point is not a minimum and the minimum may be −∞.");
                return (solution, true, "the stationary point of a Hamiltonian quadratic in u with a constant positive definite Hessian, which is its global minimum");
            }
            return (solution, false, "the stationary point of a Hamiltonian quadratic in u; it is the minimum only where the Hessian in u is positive definite");
        }
        if (m != 1) throw new DynamicsStop(DynamicsControlCodes.ResourceLimited, "a Hamiltonian that is not quadratic in several controls is not minimized in closed form.");
        SolveResult result;
        try { result = EquationSolver.Solve(new SolverRequest(new BinaryExpression("=", gradient[0], Ex.Int(0)), [u[0]])); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            throw new DynamicsStop(DynamicsControlCodes.ResourceLimited, $"the stationarity condition was not solved for {u[0]} ({ex.Message}).");
        }
        if (result.Status == SolveStatus.Solved && result.Solutions is FiniteSolutionSet { Entries: [var only] })
            return ([only.Value], false, "the single stationary point of the Hamiltonian in u from the equation solver; that it is the minimum is assumed");
        throw new DynamicsStop(DynamicsControlCodes.ResourceLimited, $"the stationarity condition in {u[0]} does not have a single closed-form solution, so the minimum over u was not found.");
    }

    /// <summary>Solves a small symbolic linear system by elimination without pivoting choices beyond the first nonzero entry.</summary>
    private static ExpressionNode[] SolveLinear(ExpressionNode[,] matrix, ExpressionNode[] rhs)
    {
        var n = rhs.Length;
        var a = (ExpressionNode[,])matrix.Clone();
        var b = (ExpressionNode[])rhs.Clone();
        for (var k = 0; k < n; k++)
        {
            var p = Enumerable.Range(k, n - k).FirstOrDefault(i => VariationalAlgebra.IsIdenticallyZero(a[i, k]) == false, -1);
            if (p < 0) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "the Hessian of the Hamiltonian in the control is singular, so the minimizer is not unique.");
            if (p != k)
            {
                for (var j = 0; j < n; j++) (a[k, j], a[p, j]) = (a[p, j], a[k, j]);
                (b[k], b[p]) = (b[p], b[k]);
            }
            for (var i = k + 1; i < n; i++)
            {
                var factor = VariationalAlgebra.Simplify(Ex.Div(a[i, k], a[k, k]));
                for (var j = k; j < n; j++) a[i, j] = VariationalAlgebra.Simplify(Ex.Sub(a[i, j], Ex.Mul(factor, a[k, j])));
                b[i] = VariationalAlgebra.Simplify(Ex.Sub(b[i], Ex.Mul(factor, b[k])));
            }
        }
        var x = new ExpressionNode[n];
        for (var i = n - 1; i >= 0; i--)
        {
            var s = b[i];
            for (var j = i + 1; j < n; j++) s = Ex.Sub(s, Ex.Mul(a[i, j], x[j]));
            x[i] = VariationalAlgebra.Smaller(VariationalAlgebra.Simplify(Ex.Div(s, a[i, i])));
        }
        return x;
    }

    /// <summary>The cap on Bellman sweeps.</summary>
    internal const int MaximumSweeps = 200_000;

    /// <summary>
    /// Value iteration V_{k+1}(x) = min_u [dt·L(x, u) + V_k(x + dt·f(x, u))] on a uniform grid over [a, b] with the controls sampled uniformly on
    /// [umin, umax], linear interpolation between grid points and the next state clipped to the grid. It starts from V_0 = 0 and stops when the sup-norm
    /// change of a sweep is below the tolerance; the sweep that meets the stop is not counted, because it changes nothing to that tolerance.
    /// </summary>
    internal static ValueIterationResult Iterate(Func<double, double, double> cost, Func<double, double, double> dynamics, double a, double b, int points, double umin, double umax, int controls, double? timeStep, double tolerance = 1e-13)
    {
        if (!(a < b)) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "the grid needs a < b.");
        if (points < 3 || points > 100_001) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "the grid needs from 3 to 100001 points.");
        if (!(umin <= umax)) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "the control bounds need umin ≤ umax.");
        if (controls < 1 || controls > 10_001) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "the number of control samples must be from 1 to 10001.");
        var dx = (b - a) / (points - 1);
        var dt = timeStep ?? dx;
        if (!(dt > 0)) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "the time step must be positive.");
        var grid = Enumerable.Range(0, points).Select(i => i == points - 1 ? b : a + i * dx).ToArray();
        var us = Enumerable.Range(0, controls).Select(j => controls == 1 ? umin : j == controls - 1 ? umax : umin + j * (umax - umin) / (controls - 1)).ToArray();
        // The stage costs and next positions do not change between sweeps, so they are computed once.
        var stage = new double[points, controls];
        var cell = new int[points, controls];
        var weight = new double[points, controls];
        for (var i = 0; i < points; i++)
            for (var j = 0; j < controls; j++)
            {
                var c = dt * cost(grid[i], us[j]);
                var next = grid[i] + dt * dynamics(grid[i], us[j]);
                if (!double.IsFinite(c) || !double.IsFinite(next)) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, $"the cost or dynamics is not finite at x = {G(grid[i])}, u = {G(us[j])}.");
                next = Math.Clamp(next, a, b);
                var s = (next - a) / dx;
                var k = Math.Min(points - 2, (int)Math.Floor(s));
                stage[i, j] = c;
                cell[i, j] = k;
                weight[i, j] = s - k;
            }
        var v = new double[points];
        var w = new double[points];
        for (var sweep = 1; sweep <= MaximumSweeps; sweep++)
        {
            var change = 0.0;
            for (var i = 0; i < points; i++)
            {
                var best = double.PositiveInfinity;
                for (var j = 0; j < controls; j++)
                {
                    var k = cell[i, j];
                    var value = stage[i, j] + (1 - weight[i, j]) * v[k] + weight[i, j] * v[k + 1];
                    if (value < best) best = value;
                }
                w[i] = best;
                change = Math.Max(change, Math.Abs(best - v[i]));
            }
            (v, w) = (w, v);
            if (!double.IsFinite(change)) throw new DynamicsStop(DynamicsControlCodes.DidNotConverge, "the iteration overflowed; the problem may have no finite value function.");
            if (change < tolerance) return new(grid, v, sweep - 1, change, dt, controls);
        }
        throw new DynamicsStop(DynamicsControlCodes.ResourceLimited, $"the iteration did not settle within {MaximumSweeps} sweeps.");
    }
}
