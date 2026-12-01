using VoltaMathEngine.NumericalMethods;

namespace VoltaMathEngine.DifferentialEquations.Dynamics;

/// <summary>
/// Single shooting for periodic orbits of x' = f(x). The unknowns are a point x₀ and a period T; the residual is the closure φ_T(x₀) − x₀ together with
/// the Poincaré phase condition v·(x₀ − x̄) = 0, where x̄ is a fixed anchor and v = f(x̄). The flow and its monodromy come from one integration of the
/// state with its variational equations (adaptive Dormand–Prince 5(4)), so the Jacobian [[M − I, f(φ_T)], [vᵀ, 0]] is analytic in x₀ and T. Newton
/// steps are taken by the nonlinear-system provider, never here.
/// </summary>
internal static class PeriodicShooting
{
    /// <summary>The integration tolerance. Shooting residuals cannot be trusted below roughly a hundred times this.</summary>
    internal static readonly NumericalTolerance IntegrationTolerance = new(1e-11, 1e-11);

    internal sealed record Flow(double[] End, double[,] Monodromy, double[] EndVelocity, bool Complete, string? Diagnostic);

    /// <summary>Integrates the state and the variational equations X' = Df(x)·X, X(0) = I, from x₀ over [0, T].</summary>
    internal static Flow Integrate(Func<double[], double[]> rhs, Func<double[], double[,]> jacobian, double[] x0, double period)
    {
        var n = x0.Length;
        double[] Augmented(double t, double[] y)
        {
            var x = y[..n];
            var dx = rhs(x);
            var j = jacobian(x);
            var result = new double[n + n * n];
            Array.Copy(dx, result, n);
            for (var row = 0; row < n; row++)
                for (var column = 0; column < n; column++)
                {
                    var total = 0.0;
                    for (var k = 0; k < n; k++) total += j[row, k] * y[n + k * n + column];
                    result[n + row * n + column] = total;
                }
            return result;
        }

        var start = new double[n + n * n];
        for (var i = 0; i < n; i++) { start[i] = x0[i]; start[n + i * n + i] = 1; }
        var run = OdeSolver.Solve(Augmented, 0, start, period, OdeMethod.AdaptiveRk45, new OdeOptions(IntegrationTolerance, MaximumSteps: 400_000));
        if (!run.Complete) return new([], new double[0, 0], [], false, $"{run.Termination}: {run.Diagnostic}");
        var end = run.Final;
        var monodromy = new double[n, n];
        for (var row = 0; row < n; row++) for (var column = 0; column < n; column++) monodromy[row, column] = end[n + row * n + column];
        var state = end[..n];
        return new(state, monodromy, rhs(state), true, null);
    }

    /// <summary>The flow φ_T(x₀) alone, without the variational equations; null when the integration stops early.</summary>
    internal static double[]? EndPoint(Func<double[], double[]> rhs, double[] x0, double period)
    {
        var run = OdeSolver.Solve((_, y) => rhs(y), 0, x0, period, OdeMethod.AdaptiveRk45, new OdeOptions(IntegrationTolerance, MaximumSteps: 400_000));
        return run.Complete ? run.Final : null;
    }

    /// <summary>
    /// The shooting residual and Jacobian in the unknowns z = (x₀, T). The last flow is cached, so the Jacobian requested at the point whose
    /// residual was just evaluated reuses that integration.
    /// </summary>
    internal sealed class System(Func<double[], double[]> rhs, Func<double[], double[,]> jacobian, double[] anchor, double[] normal)
    {
        private double[]? _key;
        private Flow? _flow;

        internal int Dimension => anchor.Length;

        internal Flow? FlowAt(double[] z)
        {
            if (_key is not null && _key.AsSpan().SequenceEqual(z)) return _flow;
            var n = Dimension;
            var period = z[n];
            _key = (double[])z.Clone();
            _flow = period > 0 && double.IsFinite(period) ? Integrate(rhs, jacobian, z[..n], period) : null;
            if (_flow is { Complete: false }) _flow = null;
            return _flow;
        }

        internal double[] Residual(double[] z)
        {
            var n = Dimension;
            var flow = FlowAt(z);
            var result = new double[n + 1];
            if (flow is null) { Array.Fill(result, double.NaN); return result; }
            for (var i = 0; i < n; i++) result[i] = flow.End[i] - z[i];
            var phase = 0.0;
            for (var i = 0; i < n; i++) phase += normal[i] * (z[i] - anchor[i]);
            result[n] = phase;
            return result;
        }

        internal double[,] Jacobian(double[] z)
        {
            var n = Dimension;
            var flow = FlowAt(z);
            var j = new double[n + 1, n + 1];
            if (flow is null)
            {
                for (var r = 0; r <= n; r++) for (var c = 0; c <= n; c++) j[r, c] = double.NaN;
                return j;
            }
            for (var r = 0; r < n; r++)
            {
                for (var c = 0; c < n; c++) j[r, c] = flow.Monodromy[r, c] - (r == c ? 1 : 0);
                j[r, n] = flow.EndVelocity[r];
            }
            for (var c = 0; c < n; c++) j[n, c] = normal[c];
            return j;
        }
    }

    /// <summary>
    /// An observation, not a proof: samples the orbit on a fine grid and reports the earliest time in (0.02T, 0.98T) at which it comes back within
    /// <paramref name="fraction"/> of its diameter of the starting point. A return means T may be a multiple of the least period.
    /// </summary>
    internal static (bool EarlierReturn, double Time, double Diameter) EarlierReturn(Func<double[], double[]> rhs, double[] x0, double period, int samples = 800, double fraction = 1e-3)
    {
        var run = OdeSolver.Solve((_, y) => rhs(y), 0, x0, period, OdeMethod.AdaptiveRk45, new OdeOptions(IntegrationTolerance, MaximumSteps: 400_000));
        if (!run.Complete) return (false, double.NaN, double.NaN);
        var points = new List<(double T, double[] X)>();
        for (var i = 0; i <= samples; i++)
        {
            var t = period * i / samples;
            if (run.TryEvaluate(t, out var x)) points.Add((t, x));
        }
        var diameter = 0.0;
        foreach (var (_, a) in points)
            diameter = Math.Max(diameter, Math.Sqrt(a.Zip(x0, static (p, q) => (p - q) * (p - q)).Sum()));
        foreach (var (t, x) in points)
        {
            if (t < 0.02 * period || t > 0.98 * period) continue;
            var distance = Math.Sqrt(x.Zip(x0, static (p, q) => (p - q) * (p - q)).Sum());
            if (distance <= fraction * diameter) return (true, t, diameter);
        }
        return (false, double.NaN, diameter);
    }
}
