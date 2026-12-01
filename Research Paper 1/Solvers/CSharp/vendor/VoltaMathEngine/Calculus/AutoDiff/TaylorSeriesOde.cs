using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Calculus.AutoDiff;

/// <summary>The end of a Taylor-series integration. A failure keeps the time reached and why it stopped.</summary>
internal sealed record TaylorOdeRun(double[] State, double Time, int Steps, double ErrorEstimate, double InitialRadius, string? Failure);

/// <summary>
/// Taylor-series integration of y′ = F(t, y). At each step the solution coefficients come from propagating jets through F: the coefficient of degree
/// k + 1 of y is the coefficient of degree k of F(t, y) divided by k + 1. The step is chosen from the last two coefficients (Jorba and Zou's rule),
/// h = min over k in {d − 1, d} of (tol/‖c_k‖)^(1/k), which keeps it inside the estimated radius of convergence. The local error estimate is the
/// size of the last two retained terms; it is an estimate, never a bound.
/// </summary>
internal static class TaylorSeriesOde
{
    internal const int MaximumSteps = 20_000;

    internal static TaylorOdeRun Integrate(IReadOnlyList<ExpressionNode> f, string t, IReadOnlyList<string> y, double t0, double[] y0, double t1, int degree, double tolerance, double fixedStep = 0)
    {
        var names = new[] { t }.Concat(y).ToArray();
        var (time, state) = (t0, (double[])y0.Clone());
        var direction = Math.Sign(t1 - t0);
        double worst = 0, radius = double.NaN;
        var steps = 0;
        while (direction != 0 && (t1 - time) * direction > 0)
        {
            if (steps == MaximumSteps)
                return new(state, time, steps, worst, radius, $"{AdCodes.ResourceLimited}: {MaximumSteps} steps reached t = {AdTracer.Number(time)} before t1.");
            var coefficients = Coefficients(f, names, time, state, degree);
            var size = coefficients.Select(static c => c.Max(static v => Math.Abs(v))).ToArray();
            if (steps == 0) radius = Radius(size, degree);
            var remaining = Math.Abs(t1 - time);
            var h = fixedStep > 0 ? Math.Min(fixedStep, remaining) : Math.Min(StepSize(size, degree, tolerance), remaining);
            if (h <= 1e-14 * Math.Max(1, Math.Abs(time)))
                return new(state, time, steps, worst, radius,
                    $"The step size collapsed at t = {AdTracer.Number(time)}, where the radius of convergence of the series is near zero; the solution is likely singular there.");
            var tau = direction * h;
            var next = new double[state.Length];
            for (var i = 0; i < state.Length; i++)
            {
                var sum = 0.0;
                for (var k = degree; k >= 0; k--) sum = sum * tau + coefficients[k][i];
                next[i] = sum;
            }
            var estimate = size[degree] * Math.Pow(h, degree) + (degree >= 1 ? size[degree - 1] * Math.Pow(h, degree - 1) : 0);
            worst = Math.Max(worst, estimate);
            (time, state) = (h == remaining ? t1 : time + tau, next);
            steps++;
            if (state.Any(static v => !double.IsFinite(v)))
                return new(state, time, steps, worst, radius, $"The solution left double precision by t = {AdTracer.Number(time)}.");
        }
        return new(state, time, steps, worst, radius, null);
    }

    /// <summary>coefficients[k][i] is the coefficient of degree k of component i of y(time + τ).</summary>
    internal static double[][] Coefficients(IReadOnlyList<ExpressionNode> f, string[] names, double time, double[] state, int degree)
    {
        var tape = AdTracer.Trace(f, names, [time, .. state]);
        var m = state.Length;
        var jets = new double[m][];
        for (var i = 0; i < m; i++) { jets[i] = new double[degree + 1]; jets[i][0] = state[i]; }
        for (var k = 0; k < degree; k++)
        {
            var inputs = new double[m + 1][];
            inputs[0] = new double[k + 1];
            inputs[0][0] = time;
            if (k >= 1) inputs[0][1] = 1;
            for (var i = 0; i < m; i++) inputs[i + 1] = jets[i][..(k + 1)];
            var values = TaylorMode.Propagate(tape, inputs, k);
            for (var i = 0; i < m; i++) jets[i][k + 1] = values[i][k] / (k + 1);
        }
        var coefficients = new double[degree + 1][];
        for (var k = 0; k <= degree; k++) coefficients[k] = [.. Enumerable.Range(0, m).Select(i => jets[i][k])];
        return coefficients;
    }

    private static double StepSize(double[] size, int degree, double tolerance)
    {
        var h = double.PositiveInfinity;
        foreach (var k in new[] { degree - 1, degree })
            if (k >= 1 && size[k] > 0) h = Math.Min(h, Math.Pow(tolerance / size[k], 1.0 / k));
        return h;
    }

    /// <summary>The root-test estimate ‖c_k‖^(−1/k) from the last two coefficients.</summary>
    internal static double Radius(double[] size, int degree)
    {
        var r = double.PositiveInfinity;
        foreach (var k in new[] { degree - 1, degree })
            if (k >= 1 && size[k] > 0) r = Math.Min(r, Math.Pow(size[k], -1.0 / k));
        return r;
    }
}
