using System.Collections.Immutable;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.Optimization.Nonlinear;

namespace VoltaMathEngine.Optimization.Proximal;

/// <summary>A smooth convex function by its value and gradient, from an expression through automatic differentiation or from matrix data.</summary>
internal sealed record SmoothPart(int Dimension, Func<double[], double?> Value, Func<double[], double[]?> Gradient)
{
    /// <summary>f(x) = ½‖Ax − b‖², with ∇f(x) = Aᵀ(Ax − b); its gradient is Lipschitz with constant λmax(AᵀA).</summary>
    internal static SmoothPart LeastSquares(double[][] a, double[] b) => new(a[0].Length,
        x => { var r = Dense.Add(Dense.Times(a, x), b, -1); return 0.5 * Dense.Dot(r, r); },
        x => Dense.TransposeTimes(a, Dense.Add(Dense.Times(a, x), b, -1)));

    internal static SmoothPart From(AdObjective objective) => new(objective.Dimension, objective.Value, x => objective.Evaluate(x)?.Gradient);

    /// <summary>λmax(AᵀA), the smallest Lipschitz constant of the gradient of ½‖Ax − b‖².</summary>
    internal static double LeastSquaresLipschitz(double[][] a)
    {
        var n = a[0].Length;
        var gram = Dense.Zero(n, n);
        foreach (var row in a)
            for (var i = 0; i < n; i++)
                for (var j = 0; j < n; j++)
                    gram[i][j] += row[i] * row[j];
        return (Dense.SymmetricEigen(gram) ?? throw new ProxStop("the eigendecomposition did not converge")).Values[^1];
    }
}

internal enum ProxGradientMethod { Ista, Fista }

/// <summary>
/// Options of the proximal gradient methods. A fixed step t is used when it is given; otherwise the step starts at <see cref="InitialStep"/> and is found
/// by Beck and Teboulle's backtracking, halving t until f(x⁺) ≤ f(y) + ∇f(y)ᵀ(x⁺ − y) + ‖x⁺ − y‖²/(2t).
/// </summary>
internal sealed record ProxGradientOptions(double? Step = null, double InitialStep = 1, int MaxIterations = 20000, double Tolerance = 1e-9, ProxShape? Shape = null);

/// <summary>
/// The end of a run. Residual is the fixed-point residual ‖x − prox_{tg}(x − t∇f(x))‖∞/t at the last x, the size of the gradient mapping, which is 0
/// exactly at a minimizer of f + g. History holds F(x_k) = f(x_k) + g(x_k) for k = 0, 1, ...
/// </summary>
internal sealed record ProxGradientResult(NumericalStatus Status, double[] X, double Objective, double Residual, int Iterations, double Step, int Backtracks,
    ImmutableArray<double> History, string Detail);

/// <summary>
/// ISTA and FISTA for min f(x) + g(x), with f smooth and g from the proximal registry (Parikh and Boyd, Proximal Algorithms, §4.2 and §4.3). ISTA takes
/// x⁺ = prox_{tg}(x − t∇f(x)). FISTA takes the same step from the extrapolated point y = x_k + (k/(k + 3))(x_k − x_{k−1}), which is not a descent method.
/// The run stops when the fixed-point residual at the last x is at most the tolerance relative to 1 + ‖∇f(x)‖∞; it says nothing about how far x is from
/// a minimizer, and the answer is numerical.
/// </summary>
internal static class ProximalGradient
{
    internal static ProxGradientResult Minimize(SmoothPart f, ProxFunction g, double[] start, ProxGradientMethod method, ProxGradientOptions? options = null)
    {
        options ??= new();
        var shape = options.Shape ?? ProxShape.Vector(f.Dimension);
        var n = f.Dimension;
        if (start.Length != n || shape.Size != n) return Invalid(start, "the starting point, the variables and the shape must have the same size");
        if (options.Step is { } fixedStep && !(fixedStep > 0 && double.IsFinite(fixedStep))) return Invalid(start, "the step must be positive and finite");
        if (!(options.InitialStep > 0 && double.IsFinite(options.InitialStep))) return Invalid(start, "the initial step must be positive and finite");

        var t = options.Step ?? options.InitialStep;
        var x = (double[])start.Clone();
        var previous = (double[])x.Clone();
        var history = ImmutableArray.CreateBuilder<double>();
        var backtracks = 0;
        var objective = Objective(f, g, x, shape);
        if (objective is null) return new(NumericalStatus.NonFinite, x, double.NaN, double.NaN, 0, t, 0, [], "f could not be evaluated at the starting point");
        history.Add(objective.Value);

        for (var k = 0; k < options.MaxIterations; k++)
        {
            var y = method == ProxGradientMethod.Ista || k == 0 ? x : Dense.Add(x, Dense.Add(x, previous, -1), k / (k + 3.0));
            var fy = f.Value(y);
            var gy = f.Gradient(y);
            if (fy is null || gy is null || !double.IsFinite(fy.Value) || gy.Any(static v => !double.IsFinite(v)))
                return new(NumericalStatus.NonFinite, x, objective.Value, double.NaN, k, t, backtracks, history.ToImmutable(), "f or its gradient is not finite at the current point");
            double[] next;
            while (true)
            {
                next = ProximalRegistry.Prox(g, Dense.Add(y, gy, -t), t, shape);
                if (options.Step is not null) break;
                var d = Dense.Add(next, y, -1);
                var fNext = f.Value(next);
                if (fNext is { } value && double.IsFinite(value) && value <= fy.Value + Dense.Dot(gy, d) + Dense.Dot(d, d) / (2 * t) + 1e-12 * (1 + Math.Abs(fy.Value))) break;
                t /= 2;
                backtracks++;
                if (t < 1e-300) return new(NumericalStatus.Stagnated, x, objective.Value, double.NaN, k, t, backtracks, history.ToImmutable(), "backtracking drove the step below 1e-300");
            }
            previous = x;
            x = next;
            objective = Objective(f, g, x, shape);
            if (objective is null || !double.IsFinite(objective.Value))
                return new(NumericalStatus.Diverged, x, objective ?? double.NaN, double.NaN, k + 1, t, backtracks, history.ToImmutable(),
                    $"F = f + g is not finite after {k + 1} iterations; the step t = {TrustRegion.Format(t)} may be too large");
            history.Add(objective.Value);
            if (Dense.NormInf(Dense.Add(x, y, -1)) / t <= options.Tolerance * (1 + Dense.NormInf(gy)) && Residual(f, g, x, t, shape) is { } r && r.Value <= options.Tolerance * (1 + r.Scale))
                return new(NumericalStatus.Converged, x, objective.Value, r.Value, k + 1, t, backtracks, history.ToImmutable(),
                    $"the fixed-point residual is {TrustRegion.Format(r.Value)} after {k + 1} iterations");
        }
        var last = Residual(f, g, x, t, shape);
        return new(NumericalStatus.MaxIterations, x, objective.Value, last?.Value ?? double.NaN, options.MaxIterations, t, backtracks, history.ToImmutable(),
            $"the budget of {options.MaxIterations} iterations ran out with the fixed-point residual at {TrustRegion.Format(last?.Value ?? double.NaN)}");
    }

    /// <summary>‖x − prox_{tg}(x − t∇f(x))‖∞/t and ‖∇f(x)‖∞, the scale it is compared with.</summary>
    internal static (double Value, double Scale)? Residual(SmoothPart f, ProxFunction g, double[] x, double t, ProxShape shape)
    {
        var gradient = f.Gradient(x);
        if (gradient is null) return null;
        var next = ProximalRegistry.Prox(g, Dense.Add(x, gradient, -t), t, shape);
        return (Dense.NormInf(Dense.Add(x, next, -1)) / t, Dense.NormInf(gradient));
    }

    private static double? Objective(SmoothPart f, ProxFunction g, double[] x, ProxShape shape) => f.Value(x) is { } value ? value + ProximalRegistry.Value(g, x, shape) : null;

    private static ProxGradientResult Invalid(double[] start, string detail) => new(NumericalStatus.InvalidArgument, start, double.NaN, double.NaN, 0, double.NaN, 0, [], detail);
}
