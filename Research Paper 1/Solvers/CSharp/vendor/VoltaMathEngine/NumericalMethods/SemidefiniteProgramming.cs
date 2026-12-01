using System.Collections.Immutable;

namespace VoltaMathEngine.NumericalMethods;

/// <summary>One entry of a symmetric block-diagonal matrix. An off-diagonal entry stands for both (Row, Column) and (Column, Row).</summary>
public readonly record struct SdpEntry(int Block, int Row, int Column, double Value);

/// <summary>
/// A semidefinite program in linear-matrix-inequality form: maximize bᵀy over free y subject to F(y) = F₀ + Σ yᵢFᵢ ⪰ 0, where every matrix is symmetric and
/// block diagonal with the block sizes given. <see cref="Constant"/> is F₀, <see cref="Coefficients"/>[i] is Fᵢ and <see cref="Objective"/> is b.
/// </summary>
public sealed record SdpProblem(ImmutableArray<int> BlockSizes, ImmutableArray<SdpEntry> Constant, ImmutableArray<ImmutableArray<SdpEntry>> Coefficients, ImmutableArray<double> Objective)
{
    public int VariableCount => Coefficients.Length;
    public int Order => BlockSizes.Sum();
}

/// <summary>
/// The result of one run. <see cref="Y"/> is the last strictly feasible iterate (null when none was found), <see cref="Objective"/> is bᵀy there and
/// <see cref="UpperBound"/> is ⟨F₀, X⟩ for the dual estimate X = F(y)⁻¹/τ, which bounds the optimum from above up to <see cref="DualResidual"/>.
/// Only <see cref="NumericalStatus.Converged"/> means the gap and the centring tolerance were met; every other status reports why the run stopped.
/// </summary>
public sealed record SdpSolution(
    NumericalStatus Status,
    ImmutableArray<double>? Y,
    double Objective,
    double UpperBound,
    double Gap,
    double DualResidual,
    int NewtonSteps,
    string Method,
    string Diagnostic)
{
    public bool Converged => Status == NumericalStatus.Converged;
}

/// <summary>Limits for one run.</summary>
public readonly record struct SdpOptions(double RelativeGap, int MaximumNewtonSteps, int MaximumVariables, int MaximumOrder)
{
    public static SdpOptions Standard { get; } = new(1e-8, 600, 1500, 200);
}

/// <summary>
/// A small dense semidefinite-programming solver: a log-barrier path-following method on the linear-matrix-inequality form. Phase one maximizes s subject
/// to F(y) − sI ⪰ 0 and the box |yᵢ| ≤ <see cref="PhaseOneBox"/> from y = 0, and stops at the first iterate with s &gt; 0, so the second phase starts
/// strictly feasible. The box keeps phase one bounded when some direction leaves F(y) − sI unchanged. If phase one converges with s ≤ 0 while the box is
/// not binding, the concave maximum of s is global and the run reports <see cref="NumericalStatus.Infeasible"/>; if the box is binding a strictly
/// feasible point may lie outside it and the run reports <see cref="NumericalStatus.Stagnated"/> instead. Phase two minimizes −τ·bᵀy − log det F(y)
/// by damped Newton steps (a backtracking line search keeps F(y) positive definite) and raises τ geometrically. At a centred point the duality gap is
/// exactly n/τ, n the matrix order, so the run reports <see cref="NumericalStatus.Converged"/> only when the Newton decrement is small and n/τ meets the
/// relative tolerance. Iterates that grow without bound are reported as <see cref="NumericalStatus.Unbounded"/>, a singular Newton system as
/// <see cref="NumericalStatus.Singular"/>, and an exhausted step budget as <see cref="NumericalStatus.MaxIterations"/>. The output is a floating-point
/// estimate and proves nothing by itself.
/// </summary>
public static class SemidefiniteProgramming
{
    public const string Method = "log-barrier path following";
    private const double GrowthFactor = 8;
    private const double DivergenceBound = 1e12;
    public const double PhaseOneBox = 1e6;

    public static SdpSolution Maximize(SdpProblem problem, SdpOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(problem);
        var settings = options ?? SdpOptions.Standard;
        if (problem.BlockSizes.IsDefaultOrEmpty || problem.BlockSizes.Any(static s => s <= 0))
            return Fail(NumericalStatus.InvalidArgument, "every block needs a positive size");
        if (problem.Objective.Length != problem.VariableCount)
            return Fail(NumericalStatus.InvalidArgument, "the objective needs one coefficient per variable");
        if (problem.VariableCount == 0) return Fail(NumericalStatus.InvalidArgument, "the problem has no variables");
        if (problem.VariableCount > settings.MaximumVariables || problem.Order > settings.MaximumOrder)
            return Fail(NumericalStatus.Unsupported,
                $"the problem has {problem.VariableCount} variables and matrix order {problem.Order}; the limits are {settings.MaximumVariables} and {settings.MaximumOrder}");
        foreach (var entry in problem.Constant.Concat(problem.Coefficients.SelectMany(static c => c)))
        {
            if (entry.Block < 0 || entry.Block >= problem.BlockSizes.Length) return Fail(NumericalStatus.InvalidArgument, "an entry names a block that does not exist");
            var size = problem.BlockSizes[entry.Block];
            if (entry.Row < 0 || entry.Column < 0 || entry.Row >= size || entry.Column >= size) return Fail(NumericalStatus.InvalidArgument, "an entry lies outside its block");
            if (!double.IsFinite(entry.Value)) return Fail(NumericalStatus.NonFinite, "an entry is not finite");
        }
        if (problem.Objective.Any(static b => !double.IsFinite(b))) return Fail(NumericalStatus.NonFinite, "an objective coefficient is not finite");

        var lmi = new Lmi(problem);
        var steps = 0;

        // Phase one: an extra variable s with coefficient −I, maximized until it turns positive.
        var start = new double[problem.VariableCount];
        if (!lmi.IsPositiveDefinite(start, 0))
        {
            var minimum = lmi.SmallestEigenvalue(start);
            var augmented = new double[problem.VariableCount + 1];
            augmented[^1] = minimum - 1;
            var phaseOne = lmi.Run(augmented, withShift: true, settings, ref steps, stopWhenShiftPositive: true);
            if (phaseOne.Point is null)
                return new(phaseOne.Status, null, double.NaN, double.NaN, double.NaN, double.NaN, steps, Method, "phase one: " + phaseOne.Diagnostic);
            if (phaseOne.Point[^1] <= 0)
            {
                var binding = phaseOne.Point[..^1].Any(static v => Math.Abs(v) > PhaseOneBox / 2);
                var (status, reason) = (phaseOne.Status, binding) switch
                {
                    (NumericalStatus.Converged, false) => (NumericalStatus.Infeasible,
                        $"phase one converged with the largest feasible shift {phaseOne.Point[^1]:G6} ≤ 0, so no strictly feasible point exists"),
                    (NumericalStatus.Converged, true) => (NumericalStatus.Stagnated,
                        $"no strictly feasible point has |yᵢ| ≤ {PhaseOneBox:G0}; one may exist farther out"),
                    _ => (phaseOne.Status, "phase one stopped before finding a strictly feasible point: " + phaseOne.Diagnostic),
                };
                return new(status, null, double.NaN, double.NaN, double.NaN, double.NaN, steps, Method, reason);
            }
            start = phaseOne.Point[..^1];
        }

        var phaseTwo = lmi.Run(start, withShift: false, settings, ref steps, stopWhenShiftPositive: false);
        if (phaseTwo.Point is null)
            return new(phaseTwo.Status, null, double.NaN, double.NaN, double.NaN, double.NaN, steps, Method, phaseTwo.Diagnostic);
        var y = phaseTwo.Point;
        var objective = Dot(problem.Objective, y);
        return new(phaseTwo.Status, [.. y], objective, phaseTwo.UpperBound, phaseTwo.Gap, phaseTwo.Residual, steps, Method, phaseTwo.Diagnostic);
    }

    private static SdpSolution Fail(NumericalStatus status, string diagnostic) => new(status, null, double.NaN, double.NaN, double.NaN, double.NaN, 0, Method, diagnostic);

    private static double Dot(IReadOnlyList<double> a, IReadOnlyList<double> b)
    {
        var sum = 0.0;
        for (var i = 0; i < a.Count; i++) sum += a[i] * b[i];
        return sum;
    }

    private sealed record PhaseResult(NumericalStatus Status, double[]? Point, double UpperBound, double Gap, double Residual, string Diagnostic);

    /// <summary>The matrix data split per block, with each coefficient matrix stored as a list of full (both triangles) entries.</summary>
    private sealed class Lmi
    {
        private readonly int[] _sizes;
        private readonly int _order;
        private readonly int _variables;
        private readonly double[] _objective;
        private readonly List<(int Row, int Column, double Value)>[] _constant;
        // _terms[block] lists (variable, row, column, value) with both triangles expanded.
        private readonly List<(int Variable, int Row, int Column, double Value)>[] _terms;
        private readonly int[][] _variablesInBlock;

        internal Lmi(SdpProblem problem)
        {
            _sizes = [.. problem.BlockSizes];
            _order = problem.Order;
            _variables = problem.VariableCount;
            _objective = [.. problem.Objective];
            _constant = [.. _sizes.Select(static _ => new List<(int, int, double)>())];
            _terms = [.. _sizes.Select(static _ => new List<(int, int, int, double)>())];
            foreach (var e in problem.Constant) Expand(e, (r, c, v) => _constant[e.Block].Add((r, c, v)));
            for (var i = 0; i < problem.Coefficients.Length; i++)
            {
                var variable = i;
                foreach (var e in problem.Coefficients[i]) Expand(e, (r, c, v) => _terms[e.Block].Add((variable, r, c, v)));
            }
            _variablesInBlock = [.. _terms.Select(static t => t.Select(static x => x.Variable).Distinct().Order().ToArray())];
        }

        private static void Expand(SdpEntry entry, Action<int, int, double> add)
        {
            if (entry.Value == 0) return;
            add(entry.Row, entry.Column, entry.Value);
            if (entry.Row != entry.Column) add(entry.Column, entry.Row, entry.Value);
        }

        /// <summary>F(y) − shift·I for each block, where shift is the last coordinate of y when <paramref name="withShift"/> holds.</summary>
        private double[][,] Evaluate(double[] y, bool withShift)
        {
            var blocks = new double[_sizes.Length][,];
            var shift = withShift ? y[_variables] : 0;
            for (var b = 0; b < _sizes.Length; b++)
            {
                var m = new double[_sizes[b], _sizes[b]];
                foreach (var (r, c, v) in _constant[b]) m[r, c] += v;
                foreach (var (i, r, c, v) in _terms[b]) m[r, c] += v * y[i];
                if (withShift) for (var k = 0; k < _sizes[b]; k++) m[k, k] -= shift;
                blocks[b] = m;
            }
            return blocks;
        }

        internal bool IsPositiveDefinite(double[] y, double shift)
        {
            var blocks = Evaluate(y, false);
            foreach (var m in blocks)
            {
                for (var k = 0; k < m.GetLength(0); k++) m[k, k] -= shift;
                if (Dense.Cholesky(m) is null) return false;
            }
            return true;
        }

        internal double SmallestEigenvalue(double[] y)
        {
            var smallest = double.PositiveInfinity;
            foreach (var m in Evaluate(y, false)) smallest = Math.Min(smallest, Dense.SmallestEigenvalue(m));
            return smallest;
        }

        /// <summary>Barrier value −τ·cᵀy − log det F, the Cholesky factors of each block, or null when F is not positive definite.</summary>
        private (double Value, double[][,] Factors)? Barrier(double[] y, bool withShift, double tau, double[] cost)
        {
            var blocks = Evaluate(y, withShift);
            var factors = new double[blocks.Length][,];
            var logDet = 0.0;
            for (var b = 0; b < blocks.Length; b++)
            {
                if (Dense.Cholesky(blocks[b]) is not { } l) return null;
                factors[b] = l;
                for (var k = 0; k < _sizes[b]; k++) logDet += 2 * Math.Log(l[k, k]);
            }
            if (withShift)
                for (var i = 0; i < _variables; i++)
                {
                    if (!(Math.Abs(y[i]) < PhaseOneBox)) return null;
                    logDet += Math.Log(PhaseOneBox - y[i]) + Math.Log(PhaseOneBox + y[i]);
                }
            if (!double.IsFinite(logDet)) return null;
            return (-tau * Dot(cost, y) - logDet, factors);
        }

        internal PhaseResult Run(double[] start, bool withShift, SdpOptions options, ref int steps, bool stopWhenShiftPositive)
        {
            var dimension = withShift ? _variables + 1 : _variables;
            var barrierParameter = withShift ? _order + 2.0 * _variables : _order;
            var cost = new double[dimension];
            if (withShift) cost[^1] = 1;
            else Array.Copy(_objective, cost, _variables);

            var y = (double[])start.Clone();
            var current = Barrier(y, withShift, 0, cost);
            if (current is null) return new(NumericalStatus.InvalidArgument, null, double.NaN, double.NaN, double.NaN, "the starting point is not strictly feasible");

            // τ starts where the objective and barrier gradients have comparable size.
            var costNorm = Math.Sqrt(Dot(cost, cost));
            var tau = costNorm == 0 ? 1 : Math.Max(1e-6, 1.0 / costNorm);
            var lastDecrement = double.NaN;
            var residual = double.NaN;
            while (true)
            {
                // Centre for the current τ.
                var centred = false;
                for (var inner = 0; inner < 80; inner++)
                {
                    if (steps >= options.MaximumNewtonSteps)
                        return new(NumericalStatus.MaxIterations, y, double.NaN, barrierParameter / tau, residual, $"the budget of {options.MaximumNewtonSteps} Newton steps ran out");
                    steps++;
                    current = Barrier(y, withShift, tau, cost);
                    if (current is null) return new(NumericalStatus.NonFinite, y, double.NaN, double.NaN, residual, "the iterate left the feasible region");
                    var inverses = current.Value.Factors.Select(Dense.InverseFromCholesky).ToArray();
                    var (gradient, hessian) = Derivatives(inverses, y, withShift, tau, cost, dimension);
                    var gradientNorm = Math.Sqrt(Dot(gradient, gradient));
                    residual = gradientNorm / tau;
                    var direction = Dense.SolvePositiveDefinite(hessian, gradient.Select(static g => -g).ToArray());
                    if (direction is null) return new(NumericalStatus.Singular, y, double.NaN, double.NaN, residual, "the Newton system is singular; the constraint matrices may be linearly dependent");
                    var decrement = -Dot(gradient, direction);
                    lastDecrement = decrement;
                    if (decrement < 1e-10) { centred = true; break; }

                    var step = 1.0;
                    var accepted = false;
                    for (var trial = 0; trial < 60; trial++)
                    {
                        var candidate = new double[dimension];
                        for (var i = 0; i < dimension; i++) candidate[i] = y[i] + step * direction[i];
                        var value = Barrier(candidate, withShift, tau, cost);
                        if (value is not null && value.Value.Value <= current.Value.Value - 0.25 * step * decrement)
                        {
                            y = candidate;
                            accepted = true;
                            break;
                        }
                        step *= 0.5;
                    }
                    if (!accepted) { centred = decrement < 1e-6; break; }
                    if (y.Any(static v => !double.IsFinite(v)) || y.Any(static v => Math.Abs(v) > DivergenceBound))
                        return new(NumericalStatus.Unbounded, null, double.NaN, double.NaN, residual,
                            $"the iterates exceeded {DivergenceBound:G0} in magnitude, so the objective appears unbounded on the feasible set");
                    if (stopWhenShiftPositive && y[^1] > 0 && IsPositiveDefinite(y[..^1], 0))
                        return new(NumericalStatus.Converged, y, double.NaN, double.NaN, residual, "found a strictly feasible point");
                }

                var gap = barrierParameter / tau;
                var objective = Dot(cost, y);
                if (centred && gap <= options.RelativeGap * Math.Max(1, Math.Abs(objective)))
                {
                    var upper = objective + gap;
                    return new(NumericalStatus.Converged, y, upper, gap, residual, $"centred with duality gap {gap:G3} after {steps} Newton steps");
                }
                if (!centred && lastDecrement > 1e-6)
                    return new(NumericalStatus.Stagnated, y, double.NaN, gap, residual, $"the line search failed with Newton decrement {lastDecrement:G3}");
                if (gap < 1e-14 * Math.Max(1, Math.Abs(objective)))
                    return new(NumericalStatus.Stagnated, y, double.NaN, gap, residual, "the barrier weight reached the limit of double precision without meeting the tolerance");
                tau *= GrowthFactor;
            }
        }

        /// <summary>Gradient and Hessian of −τ·cᵀy − log det F(y) from the block inverses: gᵢ = −τcᵢ − tr(F⁻¹Fᵢ), Hᵢⱼ = tr(F⁻¹FᵢF⁻¹Fⱼ).</summary>
        private (double[] Gradient, double[,] Hessian) Derivatives(double[][,] inverses, double[] y, bool withShift, double tau, double[] cost, int dimension)
        {
            var gradient = new double[dimension];
            for (var i = 0; i < dimension; i++) gradient[i] = -tau * cost[i];
            var hessian = new double[dimension, dimension];
            for (var b = 0; b < _sizes.Length; b++)
            {
                var inv = inverses[b];
                var n = _sizes[b];
                var byVariable = new Dictionary<int, List<(int Row, int Column, double Value)>>();
                foreach (var (i, r, c, v) in _terms[b])
                {
                    if (!byVariable.TryGetValue(i, out var list)) byVariable[i] = list = [];
                    list.Add((r, c, v));
                }
                if (withShift)
                {
                    var identity = new List<(int, int, double)>();
                    for (var k = 0; k < n; k++) identity.Add((k, k, -1.0));
                    byVariable[_variables] = identity;
                }
                var keys = byVariable.Keys.Order().ToArray();
                // W_j = F⁻¹FⱼF⁻¹ for each variable j present in the block.
                var w = new Dictionary<int, double[,]>();
                foreach (var j in keys)
                {
                    var wj = new double[n, n];
                    foreach (var (c, d, v) in byVariable[j])
                        for (var p = 0; p < n; p++)
                        {
                            var left = v * inv[p, c];
                            if (left == 0) continue;
                            for (var q = 0; q < n; q++) wj[p, q] += left * inv[d, q];
                        }
                    w[j] = wj;
                }
                foreach (var i in keys)
                {
                    var trace = 0.0;
                    foreach (var (r, c, v) in byVariable[i]) trace += v * inv[c, r];
                    gradient[i] -= trace;
                    foreach (var j in keys)
                    {
                        if (j < i) continue;
                        var wj = w[j];
                        var sum = 0.0;
                        foreach (var (r, c, v) in byVariable[i]) sum += v * wj[c, r];
                        hessian[i, j] += sum;
                        if (i != j) hessian[j, i] += sum;
                    }
                }
            }
            if (withShift)
                for (var i = 0; i < _variables; i++)
                {
                    var (upper, lower) = (PhaseOneBox - y[i], PhaseOneBox + y[i]);
                    gradient[i] += 1 / upper - 1 / lower;
                    hessian[i, i] += 1 / (upper * upper) + 1 / (lower * lower);
                }
            return (gradient, hessian);
        }
    }

    /// <summary>Small dense kernels on double[,] used inside the iteration.</summary>
    private static class Dense
    {
        /// <summary>The lower Cholesky factor, or null when the matrix is not positive definite.</summary>
        internal static double[,]? Cholesky(double[,] a)
        {
            var n = a.GetLength(0);
            var l = new double[n, n];
            for (var j = 0; j < n; j++)
            {
                var d = a[j, j];
                for (var k = 0; k < j; k++) d -= l[j, k] * l[j, k];
                if (!(d > 0) || !double.IsFinite(d)) return null;
                var root = Math.Sqrt(d);
                l[j, j] = root;
                for (var i = j + 1; i < n; i++)
                {
                    var s = a[i, j];
                    for (var k = 0; k < j; k++) s -= l[i, k] * l[j, k];
                    l[i, j] = s / root;
                }
            }
            return l;
        }

        internal static double[,] InverseFromCholesky(double[,] l)
        {
            var n = l.GetLength(0);
            // L⁻¹ by forward substitution, then A⁻¹ = L⁻ᵀL⁻¹.
            var li = new double[n, n];
            for (var c = 0; c < n; c++)
            {
                li[c, c] = 1 / l[c, c];
                for (var r = c + 1; r < n; r++)
                {
                    var s = 0.0;
                    for (var k = c; k < r; k++) s -= l[r, k] * li[k, c];
                    li[r, c] = s / l[r, r];
                }
            }
            var inv = new double[n, n];
            for (var i = 0; i < n; i++)
                for (var j = 0; j <= i; j++)
                {
                    var s = 0.0;
                    for (var k = i; k < n; k++) s += li[k, i] * li[k, j];
                    inv[i, j] = s;
                    inv[j, i] = s;
                }
            return inv;
        }

        internal static double[]? SolvePositiveDefinite(double[,] a, double[] b)
        {
            var n = b.Length;
            var scale = 0.0;
            for (var i = 0; i < n; i++) scale = Math.Max(scale, Math.Abs(a[i, i]));
            var l = Cholesky(a);
            if (l is null)
            {
                // A Hessian that is singular only to rounding is regularized once; a genuinely singular one still fails.
                var shifted = (double[,])a.Clone();
                for (var i = 0; i < n; i++) shifted[i, i] += 1e-12 * Math.Max(scale, 1e-300);
                l = Cholesky(shifted);
                if (l is null) return null;
            }
            var z = new double[n];
            for (var i = 0; i < n; i++)
            {
                var s = b[i];
                for (var k = 0; k < i; k++) s -= l[i, k] * z[k];
                z[i] = s / l[i, i];
            }
            var x = new double[n];
            for (var i = n - 1; i >= 0; i--)
            {
                var s = z[i];
                for (var k = i + 1; k < n; k++) s -= l[k, i] * x[k];
                x[i] = s / l[i, i];
            }
            return x.All(double.IsFinite) ? x : null;
        }

        internal static double SmallestEigenvalue(double[,] a)
        {
            var n = a.GetLength(0);
            if (n == 1) return a[0, 0];
            var data = new double[n * n];
            for (var i = 0; i < n; i++) for (var j = 0; j < n; j++) data[i * n + j] = 0.5 * (a[i, j] + a[j, i]);
            var eigen = LinearAlgebra.DenseSpectral.SymmetricEigenSystem(new LinearAlgebra.DenseMatrix(n, n, data));
            if (eigen.IsOk && eigen.Value is { } system) return system.Values.Min();
            // Gershgorin's bound is a valid lower bound when the eigen solver declines.
            var bound = double.PositiveInfinity;
            for (var i = 0; i < n; i++)
            {
                var radius = 0.0;
                for (var j = 0; j < n; j++) if (j != i) radius += Math.Abs(data[i * n + j]);
                bound = Math.Min(bound, data[i * n + i] - radius);
            }
            return bound;
        }
    }
}
