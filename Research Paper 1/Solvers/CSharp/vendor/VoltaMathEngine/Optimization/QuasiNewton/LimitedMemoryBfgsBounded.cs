namespace VoltaMathEngine.Optimization.QuasiNewton;

/// <summary>
/// L-BFGS-B: limited-memory BFGS on a box ℓ ≤ x ≤ u (Byrd, Lu, Nocedal and Zhu 1995, with the subspace step of Morales and Nocedal 2011).
/// The Hessian model is the compact form B = θI − W M Wᵀ built from the last m admitted pairs, W = [Y  θS], θ = yᵀy/sᵀy of the newest pair (θ = 1
/// with no pairs). Each iteration:
/// 1. the generalized Cauchy point: the first local minimizer of the model along the projected-gradient path P(x − t∇f), t ≥ 0, found by walking the
///    breakpoints where coordinates reach their bounds in order;
/// 2. the subspace step: the model is minimized over the variables that are free at the Cauchy point with the others fixed there (the direct primal
///    method, using the Sherman–Morrison–Woodbury form of the reduced inverse); the result is projected into the box, and if that does not give a
///    descent direction the unprojected step is shortened until it is feasible instead;
/// 3. a strong Wolfe search along d = x̄ − x, capped at the largest feasible step, so every iterate stays in the box.
/// Termination, after each accepted step and in this order: ‖P(x − ∇f) − x‖∞ ≤ τ_g (the only exit that claims first-order stationarity on the box),
/// then the relative decrease over the window, then the step size, with the same limits and failures as the unconstrained driver.
/// </summary>
internal static partial class LimitedMemoryBfgs
{
    internal static QuasiNewtonResult MinimizeBounded(Func<double[], ObjectiveValue?>? objective, double[] start, QuasiNewtonOptions options)
    {
        const string method = BoundedName;
        if (objective is null) return QuasiNewtonResult.Refusal(method, QuasiNewtonCodes.GradientRequired, "the method needs the gradient of the objective, and none was supplied; it does not fall back to finite differences", options);
        if (options.Problem() is { } problem) return QuasiNewtonResult.Refusal(method, QuasiNewtonCodes.InvalidOption, problem, options);
        if (StartProblem(start) is { } bad) return QuasiNewtonResult.Refusal(method, QuasiNewtonCodes.InvalidStart, bad, options);
        var n = start.Length;
        var lower = options.Lower ?? Enumerable.Repeat(double.NegativeInfinity, n).ToArray();
        var upper = options.Upper ?? Enumerable.Repeat(double.PositiveInfinity, n).ToArray();
        if (BoundsProblem(lower, upper, n) is { } boundsProblem) return QuasiNewtonResult.Refusal(method, QuasiNewtonCodes.InfeasibleBounds, boundsProblem, options);

        var evaluations = 0;
        // Trial points are clamped into the box in place, so rounding in x + αd never evaluates outside it and the search records the point evaluated.
        ObjectiveValue? Eval(double[] point)
        {
            for (var i = 0; i < n; i++) point[i] = Math.Min(Math.Max(point[i], lower[i]), upper[i]);
            evaluations++;
            var value = objective(point);
            return value is { } v && double.IsFinite(v.F) && v.G.Length == n && v.G.All(double.IsFinite) ? v : null;
        }

        var notes = new List<string>();
        var trace = new List<QuasiNewtonIteration>();
        var x = Project(start, lower, upper);
        notes.Add(!x.SequenceEqual(start)
            ? $"The start {Point(start)} lies outside the box and was projected to {Point(x)}."
            : $"The start {Point(start)} lies in the box.");
        var history = new CurvatureHistory(n, options.Memory, options.CurvatureEpsilon);
        if (Eval(x) is not { } v0)
            return Finish(method, StopReason.NonFinite, x, double.NaN, [], 0, evaluations, history, 0, options, trace, notes, "the objective or its gradient is not finite at the projected start");
        var f = v0.F;
        var g = v0.G;
        var restarts = 0;
        var values = new List<double> { f };
        var pg = ProjectedGradientNorm(x, g, lower, upper);
        if (options.RecordIterates) trace.Add(new(0, f, pg, 0, (double[])x.Clone()));
        if (pg <= options.GradientTolerance)
            return Finish(method, StopReason.ProjectedGradientNorm, x, f, g, 0, evaluations, history, restarts, options, trace, notes, "the projected-gradient norm at the start is already below the tolerance", pg);

        for (var k = 1; ; k++)
        {
            if (k > options.MaximumIterations)
                return Finish(method, StopReason.IterationLimit, x, f, g, k - 1, evaluations, history, restarts, options, trace, notes, $"the iteration limit of {options.MaximumIterations} was reached before the projected-gradient norm met the tolerance", pg);
            if (evaluations >= options.MaximumEvaluations)
                return Finish(method, StopReason.EvaluationLimit, x, f, g, k - 1, evaluations, history, restarts, options, trace, notes, $"the evaluation limit of {options.MaximumEvaluations} was reached before the projected-gradient norm met the tolerance", pg);

            var steepest = history.Count == 0;
            var d = BoundedDirection(x, g, lower, upper, history);
            if (!(LimitedMemoryDirection.Dot(g, d) < 0) && !steepest)
            {
                notes.Add($"At iteration {k} the model step was not a descent direction, so the memory was cleared and the projected steepest-descent step used.");
                history.Clear();
                steepest = true;
                d = BoundedDirection(x, g, lower, upper, history);
            }
            if (!(LimitedMemoryDirection.Dot(g, d) < 0))
                return Finish(method, StopReason.LineSearchFailure, x, f, g, k - 1, evaluations, history, restarts, options, trace, notes, $"no feasible descent direction was found at iteration {k} although the projected-gradient norm {Format(pg)} has not met the tolerance", pg);
            var search = Search(d);
            if (!search.Found && search.Failure == WolfeFailure.Budget)
                return Finish(method, StopReason.EvaluationLimit, x, f, g, k - 1, evaluations, history, restarts, options, trace, notes, $"the evaluation limit of {options.MaximumEvaluations} was reached during a line search", pg);
            if (!search.Found)
            {
                if (steepest)
                    return Finish(method, StopReason.LineSearchFailure, x, f, g, k - 1, evaluations, history, restarts, options, trace, notes, $"the Wolfe search along the projected steepest-descent step failed at iteration {k}: {search.Detail}", pg);
                restarts++;
                notes.Add($"At iteration {k} the Wolfe search failed ({search.Detail}); the memory was cleared and the search restarted once along the projected steepest-descent step.");
                history.Clear();
                search = Search(BoundedDirection(x, g, lower, upper, history));
                if (!search.Found && search.Failure == WolfeFailure.Budget)
                    return Finish(method, StopReason.EvaluationLimit, x, f, g, k - 1, evaluations, history, restarts, options, trace, notes, $"the evaluation limit of {options.MaximumEvaluations} was reached during a line search", pg);
                if (!search.Found)
                    return Finish(method, StopReason.LineSearchFailure, x, f, g, k - 1, evaluations, history, restarts, options, trace, notes, $"the Wolfe search failed at iteration {k}, and so did the restart along the projected steepest-descent step: {search.Detail}", pg);
            }

            var s = new double[n];
            var y = new double[n];
            for (var i = 0; i < n; i++) { s[i] = search.X[i] - x[i]; y[i] = search.G[i] - g[i]; }
            history.Update(s, y);
            x = search.X;
            f = search.F;
            g = search.G;
            values.Add(f);
            pg = ProjectedGradientNorm(x, g, lower, upper);
            trace.Add(new(k, f, pg, search.Alpha, options.RecordIterates ? (double[])x.Clone() : null));

            if (pg <= options.GradientTolerance)
                return Finish(method, StopReason.ProjectedGradientNorm, x, f, g, k, evaluations, history, restarts, options, trace, notes, "the projected-gradient norm is below the tolerance", pg);
            if (values.Count > options.DecreaseWindow)
            {
                var old = values[^(options.DecreaseWindow + 1)];
                var scale = Math.Max(Math.Abs(old), Math.Abs(f));
                var decrease = old - f;
                if (decrease <= options.DecreaseTolerance * scale)
                    return Finish(method, StopReason.RelativeDecrease, x, f, g, k, evaluations, history, restarts, options, trace, notes,
                        $"f decreased by {Format(decrease)} over the last {options.DecreaseWindow} steps, relative {Format(scale > 0 ? decrease / scale : 0)}, at most τ_f; the projected-gradient norm {Format(pg)} has not met the tolerance", pg);
            }
            if (InfinityNorm(s) <= options.StepTolerance * InfinityNorm(x))
                return Finish(method, StopReason.SmallStep, x, f, g, k, evaluations, history, restarts, options, trace, notes,
                    $"the step {Format(InfinityNorm(s))} is at most τ_x relative to the point; the projected-gradient norm {Format(pg)} has not met the tolerance", pg);
        }

        WolfeOutcome Search(double[] direction)
        {
            var remaining = options.MaximumEvaluations - evaluations;
            return WolfeLineSearch.Search(Eval, x, f, g, direction, options.C1, options.C2, options.LineSearchEvaluations, remaining, MaximumFeasibleStep(x, direction, lower, upper));
        }
    }

    /// <summary>The largest α with ℓ ≤ x + αd ≤ u (+∞ when no coordinate of d points at a finite bound).</summary>
    internal static double MaximumFeasibleStep(double[] x, double[] d, double[] lower, double[] upper)
    {
        var step = double.PositiveInfinity;
        for (var i = 0; i < x.Length; i++)
        {
            if (d[i] > 0 && double.IsFinite(upper[i])) step = Math.Min(step, (upper[i] - x[i]) / d[i]);
            else if (d[i] < 0 && double.IsFinite(lower[i])) step = Math.Min(step, (lower[i] - x[i]) / d[i]);
        }
        return Math.Max(step, 0);
    }

    /// <summary>The search direction x̄ − x: the generalized Cauchy point, then the subspace step over the variables free there.</summary>
    internal static double[] BoundedDirection(double[] x, double[] g, double[] lower, double[] upper, CurvatureHistory history)
    {
        var n = x.Length;
        var model = CompactModel.From(history, n);
        var (cauchy, c) = CauchyPoint(x, g, lower, upper, model);
        var target = SubspaceStep(x, g, lower, upper, model, cauchy, c);
        var d = new double[n];
        for (var i = 0; i < n; i++) d[i] = target[i] - x[i];
        return d;
    }

    /// <summary>
    /// The generalized Cauchy point x^c and c = Wᵀ(x^c − x) (Byrd et al. 1995, algorithm CP). Along x(t) = P(x − tg) the model is piecewise quadratic
    /// with pieces ending where a coordinate reaches its bound, at tᵢ = (xᵢ − uᵢ)/gᵢ for gᵢ &lt; 0 and (xᵢ − ℓᵢ)/gᵢ for gᵢ &gt; 0. The breakpoints are
    /// visited in increasing order, the slope f′ and curvature f″ of the current piece updated in O(m) each, and the walk stops in the first piece whose
    /// quadratic has its minimizer inside it.
    /// </summary>
    internal static (double[] Point, double[] C) CauchyPoint(double[] x, double[] g, double[] lower, double[] upper, CompactModel model)
    {
        var n = x.Length;
        var size = model.Size;
        var theta = model.Theta;
        var t = new double[n];
        var d = new double[n];
        var breakpoints = new List<(double T, int Index)>();
        for (var i = 0; i < n; i++)
        {
            t[i] = g[i] < 0 ? (x[i] - upper[i]) / g[i] : g[i] > 0 ? (x[i] - lower[i]) / g[i] : double.PositiveInfinity;
            d[i] = t[i] == 0 ? 0 : -g[i];
            if (t[i] > 0 && double.IsFinite(t[i])) breakpoints.Add((t[i], i));
        }
        breakpoints.Sort(static (a, b) => a.T != b.T ? a.T.CompareTo(b.T) : a.Index.CompareTo(b.Index));
        var point = (double[])x.Clone();
        var p = model.TransposeTimes(d);
        var c = new double[size];
        var slope = -LimitedMemoryDirection.Dot(d, d);
        if (!(slope < 0)) return (point, c);
        var curvature = -theta * slope - LimitedMemoryDirection.Dot(p, model.MiddleTimes(p));
        var curvatureFloor = 2.220446049250313e-16 * curvature;
        curvature = Math.Max(curvature, curvatureFloor);
        var minimizer = -slope / curvature;
        var tOld = 0.0;
        var next = 0;
        while (next < breakpoints.Count)
        {
            var (tb, b) = breakpoints[next];
            var dt = tb - tOld;
            if (minimizer < dt) break;
            next++;
            point[b] = d[b] > 0 ? upper[b] : lower[b];
            var zb = point[b] - x[b];
            var gb = g[b];
            for (var j = 0; j < size; j++) c[j] += dt * p[j];
            var wb = model.Row(b);
            var mc = model.MiddleTimes(c);
            var mp = model.MiddleTimes(p);
            var mw = model.MiddleTimes(wb);
            slope += dt * curvature + gb * gb + theta * gb * zb - gb * LimitedMemoryDirection.Dot(wb, mc);
            curvature += -theta * gb * gb - 2 * gb * LimitedMemoryDirection.Dot(wb, mp) - gb * gb * LimitedMemoryDirection.Dot(wb, mw);
            curvature = Math.Max(curvature, curvatureFloor);
            for (var j = 0; j < size; j++) p[j] += gb * wb[j];
            d[b] = 0;
            tOld = tb;
            if (!(slope < 0)) { minimizer = 0; break; }
            minimizer = -slope / curvature;
        }
        // Infinite breakpoints never stop the walk: those coordinates move with the last piece.
        minimizer = Math.Max(minimizer, 0);
        var tEnd = tOld + minimizer;
        for (var i = 0; i < n; i++)
            if (d[i] != 0) point[i] = Math.Min(Math.Max(x[i] + tEnd * d[i], lower[i]), upper[i]);
        for (var j = 0; j < size; j++) c[j] += minimizer * p[j];
        return (point, c);
    }

    /// <summary>
    /// The subspace step from the Cauchy point (Byrd et al. 1995 §5.1, direct primal method; Morales and Nocedal 2011 for the projection). With Z the
    /// variables strictly inside their bounds at x^c, the reduced model gradient is r = Zᵀ(g + θ(x^c − x) − W M c), and the reduced Newton step is
    /// −B̂⁻¹r with B̂⁻¹ = I/θ + ZᵀW (I − M WᵀZZᵀW/θ)⁻¹ M WᵀZ / θ². The step is projected into the box when that keeps a descent direction from x, and
    /// otherwise shortened to the largest feasible fraction.
    /// </summary>
    internal static double[] SubspaceStep(double[] x, double[] g, double[] lower, double[] upper, CompactModel model, double[] cauchy, double[] c)
    {
        var n = x.Length;
        var theta = model.Theta;
        var size = model.Size;
        var free = new List<int>();
        for (var i = 0; i < n; i++) if (cauchy[i] > lower[i] && cauchy[i] < upper[i]) free.Add(i);
        if (free.Count == 0) return cauchy;
        var mc = model.MiddleTimes(c);
        var r = new double[free.Count];
        for (var k = 0; k < free.Count; k++)
        {
            var i = free[k];
            r[k] = g[i] + theta * (cauchy[i] - x[i]) - LimitedMemoryDirection.Dot(model.Row(i), mc);
        }
        var du = new double[free.Count];
        if (size == 0)
        {
            for (var k = 0; k < free.Count; k++) du[k] = -r[k] / theta;
        }
        else
        {
            // v = M WzᵀR, N = I − M WzᵀWz / θ, v ← N⁻¹v, d = −r/θ − Wz v / θ².
            var wtr = new double[size];
            var wtw = new double[size, size];
            for (var k = 0; k < free.Count; k++)
            {
                var row = model.Row(free[k]);
                for (var a = 0; a < size; a++)
                {
                    wtr[a] += row[a] * r[k];
                    for (var b = 0; b < size; b++) wtw[a, b] += row[a] * row[b];
                }
            }
            var v = model.MiddleTimes(wtr);
            var nMatrix = new double[size, size];
            for (var b = 0; b < size; b++)
            {
                var column = new double[size];
                for (var a = 0; a < size; a++) column[a] = wtw[a, b];
                var mColumn = model.MiddleTimes(column);
                for (var a = 0; a < size; a++) nMatrix[a, b] = (a == b ? 1 : 0) - mColumn[a] / theta;
            }
            var solved = DenseSolve(nMatrix, v);
            if (solved is null) return cauchy;
            for (var k = 0; k < free.Count; k++) du[k] = -r[k] / theta - LimitedMemoryDirection.Dot(model.Row(free[k]), solved) / (theta * theta);
        }
        if (du.Any(static t => !double.IsFinite(t))) return cauchy;

        var projected = (double[])cauchy.Clone();
        for (var k = 0; k < free.Count; k++) { var i = free[k]; projected[i] = Math.Min(Math.Max(cauchy[i] + du[k], lower[i]), upper[i]); }
        var slope = 0.0;
        for (var i = 0; i < n; i++) slope += g[i] * (projected[i] - x[i]);
        if (slope < 0) return projected;
        var fraction = 1.0;
        for (var k = 0; k < free.Count; k++)
        {
            var i = free[k];
            if (du[k] > 0 && double.IsFinite(upper[i])) fraction = Math.Min(fraction, (upper[i] - cauchy[i]) / du[k]);
            else if (du[k] < 0 && double.IsFinite(lower[i])) fraction = Math.Min(fraction, (lower[i] - cauchy[i]) / du[k]);
        }
        var truncated = (double[])cauchy.Clone();
        for (var k = 0; k < free.Count; k++) { var i = free[k]; truncated[i] = Math.Min(Math.Max(cauchy[i] + fraction * du[k], lower[i]), upper[i]); }
        return truncated;
    }

    /// <summary>Solves A z = b by Gaussian elimination with partial pivoting; null when A is singular to working precision.</summary>
    private static double[]? DenseSolve(double[,] a, double[] b)
    {
        var n = b.Length;
        var m = (double[,])a.Clone();
        var z = (double[])b.Clone();
        var scale = 0.0;
        foreach (var t in m) scale = Math.Max(scale, Math.Abs(t));
        for (var col = 0; col < n; col++)
        {
            var pivot = col;
            for (var row = col + 1; row < n; row++) if (Math.Abs(m[row, col]) > Math.Abs(m[pivot, col])) pivot = row;
            if (!(Math.Abs(m[pivot, col]) > 1e-14 * scale)) return null;
            if (pivot != col)
            {
                for (var j = 0; j < n; j++) (m[col, j], m[pivot, j]) = (m[pivot, j], m[col, j]);
                (z[col], z[pivot]) = (z[pivot], z[col]);
            }
            for (var row = col + 1; row < n; row++)
            {
                var factor = m[row, col] / m[col, col];
                if (factor == 0) continue;
                for (var j = col; j < n; j++) m[row, j] -= factor * m[col, j];
                z[row] -= factor * z[col];
            }
        }
        for (var row = n - 1; row >= 0; row--)
        {
            var sum = z[row];
            for (var j = row + 1; j < n; j++) sum -= m[row, j] * z[j];
            z[row] = sum / m[row, row];
        }
        return z.All(double.IsFinite) ? z : null;
    }

    /// <summary>
    /// The compact limited-memory model B = θI − W M Wᵀ with W = [Y  θS] (n × 2k) and M = [[−D, Lᵀ], [L, θSᵀS]]⁻¹, where D = diag(sᵢᵀyᵢ) and
    /// L is the strictly lower triangle of SᵀY (Byrd, Nocedal and Schnabel 1994). M is formed once per iteration by solving with the 2k × 2k middle matrix.
    /// </summary>
    internal sealed class CompactModel
    {
        private readonly double[][] _s;
        private readonly double[][] _y;
        private readonly double[,] _m;

        private CompactModel(double theta, double[][] s, double[][] y, double[,] m) { Theta = theta; _s = s; _y = y; _m = m; }

        internal double Theta { get; }

        /// <summary>2k, the width of W.</summary>
        internal int Size => 2 * _s.Length;

        internal static CompactModel From(CurvatureHistory history, int n)
        {
            var k = history.Count;
            var s = new double[k][];
            var y = new double[k][];
            for (var i = 0; i < k; i++) { var pair = history.Pair(i); s[i] = pair.S; y[i] = pair.Y; }
            var theta = k == 0 ? 1.0 : 1 / history.DefaultGamma;
            var middle = new double[2 * k, 2 * k];
            for (var i = 0; i < k; i++)
            {
                middle[i, i] = -LimitedMemoryDirection.Dot(s[i], y[i]);
                for (var j = 0; j < k; j++)
                {
                    if (i > j)
                    {
                        var l = LimitedMemoryDirection.Dot(s[i], y[j]);
                        middle[k + i, j] = l;
                        middle[j, k + i] = l;
                    }
                    middle[k + i, k + j] = theta * LimitedMemoryDirection.Dot(s[i], s[j]);
                }
            }
            // The middle matrix is invertible for admitted pairs (−D is negative definite and its Schur complement θSᵀS + L D⁻¹ Lᵀ positive definite).
            var m = new double[2 * k, 2 * k];
            for (var col = 0; col < 2 * k; col++)
            {
                var unit = new double[2 * k];
                unit[col] = 1;
                var column = DenseSolve(middle, unit) ?? new double[2 * k];
                for (var row = 0; row < 2 * k; row++) m[row, col] = column[row];
            }
            return new(theta, s, y, m);
        }

        /// <summary>Row i of W: (y₀ᵢ … y_{k−1}ᵢ, θs₀ᵢ … θs_{k−1}ᵢ).</summary>
        internal double[] Row(int i)
        {
            var k = _s.Length;
            var row = new double[2 * k];
            for (var j = 0; j < k; j++) { row[j] = _y[j][i]; row[k + j] = Theta * _s[j][i]; }
            return row;
        }

        internal double[] TransposeTimes(double[] v)
        {
            var k = _s.Length;
            var result = new double[2 * k];
            for (var j = 0; j < k; j++) { result[j] = LimitedMemoryDirection.Dot(_y[j], v); result[k + j] = Theta * LimitedMemoryDirection.Dot(_s[j], v); }
            return result;
        }

        internal double[] MiddleTimes(double[] v)
        {
            var size = v.Length;
            var result = new double[size];
            for (var i = 0; i < size; i++)
            {
                var sum = 0.0;
                for (var j = 0; j < size; j++) sum += _m[i, j] * v[j];
                result[i] = sum;
            }
            return result;
        }
    }
}
