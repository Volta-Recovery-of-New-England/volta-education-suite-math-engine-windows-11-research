using System.Collections.Immutable;
using VoltaMathEngine.LinearAlgebra;

namespace VoltaMathEngine.NumericalMethods;

/// <summary>A point found by an optimizer, with the objective and gradient there so the caller can check stationarity themselves.</summary>
public sealed record OptimumPoint(double[] X, double Objective, double[] Gradient, double GradientNorm);

/// <summary>Minimizers. Each finds a point where the gradient is small; whether that point is a minimum, a saddle or a maximum is reported separately.</summary>
public static class Optimizers
{
    private const double GoldenRatio = 0.3819660112501051;

    /// <summary>Golden-section search. The bracket shrinks by a fixed factor, so the error is a bound, but only if the function is unimodal on the interval.</summary>
    public static NumericalOutcome<double> GoldenSection(Func<double, double> f, double lower, double upper, NumericalTolerance tolerance, NumericalBudget budget)
    {
        const string method = "golden section";
        if (Outcomes.Validate(tolerance, budget) is { } problem) return NumericalOutcome<double>.Refused(NumericalStatus.InvalidArgument, method, problem, tolerance);
        if (!double.IsFinite(lower) || !double.IsFinite(upper) || lower >= upper) return NumericalOutcome<double>.Refused(NumericalStatus.InvalidArgument, method, "The interval must be finite with lower < upper.", tolerance);
        var probe = new Probe(f, budget.MaximumEvaluations);
        var history = new List<IterationRecord>();
        double a = lower, b = upper;
        try
        {
            var c = a + GoldenRatio * (b - a); var d = b - GoldenRatio * (b - a);
            double fc = probe.Eval(c), fd = probe.Eval(d);
            for (var i = 1; i <= budget.MaximumIterations; i++)
            {
                var width = b - a;
                var best = fc < fd ? c : d;
                history.Add(new(i, best, width, Math.Min(fc, fd)));
                if (tolerance.Met(width, best)) return Outcomes.Result(NumericalStatus.Converged, best, method, i, probe.Count, width, NumericalErrorKind.Bound, Math.Min(fc, fd), history, tolerance, "The bound holds only if the function has a single minimum on the interval.");
                if (fc < fd) { b = d; d = c; fd = fc; c = a + GoldenRatio * (b - a); fc = probe.Eval(c); }
                else { a = c; c = d; fc = fd; d = b - GoldenRatio * (b - a); fd = probe.Eval(d); }
            }
        }
        catch (Exception e) when (e is BudgetExceededException or NonFiniteValueException) { return Outcomes.Stopped(e, method, probe, history, tolerance, (a + b) / 2); }
        return Outcomes.Result(NumericalStatus.MaxIterations, (a + b) / 2, method, history.Count, probe.Count, b - a, NumericalErrorKind.Bound, double.NaN, history, tolerance, "The iteration limit was reached.");
    }

    /// <summary>Brent's minimizer: parabolic interpolation steps guarded by golden-section steps.</summary>
    public static NumericalOutcome<double> BrentMinimize(Func<double, double> f, double lower, double upper, NumericalTolerance tolerance, NumericalBudget budget)
    {
        const string method = "brent minimization";
        if (Outcomes.Validate(tolerance, budget) is { } problem) return NumericalOutcome<double>.Refused(NumericalStatus.InvalidArgument, method, problem, tolerance);
        if (!double.IsFinite(lower) || !double.IsFinite(upper) || lower >= upper) return NumericalOutcome<double>.Refused(NumericalStatus.InvalidArgument, method, "The interval must be finite with lower < upper.", tolerance);
        var probe = new Probe(f, budget.MaximumEvaluations);
        var history = new List<IterationRecord>();
        double a = lower, b = upper;
        double x = a + GoldenRatio * (b - a), w = x, v = x, e = 0, d = 0;
        try
        {
            var fx = probe.Eval(x); var fw = fx; var fv = fx;
            for (var i = 1; i <= budget.MaximumIterations; i++)
            {
                var xm = (a + b) / 2;
                var tol1 = tolerance.Threshold(x) / 2 + 1e-300;
                var tol2 = 2 * tol1;
                history.Add(new(i, x, b - a, fx));
                if (Math.Abs(x - xm) <= tol2 - (b - a) / 2) return Outcomes.Result(NumericalStatus.Converged, x, method, i, probe.Count, b - a, NumericalErrorKind.Bound, fx, history, tolerance, "The bound holds only if the function has a single minimum on the interval.");
                var golden = true;
                if (Math.Abs(e) > tol1)
                {
                    var r = (x - w) * (fx - fv); var q = (x - v) * (fx - fw);
                    var p = (x - v) * q - (x - w) * r;
                    q = 2 * (q - r);
                    if (q > 0) p = -p;
                    q = Math.Abs(q);
                    var previous = e; e = d;
                    if (Math.Abs(p) < Math.Abs(0.5 * q * previous) && p > q * (a - x) && p < q * (b - x))
                    {
                        d = p / q;
                        var u = x + d;
                        if (u - a < tol2 || b - u < tol2) d = xm >= x ? tol1 : -tol1;
                        golden = false;
                    }
                }
                if (golden) { e = x >= xm ? a - x : b - x; d = GoldenRatio * e; }
                var step = Math.Abs(d) >= tol1 ? d : (d >= 0 ? tol1 : -tol1);
                var next = x + step;
                var fu = probe.Eval(next);
                if (fu <= fx) { if (next >= x) a = x; else b = x; v = w; fv = fw; w = x; fw = fx; x = next; fx = fu; }
                else
                {
                    if (next < x) a = next; else b = next;
                    if (fu <= fw || w == x) { v = w; fv = fw; w = next; fw = fu; }
                    else if (fu <= fv || v == x || v == w) { v = next; fv = fu; }
                }
            }
            return Outcomes.Result(NumericalStatus.MaxIterations, x, method, history.Count, probe.Count, b - a, NumericalErrorKind.Bound, fx, history, tolerance, "The iteration limit was reached.");
        }
        catch (Exception ex) when (ex is BudgetExceededException or NonFiniteValueException) { return Outcomes.Stopped(ex, method, probe, history, tolerance, x); }
    }

    /// <summary>Machine precision, not a tuning constant: once the objective stops changing in its last digits for several steps, no further progress is possible.</summary>
    private const double PrecisionFloor = 2.220446049250313e-16;
    private const int StallLimit = 5;

    private static string StallMessage(bool finiteDifferenceGradient)
        => "The objective stopped changing at working precision before the gradient met the tolerance."
            + (finiteDifferenceGradient ? " The gradient came from finite differences, which cannot be accurate to much better than 1e-8; supply an analytic gradient or relax the tolerance." : "");

    private static Func<double[], double[]> GradientOf(Func<double[], double> f, Func<double[], double[]>? gradient)
        => gradient ?? (x => FiniteDifferences.Gradient(f, x).Value ?? Enumerable.Repeat(double.NaN, x.Length).ToArray());

    private static double Norm(double[] v) => Math.Sqrt(v.Sum(static t => t * t));

    private static string? CheckStart(double[] start, NumericalTolerance tolerance, NumericalBudget budget)
        => Outcomes.Validate(tolerance, budget) ?? (start.Length == 0 || start.Any(static v => !double.IsFinite(v)) ? "The starting point must be non-empty and finite." : null);

    private static NumericalOutcome<OptimumPoint> Report(Func<double[], double> f, Func<double[], double[]> gradient, double[] x, string method, int iterations, int evaluations, bool converged, List<IterationRecord> history, NumericalTolerance tolerance, string? failure, NumericalStatus failureStatus = NumericalStatus.MaxIterations)
    {
        var g = gradient(x);
        var norm = Norm(g);
        var fx = f(x);
        var point = new OptimumPoint(x, fx, g, norm);
        return new(converged ? NumericalStatus.Converged : failureStatus, point, method, iterations, evaluations, norm, NumericalErrorKind.Estimate, norm, [.. history], tolerance,
            converged ? "The gradient norm is below the tolerance. That identifies a stationary point" + KindNote(f, gradient, x) : failure);
    }

    private static string KindNote(Func<double[], double> f, Func<double[], double[]> gradient, double[] x)
    {
        if (x.Length > 16) return "; classify it with the Hessian before calling it a minimum.";
        try
        {
            // The caller reached this point by meeting its gradient tolerance, which is the stationarity test here, so only the curvature is read.
            return ClassifyCurvature(f, gradient, x) switch
            {
                CriticalPointKind.LocalMinimum => ", and the Hessian there is positive definite, so it is a local minimum (not shown to be global).",
                CriticalPointKind.LocalMaximum => ", but the Hessian there is negative definite: it is a local MAXIMUM, not a minimum.",
                CriticalPointKind.Saddle => ", but the Hessian there is indefinite: it is a SADDLE point, not a minimum.",
                _ => ", but the Hessian there is singular or inconclusive (a flat or degenerate point); it may not be a minimum."
            };
        }
        catch (Exception) { return "; classify it with the Hessian before calling it a minimum."; }
    }

    /// <summary>Armijo backtracking along the negative gradient. Slow on ill-conditioned problems, but needs nothing beyond the gradient.</summary>
    public static NumericalOutcome<OptimumPoint> GradientDescent(Func<double[], double> f, Func<double[], double[]>? gradient, double[] start, NumericalTolerance tolerance, NumericalBudget budget)
    {
        const string method = "gradient descent";
        if (CheckStart(start, tolerance, budget) is { } problem) return NumericalOutcome<OptimumPoint>.Refused(NumericalStatus.InvalidArgument, method, problem, tolerance);
        var grad = GradientOf(f, gradient);
        var x = (double[])start.Clone();
        var history = new List<IterationRecord>();
        var evaluations = 0;
        double fx = f(x); evaluations++;
        if (!double.IsFinite(fx)) return NumericalOutcome<OptimumPoint>.Refused(NumericalStatus.NonFinite, method, "The objective is not finite at the starting point.", tolerance);
        var step = 1.0;
        for (var k = 1; k <= budget.MaximumIterations; k++)
        {
            var g = grad(x);
            var norm = Norm(g);
            if (!double.IsFinite(norm)) return Report(f, grad, x, method, k, evaluations, false, history, tolerance, "The gradient is not finite.", NumericalStatus.NonFinite);
            history.Add(new(k, fx, norm, norm));
            if (tolerance.Met(norm, 0)) return Report(f, grad, x, method, k, evaluations, true, history, tolerance, null);
            step = Math.Min(step * 2, 1e6);
            var accepted = false;
            for (var halving = 0; halving < 80; halving++)
            {
                var trial = x.Zip(g, (xi, gi) => xi - step * gi).ToArray();
                var ft = f(trial); evaluations++;
                if (evaluations > budget.MaximumEvaluations) return Report(f, grad, x, method, k, evaluations, false, history, tolerance, "The evaluation limit was reached.", NumericalStatus.EvaluationLimit);
                if (double.IsFinite(ft) && ft <= fx - 1e-4 * step * norm * norm) { x = trial; fx = ft; accepted = true; break; }
                step /= 2;
            }
            if (!accepted) return Report(f, grad, x, method, k, evaluations, false, history, tolerance, "No step length gave a sufficient decrease; the gradient may be inaccurate here.", NumericalStatus.Stagnated);
        }
        return Report(f, grad, x, method, budget.MaximumIterations, evaluations, false, history, tolerance, "The iteration limit was reached.");
    }

    /// <summary>BFGS quasi-Newton with Armijo backtracking. The inverse-Hessian update is skipped when the curvature condition fails, which keeps it positive definite.</summary>
    public static NumericalOutcome<OptimumPoint> Bfgs(Func<double[], double> f, Func<double[], double[]>? gradient, double[] start, NumericalTolerance tolerance, NumericalBudget budget)
    {
        const string method = "bfgs";
        if (CheckStart(start, tolerance, budget) is { } problem) return NumericalOutcome<OptimumPoint>.Refused(NumericalStatus.InvalidArgument, method, problem, tolerance);
        if (start.Length > 256) return NumericalOutcome<OptimumPoint>.Refused(NumericalStatus.Unsupported, method, "BFGS stores a dense matrix and is limited to 256 variables.", tolerance);
        var n = start.Length;
        var grad = GradientOf(f, gradient);
        var x = (double[])start.Clone();
        var h = new double[n, n];
        for (var i = 0; i < n; i++) h[i, i] = 1;
        var history = new List<IterationRecord>();
        var evaluations = 1;
        var fx = f(x);
        if (!double.IsFinite(fx)) return NumericalOutcome<OptimumPoint>.Refused(NumericalStatus.NonFinite, method, "The objective is not finite at the starting point.", tolerance);
        var g = grad(x);
        var flat = 0;
        for (var k = 1; k <= budget.MaximumIterations; k++)
        {
            var norm = Norm(g);
            if (!double.IsFinite(norm)) return Report(f, grad, x, method, k, evaluations, false, history, tolerance, "The gradient is not finite.", NumericalStatus.NonFinite);
            history.Add(new(k, fx, norm, norm));
            if (tolerance.Met(norm, 0)) return Report(f, grad, x, method, k, evaluations, true, history, tolerance, null);
            var p = new double[n];
            for (var i = 0; i < n; i++) for (var j = 0; j < n; j++) p[i] -= h[i, j] * g[j];
            var slope = p.Zip(g, static (a, b) => a * b).Sum();
            if (slope >= 0) { for (var i = 0; i < n; i++) { p[i] = -g[i]; for (var j = 0; j < n; j++) h[i, j] = i == j ? 1 : 0; } slope = -norm * norm; }
            var alpha = 1.0;
            double[]? next = null; var fn = fx;
            for (var halving = 0; halving < 60; halving++)
            {
                var trial = x.Zip(p, (xi, pi) => xi + alpha * pi).ToArray();
                var ft = f(trial); evaluations++;
                if (evaluations > budget.MaximumEvaluations) return Report(f, grad, x, method, k, evaluations, false, history, tolerance, "The evaluation limit was reached.", NumericalStatus.EvaluationLimit);
                if (double.IsFinite(ft) && ft <= fx + 1e-4 * alpha * slope) { next = trial; fn = ft; break; }
                alpha /= 2;
            }
            if (next is null) return Report(f, grad, x, method, k, evaluations, false, history, tolerance, "No step length gave a sufficient decrease.", NumericalStatus.Stagnated);
            var gn = grad(next);
            var s = next.Zip(x, static (a, b) => a - b).ToArray();
            var y = gn.Zip(g, static (a, b) => a - b).ToArray();
            var sy = s.Zip(y, static (a, b) => a * b).Sum();
            if (sy > 1e-12 * Norm(s) * Norm(y))
            {
                var hy = new double[n];
                for (var i = 0; i < n; i++) for (var j = 0; j < n; j++) hy[i] += h[i, j] * y[j];
                var yhy = y.Zip(hy, static (a, b) => a * b).Sum();
                for (var i = 0; i < n; i++)
                    for (var j = 0; j < n; j++)
                        h[i, j] += (1 + yhy / sy) * s[i] * s[j] / sy - (hy[i] * s[j] + s[i] * hy[j]) / sy;
            }
            flat = Math.Abs(fx - fn) <= PrecisionFloor * Math.Max(Math.Abs(fx), 1) ? flat + 1 : 0;
            x = next; fx = fn; g = gn;
            if (flat >= StallLimit) return Report(f, grad, x, method, k, evaluations, false, history, tolerance, StallMessage(gradient is null), NumericalStatus.Stagnated);
        }
        return Report(f, grad, x, method, budget.MaximumIterations, evaluations, false, history, tolerance, "The iteration limit was reached.");
    }

    /// <summary>The Hessian by central differences of the gradient, symmetrized.</summary>
    public static DenseMatrix Hessian(Func<double[], double> f, Func<double[], double[]>? gradient, double[] x, double stepScale = 1)
    {
        var grad = GradientOf(f, gradient);
        var n = x.Length;
        var rows = new double[n][];
        for (var i = 0; i < n; i++) rows[i] = new double[n];
        for (var j = 0; j < n; j++)
        {
            var h = stepScale * 1.220703125e-4 * Math.Max(1, Math.Abs(x[j]));
            var up = (double[])x.Clone(); up[j] += h;
            var down = (double[])x.Clone(); down[j] -= h;
            var gu = grad(up); var gd = grad(down);
            for (var i = 0; i < n; i++) rows[i][j] = (gu[i] - gd[i]) / (2 * h);
        }
        for (var i = 0; i < n; i++) for (var j = i + 1; j < n; j++) { var m = (rows[i][j] + rows[j][i]) / 2; rows[i][j] = rows[j][i] = m; }
        return DenseMatrix.FromRows(rows);
    }

    /// <summary>Newton's method with the Hessian solved by LU. If the Newton direction is not a descent direction the step falls back to steepest descent.</summary>
    public static NumericalOutcome<OptimumPoint> Newton(Func<double[], double> f, Func<double[], double[]>? gradient, double[] start, NumericalTolerance tolerance, NumericalBudget budget)
    {
        const string method = "newton";
        if (CheckStart(start, tolerance, budget) is { } problem) return NumericalOutcome<OptimumPoint>.Refused(NumericalStatus.InvalidArgument, method, problem, tolerance);
        if (start.Length > 128) return NumericalOutcome<OptimumPoint>.Refused(NumericalStatus.Unsupported, method, "Newton's method forms a dense Hessian and is limited to 128 variables.", tolerance);
        var grad = GradientOf(f, gradient);
        var x = (double[])start.Clone();
        var history = new List<IterationRecord>();
        var evaluations = 1;
        var fx = f(x);
        if (!double.IsFinite(fx)) return NumericalOutcome<OptimumPoint>.Refused(NumericalStatus.NonFinite, method, "The objective is not finite at the starting point.", tolerance);
        var flat = 0;
        for (var k = 1; k <= budget.MaximumIterations; k++)
        {
            var g = grad(x);
            var norm = Norm(g);
            if (!double.IsFinite(norm)) return Report(f, grad, x, method, k, evaluations, false, history, tolerance, "The gradient is not finite.", NumericalStatus.NonFinite);
            history.Add(new(k, fx, norm, norm));
            if (tolerance.Met(norm, 0)) return Report(f, grad, x, method, k, evaluations, true, history, tolerance, null);
            var hessian = Hessian(f, gradient, x);
            var solved = hessian.Solve(g.Select(static v => -v).ToArray());
            var p = solved.IsOk ? solved.Value! : g.Select(static v => -v).ToArray();
            var slope = p.Zip(g, static (a, b) => a * b).Sum();
            if (slope >= 0) { p = g.Select(static v => -v).ToArray(); slope = -norm * norm; }
            var alpha = 1.0;
            double[]? next = null; var fn = fx;
            for (var halving = 0; halving < 60; halving++)
            {
                var trial = x.Zip(p, (xi, pi) => xi + alpha * pi).ToArray();
                var ft = f(trial); evaluations++;
                if (evaluations > budget.MaximumEvaluations) return Report(f, grad, x, method, k, evaluations, false, history, tolerance, "The evaluation limit was reached.", NumericalStatus.EvaluationLimit);
                if (double.IsFinite(ft) && ft <= fx + 1e-4 * alpha * slope) { next = trial; fn = ft; break; }
                alpha /= 2;
            }
            if (next is null) return Report(f, grad, x, method, k, evaluations, false, history, tolerance, "No step length gave a sufficient decrease.", NumericalStatus.Stagnated);
            flat = Math.Abs(fx - fn) <= PrecisionFloor * Math.Max(Math.Abs(fx), 1) ? flat + 1 : 0;
            x = next; fx = fn;
            if (flat >= StallLimit) return Report(f, grad, x, method, k, evaluations, false, history, tolerance, StallMessage(gradient is null), NumericalStatus.Stagnated);
        }
        return Report(f, grad, x, method, budget.MaximumIterations, evaluations, false, history, tolerance, "The iteration limit was reached.");
    }

    /// <summary>
    /// What kind of critical point <paramref name="x"/> is. The point must first be stationary: the second-derivative test says nothing at a point where
    /// the gradient is not zero ((x - 1)^2 at 0 has a positive Hessian but is not a minimum), so a gradient that is nonzero beyond what working precision
    /// can explain gives <see cref="CriticalPointKind.NotCritical"/>. Only at a stationary point is the Hessian read.
    /// </summary>
    public static CriticalPointKind Classify(Func<double[], double> f, Func<double[], double[]>? gradient, double[] x)
    {
        var hessian = Hessian(f, gradient, x);
        return IsStationary(f, gradient, x, hessian) ? ClassifyCurvature(f, gradient, x, hessian) : CriticalPointKind.NotCritical;
    }

    private const double SqrtMachineEpsilon = 1.4901161193847656e-8;

    /// <summary>
    /// Whether the gradient at x is zero to working precision. It is allowed the size a gradient has a relative distance sqrt(eps) from a true critical
    /// point (the Hessian norm times sqrt(eps) max(1, |x|), since a critical point is located no better than that), plus, when the gradient comes from
    /// central differences, the difference's own uncertainty: its truncation error, taken as the whole change between steps h and 2h (three times the
    /// Richardson estimate, so a curved but stationary function such as x^3 at 0 is not called noncritical), and its
    /// rounding error, 4 eps |f| / h. A gradient that is not finite gives no evidence either way and leaves the point to the Hessian.
    /// </summary>
    private static bool IsStationary(Func<double[], double> f, Func<double[], double[]>? gradient, double[] x, DenseMatrix hessian)
    {
        var n = x.Length;
        double[] g;
        var uncertainty = 0.0;
        if (gradient is not null) g = gradient(x);
        else
        {
            g = new double[n];
            var center = Math.Abs(f(x));
            for (var j = 0; j < n; j++)
            {
                var h = 6.055454452393343e-6 * Math.Max(1, Math.Abs(x[j]));
                double At(double offset) { var shifted = (double[])x.Clone(); shifted[j] += offset; return f(shifted); }
                var up = At(h); var down = At(-h); var farUp = At(2 * h); var farDown = At(-2 * h);
                var near = (up - down) / (2 * h);
                var far = (farUp - farDown) / (4 * h);
                g[j] = near;
                var largest = Math.Max(Math.Max(center, Math.Max(Math.Abs(up), Math.Abs(down))), Math.Max(Math.Abs(farUp), Math.Abs(farDown)));
                var error = Math.Abs(near - far) + 4 * PrecisionFloor * largest / h;
                uncertainty += error * error;
            }
        }
        if (g.Length != n || g.Any(static v => !double.IsFinite(v))) return true;
        double frobenius = 0;
        for (var i = 0; i < hessian.Rows; i++) for (var j = 0; j < hessian.Columns; j++) frobenius += hessian[i, j] * hessian[i, j];
        frobenius = Math.Sqrt(frobenius);
        var location = Math.Max(1, Norm(x));
        var allowed = SqrtMachineEpsilon * (double.IsFinite(frobenius) ? frobenius : 0) * location + Math.Sqrt(uncertainty);
        return Norm(g) <= allowed;
    }

    /// <summary>What a stationary point is, from the Hessian there.</summary>
    private static CriticalPointKind ClassifyCurvature(Func<double[], double> f, Func<double[], double[]>? gradient, double[] x, DenseMatrix? hessian = null)
    {
        var full = hessian ?? Hessian(f, gradient, x);
        // Curvature that is real does not depend on the difference step. Curvature that halves the step and changes by a large fraction is truncation
        // error of a degenerate point (x^4 at 0, where the true Hessian is zero), so it is not evidence of a minimum.
        var half = Hessian(f, gradient, x, 0.5);
        double Frobenius(DenseMatrix m) { var t = 0.0; for (var i = 0; i < m.Rows; i++) for (var j = 0; j < m.Columns; j++) t += m[i, j] * m[i, j]; return Math.Sqrt(t); }
        var gap = 0.0;
        for (var i = 0; i < full.Rows; i++) for (var j = 0; j < full.Columns; j++) gap += (full[i, j] - half[i, j]) * (full[i, j] - half[i, j]);
        if (Frobenius(full) < 1e-3 && Math.Sqrt(gap) > 0.25 * Frobenius(full)) return CriticalPointKind.Inconclusive;
        var definiteness = DenseSpectral.Classify(full, out _);
        return definiteness switch
        {
            Definiteness.PositiveDefinite => CriticalPointKind.LocalMinimum,
            Definiteness.NegativeDefinite => CriticalPointKind.LocalMaximum,
            Definiteness.Indefinite => CriticalPointKind.Saddle,
            _ => CriticalPointKind.Inconclusive
        };
    }

    /// <summary>
    /// Runs a local optimizer from a reproducible set of starting points drawn from a box. The seed is an argument and is reported, so the same call
    /// always visits the same starts. The best result is the best of those starts, not a proof of a global minimum.
    /// </summary>
    public static MultiStartReport MultiStart(Func<double[], double> f, Func<double[], double[]>? gradient, double[] lower, double[] upper, int starts, int seed, NumericalTolerance tolerance, NumericalBudget budget)
    {
        if (lower.Length != upper.Length || lower.Length == 0 || starts < 1 || starts > 10_000 || lower.Zip(upper, static (l, u) => !(l < u) || !double.IsFinite(l) || !double.IsFinite(u)).Any(static bad => bad))
            return new(seed, [], null, "The box must be finite with lower < upper in every coordinate, and the number of starts between 1 and 10,000.");
        var random = new Random(seed);
        var results = new List<NumericalOutcome<OptimumPoint>>();
        for (var s = 0; s < starts; s++)
        {
            var x0 = lower.Select((l, i) => l + random.NextDouble() * (upper[i] - l)).ToArray();
            results.Add(Bfgs(f, gradient, x0, tolerance, budget));
        }
        var converged = results.Where(static r => r.Converged && r.Value is not null).OrderBy(static r => r.Value!.Objective).ToList();
        var best = converged.Count > 0 ? converged[0] : null;
        var distinct = converged.Select(static r => Math.Round(r.Value!.Objective, 6)).Distinct().Count();
        return new(seed, [.. results], best, best is null ? "No start converged." : $"{converged.Count} of {starts} starts converged to {distinct} distinct objective value(s). The best is the best seen, not a proven global minimum.");
    }
}

/// <summary>
/// The kind of a critical point. <see cref="NotCritical"/> means the gradient is not zero at the point to working precision, so it is no critical point and
/// the Hessian does not classify it.
/// </summary>
public enum CriticalPointKind { LocalMinimum, LocalMaximum, Saddle, Inconclusive, NotCritical }

public sealed record MultiStartReport(int Seed, ImmutableArray<NumericalOutcome<OptimumPoint>> Runs, NumericalOutcome<OptimumPoint>? Best, string Summary);
