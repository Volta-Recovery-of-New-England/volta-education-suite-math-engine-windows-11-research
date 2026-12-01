using System.Collections.Immutable;

namespace VoltaMathEngine.NumericalMethods;

/// <summary>Scalar root finders. Each reports its status, history, tolerance and residual; none claims a root it has not bracketed or converged to.</summary>
public static class RootFinders
{
    public static NumericalOutcome<double> Bisection(Func<double, double> f, double lower, double upper, NumericalTolerance tolerance, NumericalBudget budget)
    {
        const string method = "bisection";
        if (Outcomes.Validate(tolerance, budget) is { } problem) return NumericalOutcome<double>.Refused(NumericalStatus.InvalidArgument, method, problem, tolerance);
        if (!double.IsFinite(lower) || !double.IsFinite(upper) || lower >= upper) return NumericalOutcome<double>.Refused(NumericalStatus.InvalidArgument, method, "The bracket must be finite with lower < upper.", tolerance);
        var probe = new Probe(f, budget.MaximumEvaluations);
        var history = new List<IterationRecord>();
        double a = lower, b = upper, last = lower;
        try
        {
            var fa = probe.Eval(a);
            var fb = probe.Eval(b);
            double fLow = fa, fHigh = fb;
            if (fa == 0) return Outcomes.Result(NumericalStatus.Converged, a, method, 0, probe.Count, 0, NumericalErrorKind.Exact, 0, history, tolerance);
            if (fb == 0) return Outcomes.Result(NumericalStatus.Converged, b, method, 0, probe.Count, 0, NumericalErrorKind.Exact, 0, history, tolerance);
            if (Math.Sign(fa) == Math.Sign(fb)) return Outcomes.Result(NumericalStatus.NoBracket, double.NaN, method, 0, probe.Count, double.NaN, NumericalErrorKind.None, double.NaN, history, tolerance, "The function has the same sign at both ends, so the interval is not a bracket.");
            for (var i = 1; i <= budget.MaximumIterations; i++)
            {
                var mid = a + (b - a) / 2;
                if (mid <= a || mid >= b) return Outcomes.Result(NumericalStatus.Stagnated, a, method, i - 1, probe.Count, (b - a) / 2, NumericalErrorKind.Bound, Math.Abs(fa), history, tolerance, "The bracket cannot be narrowed further in double precision, and the requested tolerance is finer than that.");
                var fm = probe.Eval(mid);
                var half = (b - a) / 2;
                last = mid;
                history.Add(new(i, mid, half, Math.Abs(fm)));
                if (fm == 0) return Outcomes.Result(NumericalStatus.Converged, mid, method, i, probe.Count, 0, NumericalErrorKind.Exact, 0, history, tolerance);
                if (tolerance.Met(half, mid))
                {
                    double left = a, fLeft = fa, right = b, fRight = fb;
                    if (Math.Sign(fm) == Math.Sign(fa)) { left = mid; fLeft = fm; } else { right = mid; fRight = fm; }
                    var atTolerance = Math.Max(Math.Abs(fa), Math.Abs(fb));
                    var settled = Settle(probe, left, fLeft, right, fRight);
                    if (IsDiscontinuity(settled, atTolerance, fLow, fHigh)) return PoleRefusal(mid, method, i, probe.Count, fm, settled, atTolerance, history, tolerance);
                    return Outcomes.Result(NumericalStatus.Converged, mid, method, i, probe.Count, half, NumericalErrorKind.Bound, Math.Abs(fm), history, tolerance);
                }
                if (Math.Sign(fm) == Math.Sign(fa)) { a = mid; fa = fm; } else { b = mid; fb = fm; }
            }
        }
        catch (Exception e) when (e is BudgetExceededException or NonFiniteValueException) { return Outcomes.Stopped(e, method, probe, history, tolerance, last); }
        return Outcomes.Result(NumericalStatus.MaxIterations, last, method, history.Count, probe.Count, (b - a) / 2, NumericalErrorKind.Bound, history[^1].Residual, history, tolerance, "The iteration limit was reached before the bracket was narrow enough.");
    }

    internal const double SqrtEpsilon = 1.4901161193847656e-8;

    /// <summary>
    /// Keeps halving a sign-change bracket past the tolerance, down to the spacing of doubles (at most 64 halvings), to see how |f| behaves as it closes.
    /// Returns the larger |f| at the final ends, zero when a point lands exactly on a root, or infinity when f stops being finite inside the bracket.
    /// </summary>
    internal static double Settle(Probe probe, double left, double fLeft, double right, double fRight)
    {
        for (var k = 0; k < 64; k++)
        {
            var mid = left + (right - left) / 2;
            if (mid <= left || mid >= right) break;
            double fm;
            try { fm = probe.Eval(mid); }
            catch (NonFiniteValueException) { return double.PositiveInfinity; }
            if (fm == 0) return 0;
            if (Math.Sign(fm) == Math.Sign(fLeft)) { left = mid; fLeft = fm; } else { right = mid; fRight = fm; }
        }
        return Math.Max(Math.Abs(fLeft), Math.Abs(fRight));
    }

    /// <summary>
    /// A sign change can also be a pole or a jump. For a root of a continuous function |f| at the bracket ends shrinks toward zero as the bracket closes;
    /// at a pole it grows and at a jump it stays about the same. The sign change is called a discontinuity when |f| at the settled ends is no smaller
    /// than at the tolerance and is still well above rounding level, taken as sqrt(eps) times the larger value at the original bracket ends.
    /// </summary>
    internal static bool IsDiscontinuity(double settled, double atTolerance, double fLower, double fUpper)
        => settled >= atTolerance && settled > SqrtEpsilon * Math.Max(Math.Abs(fLower), Math.Abs(fUpper));

    private static NumericalOutcome<double> PoleRefusal(double x, string method, int iterations, int evaluations, double residual, double settled, double atTolerance, List<IterationRecord> history, NumericalTolerance tolerance)
        => Outcomes.Result(NumericalStatus.NoBracket, x, method, iterations, evaluations, double.NaN, NumericalErrorKind.None, Math.Abs(residual), history, tolerance,
            double.IsPositiveInfinity(settled)
                ? $"The sign change closes on a pole near {x:G10}: the function is not finite inside the narrowed bracket, so this is not a root."
                : $"The sign change closes on a pole or jump near {x:G10}: |f| does not shrink as the bracket closes ({settled:G3} with the bracket narrowed to double spacing, against {atTolerance:G3} at the tolerance), so this is not a root.");

    /// <summary>
    /// Certifies a root next to x by a sign change: f at x - w or x + w is zero or has the sign opposite to f(x), so a continuous f has a root within w of x.
    /// w is the tolerance threshold, widened to the neighbouring double when the threshold is finer than double spacing. Returns w, or NaN when neither
    /// side changes sign. A side where f is not finite gives no evidence.
    /// </summary>
    internal static double SignChangeHalfWidth(Probe probe, double x, double fx, double threshold)
    {
        foreach (var point in new[] { Math.Min(x - threshold, Math.BitDecrement(x)), Math.Max(x + threshold, Math.BitIncrement(x)) })
        {
            double value;
            try { value = probe.Eval(point); }
            catch (NonFiniteValueException) { continue; }
            if (value == 0 || Math.Sign(value) != Math.Sign(fx)) return Math.Abs(point - x);
        }
        return double.NaN;
    }

    /// <summary>
    /// The outcome of a step that met the tolerance, or null to keep iterating. A small step is not a root certificate by itself: the point is accepted
    /// when f changes sign within the tolerance of it (a bound), or, failing that, when the last two corrections shrank geometrically, the error
    /// extrapolated from their ratio is within the tolerance and the residual has fallen to sqrt(eps) of where it started (an estimate, as at a root of
    /// even multiplicity, where f does not change sign). A step that no longer moves an uncertified point is stagnation.
    /// </summary>
    private static NumericalOutcome<double>? Certify(Probe probe, string method, int iteration, double x, double fx, double step, double correction, double ratio, double previousRatio, double startResidual, List<IterationRecord> history, NumericalTolerance tolerance)
    {
        var threshold = tolerance.Threshold(x);
        var width = SignChangeHalfWidth(probe, x, fx, threshold);
        if (!double.IsNaN(width))
        {
            var finerThanDoubles = x - threshold == x || x + threshold == x;
            return finerThanDoubles
                ? Outcomes.Result(NumericalStatus.Stagnated, x, method, iteration, probe.Count, width, NumericalErrorKind.Bound, Math.Abs(fx), history, tolerance, "f changes sign between this point and its neighbouring double, but the requested tolerance is finer than double spacing here; the root is as accurate as the arithmetic allows.")
                : Outcomes.Result(NumericalStatus.Converged, x, method, iteration, probe.Count, width, NumericalErrorKind.Bound, Math.Abs(fx), history, tolerance);
        }
        if (ratio < 1 && previousRatio < 1 && Math.Abs(fx) <= SqrtEpsilon * startResidual)
        {
            var r = Math.Max(ratio, previousRatio);
            var extrapolated = correction * r / (1 - r);
            if (extrapolated <= threshold)
                return Outcomes.Result(NumericalStatus.Converged, x, method, iteration, probe.Count, Math.Max(step, extrapolated), NumericalErrorKind.Estimate, Math.Abs(fx), history, tolerance,
                    $"f does not change sign within the tolerance of this point. The corrections shrink geometrically (ratio {r:G3}), as they do at a root of even multiplicity, so the error {Math.Max(step, extrapolated):G3} is extrapolated, not bounded.");
        }
        return step == 0
            ? Outcomes.Result(NumericalStatus.Stagnated, x, method, iteration, probe.Count, double.NaN, NumericalErrorKind.None, Math.Abs(fx), history, tolerance, $"The step no longer moves the point, but |f| = {Math.Abs(fx):G3} is not zero and f does not change sign within the tolerance, so the point is not shown to be a root.")
            : null;
    }

    /// <summary>Brent's method: inverse quadratic interpolation and secant steps guarded by bisection, so the bracket always shrinks.</summary>
    public static NumericalOutcome<double> Brent(Func<double, double> f, double lower, double upper, NumericalTolerance tolerance, NumericalBudget budget)
    {
        const string method = "brent";
        if (Outcomes.Validate(tolerance, budget) is { } problem) return NumericalOutcome<double>.Refused(NumericalStatus.InvalidArgument, method, problem, tolerance);
        if (!double.IsFinite(lower) || !double.IsFinite(upper) || lower >= upper) return NumericalOutcome<double>.Refused(NumericalStatus.InvalidArgument, method, "The bracket must be finite with lower < upper.", tolerance);
        var probe = new Probe(f, budget.MaximumEvaluations);
        var history = new List<IterationRecord>();
        double a = lower, b = upper, last = lower;
        try
        {
            var fa = probe.Eval(a);
            var fb = probe.Eval(b);
            if (fa == 0) return Outcomes.Result(NumericalStatus.Converged, a, method, 0, probe.Count, 0, NumericalErrorKind.Exact, 0, history, tolerance);
            if (fb == 0) return Outcomes.Result(NumericalStatus.Converged, b, method, 0, probe.Count, 0, NumericalErrorKind.Exact, 0, history, tolerance);
            if (Math.Sign(fa) == Math.Sign(fb)) return Outcomes.Result(NumericalStatus.NoBracket, double.NaN, method, 0, probe.Count, double.NaN, NumericalErrorKind.None, double.NaN, history, tolerance, "The function has the same sign at both ends, so the interval is not a bracket.");
            double fLow = fa, fHigh = fb;
            double c = a, fc = fa, d = b - a, e = d;
            for (var i = 1; i <= budget.MaximumIterations; i++)
            {
                if (Math.Sign(fb) == Math.Sign(fc)) { c = a; fc = fa; d = b - a; e = d; }
                if (Math.Abs(fc) < Math.Abs(fb)) { a = b; b = c; c = a; fa = fb; fb = fc; fc = fa; }
                var ulp = 2 * 2.220446049250313e-16 * Math.Abs(b);
                var tol = Math.Max(ulp, double.Epsilon * 2) + tolerance.Threshold(b) / 2;
                var m = (c - b) / 2;
                last = b;
                history.Add(new(i, b, Math.Abs(m), Math.Abs(fb)));
                if (fb == 0) return Outcomes.Result(NumericalStatus.Converged, b, method, i, probe.Count, 0, NumericalErrorKind.Exact, 0, history, tolerance);
                if (Math.Abs(m) <= tol)
                {
                    var atTolerance = Math.Max(Math.Abs(fb), Math.Abs(fc));
                    var settled = b < c ? Settle(probe, b, fb, c, fc) : Settle(probe, c, fc, b, fb);
                    if (IsDiscontinuity(settled, atTolerance, fLow, fHigh)) return PoleRefusal(b, method, i, probe.Count, fb, settled, atTolerance, history, tolerance);
                    var limited = !tolerance.Met(Math.Abs(m), b);
                    return limited
                        ? Outcomes.Result(NumericalStatus.Stagnated, b, method, i, probe.Count, Math.Abs(c - b), NumericalErrorKind.Bound, Math.Abs(fb), history, tolerance, "The bracket reached the spacing of double-precision numbers before the requested tolerance; the root is as accurate as the arithmetic allows.")
                        : Outcomes.Result(NumericalStatus.Converged, b, method, i, probe.Count, Math.Abs(c - b), NumericalErrorKind.Bound, Math.Abs(fb), history, tolerance);
                }
                if (Math.Abs(e) < tol || Math.Abs(fa) <= Math.Abs(fb)) { d = m; e = m; }
                else
                {
                    double p, q, s = fb / fa;
                    if (a == c) { p = 2 * m * s; q = 1 - s; }
                    else
                    {
                        var qq = fa / fc; var r = fb / fc;
                        p = s * (2 * m * qq * (qq - r) - (b - a) * (r - 1));
                        q = (qq - 1) * (r - 1) * (s - 1);
                    }
                    if (p > 0) q = -q; else p = -p;
                    if (2 * p < Math.Min(3 * m * q - Math.Abs(tol * q), Math.Abs(e * q))) { e = d; d = p / q; }
                    else { d = m; e = m; }
                }
                a = b; fa = fb;
                b += Math.Abs(d) > tol ? d : (m > 0 ? tol : -tol);
                fb = probe.Eval(b);
            }
        }
        catch (Exception e) when (e is BudgetExceededException or NonFiniteValueException) { return Outcomes.Stopped(e, method, probe, history, tolerance, last); }
        return Outcomes.Result(NumericalStatus.MaxIterations, last, method, history.Count, probe.Count, history[^1].Error, NumericalErrorKind.Bound, history[^1].Residual, history, tolerance, "The iteration limit was reached before the bracket was narrow enough.");
    }

    /// <summary>
    /// Newton's method. Without a derivative a central difference is used, and the result says so. A point where f is exactly zero is a root even when
    /// the derivative vanishes there; otherwise a small step is accepted only once it is certified (see <see cref="Certify"/>).
    /// </summary>
    public static NumericalOutcome<double> Newton(Func<double, double> f, Func<double, double>? derivative, double start, NumericalTolerance tolerance, NumericalBudget budget)
    {
        var method = derivative is null ? "newton (central-difference derivative)" : "newton";
        if (Outcomes.Validate(tolerance, budget) is { } problem) return NumericalOutcome<double>.Refused(NumericalStatus.InvalidArgument, method, problem, tolerance);
        if (!double.IsFinite(start)) return NumericalOutcome<double>.Refused(NumericalStatus.InvalidArgument, method, "The starting point must be finite.", tolerance);
        var probe = new Probe(f, budget.MaximumEvaluations);
        var slope = derivative is null ? (Func<double, double>)(x => { var h = 6.055454452393343e-6 * Math.Max(1, Math.Abs(x)); return (probe.Eval(x + h) - probe.Eval(x - h)) / (2 * h); }) : new Probe(derivative, budget.MaximumEvaluations).Eval;
        var history = new List<IterationRecord>();
        var current = start;
        var lastValid = start;
        try
        {
            var fx = probe.Eval(current);
            if (fx == 0) return Outcomes.Result(NumericalStatus.Converged, current, method, 0, probe.Count, 0, NumericalErrorKind.Exact, 0, history, tolerance);
            var startResidual = Math.Abs(fx);
            double previousCorrection = double.NaN, previousRatio = double.NaN;
            for (var i = 1; i <= budget.MaximumIterations; i++)
            {
                var dfx = slope(current);
                if (dfx == 0) return Outcomes.Result(NumericalStatus.Singular, current, method, i, probe.Count, double.NaN, NumericalErrorKind.None, Math.Abs(fx), history, tolerance, "The derivative is zero at the current point, which is not a root, so the Newton step is undefined.");
                var correction = fx / dfx;
                var next = current - correction;
                var step = Math.Abs(next - current);
                if (!double.IsFinite(next))
                {
                    history.Add(new(i, next, step, double.NaN));
                    return Outcomes.Result(NumericalStatus.Diverged, next, method, i, probe.Count, double.NaN, NumericalErrorKind.None, double.NaN, history, tolerance, "The iterate left the finite range.");
                }
                var fNext = probe.Eval(next);
                current = next;
                lastValid = current;
                fx = fNext;
                history.Add(new(i, current, step, Math.Abs(fx)));
                if (fx == 0) return Outcomes.Result(NumericalStatus.Converged, current, method, i, probe.Count, 0, NumericalErrorKind.Exact, 0, history, tolerance);
                var magnitude = Math.Abs(correction);
                var ratio = previousCorrection > 0 ? magnitude / previousCorrection : double.NaN;
                if (tolerance.Met(step, current) && Certify(probe, method, i, current, fx, step, magnitude, ratio, previousRatio, startResidual, history, tolerance) is { } settled) return settled;
                // Newton's map is deterministic, so landing exactly on an earlier iterate that was not certified as a root means the same values repeat forever.
                if (step > 0 && CycleLength(start, history, current) is { } length)
                    return Outcomes.Result(NumericalStatus.Cycle, current, method, i, probe.Count, double.NaN, NumericalErrorKind.None, Math.Abs(fx), history, tolerance,
                        $"The iterate {current:G17} repeats the one {length} step(s) earlier, so Newton's method is in a cycle of length {length} and will not converge from this start.");
                previousRatio = ratio;
                previousCorrection = magnitude;
            }
        }
        catch (Exception e) when (e is BudgetExceededException or NonFiniteValueException) { return Outcomes.Stopped(e, method, probe, history, tolerance, lastValid); }
        return Outcomes.Result(NumericalStatus.MaxIterations, current, method, history.Count, probe.Count, history[^1].Error, NumericalErrorKind.Estimate, history[^1].Residual, history, tolerance, "The iteration limit was reached before a root was certified within the tolerance.");
    }

    /// <summary>The distance back to an earlier iterate (within the last eight, the start included) exactly equal to <paramref name="current"/>, or null.</summary>
    internal static int? CycleLength(double start, List<IterationRecord> history, double current)
    {
        for (var back = 1; back <= 8; back++)
        {
            var index = history.Count - 1 - back;
            if (index < -1) return null;
            var earlier = index >= 0 ? history[index].Value : start;
            if (earlier == current) return back;
        }
        return null;
    }

    /// <summary>The secant method. A starting point where f is exactly zero is returned as the root; a small step is accepted only once it is certified (see <see cref="Certify"/>).</summary>
    public static NumericalOutcome<double> Secant(Func<double, double> f, double first, double second, NumericalTolerance tolerance, NumericalBudget budget)
    {
        const string method = "secant";
        if (Outcomes.Validate(tolerance, budget) is { } problem) return NumericalOutcome<double>.Refused(NumericalStatus.InvalidArgument, method, problem, tolerance);
        if (!double.IsFinite(first) || !double.IsFinite(second) || first == second) return NumericalOutcome<double>.Refused(NumericalStatus.InvalidArgument, method, "The two starting points must be finite and different.", tolerance);
        var probe = new Probe(f, budget.MaximumEvaluations);
        var history = new List<IterationRecord>();
        double x0 = first, x1 = second;
        try
        {
            var f0 = probe.Eval(x0);
            if (f0 == 0) return Outcomes.Result(NumericalStatus.Converged, x0, method, 0, probe.Count, 0, NumericalErrorKind.Exact, 0, history, tolerance);
            var f1 = probe.Eval(x1);
            if (f1 == 0) return Outcomes.Result(NumericalStatus.Converged, x1, method, 0, probe.Count, 0, NumericalErrorKind.Exact, 0, history, tolerance);
            var startResidual = Math.Max(Math.Abs(f0), Math.Abs(f1));
            double previousCorrection = double.NaN, previousRatio = double.NaN;
            for (var i = 1; i <= budget.MaximumIterations; i++)
            {
                if (f1 == f0) return Outcomes.Result(NumericalStatus.Stagnated, x1, method, i, probe.Count, double.NaN, NumericalErrorKind.None, Math.Abs(f1), history, tolerance, "Two successive values were equal and not zero, so the secant line is horizontal and does not meet the axis.");
                var correction = f1 * (x1 - x0) / (f1 - f0);
                var next = x1 - correction;
                var step = Math.Abs(next - x1);
                x0 = x1; f0 = f1; x1 = next;
                if (!double.IsFinite(x1)) return Outcomes.Result(NumericalStatus.Diverged, x1, method, i, probe.Count, double.NaN, NumericalErrorKind.None, double.NaN, history, tolerance, "The iterate left the finite range.");
                f1 = probe.Eval(x1);
                history.Add(new(i, x1, step, Math.Abs(f1)));
                if (f1 == 0) return Outcomes.Result(NumericalStatus.Converged, x1, method, i, probe.Count, 0, NumericalErrorKind.Exact, 0, history, tolerance);
                var magnitude = Math.Abs(correction);
                var ratio = previousCorrection > 0 ? magnitude / previousCorrection : double.NaN;
                if (tolerance.Met(step, x1))
                {
                    // The last two iterates already bracket a root when their values differ in sign; it lies within the step of x1.
                    if (Math.Sign(f0) != Math.Sign(f1) && step <= tolerance.Threshold(x1)) return Outcomes.Result(NumericalStatus.Converged, x1, method, i, probe.Count, step, NumericalErrorKind.Bound, Math.Abs(f1), history, tolerance);
                    if (Certify(probe, method, i, x1, f1, step, magnitude, ratio, previousRatio, startResidual, history, tolerance) is { } settled) return settled;
                }
                previousRatio = ratio;
                previousCorrection = magnitude;
            }
        }
        catch (Exception e) when (e is BudgetExceededException or NonFiniteValueException) { return Outcomes.Stopped(e, method, probe, history, tolerance, x1); }
        return Outcomes.Result(NumericalStatus.MaxIterations, x1, method, history.Count, probe.Count, history[^1].Error, NumericalErrorKind.Estimate, history[^1].Residual, history, tolerance, "The iteration limit was reached before a root was certified within the tolerance.");
    }

    /// <summary>Iterates x = g(x). The residual reported is |g(x) - x|; convergence is not guaranteed unless g is a contraction near the fixed point.</summary>
    public static NumericalOutcome<double> FixedPoint(Func<double, double> g, double start, NumericalTolerance tolerance, NumericalBudget budget)
    {
        const string method = "fixed-point";
        if (Outcomes.Validate(tolerance, budget) is { } problem) return NumericalOutcome<double>.Refused(NumericalStatus.InvalidArgument, method, problem, tolerance);
        if (!double.IsFinite(start)) return NumericalOutcome<double>.Refused(NumericalStatus.InvalidArgument, method, "The starting point must be finite.", tolerance);
        var probe = new Probe(g, budget.MaximumEvaluations);
        var history = new List<IterationRecord>();
        var x = start;
        double previousStep = double.PositiveInfinity;
        var growth = 0;
        try
        {
            for (var i = 1; i <= budget.MaximumIterations; i++)
            {
                var next = probe.Eval(x);
                var step = Math.Abs(next - x);
                history.Add(new(i, next, step, step));
                x = next;
                if (tolerance.Met(step, x)) return Outcomes.Result(NumericalStatus.Converged, x, method, i, probe.Count, step, NumericalErrorKind.Estimate, step, history, tolerance);
                growth = step > previousStep ? growth + 1 : 0;
                if (growth >= 25) return Outcomes.Result(NumericalStatus.Diverged, x, method, i, probe.Count, step, NumericalErrorKind.None, step, history, tolerance, "The step grew for 25 consecutive iterations, so the map is not contracting here.");
                previousStep = step;
            }
        }
        catch (Exception e) when (e is BudgetExceededException or NonFiniteValueException) { return Outcomes.Stopped(e, method, probe, history, tolerance, x); }
        return Outcomes.Result(NumericalStatus.MaxIterations, x, method, history.Count, probe.Count, history[^1].Error, NumericalErrorKind.Estimate, history[^1].Residual, history, tolerance, "The iteration limit was reached before the step fell below the tolerance.");
    }

    /// <summary>
    /// Finds roots on an interval by sampling for sign changes and polishing each with Brent's method. A root of even multiplicity does not change
    /// sign, so it is found only if a sample lands on it exactly; the diagnostic says so whenever the scan is not conclusive.
    /// </summary>
    public static NumericalOutcome<ImmutableArray<double>> Scan(Func<double, double> f, double lower, double upper, int samples, NumericalTolerance tolerance, NumericalBudget budget)
    {
        const string method = "sign-change scan with brent";
        if (Outcomes.Validate(tolerance, budget) is { } problem) return NumericalOutcome<ImmutableArray<double>>.Refused(NumericalStatus.InvalidArgument, method, problem, tolerance);
        if (!double.IsFinite(lower) || !double.IsFinite(upper) || lower >= upper || samples < 2 || samples > 1_000_000) return NumericalOutcome<ImmutableArray<double>>.Refused(NumericalStatus.InvalidArgument, method, "The interval must be finite with lower < upper and between 2 and 1,000,000 samples.", tolerance);
        var probe = new Probe(f, budget.MaximumEvaluations);
        var roots = new List<double>();
        var skipped = 0;
        var rejected = 0;
        var touching = new List<(double X, double Value)>();
        try
        {
            var step = (upper - lower) / (samples - 1);
            var x0 = lower;
            var f0 = Safe(probe, x0, ref skipped);
            double xBefore = double.NaN, fBefore = double.NaN;
            if (f0 == 0) roots.Add(x0);
            for (var i = 1; i < samples; i++)
            {
                var x1 = i == samples - 1 ? upper : lower + i * step;
                var f1 = Safe(probe, x1, ref skipped);
                // A local minimum of |f| with no sign change may be a root of even multiplicity. It is listed, not claimed.
                if (!double.IsNaN(fBefore) && !double.IsNaN(f0) && !double.IsNaN(f1) && f0 != 0 && Math.Abs(f0) < Math.Abs(fBefore) && Math.Abs(f0) < Math.Abs(f1) && Math.Sign(fBefore) == Math.Sign(f0) && Math.Sign(f0) == Math.Sign(f1) && touching.Count < 5)
                {
                    var refined = Optimizers.GoldenSection(t => Math.Abs(f(t)), xBefore, x1, new NumericalTolerance(1e-12, 1e-12), new NumericalBudget(200, 500));
                    if (refined.Status == NumericalStatus.Converged && double.IsFinite(refined.Residual) && refined.Residual <= 1e-6 * Math.Max(Math.Abs(fBefore), Math.Abs(f1))) touching.Add((refined.Value, refined.Residual));
                }
                xBefore = x0; fBefore = f0;
                if (f1 == 0) roots.Add(x1);
                else if (!double.IsNaN(f0) && !double.IsNaN(f1) && f0 != 0 && Math.Sign(f0) != Math.Sign(f1))
                {
                    var polished = Brent(f, x0, x1, tolerance, budget with { MaximumEvaluations = Math.Max(1, budget.MaximumEvaluations - probe.Count) });
                    if (polished.Converged) roots.Add(polished.Value);
                    else if (polished.Status == NumericalStatus.NoBracket && double.IsFinite(polished.Value)) rejected++;
                }
                x0 = x1; f0 = f1;
            }
        }
        catch (BudgetExceededException) { return new(NumericalStatus.EvaluationLimit, [.. roots.Distinct()], method, 0, probe.Count, double.NaN, NumericalErrorKind.None, double.NaN, [], tolerance, "The evaluation limit was reached during the scan; the roots listed are those found so far."); }
        var distinct = roots.OrderBy(static r => r).Aggregate(new List<double>(), (list, r) => { if (list.Count == 0 || Math.Abs(r - list[^1]) > tolerance.Threshold(r) * 10) list.Add(r); return list; });
        var note = $"Sample spacing {(upper - lower) / (samples - 1):G3}. Roots of even multiplicity, and pairs of roots closer than the spacing, are not detected by a sign scan."
            + (touching.Count > 0 ? " |f| dips to nearly zero without changing sign near " + string.Join(", ", touching.Select(t => $"{t.X:G8} (|f| = {t.Value:G2})")) + ": a possible root of even multiplicity, not counted as a root." : "")
            + (rejected > 0 ? $" {rejected} sign change(s) were poles or jumps, not roots, and were left out." : "")
            + (skipped > 0 ? $" {skipped} sample point(s) were not finite and were skipped." : "");
        var residual = distinct.Count == 0 ? 0 : distinct.Max(r => Math.Abs(f(r)));
        return new(NumericalStatus.Converged, [.. distinct], method, samples, probe.Count, double.NaN, NumericalErrorKind.None, residual, [], tolerance, note);
    }

    private static double Safe(Probe probe, double x, ref int skipped)
    {
        try { return probe.Eval(x); }
        catch (NonFiniteValueException) { skipped++; return double.NaN; }
    }

    /// <summary>Chooses a method from what the caller supplied: a bracket gets Brent, otherwise Newton from the start point with a secant fallback.</summary>
    public static NumericalOutcome<double> Solve(Func<double, double> f, Func<double, double>? derivative, double? lower, double? upper, double? start, NumericalTolerance tolerance, NumericalBudget budget)
    {
        if (lower is { } l && upper is { } u)
        {
            var bracketed = Brent(f, l, u, tolerance, budget);
            if (bracketed.Status != NumericalStatus.NoBracket) return bracketed;
            return bracketed with { Diagnostic = bracketed.Diagnostic + " Supply a starting point instead to use an open method." };
        }
        var x0 = start ?? lower ?? upper;
        if (x0 is not { } point) return NumericalOutcome<double>.Refused(NumericalStatus.InvalidArgument, "dispatch", "A bracket or a starting point is required.", tolerance);
        var newton = Newton(f, derivative, point, tolerance, budget);
        if (newton.Converged) return newton;
        var secant = Secant(f, point, point + Math.Max(1e-3, Math.Abs(point) * 1e-3), tolerance, budget);
        return secant.Converged ? secant with { Diagnostic = "Newton did not converge (" + newton.Status + "); the secant method did." } : newton;
    }
}
