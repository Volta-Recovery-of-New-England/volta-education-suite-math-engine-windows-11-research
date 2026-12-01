namespace VoltaMathEngine.NumericalMethods;

public enum DifferenceScheme { Forward, Backward, Central }

/// <summary>Finite-difference derivatives. Step sizes balance truncation against rounding error and are reported, never hidden.</summary>
public static class FiniteDifferences
{
    private const double Eps = 2.220446049250313e-16;

    /// <summary>The relative disagreement between extrapolation levels above which Richardson does not claim convergence. Named here and quoted in the diagnostic.</summary>
    private const double SettledRelativeError = 1e-6;

    /// <summary>The step that balances truncation and rounding for a scheme of the given order: eps^(1/(order+1)) scaled to the point.</summary>
    public static double DefaultStep(double x, DifferenceScheme scheme)
        => (scheme == DifferenceScheme.Central ? 6.055454452393343e-6 : 1.4901161193847656e-8) * Math.Max(1, Math.Abs(x));

    public static NumericalOutcome<double> First(Func<double, double> f, double x, DifferenceScheme scheme, double? step = null)
    {
        var method = $"{scheme.ToString().ToLowerInvariant()} difference, order {(scheme == DifferenceScheme.Central ? 2 : 1)}";
        var h = step ?? DefaultStep(x, scheme);
        if (!double.IsFinite(x) || !double.IsFinite(h) || h <= 0) return NumericalOutcome<double>.Refused(NumericalStatus.InvalidArgument, method, "The point must be finite and the step positive.");
        var probe = new Probe(f, 4);
        try
        {
            var value = scheme switch
            {
                DifferenceScheme.Forward => (probe.Eval(x + h) - probe.Eval(x)) / h,
                DifferenceScheme.Backward => (probe.Eval(x) - probe.Eval(x - h)) / h,
                _ => (probe.Eval(x + h) - probe.Eval(x - h)) / (2 * h)
            };
            return new(NumericalStatus.Converged, value, method, 1, probe.Count, double.NaN, NumericalErrorKind.None, double.NaN, [], default, $"Step h = {h:G6}. No error figure is claimed for a single difference; use Richardson extrapolation for an estimate.");
        }
        catch (NonFiniteValueException e) { return NumericalOutcome<double>.Refused(NumericalStatus.NonFinite, method, $"The function was not finite at {e.At:G17}."); }
    }

    public static NumericalOutcome<double> Second(Func<double, double> f, double x, double? step = null)
    {
        const string method = "central second difference, order 2";
        var h = step ?? 1.220703125e-4 * Math.Max(1, Math.Abs(x));
        if (!double.IsFinite(x) || !double.IsFinite(h) || h <= 0) return NumericalOutcome<double>.Refused(NumericalStatus.InvalidArgument, method, "The point must be finite and the step positive.");
        var probe = new Probe(f, 6);
        try
        {
            var value = (probe.Eval(x + h) - 2 * probe.Eval(x) + probe.Eval(x - h)) / (h * h);
            // At a corner the second difference grows like 1/h; at a smooth point it is the same at half the step.
            var finer = (probe.Eval(x + h / 2) - 2 * probe.Eval(x) + probe.Eval(x - h / 2)) / (h * h / 4);
            if (Math.Abs(value - finer) > 0.05 * Math.Max(Math.Max(Math.Abs(value), Math.Abs(finer)), 1))
                return new(NumericalStatus.Stagnated, finer, method, 1, probe.Count, Math.Abs(value - finer), NumericalErrorKind.Estimate, double.NaN, [], default, $"The second difference changed from {value:G6} to {finer:G6} when the step was halved, so there is no stable second derivative here (a corner, a jump, a pole or noise).");
            return new(NumericalStatus.Converged, value, method, 1, probe.Count, double.NaN, NumericalErrorKind.None, double.NaN, [], default, $"Step h = {h:G6}.");
        }
        catch (NonFiniteValueException e) { return NumericalOutcome<double>.Refused(NumericalStatus.NonFinite, method, $"The function was not finite at {e.At:G17}."); }
    }

    /// <summary>Central first derivative with a wider stencil: accuracy order 2, 4 or 6.</summary>
    public static NumericalOutcome<double> FirstHighOrder(Func<double, double> f, double x, int accuracyOrder, double? step = null)
    {
        var method = $"central difference, order {accuracyOrder}";
        double[][] stencils =
        [
            [-1.0 / 2, 0, 1.0 / 2],
            [1.0 / 12, -2.0 / 3, 0, 2.0 / 3, -1.0 / 12],
            [-1.0 / 60, 3.0 / 20, -3.0 / 4, 0, 3.0 / 4, -3.0 / 20, 1.0 / 60]
        ];
        if (accuracyOrder is not (2 or 4 or 6)) return NumericalOutcome<double>.Refused(NumericalStatus.Unsupported, method, "The supported accuracy orders are 2, 4 and 6.");
        var weights = stencils[accuracyOrder / 2 - 1];
        var half = weights.Length / 2;
        var h = step ?? Math.Pow(Eps, 1.0 / (accuracyOrder + 1)) * Math.Max(1, Math.Abs(x));
        if (!double.IsFinite(x) || !double.IsFinite(h) || h <= 0) return NumericalOutcome<double>.Refused(NumericalStatus.InvalidArgument, method, "The point must be finite and the step positive.");
        var probe = new Probe(f, weights.Length);
        try
        {
            var sum = 0.0;
            for (var k = -half; k <= half; k++) if (weights[k + half] != 0) sum += weights[k + half] * probe.Eval(x + k * h);
            return new(NumericalStatus.Converged, sum / h, method, 1, probe.Count, double.NaN, NumericalErrorKind.None, double.NaN, [], default, $"Step h = {h:G6}.");
        }
        catch (NonFiniteValueException e) { return NumericalOutcome<double>.Refused(NumericalStatus.NonFinite, method, $"The function was not finite at {e.At:G17}."); }
    }

    /// <summary>
    /// Ridders' extrapolation: central differences at shrinking steps are combined in a Neville tableau, which both raises the order and gives an
    /// error estimate from the disagreement between neighbouring entries.
    /// </summary>
    public static NumericalOutcome<double> Richardson(Func<double, double> f, double x, double initialStep, NumericalBudget budget)
    {
        // A step that reaches past the function's domain or overflows it says nothing about the derivative at x, so the step is shrunk and the run repeated.
        var outcome = RichardsonOnce(f, x, initialStep, budget);
        for (var attempt = 0; attempt < 14 && outcome.Status == NumericalStatus.NonFinite && initialStep > 0 && double.IsFinite(initialStep); attempt++)
        {
            initialStep /= 4;
            var retry = RichardsonOnce(f, x, initialStep, budget);
            outcome = retry.Status == NumericalStatus.NonFinite ? outcome : retry with { Diagnostic = $"The first step left the function's domain; the run used an initial step of {initialStep:G3}. " + retry.Diagnostic };
            if (retry.Status != NumericalStatus.NonFinite) break;
        }
        // A step wider than the distance to a nearby pole straddles it and looks like a jump; a smaller step that converges shows the point is smooth.
        if (outcome.Status == NumericalStatus.Stagnated && outcome.Diagnostic?.Contains("corner", StringComparison.Ordinal) == true && initialStep > 0)
        {
            var step = initialStep;
            for (var attempt = 0; attempt < 12; attempt++)
            {
                step /= 4;
                var retry = RichardsonOnce(f, x, step, budget);
                if (retry.Status == NumericalStatus.Converged) return retry with { Diagnostic = $"A wide first step straddled a steep region; the run used an initial step of {step:G3}. " + retry.Diagnostic };
            }
        }
        return outcome;
    }

    private static NumericalOutcome<double> RichardsonOnce(Func<double, double> f, double x, double initialStep, NumericalBudget budget)
    {
        const string method = "ridders extrapolation";
        if (!double.IsFinite(x) || !double.IsFinite(initialStep) || initialStep <= 0) return NumericalOutcome<double>.Refused(NumericalStatus.InvalidArgument, method, "The point must be finite and the initial step positive.");
        const int table = 10;
        const double shrink = 1.4, safe = 2.0;
        var probe = new Probe(f, budget.MaximumEvaluations);
        var a = new double[table, table];
        var best = double.NaN;
        var error = double.PositiveInfinity;
        var h = initialStep;
        var history = new List<IterationRecord>();
        try
        {
            a[0, 0] = (probe.Eval(x + h) - probe.Eval(x - h)) / (2 * h);
            best = a[0, 0];
            for (var i = 1; i < table; i++)
            {
                h /= shrink;
                a[0, i] = (probe.Eval(x + h) - probe.Eval(x - h)) / (2 * h);
                var factor = shrink * shrink;
                for (var j = 1; j <= i; j++)
                {
                    a[j, i] = (a[j - 1, i] * factor - a[j - 1, i - 1]) / (factor - 1);
                    factor *= shrink * shrink;
                    var candidate = Math.Max(Math.Abs(a[j, i] - a[j - 1, i]), Math.Abs(a[j, i] - a[j - 1, i - 1]));
                    if (candidate <= error) { error = candidate; best = a[j, i]; }
                }
                history.Add(new(i, best, error, double.NaN));
                if (Math.Abs(a[i, i] - a[i - 1, i - 1]) >= safe * error) break;
            }
            // Central differences cannot see a corner: |x| at 0 gives 0 from every step. The one-sided slopes can. At a smooth point their difference
            // shrinks with h; at a corner it does not.
            // The centre value is not needed by a central difference, so a point where f is undefined but has a limit (sin x / x at 0) is not an obstacle; the check is skipped there.
            double centre;
            try { centre = probe.Eval(x); } catch (NonFiniteValueException) { centre = double.NaN; }
            double OneSidedGap(double step) => Math.Abs((probe.Eval(x + step) - centre) / step - (centre - probe.Eval(x - step)) / step);
            var gap = double.IsNaN(centre) ? 0 : OneSidedGap(h);
            var halfGap = double.IsNaN(centre) ? 0 : OneSidedGap(h / 2);
            if (gap > 1e-6 * Math.Max(Math.Abs(best), 1) && halfGap > 0.75 * gap)
                return new(NumericalStatus.Stagnated, best, method, history.Count, probe.Count, gap, NumericalErrorKind.Estimate, double.NaN, [.. history], default,
                    $"The forward and backward slopes differ by {gap:G3} and do not close as the step shrinks, so the function has a corner, jump or pole here and no derivative exists.");
        }
        catch (Exception e) when (e is BudgetExceededException or NonFiniteValueException) { return Outcomes.Stopped(e, method, probe, history, default, best); }
        // An error figure that is large next to the value means the extrapolation levels never agreed: a kink, a pole or a noisy function. That is not convergence.
        var settled = double.IsFinite(error) && error <= SettledRelativeError * Math.Max(Math.Abs(best), 1);
        var status = settled ? NumericalStatus.Converged : NumericalStatus.Stagnated;
        return new(status, best, method, history.Count, probe.Count, error, NumericalErrorKind.Estimate, double.NaN, [.. history], default,
            settled ? "The error figure is the disagreement between extrapolation levels; it is an estimate, not a bound."
                    : $"The extrapolation levels disagree by {error:G3} (more than {SettledRelativeError:G1} relative to the value), so no reliable derivative exists at this point (a kink, a pole, a very steep region or noise).");
    }

    /// <summary>Gradient by central differences, one coordinate at a time.</summary>
    public static NumericalOutcome<double[]> Gradient(Func<double[], double> f, double[] point, double? step = null)
    {
        const string method = "central-difference gradient";
        if (point.Length == 0 || point.Any(static v => !double.IsFinite(v))) return NumericalOutcome<double[]>.Refused(NumericalStatus.InvalidArgument, method, "The point must be non-empty and finite.");
        var gradient = new double[point.Length];
        var evaluations = 0;
        try
        {
            for (var i = 0; i < point.Length; i++)
            {
                var h = step ?? 6.055454452393343e-6 * Math.Max(1, Math.Abs(point[i]));
                var up = (double[])point.Clone(); up[i] += h;
                var down = (double[])point.Clone(); down[i] -= h;
                var fu = f(up); var fd = f(down);
                evaluations += 2;
                if (!double.IsFinite(fu) || !double.IsFinite(fd)) return NumericalOutcome<double[]>.Refused(NumericalStatus.NonFinite, method, $"The function was not finite near coordinate {i}.");
                gradient[i] = (fu - fd) / (2 * h);
            }
        }
        catch (Exception e) when (e is not OutOfMemoryException) { return NumericalOutcome<double[]>.Refused(NumericalStatus.InvalidArgument, method, e.Message); }
        return new(NumericalStatus.Converged, gradient, method, 1, evaluations, double.NaN, NumericalErrorKind.None, double.NaN, [], default);
    }
}
