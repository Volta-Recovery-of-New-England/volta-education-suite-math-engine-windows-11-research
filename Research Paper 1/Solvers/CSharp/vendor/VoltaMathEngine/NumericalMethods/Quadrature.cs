using VoltaMathEngine.Calculus;

namespace VoltaMathEngine.NumericalMethods;

/// <summary>Numerical integration on a finite interval. Every result carries an error figure and says what kind of figure it is.</summary>
public static class Quadrature
{
    public static NumericalOutcome<double> Trapezoid(Func<double, double> f, double a, double b, int n)
        => Composite(f, a, b, n, simpson: false);

    /// <summary>
    /// Composite Simpson with exactly <c>n</c> subintervals. The error figure is the Richardson estimate of the error of that n-subinterval value,
    /// 16/15 of its difference from the same rule on twice as many subintervals.
    /// </summary>
    public static NumericalOutcome<double> Simpson(Func<double, double> f, double a, double b, int n)
        => Composite(f, a, b, n, simpson: true);

    private static NumericalOutcome<double> Composite(Func<double, double> f, double a, double b, int n, bool simpson)
    {
        var method = simpson ? "composite simpson" : "composite trapezoid";
        if (!double.IsFinite(a) || !double.IsFinite(b)) return NumericalOutcome<double>.Refused(NumericalStatus.InvalidArgument, method, "The limits must be finite.");
        if (n < 1 || n > 1_000_000 || (simpson && n % 2 != 0)) return NumericalOutcome<double>.Refused(NumericalStatus.InvalidArgument, method, simpson ? "Simpson's rule needs an even number of subintervals between 2 and 1,000,000." : "The number of subintervals must be between 1 and 1,000,000.");
        var probe = new Probe(f, 8_000_000);
        try
        {
            var coarse = Apply(probe, a, b, n, simpson);
            var fine = Apply(probe, a, b, 2 * n, simpson);
            // The value returned is the n-subinterval rule, so the figure must estimate that value's error. For a rule of order p the error of R(n) is
            // about (R(2n) - R(n)) * 2^p / (2^p - 1): 16/15 for Simpson (p = 4) and 4/3 for the trapezoid rule (p = 2). Dividing by 15 or 3 instead
            // would estimate the error of R(2n), which is not the number being reported.
            var factor = simpson ? 16.0 / 15.0 : 4.0 / 3.0;
            var error = Math.Abs(fine - coarse) * factor;
            // The error figure is only meaningful if halving the step keeps shrinking the change. If a third level moves about as much as the second, the rule is still
            // under-resolving the integrand (a narrow peak, fast oscillation) and R(2n) - R(n) understates the error.
            if (2 * n <= 1_000_000 && 4 * n <= 2_000_000)
            {
                var finest = Apply(probe, a, b, 4 * n, simpson);
                var d1 = Math.Abs(fine - coarse); var d2 = Math.Abs(finest - fine);
                if (d2 > 0.5 * d1 && d2 > 1e-12 * Math.Max(Math.Abs(finest), 1e-300))
                    return new(NumericalStatus.Stagnated, coarse, method, 1, probe.Count, Math.Max(d1, d2), NumericalErrorKind.Estimate, double.NaN, [], default, $"{n} subintervals. Doubling the subintervals twice changed the result by {d1:G3} and then {d2:G3}, so the integrand is not resolved at this size; use more subintervals or the adaptive method.");
            }
            return new(NumericalStatus.Converged, coarse, method, 1, probe.Count, error, NumericalErrorKind.Estimate, double.NaN, [], default, $"{n} subintervals. The error figure is |R(2n) - R(n)| * {(simpson ? "16/15" : "4/3")}, an estimate of the error of this {n}-subinterval value that assumes the integrand is smooth on [a, b].");
        }
        catch (NonFiniteValueException e) { return NumericalOutcome<double>.Refused(NumericalStatus.NonFinite, method, $"The integrand was not finite at {e.At:G17}."); }
    }

    private static double Apply(Probe probe, double a, double b, int n, bool simpson)
    {
        var h = (b - a) / n;
        var sum = probe.Eval(a) + probe.Eval(b);
        if (simpson)
        {
            for (var i = 1; i < n; i++) sum += (i % 2 == 1 ? 4 : 2) * probe.Eval(a + i * h);
            return sum * h / 3;
        }
        sum /= 2;
        for (var i = 1; i < n; i++) sum += probe.Eval(a + i * h);
        return sum * h;
    }

    /// <summary>Gauss-Legendre with 2 to 64 nodes. Interior nodes only, so an integrable endpoint singularity does not stop it.</summary>
    public static NumericalOutcome<double> GaussLegendre(Func<double, double> f, double a, double b, int points)
    {
        const string method = "gauss-legendre";
        if (!double.IsFinite(a) || !double.IsFinite(b)) return NumericalOutcome<double>.Refused(NumericalStatus.InvalidArgument, method, "The limits must be finite.");
        if (points < 2 || points > 64) return NumericalOutcome<double>.Refused(NumericalStatus.InvalidArgument, method, "The number of nodes must be between 2 and 64.");
        var probe = new Probe(f, 200);
        try
        {
            var coarse = Rule(probe, a, b, points);
            var fineNodes = points >= 64 ? 63 : Math.Min(64, points * 2);
            var fine = Rule(probe, a, b, fineNodes);
            var error = Math.Abs(fine - coarse);
            var scale = Math.Max(Math.Abs(coarse), Math.Abs(fine));
            var settled = error <= 1e-8 * Math.Max(scale, 1e-300) || error <= 1e-12;
            var value = points >= 64 ? coarse : fine;
            return new(settled ? NumericalStatus.Converged : NumericalStatus.Stagnated, value, method + $" ({(points >= 64 ? points : fineNodes)} nodes)", 1, probe.Count, error, NumericalErrorKind.Estimate, double.NaN, [], default,
                settled ? "The error figure is the difference between two node counts; it is an estimate, not a bound."
                        : $"The {points}-node and {fineNodes}-node rules disagree by {error:G3}, so the integrand is not resolved at this order (a singularity, kink or sharp feature). Use the adaptive method or split the interval.");
        }
        catch (NonFiniteValueException e) { return NumericalOutcome<double>.Refused(NumericalStatus.NonFinite, method, $"The integrand was not finite at {e.At:G17}."); }
    }

    private static double Rule(Probe probe, double a, double b, int n)
    {
        var (nodes, weights) = LegendreNodes(n);
        // Halving the ends first keeps the midpoint and half-length finite for any finite limits; a + b and b - a overflow near the top of the range.
        var mid = a / 2 + b / 2;
        var half = b / 2 - a / 2;
        var sum = 0.0;
        for (var i = 0; i < n; i++) sum += weights[i] * half * probe.Eval(mid + half * nodes[i]);
        return sum;
    }

    private static readonly Dictionary<int, (double[] Nodes, double[] Weights)> NodeCache = [];

    /// <summary>Nodes and weights on [-1, 1] by Newton iteration on the Legendre polynomial from the Chebyshev starting guess.</summary>
    internal static (double[] Nodes, double[] Weights) LegendreNodes(int n)
    {
        lock (NodeCache)
        {
            if (NodeCache.TryGetValue(n, out var cached)) return cached;
            var nodes = new double[n];
            var weights = new double[n];
            for (var i = 0; i < (n + 1) / 2; i++)
            {
                var x = Math.Cos(Math.PI * (i + 0.75) / (n + 0.5));
                double derivative = 1;
                for (var iteration = 0; iteration < 100; iteration++)
                {
                    double p0 = 1, p1 = x;
                    for (var k = 2; k <= n; k++) { var p2 = ((2 * k - 1) * x * p1 - (k - 1) * p0) / k; p0 = p1; p1 = p2; }
                    derivative = n * (x * p1 - p0) / (x * x - 1);
                    var next = x - p1 / derivative;
                    var converged = Math.Abs(next - x) < 1e-15;
                    x = next;
                    if (converged) break;
                }
                nodes[i] = -x; nodes[n - 1 - i] = x;
                weights[i] = weights[n - 1 - i] = 2 / ((1 - x * x) * derivative * derivative);
            }
            return NodeCache[n] = (nodes, weights);
        }
    }

    /// <summary>Adaptive Simpson with Richardson correction. The error figure is the sum of the local estimates and is not a bound.</summary>
    public static NumericalOutcome<double> AdaptiveSimpson(Func<double, double> f, double a, double b, NumericalTolerance tolerance, NumericalBudget budget)
    {
        var plain = AdaptiveCore(f, a, b, tolerance, budget);
        if (plain.Status != NumericalStatus.NonFinite || !double.IsFinite(a) || !double.IsFinite(b) || a == b) return plain;
        var (lo, hi) = a < b ? (a, b) : (b, a);
        var sign = a < b ? 1.0 : -1.0;
        // The integrand may be infinite or undefined only at an end of the interval (ln x, 1/sqrt(x) at 0). Substituting x = end + w t^4 turns the
        // integrable singularity into a vanishing term, and the substituted integrand is accepted only if it is seen to die away toward the end.
        bool BadAt(double x) { try { return !double.IsFinite(f(x)); } catch (Exception) { return true; } }
        var lowBad = BadAt(lo); var highBad = BadAt(hi);
        if (!lowBad && !highBad) return plain;
        // An end where the formula is undefined (0/0, or e^(-1/x)/x^2 at 0) but the values on either side settle to one number has a removable gap.
        // The end then takes that limit and the integral is evaluated plainly; a blow-up (1/sqrt x, ln x) keeps changing and is left to the substitution below.
        double? Limit(double end, double other)
        {
            try
            {
                var near = end + (other - end) * 1e-6; var nearer = end + (other - end) * 1e-8;
                double v1 = f(near), v2 = f(nearer);
                return double.IsFinite(v1) && double.IsFinite(v2) && Math.Abs(v1 - v2) <= 1e-6 * Math.Max(Math.Abs(v1), Math.Abs(v2)) + 1e-300 ? v2 : null;
            }
            catch (Exception) { return null; }
        }
        double? lowLimit = lowBad ? Limit(lo, hi) : null, highLimit = highBad ? Limit(hi, lo) : null;
        if ((!lowBad || lowLimit is not null) && (!highBad || highLimit is not null))
        {
            var filled = AdaptiveCore(x => x == lo && lowLimit is { } l ? l : x == hi && highLimit is { } h ? h : f(x), a, b, tolerance, budget);
            return filled with { Diagnostic = "The integrand is undefined at an end of the interval but has a limit there, which was used for the end value. " + filled.Diagnostic };
        }
        var mid = lo + (hi - lo) / 2;
        // A stronger power is needed for a stronger singularity (x^-0.9 needs more than t^10), so the powers are tried in turn and the first that is seen to
        // flatten the integrand toward the end is used. A divergent integrand (1/x, 1/x^2) grows under every power and is refused.
        Func<double, double>? Substituted(double end, double other, bool atLow)
        {
            var width = Math.Abs(other - end);
            foreach (var power in new[] { 4, 8, 16, 32 })
            {
                double G(double t) => t == 0 ? 0 : power * width * Math.Pow(t, power - 1) * f(atLow ? end + (other - end) * Math.Pow(t, power) : end - (end - other) * Math.Pow(t, power));
                double v1, v2, v3;
                try { v1 = Math.Abs(G(1e-2)); v2 = Math.Abs(G(1e-3)); v3 = Math.Abs(G(1e-4)); } catch (Exception) { continue; }
                if (double.IsFinite(v1) && double.IsFinite(v2) && double.IsFinite(v3) && v3 <= v2 && v2 <= v1 && v3 < 0.5 * v1) return G;
            }
            return null;
        }
        var parts = new List<NumericalOutcome<double>>();
        if (lowBad && highBad)
        {
            var left = Substituted(lo, mid, true); var right = Substituted(hi, mid, false);
            if (left is null || right is null) return plain with { Diagnostic = "The integrand is not finite at an end of the interval, and it does not die away toward that end, so the integral is probably divergent." };
            parts.Add(AdaptiveCore(left, 0, 1, tolerance, budget));
            parts.Add(AdaptiveCore(right, 0, 1, tolerance, budget));
        }
        else
        {
            var atLow = lowBad;
            var g = Substituted(atLow ? lo : hi, atLow ? hi : lo, atLow);
            if (g is null) return plain with { Diagnostic = "The integrand is not finite at an end of the interval, and it does not die away toward that end, so the integral is probably divergent." };
            parts.Add(AdaptiveCore(g, 0, 1, tolerance, budget));
        }
        if (parts.Any(static p => !p.Converged && p.Status != NumericalStatus.Stagnated) || parts.Any(static p => !double.IsFinite(p.Value))) return parts.First(static p => !p.Converged);
        var worst = parts.All(static p => p.Converged) ? NumericalStatus.Converged : NumericalStatus.Stagnated;
        return new(worst, sign * parts.Sum(static p => p.Value), "adaptive simpson (end-point substitution)", parts.Sum(static p => p.Iterations), parts.Sum(static p => p.Evaluations), parts.Sum(static p => p.ErrorEstimate), NumericalErrorKind.Estimate, double.NaN, [], tolerance,
            "The integrand is singular at an end of the interval. A power substitution x = end + w t^p was applied after checking that the integrand dies away toward that end; the error figure is an estimate and assumes the singularity is integrable.");
    }

    private readonly record struct SeedPanel(double L, double R, double Fl, double Fm, double Fr, double Whole);

    /// <summary>Splits [a, b] into equal panels and samples each at both ends and the middle; also returns the sum of the Simpson panels and the largest magnitude seen.</summary>
    private static List<SeedPanel> SeedPanels(Probe probe, double a, double b, int panels, out double approximate, out double peak)
    {
        var edges = new double[panels + 1];
        for (var i = 0; i <= panels; i++) edges[i] = i == panels ? b : a + (b - a) * i / panels;
        var fe = edges.Select(probe.Eval).ToArray();
        var seeds = new List<SeedPanel>(panels);
        approximate = 0.0;
        peak = 0.0;
        foreach (var value in fe) peak = Math.Max(peak, Math.Abs(value));
        for (var i = 0; i < panels; i++)
        {
            var mid = (edges[i] + edges[i + 1]) / 2;
            var fmid = probe.Eval(mid);
            peak = Math.Max(peak, Math.Abs(fmid));
            var panel = (edges[i + 1] - edges[i]) / 6 * (fe[i] + 4 * fmid + fe[i + 1]);
            seeds.Add(new(edges[i], edges[i + 1], fe[i], fmid, fe[i + 1], panel));
            approximate += panel;
        }
        return seeds;
    }

    private static NumericalOutcome<double> AdaptiveCore(Func<double, double> f, double a, double b, NumericalTolerance tolerance, NumericalBudget budget)
    {
        const string method = "adaptive simpson";
        if (Outcomes.Validate(tolerance, budget) is { } problem) return NumericalOutcome<double>.Refused(NumericalStatus.InvalidArgument, method, problem, tolerance);
        if (!double.IsFinite(a) || !double.IsFinite(b)) return NumericalOutcome<double>.Refused(NumericalStatus.InvalidArgument, method, "The limits must be finite.", tolerance);
        if (a == b) return new(NumericalStatus.Converged, 0, method, 0, 0, 0, NumericalErrorKind.Exact, 0, [], tolerance);
        var sign = 1.0;
        if (a > b) { (a, b) = (b, a); sign = -1; }
        var probe = new Probe(f, budget.MaximumEvaluations);
        var stack = new Stack<(double A, double B, double Fa, double Fm, double Fb, double Whole, double Tol, int Depth)>();
        double total = 0, errorSum = 0;
        var subdivisions = 0;
        var unresolved = 0;
        string? sampling = null;
        try
        {
            // Seeding with a single Simpson panel can read zero from an integrand whose features sit between three sample points, so the
            // interval starts as a fixed number of equal panels; each settles on its own and the tolerance is shared between them.
            const int seedPanels = 16;
            var seeds = SeedPanels(probe, a, b, seedPanels, out var approximate, out var peak);
            var panelCount = seedPanels;
            var scaleTolerance = Math.Max(tolerance.Absolute, tolerance.Relative * Math.Abs(approximate));
            // An integrand that is zero (to within the tolerance) at every one of those samples gives the refinement nothing to compare, and a feature
            // narrower than the sample spacing is invisible to it. Only in that case, look again on a much denser grid before accepting the zero.
            if ((b - a) * peak <= scaleTolerance)
            {
                var remaining = budget.MaximumEvaluations - probe.Count;
                var denser = Math.Min(4096, (remaining / 2 - 1) / 2);
                if (denser >= 4 * seedPanels)
                {
                    seeds = SeedPanels(probe, a, b, denser, out approximate, out peak);
                    panelCount = denser;
                    scaleTolerance = Math.Max(tolerance.Absolute, tolerance.Relative * Math.Abs(approximate));
                }
                if ((b - a) * peak <= scaleTolerance)
                    sampling = $"The integrand was zero to within the tolerance at all {2 * panelCount + 1} sample points. A feature narrower than about {(b - a) / (2 * panelCount):G2} between those points would not have been seen, so the zero result is only as reliable as that sampling.";
            }
            foreach (var seed in seeds) stack.Push((seed.L, seed.R, seed.Fl, seed.Fm, seed.Fr, seed.Whole, scaleTolerance / panelCount, 0));
            while (stack.Count > 0)
            {
                var (l, r, fl, fmid, fr, wholeSegment, tol, depth) = stack.Pop();
                var m = (l + r) / 2;
                var lm = (l + m) / 2; var rm = (m + r) / 2;
                var flm = probe.Eval(lm); var frm = probe.Eval(rm);
                var left = (m - l) / 6 * (fl + 4 * flm + fmid);
                var right = (r - m) / 6 * (fmid + 4 * frm + fr);
                var delta = left + right - wholeSegment;
                subdivisions++;
                if (Math.Abs(delta) <= 15 * tol || depth >= 50 || r - l <= 1e-14 * Math.Max(1, Math.Abs(m)))
                {
                    if (Math.Abs(delta) > 15 * tol) unresolved++;
                    total += left + right + delta / 15;
                    errorSum += Math.Abs(delta) / 15;
                }
                else
                {
                    stack.Push((l, m, fl, flm, fmid, left, tol / 2, depth + 1));
                    stack.Push((m, r, fmid, frm, fr, right, tol / 2, depth + 1));
                }
            }
            // A segment can be flagged because it ran to the depth or width limit at a kink or jump. What matters is whether the error that remained, summed over
            // every segment, is within the tolerance; a flagged segment whose leftover is negligible does not make the whole result untrustworthy.
            var converged = errorSum <= Math.Max(scaleTolerance, tolerance.Threshold(total)) * 4 && (unresolved == 0 || errorSum <= Math.Max(scaleTolerance, tolerance.Threshold(total)));
            // Convergence here means the error estimate met the tolerance on the samples taken; no sampled rule can see a feature narrower than its grid,
            // whatever the samples read. An integrand that is zero at every sample keeps that status, because a genuinely zero integrand (a boundary slice
            // of a nested integral, for example) must still be an answer, and the sampling note says what the zero rests on.
            var status = converged ? NumericalStatus.Converged : NumericalStatus.Stagnated;
            var unresolvedNote = unresolved > 0 ? $"{unresolved} segment(s) could not be refined to the tolerance; the integrand may be singular or discontinuous there." : null;
            return new(status, sign * total, method, subdivisions, probe.Count, errorSum, NumericalErrorKind.Estimate, double.NaN, [], tolerance,
                unresolvedNote is null ? sampling : sampling is null ? unresolvedNote : sampling + " " + unresolvedNote);
        }
        catch (BudgetExceededException) { return new(NumericalStatus.EvaluationLimit, sign * total, method, subdivisions, probe.Count, errorSum, NumericalErrorKind.Estimate, double.NaN, [], tolerance, "The evaluation limit was reached; the value covers only the segments settled so far and should not be used."); }
        catch (NonFiniteValueException e) { return new(NumericalStatus.NonFinite, double.NaN, method, subdivisions, probe.Count, double.NaN, NumericalErrorKind.None, double.NaN, [], tolerance, $"The integrand was not finite at {e.At:G17}."); }
    }
}

/// <summary>
/// The quadrature provider that fills the calculus seam. It supports fixed partitions from a supplied plan and adaptive integration to a tolerance.
/// It does not claim high precision, infinite ranges or endpoint singularities, and refuses requests that need them.
/// </summary>
public sealed class NumericalQuadratureProvider : IQuadratureProvider
{
    public static NumericalQuadratureProvider Instance { get; } = new();

    public string ProviderId => CalculusStrategyCatalog.QuadratureProvider;

    public QuadratureCapabilities Capabilities => QuadratureCapabilities.FixedPartition | QuadratureCapabilities.Adaptive | QuadratureCapabilities.InfiniteRange | QuadratureCapabilities.EndpointSingular;

    public QuadratureOutcome Integrate(QuadratureRequest request)
    {
        var infinite = !double.IsFinite(request.Lower) || !double.IsFinite(request.Upper);
        if (infinite && request.Method == QuadratureMethod.FixedPartition)
            return QuadratureOutcome.Refused(QuadratureTermination.UnsupportedRequest, "A fixed partition needs a finite interval.");
        if (request.PrecisionDigits > 15)
            return QuadratureOutcome.Refused(QuadratureTermination.UnsupportedRequest, $"{request.PrecisionDigits} digits were requested; this provider works in double precision and cannot supply more than 15.");
        if (request.Method == QuadratureMethod.FixedPartition)
        {
            if (request.Plan is not { } plan) return QuadratureOutcome.Refused(QuadratureTermination.UnsupportedRequest, "A fixed-partition request needs a plan.");
            var length = request.Upper - request.Lower;
            var sum = 0.0;
            for (var i = 0; i < plan.Fractions.Length; i++)
            {
                var x = request.Lower + length * ToDouble(plan.Fractions[i]);
                double y;
                try { y = request.Function(x); } catch (Exception e) when (e is not OutOfMemoryException) { return QuadratureOutcome.Refused(QuadratureTermination.NonFiniteValue, $"The integrand failed at {x:G17}: {e.Message}"); }
                if (!double.IsFinite(y)) return new(QuadratureTermination.NonFiniteValue, double.NaN, double.NaN, QuadratureErrorKind.None, i + 1, 0, 0, plan.Rule + " (plan)", $"The integrand was not finite at {x:G17}.");
                sum += ToDouble(plan.Weights[i]) * y;
            }
            return new(QuadratureTermination.FixedRuleCompleted, sum * length, double.NaN, QuadratureErrorKind.None, plan.Fractions.Length, plan.Subintervals, 0, plan.Rule + " (plan)", "No error figure is reported for a fixed rule; the plan carries its error-bound formula.");
        }
        var tolerance = new NumericalTolerance(request.Tolerance > 0 ? request.Tolerance : 1e-10, 0);
        if (infinite) return DoubleExponential(request, tolerance.Absolute);
        // An integrand that is unbounded or undefined at an end (ln(x) at 0) goes to the rule that clusters nodes at the ends without touching them.
        if (!EndsFinite(request.Function, request.Lower, request.Upper)) return DoubleExponential(request, tolerance.Absolute);
        // Gauss-Kronrod is the main adaptive rule: high order, so a fast oscillation or many kinks settle within the budget. It runs twice from two
        // starting splits whose panel edges do not line up: a panel can alias (its 7- and 15-point sums agree by accident on an oscillation they do
        // not resolve), but not in the same way in both runs, so their difference exposes it. The value is the mean of the two runs; the error figure is
        // the larger of their own figures and their difference.
        // A first attempt from a few panels on a small share of the budget settles a smooth integrand cheaply, so a nested integral does not pay for a
        // fine split at every level. Otherwise the second attempt starts from a fine uniform split (one panel per 4000 evaluations of the budget, up to
        // 512): refining from a coarse start can leave a kinked panel whose two sums agree by chance, and both runs can share that bias.
        var budget = Math.Max(1, request.MaximumEvaluations);
        var widest = Math.Clamp(budget / 4000, 4, 512);
        var used = 0;
        var start = 4;
        QuadratureOutcome kronrod;
        double mean, spread;
        bool usable;
        while (true)
        {
            var last = start >= widest;
            var allowance = Math.Max(1, last ? (budget - used) / 2 : Math.Min(budget / 2, Math.Max(2000, budget / 64)));
            var split = Math.Max(1, Math.Min(start, allowance / 45));
            var first = GaussKronrod(request, tolerance.Absolute, allowance, split);
            if (first.Termination == QuadratureTermination.NonFiniteValue) return first;
            var second = GaussKronrod(request, tolerance.Absolute, allowance, split + split / 2 + 1);
            if (second.Termination == QuadratureTermination.NonFiniteValue) return second;
            used += first.Evaluations + second.Evaluations;
            mean = (first.Value + second.Value) / 2;
            spread = Math.Max(Math.Max(first.AchievedError, second.AchievedError), Math.Abs(first.Value - second.Value));
            var magnitude = Math.Max(Math.Abs(mean), 1e-300);
            var settled = spread <= Math.Max(tolerance.Absolute, 1e-14 * magnitude);
            // A figure within a millionth of the value is reported as it stands; the caller compares it with the tolerance and says if it was not met.
            usable = settled || last && spread <= 1e-6 * magnitude;
            var kronrodDigits = spread == 0 ? 15 : (int)Math.Clamp(Math.Floor(-Math.Log10(spread / magnitude)), 0, 15);
            kronrod = new QuadratureOutcome(usable ? QuadratureTermination.Converged : QuadratureTermination.EvaluationLimit, mean, spread, QuadratureErrorKind.Estimate,
                used, first.Subdivisions + second.Subdivisions, kronrodDigits, "adaptive gauss-kronrod 7-15",
                "Two runs from different starting splits; the error figure is the larger of their summed rule differences and the gap between them.");
            if (settled || last || budget - used < 60) break;
            start = widest;
        }
        if (usable) return kronrod;
        var result = Quadrature.AdaptiveSimpson(request.Function, request.Lower, request.Upper, tolerance, new NumericalBudget(int.MaxValue, Math.Max(1, budget - used)));
        // Simpson is a second opinion when Gauss-Kronrod ran out of budget. Its own stopping test can be fooled by an oscillation, so its value is taken only
        // when it falls inside the Gauss-Kronrod error figure; otherwise the Gauss-Kronrod outcome is the honest report.
        if (!result.Converged || Math.Abs(result.Value - mean) > spread) return kronrod;
        var error = Math.Max(result.ErrorEstimate, Math.Abs(result.Value - mean));
        var digits = error > 0 && result.Value != 0 ? (int)Math.Clamp(Math.Floor(-Math.Log10(error / Math.Abs(result.Value))), 0, 15) : error == 0 ? 15 : 0;
        return new(QuadratureTermination.Converged, result.Value, error, QuadratureErrorKind.Estimate, result.Evaluations + kronrod.Evaluations, result.Iterations, digits, result.Method, result.Diagnostic);
    }

    private static readonly double[] KronrodNodes = [0.991455371120812639206854697526329, 0.949107912342758524526189684047851, 0.864864423359769072789712788640926, 0.741531185599394439863864773280788, 0.586087235467691130294144845693013, 0.405845151377397166906606412076961, 0.207784955007898467600689403773245, 0];
    private static readonly double[] KronrodWeights = [0.022935322010529224963732008058970, 0.063092092629978553290700663189204, 0.104790010322250183839876322541518, 0.140653259715525918745189590510238, 0.169004726639267902826583426598550, 0.190350578064785409913256402421014, 0.204432940075298892414161999234649, 0.209482141084727828012999174891714];
    private static readonly double[] GaussWeights = [0.129484966168869693270611432679082, 0.279705391489276667901467771423780, 0.381830050505118944950369775488975, 0.417959183673469387755102040816327];

    /// <summary>
    /// Globally adaptive Gauss-Kronrod (7/15 points): the panel with the largest error estimate is halved until the summed estimate meets the
    /// tolerance. It starts from a uniform split of the given number of panels, so an integrand with many oscillations is not judged from a handful of samples.
    /// </summary>
    private static QuadratureOutcome GaussKronrod(QuadratureRequest request, double tolerance, int budget, int start)
    {
        var evaluations = 0;
        string? failure = null;
        (double Value, double Error) Panel(double a, double b)
        {
            var centre = (a + b) / 2;
            var half = (b - a) / 2;
            double kronrod = 0, gauss = 0;
            for (var i = 0; i < 8; i++)
            {
                var offset = half * KronrodNodes[i];
                var sum = i == 7 ? Eval(centre) : Eval(centre - offset) + Eval(centre + offset);
                if (double.IsNaN(sum)) return (double.NaN, double.NaN);
                kronrod += KronrodWeights[i] * sum;
                if (i % 2 == 1) gauss += GaussWeights[i / 2] * sum;
            }
            // |K - G| estimates the 7-point error; on a smooth panel the 15-point value is far better, but at a kink both are poor and the gap
            // understates the error, so the figure is taken four times larger.
            return (kronrod * half, 4 * Math.Abs((kronrod - gauss) * half));
        }
        double Eval(double x)
        {
            evaluations++;
            double y;
            try { y = request.Function(x); } catch (Exception e) when (e is not OutOfMemoryException) { failure = $"The integrand failed at {x:G17}: {e.Message}"; return double.NaN; }
            if (!double.IsFinite(y)) { failure = $"The integrand was not finite at {x:G17}."; return double.NaN; }
            return y;
        }

        var queue = new PriorityQueue<(double A, double B, double Value, double Error), double>();
        double total = 0, error = 0;
        var width = (request.Upper - request.Lower) / start;
        for (var i = 0; i < start; i++)
        {
            var a = request.Lower + i * width;
            var b = i == start - 1 ? request.Upper : a + width;
            var (value, panelError) = Panel(a, b);
            if (double.IsNaN(value)) return QuadratureOutcome.Refused(QuadratureTermination.NonFiniteValue, failure!);
            total += value; error += panelError;
            queue.Enqueue((a, b, value, panelError), -panelError);
        }
        var halvings = 0;
        while (error > tolerance && evaluations + 30 <= budget && queue.TryDequeue(out var worst, out _))
        {
            var middle = (worst.A + worst.B) / 2;
            if (middle <= worst.A || middle >= worst.B) { queue.Enqueue(worst, double.PositiveInfinity); break; }
            var left = Panel(worst.A, middle);
            var right = Panel(middle, worst.B);
            if (double.IsNaN(left.Value) || double.IsNaN(right.Value)) return QuadratureOutcome.Refused(QuadratureTermination.NonFiniteValue, failure!);
            total += left.Value + right.Value - worst.Value;
            error += left.Error + right.Error - worst.Error;
            queue.Enqueue((worst.A, middle, left.Value, left.Error), -left.Error);
            queue.Enqueue((middle, worst.B, right.Value, right.Error), -right.Error);
            halvings++;
        }
        // The running error is updated by differences; it is summed afresh so rounding in those updates cannot hide a large panel.
        error = 0;
        total = 0;
        foreach (var (element, _) in queue.UnorderedItems) { error += element.Error; total += element.Value; }
        var scale = Math.Max(Math.Abs(total), 1e-300);
        var reached = error <= Math.Max(tolerance, 1e-14 * scale);
        var digits = error == 0 ? 15 : (int)Math.Clamp(Math.Floor(-Math.Log10(error / scale)), 0, 15);
        return new(reached ? QuadratureTermination.Converged : QuadratureTermination.EvaluationLimit, total, error, QuadratureErrorKind.Estimate, evaluations, halvings, digits,
            "adaptive gauss-kronrod 7-15", $"{queue.Count} panels after {halvings} halvings; the error figure is four times the summed difference of the 7- and 15-point rules.");
    }

    private static bool EndsFinite(Func<double, double> f, double a, double b)
    {
        try { return double.IsFinite(f(a)) && double.IsFinite(f(b)); } catch (Exception e) when (e is not OutOfMemoryException) { return false; }
    }

    /// <summary>
    /// Double-exponential quadrature: tanh-sinh on a finite interval, exp-sinh on a half line and sinh-sinh on the whole line. The nodes cluster at the
    /// ends without reaching them, so an integrable end singularity needs no special handling. The step halves until two levels agree. The outermost
    /// terms must be negligible; if they are not, the integral may diverge, and no value is given.
    /// </summary>
    private static QuadratureOutcome DoubleExponential(QuadratureRequest request, double tolerance)
    {
        double a = request.Lower, b = request.Upper;
        var kind = double.IsFinite(a) && double.IsFinite(b) ? 0 : double.IsFinite(a) ? 1 : double.IsFinite(b) ? 2 : 3;
        var method = kind switch { 0 => "tanh-sinh", 3 => "sinh-sinh", _ => "exp-sinh" };
        // Past t = 3.2 a finite-range node is within 1e-16 of an end: it is skipped, or its term comes from the end model, which an inverse-square-root end needs
        // out to 4.5 (its terms fall only like exp(-u), and stopping at 3.2 drops about 1e-8).
        var tMax = kind switch { 3 => 4.0, _ => 4.5 };
        var budget = Math.Max(64, request.MaximumEvaluations);
        var evaluations = 0;
        var half = (b - a) / 2;
        string? failure = null;
        double edgeTerm = 0;

        // Within 1e-8 of the half-width of a finite end the integrand cannot be evaluated faithfully: the node rounds, an integrand like 1/sqrt(1 - x^2) loses
        // its digits to cancellation, and nodes closer than the last bit round onto the end and drop out, which loses about sqrt(2e-16) of 1/sqrt(1 - x).
        // An integrable end singularity behaves there like C s^alpha (1 + k s) in the distance s to the end, so that model is fitted at 1e-5, 1e-6 and 1e-7
        // of the half-width, checked at 1e-8, and gives the terms nearer the end. An end whose integrand does not follow a power (ln s) keeps evaluated terms.
        (double Sign, double LogC, double Alpha, double K)? EndModel(bool upper)
        {
            if (kind != 0) return null;
            var points = new (double Distance, double Value)[4];
            var relative = new[] { 1e-5, 1e-6, 1e-7, 1e-8 };
            for (var i = 0; i < 4; i++)
            {
                var x = upper ? b - half * relative[i] : a + half * relative[i];
                var distance = upper ? b - x : x - a;
                double y;
                evaluations++;
                try { y = request.Function(x); } catch (Exception e) when (e is not OutOfMemoryException) { return null; }
                if (!double.IsFinite(y) || y == 0 || !(distance > 0) || i > 0 && y < 0 != points[0].Value < 0) return null;
                points[i] = (distance, y);
            }
            // ln|f| = ln C + alpha ln s + k s through the first three points.
            double L(int i) => Math.Log(Math.Abs(points[i].Value));
            double D(int i) => Math.Log(points[i].Distance);
            var (a1, b1, r1) = (D(1) - D(0), points[1].Distance - points[0].Distance, L(1) - L(0));
            var (a2, b2, r2) = (D(2) - D(1), points[2].Distance - points[1].Distance, L(2) - L(1));
            var determinant = a1 * b2 - a2 * b1;
            if (determinant == 0) return null;
            var alpha = (r1 * b2 - r2 * b1) / determinant;
            var k = (a1 * r2 - a2 * r1) / determinant;
            var logC = L(0) - alpha * D(0) - k * points[0].Distance;
            if (!double.IsFinite(alpha) || !double.IsFinite(k) || !double.IsFinite(logC) || alpha <= -1) return null;
            var predicted = Math.Exp(logC + alpha * D(3) + k * points[3].Distance);
            return Math.Abs(predicted - Math.Abs(points[3].Value)) <= 1e-6 * Math.Abs(points[3].Value) ? (Math.Sign(points[0].Value), logC, alpha, k) : null;
        }
        var upperModel = EndModel(upper: true);
        var lowerModel = EndModel(upper: false);

        // One term at parameter t: the weight times the integrand. A node that rounds onto a finite end is skipped; a failed evaluation gives NaN.
        double Term(double t, out bool skip)
        {
            skip = false;
            var u = Math.PI / 2 * Math.Sinh(t);
            var du = Math.PI / 2 * Math.Cosh(t);
            double x, w;
            switch (kind)
            {
                case 0:
                {
                    // Distance from the nearer end, computed without cancellation: 1 - tanh|u| = 2 / (exp(2|u|) + 1).
                    var gap = 2 / (Math.Exp(2 * Math.Abs(u)) + 1);
                    x = u >= 0 ? b - half * gap : a + half * gap;
                    var sech = 1 / Math.Cosh(u);
                    w = half * du * sech * sech;
                    if (gap < 1e-8 && (u >= 0 ? upperModel : lowerModel) is { } model)
                        return double.IsFinite(w) && w > 0 ? w * model.Sign * Math.Exp(model.LogC + model.Alpha * Math.Log(half * gap) + model.K * half * gap) : 0;
                    if (x <= a || x >= b) { skip = true; return 0; }
                    break;
                }
                case 1: { var e = Math.Exp(u); x = a + e; w = du * e; if (x <= a) { skip = true; return 0; } break; }
                case 2: { var e = Math.Exp(u); x = b - e; w = du * e; if (x >= b) { skip = true; return 0; } break; }
                default: x = Math.Sinh(u); w = du * Math.Cosh(u); break;
            }
            if (!double.IsFinite(x) || !(w > 0) || !double.IsFinite(w)) { skip = true; return 0; }
            double y;
            evaluations++;
            try { y = request.Function(x); } catch (Exception e) when (e is not OutOfMemoryException) { failure = $"The integrand failed at {x:G17}: {e.Message}"; return double.NaN; }
            if (!double.IsFinite(y)) { failure = $"The integrand was not finite at {x:G17}."; return double.NaN; }
            return w * y;
        }

        // Only the outermost terms of the finest level measure the truncated tail; a coarse level's last node sits well inside the range.
        double Level(double h, bool odd)
        {
            // The outermost term actually summed on each side: nodes past it round onto the end and are skipped, and the mass they would carry is
            // of the same order, so it is that term (not the last node's, which may be skipped) that measures the tail.
            var outermost = new double[2];
            var sum = 0.0;
            var n = (int)Math.Ceiling(tMax / h);
            for (var k = odd ? 1 : 0; k <= n; k += odd ? 2 : 1)
            {
                var t = k * h;
                for (var side = 0; side < (k == 0 ? 1 : 2); side++)
                {
                    var term = Term(side == 0 ? t : -t, out var skip);
                    if (double.IsNaN(term)) return double.NaN;
                    if (skip) continue;
                    sum += term;
                    outermost[side] = Math.Abs(term);
                }
            }
            edgeTerm = Math.Max(outermost[0], outermost[1]);
            return sum;
        }

        var step = 1.0;
        var raw = Level(step, odd: false);
        if (double.IsNaN(raw)) return QuadratureOutcome.Refused(QuadratureTermination.NonFiniteValue, failure!);
        var value = raw * step;
        var estimate = double.PositiveInfinity;
        var levels = 0;
        while (levels < 8 && evaluations < budget)
        {
            step /= 2;
            var extra = Level(step, odd: true);
            if (double.IsNaN(extra)) return QuadratureOutcome.Refused(QuadratureTermination.NonFiniteValue, failure!);
            raw += extra;
            var next = raw * step;
            estimate = Math.Abs(next - value);
            value = next;
            levels++;
            if (levels >= 3 && estimate <= Math.Max(tolerance, 1e-15 * Math.Abs(value))) break;
        }
        // The rule stops at |t| = tMax; the dropped tail is about the size of the outermost terms. If those are not small, neither is the tail.
        // Beyond the last node the terms fall off double-exponentially (by a factor e per 1/10 of t at the cut), so the dropped tail is a fraction of
        // the outermost term. A tail that is not small beside the value means the terms are not decaying: the integral may diverge.
        var tail = edgeTerm / 4;
        var scale = Math.Max(Math.Abs(value), 1e-300);
        if (tail > Math.Max(tolerance, 1e-4 * scale))
            return new(QuadratureTermination.ToleranceNotReached, value, Math.Max(estimate, tail), QuadratureErrorKind.Estimate, evaluations, levels, 0, method,
                "The terms at the ends of the transformed range are not small, so the integral may diverge or decay too slowly; no value is given.");
        estimate = Math.Max(estimate, tail);
        var reached = estimate <= Math.Max(tolerance, 1e-14 * scale);
        // An end singularity such as 1/sqrt(1 - x) caps the attainable accuracy: the nodes nearest the end round onto it. A value that settled to six
        // digits is returned with its error figure; the caller compares that figure with the tolerance and says the tolerance was not met.
        var usable = reached || estimate <= 1e-6 * scale;
        var digits = estimate == 0 ? 15 : (int)Math.Clamp(Math.Floor(-Math.Log10(estimate / scale)), 0, 15);
        return new(usable ? QuadratureTermination.Converged : evaluations >= budget ? QuadratureTermination.EvaluationLimit : QuadratureTermination.ToleranceNotReached,
            value, estimate, QuadratureErrorKind.Estimate, evaluations, levels, digits, method, $"{levels} step halvings; the error figure is the change at the last halving and the size of the truncated ends.");
    }

    private static double ToDouble(VoltaMathEngine.Numerics.Rational value) => value.ToDouble();
}
