using System.Collections.Immutable;

namespace VoltaMathEngine.NumericalMethods;

/// <summary>Whether continuity of f on a closed interval has been proved, is only assumed, or has been disproved.</summary>
public enum ContinuityEvidence { Certified, Assumed, Refuted }

/// <summary>The verdict on an interval offered as a root bracket.</summary>
public enum BracketStatus
{
    /// <summary>f changes sign and continuity on the interval is proved, so the intermediate value theorem gives a root inside.</summary>
    Certified,
    /// <summary>f changes sign but continuity is assumed, not proved.</summary>
    Conditional,
    /// <summary>f is zero at an end of the interval; that end is the root and the interval is not called a bracket.</summary>
    EndpointRoot,
    /// <summary>f has the same sign at both ends. This does not show there is no root: a root of even multiplicity gives no sign change.</summary>
    NoSignChange,
    /// <summary>f changes sign across a pole, jump or other discontinuity, which need not be a root.</summary>
    DiscontinuityInInterval,
    /// <summary>The interval or the values at its ends are unusable.</summary>
    Invalid
}

public sealed record BracketReport(BracketStatus Status, double Lower, double Upper, double FLower, double FUpper, ContinuityEvidence Continuity, string Reason)
{
    public bool IsBracket => Status is BracketStatus.Certified or BracketStatus.Conditional;

    public string Code => Status switch
    {
        BracketStatus.Certified => "certified",
        BracketStatus.Conditional => "conditional",
        BracketStatus.EndpointRoot => "endpoint-root",
        BracketStatus.NoSignChange => "unsupported:no-sign-change",
        BracketStatus.DiscontinuityInInterval => "unsupported:discontinuity-in-interval",
        _ => "unsupported:invalid-interval",
    };
}

/// <summary>The brackets found on a search interval. The search is never called complete: roots of even multiplicity and close pairs can be missed.</summary>
public sealed record BracketSearch(ImmutableArray<BracketReport> Brackets, ImmutableArray<BracketReport> Rejected, ImmutableArray<double> SampleRoots,
    ImmutableArray<double> TouchingMinima, int Mesh, double Spacing, int Refinements, int Evaluations, bool ResourceLimited)
{
    public string Code => ResourceLimited ? "resource-limited" : "conditional:mesh-resolution";
}

/// <summary>
/// A scalar root run together with the facts the outcome record does not carry: the final bracket (NaN for open methods), how many fast and bisection
/// steps were taken, the route a fallback took, and the acceptance rule used for fast steps.
/// </summary>
public sealed record ScalarRootRun(NumericalOutcome<double> Outcome, double Lower, double Upper, int FastSteps, int BisectionSteps, string Route, string? AcceptanceRule = null)
{
    public bool Converged => Outcome.Converged;
}

/// <summary>How the multiplicity used by a corrected Newton iteration was obtained.</summary>
public enum MultiplicitySource { Supplied, Exact, Estimate, Simple }

public sealed record MultipleRootRun(NumericalOutcome<double> Outcome, int Multiplicity, MultiplicitySource Source, double ObservedRatio, bool Confirmed,
    ImmutableArray<double> PlainIterates, ImmutableArray<double> CorrectedIterates, string Note)
{
    public string Code => Source switch
    {
        MultiplicitySource.Estimate when !Confirmed => "unverified",
        MultiplicitySource.Estimate => "estimate",
        _ => "numerical",
    };
}

/// <summary>Which quantity the convergence order was measured from.</summary>
public enum OrderBasis { None, ReferenceErrors, StepSizes }

public sealed record RootDiagnostics(double Residual, double ErrorEstimate, string ErrorBasis, double Order, OrderBasis OrderBasis, ImmutableArray<double> OrderWindows, string StoppingQuantity, string Status, string Note);

public enum TerminationClass { Converged, Stagnated, Cycle, Diverged, Budget }

public sealed record TerminationReport(TerminationClass Class, string Evidence, int CycleLength, double Spacing, double ToleranceUsed, bool ToleranceClipped)
{
    public string Code => Class switch
    {
        TerminationClass.Converged => "numerical",
        TerminationClass.Stagnated => "stagnated",
        TerminationClass.Cycle => "cycle",
        TerminationClass.Diverged => "diverged",
        _ => "budget",
    };
}

/// <summary>
/// Scalar root finding beyond the basic methods in <see cref="RootFinders"/>: bracket validation and discovery, false position and its Illinois repair,
/// safeguarded Newton and a hybrid bracketing method that accepts a fast step only inside the central half of the bracket, inverse quadratic
/// interpolation, a derivative-free fallback, multiple-root handling, and the residual, order and termination diagnostics.
/// </summary>
public static class ScalarRoots
{
    // ---- bracket validation -----------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// Decides whether [a, b] is a root bracket. The signs at the ends are compared directly (the product f(a)f(b) is never formed, so it cannot
    /// overflow or underflow). A sign change is a bracket only when continuity holds: proved continuity gives <see cref="BracketStatus.Certified"/>;
    /// assumed continuity gives <see cref="BracketStatus.Conditional"/> after a numerical check that |f| shrinks as the sign change is narrowed (at a
    /// pole it grows and at a jump it stays put); refuted continuity, or that check failing, refuses the interval.
    /// </summary>
    public static BracketReport ValidateBracket(Func<double, double> f, double a, double b, ContinuityEvidence continuity = ContinuityEvidence.Assumed, string? continuityReason = null)
    {
        ArgumentNullException.ThrowIfNull(f);
        if (!double.IsFinite(a) || !double.IsFinite(b) || a >= b)
            return new(BracketStatus.Invalid, a, b, double.NaN, double.NaN, continuity, "The interval must be finite with a < b.");
        var fa = SafeEval(f, a);
        var fb = SafeEval(f, b);
        if (!double.IsFinite(fa) || !double.IsFinite(fb))
            return new(BracketStatus.Invalid, a, b, fa, fb, continuity, $"f is not finite at {(double.IsFinite(fa) ? b : a):G17}, so the sign there is not defined.");
        if (fa == 0 || fb == 0)
            return new(BracketStatus.EndpointRoot, a, b, fa, fb, continuity, $"f is zero at the end {(fa == 0 ? a : b):G17}: that end is a root, and the interval is not reported as a bracket.");
        if (Math.Sign(fa) == Math.Sign(fb))
            return new(BracketStatus.NoSignChange, a, b, fa, fb, continuity, "f has the same sign at both ends, so the interval is not a bracket. This does not show that there is no root inside: a root of even multiplicity, or two roots, give no sign change.");
        if (continuity == ContinuityEvidence.Refuted)
            return new(BracketStatus.DiscontinuityInInterval, a, b, fa, fb, continuity, "f changes sign, but it is not continuous on the interval" + (continuityReason is null ? "" : $" ({continuityReason})") + ", so the sign change need not be a root.");
        if (continuity == ContinuityEvidence.Certified)
            return new(BracketStatus.Certified, a, b, fa, fb, continuity, "f changes sign and is continuous on the closed interval" + (continuityReason is null ? "" : $" ({continuityReason})") + ", so by the intermediate value theorem it has at least one root inside. Uniqueness is not claimed.");
        if (ClosesOnDiscontinuity(f, a, fa, b, fb, out var where))
            return new(BracketStatus.DiscontinuityInInterval, a, b, fa, fb, ContinuityEvidence.Refuted, $"f changes sign, but narrowing the sign change shows a pole or jump near {where:G10}: |f| does not shrink toward zero there, so this is not a root.");
        return new(BracketStatus.Conditional, a, b, fa, fb, continuity, "f changes sign. Continuity on the interval is assumed, not proved" + (continuityReason is null ? "" : $" ({continuityReason})") + ", so the root is conditional on it. Uniqueness is not claimed.");
    }

    /// <summary>Narrows the sign change by bisection down to double spacing and applies the shrinking-|f| test used by the bracketing methods.</summary>
    private static bool ClosesOnDiscontinuity(Func<double, double> f, double a, double fa, double b, double fb, out double where)
    {
        var probe = new Probe(f, 400);
        double left = a, fLeft = fa, right = b, fRight = fb;
        where = a + (b - a) / 2;
        try
        {
            // Narrow to a modest width first; |f| there is the reference the settled value is compared with.
            for (var k = 0; k < 40; k++)
            {
                var mid = left + (right - left) / 2;
                if (mid <= left || mid >= right) break;
                var fm = probe.Eval(mid);
                if (fm == 0) { where = mid; return false; }
                if (Math.Sign(fm) == Math.Sign(fLeft)) { left = mid; fLeft = fm; } else { right = mid; fRight = fm; }
            }
            where = left + (right - left) / 2;
            var atTolerance = Math.Max(Math.Abs(fLeft), Math.Abs(fRight));
            var settled = RootFinders.Settle(probe, left, fLeft, right, fRight);
            return RootFinders.IsDiscontinuity(settled, atTolerance, fa, fb);
        }
        catch (NonFiniteValueException e) { where = e.At; return true; }
        catch (BudgetExceededException) { return false; }
    }

    // ---- bracket discovery ------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// Finds sign-change brackets on [A, B]: f is sampled on a uniform mesh of <paramref name="mesh"/> points; every cell whose ends have strictly
    /// opposite signs is a candidate; and around every sample where |f| has a local minimum without a sign change the search zooms in (nine points
    /// per level, the window shrinking by a factor of four) looking for a pair of close roots. Each candidate is checked with
    /// <see cref="ValidateBracket"/>, so poles are rejected. The result is always conditional on the mesh: a root of even multiplicity never changes
    /// sign, and is listed only as a touching minimum (when |f| there is negligible next to its sampled size), never as a bracket.
    /// </summary>
    public static BracketSearch FindBrackets(Func<double, double> f, double lower, double upper, int mesh = 101, int maximumEvaluations = 20_000, Func<double, double, ContinuityEvidence>? continuity = null)
    {
        ArgumentNullException.ThrowIfNull(f);
        if (!double.IsFinite(lower) || !double.IsFinite(upper) || lower >= upper) throw new ArgumentException("The search interval must be finite with lower < upper.");
        if (mesh < 2 || mesh > 1_000_000) throw new ArgumentOutOfRangeException(nameof(mesh), "The mesh must have between 2 and 1,000,000 points.");
        var evaluations = 0;
        var limited = false;
        double Eval(double x)
        {
            if (evaluations >= maximumEvaluations) { limited = true; return double.NaN; }
            evaluations++;
            return SafeEval(f, x);
        }

        var xs = new double[mesh];
        var ys = new double[mesh];
        for (var i = 0; i < mesh; i++)
        {
            xs[i] = i == mesh - 1 ? upper : lower + (upper - lower) * i / (mesh - 1);
            ys[i] = Eval(xs[i]);
        }
        // A dip of |f| is reported as a possible root of even multiplicity only when the smallest |f| found is negligible next to the sampled size of f.
        var scale = ys.Where(double.IsFinite).Select(Math.Abs).DefaultIfEmpty(0).Max();
        var cells = new List<(double A, double B)>();
        var sampleRoots = new List<double>();
        var touching = new List<double>();
        var refinements = 0;
        for (var i = 0; i < mesh; i++)
        {
            if (ys[i] == 0) sampleRoots.Add(xs[i]);
            if (i + 1 < mesh && OppositeSigns(ys[i], ys[i + 1])) cells.Add((xs[i], xs[i + 1]));
            if (i > 0 && i + 1 < mesh && IsTouchingMinimum(ys[i - 1], ys[i], ys[i + 1]))
            {
                refinements++;
                var (found, minimum, depth) = Zoom(Eval, xs[i - 1], xs[i + 1], () => limited);
                if (found.Count > 0) cells.AddRange(found);
                else if (double.IsFinite(minimum) && depth <= TouchingThreshold * scale) touching.Add(minimum);
            }
        }
        var brackets = new List<BracketReport>();
        var rejected = new List<BracketReport>();
        foreach (var (a, b) in cells.Distinct().OrderBy(static c => c.A))
        {
            var report = ValidateBracket(f, a, b, continuity?.Invoke(a, b) ?? ContinuityEvidence.Assumed);
            (report.IsBracket ? brackets : rejected).Add(report);
        }
        var spacing = (upper - lower) / (mesh - 1);
        return new([.. brackets], [.. rejected], [.. sampleRoots.Distinct()], [.. touching], mesh, spacing, refinements, evaluations, limited);
    }

    private static bool OppositeSigns(double p, double q) => double.IsFinite(p) && double.IsFinite(q) && p != 0 && q != 0 && Math.Sign(p) != Math.Sign(q);

    private static bool IsTouchingMinimum(double before, double here, double after)
        => double.IsFinite(before) && double.IsFinite(here) && double.IsFinite(after) && here != 0
           && Math.Sign(before) == Math.Sign(here) && Math.Sign(here) == Math.Sign(after)
           && Math.Abs(here) < Math.Abs(before) && Math.Abs(here) < Math.Abs(after);

    /// <summary>
    /// Zooms into a dip of |f| on [left, right]: nine samples per level, the window moving to the two cells around the smallest sample. Stops at the
    /// first sign changes found, when the window reaches double spacing, or after 60 levels. Returns the sign-change cells, or the location of the
    /// smallest |f| seen when none was found.
    /// </summary>
    /// <summary>A minimum of |f| without a sign change counts as a possible even-multiplicity root when it is at most this fraction of the largest sampled |f|.</summary>
    public const double TouchingThreshold = 1e-8;

    private static (List<(double, double)> Cells, double Minimum, double Depth) Zoom(Func<double, double> eval, double left, double right, Func<bool> limited)
    {
        const int points = 9;
        var bestX = double.NaN;
        var bestY = double.PositiveInfinity;
        for (var level = 0; level < 60 && !limited(); level++)
        {
            var xs = new double[points];
            var ys = new double[points];
            for (var k = 0; k < points; k++)
            {
                xs[k] = k == points - 1 ? right : left + (right - left) * k / (points - 1);
                ys[k] = eval(xs[k]);
            }
            var cells = new List<(double, double)>();
            for (var k = 0; k + 1 < points; k++) if (OppositeSigns(ys[k], ys[k + 1])) cells.Add((xs[k], xs[k + 1]));
            if (cells.Count > 0) return (cells, double.NaN, double.NaN);
            var best = -1;
            for (var k = 0; k < points; k++) if (double.IsFinite(ys[k]) && (best < 0 || Math.Abs(ys[k]) < Math.Abs(ys[best]))) best = k;
            if (best < 0) break;
            bestX = xs[best];
            bestY = Math.Abs(ys[best]);
            if (ys[best] == 0) break;
            var newLeft = xs[Math.Max(0, best - 1)];
            var newRight = xs[Math.Min(points - 1, best + 1)];
            if (newRight - newLeft >= right - left || Math.BitIncrement(newLeft) >= newRight) break;
            left = newLeft; right = newRight;
        }
        return ([], bestX, bestY);
    }

    // ---- false position ---------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// Regula falsi: x = (u f(v) − v f(u)) / (f(v) − f(u)), and the end whose value has the sign of f(x) is replaced, so a sign change is kept
    /// throughout and the iterates converge for every continuous f with a sign change. One end can stay fixed, so the bracket length is recorded but
    /// never used to stop: a small step is accepted only when f changes sign within the tolerance of the iterate. Equal end values fall back to a
    /// bisection step.
    /// </summary>
    public static ScalarRootRun RegulaFalsi(Func<double, double> f, double lower, double upper, NumericalTolerance tolerance, NumericalBudget budget)
        => FalsePosition(f, lower, upper, tolerance, budget, illinois: false);

    /// <summary>
    /// The Illinois modification of false position: when the same end is kept twice in a row its stored value is halved, which pulls the next
    /// interpolation point toward it and stops that end from staying fixed. The true values at the ends are kept separately, so every sign test uses
    /// f itself, never the halved number. Stops when the bracket, which now does shrink, or a certified step reaches the tolerance.
    /// </summary>
    public static ScalarRootRun Illinois(Func<double, double> f, double lower, double upper, NumericalTolerance tolerance, NumericalBudget budget)
        => FalsePosition(f, lower, upper, tolerance, budget, illinois: true);

    private static ScalarRootRun FalsePosition(Func<double, double> f, double lower, double upper, NumericalTolerance tolerance, NumericalBudget budget, bool illinois)
    {
        var method = illinois ? "illinois false position" : "regula falsi";
        if (Outcomes.Validate(tolerance, budget) is { } problem) return Refused(method, problem, tolerance);
        if (!double.IsFinite(lower) || !double.IsFinite(upper) || lower >= upper) return Refused(method, "The bracket must be finite with lower < upper.", tolerance);
        var probe = new Probe(f, budget.MaximumEvaluations);
        var history = new List<IterationRecord>();
        double u = lower, v = upper, x = lower, previous = double.NaN;
        var bisections = 0;
        try
        {
            var fu = probe.Eval(u);
            var fv = probe.Eval(v);
            if (fu == 0) return Bracketed(Exact(u, method, probe, history, tolerance), u, u, 0, 0, method);
            if (fv == 0) return Bracketed(Exact(v, method, probe, history, tolerance), v, v, 0, 0, method);
            if (Math.Sign(fu) == Math.Sign(fv)) return Bracketed(NoBracket(method, probe, history, tolerance), lower, upper, 0, 0, method);
            // gu and gv are the values used in the interpolation formula; for Illinois they may be halved. fu and fv are always f itself.
            double gu = fu, gv = fv;
            var lastKept = 0; // -1: u was kept (v replaced), +1: v was kept, 0: none yet
            for (var i = 1; i <= budget.MaximumIterations; i++)
            {
                if (gv != gu)
                {
                    x = (u * gv - v * gu) / (gv - gu);
                    if (!(x > u && x < v)) { x = u + (v - u) / 2; bisections++; }
                }
                else { x = u + (v - u) / 2; bisections++; }
                var fx = probe.Eval(x);
                var step = double.IsNaN(previous) ? Math.Min(x - u, v - x) : Math.Abs(x - previous);
                previous = x;
                history.Add(new(i, x, step, Math.Abs(fx)));
                if (fx == 0) return Bracketed(Exact(x, method, probe, history, tolerance, i), x, x, i - bisections, bisections, method);
                int kept;
                if (Math.Sign(fx) == Math.Sign(fu)) { u = x; fu = fx; gu = fx; kept = +1; }
                else { v = x; fv = fx; gv = fx; kept = -1; }
                if (illinois && kept == lastKept)
                {
                    if (kept == +1) gv /= 2; else gu /= 2;
                }
                lastKept = kept;
                var width = v - u;
                if (illinois && tolerance.Met(width, x))
                    return Bracketed(Outcomes.Result(NumericalStatus.Converged, x, method, i, probe.Count, width, NumericalErrorKind.Bound, Math.Abs(fx), history, tolerance), u, v, i - bisections, bisections, method);
                if (tolerance.Met(step, x))
                {
                    var threshold = tolerance.Threshold(x);
                    var half = RootFinders.SignChangeHalfWidth(probe, x, fx, threshold);
                    if (!double.IsNaN(half))
                        return Bracketed(Outcomes.Result(NumericalStatus.Converged, x, method, i, probe.Count, half, NumericalErrorKind.Bound, Math.Abs(fx), history, tolerance,
                            $"Stopped on a step of {step:G3} with f changing sign within {half:G3} of the iterate. The retained bracket [{u:G17}, {v:G17}] has length {width:G3}, which is not used as the error."), u, v, i - bisections, bisections, method);
                    if (step == 0)
                        return Bracketed(Outcomes.Result(NumericalStatus.Stagnated, x, method, i, probe.Count, double.NaN, NumericalErrorKind.None, Math.Abs(fx), history, tolerance, "The iterate no longer moves, but f does not change sign within the tolerance of it."), u, v, i - bisections, bisections, method);
                }
            }
        }
        catch (Exception e) when (e is BudgetExceededException or NonFiniteValueException) { return Bracketed(Outcomes.Stopped(e, method, probe, history, tolerance, x), u, v, history.Count - bisections, bisections, method); }
        var last = history[^1];
        return Bracketed(Outcomes.Result(NumericalStatus.MaxIterations, x, method, history.Count, probe.Count, last.Error, NumericalErrorKind.Estimate, last.Residual, history, tolerance,
            $"The iteration limit was reached. The retained bracket is [{u:G17}, {v:G17}] (length {v - u:G3}); " + (illinois ? "" : "one end of a false-position bracket can stay fixed, so this length is not an error bound for the iterate.")), u, v, history.Count - bisections, bisections, method);
    }

    // ---- inverse quadratic interpolation ----------------------------------------------------------------------------------------------------------

    /// <summary>
    /// One inverse quadratic interpolation step: the quadratic x(y) through (f_a, a), (f_b, b), (f_c, c), evaluated at y = 0 (the Lagrange form).
    /// Refused (null) unless the three values are finite and pairwise distinct. The step can fall outside the bracket; callers must check.
    /// </summary>
    public static double? InverseQuadraticStep(double a, double fa, double b, double fb, double c, double fc)
    {
        if (!double.IsFinite(fa) || !double.IsFinite(fb) || !double.IsFinite(fc) || fa == fb || fa == fc || fb == fc) return null;
        var x = a * fb * fc / ((fa - fb) * (fa - fc)) + b * fa * fc / ((fb - fa) * (fb - fc)) + c * fa * fb / ((fc - fa) * (fc - fb));
        return double.IsFinite(x) ? x : null;
    }

    // ---- safeguarded and hybrid methods -----------------------------------------------------------------------------------------------------------

    public const string CentralHalfRule = "A fast step x is accepted only when it lies in the central half [a + w/4, b − w/4] of the current bracket [a, b] of width w and |f(x)| is strictly smaller than |f| at the best point so far; otherwise the bracket is bisected. After an accepted fast step one more point is placed past the predicted root, at twice the predicted correction, and kept only as a new end of the bracket when it lies inside it, so the bracket closes around the root instead of leaving it next to one end.";

    /// <summary>
    /// Newton's method kept inside a bracket: the Newton point from the best end is accepted only under <see cref="CentralHalfRule"/>, otherwise the
    /// bracket is bisected. Either way the width shrinks to at most 3/4 of what it was and the sign change is kept, so the worst case is a geometric
    /// rate and width τ is reached within ⌈log((b − a)/τ)/log(4/3)⌉ steps. Without a derivative a central difference is used and the method name says so.
    /// </summary>
    public static ScalarRootRun SafeguardedNewton(Func<double, double> f, Func<double, double>? derivative, double lower, double upper, NumericalTolerance tolerance, NumericalBudget budget)
        => Hybrid(f, derivative ?? CentralDifference(f), lower, upper, tolerance, budget, derivative is null ? "safeguarded newton (central-difference derivative)" : "safeguarded newton", interpolate: false);

    /// <summary>
    /// The default scalar root finder on a bracket: Newton when a derivative is supplied, otherwise inverse quadratic interpolation through the three
    /// most recent points when their values are distinct, otherwise the secant through the two most recent points, each accepted only under
    /// <see cref="CentralHalfRule"/>, otherwise bisection. No order is claimed; the worst case is bisection speed.
    /// </summary>
    public static ScalarRootRun HybridBracketing(Func<double, double> f, Func<double, double>? derivative, double lower, double upper, NumericalTolerance tolerance, NumericalBudget budget)
        => Hybrid(f, derivative, lower, upper, tolerance, budget, derivative is null ? "hybrid bracketing (interpolation)" : "hybrid bracketing (newton)", interpolate: derivative is null);

    private static Func<double, double> CentralDifference(Func<double, double> f)
        => x => { var h = 6.055454452393343e-6 * Math.Max(1, Math.Abs(x)); return (f(x + h) - f(x - h)) / (2 * h); };

    /// <summary>The maximum number of hybrid steps needed to shrink a bracket of the given width to τ: ⌈log(width/τ)/log(4/3)⌉.</summary>
    public static int HybridStepBound(double width, double tau) => width <= tau ? 0 : (int)Math.Ceiling(Math.Log(width / tau) / Math.Log(4.0 / 3.0));

    private static ScalarRootRun Hybrid(Func<double, double> f, Func<double, double>? derivative, double lower, double upper, NumericalTolerance tolerance, NumericalBudget budget, string method, bool interpolate)
    {
        if (Outcomes.Validate(tolerance, budget) is { } problem) return Refused(method, problem, tolerance);
        if (!double.IsFinite(lower) || !double.IsFinite(upper) || lower >= upper) return Refused(method, "The bracket must be finite with lower < upper.", tolerance);
        var probe = new Probe(f, budget.MaximumEvaluations);
        var slope = derivative is null ? null : new Probe(derivative, budget.MaximumEvaluations);
        var history = new List<IterationRecord>();
        double a = lower, b = upper;
        int fast = 0, bisect = 0;
        double best = a;
        try
        {
            var fa = probe.Eval(a);
            var fb = probe.Eval(b);
            if (fa == 0) return Bracketed(Exact(a, method, probe, history, tolerance), a, a, 0, 0, method, CentralHalfRule);
            if (fb == 0) return Bracketed(Exact(b, method, probe, history, tolerance), b, b, 0, 0, method, CentralHalfRule);
            if (Math.Sign(fa) == Math.Sign(fb)) return Bracketed(NoBracket(method, probe, history, tolerance), lower, upper, 0, 0, method, CentralHalfRule);
            double fLow = fa, fHigh = fb;
            double fBest = Math.Abs(fa) <= Math.Abs(fb) ? fa : fb;
            best = Math.Abs(fa) <= Math.Abs(fb) ? a : b;
            // The two most recent evaluated points other than the best one, for secant and inverse quadratic interpolation.
            double p1 = Math.Abs(fa) <= Math.Abs(fb) ? b : a, fp1 = Math.Abs(fa) <= Math.Abs(fb) ? fb : fa, p2 = double.NaN, fp2 = double.NaN;
            for (var i = 1; i <= budget.MaximumIterations; i++)
            {
                var w = b - a;
                if (tolerance.Met(w, best))
                {
                    var atTolerance = Math.Max(Math.Abs(fa), Math.Abs(fb));
                    var settled = RootFinders.Settle(probe, a, fa, b, fb);
                    if (RootFinders.IsDiscontinuity(settled, atTolerance, fLow, fHigh))
                        return Bracketed(Outcomes.Result(NumericalStatus.NoBracket, best, method, i - 1, probe.Count, double.NaN, NumericalErrorKind.None, Math.Abs(fBest), history, tolerance,
                            $"The sign change closes on a pole or jump near {best:G10}: |f| does not shrink as the bracket closes, so this is not a root."), a, b, fast, bisect, method, CentralHalfRule);
                    return Bracketed(Outcomes.Result(NumericalStatus.Converged, best, method, i - 1, probe.Count, w, NumericalErrorKind.Bound, Math.Abs(fBest), history, tolerance,
                        $"{fast} fast step(s) and {bisect} bisection step(s)."), a, b, fast, bisect, method, CentralHalfRule);
                }
                var mid = a + w / 2;
                if (mid <= a || mid >= b)
                    return Bracketed(Outcomes.Result(NumericalStatus.Stagnated, best, method, i - 1, probe.Count, w, NumericalErrorKind.Bound, Math.Abs(fBest), history, tolerance,
                        "The bracket reached the spacing of double-precision numbers before the requested tolerance; the root is as accurate as the arithmetic allows."), a, b, fast, bisect, method, CentralHalfRule);

                double? candidate = null;
                if (slope is not null)
                {
                    var d = slope.Eval(best);
                    if (d != 0) candidate = best - fBest / d;
                }
                else if (interpolate)
                {
                    candidate = double.IsNaN(p2) ? null : InverseQuadraticStep(best, fBest, p1, fp1, p2, fp2);
                    if (candidate is null && fp1 != fBest) candidate = best - fBest * (best - p1) / (fBest - fp1);
                }
                var lo = a + w / 4;
                var hi = b - w / 4;
                double x, fx;
                var accepted = false;
                if (candidate is { } c && double.IsFinite(c) && c >= lo && c <= hi)
                {
                    x = c;
                    fx = probe.Eval(x);
                    accepted = Math.Abs(fx) < Math.Abs(fBest);
                    if (!accepted)
                    {
                        // The candidate was evaluated anyway; it lies inside the bracket, so using it to replace an end keeps the sign change.
                        Replace(ref a, ref fa, ref b, ref fb, x, fx);
                        if (fx == 0) return Bracketed(Exact(x, method, probe, history, tolerance, i), x, x, fast, bisect, method, CentralHalfRule);
                    }
                }
                else { x = double.NaN; fx = double.NaN; }
                if (accepted) fast++;
                else
                {
                    var m = a + (b - a) / 2;
                    if (m <= a || m >= b) continue;
                    x = m;
                    fx = probe.Eval(x);
                    bisect++;
                }
                history.Add(new(i, x, Math.Abs(x - best), Math.Abs(fx)));
                if (fx == 0) return Bracketed(Exact(x, method, probe, history, tolerance, i), x, x, fast, bisect, method, CentralHalfRule);
                Replace(ref a, ref fa, ref b, ref fb, x, fx);
                double bestBefore = best, fBestBefore = fBest;
                p2 = p1; fp2 = fp1;
                if (Math.Abs(fx) < Math.Abs(fBest)) { p1 = best; fp1 = fBest; best = x; fBest = fx; }
                else { p1 = x; fp1 = fx; }
                if (accepted)
                {
                    // Straddle: a fast step leaves the root next to one end, where the central-half rule would reject every later fast step. A
                    // point past the predicted root, at twice the predicted correction, usually lands on the other side and closes the bracket.
                    var slopeAtX = slope is not null ? slope.Eval(x) : x != bestBefore ? (fx - fBestBefore) / (x - bestBefore) : 0;
                    if (slopeAtX != 0 && double.IsFinite(slopeAtX))
                    {
                        // At least half the tolerance away, so that near a root found to working precision the probe still lands on the other side.
                        var correction = -fx / slopeAtX;
                        var y = x + Math.Sign(correction) * Math.Max(2 * Math.Abs(correction), tolerance.Threshold(x) / 2);
                        if (y > a && y < b && y != x)
                        {
                            var fy = probe.Eval(y);
                            if (fy == 0) return Bracketed(Exact(y, method, probe, history, tolerance, i), y, y, fast, bisect, method, CentralHalfRule);
                            Replace(ref a, ref fa, ref b, ref fb, y, fy);
                            p2 = p1; fp2 = fp1;
                            if (Math.Abs(fy) < Math.Abs(fBest)) { p1 = best; fp1 = fBest; best = y; fBest = fy; }
                            else { p1 = y; fp1 = fy; }
                        }
                    }
                }
                if (best < a || best > b) { best = Math.Abs(fa) <= Math.Abs(fb) ? a : b; fBest = best == a ? fa : fb; }
            }
        }
        catch (Exception e) when (e is BudgetExceededException or NonFiniteValueException) { return Bracketed(Outcomes.Stopped(e, method, probe, history, tolerance, best), a, b, fast, bisect, method, CentralHalfRule); }
        return Bracketed(Outcomes.Result(NumericalStatus.MaxIterations, best, method, history.Count, probe.Count, b - a, NumericalErrorKind.Bound, history.Count > 0 ? history[^1].Residual : double.NaN, history, tolerance,
            "The iteration limit was reached before the bracket was narrow enough."), a, b, fast, bisect, method, CentralHalfRule);
    }

    private static void Replace(ref double a, ref double fa, ref double b, ref double fb, double x, double fx)
    {
        if (fx == 0) { a = x; b = x; fa = 0; fb = 0; return; }
        if (Math.Sign(fx) == Math.Sign(fa)) { a = x; fa = fx; } else { b = x; fb = fx; }
    }

    // ---- derivative-free fallback -----------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// Without a derivative: the secant method from x0 and a nearby second point; if it does not converge to a point inside the window, a bracket
    /// search over the window followed by bisection on the bracket nearest x0; with no bracket either, the result is unverified and no value is
    /// claimed. The window is never widened silently; a secant root outside it is reported but not accepted.
    /// </summary>
    public static ScalarRootRun DerivativeFree(Func<double, double> f, double start, double lower, double upper, NumericalTolerance tolerance, NumericalBudget budget)
    {
        const string method = "derivative-free fallback";
        if (Outcomes.Validate(tolerance, budget) is { } problem) return Refused(method, problem, tolerance);
        if (!double.IsFinite(start) || !double.IsFinite(lower) || !double.IsFinite(upper) || lower >= upper || start < lower || start > upper)
            return Refused(method, "The window must be finite with lower < upper and must contain the starting point.", tolerance);
        var route = new List<string>();
        var h = Math.Max(1e-3, Math.Abs(start) * 1e-3);
        var second = start + h <= upper ? start + h : start - h;
        var secant = RootFinders.Secant(f, start, second, tolerance, budget with { MaximumIterations = Math.Min(budget.MaximumIterations, 50) });
        if (secant.Converged && secant.Value >= lower && secant.Value <= upper)
        {
            route.Add($"secant from {start:G10} and {second:G10}: converged");
            return new(secant with { Method = method }, double.NaN, double.NaN, secant.Iterations, 0, string.Join("; ", route) + ". The result is not bracketed.");
        }
        route.Add(secant.Converged
            ? $"secant from {start:G10} and {second:G10}: converged to {secant.Value:G10}, outside the window [{lower:G10}, {upper:G10}], so not accepted"
            : $"secant from {start:G10} and {second:G10}: {secant.Status}");
        var search = FindBrackets(f, lower, upper, 101, Math.Max(200, budget.MaximumEvaluations / 4));
        route.Add($"bracket search on [{lower:G10}, {upper:G10}] with {search.Mesh} points: {search.Brackets.Length} bracket(s)");
        if (search.SampleRoots.Length > 0)
        {
            var exact = search.SampleRoots.OrderBy(r => Math.Abs(r - start)).First();
            route.Add($"a sample point is an exact root");
            return new(Outcomes.Result(NumericalStatus.Converged, exact, method, 0, search.Evaluations, 0, NumericalErrorKind.Exact, 0, [], tolerance, string.Join("; ", route) + "."), exact, exact, 0, 0, string.Join("; ", route));
        }
        if (search.Brackets.IsEmpty)
        {
            route.Add("no bracket, so no root is claimed");
            var note = string.Join("; ", route) + "." + (search.TouchingMinima.IsEmpty ? "" : $" |f| has a minimum without a sign change near {string.Join(", ", search.TouchingMinima.Select(m => m.ToString("G10")))}, which may be a root of even multiplicity.");
            return new(new NumericalOutcome<double>(NumericalStatus.Unsupported, double.NaN, method, 0, search.Evaluations, double.NaN, NumericalErrorKind.None, double.NaN, [], tolerance, "unverified: " + note), double.NaN, double.NaN, 0, 0, string.Join("; ", route));
        }
        var chosen = search.Brackets.OrderBy(br => Math.Abs((br.Lower + br.Upper) / 2 - start)).First();
        var bisection = RootFinders.Bisection(f, chosen.Lower, chosen.Upper, tolerance, budget);
        route.Add($"bisection on [{chosen.Lower:G10}, {chosen.Upper:G10}]: {bisection.Status}");
        var text = string.Join("; ", route) + ". The result is bracketed" + (chosen.Status == BracketStatus.Conditional ? ", with continuity assumed." : ".");
        return new(bisection with { Method = method, Diagnostic = text }, chosen.Lower, chosen.Upper, 0, bisection.Iterations, string.Join("; ", route));
    }

    // ---- multiple roots ---------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// Newton's method at a root of multiplicity m converges only linearly, with ratio (m − 1)/m; the corrected step x − m f/f′ restores quadratic
    /// convergence. When m is not supplied (or found exactly by the caller) it is estimated from plain Newton: the ratio r of successive steps gives
    /// m ≈ 1/(1 − r), rounded. The estimate is confirmed when every supplied derivative of order below m is small next to the derivative of order m.
    /// A corrected step that lands exactly on the root stops on the zero residual, before the 0/0 the next step would form.
    /// </summary>
    public static MultipleRootRun MultipleRoot(Func<double, double> f, Func<double, double> derivative, double start, int? multiplicity, NumericalTolerance tolerance, NumericalBudget budget,
        IReadOnlyList<Func<double, double>>? higherDerivatives = null, MultiplicitySource suppliedSource = MultiplicitySource.Supplied)
    {
        const string method = "multiple-root newton";
        ArgumentNullException.ThrowIfNull(f);
        ArgumentNullException.ThrowIfNull(derivative);
        if (Outcomes.Validate(tolerance, budget) is { } problem || !double.IsFinite(start) || multiplicity is < 1 or > 64)
            return new(NumericalOutcome<double>.Refused(NumericalStatus.InvalidArgument, method, Outcomes.Validate(tolerance, budget) ?? "The start must be finite and the multiplicity between 1 and 64.", tolerance),
                0, MultiplicitySource.Supplied, double.NaN, false, [], [], "");
        var plain = new List<double>();
        var x = start;
        var ratio = double.NaN;
        var source = suppliedSource;
        var confirmed = true;
        var m = multiplicity ?? 0;
        var note = "";
        if (multiplicity is null)
        {
            // Plain Newton for up to twelve steps, watching the ratio of successive steps settle.
            var steps = new List<double>();
            for (var k = 0; k < 12; k++)
            {
                var fx = SafeEval(f, x);
                var dx = SafeEval(derivative, x);
                if (!double.IsFinite(fx) || !double.IsFinite(dx) || fx == 0 || dx == 0) break;
                var next = x - fx / dx;
                if (!double.IsFinite(next)) break;
                steps.Add(Math.Abs(next - x));
                x = next;
                plain.Add(x);
                if (steps.Count >= 4)
                {
                    double r1 = steps[^1] / steps[^2], r2 = steps[^2] / steps[^3];
                    if (Math.Abs(r1 - r2) < 0.02 && r1 > 0.2 && r1 < 0.99) { ratio = (r1 + r2) / 2; break; }
                    if (r1 < 0.1) { ratio = r1; break; }
                }
            }
            if (double.IsNaN(ratio) || ratio < 0.2)
            {
                m = 1; source = MultiplicitySource.Simple;
                note = double.IsNaN(ratio) ? "No steady linear ratio was seen in plain Newton, so the root is treated as simple." : $"Plain Newton steps shrink superlinearly (ratio {ratio:G3}), so the root is simple.";
            }
            else
            {
                m = Math.Max(2, (int)Math.Round(1 / (1 - ratio)));
                source = MultiplicitySource.Estimate;
                note = $"Plain Newton steps shrink by the steady ratio {ratio:G4}, so m ≈ 1/(1 − r) = {1 / (1 - ratio):G4}, rounded to {m}.";
                confirmed = Confirm(higherDerivatives, x, m, out var why);
                note += " " + why;
            }
        }
        var corrected = new List<double>();
        var history = new List<IterationRecord>();
        var evaluations = 0;
        try
        {
            for (var i = 1; i <= budget.MaximumIterations; i++)
            {
                var fx = f(x); evaluations++;
                if (fx == 0)
                    return new(Outcomes.Result(NumericalStatus.Converged, x, method, i - 1, evaluations, 0, NumericalErrorKind.Exact, 0, history, tolerance, note), m, source, ratio, confirmed, [.. plain], [.. corrected], note);
                var dx = derivative(x); evaluations++;
                if (!double.IsFinite(fx) || !double.IsFinite(dx))
                    return new(Outcomes.Result(NumericalStatus.NonFinite, x, method, i - 1, evaluations, double.NaN, NumericalErrorKind.None, double.NaN, history, tolerance, $"f or f′ is not finite at {x:G17}."), m, source, ratio, confirmed, [.. plain], [.. corrected], note);
                if (dx == 0)
                    return new(Outcomes.Result(NumericalStatus.Singular, x, method, i - 1, evaluations, double.NaN, NumericalErrorKind.None, Math.Abs(fx), history, tolerance, "f′ is zero at a point where f is not, so the step is undefined."), m, source, ratio, confirmed, [.. plain], [.. corrected], note);
                var next = x - m * fx / dx;
                var step = Math.Abs(next - x);
                x = next;
                corrected.Add(x);
                var fNext = f(x); evaluations++;
                history.Add(new(i, x, step, Math.Abs(fNext)));
                if (fNext == 0)
                    return new(Outcomes.Result(NumericalStatus.Converged, x, method, i, evaluations, 0, NumericalErrorKind.Exact, 0, history, tolerance, note), m, source, ratio, confirmed, [.. plain], [.. corrected], note);
                if (tolerance.Met(step, x) || step == 0)
                    return new(Outcomes.Result(NumericalStatus.Converged, x, method, i, evaluations, step, NumericalErrorKind.Estimate, Math.Abs(fNext), history, tolerance,
                        note + $" A root of multiplicity {m} is sensitive: a perturbation ε of the data moves it by about ε^(1/{m})."), m, source, ratio, confirmed, [.. plain], [.. corrected], note);
            }
        }
        catch (ArithmeticException) { }
        return new(Outcomes.Result(NumericalStatus.MaxIterations, x, method, history.Count, evaluations, history.Count > 0 ? history[^1].Error : double.NaN, NumericalErrorKind.Estimate, history.Count > 0 ? history[^1].Residual : double.NaN, history, tolerance,
            note + " The iteration limit was reached."), m, source, ratio, confirmed, [.. plain], [.. corrected], note);
    }

    /// <summary>
    /// Confirms an estimated multiplicity m at x: the derivatives of order 1 … m − 1 must be small next to the derivative of order m (at most 10⁻³ of
    /// it once scaled by |x − root| powers is not available, so the plain ratio is used), and the order-m derivative must not vanish.
    /// </summary>
    private static bool Confirm(IReadOnlyList<Func<double, double>>? derivatives, double x, int m, out string why)
    {
        if (derivatives is null || derivatives.Count < m)
        {
            why = $"The derivatives up to order {m} were not available, so the multiplicity could not be confirmed.";
            return false;
        }
        var top = Math.Abs(SafeEval(derivatives[m - 1], x));
        if (!(top > 0) || !double.IsFinite(top)) { why = $"The derivative of order {m} vanishes or is not finite at the iterate, so m = {m} is not confirmed."; return false; }
        for (var j = 1; j < m; j++)
        {
            var value = Math.Abs(SafeEval(derivatives[j - 1], x));
            if (!(value <= 1e-3 * top)) { why = $"The derivative of order {j} is not small next to the one of order {m} at the iterate, so m = {m} is not confirmed."; return false; }
        }
        why = $"The derivatives of order 1 to {m - 1} are small next to the one of order {m} at the iterate, consistent with m = {m}.";
        return true;
    }

    // ---- diagnostics ------------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The convergence order measured from a sequence of errors: p ≈ log(e_{k+1}/e_{k+2}) / log(e_k/e_{k+1}) over each window of three consecutive
    /// errors that are positive and finite, over the final stretch where they keep decreasing. Errors at or below <paramref name="floor"/> (rounding level) are dropped, since their ratios
    /// mean nothing. Needs at least four usable errors; otherwise no order is reported.
    /// </summary>
    public static ImmutableArray<double> OrderWindows(IReadOnlyList<double> errors, double floor = 0)
    {
        var usable = errors.Where(e => double.IsFinite(e) && e > floor).ToList();
        // The order is an asymptotic property, so it is measured on the final stretch over which the errors keep decreasing.
        var start = usable.Count - 1;
        while (start > 0 && usable[start - 1] > usable[start]) start--;
        var run = usable.Skip(Math.Max(0, start)).ToList();
        if (run.Count < 4) return [];
        var windows = new List<double>();
        for (var k = 0; k + 2 < run.Count; k++)
        {
            var denominator = Math.Log(run[k] / run[k + 1]);
            if (denominator == 0) continue;
            windows.Add(Math.Log(run[k + 1] / run[k + 2]) / denominator);
        }
        return [.. windows];
    }

    /// <summary>
    /// Residual |f(x̂)| at the last iterate, an error estimate (the last step, or the bracket length when given), and the measured order: from errors
    /// against <paramref name="reference"/> when supplied, otherwise from successive step sizes, labelled accordingly. A small residual is never
    /// presented as a small error, nor the reverse: at a multiple root the residual is far smaller than the error.
    /// </summary>
    public static RootDiagnostics Diagnose(IReadOnlyList<double> iterates, Func<double, double> f, double? reference = null, double? bracketLength = null)
    {
        ArgumentNullException.ThrowIfNull(iterates);
        if (iterates.Count == 0) return new(double.NaN, double.NaN, "none", double.NaN, OrderBasis.None, [], "none", "unverified", "No iterates were given.");
        var last = iterates[^1];
        var residual = Math.Abs(SafeEval(f, last));
        double error; string basis;
        if (reference is { } r) { error = Math.Abs(last - r); basis = "distance to the reference root"; }
        else if (bracketLength is { } len) { error = len; basis = "bracket length (a bound)"; }
        else if (iterates.Count >= 2) { error = Math.Abs(iterates[^1] - iterates[^2]); basis = "last step (an estimate, not a bound)"; }
        else { error = double.NaN; basis = "none"; }
        ImmutableArray<double> windows;
        OrderBasis orderBasis;
        if (reference is { } root)
        {
            var floor = 4 * Ulp(root);
            windows = OrderWindows([.. iterates.Select(x => Math.Abs(x - root))], floor);
            orderBasis = windows.IsEmpty ? OrderBasis.None : OrderBasis.ReferenceErrors;
        }
        else
        {
            var steps = new List<double>();
            for (var k = 1; k < iterates.Count; k++) steps.Add(Math.Abs(iterates[k] - iterates[k - 1]));
            windows = OrderWindows(steps, 4 * Ulp(last));
            orderBasis = windows.IsEmpty ? OrderBasis.None : OrderBasis.StepSizes;
        }
        var order = windows.IsEmpty ? double.NaN : windows[^1];
        var stopping = bracketLength is not null ? "bracket length" : "step size together with the residual";
        var note = windows.IsEmpty
            ? "Fewer than four usable errors above rounding level, so no order is reported."
            : $"Order measured from {(orderBasis == OrderBasis.ReferenceErrors ? "errors against the reference" : "successive step sizes")}: windows {string.Join(", ", windows.Select(w => w.ToString("G3")))}; the last is reported. This is a measurement, not a proof.";
        if (double.IsFinite(error) && error > 0 && residual > 0 && residual < 1e-3 * error)
            note += $" The residual {residual:G3} is much smaller than the error {error:G3}: a small residual does not mean a small error here, as at a multiple root.";
        return new(residual, error, basis, order, orderBasis, windows, stopping, windows.IsEmpty ? "unverified" : "estimate", note);
    }

    /// <summary>The spacing of doubles at x: the gap to the next double away from zero.</summary>
    public static double Ulp(double x)
    {
        var a = Math.Abs(x);
        if (!double.IsFinite(a)) return double.NaN;
        return Math.BitIncrement(a) - a;
    }

    /// <summary>
    /// Classifies how an iteration ended. <c>converged</c> needs both the last step within the tolerance and the residual within
    /// <paramref name="residualTolerance"/>; a repeat of the last point (a fixed point at working precision) counts as a zero step. <c>cycle</c>: the
    /// last iterate equals one two to eight steps back. <c>stagnated</c>: the step is below the spacing of doubles but the residual is not small, or
    /// |f| has not improved over the last five iterates. <c>diverged</c>: |x| and |f| have grown for five iterates in a row, or a value is not finite.
    /// <c>budget</c>: the iteration limit. A tolerance finer than the spacing of doubles at the iterate cannot be met; it is clipped to that spacing
    /// and the clipping is reported.
    /// </summary>
    public static TerminationReport ClassifyTermination(IReadOnlyList<double> iterates, Func<double, double> f, NumericalTolerance tolerance, double residualTolerance, int? iterationLimit = null)
    {
        ArgumentNullException.ThrowIfNull(iterates);
        if (iterates.Count == 0) return new(TerminationClass.Budget, "No iterates.", 0, double.NaN, double.NaN, false);
        var x = iterates[^1];
        if (!double.IsFinite(x)) return new(TerminationClass.Diverged, "The last iterate is not finite.", 0, double.NaN, double.NaN, false);
        var spacing = Ulp(x);
        var requested = tolerance.Threshold(x);
        var clipped = requested < spacing;
        var used = Math.Max(requested, spacing);
        var clipNote = clipped ? $" The requested tolerance {requested:G3} is below the spacing of doubles {spacing:G3} at the iterate and cannot be met; it was clipped to that spacing." : "";
        var fx = SafeEval(f, x);
        var step = iterates.Count >= 2 ? Math.Abs(iterates[^1] - iterates[^2]) : double.PositiveInfinity;
        var residualOk = double.IsFinite(fx) && Math.Abs(fx) <= residualTolerance;
        if (step <= used && residualOk)
            return new(TerminationClass.Converged, $"The last step {step:G3} is within the tolerance {used:G3} and the residual {Math.Abs(fx):G3} is within {residualTolerance:G3}." + (step == 0 ? " The last iterate repeats the one before: a fixed point at working precision." : "") + clipNote, 0, spacing, used, clipped);
        for (var back = 2; back <= 8 && back < iterates.Count; back++)
            if (iterates[^(back + 1)] == x && !residualOk)
                return new(TerminationClass.Cycle, $"The iterate {x:G17} repeats the one {back} steps earlier, a cycle of length {back}." + clipNote, back, spacing, used, clipped);
        if (step <= spacing && !residualOk)
            return new(TerminationClass.Stagnated, $"The step {step:G3} is at the spacing of doubles {spacing:G3} but the residual {Math.Abs(fx):G3} exceeds {residualTolerance:G3}; this is not shown to be near a root." + clipNote, 0, spacing, used, clipped);
        if (iterates.Count >= 6)
        {
            var tail = iterates.Skip(iterates.Count - 6).ToList();
            var values = tail.Select(t => Math.Abs(SafeEval(f, t))).ToList();
            var growing = true;
            for (var k = 1; k < tail.Count; k++) if (!(Math.Abs(tail[k]) > Math.Abs(tail[k - 1]) && values[k] > values[k - 1])) { growing = false; break; }
            if (growing || values.Any(v => !double.IsFinite(v)))
                return new(TerminationClass.Diverged, "|x| and |f| grew over each of the last five steps." + clipNote, 0, spacing, used, clipped);
            if (iterationLimit is null || iterates.Count - 1 < iterationLimit)
            {
                var bestBefore = values.Take(1).Min();
                if (values.Skip(1).All(v => v >= bestBefore))
                    return new(TerminationClass.Stagnated, "|f| did not improve on its value five iterates earlier." + clipNote, 0, spacing, used, clipped);
            }
        }
        return new(TerminationClass.Budget, (iterationLimit is { } limit ? $"The iteration limit of {limit} was reached" : "The iteration ended") + $" with step {step:G3} and residual {Math.Abs(fx):G3}, short of the tolerance." + clipNote, 0, spacing, used, clipped);
    }

    // ---- helpers ----------------------------------------------------------------------------------------------------------------------------------

    private static double SafeEval(Func<double, double> f, double x)
    {
        try { var y = f(x); return double.IsFinite(y) ? y : double.NaN; }
        catch (Exception e) when (e is ArithmeticException or ArgumentException or InvalidOperationException) { return double.NaN; }
    }

    private static ScalarRootRun Refused(string method, string problem, NumericalTolerance tolerance)
        => new(NumericalOutcome<double>.Refused(NumericalStatus.InvalidArgument, method, problem, tolerance), double.NaN, double.NaN, 0, 0, method);

    private static ScalarRootRun Bracketed(NumericalOutcome<double> outcome, double lower, double upper, int fast, int bisect, string route, string? rule = null)
        => new(outcome, lower, upper, fast, bisect, route, rule);

    private static NumericalOutcome<double> Exact(double x, string method, Probe probe, List<IterationRecord> history, NumericalTolerance tolerance, int iterations = 0)
        => Outcomes.Result(NumericalStatus.Converged, x, method, iterations, probe.Count, 0, NumericalErrorKind.Exact, 0, history, tolerance);

    private static NumericalOutcome<double> NoBracket(string method, Probe probe, List<IterationRecord> history, NumericalTolerance tolerance)
        => Outcomes.Result(NumericalStatus.NoBracket, double.NaN, method, 0, probe.Count, double.NaN, NumericalErrorKind.None, double.NaN, history, tolerance, "The function has the same sign at both ends, so the interval is not a bracket.");
}
