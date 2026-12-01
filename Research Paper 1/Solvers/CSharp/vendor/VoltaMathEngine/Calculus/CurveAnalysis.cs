using System.Collections.Immutable;
using System.Globalization;
using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Calculus;

public enum CriticalKind { Stationary, DerivativeUndefined, Endpoint }

/// <summary>A point on the curve. <see cref="Exact"/> is set only when an exact abscissa came from the solver or was confirmed by exact substitution.</summary>
public sealed record CurvePoint(double At, ExpressionNode? Exact, double Value, ExpressionNode? ExactValue, CriticalKind Kind, string Note);

public enum ExtremumKind { LocalMinimum, LocalMaximum, NotAnExtremum, Undetermined }

public sealed record CriticalClassification(CurvePoint Point, ExtremumKind Kind, string Test, string Evidence, ImmutableArray<TheoremApplication> Theorems)
{
    public bool IsExtremum => Kind is ExtremumKind.LocalMinimum or ExtremumKind.LocalMaximum;
}

public enum Trend { Increasing, Decreasing, Constant, Unknown }

/// <summary>An interval on which the first derivative has one sign. <see cref="Certified"/> means interval evaluation proved the sign over the whole piece, not just at a sample.</summary>
public sealed record TrendInterval(double Lower, double Upper, ExpressionNode? ExactLower, ExpressionNode? ExactUpper, Trend Trend, bool Certified);

public enum Concavity { Up, Down, Linear, Unknown }

public sealed record ConcavityInterval(double Lower, double Upper, ExpressionNode? ExactLower, ExpressionNode? ExactUpper, Concavity Concavity, bool Certified);

public sealed record InflectionPoint(CurvePoint Point, Concavity Before, Concavity After);

/// <summary>A global extremum on a closed interval, attained at one or more of the listed points. Proven is false when the critical-point list rests on the numerical scan alone, so an unfound critical point is not ruled out.</summary>
public sealed record GlobalExtremum(bool IsMaximum, CurvePoint Point, ImmutableArray<double> AlsoAttainedAt, bool Proven);

/// <summary>Where the exact roots of the derivatives come from. The default is the shared real-equation solver; a numerical scan always runs alongside as a cross-check.</summary>
public sealed record CurveAnalysisOptions
{
    public int ScanCells { get; init; } = 1200;

    /// <summary>Half-width of the window analysed when the domain is unbounded. Results on a truncated domain are never presented as global.</summary>
    public double Window { get; init; } = 20;
}

public sealed record CurveSummary(
    CalculusStatus Status,
    ExpressionNode Function,
    string Variable,
    CalculusInterval Domain,
    bool Truncated,
    ExpressionNode? Derivative,
    ExpressionNode? SecondDerivative,
    ImmutableArray<CurvePoint> CriticalPoints,
    ImmutableArray<CriticalClassification> Classifications,
    ImmutableArray<TrendInterval> Trends,
    ImmutableArray<ConcavityInterval> Concavities,
    ImmutableArray<InflectionPoint> Inflections,
    GlobalExtremum? GlobalMaximum,
    GlobalExtremum? GlobalMinimum,
    ImmutableArray<ExpressionNode> Singularities,
    bool RootSearchComplete,
    ImmutableArray<TheoremApplication> Theorems,
    ImmutableArray<CalculusRuleStep> Steps,
    ImmutableArray<string> Notes,
    string? Diagnostic = null)
{
    public bool IsAnalysed => Status is CalculusStatus.Exact or CalculusStatus.PartiallyUnevaluated;
}

/// <summary>
/// Derivative-based analysis of a curve on a domain: critical points, monotonicity, extrema, concavity, inflection points and global extrema. Exact roots come
/// from the shared solver; a numerical scan finds the same points independently and adds any the solver missed as approximate. A theorem name appears only
/// when every hypothesis was verified.
/// </summary>
public static class CurveAnalyzer
{
    public static CurveSummary Analyze(ExpressionNode function, string variable, CalculusInterval? domain = null, CurveAnalysisOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(function);
        ArgumentException.ThrowIfNullOrWhiteSpace(variable);
        options ??= new();
        var original = domain ?? CalculusInterval.All;
        var truncated = !original.IsBounded;
        var range = truncated
            ? new CalculusInterval(original.Lower ?? Ex.Literal(Math.Min(-options.Window, double.IsFinite(original.UpperValue) ? original.UpperValue - 1 : -options.Window)),
                original.Upper ?? Ex.Literal(Math.Max(options.Window, double.IsFinite(original.LowerValue) ? original.LowerValue + 1 : options.Window)), original.LowerClosed, original.UpperClosed)
            : original;
        var steps = new List<CalculusRuleStep>();
        var notes = new List<string>();
        CurveSummary Refuse(CalculusStatus status, string diagnostic) => new(status, function, variable, range, truncated, null, null, [], [], [], [], [], null, null, [], false, [], [.. steps], [.. notes], diagnostic);

        var engine = new HigherDerivatives();
        var first = engine.Nth(function, variable, 1);
        var second = engine.Nth(function, variable, 2);
        if (!first.IsExact || first.Expression is null) return Refuse(first.Status == CalculusStatus.Exact ? CalculusStatus.Unevaluated : first.Status, "The first derivative is not available exactly: " + first.Diagnostic);
        if (!second.IsExact || second.Expression is null) return Refuse(second.Status == CalculusStatus.Exact ? CalculusStatus.Unevaluated : second.Status, "The second derivative is not available exactly: " + second.Diagnostic);
        if (!DoubleFunction.TryCompile(function, variable, out var f, out var problem)) return Refuse(CalculusStatus.Unsupported, "The function cannot be evaluated numerically: " + problem);
        if (!DoubleFunction.TryCompile(first.Expression, variable, out var f1, out _) || !DoubleFunction.TryCompile(second.Expression, variable, out var f2, out _))
            return Refuse(CalculusStatus.Unsupported, "A derivative cannot be evaluated numerically.");
        var lo = range.LowerValue;
        var hi = range.UpperValue;
        steps.Add(new("critical-points", "Stationary points are the roots of the first derivative; points where it is undefined are candidates too.", function, first.Expression));
        if (truncated) notes.Add("The domain is unbounded, so the analysis covers the window [" + Format(lo) + ", " + Format(hi) + "] and global statements are not made.");

        // Points where the function or a derivative may fail to exist split the domain.
        var special = new List<double>();
        var singularities = new List<ExpressionNode>();
        var searchComplete = true;
        foreach (var expression in new[] { function, first.Expression, second.Expression })
        {
            var report = SingularityAnalyzer.Find(expression, variable, range);
            if (!report.IsComplete) { searchComplete = false; notes.AddRange(report.Notes); }
            foreach (var point in report.Points)
            {
                special.Add(point.Approximation);
                if (ReferenceEquals(expression, function) && singularities.All(s => s.CanonicalForm != point.Point.CanonicalForm)) singularities.Add(point.Point);
            }
        }
        var derivativeCheck = new CalculusDifferentiator().Differentiate(function, variable);
        foreach (var boundary in derivativeCheck.BoundaryPoints)
        {
            var at = Numeric(boundary);
            if (double.IsFinite(at)) special.Add(at);
        }
        var breaks = Tidy(special.Where(p => p > lo && p < hi));

        var criticalRoots = RootsOf(first.Expression, variable, range, f1, lo, hi, breaks, options, out var criticalComplete, notes);
        searchComplete &= criticalComplete;
        var inflectionRoots = RootsOf(second.Expression, variable, range, f2, lo, hi, breaks, options, out var inflectionComplete, notes);
        searchComplete &= inflectionComplete;

        var criticalPoints = new List<CurvePoint>();
        foreach (var root in criticalRoots) criticalPoints.Add(MakePoint(function, variable, f, root, CriticalKind.Stationary, "The first derivative is zero here."));
        foreach (var at in breaks)
        {
            if (singularities.Any(s => Math.Abs(Numeric(s) - at) < 1e-9)) continue;
            var value = f(at);
            if (double.IsFinite(value) && criticalPoints.All(c => Math.Abs(c.At - at) > 1e-9))
                criticalPoints.Add(new(at, null, value, null, CriticalKind.DerivativeUndefined, "The function is defined here but its derivative is not."));
        }
        criticalPoints.Sort(static (a, b) => a.At.CompareTo(b.At));

        var edges = new List<double> { lo };
        edges.AddRange(Tidy(breaks.Concat(criticalRoots.Select(static r => r.At)).Where(p => p > lo && p < hi)));
        edges.Add(hi);
        var trends = BuildTrends(first.Expression, variable, f1, edges, criticalRoots, breaks, singularities);
        var classifications = Classify(function, variable, f, f1, f2, criticalPoints, trends, second.Expression);

        var curvatureEdges = new List<double> { lo };
        curvatureEdges.AddRange(Tidy(breaks.Concat(inflectionRoots.Select(static r => r.At)).Where(p => p > lo && p < hi)));
        curvatureEdges.Add(hi);
        var concavities = BuildConcavities(second.Expression, variable, f2, curvatureEdges, inflectionRoots);
        var inflections = FindInflections(function, variable, f, concavities, singularities);
        steps.Add(new("monotonicity", "The sign of the first derivative on each piece decides whether the function rises or falls."));
        steps.Add(new("concavity", "The sign of the second derivative on each piece decides the concavity; inflection points are where it changes."));

        var theorems = new List<TheoremApplication>();
        GlobalExtremum? maximum = null, minimum = null;
        if (!truncated)
        {
            var allowed = ContinuityAnalyzer.OnInterval(function, variable, range);
            var evt = new TheoremApplication("extreme-value-theorem", [
                new("The interval is closed and bounded", range.LowerClosed && range.UpperClosed ? PrerequisiteStatus.Verified : PrerequisiteStatus.Disproven, "The domain is " + range + "."),
                new("The function is continuous on the interval", allowed.Status switch
                {
                    IntervalContinuityStatus.Continuous => PrerequisiteStatus.Verified,
                    IntervalContinuityStatus.HasDiscontinuity => PrerequisiteStatus.Disproven,
                    _ => PrerequisiteStatus.Unknown
                }, "Continuity check: " + allowed.Status + ".")]);
            theorems.Add(evt);
            if (evt.IsApplicable)
            {
                var candidates = new List<CurvePoint>(criticalPoints);
                candidates.Add(MakePoint(function, variable, f, new(lo, null), CriticalKind.Endpoint, "The left end of the interval."));
                candidates.Add(MakePoint(function, variable, f, new(hi, null), CriticalKind.Endpoint, "The right end of the interval."));
                candidates = [.. candidates.Where(static c => double.IsFinite(c.Value))];
                if (candidates.Count > 0)
                {
                    maximum = Extremum(candidates, true, criticalComplete);
                    minimum = Extremum(candidates, false, criticalComplete);
                    steps.Add(new("global-extrema", "On a closed interval a continuous function attains its extremes at a critical point or an end; the candidates were compared."));
                }
            }
            if (!criticalComplete) notes.Add("The critical points are not proven complete, so the global extrema are marked unproven.");
        }
        return new(searchComplete ? CalculusStatus.Exact : CalculusStatus.PartiallyUnevaluated, function, variable, range, truncated, first.Expression, second.Expression,
            [.. criticalPoints], [.. classifications], [.. trends], [.. concavities], [.. inflections], maximum, minimum, [.. singularities], searchComplete,
            [.. theorems, .. classifications.SelectMany(static c => c.Theorems)], [.. steps], [.. notes]);
    }

    // ---- roots ----

    private readonly record struct Root(double At, ExpressionNode? Exact);

    private static List<Root> RootsOf(ExpressionNode derivative, string variable, CalculusInterval range, Func<double, double> g, double lo, double hi, List<double> breaks,
        CurveAnalysisOptions options, out bool complete, List<string> notes)
    {
        var roots = new List<Root>();
        var solved = SingularityAnalyzer.RootsOf(derivative, variable, range);
        complete = solved.Complete;
        foreach (var note in solved.Notes) notes.Add(note);
        foreach (var root in solved.Roots)
            if (root.Approximation > lo && root.Approximation < hi) roots.Add(new(root.Approximation, root.Point));

        // The scan is independent of the solver: it finds sign changes and tangential zeros, and anything the solver missed is kept as approximate.
        foreach (var found in Scan(g, lo, hi, breaks, options.ScanCells))
        {
            if (roots.Any(r => Math.Abs(r.At - found) <= 1e-7 * Math.Max(1, Math.Abs(found)))) continue;
            roots.Add(new(found, RecogniseExact(derivative, variable, found)));
            if (solved.Complete) notes.Add("The scan found a root near " + Format(found) + " that the solver's complete list did not contain.");
            complete = false;
        }
        roots.Sort(static (a, b) => a.At.CompareTo(b.At));
        return roots;
    }

    private static IEnumerable<double> Scan(Func<double, double> g, double lo, double hi, List<double> breaks, int cells)
    {
        var edges = new List<double> { lo };
        edges.AddRange(breaks);
        edges.Add(hi);
        for (var s = 0; s + 1 < edges.Count; s++)
        {
            var a = edges[s] + 1e-9 * Math.Max(1, Math.Abs(edges[s]));
            var b = edges[s + 1] - 1e-9 * Math.Max(1, Math.Abs(edges[s + 1]));
            if (!(a < b)) continue;
            var xs = new double[cells + 1];
            var ys = new double[cells + 1];
            var scale = 0.0;
            for (var i = 0; i <= cells; i++)
            {
                xs[i] = a + (b - a) * i / cells;
                ys[i] = g(xs[i]);
                if (double.IsFinite(ys[i])) scale = Math.Max(scale, Math.Abs(ys[i]));
            }
            for (var i = 0; i < cells; i++)
            {
                if (!double.IsFinite(ys[i]) || !double.IsFinite(ys[i + 1])) continue;
                if (ys[i] == 0) { yield return xs[i]; continue; }
                if (ys[i] * ys[i + 1] < 0) yield return Bisect(g, xs[i], xs[i + 1]);
            }
            if (ys[cells] == 0 && double.IsFinite(ys[cells])) yield return xs[cells];
            // A tangential zero (even multiplicity) never changes sign, so look for local minima of |g| that reach zero.
            for (var i = 1; i < cells; i++)
            {
                if (!double.IsFinite(ys[i - 1]) || !double.IsFinite(ys[i]) || !double.IsFinite(ys[i + 1])) continue;
                var m = Math.Abs(ys[i]);
                if (m == 0 || ys[i - 1] * ys[i] <= 0 || ys[i] * ys[i + 1] <= 0) continue;
                if (m > Math.Abs(ys[i - 1]) || m > Math.Abs(ys[i + 1])) continue;
                var x = GoldenMinimum(g, xs[i - 1], xs[i + 1]);
                if (Math.Abs(g(x)) <= 1e-9 * Math.Max(1, scale)) yield return x;
            }
        }
    }

    private static double Bisect(Func<double, double> g, double lo, double hi)
    {
        var flo = g(lo);
        for (var i = 0; i < 200; i++)
        {
            var mid = (lo + hi) / 2;
            var fm = g(mid);
            if (!double.IsFinite(fm) || fm == 0) return mid;
            if (flo * fm < 0) hi = mid; else { lo = mid; flo = fm; }
            if (hi - lo <= 1e-15 * Math.Max(1, Math.Abs(mid))) break;
        }
        return (lo + hi) / 2;
    }

    private static double GoldenMinimum(Func<double, double> g, double lo, double hi)
    {
        var ratio = (Math.Sqrt(5) - 1) / 2;
        for (var i = 0; i < 120; i++)
        {
            var c = hi - ratio * (hi - lo);
            var d = lo + ratio * (hi - lo);
            if (Math.Abs(g(c)) < Math.Abs(g(d))) hi = d; else lo = c;
        }
        return (lo + hi) / 2;
    }

    /// <summary>An exact form for a located root, accepted only when exact substitution into the derivative simplifies to zero.</summary>
    private static ExpressionNode? RecogniseExact(ExpressionNode derivative, string variable, double approximate)
    {
        foreach (var candidate in Candidates(approximate))
        {
            var value = Ex.SimplifyKeeping(Ex.Substitute(derivative, variable, candidate), []);
            if (Ex.IsZero(value)) return candidate;
        }
        return null;
    }

    private static IEnumerable<ExpressionNode> Candidates(double value)
    {
        for (var q = 1; q <= 12; q++)
        {
            var p = Math.Round(value * q);
            if (Math.Abs(p / q - value) < 1e-9) yield return Ex.Div(Ex.Int((long)p), Ex.Int(q));
            var m = Math.Round(value * q / Math.PI);
            if (m != 0 && Math.Abs(m * Math.PI / q - value) < 1e-9) yield return Ex.Div(Ex.Mul(Ex.Int((long)m), Ex.Pi), Ex.Int(q));
        }
    }

    // ---- intervals ----

    private static List<TrendInterval> BuildTrends(ExpressionNode derivative, string variable, Func<double, double> g, List<double> edges, List<Root> roots, List<double> breaks, List<ExpressionNode> singularities)
    {
        var pieces = new List<TrendInterval>();
        for (var i = 0; i + 1 < edges.Count; i++)
        {
            var (trend, certified) = SignOn(derivative, variable, g, edges[i], edges[i + 1]);
            pieces.Add(new(edges[i], edges[i + 1], ExactAt(roots, edges[i]), ExactAt(roots, edges[i + 1]), trend switch { 1 => Trend.Increasing, -1 => Trend.Decreasing, 0 => Trend.Constant, _ => Trend.Unknown }, certified));
        }
        // A stationary point that does not change the direction does not split the rise or fall.
        var merged = new List<TrendInterval>();
        foreach (var piece in pieces)
        {
            if (merged.Count > 0 && merged[^1].Trend == piece.Trend && piece.Trend is Trend.Increasing or Trend.Decreasing
                && roots.Any(r => Math.Abs(r.At - piece.Lower) < 1e-9) && !breaks.Any(b => Math.Abs(b - piece.Lower) < 1e-9))
                merged[^1] = merged[^1] with { Upper = piece.Upper, ExactUpper = piece.ExactUpper, Certified = merged[^1].Certified && piece.Certified };
            else merged.Add(piece);
        }
        return merged;
    }

    private static List<ConcavityInterval> BuildConcavities(ExpressionNode second, string variable, Func<double, double> g, List<double> edges, List<Root> roots)
    {
        var pieces = new List<ConcavityInterval>();
        for (var i = 0; i + 1 < edges.Count; i++)
        {
            var (sign, certified) = SignOn(second, variable, g, edges[i], edges[i + 1]);
            pieces.Add(new(edges[i], edges[i + 1], ExactAt(roots, edges[i]), ExactAt(roots, edges[i + 1]), sign switch { 1 => Concavity.Up, -1 => Concavity.Down, 0 => Concavity.Linear, _ => Concavity.Unknown }, certified));
        }
        return pieces;
    }

    private static ExpressionNode? ExactAt(List<Root> roots, double at) => roots.FirstOrDefault(r => Math.Abs(r.At - at) < 1e-9).Exact;

    /// <summary>The sign of a function on a piece that holds no root: 1, -1, 0 for identically zero, or 2 when it could not be decided. Certified when interval evaluation agrees.</summary>
    private static (int Sign, bool Certified) SignOn(ExpressionNode expression, string variable, Func<double, double> g, double a, double b)
    {
        var samples = new List<double>();
        for (var i = 1; i <= 9; i++) samples.Add(g(a + (b - a) * i / 10));
        var finite = samples.Where(double.IsFinite).ToList();
        if (finite.Count < 3) return (2, false);
        if (finite.All(static v => Math.Abs(v) <= 1e-12)) return (0, false);
        var sign = finite.Count(static v => v > 1e-12);
        var negative = finite.Count(static v => v < -1e-12);
        if (sign > 0 && negative > 0) return (2, false);
        var s = sign > 0 ? 1 : -1;
        var inset = (b - a) * 1e-6;
        var enclosure = IntervalEnclosure.Of(expression, variable, a + inset, b - inset);
        var certified = enclosure is { } e && (s > 0 ? e.Low > 0 : e.High < 0);
        return (s, certified);
    }

    // ---- classification ----

    private static List<CriticalClassification> Classify(ExpressionNode function, string variable, Func<double, double> f, Func<double, double> f1, Func<double, double> f2,
        List<CurvePoint> criticalPoints, List<TrendInterval> trends, ExpressionNode secondDerivative)
    {
        var results = new List<CriticalClassification>();
        foreach (var point in criticalPoints)
        {
            var through = trends.FirstOrDefault(t => t.Lower < point.At - 1e-9 && t.Upper > point.At + 1e-9);
            var left = through ?? trends.LastOrDefault(t => t.Upper <= point.At + 1e-9 && t.Lower < point.At);
            var right = through ?? trends.FirstOrDefault(t => t.Lower >= point.At - 1e-9 && t.Upper > point.At);
            if (left is null || right is null) { results.Add(new(point, ExtremumKind.Undetermined, "none", "The point is at the edge of the analysed range.", [])); continue; }

            var byFirst = (left.Trend, right.Trend) switch
            {
                (Trend.Decreasing, Trend.Increasing) => ExtremumKind.LocalMinimum,
                (Trend.Increasing, Trend.Decreasing) => ExtremumKind.LocalMaximum,
                (Trend.Increasing, Trend.Increasing) or (Trend.Decreasing, Trend.Decreasing) => ExtremumKind.NotAnExtremum,
                _ => ExtremumKind.Undetermined
            };
            var firstTest = new TheoremApplication("first-derivative-test", [
                new("The function is continuous at the critical point", double.IsFinite(point.Value) ? PrerequisiteStatus.Verified : PrerequisiteStatus.Unknown, "The value is " + Format(point.Value) + "."),
                new("The first derivative has a known sign on each side", left.Trend != Trend.Unknown && right.Trend != Trend.Unknown ? PrerequisiteStatus.Verified : PrerequisiteStatus.Unknown,
                    "Left of the point the function is " + left.Trend + " and right of it " + right.Trend + ".")]);
            var kind = firstTest.IsApplicable ? byFirst : ExtremumKind.Undetermined;
            var test = "first-derivative";
            var evidence = "Left " + left.Trend + ", right " + right.Trend + ".";
            var cited = new List<TheoremApplication> { firstTest };

            if (point.Kind == CriticalKind.Stationary)
            {
                var curvature = f2(point.At);
                var secondTest = new TheoremApplication("second-derivative-test", [
                    new("The first derivative is zero at the point", Math.Abs(f1(point.At)) <= 1e-7 * Math.Max(1, Math.Abs(curvature)) ? PrerequisiteStatus.Verified : PrerequisiteStatus.Disproven, "f' = " + Format(f1(point.At)) + "."),
                    new("The second derivative exists near the point and is nonzero there", double.IsFinite(curvature) && Math.Abs(curvature) > 1e-9 ? PrerequisiteStatus.Verified : PrerequisiteStatus.Unknown, "f'' = " + Format(curvature) + ".")]);
                cited.Add(secondTest);
                if (secondTest.IsApplicable)
                {
                    var bySecond = curvature > 0 ? ExtremumKind.LocalMinimum : ExtremumKind.LocalMaximum;
                    if (kind != ExtremumKind.Undetermined && kind != bySecond)
                    {
                        kind = ExtremumKind.Undetermined;
                        evidence = "The first- and second-derivative tests disagree, so neither is trusted.";
                    }
                    else
                    {
                        kind = bySecond;
                        test = "second-derivative";
                        evidence = "f'' = " + Format(curvature) + " at the point, " + (curvature > 0 ? "positive" : "negative") + ".";
                    }
                }
            }
            results.Add(new(point, kind, test, evidence, [.. cited]));
        }
        return results;
    }

    private static List<InflectionPoint> FindInflections(ExpressionNode function, string variable, Func<double, double> f, List<ConcavityInterval> concavities, List<ExpressionNode> singularities)
    {
        var points = new List<InflectionPoint>();
        for (var i = 0; i + 1 < concavities.Count; i++)
        {
            var before = concavities[i];
            var after = concavities[i + 1];
            if (before.Concavity is not (Concavity.Up or Concavity.Down) || after.Concavity is not (Concavity.Up or Concavity.Down) || before.Concavity == after.Concavity) continue;
            var at = before.Upper;
            var value = f(at);
            if (!double.IsFinite(value) || singularities.Any(s => Math.Abs(Numeric(s) - at) < 1e-9)) continue;
            points.Add(new(MakePoint(function, variable, f, new(at, before.ExactUpper), CriticalKind.Stationary, "The concavity changes here."), before.Concavity, after.Concavity));
        }
        return points;
    }

    private static GlobalExtremum Extremum(List<CurvePoint> candidates, bool maximum, bool proven)
    {
        var best = maximum ? candidates.MaxBy(static c => c.Value)! : candidates.MinBy(static c => c.Value)!;
        var ties = candidates.Where(c => !ReferenceEquals(c, best) && Math.Abs(c.Value - best.Value) <= 1e-9 * Math.Max(1, Math.Abs(best.Value))).Select(static c => c.At).Order().ToImmutableArray();
        return new(maximum, best, ties, proven);
    }

    private static CurvePoint MakePoint(ExpressionNode function, string variable, Func<double, double> f, Root root, CriticalKind kind, string note)
    {
        var value = f(root.At);
        ExpressionNode? exactValue = null;
        if (root.Exact is not null)
        {
            var substituted = Ex.SimplifyKeeping(Ex.Substitute(function, variable, root.Exact), []);
            if (double.IsFinite(Numeric(substituted)) && Math.Abs(Numeric(substituted) - value) <= 1e-9 * Math.Max(1, Math.Abs(value))) exactValue = substituted;
        }
        return new(root.At, root.Exact, value, exactValue, kind, note);
    }

    private static List<double> Tidy(IEnumerable<double> values)
    {
        var ordered = values.Where(double.IsFinite).Order().ToList();
        var result = new List<double>();
        foreach (var v in ordered)
            if (result.Count == 0 || v - result[^1] > 1e-9 * Math.Max(1, Math.Abs(v))) result.Add(v);
        return result;
    }

    private static double Numeric(ExpressionNode node) => DoubleFunction.TryCompile(node, "\u0001", out var f, out _) ? f(0) : double.NaN;

    private static string Format(double value) => value.ToString("G6", CultureInfo.InvariantCulture);
}
