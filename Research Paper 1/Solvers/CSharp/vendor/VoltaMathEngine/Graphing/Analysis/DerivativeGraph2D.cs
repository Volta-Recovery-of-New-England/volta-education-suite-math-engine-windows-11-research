using VoltaMathEngine.Graphing.Analysis;

namespace VoltaMathEngine.Graphing;

/// <summary>
/// <c>derivgraph(f, x, n)</c> or <c>derivgraph(f, x, n, vector(a, b))</c> on the 2D graph: f and its exact derivatives f′ … f⁽ⁿ⁾ drawn together over
/// [a, b] (default [−10, 10]), each broken at its break points so a jump or a pole is never bridged by a line. <c>accumgraph(f, x, a)</c> or
/// <c>accumgraph(f, x, a, vector(lo, hi))</c>: f and its accumulation function F(x) = ∫ₐˣ f, with F drawn only on the interval around a where it holds.
/// </summary>
public static class DerivativeGraph2D
{
    public const string Shape = "Write it as derivgraph(f, x, n) or derivgraph(f, x, n, vector(a, b)), for example derivgraph(x^3 - 3*x, x, 2).";
    public const string AccumulationShape = "Write it as accumgraph(f, x, a) or accumgraph(f, x, a, vector(lo, hi)), for example accumgraph(2*x, x, 0).";

    public static bool IsDerivativeGraph(string? text)
        => text?.TrimStart().StartsWith("derivgraph(", StringComparison.OrdinalIgnoreCase) == true || IsAccumulationGraph(text);

    /// <summary>accumgraph with a base point only (3 arguments) or a base point and a drawing range given as a vector; accumgraph(f, x, a, b) with a number b is the integral value and is not drawn.</summary>
    public static bool IsAccumulationGraph(string? text)
    {
        if (text?.TrimStart().StartsWith("accumgraph(", StringComparison.OrdinalIgnoreCase) != true) return false;
        var parsed = new Parsing.MathExpressionParser().Parse(text);
        return parsed.IsSuccess && parsed.Expression is Expressions.FunctionExpression { Arguments.Length: 3 or 4 } call
            && (call.Arguments.Length == 3 || call.Arguments[3] is Expressions.FunctionExpression { Name: "vector" });
    }

    /// <summary>Samples per drawn curve; the default is the Balanced level.</summary>
    public const int DefaultSteps = 800;

    /// <summary>
    /// Builds the drawing. Without a typed range the drawing covers <paramref name="view"/> (the page's visible x-range) or [−10, 10]. The sample count
    /// per curve is <paramref name="steps"/> when given, otherwise two thirds of the profile's curve samples (800 at Balanced).
    /// </summary>
    public static OdeCurveResult TryBuild(string text, int? steps = null, Graph2DDetailProfile? profile = null, (double From, double To)? view = null)
    {
        var parsed = new Parsing.MathExpressionParser().Parse(text);
        var accumulation = text.TrimStart().StartsWith("accumgraph(", StringComparison.OrdinalIgnoreCase);
        var shape = accumulation ? AccumulationShape : Shape;
        if (!parsed.IsSuccess || parsed.Expression is not Expressions.FunctionExpression { Arguments.Length: 3 or 4 } call || call.Arguments[1] is not Expressions.SymbolExpression variable)
            return new(null, shape, null);
        var n = Math.Max(16, steps ?? (profile ?? Graph2DDetailProfile.Balanced).CurveSamples * 2 / 3);
        try
        {
            double from = -10, to = 10;
            if (view is { } v && double.IsFinite(v.From) && double.IsFinite(v.To) && v.From < v.To) (from, to) = v;
            if (call.Arguments.Length == 4)
            {
                if (call.Arguments[3] is not Expressions.FunctionExpression { Name: "vector", Arguments.Length: 2 } range
                    || !NumericalMethods.NumericalOperations.TryConstant(range.Arguments[0], out from) || !NumericalMethods.NumericalOperations.TryConstant(range.Arguments[1], out to) || !(from < to))
                    return new(null, "The range must be vector(a, b) with a < b. " + shape, null);
            }
            var samples = new List<GraphPathSample>();
            var (fBreaks, fComplete) = GraphAnalysisOperations.FunctionBreaks(call.Arguments[0], variable.Name);
            var f = call.Arguments[0];
            var x = variable.Name;
            var mark = (to - from) / 150;
            if (accumulation && call.Arguments[2] is Expressions.FunctionExpression { Name: "vector", Arguments.Length: 2 } limits)
                return VariableLimitsGraph(samples, f, x, limits.Arguments[0], limits.Arguments[1], fBreaks, from, to, n);
            if (accumulation) return AccumulationGraph(samples, f, x, call.Arguments[2], fBreaks, fComplete, from, to, n, mark);

            if (!Calculus.Ex.TryRational(call.Arguments[2], out var count) || !count.Denominator.IsOne || count.Numerator < 1 || count.Numerator > 6) return new(null, "The number of derivatives must be a whole number from 1 to 6. " + Shape, null);
            var (derivatives, breaks, complete) = GraphAnalysisOperations.Derivatives(f, x, (int)count.Numerator);
            AddCurve(samples, f, x, fBreaks, from, to, n);
            for (var k = 0; k < derivatives.Count; k++) AddCurve(samples, derivatives[k], x, breaks[k], from, to, n);
            string Name(int k) => k switch { 0 => "f", 1 => "f′", 2 => "f″", 3 => "f‴", _ => $"f⁽{k}⁾" };
            var names = string.Join(", ", Enumerable.Range(0, derivatives.Count + 1).Select(Name));
            var notes = new List<string> { $"Curves in order: {names}, drawn on [{from:G6}, {to:G6}], each broken at its break points{(complete && fComplete ? "" : " (the search for break points was not complete)")}; the derivatives are exact, the samples floating point" };

            // A jump in one curve is drawn as open circles at its two one-sided limits, never joined; the next derivative then contains J·δ(x − c),
            // drawn as an upward or downward arrow of height J (the weight), which is a distribution and not the graph of a function.
            var marks = new List<string>();
            for (var k = 0; k <= derivatives.Count; k++)
            {
                var curve = k == 0 ? f : derivatives[k - 1];
                var curveBreaks = k == 0 ? fBreaks : breaks[k - 1];
                foreach (var point in curveBreaks.Where(b => b.Kind == "jump" && b.At >= from && b.At <= to))
                {
                    if (GraphAnalysisOperations.JumpWeight(curve, x, point.Point) is not { } jump
                        || !NumericalMethods.NumericalOperations.TryConstant(jump.Left, out var left) || !NumericalMethods.NumericalOperations.TryConstant(jump.Right, out var right)) continue;
                    Circle(samples, point.At, left, mark);
                    Circle(samples, point.At, right, mark);
                    if (k < derivatives.Count) Arrow(samples, point.At, right - left, mark);
                    marks.Add($"{Name(k)} jumps at x = {Show(point.Point)} from {Show(jump.Left)} to {Show(jump.Right)} (open circles); the next derivative {Name(k + 1)} contains {Show(jump.Weight)}·δ(x − {Show(point.Point)}) there{(k < derivatives.Count ? $", drawn as an arrow of height {Show(jump.Weight)}" : " (not drawn; ask for one more derivative)")}");
                }
            }
            notes.AddRange(marks);
            notes.AddRange(SignCharts(samples, f, x, from, to, mark));
            return new(samples, null, string.Join(". ", notes) + ".");
        }
        catch (GraphAnalysisRefusal stop) { return new(null, $"{stop.Code}: {stop.Message}", null); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException or Calculus.Variations.VariationsStop)
        {
            return new(null, ex.Message + " " + shape, null);
        }
    }

    internal static string Show(Expressions.ExpressionNode node) => Ui.ReadableMathFormatter.Format(node);
    internal static string Show(double value) => double.IsPositiveInfinity(value) ? "∞" : double.IsNegativeInfinity(value) ? "−∞" : value.ToString("G6", System.Globalization.CultureInfo.InvariantCulture);

    /// <summary>
    /// accumgraph(f, x, a): f, then F(x) = ∫ₐˣ f piece by piece, continued across breaks of f where the improper integral converges or exists as a
    /// principal value, with the horizontal asymptote of F at an infinite end where F converges.
    /// </summary>
    private static OdeCurveResult AccumulationGraph(List<GraphPathSample> samples, Expressions.ExpressionNode f, string x, Expressions.ExpressionNode a,
        IReadOnlyList<GraphAnalysisOperations.BreakPoint> fBreaks, bool fComplete, double from, double to, int n, double mark)
    {
        var (pieces, junctions, exact) = GraphAnalysisOperations.AccumulationPieces(f, x, a, from, to);
        AddCurve(samples, f, x, fBreaks, from, to, n);
        var drawn = new List<string>();
        foreach (var piece in pieces)
        {
            double lo = Math.Max(from, piece.From), hi = Math.Min(to, piece.To);
            if (!(lo < hi)) continue;
            AddCurve(samples, piece.F, x, [], lo, hi, n, open: (piece.From > from, piece.To < to));
            drawn.Add($"F = {Show(piece.F)} on ({Show(piece.From)}, {Show(piece.To)})");
        }
        var notes = new List<string>
        {
            $"First curve: f. Then F(x) = ∫ from {Show(a)} to x of f, with base point {Show(a)} and F({Show(a)}) = 0: " + string.Join("; ", drawn),
        };
        foreach (var junction in junctions.OrderBy(static j => j.At))
        {
            var at = junction.Point is { } p ? Show(p) : Show(junction.At);
            var inView = junction.At >= from && junction.At <= to;
            switch (junction.Kind)
            {
                case "integrable":
                    if (junction.Limit is { } value && NumericalMethods.NumericalOperations.TryConstant(value, out var y))
                    {
                        if (inView) Circle(samples, junction.At, y, mark);
                        notes.Add($"At x = {at} the improper integral converges and F = {Show(value)} is continuous (dot), but F′ = f can fail there because f is not continuous");
                    }
                    break;
                case "principalvalue":
                    if (inView) Diamond(samples, junction.At, 0, mark);
                    notes.Add($"At x = {at} F is unbounded on both sides, and F beyond it is the Cauchy principal value (symmetric exclusion of x = {at}), marked with a diamond on the axis; the ordinary improper integral diverges");
                    break;
                case "divergent" when double.IsInfinity(junction.At):
                    notes.Add($"divergent: F → {(junction.InfinitySign > 0 ? "+∞" : "−∞")} as x → {Show(junction.At)}");
                    break;
                case "divergent":
                    notes.Add($"divergent: F → {(junction.InfinitySign > 0 ? "+∞" : "−∞")} as x approaches {at} from the side of the base point, so F is not continued past it");
                    break;
                case "endpoint":
                    if (junction.Limit is { } end && NumericalMethods.NumericalOperations.TryConstant(end, out var ey))
                    {
                        if (inView) Circle(samples, junction.At, ey, mark);
                        notes.Add($"f is not defined beyond x = {at}; the improper integral converges there, F → {Show(end)} (dot)");
                    }
                    else notes.Add($"f is not defined beyond x = {at}{(junction.InfinitySign != 0 ? $"; F → {(junction.InfinitySign > 0 ? "+∞" : "−∞")} there (divergent)" : "")}");
                    break;
                case "asymptote" when junction.Limit is { } limit && NumericalMethods.NumericalOperations.TryConstant(limit, out var level):
                    Dashed(samples, from, to, level, n);
                    notes.Add($"The improper integral converges as x → {Show(junction.At)}: F → {Show(limit)}, drawn as a dashed horizontal asymptote");
                    break;
                case "split":
                    break;
                default:
                    notes.Add($"unresolved: what F does at x = {at} was not decided, so F is not drawn past it");
                    break;
            }
        }
        notes.Add(exact
            ? "Status exact: F′ = f checked symbolically, and the constants across breaks and the limits are exact"
            : $"Status {(fComplete ? "conditional" : "conditional (the search for breaks of f was not complete)")}: part of F or its continuation was checked at sample points only");
        return new(samples, null, string.Join(". ", notes) + ".");
    }

    /// <summary>
    /// accumgraph(f, x, vector(g, h)): H(x) = ∫ from g(x) to h(x) of f, and over it the Leibniz rule f(h)h′ − f(g)g′, which must coincide with H′.
    /// </summary>
    private static OdeCurveResult VariableLimitsGraph(List<GraphPathSample> samples, Expressions.ExpressionNode f, string x, Expressions.ExpressionNode lower, Expressions.ExpressionNode upper,
        IReadOnlyList<GraphAnalysisOperations.BreakPoint> fBreaks, double from, double to, int n)
    {
        var (h, dH, leibniz, exact, breaks) = GraphAnalysisOperations.VariableLimits(f, x, lower, upper);
        AddCurve(samples, h, x, [], from, to, n);
        AddCurve(samples, dH, x, [], from, to, n);
        AddCurve(samples, leibniz, x, [], from, to, n);
        var agreement = exact ? "H′ − (f(h)h′ − f(g)g′) simplifies to 0, so the overlay is exact" : CompareAtSamples(dH, leibniz, x, from, to);
        var caveat = breaks.Count == 0 ? "f is continuous on the real line, so the rule holds for every x" : "the rule needs f continuous between g(x) and h(x), which fails where that interval contains " + string.Join(", ", breaks.Select(b => $"x = {Show(b.Point)} ({b.Kind})"));
        return new(samples, null, $"Curves in order: H(x) = ∫ from {Show(lower)} to {Show(upper)} of f = {Show(h)}; H′ = {Show(dH)}; the Leibniz rule f(h)h′ − f(g)g′ = {Show(leibniz)}, drawn over H′ as a consistency overlay. {agreement}; {caveat}.");
    }

    private static string CompareAtSamples(Expressions.ExpressionNode a, Expressions.ExpressionNode b, string x, double from, double to)
    {
        if (!Calculus.DoubleFunction.TryCompile(a, x, out var fa, out _) || !Calculus.DoubleFunction.TryCompile(b, x, out var fb, out _)) return "unresolved: the two sides could not be compared";
        var worst = 0.0;
        for (var i = 0; i <= 64; i++)
        {
            var t = from + (to - from) * (i + 0.37) / 65;
            double u = fa(t), v = fb(t);
            if (!double.IsFinite(u) || !double.IsFinite(v)) continue;
            worst = Math.Max(worst, Math.Abs(u - v) / Math.Max(1, Math.Abs(v)));
        }
        return worst <= 1e-9 ? "numerical: H′ and the Leibniz rule agree at 65 sample points, which is evidence and not a proof" : $"inconsistent: H′ and the Leibniz rule differ (relative difference up to {worst:G3})";
    }

    /// <summary>
    /// The exact sign charts of f′ (monotonicity of f) and f″ (concavity of f), when they are rational functions: a circle on f where f′ changes sign
    /// (an extremum) and a diamond where f″ changes sign (an inflection point), and the intervals in the note.
    /// </summary>
    private static IEnumerable<string> SignCharts(List<GraphPathSample> samples, Expressions.ExpressionNode f, string x, double from, double to, double mark)
    {
        if (!Calculus.DoubleFunction.TryCompile(f, x, out var fx, out _)) yield break;
        var first = GraphAnalysisOperations.Derivative(f, x);
        var second = GraphAnalysisOperations.Derivative(first, x);
        foreach (var (g, name, up, down, glyph) in new[] { (first, "f′", "increasing", "decreasing", 0), (second, "f″", "concave up", "concave down", 1) })
        {
            var chart = GraphAnalysisOperations.SignChart(g, x);
            if (chart is null) { yield return $"No exact sign chart of {name}: it is not a rational function of {x}"; continue; }
            var words = chart.Select(i => $"{(i.Sign switch { 1 => up, -1 => down, 0 => "constant", _ => "undecided" })} on ({i.Lower ?? "−∞"}, {i.Upper ?? "∞"})");
            var changes = new List<string>();
            for (var i = 0; i + 1 < chart.Count; i++)
            {
                var c = chart[i].To;
                if (chart[i].Sign is not (1 or -1) || chart[i + 1].Sign is not (1 or -1) || chart[i].Sign == chart[i + 1].Sign || chart[i + 1].From != c) continue;
                var y = fx(c);
                if (!double.IsFinite(y)) continue;
                if (c >= from && c <= to) { if (glyph == 0) Circle(samples, c, y, mark); else Diamond(samples, c, y, mark); }
                changes.Add(glyph == 0 ? $"{(chart[i].Sign > 0 ? "maximum" : "minimum")} at x = {chart[i].Upper}" : $"inflection at x = {chart[i].Upper}");
            }
            yield return $"Sign chart of {name} (exact): f is {string.Join(", ", words)}" + (changes.Count > 0 ? $"; {string.Join(", ", changes)} ({(glyph == 0 ? "circles" : "diamonds")} on f)" : "");
        }
    }

    internal static void Circle(List<GraphPathSample> samples, double cx, double cy, double r)
    {
        for (var i = 0; i <= 16; i++)
        {
            var t = 2 * Math.PI * i / 16;
            samples.Add(new(samples.Count, new GraphCoordinate(cx + r * Math.Cos(t), cy + r * Math.Sin(t)), IsSegmentBreak: i == 0));
        }
    }

    internal static void Diamond(List<GraphPathSample> samples, double cx, double cy, double r)
    {
        (double, double)[] corners = [(r, 0), (0, r), (-r, 0), (0, -r), (r, 0)];
        for (var i = 0; i < corners.Length; i++) samples.Add(new(samples.Count, new GraphCoordinate(cx + corners[i].Item1, cy + corners[i].Item2), IsSegmentBreak: i == 0));
    }

    /// <summary>A delta of weight w at c: a vertical arrow from (c, 0) to (c, w) with its head at the tip.</summary>
    internal static void Arrow(List<GraphPathSample> samples, double c, double w, double r)
    {
        samples.Add(new(samples.Count, new GraphCoordinate(c, 0), IsSegmentBreak: true));
        samples.Add(new(samples.Count, new GraphCoordinate(c, w)));
        var back = Math.Sign(w) * Math.Min(Math.Abs(w) / 3, 3 * r);
        samples.Add(new(samples.Count, new GraphCoordinate(c - r, w - back), IsSegmentBreak: true));
        samples.Add(new(samples.Count, new GraphCoordinate(c, w)));
        samples.Add(new(samples.Count, new GraphCoordinate(c + r, w - back)));
    }

    /// <summary>A horizontal dashed line y = level across [from, to]: 40 dashes, each its own piece.</summary>
    internal static void Dashed(List<GraphPathSample> samples, double from, double to, double level, int n)
    {
        const int dashes = 40;
        var width = (to - from) / dashes;
        for (var i = 0; i < dashes; i++)
        {
            samples.Add(new(samples.Count, new GraphCoordinate(from + i * width, level), IsSegmentBreak: true));
            samples.Add(new(samples.Count, new GraphCoordinate(from + (i + 0.5) * width, level)));
        }
    }

    /// <summary>
    /// One curve as a new piece, broken after every break point passed between samples and wherever the value is not finite. With
    /// <paramref name="open"/> set, the ends at a break of f are pulled in by one step so the curve is not drawn into the point where it fails.
    /// </summary>
    internal static void AddCurve(List<GraphPathSample> samples, Expressions.ExpressionNode expression, string variable, IReadOnlyList<GraphAnalysisOperations.BreakPoint> breaks, double from, double to, int steps, (bool Low, bool High) open = default)
    {
        if (!Calculus.DoubleFunction.TryCompile(expression, variable, out var f, out _)) return;
        var start = true;
        double? previousX = null;
        for (var i = 0; i <= steps; i++)
        {
            if (i == 0 && open.Low || i == steps && open.High) continue;
            var px = from + (to - from) * i / steps;
            if (previousX is { } last && breaks.Any(b => b.At > last && b.At <= px)) start = true;
            previousX = px;
            var py = f(px);
            if (!double.IsFinite(py)) { start = true; continue; }
            samples.Add(new(samples.Count, new GraphCoordinate(px, py), IsSegmentBreak: start));
            start = false;
        }
    }
}
