using System.Globalization;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.CrossDimensional;
using VoltaMathEngine.DifferentialEquations.Nullclines;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Graphing.Analysis;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Ui;

namespace VoltaMathEngine.Graphing;

/// <summary>
/// The 2D graph analyses drawn on the 2D graph page: the point and tangent at x = a, an arc length, the area between two graphs, the singular points
/// of a plane curve, intersections and contact, region membership, an extremal check, the components of a curve and a plane section of a surface.
/// Each one asks the engine for its answer and draws that answer; the note names the pieces in the order they are drawn and carries the engine's
/// status (exact, certified, numerical or unresolved). A missing provider is a structured refusal, never a local substitute.
/// </summary>
public static partial class AnalysisVisual2D
{
    /// <summary>The calls drawn here and how many arguments each one takes.</summary>
    private static readonly IReadOnlyDictionary<string, int[]> Arities = new Dictionary<string, int[]>(StringComparer.Ordinal)
    {
        ["graphpoint"] = [3], ["graphtangent"] = [3], ["graphlength"] = [4], ["areabetween"] = [5], ["curvesingular"] = [3],
        ["intersect"] = [4, 6], ["contact"] = [4], ["regionmember"] = [4, 5], ["extremalcheck"] = [6], ["curvetopology"] = [4], ["planeslice"] = [4, 5],
    };

    /// <summary>Vertices of a round marker glyph, a drawing style rather than a sample count.</summary>
    private const int GlyphVertices = 24;

    /// <summary>Dashes in a pole line, a drawing style rather than a sample count.</summary>
    private const int PoleDashes = 24;

    /// <summary>True for a call drawn here: one of the analysis names with an argument count it accepts.</summary>
    public static bool IsAnalysis(string? text)
    {
        if (string.IsNullOrWhiteSpace(text)) return false;
        var trimmed = text.TrimStart();
        var open = trimmed.IndexOf('(');
        if (open <= 0 || !Arities.TryGetValue(trimmed[..open].TrimEnd(), out var counts)) return false;
        var parsed = new Parsing.MathExpressionParser().Parse(text);
        return parsed.IsSuccess && parsed.Expression is FunctionExpression call && Arities.TryGetValue(call.Name, out var expected) && expected.Contains(call.Arguments.Length) && counts == expected;
    }

    /// <summary>The drawing for an analysis call. Every sample count comes from <paramref name="profile"/> (Balanced when none is given).</summary>
    public static OdeCurveResult TryBuild(string text, Graph2DDetailProfile? profile = null)
    {
        profile ??= Graph2DDetailProfile.Balanced;
        var parsed = new Parsing.MathExpressionParser().Parse(text);
        if (!parsed.IsSuccess || parsed.Expression is not FunctionExpression call || !Arities.TryGetValue(call.Name, out var counts) || !counts.Contains(call.Arguments.Length))
            return new(null, "This is not a 2D graph analysis call.", null);
        try
        {
            return call.Name switch
            {
                "graphpoint" => GraphPoint(call, profile),
                "graphtangent" => GraphTangent(call, profile),
                "graphlength" => GraphLength(call, profile),
                "areabetween" => AreaBetween(call, profile),
                "curvesingular" => CurveSingular(call, profile),
                "intersect" => Intersect(call, profile),
                "contact" => Contact(call, profile),
                "regionmember" => RegionMember(call, profile),
                "extremalcheck" => ExtremalCheck(call, profile),
                "curvetopology" => CurveTopology(call),
                _ => PlaneSlice(call),
            };
        }
        catch (DrawingRefusal stop) { return new(null, stop.Message, null); }
        catch (GraphAnalysisRefusal stop) { return new(null, $"{stop.Code}: {stop.Message}", null); }
        catch (CrossDimensionalRefusal stop) { return new(null, $"{stop.Code}: {stop.Message}", null); }
        catch (NullclineRefusal stop) { return new(null, $"{stop.Code}: {stop.Message}", null); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException or KeyNotFoundException or Calculus.Variations.VariationsStop)
        {
            return new(null, $"unresolved: {ex.Message}", null);
        }
    }

    // ---- graphpoint and graphtangent --------------------------------------------------------------------------------------------------------------

    private static OdeCurveResult GraphPoint(FunctionExpression call, Graph2DDetailProfile profile)
    {
        var result = Evaluate(call);
        var (f, x, aNode) = (call.Arguments[0], Variable(call.Arguments[1]), call.Arguments[2]);
        var a = Number(aNode, "the point");
        var answer = Items(result, 6);
        var kind = Word(answer[0]); var shape = Word(answer[4]);
        var drawing = new Drawing();
        double? left = Finite(answer[1]), right = Finite(answer[2]), value = Finite(answer[3]);
        var breaks = Breaks(f, x, out var complete);
        // A function the floating-point evaluator cannot compute is not drawn; the point found by the engine still is.
        var drawable = DoubleFunction.TryCompile(f, x, out var function, out _);
        double lo, hi;
        if (drawable) (lo, hi) = drawing.Curve(function, breaks, a - 5, a + 5, profile.CurveSamples);
        else
        {
            var known = new[] { left, right, value }.OfType<double>().DefaultIfEmpty(0).ToList();
            (lo, hi) = (known.Min() - 1, known.Max() + 1);
            drawing.Add(a - 5, lo, true); drawing.Add(a + 5, hi, true);
        }
        var unit = drawing.Unit();
        if (!drawable) drawing.Samples.Clear();
        var marks = new List<string>();
        bool Same(double p, double q) => Math.Abs(p - q) <= 1e-9 * Math.Max(1, Math.Abs(p));
        if (kind == "infinite")
        {
            drawing.DashedVertical(a, lo, hi);
            marks.Add($"a dashed vertical line at x = {Show(aNode)} for the pole");
        }
        foreach (var (limit, side) in new[] { (left, "left"), (right, "right") })
            if (limit is { } v && (value is not { } fa || !Same(fa, v)) && (side == "left" || left is not { } l || !Same(l, v)))
            {
                drawing.Glyph(Glyph.OpenCircle, a, v, unit);
                marks.Add(left is { } l2 && right is { } r2 && Same(l2, r2) ? $"an open circle at ({Show(a)}, {Show(v)}) for the limit" : $"an open circle at ({Show(a)}, {Show(v)}) for the {side} limit");
            }
        if (value is { } fv)
        {
            drawing.Glyph(Glyph.Dot, a, fv, unit);
            marks.Add($"a filled dot at ({Show(a)}, {Show(fv)}) for f({Show(aNode)})");
        }
        else if (kind is "oscillatory" or "unresolved" && left is null && right is null)
        {
            drawing.Glyph(Glyph.Triangle, a, 0.5 * (lo + hi), unit);
            marks.Add($"a triangle on x = {Show(aNode)} because the behaviour there is {kind}");
        }
        var tangent = "";
        if (value is { } at)
        {
            if (shape is "cusp" or "verticaltangent")
            {
                drawing.Glyph(shape == "cusp" ? Glyph.Diamond : Glyph.Square, a, at, unit);
                drawing.Segment(a, lo, a, hi);
                marks.Add($"a {(shape == "cusp" ? "diamond for the cusp" : "square for the vertical tangent")}");
                tangent = $" The tangent line x = {Show(aNode)} is vertical.";
            }
            else if (shape == "smooth")
            {
                var line = Evaluate(new FunctionExpression("graphtangent", [f, Ex.Sym(x), aNode]));
                var parts = Items(line, 3);
                if (Finite(parts[2]) is { } slope)
                {
                    drawing.Line(a, at, slope, a - 5, a + 5, lo, hi);
                    tangent = $" The tangent line is {Show(parts[0])}.";
                }
            }
        }
        var curve = drawable
            ? $"f on [{Show(a - 5)}, {Show(a + 5)}], broken at its break points{(complete ? "" : " (the search for them was not complete)")}; then "
            : "f cannot be evaluated in floating point, so only the point is drawn: ";
        var note = $"Pieces in order: {curve}{Join(marks)}.{tangent} "
            + $"Kind of point: {kind}; shape: {shape}. {Status(result)}";
        return new(drawing.Samples, null, note);
    }

    private static OdeCurveResult GraphTangent(FunctionExpression call, Graph2DDetailProfile profile)
    {
        var result = Evaluate(call);
        var (f, x, aNode) = (call.Arguments[0], Variable(call.Arguments[1]), call.Arguments[2]);
        var a = Number(aNode, "the point");
        var parts = Items(result, 3);
        var function = Compile(f, x);
        var fa = NumericalOperations.TryConstant(Ex.Substitute(f, x, aNode), out var exactValue) ? exactValue : function(a);
        if (!double.IsFinite(fa)) throw new DrawingRefusal($"unresolved: f({Show(aNode)}) is not a finite number, so the point of tangency cannot be placed.");
        var drawing = new Drawing();
        var (lo, hi) = drawing.Curve(function, Breaks(f, x, out var complete), a - 5, a + 5, profile.CurveSamples);
        var slope = Finite(parts[2]);
        var vertical = slope is null;
        if (slope is { } m) drawing.Line(a, fa, m, a - 5, a + 5, lo, hi);
        else drawing.Segment(a, lo, a, hi);
        drawing.Glyph(Glyph.Dot, a, fa, drawing.Unit());
        var note = $"Pieces in order: f on [{Show(a - 5)}, {Show(a + 5)}], broken at its break points{(complete ? "" : " (the search for them was not complete)")}; "
            + $"the tangent line {Show(parts[0])}{(vertical ? ", which is vertical" : $" with slope {Show(parts[2])}")}; a filled dot at ({Show(a)}, {Show(fa)}). {Status(result)}";
        return new(drawing.Samples, null, note);
    }

    // ---- graphlength and areabetween --------------------------------------------------------------------------------------------------------------

    private static OdeCurveResult GraphLength(FunctionExpression call, Graph2DDetailProfile profile)
    {
        var result = Evaluate(call);
        var (f, x) = (call.Arguments[0], Variable(call.Arguments[1]));
        double a = Number(call.Arguments[2], "the lower limit"), b = Number(call.Arguments[3], "the upper limit");
        var function = Compile(f, x);
        var breaks = Breaks(f, x, out _);
        var pad = 0.25 * (b - a);
        var drawing = new Drawing();
        var outside = Math.Max(2, profile.CurveSamples / 4);
        var limit = drawing.ClipLimit(function, a - pad, b + pad, profile.CurveSamples);
        drawing.Curve(function, breaks, a - pad, a, outside, limit);
        var firstArc = drawing.Samples.Count;
        drawing.Curve(function, breaks, a, b, profile.CurveSamples, limit);
        var arcPieces = drawing.PiecesFrom(firstArc);
        drawing.Curve(function, breaks, b, b + pad, outside, limit);
        var unit = drawing.Unit();
        foreach (var end in new[] { a, b })
            if (function(end) is var y && double.IsFinite(y)) drawing.Segment(end, y - 2 * unit.Y, end, y + 2 * unit.Y);
        var note = $"Pieces in order: f on [{Show(a - pad)}, {Show(a)}]; the measured arc on [{Show(call.Arguments[2])}, {Show(call.Arguments[3])}]{(arcPieces == 1 ? "" : $" in {arcPieces} pieces")}; "
            + $"f on [{Show(b)}, {Show(b + pad)}]; a tick at each end of the arc. Length = {Show(result.Expression!)}. {Status(result)}";
        return new(drawing.Samples, null, note);
    }

    private static OdeCurveResult AreaBetween(FunctionExpression call, Graph2DDetailProfile profile)
    {
        var result = Evaluate(call);
        var (fNode, gNode, x) = (call.Arguments[0], call.Arguments[1], Variable(call.Arguments[2]));
        double a = Number(call.Arguments[3], "the lower limit"), b = Number(call.Arguments[4], "the upper limit");
        if (!(a < b)) throw new DrawingRefusal("invalid-argument: the lower limit must be less than the upper limit.");
        var parts = Items(result, 3);
        var f = Compile(fNode, x); var g = Compile(gNode, x);
        var drawing = new Drawing();
        var pad = 0.1 * (b - a);
        var limit = Math.Max(drawing.ClipLimit(f, a - pad, b + pad, profile.CurveSamples), drawing.ClipLimit(g, a - pad, b + pad, profile.CurveSamples));
        drawing.Curve(f, Breaks(fNode, x, out var fComplete), a - pad, b + pad, profile.CurveSamples, limit);
        drawing.Curve(g, Breaks(gNode, x, out var gComplete), a - pad, b + pad, profile.CurveSamples, limit);
        var columns = profile.GridResolution;
        var drawn = 0;
        for (var k = 0; k < columns; k++)
        {
            var px = a + (b - a) * (k + 0.5) / columns;
            double top = f(px), bottom = g(px);
            if (!double.IsFinite(top) || !double.IsFinite(bottom) || Math.Abs(top) > limit || Math.Abs(bottom) > limit) continue;
            drawing.Segment(px, bottom, px, top);
            drawn++;
        }
        var status = StatusWord(result);
        var note = $"Pieces in order: f, g on [{Show(a - pad)}, {Show(b + pad)}]{(fComplete && gComplete ? "" : " (the search for their break points was not complete)")}; "
            + $"then {drawn} vertical hatch segments between them at the midpoints of {columns} equal columns of [{Show(call.Arguments[3])}, {Show(call.Arguments[4])}], shading the region; the shading is {status}. "
            + $"Area = {Show(parts[2])}, signed integral of f − g = {Show(parts[1])}, crossings inside: {Show(parts[0])}. {Status(result)}";
        return new(drawing.Samples, null, note);
    }

    // ---- contact and extremalcheck ----------------------------------------------------------------------------------------------------------------

    private static OdeCurveResult Contact(FunctionExpression call, Graph2DDetailProfile profile)
    {
        var result = Evaluate(call);
        var (fNode, gNode, x, aNode) = (call.Arguments[0], call.Arguments[1], Variable(call.Arguments[2]), call.Arguments[3]);
        var a = Number(aNode, "the point");
        var parts = Items(result, 2);
        var f = Compile(fNode, x); var g = Compile(gNode, x);
        var drawing = new Drawing();
        var limit = Math.Max(drawing.ClipLimit(f, a - 5, a + 5, profile.CurveSamples), drawing.ClipLimit(g, a - 5, a + 5, profile.CurveSamples));
        drawing.Curve(f, Breaks(fNode, x, out _), a - 5, a + 5, profile.CurveSamples, limit);
        drawing.Curve(g, Breaks(gNode, x, out _), a - 5, a + 5, profile.CurveSamples, limit);
        var unit = drawing.Unit();
        var word = Word(parts[1]);
        double fa = f(a), ga = g(a);
        string marks;
        if (word == "nomeet")
        {
            if (double.IsFinite(fa)) drawing.Glyph(Glyph.Dot, a, fa, unit);
            if (double.IsFinite(ga)) drawing.Glyph(Glyph.Dot, a, ga, unit);
            marks = $"a filled dot on each graph at x = {Show(aNode)}, where they do not meet";
        }
        else
        {
            if (double.IsFinite(fa)) drawing.Glyph(Glyph.CirclePlus, a, fa, unit);
            marks = $"a circle with a cross at ({Show(a)}, {Show(fa)}), where they meet";
        }
        var completeness = word switch { "identical" => "sharedcurve", "undecided" => "unresolved", _ => StatusWord(result) == "exact" ? "complete" : "incomplete" };
        var order = word switch { "identical" => "infinite (the graphs are the same)", "undecided" => "not decided", _ => Show(parts[0]) };
        var note = $"Pieces in order: f, g on [{Show(a - 5)}, {Show(a + 5)}]; {marks}. Order of contact: {order}; the graphs {word switch { "crosses" => "cross", "touches" => "touch", "nomeet" => "do not meet", "identical" => "coincide", _ => "were not decided" }}; completeness: {completeness}. {Status(result)}";
        return new(drawing.Samples, null, note);
    }

    private static OdeCurveResult ExtremalCheck(FunctionExpression call, Graph2DDetailProfile profile)
    {
        var result = Evaluate(call);
        var (lagrangian, x, y, aNode, bNode, candidate) = (call.Arguments[0], Variable(call.Arguments[1]), Variable(call.Arguments[2]), call.Arguments[3], call.Arguments[4], call.Arguments[5]);
        double a = Number(aNode, "the left end"), b = Number(bNode, "the right end");
        var parts = Items(result, 3);
        var verdict = Word(parts[2]);
        var drawing = new Drawing();
        var curves = new List<string>();
        void Draw(ExpressionNode curve, string label)
        {
            drawing.Curve(Compile(curve, x), [], a, b, profile.CurveSamples, double.PositiveInfinity);
            curves.Add($"{label} (J = {Show(GraphAnalysisOperations.ExtremalFunctional(lagrangian, x, y, curve, a, b))})");
        }
        Draw(candidate, $"the candidate {y} = {Show(candidate)}");
        if (verdict != "notextremal")
        {
            var eta = GraphAnalysisOperations.ExtremalEta(x, aNode, bNode);
            foreach (var epsilon in GraphAnalysisOperations.ExtremalEpsilons)
                Draw(Ex.Add(candidate, Ex.Mul(Ex.Literal(epsilon), eta)), $"{y} + ({Show(epsilon)})η");
        }
        var neighbours = verdict == "notextremal"
            ? " The candidate is not an extremal, so the engine compares no neighbouring curves and none are drawn."
            : $" Here η = {Show(GraphAnalysisOperations.ExtremalEta(x, aNode, bNode))}, which vanishes at both ends.";
        var note = $"Curves in order on [{Show(aNode)}, {Show(bNode)}]: {string.Join("; ", curves)}.{neighbours} Euler–Lagrange residual: {Show(parts[0])}; verdict: {verdict}. "
            + $"J is computed by Simpson's rule (numerical). {Status(result)}";
        return new(drawing.Samples, null, note);
    }

    // ---- engine access ----------------------------------------------------------------------------------------------------------------------------

    /// <summary>The engine's answer to the call: a provider-missing refusal when no registered provider evaluates it, and the engine's own refusal when it fails.</summary>
    private static SymbolicResult Evaluate(FunctionExpression call)
    {
        var result = ProviderCalls.TryEvaluate(call, new SymbolicContext(AssumptionContext.Empty))
            ?? throw new DrawingRefusal($"provider-missing:{call.Name}: no registered provider evaluates {call.Name}, so it is not drawn.");
        if (!result.IsSuccess || result.Expression is null) throw new DrawingRefusal(result.Diagnostic ?? $"unresolved: {call.Name} gave no answer.");
        return result;
    }

    /// <summary>The engine's status as one of exact, certified, numerical or unresolved, read from the status line in its notes.</summary>
    private static string StatusWord(SymbolicResult result)
    {
        foreach (var status in Enum.GetValues<ApproximationStatus>())
            if (result.Notes?.Contains(ApproximationStatuses.StatusLine(status), StringComparer.Ordinal) == true)
                return status switch
                {
                    ApproximationStatus.Exact => "exact",
                    ApproximationStatus.Certified => "certified",
                    ApproximationStatus.Numerical or ApproximationStatus.Estimate or ApproximationStatus.Probabilistic => "numerical",
                    _ => $"unresolved ({ApproximationStatuses.Word(status)})",
                };
        return "unresolved";
    }

    private static string Status(SymbolicResult result) => $"Status: {StatusWord(result)}.";

    /// <summary>The elements of a vector answer, which must have at least <paramref name="count"/> of them.</summary>
    private static IReadOnlyList<ExpressionNode> Items(SymbolicResult result, int count)
        => result.Expression is FunctionExpression { Name: "vector" } v && v.Arguments.Length >= count
            ? v.Arguments
            : throw new DrawingRefusal($"unresolved: the engine's answer {Show(result.Expression!)} does not have the expected shape.");

    /// <summary>The elements of a list answer, or none for the symbol none.</summary>
    private static IReadOnlyList<ExpressionNode> List(ExpressionNode node)
        => node is FunctionExpression { Name: "vector" } v ? v.Arguments : node is SymbolExpression { Name: "none" } ? [] : [node];

    /// <summary>The value of a numeric answer, or null for infinity, undefined, oscillates, unknown and the other words.</summary>
    private static double? Finite(ExpressionNode node) => NumericalOperations.TryConstant(node, out var value) && double.IsFinite(value) ? value : null;

    private static string Word(ExpressionNode node) => node is SymbolExpression s ? s.Name : Show(node);

    private static double Number(ExpressionNode node, string what)
        => Finite(node) ?? throw new DrawingRefusal($"invalid-argument: {what} must be a real number, not {Show(node)}.");

    private static string Variable(ExpressionNode node)
        => node is SymbolExpression s ? s.Name : throw new DrawingRefusal($"invalid-argument: the variable must be a name, not {Show(node)}.");

    private static Func<double, double> Compile(ExpressionNode expression, string variable)
        => DoubleFunction.TryCompile(expression, variable, out var f, out var diagnostic) ? f : throw new DrawingRefusal($"unsupported: {diagnostic}");

    private static IReadOnlyList<double> Breaks(ExpressionNode f, string x, out bool complete)
    {
        try
        {
            var (breaks, done) = GraphAnalysisOperations.FunctionBreaks(f, x);
            complete = done;
            return [.. breaks.Select(static b => b.At).Where(double.IsFinite)];
        }
        catch (Exception ex) when (ex is GraphAnalysisRefusal or ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException or Calculus.Variations.VariationsStop)
        {
            complete = false;
            return [];
        }
    }

    private static string Show(ExpressionNode node) => ReadableMathFormatter.Format(node);

    private static string Show(double value) => value.ToString("G6", CultureInfo.InvariantCulture);

    private static string Join(IReadOnlyList<string> items) => items.Count switch
    {
        0 => "no marker",
        1 => items[0],
        _ => string.Join(", ", items.Take(items.Count - 1)) + " and " + items[^1],
    };

    /// <summary>A refusal raised while drawing, whose message is shown as it is.</summary>
    private sealed class DrawingRefusal(string message) : Exception(message);

    // ---- drawing ----------------------------------------------------------------------------------------------------------------------------------

    private enum Glyph { Dot, OpenCircle, Cross, Diamond, Square, Triangle, CirclePlus, Asterisk }

    /// <summary>The samples of one drawing; a sample with IsSegmentBreak starts a new piece.</summary>
    private sealed class Drawing
    {
        internal List<GraphPathSample> Samples { get; } = [];

        internal void Add(double x, double y, bool start) => Samples.Add(new(Samples.Count, new GraphCoordinate(x, y), IsSegmentBreak: start));

        internal void Segment(double x0, double y0, double x1, double y1) { Add(x0, y0, true); Add(x1, y1, false); }

        internal void Polyline(IReadOnlyList<(double X, double Y)> points, bool closed)
        {
            if (points.Count == 0) return;
            for (var i = 0; i < points.Count; i++) Add(points[i].X, points[i].Y, i == 0);
            if (closed && points.Count > 2) Add(points[0].X, points[0].Y, false);
        }

        /// <summary>The number of pieces started at or after sample <paramref name="first"/>.</summary>
        internal int PiecesFrom(int first) => Samples.Skip(first).Count(static s => s.IsSegmentBreak);

        /// <summary>
        /// A bound on |f| for drawing near a pole: three times the 90th percentile of |f| at the samples, at least 5. Values beyond it are cut off so
        /// a pole does not flatten the rest of the picture.
        /// </summary>
        internal double ClipLimit(Func<double, double> f, double from, double to, int steps)
        {
            var values = new List<double>();
            for (var i = 0; i <= steps; i++) { var v = f(from + (to - from) * i / steps); if (double.IsFinite(v)) values.Add(Math.Abs(v)); }
            if (values.Count == 0) return 5;
            values.Sort();
            return Math.Max(5, 3 * values[(int)(0.9 * (values.Count - 1))]);
        }

        /// <summary>
        /// f on [from, to] as a new piece, broken after every break point passed between samples, at a sample on a break point, wherever the value is
        /// not finite and beyond the clip limit. Returns the range of the drawn values.
        /// </summary>
        internal (double Lo, double Hi) Curve(Func<double, double> f, IReadOnlyList<double> breaks, double from, double to, int steps, double? clip = null)
        {
            var limit = clip ?? ClipLimit(f, from, to, steps);
            double lo = double.PositiveInfinity, hi = double.NegativeInfinity;
            var start = true;
            var tolerance = 1e-9 * Math.Max(1, to - from);
            double? previous = null;
            for (var i = 0; i <= steps; i++)
            {
                var px = from + (to - from) * i / steps;
                if (previous is { } last && breaks.Any(b => b > last + tolerance && b < px - tolerance)) start = true;
                previous = px;
                if (breaks.Any(b => Math.Abs(b - px) <= tolerance)) { start = true; continue; }
                var py = f(px);
                if (!double.IsFinite(py) || Math.Abs(py) > limit) { start = true; continue; }
                Add(px, py, start);
                start = false;
                lo = Math.Min(lo, py); hi = Math.Max(hi, py);
            }
            if (lo > hi) { lo = -1; hi = 1; }
            if (hi - lo < 1e-9) { lo -= 1; hi += 1; }
            return (lo, hi);
        }

        /// <summary>A parametric curve (X(t), Y(t)) for t in [from, to], broken where a value is not finite or leaves <paramref name="keep"/>.</summary>
        internal void Parametric(Func<double, double> fx, Func<double, double> fy, double from, double to, int steps, Func<double, double, bool> keep)
        {
            var start = true;
            for (var i = 0; i <= steps; i++)
            {
                var t = from + (to - from) * i / steps;
                double px = fx(t), py = fy(t);
                if (!double.IsFinite(px) || !double.IsFinite(py) || !keep(px, py)) { start = true; continue; }
                Add(px, py, start);
                start = false;
            }
        }

        /// <summary>The line through (a, b) with the given slope, over [from, to] and cut to the y range [lo, hi].</summary>
        internal void Line(double a, double b, double slope, double from, double to, double lo, double hi)
        {
            var span = hi - lo;
            lo -= 0.25 * span; hi += 0.25 * span;
            if (slope != 0)
            {
                // Keep the part with lo ≤ b + slope (x − a) ≤ hi.
                double x1 = a + (lo - b) / slope, x2 = a + (hi - b) / slope;
                from = Math.Max(from, Math.Min(x1, x2)); to = Math.Min(to, Math.Max(x1, x2));
            }
            if (!(from < to)) { from = a - 1e-3; to = a + 1e-3; }
            Segment(from, b + slope * (from - a), to, b + slope * (to - a));
        }

        /// <summary>A vertical line at x = a from lo to hi drawn as dashes, the mark of a pole.</summary>
        internal void DashedVertical(double a, double lo, double hi)
        {
            var step = (hi - lo) / (2 * PoleDashes - 1);
            for (var k = 0; k < PoleDashes; k++) Segment(a, lo + 2 * k * step, a, lo + (2 * k + 1) * step);
        }

        /// <summary>A marker's half-size in x and in y: one eightieth of the drawing's extent in each direction.</summary>
        internal (double X, double Y) Unit()
        {
            var points = Samples.Where(static s => s.Coordinate is { } c && double.IsFinite(c.X) && double.IsFinite(c.Y)).Select(static s => s.Coordinate!.Value).ToList();
            if (points.Count < 2) return (0.05, 0.05);
            var dx = points.Max(static p => p.X) - points.Min(static p => p.X);
            var dy = points.Max(static p => p.Y) - points.Min(static p => p.Y);
            return (dx > 1e-9 ? dx / 80 : 0.05, dy > 1e-9 ? dy / 80 : 0.05);
        }

        /// <summary>A marker centred at (x, y): each glyph is made of closed polylines or segments whose centre is the point.</summary>
        internal void Glyph(Glyph glyph, double x, double y, (double X, double Y) unit)
        {
            var (rx, ry) = unit;
            void Ring(double scale)
            {
                for (var k = 0; k <= GlyphVertices; k++)
                {
                    var angle = 2 * Math.PI * k / GlyphVertices;
                    Add(x + scale * rx * Math.Cos(angle), y + scale * ry * Math.Sin(angle), k == 0);
                }
            }
            void Closed(params (double X, double Y)[] corners)
            {
                for (var k = 0; k <= corners.Length; k++) Add(x + corners[k % corners.Length].X * rx, y + corners[k % corners.Length].Y * ry, k == 0);
            }
            switch (glyph)
            {
                case AnalysisVisual2D.Glyph.Dot: Ring(1); Ring(0.66); Ring(0.33); break;
                case AnalysisVisual2D.Glyph.OpenCircle: Ring(1.2); break;
                case AnalysisVisual2D.Glyph.Cross: Segment(x - rx, y - ry, x + rx, y + ry); Segment(x - rx, y + ry, x + rx, y - ry); break;
                case AnalysisVisual2D.Glyph.Diamond: Closed((1.3, 0), (0, 1.3), (-1.3, 0), (0, -1.3)); break;
                case AnalysisVisual2D.Glyph.Square: Closed((1, 1), (-1, 1), (-1, -1), (1, -1)); break;
                case AnalysisVisual2D.Glyph.Triangle: Closed((0, 1.2), (-1.04, -0.6), (1.04, -0.6)); break;
                case AnalysisVisual2D.Glyph.CirclePlus: Ring(1.2); Segment(x - 1.2 * rx, y, x + 1.2 * rx, y); Segment(x, y - 1.2 * ry, x, y + 1.2 * ry); break;
                default:
                    Segment(x - rx, y, x + rx, y);
                    Segment(x - 0.5 * rx, y - 0.87 * ry, x + 0.5 * rx, y + 0.87 * ry);
                    Segment(x - 0.5 * rx, y + 0.87 * ry, x + 0.5 * rx, y - 0.87 * ry);
                    break;
            }
        }
    }
}
