using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.CrossDimensional;
using VoltaMathEngine.DifferentialEquations.Nullclines;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Graphing.Analysis;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Graphing;

public static partial class AnalysisVisual2D
{
    // ---- curvesingular ----------------------------------------------------------------------------------------------------------------------------

    private static OdeCurveResult CurveSingular(FunctionExpression call, Graph2DDetailProfile profile)
    {
        var result = Evaluate(call);
        var (curve, x, y) = (Implicit(call.Arguments[0]), Variable(call.Arguments[1]), Variable(call.Arguments[2]));
        var points = new List<(double X, double Y, string Kind, ExpressionNode Multiplicity)>();
        var skipped = 0;
        foreach (var item in List(result.Expression!))
        {
            if (item is FunctionExpression { Name: "vector", Arguments.Length: >= 4 } p && Finite(p.Arguments[0]) is { } px && Finite(p.Arguments[1]) is { } py)
                points.Add((px, py, Word(p.Arguments[3]), p.Arguments[2]));
            else skipped++;
        }
        var window = WindowAround(points.Select(static p => (p.X, p.Y)).ToList());
        var drawing = new Drawing();
        var traced = CurveTracer.Trace(curve, x, y, window);
        var acnodes = points.Where(static p => p.Kind == "acnode").ToList();
        var tolerance = window.Span / 200;
        var drawnCurves = 0;
        foreach (var piece in traced.Curves)
        {
            // An acnode is an isolated point: a traced piece that collapses onto one is not a curve through it and is left out.
            if (acnodes.Any(p => piece.Points.All(q => Math.Abs(q.X - p.X) <= tolerance && Math.Abs(q.Y - p.Y) <= tolerance))) continue;
            drawing.Polyline(piece.Points, piece.Closed);
            drawnCurves++;
        }
        var unit = WindowUnit(window);
        var marks = new List<string>();
        foreach (var (px, py, kind, multiplicity) in points)
        {
            var glyph = kind switch
            {
                "node" => Glyph.Cross,
                "acnode" => Glyph.Dot,
                "cusp" or "ramphoidcusp" => Glyph.Diamond,
                "tacnode" => Glyph.Square,
                "ordinary" => Glyph.Asterisk,
                _ => Glyph.Triangle,
            };
            drawing.Glyph(glyph, px, py, unit);
            marks.Add($"{GlyphName(glyph)} at ({Show(px)}, {Show(py)}): {kind}, multiplicity {Show(multiplicity)}");
        }
        var note = $"Pieces in order: the curve {Show(curve)} = 0 traced in {window.Text} ({drawnCurves} pieces, numerical); then {Join(marks)}"
            + $"{(skipped > 0 ? $"; {skipped} singular point(s) without a finite position are not drawn" : "")}. An acnode is drawn as an isolated point with no curve through it. {Status(result)}";
        return new(drawing.Samples, null, note);
    }

    // ---- intersect --------------------------------------------------------------------------------------------------------------------------------

    private static OdeCurveResult Intersect(FunctionExpression call, Graph2DDetailProfile profile)
    {
        var result = Evaluate(call);
        var (x, y) = (Variable(call.Arguments[2]), Variable(call.Arguments[3]));
        var parts = Items(result, 4);
        var points = new List<(double X, double Y, string Detail)>();
        foreach (var item in List(parts[0]))
            if (item is FunctionExpression { Name: "vector", Arguments.Length: >= 4 } p && Finite(p.Arguments[0]) is { } px && Finite(p.Arguments[1]) is { } py)
                points.Add((px, py, Finite(p.Arguments[2]) is not null ? $"multiplicity {Show(p.Arguments[2])}, {Word(p.Arguments[3])}" : $"{Word(p.Arguments[2])}"));
        PlaneWindow window;
        if (call.Arguments.Length == 6)
        {
            var (x0, x1) = Pair(call.Arguments[4]); var (y0, y1) = Pair(call.Arguments[5]);
            window = new(Outer(x0, -1), Outer(x1, 1), Outer(y0, -1), Outer(y1, 1));
        }
        else window = WindowAround([.. points.Select(static p => (p.X, p.Y))]);
        var drawing = new Drawing();
        var described = new[] { DrawCurve(drawing, call.Arguments[0], x, y, window, profile), DrawCurve(drawing, call.Arguments[1], x, y, window, profile) };
        var unit = WindowUnit(window);
        foreach (var (px, py, _) in points) drawing.Glyph(Glyph.CirclePlus, px, py, unit);
        var completeness = Word(parts[3]) switch { "complete" => "complete", "sharedcurve" => "sharedcurve", "numerical" => "incomplete", _ => "unresolved" };
        var shared = parts.Count >= 5 ? $" The curves share {Show(parts[4])}, drawn as part of both." : "";
        var list = points.Count == 0 ? "no real intersection point" : string.Join("; ", points.Select(p => $"({Show(p.X)}, {Show(p.Y)}) {p.Detail}"));
        var note = $"Pieces in order: the first curve ({described[0]}), the second curve ({described[1]}), then a circle with a cross at each real intersection: {list}. "
            + $"Non-real points: {Show(parts[1])}; points at infinity: {Show(parts[2])}; completeness: {completeness}.{shared} {Status(result)}";
        return new(drawing.Samples, null, note);
    }

    /// <summary>
    /// One curve of intersect: a parametric vector(X, Y, t[, lo, hi]) sampled over its range, a graph y = f(x) sampled as a function, and any other
    /// equation traced as an implicit curve in the window. Returns how it was drawn.
    /// </summary>
    private static string DrawCurve(Drawing drawing, ExpressionNode node, string x, string y, PlaneWindow window, Graph2DDetailProfile profile)
    {
        bool Keep(double px, double py) => window.Contains(px, py, window.Span);
        if (node is FunctionExpression { Name: "vector", Arguments.Length: 3 or 5 } parametric && parametric.Arguments[2] is SymbolExpression t)
        {
            double from = -10, to = 10;
            if (parametric.Arguments.Length == 5) { from = Number(parametric.Arguments[3], "the lower parameter bound"); to = Number(parametric.Arguments[4], "the upper parameter bound"); }
            drawing.Parametric(Compile(parametric.Arguments[0], t.Name), Compile(parametric.Arguments[1], t.Name), from, to, profile.CurveSamples, Keep);
            return $"parametric, {t.Name} in [{Show(from)}, {Show(to)}]";
        }
        if (Graph(node, x, y) is { } f)
        {
            var function = Compile(f, x);
            drawing.Curve(function, [], window.X0, window.X1, profile.CurveSamples, Math.Max(Math.Abs(window.Y0), Math.Abs(window.Y1)) + window.Span);
            return $"the graph y = {Show(f)}";
        }
        var curve = Implicit(node);
        var traced = CurveTracer.Trace(curve, x, y, window);
        foreach (var piece in traced.Curves) drawing.Polyline(piece.Points, piece.Closed);
        return $"{Show(curve)} = 0 traced in {window.Text}";
    }

    /// <summary>f when the curve is the graph y = f(x): y = f, f = y, y − f or f − y with f free of y.</summary>
    private static ExpressionNode? Graph(ExpressionNode node, string x, string y)
    {
        bool Free(ExpressionNode e) => !Ex.FreeSymbols(e).Contains(y);
        return node switch
        {
            BinaryExpression { Operator: "=" or "==", Left: SymbolExpression l } b when l.Name == y && Free(b.Right) => b.Right,
            BinaryExpression { Operator: "=" or "==", Right: SymbolExpression r } b when r.Name == y && Free(b.Left) => b.Left,
            BinaryExpression { Operator: "-", Left: SymbolExpression l } b when l.Name == y && Free(b.Right) => b.Right,
            BinaryExpression { Operator: "-", Right: SymbolExpression r } b when r.Name == y && Free(b.Left) => b.Left,
            _ => null,
        };
    }

    /// <summary>The curve F = 0 for an expression F, or the difference of the two sides for an equation.</summary>
    private static ExpressionNode Implicit(ExpressionNode node)
        => node is BinaryExpression { Operator: "=" or "==" } b ? Ex.Sub(b.Left, b.Right) : node;

    private static (double Lo, double Hi) Pair(ExpressionNode node)
        => node is FunctionExpression { Name: "vector", Arguments.Length: 2 } v && Number(v.Arguments[0], "the window") is var lo && Number(v.Arguments[1], "the window") is var hi && lo < hi
            ? (lo, hi)
            : throw new DrawingRefusal("invalid-argument: a window range must be vector(low, high) with low < high.");

    // ---- regionmember -----------------------------------------------------------------------------------------------------------------------------

    private static OdeCurveResult RegionMember(FunctionExpression call, Graph2DDetailProfile profile)
    {
        var result = Evaluate(call);
        var (x, y) = (Variable(call.Arguments[1]), Variable(call.Arguments[2]));
        var parts = Items(result, 2);
        var point = call.Arguments[3] is FunctionExpression { Name: "vector", Arguments.Length: 2 } v ? v : throw new DrawingRefusal("invalid-argument: the point must be written vector(p, q).");
        double p = Number(point.Arguments[0], "the point"), q = Number(point.Arguments[1], "the point");
        var shape = GraphAnalysisOperations.RegionRelations(call.Arguments[0], x, y);
        var half = Math.Max(3, 2 * Math.Max(Math.Abs(p), Math.Abs(q)));
        var window = new PlaneWindow(Outer(p - half, -1), Outer(p + half, 1), Outer(q - half, -1), Outer(q + half, 1));
        var drawing = new Drawing();
        // The boundary: the curve of each relation, traced in the window.
        var boundaries = 0;
        foreach (var (_, difference) in shape.Relations)
        {
            try
            {
                var traced = CurveTracer.Trace(difference, x, y, window);
                foreach (var piece in traced.Curves) { drawing.Polyline(piece.Points, piece.Closed); boundaries++; }
            }
            catch (NullclineRefusal) { }
        }
        // The shading: in each of the profile's columns, the runs of cell centres inside the region drawn as vertical segments.
        var compiled = shape.Relations.Select(r => DoubleFunction.TryCompile2(r.Difference, x, y, out var g) ? g : throw new DrawingRefusal($"unsupported: {Show(r.Difference)} cannot be evaluated in floating point.")).ToArray();
        var n = profile.GridResolution;
        double dx = (window.X1 - window.X0) / n, dy = (window.Y1 - window.Y0) / n;
        bool Inside(double px, double py)
        {
            var signs = new int[compiled.Length];
            for (var i = 0; i < compiled.Length; i++) { var d = compiled[i](px, py); if (!double.IsFinite(d)) return false; signs[i] = Math.Sign(d); }
            return shape.Combine(signs);
        }
        var hatches = 0;
        for (var i = 0; i < n; i++)
        {
            var px = window.X0 + (i + 0.5) * dx;
            int? runStart = null;
            for (var j = 0; j <= n; j++)
            {
                var inside = j < n && Inside(px, window.Y0 + (j + 0.5) * dy);
                if (inside && runStart is null) runStart = j;
                if (!inside && runStart is { } s)
                {
                    drawing.Segment(px, window.Y0 + s * dy, px, window.Y0 + j * dy);
                    hatches++;
                    runStart = null;
                }
            }
        }
        var member = Word(parts[0]); var location = Word(parts[1]);
        var glyph = location switch { "interior" => Glyph.Dot, "boundary" => Glyph.CirclePlus, "isolated" => Glyph.Diamond, _ => Glyph.OpenCircle };
        drawing.Glyph(glyph, p, q, WindowUnit(window));
        var status = StatusWord(result);
        var decided = status == "exact"
            ? $"The engine decided exactly that the point is {(member == "member" ? "in" : "not in")} the region and {location}."
            : $"The engine found the point {(member == "member" ? "in" : "not in")} the region and {location}; the location is {status}.";
        var note = $"Pieces in order: {boundaries} traced boundary pieces (numerical); {hatches} vertical shading segments from {n} columns and {n} rows in {window.Text}, the shading numerical; "
            + $"{GlyphName(glyph)} at ({Show(p)}, {Show(q)}). {decided} {Status(result)}";
        return new(drawing.Samples, null, note);
    }

    // ---- curvetopology ----------------------------------------------------------------------------------------------------------------------------

    private static OdeCurveResult CurveTopology(FunctionExpression call)
    {
        var names = CrossDimensionalOperations.Variables(call.Arguments[1], 2);
        var xs = CrossDimensionalOperations.ExactRange(call.Arguments[2], "x range");
        var ys = CrossDimensionalOperations.ExactRange(call.Arguments[3], "y range");
        var curve = Implicit(call.Arguments[0]);
        var topology = CrossDimensionalOperations.CurveTopologyOf(curve, names, xs, ys);
        var drawing = new Drawing();
        var components = new List<string>();
        for (var i = 0; i < topology.Components.Count; i++)
        {
            var component = topology.Components[i];
            drawing.Polyline([.. component.Polyline.Select(static p => (p.X, p.Y))], component.Closed);
            components.Add($"piece {i + 1}: component {i + 1}, {(component.Closed ? "closed" : "open")}");
        }
        var window = new PlaneWindow(xs.Lo, xs.Hi, ys.Lo, ys.Hi);
        var marks = new List<string>();
        try
        {
            var traced = CurveTracer.Trace(curve, names[0], names[1], window);
            var unit = WindowUnit(window);
            foreach (var s in traced.Singular)
            {
                var glyph = s.Kind switch { SingularKind.Isolated => Glyph.Dot, SingularKind.Degenerate => Glyph.Square, _ => Glyph.Cross };
                drawing.Glyph(glyph, s.X, s.Y, unit);
                marks.Add($"{GlyphName(glyph)} at {s.Text} ({s.Kind switch { SingularKind.Isolated => "isolated point", SingularKind.Degenerate => "degenerate singular point", SingularKind.Node => "node", _ => "crossing" }})");
            }
        }
        catch (NullclineRefusal) { }
        var status = topology.Status switch { "certified" => "certified", "numerical" => "numerical", _ => $"unresolved ({topology.Status})" };
        var note = $"Pieces in component order, one colour for the whole drawing: {(components.Count == 0 ? "no component" : string.Join("; ", components))}; then {Join(marks)} for the singular points. "
            + $"{topology.Components.Count} components ({topology.Closed} closed, {topology.Open} open) in {window.Text}, by {topology.Method}. Status: {status}.";
        return new(drawing.Samples, null, note);
    }

    // ---- planeslice -------------------------------------------------------------------------------------------------------------------------------

    private static OdeCurveResult PlaneSlice(FunctionExpression call)
    {
        var names = CrossDimensionalOperations.Variables(call.Arguments[1], 3);
        var normal = CrossDimensionalOperations.Items(call.Arguments[2], 3, "normal").Select(static (c, i) => CrossDimensionalOperations.ExactNumber(c, $"normal component {i + 1}")).ToArray();
        if (normal.All(static c => c.Numerator.IsZero)) throw new DrawingRefusal($"{CrossDimensionalCodes.InvalidArgument}: the normal vector must not be zero.");
        var offset = CrossDimensionalOperations.ExactNumber(call.Arguments[3], "plane offset d");
        var radius = call.Arguments.Length == 5 ? CrossDimensionalOperations.ExactNumber(call.Arguments[4], "window half-width") : new Rational(3, 1);
        if (radius.Numerator.Sign <= 0) throw new DrawingRefusal($"{CrossDimensionalCodes.InvalidArgument}: the window half-width must be positive.");
        var section = CrossDimensionalOperations.PlaneSectionOf(call.Arguments[0], names, normal, offset, radius);
        if (section.Kind is "plane" or "empty")
            throw new DrawingRefusal(section.Kind == "plane" ? "unresolved: the plane lies inside the surface, so the section is the whole plane and there is no curve to draw (exact)." : "unresolved: the plane misses the surface, so the section is empty (exact).");
        // Orthonormal plane coordinates: u and v along the engine's two orthogonal directions, each scaled to unit length, from the plane's foot point.
        var n = normal.Select(static c => c.ToDouble()).ToArray();
        var nn = n.Sum(static c => c * c);
        var origin = n.Select(c => c * offset.ToDouble() / nn).ToArray();
        var (t1r, t2r) = CrossDimensionalOperations.TangentBasis(normal);
        double[] Unit(Rational[] t) { var d = t.Select(static c => c.ToDouble()).ToArray(); var len = Math.Sqrt(d.Sum(static c => c * c)); return [.. d.Select(c => c / len)]; }
        var (e1, e2) = (Unit(t1r), Unit(t2r));
        (double U, double V) Project(Graph3DPoint p)
        {
            double dx = p.X - origin[0], dy = p.Y - origin[1], dz = p.Z - origin[2];
            return (dx * e1[0] + dy * e1[1] + dz * e1[2], dx * e2[0] + dy * e2[1] + dz * e2[2]);
        }
        var drawing = new Drawing();
        var segments = section.Curve.Segments ?? [];
        foreach (var segment in segments)
        {
            var points = segment.Select(v => Project(v.Position)).ToList();
            drawing.Polyline(points, false);
        }
        var marks = new List<string>();
        var size = radius.ToDouble() / 40;
        foreach (var s in section.Singular)
        {
            var (u, v) = Project(s.Position);
            var glyph = s.Kind switch { "isolated" => Glyph.Dot, "crossing" => Glyph.Cross, _ => Glyph.Square };
            drawing.Glyph(glyph, u, v, (size, size));
            marks.Add($"{GlyphName(glyph)} at (u, v) = ({Show(u)}, {Show(v)}), a {s.Kind} singular point");
        }
        var note = $"The section of {Show(call.Arguments[0])} = 0 by the plane {Show(call.Arguments[2])} · ({string.Join(", ", names)}) = {Show(call.Arguments[3])}: a {section.Kind}. "
            + $"Drawn in plane coordinates (u, v) from the foot point ({string.Join(", ", origin.Select(Show))}) along the unit directions ({string.Join(", ", e1.Select(Show))}) and ({string.Join(", ", e2.Select(Show))}); "
            + $"pieces in order: {segments.Count} traced pieces of the curve{(marks.Count == 0 ? "" : ", then " + Join(marks))}. The section type and equation are exact, the traced curve numerical. Status: exact type, numerical curve.";
        return new(drawing.Samples, null, note);
    }

    // ---- windows ----------------------------------------------------------------------------------------------------------------------------------

    /// <summary>A window with whole-number corners around the points, reaching at least 2 (and half the points' spread) past them; [−5, 5]² with no points.</summary>
    private static PlaneWindow WindowAround(IReadOnlyList<(double X, double Y)> points)
    {
        if (points.Count == 0) return new(new Rational(-5, 1), new Rational(5, 1), new Rational(-5, 1), new Rational(5, 1));
        double x0 = points.Min(static p => p.X), x1 = points.Max(static p => p.X), y0 = points.Min(static p => p.Y), y1 = points.Max(static p => p.Y);
        var pad = Math.Max(2, 0.5 * Math.Max(x1 - x0, y1 - y0));
        return new(Outer(x0 - pad, -1), Outer(x1 + pad, 1), Outer(y0 - pad, -1), Outer(y1 + pad, 1));
    }

    /// <summary>The whole number at or beyond the value in the given direction (−1 down, 1 up), so the window contains it.</summary>
    private static Rational Outer(double value, int direction)
        => new(new BigInteger(direction < 0 ? Math.Floor(value) : Math.Ceiling(value)), BigInteger.One);

    private static (double X, double Y) WindowUnit(PlaneWindow window) => ((window.X1 - window.X0) / 80, (window.Y1 - window.Y0) / 80);

    private static string GlyphName(Glyph glyph) => glyph switch
    {
        Glyph.Dot => "a filled dot",
        Glyph.OpenCircle => "an open circle",
        Glyph.Cross => "a cross",
        Glyph.Diamond => "a diamond",
        Glyph.Square => "a square",
        Glyph.Triangle => "a triangle",
        Glyph.CirclePlus => "a circle with a cross",
        _ => "an asterisk",
    };
}
