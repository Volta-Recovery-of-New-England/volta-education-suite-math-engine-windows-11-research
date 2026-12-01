using System.Globalization;
using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.DifferentialEquations.Nullclines;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Graphing;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Parsing;
using VoltaMathEngine.PolynomialOptimization;

namespace VoltaMathEngine.CrossDimensional;

/// <summary>One set of lines in a surface-analysis drawing, with its colour as #RRGGBB and whether it is drawn dashed (hidden or complex parts).</summary>
public sealed record AnalysisLineLayer(string Name, string ColorHex, Graph3DPolyline Lines, bool Dashed = false);

/// <summary>One set of marked points in a surface-analysis drawing, with its colour as #RRGGBB.</summary>
public sealed record AnalysisPointLayer(string Name, string ColorHex, IReadOnlyList<Graph3DPoint> Points);

/// <summary>
/// What the 3D page draws for a surface-analysis call: a mesh (null when the call is refused, empty when there is only points and lines to show),
/// line and point layers each with its own colour, and a one-line message that names what is drawn and how far it is exact, certified or numerical.
/// </summary>
public sealed record SurfaceAnalysisSceneResult(Graph3DMesh? Mesh, IReadOnlyList<AnalysisLineLayer> Lines, IReadOnlyList<AnalysisPointLayer> Points, string Message)
{
    /// <summary>When set, each mesh vertex is coloured by <c>RegionPalette[(int)Parameter % count]</c> (a component or a surface), not by a value map.</summary>
    public IReadOnlyList<string>? RegionPalette { get; init; }

    /// <summary>The longer notes behind the message (branch counts, fibre counts, visibility, repeated eigenvalues and so on).</summary>
    public IReadOnlyList<string> Notes { get; init; } = [];
}

/// <summary>
/// Draws the surface-analysis calls on the 3D page from the same engine results the calculator reports: critical points and Morse indices on the
/// graph of f with their eigen-directions, Lagrange points with the constraint and the tangent level curve, singular loci, surface intersections by
/// branch, outlines with visible, hidden and complex parts, the critical levels of a sweep, surface components, and plane sections with the plane.
/// Colours come from the Okabe–Ito palette. Grid sizes come from the page's detail profile; without one the calculator's own sizes are used.
/// </summary>
public static class SurfaceAnalysisScene
{
    public const string SourceId = "surface-analysis";

    /// <summary>Okabe–Ito colours by meaning.</summary>
    public const string MinimumColor = "#0072B2", SaddleColor = "#E69F00", MaximumColor = "#D55E00", DegenerateColor = "#999999",
        PositiveDirectionColor = "#009E73", NegativeDirectionColor = "#CC79A7", ConstraintColor = "#F0E442", LevelColor = "#56B4E9",
        GradientFColor = "#009E73", GradientGColor = "#CC79A7", CuspColor = "#CC79A7", GeneratorColor = "#D55E00", OutlineColor = "#0072B2",
        ComplexColor = "#999999", SectionColor = "#D55E00", PlaneColor = "#56B4E9", MarkColor = "#000000", SurfaceColor = "#BBBBBB";

    /// <summary>Colours that cycle over branches and components, in Okabe–Ito order without grey.</summary>
    public static readonly IReadOnlyList<string> CyclePalette = ["#E69F00", "#009E73", "#CC79A7", "#D55E00", "#F0E442", "#0072B2", "#56B4E9", "#000000"];

    private static readonly HashSet<string> Heads = new(StringComparer.Ordinal) { "critpoints", "morseindex", "lagrangecrit", "singlocus", "surfint", "silhouette", "sweepcrit", "surftopology", "planeslice" };

    /// <summary>Whether the input starts with one of the surface-analysis calls, without building it.</summary>
    public static bool IsCall(string? input)
    {
        if (string.IsNullOrWhiteSpace(input)) return false;
        var head = input.TrimStart();
        var open = head.IndexOf('(');
        return open > 0 && Heads.Contains(head[..open].Trim());
    }

    /// <summary>Grid sizes read from the detail profile, or the calculator's own sizes when there is none.</summary>
    internal sealed record Detail(int ImplicitCells, int GraphGrid, int FibreGrid, int LocusSteps)
    {
        internal static Detail For(Graph3DDetailProfile? profile) => profile is null
            ? new(40, 48, 16, 8)
            : new(Math.Clamp(profile.MaximumImplicitResolution / 3, 16, 80), Math.Clamp((int)Math.Sqrt(profile.MaximumSurfaceCells), 16, 160),
                Math.Clamp(profile.MaximumContourResolution / 8, 8, 64), Math.Clamp(profile.MaximumCurveSamples / 256, 8, 32));
    }

    /// <summary>Null when the input is not a surface-analysis call; otherwise the drawing, or no mesh and the refusal.</summary>
    public static SurfaceAnalysisSceneResult? TryBuild(string? input, Graph3DDetailProfile? profile = null)
    {
        if (!IsCall(input)) return null;
        ExpressionNode? node;
        try { node = new MathExpressionParser().Parse(input!).Expression; }
        catch (Exception) { return null; }
        if (node is not FunctionExpression call) return Refusal($"{CrossDimensionalCodes.InvalidArgument}: the call could not be read.");
        var detail = Detail.For(profile);
        try
        {
            return call.Name switch
            {
                "critpoints" => Critical(call, detail, morse: false),
                "morseindex" => Critical(call, detail, morse: true),
                "lagrangecrit" => Lagrange(call, detail),
                "singlocus" => Singular(call, detail),
                "surfint" => Intersection(call, detail),
                "silhouette" => Outline(call, detail),
                "sweepcrit" => Sweep(call, detail),
                "surftopology" => Topology(call),
                "planeslice" => Section(call, detail),
                _ => null,
            };
        }
        catch (CrossDimensionalRefusal stop) { return Refusal($"{stop.Code}: {stop.Message}"); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException or NullclineRefusal)
        {
            return Refusal($"refused: {ex.Message}");
        }
    }

    private static SurfaceAnalysisSceneResult Refusal(string message) => new(null, [], [], message);

    private static void Arity(FunctionExpression call, int min, int max)
    {
        if (call.Arguments.Length < min || call.Arguments.Length > max)
            throw new CrossDimensionalRefusal(CrossDimensionalCodes.InvalidArgument, min == max ? $"{call.Name} takes {min} arguments." : $"{call.Name} takes {min} to {max} arguments.");
    }

    // ---- critical points and Morse index ----------------------------------------------------------------------------------------------------------

    private static string KindColor(string kind) => kind switch
    {
        "minimum" => MinimumColor,
        "saddle" => SaddleColor,
        "maximum" => MaximumColor,
        _ => DegenerateColor,
    };

    private static SurfaceAnalysisSceneResult Critical(FunctionExpression call, Detail detail, bool morse)
    {
        Arity(call, morse ? 3 : 2, morse ? 3 : 2);
        var f = call.Arguments[0];
        var names = CrossDimensionalOperations.Variables(call.Arguments[1]);
        if (names.Length is < 2 or > 3) throw new CrossDimensionalRefusal(CrossDimensionalCodes.InvalidVariables, "The 3D page draws critical points of a function of two or three variables.");
        var points = new List<(double[] At, string Kind, string Status)>();
        string label;
        if (morse)
        {
            // The calculator's own check: refuses a point that is not critical, and decides the index exactly at a rational point.
            var report = CrossDimensionalOperations.MorseReport(call);
            var coordinates = CrossDimensionalOperations.Items(call.Arguments[2], names.Length, "point").Select((e, i) => CrossDimensionalOperations.RealNumber(e, $"coordinate {i + 1}")).ToArray();
            var kind = report.Expression is SymbolExpression { Name: "degenerate" } ? "degenerate"
                : Ex.TryRational(report.Expression!, out var index) ? index.Numerator.IsZero ? "minimum" : index == new Rational(names.Length, 1) ? "maximum" : "saddle" : "degenerate";
            var status = (report.Notes ?? []).Contains(NumericalMethods.Approximation.ApproximationStatuses.StatusLine(NumericalMethods.Approximation.ApproximationStatus.Exact)) ? "exact" : "numerical";
            points.Add((coordinates, kind, status));
            label = $"Morse index at the point: {kind} ({status})";
        }
        else
        {
            var (solve, classified) = CrossDimensionalOperations.CriticalPointsOf(f, names);
            if (!solve.ZeroDimensional && !solve.Empty)
                throw new CrossDimensionalRefusal(CrossDimensionalCodes.Unresolved, $"the critical set has dimension {solve.Dimension}, so it is not a list of points.");
            foreach (var p in classified)
                points.Add((p.Point.Approx, CrossDimensionalOperations.KindWord(p.Kind), p.Point.AllExact && p.Status == NumericalMethods.Approximation.ApproximationStatus.Exact ? "exact" : p.Status == NumericalMethods.Approximation.ApproximationStatus.Numerical ? "numerical" : "certified"));
            label = points.Count == 0 ? "f has no real critical points (exact)" : $"{points.Count} critical point{(points.Count == 1 ? "" : "s")}, located {(points.All(static p => p.Status == "exact") ? "and classified exactly" : "exactly or in certified boxes")}";
        }
        if (!DoubleFunction.TryCompileN(f, names, out var fn)) throw new CrossDimensionalRefusal(CrossDimensionalCodes.InvalidArgument, "f cannot be evaluated in floating point.");
        var notes = new List<string>();
        var span = Window(points.Select(static p => p.At), names.Length);
        Graph3DMesh mesh;
        double[] Lift(double[] p) => names.Length == 2 ? [p[0], p[1], fn(p)] : p;
        if (names.Length == 2) mesh = GraphMesh((x, y) => fn([x, y]), span[0], span[1], detail.GraphGrid);
        else mesh = new Graph3DMesh([], [], [], [], 0);
        var arrows = new Dictionary<string, List<IReadOnlyList<Graph3DMeshVertex>>>(StringComparer.Ordinal) { [PositiveDirectionColor] = [], [NegativeDirectionColor] = [] };
        var length = 0.18 * Math.Max(span[0].Hi - span[0].Lo, span[1].Hi - span[1].Lo);
        foreach (var (at, kind, _) in points)
        {
            var hessian = NumericHessian(f, names, at);
            if (hessian is null) continue;
            var (values, vectors) = EigenSystem(hessian);
            var scale = Math.Max(1e-300, values.Max(Math.Abs));
            var repeated = false;
            for (var i = 0; i < values.Length; i++)
                for (var j = i + 1; j < values.Length; j++)
                    if (Math.Abs(values[i] - values[j]) <= 1e-9 * scale) repeated = true;
            if (repeated)
            {
                notes.Add($"At ({string.Join(", ", at.Select(CrossDimensionalOperations.G))}) the Hessian has a repeated eigenvalue, so every direction in that eigenspace is an eigen-direction and none is drawn.");
                continue;
            }
            var origin = Lift(at);
            for (var k = 0; k < values.Length; k++)
            {
                if (Math.Abs(values[k]) <= 1e-9 * scale) continue;
                double[] direction = names.Length == 2 ? [vectors[k][0], vectors[k][1], 0] : vectors[k];
                arrows[values[k] > 0 ? PositiveDirectionColor : NegativeDirectionColor].AddRange(Axis(origin, direction, length));
            }
        }
        notes.Add("Eigen-directions of the Hessian at each critical point: bluish green where f curves up (positive eigenvalue), reddish purple where it curves down; they come from floating-point eigenvectors (numerical).");
        var pointLayers = points.GroupBy(static p => p.Kind).Select(g => new AnalysisPointLayer(g.Key, KindColor(g.Key), [.. g.Select(p => P(Lift(p.At)))])).ToList();
        var lines = new List<AnalysisLineLayer>();
        if (arrows[PositiveDirectionColor].Count > 0) lines.Add(new("positive eigen-directions", PositiveDirectionColor, Poly(arrows[PositiveDirectionColor])));
        if (arrows[NegativeDirectionColor].Count > 0) lines.Add(new("negative eigen-directions", NegativeDirectionColor, Poly(arrows[NegativeDirectionColor])));
        var message = $"{label}; {string.Join(", ", pointLayers.Select(static l => $"{l.Name} {l.ColorHex}"))}{(names.Length == 2 ? $"; on the graph of f over a {detail.GraphGrid} × {detail.GraphGrid} grid" : "")}";
        return new(mesh, lines, pointLayers, message) { RegionPalette = [SurfaceColor], Notes = notes };
    }

    /// <summary>The Hessian of f at a point in floating point, or null when an entry cannot be evaluated.</summary>
    private static double[,]? NumericHessian(ExpressionNode f, string[] names, double[] at)
    {
        var n = names.Length;
        var h = new double[n, n];
        for (var i = 0; i < n; i++)
            for (var j = i; j < n; j++)
            {
                var entry = CrossDimensionalOperations.Partial(CrossDimensionalOperations.Partial(f, names[i]), names[j]);
                if (!DoubleFunction.TryCompileN(entry, names, out var e)) return null;
                h[i, j] = h[j, i] = e(at);
                if (!double.IsFinite(h[i, j])) return null;
            }
        return h;
    }

    /// <summary>Eigenvalues and unit eigenvectors of a small symmetric matrix by cyclic Jacobi rotations.</summary>
    internal static (double[] Values, double[][] Vectors) EigenSystem(double[,] source)
    {
        var n = source.GetLength(0);
        var a = (double[,])source.Clone();
        var v = new double[n, n];
        for (var i = 0; i < n; i++) v[i, i] = 1;
        for (var sweep = 0; sweep < 100; sweep++)
        {
            double off = 0;
            for (var i = 0; i < n; i++) for (var j = i + 1; j < n; j++) off += a[i, j] * a[i, j];
            if (off < 1e-30) break;
            for (var p = 0; p < n; p++)
                for (var q = p + 1; q < n; q++)
                {
                    if (Math.Abs(a[p, q]) < 1e-300) continue;
                    var theta = (a[q, q] - a[p, p]) / (2 * a[p, q]);
                    var t = Math.Sign(theta) / (Math.Abs(theta) + Math.Sqrt(theta * theta + 1));
                    if (theta == 0) t = 1;
                    var c = 1 / Math.Sqrt(t * t + 1); var s = t * c;
                    for (var k = 0; k < n; k++)
                    {
                        double akp = a[k, p], akq = a[k, q];
                        a[k, p] = c * akp - s * akq; a[k, q] = s * akp + c * akq;
                    }
                    for (var k = 0; k < n; k++)
                    {
                        double apk = a[p, k], aqk = a[q, k];
                        a[p, k] = c * apk - s * aqk; a[q, k] = s * apk + c * aqk;
                    }
                    for (var k = 0; k < n; k++)
                    {
                        double vkp = v[k, p], vkq = v[k, q];
                        v[k, p] = c * vkp - s * vkq; v[k, q] = s * vkp + c * vkq;
                    }
                }
        }
        var values = Enumerable.Range(0, n).Select(i => a[i, i]).ToArray();
        var vectors = Enumerable.Range(0, n).Select(k => Enumerable.Range(0, n).Select(i => v[i, k]).ToArray()).ToArray();
        return (values, vectors);
    }

    // ---- Lagrange points --------------------------------------------------------------------------------------------------------------------------

    private static SurfaceAnalysisSceneResult Lagrange(FunctionExpression call, Detail detail)
    {
        Arity(call, 3, 3);
        var (f, g) = (call.Arguments[0], call.Arguments[1]);
        var names = CrossDimensionalOperations.Variables(call.Arguments[2]);
        var analysis = CrossDimensionalOperations.LagrangeOf(f, g, names);
        if (!analysis.Solve.ZeroDimensional && !analysis.Solve.Empty)
            throw new CrossDimensionalRefusal(CrossDimensionalCodes.Unresolved, $"the Lagrange system has a solution set of dimension {analysis.Solve.Dimension}, so the points are not isolated.");
        var n = names.Length;
        if (!DoubleFunction.TryCompileN(f, names, out var fn) || !DoubleFunction.TryCompileN(g, names, out var gn))
            throw new CrossDimensionalRefusal(CrossDimensionalCodes.InvalidArgument, "f or g cannot be evaluated in floating point.");
        var gradF = names.Select(v => Compile(CrossDimensionalOperations.Partial(f, v), names)).ToArray();
        var gradG = names.Select(v => Compile(CrossDimensionalOperations.Partial(g, v), names)).ToArray();
        var points = analysis.Points.Select(p => (At: p.Point.Approx.Take(n).ToArray(), p.Kind, p.Value)).ToList();
        var span = Window(points.Select(static p => p.At), n);
        var lines = new List<AnalysisLineLayer>();
        var notes = new List<string>();
        Graph3DMesh mesh;
        double[] Lift(double[] p) => n == 2 ? [p[0], p[1], fn(p)] : p;
        var window = new PlaneWindow(ToRational(span[0].Lo), ToRational(span[0].Hi), ToRational(span[1].Lo), ToRational(span[1].Hi));
        if (n == 2)
        {
            mesh = GraphMesh((x, y) => fn([x, y]), span[0], span[1], detail.GraphGrid);
            // The constraint g = 0 in the plane, lifted onto the graph of f; and at each point the level curve f = f(p), drawn at height f(p), which
            // touches the constraint there: the picture of ∇f ∥ ∇g.
            var constraint = Trace(g, names, window, notes);
            if (constraint.Count > 0) lines.Add(new("constraint g = 0", ConstraintColor, Poly(constraint.Select(c => (IReadOnlyList<Graph3DMeshVertex>)[.. c.Select(q => V([q.X, q.Y, fn([q.X, q.Y])]))]))));
            var levels = new List<IReadOnlyList<Graph3DMeshVertex>>();
            foreach (var value in points.Select(static p => p.Value).DistinctBy(static v => v.Text))
            {
                var height = Ex.TryRational(value.Node, out var exact) ? exact : ToRational(CrossDimensionalOperations.RealNumber(value.Node, "value of f"));
                var level = Trace(Ex.Sub(f, Ex.Rat(height)), names, window, notes);
                levels.AddRange(level.Select(c => (IReadOnlyList<Graph3DMeshVertex>)[.. c.Select(q => V([q.X, q.Y, height.ToDouble()]))]));
            }
            if (levels.Count > 0) lines.Add(new("level curves f = f(p)", LevelColor, Poly(levels)));
        }
        else
        {
            var box = Cube(span);
            mesh = Tag(ImplicitMesher.Build((x, y, z) => gn([x, y, z]), box[0], box[1], box[2], detail.ImplicitCells).Mesh, 0);
        }
        var length = 0.15 * Math.Max(span[0].Hi - span[0].Lo, span[1].Hi - span[1].Lo);
        var fArrows = new List<IReadOnlyList<Graph3DMeshVertex>>();
        var gArrows = new List<IReadOnlyList<Graph3DMeshVertex>>();
        foreach (var (at, _, _) in points)
        {
            var origin = Lift(at);
            double[] Direction(Func<double[], double>[] grad) { var d = grad.Select(c => c(at)).ToArray(); return n == 2 ? [d[0], d[1], 0] : d; }
            fArrows.AddRange(Arrow(origin, Direction(gradF), length));
            gArrows.AddRange(Arrow(origin, Direction(gradG), length));
        }
        if (fArrows.Count > 0) lines.Add(new("∇f", GradientFColor, Poly(fArrows)));
        if (gArrows.Count > 0) lines.Add(new("∇g", GradientGColor, Poly(gArrows)));
        notes.Add("At each Lagrange point ∇f and ∇g are parallel (drawn as arrows of equal length), and the level curve of f through the point touches the constraint there.");
        var pointLayers = points.GroupBy(static p => p.Kind).Select(group => new AnalysisPointLayer(group.Key, KindColor(group.Key), [.. group.Select(p => P(Lift(p.At)))])).ToList();
        var exactAll = analysis.Points.All(static p => p.Point.AllExact);
        var message = points.Count == 0
            ? "The Lagrange system has no real solutions (exact)."
            : $"{points.Count} Lagrange point{(points.Count == 1 ? "" : "s")} ({(exactAll ? "exact" : "certified")}); constraint {ConstraintColor}, tangent level curves {LevelColor}, ∇f {GradientFColor}, ∇g {GradientGColor}; {string.Join(", ", pointLayers.Select(static l => $"{l.Name} {l.ColorHex}"))}";
        return new(mesh, lines, pointLayers, message) { RegionPalette = [SurfaceColor], Notes = [.. notes, .. analysis.Notes.OfType<string>()] };
    }

    // ---- singular locus ---------------------------------------------------------------------------------------------------------------------------

    private static SurfaceAnalysisSceneResult Singular(FunctionExpression call, Detail detail)
    {
        Arity(call, 2, 3);
        var names = CrossDimensionalOperations.Variables(call.Arguments[1], 3);
        var range = call.Arguments.Length == 3 ? CrossDimensionalOperations.ExactRange(call.Arguments[2], "sample range") : (new Rational(-2, 1), new Rational(2, 1));
        var locus = CrossDimensionalOperations.SingularLocusOf(call.Arguments[0], names, range, detail.LocusSteps);
        if (locus.Unresolved is { } unresolved) throw new CrossDimensionalRefusal(CrossDimensionalCodes.Unresolved, unresolved.Replace($"{CrossDimensionalCodes.Unresolved}: ", "", StringComparison.Ordinal));
        var f = CrossDimensionalOperations.Poly(call.Arguments[0], names, "surface");
        double lo = range.Item1.ToDouble(), hi = range.Item2.ToDouble();
        var pad = 0.00731 * (hi - lo);
        var mesh = Tag(ImplicitMesher.Build((x, y, z) => f.Evaluate([x, y, z]), (lo - pad, hi + pad), (lo - pad * 0.9, hi + pad * 0.8), (lo - pad * 1.1, hi + pad * 0.6), detail.ImplicitCells).Mesh, 0);
        var colors = new Dictionary<string, string>(StringComparer.Ordinal) { ["cone"] = SaddleColor, ["isolated"] = MaximumColor, ["pinch"] = CuspColor, ["degenerate"] = DegenerateColor };
        var pointLayers = locus.Points.GroupBy(static p => p.Kind).Select(group => new AnalysisPointLayer(group.Key, colors.GetValueOrDefault(group.Key, DegenerateColor), [.. group.Select(static p => p.Position)])).ToList();
        if (locus.Samples.Count > 0) pointLayers.Add(new("singular curve samples", MaximumColor, [.. locus.Samples.Select(static p => p.Position)]));
        var status = locus.Points.Concat(locus.Samples).All(static p => p.Status == "exact") ? "exact" : "exact or certified";
        var message = locus.Dimension < 0 || locus.Dimension == 0 && locus.Points.Count == 0
            ? "The surface has no real singular points (exact)."
            : locus.Dimension == 0
                ? $"{locus.Points.Count} singular point{(locus.Points.Count == 1 ? "" : "s")} ({status}); {string.Join(", ", pointLayers.Select(static l => $"{l.Name} {l.ColorHex}"))}"
                : $"A singular curve, sampled at {detail.LocusSteps + 1} slices ({status}); {string.Join(", ", pointLayers.Select(static l => $"{l.Name} {l.ColorHex}"))}";
        return new(mesh, [], pointLayers, message) { RegionPalette = [SurfaceColor], Notes = locus.Notes };
    }

    // ---- intersection of two surfaces -------------------------------------------------------------------------------------------------------------

    private static SurfaceAnalysisSceneResult Intersection(FunctionExpression call, Detail detail)
    {
        Arity(call, 3, 4);
        var names = CrossDimensionalOperations.Variables(call.Arguments[2], 3);
        var box = call.Arguments.Length == 4 ? CrossDimensionalOperations.ExactRange(call.Arguments[3], "box range") : (new Rational(-3, 1), new Rational(3, 1));
        var cut = CrossDimensionalOperations.IntersectionOf(call.Arguments[0], call.Arguments[1], names, box, detail.ImplicitCells);
        if (cut.Unresolved is { } unresolved) throw new CrossDimensionalRefusal(CrossDimensionalCodes.Unresolved, unresolved.Replace($"{CrossDimensionalCodes.Unresolved}: ", "", StringComparison.Ordinal));
        var f = CrossDimensionalOperations.Poly(call.Arguments[0], names, "first surface");
        var g = CrossDimensionalOperations.Poly(call.Arguments[1], names, "second surface");
        double lo = box.Item1.ToDouble(), hi = box.Item2.ToDouble();
        var first = Tag(ImplicitMesher.Build((x, y, z) => f.Evaluate([x, y, z]), (lo, hi), (lo, hi), (lo, hi), detail.ImplicitCells).Mesh, 0);
        var second = Tag(ImplicitMesher.Build((x, y, z) => g.Evaluate([x, y, z]), (lo, hi), (lo, hi), (lo, hi), detail.ImplicitCells).Mesh, 1);
        var lines = cut.BranchInfo.Select((b, i) => new AnalysisLineLayer($"branch {i + 1} ({(b.Closed ? "closed loop" : b.EndsInside > 0 ? "stops inside the box" : "open arc")})", CyclePalette[i % CyclePalette.Count],
            Poly([(IReadOnlyList<Graph3DMeshVertex>)[.. b.Points.Select(static p => new Graph3DMeshVertex(p, SourceId: SourceId))]]))).ToList();
        var pointLayers = new List<AnalysisPointLayer>();
        if (cut.Points.Count > 0) pointLayers.Add(new("tangency points", MarkColor, [.. cut.Points.Select(static p => p.Position)]));
        var summary = cut.BranchInfo.Count == 0 ? "no real branch traced in the box" : CrossDimensionalOperations.BranchSummary(cut.BranchInfo);
        var message = $"{summary.TrimEnd('.')}; branches in their own colours, the two surfaces grey and sky blue; tangency points {(cut.Points.Count == 0 ? "none" : $"{cut.Points.Count} in black (exact or certified)")}";
        return new(Merge(first, second), lines, pointLayers, message) { RegionPalette = [SurfaceColor, LevelColor], Notes = cut.Notes };
    }

    // ---- outline along a direction ----------------------------------------------------------------------------------------------------------------

    private static SurfaceAnalysisSceneResult Outline(FunctionExpression call, Detail detail)
    {
        Arity(call, 3, 4);
        var names = CrossDimensionalOperations.Variables(call.Arguments[1], 3);
        var direction = CrossDimensionalOperations.ExactVector3(call.Arguments[2], "view direction");
        var radius = call.Arguments.Length == 4 ? CrossDimensionalOperations.ExactNumber(call.Arguments[3], "window half-width") : new Rational(4, 1);
        if (radius.Numerator.Sign <= 0) throw new CrossDimensionalRefusal(CrossDimensionalCodes.InvalidArgument, "The window half-width must be positive.");
        var outline = CrossDimensionalOperations.SilhouetteOf(call.Arguments[0], names, direction, radius, detail.FibreGrid);
        if (outline.Kind == "unresolved") throw new CrossDimensionalRefusal(CrossDimensionalCodes.Unresolved, "F has a repeated factor, so the outline resultant vanishes identically.");
        var f = CrossDimensionalOperations.Poly(call.Arguments[0], names, "surface");
        var r = radius.ToDouble();
        var mesh = Tag(ImplicitMesher.Build((x, y, z) => f.Evaluate([x, y, z]), (-r, r * 1.0073), (-r * 1.0061, r), (-r * 0.9969, r * 1.0049), detail.ImplicitCells).Mesh, 0);
        var lines = new List<AnalysisLineLayer>();
        if (outline.Kind == "dimensiondrop") lines.Add(new("outline curve", OutlineColor, outline.Outline));
        // The outline lies in the projection plane and coincides with the generator when the generator is planar there, so it is drawn first and the generator, with its visibility, on top.
        if (outline.RealOutline.Vertices.Count > 0) lines.Add(new("outline (real folds)", OutlineColor, outline.RealOutline));
        if (outline.ComplexOutline.Vertices.Count > 0) lines.Add(new("complex part of the resultant", ComplexColor, outline.ComplexOutline, Dashed: true));
        if (outline.VisibleGenerator.Vertices.Count > 0) lines.Add(new("visible contour generator", GeneratorColor, outline.VisibleGenerator));
        if (outline.HiddenGenerator.Vertices.Count > 0) lines.Add(new("hidden contour generator", GeneratorColor, outline.HiddenGenerator, Dashed: true));
        var pointLayers = new List<AnalysisPointLayer>();
        if (outline.Cusps.Count > 0) pointLayers.Add(new("cusps", CuspColor, [.. outline.Cusps.Select(static c => c.Position)]));
        var kinds = outline.Folds.GroupBy(static fold => fold.Kind).Select(static group => $"{group.Count()} {group.Key}").ToList();
        var message = outline.Kind == "dimensiondrop"
            ? "The surface is a cylinder along the direction, so it projects onto a curve (exact)."
            : $"Outline resultant factors: {string.Join(", ", kinds)} (factors exact, labels numerical); contour generator visible solid and hidden dashed {GeneratorColor}, real outline {OutlineColor}, complex part dashed grey; {(outline.Cusps.Count == 0 ? "no cusps" : $"{outline.Cusps.Count} cusp{(outline.Cusps.Count == 1 ? "" : "s")} {CuspColor} (exact or certified)")}; {outline.FibreRegions.Count} fibre-count region{(outline.FibreRegions.Count == 1 ? "" : "s")} on a {detail.FibreGrid} × {detail.FibreGrid} grid";
        return new(mesh, lines, pointLayers, message) { RegionPalette = [SurfaceColor], Notes = outline.Notes };
    }

    // ---- critical levels of a sweep ---------------------------------------------------------------------------------------------------------------

    private static SurfaceAnalysisSceneResult Sweep(FunctionExpression call, Detail detail)
    {
        Arity(call, 3, 3);
        var names = CrossDimensionalOperations.Variables(call.Arguments[1], 3);
        var direction = CrossDimensionalOperations.ExactVector3(call.Arguments[2], "sweep direction");
        var (points, unresolved, notes) = CrossDimensionalOperations.SweepCriticalOf(call.Arguments[0], names, direction);
        if (unresolved is not null) throw new CrossDimensionalRefusal(CrossDimensionalCodes.DegenerateDirection, unresolved.Replace($"{CrossDimensionalCodes.DegenerateDirection}: ", "", StringComparison.Ordinal));
        var f = CrossDimensionalOperations.Poly(call.Arguments[0], names, "surface");
        var span = Window(points.Select(static p => new[] { p.Point.Position.X, p.Point.Position.Y, p.Point.Position.Z }), 3);
        var box = Cube(span);
        var half = box.Max(static b => b.Hi - b.Lo) / 2;
        var mesh = Tag(ImplicitMesher.Build((x, y, z) => f.Evaluate([x, y, z]), box[0], box[1], box[2], detail.ImplicitCells).Mesh, 0);
        var levels = new Dictionary<string, List<IReadOnlyList<Graph3DMeshVertex>>>(StringComparer.Ordinal);
        foreach (var point in points.DistinctBy(static p => (p.Point.Kind, Math.Round(p.Height, 9))))
        {
            var height = point.ExactHeight ?? ToRational(point.Height);
            var section = CrossDimensionalOperations.PlaneSectionOf(call.Arguments[0], names, direction, height, ToRational(half));
            if (!levels.TryGetValue(point.Point.Kind, out var list)) levels[point.Point.Kind] = list = [];
            if (section.Curve.Segments is { } segments) list.AddRange(segments);
        }
        var lines = levels.Where(static l => l.Value.Count > 0).Select(l => new AnalysisLineLayer($"critical level through the {l.Key}", KindColor(l.Key), Poly(l.Value))).ToList();
        var pointLayers = points.GroupBy(static p => p.Point.Kind).Select(group => new AnalysisPointLayer(group.Key, KindColor(group.Key), [.. group.Select(static p => p.Point.Position)])).ToList();
        var allExact = points.All(static p => p.ExactHeight is not null);
        var message = points.Count == 0
            ? "The height has no critical points on the surface (exact)."
            : $"{points.Count} critical point{(points.Count == 1 ? "" : "s")} of the height ({(allExact ? "exact" : "exact or numerical")}), each with its level set; {string.Join(", ", pointLayers.Select(static l => $"{l.Name} {l.ColorHex}"))}";
        return new(mesh, lines, pointLayers, message) { RegionPalette = [SurfaceColor], Notes = notes };
    }

    // ---- surface components -----------------------------------------------------------------------------------------------------------------------

    private static SurfaceAnalysisSceneResult Topology(FunctionExpression call)
    {
        // The topology meshes stay at their own fixed resolutions (32 and 64 cells), so the drawing shows exactly the mesh that was counted.
        Arity(call, 3, 3);
        var names = CrossDimensionalOperations.Variables(call.Arguments[1], 3);
        var range = CrossDimensionalOperations.ExactRange(call.Arguments[2], "cube range");
        var topology = CrossDimensionalOperations.SurfaceTopologyOf(call.Arguments[0], names, range);
        var source = topology.Mesh ?? new Graph3DMesh([], [], [], [], 0);
        var parent = Enumerable.Range(0, source.Vertices.Count).ToArray();
        int Find(int i) { while (parent[i] != i) { parent[i] = parent[parent[i]]; i = parent[i]; } return i; }
        foreach (var (a, b, c) in source.Triangles) { parent[Find(b)] = Find(a); parent[Find(c)] = Find(a); }
        var index = new Dictionary<int, int>();
        foreach (var (a, _, _) in source.Triangles) { var root = Find(a); if (!index.ContainsKey(root)) index[root] = index.Count; }
        var vertices = source.Vertices.Select((v, i) => v with { Parameter = index.GetValueOrDefault(Find(i)), SourceId = SourceId }).ToList();
        var mesh = new Graph3DMesh(vertices, source.Triangles, source.Patches, source.Diagnostics, source.SourceRevision);
        var genus = topology.Genus is { } g ? $", genus {g}" : "";
        var message = $"{topology.Components} component{(topology.Components == 1 ? "" : "s")}, χ = {topology.EulerCharacteristic}{genus} (numerical{(topology.ResolutionsAgree ? "" : ", the two resolutions disagree")}); each component in its own colour";
        return new(mesh, [], [], message) { RegionPalette = CyclePalette, Notes = topology.Notes };
    }

    // ---- plane section ----------------------------------------------------------------------------------------------------------------------------

    private static SurfaceAnalysisSceneResult Section(FunctionExpression call, Detail detail)
    {
        Arity(call, 4, 5);
        var names = CrossDimensionalOperations.Variables(call.Arguments[1], 3);
        var normal = CrossDimensionalOperations.ExactVector3(call.Arguments[2], "normal");
        var offset = CrossDimensionalOperations.ExactNumber(call.Arguments[3], "plane offset d");
        var radius = call.Arguments.Length == 5 ? CrossDimensionalOperations.ExactNumber(call.Arguments[4], "window half-width") : new Rational(3, 1);
        if (radius.Numerator.Sign <= 0) throw new CrossDimensionalRefusal(CrossDimensionalCodes.InvalidArgument, "The window half-width must be positive.");
        var section = CrossDimensionalOperations.PlaneSectionOf(call.Arguments[0], names, normal, offset, radius);
        var f = CrossDimensionalOperations.Poly(call.Arguments[0], names, "surface");
        var r = radius.ToDouble();
        var mesh = Tag(ImplicitMesher.Build((x, y, z) => f.Evaluate([x, y, z]), (-r, r * 1.0073), (-r * 1.0061, r), (-r * 0.9969, r * 1.0049), detail.ImplicitCells).Mesh, 0);
        // The plane as a square of half-width R about the foot of the perpendicular, with grid lines.
        var nn = normal.Aggregate(Rational.Zero, static (s, c) => s + c * c);
        var foot = normal.Select(c => (c * offset / nn).ToDouble()).ToArray();
        var (t1, t2) = CrossDimensionalOperations.TangentBasis(normal);
        double[] Unit(Rational[] t) { var v = t.Select(static c => c.ToDouble()).ToArray(); var l = Math.Sqrt(v.Sum(static c => c * c)); return [.. v.Select(c => c / l)]; }
        var (u, w) = (Unit(t1), Unit(t2));
        double[] At(double a, double b) => [.. Enumerable.Range(0, 3).Select(i => foot[i] + a * u[i] + b * w[i])];
        var plane = new List<IReadOnlyList<Graph3DMeshVertex>>();
        const int gridLines = 6;
        for (var k = 0; k <= gridLines; k++)
        {
            var c = -r + 2 * r * k / gridLines;
            plane.Add([V(At(c, -r)), V(At(c, r))]);
            plane.Add([V(At(-r, c)), V(At(r, c))]);
        }
        var lines = new List<AnalysisLineLayer> { new("plane", PlaneColor, Poly(plane)) };
        if (section.Curve.Vertices.Count > 0) lines.Add(new("section curve", SectionColor, section.Curve));
        var pointLayers = new List<AnalysisPointLayer>();
        if (section.Singular.Count > 0) pointLayers.Add(new("singular points of the section", MarkColor, [.. section.Singular.Select(static p => p.Position)]));
        var message = $"Plane section: {section.Kind} (type and equation exact, curve traced numerically); section {SectionColor}, plane {PlaneColor}{(section.Singular.Count > 0 ? $", {section.Singular.Count} singular point{(section.Singular.Count == 1 ? "" : "s")} in black" : "")}";
        return new(mesh, lines, pointLayers, message) { RegionPalette = [SurfaceColor], Notes = section.Notes };
    }

    // ---- shared geometry --------------------------------------------------------------------------------------------------------------------------

    private static Graph3DPoint P(double[] p) => new(p[0], p[1], p[2]);

    private static Graph3DMeshVertex V(double[] p) => new(new Graph3DPoint(p[0], p[1], p[2]), SourceId: SourceId);

    private static Graph3DPolyline Poly(IEnumerable<IReadOnlyList<Graph3DMeshVertex>> parts)
    {
        var segments = parts.Where(static s => s.Count > 0).ToList();
        return new([.. segments.SelectMany(static s => s)], [], 0, segments);
    }

    private static Func<double[], double> Compile(ExpressionNode e, string[] names)
        => DoubleFunction.TryCompileN(e, names, out var f) ? f : throw new CrossDimensionalRefusal(CrossDimensionalCodes.InvalidArgument, $"{CrossDimensionalOperations.Show(e)} cannot be evaluated in floating point.");

    /// <summary>A rational close to a double (to nine decimal places), for a level or a window bound that is not exact.</summary>
    internal static Rational ToRational(double value)
    {
        if (!double.IsFinite(value)) throw new ArgumentOutOfRangeException(nameof(value));
        return new Rational(new BigInteger(Math.Round(value * 1e9)), new BigInteger(1_000_000_000));
    }

    /// <summary>A window around the points in the first two (or three) coordinates: their bounding box padded by half its size, and at least 1.5 each side.</summary>
    private static (double Lo, double Hi)[] Window(IEnumerable<double[]> points, int dimension)
    {
        var list = points.Where(static p => p.All(double.IsFinite)).ToList();
        var result = new (double Lo, double Hi)[Math.Max(dimension, 2)];
        for (var i = 0; i < result.Length; i++)
        {
            double lo = list.Count == 0 ? 0 : list.Min(p => p[i]), hi = list.Count == 0 ? 0 : list.Max(p => p[i]);
            var centre = (lo + hi) / 2;
            var half = Math.Max(1.5, 0.75 * (hi - lo) + 0.5);
            result[i] = (centre - half, centre + half);
        }
        return result;
    }

    /// <summary>A cube holding the window, nudged off rational corners so symmetric surfaces do not pass exactly through grid points.</summary>
    private static (double Lo, double Hi)[] Cube((double Lo, double Hi)[] span)
    {
        var half = span.Max(static s => s.Hi - s.Lo) / 2;
        var pad = 0.00731 * half;
        var centres = span.Select(static s => (s.Lo + s.Hi) / 2).Concat([0.0, 0.0]).Take(3).ToArray();
        return [(centres[0] - half - pad, centres[0] + half + pad * 0.7), (centres[1] - half - pad * 0.9, centres[1] + half + pad * 0.8), (centres[2] - half - pad * 1.1, centres[2] + half + pad * 0.6)];
    }

    /// <summary>The graph z = f(x, y) on an n × n grid, with every vertex tagged region 0; cells touching a non-finite value are left out.</summary>
    private static Graph3DMesh GraphMesh(Func<double, double, double> f, (double Lo, double Hi) xr, (double Lo, double Hi) yr, int n)
    {
        var map = new int[(n + 1) * (n + 1)];
        var vertices = new List<Graph3DMeshVertex>();
        for (var i = 0; i <= n; i++)
            for (var j = 0; j <= n; j++)
            {
                double x = xr.Lo + (xr.Hi - xr.Lo) * i / n, y = yr.Lo + (yr.Hi - yr.Lo) * j / n, z = f(x, y);
                if (!double.IsFinite(z)) { map[i * (n + 1) + j] = -1; continue; }
                map[i * (n + 1) + j] = vertices.Count;
                vertices.Add(new(new Graph3DPoint(x, y, z), x, y, 0, SourceId));
            }
        var triangles = new List<(int A, int B, int C)>();
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
            {
                int a = map[i * (n + 1) + j], b = map[(i + 1) * (n + 1) + j], c = map[(i + 1) * (n + 1) + j + 1], d = map[i * (n + 1) + j + 1];
                if (a >= 0 && b >= 0 && c >= 0) triangles.Add((a, b, c));
                if (a >= 0 && c >= 0 && d >= 0) triangles.Add((a, c, d));
            }
        return new(vertices, triangles, [], [], 0);
    }

    /// <summary>The mesh with every vertex tagged with a region index (read through <see cref="SurfaceAnalysisSceneResult.RegionPalette"/>).</summary>
    private static Graph3DMesh Tag(Graph3DMesh mesh, int region)
        => new([.. mesh.Vertices.Select(v => v with { Parameter = region, SourceId = SourceId })], mesh.Triangles, mesh.Patches, mesh.Diagnostics, mesh.SourceRevision);

    private static Graph3DMesh Merge(Graph3DMesh a, Graph3DMesh b)
    {
        var offset = a.Vertices.Count;
        return new([.. a.Vertices, .. b.Vertices], [.. a.Triangles, .. b.Triangles.Select(t => (t.A + offset, t.B + offset, t.C + offset))], [.. a.Patches, .. b.Patches], [.. a.Diagnostics, .. b.Diagnostics], 0);
    }

    private static List<IReadOnlyList<(double X, double Y)>> Trace(ExpressionNode e, string[] names, PlaneWindow window, List<string> notes)
    {
        try { return [.. CurveTracer.Trace(e, names[0], names[1], window).Curves.Select(static c => c.Points)]; }
        catch (NullclineRefusal stop) { notes.Add($"A curve was not traced: {stop.Message}"); return []; }
    }

    /// <summary>A unit vector perpendicular to d, for the barbs of an arrow.</summary>
    private static double[] Perpendicular(double[] d)
    {
        double[] other = Math.Abs(d[2]) < 0.9 * Math.Sqrt(d.Sum(static c => c * c)) ? [0, 0, 1] : [1, 0, 0];
        double[] p = [d[1] * other[2] - d[2] * other[1], d[2] * other[0] - d[0] * other[2], d[0] * other[1] - d[1] * other[0]];
        var l = Math.Sqrt(p.Sum(static c => c * c));
        return [.. p.Select(c => c / l)];
    }

    /// <summary>An arrow from the origin along d with two barbs at its tip, scaled to the given length.</summary>
    private static List<IReadOnlyList<Graph3DMeshVertex>> Arrow(double[] origin, double[] d, double length)
    {
        var norm = Math.Sqrt(d.Sum(static c => c * c));
        if (!(norm > 0) || !double.IsFinite(norm)) return [];
        var unit = d.Select(c => c / norm).ToArray();
        var tip = Enumerable.Range(0, 3).Select(i => origin[i] + length * unit[i]).ToArray();
        var side = Perpendicular(unit);
        double[] Barb(int sign) => [.. Enumerable.Range(0, 3).Select(i => tip[i] - 0.25 * length * unit[i] + sign * 0.12 * length * side[i])];
        return [[V(origin), V(tip)], [V(tip), V(Barb(1))], [V(tip), V(Barb(-1))]];
    }

    /// <summary>An eigen-direction: a segment through the point along ±d with barbs at both ends (an eigenvector has no preferred sign).</summary>
    private static List<IReadOnlyList<Graph3DMeshVertex>> Axis(double[] origin, double[] d, double length)
    {
        var norm = Math.Sqrt(d.Sum(static c => c * c));
        if (!(norm > 0)) return [];
        var back = d.Select(c => -c).ToArray();
        return [.. Arrow(origin, d, length), .. Arrow(origin, back, length)];
    }
}
