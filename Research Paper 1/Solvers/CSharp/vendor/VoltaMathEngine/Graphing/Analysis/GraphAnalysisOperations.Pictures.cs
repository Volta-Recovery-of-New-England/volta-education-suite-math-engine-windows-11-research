using VoltaMathEngine.Calculus;
using VoltaMathEngine.DifferentialEquations.Nullclines;
using VoltaMathEngine.MinimalSurfaces;
using VoltaMathEngine.PolynomialOptimization;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Groebner;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Graphing.Analysis;

/// <summary>A straight piece of a drawn zero set from (X0, Y0) to (X1, Y1), with the stability of the branch it lies on when that applies.</summary>
internal sealed record ZeroSegment(double X0, double Y0, double X1, double Y1, bool? Stable = null);

/// <summary>A marked point of a picture, with what it is and the status of its coordinates.</summary>
internal sealed record PicturePoint(double X, double Y, string Kind, ApproximationStatus Status);

/// <summary>The equilibrium branches of a one-parameter family drawn in the (λ, x) plane, the bifurcation points on them, and the window drawn.</summary>
internal sealed record BifurcationPicture(IReadOnlyList<ZeroSegment> Branches, IReadOnlyList<PicturePoint> Points, double MinX, double MaxX, double MinY, double MaxY, IReadOnlyList<string> Notes);

/// <summary>The catastrophe set of a two-control family f(x; a, b) = 0: the fold curve in the (a, b) plane and the cusp points on it.</summary>
internal sealed record CatastrophePicture(IReadOnlyList<ZeroSegment> Fold, IReadOnlyList<PicturePoint> Cusps, ExpressionNode? FoldPolynomial, IReadOnlyList<string> Notes);

/// <summary>The critical members of a family of plane curves and its envelope, each drawn as a zero set in the (x, y) plane.</summary>
internal sealed record FamilyPicture(IReadOnlyList<ZeroSegment> Members, IReadOnlyList<ZeroSegment> Envelope, IReadOnlyList<string> Notes);

internal static partial class GraphAnalysisOperations
{
    internal const string ThreeControlCatastrophe = "unsupported:three-control-bifurcation-set";

    /// <summary>
    /// The zero set of f on a window by marching squares on a grid of the given side. Grid nodes are offset from the window corner by an irrational
    /// fraction of a cell, so a branch along a rational line such as x = 0 never runs through nodes, where marching squares cannot see a sign change.
    /// </summary>
    internal static List<ZeroSegment> ZeroSet(Func<double, double, double> f, double x0, double x1, double y0, double y1, int grid, Func<double, double, bool?>? stability = null)
    {
        const double offset = 0.3819660112501051; // (3 − √5)/2
        var n = Math.Max(4, grid);
        var hx = (x1 - x0) / n; var hy = (y1 - y0) / n;
        double X(int i) => x0 + (i - 1 + offset) * hx;
        double Y(int j) => y0 + (j - 1 + offset) * hy;
        var values = new double[n + 2, n + 2];
        for (var i = 0; i <= n + 1; i++) for (var j = 0; j <= n + 1; j++) values[i, j] = f(X(i), Y(j));
        var segments = new List<ZeroSegment>();
        for (var i = 0; i <= n; i++)
            for (var j = 0; j <= n; j++)
            {
                double a = values[i, j], b = values[i + 1, j], c = values[i + 1, j + 1], d = values[i, j + 1];
                if (!double.IsFinite(a) || !double.IsFinite(b) || !double.IsFinite(c) || !double.IsFinite(d)) continue;
                var crossings = new List<(double X, double Y)>();
                void Edge(double va, double vb, double xa, double ya, double xb, double yb)
                {
                    if ((va < 0) == (vb < 0)) return;
                    var t = va / (va - vb);
                    crossings.Add((xa + t * (xb - xa), ya + t * (yb - ya)));
                }
                Edge(a, b, X(i), Y(j), X(i + 1), Y(j));
                Edge(b, c, X(i + 1), Y(j), X(i + 1), Y(j + 1));
                Edge(c, d, X(i + 1), Y(j + 1), X(i), Y(j + 1));
                Edge(d, a, X(i), Y(j + 1), X(i), Y(j));
                if (crossings.Count == 2) Add(crossings[0], crossings[1]);
                else if (crossings.Count == 4)
                {
                    // A saddle cell: the centre value decides which pairs of crossings join.
                    var centre = f((X(i) + X(i + 1)) / 2, (Y(j) + Y(j + 1)) / 2);
                    if ((centre < 0) == (a < 0)) { Add(crossings[0], crossings[1]); Add(crossings[2], crossings[3]); }
                    else { Add(crossings[0], crossings[3]); Add(crossings[1], crossings[2]); }
                }
            }
        return segments;

        void Add((double X, double Y) p, (double X, double Y) q)
            => segments.Add(new(p.X, p.Y, q.X, q.Y, stability?.Invoke((p.X + q.X) / 2, (p.Y + q.Y) / 2)));
    }

    /// <summary>
    /// bifurcdiag(f, x, λ) drawn: the equilibrium branches f(x, λ) = 0 in the (λ, x) plane, each piece labelled stable where f_x &lt; 0 and unstable
    /// where f_x &gt; 0, and the bifurcation points of the bifurcdiag calculation with their types. The points are exact; the branches are traced on a
    /// grid and are numerical.
    /// </summary>
    internal static BifurcationPicture BifurcationPictureOf(FunctionExpression call, int grid)
    {
        var owner = BifurcationDiagram(call);
        var x = Name(call.Arguments[1], "state variable");
        var lambda = Name(call.Arguments[2], "parameter");
        var points = new List<PicturePoint>();
        if (owner.Expression is FunctionExpression { Name: "vector" } list)
            foreach (var item in list.Arguments.OfType<FunctionExpression>().Where(a => a.Arguments.Length == 3))
                if (NumericalOperationsBridge.TryConstant(item.Arguments[0], out var px) && NumericalOperationsBridge.TryConstant(item.Arguments[1], out var pl))
                    points.Add(new(pl, px, item.Arguments[2] is SymbolExpression { Name: var kind } ? kind : "unknown", ApproximationStatus.Exact));
        double minL = -2, maxL = 2, minX = -2, maxX = 2;
        if (points.Count > 0)
        {
            minL = points.Min(p => p.X) - 2; maxL = points.Max(p => p.X) + 2;
            minX = points.Min(p => p.Y) - 2; maxX = points.Max(p => p.Y) + 2;
        }
        if (!DoubleFunction.TryCompileN(call.Arguments[0], [lambda, x], out var f) || !DoubleFunction.TryCompileN(D(call.Arguments[0], x), [lambda, x], out var fx))
            throw new GraphAnalysisRefusal(GraphAnalysisCodes.Unsupported, "f could not be evaluated");
        var branches = ZeroSet((l, v) => f([l, v]), minL, maxL, minX, maxX, grid, (l, v) => fx([l, v]) is var s && s < 0 ? true : s > 0 ? false : null);
        var notes = new List<string>
        {
            $"Equilibrium branches f = 0 in the ({lambda}, {x}) plane on [{Show(minL)}, {Show(maxL)}] × [{Show(minX)}, {Show(maxX)}], traced on a {grid} × {grid} grid (numerical): solid where f_{x} < 0 (stable), dashed where f_{x} > 0 (unstable).",
        };
        notes.AddRange((owner.Notes ?? []).Where(n => n.StartsWith('(') || n.StartsWith("non-generic", StringComparison.Ordinal) || n.Contains("is odd in", StringComparison.Ordinal)));
        if (!owner.IsSuccess && owner.Diagnostic is { } d) notes.Add(d);
        return new(branches, points, minL, maxL, minX, maxX, notes);
    }

    /// <summary>
    /// bifurcdiag(f, x, vector(a, b)) drawn: the fold curve of f(x; a, b) = 0, where f = f_x = 0 (x eliminated exactly by a lexicographic Gröbner
    /// basis), and the cusp points, where also f_xx = 0, solved exactly. Three control parameters give a bifurcation surface with a swallowtail, which
    /// the 2D page does not draw.
    /// </summary>
    internal static CatastrophePicture CatastropheOf(FunctionExpression call, int grid, (double, double, double, double) window)
    {
        var x = Name(call.Arguments[1], "state variable");
        var controls = call.Arguments[2] is FunctionExpression { Name: "vector" } v ? v.Arguments.Select(a => Name(a, "control parameter")).ToArray() : [Name(call.Arguments[2], "control parameter")];
        if (controls.Length == 3)
            throw new GraphAnalysisRefusal(ThreeControlCatastrophe, "with three control parameters the bifurcation set is a surface (the swallowtail), which needs a 3D view; the 2D page draws the fold curve and cusp points of two controls");
        if (controls.Length != 2) throw new GraphAnalysisRefusal(GraphAnalysisCodes.InvalidArgument, "give two control parameters as vector(a, b)");
        var (a, b) = (controls[0], controls[1]);
        var names = new[] { x, a, b };
        var f = Polynomial(call.Arguments[0], names, "f");
        var ring = new GbRing(3, MonomialOrder.Lex(3), CoefficientField.Rationals);
        var budget = new GroebnerBudget(GroebnerLimits.Default with { Seconds = 10 });
        ExactPolynomial? Eliminated(params ExactPolynomial[] generators)
        {
            var (elimination, _) = IdealOperations.Eliminate(ring, [.. generators.Where(static p => !p.IsZero).Select(ring.FromExact)], 1, budget);
            return elimination.Select(ring.ToExact).Where(static p => !p.IsZero).OrderBy(static p => p.Degree).FirstOrDefault();
        }
        var fx = f.Derivative(0); var fxx = fx.Derivative(0);
        var notes = new List<string>();
        var fold = Eliminated(f, fx);
        var segments = new List<ZeroSegment>();
        ExpressionNode? foldExpression = null;
        var (minA, maxA, minB, maxB) = window;
        if (fold is null || fold.Degree == 0)
            notes.Add(fold is null ? $"f and f_{x} share a factor for every ({a}, {b}), so there is no isolated fold curve." : $"f = f_{x} = 0 has no solution: no member folds.");
        else
        {
            foldExpression = fold.ToExpression(names);
            notes.Add($"Fold curve (exact): {Show(foldExpression)} = 0, from eliminating {x} from f = f_{x} = 0; drawn on a {grid} × {grid} grid over [{Show(minA)}, {Show(maxA)}] × [{Show(minB)}, {Show(maxB)}].");
            if (!DoubleFunction.TryCompileN(foldExpression, [a, b], out var foldValue)) throw new GraphAnalysisRefusal(GraphAnalysisCodes.Unsupported, "the fold polynomial could not be evaluated");
            segments = ZeroSet((p, q) => foldValue([p, q]), minA, maxA, minB, maxB, grid);
        }
        var cusps = new List<PicturePoint>();
        var cuspIdeal = new[] { f, fx, fxx }.Where(static p => !p.IsZero).Select(ring.FromExact).ToList();
        var (cuspElimination, _) = IdealOperations.Eliminate(ring, cuspIdeal, 1, budget);
        var cuspEquations = cuspElimination.Select(ring.ToExact).Where(static p => !p.IsZero).Select(p => SparsePolynomialOf(p.ToExpression(names))).ToList();
        if (cuspEquations.Count == 0) notes.Add($"Every point of the fold curve is degenerate (f_{x}{x} vanishes along it), so no isolated cusp is listed.");
        else if (cuspEquations.All(static p => p.TotalDegree == 0)) notes.Add("f = f_x = f_xx = 0 has no solution: the fold curve has no cusp.");
        else
        {
            var solved = cuspEquations.Count >= 2 || cuspEquations[0].TotalDegree == 0 ? SolvePlanar(cuspEquations, a, b) : null;
            if (solved is null) notes.Add($"{GraphAnalysisCodes.Undecided}: f = f_x = f_xx = 0 holds along a curve in ({a}, {b}), a degenerate family whose cusps are not isolated.");
            else
            {
                var projections = new Dictionary<int, RPolyRoots?>();
                foreach (var point in solved.Value.Real)
                {
                    var pa = Coordinate(point, 0, cuspEquations, a, b, projections);
                    var pb = Coordinate(point, 1, cuspEquations, a, b, projections);
                    if (NumericalOperationsBridge.TryConstant(pa, out var va) && NumericalOperationsBridge.TryConstant(pb, out var vb))
                    {
                        cusps.Add(new(va, vb, "cusp", ApproximationStatus.Exact));
                        notes.Add($"Cusp (exact) at ({a}, {b}) = ({Show(pa)}, {Show(pb)}), where f = f_{x} = f_{x}{x} = 0.");
                    }
                }
                if (solved.Value.Real.Count == 0) notes.Add("f = f_x = f_xx = 0 has no real solution: the fold curve has no cusp.");
            }
        }
        return new(segments, cusps, foldExpression, notes);
    }

    /// <summary>
    /// familycrit(F, x, y, c) drawn: the critical members F(x, y, c*) = 0 from the familycrit calculation and its envelope, each traced on a grid over
    /// the window. Members are drawn solid, the envelope dashed.
    /// </summary>
    internal static FamilyPicture FamilyPictureOf(FunctionExpression call, int grid, (double, double, double, double) window)
    {
        var owner = Family(call);
        var x = Name(call.Arguments[1], "first variable");
        var y = Name(call.Arguments[2], "second variable");
        var c = Name(call.Arguments[3], "parameter");
        var (minX, maxX, minY, maxY) = window;
        var members = new List<ZeroSegment>();
        var envelope = new List<ZeroSegment>();
        var notes = new List<string> { $"Traced on a {grid} × {grid} grid over [{Show(minX)}, {Show(maxX)}] × [{Show(minY)}, {Show(maxY)}] (numerical); critical members solid, envelope dashed." };
        if (owner.Expression is FunctionExpression { Name: "vector", Arguments.Length: 2 } answer)
        {
            var critical = answer.Arguments[0] is FunctionExpression { Name: "vector" } values ? values.Arguments.ToArray() : answer.Arguments[0] is SymbolExpression { Name: "none" } ? [] : [answer.Arguments[0]];
            foreach (var value in critical)
            {
                var member = Simplify(Ex.Substitute(call.Arguments[0], c, value));
                if (!DoubleFunction.TryCompileN(member, [x, y], out var fm)) continue;
                members.AddRange(ZeroSet((p, q) => fm([p, q]), minX, maxX, minY, maxY, grid));
                notes.Add($"Critical member {c} = {Show(value)} (exact): {Show(member)} = 0.");
            }
            if (answer.Arguments[1] is var env && env is not SymbolExpression { Name: "none" })
            {
                var curve = env is BinaryExpression { Operator: "=" } eq ? Ex.Sub(eq.Left, eq.Right) : env;
                if (DoubleFunction.TryCompileN(curve, [x, y], out var fe))
                {
                    envelope.AddRange(ZeroSet((p, q) => fe([p, q]), minX, maxX, minY, maxY, grid));
                    notes.Add($"Envelope (from the envelope call): {Show(env)}.");
                }
                else notes.Add($"The envelope {Show(env)} is not a curve in {x} and {y} that can be traced, so it is not drawn.");
            }
            if (critical.Length == 0) notes.Add("No member of the family is a singular curve, so no critical member is drawn.");
        }
        else if (owner.Diagnostic is { } d) notes.Add(d);
        return new(members, envelope, notes);
    }
}
