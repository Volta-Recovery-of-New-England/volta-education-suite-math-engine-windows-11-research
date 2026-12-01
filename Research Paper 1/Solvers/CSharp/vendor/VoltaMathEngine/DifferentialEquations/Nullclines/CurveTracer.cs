using VoltaMathEngine.Calculus;
using VoltaMathEngine.DifferentialEquations.Dynamics;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.DifferentialEquations.Nullclines;

/// <summary>A closed rectangle with rational corners.</summary>
internal sealed record PlaneWindow(Rational XMin, Rational XMax, Rational YMin, Rational YMax)
{
    internal double X0 => XMin.ToDouble();
    internal double X1 => XMax.ToDouble();
    internal double Y0 => YMin.ToDouble();
    internal double Y1 => YMax.ToDouble();
    internal double Span => Math.Max(X1 - X0, Y1 - Y0);
    internal bool Contains(double x, double y, double margin = 0) => x >= X0 - margin && x <= X1 + margin && y >= Y0 - margin && y <= Y1 + margin;
    internal string Text => $"[{PolynomialRealRootsText(XMin)}, {PolynomialRealRootsText(XMax)}] × [{PolynomialRealRootsText(YMin)}, {PolynomialRealRootsText(YMax)}]";
    private static string PolynomialRealRootsText(Rational r) => Solving.PolynomialRealRoots.Describe(r);
}

internal enum SingularKind { Isolated, Node, Degenerate, Crossing }

/// <summary>A singular point of a traced curve from the exact system P = Pₓ = P_y = 0 (or a crossing of two pieces), classified by the exact sign of the Hessian determinant.</summary>
internal sealed record SingularPoint(double X, double Y, string Text, SingularKind Kind, int Branches)
{
    internal string Description => Kind switch
    {
        SingularKind.Isolated => $"{Text}: isolated real point (Hessian determinant > 0)",
        SingularKind.Node => $"{Text}: node, two smooth branches cross (Hessian determinant < 0)",
        SingularKind.Crossing => $"{Text}: two pieces of the curve cross",
        _ => $"{Text}: degenerate singular point (Hessian determinant 0), {Branches} half-branches seen on a small circle",
    };
}

/// <summary>A traced polyline; <see cref="Closed"/> when it returned to its start.</summary>
internal sealed record TracedCurve(IReadOnlyList<(double X, double Y)> Points, bool Closed)
{
    internal (double X0, double Y0, double X1, double Y1) Box =>
        (Points.Min(static p => p.X), Points.Min(static p => p.Y), Points.Max(static p => p.X), Points.Max(static p => p.Y));
}

/// <summary>One connected component inside the window: a representative point, its bounding box, what it is, and how far it is trusted.</summary>
internal sealed record CurveComponent((double X, double Y) Representative, (double X0, double Y0, double X1, double Y1) Box, string Kind, NullclineStatus Status)
{
    internal string Text => $"{Kind} through ({ExplicitGraphs.Number(Representative.X)}, {ExplicitGraphs.Number(Representative.Y)}) in [{ExplicitGraphs.Number(Box.X0)}, {ExplicitGraphs.Number(Box.X1)}] × [{ExplicitGraphs.Number(Box.Y0)}, {ExplicitGraphs.Number(Box.Y1)}], {NullclineStatuses.Word(Status)}";
}

internal sealed record TraceResult(List<TracedCurve> Curves, List<SingularPoint> Singular, List<CurveComponent> Components, NullclineStatus Status, List<string> Notes)
{
    internal int PointCount => Curves.Sum(static c => c.Points.Count);
}

/// <summary>
/// Traces the zero set of F inside a window. For a polynomial, every square-free piece is traced on its own: vertical and horizontal lines are exact
/// segments; a curve is seeded at its exact crossings of the window edges, at its exact points of vertical and horizontal tangency (every compact
/// component inside the window has one), and on two small circles around each node or degenerate singular point, and each seed is followed by the
/// pseudo-arclength continuation provider until it leaves the window, nears a singular point, or closes. Singular points come only from the exact system
/// P = Pₓ = P_y = 0. The polylines are numerical; how pieces join at a degenerate singular point is not decided, so such a picture is topology-undetermined.
/// A non-polynomial F is seeded from sign changes on a grid and is always topology-undetermined.
/// </summary>
internal static class CurveTracer
{
    private const int CircleSamples = 1440;

    internal static TraceResult Trace(ExpressionNode expression, string x, string y, PlaneWindow window)
    {
        var notes = new List<string>();
        var statuses = new List<NullclineStatus>();
        var curves = new List<TracedCurve>();
        var singular = new List<SingularPoint>();
        var isolated = new List<(double X, double Y)>();
        var lines = new List<TracedCurve>();
        var span = window.Span;
        var radius = span / 150;

        if (SparsePolynomial.TryFromExpression(expression, out var polynomial) && PlanarAlgebra.OnlyIn(polynomial, x, y))
        {
            if (polynomial.IsZero) throw new NullclineRefusal(NullclineCodes.Unsupported, "the expression is identically zero, so its zero set is the whole plane");
            var pieces = PlanarAlgebra.SquareFreePieces(polynomial, x, y);
            if (pieces.Any(static p => p.Multiplicity > 1)) notes.Add("repeated factors are traced once, as their square-free part");
            var bivariate = new List<SparsePolynomial>();
            foreach (var (piece, _) in pieces)
            {
                if (piece.DegreeIn(y) <= 0 || piece.DegreeIn(x) <= 0)
                {
                    var vertical = piece.DegreeIn(y) <= 0;
                    foreach (var (root, _) in PlanarAlgebra.RealRoots(PlanarAlgebra.Univariate(piece, vertical ? x : y)))
                    {
                        var c = root.Approximate();
                        if (vertical && c >= window.X0 && c <= window.X1) lines.Add(new([(c, window.Y0), (c, window.Y1)], false));
                        if (!vertical && c >= window.Y0 && c <= window.Y1) lines.Add(new([(window.X0, c), (window.X1, c)], false));
                    }
                    continue;
                }
                if (piece.TotalDegree == 1)
                {
                    if (LineSegment(piece, x, y, window) is { } segment) lines.Add(segment);
                    continue;
                }
                bivariate.Add(piece);
                TracePiece(piece, x, y, window, radius, curves, singular, isolated, statuses, notes);
            }
            // Crossings of different pieces join their components.
            var all = pieces.Select(static p => p.Poly).ToList();
            for (var i = 0; i < all.Count; i++)
                for (var j = i + 1; j < all.Count; j++)
                {
                    var solved = ExactPlanarSolver.Solve(all[i], all[j], x, y);
                    if (solved is null) continue;
                    foreach (var p in solved.Value.Real.Where(p => window.Contains(p.X, p.Y)))
                        if (!singular.Any(s => Near(s.X, s.Y, p.X, p.Y, radius / 10)))
                            singular.Add(new(p.X, p.Y, PointText(p.X, p.Y), SingularKind.Crossing, 4));
                }
            if (bivariate.Count == 0) statuses.Add(NullclineStatus.Exact);
        }
        else
        {
            if (!DoubleFunction.TryCompile2(expression, x, y, out var f))
                throw new NullclineRefusal(NullclineCodes.Unsupported, "the expression could not be evaluated in floating point");
            var ex = Derivative(expression, x);
            var ey = Derivative(expression, y);
            DoubleFunction.TryCompile2(ex, x, y, out var fx);
            DoubleFunction.TryCompile2(ey, x, y, out var fy);
            notes.Add("not a polynomial: seeds come from sign changes on a 96 × 96 grid, so small components can be missed and singular points are not located");
            statuses.Add(NullclineStatus.TopologyUndetermined);
            foreach (var seed in GridSeeds(f, window, 96))
                TraceSeed(f, fx, fy, seed, window, [], radius, curves, statuses, notes, span / 1000);
        }

        curves.AddRange(lines);
        var components = Components(curves, singular, isolated, radius, statuses);
        if (curves.Count > lines.Count) statuses.Add(NullclineStatus.Numerical);
        return new(curves, singular, components, NullclineStatuses.Weakest(statuses), notes);
    }

    private static void TracePiece(SparsePolynomial p, string x, string y, PlaneWindow window, double radius, List<TracedCurve> curves, List<SingularPoint> singular,
        List<(double X, double Y)> isolated, List<NullclineStatus> statuses, List<string> notes)
    {
        var px = p.Derivative(x);
        var py = p.Derivative(y);
        if (!DoubleFunction.TryCompile2(p.ToExpression(), x, y, out var f) || !DoubleFunction.TryCompile2(px.ToExpression(), x, y, out var fx)
            || !DoubleFunction.TryCompile2(py.ToExpression(), x, y, out var fy))
            throw new NullclineRefusal(NullclineCodes.Unsupported, "a polynomial piece could not be compiled for tracing");

        var own = new List<SingularPoint>();
        var points = ExactPlanarSolver.Solve([p, px, py], x, y);
        if (points is null)
        {
            statuses.Add(NullclineStatus.TopologyUndetermined);
            notes.Add($"the singular points of {PlanarAlgebra.Display(p)} = 0 could not be isolated");
        }
        else
        {
            var hessian = px.Derivative(x).Multiply(py.Derivative(y)).Subtract(px.Derivative(y).Power(2));
            foreach (var point in points.Value.Real.Where(q => window.Contains(q.X, q.Y)))
            {
                var sign = point.SignOf(hessian, x, y);
                var kind = sign > 0 ? SingularKind.Isolated : sign < 0 ? SingularKind.Node : SingularKind.Degenerate;
                var text = ExactText(point, x, y);
                if (kind == SingularKind.Isolated) { isolated.Add((point.X, point.Y)); own.Add(new(point.X, point.Y, text, kind, 0)); continue; }
                var near = CircleSeeds(f, point.X, point.Y, radius);
                var nearer = CircleSeeds(f, point.X, point.Y, radius / 2);
                if (near.Count != nearer.Count)
                {
                    statuses.Add(NullclineStatus.TopologyUndetermined);
                    notes.Add($"near {text} the number of half-branches differs between two small circles ({near.Count} and {nearer.Count})");
                }
                if (kind == SingularKind.Degenerate)
                {
                    statuses.Add(NullclineStatus.TopologyUndetermined);
                    notes.Add($"{text} is a degenerate singular point; the half-branches are traced up to it but the local topology is not certified");
                }
                own.Add(new(point.X, point.Y, text, kind, near.Count));
            }
        }
        singular.AddRange(own);

        var seeds = new List<(double X, double Y)>();
        foreach (var (edge, value, other, lo, hi) in new[] { (x, window.XMin, y, window.Y0, window.Y1), (x, window.XMax, y, window.Y0, window.Y1), (y, window.YMin, x, window.X0, window.X1), (y, window.YMax, x, window.X0, window.X1) })
        {
            var restricted = PlanarAlgebra.Univariate(PlanarAlgebra.Substitute(p, edge, value), other);
            if (restricted.IsZero) continue;
            foreach (var (root, _) in PlanarAlgebra.RealRoots(restricted))
            {
                var c = root.Approximate();
                if (c < lo || c > hi) continue;
                seeds.Add(edge == x ? (value.ToDouble(), c) : (c, value.ToDouble()));
            }
        }
        foreach (var partner in new[] { py, px })
        {
            var tangent = ExactPlanarSolver.Solve([p, partner], x, y);
            if (tangent is null)
            {
                statuses.Add(NullclineStatus.TopologyUndetermined);
                notes.Add("the points of horizontal or vertical tangency could not be isolated; some closed components may be missing");
                continue;
            }
            seeds.AddRange(tangent.Value.Real.Where(q => window.Contains(q.X, q.Y) && !own.Any(s => Near(s.X, s.Y, q.X, q.Y, 1e-9))).Select(static q => (q.X, q.Y)));
        }
        foreach (var s in own.Where(static s => s.Kind is SingularKind.Node or SingularKind.Degenerate)) seeds.AddRange(CircleSeeds(f, s.X, s.Y, radius));
        foreach (var seed in seeds) TraceSeed(f, fx, fy, seed, window, own, radius, curves, statuses, notes, radius / 8);
    }

    private static void TraceSeed(Func<double, double, double> f, Func<double, double, double> fx, Func<double, double, double> fy, (double X, double Y) seed, PlaneWindow window,
        List<SingularPoint> own, double radius, List<TracedCurve> curves, List<NullclineStatus> statuses, List<string> notes, double skip)
    {
        if (curves.Any(c => Distance(c.Points, seed) < skip)) return;
        var gx = fx(seed.X, seed.Y);
        var gy = fy(seed.X, seed.Y);
        if (!double.IsFinite(gx) || !double.IsFinite(gy) || (gx == 0 && gy == 0)) return;
        var stateIsY = Math.Abs(gy) >= Math.Abs(gx);
        (double X, double Y) ToPlane(double s, double q) => stateIsY ? (q, s) : (s, q);
        var problem = ContinuationProblem.Create(1,
            (s, q) => { var (a, b) = ToPlane(s[0], q); return [f(a, b)]; },
            (s, q) => { var (a, b) = ToPlane(s[0], q); return new double[1, 1] { { stateIsY ? fy(a, b) : fx(a, b) } }; },
            (s, q) => { var (a, b) = ToPlane(s[0], q); return [stateIsY ? fx(a, b) : fy(a, b)]; },
            "zero set of a plane curve");
        var span = window.Span;
        var margin = span / 400;
        var settings = new ContinuationSettings
        {
            InitialStep = span / 200,
            MinimumStep = span * 1e-7,
            MaximumStep = span / 40,
            MaximumPoints = 2000,
            ParameterMinimum = (stateIsY ? window.X0 : window.Y0) - 2 * margin,
            ParameterMaximum = (stateIsY ? window.X1 : window.Y1) + 2 * margin,
            DetectFolds = false,
            DetectBranchPoints = false,
            DetectHopf = false,
        };
        var halves = new List<List<(double X, double Y)>>();
        var closed = false;
        foreach (var direction in new[] { 1, -1 })
        {
            var travelled = 0.0;
            (double X, double Y)? previous = null;
            (double X, double Y)? stopped = null;
            var reachedSingular = false;
            string? Guard(double[] state)
            {
                var point = ToPlane(state[0], state[1]);
                if (previous is { } last) travelled += Math.Sqrt(Square(point.X - last.X) + Square(point.Y - last.Y));
                previous = point;
                if (!window.Contains(point.X, point.Y, margin)) { stopped = point; return "left the window"; }
                if (own.Any(s => s.Kind != SingularKind.Isolated && Near(s.X, s.Y, point.X, point.Y, radius / 2))) { stopped = point; reachedSingular = true; return "reached a singular point"; }
                if (travelled > 8 * settings.InitialStep && Near(point.X, point.Y, seed.X, seed.Y, span / 300)) { stopped = seed; closed = true; return "closed"; }
                return null;
            }
            var branch = Continuation.PseudoArclength(problem, [stateIsY ? seed.Y : seed.X], stateIsY ? seed.X : seed.Y, direction, settings, Guard);
            var half = branch.Points.Select(pt => ToPlane(pt.State[0], pt.Parameter)).ToList();
            if (stopped is { } end) half.Add(end);
            halves.Add(half);
            var normal = branch.Stop is ContinuationStop.ReachedParameterBound or ContinuationStop.DefiningConditionLost;
            if (!normal && !reachedSingular && half.Count > 0 && window.Contains(half[^1].X, half[^1].Y, -margin))
            {
                statuses.Add(NullclineStatus.TopologyUndetermined);
                notes.Add($"a branch traced from ({ExplicitGraphs.Number(seed.X)}, {ExplicitGraphs.Number(seed.Y)}) stopped inside the window: {branch.Detail}");
            }
            if (closed) break;
        }
        var points = new List<(double X, double Y)>();
        if (halves.Count > 1) { var back = halves[1]; back.Reverse(); points.AddRange(back.Take(Math.Max(0, back.Count - 1))); }
        points.AddRange(halves[0]);
        var clipped = Clip(points, window, f, fx, fy);
        if (clipped.Count >= 2) curves.Add(new(clipped, closed));
    }

    /// <summary>
    /// Drops the points outside the window and puts in their place the point where the polyline crosses the edge, moved onto the curve along that edge
    /// by Newton's method, so no point is pushed off the curve by clamping.
    /// </summary>
    private static List<(double X, double Y)> Clip(List<(double X, double Y)> points, PlaneWindow window, Func<double, double, double> f, Func<double, double, double> fx, Func<double, double, double> fy)
    {
        var result = new List<(double X, double Y)>();
        bool Inside((double X, double Y) p) => p.X >= window.X0 && p.X <= window.X1 && p.Y >= window.Y0 && p.Y <= window.Y1;
        for (var i = 0; i < points.Count; i++)
        {
            var p = points[i];
            if (i > 0 && Inside(p) != Inside(points[i - 1]))
                result.Add(Crossing(Inside(p) ? p : points[i - 1], Inside(p) ? points[i - 1] : p, window, f, fx, fy));
            if (Inside(p)) result.Add(p);
        }
        return result;
    }

    private static (double X, double Y) Crossing((double X, double Y) inside, (double X, double Y) outside, PlaneWindow window, Func<double, double, double> f,
        Func<double, double, double> fx, Func<double, double, double> fy)
    {
        var t = 1.0;
        var onVertical = false;
        double edgeValue = 0;
        foreach (var (edge, vertical) in new[] { (window.X0, true), (window.X1, true), (window.Y0, false), (window.Y1, false) })
        {
            var a = vertical ? inside.X : inside.Y;
            var b = vertical ? outside.X : outside.Y;
            if (a == b) continue;
            var s = (edge - a) / (b - a);
            if (s < 0 || s > 1 || s >= t) continue;
            t = s;
            onVertical = vertical;
            edgeValue = edge;
        }
        var point = (X: inside.X + t * (outside.X - inside.X), Y: inside.Y + t * (outside.Y - inside.Y));
        if (onVertical) point.X = edgeValue; else point.Y = edgeValue;
        // Newton along the edge: the edge coordinate stays fixed and the other one moves onto the curve.
        var start = point;
        for (var k = 0; k < 8; k++)
        {
            var value = f(point.X, point.Y);
            var slope = onVertical ? fy(point.X, point.Y) : fx(point.X, point.Y);
            if (!double.IsFinite(value) || !double.IsFinite(slope) || slope == 0) break;
            var step = value / slope;
            if (onVertical) point.Y -= step; else point.X -= step;
            if (Math.Abs(step) < 1e-15 * (1 + Math.Abs(onVertical ? point.Y : point.X))) break;
        }
        var lo = onVertical ? window.Y0 : window.X0;
        var hi = onVertical ? window.Y1 : window.X1;
        var moved = onVertical ? point.Y : point.X;
        var distance = Math.Abs(moved - (onVertical ? start.Y : start.X));
        return double.IsFinite(moved) && moved >= lo && moved <= hi && distance <= window.Span / 50 ? point : start;
    }

    /// <summary>The part of the line a·x + b·y + c = 0 inside the window, with its ends computed exactly.</summary>
    private static TracedCurve? LineSegment(SparsePolynomial line, string x, string y, PlaneWindow window)
    {
        static Rational Value(SparsePolynomial p) => p.IsZero ? Rational.Zero : p.LeadingCoefficient;
        var a = Value(line.CoefficientOf(x, 1));
        var b = Value(line.CoefficientOf(y, 1));
        var c = Value(line.CoefficientOf(x, 0).CoefficientOf(y, 0));
        var ends = new List<(Rational X, Rational Y)>();
        if (b != Rational.Zero)
            foreach (var edge in new[] { window.XMin, window.XMax })
            {
                var v = -(a * edge + c) / b;
                if (v >= window.YMin && v <= window.YMax) ends.Add((edge, v));
            }
        if (a != Rational.Zero)
            foreach (var edge in new[] { window.YMin, window.YMax })
            {
                var u = -(b * edge + c) / a;
                if (u >= window.XMin && u <= window.XMax) ends.Add((u, edge));
            }
        ends = [.. ends.Distinct().OrderBy(static e => e.X).ThenBy(static e => e.Y)];
        if (ends.Count == 0) return null;
        var first = ends[0];
        var last = ends[^1];
        return new([(first.X.ToDouble(), first.Y.ToDouble()), (last.X.ToDouble(), last.Y.ToDouble())], false);
    }

    private static List<(double X, double Y)> CircleSeeds(Func<double, double, double> f, double cx, double cy, double r)
    {
        var seeds = new List<(double, double)>();
        double At(double t) => f(cx + r * Math.Cos(t), cy + r * Math.Sin(t));
        var step = 2 * Math.PI / CircleSamples;
        var previous = At(0);
        for (var k = 1; k <= CircleSamples; k++)
        {
            var t = k * step;
            var current = At(t);
            if (double.IsFinite(previous) && double.IsFinite(current) && (previous == 0 || previous * current < 0))
            {
                var (a, b, fa) = (t - step, t, previous);
                for (var i = 0; i < 50 && fa != 0; i++)
                {
                    var m = 0.5 * (a + b);
                    var fm = At(m);
                    if (!double.IsFinite(fm)) break;
                    if ((fm < 0) == (fa < 0)) { a = m; fa = fm; } else b = m;
                }
                var u = 0.5 * (a + b);
                seeds.Add((cx + r * Math.Cos(u), cy + r * Math.Sin(u)));
            }
            previous = current;
        }
        return seeds;
    }

    private static IEnumerable<(double X, double Y)> GridSeeds(Func<double, double, double> f, PlaneWindow window, int n)
    {
        for (var i = 0; i <= n; i++)
        {
            var yv = window.Y0 + (window.Y1 - window.Y0) * i / n;
            for (var j = 0; j < n; j++)
            {
                var a = window.X0 + (window.X1 - window.X0) * j / n;
                var b = window.X0 + (window.X1 - window.X0) * (j + 1) / n;
                var fa = f(a, yv);
                var fb = f(b, yv);
                if (!double.IsFinite(fa) || !double.IsFinite(fb) || fa * fb > 0 || (fa == 0 && j > 0)) continue;
                for (var k = 0; k < 60 && fa != 0; k++)
                {
                    var m = 0.5 * (a + b);
                    var fm = f(m, yv);
                    if (!double.IsFinite(fm)) break;
                    if ((fm < 0) == (fa < 0)) { a = m; fa = fm; } else b = m;
                }
                yield return (0.5 * (a + b), yv);
            }
        }
        for (var j = 0; j <= n; j++)
        {
            var xv = window.X0 + (window.X1 - window.X0) * j / n;
            for (var i = 0; i < n; i++)
            {
                var a = window.Y0 + (window.Y1 - window.Y0) * i / n;
                var b = window.Y0 + (window.Y1 - window.Y0) * (i + 1) / n;
                var fa = f(xv, a);
                var fb = f(xv, b);
                if (!double.IsFinite(fa) || !double.IsFinite(fb) || fa * fb > 0 || (fa == 0 && i > 0)) continue;
                for (var k = 0; k < 60 && fa != 0; k++)
                {
                    var m = 0.5 * (a + b);
                    var fm = f(xv, m);
                    if (!double.IsFinite(fm)) break;
                    if ((fm < 0) == (fa < 0)) { a = m; fa = fm; } else b = m;
                }
                yield return (xv, 0.5 * (a + b));
            }
        }
    }

    /// <summary>Union-find over polylines: two join when they meet at a singular point or a crossing; isolated real points are components of their own.</summary>
    private static List<CurveComponent> Components(List<TracedCurve> curves, List<SingularPoint> singular, List<(double X, double Y)> isolated, double radius, List<NullclineStatus> statuses)
    {
        var parent = Enumerable.Range(0, curves.Count).ToArray();
        int Find(int i) => parent[i] == i ? i : parent[i] = Find(parent[i]);
        foreach (var s in singular.Where(static s => s.Kind != SingularKind.Isolated))
        {
            var touching = Enumerable.Range(0, curves.Count).Where(i => Distance(curves[i].Points, (s.X, s.Y)) < 1.5 * radius).ToList();
            for (var k = 1; k < touching.Count; k++) parent[Find(touching[k])] = Find(touching[0]);
        }
        var result = new List<CurveComponent>();
        var weakest = NullclineStatuses.Weakest(statuses.Append(NullclineStatus.Numerical));
        foreach (var group in Enumerable.Range(0, curves.Count).GroupBy(Find))
        {
            var members = group.Select(i => curves[i]).ToList();
            var all = members.SelectMany(static c => c.Points).ToList();
            var box = (all.Min(static p => p.X), all.Min(static p => p.Y), all.Max(static p => p.X), all.Max(static p => p.Y));
            var straight = members.All(static c => c.Points.Count == 2);
            var kind = straight ? "line segment" : members.Count == 1 && members[0].Closed ? "closed curve" : members.Count == 1 ? "arc" : $"curve of {members.Count} traced pieces";
            result.Add(new(all[all.Count / 2], box, kind, straight ? NullclineStatus.Exact : weakest));
        }
        foreach (var p in isolated) result.Add(new(p, (p.X, p.Y, p.X, p.Y), "isolated point", NullclineStatus.Certified));
        return result;
    }

    internal static ExpressionNode Derivative(ExpressionNode expression, string variable)
    {
        // The differentiator's own simplification has no size bound, so a long expression is differentiated without it and used as formed.
        var small = Ex.NodeCount(expression) <= PlanarAlgebra.MaxSimplifyNodes;
        var derivative = new CalculusDifferentiator().Differentiate(expression, variable, new DerivativeOptions(Simplify: small, MaxNodes: 20000)).Expression
            ?? throw new NullclineRefusal(NullclineCodes.Unsupported, $"the derivative in {variable} could not be formed");
        return PlanarAlgebra.SimplifyBounded(derivative);
    }

    internal static string ExactText(PlanarPoint point, string x, string y)
    {
        var rx = point.RationalCoordinate(0);
        var ry = point.RationalCoordinate(1);
        return rx is { } a && ry is { } b ? $"({Solving.PolynomialRealRoots.Describe(a)}, {Solving.PolynomialRealRoots.Describe(b)})" : PointText(point.X, point.Y);
    }

    internal static string PointText(double x, double y) => $"({ExplicitGraphs.Number(x)}, {ExplicitGraphs.Number(y)})";

    internal static double Distance(IReadOnlyList<(double X, double Y)> polyline, (double X, double Y) p)
    {
        if (polyline.Count == 1) return Math.Sqrt(Square(polyline[0].X - p.X) + Square(polyline[0].Y - p.Y));
        var best = double.PositiveInfinity;
        for (var i = 0; i + 1 < polyline.Count; i++)
        {
            var (a, b) = (polyline[i], polyline[i + 1]);
            var dx = b.X - a.X;
            var dy = b.Y - a.Y;
            var length = dx * dx + dy * dy;
            var t = length == 0 ? 0 : Math.Clamp(((p.X - a.X) * dx + (p.Y - a.Y) * dy) / length, 0, 1);
            best = Math.Min(best, Math.Sqrt(Square(a.X + t * dx - p.X) + Square(a.Y + t * dy - p.Y)));
        }
        return best;
    }

    private static bool Near(double ax, double ay, double bx, double by, double tolerance) => Math.Abs(ax - bx) <= tolerance && Math.Abs(ay - by) <= tolerance;

    private static double Square(double v) => v * v;
}
