using VoltaMathEngine.Calculus;
using VoltaMathEngine.DifferentialEquations.Nullclines;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Graphing;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.PolynomialOptimization;
using VoltaMathEngine.Substrate;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.CrossDimensional;

/// <summary>
/// The topology of a drawn curve or surface and how far it can be trusted. A plane curve is certified by Plantinga–Vegter subdivision in exact
/// rational interval arithmetic, with exact window-edge crossings and exact singular points (see CurveTopologyCertificate.cs), when every step is
/// decided; otherwise, and always for a surface, the topology is read from a numerical picture and labelled numerical. Two independent methods that disagree are reported as inconsistent, and every result carries a fingerprint.
/// </summary>
internal static partial class CrossDimensionalOperations
{
    internal const string CurveTopologyName = "plane-curve-topology";
    internal const string SurfaceTopologyName = "implicit-surface-topology";

    private static IEnumerable<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> TopologyCalls =>
    [
        (CurveTopologyName, "The topology of f(x, y) = 0 in a closed rectangle: vector(components, closed, open, b1, edge crossings, singular points), where b1 is the first Betti number (the number of independent loops), edge crossings is the number of points where the curve crosses the window's edge, and singular points is a vector of vector(x, y, branches) (branches = 0 for an isolated point) or none. Certified by Plantinga–Vegter subdivision in exact interval arithmetic with exactly isolated edge crossings and exactly solved singular points when every step is decided, and read from a numerical trace otherwise; a fingerprint of the evidence is attached: curvetopology(f, vector(x, y), vector(xlo, xhi), vector(ylo, yhi))", (e, _) => Guard(e, CurveTopologyName, "curvetopology", 4, 4, CurveTopologyCall)),
        (SurfaceTopologyName, "The components, Euler characteristic and genus of F(x, y, z) = 0 in a cube, read from a welded mesh at two resolutions and labelled numerical: surftopology(F, vector(x, y, z), vector(lo, hi))", (e, _) => Guard(e, SurfaceTopologyName, "surftopology", 3, 3, SurfaceTopologyCall)),
    ];

    /// <summary>
    /// One component of a plane curve: closed (it does not reach the window edge) or open (it ends on the window edge), drawn as one or more polylines
    /// that together cover it once. A component through a singular point needs several; an isolated point is a single one-point polyline.
    /// </summary>
    public sealed record CurveTopologyComponent(bool Closed, IReadOnlyList<IReadOnlyList<Graph3DPoint>> Paths)
    {
        /// <summary>All the component's polyline vertices in order, path after path.</summary>
        public IReadOnlyList<Graph3DPoint> Polyline => [.. Paths.SelectMany(static p => p)];
    }

    /// <summary>
    /// A real singular point of a plane curve with the number of branches (arcs) of the curve leaving it; 0 for an isolated real point. X and Y are
    /// exact when the point is known exactly, and a certified box centre otherwise.
    /// </summary>
    public sealed record CurveSingularPoint(ExpressionNode X, ExpressionNode Y, double ApproximateX, double ApproximateY, int Branches);

    /// <summary>
    /// The topology of a plane curve. <see cref="Method"/> is <c>plantinga-vegter</c> when certified and <c>trace</c> otherwise; <see cref="Status"/> is
    /// certified, numerical or inconsistent. <see cref="FirstBetti"/> is E − V + C of the curve graph and <see cref="EdgeCrossings"/> the number of
    /// crossings of the window edge; both are null when they were not certified. <see cref="Fingerprint"/> hashes the input, window, method and counts.
    /// </summary>
    public sealed record CurveTopology(IReadOnlyList<CurveTopologyComponent> Components, string Method, string Status, int Leaves, string Fingerprint, IReadOnlyList<string> Notes,
        int? FirstBetti, int? EdgeCrossings, IReadOnlyList<CurveSingularPoint> Singular)
    {
        public int Closed => Components.Count(static c => c.Closed);
        public int Open => Components.Count(static c => !c.Closed);
    }

    /// <summary>The topology of a meshed surface at the finer of two resolutions, with whether the two agreed.</summary>
    public sealed record SurfaceTopology(int Components, int EulerCharacteristic, int? Genus, bool ClosedInBox, bool ResolutionsAgree, string Fingerprint, IReadOnlyList<string> Notes)
    {
        /// <summary>The welded fine-grid mesh the topology is read from, for drawing; its components are the ones counted.</summary>
        public Graph3DMesh? Mesh { get; init; }
    }

    private static bool Adjacent(Square a, Square b)
    {
        Rational ax1 = a.X0 + a.Size, ay1 = a.Y0 + a.Size, bx1 = b.X0 + b.Size, by1 = b.Y0 + b.Size;
        var shareX = a.X0 < bx1 && b.X0 < ax1; var shareY = a.Y0 < by1 && b.Y0 < ay1;
        return (shareY && (ax1 == b.X0 || bx1 == a.X0)) || (shareX && (ay1 == b.Y0 || by1 == a.Y0));
    }

    private static (Rational, Rational, Rational, Rational) Key((Rational X, Rational Y) p, (Rational X, Rational Y) q)
        => p.X < q.X || (p.X == q.X && p.Y < q.Y) ? (p.X, p.Y, q.X, q.Y) : (q.X, q.Y, p.X, p.Y);

    /// <summary>The leaf's corners and every leaf corner lying strictly inside one of its edges, counter-clockwise from the lower-left corner.</summary>
    private static List<(Rational X, Rational Y)> Boundary(Square s, List<Square> leaves)
    {
        Rational x1 = s.X0 + s.Size, y1 = s.Y0 + s.Size;
        var extra = new HashSet<(Rational, Rational)>();
        foreach (var o in leaves)
        {
            if (o.Size >= s.Size || !Adjacent(s, o)) continue;
            foreach (var c in new[] { (o.X0, o.Y0), (o.X0 + o.Size, o.Y0), (o.X0, o.Y0 + o.Size), (o.X0 + o.Size, o.Y0 + o.Size) })
            {
                var onBottom = c.Item2 == s.Y0 && c.Item1 > s.X0 && c.Item1 < x1;
                var onTop = c.Item2 == y1 && c.Item1 > s.X0 && c.Item1 < x1;
                var onLeft = c.Item1 == s.X0 && c.Item2 > s.Y0 && c.Item2 < y1;
                var onRight = c.Item1 == x1 && c.Item2 > s.Y0 && c.Item2 < y1;
                if (onBottom || onTop || onLeft || onRight) extra.Add(c);
            }
        }
        var list = new List<(Rational X, Rational Y)>();
        list.Add((s.X0, s.Y0));
        list.AddRange(extra.Where(c => c.Item2 == s.Y0).OrderBy(static c => c.Item1));
        list.Add((x1, s.Y0));
        list.AddRange(extra.Where(c => c.Item1 == x1).OrderBy(static c => c.Item2));
        list.Add((x1, y1));
        list.AddRange(extra.Where(c => c.Item2 == y1).OrderByDescending(static c => c.Item1));
        list.Add((s.X0, y1));
        list.AddRange(extra.Where(c => c.Item1 == s.X0).OrderByDescending(static c => c.Item2));
        return list;
    }

    internal static CurveTopology CurveTopologyOf(ExpressionNode expression, string[] names, (Rational Lo, Rational Hi) xs, (Rational Lo, Rational Hi) ys)
    {
        var notes = new List<string>();
        var text = Show(expression);
        static string N(int n) => n.ToString(System.Globalization.CultureInfo.InvariantCulture);
        // Numerical reading by the curve tracer, always made, as the independent second method.
        TraceResult? traced = null;
        try { traced = CurveTracer.Trace(expression, names[0], names[1], new PlaneWindow(xs.Lo, xs.Hi, ys.Lo, ys.Hi)); }
        catch (NullclineRefusal stop) { notes.Add($"The curve tracer could not run: {stop.Message}."); }
        var tracedComponents = traced is null ? null : DistinctComponents(traced, xs, ys, notes);

        CertifiedCurve? certified = null;
        try { certified = CertifyCurve(expression, names, xs.Lo, xs.Hi, ys.Lo, ys.Hi); }
        catch (CurveUnresolved stop) { notes.Add($"Not certified: {stop.Message}."); }
        catch (NullclineRefusal stop) { notes.Add($"Not certified: an exact step stopped: {stop.Message}."); }
        if (certified is not null)
        {
            var components = certified.Components;
            notes.AddRange(certified.Notes);
            notes.Add($"Plantinga–Vegter subdivision in exact rational interval arithmetic: {certified.Leaves} leaf boxes, every one dropped because the enclosure of f excludes 0 or passing the gradient test. The {certified.EdgeCrossings} crossings of the window edge are isolated exactly and are all transversal, and they are the ends of the open arcs. The polylines are isotopic to the curve; their vertices are placed by bisection.");
            notes.Add($"First Betti number b1 = E − V + C of the certified curve graph = {certified.FirstBetti}.");
            var counts = new[] { N(components.Count), N(components.Count(static c => c.Closed)), N(certified.FirstBetti), N(certified.EdgeCrossings), string.Join(";", certified.Singular.Select(static p => $"{Show(p.X)},{Show(p.Y)},{p.Branches}")) };
            var resolved = traced is null || tracedComponents!.Count == components.Count ? components.Count : AtTraceResolution(components, xs, ys);
            if (traced is not null && tracedComponents!.Count != resolved)
            {
                notes.Insert(0, $"{CrossDimensionalCodes.Inconsistent}: the certified subdivision finds {components.Count} components but the numerical trace finds {tracedComponents.Count}; neither count is claimed.");
                return new(components, "plantinga-vegter", "inconsistent", certified.Leaves, Fingerprint(text, Window(xs, ys), "inconsistent", N(components.Count)), notes, certified.FirstBetti, certified.EdgeCrossings, certified.Singular);
            }
            if (traced is not null && resolved != components.Count)
                notes.Add($"The independent numerical trace finds {tracedComponents!.Count} components. It skips any seed within {G(TraceSeedSkip(xs, ys))} of a curve already traced, so it cannot separate curves that stay that close; merging the certified components that do gives {resolved}, so the trace agrees as far as it can resolve; the certified count of {components.Count} stands.");
            else if (traced is not null) notes.Add($"The independent numerical trace agrees: {tracedComponents!.Count} components.");
            return new(components, "plantinga-vegter", "certified", certified.Leaves, Fingerprint([text, Window(xs, ys), "plantinga-vegter", .. counts]), notes, certified.FirstBetti, certified.EdgeCrossings, certified.Singular);
        }
        if (traced is null) throw new CrossDimensionalRefusal(CrossDimensionalCodes.InvalidArgument, string.Join(" ", notes));
        var numerical = new List<CurveTopologyComponent>();
        foreach (var (isClosed, c) in tracedComponents!)
        {
            var members = traced.Curves.Where(t => t.Points.Any(p => p.X >= c.Box.X0 - 1e-9 && p.X <= c.Box.X1 + 1e-9 && p.Y >= c.Box.Y0 - 1e-9 && p.Y <= c.Box.Y1 + 1e-9)).FirstOrDefault();
            IReadOnlyList<Graph3DPoint> polyline = members is null ? [new(c.Representative.X, c.Representative.Y, 0)] : [.. members.Points.Select(static p => new Graph3DPoint(p.X, p.Y, 0))];
            numerical.Add(new(isClosed, [polyline]));
        }
        var singular = traced.Singular.Select(static p => new CurveSingularPoint(Num(p.X), Num(p.Y), p.X, p.Y, p.Branches)).ToList();
        notes.AddRange(traced.Notes);
        notes.AddRange(traced.Singular.Select(static s => s.Description));
        notes.Add("The topology is read from the numerical trace: components joined at exactly located singular points, but not certified. The first Betti number and the edge crossing count are not determined; the branch counts at singular points are numerical.");
        return new(numerical, "trace", "numerical", 0, Fingerprint(text, Window(xs, ys), "trace", N(numerical.Count)), notes, null, null, singular);
    }

    /// <summary>
    /// The tracer's components with duplicates removed: the tracer can follow the same closed curve from two seeds, so a component whose bounding box and
    /// every traced point lie within a hundred-and-fiftieth of the window of an earlier one is the same component.
    /// </summary>
    private static List<(bool Closed, CurveComponent Component)> DistinctComponents(TraceResult traced, (Rational Lo, Rational Hi) xs, (Rational Lo, Rational Hi) ys, List<string> notes)
    {
        var tolerance = TraceTolerance(xs, ys);
        // The traced curves of a component: those whose every point lies in its bounding box and which pass through its representative point.
        IReadOnlyList<(double X, double Y)> PointsOf(CurveComponent c)
            => traced.Curves.Where(t => t.Points.All(p => p.X >= c.Box.X0 - 1e-9 && p.X <= c.Box.X1 + 1e-9 && p.Y >= c.Box.Y0 - 1e-9 && p.Y <= c.Box.Y1 + 1e-9))
                   .FirstOrDefault(t => t.Points.Contains(c.Representative))?.Points ?? [c.Representative];
        var kept = new List<(bool Closed, CurveComponent Component)>();
        var duplicates = 0;
        foreach (var c in traced.Components)
        {
            var closed = c.Kind == "closed curve" || c.Kind == "isolated point";
            var points = PointsOf(c);
            var same = kept.Any(k => k.Closed == closed
                && Math.Abs(k.Component.Box.X0 - c.Box.X0) < tolerance && Math.Abs(k.Component.Box.X1 - c.Box.X1) < tolerance
                && Math.Abs(k.Component.Box.Y0 - c.Box.Y0) < tolerance && Math.Abs(k.Component.Box.Y1 - c.Box.Y1) < tolerance
                && points.All(p => Distance(p, PointsOf(k.Component)) < tolerance));
            if (same) { duplicates++; continue; }
            kept.Add((closed, c));
        }
        if (duplicates > 0) notes.Add($"The numerical trace followed {duplicates} component(s) twice from different seeds; each is counted once.");
        return kept;
    }

    // Distance from p to the polyline through the curve's points (to its segments, not only its vertices, since the vertices can be sparse).
    private static double Distance((double X, double Y) p, IReadOnlyList<(double X, double Y)> curve)
    {
        var best = Math.Sqrt((p.X - curve[0].X) * (p.X - curve[0].X) + (p.Y - curve[0].Y) * (p.Y - curve[0].Y));
        for (var i = 0; i + 1 < curve.Count; i++)
        {
            double ax = curve[i].X, ay = curve[i].Y, dx = curve[i + 1].X - ax, dy = curve[i + 1].Y - ay;
            var length = dx * dx + dy * dy;
            var t = length > 0 ? Math.Clamp(((p.X - ax) * dx + (p.Y - ay) * dy) / length, 0, 1) : 0;
            double ex = ax + t * dx - p.X, ey = ay + t * dy - p.Y;
            best = Math.Min(best, Math.Sqrt(ex * ex + ey * ey));
        }
        return best;
    }

    /// <summary>The distance below which the trace counts two components as one: a hundred-and-fiftieth of the window.</summary>
    private static double TraceTolerance((Rational Lo, Rational Hi) xs, (Rational Lo, Rational Hi) ys) => Math.Max((xs.Hi - xs.Lo).ToDouble(), (ys.Hi - ys.Lo).ToDouble()) / 150;

    /// <summary>
    /// The distance below which the curve tracer cannot start a second curve: it skips any seed closer than this to a curve it has already traced
    /// (a thousandth of the window's larger side, its coarsest skip distance).
    /// </summary>
    private static double TraceSeedSkip((Rational Lo, Rational Hi) xs, (Rational Lo, Rational Hi) ys) => Math.Max((xs.Hi - xs.Lo).ToDouble(), (ys.Hi - ys.Lo).ToDouble()) / 1000;

    /// <summary>
    /// The number of certified components once those the tracer cannot tell apart are merged: components of the same kind each lying everywhere
    /// within the tracer's seed-skip distance of the other (every vertex of each within that distance of the other's polyline), since every seed on
    /// the second is then skipped.
    /// </summary>
    private static int AtTraceResolution(List<CurveTopologyComponent> components, (Rational Lo, Rational Hi) xs, (Rational Lo, Rational Hi) ys)
    {
        var tolerance = TraceSeedSkip(xs, ys);
        var points = components.Select(static c => (IReadOnlyList<(double X, double Y)>)[.. c.Polyline.Select(static p => (p.X, p.Y))]).ToList();
        (double X0, double Y0, double X1, double Y1) Box(int i) => (points[i].Min(static p => p.X), points[i].Min(static p => p.Y), points[i].Max(static p => p.X), points[i].Max(static p => p.Y));
        bool Same(int i, int j)
        {
            if (components[i].Closed != components[j].Closed) return false;
            var (a, b) = (Box(i), Box(j));
            if (Math.Abs(a.X0 - b.X0) >= tolerance || Math.Abs(a.X1 - b.X1) >= tolerance || Math.Abs(a.Y0 - b.Y0) >= tolerance || Math.Abs(a.Y1 - b.Y1) >= tolerance) return false;
            return points[i].All(p => Distance(p, points[j]) < tolerance) && points[j].All(p => Distance(p, points[i]) < tolerance);
        }
        var kept = new List<int>();
        foreach (var i in Enumerable.Range(0, components.Count))
            if (!kept.Any(k => Same(k, i))) kept.Add(i);
        return kept.Count;
    }

    private static string Window((Rational Lo, Rational Hi) xs, (Rational Lo, Rational Hi) ys) => $"[{xs.Lo},{xs.Hi}]x[{ys.Lo},{ys.Hi}]";

    private static SymbolicResult CurveTopologyCall(FunctionExpression call)
    {
        var names = Variables(call.Arguments[1], 2);
        var xs = ExactRange(call.Arguments[2], "x range"); var ys = ExactRange(call.Arguments[3], "y range");
        var topology = CurveTopologyOf(call.Arguments[0], names, xs, ys);
        var notes = new List<string?>(topology.Notes) { $"Evidence fingerprint {topology.Fingerprint} ({topology.Method})." };
        if (topology.Status == "inconsistent") return Report(CurveTopologyName, Ex.Sym("inconsistent"), ApproximationStatus.Unverified, notes);
        static ExpressionNode Count(int? n) => n is { } v ? Ex.Rat(new Rational(v, 1)) : Ex.Sym("undetermined");
        var singular = topology.Singular.Count == 0 ? None : Vector(topology.Singular.Select(static p => Vector([p.X, p.Y, Count(p.Branches)])));
        var answer = Vector([Count(topology.Components.Count), Count(topology.Closed), Count(topology.Open), Count(topology.FirstBetti), Count(topology.EdgeCrossings), singular]);
        return Report(CurveTopologyName, answer, topology.Status == "certified" ? ApproximationStatus.Certified : ApproximationStatus.Numerical, notes);
    }

    // ---- surfaces -----------------------------------------------------------------------------------------------------------------------------------

    internal static SurfaceTopology SurfaceTopologyOf(ExpressionNode expression, string[] names, (Rational Lo, Rational Hi) range)
    {
        if (!VoltaMathEngine.Calculus.DoubleFunction.TryCompileN(expression, names, out var compiled))
            throw new CrossDimensionalRefusal(CrossDimensionalCodes.InvalidArgument, $"{Show(expression)} cannot be evaluated in floating point.");
        double lo = range.Lo.ToDouble(), hi = range.Hi.ToDouble();
        // Shift the grid off rational points so that symmetric surfaces do not pass exactly through grid corners.
        var pad = (hi - lo) * 0.00731;
        var coarse = ImplicitMesher.Build((x, y, z) => compiled([x, y, z]), (lo - pad, hi + pad * 0.7), (lo - pad * 0.9, hi + pad * 0.8), (lo - pad * 1.1, hi + pad * 0.6), 32);
        var fine = ImplicitMesher.Build((x, y, z) => compiled([x, y, z]), (lo - pad, hi + pad * 0.7), (lo - pad * 0.9, hi + pad * 0.8), (lo - pad * 1.1, hi + pad * 0.6), 64);
        var closedInBox = fine.BoundaryEdges == 0 && fine.NonManifoldEdges == 0;
        int? genus = closedInBox && (2 * fine.Components - fine.EulerCharacteristic) % 2 == 0 ? (2 * fine.Components - fine.EulerCharacteristic) / 2 : null;
        var agree = coarse.Components == fine.Components && coarse.EulerCharacteristic == fine.EulerCharacteristic && coarse.BoundaryEdges == 0 == (fine.BoundaryEdges == 0);
        var notes = new List<string>
        {
            $"{CrossDimensionalCodes.MissingSurfaceTopology}: no certified three-dimensional subdivision is registered, so the topology is read from welded marching-tetrahedra meshes and is numerical.",
            $"On a 32³ grid: {coarse.Components} components, V − E + F = {coarse.EulerCharacteristic}; on a 64³ grid: {fine.Components} components, V − E + F = {fine.EulerCharacteristic} ({fine.Vertices} vertices, {fine.Edges} edges, {fine.Faces} triangles).",
        };
        if (!closedInBox) notes.Add(fine.BoundaryEdges > 0 ? $"The surface reaches the edge of the cube ({fine.BoundaryEdges} boundary edges), so it is cut open there and no genus is given." : $"The mesh has {fine.NonManifoldEdges} edges shared by more than two triangles, so it is not a surface there.");
        if (genus is { } g) notes.Add($"Each closed surface in space is orientable, so the total genus is (2·components − χ) ÷ 2 = {g}.");
        if (!agree) notes.Insert(0, $"{CrossDimensionalCodes.UnreliableSampling}: the two resolutions disagree, so a feature is near the grid scale; the finer reading is shown but not trusted.");
        return new(fine.Components, fine.EulerCharacteristic, genus, closedInBox, agree, Fingerprint(Show(expression), $"[{range.Lo},{range.Hi}]^3", "mesh", fine.Components.ToString(System.Globalization.CultureInfo.InvariantCulture), fine.EulerCharacteristic.ToString(System.Globalization.CultureInfo.InvariantCulture)), notes) { Mesh = fine.Mesh };
    }

    private static SymbolicResult SurfaceTopologyCall(FunctionExpression call)
    {
        var names = Variables(call.Arguments[1], 3);
        var range = ExactRange(call.Arguments[2], "cube range");
        var t = SurfaceTopologyOf(call.Arguments[0], names, range);
        var answer = Vector([Ex.Rat(new Rational(t.Components, 1)), Ex.Rat(new Rational(t.EulerCharacteristic, 1)), t.Genus is { } g ? Ex.Rat(new Rational(g, 1)) : Ex.Sym("open")]);
        return Report(SurfaceTopologyName, answer, t.ResolutionsAgree ? ApproximationStatus.Numerical : ApproximationStatus.Unverified, [.. t.Notes, $"Evidence fingerprint {t.Fingerprint} (mesh)."]);
    }
}
