using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Variations;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Graphing;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.PolynomialOptimization;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.CrossDimensional;

/// <summary>
/// Singular points and curves of an implicit surface F(x, y, z) = 0, and the intersection curve of two implicit surfaces with the points where it is
/// not smooth. Points come from exact Gröbner solving; each is typed by the inertia of a quadratic form (the Hessian of F, or the Hessian of G − μF on
/// the common tangent plane), exactly at a rational point. Traced branches and meshes are numerical and say so.
/// </summary>
internal static partial class CrossDimensionalOperations
{
    internal const string SingularLocusName = "implicit-surface-singularities";
    internal const string IntersectionName = "implicit-surface-intersection";

    private static IEnumerable<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> SurfaceCalls =>
    [
        (SingularLocusName, "The singular points or singular curve of F(x, y, z) = 0, each typed as a cone point, an isolated real point, a pinch point, or a curve where sheets cross: singlocus(F, vector(x, y, z)) or with vector(lo, hi) as a third argument for the curve's sample range", (e, _) => Guard(e, SingularLocusName, "singlocus", 2, 3, SingularLocusCall)),
        (IntersectionName, "Where two implicit surfaces F = 0 and G = 0 meet: the points where the intersection curve is not smooth (the surfaces are tangent), each typed as a crossing of two branches or an isolated point, and the curve traced in a box: surfint(F, G, vector(x, y, z)) or with vector(lo, hi) as a fourth argument", (e, _) => Guard(e, IntersectionName, "surfint", 3, 4, Intersection)),
    ];

    /// <summary>One typed point of a singular locus or an intersection, with how it was decided.</summary>
    public sealed record GeometryPoint(Graph3DPoint Position, string Kind, string Status, string Detail);

    /// <summary>
    /// The singular locus of an implicit surface. <see cref="Dimension"/> is −1 when there are no singular points, 0 for isolated points and 1 for a
    /// singular curve, whose pinch points are in <see cref="Points"/> and whose sampled transverse types are in <see cref="Samples"/>.
    /// </summary>
    public sealed record SingularLocus(int Dimension, IReadOnlyList<GeometryPoint> Points, IReadOnlyList<GeometryPoint> Samples, int NonRealPoints, string? Unresolved, IReadOnlyList<string> Notes);

    /// <summary>The intersection of two implicit surfaces: its non-smooth points and the traced curve as polyline segments.</summary>
    public sealed record SurfaceIntersection(IReadOnlyList<GeometryPoint> Points, Graph3DPolyline Branches, string? Unresolved, IReadOnlyList<string> Notes)
    {
        /// <summary>True when the surfaces have no common point, real or complex.</summary>
        public bool Empty { get; init; }

        /// <summary>One entry per traced branch, in the order of the segments of <see cref="Branches"/>.</summary>
        public IReadOnlyList<IntersectionBranch> BranchInfo { get; init; } = [];
    }

    /// <summary>
    /// One connected branch of a traced intersection curve, as an ordered polyline. Closed: its ends meet. Otherwise each end is counted where it
    /// stops: at the face of the box (the curve leaves the window), inside the box (the trace is incomplete there), or where more than two pieces meet.
    /// </summary>
    public sealed record IntersectionBranch(bool Closed, int EndsAtWindow, int EndsInside, int EndsAtSplit, IReadOnlyList<Graph3DPoint> Points);

    // ---- shared pieces --------------------------------------------------------------------------------------------------------------------------------

    private static Rational[,] PolyHessian(ExactPolynomial p, Rational[] point)
    {
        var n = p.Variables;
        var h = new Rational[n, n];
        for (var i = 0; i < n; i++)
        {
            var pi = p.Derivative(i);
            for (var j = i; j < n; j++) h[i, j] = h[j, i] = pi.Derivative(j).Evaluate(point);
        }
        return h;
    }

    private static double[,] PolyHessian(ExactPolynomial p, double[] point)
    {
        var n = p.Variables;
        var h = new double[n, n];
        for (var i = 0; i < n; i++)
        {
            var pi = p.Derivative(i);
            for (var j = i; j < n; j++) h[i, j] = h[j, i] = pi.Derivative(j).Evaluate(point);
        }
        return h;
    }

    private static (int Positive, int Negative, int Zero) NumericInertia(double[,] m)
    {
        var values = SymmetricEigenvalues(m);
        var scale = Math.Max(1, values.Max(Math.Abs));
        return (values.Count(v => v > 1e-9 * scale), values.Count(v => v < -1e-9 * scale), values.Count(v => Math.Abs(v) <= 1e-9 * scale));
    }

    private static Graph3DPoint P3(double[] p) => new(p[0], p[1], p[2]);

    /// <summary>Fixes variable <paramref name="index"/> at <paramref name="value"/>, giving a polynomial in the remaining variables.</summary>
    private static ExactPolynomial Fix(ExactPolynomial p, string[] names, int index, Rational value)
        => ExactPolynomial.FromExpression(VariationalAlgebra.Substitute(p.ToExpression(names), [names[index]], [Ex.Rat(value)]), [.. names.Where((_, i) => i != index)]);

    // ---- singular locus -------------------------------------------------------------------------------------------------------------------------------

    internal static SingularLocus SingularLocusOf(ExpressionNode expression, string[] names, (Rational Lo, Rational Hi) range, int steps = 8)
    {
        var f = Poly(expression, names, "surface");
        if (f.Degree < 1) throw new CrossDimensionalRefusal(CrossDimensionalCodes.InvalidArgument, "F is constant, so F = 0 is empty or all of space.");
        var gradient = Enumerable.Range(0, 3).Select(f.Derivative).ToArray();
        var solve = Solve([f, .. gradient], 3);
        var notes = new List<string> { SolveNote(solve) };
        if (solve.Empty) return new(-1, [], [], 0, null, ["F and its gradient have no common zero, real or complex, so the surface is smooth everywhere.", .. notes]);
        if (solve.Dimension >= 2)
            return new(solve.Dimension, [], [], 0, $"{CrossDimensionalCodes.Unresolved}: F and its gradient vanish together on a surface, so F has a repeated factor; replace F by its square-free part.", notes);
        if (solve.ZeroDimensional)
        {
            var points = solve.Real.Select(p => TypeIsolated(f, p)).ToList();
            if (points.Count == 0) notes.Insert(0, "Every singular point is nonreal, so the real surface is smooth.");
            return new(0, points, [], solve.NonReal, null, notes);
        }
        // A singular curve. Pinch points: where the Hessian also drops to rank ≤ 1 (every 2×2 minor vanishes).
        var hessian = new ExactPolynomial[3, 3];
        for (var i = 0; i < 3; i++) for (var j = 0; j < 3; j++) hessian[i, j] = gradient[i].Derivative(j);
        var minors = new List<ExactPolynomial>();
        foreach (var (r1, r2) in new[] { (0, 1), (0, 2), (1, 2) })
            foreach (var (c1, c2) in new[] { (0, 1), (0, 2), (1, 2) })
                minors.Add(hessian[r1, c1].Multiply(hessian[r2, c2]).Subtract(hessian[r1, c2].Multiply(hessian[r2, c1])));
        var pinch = Solve([f, .. gradient, .. minors], 3);
        var pinchPoints = new List<GeometryPoint>();
        if (pinch.ZeroDimensional)
            pinchPoints.AddRange(pinch.Real.Select(p => new GeometryPoint(P3(p.Approx), "pinch", p.AllExact ? "exact" : "certified",
                $"{p.Text}: the Hessian has rank at most 1 here, where the sheets through the singular curve fold into each other.")));
        else if (!pinch.Empty) notes.Add($"{CrossDimensionalCodes.Unresolved}: the Hessian has rank at most 1 along a whole curve, so the transverse type is degenerate there.");
        notes.Add(pinch.Empty ? "The Hessian has rank 2 at every singular point, so there are no pinch points." : $"Pinch points (Hessian rank ≤ 1): {SolveNote(pinch)}");
        // Transverse type along the curve: the tangent lies in the kernel of the Hessian, so the two nonzero eigenvalues give the type across it.
        var free = solve.IndependentSet.Count > 0 ? solve.IndependentSet[0] : 2;
        var samples = new List<GeometryPoint>();
        var rest = names.Where((_, i) => i != free).ToArray();
        steps = Math.Max(1, steps);
        for (var k = 0; k <= steps; k++)
        {
            var t = range.Lo + (range.Hi - range.Lo) * new Rational(k, steps);
            var fixedSystem = gradient.Prepend(f).Select(p => Fix(p, names, free, t)).ToList();
            var slice = Solve(fixedSystem, 2);
            if (!slice.ZeroDimensional) continue;
            foreach (var p in slice.Real)
            {
                var full = new double[3]; var exact = new Rational?[3];
                for (int i = 0, r = 0; i < 3; i++)
                {
                    if (i == free) { full[i] = t.ToDouble(); exact[i] = t; continue; }
                    full[i] = p.Approx[r]; exact[i] = p.Exact[r]; r++;
                }
                var isExact = exact.All(static e => e is not null);
                var inertia = isExact ? Inertia(PolyHessian(f, [.. exact.Select(static e => e!.Value)])) : NumericInertia(PolyHessian(f, full));
                var (kind, detail) = inertia switch
                {
                    { Zero: 1, Positive: 1, Negative: 1 } => ("crossing", "two smooth sheets cross transversally along the curve here"),
                    { Zero: 1 } => ("isolatedbranch", $"{CrossDimensionalCodes.MeshUnreliable}: the transverse form is definite, so the real surface near here is the curve alone, a one-dimensional piece no triangle mesh can show"),
                    _ => ("degenerate", "the Hessian has rank ≤ 1 here, a pinch point or a higher-order contact"),
                };
                samples.Add(new(P3(full), kind, isExact ? "exact" : "numerical", $"({string.Join(", ", full.Select(G))}): {detail}."));
            }
        }
        notes.Insert(0, $"The singular set is a curve; it is sampled at {names[free]} = {range.Lo} … {range.Hi} in 9 steps, and at each sample the type across the curve comes from the Hessian's two nonzero eigenvalues (the curve's tangent spans the kernel).");
        return new(1, pinchPoints, samples, 0, null, notes);
    }

    private static GeometryPoint TypeIsolated(ExactPolynomial f, RealSolution p)
    {
        var inertia = p.ExactPoint is { } exact ? Inertia(PolyHessian(f, exact)) : NumericInertia(PolyHessian(f, p.Approx));
        var status = p.ExactPoint is not null ? "exact" : "numerical";
        var (kind, detail) = inertia switch
        {
            { Zero: 0, Positive: > 0, Negative: > 0 } => ("cone", "an ordinary double point: the Hessian is nondegenerate and indefinite, so the surface is a double cone there"),
            { Zero: 0 } => ("isolated", $"an isolated real point: the Hessian is definite, so the surface is this single point near here; {CrossDimensionalCodes.MeshUnreliable}: a mesh cannot show it"),
            _ => ("degenerate", $"a degenerate singular point (Hessian rank {3 - inertia.Zero}), so higher-order terms decide the local shape"),
        };
        return new(P3(p.Approx), kind, status, $"{p.Text}: {detail}.");
    }

    private static ExpressionNode PointNode(Graph3DPoint p) => Vector([Num(Round12(p.X)), Num(Round12(p.Y)), Num(Round12(p.Z))]);

    private static SymbolicResult SingularLocusCall(FunctionExpression call)
    {
        var names = Variables(call.Arguments[1], 3);
        var range = call.Arguments.Length == 3 ? ExactRange(call.Arguments[2], "sample range") : (new Rational(-2, 1), new Rational(2, 1));
        var locus = SingularLocusOf(call.Arguments[0], names, range);
        var notes = new List<string?>();
        if (locus.Unresolved is { } u) return Report(SingularLocusName, Ex.Sym("unresolved"), ApproximationStatus.Unverified, [u, .. locus.Notes]);
        if (locus.Dimension < 0 || (locus.Dimension == 0 && locus.Points.Count == 0))
            return Report(SingularLocusName, None, ApproximationStatus.Exact, locus.Notes);
        notes.AddRange(locus.Points.Select(static p => p.Detail));
        notes.AddRange(locus.Samples.Select(static p => p.Detail));
        notes.AddRange(locus.Notes);
        var statuses = locus.Points.Concat(locus.Samples).Select(static p => p.Status switch { "exact" => ApproximationStatus.Exact, "certified" => ApproximationStatus.Certified, _ => ApproximationStatus.Numerical });
        ExpressionNode Rows(IEnumerable<GeometryPoint> points) => Vector(points.Select(p => Vector([PointNode(p.Position), Ex.Sym(p.Kind)])));
        var answer = locus.Dimension == 0 ? Rows(locus.Points) : Vector([Ex.Sym("curve"), Rows(locus.Points), Rows(locus.Samples)]);
        return Report(SingularLocusName, answer, ApproximationStatuses.Weakest(statuses), notes);
    }

    // ---- intersection of two surfaces -----------------------------------------------------------------------------------------------------------------

    internal static SurfaceIntersection IntersectionOf(ExpressionNode fe, ExpressionNode ge, string[] names, (Rational Lo, Rational Hi) box, int cells)
    {
        var f = Poly(fe, names, "first surface");
        var g = Poly(ge, names, "second surface");
        var df = Enumerable.Range(0, 3).Select(f.Derivative).ToArray();
        var dg = Enumerable.Range(0, 3).Select(g.Derivative).ToArray();
        var cross = new[] { df[1].Multiply(dg[2]).Subtract(df[2].Multiply(dg[1])), df[2].Multiply(dg[0]).Subtract(df[0].Multiply(dg[2])), df[0].Multiply(dg[1]).Subtract(df[1].Multiply(dg[0])) };
        var notes = new List<string>
        {
            $"Where the curve is smooth its tangent is ∇F × ∇G = ({string.Join(", ", cross.Select(c => Show(c.ToExpression(names))))}).",
        };
        var common = Solve([f, g], 3);
        if (common.Empty) return new([], new([], [], 0), null, ["The surfaces do not meet, even over the complex numbers.", .. notes]) { Empty = true };
        if (common.Dimension >= 2)
            return new([], new([], [], 0), $"{CrossDimensionalCodes.Unresolved}: F and G share a factor, so the surfaces have a common sheet rather than a curve of intersection.", notes);
        var singular = Solve([f, g, .. cross], 3);
        notes.Add(singular.Empty ? "∇F and ∇G are never parallel on the intersection, so the curve is smooth everywhere." : $"Points where ∇F ∥ ∇G: {SolveNote(singular)}");
        string? unresolved = null;
        var points = new List<GeometryPoint>();
        if (singular.ZeroDimensional) points.AddRange(singular.Real.Select(p => TypeContact(f, g, p)));
        else if (!singular.Empty && common.Dimension == 1) unresolved = $"{CrossDimensionalCodes.Unresolved}: the surfaces are tangent along a whole curve, so every point of it is a non-smooth point of the intersection.";
        if (common.ZeroDimensional) notes.Insert(0, "The surfaces meet in isolated points only, so there is no curve to trace.");
        IReadOnlyList<IntersectionBranch> branchInfo = [];
        var branches = common.ZeroDimensional ? new Graph3DPolyline([], [], 0) : TraceIntersection(f, g, box, cells, notes, out branchInfo);
        return new(points, branches, unresolved, notes) { BranchInfo = branchInfo };
    }

    /// <summary>
    /// The type of a point where F = G = 0 and ∇F ∥ ∇G: with μ = (∇G·∇F)/|∇F|², the intersection is locally the zero set of G − μF on the surface F = 0,
    /// whose quadratic part is the Hessian of G − μF restricted to the common tangent plane. Indefinite: two branches cross; definite: an isolated point.
    /// </summary>
    private static GeometryPoint TypeContact(ExactPolynomial f, ExactPolynomial g, RealSolution p)
    {
        if (p.ExactPoint is { } x)
        {
            var nf = Enumerable.Range(0, 3).Select(i => f.Derivative(i).Evaluate(x)).ToArray();
            var ng = Enumerable.Range(0, 3).Select(i => g.Derivative(i).Evaluate(x)).ToArray();
            var (n, other, swap) = Dot(nf, nf) != Rational.Zero ? (nf, ng, false) : (ng, nf, true);
            if (Dot(n, n) == Rational.Zero)
                return new(P3(p.Approx), "singular", "exact", $"{p.Text}: both surfaces are singular here, so the contact is not typed from tangent planes.");
            var mu = Dot(other, n) / Dot(n, n);
            var hf = PolyHessian(swap ? g : f, x); var hg = PolyHessian(swap ? f : g, x);
            var m = new Rational[3, 3];
            for (var i = 0; i < 3; i++) for (var j = 0; j < 3; j++) m[i, j] = hg[i, j] - mu * hf[i, j];
            var (t1, t2) = TangentBasis(n);
            var q = new Rational[2, 2];
            var basis = new[] { t1, t2 };
            for (var a = 0; a < 2; a++) for (var b = 0; b < 2; b++) q[a, b] = Quadratic(m, basis[a], basis[b]);
            var inertia = Inertia(q);
            return ContactPoint(P3(p.Approx), inertia, "exact", p.Text);
        }
        var xd = p.Approx;
        var nfd = Enumerable.Range(0, 3).Select(i => f.Derivative(i).Evaluate(xd)).ToArray();
        var ngd = Enumerable.Range(0, 3).Select(i => g.Derivative(i).Evaluate(xd)).ToArray();
        var nn = nfd.Sum(v => v * v);
        if (nn < 1e-24) return new(P3(xd), "singular", "numerical", $"{p.Text}: the first surface is singular here.");
        var mud = nfd.Zip(ngd, (a, b) => a * b).Sum() / nn;
        var hfd = PolyHessian(f, xd); var hgd = PolyHessian(g, xd);
        var md = new double[3, 3];
        for (var i = 0; i < 3; i++) for (var j = 0; j < 3; j++) md[i, j] = hgd[i, j] - mud * hfd[i, j];
        var axis = Enumerable.Range(0, 3).MinBy(i => Math.Abs(nfd[i]));
        var e = new double[3]; e[axis] = 1;
        double[] C(double[] a, double[] b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
        var b1 = C(nfd, e); var b2 = C(nfd, b1);
        double QD(double[] a, double[] b) { var s = 0.0; for (var i = 0; i < 3; i++) for (var j = 0; j < 3; j++) s += a[i] * md[i, j] * b[j]; return s; }
        return ContactPoint(P3(xd), NumericInertia(new[,] { { QD(b1, b1), QD(b1, b2) }, { QD(b2, b1), QD(b2, b2) } }), "numerical", p.Text);
    }

    private static GeometryPoint ContactPoint(Graph3DPoint position, (int Positive, int Negative, int Zero) inertia, string status, string text)
    {
        var (kind, detail) = inertia switch
        {
            { Zero: 0, Positive: 1, Negative: 1 } => ("crossing", "the surfaces are tangent here and two branches of the intersection cross"),
            { Zero: 0 } => ("isolated", "the surfaces touch only at this point nearby, so it is an isolated point of the intersection"),
            _ => ("degenerate", "the surfaces are tangent to higher order here, so the local picture needs higher-order terms"),
        };
        return new(position, kind, status, $"{text}: {detail}.");
    }

    private static Rational Dot(Rational[] a, Rational[] b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];

    private static Rational[] CrossR(Rational[] a, Rational[] b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];

    /// <summary>Two exact vectors spanning the plane orthogonal to n: n × e for the axis e least aligned with n, then n × that.</summary>
    internal static (Rational[] T1, Rational[] T2) TangentBasis(Rational[] n)
    {
        var axis = Enumerable.Range(0, 3).MinBy(i => Abs(n[i]));
        var e = new Rational[3]; for (var i = 0; i < 3; i++) e[i] = i == axis ? Rational.One : Rational.Zero;
        var t1 = CrossR(n, e);
        return (t1, CrossR(n, t1));
    }

    private static Rational Abs(Rational r) => r < Rational.Zero ? -r : r;

    private static Rational Quadratic(Rational[,] m, Rational[] a, Rational[] b)
    {
        var s = Rational.Zero;
        for (var i = 0; i < 3; i++) for (var j = 0; j < 3; j++) s += a[i] * m[i, j] * b[j];
        return s;
    }

    /// <summary>
    /// The intersection curve traced numerically: the marching-tetrahedra mesh of F = 0 is cut where G changes sign along each triangle edge, and
    /// every cut point is pulled onto F = G = 0 by Gauss–Newton steps with the 2 × 3 Jacobian. A cut point belongs to a mesh edge, and the triangles
    /// on either side of that edge share it, so the pieces are joined by edge identity (never by comparing coordinates) into branches: a branch
    /// whose ends meet is a closed loop; an end on a mesh edge with one triangle at the face of the box is an open arc leaving the window, and any
    /// other end means the mesh stopped inside the box (the branch is incomplete); a cut point where more than two pieces meet splits the branches.
    /// </summary>
    private static Graph3DPolyline TraceIntersection(ExactPolynomial f, ExactPolynomial g, (Rational Lo, Rational Hi) box, int cells, List<string> notes, out IReadOnlyList<IntersectionBranch> branches)
    {
        double lo = box.Lo.ToDouble(), hi = box.Hi.ToDouble();
        var mesh = ImplicitMesher.Build((x, y, z) => f.Evaluate([x, y, z]), (lo, hi), (lo, hi), (lo, hi), cells);
        var vertices = mesh.Mesh.Vertices.Select(static v => new[] { v.Position.X, v.Position.Y, v.Position.Z }).ToArray();
        var gv = vertices.Select(v => g.Evaluate(v)).ToArray();
        // Each mesh edge is cut once, so the triangles on both sides of it get the very same projected point.
        var cutIndex = new Dictionary<(int, int), int>();
        var cutPoints = new List<double[]>();
        var cutEdges = new List<(int, int)>();
        int Cut(int a, int b)
        {
            var key = a < b ? (a, b) : (b, a);
            if (cutIndex.TryGetValue(key, out var index)) return index;
            var t = gv[key.Item1] / (gv[key.Item1] - gv[key.Item2]);
            var p = new double[3]; for (var i = 0; i < 3; i++) p[i] = vertices[key.Item1][i] + (vertices[key.Item2][i] - vertices[key.Item1][i]) * t;
            cutPoints.Add(Project(f, g, p));
            cutEdges.Add(key);
            return cutIndex[key] = cutPoints.Count - 1;
        }
        var edgeTriangles = new Dictionary<(int, int), int>();
        foreach (var (a, b, c) in mesh.Mesh.Triangles)
            foreach (var (p, q) in new[] { (a, b), (b, c), (c, a) })
            {
                var key = p < q ? (p, q) : (q, p);
                edgeTriangles[key] = edgeTriangles.GetValueOrDefault(key) + 1;
            }
        var links = new List<(int A, int B)>();
        foreach (var (a, b, c) in mesh.Mesh.Triangles)
        {
            var cuts = new List<int>();
            foreach (var (p, q) in new[] { (a, b), (b, c), (c, a) })
                if ((gv[p] >= 0) != (gv[q] >= 0)) cuts.Add(Cut(p, q));
            if (cuts.Count == 2 && cuts[0] != cuts[1]) links.Add((cuts[0], cuts[1]));
        }
        var worst = 0.0;
        foreach (var point in cutPoints) worst = Math.Max(worst, Math.Max(Math.Abs(f.Evaluate(point)), Math.Abs(g.Evaluate(point))));
        var adjacency = new List<int>[cutPoints.Count];
        for (var i = 0; i < adjacency.Length; i++) adjacency[i] = [];
        for (var k = 0; k < links.Count; k++) { adjacency[links[k].A].Add(k); adjacency[links[k].B].Add(k); }
        var used = new bool[links.Count];
        var spacing = (hi - lo) / cells;
        bool OnBoxFace(double[] p) => p.Any(c => c - lo <= 1.5 * spacing || hi - c <= 1.5 * spacing);
        var found = new List<IntersectionBranch>();
        var segments = new List<IReadOnlyList<Graph3DMeshVertex>>();
        // Walk from every end (a cut point not joined to exactly two pieces) first, so an open arc starts at an end; what is left is closed loops.
        var starts = Enumerable.Range(0, cutPoints.Count).Where(i => adjacency[i].Count != 2).Concat(Enumerable.Range(0, cutPoints.Count)).ToList();
        foreach (var start in starts)
        {
            foreach (var first in adjacency[start])
            {
                if (used[first]) continue;
                var path = new List<int> { start };
                var node = start; var link = first;
                while (true)
                {
                    used[link] = true;
                    node = links[link].A == node ? links[link].B : links[link].A;
                    path.Add(node);
                    if (node == start || adjacency[node].Count != 2) break;
                    var next = adjacency[node][0] == link ? adjacency[node][1] : adjacency[node][0];
                    if (used[next]) break;
                    link = next;
                }
                var closed = path.Count > 2 && path[0] == path[^1] && adjacency[start].Count == 2;
                int[] ends = closed ? [] : [path[0], path[^1]];
                var splits = ends.Count(end => adjacency[end].Count > 2);
                var window = ends.Count(end => adjacency[end].Count == 1 && edgeTriangles.GetValueOrDefault(cutEdges[end]) <= 1 && OnBoxFace(cutPoints[end]));
                found.Add(new(closed, window, ends.Length - window - splits, splits, [.. path.Select(i => P3(cutPoints[i]))]));
                segments.Add([.. path.Select(i => new Graph3DMeshVertex(P3(cutPoints[i])))]);
            }
        }
        branches = found;
        if (links.Count == 0)
            notes.Add($"No real piece of the curve was found in [{G(lo)}, {G(hi)}]³ on a {cells}³ grid: the real intersection is empty there, or thinner than a grid cell.");
        else
        {
            notes.Add($"The curve is traced numerically in [{G(lo)}, {G(hi)}]³ on a {cells}³ grid: {links.Count} segments, every endpoint pulled onto F = G = 0 by Gauss–Newton (largest residual {worst:E1}). The segments are numerical; the typed points above are exact or certified.");
            notes.Add(BranchSummary(found));
        }
        return new([.. segments.SelectMany(static s => s)], mesh.Mesh.Diagnostics, 0, segments);
    }

    /// <summary>The branch count, how many are closed loops and how many open arcs end at the window, and whether the trace is complete in the box.</summary>
    internal static string BranchSummary(IReadOnlyList<IntersectionBranch> branches)
    {
        var loops = branches.Count(static b => b.Closed);
        var arcs = branches.Count(static b => !b.Closed && b.EndsInside == 0 && b.EndsAtSplit == 0);
        var inside = branches.Sum(static b => b.EndsInside);
        var splits = branches.Sum(static b => b.EndsAtSplit);
        var text = $"Traced branches: {branches.Count} ({loops} closed loop{(loops == 1 ? "" : "s")}, {arcs} open arc{(arcs == 1 ? "" : "s")} ending at the window";
        if (splits > 0) text += $", {splits} branch end{(splits == 1 ? "" : "s")} where more than two pieces meet";
        text += ").";
        text += inside == 0
            ? " Every branch closes up or runs to the face of the box, so the trace is complete in the box at this grid size (numerical)."
            : $" Incomplete: {inside} branch end{(inside == 1 ? "" : "s")} stop inside the box, where the mesh of F does not continue, so part of the curve may be missing.";
        return text;
    }

    private static double[] Project(ExactPolynomial f, ExactPolynomial g, double[] start)
    {
        var p = (double[])start.Clone();
        for (var step = 0; step < 12; step++)
        {
            var r = new[] { f.Evaluate(p), g.Evaluate(p) };
            if (Math.Abs(r[0]) + Math.Abs(r[1]) < 1e-14) break;
            var a = Enumerable.Range(0, 3).Select(i => f.Derivative(i).Evaluate(p)).ToArray();
            var b = Enumerable.Range(0, 3).Select(i => g.Derivative(i).Evaluate(p)).ToArray();
            // Minimum-norm step: δ = Jᵀ (J Jᵀ)⁻¹ r.
            double aa = a.Sum(v => v * v), bb = b.Sum(v => v * v), ab = a.Zip(b, (u, v) => u * v).Sum();
            var det = aa * bb - ab * ab;
            if (Math.Abs(det) < 1e-18 * Math.Max(1, aa * bb)) break;
            var l0 = (bb * r[0] - ab * r[1]) / det; var l1 = (aa * r[1] - ab * r[0]) / det;
            for (var i = 0; i < 3; i++) p[i] -= a[i] * l0 + b[i] * l1;
        }
        return p;
    }

    private static SymbolicResult Intersection(FunctionExpression call)
    {
        var names = Variables(call.Arguments[2], 3);
        var box = call.Arguments.Length == 4 ? ExactRange(call.Arguments[3], "box") : (new Rational(-3, 1), new Rational(3, 1));
        var result = IntersectionOf(call.Arguments[0], call.Arguments[1], names, box, 40);
        if (result.Unresolved is { } u) return Report(IntersectionName, Ex.Sym("unresolved"), ApproximationStatus.Unverified, [u, .. result.Notes, .. result.Points.Select(static p => p.Detail)]);
        var notes = new List<string?>(result.Points.Select(static p => p.Detail));
        notes.AddRange(result.Notes);
        var statuses = result.Points.Select(static p => p.Status == "exact" ? ApproximationStatus.Exact : p.Status == "certified" ? ApproximationStatus.Certified : ApproximationStatus.Numerical).ToList();
        if (result.Points.Count == 0) statuses.Add(ApproximationStatus.Exact);
        var answer = result.Empty ? None : result.Points.Count == 0 ? Ex.Sym("smooth") : Vector(result.Points.Select(p => Vector([PointNode(p.Position), Ex.Sym(p.Kind)])));
        return Report(IntersectionName, answer, ApproximationStatuses.Weakest(statuses), notes);
    }
}
