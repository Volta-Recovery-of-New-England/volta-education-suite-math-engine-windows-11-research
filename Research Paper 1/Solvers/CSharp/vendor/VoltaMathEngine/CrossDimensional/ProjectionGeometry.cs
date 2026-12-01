using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Variations;
using VoltaMathEngine.DifferentialEquations.Nullclines;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Graphing;
using VoltaMathEngine.Groebner;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.PolynomialOptimization;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.CrossDimensional;

/// <summary>
/// Geometry that moves between three dimensions and two: the section of an implicit surface by a plane, the outline of a surface seen along a
/// direction, and the critical heights of a surface swept by parallel planes. The algebra is exact (the section polynomial, the conic type, the
/// resultant whose zero set holds the outline, the critical points of the height); the traced curves are numerical and say so.
/// </summary>
internal static partial class CrossDimensionalOperations
{
    internal const string PlaneSliceName = "implicit-surface-plane-section";
    internal const string SilhouetteName = "implicit-surface-silhouette";
    internal const string SweepName = "implicit-surface-height-critical-points";

    // Internal coordinate names that cannot clash with anything a person types.
    private const string CoordA = "ʘa", CoordB = "ʘb", CoordS = "ʘs";

    private static IEnumerable<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> ProjectionCalls =>
    [
        (PlaneSliceName, "The curve where the plane n · (x, y, z) = d cuts F(x, y, z) = 0: its exact equation in plane coordinates, its type (circle, ellipse, parabola, hyperbola, point, crossing lines and so on for a quadric) and its singular points: planeslice(F, vector(x, y, z), vector(n1, n2, n3), d) or with a half-width R as a fifth argument for the traced window", (e, _) => Guard(e, PlaneSliceName, "planeslice", 4, 5, PlaneSliceCall)),
        (SilhouetteName, "The outline of F(x, y, z) = 0 seen along a direction: the exact resultant whose zero set holds the fold curves, each square-free factor labelled a real fold, a complex fold or an escape to infinity, with the outline and the contour generator on the surface traced: silhouette(F, vector(x, y, z), vector(d1, d2, d3)) or with a half-width R as a fourth argument", (e, _) => Guard(e, SilhouetteName, "silhouette", 3, 4, SilhouetteCall)),
        (SweepName, "The points where the height d · (x, y, z) has a critical point on F(x, y, z) = 0, each typed as a minimum, maximum, saddle or degenerate point, with its height: sweepcrit(F, vector(x, y, z), vector(d1, d2, d3))", (e, _) => Guard(e, SweepName, "sweepcrit", 3, 3, SweepCall)),
    ];

    /// <summary>A plane section: its type, the exact equation in plane coordinates, the traced curve lifted back to space, and its singular points.</summary>
    public sealed record PlaneSection(string Kind, ExpressionNode Equation, Graph3DPolyline Curve, IReadOnlyList<GeometryPoint> Singular, string Status, IReadOnlyList<string> Notes);

    /// <summary>One square-free factor of the outline resultant, written in the original variables (it does not depend on the view direction).</summary>
    public sealed record SilhouetteFold(ExpressionNode Factor, int Multiplicity, string Kind, int TracedCurves);

    /// <summary>
    /// The outline of a surface along a direction. <see cref="Outline"/> lies in the plane through the origin orthogonal to the direction (the actual
    /// orthogonal projection); <see cref="ContourGenerator"/> is the curve on the surface that projects onto the real folds. Kind is <c>folds</c>,
    /// <c>dimensiondrop</c> (the surface is a cylinder along the direction) or <c>unresolved</c>.
    /// </summary>
    public sealed record Silhouette(string Kind, IReadOnlyList<SilhouetteFold> Folds, Graph3DPolyline Outline, Graph3DPolyline ContourGenerator, IReadOnlyList<string> Notes)
    {
        /// <summary>The parts of the traced outline where the fold is real (a real double root along the direction), in the view plane.</summary>
        public Graph3DPolyline RealOutline { get; init; } = new([], [], 0);

        /// <summary>The parts of the traced resultant curves where the double root is complex: they cast no outline and are shown only as such.</summary>
        public Graph3DPolyline ComplexOutline { get; init; } = new([], [], 0);

        /// <summary>The contour generator split by visibility from the eye far back along −d: visible arcs, and arcs with surface between them and the eye.</summary>
        public Graph3DPolyline VisibleGenerator { get; init; } = new([], [], 0);

        /// <inheritdoc cref="VisibleGenerator"/>
        public Graph3DPolyline HiddenGenerator { get; init; } = new([], [], 0);

        /// <summary>The cusps of the outline (F = ∂F/∂d = ∂²F/∂d² = 0 at a smooth point), found exactly, with their status.</summary>
        public IReadOnlyList<GeometryPoint> Cusps { get; init; } = [];

        /// <summary>The regions of the view window with their fibre counts (the number of distinct real points of the surface on the line of sight).</summary>
        public IReadOnlyList<FibreRegion> FibreRegions { get; init; } = [];
    }

    /// <summary>
    /// A region of the view window where the line of sight meets the surface in the same number of distinct real points. Each count is exact at its
    /// rational sample points (Sturm's theorem); which samples make up one region is read from the sampling grid and is numerical.
    /// </summary>
    public sealed record FibreRegion(int Count, int Samples, Graph3DPoint Witness);

    /// <summary>A critical point of the height on the surface, typed, with its height.</summary>
    public sealed record HeightCriticalPoint(GeometryPoint Point, double Height, Rational? ExactHeight);

    // ---- frames ---------------------------------------------------------------------------------------------------------------------------------------

    internal static Rational[] ExactVector3(ExpressionNode node, string what)
    {
        var items = Items(node, 3, what);
        var v = items.Select((e, i) => ExactNumber(e, $"{what} entry {i + 1}")).ToArray();
        if (v.All(static r => r.Numerator.IsZero)) throw new CrossDimensionalRefusal(CrossDimensionalCodes.DegenerateDirection, $"The {what} is zero, so it picks no direction.");
        return v;
    }

    /// <summary>F(origin + a·t1 + b·t2 + s·t3) as an exact polynomial in the internal coordinates (a, b, s).</summary>
    private static ExactPolynomial InFrame(ExactPolynomial f, string[] names, Rational[] origin, Rational[] t1, Rational[] t2, Rational[]? t3)
    {
        var a = Ex.Sym(CoordA); var b = Ex.Sym(CoordB); var s = Ex.Sym(CoordS);
        var images = Enumerable.Range(0, 3).Select(i =>
        {
            ExpressionNode e = Ex.Add(Ex.Rat(origin[i]), Ex.Add(Ex.Mul(Ex.Rat(t1[i]), a), Ex.Mul(Ex.Rat(t2[i]), b)));
            return t3 is null ? e : Ex.Add(e, Ex.Mul(Ex.Rat(t3[i]), s));
        }).ToArray();
        return ExactPolynomial.FromExpression(VariationalAlgebra.Substitute(f.ToExpression(names), names, images), [CoordA, CoordB, CoordS]);
    }

    private static Rational NormSquared(Rational[] v) => Dot(v, v);

    private static double[] Lift(Rational[] origin, Rational[] t1, Rational[] t2, double a, double b)
        => [.. Enumerable.Range(0, 3).Select(i => origin[i].ToDouble() + a * t1[i].ToDouble() + b * t2[i].ToDouble())];

    /// <summary>A rational window half-width in a coordinate whose basis vector has the given squared length, covering at least <paramref name="radius"/> in space.</summary>
    private static Rational HalfWidth(Rational radius, Rational lengthSquared)
        => new(new System.Numerics.BigInteger(Math.Ceiling(radius.ToDouble() / Math.Sqrt(lengthSquared.ToDouble()) * 64)), 64);

    private static TraceResult? TryTrace(ExpressionNode expression, PlaneWindow window, List<string> notes)
    {
        try { return CurveTracer.Trace(expression, CoordA, CoordB, window); }
        catch (NullclineRefusal stop) { notes.Add($"The curve was not traced: {stop.Message}."); return null; }
    }

    // ---- plane section --------------------------------------------------------------------------------------------------------------------------------

    internal static PlaneSection PlaneSectionOf(ExpressionNode expression, string[] names, Rational[] normal, Rational offset, Rational radius)
    {
        var f = Poly(expression, names, "surface");
        if (f.Degree < 1) throw new CrossDimensionalRefusal(CrossDimensionalCodes.InvalidArgument, "F is constant, so F = 0 is empty or all of space.");
        var nn = NormSquared(normal);
        var origin = normal.Select(c => c * offset / nn).ToArray();
        var (t1, t2) = TangentBasis(normal);
        var g = InFrame(f, names, origin, t1, t2, null);
        var notes = new List<string>
        {
            $"In the plane, a point is ({Show(Ex.Rat(origin[0]))}, {Show(Ex.Rat(origin[1]))}, {Show(Ex.Rat(origin[2]))}) + u·({string.Join(", ", t1.Select(r => Show(Ex.Rat(r))))}) + v·({string.Join(", ", t2.Select(r => Show(Ex.Rat(r))))}); the two direction vectors are orthogonal.",
        };
        var equation = g.ToExpression(["u", "v", "w"]);
        if (g.IsZero) return new("plane", equation, new([], [], 0), [], "exact", ["The plane lies inside the surface: F vanishes on all of it.", .. notes]);
        if (g.Degree == 0) return new("empty", equation, new([], [], 0), [], "exact", ["The plane misses the surface: F is a nonzero constant on it.", .. notes]);
        notes.Add($"Section equation: {Show(equation)} = 0.");
        var kind = g.Degree switch
        {
            1 => "line",
            2 => ConicKind(g, NormSquared(t1), NormSquared(t2), notes),
            _ => "curve",
        };
        var l1 = NormSquared(t1); var l2 = NormSquared(t2);
        var window = new PlaneWindow(-HalfWidth(radius, l1), HalfWidth(radius, l1), -HalfWidth(radius, l2), HalfWidth(radius, l2));
        var traced = TryTrace(g.ToExpression([CoordA, CoordB, CoordS]), window, notes);
        var segments = new List<IReadOnlyList<Graph3DMeshVertex>>();
        var singular = new List<GeometryPoint>();
        if (traced is not null)
        {
            foreach (var c in traced.Curves) segments.Add([.. c.Points.Select(p => new Graph3DMeshVertex(P3(Lift(origin, t1, t2, p.X, p.Y))))]);
            foreach (var s in traced.Singular)
            {
                var word = s.Kind switch { SingularKind.Isolated => "isolated", SingularKind.Node => "crossing", SingularKind.Crossing => "crossing", _ => "degenerate" };
                singular.Add(new(P3(Lift(origin, t1, t2, s.X, s.Y)), word, "exact", $"Section singular point {s.Description}; the point is exact in the plane, shown here in space."));
            }
            notes.AddRange(traced.Notes);
            notes.Add($"The section is traced numerically in a window reaching at least {G(radius.ToDouble())} from the plane's foot point along each direction: {traced.Curves.Count} polylines.");
        }
        return new(kind, equation, new([.. segments.SelectMany(static s => s)], [], 0, segments), singular, "exact", notes);
    }

    /// <summary>
    /// The type of a conic A u² + B uv + C v² + D u + E v + F₀ = 0 in coordinates whose basis vectors are orthogonal with squared lengths l1 and l2.
    /// The 3 × 3 determinant decides degeneracy, B² − 4AC the genus, and (A + C)·det whether a real ellipse is empty; a circle needs B = 0 and equal
    /// coefficients in unit coordinates, A·l2 = C·l1. For a degenerate parabolic conic the cofactor sum decides parallel, double or no lines.
    /// </summary>
    private static string ConicKind(ExactPolynomial g, Rational l1, Rational l2, List<string> notes)
    {
        Rational Coef(int i, int j)
        {
            foreach (var (m, c) in g.Terms) if (m[0] == i && m[1] == j) return c;
            return Rational.Zero;
        }
        Rational a = Coef(2, 0), b = Coef(1, 1), c = Coef(0, 2), d = Coef(1, 0), e = Coef(0, 1), f0 = Coef(0, 0);
        var half = new Rational(1, 2);
        var det = a * (c * f0 - e * e * half * half) - b * half * (b * half * f0 - e * half * d * half) + d * half * (b * half * e * half - c * d * half);
        var disc = b * b - new Rational(4, 1) * a * c;
        notes.Add($"Conic invariants: B² − 4AC = {Show(Ex.Rat(disc))}, the 3 × 3 determinant = {Show(Ex.Rat(det))}.");
        if (!det.Numerator.IsZero)
        {
            if (disc.Numerator.Sign < 0)
            {
                if ((det * (a + c)).Numerator.Sign > 0) return "empty";
                return b.Numerator.IsZero && a * l2 == c * l1 ? "circle" : "ellipse";
            }
            return disc.Numerator.IsZero ? "parabola" : "hyperbola";
        }
        if (disc.Numerator.Sign < 0) return "point";
        if (disc.Numerator.Sign > 0) return "crossinglines";
        var k = a * f0 - d * d * half * half + c * f0 - e * e * half * half;
        return k.Numerator.Sign < 0 ? "parallellines" : k.Numerator.IsZero ? "doubleline" : "empty";
    }

    private static SymbolicResult PlaneSliceCall(FunctionExpression call)
    {
        var names = Variables(call.Arguments[1], 3);
        var normal = ExactVector3(call.Arguments[2], "normal");
        var offset = ExactNumber(call.Arguments[3], "plane offset d");
        var radius = call.Arguments.Length == 5 ? ExactNumber(call.Arguments[4], "window half-width") : new Rational(3, 1);
        if (radius.Numerator.Sign <= 0) throw new CrossDimensionalRefusal(CrossDimensionalCodes.InvalidArgument, "The window half-width must be positive.");
        var section = PlaneSectionOf(call.Arguments[0], names, normal, offset, radius);
        var notes = new List<string?>(section.Singular.Select(static s => s.Detail));
        notes.AddRange(section.Notes);
        notes.Add("The section type and equation are exact; the traced polylines are numerical.");
        ExpressionNode answer = section.Kind is "curve" or "line" && section.Singular.Count > 0
            ? Vector([Ex.Sym(section.Kind), Vector(section.Singular.Select(p => Vector([PointNode(p.Position), Ex.Sym(p.Kind)])))])
            : Ex.Sym(section.Kind);
        return Report(PlaneSliceName, answer, ApproximationStatus.Exact, notes);
    }

    // ---- silhouette -----------------------------------------------------------------------------------------------------------------------------------

    internal static Silhouette SilhouetteOf(ExpressionNode expression, string[] names, Rational[] direction, Rational radius, int fibreGrid = 16)
    {
        var f = Poly(expression, names, "surface");
        if (f.Degree < 1) throw new CrossDimensionalRefusal(CrossDimensionalCodes.InvalidArgument, "F is constant, so F = 0 is empty or all of space.");
        var (t1, t2) = TangentBasis(direction);
        var zero = new[] { Rational.Zero, Rational.Zero, Rational.Zero };
        var h = InFrame(f, names, zero, t1, t2, direction);
        var hs = h.Derivative(2);
        var l1 = NormSquared(t1); var l2 = NormSquared(t2);
        var window = new PlaneWindow(-HalfWidth(radius, l1), HalfWidth(radius, l1), -HalfWidth(radius, l2), HalfWidth(radius, l2));
        var notes = new List<string>
        {
            $"Coordinates in the view plane: a point is a·({string.Join(", ", t1.Select(r => Show(Ex.Rat(r))))}) + b·({string.Join(", ", t2.Select(r => Show(Ex.Rat(r))))}), and s runs along the direction. Each factor below is written back in x, y, z, where it is constant along the direction.",
        };
        // Back to the original variables: a = (t1 · X)/|t1|², b = (t2 · X)/|t2|².
        ExpressionNode Original(ExactPolynomial p)
        {
            var x = names.Select(Ex.Sym).ToArray();
            ExpressionNode Coordinate(Rational[] t, Rational l) => Ex.Mul(Ex.Rat(Rational.One / l), Ex.Add(Ex.Add(Ex.Mul(Ex.Rat(t[0]), x[0]), Ex.Mul(Ex.Rat(t[1]), x[1])), Ex.Mul(Ex.Rat(t[2]), x[2])));
            var substituted = VariationalAlgebra.Substitute(p.ToExpression([CoordA, CoordB, CoordS]), [CoordA, CoordB], [Coordinate(t1, l1), Coordinate(t2, l2)]);
            return ExactPolynomial.FromExpression(substituted, names).ToExpression(names);
        }
        var empty = new Graph3DPolyline([], [], 0);
        if (hs.IsZero)
        {
            notes.Insert(0, $"{CrossDimensionalCodes.DimensionDrop}: F does not change along the direction, so the surface is a cylinder over the curve {Show(Original(h))} = 0 and projects onto that curve, not onto a region with an outline.");
            var traced = TryTrace(h.ToExpression([CoordA, CoordB, CoordS]), window, notes);
            var curve = traced is null ? empty : Polyline(traced.Curves.Select(c => c.Points.Select(p => P3(Lift(zero, t1, t2, p.X, p.Y))).ToList()));
            return new("dimensiondrop", [new(Original(h), 1, "dimensiondrop", traced?.Curves.Count ?? 0)], curve, empty, notes);
        }
        var resultant = IdealOperations.Resultant(h, hs, 2, new GroebnerBudget(GroebnerLimits.Default));
        if (resultant.IsZero)
            return new("unresolved", [], empty, empty, [$"{CrossDimensionalCodes.Unresolved}: F has a repeated factor, so F and ∂F/∂s share a factor and the resultant vanishes identically. Apply this to the square-free part of F.", .. notes]);
        var coefficients = IdealOperations.CoefficientsIn(h, 2);
        var leading = coefficients[0];
        notes.Add($"The outline lies on the zero set of Res_s(F, ∂F/∂s) = {Show(Original(resultant))}, the projection of the points where the direction is tangent to the surface.");
        if (leading.Degree > 0) notes.Add($"The leading coefficient in s, {Show(Original(leading))}, vanishes where a sheet escapes to infinity along the direction; its zero set is part of the resultant and is labelled an escape, not a fold.");
        if (!SparsePolynomial.TryFromExpression(resultant.ToExpression([CoordA, CoordB, CoordS]), out var sparse))
            throw new CrossDimensionalRefusal(CrossDimensionalCodes.NonPolynomial, "The resultant could not be read as a polynomial in the view plane.");
        var pieces = PlanarAlgebra.SquareFreePieces(sparse, CoordA, CoordB);
        var folds = new List<SilhouetteFold>();
        var outline = new List<List<Graph3DPoint>>();
        var generator = new List<List<Graph3DPoint>>();
        var realOutline = new List<List<Graph3DPoint>>();
        var complexOutline = new List<List<Graph3DPoint>>();
        var visible = new List<List<Graph3DPoint>>();
        var hidden = new List<List<Graph3DPoint>>();
        var partial = new List<string>();
        Graph3DPoint InSpace(double a, double b, double sv) => P3([.. Enumerable.Range(0, 3).Select(k => a * t1[k].ToDouble() + b * t2[k].ToDouble() + sv * direction[k].ToDouble())]);
        foreach (var (piece, multiplicity) in pieces)
        {
            var pieceExpression = piece.ToExpression();
            var piecePoly = ExactPolynomial.FromExpression(pieceExpression, [CoordA, CoordB, CoordS]);
            var pieceNotes = new List<string>();
            var traced = TryTrace(pieceExpression, window, pieceNotes);
            // Points of the traced curves labelled one by one: real fold, complex fold or escape. A factor whose curve is real on part of it and
            // complex on the rest is labelled a partial fold, never a fold, and only its real runs are part of the outline and the generator.
            var labelled = new int[3];
            var tracedCurves = 0;
            foreach (var c in traced?.Curves ?? [])
            {
                tracedCurves++;
                double? previous = null;
                List<Graph3DPoint>? run = null, lifted = null, sightRun = null;
                var runLabel = -1; bool? runHidden = null;
                for (var i = 0; i < c.Points.Count; i++)
                {
                    var (a, b) = c.Points[i];
                    var label = FoldLabel(coefficients, a, b, previous, out var s);
                    labelled[label]++;
                    var planar = P3(Lift(zero, t1, t2, a, b));
                    if (label != runLabel)
                    {
                        // Each run keeps the point where the label changed, so neighbouring runs meet instead of leaving a gap.
                        if (run is not null) run.Add(planar);
                        run = [planar];
                        if (label == 0) realOutline.Add(run); else if (label == 1) complexOutline.Add(run);
                        runLabel = label;
                        lifted = null; sightRun = null; runHidden = null;
                        if (label != 0) previous = null;
                    }
                    else run!.Add(planar);
                    if (label == 0 && s is { } sv)
                    {
                        previous = sv;
                        var point = InSpace(a, b, sv);
                        if (lifted is null) { lifted = []; generator.Add(lifted); }
                        lifted.Add(point);
                        var isHidden = HiddenAlongSight(coefficients, a, b, sv);
                        if (isHidden != runHidden)
                        {
                            sightRun?.Add(point);
                            sightRun = [point];
                            (isHidden ? hidden : visible).Add(sightRun);
                            runHidden = isHidden;
                        }
                        else sightRun!.Add(point);
                    }
                }
                outline.Add([.. c.Points.Select(p => P3(Lift(zero, t1, t2, p.X, p.Y)))]);
            }
            foreach (var p in traced?.Singular ?? []) labelled[FoldLabel(coefficients, p.X, p.Y, null, out _)]++;
            // A label held by at most two points (or 2% of them) is the noise of a numerical double-root test near a change of label, not a run.
            var total = labelled.Sum();
            bool Holds(int label) => labelled[label] > Math.Max(2, total / 50);
            var kind = Holds(0) && Holds(1) ? "partialfold"
                : labelled[0] > 0 && (Holds(0) || !Holds(1) && !Holds(2)) ? "fold"
                : labelled[2] > 0 && labelled[2] >= labelled[1] ? "escape"
                : labelled[1] > 0 ? "complexfold" : "noreal";
            var fold = new SilhouetteFold(Original(piecePoly), multiplicity, kind, tracedCurves);
            if (kind == "partialfold") partial.Add(Show(fold.Factor));
            folds.Add(fold);
        }
        notes.Add($"Each factor is labelled by checking, at every point of its traced real curve, whether F has a real double root along the direction there (a real fold, where the contour generator is), only complex ones (a complex fold, which casts no outline), or a vanishing leading coefficient (an escape). A factor that is real on part of its curve and complex on the rest is a partial fold: only its real part is outline. The labels and the traced curves are numerical; the resultant is exact.");
        if (partial.Count > 0) notes.Add($"Partial folds: {string.Join(", ", partial)} = 0 is a real fold only where the double root is real; elsewhere the same curve carries a complex double root and casts no outline.");
        var cusps = OutlineCusps(h, f, names, t1, t2, direction, notes);
        var regions = FibreCounts(coefficients, window, t1, t2, fibreGrid, notes);
        var hiddenCount = hidden.Sum(static r => r.Count);
        var visibleCount = visible.Sum(static r => r.Count);
        if (hiddenCount + visibleCount > 0)
            notes.Add($"Visibility from the eye far back along −d (looking along d): {visible.Count} visible and {hidden.Count} hidden arcs of the contour generator. A point is hidden when the line of sight from it toward the eye meets the surface again, decided by the real roots of F along that line in front of the point (numerical).");
        return new("folds", folds, Polyline(outline), Polyline(generator), notes)
        {
            RealOutline = Polyline(realOutline),
            ComplexOutline = Polyline(complexOutline),
            VisibleGenerator = Polyline(visible),
            HiddenGenerator = Polyline(hidden),
            Cusps = cusps,
            FibreRegions = regions,
        };
    }

    /// <summary>
    /// Whether the generator point at frame coordinates (a, b, s0) is hidden from an eye far back along −d: the point is hidden when F(a, b, s) has
    /// a real root s &lt; s0, a sheet of the surface between the point and the eye. The double root at s0 itself splits into two close roots when
    /// (a, b) is a traced, not an exact, point, so roots within a small gap of s0 (relative to the root bound) are not counted.
    /// </summary>
    private static bool HiddenAlongSight(IReadOnlyList<ExactPolynomial> coefficients, double a, double b, double s0)
    {
        var point = new[] { a, b, 0.0 };
        var c = coefficients.Select(p => p.Evaluate(point)).ToArray(); // highest degree first
        var scale = c.Sum(Math.Abs);
        if (c.Length <= 1 || scale == 0 || Math.Abs(c[0]) <= 1e-12 * scale) return false;
        double H(double s) { var v = 0.0; foreach (var k in c) v = v * s + k; return v; }
        var bound = 1 + c.Skip(1).Max(k => Math.Abs(k / c[0]));
        var lowest = -Math.Max(bound, Math.Abs(s0) + 1);
        var gap = 1e-3 * Math.Max(1, bound);
        if (s0 - gap <= lowest) return false;
        const int samples = 4000;
        var previous = H(lowest);
        for (var i = 1; i <= samples; i++)
        {
            var value = H(lowest + (s0 - gap - lowest) * i / samples);
            if (value == 0 || Math.Sign(value) != Math.Sign(previous)) return true;
            previous = value;
        }
        return false;
    }

    /// <summary>
    /// The cusps of the outline: points of the surface where the line of sight has contact of order three, F = ∂F/∂s = ∂²F/∂s² = 0 with ∇F ≠ 0
    /// (Whitney's cusp of a projection), solved exactly in the frame and written back in space.
    /// </summary>
    private static List<GeometryPoint> OutlineCusps(ExactPolynomial h, ExactPolynomial f, string[] names, Rational[] t1, Rational[] t2, Rational[] direction, List<string> notes)
    {
        var hs = h.Derivative(2);
        var hss = hs.Derivative(2);
        var cusps = new List<GeometryPoint>();
        AlgebraicSolve solve;
        try { solve = Solve([h, hs, hss], 3); }
        catch (CrossDimensionalRefusal stop) { notes.Add($"The cusps were not found: {stop.Message}"); return cusps; }
        if (solve.Empty || solve.ZeroDimensional && solve.Real.Count == 0) { notes.Add("The outline has no cusps: the line of sight never has contact of order three with the surface."); return cusps; }
        if (!solve.ZeroDimensional) { notes.Add($"{CrossDimensionalCodes.Unresolved}: the line of sight has contact of order three along a whole curve (a set of dimension {solve.Dimension}), so the cusps are not isolated."); return cusps; }
        var df = Enumerable.Range(0, 3).Select(f.Derivative).ToArray();
        foreach (var p in solve.Real)
        {
            var frame = p.ExactPoint;
            var space = Enumerable.Range(0, 3).Select(k => frame is { } e ? e[0] * t1[k] + e[1] * t2[k] + e[2] * direction[k] : (Rational?)null).ToArray();
            var approx = Enumerable.Range(0, 3).Select(k => p.Approx[0] * t1[k].ToDouble() + p.Approx[1] * t2[k].ToDouble() + p.Approx[2] * direction[k].ToDouble()).ToArray();
            var exact = space.All(static v => v is not null) ? space.Select(static v => v!.Value).ToArray() : null;
            var singular = exact is not null ? df.All(d => d.Evaluate(exact).Numerator.IsZero) : df.All(d => Math.Abs(d.Evaluate(approx)) < 1e-9);
            if (singular) continue;
            var text = exact is not null ? $"({string.Join(", ", exact.Select(static r => r.ToString()))})" : $"({string.Join(", ", approx.Select(G))})";
            cusps.Add(new(P3(approx), "cusp", exact is not null ? "exact" : "certified", $"{text}: a cusp of the outline, where the line of sight has contact of order three with the surface."));
        }
        notes.Add(cusps.Count == 0 ? "The outline has no cusps at smooth points of the surface." : $"Outline cusps (F = ∂F/∂d = ∂²F/∂d² = 0, solved exactly): {string.Join("; ", cusps.Select(static c => c.Detail))}");
        return cusps;
    }

    /// <summary>
    /// The fibre count at each point of a grid of rational sample points in the view window: the number of distinct real roots of F along the line
    /// of sight, exact at each sample by Sturm's theorem on the square-free part. Neighbouring samples with the same count are joined into regions,
    /// which is a numerical reading of where the outline divides the window.
    /// </summary>
    private static List<FibreRegion> FibreCounts(IReadOnlyList<ExactPolynomial> coefficients, PlaneWindow window, Rational[] t1, Rational[] t2, int grid, List<string> notes)
    {
        var counts = new int[grid, grid];
        var positions = new Graph3DPoint[grid, grid];
        var escapes = 0;
        for (var i = 0; i < grid; i++)
            for (var j = 0; j < grid; j++)
            {
                var a = window.XMin + (window.XMax - window.XMin) * new Rational(2 * i + 1, 2 * grid);
                var b = window.YMin + (window.YMax - window.YMin) * new Rational(2 * j + 1, 2 * grid);
                var values = coefficients.Select(c => c.Evaluate([a, b, Rational.Zero])).Reverse().ToArray(); // lowest degree first
                var poly = new VoltaMathEngine.Calculus.RPoly(values);
                if (poly.IsZero) { counts[i, j] = -1; escapes++; }
                else counts[i, j] = VoltaMathEngine.LinearSystems.ParametricSystems.RealRootCount(VoltaMathEngine.LinearSystems.ParametricSystems.SquareFreePart(poly));
                positions[i, j] = P3(Lift([Rational.Zero, Rational.Zero, Rational.Zero], t1, t2, a.ToDouble(), b.ToDouble()));
            }
        var region = new int[grid, grid];
        var regions = new List<FibreRegion>();
        for (var i = 0; i < grid; i++)
            for (var j = 0; j < grid; j++)
            {
                if (region[i, j] != 0) continue;
                var count = counts[i, j];
                var stack = new Stack<(int, int)>();
                stack.Push((i, j));
                region[i, j] = regions.Count + 1;
                var size = 0;
                while (stack.Count > 0)
                {
                    var (x, y) = stack.Pop();
                    size++;
                    foreach (var (nx, ny) in new[] { (x + 1, y), (x - 1, y), (x, y + 1), (x, y - 1) })
                        if (nx >= 0 && ny >= 0 && nx < grid && ny < grid && region[nx, ny] == 0 && counts[nx, ny] == count) { region[nx, ny] = regions.Count + 1; stack.Push((nx, ny)); }
                }
                regions.Add(new(count, size, positions[i, j]));
            }
        var summary = string.Join("; ", regions.OrderByDescending(static r => r.Samples).Select(r => r.Count < 0 ? $"the whole line lies on the surface ({r.Samples} samples)" : $"{r.Count} point{(r.Count == 1 ? "" : "s")} ({r.Samples} sample{(r.Samples == 1 ? "" : "s")})"));
        notes.Add($"Fibre counts over the view window on a {grid} × {grid} grid of rational sample points, each count exact by Sturm's theorem: {regions.Count} region{(regions.Count == 1 ? "" : "s")} — {summary}. Which samples share a region is read from the grid and is numerical; a region thinner than the grid is not seen.");
        return regions;
    }

    private static Graph3DPolyline Polyline(IEnumerable<IReadOnlyList<Graph3DPoint>> curves)
    {
        var segments = curves.Where(static c => c.Count > 0).Select(static c => (IReadOnlyList<Graph3DMeshVertex>)[.. c.Select(static p => new Graph3DMeshVertex(p))]).ToList();
        return new([.. segments.SelectMany(static s => s)], [], 0, segments);
    }

    /// <summary>
    /// At (a, b) on the resultant's zero set: 0 when F(a, b, ·) has a real double root (returned in <paramref name="root"/>, the one nearest
    /// <paramref name="near"/>), 2 when the leading coefficient in s vanishes, 1 otherwise (the double root is complex).
    /// </summary>
    private static int FoldLabel(IReadOnlyList<ExactPolynomial> coefficients, double a, double b, double? near, out double? root)
    {
        root = null;
        var point = new[] { a, b, 0.0 };
        var c = coefficients.Select(p => p.Evaluate(point)).ToArray(); // highest degree first
        var scale = c.Sum(Math.Abs);
        if (scale == 0) return 1;
        if (Math.Abs(c[0]) <= 1e-9 * scale) return 2;
        var degree = c.Length - 1;
        double H(double s) { var v = 0.0; foreach (var k in c) v = v * s + k; return v; }
        double Hs(double s) { var v = 0.0; for (var i = 0; i < degree; i++) v = v * s + c[i] * (degree - i); return v; }
        var bound = 1 + c.Skip(1).Max(k => Math.Abs(k / c[0]));
        const int samples = 4000;
        var candidates = new List<double>();
        var previous = Hs(-bound);
        var prevAbs = Math.Abs(previous);
        for (var i = 1; i <= samples; i++)
        {
            var s = -bound + 2 * bound * i / samples;
            var value = Hs(s);
            if (value == 0) candidates.Add(s);
            else if (Math.Sign(value) != Math.Sign(previous) && previous != 0)
            {
                double lo = s - 2 * bound / samples, hi = s;
                for (var k = 0; k < 80; k++) { var mid = (lo + hi) / 2; if (Math.Sign(Hs(mid)) == Math.Sign(Hs(lo))) lo = mid; else hi = mid; }
                candidates.Add((lo + hi) / 2);
            }
            previous = value;
        }
        var tolerance = 1e-7 * scale * Math.Pow(Math.Max(1, bound), degree);
        var real = candidates.Where(s => Math.Abs(H(s)) <= tolerance).ToList();
        if (real.Count == 0)
        {
            // A double root of ∂F/∂s (a triple root of F) has no sign change; look for small local minima of |F| as well.
            for (var i = 1; i < samples; i++)
            {
                double s0 = -bound + 2 * bound * (i - 1) / samples, s1 = -bound + 2 * bound * i / samples, s2 = -bound + 2 * bound * (i + 1) / samples;
                if (Math.Abs(H(s1)) <= Math.Abs(H(s0)) && Math.Abs(H(s1)) <= Math.Abs(H(s2)) && Math.Abs(H(s1)) <= tolerance && Math.Abs(Hs(s1)) <= 1e-4 * scale * Math.Pow(Math.Max(1, bound), degree)) real.Add(s1);
            }
            if (real.Count == 0) return 1;
        }
        root = near is { } n ? real.MinBy(s => Math.Abs(s - n)) : real.MinBy(Math.Abs);
        return 0;
    }

    private static SymbolicResult SilhouetteCall(FunctionExpression call)
    {
        var names = Variables(call.Arguments[1], 3);
        var direction = ExactVector3(call.Arguments[2], "view direction");
        var radius = call.Arguments.Length == 4 ? ExactNumber(call.Arguments[3], "window half-width") : new Rational(4, 1);
        if (radius.Numerator.Sign <= 0) throw new CrossDimensionalRefusal(CrossDimensionalCodes.InvalidArgument, "The window half-width must be positive.");
        var result = SilhouetteOf(call.Arguments[0], names, direction, radius);
        if (result.Kind == "unresolved") return Report(SilhouetteName, Ex.Sym("unresolved"), ApproximationStatus.Unverified, result.Notes);
        var answer = result.Kind == "dimensiondrop"
            ? Vector([Ex.Sym("dimensiondrop"), result.Folds[0].Factor])
            : Vector(result.Folds.Select(f => Vector([f.Factor, Ex.Sym(f.Kind)])));
        var notes = new List<string?>(result.Notes);
        notes.AddRange(result.Folds.Select(f => $"Factor {Show(f.Factor)} (multiplicity {f.Multiplicity}): {f.Kind}, {f.TracedCurves} traced curves."));
        return Report(SilhouetteName, answer, ApproximationStatus.Numerical, notes);
    }

    // ---- sweep: critical points of a height on the surface ------------------------------------------------------------------------------------------

    internal static (IReadOnlyList<HeightCriticalPoint> Points, string? Unresolved, IReadOnlyList<string> Notes) SweepCriticalOf(ExpressionNode expression, string[] names, Rational[] direction)
    {
        var f = Poly(expression, names, "surface");
        if (f.Degree < 1) throw new CrossDimensionalRefusal(CrossDimensionalCodes.InvalidArgument, "F is constant, so F = 0 is empty or all of space.");
        var df = Enumerable.Range(0, 3).Select(f.Derivative).ToArray();
        var d = direction.Select(r => ExactPolynomial.Constant(3, r)).ToArray();
        var cross = new[] { df[1].Multiply(d[2]).Subtract(df[2].Multiply(d[1])), df[2].Multiply(d[0]).Subtract(df[0].Multiply(d[2])), df[0].Multiply(d[1]).Subtract(df[1].Multiply(d[0])) };
        var solve = Solve([f, .. cross], 3);
        var notes = new List<string> { $"Critical points of the height solve F = 0 and ∇F × d = 0: {SolveNote(solve)}" };
        if (solve.Empty) return ([], null, notes);
        if (!solve.ZeroDimensional)
            return ([], $"{CrossDimensionalCodes.DegenerateDirection}: the height has a whole curve of critical points (a level of the sweep touches the surface along a curve), so this direction is not generic for the surface.", notes);
        var points = new List<HeightCriticalPoint>();
        foreach (var p in solve.Real)
        {
            if (p.ExactPoint is { } x)
            {
                var gradient = df.Select(g => g.Evaluate(x)).ToArray();
                var height = Dot(direction, x);
                var position = new Graph3DPoint(x[0].ToDouble(), x[1].ToDouble(), x[2].ToDouble());
                if (gradient.All(static g => g.Numerator.IsZero))
                {
                    points.Add(new(new(position, "singular", "exact", $"{p.Text}: a singular point of the surface (∇F = 0), where the height is not a Morse function."), height.ToDouble(), height));
                    continue;
                }
                var lambda = Dot(direction, gradient) / Dot(gradient, gradient);
                var hessian = PolyHessian(f, x);
                var (u, w) = TangentBasis(gradient);
                var q = new Rational[2, 2];
                var basis = new[] { u, w };
                for (var i = 0; i < 2; i++) for (var j = 0; j < 2; j++) q[i, j] = -lambda * Quadratic(hessian, basis[i], basis[j]);
                points.Add(new(HeightPoint(position, Inertia(q), "exact", p.Text), height.ToDouble(), height));
            }
            else
            {
                var x0 = p.Approx;
                var gradient = df.Select(g => g.Evaluate(x0)).ToArray();
                var gg = gradient.Sum(v => v * v);
                var position = P3(x0);
                var height = direction.Select((r, i) => r.ToDouble() * x0[i]).Sum();
                if (gg < 1e-20)
                {
                    points.Add(new(new(position, "singular", "numerical", $"{p.Text}: ∇F is numerically zero, a singular point of the surface."), height, null));
                    continue;
                }
                var lambda = direction.Select((r, i) => r.ToDouble() * gradient[i]).Sum() / gg;
                var hessian = PolyHessian(f, x0);
                var (u, w) = TangentBasisDouble(gradient);
                double Qd(double[] a, double[] b) { var s = 0.0; for (var i = 0; i < 3; i++) for (var j = 0; j < 3; j++) s += a[i] * hessian[i, j] * b[j]; return -lambda * s; }
                var m = new double[2, 2] { { Qd(u, u), Qd(u, w) }, { Qd(w, u), Qd(w, w) } };
                points.Add(new(HeightPoint(position, NumericInertia(m), "numerical", p.Text), height, null));
            }
        }
        if (points.Count > 0 && points.All(static p => p.Point.Kind is "minimum" or "maximum" or "saddle"))
        {
            var minima = points.Count(static p => p.Point.Kind == "minimum");
            var saddles = points.Count(static p => p.Point.Kind == "saddle");
            var maxima = points.Count(static p => p.Point.Kind == "maximum");
            notes.Add($"Morse count: {minima} minima − {saddles} saddles + {maxima} maxima = {minima - saddles + maxima}. For a closed smooth surface this is its Euler characteristic.");
        }
        return (points, null, notes);
    }

    private static (double[] U, double[] W) TangentBasisDouble(double[] n)
    {
        var axis = Enumerable.Range(0, 3).MinBy(i => Math.Abs(n[i]));
        var e = new double[3]; e[axis] = 1;
        double[] Cross(double[] a, double[] b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
        var u = Cross(n, e);
        return (u, Cross(n, u));
    }

    /// <summary>The Hessian of the height restricted to the tangent plane is −λ times that of F, where d = λ∇F at the point (Lagrange).</summary>
    private static GeometryPoint HeightPoint(Graph3DPoint position, (int Positive, int Negative, int Zero) inertia, string status, string text)
    {
        var kind = inertia.Zero > 0 ? "degenerate" : inertia.Positive == 2 ? "minimum" : inertia.Negative == 2 ? "maximum" : "saddle";
        var how = status == "exact" ? "the exact inertia" : "the numerical inertia";
        return new(position, kind, status, $"{text}: {kind} of the height, by {how} of its Hessian on the tangent plane (+{inertia.Positive}, −{inertia.Negative}, 0×{inertia.Zero}).");
    }

    private static SymbolicResult SweepCall(FunctionExpression call)
    {
        var names = Variables(call.Arguments[1], 3);
        var direction = ExactVector3(call.Arguments[2], "sweep direction");
        var (points, unresolved, notes) = SweepCriticalOf(call.Arguments[0], names, direction);
        if (unresolved is not null) return Report(SweepName, Ex.Sym("unresolved"), ApproximationStatus.Unverified, [unresolved, .. notes]);
        if (points.Count == 0) return Report(SweepName, None, ApproximationStatus.Exact, notes);
        var answer = Vector(points.Select(p => Vector([PointNode(p.Point.Position), Ex.Sym(p.Point.Kind), p.ExactHeight is { } h ? Ex.Rat(h) : Num(Round12(p.Height))])));
        var statuses = points.Select(static p => p.Point.Status == "exact" ? ApproximationStatus.Exact : ApproximationStatus.Numerical);
        return Report(SweepName, answer, ApproximationStatuses.Weakest(statuses), [.. points.Select(static p => p.Point.Detail), .. notes]);
    }
}
