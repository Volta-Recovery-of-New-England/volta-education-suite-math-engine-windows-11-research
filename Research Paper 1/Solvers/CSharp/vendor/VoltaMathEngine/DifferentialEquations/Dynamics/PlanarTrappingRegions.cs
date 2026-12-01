using System.Collections.Immutable;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Solving;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.DifferentialEquations.Dynamics;

/// <summary>A point of the plane with rational coordinates.</summary>
internal readonly record struct PlanePoint(Rational X, Rational Y)
{
    internal static PlanePoint Of(long x, long y) => new(new Rational(x, 1), new Rational(y, 1));
}

/// <summary>An open hole removed from a trapping region. Its closure must lie in the interior of the outer polygon.</summary>
internal abstract record RegionHole;

/// <summary>The interior of a simple polygon with rational vertices, in either orientation.</summary>
internal sealed record PolygonHole(ImmutableArray<PlanePoint> Vertices) : RegionHole;

/// <summary>
/// The open ellipse (p − c)ᵀ M (p − c) &lt; k with M = [[Mxx, Mxy], [Mxy, Myy]] positive definite and rational. The level k is fixed by a rational
/// point on the boundary, which is what makes the boundary rationally parametrizable.
/// </summary>
internal sealed record EllipseHole(PlanePoint Center, Rational Mxx, Rational Mxy, Rational Myy, PlanePoint BoundaryPoint) : RegionHole
{
    internal Rational Form(Rational wx, Rational wy) => Mxx * wx * wx + new Rational(2, 1) * Mxy * wx * wy + Myy * wy * wy;
    internal Rational Level => Form(BoundaryPoint.X - Center.X, BoundaryPoint.Y - Center.Y);
    internal Rational At(PlanePoint p) => Form(p.X - Center.X, p.Y - Center.Y);
}

/// <summary>A closed region: a simple polygon with rational vertices, in either orientation, with open holes removed.</summary>
internal sealed record PolygonRegion(ImmutableArray<PlanePoint> Outer, ImmutableArray<RegionHole> Holes);

/// <summary>
/// The Poincaré–Bendixson criterion on a polygonal region with polygonal or elliptic holes.
/// <para>
/// Positive invariance comes from Nagumo's theorem: a closed set is positively invariant for a locally Lipschitz field (every polynomial field
/// is one) when at every boundary point the field lies in the tangent cone. On a polygon edge with outward normal n this holds when F·n ≤ 0 on the
/// whole closed edge; at a vertex both adjacent edges then give F·n ≤ 0, which puts F in the tangent cone whether the vertex is convex or reflex.
/// On an elliptic hole the field must not point into the hole: ∇g·F ≥ 0 for g = (p − c)ᵀ M (p − c). The non-strict condition is what published
/// trapping regions need, since their corners are often tangencies.
/// </para>
/// <para>
/// Every sign is exact. An edge from p₀ to p₁ is p₀ + s(p₁ − p₀); with s = u/(1 + u) the half-open edge s ∈ [0, 1) becomes u ≥ 0, and
/// (1 + u)^N times the flux is a polynomial in u with the same sign, decided by real-root isolation; the end s = 1 is decided by substitution.
/// An ellipse through the rational point w₀ = p₀ − c is w₀ − 2 (w₀ᵀ M d) d / (dᵀ M d) for d = (1, t), t real, together with the point on the
/// vertical line through w₀; dᵀ M d is positive, so the flux numerator has the flux's sign.
/// </para>
/// </summary>
internal static partial class PlanarCriteria
{
    internal static CriterionVerdict PoincareBendixson(PolynomialVectorField field, PolygonRegion region, SignDomain parameters)
    {
        ArgumentNullException.ThrowIfNull(field);
        ArgumentNullException.ThrowIfNull(region);
        ArgumentNullException.ThrowIfNull(parameters);
        const string Name = PlanarHypotheses.PoincareBendixson;
        if (field.Dimension != 2) return NotPlanar(Name);

        if (ValidateRegion(region) is { } invalid)
        {
            var refused = new DynamicsCondition(PlanarHypotheses.RegionValid, DynamicsDisposition.Refused, AmpStatus.Exact, "exact geometry", invalid);
            return new(Name, refused with { Name = Name }, [refused]);
        }

        var hypotheses = new List<DynamicsCondition>
        {
            Proven(PlanarHypotheses.RegionValid, "exact geometry",
                "the outer polygon is simple and every hole's closure lies in its interior, disjoint from the other holes"),
            Proven(PlanarHypotheses.Compact, "closed and bounded", "a closed polygon with open holes removed is closed and bounded, hence compact"),
        };

        // Orient every polygon boundary so the region lies to its left: the outer polygon counter-clockwise, polygonal holes clockwise.
        var pieces = new List<(DynamicsCondition Condition, string Where)>();
        var outer = Oriented(region.Outer, counterClockwise: true);
        for (var i = 0; i < outer.Length; i++)
            pieces.Add((EdgeFlux(field, outer[i], outer[(i + 1) % outer.Length], parameters), $"outer edge {i + 1}"));
        for (var h = 0; h < region.Holes.Length; h++)
        {
            switch (region.Holes[h])
            {
                case PolygonHole polygon:
                    var hole = Oriented(polygon.Vertices, counterClockwise: false);
                    for (var i = 0; i < hole.Length; i++)
                        pieces.Add((EdgeFlux(field, hole[i], hole[(i + 1) % hole.Length], parameters), $"hole {h + 1}, edge {i + 1}"));
                    break;
                case EllipseHole ellipse:
                    pieces.Add((EllipseFlux(field, ellipse, parameters), $"hole {h + 1} (ellipse)"));
                    break;
            }
        }

        var blocker = pieces.FirstOrDefault(static p => p.Condition.Disposition is DynamicsDisposition.Failed)
            is { Condition: not null } failed ? failed : pieces.FirstOrDefault(static p => !p.Condition.IsProven);
        var flux = blocker.Condition is null
            ? Proven(PlanarHypotheses.BoundaryFlux, string.Join("; ", pieces.Select(static p => p.Condition.Route).Distinct()),
                $"the field points nowhere out of the region on any of the {pieces.Count} boundary pieces",
                AmpStatusRules.Weakest([.. pieces.Select(static p => p.Condition.Status)]))
            : blocker.Condition with { Name = PlanarHypotheses.BoundaryFlux, Detail = $"{blocker.Where}: {blocker.Condition.Detail}" };
        hypotheses.Add(flux);
        hypotheses.Add(flux.IsProven
            ? Proven(PlanarHypotheses.PositivelyInvariant, "Nagumo's theorem",
                "the field is polynomial, hence locally Lipschitz, and lies in the tangent cone at every boundary point, so the region is positively invariant",
                flux.Status)
            : flux with { Name = PlanarHypotheses.PositivelyInvariant, Detail = $"{PlanarHypotheses.BoundaryFlux}: {flux.Detail}" });
        hypotheses.Add(EquilibriumAbsence(field, (x, y) => Locate(region, new PlanePoint(x, y))));
        return Conclude(Name, hypotheses, "the region is compact, positively invariant and free of equilibria, so it contains a closed orbit");
    }

    // ---- boundary flux ----

    /// <summary>The sign of F·n on the closed edge from <paramref name="p0"/> to <paramref name="p1"/>, with n = (dy, −dx) pointing out of the region.</summary>
    private static DynamicsCondition EdgeFlux(PolynomialVectorField field, PlanePoint p0, PlanePoint p1, SignDomain parameters)
    {
        const string Name = PlanarHypotheses.BoundaryFlux;
        var (x, y) = (field.Variables[0], field.Variables[1]);
        var (dx, dy) = (p1.X - p0.X, p1.Y - p0.Y);
        var normalFlux = field.Components[0].Scale(dy).Subtract(field.Components[1].Scale(dx));
        var where = $"the edge from {Describe(p0)} to {Describe(p1)}";
        if (normalFlux.IsZero)
            return Proven(Name, "identically zero", $"the field is tangent to {where} everywhere");

        var u = FreshSymbol(field, parameters);
        var us = PolynomialVectorField.Variable(u);
        var one = PolynomialVectorField.Constant(Rational.One);
        // With s = u/(1 + u): (1 + u)·x(s) = x₀ + x₁u, and likewise for y.
        var nx = PolynomialVectorField.Constant(p0.X).Add(us.Scale(p1.X));
        var ny = PolynomialVectorField.Constant(p0.Y).Add(us.Scale(p1.Y));
        var numerator = Homogenize(normalFlux, x, y, nx, ny, one.Add(us));
        var domain = parameters.With(x, VariableSign.Any).With(y, VariableSign.Any).With(u, VariableSign.NonNegative);
        var open = ExactSign.DecideOrCertify(numerator, domain, static c => c is SignClass.Zero or SignClass.Negative or SignClass.NonPositive);
        var end = ExactSign.DecideOrCertify(PolynomialVectorField.Substitute(normalFlux, Point(x, y, p1)), domain, static c => c is SignClass.Zero or SignClass.Negative or SignClass.NonPositive);
        return Judge(Name, open, end, nonPositive: true, where, $"{where} (its end {Describe(p1)})", "outward normal flux");
    }

    /// <summary>The sign of (M w)·F, half of ∇g·F, on the boundary of an elliptic hole; it must be nonnegative so the field does not enter the hole.</summary>
    private static DynamicsCondition EllipseFlux(PolynomialVectorField field, EllipseHole ellipse, SignDomain parameters)
    {
        const string Name = PlanarHypotheses.BoundaryFlux;
        var (x, y) = (field.Variables[0], field.Variables[1]);
        var wx = PolynomialVectorField.Variable(x).Subtract(PolynomialVectorField.Constant(ellipse.Center.X));
        var wy = PolynomialVectorField.Variable(y).Subtract(PolynomialVectorField.Constant(ellipse.Center.Y));
        var gradientX = wx.Scale(ellipse.Mxx).Add(wy.Scale(ellipse.Mxy));
        var gradientY = wx.Scale(ellipse.Mxy).Add(wy.Scale(ellipse.Myy));
        var flux = gradientX.Multiply(field.Components[0]).Add(gradientY.Multiply(field.Components[1]));
        var where = $"the ellipse about {Describe(ellipse.Center)} through {Describe(ellipse.BoundaryPoint)}";
        if (flux.IsZero)
            return Proven(Name, "identically zero", $"the field is tangent to every level set of the quadratic form, including {where}");

        var t = FreshSymbol(field, parameters);
        var ts = PolynomialVectorField.Variable(t);
        var (w0x, w0y) = (ellipse.BoundaryPoint.X - ellipse.Center.X, ellipse.BoundaryPoint.Y - ellipse.Center.Y);
        var two = new Rational(2, 1);
        var denominator = PolynomialVectorField.Constant(ellipse.Mxx).Add(ts.Scale(two * ellipse.Mxy)).Add(ts.Power(2).Scale(ellipse.Myy));
        var (lx, ly) = (ellipse.Mxx * w0x + ellipse.Mxy * w0y, ellipse.Mxy * w0x + ellipse.Myy * w0y);
        var line = PolynomialVectorField.Constant(lx).Add(ts.Scale(ly));
        var nx = denominator.Scale(ellipse.BoundaryPoint.X).Subtract(line.Scale(two));
        var ny = denominator.Scale(ellipse.BoundaryPoint.Y).Subtract(line.Multiply(ts).Scale(two));
        var numerator = Homogenize(flux, x, y, nx, ny, denominator);
        var domain = parameters.With(x, VariableSign.Any).With(y, VariableSign.Any).With(t, VariableSign.Any);
        var arc = ExactSign.DecideOrCertify(numerator, domain, static c => c is SignClass.Zero or SignClass.Positive or SignClass.NonNegative);
        // The point the parametrization misses is the limit of the arc as t → ±∞, so a sign proven for every t already holds there by continuity; this
        // check cannot change a verdict and is kept only as a direct statement about that point.
        var vertical = new PlanePoint(ellipse.BoundaryPoint.X, ellipse.BoundaryPoint.Y - two * ly / ellipse.Myy);
        var point = ExactSign.DecideOrCertify(PolynomialVectorField.Substitute(flux, Point(x, y, vertical)), domain, static c => c is SignClass.Zero or SignClass.Positive or SignClass.NonNegative);
        return Judge(Name, arc, point, nonPositive: false, where, $"{where} (its point {Describe(vertical)})", "flux out of the hole");
    }

    /// <summary>Σ c·rest·X^i·Y^j·D^(N−i−j) over the terms c·rest·x^i·y^j of <paramref name="h"/>, with N its degree in x and y.</summary>
    private static SparsePolynomial Homogenize(SparsePolynomial h, string x, string y, SparsePolynomial nx, SparsePolynomial ny, SparsePolynomial denominator)
    {
        var degree = h.Terms.Keys.Max(m => Exponent(m, x) + Exponent(m, y));
        var result = SparsePolynomial.Zero;
        foreach (var (monomial, coefficient) in h.Terms)
        {
            var i = Exponent(monomial, x);
            var j = Exponent(monomial, y);
            var rest = monomial.Exponents.Where(p => !string.Equals(p.Key, x, StringComparison.OrdinalIgnoreCase) && !string.Equals(p.Key, y, StringComparison.OrdinalIgnoreCase))
                .ToDictionary(static p => p.Key, static p => p.Value, StringComparer.OrdinalIgnoreCase);
            result = result.Add(SparsePolynomial.FromTerm(new PolynomialMonomial(rest), coefficient)
                .Multiply(nx.Power(i)).Multiply(ny.Power(j)).Multiply(denominator.Power(degree - i - j)));
        }
        return result;
    }

    private static DynamicsCondition Judge(string name, SignDecision main, SignDecision extra, bool nonPositive, string where, string extraWhere, string what)
    {
        bool Allowed(SignDecision d) => nonPositive ? d.IsNonPositive : d.IsNonNegative;
        var wanted = nonPositive ? "nonpositive" : "nonnegative";
        if (Allowed(main) && Allowed(extra))
            return Proven(name, main.Route, $"the {what} is {wanted} on {where}", AmpStatusRules.Weakest(main.Status, extra.Status));
        foreach (var (decision, part) in new[] { (main, where), (extra, extraWhere) })
        {
            if (Allowed(decision) || !decision.IsDecided) continue;
            return new(name, DynamicsDisposition.Failed, AmpStatus.Exact, decision.Route, $"the {what} is {decision.Class} on {part}, not {wanted}: {decision.Detail}");
        }
        var open = main.IsDecided ? extra : main;
        return new(name, DynamicsDisposition.Unknown, AmpStatus.Formal, open.Route, $"the sign of the {what} on {where} is undecided: {open.Detail}");
    }

    // ---- geometry ----

    private enum Placement { Outside, Boundary, Inside }

    /// <summary>Null when the point is strictly outside the closed region; otherwise where in it the point lies.</summary>
    private static string? Locate(PolygonRegion region, PlanePoint p)
    {
        var outer = Place(region.Outer, p);
        if (outer == Placement.Outside) return null;
        foreach (var hole in region.Holes)
        {
            var removed = hole switch
            {
                PolygonHole polygon => Place(polygon.Vertices, p) == Placement.Inside,
                EllipseHole ellipse => ellipse.At(p) < ellipse.Level,
                _ => false,
            };
            if (removed) return null;
        }
        return outer == Placement.Boundary ? " (on the outer boundary)" : "";
    }

    /// <summary>Why the region is not admissible, or null when it is.</summary>
    private static string? ValidateRegion(PolygonRegion region)
    {
        if (PolygonProblem(region.Outer) is { } outerProblem) return $"the outer polygon {outerProblem}";
        var outerEdges = Edges(region.Outer).ToList();
        for (var h = 0; h < region.Holes.Length; h++)
        {
            var label = $"hole {h + 1}";
            switch (region.Holes[h])
            {
                case PolygonHole polygon:
                    if (PolygonProblem(polygon.Vertices) is { } problem) return $"{label} {problem}";
                    if (Edges(polygon.Vertices).Any(e => outerEdges.Any(o => SegmentsMeet(e.A, e.B, o.A, o.B))))
                        return $"{label} meets the outer boundary";
                    if (Place(region.Outer, polygon.Vertices[0]) != Placement.Inside) return $"{label} is not inside the outer polygon";
                    break;
                case EllipseHole ellipse:
                    if (!(ellipse.Mxx > Rational.Zero) || !(ellipse.Mxx * ellipse.Myy - ellipse.Mxy * ellipse.Mxy > Rational.Zero))
                        return $"{label} has a quadratic form that is not positive definite";
                    if (ellipse.Level == Rational.Zero) return $"{label} has its boundary point at its centre";
                    if (outerEdges.Any(o => !SegmentMissesEllipse(o.A, o.B, ellipse))) return $"{label} meets the outer boundary";
                    if (Place(region.Outer, ellipse.Center) != Placement.Inside) return $"{label} is not inside the outer polygon";
                    break;
                default:
                    return $"{label} is of an unsupported kind";
            }
            for (var k = 0; k < h; k++)
                if (HolesOverlap(region.Holes[k], region.Holes[h]) is { } overlap) return $"holes {k + 1} and {h + 1} {overlap}";
        }
        return null;
    }

    private static string? HolesOverlap(RegionHole first, RegionHole second)
    {
        switch (first, second)
        {
            case (PolygonHole a, PolygonHole b):
                if (Edges(a.Vertices).Any(e => Edges(b.Vertices).Any(f => SegmentsMeet(e.A, e.B, f.A, f.B)))) return "have meeting boundaries";
                return Place(a.Vertices, b.Vertices[0]) != Placement.Outside || Place(b.Vertices, a.Vertices[0]) != Placement.Outside ? "overlap" : null;
            case (PolygonHole a, EllipseHole e): return PolygonEllipseOverlap(a, e);
            case (EllipseHole e, PolygonHole a): return PolygonEllipseOverlap(a, e);
            default: return "are both ellipses, whose disjointness is not decided here";
        }

        static string? PolygonEllipseOverlap(PolygonHole polygon, EllipseHole ellipse)
        {
            if (Edges(polygon.Vertices).Any(e => !SegmentMissesEllipse(e.A, e.B, ellipse))) return "have meeting boundaries";
            return Place(polygon.Vertices, ellipse.Center) != Placement.Outside || ellipse.At(polygon.Vertices[0]) <= ellipse.Level ? "overlap" : null;
        }
    }

    /// <summary>Why the vertex list is not a simple polygon of positive area, or null.</summary>
    private static string? PolygonProblem(ImmutableArray<PlanePoint> vertices)
    {
        if (vertices.IsDefault || vertices.Length < 3) return "needs at least three vertices";
        var edges = Edges(vertices).ToList();
        if (edges.Any(static e => e.A == e.B)) return "has a repeated vertex";
        if (SignedDoubleArea(vertices) == Rational.Zero) return "has zero area";
        var n = edges.Count;
        for (var i = 0; i < n; i++)
            for (var j = i + 1; j < n; j++)
            {
                var adjacent = j == i + 1 || (i == 0 && j == n - 1);
                if (adjacent)
                {
                    // Consecutive edges share one vertex; they must not fold back along each other.
                    var (first, second) = j == i + 1 ? (edges[i], edges[j]) : (edges[j], edges[i]);
                    var (d1x, d1y) = (first.B.X - first.A.X, first.B.Y - first.A.Y);
                    var (d2x, d2y) = (second.B.X - second.A.X, second.B.Y - second.A.Y);
                    if (d1x * d2y - d1y * d2x == Rational.Zero && d1x * d2x + d1y * d2y < Rational.Zero) return "folds back on itself";
                }
                else if (SegmentsMeet(edges[i].A, edges[i].B, edges[j].A, edges[j].B)) return "is not simple: two of its edges meet";
            }
        return null;
    }

    private static IEnumerable<(PlanePoint A, PlanePoint B)> Edges(ImmutableArray<PlanePoint> vertices)
    {
        for (var i = 0; i < vertices.Length; i++) yield return (vertices[i], vertices[(i + 1) % vertices.Length]);
    }

    private static Rational SignedDoubleArea(ImmutableArray<PlanePoint> vertices) =>
        Edges(vertices).Aggregate(Rational.Zero, static (sum, e) => sum + (e.A.X * e.B.Y - e.B.X * e.A.Y));

    private static ImmutableArray<PlanePoint> Oriented(ImmutableArray<PlanePoint> vertices, bool counterClockwise) =>
        (SignedDoubleArea(vertices) > Rational.Zero) == counterClockwise ? vertices : [.. vertices.Reverse()];

    private static int Orientation(PlanePoint a, PlanePoint b, PlanePoint c) =>
        ((b.X - a.X) * (c.Y - a.Y) - (b.Y - a.Y) * (c.X - a.X)).Numerator.Sign;

    private static bool OnSegment(PlanePoint a, PlanePoint b, PlanePoint p) =>
        Orientation(a, b, p) == 0
        && p.X >= Min(a.X, b.X) && p.X <= Max(a.X, b.X) && p.Y >= Min(a.Y, b.Y) && p.Y <= Max(a.Y, b.Y);

    /// <summary>Whether the closed segments ab and cd share a point.</summary>
    private static bool SegmentsMeet(PlanePoint a, PlanePoint b, PlanePoint c, PlanePoint d)
    {
        var (o1, o2, o3, o4) = (Orientation(a, b, c), Orientation(a, b, d), Orientation(c, d, a), Orientation(c, d, b));
        if (o1 * o2 < 0 && o3 * o4 < 0) return true;
        return OnSegment(a, b, c) || OnSegment(a, b, d) || OnSegment(c, d, a) || OnSegment(c, d, b);
    }

    /// <summary>Where a point lies relative to a closed simple polygon, by exact crossing count.</summary>
    private static Placement Place(ImmutableArray<PlanePoint> vertices, PlanePoint p)
    {
        var inside = false;
        foreach (var (a, b) in Edges(vertices))
        {
            if (OnSegment(a, b, p)) return Placement.Boundary;
            if ((a.Y > p.Y) != (b.Y > p.Y) && p.X < a.X + (p.Y - a.Y) * (b.X - a.X) / (b.Y - a.Y)) inside = !inside;
        }
        return inside ? Placement.Inside : Placement.Outside;
    }

    /// <summary>
    /// Whether the closed segment ab lies strictly outside the closed ellipse: the quadratic form along a + s(b − a) is A s² + B s + C with A &gt; 0,
    /// so its minimum on [0, 1] is at the clamped vertex −B/(2A), computed exactly.
    /// </summary>
    private static bool SegmentMissesEllipse(PlanePoint a, PlanePoint b, EllipseHole ellipse)
    {
        var (wx, wy) = (a.X - ellipse.Center.X, a.Y - ellipse.Center.Y);
        var (dx, dy) = (b.X - a.X, b.Y - a.Y);
        var quadratic = ellipse.Form(dx, dy);
        var linear = new Rational(2, 1) * (ellipse.Mxx * wx * dx + ellipse.Mxy * (wx * dy + wy * dx) + ellipse.Myy * wy * dy);
        var s = -linear / (new Rational(2, 1) * quadratic);
        s = s < Rational.Zero ? Rational.Zero : s > Rational.One ? Rational.One : s;
        return ellipse.Form(wx + s * dx, wy + s * dy) > ellipse.Level;
    }

    private static Rational Min(Rational a, Rational b) => a < b ? a : b;
    private static Rational Max(Rational a, Rational b) => a > b ? a : b;

    private static Dictionary<string, Rational> Point(string x, string y, PlanePoint p) =>
        new(StringComparer.OrdinalIgnoreCase) { [x] = p.X, [y] = p.Y };

    private static string Describe(PlanePoint p) => $"({PolynomialRealRoots.Describe(p.X)}, {PolynomialRealRoots.Describe(p.Y)})";
}
