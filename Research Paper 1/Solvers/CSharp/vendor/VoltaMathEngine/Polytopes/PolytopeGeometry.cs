using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Polytopes;

/// <summary>
/// Metric questions answered exactly: volume by a pulling triangulation (checked against a second triangulation from another apex), Minkowski
/// sums, mixed volumes by an exact polynomial fit (checked by the facet-sum formula), cross-sections with Simpson's rule, distance and
/// penetration depth through the Minkowski difference, orthographic projections and Schlegel diagrams. Areas and distances in a tilted plane
/// are reported squared, which keeps them rational.
/// </summary>
internal static class PolytopeGeometry
{
    // ---- triangulation and volume -------------------------------------------------------------------------------------------------------------

    /// <summary>The pulling triangulation of a face from a chosen apex; each simplex is a list of vertex indices.</summary>
    public static List<int[]> Pulling(FaceLattice lattice, ulong face, int dim, Func<ulong, int> apexOf)
    {
        var bits = FaceLattice.Bits(face);
        if (dim == 0) return [[bits[0]]];
        var apex = apexOf(face);
        var result = new List<int[]>();
        foreach (var (mask, d) in lattice.Faces)
        {
            if (d != dim - 1 || (mask & face) != mask || (mask >> apex & 1) != 0) continue;
            foreach (var s in Pulling(lattice, mask, d, apexOf)) result.Add([apex, .. s]);
        }
        return result;
    }

    private static int Lowest(ulong mask) => FaceLattice.Bits(mask)[0];
    private static int Highest(ulong mask) => FaceLattice.Bits(mask)[^1];

    /// <summary>|det(v1 − v0, …, vd − v0)| / d!.</summary>
    public static Q5 SimplexVolume(IReadOnlyList<Q5[]> s)
    {
        var d = s.Count - 1;
        var det = ExactLinear.Determinant(Enumerable.Range(1, d).Select(i => ExactLinear.Sub(s[i], s[0])).ToList()).Abs;
        long fact = 1;
        for (var i = 2; i <= d; i++) fact *= i;
        return det / Q5.Of(fact);
    }

    /// <summary>The volume of a full-dimensional polytope; two pulling triangulations from different apices must agree, or volume-mismatch is raised.</summary>
    public static Q5 Volume(ExactPolytope p)
    {
        if (!p.IsFullDimensional) throw new PolytopeRefusal(PolytopeCodes.InvalidArgument, $"The polytope is {p.Dimension}-dimensional in R^{p.Ambient}; its {p.Ambient}-volume is 0.");
        if (p.Dimension == 1) return p.Vertices[^1][0] - p.Vertices[0][0];
        var lattice = p.Lattice();
        var all = lattice.Faces[^1].Mask;
        var first = Sum(p, Pulling(lattice, all, p.Dimension, Lowest));
        var second = Sum(p, Pulling(lattice, all, p.Dimension, Highest));
        CheckVolume(first, second);
        return first;
    }

    public static void CheckVolume(Q5 first, Q5 second)
    {
        if (first != second) throw new PolytopeRefusal(PolytopeCodes.VolumeMismatch, $"Two triangulations give volumes {first} and {second}.");
    }

    public static Q5 Sum(ExactPolytope p, IEnumerable<int[]> simplices)
        => simplices.Aggregate(Q5.Zero, (acc, s) => acc + SimplexVolume(s.Select(i => p.Vertices[i]).ToList()));

    /// <summary>The volume of the projection of a k-dimensional point set onto the given k coordinates.</summary>
    public static Q5 ProjectedVolume(IReadOnlyList<Q5[]> points, IReadOnlyList<int> coordinates)
    {
        var projected = ExactPolytope.FromVertices(points.Select(v => coordinates.Select(c => v[c]).ToArray()).ToList());
        return projected.IsFullDimensional ? Volume(projected) : Q5.Zero;
    }

    // ---- Minkowski sums and mixed volumes -----------------------------------------------------------------------------------------------------

    public static ExactPolytope MinkowskiSum(ExactPolytope a, ExactPolytope b, Q5 scaleA, Q5 scaleB)
        => ExactPolytope.FromVertices(a.Vertices.SelectMany(u => b.Vertices.Select(v => ExactLinear.Add(ExactLinear.Scale(u, scaleA), ExactLinear.Scale(v, scaleB)))).ToList());

    /// <summary>
    /// The mixed volumes V(A,…,A,B,…,B) in dimension 2 or 3, from vol(A + tB) = Σ C(d, i) V_i t^i fitted exactly at t = 0..d and checked at
    /// t = d + 1. In dimension 3 the two middle values are checked again by the facet-sum formula V(A,A,B) = (1/3) Σ_F h_B(u_F) area(F).
    /// </summary>
    public static Q5[] MixedVolumes(ExactPolytope a, ExactPolytope b)
    {
        var d = a.Ambient;
        if (d is < 2 or > 3) throw new PolytopeRefusal(PolytopeCodes.VolumeDimension, $"Mixed volumes are provided in dimensions 2 and 3, not {d}.");
        var values = Enumerable.Range(0, d + 2).Select(t => t == 0 ? Volume(a) : Volume(MinkowskiSum(a, b, Q5.One, Q5.Of(t)))).ToArray();
        var coefficients = Interpolate(Enumerable.Range(0, d + 1).Select(t => Q5.Of(t)).ToArray(), values[..(d + 1)]);
        var check = Evaluate(coefficients, Q5.Of(d + 1));
        if (check != values[d + 1]) throw new PolytopeRefusal(PolytopeCodes.FitInconsistent, $"The cubic fit predicts {check} at t = {d + 1}, but the volume there is {values[d + 1]}.");
        var mixed = coefficients.Select((c, i) => c / Q5.Of(ExactLinear.Binomial(d, i))).ToArray();
        if (mixed[d] != Volume(b)) throw new PolytopeRefusal(PolytopeCodes.FitInconsistent, $"The leading coefficient {mixed[d]} is not vol(B) = {Volume(b)}.");
        if (d == 3)
        {
            CheckFit(mixed[1], FacetSum(a, b), "V(A,A,B)");
            CheckFit(mixed[2], FacetSum(b, a), "V(A,B,B)");
        }
        return mixed;
    }

    /// <summary>One inequality between mixed volumes, compared exactly: lhs ≥ rhs, and whether equality holds.</summary>
    public sealed record MixedInequality(string Name, string Statement, Q5 Left, Q5 Right)
    {
        public bool Holds => Left >= Right;
        public bool Equality => Left == Right;
    }

    /// <summary>
    /// The Alexandrov–Fenchel inequalities V_i² ≥ V_(i−1)·V_(i+1) and, in space, Minkowski's inequalities V_1³ ≥ V_0²·V_3 and
    /// V_2³ ≥ V_0·V_3², all compared exactly. In the plane V_1² ≥ V_0·V_2 is the Brunn–Minkowski inequality itself; in space
    /// Brunn–Minkowski follows from the two Minkowski inequalities, since vol(P + Q) = V_0 + 3V_1 + 3V_2 + V_3 ≥ (V_0^(1/3) + V_3^(1/3))³.
    /// A vector that is not a list of mixed volumes can fail them, which is what makes the check evidence.
    /// </summary>
    public static IReadOnlyList<MixedInequality> MixedVolumeInequalities(IReadOnlyList<Q5> v)
    {
        var d = v.Count - 1;
        if (d is < 2 or > 3) throw new PolytopeRefusal(PolytopeCodes.VolumeDimension, $"The inequalities are checked in dimensions 2 and 3, not {d}.");
        var list = new List<MixedInequality>();
        for (var i = 1; i < d; i++)
            list.Add(new("Alexandrov–Fenchel", $"V{i}² ≥ V{i - 1}·V{i + 1}", v[i] * v[i], v[i - 1] * v[i + 1]));
        if (d == 3)
        {
            list.Add(new("Minkowski", "V1³ ≥ V0²·V3", v[1] * v[1] * v[1], v[0] * v[0] * v[3]));
            list.Add(new("Minkowski", "V2³ ≥ V0·V3²", v[2] * v[2] * v[2], v[0] * v[3] * v[3]));
        }
        return list;
    }

    public static void CheckFit(Q5 fitted, Q5 facetSum, string what)
    {
        if (fitted != facetSum) throw new PolytopeRefusal(PolytopeCodes.FitInconsistent, $"{what} is {fitted} from the fit but {facetSum} from the facet-sum formula.");
    }

    /// <summary>V(A,A,B) = (1/3) Σ_F h_B(a_F) · area_k(F) / |a_F,k|, where area_k is the area of F projected along a coordinate k with a_F,k ≠ 0.</summary>
    public static Q5 FacetSum(ExactPolytope a, ExactPolytope b)
    {
        var sum = Q5.Zero;
        for (var i = 0; i < a.Facets.Count; i++)
        {
            var normal = a.Facets[i].A;
            var k = Array.FindIndex(normal, x => !x.IsZero);
            var coords = Enumerable.Range(0, 3).Where(c => c != k).ToArray();
            var area = ProjectedVolume(a.Incidence[i].Select(j => a.Vertices[j]).ToList(), coords);
            var support = b.Vertices.Select(v => ExactLinear.Dot(normal, v)).Max();
            sum += support * area / normal[k].Abs;
        }
        return sum / Q5.Of(3);
    }

    /// <summary>Coefficients c_0..c_n of the polynomial through (x_i, y_i), by Newton's divided differences.</summary>
    public static Q5[] Interpolate(Q5[] x, Q5[] y)
    {
        var n = x.Length;
        var dd = (Q5[])y.Clone();
        for (var j = 1; j < n; j++)
            for (var i = n - 1; i >= j; i--) dd[i] = (dd[i] - dd[i - 1]) / (x[i] - x[i - j]);
        var poly = new Q5[n];
        Array.Fill(poly, Q5.Zero);
        for (var i = n - 1; i >= 0; i--)
        {
            // poly = poly·(t − x_i) + dd_i
            var next = new Q5[n];
            Array.Fill(next, Q5.Zero);
            for (var k = 0; k < n - 1; k++) { next[k + 1] += poly[k]; next[k] -= poly[k] * x[i]; }
            next[0] += dd[i];
            poly = next;
        }
        return poly;
    }

    public static Q5 Evaluate(Q5[] c, Q5 t)
    {
        var s = Q5.Zero;
        for (var i = c.Length - 1; i >= 0; i--) s = s * t + c[i];
        return s;
    }

    // ---- cross-sections ----------------------------------------------------------------------------------------------------------------------

    public sealed record Section(Q5[][] Vertices, Q5 ProjectedArea, Rational AreaSquared, int Coordinate);

    /// <summary>
    /// The section of a 3-polytope by n·x = c: the edge crossings, their hull, and the squared area, area² = area_k² |n|² / n_k² with area_k the area
    /// projected along a coordinate k with n_k ≠ 0. A plane that misses the polytope or only touches it is refused with its code.
    /// </summary>
    public static Section CrossSection(ExactPolytope p, Q5[] normal, Q5 c)
    {
        if (p.Ambient != 3 || !p.IsFullDimensional) throw new PolytopeRefusal(PolytopeCodes.Dimension, "Cross-sections are provided for full-dimensional polytopes in R^3.");
        if (normal.All(x => x.IsZero)) throw new PolytopeRefusal(PolytopeCodes.DegenerateNormal, "The plane normal is the zero vector.");
        var side = p.Vertices.Select(v => (ExactLinear.Dot(normal, v) - c).Sign).ToArray();
        if (side.All(s => s > 0) || side.All(s => s < 0)) throw new PolytopeRefusal(PolytopeCodes.SectionEmpty, "The plane misses the polytope.");
        if (side.All(s => s >= 0) || side.All(s => s <= 0))
        {
            var on = Enumerable.Range(0, side.Length).Where(i => side[i] == 0).Select(i => p.Vertices[i]).ToList();
            var dim = ExactPolytope.FromVertices(on).Dimension;
            throw new PolytopeRefusal($"{PolytopeCodes.Touching}:{(dim == 0 ? "vertex" : dim == 1 ? "edge" : "face")}", $"The plane meets the polytope only in a {(dim == 0 ? "vertex" : dim == 1 ? "edge" : "face")}.");
        }
        var points = new List<Q5[]>();
        for (var i = 0; i < side.Length; i++) if (side[i] == 0) points.Add(p.Vertices[i]);
        foreach (var (i, j) in p.Lattice().Edges)
        {
            if (side[i] * side[j] >= 0) continue;
            var a = p.Vertices[i];
            var b = p.Vertices[j];
            var t = (c - ExactLinear.Dot(normal, a)) / ExactLinear.Dot(normal, ExactLinear.Sub(b, a));
            points.Add(ExactLinear.Add(a, ExactLinear.Scale(ExactLinear.Sub(b, a), t)));
        }
        var polygon = ExactPolytope.FromVertices(points);
        var k = Array.FindIndex(normal, x => !x.IsZero);
        var coords = Enumerable.Range(0, 3).Where(x => x != k).ToArray();
        var projectedArea = ProjectedVolume(polygon.Vertices, coords);
        var n2 = ExactLinear.Dot(normal, normal);
        var squared = projectedArea * projectedArea * n2 / (normal[k] * normal[k]);
        if (!squared.IsRational) throw new PolytopeRefusal(PolytopeCodes.AlgebraicField, "The squared area is not rational.");
        return new Section(polygon.Vertices, projectedArea, squared.A, k);
    }

    /// <summary>
    /// The volume by Simpson's rule on sections perpendicular to n, applied between consecutive vertex levels, where the projected section area is a
    /// polynomial of degree at most 2 and Simpson's rule is exact. vol = Σ ∫ area_k(c) dc / |n_k|. A disagreement with the volume raises simpson-mismatch.
    /// </summary>
    public static (Q5 Simpson, Q5 Volume, List<(Q5 Level, Q5 ProjectedArea)> Slices) Simpson(ExactPolytope p, Q5[] normal)
    {
        if (normal.All(x => x.IsZero)) throw new PolytopeRefusal(PolytopeCodes.DegenerateNormal, "The direction is the zero vector.");
        var levels = p.Vertices.Select(v => ExactLinear.Dot(normal, v)).Distinct().OrderBy(x => x).ToList();
        var k = Array.FindIndex(normal, x => !x.IsZero);
        var slices = new List<(Q5, Q5)>();
        Q5 Area(Q5 level)
        {
            try { return CrossSection(p, normal, level).ProjectedArea; }
            catch (PolytopeRefusal r) when (r.Code.StartsWith(PolytopeCodes.Touching, StringComparison.Ordinal) || r.Code == PolytopeCodes.SectionEmpty) { return Q5.Zero; }
        }
        var total = Q5.Zero;
        for (var i = 0; i + 1 < levels.Count; i++)
        {
            var lo = levels[i];
            var hi = levels[i + 1];
            var mid = (lo + hi) / Q5.Of(2);
            var (a0, am, a1) = (Area(lo), Area(mid), Area(hi));
            slices.Add((lo, a0)); slices.Add((mid, am));
            if (i + 2 == levels.Count) slices.Add((hi, a1));
            total += (hi - lo) / Q5.Of(6) * (a0 + Q5.Of(4) * am + a1);
        }
        total /= normal[k].Abs;
        var volume = Volume(p);
        CheckSimpson(total, volume);
        return (total, volume, slices);
    }

    public static void CheckSimpson(Q5 simpson, Q5 volume)
    {
        if (simpson != volume) throw new PolytopeRefusal(PolytopeCodes.SimpsonMismatch, $"Simpson's rule gives {simpson}, the volume is {volume}.");
    }

    // ---- collision ----------------------------------------------------------------------------------------------------------------------------

    public enum Contact { Separated, Touching, Penetrating }

    /// <summary>
    /// Distance or penetration depth between A and B + offset through D = A − (B + offset). The origin outside D gives the squared distance: the
    /// least squared norm of the origin's projection onto the affine hull of a face of D (from an affine basis of the face) that lies in D. The origin
    /// inside D gives the squared depth min b²/|a|² over the facets of D. On the boundary the bodies touch.
    /// </summary>
    public static (Contact Kind, Q5 Squared, ExactPolytope Difference) Collide(ExactPolytope a, ExactPolytope b, Q5[] offset)
    {
        var diff = ExactPolytope.FromVertices(a.Vertices.SelectMany(u => b.Vertices.Select(v => ExactLinear.Sub(u, ExactLinear.Add(v, offset)))).ToList());
        if (!diff.IsFullDimensional) throw new PolytopeRefusal(PolytopeCodes.Dimension, "The Minkowski difference is not full-dimensional.");
        var origin = Enumerable.Repeat(Q5.Zero, diff.Ambient).ToArray();
        if (diff.InInterior(origin))
            return (Contact.Penetrating, diff.Facets.Select(f => f.B * f.B / ExactLinear.Dot(f.A, f.A)).Min(), diff);
        if (diff.Contains(origin)) return (Contact.Touching, Q5.Zero, diff);
        Q5? best = null;
        foreach (var (mask, dim) in diff.Lattice().Faces)
        {
            if (dim < 0 || dim >= diff.Dimension) continue;
            var q = NearestOnAffineHull(FaceLattice.Bits(mask).Select(i => diff.Vertices[i]).ToList());
            if (!diff.Contains(q)) continue;
            var d2 = ExactLinear.Dot(q, q);
            if (best is null || d2 < best.Value) best = d2;
        }
        return (Contact.Separated, best!.Value, diff);
    }

    /// <summary>
    /// Witness points for the contact: for separated or touching bodies, a point of A and a point of B + offset whose difference is the nearest point q
    /// of D = A − (B + offset) to the origin (q = 0 when touching), found by writing q as a convex combination of vertices of the smallest face of D
    /// that holds it, each vertex being some u − (v + offset). For penetrating bodies, the shortest translation of B that brings them to touching:
    /// the point of D's boundary nearest the origin, on the facet with the least b²/|a|².
    /// </summary>
    public static (Q5[]? OnA, Q5[]? OnB, Q5[] Vector) ContactWitness(ExactPolytope a, ExactPolytope b, Q5[] offset)
    {
        var pairs = new Dictionary<string, (int U, int V)>();
        var points = new List<Q5[]>();
        for (var i = 0; i < a.Vertices.Length; i++)
            for (var j = 0; j < b.Vertices.Length; j++)
            {
                var x = ExactLinear.Sub(a.Vertices[i], ExactLinear.Add(b.Vertices[j], offset));
                if (pairs.TryAdd(ExactLinear.Key(x), (i, j))) points.Add(x);
            }
        var diff = ExactPolytope.FromVertices(points);
        if (!diff.IsFullDimensional) throw new PolytopeRefusal(PolytopeCodes.Dimension, "The Minkowski difference is not full-dimensional.");
        var origin = Enumerable.Repeat(Q5.Zero, diff.Ambient).ToArray();
        if (diff.InInterior(origin))
        {
            var facet = diff.Facets.MinBy(f => f.B * f.B / ExactLinear.Dot(f.A, f.A))!;
            return (null, null, ExactLinear.Scale(facet.A, facet.B / ExactLinear.Dot(facet.A, facet.A)));
        }
        var target = origin;
        if (!diff.Contains(origin))
        {
            Q5? best = null;
            foreach (var (mask, dim) in diff.Lattice().Faces)
            {
                if (dim < 0 || dim >= diff.Dimension) continue;
                var q = NearestOnAffineHull(FaceLattice.Bits(mask).Select(i => diff.Vertices[i]).ToList());
                if (!diff.Contains(q)) continue;
                var d2 = ExactLinear.Dot(q, q);
                if (best is null || d2 < best.Value) { best = d2; target = q; }
            }
        }
        foreach (var (mask, dim) in diff.Lattice().Faces.OrderBy(f => f.Dim))
        {
            if (dim < 0 || dim >= diff.Dimension) continue;
            var face = FaceLattice.Bits(mask).Select(i => diff.Vertices[i]).ToList();
            if (Barycentric(face, dim, target) is not { } weights) continue;
            var onA = Enumerable.Repeat(Q5.Zero, a.Ambient).ToArray();
            var onB = (Q5[])offset.Clone();
            foreach (var (k, w) in weights)
            {
                var (u, v) = pairs[ExactLinear.Key(face[k])];
                onA = ExactLinear.Add(onA, ExactLinear.Scale(a.Vertices[u], w));
                onB = ExactLinear.Add(onB, ExactLinear.Scale(b.Vertices[v], w));
            }
            return (onA, onB, target);
        }
        throw new PolytopeRefusal(PolytopeCodes.WitnessMismatch, "No face of the Minkowski difference holds its point nearest the origin.");
    }

    /// <summary>Raises witness-mismatch unless the points lie in A and B + offset and their squared distance is the computed one.</summary>
    public static void CheckWitness(ExactPolytope a, ExactPolytope b, Q5[] offset, Q5[] onA, Q5[] onB, Q5 squared)
    {
        var d = ExactLinear.Sub(onA, onB);
        if (!a.Contains(onA) || !b.Contains(ExactLinear.Sub(onB, offset)) || ExactLinear.Dot(d, d) != squared)
            throw new PolytopeRefusal(PolytopeCodes.WitnessMismatch, $"The witness points ({string.Join(", ", onA)}) and ({string.Join(", ", onB)}) are not in the bodies at squared distance {squared}.");
    }

    /// <summary>Weights λ ≥ 0 summing to 1 with Σ λₖ pₖ = t, over dim + 1 affinely independent points of a face, or null when t is not in it.</summary>
    internal static List<(int Index, Q5 Weight)>? Barycentric(IReadOnlyList<Q5[]> face, int dim, Q5[] t)
    {
        var tried = 0;
        foreach (var subset in ExactLinear.Subsets(face.Count, dim + 1))
        {
            if (++tried > 200_000) throw new PolytopeRefusal(PolytopeCodes.SizeCapExceeded, "The search for barycentric weights exceeded 200000 subsets.");
            var p0 = face[subset[0]];
            var basis = subset.Skip(1).Select(k => ExactLinear.Sub(face[k], p0)).ToList();
            if (ExactLinear.Rank(basis, t.Length) != dim) continue;
            var gram = basis.Select(u => basis.Select(v => ExactLinear.Dot(u, v)).ToArray()).ToList();
            var r = ExactLinear.Sub(t, p0);
            var mu = dim == 0 ? [] : ExactLinear.Solve(gram, basis.Select(u => ExactLinear.Dot(u, r)).ToList());
            if (mu is null) continue;
            var back = (Q5[])p0.Clone();
            for (var k = 0; k < dim; k++) back = ExactLinear.Add(back, ExactLinear.Scale(basis[k], mu[k]));
            if (ExactLinear.Key(back) != ExactLinear.Key(t)) return null;
            var first = mu.Aggregate(Q5.One, (s, m) => s - m);
            if (first.Sign < 0 || mu.Any(m => m.Sign < 0)) continue;
            return [(subset[0], first), .. subset.Skip(1).Select((k, i) => (k, mu[i]))];
        }
        return null;
    }

    /// <summary>The point of the affine hull of the points nearest the origin, from an affine basis of the hull and its normal equations.</summary>
    public static Q5[] NearestOnAffineHull(IReadOnlyList<Q5[]> points)
    {
        var p0 = points[0];
        var basis = new List<Q5[]>();
        foreach (var p in points.Skip(1))
        {
            var u = ExactLinear.Sub(p, p0);
            if (ExactLinear.Rank([.. basis, u], p0.Length) > basis.Count) basis.Add(u);
        }
        if (basis.Count == 0) return p0;
        var gram = basis.Select(u => basis.Select(v => ExactLinear.Dot(u, v)).ToArray()).ToList();
        var rhs = basis.Select(u => -ExactLinear.Dot(u, p0)).ToList();
        var lambda = ExactLinear.Solve(gram, rhs)!;
        var q = (Q5[])p0.Clone();
        for (var i = 0; i < basis.Count; i++) q = ExactLinear.Add(q, ExactLinear.Scale(basis[i], lambda[i]));
        return q;
    }

    // ---- projections and Schlegel diagrams -----------------------------------------------------------------------------------------------------

    /// <summary>The images under x ↦ M x and their hull; projection-singular when the image is not of full dimension.</summary>
    public static (List<Q5[]> Images, ExactPolytope Hull) Project(ExactPolytope p, IReadOnlyList<Q5[]> rows)
    {
        var images = p.Vertices.Select(v => rows.Select(r => ExactLinear.Dot(r, v)).ToArray()).ToList();
        var hull = ExactPolytope.FromVertices(images);
        if (!hull.IsFullDimensional) throw new PolytopeRefusal(PolytopeCodes.ProjectionSingular, $"The image is {hull.Dimension}-dimensional in R^{rows.Count}.");
        return (images, hull);
    }

    /// <summary>The orthogonal projection along u onto the hyperplane u·x = 0: x − (x·u / u·u) u.</summary>
    public static (List<Q5[]> Distinct, ExactPolytope Hull) ProjectAlong(ExactPolytope p, Q5[] u)
    {
        var uu = ExactLinear.Dot(u, u);
        if (uu.IsZero) throw new PolytopeRefusal(PolytopeCodes.DegenerateNormal, "The direction is the zero vector.");
        var keys = new HashSet<string>();
        var images = p.Vertices.Select(v => ExactLinear.Sub(v, ExactLinear.Scale(u, ExactLinear.Dot(v, u) / uu))).Where(x => keys.Add(ExactLinear.Key(x))).ToList();
        return (images, ExactPolytope.FromVertices(images));
    }

    public sealed record Schlegel(Q5[] Center, List<Q5[]> Images, List<(int A, int B)> Edges, List<Q5> CellVolumes, Q5 FacetVolume, int Coordinate);

    /// <summary>
    /// The Schlegel diagram through a facet: each vertex v goes to c + λ(v − c) on the facet hyperplane, with c beyond that facet only. The other
    /// facets become cells; their (d−1)-volumes, measured along a coordinate k with a_k ≠ 0, must add up to the facet's, or tiling-mismatch is raised.
    /// </summary>
    public static Schlegel SchlegelDiagram(ExactPolytope p, int facet, Q5[]? center)
    {
        if (!p.IsFullDimensional) throw new PolytopeRefusal(PolytopeCodes.InvalidArgument, "A Schlegel diagram needs a full-dimensional polytope.");
        var f = p.Facets[facet];
        if (center is null)
        {
            var vs = p.Incidence[facet].Select(i => p.Vertices[i]).ToList();
            var c0 = Enumerable.Range(0, p.Ambient).Select(j => vs.Aggregate(Q5.Zero, (s, v) => s + v[j]) / Q5.Of(vs.Count)).ToArray();
            var s = Q5.One;
            for (var g = 0; g < p.Facets.Count; g++)
            {
                if (g == facet) continue;
                var rate = ExactLinear.Dot(p.Facets[g].A, f.A);
                if (rate.Sign > 0) { var limit = (p.Facets[g].B - ExactLinear.Dot(p.Facets[g].A, c0)) / rate / Q5.Of(2); if (limit < s) s = limit; }
            }
            center = ExactLinear.Add(c0, ExactLinear.Scale(f.A, s));
        }
        for (var g = 0; g < p.Facets.Count; g++)
        {
            var beyond = ExactLinear.Dot(p.Facets[g].A, center) > p.Facets[g].B;
            if (beyond != (g == facet)) throw new PolytopeRefusal(PolytopeCodes.BadCenter, "The center must lie beyond the chosen facet and beneath every other facet.");
        }
        var images = p.Vertices.Select(v =>
        {
            var lambda = (f.B - ExactLinear.Dot(f.A, center)) / ExactLinear.Dot(f.A, ExactLinear.Sub(v, center));
            return ExactLinear.Add(center, ExactLinear.Scale(ExactLinear.Sub(v, center), lambda));
        }).ToList();
        var k = Array.FindIndex(f.A, x => !x.IsZero);
        var coords = Enumerable.Range(0, p.Ambient).Where(x => x != k).ToArray();
        var cells = Enumerable.Range(0, p.Facets.Count).Where(g => g != facet).Select(g => ProjectedVolume(p.Incidence[g].Select(i => images[i]).ToList(), coords)).ToList();
        var facetVolume = ProjectedVolume(p.Incidence[facet].Select(i => p.Vertices[i]).ToList(), coords);
        CheckTiling(cells, facetVolume);
        return new Schlegel(center, images, p.Lattice().Edges.ToList(), cells, facetVolume, k);
    }

    public static void CheckTiling(IReadOnlyList<Q5> cells, Q5 facetVolume)
    {
        var sum = cells.Aggregate(Q5.Zero, (s, v) => s + v);
        if (sum != facetVolume) throw new PolytopeRefusal(PolytopeCodes.TilingMismatch, $"The cells add up to {sum}, the facet's volume is {facetVolume}.");
    }
}
