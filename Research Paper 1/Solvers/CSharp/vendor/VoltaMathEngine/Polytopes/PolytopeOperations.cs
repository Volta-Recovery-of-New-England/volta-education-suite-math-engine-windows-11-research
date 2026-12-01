using System.Collections.Immutable;
using System.Globalization;
using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Polytopes;

/// <summary>
/// Calculator calls for exact polytopes. A polytope argument is a list of points, vector(vector(x, y, z), …), or a family name such as cube or
/// icosahedron. Every coordinate is an integer, a fraction or a + b·sqrt(5); a decimal is refused, because a rounded coordinate changes the
/// combinatorics. Every result is computed in exact arithmetic over Q(√5) and checked by an identity that can fail (Euler, the diamond property,
/// two triangulations, Dehn–Sommerville, the bipolar, a tiling, reciprocity); a failed check is reported with its code, never hidden.
/// </summary>
internal static class PolytopeOperations
{
    internal const string HullName = "polytope-hull";
    internal const string InequalityName = "polytope-from-inequalities";
    internal const string LatticeName = "polytope-face-lattice";
    internal const string HVectorName = "polytope-h-vector";
    internal const string CyclicName = "cyclic-polytope";
    internal const string UpperBoundName = "upper-bound-theorem";
    internal const string StackedName = "stacked-polytope";
    internal const string BalinskiName = "balinski-connectivity";
    internal const string SteinitzName = "steinitz-realization";
    internal const string PolarName = "polar-polytope";
    internal const string FamilyName = "polytope-family";
    internal const string BirkhoffName = "birkhoff-polytope";
    internal const string PermutahedronName = "permutahedron";
    internal const string ZonotopeName = "zonotope";
    internal const string SchlegelName = "schlegel-diagram";
    internal const string ProjectName = "polytope-projection";
    internal const string TriangulationsName = "polygon-triangulations";
    internal const string ShellingName = "polytope-shelling";
    internal const string MinkowskiName = "minkowski-sum";
    internal const string MixedVolumeName = "mixed-volume";
    internal const string VolumeName = "polytope-volume";
    internal const string EhrhartName = "ehrhart-polynomial";
    internal const string BrionName = "brion-formula";
    internal const string RigidityName = "framework-rigidity";
    internal const string DehnName = "dehn-invariant";
    internal const string CollideName = "polytope-collision";
    internal const string SectionName = "polytope-section";
    internal const string SimpsonName = "polytope-simpson-volume";

    /// <summary>The most entries listed in a note before the list is summarized.</summary>
    private const int ListedLimit = 24;

    internal static ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =>
    [
        (HullName, "The convex hull of points, exactly: vertices, facet inequalities and the f-vector: polytope(vector(vector(0,0,0), vector(1,0,0), …)) or polytope(cube)", (e, _) => Guard(e, HullName, "polytope", 1, 1, Hull)),
        (InequalityName, "The polytope {x : A x ≤ b} from the rows of A and the entries of b, with its vertices: hpolytope(vector(vector(1,0), …), vector(1, …))", (e, _) => Guard(e, InequalityName, "hpolytope", 2, 2, FromInequalities)),
        (LatticeName, "The face lattice of a polytope with the Euler relation and the diamond property checked: facelattice(P)", (e, _) => Guard(e, LatticeName, "facelattice", 1, 1, Lattice)),
        (HVectorName, "The h- and g-vectors of a simplicial polytope or of an f-vector, with Dehn–Sommerville and the g-theorem: hvector(P) or hvector(vector(f0, f1, …), d)", (e, _) => Guard(e, HVectorName, "hvector", 1, 2, HVector)),
        (CyclicName, "The cyclic polytope C(n, d) on the moment curve, with neighborliness checked: cyclicpolytope(n, d)", (e, _) => Guard(e, CyclicName, "cyclicpolytope", 2, 2, CyclicPolytope)),
        (UpperBoundName, "The Upper Bound Theorem: the largest f-vector of a d-polytope with n vertices, or a check of a polytope against it: ubt(n, d) or ubt(P)", (e, _) => Guard(e, UpperBoundName, "ubt", 1, 2, UpperBound)),
        (StackedName, "The d-simplex stacked k times, with the Lower Bound Theorem facet count checked: stacked(d, k); or a pyramid over one facet of P: stacked(P, facet) or stacked(P, facet, step)", (e, _) => Guard(e, StackedName, "stacked", 2, 3, StackedPolytope)),
        (BalinskiName, "The vertex connectivity of a polytope's graph, at least d by Balinski's theorem: balinski(P)", (e, _) => Guard(e, BalinskiName, "balinski", 1, 1, Balinski)),
        (SteinitzName, "Steinitz's conditions (planar, 3-connected) and an exact Tutte drawing, for a 3-polytope or an edge list: steinitz(P) or steinitz(vector(vector(1,2), …), graph), with an optional convex polygon for the outer face last", (e, _) => Guard(e, SteinitzName, "steinitz", 1, 3, Steinitz)),
        (PolarName, "The polar polytope, with the bipolar and the reversed f-vector checked: polypolar(P) or polypolar(P, centroid)", (e, _) => Guard(e, PolarName, "polypolar", 1, 2, Polar)),
        (FamilyName, "A named polytope with its catalogued f-vector checked: polyfamily(icosahedron)", (e, _) => Guard(e, FamilyName, "polyfamily", 1, 1, Family)),
        (BirkhoffName, "The Birkhoff polytope of doubly stochastic n×n matrices: birkhoff(n)", (e, _) => Guard(e, BirkhoffName, "birkhoff", 1, 1, Birkhoff)),
        (PermutahedronName, "The permutahedron, the hull of the permutations of (1, …, n): permutahedron(n)", (e, _) => Guard(e, PermutahedronName, "permutahedron", 1, 1, Permutahedron)),
        (ZonotopeName, "The zonotope Σ [0, gᵢ] of generator vectors: zonotope(vector(vector(1,0,0), …))", (e, _) => Guard(e, ZonotopeName, "zonotope", 1, 1, Zonotope)),
        (SchlegelName, "The Schlegel diagram of a polytope through a facet, with the cells checked to tile it: schlegel(P) or schlegel(P, facet)", (e, _) => Guard(e, SchlegelName, "schlegel", 1, 2, SchlegelDiagram)),
        (ProjectName, "The image of a polytope under the linear map with the given rows: polyproject(P, vector(vector(1,0,0), vector(0,1,0)))", (e, _) => Guard(e, ProjectName, "polyproject", 2, 2, Project)),
        (TriangulationsName, "The triangulations of a convex n-gon and their secondary polytope (the associahedron): triangulations(n)", (e, _) => Guard(e, TriangulationsName, "triangulations", 1, 1, Triangulations)),
        (ShellingName, "A shelling of the boundary of a simplicial polytope, with the h-vector read from it: shelling(P)", (e, _) => Guard(e, ShellingName, "shelling", 1, 1, Shelling)),
        (MinkowskiName, "The Minkowski sum P + Q: minkowski(P, Q)", (e, _) => Guard(e, MinkowskiName, "minkowski", 2, 2, Minkowski)),
        (MixedVolumeName, "The mixed volumes V(P,…,P,Q,…,Q) in dimension 2 or 3 from vol(P + tQ): mixedvolume(P, Q)", (e, _) => Guard(e, MixedVolumeName, "mixedvolume", 2, 2, MixedVolume)),
        (VolumeName, "The exact volume of a full-dimensional polytope from two triangulations that must agree: polyvolume(P)", (e, _) => Guard(e, VolumeName, "polyvolume", 1, 1, Volume)),
        (EhrhartName, "The Ehrhart polynomial (or quasi-polynomial) counting lattice points in tP, with reciprocity checked: ehrhart(P)", (e, _) => Guard(e, EhrhartName, "ehrhart", 1, 1, Ehrhart)),
        (BrionName, "Brion's formula Σ z^x over the lattice points, from the vertex cones, at a rational point: brion(P, vector(z1, …))", (e, _) => Guard(e, BrionName, "brion", 2, 2, Brion)),
        (RigidityName, "The rank of the rigidity matrix of a polytope's edge framework or of joints and bars: rigidity(P) or rigidity(vector(points), vector(vector(1,2), …))", (e, _) => Guard(e, RigidityName, "rigidity", 1, 2, Rigidity)),
        (DehnName, "The Dehn invariant of a 3-polytope, decided exactly when the dihedral angles allow: dehn(P)", (e, _) => Guard(e, DehnName, "dehn", 1, 1, Dehn)),
        (CollideName, "The squared distance or squared penetration depth between P and Q moved by an offset: collide(P, Q) or collide(P, Q, vector(dx, dy, dz))", (e, _) => Guard(e, CollideName, "collide", 2, 3, Collide)),
        (SectionName, "The section of a 3-polytope by the plane n·x = c, with its squared area: polysection(P, vector(n1, n2, n3), c)", (e, _) => Guard(e, SectionName, "polysection", 3, 3, Section)),
        (SimpsonName, "The volume of a 3-polytope by Simpson's rule on sections perpendicular to n, exact between vertex levels: polysimpson(P, vector(n1, n2, n3))", (e, _) => Guard(e, SimpsonName, "polysimpson", 2, 2, Simpson)),
    ];

    private sealed class Stop(string code, string message) : Exception(message)
    {
        public string Code { get; } = code;
    }

    private static SymbolicResult Guard(ExpressionNode expression, string operation, string call, int minimum, int maximum, Func<FunctionExpression, SymbolicResult> handler)
    {
        if (expression is not FunctionExpression f || f.Name != call || f.Arguments.Length < minimum || f.Arguments.Length > maximum)
            return SymbolicResult.Failed($"The {operation} operation expects {call} with {(minimum == maximum ? minimum.ToString(CultureInfo.InvariantCulture) : $"{minimum} to {maximum}")} arguments.", operation);
        if (f.Arguments.Any(ContainsDecimal))
            return Refused(operation, PolytopeCodes.FloatInputRejected, "A decimal was given. Polytope coordinates are exact: write integers, fractions such as 1/3, or a + b*sqrt(5).");
        try { return handler(f); }
        catch (Stop stop) { return Refused(operation, stop.Code, stop.Message); }
        catch (PolytopeRefusal refusal) { return Refused(operation, refusal.Code, refusal.Message); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            return SymbolicResult.Failed($"refused: {ex.Message}", operation);
        }
    }

    private static SymbolicResult Refused(string operation, string code, string text) => SymbolicResult.Failed($"{code}: {text}", operation);

    private static SymbolicResult Report(string operation, ExpressionNode answer, IEnumerable<string> notes)
        => ApproximationOperations.Report(operation, answer, ApproximationStatus.Exact, notes.Where(n => !string.IsNullOrWhiteSpace(n)).Distinct(StringComparer.Ordinal));

    private static bool ContainsDecimal(ExpressionNode node)
        => node is LiteralExpression { LiteralKind: LiteralKind.Decimal } || node.Children.Any(ContainsDecimal);

    // ---- argument reading --------------------------------------------------------------------------------------------------------------------------

    private static string? Word(ExpressionNode node) => node is SymbolExpression { Name: var name } ? name.ToLowerInvariant() : null;

    /// <summary>A family name; a name that starts with digits, such as 24cell, is read by the parser as 24·cell and is put back together.</summary>
    private static string? FamilyWord(ExpressionNode node)
        => Word(node) ?? (node is BinaryExpression { Left: var left, Right: SymbolExpression { Name: var rest } } && Ex.TryRational(left, out var number) && number.Denominator.IsOne && number.Numerator.Sign > 0
            ? $"{number.Numerator}{rest.ToLowerInvariant()}" : null);

    private static IReadOnlyList<ExpressionNode> Entries(ExpressionNode node, string what)
        => node is FunctionExpression { Name: "vector", Arguments: var items } ? items : throw new Stop(PolytopeCodes.InvalidArgument, $"The {what} is given as vector(…).");

    /// <summary>An exact number in Q(√5): an integer, a fraction, sqrt(5), or a sum, difference, product or quotient of those.</summary>
    private static Q5 Number(ExpressionNode node, string what)
    {
        if (Ex.TryRational(node, out var r)) return new Q5(r);
        switch (node)
        {
            case FunctionExpression { Name: "sqrt", Arguments: [var radicand] } when Ex.TryRational(radicand, out var s) && s == new Rational(5, 1):
                return Q5.Sqrt5;
            case UnaryExpression { Operator: "-", Operand: var operand }:
                return -Number(operand, what);
            case UnaryExpression { Operator: "+", Operand: var operand }:
                return Number(operand, what);
            case BinaryExpression { Operator: var op, Left: var left, Right: var right } when op is "+" or "-" or "*" or "/":
                var a = Number(left, what);
                var b = Number(right, what);
                if (op == "/" && b.IsZero) throw new Stop(PolytopeCodes.InvalidArgument, $"The {what} divides by zero.");
                return op switch { "+" => a + b, "-" => a - b, "*" => a * b, _ => a / b };
        }
        throw new Stop(PolytopeCodes.InvalidArgument, $"The {what} must be an exact number: an integer, a fraction, or a + b*sqrt(5).");
    }

    private static int Whole(ExpressionNode node, string what, int minimum, int maximum)
    {
        if (!Ex.TryRational(node, out var r) || !r.Denominator.IsOne || r.Numerator < minimum || r.Numerator > maximum)
            throw new Stop(PolytopeCodes.InvalidArgument, $"The {what} must be a whole number from {minimum} to {maximum}.");
        return (int)r.Numerator;
    }

    private static Q5[] Point(ExpressionNode node, string what)
    {
        var items = Entries(node, what);
        return items.Select((x, i) => Number(x, $"coordinate {i + 1} of the {what}")).ToArray();
    }

    private static List<Q5[]> Points(ExpressionNode node, string what)
    {
        var items = Entries(node, what);
        var points = items.Select((x, i) => Point(x, $"point {i + 1}")).ToList();
        if (points.Count == 0) throw new Stop(PolytopeCodes.Empty, $"The {what} is empty.");
        if (points.Any(p => p.Length != points[0].Length || p.Length == 0)) throw new Stop(PolytopeCodes.InvalidArgument, $"Every point of the {what} must have the same number of coordinates.");
        return points;
    }

    private static (int A, int B)[] EdgeList(ExpressionNode node, out int vertexCount, out int[] labels)
    {
        var raw = Entries(node, "edge list").Select((e, i) =>
        {
            var ends = Entries(e, $"edge {i + 1}");
            if (ends.Count != 2) throw new Stop(PolytopeCodes.InvalidArgument, $"Edge {i + 1} must have two ends.");
            return (Whole(ends[0], "vertex label", -1_000_000, 1_000_000), Whole(ends[1], "vertex label", -1_000_000, 1_000_000));
        }).ToList();
        if (raw.Any(e => e.Item1 == e.Item2)) throw new Stop(PolytopeCodes.InvalidArgument, "An edge joins a vertex to itself.");
        labels = raw.SelectMany(e => new[] { e.Item1, e.Item2 }).Distinct().Order().ToArray();
        var index = labels.Select((l, i) => (l, i)).ToDictionary(x => x.l, x => x.i);
        vertexCount = labels.Length;
        if (vertexCount > 64) throw new Stop(PolytopeCodes.SizeCapExceeded, "At most 64 vertices are accepted.");
        return raw.Select(e => (Math.Min(index[e.Item1], index[e.Item2]), Math.Max(index[e.Item1], index[e.Item2]))).Distinct().ToArray();
    }

    /// <summary>A polytope argument: a list of points, or a family name.</summary>
    private static ExactPolytope Body(ExpressionNode node, List<string> notes, string what = "polytope")
    {
        if (FamilyWord(node) is { } name) return NamedFamily(name, notes);
        var p = ExactPolytope.FromVertices(Points(node, $"points of the {what}"));
        notes.AddRange(p.Notes);
        return p;
    }

    /// <summary>The calls whose answer is a single polytope and can therefore be drawn as a solid on the 3D page.</summary>
    internal static readonly ImmutableHashSet<string> SolidCalls = ImmutableHashSet.Create(StringComparer.Ordinal, "polytope", "polyfamily", "polypolar", "minkowski");

    /// <summary>
    /// Reads input such as polyfamily(icosahedron) or polytope(vector(…)) as one exact polytope for drawing. Returns null when the input is not one of
    /// <see cref="SolidCalls"/>; otherwise the polytope, or the refusal text ("code: reason") when it cannot be built.
    /// </summary>
    internal static (ExactPolytope? Polytope, string? Refusal)? ReadSolid(ExpressionNode node)
    {
        if (node is not FunctionExpression { Name: var name, Arguments: var arguments } || !SolidCalls.Contains(name)) return null;
        var args = arguments.ToArray();
        try
        {
            if (ContainsDecimal(node)) throw new Stop(PolytopeCodes.FloatInputRejected, "Coordinates must be exact: integers, fractions or a + b*sqrt(5).");
            var notes = new List<string>();
            var expected = name == "minkowski" ? 2 : name == "polypolar" ? (args.Length is 1 or 2 ? args.Length : -1) : 1;
            if (args.Length != expected) throw new Stop(PolytopeCodes.InvalidArgument, $"{name} takes {(name == "minkowski" ? "two polytopes" : "one polytope")}.");
            var p = name switch
            {
                "minkowski" => PolytopeGeometry.MinkowskiSum(Body(args[0], notes), Body(args[1], notes), Q5.One, Q5.One),
                "polypolar" => Polarize(Body(args[0], notes), args.Length == 2 && Word(args[1]) == "centroid"),
                "polyfamily" when FamilyWord(args[0]) is { } family => NamedFamily(family, notes),
                "polyfamily" => throw new Stop(PolytopeCodes.InvalidArgument, "polyfamily takes a family name."),
                _ => Body(args[0], notes),
            };
            return (p, null);
        }
        catch (Stop ex) { return (null, $"{ex.Code}: {ex.Message}"); }
        catch (PolytopeRefusal ex) { return (null, $"{ex.Code}: {ex.Message}"); }

        static ExactPolytope Polarize(ExactPolytope p, bool recenter)
        {
            if (recenter) p = PolytopeCombinatorics.Translate(p, p.Centroid().Select(x => -x).ToArray());
            if (!p.IsFullDimensional || !p.InInterior(new Q5[p.Ambient].Select(_ => Q5.Zero).ToArray()))
                throw new Stop(PolytopeCodes.OriginNotInterior, "The polar needs the origin inside the polytope; add centroid as a second argument to move it there first.");
            return PolytopeCombinatorics.Polar(p);
        }
    }

    private static ExactPolytope NamedFamily(string name, List<string> notes)
    {
        var key = name.Replace("-", "").Replace("_", "");
        if (key is "snubcube" or "snubdodecahedron")
            throw new Stop(PolytopeCodes.AlgebraicField, $"The {name} has coordinates that are roots of a cubic, outside Q(√5), so it cannot be built exactly here.");
        if (key is "600cell" or "120cell")
            throw new Stop(PolytopeCodes.SizeCapExceeded, $"The {name} has {(key == "600cell" ? 120 : 600)} vertices; the face lattice holds at most 64.");
        var p = PolytopeCombinatorics.Family(name, out var familyNotes);
        notes.AddRange(familyNotes);
        notes.Add($"The f-vector of the {name} matches the catalogue.");
        return p;
    }

    // ---- result building ---------------------------------------------------------------------------------------------------------------------------

    private static ExpressionNode Value(Q5 x)
        => x.IsRational ? Ex.Rat(x.A) : x.A.Numerator.IsZero ? Ex.Mul(Ex.Rat(x.B), Ex.Fn("sqrt", Ex.Int(5))) : Ex.Add(Ex.Rat(x.A), Ex.Mul(Ex.Rat(x.B), Ex.Fn("sqrt", Ex.Int(5))));

    private static ExpressionNode Vector(IEnumerable<ExpressionNode> items)
    {
        var list = items.ToArray();
        return list.Length == 0 ? Ex.Fn("vector", Ex.Int(0)) : new FunctionExpression("vector", list);
    }

    private static ExpressionNode Integers(IEnumerable<long> values) => Vector(values.Select(Ex.Int));
    private static ExpressionNode Integers(IEnumerable<BigInteger> values) => Vector(values.Select(v => Ex.Rat(new Rational(v, 1))));
    private static ExpressionNode PointsNode(IEnumerable<Q5[]> points) => Vector(points.Select(p => Vector(p.Select(Value))));

    private static string Text(IEnumerable<long> values) => $"({string.Join(", ", values)})";
    private static string Text(IEnumerable<BigInteger> values) => $"({string.Join(", ", values)})";
    private static string Text(Q5[] point) => $"({string.Join(", ", point.Select(x => x.ToString()))})";

    private static string Listed(string label, IReadOnlyList<string> items)
        => items.Count <= ListedLimit ? $"{label}: {string.Join("; ", items)}." : $"{label}: {items.Count} in all; the first {ListedLimit} are {string.Join("; ", items.Take(ListedLimit))}.";

    private static string Inequality(Halfspace h, string relation = "≤")
    {
        var terms = new List<string>();
        for (var j = 0; j < h.A.Length; j++)
        {
            if (h.A[j].IsZero) continue;
            var c = h.A[j];
            var name = h.A.Length <= 3 ? "xyz"[j].ToString() : $"x{j + 1}";
            var coefficient = c == Q5.One ? "" : c == -Q5.One ? "−" : c.IsRational ? c.ToString() : $"({c})";
            terms.Add(coefficient + name);
        }
        return $"{string.Join(" + ", terms).Replace("+ −", "− ").Replace("+ -", "− ")} {relation} {h.B}";
    }

    private static List<string> Describe(ExactPolytope p, FaceLattice lattice)
    {
        var notes = new List<string>
        {
            $"A {p.Dimension}-dimensional polytope in R^{p.Ambient} with {p.Vertices.Length} vertices and {p.Facets.Count} facets.",
            $"f-vector {Text(lattice.FVector)}; the Euler relation holds{(lattice.Faces.Count <= 20_000 ? " and every interval of length two is a diamond" : "")}.",
            Listed("Vertices", p.Vertices.Select(Text).ToList()),
            Listed("Facets", p.Facets.Select(f => Inequality(f)).ToList()),
        };
        if (p.Equations.Count > 0) notes.Add(Listed("Affine hull", p.Equations.Select(e => Inequality(e, "=")).ToList()));
        return notes;
    }

    private static ExpressionNode FAnswer(FaceLattice lattice) => lattice.Dimension == 0 ? Integers([1L]) : Integers(lattice.FVector);

    private static FaceLattice Checked(ExactPolytope p)
    {
        var lattice = p.Lattice();
        lattice.Check();
        return lattice;
    }

    // ---- the polytope object and its face lattice --------------------------------------------------------------------------------------------------

    private static SymbolicResult Hull(FunctionExpression call)
    {
        var notes = new List<string>();
        var p = Body(call.Arguments[0], notes);
        var lattice = Checked(p);
        return Report(HullName, FAnswer(lattice), [.. Describe(p, lattice), .. notes, "The answer is the f-vector (f₀, f₁, …): the number of faces of each dimension below the polytope itself."]);
    }

    private static SymbolicResult FromInequalities(FunctionExpression call)
    {
        var rows = Points(call.Arguments[0], "rows of A");
        var rhs = Point(call.Arguments[1], "right side b");
        if (rhs.Length != rows.Count) throw new Stop(PolytopeCodes.InvalidArgument, $"A has {rows.Count} rows but b has {rhs.Length} entries.");
        var p = ExactPolytope.FromInequalities(rows.Select((a, i) => new Halfspace(a, rhs[i])).ToList());
        var lattice = Checked(p);
        var notes = Describe(p, lattice);
        var redundant = rows.Count - p.Facets.Count - 2 * p.Equations.Count;
        if (redundant > 0) notes.Add($"{redundant} of the {rows.Count} inequalities are redundant or implied.");
        notes.AddRange(p.Notes);
        notes.Add("The answer lists the vertices; the polytope is bounded and nonempty, both checked exactly.");
        return Report(InequalityName, PointsNode(p.Vertices), notes);
    }

    private static SymbolicResult Lattice(FunctionExpression call)
    {
        var notes = new List<string>();
        var p = Body(call.Arguments[0], notes);
        var lattice = Checked(p);
        var f = lattice.FVector;
        long alternating = 0;
        for (var k = 0; k < f.Length; k++) alternating += (k % 2 == 0 ? 1 : -1) * f[k];
        var result = new List<string>
        {
            $"{lattice.Faces.Count} faces in all, from the empty face to the polytope; f-vector {Text(f)}.",
            $"Euler: Σ (−1)^k f_k = {alternating} = 1 − (−1)^{p.Dimension}.",
            lattice.Faces.Count <= 20_000 ? "Diamond property: every interval of length two has exactly two middle faces." : "The diamond property was not checked: the lattice has more than 20000 faces.",
            $"The polytope is {(lattice.IsSimplicial ? "simplicial" : "not simplicial")} and {(lattice.IsSimple ? "simple" : "not simple")}.",
        };
        if (lattice.Faces.Count <= 80)
            for (var k = 1; k < p.Dimension; k++)
                result.Add(Listed($"{k}-faces by vertex numbers (1-based, in the vertex order)", lattice.Faces.Where(x => x.Dim == k).Select(x => "{" + string.Join(",", FaceLattice.Bits(x.Mask).Select(i => i + 1)) + "}").ToList()));
        result.Add(Listed("Vertices", p.Vertices.Select(Text).ToList()));
        return Report(LatticeName, FAnswer(lattice), [.. result, .. notes]);
    }

    // ---- f, h, g, the bound theorems ----------------------------------------------------------------------------------------------------------------

    private static SymbolicResult HVector(FunctionExpression call)
    {
        var notes = new List<string>();
        int d;
        long[] f;
        if (call.Arguments.Length == 2)
        {
            f = Entries(call.Arguments[0], "f-vector").Select((x, i) => (long)Whole(x, $"f_{i}", 0, int.MaxValue)).ToArray();
            d = Whole(call.Arguments[1], "dimension", 1, 30);
            if (f.Length != d) throw new Stop(PolytopeCodes.InvalidArgument, $"A {d}-polytope has an f-vector with {d} entries (f₀ … f_{d - 1}); {f.Length} were given.");
            FaceLattice.CheckEuler(d, f);
            var h0 = PolytopeCombinatorics.HFromF(d, f);
            PolytopeCombinatorics.CheckH(h0);
            var (holds, reason) = PolytopeCombinatorics.GTheorem(d, f);
            if (!holds) throw new Stop(PolytopeCodes.NotAnFVector, $"McMullen's conditions fail: {reason}");
            notes.Add("The g-theorem holds, so a simplicial polytope with this f-vector exists (Billera–Lee).");
        }
        else
        {
            var p = Body(call.Arguments[0], notes);
            var lattice = Checked(p);
            if (!lattice.IsSimplicial) throw new Stop(PolytopeCodes.NotSimplicial, "A facet has more than d vertices; the h-vector relations used here hold for simplicial polytopes.");
            d = p.Dimension;
            f = lattice.FVector;
            var (holds, reason) = PolytopeCombinatorics.GTheorem(d, f);
            if (!holds) throw new Stop(PolytopeCodes.NotAnFVector, $"The polytope's f-vector fails McMullen's conditions: {reason}");
            notes.Add("The g-theorem conditions hold, as they must for a simplicial polytope.");
        }
        var h = PolytopeCombinatorics.HFromF(d, f);
        PolytopeCombinatorics.CheckH(h);
        var g = PolytopeCombinatorics.GFromH(h);
        var back = PolytopeCombinatorics.FFromH(d, h);
        if (!back.SequenceEqual(f.Select(x => (BigInteger)x))) throw new Stop(PolytopeCodes.NotAnFVector, "Converting h back to f did not return the f-vector.");
        return Report(HVectorName, Integers(h), [
            $"f-vector {Text(f)}, h-vector {Text(h)}, g-vector {Text(g)}.",
            "Dehn–Sommerville: h_i = h_{d−i} for every i, checked; every h_i is nonnegative.",
            .. notes]);
    }

    private static SymbolicResult CyclicPolytope(FunctionExpression call)
    {
        var n = Whole(call.Arguments[0], "number of vertices n", 1, 16);
        var d = Whole(call.Arguments[1], "dimension d", 2, 6);
        var p = PolytopeCombinatorics.Cyclic(n, d);
        var lattice = Checked(p);
        var f = lattice.FVector;
        var bound = PolytopeCombinatorics.UbtFVector(n, d);
        if (!bound.SequenceEqual(f.Select(x => (BigInteger)x))) throw new Stop(PolytopeCodes.UbtExceeded, $"The cyclic polytope came out with f = {Text(f)}, not the Upper Bound Theorem value {Text(bound)}.");
        for (var k = 1; k <= d / 2; k++)
            if (f[k - 1] != ExactLinear.Binomial(n, k)) throw new Stop(PolytopeCodes.UbtExceeded, $"Not neighborly: f_{k - 1} = {f[k - 1]} is not C({n}, {k}).");
        return Report(CyclicName, Integers(f), [
            $"The vertices are (t, t², …, t^{d}) for t = 1, …, {n}.",
            $"Neighborly: every set of at most {d / 2} vertices spans a face, checked; the f-vector equals the Upper Bound Theorem value.",
            .. Describe(p, lattice).Skip(1)]);
    }

    private static SymbolicResult UpperBound(FunctionExpression call)
    {
        if (call.Arguments.Length == 2)
        {
            var n = Whole(call.Arguments[0], "number of vertices n", 1, 10_000);
            var d = Whole(call.Arguments[1], "dimension d", 1, 100);
            if (n < d + 1) throw new Stop(PolytopeCodes.TooFewVertices, $"A {d}-polytope needs at least {d + 1} vertices; n = {n}.");
            var bound = PolytopeCombinatorics.UbtFVector(n, d);
            return Report(UpperBoundName, Integers(bound), [
                $"Among {d}-polytopes with {n} vertices, the cyclic polytope C({n}, {d}) has the most faces of every dimension (McMullen, 1970).",
                $"The most facets is C(n − ⌊(d+1)/2⌋, n − d) + C(n − ⌊(d+2)/2⌋, n − d) = {PolytopeCombinatorics.UbtFacets(n, d)}.",
                $"{PolytopeCodes.UbtEqualityCase}: which polytopes attain the bound (the neighborly ones) is not decided here; the cyclic polytope is one."]);
        }
        var notes = new List<string>();
        var p = Body(call.Arguments[0], notes);
        var lattice = Checked(p);
        var f = lattice.FVector;
        if (f.Length == 0) throw new Stop(PolytopeCodes.DegenerateDimension, "A point has no proper faces to bound.");
        if (f[0] < p.Dimension + 1) throw new Stop(PolytopeCodes.TooFewVertices, "The polytope has fewer than d + 1 vertices.");
        PolytopeCombinatorics.CheckUbt(p.Dimension, f);
        var max = PolytopeCombinatorics.UbtFVector((int)f[0], p.Dimension);
        var equal = max.SequenceEqual(f.Select(x => (BigInteger)x));
        return Report(UpperBoundName, Integers(f), [
            $"f-vector {Text(f)}; the bound for {f[0]} vertices in dimension {p.Dimension} is {Text(max)}, and no entry exceeds it.",
            equal ? "Every entry attains the bound." : "Some entry is below the bound.",
            NeighborlyNote(p.Dimension, lattice),
            .. notes]);
    }

    private static SymbolicResult StackedPolytope(FunctionExpression call)
    {
        if (!Ex.TryRational(call.Arguments[0], out _)) return StackOnFacet(call);
        if (call.Arguments.Length != 2) throw new Stop(PolytopeCodes.InvalidArgument, "stacked(d, k) takes two whole numbers; a step is given only with a polytope, as in stacked(P, facet, step).");
        var d = Whole(call.Arguments[0], "dimension d", 2, 6);
        var k = Whole(call.Arguments[1], "number of stackings k", 0, 20);
        var p = PolytopeCombinatorics.Stacked(d, k);
        var lattice = Checked(p);
        var f = lattice.FVector;
        var lbt = PolytopeCombinatorics.LbtFacets(p.Vertices.Length, d);
        if (f[^1] != lbt) throw new Stop(PolytopeCodes.StackFailed, $"The stacked polytope has {f[^1]} facets, not the Lower Bound Theorem value {lbt}.");
        return Report(StackedName, Integers(f), [
            $"The standard {d}-simplex with a new vertex placed just beyond a facet {k} time{(k == 1 ? "" : "s")}; each placement is checked to see exactly one facet.",
            $"Lower Bound Theorem: a simplicial {d}-polytope with n vertices has at least (d − 1)n − (d + 1)(d − 2) facets, here {lbt}, and the stacked polytope attains it.",
            .. Describe(p, lattice).Skip(1)]);
    }

    private static string NeighborlyNote(int d, FaceLattice lattice)
    {
        var k = lattice.Neighborliness;
        var n = lattice.VertexCount;
        var reach = k < d ? $"; some set of {k + 1} vertices does not span a face, so it is not {k + 1}-neighborly" : "";
        var verdict = k >= d / 2 ? $"so it is neighborly (⌊d/2⌋ = {d / 2})" : $"so it is not neighborly, which needs ⌊d/2⌋ = {d / 2}";
        var simplicial = lattice.IsSimplicial ? " For a simplicial polytope, being neighborly is the same as attaining the Upper Bound Theorem." : "";
        return $"It is {k}-neighborly: every set of {k} of its {n} vertices spans a face{reach}, {verdict}.{simplicial}";
    }

    private static SymbolicResult StackOnFacet(FunctionExpression call)
    {
        var notes = new List<string>();
        var p = Body(call.Arguments[0], notes);
        if (!p.IsFullDimensional) throw new Stop(PolytopeCodes.StackFailed, $"The polytope has dimension {p.Dimension} in a space of dimension {p.Ambient}, so it has no facet to stack beyond.");
        var j = Whole(call.Arguments[1], "facet number", 1, p.Facets.Count) - 1;
        Q5? step = call.Arguments.Length == 3 ? Number(call.Arguments[2], "step") : null;
        var r = PolytopeCombinatorics.StackFacet(p, j, step);
        var keys = p.Vertices.Select(ExactLinear.Key).ToHashSet();
        var apex = r.Vertices.First(v => !keys.Contains(ExactLinear.Key(v)));
        var ridges = Enumerable.Range(0, p.Facets.Count).Count(g => g != j && PolytopeCombinatorics.IsRidge(p, j, g));
        var lattice = Checked(r);
        var before = Checked(p).FVector;
        return Report(StackedName, Integers(lattice.FVector), [
            $"A new vertex {Text(apex)} placed beyond facet {j + 1} ({Inequality(p.Facets[j])}) along its normal, at step {(step is { } s ? s.ToString() : PolytopeCombinatorics.StackStep(p, j, FacetCentroid(p, j)).ToString())} from the facet's vertex centroid{(step is null ? ", chosen below half of every bound that keeps it beneath the other facets" : "")}.",
            $"It is beyond facet {j + 1} only, so that facet is replaced by {ridges} new facets, one over each of its ridges, and the other {p.Facets.Count - 1} survive: the f-vector goes from {Text(before)} to {Text(lattice.FVector)}, checked.",
            lattice.IsSimplicial ? "The result is simplicial." : "The result is not simplicial.",
            .. Describe(r, lattice).Skip(1), .. notes]);
    }

    private static Q5[] FacetCentroid(ExactPolytope p, int facet)
    {
        var vs = p.Incidence[facet].Select(i => p.Vertices[i]).ToList();
        return Enumerable.Range(0, p.Ambient).Select(k => vs.Aggregate(Q5.Zero, (s, v) => s + v[k]) / Q5.Of(vs.Count)).ToArray();
    }

    // ---- graphs: Balinski and Steinitz ------------------------------------------------------------------------------------------------------------

    private static SymbolicResult Balinski(FunctionExpression call)
    {
        var notes = new List<string>();
        var p = Body(call.Arguments[0], notes);
        var lattice = Checked(p);
        var adj = lattice.Graph();
        var k = PolytopeGraphs.Connectivity(adj);
        PolytopeGraphs.CheckBalinski(p.Dimension, k);
        return Report(BalinskiName, Ex.Int(k), [
            $"The graph has {p.Vertices.Length} vertices and {lattice.Edges.Count()} edges; removing fewer than {k} vertices never disconnects it, and some {k} do.",
            $"Balinski's theorem: the graph of a d-polytope is d-connected; here d = {p.Dimension} ≤ {k}.",
            .. notes]);
    }

    private static SymbolicResult Steinitz(FunctionExpression call)
    {
        var notes = new List<string>();
        List<int>[] adj;
        int[] outer;
        int[] labels;
        var isGraph = call.Arguments.Length >= 2 && Word(call.Arguments[1]) == "graph";
        var polygonIndex = isGraph ? 2 : 1;
        if (call.Arguments.Length > polygonIndex + 1) throw new Stop(PolytopeCodes.InvalidArgument, "steinitz takes a polytope, or an edge list and the word graph, then at most a polygon for the outer face.");
        if (isGraph)
        {
            if (Word(call.Arguments[1]) != "graph") throw new Stop(PolytopeCodes.InvalidArgument, "The second argument of steinitz is the word graph, marking the first as an edge list.");
            var edges = EdgeList(call.Arguments[0], out var n, out labels);
            adj = PolytopeGraphs.Adjacency(n, edges);
            PolytopeGraphs.SteinitzNecessary(adj);
            outer = FaceCycle(adj) ?? throw new Stop(PolytopeCodes.TutteCheckFailed, "No induced nonseparating cycle was found to serve as the outer face.");
            notes.Add($"{PolytopeCodes.NecessaryConditionsHold}: the graph is planar and 3-connected, so by Steinitz's theorem it is the graph of a 3-polytope.");
            notes.Add($"{PolytopeCodes.SteinitzLift}: lifting the drawing to 3D coordinates (Maxwell–Cremona) is not done here; the drawing below is the planar realization.");
        }
        else
        {
            var p = Body(call.Arguments[0], notes);
            if (p.Dimension != 3) throw new Stop(PolytopeCodes.Dimension, $"Steinitz's theorem is about 3-polytopes; this one is {p.Dimension}-dimensional.");
            var lattice = Checked(p);
            adj = lattice.Graph();
            PolytopeGraphs.SteinitzNecessary(adj);
            outer = CycleOrder(adj, p.Incidence[0]);
            labels = Enumerable.Range(1, p.Vertices.Length).ToArray();
            notes.Add("The graph is planar and 3-connected, as Steinitz's theorem requires of a 3-polytope.");
        }
        var given = call.Arguments.Length > polygonIndex;
        List<Q5[]> placed;
        if (given)
        {
            placed = Points(call.Arguments[polygonIndex], "outer polygon");
            if (placed.Count != outer.Length || placed[0].Length != 2)
                throw new Stop(PolytopeCodes.InvalidArgument, $"The outer face {{{string.Join(", ", outer.Select(i => labels[i]))}}} has {outer.Length} vertices, so the outer polygon must be {outer.Length} points in the plane, listed in that order.");
        }
        else placed = outer.Select((_, i) => new[] { Q5.Of(i), Q5.Of((long)i * i) }).ToList();
        var positions = PolytopeGraphs.Tutte(adj, outer, placed);
        return Report(SteinitzName, PointsNode(positions), [
            $"Tutte drawing: the outer face {{{string.Join(", ", outer.Select(i => labels[i]))}}} is fixed on {(given ? "the given polygon, checked to be strictly convex" : "the convex points (i, i²)")}, and every other vertex is the average of its neighbors, solved exactly.",
            "The drawing was checked: no two vertices coincide and no two edges cross.",
            $"The answer lists the positions of vertices {string.Join(", ", labels.Take(ListedLimit))}{(labels.Length > ListedLimit ? ", …" : "")} in that order.",
            .. notes]);
    }

    /// <summary>The vertices of a 3-polytope's facet in cyclic order along its edges.</summary>
    private static int[] CycleOrder(List<int>[] adj, int[] face)
    {
        var set = face.ToHashSet();
        var order = new List<int> { face[0] };
        var previous = -1;
        while (order.Count < face.Length)
        {
            var current = order[^1];
            var next = adj[current].First(u => set.Contains(u) && u != previous && !order.Contains(u));
            previous = current;
            order.Add(next);
        }
        return [.. order];
    }

    /// <summary>
    /// A face of the planar embedding of a 3-connected planar graph: by Tutte's theorem the faces are exactly the induced cycles whose removal leaves the
    /// graph connected. Cycles are tried shortest first, up to a step limit.
    /// </summary>
    private static int[]? FaceCycle(List<int>[] adj)
    {
        var n = adj.Length;
        long steps = 0;
        for (var length = 3; length <= n; length++)
            for (var s = 0; s < n; s++)
            {
                var found = Extend([s], length);
                if (found is not null) return found;
            }
        return null;

        int[]? Extend(List<int> path, int length)
        {
            if (++steps > 2_000_000) throw new Stop(PolytopeCodes.SizeCapExceeded, "The search for a face cycle exceeded 2000000 steps.");
            var last = path[^1];
            if (path.Count == length) return adj[last].Contains(path[0]) && IsFace(path) ? [.. path] : null;
            foreach (var u in adj[last])
            {
                if (u <= path[0] || path.Contains(u)) continue;
                // Keep the path chordless: u may touch only its predecessor among the path's vertices (and the start, to close the cycle).
                if (path.Take(path.Count - 1).Skip(1).Any(v => adj[u].Contains(v))) continue;
                path.Add(u);
                var r = Extend(path, length);
                path.RemoveAt(path.Count - 1);
                if (r is not null) return r;
            }
            return null;
        }

        bool IsFace(List<int> cycle)
        {
            var set = cycle.ToHashSet();
            for (var i = 0; i < cycle.Count; i++)
                for (var j = i + 2; j < cycle.Count; j++)
                    if (!(i == 0 && j == cycle.Count - 1) && adj[cycle[i]].Contains(cycle[j])) return false;
            var rest = Enumerable.Range(0, n).Where(v => !set.Contains(v)).ToList();
            if (rest.Count == 0) return true;
            var seen = new HashSet<int> { rest[0] };
            var queue = new Queue<int>([rest[0]]);
            while (queue.Count > 0)
                foreach (var u in adj[queue.Dequeue()])
                    if (!set.Contains(u) && seen.Add(u)) queue.Enqueue(u);
            return seen.Count == rest.Count;
        }
    }

    // ---- polarity and families -------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult Polar(FunctionExpression call)
    {
        var notes = new List<string>();
        var p = Body(call.Arguments[0], notes);
        if (call.Arguments.Length == 2)
        {
            if (Word(call.Arguments[1]) != "centroid") throw new Stop(PolytopeCodes.InvalidArgument, "The second argument of polypolar is the word centroid, to move the vertex centroid to the origin first.");
            var c = p.Centroid();
            p = PolytopeCombinatorics.Translate(p, c.Select(x => -x).ToArray());
            notes.Add($"The polytope was moved by −{Text(c)} so its vertex centroid is the origin.");
        }
        var polar = PolytopeCombinatorics.Polar(p);
        var lattice = Checked(polar);
        return Report(PolarName, PointsNode(polar.Vertices), [
            "P° = {y : x·y ≤ 1 for every x in P}; the facet a·x ≤ b of P gives the vertex a/b of P°.",
            $"The f-vector of P° is {Text(lattice.FVector)}, the reverse of P's, checked; the polar of P° has exactly P's vertices, checked.",
            .. Describe(polar, lattice).Skip(2), .. notes]);
    }

    private static SymbolicResult Family(FunctionExpression call)
    {
        var name = FamilyWord(call.Arguments[0]) ?? throw new Stop(PolytopeCodes.InvalidArgument, "The family is given by name, such as polyfamily(dodecahedron).");
        var notes = new List<string>();
        var p = NamedFamily(name, notes);
        var lattice = Checked(p);
        if (!p.IsRational) notes.Add("Some coordinates involve the golden ratio φ = (1 + √5)/2; every computation stayed exact in Q(√5).");
        return Report(FamilyName, FAnswer(lattice), [.. Describe(p, lattice), .. notes]);
    }

    private static SymbolicResult Birkhoff(FunctionExpression call)
    {
        var n = Whole(call.Arguments[0], "order n", 1, 4);
        var points = PolytopeCombinatorics.BirkhoffPoints(n);
        var hNote = "";
        if (n >= 3)
        {
            var (inequalities, recovered) = PolytopeCombinatorics.BirkhoffHDescription(n);
            var facetSpan = (n - 1) * (n - 1) - 1;
            var tight = inequalities[0].Tight;
            if (inequalities.Any(q => q.Span != facetSpan || q.Tight != tight))
                throw new Stop(PolytopeCodes.CatalogueMismatch, $"Not every inequality x_ij ≥ 0 is a facet: the tight vertices should span {facetSpan} dimensions.");
            var keys = points.Select(ExactLinear.Key).ToHashSet();
            if (recovered.Count != points.Count || recovered.Any(x => !keys.Contains(ExactLinear.Key(x))))
                throw new Stop(PolytopeCodes.CatalogueMismatch, $"Solving the inequalities gave {recovered.Count} vertices, not the {points.Count} permutation matrices.");
            hNote = $"H-description: the {n * n} inequalities x_ij ≥ 0 with every row and column summing to 1 ({2 * n - 1} independent equalities). Each inequality is a facet: it is tight at {tight} permutation matrices, which span {facetSpan} dimensions. " +
                $"Making every choice of {(n - 1) * (n - 1)} inequalities tight and solving with the equalities recovers exactly the {points.Count} permutation matrices, checked (Birkhoff–von Neumann).";
        }
        if (n == 4)
        {
            var span = ExactLinear.Rank(points.Skip(1).Select(x => ExactLinear.Sub(x, points[0])).ToList(), 16);
            return Report(BirkhoffName, Ex.Int(points.Count), [
                $"B₄ is the hull of the {points.Count} permutation matrices in R^16; it is {span}-dimensional (computed as an affine rank, (n − 1)² = 9).",
                "Every permutation matrix is a vertex: distinct 0/1 points are always in convex position.",
                hNote,
                $"{PolytopeCodes.SizeCapExceeded}: the full face lattice of B₄ is not enumerated; the answer is the number of vertices only."]);
        }
        var p = ExactPolytope.FromVertices(points);
        var lattice = Checked(p);
        if (n == 3) PolytopeCombinatorics.CheckCatalogue("birkhoff3", lattice.FVector);
        return Report(BirkhoffName, FAnswer(lattice), [
            $"The doubly stochastic {n}×{n} matrices; by the Birkhoff–von Neumann theorem the vertices are the {points.Count} permutation matrices.",
            $"Dimension (n − 1)² = {p.Dimension}.", hNote, .. Describe(p, lattice).Skip(1).Take(1)]);
    }

    private static SymbolicResult Permutahedron(FunctionExpression call)
    {
        var n = Whole(call.Arguments[0], "n", 2, 4);
        var p = ExactPolytope.FromVertices(PolytopeCombinatorics.PermutahedronPoints(n));
        var lattice = Checked(p);
        PolytopeCombinatorics.CheckCatalogue($"permutahedron{n}", lattice.FVector);
        return Report(PermutahedronName, FAnswer(lattice), [
            $"The hull of the {p.Vertices.Length} permutations of (1, …, {n}); it lies in the hyperplane x₁ + … + x_{n} = {n * (n + 1) / 2} and is {p.Dimension}-dimensional.",
            .. Describe(p, lattice).Skip(1), n == 4 ? "The f-vector matches the truncated octahedron's." : ""]);
    }

    private static SymbolicResult Zonotope(FunctionExpression call)
    {
        var generators = Points(call.Arguments[0], "generators");
        if (generators.Count > 12) throw new Stop(PolytopeCodes.SizeCapExceeded, "At most 12 generators are accepted (2^12 subset sums).");
        var p = ExactPolytope.FromVertices(PolytopeCombinatorics.ZonotopePoints(generators));
        var lattice = Checked(p);
        var notes = Describe(p, lattice);
        var d = p.Ambient;
        var general = p.IsFullDimensional && ExactLinear.Subsets(generators.Count, Math.Min(d, generators.Count)).All(s => ExactLinear.Rank(s.Select(i => generators[i]).ToList(), d) == s.Length);
        if (general)
            notes.Add($"The generators are in general position, and the vertex count equals 2 Σ_{{i<{d}}} C(k − 1, i) = {PolytopeCombinatorics.ZonotopeVertices(generators.Count, d)}"
                + (PolytopeCombinatorics.ZonotopeVertices(generators.Count, d) == p.Vertices.Length ? "." : $", but {p.Vertices.Length} were found."));
        return Report(ZonotopeName, FAnswer(lattice), [.. notes, "Every face of a zonotope is a zonotope and every 2-face is centrally symmetric.", .. p.Notes]);
    }

    // ---- projections and Schlegel diagrams ------------------------------------------------------------------------------------------------------

    private static SymbolicResult SchlegelDiagram(FunctionExpression call)
    {
        var notes = new List<string>();
        var p = Body(call.Arguments[0], notes);
        if (p.Dimension < 3 || p.Dimension > 4) throw new Stop(PolytopeCodes.Dimension, "Schlegel diagrams are drawn for 3- and 4-polytopes.");
        var facet = call.Arguments.Length == 2 ? Whole(call.Arguments[1], "facet number", 1, p.Facets.Count) - 1 : 0;
        var s = PolytopeGeometry.SchlegelDiagram(p, facet, null);
        var coordinates = Enumerable.Range(0, p.Ambient).Where(j => j != s.Coordinate).ToArray();
        var flat = s.Images.Select(v => coordinates.Select(j => v[j]).ToArray()).ToList();
        return Report(SchlegelName, PointsNode(flat), [
            $"Projected from {Text(s.Center)}, just beyond facet {facet + 1} ({Inequality(p.Facets[facet])}) and beneath every other facet.",
            $"The other {s.CellVolumes.Count} facets become cells inside facet {facet + 1}; their {p.Dimension - 1}-volumes (measured with coordinate {s.Coordinate + 1} dropped) add up to the facet's, {s.FacetVolume}, checked.",
            $"The answer lists each vertex's image with coordinate {s.Coordinate + 1} dropped; the {s.Edges.Count} edges join the same vertices as in the polytope.",
            .. notes]);
    }

    private static SymbolicResult Project(FunctionExpression call)
    {
        var notes = new List<string>();
        var p = Body(call.Arguments[0], notes);
        var rows = Points(call.Arguments[1], "rows of the map");
        if (rows[0].Length != p.Ambient) throw new Stop(PolytopeCodes.InvalidArgument, $"Each row must have {p.Ambient} entries.");
        var (_, hull) = PolytopeGeometry.Project(p, rows);
        var lattice = Checked(hull);
        return Report(ProjectName, PointsNode(hull.Vertices), [
            $"The image is a {hull.Dimension}-polytope with f-vector {Text(lattice.FVector)}; every vertex of the image is the image of a vertex.",
            .. Describe(hull, lattice).Skip(3), .. notes]);
    }

    // ---- triangulations and shellings ------------------------------------------------------------------------------------------------------------

    private static SymbolicResult Triangulations(FunctionExpression call)
    {
        var n = Whole(call.Arguments[0], "number of polygon vertices n", 3, 12);
        var triangulations = PolytopeEnumeration.PolygonTriangulations(n);
        var catalan = Catalan(n - 2);
        if (triangulations.Count != catalan) throw new Stop(PolytopeCodes.InvalidArgument, $"{triangulations.Count} triangulations were found, not the Catalan number {catalan}.");
        var notes = new List<string> { $"A convex {n}-gon has C_{n - 2} = {catalan} triangulations, matching the enumeration." };
        if (n >= 4 && triangulations.Count <= 64)
        {
            var points = PolytopeEnumeration.Parabola(n);
            var gkz = triangulations.Select(t => PolytopeEnumeration.Gkz(points, t)).ToList();
            var secondary = ExactPolytope.FromVertices(gkz);
            var lattice = Checked(secondary);
            if (secondary.Vertices.Length != triangulations.Count) throw new Stop(PolytopeCodes.InvalidArgument, "Two triangulations share a GKZ vector, or one is not a vertex.");
            notes.Add($"The secondary polytope (GKZ vectors for the points (x, x²), x = 0..{n - 1}) is the {secondary.Dimension}-dimensional associahedron with f-vector {Text(lattice.FVector)}; every triangulation is a vertex.");
        }
        else if (n >= 4) notes.Add($"{PolytopeCodes.LatticeSizeCap}: the secondary polytope has {triangulations.Count} vertices, more than the 64 the face lattice holds, so only the count is given.");
        return Report(TriangulationsName, Ex.Int(triangulations.Count), notes);
    }

    private static long Catalan(int k) => ExactLinear.Binomial(2 * k, k) / (k + 1);

    private static SymbolicResult Shelling(FunctionExpression call)
    {
        var notes = new List<string>();
        var p = Body(call.Arguments[0], notes);
        var lattice = Checked(p);
        if (!lattice.IsSimplicial) throw new Stop(PolytopeCodes.NotSimplicial, "Shellings are searched here for simplicial polytopes, whose facets are simplices.");
        var (order, h) = PolytopeEnumeration.Shelling(p.Incidence);
        var expected = PolytopeCombinatorics.HFromF(p.Dimension, lattice.FVector);
        if (!expected.SequenceEqual(h)) throw new Stop(PolytopeCodes.NoShellingFound, $"The shelling gave h = {Text(h)}, but the f-vector gives {Text(expected)}.");
        return Report(ShellingName, Integers(h), [
            $"A shelling order of the {order.Length} facets: {string.Join(", ", order.Take(40).Select(i => i + 1))}{(order.Length > 40 ? ", …" : "")} (facet numbers as in polytope(P)).",
            "Each facet meets the earlier ones in a nonempty union of its own ridges; h_k counts the facets whose new face has k vertices.",
            $"The h-vector read from the shelling equals the one computed from the f-vector, {Text(expected)}.",
            .. notes]);
    }

    // ---- Minkowski sums, volumes, mixed volumes --------------------------------------------------------------------------------------------------

    private static SymbolicResult Minkowski(FunctionExpression call)
    {
        var notes = new List<string>();
        var a = Body(call.Arguments[0], notes, "first polytope");
        var b = Body(call.Arguments[1], notes, "second polytope");
        if (a.Ambient != b.Ambient) throw new Stop(PolytopeCodes.InvalidArgument, "Both polytopes must lie in the same space.");
        var sum = PolytopeGeometry.MinkowskiSum(a, b, Q5.One, Q5.One);
        var lattice = Checked(sum);
        var result = Describe(sum, lattice);
        if (sum.IsFullDimensional) result.Add($"Volume {PolytopeGeometry.Volume(sum)}, from two triangulations that agree.");
        return Report(MinkowskiName, FAnswer(lattice), [.. result, .. notes]);
    }

    private static SymbolicResult MixedVolume(FunctionExpression call)
    {
        var notes = new List<string>();
        var a = Body(call.Arguments[0], notes, "first polytope");
        var b = Body(call.Arguments[1], notes, "second polytope");
        var v = PolytopeGeometry.MixedVolumes(a, b);
        var d = v.Length - 1;
        var labels = Enumerable.Range(0, d + 1).Select(i => $"V({string.Join(",", Enumerable.Repeat("P", d - i).Concat(Enumerable.Repeat("Q", i)))}) = {v[i]}").ToList();
        var inequalities = PolytopeGeometry.MixedVolumeInequalities(v);
        var failed = inequalities.Where(q => !q.Holds).ToList();
        if (failed.Count > 0)
            throw new Stop(PolytopeCodes.FitInconsistent, $"The mixed volumes break {failed[0].Name}'s inequality {failed[0].Statement} ({failed[0].Left} < {failed[0].Right}), which no pair of convex bodies can do.");
        var sumVolume = Enumerable.Range(0, d + 1).Aggregate(Q5.Zero, (s, i) => s + Q5.Of(ExactLinear.Binomial(d, i)) * v[i]);
        double Root(Q5 x) => Math.Pow(x.ToDouble(), 1.0 / d);
        var homothetic = inequalities.All(q => q.Equality);
        return Report(MixedVolumeName, Vector(v.Select(Value)), [
            $"vol(P + tQ) = Σ C({d}, i) V(P^({d}−i), Q^(i)) tⁱ; the polynomial was fitted at t = 0, …, {d} and checked at t = {d + 1}.",
            string.Join("; ", labels) + ".",
            d == 3 ? "V(P,P,Q) was also checked against the sum over the facets of P of h_Q(u)·area/3." : "",
            d == 2 ? $"The mixed area in the 2·V(P,Q) convention is {v[1] * Q5.Of(2)}." : "",
            $"Checked exactly, writing Vᵢ for V(P^({d}−i), Q^(i)): " + string.Join("; ", inequalities.Select(q => $"{q.Name}, {q.Statement}: {q.Left} {(q.Equality ? "=" : ">")} {q.Right}")) + ".",
            $"Brunn–Minkowski: vol(P + Q)^(1/{d}) = {Root(sumVolume).ToString("G6", CultureInfo.InvariantCulture)} ≥ vol(P)^(1/{d}) + vol(Q)^(1/{d}) = {(Root(v[0]) + Root(v[d])).ToString("G6", CultureInfo.InvariantCulture)}, with vol(P + Q) = {sumVolume} exactly; " +
                (d == 2 ? "in the plane it is the Alexandrov–Fenchel inequality above." : "it follows exactly from the two Minkowski inequalities, as vol(P + Q) = V0 + 3V1 + 3V2 + V3."),
            homothetic ? "Every inequality is an equality, as it must be when P and Q are homothetic." : "",
            .. notes]);
    }

    private static SymbolicResult Volume(FunctionExpression call)
    {
        var notes = new List<string>();
        var p = Body(call.Arguments[0], notes);
        var volume = PolytopeGeometry.Volume(p);
        return Report(VolumeName, Value(volume), [$"The {p.Dimension}-volume, from two pulling triangulations (lowest and highest apex) that agree exactly.", .. notes]);
    }

    // ---- lattice points: Ehrhart and Brion -------------------------------------------------------------------------------------------------------

    private static SymbolicResult Ehrhart(FunctionExpression call)
    {
        var notes = new List<string>();
        var p = Body(call.Arguments[0], notes);
        if (!p.IsRational) throw new Stop(PolytopeCodes.NonLatticePolytope, "A coordinate involves √5, so the polytope is not rational and has no Ehrhart quasi-polynomial.");
        var t = Ex.Sym("t");
        if (p.Vertices.Any(v => v.Any(x => !x.A.Denominator.IsOne)))
        {
            var q = (int)p.Vertices.SelectMany(v => v).Aggregate(BigInteger.One, (l, x) => l / BigInteger.GreatestCommonDivisor(l, x.A.Denominator) * x.A.Denominator);
            if (q > 12) throw new Stop(PolytopeCodes.SizeCapExceeded, $"The vertex denominator is {q}; the quasi-polynomial is computed for denominators up to 12.");
            var (period, values, constituents) = PolytopeEnumeration.QuasiPolynomial(p, q * (p.Ambient + 2));
            return Report(EhrhartName, Vector(constituents.Select(c => Polynomial(c, t))), [
                $"{PolytopeCodes.NonLatticePolytope}: a vertex is not a lattice point, so L(t) = #(tP ∩ Z^d) is a quasi-polynomial with period dividing {period}.",
                $"The answer lists one polynomial for each residue t ≡ 0, …, {period - 1} (mod {period}); each was fitted from d + 1 counts and checked against one more.",
                $"Counts L(0), L(1), …: {Text(values.Take(12))}.", .. notes]);
        }
        var e = PolytopeEnumeration.Polynomial(p);
        return Report(EhrhartName, Polynomial(e.Coefficients, t), [
            $"L(t) counts the lattice points in tP; it was fitted from L(0..{p.Ambient}) and checked at three more values.",
            $"The leading coefficient is the volume {e.Volume}, checked; Ehrhart–Macdonald reciprocity L(−t) = (−1)^d L°(t) was checked for t = 1..{p.Ambient + 1}.",
            $"h* = {Text(e.HStar)} (nonnegative, as Stanley's theorem requires); counts L(0), L(1), …: {Text(e.Values)}; interior counts L°(1), …: {Text(e.InteriorValues)}.",
            .. notes]);
    }

    private static ExpressionNode Polynomial(Q5[] c, ExpressionNode t)
    {
        ExpressionNode? sum = null;
        for (var i = c.Length - 1; i >= 0; i--)
        {
            if (c[i].IsZero) continue;
            var term = i == 0 ? Value(c[i]) : Ex.Mul(Value(c[i]), i == 1 ? t : Ex.Pow(t, i));
            sum = sum is null ? term : Ex.Add(sum, term);
        }
        return sum ?? Ex.Int(0);
    }

    private static SymbolicResult Brion(FunctionExpression call)
    {
        var notes = new List<string>();
        var p = Body(call.Arguments[0], notes);
        var z = Point(call.Arguments[1], "evaluation point z");
        if (z.Length != p.Ambient) throw new Stop(PolytopeCodes.InvalidArgument, $"z must have {p.Ambient} entries.");
        if (z.Any(x => !x.IsRational || x.IsZero)) throw new Stop(PolytopeCodes.InvalidArgument, "Each entry of z must be a nonzero rational number.");
        var (brion, direct) = PolytopeEnumeration.Brion(p, z.Select(x => x.A).ToArray());
        if (brion != direct) throw new Stop(PolytopeCodes.BrionMismatch, $"The vertex-cone terms add up to {brion}, the direct sum is {direct}.");
        return Report(BrionName, Ex.Rat(brion), [
            "Brion's theorem: Σ_{x in P ∩ Z^d} z^x = Σ_v z^v Π 1/(1 − z^{w_i}), one term per vertex cone with primitive edge directions w_i.",
            $"The sum of the {p.Vertices.Length} vertex-cone terms equals the direct sum over the lattice points, {direct}, checked exactly.",
            .. notes]);
    }

    // ---- rigidity and the Dehn invariant ---------------------------------------------------------------------------------------------------------

    private static SymbolicResult Rigidity(FunctionExpression call)
    {
        var notes = new List<string>();
        IReadOnlyList<Q5[]> joints;
        IReadOnlyList<(int A, int B)> bars;
        if (call.Arguments.Length == 2)
        {
            joints = Points(call.Arguments[0], "joints");
            bars = Entries(call.Arguments[1], "bars").Select((e, i) =>
            {
                var ends = Entries(e, $"bar {i + 1}");
                if (ends.Count != 2) throw new Stop(PolytopeCodes.InvalidArgument, $"Bar {i + 1} must have two ends.");
                var a = Whole(ends[0], "joint number", 1, joints.Count) - 1;
                var b = Whole(ends[1], "joint number", 1, joints.Count) - 1;
                if (a == b) throw new Stop(PolytopeCodes.InvalidArgument, $"Bar {i + 1} joins a joint to itself.");
                return (a, b);
            }).ToList();
            notes.Add("Joints are numbered from 1 in the order given.");
        }
        else
        {
            var p = Body(call.Arguments[0], notes);
            var lattice = Checked(p);
            joints = p.Vertices;
            bars = lattice.Edges.ToList();
            if (p.Dimension == 3 && lattice.IsSimplicial) notes.Add("Cauchy and Dehn: a convex polyhedron with triangular faces is infinitesimally rigid, and the rank confirms it.");
        }
        var (rank, needed) = PolytopeGraphs.Rigidity(joints, bars);
        var d = joints[0].Length;
        notes.Insert(0, rank == needed
            ? $"Infinitesimally rigid: the rigidity matrix of {bars.Count} bars on {joints.Count} joints has rank {rank} = {d}n − {d * (d + 1) / 2}."
            : $"{PolytopeCodes.Flexible}: the rank is {rank}, below {needed} = {d}n − {d * (d + 1) / 2}, so the framework has {needed - rank} independent nontrivial infinitesimal motion{(needed - rank == 1 ? "" : "s")}.");
        return Report(RigidityName, Ex.Int(rank), notes);
    }

    private static SymbolicResult Dehn(FunctionExpression call)
    {
        var notes = new List<string>();
        var p = Body(call.Arguments[0], notes);
        var result = PolytopeGraphs.Dehn(p);
        var classes = result.Classes.Select(c => $"cos θ = {c.Cos} on {c.Edges} edge{(c.Edges == 1 ? "" : "s")}").ToList();
        return Report(DehnName, result.IsZero == true ? Ex.Int(0) : Ex.Sym("nonzero"), [
            result.Detail,
            Listed("Dihedral angles", classes),
            result.IsZero == true
                ? "With equal volume, a polytope with Dehn invariant 0 is scissors-congruent to a cube (Sydler)."
                : "A nonzero Dehn invariant means the polytope cannot be cut into pieces that reassemble into a cube of the same volume (Dehn).",
            .. notes]);
    }

    // ---- collision, sections, Simpson --------------------------------------------------------------------------------------------------------------

    private static SymbolicResult Collide(FunctionExpression call)
    {
        var notes = new List<string>();
        var a = Body(call.Arguments[0], notes, "first polytope");
        var b = Body(call.Arguments[1], notes, "second polytope");
        if (a.Ambient != b.Ambient) throw new Stop(PolytopeCodes.InvalidArgument, "Both polytopes must lie in the same space.");
        var offset = call.Arguments.Length == 3 ? Point(call.Arguments[2], "offset") : Enumerable.Repeat(Q5.Zero, a.Ambient).ToArray();
        if (offset.Length != a.Ambient) throw new Stop(PolytopeCodes.InvalidArgument, $"The offset must have {a.Ambient} entries.");
        var (kind, squared, difference) = PolytopeGeometry.Collide(a, b, offset);
        var text = kind switch
        {
            PolytopeGeometry.Contact.Separated => $"Separated: the squared distance between P and Q + offset is {squared}.",
            PolytopeGeometry.Contact.Touching => $"{PolytopeCodes.Touching}: the bodies meet on their boundaries only; the distance is 0.",
            _ => $"Penetrating: the squared penetration depth (the shortest translation that separates them) is {squared}.",
        };
        var root = squared.IsRational ? Q5.RationalSqrt(squared.A) : null;
        var (onA, onB, vector) = PolytopeGeometry.ContactWitness(a, b, offset);
        string witness;
        if (onA is not null && onB is not null)
        {
            PolytopeGeometry.CheckWitness(a, b, offset, onA, onB, squared);
            witness = kind == PolytopeGeometry.Contact.Touching
                ? $"A common point is {Text(onA)}: it lies in P and in Q + offset, checked."
                : $"The nearest points are {Text(onA)} in P and {Text(onB)} in Q + offset; their difference {Text(vector)} is the point of P − (Q + offset) nearest the origin, and its squared length is {squared}, checked.";
        }
        else
        {
            var moved = ExactLinear.Add(offset, vector);
            if (PolytopeGeometry.Collide(a, b, moved).Kind != PolytopeGeometry.Contact.Touching)
                throw new Stop(PolytopeCodes.WitnessMismatch, $"Moving Q by {Text(vector)} does not leave the bodies touching.");
            witness = $"Moving Q by {Text(vector)}, to offset {Text(moved)}, leaves the bodies touching, checked; no shorter translation separates them.";
        }
        return Report(CollideName, Value(squared), [
            text,
            root is { } r && kind != PolytopeGeometry.Contact.Touching ? $"Its square root is {r}." : "",
            witness,
            $"Decided on the Minkowski difference P − (Q + offset), which has {difference.Vertices.Length} vertices: the bodies meet exactly when it contains the origin.",
            .. notes]);
    }

    private static SymbolicResult Section(FunctionExpression call)
    {
        var notes = new List<string>();
        var p = Body(call.Arguments[0], notes);
        var normal = Point(call.Arguments[1], "normal");
        if (normal.Length != p.Ambient) throw new Stop(PolytopeCodes.InvalidArgument, $"The normal must have {p.Ambient} entries.");
        var c = Number(call.Arguments[2], "level c");
        var s = PolytopeGeometry.CrossSection(p, normal, c);
        var root = Q5.RationalSqrt(s.AreaSquared);
        return Report(SectionName, Ex.Rat(s.AreaSquared), [
            $"The plane meets the polytope in a polygon with {s.Vertices.Length} vertices: {string.Join("; ", s.Vertices.Select(Text))}.",
            root is { } r ? $"The answer is the squared area; the area is {r}." : "The answer is the squared area; the area is its square root, which is irrational.",
            $"Projected along coordinate {s.Coordinate + 1}, the polygon has area {s.ProjectedArea}.",
            .. notes]);
    }

    private static SymbolicResult Simpson(FunctionExpression call)
    {
        var notes = new List<string>();
        var p = Body(call.Arguments[0], notes);
        if (p.Ambient != 3) throw new Stop(PolytopeCodes.Dimension, "Sections are computed for polytopes in R^3.");
        var normal = Point(call.Arguments[1], "normal");
        if (normal.Length != 3) throw new Stop(PolytopeCodes.InvalidArgument, "The normal must have 3 entries.");
        var (simpson, volume, slices) = PolytopeGeometry.Simpson(p, normal);
        return Report(SimpsonName, Value(simpson), [
            "Between consecutive vertex levels the section area is a polynomial of degree at most 2 in the level, so Simpson's rule is exact on each slab.",
            $"The Simpson total equals the volume from triangulation, {volume}, checked.",
            Listed("Levels and projected section areas", slices.Select(x => $"{x.Level}: {x.ProjectedArea}").ToList()),
            .. notes]);
    }
}
