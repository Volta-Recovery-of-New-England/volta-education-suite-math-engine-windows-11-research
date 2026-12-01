using VoltaMathEngine.Calculus;
using VoltaMathEngine.DifferentialEquations.Nullclines;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.FunctionBehavior;
using VoltaMathEngine.Groebner;
using VoltaMathEngine.MinimalSurfaces;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.PolynomialOptimization;
using VoltaMathEngine.Solving;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Graphing.Analysis;

internal static partial class GraphAnalysisOperations
{
    /// <summary>A plane polynomial in x and y with rational coefficients, or a refusal.</summary>
    private static SparsePolynomial Plane(ExpressionNode expression, string x, string y, string what)
    {
        if (!SparsePolynomial.TryFromExpression(expression, out var p) || p.Terms.Keys.Any(m => m.Exponents.Keys.Any(k => k != x && k != y)))
            throw new GraphAnalysisRefusal(GraphAnalysisCodes.Unsupported, $"{what} must be a polynomial in {x} and {y} with rational coefficients, not {Show(expression)}");
        if (p.TotalDegree < 1) throw new GraphAnalysisRefusal(GraphAnalysisCodes.InvalidArgument, $"{what} must not be constant, so that it defines a curve");
        return p;
    }

    private static int Exponent(PolynomialMonomial m, string v) => m.Exponents.TryGetValue(v, out var e) ? e : 0;

    private static SparsePolynomial Shift(SparsePolynomial p, string v, Rational by)
        => by == Rational.Zero ? p : p.Compose(v, PlanarAlgebra.Variable(v).Add(PlanarAlgebra.Constant(by)));

    /// <summary>Exact real solutions of a planar system from the Gröbner provider; null when the equations share a curve.</summary>
    private static (List<PlanarPoint> Real, int NonReal, string Record)? SolvePlanar(IReadOnlyList<SparsePolynomial> equations, string x, string y)
    {
        try { return ExactPlanarSolver.Solve(equations, x, y); }
        catch (NullclineRefusal stop) { throw new GraphAnalysisRefusal(GraphAnalysisCodes.ResourceLimited, stop.Message); }
    }

    /// <summary>
    /// Coordinate i (0 for x, 1 for y) of a solution as an exact expression: rational, or the root of the projection onto that axis whose isolating
    /// interval meets the certified box. Falls back to the rounded box centre when every projection vanishes (it cannot for a finite solution set).
    /// </summary>
    private static ExpressionNode Coordinate(PlanarPoint point, int i, IReadOnlyList<SparsePolynomial> equations, string x, string y, Dictionary<int, RPolyRoots?> projections)
    {
        if (point.RationalCoordinate(i) is { } r) return Ex.Rat(r);
        if (!projections.TryGetValue(i, out var projection))
        {
            projection = null;
            var (eliminate, keep) = i == 0 ? (y, x) : (x, y);
            // Every pairwise resultant vanishes at the coordinate, so their gcd is a smaller projection with the same roots of interest.
            RPoly? combined = null;
            for (var a = 0; a < equations.Count; a++)
                for (var b = a + 1; b < equations.Count; b++)
                {
                    try
                    {
                        var resultant = PlanarAlgebra.ResultantIn(equations[a], equations[b], eliminate, keep);
                        if (!resultant.IsZero) combined = combined is null ? resultant : RPoly.Gcd(combined, resultant);
                    }
                    catch (NullclineRefusal) { }
                }
            if (combined is { Degree: >= 1 })
            {
                try
                {
                    // Split off the rational linear and quadratic factors first, so a root is written by its own minimal polynomial.
                    var factoring = PolynomialFactoring.Factor(combined);
                    projection = new RPolyRoots([.. factoring.Factors.Concat(factoring.Unfactored).SelectMany(static factor => PlanarAlgebra.RealRoots(factor.Poly)).Select(static p => p.Point)]);
                }
                catch (NullclineRefusal) { }
            }
            projections[i] = projection;
        }
        if (projection is null) return Rounded(i == 0 ? point.X : point.Y);
        try { return point.Coordinate(i, projection).ToExpression(); }
        catch (NullclineRefusal) { return Rounded(i == 0 ? point.X : point.Y); }
    }

    /// <summary>
    /// curvesingular(F, x, y). Singular points solve F = F_x = F_y = 0 exactly (Gröbner). At each one the multiplicity m is the order of the
    /// lowest nonvanishing Taylor term and the tangent cone is that form. For m = 2 the sign of F_xy² − F_xx F_yy separates a node (two real
    /// tangents) from an acnode (an isolated real point); when it is 0 the cone is a double line, and the Newton polygon of F in coordinates where
    /// that line is the axis gives the type A_k: one cusp-like branch for k even, two tangent real branches or an isolated point for k odd.
    /// </summary>
    private static SymbolicResult Singular(FunctionExpression call)
    {
        var x = Name(call.Arguments[1], "first variable");
        var y = Name(call.Arguments[2], "second variable");
        var f = Plane(call.Arguments[0], x, y, "F");
        var notes = new List<string?> { "Read as vector of vector(x, y, multiplicity, type), one for each real singular point." };
        // A repeated factor g^k (k ≥ 2) makes F, F_x and F_y vanish on all of g = 0. The curve as a set of points is the zero set of the square-free
        // part, the product of the distinct factors, so its singular points are found from that; the repeated components are named.
        var pieces = PlanarAlgebra.SquareFreePieces(f, x, y);
        var repeatedPieces = pieces.Where(static piece => piece.Multiplicity > 1).ToList();
        if (repeatedPieces.Count > 0)
        {
            f = pieces.Select(static piece => piece.Poly).Aggregate(static (a, b) => a.Multiply(b));
            notes.Add($"{GraphAnalysisCodes.NonReduced}: F has the repeated factor{(repeatedPieces.Count == 1 ? "" : "s")} {string.Join(", ", repeatedPieces.Select(piece => $"({Show(piece.Poly.ToExpression())})^{piece.Multiplicity}"))}. "
                + $"The curve is the zero set of the square-free part {Show(f.ToExpression())}, whose singular points follow; F itself has F = F_x = F_y = 0 along each repeated component.");
        }
        var fx = f.Derivative(x); var fy = f.Derivative(y);
        var equations = new List<SparsePolynomial> { f, fx, fy };
        var solved = SolvePlanar(equations, x, y)
            ?? throw new GraphAnalysisRefusal(GraphAnalysisCodes.NonReduced, $"the square-free part {Show(f.ToExpression())} still has a positive-dimensional singular set");
        var (real, nonReal, record) = solved;
        var items = new List<ExpressionNode>();
        var projections = new Dictionary<int, RPolyRoots?>();
        var exact = true;
        foreach (var point in real)
        {
            var px = Coordinate(point, 0, equations, x, y, projections);
            var py = Coordinate(point, 1, equations, x, y, projections);
            var at = $"({Show(px)}, {Show(py)})";
            int multiplicity; string kind;
            if (point.RationalCoordinate(0) is { } p && point.RationalCoordinate(1) is { } q)
                (multiplicity, kind) = LocalType(f, x, y, p, q, at, notes);
            else
            {
                // An irrational point: the second derivatives' signs there are exact, so a node or acnode is still decided.
                var fxx = fx.Derivative(x); var fxy = fx.Derivative(y); var fyy = fy.Derivative(y);
                if (point.SignOf(fxx, x, y) == 0 && point.SignOf(fxy, x, y) == 0 && point.SignOf(fyy, x, y) == 0)
                {
                    multiplicity = 3; kind = "unclassified";
                    notes.Add($"{GraphAnalysisCodes.IrrationalPoint}: at {at} every second derivative of F vanishes, so the multiplicity is at least 3; the tangent cone at an irrational point is not classified.");
                }
                else
                {
                    multiplicity = 2;
                    var hessian = point.SignOf(fxy.Multiply(fxy).Subtract(fxx.Multiply(fyy)), x, y);
                    kind = hessian > 0 ? "node" : hessian < 0 ? "acnode" : "unclassified";
                    notes.Add(hessian == 0
                        ? $"{GraphAnalysisCodes.IrrationalPoint}: at {at} the tangent cone is a double line; the branch structure behind it at an irrational point is not classified."
                        : $"At {at}: F_xy² − F_xx F_yy is {(hessian > 0 ? "positive, so two real branches cross (a node)" : "negative, so the point is isolated (an acnode)")}.");
                }
            }
            if (kind == "unclassified") exact = false;
            items.Add(Ex.Fn("vector", px, py, Ex.Int(multiplicity), Ex.Sym(kind)));
        }
        if (real.Count == 0) notes.Add("The curve has no real singular point: wherever it has real points it is a smooth curve.");
        if (nonReal > 0) notes.Add($"F = F_x = F_y = 0 also has {nonReal} non-real solution{(nonReal == 1 ? "" : "s")}, which are not points of the real curve.");
        AtInfinity(f, x, y, notes);
        notes.Add(record + ".");
        return Report(SingularName, List(items), exact ? ApproximationStatus.Exact : ApproximationStatus.Conditional, notes);
    }

    /// <summary>
    /// The real points at infinity of F = 0 and the branches through them. They are the real directions where the top-degree form F_d vanishes: slopes s
    /// with F_d(1, s) = 0, and the vertical direction when F_d(1, s) drops in degree. Homogenizing to F(x, y, z), the point (1 : s : 0) has F_x = F_y = 0
    /// exactly when s is a multiple root, and F_z = F_{d−1}(1, s). So a simple direction is a smooth point crossing the line at infinity, which gives a
    /// branch with the asymptote y = s·x + c, c = −F_{d−1}(1, s) / F_d′(1, s). A multiple direction with F_{d−1} ≠ 0 is a smooth point tangent to the
    /// line at infinity with contact k: a parabolic branch (both ends the same way) for k even, a branch crossing it with no asymptote for k odd. A
    /// multiple direction with F_{d−1} = 0 is a singular point at infinity. With no real direction, the curve is bounded: every real component is an oval.
    /// </summary>
    private static void AtInfinity(SparsePolynomial f, string x, string y, List<string?> notes)
    {
        var d = f.TotalDegree;
        Rational C(int i, int j) => f.Terms.TryGetValue(new PolynomialMonomial(new Dictionary<string, int> { [x] = i, [y] = j }), out var c) ? c : Rational.Zero;
        // F_d(1, s) and F_{d−1}(1, s), ascending in s.
        var top = Univariate.Trim(Enumerable.Range(0, d + 1).Select(j => C(d - j, j)));
        var next = Univariate.Trim(Enumerable.Range(0, d).Select(j => C(d - 1 - j, j)));
        var vertical = d - Univariate.Degree(top);
        var descriptions = new List<string>();
        var points = 0;
        var unclassified = false;
        if (top.Length > 1)
        {
            var roots = PolynomialRealRoots.Analyze(Univariate.ToSparse(top), Univariate.Variable, CasResourceProfile.Standard);
            if (!roots.Complete) { notes.Add($"{GraphAnalysisCodes.ResourceLimited}: the real directions at infinity could not all be isolated."); return; }
            var derivative = Univariate.Derivative(top);
            foreach (var root in roots.Roots)
            {
                points++;
                var s = root.ToRadicalExpression();
                var at = ExactPoint.Of(root);
                var nextSign = at.SignOf(Univariate.ToSparse(next), Univariate.Variable);
                if (root.Multiplicity == 1)
                {
                    var c = next.Length == 0 ? ExactPoint.Of(Rational.Zero) : ExactPoint.ValueOf(Univariate.ToSparse(Univariate.Scale(next, -Rational.One)), Univariate.ToSparse(derivative), Univariate.Variable, at);
                    descriptions.Add($"direction of slope {Show(s)}: a branch with the asymptote y = {Show(Simplify(Ex.Add(Ex.Mul(s, Ex.Sym(x)), c.ToExpression())))}");
                }
                else descriptions.Add(Multiple($"direction of slope {Show(s)}", root.Multiplicity, nextSign, ref unclassified));
            }
        }
        if (vertical > 0)
        {
            points++;
            // At (0 : 1 : 0) in the coordinate r = x/y: F_d(r, 1) has the root r = 0 of order `vertical`, and F_{d−1}(0, 1) is the coefficient of y^(d−1).
            var nextAt = C(0, d - 1);
            if (vertical == 1)
            {
                var slope = C(1, d - 1);
                descriptions.Add($"vertical direction: a branch with the asymptote x = {Show(-nextAt / slope)}");
            }
            else descriptions.Add(Multiple("vertical direction", vertical, nextAt.Numerator.Sign, ref unclassified));
        }
        if (points == 0)
        {
            notes.Add($"At infinity: the top-degree form {Show(ConeExpression([.. f.Terms.Where(t => Exponent(t.Key, x) + Exponent(t.Key, y) == d).Select(t => (Exponent(t.Key, x), Exponent(t.Key, y), t.Value))], x, y, Rational.Zero, Rational.Zero))} has no real linear factor, so the curve has no real point at infinity: it is bounded, and every real component is an oval (a closed curve or an isolated point).");
            return;
        }
        notes.Add($"At infinity: {points} real point{(points == 1 ? "" : "s")}, so the curve has unbounded branches; {string.Join("; ", descriptions)}.");
        if (unclassified) notes.Add($"{GraphAnalysisCodes.PuiseuxMissing}: a singular point at infinity needs Puiseux expansions to separate its branches, which are not available.");
    }

    private static string Multiple(string direction, int multiplicity, int nextSign, ref bool unclassified)
    {
        if (nextSign == 0)
        {
            unclassified = true;
            return $"{direction} (a root of order {multiplicity} where F_(d−1) also vanishes): a singular point at infinity";
        }
        return multiplicity % 2 == 0
            ? $"{direction} (order {multiplicity}): a smooth point tangent to the line at infinity, a parabolic branch with both ends going the same way and no asymptote"
            : $"{direction} (order {multiplicity}): a smooth point with contact {multiplicity} with the line at infinity, a branch whose ends go opposite ways with no asymptote";
    }

    /// <summary>The multiplicity and type of the curve F = 0 at the rational singular point (p, q), with the tangent lines in the notes.</summary>
    private static (int Multiplicity, string Kind) LocalType(SparsePolynomial f, string x, string y, Rational p, Rational q, string at, List<string?> notes)
    {
        var g = Shift(Shift(f, x, p), y, q);
        var terms = g.Terms.Select(t => (I: Exponent(t.Key, x), J: Exponent(t.Key, y), C: t.Value)).ToList();
        var m = terms.Min(static t => t.I + t.J);
        Rational C(int i, int j) => terms.Where(t => t.I == i && t.J == j).Select(static t => t.C).DefaultIfEmpty(Rational.Zero).Single();
        var cone = terms.Where(t => t.I + t.J == m).ToList();
        var line = new Func<ExpressionNode, ExpressionNode>(slope => Ex.Add(Ex.Rat(q), Ex.Mul(slope, Ex.Sub(Ex.Sym(x), Ex.Rat(p)))));
        var coneText = Show(ConeExpression(cone, x, y, p, q));

        // Tangent lines: real roots t of cone(1, t) give slopes; a drop in degree in t is the vertical line x = p.
        var coefficients = Enumerable.Range(0, m + 1).Select(j => C(m - j, j)).ToArray();
        var slopes = new List<string>();
        var tPolynomial = Univariate.Trim(coefficients);
        if (tPolynomial.Length > 1)
        {
            var roots = PolynomialRealRoots.Analyze(Univariate.ToSparse(tPolynomial), Univariate.Variable, CasResourceProfile.Standard);
            foreach (var root in roots.Roots) slopes.Add($"y = {Show(Simplify(line(root.ToRadicalExpression())))}{(root.Multiplicity > 1 ? $" (counted {root.Multiplicity} times)" : "")}");
        }
        var vertical = m - (tPolynomial.Length - 1);
        if (vertical > 0) slopes.Add($"x = {Show(p)}{(vertical > 1 ? $" (counted {vertical} times)" : "")}");
        notes.Add($"At {at}: multiplicity {m}, tangent cone {coneText} = 0, real tangent lines {(slopes.Count == 0 ? "none" : string.Join(", ", slopes))}.");

        if (m >= 3)
        {
            var squareFree = Univariate.SquareFreePart(tPolynomial).Length == tPolynomial.Length && vertical <= 1;
            if (squareFree)
            {
                notes.Add($"At {at}: the {m} tangent lines (real or complex) are distinct, so it is an ordinary {m}-fold point.");
                return (m, "ordinary");
            }
            notes.Add($"{GraphAnalysisCodes.PuiseuxMissing}: at {at} the tangent cone of degree {m} has a repeated line; separating the branches behind it needs Puiseux expansions, which are not available.");
            return (m, "unclassified");
        }

        var a = C(2, 0); var b = C(1, 1); var c = C(0, 2);
        var discriminant = b * b - new Rational(4, 1) * a * c;
        if (discriminant > Rational.Zero) { notes.Add($"At {at}: two distinct real tangents, so two smooth real branches cross transversally: a node (type A1)."); return (2, "node"); }
        if (discriminant < Rational.Zero) { notes.Add($"At {at}: the tangent cone has no real line, so the point is isolated: an acnode (type A1)."); return (2, "acnode"); }

        // A double tangent line: shear it onto the axis w = 0 and read the Newton polygon from the vertex (0, 2).
        List<(int I, int J, Rational C)> sheared;
        Rational lead;
        if (c != Rational.Zero)
        {
            var k = b / (new Rational(2, 1) * c);
            var h = g.Compose(y, PlanarAlgebra.Variable(y).Subtract(PlanarAlgebra.Variable(x).Scale(k)));
            sheared = [.. h.Terms.Select(t => (Exponent(t.Key, x), Exponent(t.Key, y), t.Value))];
            lead = c;
        }
        else
        {
            sheared = [.. terms.Select(static t => (t.J, t.I, t.C))];
            lead = a;
        }
        var oneRow = sheared.Where(static t => t.J == 1).Select(static t => t.I).DefaultIfEmpty(int.MaxValue).Min();
        var zeroRow = sheared.Where(static t => t.J == 0).Select(static t => t.I).DefaultIfEmpty(int.MaxValue).Min();
        if (oneRow != int.MaxValue && (zeroRow == int.MaxValue || 2L * oneRow < zeroRow))
        {
            var type = 2 * oneRow - 1;
            notes.Add($"At {at}: the Newton polygon has two edges of height 1, so two smooth real branches share the tangent and agree to order {oneRow}: type A{type}{(type == 3 ? ", a tacnode" : "")}.");
            return (2, type == 3 ? "tacnode" : $"A{type}");
        }
        if (zeroRow == int.MaxValue)
        {
            notes.Add($"{GraphAnalysisCodes.PuiseuxMissing}: at {at} the Newton polygon does not close, so the branches are not separated by it.");
            return (2, "unclassified");
        }
        if (zeroRow % 2 == 1)
        {
            var type = zeroRow - 1;
            notes.Add($"At {at}: the Newton polygon is one edge from (0, 2) to ({zeroRow}, 0) with {zeroRow} odd, so one real branch turns back on itself: type A{type}{(type == 2 ? ", an ordinary cusp" : type == 4 ? ", a ramphoid cusp" : ", a higher cusp")}.");
            return (2, type == 2 ? "cusp" : type == 4 ? "ramphoidcusp" : $"A{type}");
        }
        var middle = sheared.Where(t => t.J == 1 && t.I == zeroRow / 2).Select(static t => t.C).DefaultIfEmpty(Rational.Zero).Single();
        var end = sheared.Where(t => t.J == 0 && t.I == zeroRow).Select(static t => t.C).Single();
        var edge = middle * middle - new Rational(4, 1) * lead * end;
        var evenType = zeroRow - 1;
        if (edge > Rational.Zero)
        {
            notes.Add($"At {at}: the edge polynomial has two real roots, so two smooth real branches share the tangent and agree to order {zeroRow / 2}: type A{evenType}{(evenType == 3 ? ", a tacnode" : "")}.");
            return (2, evenType == 3 ? "tacnode" : $"A{evenType}");
        }
        if (edge < Rational.Zero)
        {
            notes.Add($"At {at}: the edge polynomial has no real root, so the two complex branches meet the real plane only at the point: an isolated point of type A{evenType}.");
            return (2, "acnode");
        }
        notes.Add($"{GraphAnalysisCodes.PuiseuxMissing}: at {at} the edge polynomial of the Newton polygon has a double root, so the branches separate only at higher order; that needs Puiseux expansions, which are not available.");
        return (2, "unclassified");
    }

    private static ExpressionNode ConeExpression(IEnumerable<(int I, int J, Rational C)> cone, string x, string y, Rational p, Rational q)
    {
        ExpressionNode u = p == Rational.Zero ? Ex.Sym(x) : Ex.Sub(Ex.Sym(x), Ex.Rat(p));
        ExpressionNode v = q == Rational.Zero ? Ex.Sym(y) : Ex.Sub(Ex.Sym(y), Ex.Rat(q));
        ExpressionNode? sum = null;
        foreach (var (i, j, c) in cone.OrderByDescending(static t => t.I))
        {
            ExpressionNode term = Ex.Rat(c);
            if (i > 0) term = Ex.Mul(term, i == 1 ? u : Ex.Pow(u, i));
            if (j > 0) term = Ex.Mul(term, j == 1 ? v : Ex.Pow(v, j));
            sum = sum is null ? term : Ex.Add(sum, term);
        }
        return Simplify(sum ?? Ex.Int(0));
    }

    private static int AffineCount(SparsePolynomial f, SparsePolynomial g, string x, string y)
    {
        var ring = new GbRing(2, MonomialOrder.Grevlex(2), CoefficientField.Rationals);
        var generators = new[] { f, g }.Select(e => ring.FromExact(ExactPolynomial.FromExpression(e.ToExpression(), [x, y]))).ToList();
        var analysis = ZeroDimensional.Analyze(ring, generators, new GroebnerBudget(GroebnerLimits.Default with { Seconds = 10 }));
        return analysis.Empty ? 0 : analysis.QuotientDimension;
    }

    /// <summary>
    /// contact(f, g, x, a). The order of contact is the index of the first derivative of h = f − g that is not 0 at a: order 0 means the graphs do not
    /// meet, an odd order means h changes sign so the graphs cross, an even order means they touch and stay on one side.
    /// </summary>
    private static SymbolicResult Contact(FunctionExpression call)
    {
        var f = call.Arguments[0];
        var g = call.Arguments[1];
        var x = Name(call.Arguments[2], "variable");
        var a = call.Arguments[3];
        if (Ex.FreeSymbols(a).Count > 0) throw new GraphAnalysisRefusal(GraphAnalysisCodes.InvalidArgument, $"the point must be a number, not {Show(a)}");
        var h = Normal(Ex.Sub(f, g));
        var notes = new List<string?> { "Read as vector(order of contact, crosses or touches)." };
        if (Ex.TryRational(h, out var zero) && zero == Rational.Zero)
        {
            notes.Add("f − g is identically 0: the graphs coincide.");
            return Report(ContactName, Ex.Fn("vector", Infinity(1), Ex.Sym("identical")), ApproximationStatus.Exact, notes);
        }
        const int maximumOrder = 16;
        var derivative = h;
        var exact = true;
        for (var k = 0; k <= maximumOrder; k++)
        {
            if (k > 0) derivative = D(derivative, x);
            var value = At(derivative, x, a);
            var nonzero = Ex.TryRational(value, out var r) ? r != Rational.Zero : (bool?)null;
            if (nonzero is null)
            {
                if (!NumericalOperationsBridge.TryConstant(value, out var approximate) || !double.IsFinite(approximate))
                    throw new GraphAnalysisRefusal(GraphAnalysisCodes.Undecided, $"the {(k == 0 ? "value" : $"derivative of order {k}")} of f − g at {Show(a)} is not defined, so the contact order is not defined there");
                if (Math.Abs(approximate) < 1e-9) { exact = false; continue; }
                nonzero = true;
            }
            if (nonzero == false) continue;
            var shown = Show(value);
            if (k == 0)
            {
                notes.Add($"f({Show(a)}) − g({Show(a)}) = {shown}, which is not 0: the graphs do not meet at x = {Show(a)}.");
                return Report(ContactName, Ex.Fn("vector", Ex.Int(0), Ex.Sym("nomeet")), exact ? ApproximationStatus.Exact : ApproximationStatus.Unverified, notes);
            }
            var crosses = k % 2 == 1;
            notes.Add($"f − g and its derivatives up to order {k - 1} vanish at x = {Show(a)}; the derivative of order {k} is {shown}.");
            notes.Add(crosses
                ? $"The order {k} is odd, so f − g changes sign at the point and the graphs cross{(k == 1 ? " with different slopes" : " with a common tangent")}."
                : $"The order {k} is even, so f − g keeps the sign of {shown} on both sides and the graphs touch without crossing.");
            if (!exact) notes.Add("A derivative treated as 0 was not 0 in exact arithmetic but smaller than 1e-9 in floating point, so the order is a lower bound.");
            return Report(ContactName, Ex.Fn("vector", Ex.Int(k), Ex.Sym(crosses ? "crosses" : "touches")), exact ? ApproximationStatus.Exact : ApproximationStatus.Unverified, notes);
        }
        notes.Add($"Every derivative of f − g up to order {maximumOrder} vanishes at x = {Show(a)}; the contact is of higher order or infinite (a flat function).");
        return Report(ContactName, Ex.Fn("vector", Ex.Sym("undecided"), Ex.Sym("undecided")), ApproximationStatus.Unverified, notes);
    }
}
