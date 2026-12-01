using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.DifferentialEquations.Nullclines;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.FunctionBehavior;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.MinimalSurfaces;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Graphing.Analysis;

internal static partial class GraphAnalysisOperations
{
    /// <summary>A curve given by x = X(t), y = Y(t), optionally for t in [Lo, Hi].</summary>
    private sealed record ParametricCurve(ExpressionNode X, ExpressionNode Y, string T, ExpressionNode? Lo, ExpressionNode? Hi)
    {
        internal bool Bounded => Lo is not null;
    }

    /// <summary>X(t) and Y(t) as quotients of polynomials in t: X = A/B, Y = C/E.</summary>
    private sealed record RationalCurve(SparsePolynomial A, SparsePolynomial B, SparsePolynomial C, SparsePolynomial E);

    private const int NumericalIntersectSamples = 4096;

    /// <summary>
    /// intersect(F, G, x, y) or intersect(F, G, x, y, vector(xmin, xmax), vector(ymin, ymax)). Each curve is an equation or expression in x and y
    /// (the curve F = 0, with y = f(x) an explicit graph) or a parametric curve vector(X(t), Y(t), t) or vector(X(t), Y(t), t, tmin, tmax).
    /// Polynomial curves are solved exactly (Gröbner); the multiplicity of a point is the dimension of the local quotient ring, which is the
    /// intersection multiplicity there. A shared component is split off with gcd(F, G) and reported together with the isolated intersections of
    /// what is left. A rational parametric curve is substituted into the other curve, so its parameter values are the exact real roots of one
    /// polynomial. Curves that are neither are intersected numerically over the parameter range or window.
    /// </summary>
    private static SymbolicResult Intersect(FunctionExpression call)
    {
        var x = Name(call.Arguments[2], "first variable");
        var y = Name(call.Arguments[3], "second variable");
        if (call.Arguments.Length == 5) throw new GraphAnalysisRefusal(GraphAnalysisCodes.InvalidArgument, "a window needs both ranges: vector(xmin, xmax), vector(ymin, ymax)");
        (ExpressionNode Lo, ExpressionNode Hi)? wx = null, wy = null;
        if (call.Arguments.Length == 6)
        {
            wx = Range(call.Arguments[4], x);
            wy = Range(call.Arguments[5], y);
        }
        var first = Curve(call.Arguments[0], x, y, wx);
        var second = Curve(call.Arguments[1], x, y, wx);

        // Polynomial against polynomial: exact.
        if (first is ExpressionNode fe && second is ExpressionNode ge && Polynomial(fe, x, y) is { } f && Polynomial(ge, x, y) is { } g)
            return IntersectImplicit(f, g, x, y, wx, wy);

        // A parametric curve against a polynomial curve: substitute.
        foreach (var (pc, rest) in new[] { (first, second), (second, first) })
            if (pc is ParametricCurve curveP && rest is ExpressionNode otherE && Rationalize(curveP) is { } rcP && Polynomial(otherE, x, y) is { } polyP)
                return IntersectRationalCurve(curveP, rcP, polyP, x, y, wx, wy);

        // A parametric curve against an implicit curve that could not be substituted exactly: solve G(X(t), Y(t)) = 0 numerically.
        if (first is ParametricCurve pa && second is ExpressionNode sb) return IntersectNumerically(pa, sb, x, y, wx, wy);
        if (second is ParametricCurve pb && first is ExpressionNode fb) return IntersectNumerically(pb, fb, x, y, wx, wy);

        // A non-polynomial explicit graph y = f(x) becomes the parametric curve (t, f(t)) over the window's x range.
        var p1 = first as ParametricCurve ?? AsGraph((ExpressionNode)first, x, y, wx);
        var p2 = second as ParametricCurve ?? AsGraph((ExpressionNode)second, x, y, wx);
        if (p1 is null && p2 is null)
            throw new GraphAnalysisRefusal(GraphAnalysisCodes.Unsupported, $"two curves that are not both polynomial in {x} and {y} need one of them given parametrically, vector(X(t), Y(t), t, tmin, tmax), or as a graph y = f(x)");
        if (p1 is not null && p2 is not null)
            return IntersectTwoParametric(p1, p2, x, y, wx, wy);
        var (curve, other) = p1 is not null ? (p1, (ExpressionNode)second) : (p2!, (ExpressionNode)first);
        if (Rationalize(curve) is { } rc && Polynomial(other, x, y) is { } poly) return IntersectRationalCurve(curve, rc, poly, x, y, wx, wy);
        return IntersectNumerically(curve, other, x, y, wx, wy);
    }

    // ---- readers ----------------------------------------------------------------------------------------------------------------------------------

    private static (ExpressionNode Lo, ExpressionNode Hi) Range(ExpressionNode node, string v)
    {
        if (node is not FunctionExpression { Name: "vector", Arguments.Length: 2 } range)
            throw new GraphAnalysisRefusal(GraphAnalysisCodes.InvalidArgument, $"the {v} range must be vector(low, high)");
        var lo = Number(range.Arguments[0], $"lower {v} bound");
        var hi = Number(range.Arguments[1], $"upper {v} bound");
        if (!(lo < hi)) throw new GraphAnalysisRefusal(GraphAnalysisCodes.InvalidArgument, $"the {v} range must have low < high");
        return (range.Arguments[0], range.Arguments[1]);
    }

    /// <summary>An implicit curve as the expression whose zero set it is, or a parametric curve.</summary>
    private static object Curve(ExpressionNode node, string x, string y, (ExpressionNode Lo, ExpressionNode Hi)? wx)
    {
        if (node is FunctionExpression { Name: "vector" } v && v.Arguments.Length is 3 or 5 && v.Arguments[2] is SymbolExpression t && t.Name != x && t.Name != y)
        {
            if (v.Arguments.Length == 5)
            {
                var lo = Number(v.Arguments[3], "lower parameter bound");
                var hi = Number(v.Arguments[4], "upper parameter bound");
                if (!(lo < hi)) throw new GraphAnalysisRefusal(GraphAnalysisCodes.InvalidArgument, "the parameter range must have tmin < tmax");
            }
            return new ParametricCurve(v.Arguments[0], v.Arguments[1], t.Name, v.Arguments.Length == 5 ? v.Arguments[3] : null, v.Arguments.Length == 5 ? v.Arguments[4] : null);
        }
        return node is BinaryExpression { Operator: "=" or "==" } eq ? Ex.Sub(eq.Left, eq.Right) : node;
    }

    private static SparsePolynomial? Polynomial(ExpressionNode e, string x, string y)
    {
        if (!SparsePolynomial.TryFromExpression(e, out var p) || p.Terms.Keys.Any(m => m.Exponents.Keys.Any(k => k != x && k != y))) return null;
        if (p.TotalDegree < 1) throw new GraphAnalysisRefusal(GraphAnalysisCodes.InvalidArgument, $"{Show(e)} must not be constant, so that it defines a curve");
        return p;
    }

    /// <summary>y − f(x) (either sign) with f free of y, as the curve (t, f(t)) over the window's x range.</summary>
    private static ParametricCurve? AsGraph(ExpressionNode e, string x, string y, (ExpressionNode Lo, ExpressionNode Hi)? wx)
    {
        ExpressionNode? f = e switch
        {
            BinaryExpression { Operator: "-", Left: SymbolExpression s } b when s.Name == y && !Ex.FreeSymbols(b.Right).Contains(y) => b.Right,
            BinaryExpression { Operator: "-", Right: SymbolExpression s } b when s.Name == y && !Ex.FreeSymbols(b.Left).Contains(y) => b.Left,
            _ => null,
        };
        if (f is null) return null;
        const string t = "tparam";
        return new ParametricCurve(Ex.Sym(t), Ex.Substitute(f, x, Ex.Sym(t)), t, wx?.Lo, wx?.Hi);
    }

    private static RationalCurve? Rationalize(ParametricCurve c)
        => Fraction(c.X, c.T) is { } px && Fraction(c.Y, c.T) is { } py ? new RationalCurve(px.N, px.D, py.N, py.D) : null;

    /// <summary>e as N/D with N, D polynomials in t over the rationals, or null when e is not a rational function of t.</summary>
    private static (SparsePolynomial N, SparsePolynomial D)? Fraction(ExpressionNode e, string t)
    {
        switch (e)
        {
            case UnaryExpression { Operator: "-" } u:
                return Fraction(u.Operand, t) is { } inner ? (inner.N.Scale(-Rational.One), inner.D) : null;
            case UnaryExpression { Operator: "+" } u:
                return Fraction(u.Operand, t);
            case BinaryExpression { Operator: "+" or "-" or "*" or "/" } b:
            {
                if (Fraction(b.Left, t) is not { } l || Fraction(b.Right, t) is not { } r) return null;
                return b.Operator switch
                {
                    "+" => (l.N.Multiply(r.D).Add(r.N.Multiply(l.D)), l.D.Multiply(r.D)),
                    "-" => (l.N.Multiply(r.D).Subtract(r.N.Multiply(l.D)), l.D.Multiply(r.D)),
                    "*" => (l.N.Multiply(r.N), l.D.Multiply(r.D)),
                    _ => r.N.IsZero ? null : (l.N.Multiply(r.D), l.D.Multiply(r.N)),
                };
            }
            case BinaryExpression { Operator: "^" } b when Ex.TryRational(b.Right, out var k) && k.Denominator.IsOne && BigInteger.Abs(k.Numerator) <= 64:
            {
                if (Fraction(b.Left, t) is not { } basis) return null;
                var n = (int)BigInteger.Abs(k.Numerator);
                if (k.Numerator >= 0) return (basis.N.Power(n), basis.D.Power(n));
                return basis.N.IsZero ? null : (basis.D.Power(n), basis.N.Power(n));
            }
        }
        if (SparsePolynomial.TryFromExpression(e, out var p) && p.Terms.Keys.All(m => m.Exponents.Keys.All(k => k == t))) return (p, PlanarAlgebra.Constant(Rational.One));
        return null;
    }

    // ---- polynomial against polynomial ------------------------------------------------------------------------------------------------------------

    private static SymbolicResult IntersectImplicit(SparsePolynomial f, SparsePolynomial g, string x, string y, (ExpressionNode Lo, ExpressionNode Hi)? wx, (ExpressionNode Lo, ExpressionNode Hi)? wy)
    {
        var notes = new List<string?> { "Read as vector(real points as vector(x, y, multiplicity, kind), non-real points counted with multiplicity, points at infinity counted with multiplicity, completeness, which is complete, or sharedcurve when the curves share a component), with the shared curve last when there is one." };
        var common = PlanarAlgebra.Gcd(f, g, x, y);
        SparsePolynomial? shared = null;
        if (!PlanarAlgebra.IsConstant(common))
        {
            shared = common;
            f = PlanarAlgebra.ExactDivide(f, common, x, y);
            g = PlanarAlgebra.ExactDivide(g, common, x, y);
            notes.Add($"{GraphAnalysisCodes.CommonComponent}: F and G share the curve {Show(common.ToExpression())} = 0, so every point of it is common to both. Dividing it out leaves F′ = {Show(f.ToExpression())} and G′ = {Show(g.ToExpression())}; F = G = 0 holds exactly on the shared curve and at the points of F′ = G′ = 0, and the isolated intersections listed are those of F′ and G′ off the shared curve, where the shared factor is a unit and the multiplicity is that of F′ and G′.");
            if (PlanarAlgebra.IsConstant(f) || PlanarAlgebra.IsConstant(g))
            {
                notes.Add(PlanarAlgebra.IsConstant(f) && PlanarAlgebra.IsConstant(g) ? "F and G are the same curve up to a constant factor, so there is nothing else." : "One curve is contained in the other, so there are no intersections off the shared curve.");
                return Report(IntersectName, Ex.Fn("vector", List([]), Ex.Int(0), Ex.Int(0), Ex.Sym("sharedcurve"), shared.ToExpression()), ApproximationStatus.Exact, notes);
            }
        }
        var equations = new List<SparsePolynomial> { f, g };
        var solved = SolvePlanar(equations, x, y)
            ?? throw new GraphAnalysisRefusal(GraphAnalysisCodes.CommonComponent, "F and G meet in infinitely many points although their gcd is constant");
        var (real, _, record) = solved;

        var total = real.Count > 0 ? real[0].Analysis.QuotientDimension : AffineCount(f, g, x, y);
        var realCount = real.Sum(static p => p.Multiplicity);
        var bezout = f.TotalDegree * g.TotalDegree;
        var items = new List<ExpressionNode>();
        var projections = new Dictionary<int, RPolyRoots?>();
        var allRational = true;
        var onShared = 0;
        var outside = 0;
        var fx = f.Derivative(x); var fy = f.Derivative(y); var gx = g.Derivative(x); var gy = g.Derivative(y);
        foreach (var point in real)
        {
            if (shared is not null && point.SignOf(shared, x, y) == 0) { onShared++; continue; }
            if (wx is { } rx && wy is { } ry && !(Inside(point, 0, rx, x, y) && Inside(point, 1, ry, x, y))) { outside++; continue; }
            var px = Coordinate(point, 0, equations, x, y, projections);
            var py = Coordinate(point, 1, equations, x, y, projections);
            if (point.RationalCoordinate(0) is null || point.RationalCoordinate(1) is null) allRational = false;
            var singularF = point.SignOf(fx, x, y) == 0 && point.SignOf(fy, x, y) == 0;
            var singularG = point.SignOf(gx, x, y) == 0 && point.SignOf(gy, x, y) == 0;
            var kind = point.Multiplicity == 1 ? "transversal" : singularF || singularG ? "singular" : "tangent";
            var at = $"({Show(px)}, {Show(py)})";
            notes.Add(kind switch
            {
                "transversal" => $"At {at}: multiplicity 1, the curves cross with different tangents.",
                "tangent" => $"At {at}: multiplicity {point.Multiplicity} at a smooth point of both curves, so they share the tangent there with contact of order {point.Multiplicity}.",
                _ => $"At {at}: multiplicity {point.Multiplicity}, and the point is singular on {(singularF && singularG ? "both curves" : singularF ? "F = 0" : "G = 0")}.",
            });
            items.Add(Ex.Fn("vector", px, py, Ex.Int(point.Multiplicity), Ex.Sym(kind)));
        }
        var nonReal = total - realCount;
        var infinity = bezout - total;
        var which = shared is null ? "F" : "F′";
        var whichG = shared is null ? "G" : "G′";
        notes.Add($"Bézout: deg {which} · deg {whichG} = {f.TotalDegree} · {g.TotalDegree} = {bezout} intersections in the complex projective plane with multiplicity; {realCount} real, {nonReal} non-real, {infinity} at infinity.");
        if (onShared > 0) notes.Add($"{onShared} real point{(onShared == 1 ? "" : "s")} of {which} = {whichG} = 0 lie{(onShared == 1 ? "s" : "")} on the shared curve and belong to it, so {(onShared == 1 ? "it is" : "they are")} not listed as isolated.");
        if (wx is { } bx && wy is { } by)
            notes.Add($"Window [{Show(bx.Lo)}, {Show(bx.Hi)}] × [{Show(by.Lo)}, {Show(by.Hi)}], closed: the solve is global and exact, so the list is every real intersection in the window and is complete; {outside} real point{(outside == 1 ? " lies" : "s lie")} outside it.");
        notes.Add("The multiplicity of each point is the dimension of the local quotient ring of ⟨F, G⟩ there, not the multiplicity of a root of a resultant (which merges points with the same x).");
        notes.Add(record + ".");
        var parts = new List<ExpressionNode> { List(items), Ex.Int(nonReal), Ex.Int(infinity), Ex.Sym(shared is null ? "complete" : "sharedcurve") };
        if (shared is not null) parts.Add(shared.ToExpression());
        return Report(IntersectName, Ex.Fn("vector", parts.ToArray()), allRational ? ApproximationStatus.Exact : ApproximationStatus.Certified, notes);
    }

    /// <summary>Whether coordinate i of the point lies in the closed range, decided exactly for rational bounds and by refining the box otherwise.</summary>
    private static bool Inside(PlanarPoint point, int i, (ExpressionNode Lo, ExpressionNode Hi) range, string x, string y)
        => Compare(point, i, range.Lo, x, y) >= 0 && Compare(point, i, range.Hi, x, y) <= 0;

    private static int Compare(PlanarPoint point, int i, ExpressionNode bound, string x, string y)
    {
        if (Ex.TryRational(bound, out var r))
            return point.SignOf(PlanarAlgebra.Variable(i == 0 ? x : y).Subtract(PlanarAlgebra.Constant(r)), x, y);
        // An irrational bound (such as 2π) is never equal to an algebraic coordinate it is not; the certified box separates them.
        var b = Number(bound, "bound");
        var (lo, hi) = point.Box(i);
        if (lo.ToDouble() > b) return 1;
        if (hi.ToDouble() < b) return -1;
        var c = i == 0 ? point.X : point.Y;
        return c.CompareTo(b);
    }

    // ---- a rational parametric curve against a polynomial curve -------------------------------------------------------------------------------

    /// <summary>Σ c·A^i B^(dx−i) C^j E^(dy−j) over the terms c·x^i y^j of G: G(A/B, C/E) cleared of its denominators B^dx E^dy.</summary>
    private static SparsePolynomial Cleared(SparsePolynomial g, RationalCurve c, string x, string y)
    {
        var dx = g.Terms.Keys.Select(m => Exponent(m, x)).DefaultIfEmpty(0).Max();
        var dy = g.Terms.Keys.Select(m => Exponent(m, y)).DefaultIfEmpty(0).Max();
        var sum = PlanarAlgebra.Constant(Rational.Zero);
        foreach (var (m, coefficient) in g.Terms)
        {
            int i = Exponent(m, x), j = Exponent(m, y);
            var term = c.A.Power(i).Multiply(c.B.Power(dx - i)).Multiply(c.C.Power(j)).Multiply(c.E.Power(dy - j)).Scale(coefficient);
            sum = sum.Add(term);
        }
        return sum;
    }

    private static SymbolicResult IntersectRationalCurve(ParametricCurve curve, RationalCurve rc, SparsePolynomial g, string x, string y, (ExpressionNode Lo, ExpressionNode Hi)? wx, (ExpressionNode Lo, ExpressionNode Hi)? wy)
    {
        var t = curve.T;
        var notes = new List<string?> { "Read as vector(real points as vector(x, y, multiplicity, kind), non-real parameter values counted with multiplicity, parameter values at infinity counted with multiplicity, completeness)." };
        var h = Cleared(g, rc, x, y);
        var range = curve.Bounded ? $" for {t} in [{Show(curve.Lo!)}, {Show(curve.Hi!)}]" : "";
        if (h.IsZero)
        {
            notes.Add($"{GraphAnalysisCodes.CommonComponent}: G vanishes identically along the parametric curve, so the whole curve{range} lies on G = 0.");
            return Report(IntersectName, Ex.Fn("vector", List([]), Ex.Int(0), Ex.Int(0), Ex.Sym("sharedcurve"), Ex.Fn("vector", curve.X, curve.Y, Ex.Sym(t))), ApproximationStatus.Exact, notes);
        }
        var hu = PlanarAlgebra.Univariate(h, t);
        var dx = g.Terms.Keys.Select(m => Exponent(m, x)).DefaultIfEmpty(0).Max();
        var dy = g.Terms.Keys.Select(m => Exponent(m, y)).DefaultIfEmpty(0).Max();
        var formal = dx * Math.Max(Math.Max(rc.A.TotalDegree, rc.B.TotalDegree), 0) + dy * Math.Max(Math.Max(rc.C.TotalDegree, rc.E.TotalDegree), 0);
        var roots = PlanarAlgebra.RealRoots(hu);
        var realCount = roots.Sum(static r => r.Multiplicity);
        var nonReal = Math.Max(hu.Degree, 0) - realCount;
        var atInfinity = Math.Max(formal - Math.Max(hu.Degree, 0), 0);

        // Derivative numerators, for the kind of each point: the gradient of G along the curve and the velocity of the curve.
        var gxAlong = Cleared(g.Derivative(x), rc, x, y);
        var gyAlong = Cleared(g.Derivative(y), rc, x, y);
        var xVelocity = rc.A.Derivative(t).Multiply(rc.B).Subtract(rc.A.Multiply(rc.B.Derivative(t)));
        var yVelocity = rc.C.Derivative(t).Multiply(rc.E).Subtract(rc.C.Multiply(rc.E.Derivative(t)));

        var found = new List<(ExactPoint X, ExactPoint Y, int Multiplicity, bool Singular, List<ExactPoint> Ts)>();
        int poles = 0, outsideRange = 0, outsideWindow = 0;
        foreach (var (root, multiplicity) in roots)
        {
            if (root.SignOf(Rename(rc.B, t), ExactPoint.Variable) == 0 || root.SignOf(Rename(rc.E, t), ExactPoint.Variable) == 0) { poles++; continue; }
            if (curve.Bounded && !(Compare(root, curve.Lo!) >= 0 && Compare(root, curve.Hi!) <= 0)) { outsideRange++; continue; }
            var px = ExactPoint.ValueOf(rc.A, rc.B, t, root);
            var py = ExactPoint.ValueOf(rc.C, rc.E, t, root);
            if (wx is { } rx && wy is { } ry && !(Compare(px, rx.Lo) >= 0 && Compare(px, rx.Hi) <= 0 && Compare(py, ry.Lo) >= 0 && Compare(py, ry.Hi) <= 0)) { outsideWindow++; continue; }
            var singularG = root.SignOf(Rename(gxAlong, t), ExactPoint.Variable) == 0 && root.SignOf(Rename(gyAlong, t), ExactPoint.Variable) == 0;
            var stalled = root.SignOf(Rename(xVelocity, t), ExactPoint.Variable) == 0 && root.SignOf(Rename(yVelocity, t), ExactPoint.Variable) == 0;
            var index = found.FindIndex(p => p.X.Same(px) && p.Y.Same(py));
            if (index < 0) found.Add((px, py, multiplicity, singularG || stalled, [root]));
            else
            {
                // Two parameter values at one point: the parametrized curve passes through it twice, so the point is singular on it.
                var old = found[index];
                found[index] = (old.X, old.Y, old.Multiplicity + multiplicity, true, [.. old.Ts, root]);
            }
        }
        var items = new List<ExpressionNode>();
        var allRational = true;
        foreach (var (px, py, multiplicity, singular, ts) in found)
        {
            if (!px.IsRational || !py.IsRational) allRational = false;
            var kind = multiplicity == 1 ? "transversal" : singular ? "singular" : "tangent";
            var at = $"({px.Text}, {py.Text}) at {t} = {string.Join(" and ", ts.Select(static r => r.Text))}";
            notes.Add(kind switch
            {
                "transversal" => $"At {at}: multiplicity 1, the curves cross with different tangents.",
                "tangent" => $"At {at}: multiplicity {multiplicity} at a smooth point of both curves, so they share the tangent there with contact of order {multiplicity}.",
                _ => $"At {at}: multiplicity {multiplicity}, and the point is singular on G = 0 or on the parametric curve (it stops or passes through the point more than once).",
            });
            items.Add(Ex.Fn("vector", px.ToExpression(), py.ToExpression(), Ex.Int(multiplicity), Ex.Sym(kind)));
        }
        notes.Add($"Substituting x = X({t}), y = Y({t}) into G and clearing denominators gives a polynomial of degree {Math.Max(hu.Degree, 0)} in {t}; its real roots are isolated exactly, and the order of a root is the intersection multiplicity of the parametrized branch with G = 0 there.");
        notes.Add($"{realCount} real parameter values with multiplicity, {nonReal} non-real, {atInfinity} at {t} = ∞ (the drop from the formal degree {formal}).");
        if (poles > 0) notes.Add($"{poles} real root{(poles == 1 ? " is a pole" : "s are poles")} of the parametrization and {(poles == 1 ? "is" : "are")} not a point of the curve.");
        if (outsideRange > 0) notes.Add($"{outsideRange} real parameter value{(outsideRange == 1 ? " lies" : "s lie")} outside the parameter range{range}.");
        if (outsideWindow > 0) notes.Add($"{outsideWindow} point{(outsideWindow == 1 ? " lies" : "s lie")} outside the window.");
        notes.Add("Every real root is found, so the list is complete.");
        var answer = Ex.Fn("vector", List(items), Ex.Int(nonReal), Ex.Int(atInfinity), Ex.Sym("complete"));
        return Report(IntersectName, answer, allRational ? ApproximationStatus.Exact : ApproximationStatus.Certified, notes);
    }

    private static SparsePolynomial Rename(SparsePolynomial p, string t) => ExactPoint.Rename(p, t);

    /// <summary>The sign of point − bound, exact for a rational bound and by refining the isolating interval otherwise.</summary>
    private static int Compare(ExactPoint point, ExpressionNode bound)
    {
        if (Ex.TryRational(bound, out var r))
            return point.SignOf(PlanarAlgebra.Variable(ExactPoint.Variable).Subtract(PlanarAlgebra.Constant(r)), ExactPoint.Variable);
        var b = Number(bound, "bound");
        for (var i = 0; i < 200; i++)
        {
            var (lo, hi) = point.Bounds;
            if (lo.ToDouble() > b) return 1;
            if (hi.ToDouble() < b) return -1;
            if (point.IsRational) break;
            point.Refine();
        }
        return point.Approximate().CompareTo(b);
    }

    // ---- two parametric curves ------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult IntersectTwoParametric(ParametricCurve c1, ParametricCurve c2, string x, string y, (ExpressionNode Lo, ExpressionNode Hi)? wx, (ExpressionNode Lo, ExpressionNode Hi)? wy)
    {
        var t = c1.T;
        var s = c2.T == t ? t + "2" : c2.T;
        var second = c2.T == s ? c2 : c2 with { X = Ex.Substitute(c2.X, c2.T, Ex.Sym(s)), Y = Ex.Substitute(c2.Y, c2.T, Ex.Sym(s)), T = s };
        if (Rationalize(c1) is { } r1 && Rationalize(second) is { } r2)
        {
            // X1(t) = X2(s) and Y1(t) = Y2(s) cleared of denominators: a planar system in (t, s), solved exactly.
            var e1 = r1.A.Multiply(r2.B).Subtract(r2.A.Multiply(r1.B));
            var e2 = r1.C.Multiply(r2.E).Subtract(r2.C.Multiply(r1.E));
            var notes = new List<string?> { "Read as vector(real points as vector(x, y, multiplicity, kind), non-real parameter pairs counted with multiplicity, points at infinity (not counted for two parametric curves), completeness)." };
            if (e1.IsZero || e2.IsZero || !PlanarAlgebra.IsConstant(PlanarAlgebra.Gcd(e1, e2, t, s)))
            {
                notes.Add($"{GraphAnalysisCodes.CommonComponent}: the two parametrizations trace a common arc, so the curves share infinitely many points.");
                return Report(IntersectName, Ex.Fn("vector", List([]), Ex.Int(0), Ex.Sym("none"), Ex.Sym("sharedcurve"), Ex.Fn("vector", c1.X, c1.Y, Ex.Sym(t))), ApproximationStatus.Exact, notes);
            }
            var equations = new List<SparsePolynomial> { e1, e2 };
            var (real, _, record) = SolvePlanar(equations, t, s)!.Value;
            var total = real.Count > 0 ? real[0].Analysis.QuotientDimension : AffineCount(e1, e2, t, s);
            var projections = new Dictionary<int, RPolyRoots?>();
            var items = new List<ExpressionNode>();
            var seen = new List<(double X, double Y, int Index)>();
            var allRational = true;
            var dropped = 0;
            foreach (var point in real)
            {
                if (point.SignOf(r1.B, t, s) == 0 || point.SignOf(r1.E, t, s) == 0 || point.SignOf(r2.B, t, s) == 0 || point.SignOf(r2.E, t, s) == 0) { dropped++; continue; }
                if (c1.Bounded && !(Compare(point, 0, c1.Lo!, t, s) >= 0 && Compare(point, 0, c1.Hi!, t, s) <= 0)) { dropped++; continue; }
                if (second.Bounded && !(Compare(point, 1, second.Lo!, t, s) >= 0 && Compare(point, 1, second.Hi!, t, s) <= 0)) { dropped++; continue; }
                var tv = Coordinate(point, 0, equations, t, s, projections);
                if (point.RationalCoordinate(0) is null) allRational = false;
                var px = At(c1.X, t, tv);
                var py = At(c1.Y, t, tv);
                double ax = NumberOrNaN(px), ay = NumberOrNaN(py);
                if (wx is { } rx && wy is { } ry && !(ax >= Number(rx.Lo, "x") && ax <= Number(rx.Hi, "x") && ay >= Number(ry.Lo, "y") && ay <= Number(ry.Hi, "y"))) { dropped++; continue; }
                var kind = point.Multiplicity == 1 ? "transversal" : "tangent";
                var match = seen.FindIndex(p => Math.Abs(p.X - ax) <= 1e-12 * Math.Max(1, Math.Abs(ax)) && Math.Abs(p.Y - ay) <= 1e-12 * Math.Max(1, Math.Abs(ay)));
                if (match >= 0) { kind = "singular"; items[seen[match].Index] = Ex.Fn("vector", px, py, Ex.Int(point.Multiplicity), Ex.Sym(kind)); continue; }
                seen.Add((ax, ay, items.Count));
                items.Add(Ex.Fn("vector", px, py, Ex.Int(point.Multiplicity), Ex.Sym(kind)));
                notes.Add($"At ({Show(px)}, {Show(py)}): {t} = {Show(tv)}, multiplicity {point.Multiplicity} ({kind}).");
            }
            var realCount = real.Sum(static p => p.Multiplicity);
            notes.Add($"X1({t}) = X2({s}) and Y1({t}) = Y2({s}) cleared of denominators were solved exactly as a system in ({t}, {s}); the multiplicity of a solution is the dimension of its local quotient ring, the intersection multiplicity of the two parametrized branches.");
            if (dropped > 0) notes.Add($"{dropped} real solution{(dropped == 1 ? " is a pole or lies" : "s are poles or lie")} outside the parameter ranges or the window.");
            notes.Add("Every real solution is found, so the list is complete.");
            notes.Add(record + ".");
            return Report(IntersectName, Ex.Fn("vector", List(items), Ex.Int(total - realCount), Ex.Sym("none"), Ex.Sym("complete")), allRational ? ApproximationStatus.Exact : ApproximationStatus.Certified, notes);
        }
        return IntersectTwoParametricNumerically(c1, second, wx, wy);
    }

    private static double NumberOrNaN(ExpressionNode e) => NumericalOperationsBridge.TryConstant(e, out var v) ? v : double.NaN;

    // ---- numerical ------------------------------------------------------------------------------------------------------------------------------

    private static (double Lo, double Hi) ParameterRange(ParametricCurve c)
    {
        if (!c.Bounded)
            throw new GraphAnalysisRefusal(GraphAnalysisCodes.InvalidArgument, $"a curve that is not rational is intersected numerically and needs a parameter range, vector(X({c.T}), Y({c.T}), {c.T}, tmin, tmax), or a window for a graph y = f(x)");
        return (Number(c.Lo!, "lower parameter bound"), Number(c.Hi!, "upper parameter bound"));
    }

    /// <summary>
    /// h(t) = G(X(t), Y(t)) on a fine grid over the parameter range: each sign change is refined by bisection to a crossing, and each grid local
    /// minimum of |h| that is not a sign change is refined by golden-section search and kept as a touching point only when |h| falls to rounding
    /// level there. A touching point is numerical evidence, not proof, and a pair of crossings closer than the grid spacing can be missed.
    /// </summary>
    private static SymbolicResult IntersectNumerically(ParametricCurve curve, ExpressionNode g, string x, string y, (ExpressionNode Lo, ExpressionNode Hi)? wx, (ExpressionNode Lo, ExpressionNode Hi)? wy)
    {
        var (lo, hi) = ParameterRange(curve);
        var t = curve.T;
        var h = Compile(Ex.Substitute(Ex.Substitute(g, x, curve.X), y, curve.Y), t);
        var fx = Compile(curve.X, t);
        var fy = Compile(curve.Y, t);
        var n = NumericalIntersectSamples;
        var ts = new double[n + 1];
        var hs = new double[n + 1];
        var scale = 0.0;
        for (var i = 0; i <= n; i++)
        {
            ts[i] = lo + (hi - lo) * i / n;
            hs[i] = h(ts[i]);
            if (double.IsFinite(hs[i])) scale = Math.Max(scale, Math.Abs(hs[i]));
        }
        var tolerance = 1e-10 * Math.Max(scale, 1);
        var found = new List<(double T, string Kind)>();
        for (var i = 0; i <= n; i++)
        {
            if (!double.IsFinite(hs[i])) continue;
            if (hs[i] == 0)
            {
                // A sample exactly on G = 0: the curve crosses when G has opposite signs on the two sides and touches when it keeps one sign.
                var before = i > 0 && double.IsFinite(hs[i - 1]) ? Math.Sign(hs[i - 1]) : 0;
                var after = i < n && double.IsFinite(hs[i + 1]) ? Math.Sign(hs[i + 1]) : 0;
                found.Add((ts[i], before != 0 && before == after ? "touching" : "crossing"));
                continue;
            }
            if (i < n && double.IsFinite(hs[i + 1]) && hs[i + 1] != 0 && Math.Sign(hs[i]) != Math.Sign(hs[i + 1]))
                found.Add((Bisect(h, ts[i], ts[i + 1], hs[i]), "crossing"));
            else if (i > 0 && i < n && double.IsFinite(hs[i - 1]) && double.IsFinite(hs[i + 1]) && Math.Abs(hs[i]) <= Math.Abs(hs[i - 1]) && Math.Abs(hs[i]) < Math.Abs(hs[i + 1]) && Math.Sign(hs[i - 1]) == Math.Sign(hs[i]) && Math.Sign(hs[i + 1]) == Math.Sign(hs[i]))
            {
                var tm = Golden(u => Math.Abs(h(u)), ts[i - 1], ts[i + 1]);
                if (Math.Abs(h(tm)) <= tolerance) found.Add((tm, "touching"));
            }
        }
        var notes = new List<string?> { "Read as vector(real points as vector(x, y, crossing or touching, parameter), non-real points (unknown), points at infinity (unknown), completeness)." };
        var items = new List<ExpressionNode>();
        foreach (var (tv, kind) in found.OrderBy(static p => p.T))
        {
            double px = fx(tv), py = fy(tv);
            if (wx is { } rx && wy is { } ry && !(px >= Number(rx.Lo, "x") && px <= Number(rx.Hi, "x") && py >= Number(ry.Lo, "y") && py <= Number(ry.Hi, "y"))) continue;
            items.Add(Ex.Fn("vector", Num(px), Num(py), Ex.Sym(kind), Num(tv)));
            notes.Add($"At ({Show(px)}, {Show(py)}), {t} = {Show(tv)}: {(kind == "crossing" ? "G changes sign along the curve, so it crosses G = 0." : "|G| falls to rounding level without a sign change, so the curve touches G = 0 here (numerical evidence).")}");
        }
        notes.Add($"G(X({t}), Y({t})) was sampled at {n + 1} points on [{Show(lo)}, {Show(hi)}]; sign changes were refined by bisection to full precision and touching points by golden-section search. The result is numerical: crossings closer together than {Show((hi - lo) / n)} in {t} can be missed, so it is not certified complete.");
        return Report(IntersectName, Ex.Fn("vector", List(items), Ex.Sym("unknown"), Ex.Sym("unknown"), Ex.Sym("numerical")), ApproximationStatus.Numerical, notes);
    }

    /// <summary>
    /// Two parametric curves that are not both rational: the sampled polylines are intersected segment by segment, and each crossing is refined by
    /// Newton's method on X1(t) − X2(s), Y1(t) − Y2(s).
    /// </summary>
    private static SymbolicResult IntersectTwoParametricNumerically(ParametricCurve c1, ParametricCurve c2, (ExpressionNode Lo, ExpressionNode Hi)? wx, (ExpressionNode Lo, ExpressionNode Hi)? wy)
    {
        var (a1, b1) = ParameterRange(c1);
        var (a2, b2) = ParameterRange(c2);
        Func<double, double> x1 = Compile(c1.X, c1.T), y1 = Compile(c1.Y, c1.T), x2 = Compile(c2.X, c2.T), y2 = Compile(c2.Y, c2.T);
        const int n = 1024;
        var p = Enumerable.Range(0, n + 1).Select(i => { var t = a1 + (b1 - a1) * i / n; return (T: t, X: x1(t), Y: y1(t)); }).ToArray();
        var q = Enumerable.Range(0, n + 1).Select(i => { var s = a2 + (b2 - a2) * i / n; return (T: s, X: x2(s), Y: y2(s)); }).ToArray();
        var found = new List<(double T, double S, double X, double Y)>();
        for (var i = 0; i < n; i++)
        {
            var (p0, p1) = (p[i], p[i + 1]);
            if (!double.IsFinite(p0.X + p0.Y + p1.X + p1.Y)) continue;
            for (var j = 0; j < n; j++)
            {
                var (q0, q1) = (q[j], q[j + 1]);
                if (Math.Max(p0.X, p1.X) < Math.Min(q0.X, q1.X) || Math.Max(q0.X, q1.X) < Math.Min(p0.X, p1.X) || Math.Max(p0.Y, p1.Y) < Math.Min(q0.Y, q1.Y) || Math.Max(q0.Y, q1.Y) < Math.Min(p0.Y, p1.Y)) continue;
                double dx1 = p1.X - p0.X, dy1 = p1.Y - p0.Y, dx2 = q1.X - q0.X, dy2 = q1.Y - q0.Y;
                var det = dx1 * dy2 - dy1 * dx2;
                if (det == 0) continue;
                var u = ((q0.X - p0.X) * dy2 - (q0.Y - p0.Y) * dx2) / det;
                var v = ((q0.X - p0.X) * dy1 - (q0.Y - p0.Y) * dx1) / det;
                if (u < 0 || u > 1 || v < 0 || v > 1) continue;
                double t = p0.T + u * (p1.T - p0.T), s = q0.T + v * (q1.T - q0.T);
                for (var k = 0; k < 50; k++)
                {
                    double ht = 1e-7 * Math.Max(1, Math.Abs(t)), hs = 1e-7 * Math.Max(1, Math.Abs(s));
                    double fX = x1(t) - x2(s), fY = y1(t) - y2(s);
                    double a = (x1(t + ht) - x1(t - ht)) / (2 * ht), b = -(x2(s + hs) - x2(s - hs)) / (2 * hs);
                    double c = (y1(t + ht) - y1(t - ht)) / (2 * ht), d = -(y2(s + hs) - y2(s - hs)) / (2 * hs);
                    var jd = a * d - b * c;
                    if (jd == 0 || !double.IsFinite(jd)) break;
                    double dt = (fX * d - b * fY) / jd, ds = (a * fY - c * fX) / jd;
                    t -= dt; s -= ds;
                    if (Math.Abs(dt) + Math.Abs(ds) < 1e-15 * (1 + Math.Abs(t) + Math.Abs(s))) break;
                }
                if (t < a1 || t > b1 || s < a2 || s > b2) continue;
                double fx = x1(t), fy = y1(t);
                if (Math.Abs(fx - x2(s)) + Math.Abs(fy - y2(s)) > 1e-9 * (1 + Math.Abs(fx) + Math.Abs(fy))) continue;
                if (found.Any(f => Math.Abs(f.T - t) < 1e-9 * (1 + Math.Abs(t)) && Math.Abs(f.S - s) < 1e-9 * (1 + Math.Abs(s)))) continue;
                found.Add((t, s, fx, fy));
            }
        }
        var notes = new List<string?> { "Read as vector(real points as vector(x, y, crossing, parameter on the first curve, parameter on the second), non-real points (unknown), points at infinity (unknown), completeness)." };
        var items = new List<ExpressionNode>();
        foreach (var (t, s, fx, fy) in found.OrderBy(static f => f.T))
        {
            if (wx is { } rx && wy is { } ry && !(fx >= Number(rx.Lo, "x") && fx <= Number(rx.Hi, "x") && fy >= Number(ry.Lo, "y") && fy <= Number(ry.Hi, "y"))) continue;
            items.Add(Ex.Fn("vector", Num(fx), Num(fy), Ex.Sym("crossing"), Num(t), Num(s)));
        }
        notes.Add($"Both curves were sampled at {n + 1} parameter values, the polylines intersected segment by segment, and each crossing refined by Newton's method. The result is numerical: tangential contacts and crossings within one sample spacing of another can be missed, so it is not certified complete.");
        return Report(IntersectName, Ex.Fn("vector", List(items), Ex.Sym("unknown"), Ex.Sym("unknown"), Ex.Sym("numerical")), ApproximationStatus.Numerical, notes);
    }

    private static double Bisect(Func<double, double> h, double a, double b, double ha)
    {
        for (var i = 0; i < 200; i++)
        {
            var m = 0.5 * (a + b);
            if (m <= a || m >= b) break;
            var hm = h(m);
            if (hm == 0) return m;
            if (Math.Sign(hm) == Math.Sign(ha)) { a = m; ha = hm; } else b = m;
        }
        return 0.5 * (a + b);
    }

    private static double Golden(Func<double, double> f, double a, double b)
    {
        var r = (Math.Sqrt(5) - 1) / 2;
        double c = b - r * (b - a), d = a + r * (b - a), fc = f(c), fd = f(d);
        for (var i = 0; i < 200 && b - a > 1e-15 * (1 + Math.Abs(a)); i++)
        {
            if (fc < fd) { b = d; d = c; fd = fc; c = b - r * (b - a); fc = f(c); }
            else { a = c; c = d; fc = fd; d = a + r * (b - a); fd = f(d); }
        }
        return 0.5 * (a + b);
    }
}
