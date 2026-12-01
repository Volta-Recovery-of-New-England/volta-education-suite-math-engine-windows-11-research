using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Variations;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Groebner;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.PolynomialOptimization;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.DifferentialGeometry;

internal static partial class CurveGeometryOperations
{
    private static SymbolicResult Envelope(FunctionExpression call)
        => call.Arguments.Length == 3 ? ParametricEnvelope(call) : ImplicitEnvelope(call.Arguments[0], call.Arguments[1]);

    /// <summary>
    /// The envelope of F(x, y, c) = 0: the points where F = 0 and ∂F/∂c = 0 for some c, found by eliminating c with a lexicographic Gröbner basis.
    /// F must be polynomial in x, y and c, or polynomial in x, y, cos c and sin c (then cos² c + sin² c = 1 is added and both are eliminated).
    /// The eliminant also contains the locus of singular points of the members (where ∂F/∂x = ∂F/∂y = 0), which the members do not touch; a
    /// component is reported as that discriminant extra when the singular-point eliminant vanishes on it. Each remaining component is checked for
    /// tangency at a sample point: the gradient of the component must be parallel to the gradient of the member through that point.
    /// </summary>
    private static SymbolicResult ImplicitEnvelope(ExpressionNode family, ExpressionNode parameter)
    {
        var c = (parameter as SymbolExpression)?.Name ?? throw new CurveGeometryRefusal(CurveGeometryCodes.InvalidArgument, "The second argument must be the family's parameter, such as c.");
        var names = Ex.FreeSymbols(family).Where(n => n != c).Distinct().ToList();
        if (!Ex.FreeSymbols(family).Contains(c)) throw new CurveGeometryRefusal(CurveGeometryCodes.InvalidArgument, $"F does not depend on the parameter {c}, so every member is the same curve.");
        if (names.Count != 2) throw new CurveGeometryRefusal(CurveGeometryCodes.InvalidArgument, $"F must depend on exactly two coordinates besides {c}; it depends on {(names.Count == 0 ? "none" : string.Join(", ", names))}.");
        names = names.Contains("x") && names.Contains("y") ? ["x", "y"] : [.. names.OrderBy(static n => n, StringComparer.Ordinal)];
        var (x, y) = (names[0], names[1]);
        var fc = ParametricCurve.Derivative(family, c);

        // Eliminate c (or cos c and sin c) from F = 0 and ∂F/∂c = 0; also from F = ∂F/∂x = ∂F/∂y = 0 for the singular points of the members.
        var trig = !IsPolynomialIn(family, [c, x, y]);
        IReadOnlyList<ExpressionNode> eliminant, singular;
        string method;
        if (!trig)
        {
            eliminant = Eliminate([family, fc], [c], [x, y]);
            singular = Eliminate([family, ParametricCurve.Derivative(family, x), ParametricCurve.Derivative(family, y)], [c], [x, y]);
            method = $"eliminating {c} from F = 0 and ∂F/∂{c} = 0 with a lexicographic Gröbner basis";
        }
        else
        {
            var (C, S) = (Fresh("cosine", family), Fresh("sine", family));
            var replaced = SymbolicTraversal.Replace(family, n => n is FunctionExpression { Name: "cos", Arguments: [SymbolExpression { Name: var a }] } && a == c ? Ex.Sym(C)
                : n is FunctionExpression { Name: "sin", Arguments: [SymbolExpression { Name: var b }] } && b == c ? Ex.Sym(S) : null);
            if (Ex.FreeSymbols(replaced).Contains(c) || !IsPolynomialIn(replaced, [C, S, x, y]))
                throw new CurveGeometryRefusal(CurveGeometryCodes.EnvelopeNotEliminated, $"F is neither a polynomial in {x}, {y}, {c} nor a polynomial in {x}, {y}, cos {c}, sin {c}, so {c} cannot be eliminated exactly.");
            // d/dc of a polynomial in cos c and sin c: ∂/∂C·(−sin c) + ∂/∂S·(cos c).
            var dReplaced = Ex.Add(Ex.Mul(Ex.Neg(Ex.Sym(S)), VariationalAlgebra.D(replaced, C)), Ex.Mul(Ex.Sym(C), VariationalAlgebra.D(replaced, S)));
            var circle = Ex.Sub(Ex.Add(Ex.Pow(Ex.Sym(C), 2), Ex.Pow(Ex.Sym(S), 2)), Ex.Int(1));
            eliminant = Eliminate([replaced, dReplaced, circle], [C, S], [x, y]);
            singular = Eliminate([replaced, VariationalAlgebra.D(replaced, x), VariationalAlgebra.D(replaced, y), circle], [C, S], [x, y]);
            method = $"writing cos {c} and sin {c} as independent unknowns with cos² {c} + sin² {c} = 1 and eliminating both from F = 0 and ∂F/∂{c} = 0 with a lexicographic Gröbner basis";
        }

        var notes = new List<string?> { $"Envelope of F = {Text(family)} = 0 over {c}, by {method}." };
        if (eliminant.Count == 1 && Ex.TryRational(eliminant[0], out var unit) && unit != Rational.Zero)
            return Report(EnvelopeName, Vector([Vector(Array.Empty<ExpressionNode>()), Vector(Array.Empty<ExpressionNode>())]), ApproximationStatus.Exact,
                [.. notes, $"{CurveGeometryCodes.DegenerateEnvelope}: F = 0 and ∂F/∂{c} = 0 have no common solution, so the family has no envelope (it is empty)."]);
        if (eliminant.Count == 0)
            return Report(EnvelopeName, Vector([Vector(Array.Empty<ExpressionNode>()), Vector(Array.Empty<ExpressionNode>())]), ApproximationStatus.Conditional,
                [.. notes, $"{CurveGeometryCodes.DegenerateEnvelope}: the elimination ideal is zero, so F = 0 and ∂F/∂{c} = 0 put no condition on ({x}, {y}); every member is singular along a curve or the family is degenerate, and no envelope is claimed."]);
        if (eliminant.Count > 1)
        {
            var points = SolvePoints(eliminant, x, y);
            return Report(EnvelopeName, Vector([Vector(eliminant), Vector(Array.Empty<ExpressionNode>())]), ApproximationStatus.Exact,
                [.. notes, $"{CurveGeometryCodes.DegenerateEnvelope}: the elimination ideal has basis {string.Join(", ", eliminant.Select(Text))}, which cuts out finitely many points{points}, not a curve: every member passes through them and no curve is touched."]);
        }

        // One generator: split it into factors, then sort each into envelope or extra.
        var components = Factors(eliminant[0]);
        var envelope = new List<ExpressionNode>();
        var extras = new List<ExpressionNode>();
        var status = ApproximationStatus.Exact;
        var cExpression = SolveLinear(fc, c);
        if (cExpression is not null) notes.Add($"∂F/∂{c} = 0 gives {c} = {Text(cExpression)}.");
        var fCompiled = Compile3(family, x, y, c);
        var fcCompiled = Compile3(fc, x, y, c);
        var fx = Compile3(ParametricCurve.Derivative(family, x), x, y, c);
        var fy = Compile3(ParametricCurve.Derivative(family, y), x, y, c);
        foreach (var g in components)
        {
            if (singular.Count > 0 && !(singular.Count == 1 && Ex.TryRational(singular[0], out var one) && one != Rational.Zero) && singular.All(h => Divides(g, h, x, y)))
            {
                extras.Add(g);
                notes.Add($"{CurveGeometryCodes.DiscriminantExtra}: {Text(g)} = 0 is the locus of singular points of the members (∂F/∂{x} = ∂F/∂{y} = 0 there), not a curve the members touch.");
                continue;
            }
            envelope.Add(g);
            var tangency = Tangency(g, x, y, trig, cExpression, c, fCompiled, fcCompiled, fx, fy);
            if (tangency is null)
            {
                status = ApproximationStatus.Conditional;
                notes.Add($"{CurveGeometryCodes.TangencyUntested}: no point of {Text(g)} = 0 with a member through it was found in the search box, so tangency was not checked there.");
            }
            else if (tangency.Value.Ok) notes.Add($"{Text(g)} = 0: at ({G(tangency.Value.X)}, {G(tangency.Value.Y)}) the member {c} = {G(tangency.Value.C)} touches it (gradients parallel to {G(tangency.Value.Gap)}).");
            else
            {
                status = ApproximationStatus.Unverified;
                notes.Add($"{CurveGeometryCodes.Unverified}: at ({G(tangency.Value.X)}, {G(tangency.Value.Y)}) on {Text(g)} = 0 the member {c} = {G(tangency.Value.C)} crosses it instead of touching (gradients off parallel by {G(tangency.Value.Gap)}).");
            }
        }
        if (envelope.Count == 0) notes.Add($"{CurveGeometryCodes.DegenerateEnvelope}: every component of the eliminant is a discriminant extra, so the family has no envelope.");
        notes.Add($"Envelope: {(envelope.Count == 0 ? "none" : string.Join("; ", envelope.Select(e => $"{Text(e)} = 0")))}.");
        return Report(EnvelopeName, Vector([Vector(envelope), Vector(extras)]), status, notes);
    }

    /// <summary>
    /// The envelope of a family of parametrized curves r(t, c): where ∂r/∂t and ∂r/∂c are parallel, x_t y_c − y_t x_c = 0. When that condition is linear
    /// in c (or in t) it is solved and substituted, giving the envelope as a curve; points where ∂r/∂t = 0 (singular points of the members) satisfy
    /// it trivially and are separated as extras.
    /// </summary>
    private static SymbolicResult ParametricEnvelope(FunctionExpression call)
    {
        if (call.Arguments[0] is not FunctionExpression { Name: "vector", Arguments.Length: 2 } v)
            throw new CurveGeometryRefusal(CurveGeometryCodes.InvalidArgument, "Give a family of parametrized plane curves as vector(x(t, c), y(t, c)), then t and c.");
        var t = (call.Arguments[1] as SymbolExpression)?.Name ?? throw new CurveGeometryRefusal(CurveGeometryCodes.InvalidArgument, "The second argument must be the curve parameter t.");
        var c = (call.Arguments[2] as SymbolExpression)?.Name ?? throw new CurveGeometryRefusal(CurveGeometryCodes.InvalidArgument, "The third argument must be the family parameter c.");
        if (t == c) throw new CurveGeometryRefusal(CurveGeometryCodes.InvalidArgument, "The two parameters must differ.");
        var r = v.Arguments.ToArray();
        var extra = r.SelectMany(Ex.FreeSymbols).Distinct().Where(n => n != t && n != c).ToList();
        if (extra.Count > 0) throw new CurveGeometryRefusal(CurveGeometryCodes.InvalidArgument, $"The family depends on {string.Join(", ", extra)} besides {t} and {c}.");
        var rt = r.Select(e => ParametricCurve.Derivative(e, t)).ToArray();
        var rc = r.Select(e => ParametricCurve.Derivative(e, c)).ToArray();
        var condition = ParametricCurve.Clean(Ex.Sub(Ex.Mul(rt[0], rc[1]), Ex.Mul(rt[1], rc[0])));
        var notes = new List<string?> { $"Envelope where ∂r/∂{t} ∥ ∂r/∂{c}: {Text(condition)} = 0." };
        if (VariationalAlgebra.IsIdenticallyZero(condition) == true)
            return Report(EnvelopeName, Vector(Array.Empty<ExpressionNode>()), ApproximationStatus.Conditional,
                [.. notes, $"{CurveGeometryCodes.DegenerateEnvelope}: the condition holds identically, so every member is tangent to the same curve or the family is a reparametrization of one curve; no envelope is claimed."]);
        string solved, free;
        ExpressionNode value;
        if (SolveLinear(condition, c) is { } cv) (solved, free, value) = (c, t, cv);
        else if (SolveLinear(condition, t) is { } tv) (solved, free, value) = (t, c, tv);
        else
            return Report(EnvelopeName, Vector([condition]), ApproximationStatus.Conditional,
                [.. notes, $"{CurveGeometryCodes.EnvelopeNotEliminated}: the condition is not linear in {c} or {t}, so it is not solved; the envelope is the set of r({t}, {c}) where it holds."]);
        var curve = r.Select(e => ParametricCurve.Display(Ex.Substitute(e, solved, value))).ToArray();
        notes.Add($"Solving gives {solved} = {Text(value)}; the envelope is r({t}, {c}) with that substituted, a curve in {free}.");
        // Tangency: at sample values of the free parameter the envelope's velocity is parallel to ∂r/∂t of the member through the point, and ∂r/∂t ≠ 0.
        var names = new[] { free };
        var env = curve.Select(e => DoubleFunction.TryCompileN(e, names, out var f) ? f : null).ToArray();
        var velocity = curve.Select(e => DoubleFunction.TryCompileN(ParametricCurve.Derivative(e, free), names, out var f) ? f : null).ToArray();
        var rtSub = rt.Select(e => DoubleFunction.TryCompileN(Ex.Substitute(e, solved, value), names, out var f) ? f : null).ToArray();
        var status = ApproximationStatus.Exact;
        var tested = 0;
        var singularEverywhere = VariationalAlgebra.IsIdenticallyZero(Ex.Substitute(rt[0], solved, value)) == true && VariationalAlgebra.IsIdenticallyZero(Ex.Substitute(rt[1], solved, value)) == true;
        if (singularEverywhere)
            return Report(EnvelopeName, Vector(Array.Empty<ExpressionNode>()), ApproximationStatus.Exact,
                [.. notes, $"{CurveGeometryCodes.DiscriminantExtra}: ∂r/∂{t} = 0 all along it, so it is the locus of singular points of the members, not an envelope."]);
        if (env.Concat(velocity).Concat(rtSub).All(f => f is not null))
        {
            foreach (var s in CheckPoints)
            {
                double[] p = [env[0]!([s]), env[1]!([s])], dv = [velocity[0]!([s]), velocity[1]!([s])], m = [rtSub[0]!([s]), rtSub[1]!([s])];
                if (p.Concat(dv).Concat(m).Any(z => !double.IsFinite(z)) || VectorMath.Norm(m) < 1e-8 || VectorMath.Norm(dv) < 1e-8) continue;
                tested++;
                var sine = Math.Abs(dv[0] * m[1] - dv[1] * m[0]) / (VectorMath.Norm(dv) * VectorMath.Norm(m));
                if (sine > 1e-8) { status = ApproximationStatus.Unverified; notes.Add($"{CurveGeometryCodes.Unverified}: at {free} = {G(s)} the envelope crosses the member instead of touching it (sine of the angle {G(sine)})."); break; }
            }
        }
        if (tested == 0 && status == ApproximationStatus.Exact)
        {
            status = ApproximationStatus.Conditional;
            notes.Add($"{CurveGeometryCodes.TangencyUntested}: no sample point could be used, so tangency was not checked.");
        }
        else if (status == ApproximationStatus.Exact) notes.Add($"Tangency checked at {tested} sample values of {free}: the envelope's velocity is parallel to the member's tangent there.");
        return Report(EnvelopeName, Vector(curve), status, notes);
    }

    private static bool IsPolynomialIn(ExpressionNode expression, IReadOnlyList<string> names)
    {
        if (Ex.FreeSymbols(expression).Any(n => !names.Contains(n))) return false;
        try { ExactPolynomial.FromExpression(expression, names); return true; }
        catch (PolynomialOptimizationRefusal) { return false; }
    }

    private static string Fresh(string stem, ExpressionNode avoid)
    {
        var taken = Ex.FreeSymbols(avoid);
        var name = stem;
        while (taken.Contains(name)) name += "q";
        return name;
    }

    /// <summary>The generators of ⟨polynomials⟩ ∩ Q[kept], from a reduced lex basis with the eliminated unknowns first.</summary>
    private static IReadOnlyList<ExpressionNode> Eliminate(IReadOnlyList<ExpressionNode> polynomials, IReadOnlyList<string> eliminated, IReadOnlyList<string> kept)
    {
        var names = eliminated.Concat(kept).ToArray();
        var ring = new GbRing(names.Length, MonomialOrder.Lex(names.Length), CoefficientField.Rationals);
        List<GbPolynomial> generators;
        try { generators = [.. polynomials.Select(p => ring.FromExact(ExactPolynomial.FromExpression(Ex.Tidy(p), names)))]; }
        catch (PolynomialOptimizationRefusal ex) { throw new CurveGeometryRefusal(CurveGeometryCodes.EnvelopeNotEliminated, $"The family is not polynomial in the unknowns being eliminated ({ex.Message})."); }
        try
        {
            var (elimination, _) = IdealOperations.Eliminate(ring, generators, eliminated.Count, new GroebnerBudget(GroebnerLimits.Default));
            return [.. elimination.Select(p => Ex.Tidy(ring.ToExact(p).ToExpression(names)))];
        }
        catch (GroebnerRefusal ex) { throw new CurveGeometryRefusal(CurveGeometryCodes.ResourceLimited, $"The elimination stopped: {ex.Message}."); }
    }

    /// <summary>The distinct non-constant factors of a polynomial, or the polynomial itself when it does not factor.</summary>
    private static IReadOnlyList<ExpressionNode> Factors(ExpressionNode polynomial)
    {
        var factored = PolynomialFactorizationService.Factor(polynomial);
        var node = factored.IsSuccess && factored.Expression is { } f ? f : polynomial;
        var parts = new List<ExpressionNode>();
        void Split(ExpressionNode n)
        {
            switch (n)
            {
                case BinaryExpression { Operator: "*" } product: Split(product.Left); Split(product.Right); break;
                case UnaryExpression { Operator: "-" } negative: Split(negative.Operand); break;
                case BinaryExpression { Operator: "^", Left: var b, Right: var e } when Ex.TryRational(e, out var k) && k.Denominator.IsOne && k > Rational.Zero: Split(b); break;
                default: if (!Ex.TryRational(n, out _) && parts.All(p => p.CanonicalForm != n.CanonicalForm)) parts.Add(n); break;
            }
        }
        Split(node);
        return parts.Count == 0 ? [polynomial] : parts;
    }

    /// <summary>True when g divides h exactly as polynomials in x and y (the remainder of h on division by g alone is zero).</summary>
    private static bool Divides(ExpressionNode g, ExpressionNode h, string x, string y)
    {
        var names = new[] { x, y };
        var ring = new GbRing(2, MonomialOrder.Lex(2), CoefficientField.Rationals);
        try
        {
            var gp = ring.FromExact(ExactPolynomial.FromExpression(g, names));
            var hp = ring.FromExact(ExactPolynomial.FromExpression(h, names));
            return ring.Remainder(hp, [gp], new GroebnerBudget(GroebnerLimits.Default)).IsZero;
        }
        catch (Exception ex) when (ex is PolynomialOptimizationRefusal or GroebnerRefusal) { return false; }
    }

    /// <summary>When e is linear in v (∂²e/∂v² ≡ 0 and ∂e/∂v ≢ 0), the solution v of e = 0; otherwise null.</summary>
    private static ExpressionNode? SolveLinear(ExpressionNode e, string v)
    {
        if (!Ex.FreeSymbols(e).Contains(v)) return null;
        ExpressionNode slope;
        try
        {
            slope = VariationalAlgebra.D(e, v);
            if (VariationalAlgebra.IsIdenticallyZero(VariationalAlgebra.D(slope, v)) != true || Ex.FreeSymbols(slope).Contains(v) || VariationalAlgebra.IsIdenticallyZero(slope) != false) return null;
        }
        catch (VariationsStop) { return null; }
        var intercept = Ex.Substitute(e, v, Ex.Int(0));
        return ParametricCurve.Display(Ex.Div(Ex.Neg(intercept), slope));
    }

    private static Func<double[], double>? Compile3(ExpressionNode e, string x, string y, string c)
        => DoubleFunction.TryCompileN(e, [x, y, c], out var f) ? f : null;

    private static string SolvePoints(IReadOnlyList<ExpressionNode> basis, string x, string y)
    {
        // A lex basis in (x, y) with a linear generator in each variable names the single point.
        var px = basis.Select(b => SolveLinear(b, x)).FirstOrDefault(s => s is not null && Ex.FreeSymbols(s).Count == 0);
        var py = basis.Select(b => SolveLinear(b, y)).FirstOrDefault(s => s is not null && Ex.FreeSymbols(s).Count == 0);
        return px is not null && py is not null ? $" (the single point ({Text(px)}, {Text(py)}))" : "";
    }

    private readonly record struct TangencyCheck(bool Ok, double X, double Y, double C, double Gap);

    /// <summary>
    /// A point (x, y) on g = 0 with a member c through it (F = 0 and ∂F/∂c = 0 there), and whether ∇g ∥ ∇F at that point with ∇F ≠ 0. Null when no
    /// such point is found in the search box |x|, |y| ≤ 10 (c in [0, 2π) for a trigonometric family, |c| ≤ 20 otherwise).
    /// </summary>
    private static TangencyCheck? Tangency(ExpressionNode g, string x, string y, bool trig, ExpressionNode? cOf, string c,
        Func<double[], double>? f, Func<double[], double>? fc, Func<double[], double>? fx, Func<double[], double>? fy)
    {
        if (f is null || fc is null || fx is null || fy is null) return null;
        if (!DoubleFunction.TryCompileN(g, [x, y], out var gf)) return null;
        if (!DoubleFunction.TryCompileN(VariationalAlgebra.D(g, x), [x, y], out var gx) || !DoubleFunction.TryCompileN(VariationalAlgebra.D(g, y), [x, y], out var gy)) return null;
        Func<double[], double>? cf = cOf is not null && DoubleFunction.TryCompileN(cOf, [x, y], out var solved) ? solved : null;
        foreach (var x0 in new[] { 0.31, -0.42, 0.73, 1.37, -1.21, 2.3, 0.05 })
        {
            foreach (var y0 in Roots(z => gf([x0, z]), -10, 10, 4000))
            {
                var candidates = cf is not null ? [cf([x0, y0])] : Roots(z => fc([x0, y0, z]), trig ? 0 : -20, trig ? 2 * Math.PI : 20, 4000);
                foreach (var c0 in candidates)
                {
                    if (!double.IsFinite(c0) || Math.Abs(f([x0, y0, c0])) > 1e-7) continue;
                    double[] ng = [gx([x0, y0]), gy([x0, y0])], nf = [fx([x0, y0, c0]), fy([x0, y0, c0])];
                    var (lg, lf) = (VectorMath.Norm(ng), VectorMath.Norm(nf));
                    if (!(lg > 1e-10) || !(lf > 1e-10)) continue;
                    var sine = Math.Abs(ng[0] * nf[1] - ng[1] * nf[0]) / (lg * lf);
                    return new(sine <= 1e-6, x0, y0, c0, sine);
                }
            }
        }
        return null;
    }

    /// <summary>Simple roots of f on [a, b] found by sign changes on a uniform grid, refined by bisection.</summary>
    private static List<double> Roots(Func<double, double> f, double a, double b, int steps)
    {
        var roots = new List<double>();
        var h = (b - a) / steps;
        var x0 = a;
        var f0 = f(x0);
        for (var i = 1; i <= steps; i++)
        {
            var x1 = a + i * h;
            var f1 = f(x1);
            if (f0 == 0) roots.Add(x0);
            else if (double.IsFinite(f0) && double.IsFinite(f1) && Math.Sign(f0) != Math.Sign(f1) && f1 != 0)
            {
                double lo = x0, hi = x1, flo = f0;
                for (var k = 0; k < 80; k++)
                {
                    var mid = 0.5 * (lo + hi);
                    var fm = f(mid);
                    if (Math.Sign(fm) == Math.Sign(flo)) { lo = mid; flo = fm; } else hi = mid;
                }
                roots.Add(0.5 * (lo + hi));
            }
            (x0, f0) = (x1, f1);
            if (roots.Count > 8) break;
        }
        return roots;
    }
}
