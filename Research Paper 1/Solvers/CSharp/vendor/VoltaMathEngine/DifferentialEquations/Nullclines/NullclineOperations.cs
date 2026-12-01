using System.Collections.Immutable;
using System.Globalization;
using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.FunctionBehavior;
using VoltaMathEngine.Groebner;
using VoltaMathEngine.Multivariable;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.PolynomialOptimization;
using VoltaMathEngine.Solving;
using VoltaMathEngine.Symbolics;
using Ex = VoltaMathEngine.Calculus.Ex;

namespace VoltaMathEngine.DifferentialEquations.Nullclines;

/// <summary>
/// Calculator calls for nullclines, isoclines and equilibria of an autonomous planar system x' = f(x, y), y' = g(x, y), written
/// call(vector(f, g), vector(x, y), ...). A slope field y' = F(x, y) is written call(F, vector(x, y), ...). A window is four rational numbers
/// xmin, xmax, ymin, ymax. Every answer leads its notes with a status; the weakest status of the parts wins.
/// </summary>
internal static class NullclineOperations
{
    internal const string NormalizeName = "nullcline-normalize";
    internal const string NullclinesName = "nullcline-components";
    internal const string GraphName = "nullcline-graph";
    internal const string TraceName = "nullcline-trace";
    internal const string DomainName = "nullcline-domain";
    internal const string EquilibriaName = "nullcline-equilibria";
    internal const string ClassifyName = "nullcline-classify";
    internal const string OverlayName = "nullcline-overlay";
    internal const string ParameterName = "nullcline-parameter";
    internal const string IsoclineName = "isocline-curve";
    internal const string LevelsName = "isocline-levels";
    internal const string IsoTraceName = "isocline-trace";
    internal const string FamilyName = "isocline-family";
    internal const string IsoDomainName = "isocline-domain";
    internal const string SlopeSetName = "isocline-slope-set";
    internal const string ComponentsName = "nullcline-window-components";
    internal const string CheckName = "isocline-check";
    internal const string ViewName = "nullcline-view";

    private const int LevelCap = 25;

    internal static ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =>
    [
        (NormalizeName, "Normalizes an autonomous planar system: simplified f and g, its parameters, its domain and a substitution record; a second-order equation x'' = F becomes x' = v, v' = F: ncnormalize(vector(f, g), vector(x, y)) or ncnormalize(F, vector(x, v))", (e, _) => Guard(e, NormalizeName, "ncnormalize", 2, 2, Normalize)),
        (NullclinesName, "The x-nullcline f = 0 and y-nullcline g = 0 as components with multiplicity, each tagged as a vertical or horizontal line, a line or a curve: nullclines(vector(f, g), vector(x, y))", (e, _) => Guard(e, NullclinesName, "nullclines", 2, 2, Nullclines)),
        (GraphName, "Writes each component of F = 0 as explicit graphs y = φ(x) or x = ψ(y) with their branch domains, and samples them in a window: ncgraph(F, vector(x, y)) or ncgraph(F, vector(x, y), xmin, xmax, ymin, ymax)", (e, _) => Guard(e, GraphName, "ncgraph", 2, 6, Graph)),
        (TraceName, "Traces the curve F = 0 in a window into polylines, with its exact singular points: nctrace(F, vector(x, y), xmin, xmax, ymin, ymax)", (e, _) => Guard(e, TraceName, "nctrace", 6, 6, Trace)),
        (DomainName, "The domain of a planar system or expression: poles, cuts, radicands and holes: ncdomain(vector(f, g), vector(x, y)) or ncdomain(F, vector(x, y))", (e, _) => Guard(e, DomainName, "ncdomain", 2, 2, Domain)),
        (EquilibriaName, "The equilibria as intersections of the nullclines, exact by resultants and a Groebner basis, with intersection and resultant multiplicities and degenerate intersections: ncequilibria(vector(f, g), vector(x, y)) or with a window xmin, xmax, ymin, ymax", (e, _) => Guard(e, EquilibriaName, "ncequilibria", 2, 6, Equilibria)),
        (ClassifyName, "Verifies each equilibrium: residual, Jacobian, eigenvalues and type (node, focus, saddle), refusing the non-hyperbolic ones: ncclassify(vector(f, g), vector(x, y)) or with a window xmin, xmax, ymin, ymax", (e, _) => Guard(e, ClassifyName, "ncclassify", 2, 6, Classify)),
        (OverlayName, "The direction of the field along each nullcline in a window: up or down on the x-nullcline, right or left on the y-nullcline: ncoverlay(vector(f, g), vector(x, y), xmin, xmax, ymin, ymax)", (e, _) => Guard(e, OverlayName, "ncoverlay", 6, 6, Overlay)),
        (ParameterName, "How the number of real equilibria depends on a parameter a: critical values from discriminants, leading coefficients and shared components, and the count on each interval: ncparam(vector(f, g), vector(x, y), a) or ncparam(..., a, lo, hi) or with a window", (e, _) => Guard(e, ParameterName, "ncparam", 3, 9, Parameter)),
        (IsoclineName, "The isocline of slope m of y' = F(x, y): the curve F = m with denominators cleared, its explicit graphs, and the removed set: isocline(F, vector(x, y), m)", (e, _) => Guard(e, IsoclineName, "isocline", 3, 3, Isocline)),
        (LevelsName, "A set of isocline levels, sorted, exact and without duplicates, from a list, a range with a step, or automatically from a window: isolevels(F, vector(x, y), vector(m1, m2, ...)), isolevels(F, vector(x, y), lo, hi, step) or isolevels(F, vector(x, y), auto, xmin, xmax, ymin, ymax)", (e, _) => Guard(e, LevelsName, "isolevels", 3, 8, Levels)),
        (IsoTraceName, "Traces the isocline F = m in a window, with its singular points (critical points of F on the level): isotrace(F, vector(x, y), m, xmin, xmax, ymin, ymax)", (e, _) => Guard(e, IsoTraceName, "isotrace", 7, 7, IsoTrace)),
        (FamilyName, "Traces a family of isoclines in a window in increasing order and checks that different levels do not meet: isofamily(F, vector(x, y), xmin, xmax, ymin, ymax, vector(m1, m2, ...))", (e, _) => Guard(e, FamilyName, "isofamily", 7, 7, Family)),
        (IsoDomainName, "Where the slope F of y' = F is defined, undefined, or vertical, and its holes: isodomain(F, vector(x, y)) or isodomain(vector(f, g), vector(x, y))", (e, _) => Guard(e, IsoDomainName, "isodomain", 2, 2, IsoDomain)),
        (SlopeSetName, "The singular slope set of dy/dx = g/f: vertical where f = 0 and g ≠ 0, indeterminate (no arrow) where f = g = 0: isoslope(vector(f, g), vector(x, y)) or isoslope(F, vector(x, y))", (e, _) => Guard(e, SlopeSetName, "isoslope", 2, 2, SlopeSet)),
        (ComponentsName, "The connected components of F = 0 in a window with a representative point, a bounding box and a status each: nccomponents(F, vector(x, y), xmin, xmax, ymin, ymax)", (e, _) => Guard(e, ComponentsName, "nccomponents", 6, 6, Components)),
        (CheckName, "Checks that the curve G = 0 is the isocline of slope m of y' = F in a window by the largest angle between the field and the slope m along it: isocheck(F, vector(x, y), m, G, xmin, xmax, ymin, ymax)", (e, _) => Guard(e, CheckName, "isocheck", 8, 8, Check)),
        (ViewName, "The combined view: isoclines of dy/dx = g/f at the given levels, the nullclines tagged by role, and the equilibria with their types: ncview(vector(f, g), vector(x, y), xmin, xmax, ymin, ymax, vector(m1, m2, ...))", (e, _) => Guard(e, ViewName, "ncview", 7, 7, View)),
    ];

    private static SymbolicResult Guard(ExpressionNode expression, string operation, string call, int minimum, int maximum, Func<FunctionExpression, string, SymbolicResult> handler)
    {
        if (expression is not FunctionExpression f || f.Name != call || f.Arguments.Length < minimum || f.Arguments.Length > maximum)
            return SymbolicResult.Failed($"The {operation} operation expects {call} with {(minimum == maximum ? minimum.ToString(CultureInfo.InvariantCulture) : $"{minimum} to {maximum}")} arguments.", operation);
        try { return handler(f, operation); }
        catch (NullclineRefusal stop) { return SymbolicResult.Failed($"{stop.Code}: {stop.Message}", operation); }
        catch (FunctionBehaviorRefusal stop) { return SymbolicResult.Failed($"{NullclineCodes.ResourceLimited}: {stop.Message}", operation); }
        catch (GroebnerRefusal stop) { return SymbolicResult.Failed($"{NullclineCodes.ResourceLimited}: {stop.Code}: {stop.Message}", operation); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            return SymbolicResult.Failed($"{NullclineCodes.Unsupported}: {ex.Message}", operation);
        }
    }

    private static SymbolicResult Report(string operation, string answer, NullclineStatus status, IEnumerable<string?> notes)
    {
        var list = new List<string> { $"status: {NullclineStatuses.Word(status)}" };
        list.AddRange(notes.OfType<string>().Where(static n => !string.IsNullOrWhiteSpace(n)));
        if (status == NullclineStatus.Exact && answer.Contains('≈'))
        {
            // The decisions are exact, but some printed values are decimals of exact algebraic numbers: say so instead of claiming exact arithmetic throughout.
            var (disposition, strength) = ApproximationStatuses.Report(ApproximationStatus.Exact);
            return Calculus.Variations.VariationsOperations.Report(operation, LiteralExpression.Text(answer), disposition, strength, [], ApproximateDisplayDetail,
                [ApproximateDisplayLine, .. list.Distinct(StringComparer.Ordinal)], statusLine: false);
        }
        return ApproximationOperations.Report(operation, LiteralExpression.Text(answer), NullclineStatuses.Strength(status), list.Distinct(StringComparer.Ordinal));
    }

    internal const string ApproximateDisplayLine = "Status: exact. Every decision was made in exact arithmetic; the values marked ≈ are decimal approximations of exact algebraic numbers.";

    private const string ApproximateDisplayDetail = "every decision was made in exact arithmetic; the values marked ≈ are decimal approximations";

    // ---- arguments ---------------------------------------------------------------------------------------------------------------------------------

    private static IReadOnlyList<ExpressionNode> Items(ExpressionNode node) => node is FunctionExpression { Name: "vector" } v ? v.Arguments : [node];

    private static (string X, string Y) Variables(ExpressionNode node)
    {
        var items = Items(node);
        if (items.Count != 2) throw new NullclineRefusal(NullclineCodes.DimensionNotTwo, $"the system needs exactly two state variables, given as vector(x, y); {items.Count} were given");
        if (items[0] is not SymbolExpression { Name: var x } || items[1] is not SymbolExpression { Name: var y })
            throw new NullclineRefusal(NullclineCodes.InvalidArgument, "each state variable must be a single name, as in vector(x, y)");
        if (string.Equals(x, y, StringComparison.OrdinalIgnoreCase)) throw new NullclineRefusal(NullclineCodes.InvalidArgument, "the two state variables must be different names");
        return (x, y);
    }

    private sealed record Planar(ExpressionNode F, ExpressionNode G, string X, string Y, List<string> Parameters, List<string> Record, ExpressionNode RawF, ExpressionNode RawG);

    /// <summary>The system from vector(f, g) and vector(x, y), simplified, refused when it is not autonomous or not two-dimensional.</summary>
    private static Planar System(FunctionExpression call, int si = 0, int vi = 1, bool secondOrder = false)
    {
        var (x, y) = Variables(call.Arguments[vi]);
        var record = new List<string>();
        ExpressionNode f, g;
        if (call.Arguments[si] is FunctionExpression { Name: "vector" } v)
        {
            if (v.Arguments.Length != 2) throw new NullclineRefusal(NullclineCodes.DimensionNotTwo, $"the system needs exactly two components, given as vector(f, g); {v.Arguments.Length} were given");
            (f, g) = (v.Arguments[0], v.Arguments[1]);
        }
        else if (secondOrder)
        {
            (f, g) = (Ex.Sym(y), call.Arguments[si]);
            record.Add($"the second-order equation {x}'' = {Display(g)} is written as {x}' = {y}, {y}' = {Display(g)} with {y} = {x}'");
        }
        else throw new NullclineRefusal(NullclineCodes.DimensionNotTwo, "the system must be given as vector(f, g) with two components");
        return Prepare(f, g, x, y, record);
    }

    private static Planar Prepare(ExpressionNode f, ExpressionNode g, string x, string y, List<string> record)
    {
        var symbols = Ex.FreeSymbols(f).Concat(Ex.FreeSymbols(g)).Distinct(StringComparer.Ordinal).ToList();
        if (x != "t" && y != "t" && symbols.Contains("t"))
            throw new NullclineRefusal(NullclineCodes.NonAutonomous, "the right-hand side depends on t, so the nullclines move with time; only autonomous systems have fixed nullclines");
        var parameters = new List<string>();
        foreach (var name in symbols.Where(s => s != x && s != y))
        {
            if (string.Equals(name, x, StringComparison.OrdinalIgnoreCase) || string.Equals(name, y, StringComparison.OrdinalIgnoreCase))
            {
                var fresh = name + "_1";
                while (symbols.Contains(fresh, StringComparer.OrdinalIgnoreCase)) fresh += "1";
                f = Ex.Substitute(f, name, Ex.Sym(fresh));
                g = Ex.Substitute(g, name, Ex.Sym(fresh));
                record.Add($"the parameter {name} differs from a state variable only in case and is renamed {fresh}");
                parameters.Add(fresh);
            }
            else parameters.Add(name);
        }
        return new(Simplify(f), Simplify(g), x, y, parameters, record, f, g);
    }

    /// <summary>
    /// A small expression goes through the general simplifier, which keeps a factored form the user wrote. A large polynomial, or a quotient of two,
    /// is put in expanded form exactly and without cancelling, which keeps every hole, because the general simplifier's cost grows too fast on dense
    /// polynomials of high degree.
    /// </summary>
    private const int SimplifierTerms = 12;

    private static ExpressionNode Simplify(ExpressionNode node)
    {
        if (SparsePolynomial.TryFromExpression(node, out var p))
        {
            PlanarAlgebra.CheckDegree(p);
            return p.Terms.Count <= SimplifierTerms ? PlanarAlgebra.SimplifyBounded(node) : p.ToDisplayExpression();
        }
        if (node is BinaryExpression { Operator: "/" } q && SparsePolynomial.TryFromExpression(q.Left, out var n) && SparsePolynomial.TryFromExpression(q.Right, out var d) && !d.IsZero
            && n.Terms.Count + d.Terms.Count > SimplifierTerms)
        {
            PlanarAlgebra.CheckDegree(n, d);
            return PlanarAlgebra.IsConstant(d) ? n.Multiply(PlanarAlgebra.Constant(Rational.One / d.Terms.Values.Single())).ToDisplayExpression() : Ex.Div(n.ToDisplayExpression(), d.ToDisplayExpression());
        }
        return PlanarAlgebra.SimplifyBounded(node);
    }

    private static Rational Number(ExpressionNode node, string role)
    {
        if (Ex.TryRational(node, out var value)) return value;
        if (Ex.TryRational(Simplify(node), out value)) return value;
        throw new NullclineRefusal(NullclineCodes.InvalidArgument, $"the {role} must be a rational number");
    }

    private static PlaneWindow Window(FunctionExpression call, int start)
    {
        var w = new PlaneWindow(Number(call.Arguments[start], "window end xmin"), Number(call.Arguments[start + 1], "window end xmax"),
            Number(call.Arguments[start + 2], "window end ymin"), Number(call.Arguments[start + 3], "window end ymax"));
        if (w.XMin >= w.XMax || w.YMin >= w.YMax) throw new NullclineRefusal(NullclineCodes.InvalidArgument, "the window needs xmin < xmax and ymin < ymax");
        return w;
    }

    private static PlaneWindow? OptionalWindow(FunctionExpression call, int start)
    {
        if (call.Arguments.Length == start) return null;
        if (call.Arguments.Length != start + 4) throw new NullclineRefusal(NullclineCodes.InvalidArgument, "a window needs four numbers xmin, xmax, ymin, ymax");
        return Window(call, start);
    }

    /// <summary>The numerator and denominator of a rational expression in x and y; null when it is not rational. Refuses symbolic parameters.</summary>
    private static (SparsePolynomial N, SparsePolynomial D)? Rational2(ExpressionNode node, string x, string y)
    {
        if (!SolverSupport.TryRationalFunction(node, out var n, out var d)) return null;
        if (!PlanarAlgebra.OnlyIn(n, x, y) || !PlanarAlgebra.OnlyIn(d, x, y))
            throw new NullclineRefusal(NullclineCodes.Parameters, $"{Display(node)} has a symbolic parameter; give it a value, or use ncparam to compare parameter values");
        PlanarAlgebra.CheckDegree(n, d);
        return (n, d);
    }

    /// <summary>The numerator and denominator before cancellation, so a common factor is seen as a hole.</summary>
    private static (SparsePolynomial N, SparsePolynomial D)? Uncancelled(ExpressionNode node, string x, string y)
    {
        if (node is BinaryExpression { Operator: "/" } q && SparsePolynomial.TryFromExpression(q.Left, out var n) && SparsePolynomial.TryFromExpression(q.Right, out var d)
            && PlanarAlgebra.OnlyIn(n, x, y) && PlanarAlgebra.OnlyIn(d, x, y))
        {
            PlanarAlgebra.CheckDegree(n, d);
            return (n, d);
        }
        return Rational2(node, x, y);
    }

    private static PolySystem? Polynomial(Planar s)
    {
        var f = Uncancelled(s.RawF, s.X, s.Y);
        var g = Uncancelled(s.RawG, s.X, s.Y);
        if (f is null || g is null) return null;
        // A factor shared by a numerator and its denominator is cancelled for the analysis and kept as a hole, where no equilibrium can lie.
        var (nf, df, hf) = Cancel(f.Value.N, f.Value.D, s.X, s.Y);
        var (ng, dg, hg) = Cancel(g.Value.N, g.Value.D, s.X, s.Y);
        var holes = hf.Multiply(hg);
        return new(nf, df, ng, dg) { Holes = PlanarAlgebra.IsConstant(holes) ? null : holes };
    }

    private static (SparsePolynomial N, SparsePolynomial D, SparsePolynomial Hole) Cancel(SparsePolynomial n, SparsePolynomial d, string x, string y)
    {
        if (n.IsZero || PlanarAlgebra.IsConstant(d)) return (n, d, PlanarAlgebra.Constant(Rational.One));
        var common = PlanarAlgebra.Gcd(n, d, x, y);
        if (PlanarAlgebra.IsConstant(common)) return (n, d, PlanarAlgebra.Constant(Rational.One));
        return (PlanarAlgebra.ExactDivide(n, common, x, y), PlanarAlgebra.ExactDivide(d, common, x, y), common);
    }

    private static string Display(ExpressionNode node) => PlanarAlgebra.Display(node);

    private static string Num(double v) => ExplicitGraphs.Number(v);

    // ---- normalize ---------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult Normalize(FunctionExpression call, string operation)
    {
        var s = System(call, secondOrder: true);
        var notes = new List<string>(s.Record);
        var status = NullclineStatus.Exact;
        notes.Add(s.Parameters.Count == 0 ? "parameters: none" : "parameters: " + string.Join(", ", s.Parameters));
        foreach (var (name, node) in new[] { ("f", s.F), ("g", s.G) })
        {
            var (text, conditional) = DomainText(node, s.X, s.Y);
            notes.Add($"domain of {name}: {text}");
            if (conditional) status = NullclineStatus.Conditional;
        }
        if (Polynomial(s) is { } p)
            notes.Add(PlanarAlgebra.IsConstant(p.Df) && PlanarAlgebra.IsConstant(p.Dg) ? "the system is polynomial" : "the system is rational");
        else notes.Add("the system is not rational: the nullclines are traced numerically");
        return Report(operation, $"{s.X}' = {Display(s.F)}, {s.Y}' = {Display(s.G)}", status, notes);
    }

    private static (string Text, bool Conditional) DomainText(ExpressionNode node, string x, string y)
    {
        var domain = MultivariableDomainAnalyzer.Analyze(new MultivariableFunction([x, y], node));
        var parts = domain.Constraints.Select(static c => c.Relation switch
        {
            DomainRelation.NonZero => $"{Display(c.Subject)} ≠ 0 ({c.Reason})",
            DomainRelation.Positive => $"{Display(c.Subject)} > 0 ({c.Reason})",
            DomainRelation.NonNegative => $"{Display(c.Subject)} ≥ 0 ({c.Reason})",
            _ => $"{Display(c.Subject)} holds ({c.Reason})",
        }).Distinct().ToList();
        var text = parts.Count == 0 ? "the whole plane" : string.Join("; ", parts);
        if (!domain.Unresolved.IsDefaultOrEmpty && domain.Unresolved.Length > 0)
            text += "; unresolved: " + string.Join(", ", domain.Unresolved.Select(Display));
        if (Uncancelled(node, x, y) is { } q)
        {
            if (parts.Count == 0 && !PlanarAlgebra.IsConstant(q.D)) text = $"{PlanarAlgebra.Display(q.D)} ≠ 0 (a denominator must not be zero)";
            var common = PlanarAlgebra.Gcd(q.N, q.D, x, y);
            if (!q.N.IsZero && !PlanarAlgebra.IsConstant(common)) text += $"; hole: the factor {PlanarAlgebra.Display(common)} cancels, so the points where {PlanarAlgebra.Equation(common)} are removed although the simplified expression is defined there";
        }
        return (text, !domain.Unresolved.IsDefaultOrEmpty && domain.Unresolved.Length > 0);
    }

    // ---- nullclines and graphs ---------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult Nullclines(FunctionExpression call, string operation)
    {
        var s = System(call);
        var notes = new List<string>();
        var statuses = new List<NullclineStatus>();
        var parts = new List<string>();
        foreach (var (role, name, node) in new[] { ("x-nullcline", "f", s.RawF), ("y-nullcline", "g", s.RawG) })
        {
            var (text, status, more) = ZeroSet(node, s.X, s.Y, $"{role} ({name} = 0)");
            parts.Add(text);
            statuses.Add(status);
            notes.AddRange(more);
        }
        return Report(operation, string.Join("; ", parts), NullclineStatuses.Weakest(statuses), notes);
    }

    /// <summary>The components of node = 0 with multiplicity, the removed set and the explicit forms.</summary>
    private static (string Text, NullclineStatus Status, List<string> Notes) ZeroSet(ExpressionNode node, string x, string y, string label)
    {
        var notes = new List<string>();
        var rational = Uncancelled(node, x, y);
        if (rational is null)
            return ($"{label}: {Display(node)} = 0 [implicit curve, not decomposed into components: not a polynomial]", NullclineStatus.Exact, notes);
        var (n, d) = rational.Value;
        if (n.IsZero) return ($"{label}: the whole plane (the component is identically zero)", NullclineStatus.Exact, notes);
        var components = ZeroComponents(node, n, d, x, y, notes);
        var status = components.All(static c => c.IrreducibilityCertified) ? NullclineStatus.Exact : NullclineStatus.Conditional;
        if (status == NullclineStatus.Conditional) notes.Add("a curve marked 'irreducibility not certified' may split further over Q: no multivariate factorization provider is registered");
        var items = components.Select(c => $"{c.Text(x, y)} [{c.Kind}, multiplicity {c.Multiplicity}{(c.IrreducibilityCertified ? "" : ", irreducibility not certified")}]").ToList();
        var text = items.Count == 0 ? "no real points" : string.Join(" ∪ ", items);
        if (!PlanarAlgebra.IsConstant(d)) text += $", without the points where {PlanarAlgebra.Equation(d)}";
        foreach (var c in components)
            if (ExplicitGraphs.Branches(c, x, y) is { } branches && c.Shape is ComponentShape.Line or ComponentShape.Curve)
                notes.Add($"{c.Text(x, y)}: " + string.Join("; ", branches.Select(static b => b.Text)));
        return ($"{label}: {text}", status, notes);
    }

    /// <summary>The components of N = 0, without those that cancel against the denominator: the expression is undefined along them.</summary>
    private static List<PlaneComponent> ZeroComponents(ExpressionNode node, SparsePolynomial n, SparsePolynomial d, string x, string y, List<string> notes)
    {
        var components = PlanarAlgebra.IsConstant(n) ? [] : PlanarAlgebra.Decompose(node is BinaryExpression { Operator: "/" } q ? q.Left : node, n, x, y);
        if (!PlanarAlgebra.IsConstant(d))
            foreach (var c in components.ToList())
                if (PlanarAlgebra.Same(PlanarAlgebra.Gcd(c.Polynomial, d, x, y), c.Polynomial, x, y))
                {
                    components.Remove(c);
                    notes.Add($"{c.Text(x, y)} cancels against the denominator, so it is a hole of the expression and not part of the zero set");
                }
        return components;
    }

    private static SymbolicResult Graph(FunctionExpression call, string operation)
    {
        var (x, y) = Variables(call.Arguments[1]);
        var window = OptionalWindow(call, 2);
        var node = call.Arguments[0];
        var rational = Uncancelled(node, x, y) ?? throw new NullclineRefusal(NullclineCodes.NotExplicit, "the expression is not rational, so no explicit branch is formed; trace it with nctrace");
        var (n, d) = rational;
        if (n.IsZero) throw new NullclineRefusal(NullclineCodes.NotExplicit, "the expression is identically zero, so its zero set is the whole plane");
        var notes = new List<string>();
        var components = ZeroComponents(node, n, d, x, y, notes);
        if (components.Count == 0) return Report(operation, $"{Display(node)} = 0 has no real points: the zero set is empty", NullclineStatus.Exact, notes);
        var statuses = new List<NullclineStatus> { NullclineStatus.Exact };
        var lines = new List<string>();
        var explicitCount = 0;
        foreach (var c in components)
        {
            var branches = ExplicitGraphs.Branches(c, x, y);
            if (branches is null) { lines.Add($"{c.Text(x, y)}: not explicit in either variable (trace it with nctrace)"); continue; }
            explicitCount++;
            var label = c.Multiplicity > 1 ? $" (multiplicity {c.Multiplicity})" : "";
            lines.Add($"{c.Text(x, y)}{label}: " + string.Join("; ", branches.Select(static b => b.Text)));
            foreach (var b in branches.Where(static b => b.Remark is not null)) notes.Add(b.Remark!);
            if (window is null) continue;
            foreach (var b in branches)
            {
                var overX = b.Over == x;
                var sample = ExplicitGraphs.Sample(b, overX ? window.X0 : window.Y0, overX ? window.X1 : window.Y1, overX ? window.Y0 : window.X0, overX ? window.Y1 : window.X1);
                var oriented = new SampledBranch([.. sample.Pieces.Select(p => (IReadOnlyList<(double X, double Y)>)[.. p.Select(t => overX ? t : (t.Y, t.X))])], sample.ErrorEstimate);
                notes.Add($"{b.Solved} = {Display(b.Expression)}: {ExplicitGraphs.Summary(oriented)}");
            }
            statuses.Add(NullclineStatus.Numerical);
        }
        if (explicitCount == 0) throw new NullclineRefusal(NullclineCodes.NotExplicit, "no component can be solved for x or y as a graph; trace it with nctrace");
        if (!PlanarAlgebra.IsConstant(d)) notes.Add($"the points where {PlanarAlgebra.Equation(d)} are removed");
        if (window is not null) notes.Add("the sampled polylines are numerical; the branch formulas and domains are exact");
        return Report(operation, string.Join(" | ", lines), NullclineStatuses.Weakest(statuses), notes);
    }

    // ---- tracing and components --------------------------------------------------------------------------------------------------------------------

    private static (ExpressionNode Expression, List<string> Notes) Traceable(ExpressionNode node, string x, string y)
    {
        var notes = new List<string>();
        if (Uncancelled(node, x, y) is { } q && !PlanarAlgebra.IsConstant(q.D))
        {
            var (n, _, hole) = Cancel(q.N, q.D, x, y);
            notes.Add($"the numerator {PlanarAlgebra.Display(n)} is traced; the points where {PlanarAlgebra.Equation(q.D)} are not on the curve");
            if (!PlanarAlgebra.IsConstant(hole)) notes.Add($"the factor {PlanarAlgebra.Display(hole)} cancels against the denominator and is not traced");
            return (n.ToExpression(), notes);
        }
        return (Simplify(node), notes);
    }

    private static SymbolicResult Trace(FunctionExpression call, string operation)
    {
        var (x, y) = Variables(call.Arguments[1]);
        var window = Window(call, 2);
        var (expression, notes) = Traceable(call.Arguments[0], x, y);
        var trace = CurveTracer.Trace(expression, x, y, window);
        return Report(operation, TraceText(trace), trace.Status, notes.Concat(TraceNotes(trace)));
    }

    private static string TraceText(TraceResult trace)
    {
        var curves = trace.Curves.Count == 0 ? "no traced curve" : $"{trace.Curves.Count} polyline(s) with {trace.PointCount} points";
        var singular = trace.Singular.Count == 0 ? "no singular point" : $"{trace.Singular.Count} singular point(s)";
        return $"{curves}; {singular}; {trace.Components.Count} component(s) in the window";
    }

    private static IEnumerable<string> TraceNotes(TraceResult trace)
    {
        foreach (var s in trace.Singular) yield return "singular point " + s.Description;
        foreach (var (c, i) in trace.Curves.Select(static (c, i) => (c, i)))
        {
            var (x0, y0, x1, y1) = c.Box;
            yield return $"polyline {i + 1}: {c.Points.Count} points from {CurveTracer.PointText(c.Points[0].X, c.Points[0].Y)} to {CurveTracer.PointText(c.Points[^1].X, c.Points[^1].Y)}{(c.Closed ? ", closed" : "")}, box [{Num(x0)}, {Num(x1)}] × [{Num(y0)}, {Num(y1)}]";
        }
        foreach (var n in trace.Notes) yield return n;
        yield return "traced topology is never reported as certified: no certified plane-curve topology provider is registered";
    }

    private static SymbolicResult Components(FunctionExpression call, string operation)
    {
        var (x, y) = Variables(call.Arguments[1]);
        var window = Window(call, 2);
        var (expression, notes) = Traceable(call.Arguments[0], x, y);
        var trace = CurveTracer.Trace(expression, x, y, window);
        var text = trace.Components.Count == 0 ? "no component in the window" : $"{trace.Components.Count} component(s): " + string.Join("; ", trace.Components.Select(static c => c.Text));
        return Report(operation, text, trace.Status, notes.Concat(TraceNotes(trace)));
    }

    // ---- domain --------------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult Domain(FunctionExpression call, string operation)
    {
        var (x, y) = Variables(call.Arguments[1]);
        var items = Items(call.Arguments[0]);
        if (items.Count > 2) throw new NullclineRefusal(NullclineCodes.DimensionNotTwo, "give one expression or a system vector(f, g)");
        var parts = new List<string>();
        var conditional = false;
        var names = items.Count == 1 ? new[] { "F" } : ["f", "g"];
        for (var i = 0; i < items.Count; i++)
        {
            var (text, c) = DomainText(items[i], x, y);
            parts.Add($"{names[i]}: {text}");
            conditional |= c;
        }
        var notes = new List<string> { conditional ? "a part of the domain was not resolved and is stated as a condition" : "every condition is exact" };
        return Report(operation, string.Join(" | ", parts), conditional ? NullclineStatus.Conditional : NullclineStatus.Exact, notes);
    }

    // ---- equilibria ----------------------------------------------------------------------------------------------------------------------------------

    private static (EquilibriumAnalysis.Result Result, Planar System) Locate(FunctionExpression call)
    {
        var s = System(call);
        var window = OptionalWindow(call, 2);
        if (Polynomial(s) is { } p) return (EquilibriumAnalysis.Exact(p, s.X, s.Y, window), s);
        if (window is null) throw new NullclineRefusal(NullclineCodes.Unsupported, "the system is not rational, so its equilibria are localized numerically and need a window xmin, xmax, ymin, ymax");
        return (EquilibriumAnalysis.Numerical(s.F, s.G, s.X, s.Y, window), s);
    }

    private static SymbolicResult Equilibria(FunctionExpression call, string operation)
    {
        var (result, _) = Locate(call);
        var items = result.Points.Select(static e =>
        {
            var parts = new List<string>();
            if (e.IntersectionMultiplicity > 0) parts.Add($"intersection multiplicity {e.IntersectionMultiplicity}");
            if (e.ResultantMultiplicity > 0) parts.Add($"multiplicity {e.ResultantMultiplicity} as a root of the resultant");
            if (e.Degeneracy is not null) parts.Add(e.Degeneracy);
            if (e.OnBoundary) parts.Add("on the window boundary");
            return parts.Count == 0 ? e.Text : $"{e.Text} ({string.Join(", ", parts)})";
        }).ToList();
        var text = items.Count == 0 ? "no real equilibrium" : $"{items.Count} equilibri{(items.Count == 1 ? "um" : "a")}: " + string.Join("; ", items);
        return Report(operation, text, result.Status, result.Notes);
    }

    private static SymbolicResult Classify(FunctionExpression call, string operation)
    {
        var (result, _) = Locate(call);
        var notes = new List<string>(result.Notes);
        var items = new List<string>();
        foreach (var e in result.Points)
        {
            items.Add($"{e.Text}: {e.Jacobian}, {e.Eigenvalues}, {e.Type}");
            notes.Add($"{e.Text}: {e.Residual}");
            if (e.NonHyperbolic) notes.Add($"{e.Text}: {NullclineCodes.NonHyperbolic}: the linearization has an eigenvalue with zero real part, so its type is not decided here");
        }
        if (result.Points.Count > 0 && result.Points.All(static e => e.NonHyperbolic))
            throw new NullclineRefusal(NullclineCodes.NonHyperbolic, string.Join("; ", result.Points.Select(static e => $"{e.Text}: {e.Jacobian}, {e.Eigenvalues}, {e.Type}")));
        var text = items.Count == 0 ? "no real equilibrium" : string.Join("; ", items);
        if (result.Status == NullclineStatus.Exact && result.Points.Any(static e => e.Jacobian.StartsWith("J ≈", StringComparison.Ordinal)))
            notes.Add("at an irrational equilibrium the type is decided from the exact signs of det J, tr J and tr² − 4 det J at the exact algebraic point; the J and eigenvalues printed there with ≈ are decimal approximations");
        return Report(operation, text, result.ClassifiedStatus, notes);
    }

    // ---- overlay -------------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult Overlay(FunctionExpression call, string operation)
    {
        var s = System(call);
        var window = Window(call, 2);
        var p = Polynomial(s) ?? throw new NullclineRefusal(NullclineCodes.Unsupported, "the direction overlay needs a polynomial or rational system");
        var notes = new List<string>();
        var statuses = new List<NullclineStatus>();
        var parts = new List<string>();
        foreach (var (role, zero, other, otherDen, positive, negative) in new[]
                 { ("x-nullcline", p.Nf, p.Ng, p.Dg, "up", "down"), ("y-nullcline", p.Ng, p.Nf, p.Df, "right", "left") })
        {
            if (PlanarAlgebra.IsConstant(zero)) { parts.Add($"{role}: empty"); continue; }
            var signed = other.Multiply(otherDen); // same sign as other/otherDen where defined
            foreach (var c in PlanarAlgebra.Decompose(zero.ToExpression(), zero, s.X, s.Y))
            {
                var (text, status) = Direction(c, signed, s.X, s.Y, window, positive, negative);
                parts.Add($"{role} {c.Text(s.X, s.Y)}: {text}");
                statuses.Add(status);
            }
        }
        notes.Add("on the x-nullcline the field is vertical (up when g > 0); on the y-nullcline it is horizontal (right when f > 0); at an equilibrium it vanishes");
        return Report(operation, string.Join("; ", parts), NullclineStatuses.Weakest(statuses), notes);
    }

    /// <summary>The sign of q along one component inside the window: exact for vertical and horizontal lines at rational positions, numerical otherwise.</summary>
    private static (string Text, NullclineStatus Status) Direction(PlaneComponent c, SparsePolynomial q, string x, string y, PlaneWindow window, string positive, string negative)
    {
        if (c.Shape is ComponentShape.VerticalLine or ComponentShape.HorizontalLine && c.Constant!.Rational is { } value)
        {
            var vertical = c.Shape == ComponentShape.VerticalLine;
            var along = vertical ? y : x;
            if (vertical ? (value < window.XMin || value > window.XMax) : (value < window.YMin || value > window.YMax)) return ("outside the window", NullclineStatus.Exact);
            var restricted = PlanarAlgebra.Univariate(PlanarAlgebra.Substitute(q, vertical ? x : y, value), along);
            var chart = SignChart(restricted, vertical ? window.YMin : window.XMin, vertical ? window.YMax : window.XMax);
            return (string.Join(", ", chart.Select(seg => $"{(seg.Sign > 0 ? positive : seg.Sign < 0 ? negative : "zero (equilibria)")} for {along} ∈ {seg.Interval}")), NullclineStatus.Exact);
        }
        if (c.Shape == ComponentShape.Line && LineChart(c.Polynomial, q, x, y, window, positive, negative) is { } line) return (line, NullclineStatus.Exact);
        var trace = CurveTracer.Trace(c.Polynomial.ToExpression(), x, y, window);
        if (!DoubleFunction.TryCompile2(q.ToExpression(), x, y, out var fq)) return ("not evaluated", NullclineStatus.Unverified);
        var runs = new List<string>();
        foreach (var curve in trace.Curves)
        {
            var start = curve.Points[0];
            var sign = Math.Sign(fq(start.X, start.Y));
            for (var i = 1; i < curve.Points.Count; i++)
            {
                var sNext = Math.Sign(fq(curve.Points[i].X, curve.Points[i].Y));
                if (sNext == sign && i < curve.Points.Count - 1) continue;
                var end = curve.Points[i];
                runs.Add($"{(sign > 0 ? positive : sign < 0 ? negative : "zero")} from {CurveTracer.PointText(start.X, start.Y)} to {CurveTracer.PointText(end.X, end.Y)}");
                start = end;
                sign = sNext;
            }
        }
        return (runs.Count == 0 ? "no traced point in the window" : string.Join(", ", runs), NullclineStatuses.Weakest(trace.Status, NullclineStatus.Numerical));
    }

    /// <summary>
    /// The exact sign of q along the line a·x + b·y + c = 0 inside the window: y = −(a·x + c)/b is put into q, and the sign chart of the result is
    /// taken over the x-interval where the line lies in the window.
    /// </summary>
    private static string? LineChart(SparsePolynomial line, SparsePolynomial q, string x, string y, PlaneWindow window, string positive, string negative)
    {
        static Rational Value(SparsePolynomial p) => p.IsZero ? Rational.Zero : p.LeadingCoefficient;
        var a = Value(line.CoefficientOf(x, 1));
        var b = Value(line.CoefficientOf(y, 1));
        var c = Value(line.CoefficientOf(x, 0).CoefficientOf(y, 0));
        if (b == Rational.Zero || a == Rational.Zero) return null;
        // y = −(a/b)·x − c/b lies in [ymin, ymax] for x between the two values below.
        var atLow = -(b * window.YMin + c) / a;
        var atHigh = -(b * window.YMax + c) / a;
        var (first, second) = atLow < atHigh ? (atLow, atHigh) : (atHigh, atLow);
        var lo = first > window.XMin ? first : window.XMin;
        var hi = second < window.XMax ? second : window.XMax;
        if (lo > hi) return "outside the window";
        var along = PlanarAlgebra.Constant(-c / b).Add(PlanarAlgebra.Variable(x).Scale(-a / b));
        var restricted = PlanarAlgebra.Univariate(q.Compose(y, along), x);
        if (lo == hi) return $"only the point {x} = {PolynomialRealRoots.Describe(lo)} is in the window";
        var chart = SignChart(restricted, lo, hi);
        return string.Join(", ", chart.Select(seg => $"{(seg.Sign > 0 ? positive : seg.Sign < 0 ? negative : "zero (equilibria)")} for {x} ∈ {seg.Interval}"));
    }

    /// <summary>The exact sign of a univariate polynomial on the pieces of [lo, hi] between its real roots, and at the roots.</summary>
    private static List<(string Interval, int Sign)> SignChart(RPoly p, Rational lo, Rational hi)
    {
        if (p.IsZero) return [($"[{PolynomialRealRoots.Describe(lo)}, {PolynomialRealRoots.Describe(hi)}]", 0)];
        var roots = PlanarAlgebra.RealRoots(p).Select(static r => r.Point).Where(r => r.CompareTo(ExactPoint.Of(lo)) > 0 && r.CompareTo(ExactPoint.Of(hi)) < 0).ToList();
        var ends = new List<ExactPoint> { ExactPoint.Of(lo) };
        ends.AddRange(roots);
        ends.Add(ExactPoint.Of(hi));
        var chart = new List<(string, int)>();
        for (var i = 0; i + 1 < ends.Count; i++)
        {
            var sample = ExactPoint.Between(ends[i], ends[i + 1]);
            var sign = p.Evaluate(sample).Numerator.Sign;
            var left = i == 0 ? "[" : "(";
            var right = i + 2 == ends.Count ? "]" : ")";
            chart.Add(($"{left}{ends[i].Text}, {ends[i + 1].Text}{right}", sign));
            if (i + 2 < ends.Count) chart.Add(($"{{{ends[i + 1].Text}}}", 0));
        }
        return chart;
    }

    // ---- parameter comparison ----------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult Parameter(FunctionExpression call, string operation)
    {
        var (x, y) = Variables(call.Arguments[1]);
        if (call.Arguments[2] is not SymbolExpression { Name: var a } || a == x || a == y) throw new NullclineRefusal(NullclineCodes.InvalidArgument, "the parameter must be a single name different from the state variables");
        var items = Items(call.Arguments[0]);
        if (items.Count != 2) throw new NullclineRefusal(NullclineCodes.DimensionNotTwo, "the system must be given as vector(f, g) with two components");
        Rational? lo = null, hi = null;
        PlaneWindow? window = null;
        if (call.Arguments.Length is 4 or 6 or 7 or 8) throw new NullclineRefusal(NullclineCodes.InvalidArgument, "give the parameter interval as two numbers lo, hi, optionally followed by a window xmin, xmax, ymin, ymax");
        if (call.Arguments.Length >= 5)
        {
            lo = Number(call.Arguments[3], "parameter end lo");
            hi = Number(call.Arguments[4], "parameter end hi");
            if (lo >= hi) throw new NullclineRefusal(NullclineCodes.InvalidArgument, "the parameter interval needs lo < hi");
        }
        if (call.Arguments.Length == 9) window = Window(call, 5);
        var names = new[] { x, y, a };
        if (!SparsePolynomial.TryFromExpression(Simplify(items[0]), out var f) || !SparsePolynomial.TryFromExpression(Simplify(items[1]), out var g)
            || !f.Terms.Keys.Concat(g.Terms.Keys).All(m => m.Exponents.Keys.All(k => names.Contains(k, StringComparer.OrdinalIgnoreCase))))
            throw new NullclineRefusal(NullclineCodes.Unsupported, "the parameter comparison needs a system polynomial in the state variables and the one parameter");
        PlanarAlgebra.CheckDegree(f, g);
        PlanarAlgebra.CheckBezout(f, g);
        if (Ex.FreeSymbols(items[0]).Concat(Ex.FreeSymbols(items[1])).Contains("t") && x != "t" && y != "t")
            throw new NullclineRefusal(NullclineCodes.NonAutonomous, "the right-hand side depends on t");

        var budget = new GroebnerBudget(GroebnerLimits.Default with { Seconds = 10 });
        var ef = ExactPolynomial.FromExpression(f.ToExpression(), names);
        var eg = ExactPolynomial.FromExpression(g.ToExpression(), names);
        var critical = new List<(ExactPoint Value, string Why)>();
        var notes = new List<string>();
        void AddRoots(RPoly p, string why)
        {
            if (p.IsZero || p.IsConstant) return;
            foreach (var (root, _) in PlanarAlgebra.RealRoots(p)) critical.Add((root, why));
        }
        SparsePolynomial Sparse(ExactPolynomial e) => SparsePolynomial.TryFromExpression(e.ToExpression(names), out var s) ? s : throw new NullclineRefusal(NullclineCodes.Unsupported, "a resultant could not be converted");

        foreach (var (eliminate, keep, index) in new[] { (y, x, 1), (x, y, 0) })
        {
            var r = Sparse(IdealOperations.Resultant(ef, eg, index, budget));
            if (r.IsZero) throw new NullclineRefusal(NullclineCodes.SharedComponent, "the nullclines share a curve for every value of the parameter");
            // Shared components at isolated parameter values: the content of the resultant in the kept variable.
            var asBi = PlanarAlgebra.ToBi(r, keep, a);
            AddRoots(PlanarAlgebra.Content(asBi), $"the resultant eliminating {eliminate} vanishes identically: the nullclines share a curve");
            AddRoots(PlanarAlgebra.Primitive(asBi).Lead, $"the leading coefficient of the resultant in {keep} vanishes: an equilibrium escapes to infinity");
            var primitive = PlanarAlgebra.FromBi(PlanarAlgebra.Primitive(asBi), keep, a);
            if (primitive.DegreeIn(keep) <= 0) continue;
            var squareFree = PlanarAlgebra.SquareFreePieces(primitive, keep, a).Aggregate(PlanarAlgebra.Constant(Rational.One), static (acc, piece) => acc.Multiply(piece.Poly));
            if (squareFree.DegreeIn(keep) >= 1)
            {
                var discriminant = PlanarAlgebra.ResultantIn(squareFree, squareFree.Derivative(keep), keep, a);
                AddRoots(discriminant, $"the discriminant in {keep} of the square-free resultant vanishes: two equilibria meet in projection");
            }
        }
        if (window is not null)
        {
            foreach (var (variable, value) in new[] { (x, window.XMin), (x, window.XMax), (y, window.YMin), (y, window.YMax) })
            {
                var other = variable == x ? y : x;
                var fe = PlanarAlgebra.Substitute(f, variable, value);
                var ge = PlanarAlgebra.Substitute(g, variable, value);
                if (fe.IsZero || ge.IsZero) continue;
                var r = PlanarAlgebra.ResultantIn(fe, ge, other, a);
                AddRoots(r, $"an equilibrium crosses the window edge {variable} = {PolynomialRealRoots.Describe(value)}");
            }
        }
        critical = [.. critical.OrderBy(static c => c.Value)];
        var distinct = new List<(ExactPoint Value, List<string> Why)>();
        foreach (var (value, why) in critical)
        {
            if (distinct.Count > 0 && distinct[^1].Value.Same(value)) { if (!distinct[^1].Why.Contains(why)) distinct[^1].Why.Add(why); }
            else distinct.Add((value, [why]));
        }
        if (lo is not null) distinct = [.. distinct.Where(c => c.Value.CompareTo(ExactPoint.Of(lo.Value)) >= 0 && c.Value.CompareTo(ExactPoint.Of(hi!.Value)) <= 0)];

        // Counts at a rational sample inside each interval and at each rational critical value.
        var pieces = new List<string>();
        var bounds = new List<ExactPoint?> { lo is null ? null : ExactPoint.Of(lo.Value) };
        bounds.AddRange(distinct.Select(static d => (ExactPoint?)d.Value));
        bounds.Add(hi is null ? null : ExactPoint.Of(hi.Value));
        var status = NullclineStatus.Exact;
        for (var i = 0; i + 1 < bounds.Count; i++)
        {
            var (left, right) = (bounds[i], bounds[i + 1]);
            if (left is not null && right is not null && left.Same(right)) continue;
            var sample = left is null && right is null ? Rational.Zero : left is null ? right!.Below() : right is null ? left.Above() : ExactPoint.Between(left, right);
            var count = CountAt(f, g, x, y, a, sample, window);
            pieces.Add($"{a} ∈ {Interval(left, right, lo is not null && i == 0, hi is not null && i + 2 == bounds.Count)}: {count}");
            if (i + 2 < bounds.Count)
            {
                var c = bounds[i + 1]!;
                if (c.Rational is { } rc) pieces.Add($"{a} = {c.Text}: {CountAt(f, g, x, y, a, rc, window)}");
                else { pieces.Add($"{a} = {c.Text}: not counted (an irrational critical value)"); status = NullclineStatus.Conditional; }
            }
        }
        foreach (var d in distinct) notes.Add($"critical value {a} = {d.Value.Text}: {string.Join("; ", d.Why)}");
        if (distinct.Count == 0) notes.Add("no critical value: the number of real equilibria does not change");
        notes.Add("the count on each open interval is computed exactly at one rational sample value; it is constant there because every value where real equilibria can appear, merge or escape is a critical value");
        if (status == NullclineStatus.Conditional) notes.Add("the count at an irrational critical value is not computed");
        var text = "number of real equilibria" + (window is null ? "" : " in the window") + ": " + string.Join("; ", pieces);
        return Report(operation, text, status, notes);
    }

    private static string Interval(ExactPoint? left, ExactPoint? right, bool leftClosed, bool rightClosed)
        => (left is null ? "(−∞" : (leftClosed ? "[" : "(") + left.Text) + ", " + (right is null ? "∞)" : right.Text + (rightClosed ? "]" : ")"));

    private static string CountAt(SparsePolynomial f, SparsePolynomial g, string x, string y, string a, Rational value, PlaneWindow? window)
    {
        var fs = PlanarAlgebra.Substitute(f, a, value);
        var gs = PlanarAlgebra.Substitute(g, a, value);
        if (fs.IsZero || gs.IsZero || !PlanarAlgebra.IsConstant(PlanarAlgebra.Gcd(fs, gs, x, y))) return "a curve of equilibria";
        var result = EquilibriumAnalysis.Exact(new PolySystem(fs, PlanarAlgebra.Constant(Rational.One), gs, PlanarAlgebra.Constant(Rational.One)), x, y, window);
        return result.Points.Count.ToString(CultureInfo.InvariantCulture);
    }

    // ---- isoclines -----------------------------------------------------------------------------------------------------------------------------------

    /// <summary>The slope F of y' = F as numerator and denominator before cancellation; a vector(f, g) gives F = g/f.</summary>
    private static (ExpressionNode Slope, (SparsePolynomial N, SparsePolynomial D)? Parts) Slope(ExpressionNode node, string x, string y)
    {
        var items = Items(node);
        if (items.Count == 2)
        {
            var f = Uncancelled(items[0], x, y);
            var g = Uncancelled(items[1], x, y);
            var slope = Ex.Div(items[1], items[0]);
            if (f is null || g is null) return (slope, null);
            return (slope, (g.Value.N.Multiply(f.Value.D), f.Value.N.Multiply(g.Value.D)));
        }
        if (items.Count != 1) throw new NullclineRefusal(NullclineCodes.DimensionNotTwo, "give the slope F or the system vector(f, g)");
        var symbols = Ex.FreeSymbols(node);
        if (x != "t" && y != "t" && symbols.Contains("t")) throw new NullclineRefusal(NullclineCodes.NonAutonomous, "the slope depends on t, so the isoclines move with time");
        return (node, Uncancelled(node, x, y));
    }

    private static string IsoclineText(SparsePolynomial n, SparsePolynomial d, Rational m, string x, string y, List<string> notes, out NullclineStatus status)
    {
        status = NullclineStatus.Exact;
        var p = n.Subtract(d.Scale(m));
        var removed = PlanarAlgebra.IsConstant(d) ? "" : $", without the points where {PlanarAlgebra.Equation(d)}";
        if (p.IsZero) return $"the whole plane{removed} (the slope is constantly {PolynomialRealRoots.Describe(m)})";
        if (PlanarAlgebra.IsConstant(p)) return "empty: the slope never equals " + PolynomialRealRoots.Describe(m);
        var components = ZeroComponents(p.ToExpression(), p, d, x, y, notes);
        if (components.Count == 0) return "no real points" + removed;
        var parts = new List<string>();
        foreach (var c in components)
        {
            var branches = ExplicitGraphs.Branches(c, x, y);
            var main = branches is { Count: > 0 } && c.Shape is ComponentShape.Line or ComponentShape.Curve ? string.Join("; ", branches.Select(static b => b.Text)) : c.Text(x, y);
            parts.Add(main + (c.Multiplicity > 1 ? $" (multiplicity {c.Multiplicity})" : ""));
            if (!c.IrreducibilityCertified) { status = NullclineStatus.Conditional; notes.Add($"{c.Text(x, y)}: irreducibility over Q is not certified"); }
        }
        var common = PlanarAlgebra.Gcd(n, d, x, y);
        if (!PlanarAlgebra.IsConstant(common)) notes.Add($"hole: {PlanarAlgebra.Display(common)} divides both the numerator and the denominator, so the points where {PlanarAlgebra.Equation(common)} are removed although the cleared equation contains them");
        return string.Join(" ∪ ", parts) + removed;
    }

    private static SymbolicResult Isocline(FunctionExpression call, string operation)
    {
        var (x, y) = Variables(call.Arguments[1]);
        var (slope, parts) = Slope(call.Arguments[0], x, y);
        if (call.Arguments[2] is SymbolExpression { Name: var m } && m != x && m != y && !Ex.TryRational(call.Arguments[2], out _))
            return SymbolicIsocline(parts, x, y, m, operation);
        var level = Number(call.Arguments[2], "slope m");
        if (parts is null)
            return Report(operation, $"{Display(slope)} = {PolynomialRealRoots.Describe(level)} [implicit, not rational: trace it with isotrace]", NullclineStatus.Exact, ["the expression is not rational, so no denominators are cleared"]);
        var notes = new List<string> { $"cleared: {PlanarAlgebra.Display(parts.Value.N)} − ({PolynomialRealRoots.Describe(level)})·({PlanarAlgebra.Display(parts.Value.D)}) = 0" };
        var text = IsoclineText(parts.Value.N, parts.Value.D, level, x, y, notes, out var status);
        return Report(operation, $"slope {PolynomialRealRoots.Describe(level)}: {text}", status, notes);
    }

    /// <summary>An isocline with a symbolic slope m when N − m·D is of degree one in a state variable: one explicit graph in terms of m.</summary>
    private static SymbolicResult SymbolicIsocline((SparsePolynomial N, SparsePolynomial D)? parts, string x, string y, string m, string operation)
    {
        if (parts is null) throw new NullclineRefusal(NullclineCodes.Parameters, "a symbolic slope needs a rational slope expression");
        var (n, d) = parts.Value;
        var p = n.Subtract(d.Multiply(PlanarAlgebra.Variable(m)));
        foreach (var (solved, over) in new[] { (y, x), (x, y) })
        {
            if (p.DegreeIn(solved) != 1) continue;
            var a1 = p.CoefficientOf(solved, 1);
            var a0 = p.CoefficientOf(solved, 0);
            var expression = PlanarAlgebra.SimplifyBounded(Ex.Div(a0.Scale(-Rational.One).ToExpression(), a1.ToExpression()));
            var removed = PlanarAlgebra.IsConstant(d) ? "" : $", for {PlanarAlgebra.Display(d)} ≠ 0";
            var zero = PlanarAlgebra.IsConstant(a1) ? "" : $" where {PlanarAlgebra.Display(a1)} ≠ 0";
            return Report(operation, $"slope {m}: {solved} = {Display(expression)}{zero}{removed}", NullclineStatus.Exact,
                [$"cleared: {PlanarAlgebra.Display(p)} = 0", $"for each value of {m} the isocline is this graph over {over}"]);
        }
        throw new NullclineRefusal(NullclineCodes.Parameters, "with a symbolic slope the cleared equation must be of degree one in x or y; give m a value");
    }

    private static List<Rational> LevelList(ExpressionNode node)
    {
        var items = Items(node);
        if (items.Count == 0) throw new NullclineRefusal(NullclineCodes.InvalidArgument, "the level list is empty");
        var levels = items.Select(i => Number(i, "level")).Distinct().OrderBy(static r => r).ToList();
        if (levels.Count > LevelCap) throw new NullclineRefusal(NullclineCodes.InvalidArgument, $"at most {LevelCap} levels are allowed");
        return levels;
    }

    private static SymbolicResult Levels(FunctionExpression call, string operation)
    {
        var (x, y) = Variables(call.Arguments[1]);
        var (slope, parts) = Slope(call.Arguments[0], x, y);
        List<Rational> levels;
        var notes = new List<string>();
        var status = NullclineStatus.Exact;
        var count = call.Arguments.Length;
        if (count == 3) { levels = LevelList(call.Arguments[2]); notes.Add("levels from the list, sorted, without duplicates"); }
        else if (count == 5)
        {
            var lo = Number(call.Arguments[2], "lowest level");
            var hi = Number(call.Arguments[3], "highest level");
            var step = Number(call.Arguments[4], "step");
            if (step <= Rational.Zero || lo > hi) throw new NullclineRefusal(NullclineCodes.InvalidArgument, "the range needs lo ≤ hi and a positive step");
            var n = (hi - lo) / step;
            var k = (int)BigInteger.Divide(n.Numerator, n.Denominator);
            if (k + 1 > LevelCap) throw new NullclineRefusal(NullclineCodes.InvalidArgument, $"the range gives {k + 1} levels; at most {LevelCap} are allowed");
            levels = [.. Enumerable.Range(0, k + 1).Select(i => lo + step * new Rational(i, 1))];
            notes.Add($"levels from {PolynomialRealRoots.Describe(lo)} in steps of {PolynomialRealRoots.Describe(step)} up to {PolynomialRealRoots.Describe(hi)}");
        }
        else if (count is 7 or 8 && call.Arguments[2] is SymbolExpression { Name: "auto" })
        {
            var window = Window(call, 3);
            var wanted = count == 8 ? (int)Number(call.Arguments[7], "level count").ToDouble() : 7;
            if (wanted < 1 || wanted > LevelCap) throw new NullclineRefusal(NullclineCodes.InvalidArgument, $"the level count must be between 1 and {LevelCap}");
            levels = AutoLevels(slope, x, y, window, wanted, notes);
            status = NullclineStatus.Numerical;
        }
        else throw new NullclineRefusal(NullclineCodes.InvalidArgument, "give a list vector(m1, ...), a range lo, hi, step, or auto followed by a window");
        var lines = new List<string>();
        foreach (var level in levels)
        {
            if (parts is null) { lines.Add($"m = {PolynomialRealRoots.Describe(level)}: {Display(slope)} = {PolynomialRealRoots.Describe(level)}"); continue; }
            var text = IsoclineText(parts.Value.N, parts.Value.D, level, x, y, notes, out var s);
            status = NullclineStatuses.Weakest(status, s);
            lines.Add($"m = {PolynomialRealRoots.Describe(level)}: {text}");
        }
        notes.Insert(0, "levels: " + string.Join(", ", levels.Select(PolynomialRealRoots.Describe)));
        return Report(operation, string.Join("; ", lines), status, notes);
    }

    private static List<Rational> AutoLevels(ExpressionNode slope, string x, string y, PlaneWindow window, int wanted, List<string> notes)
    {
        if (!DoubleFunction.TryCompile2(slope, x, y, out var f)) throw new NullclineRefusal(NullclineCodes.Unsupported, "the slope could not be evaluated to choose levels");
        var values = new List<double>();
        for (var i = 0; i <= 40; i++)
            for (var j = 0; j <= 40; j++)
            {
                var v = f(window.X0 + (window.X1 - window.X0) * i / 40, window.Y0 + (window.Y1 - window.Y0) * j / 40);
                if (double.IsFinite(v)) values.Add(v);
            }
        if (values.Count == 0) throw new NullclineRefusal(NullclineCodes.Unsupported, "the slope is undefined at every sample point of the window");
        values.Sort();
        // The 5th and 95th percentiles keep a pole from swallowing the range.
        var low = values[(int)(0.05 * (values.Count - 1))];
        var high = values[(int)(0.95 * (values.Count - 1))];
        var raw = Math.Max(high - low, 1e-12) / Math.Max(1, wanted - 1);
        var exponent = (int)Math.Floor(Math.Log10(raw));
        var magnitude = exponent >= 0 ? new Rational(BigInteger.Pow(10, exponent), 1) : new Rational(1, BigInteger.Pow(10, -exponent));
        var step = new[] { 1, 2, 5, 10 }.Select(k => magnitude * new Rational(k, 1)).First(s => s.ToDouble() >= raw * (1 - 1e-12));
        var first = (int)Math.Ceiling(low / step.ToDouble());
        var last = (int)Math.Floor(high / step.ToDouble());
        var levels = Enumerable.Range(first, Math.Max(0, last - first + 1)).Select(k => step * new Rational(k, 1)).ToList();
        if (!levels.Contains(Rational.Zero)) levels.Add(Rational.Zero);
        levels = [.. levels.Distinct().OrderBy(static r => r)];
        if (levels.Count > LevelCap) { levels = [.. levels.OrderBy(static r => Math.Abs(r.ToDouble())).Take(LevelCap).OrderBy(static r => r)]; notes.Add($"the automatic levels were capped at {LevelCap}"); }
        notes.Add($"automatic levels: multiples of {PolynomialRealRoots.Describe(step)} across the sampled slope range [{Num(low)}, {Num(high)}] (5th to 95th percentile of a 41 × 41 grid), with 0 always included; cap {LevelCap}");
        return levels;
    }

    private static ExpressionNode LevelExpression(ExpressionNode slope, (SparsePolynomial N, SparsePolynomial D)? parts, Rational level)
        => parts is { } q ? q.N.Subtract(q.D.Scale(level)).ToExpression() : Simplify(Ex.Sub(slope, Ex.Rat(level)));

    private static SymbolicResult IsoTrace(FunctionExpression call, string operation)
    {
        var (x, y) = Variables(call.Arguments[1]);
        var (slope, parts) = Slope(call.Arguments[0], x, y);
        var level = Number(call.Arguments[2], "slope m");
        var window = Window(call, 3);
        var expression = LevelExpression(slope, parts, level);
        if (SparsePolynomial.TryFromExpression(expression, out var p) && PlanarAlgebra.IsConstant(p))
            return Report(operation, p.IsZero ? "the whole window: the slope is constantly " + PolynomialRealRoots.Describe(level) : "empty: the slope never equals " + PolynomialRealRoots.Describe(level), NullclineStatus.Exact, []);
        var trace = CurveTracer.Trace(expression, x, y, window);
        var notes = new List<string> { "the singular points of the isocline are the critical points of the cleared F on this level (all partial derivatives vanish)" };
        if (parts is { } q && !PlanarAlgebra.IsConstant(q.D)) notes.Add($"points where {PlanarAlgebra.Equation(q.D)} are removed from the traced curve");
        return Report(operation, $"slope {PolynomialRealRoots.Describe(level)}: " + TraceText(trace), trace.Status, notes.Concat(TraceNotes(trace)));
    }

    private static SymbolicResult Family(FunctionExpression call, string operation)
    {
        var (x, y) = Variables(call.Arguments[1]);
        var (slope, parts) = Slope(call.Arguments[0], x, y);
        var window = Window(call, 2);
        var levels = LevelList(call.Arguments[6]);
        var (lines, notes, status) = TraceFamily(slope, parts, levels, x, y, window);
        return Report(operation, string.Join("; ", lines), status, notes);
    }

    private static (List<string> Lines, List<string> Notes, NullclineStatus Status) TraceFamily(ExpressionNode slope, (SparsePolynomial N, SparsePolynomial D)? parts, List<Rational> levels,
        string x, string y, PlaneWindow window)
    {
        var lines = new List<string>();
        var notes = new List<string>();
        var statuses = new List<NullclineStatus>();
        var traced = new List<(Rational Level, TraceResult? Trace)>();
        foreach (var level in levels)
        {
            var expression = LevelExpression(slope, parts, level);
            if (SparsePolynomial.TryFromExpression(expression, out var p) && PlanarAlgebra.IsConstant(p))
            {
                lines.Add($"m = {PolynomialRealRoots.Describe(level)}: {(p.IsZero ? "the whole window" : "empty")}");
                traced.Add((level, null));
                continue;
            }
            var trace = CurveTracer.Trace(expression, x, y, window);
            traced.Add((level, trace));
            statuses.Add(trace.Status);
            lines.Add($"m = {PolynomialRealRoots.Describe(level)}: " + (trace.Curves.Count == 0 && trace.Components.Count == 0 ? "no points in the window (outside the range of F there)" : TraceText(trace)));
        }
        // Different levels of one function cannot meet where it is defined.
        // The slope is undefined where a denominator vanishes: the cleared D of a rational slope, otherwise every divisor and negative-power base in it.
        var divisors = new List<Func<double, double, double>>();
        foreach (var divisor in parts is { } q ? [q.D.ToExpression()] : Divisors(slope))
            if (DoubleFunction.TryCompile2(divisor, x, y, out var fd)) divisors.Add(fd);
        var meetings = 0;
        for (var i = 0; i < traced.Count; i++)
            for (var j = i + 1; j < traced.Count; j++)
            {
                if (traced[i].Trace is not { } a || traced[j].Trace is not { } b) continue;
                foreach (var (px, py) in Intersections(a.Curves, b.Curves))
                {
                    var scale = window.Span * 1e-3;
                    if (divisors.Any(d => Math.Abs(d(px, py)) <= scale)) continue; // where the slope is undefined, as at a common point of all levels
                    meetings++;
                    if (meetings <= 3) notes.Add($"the levels {PolynomialRealRoots.Describe(traced[i].Level)} and {PolynomialRealRoots.Describe(traced[j].Level)} appear to meet near {CurveTracer.PointText(px, py)}, away from every denominator of the slope; two levels of one function cannot meet where it is defined, so the slope is undefined there in a way not visible as a denominator, or the trace is inaccurate");
                }
            }
        if (meetings > 0) statuses.Add(NullclineStatus.Unverified);
        else notes.Add("pairwise disjointness: no two traced levels meet where the slope is defined");
        notes.Add("levels in increasing order; a level outside the range of the slope in the window has no traced points");
        return (lines, notes, NullclineStatuses.Weakest(statuses.Append(NullclineStatus.Numerical)));
    }

    /// <summary>The divisors and the bases of negative powers in an expression: where one of them is zero the expression is undefined.</summary>
    private static List<ExpressionNode> Divisors(ExpressionNode node)
    {
        var result = new List<ExpressionNode>();
        void Walk(ExpressionNode n)
        {
            switch (n)
            {
                case BinaryExpression { Operator: "/" } q: result.Add(q.Right); Walk(q.Left); Walk(q.Right); return;
                case BinaryExpression { Operator: "^" } p when Ex.TryRational(p.Right, out var e) && e.Numerator.Sign < 0: result.Add(p.Left); Walk(p.Left); return;
                case BinaryExpression b: Walk(b.Left); Walk(b.Right); return;
                case UnaryExpression u: Walk(u.Operand); return;
                case FunctionExpression f: foreach (var a in f.Arguments) Walk(a); return;
            }
        }
        Walk(node);
        return result;
    }

    private static IEnumerable<(double X, double Y)> Intersections(List<TracedCurve> a, List<TracedCurve> b)
    {
        foreach (var ca in a)
            foreach (var cb in b)
                for (var i = 0; i + 1 < ca.Points.Count; i++)
                    for (var j = 0; j + 1 < cb.Points.Count; j++)
                        if (SegmentIntersection(ca.Points[i], ca.Points[i + 1], cb.Points[j], cb.Points[j + 1]) is { } hit) yield return hit;
    }

    private static (double X, double Y)? SegmentIntersection((double X, double Y) p1, (double X, double Y) p2, (double X, double Y) q1, (double X, double Y) q2)
    {
        var r = (X: p2.X - p1.X, Y: p2.Y - p1.Y);
        var s = (X: q2.X - q1.X, Y: q2.Y - q1.Y);
        var denominator = r.X * s.Y - r.Y * s.X;
        if (Math.Abs(denominator) < 1e-300) return null;
        var t = ((q1.X - p1.X) * s.Y - (q1.Y - p1.Y) * s.X) / denominator;
        var u = ((q1.X - p1.X) * r.Y - (q1.Y - p1.Y) * r.X) / denominator;
        return t >= 0 && t <= 1 && u >= 0 && u <= 1 ? (p1.X + t * r.X, p1.Y + t * r.Y) : null;
    }

    private static SymbolicResult IsoDomain(FunctionExpression call, string operation)
    {
        var (x, y) = Variables(call.Arguments[1]);
        var (slope, parts) = Slope(call.Arguments[0], x, y);
        if (parts is null)
        {
            var (text, conditional) = DomainText(slope, x, y);
            return Report(operation, $"defined where {text}", conditional ? NullclineStatus.Conditional : NullclineStatus.Exact, ["the slope is not rational: no vertical set is formed"]);
        }
        var (n, d) = parts.Value;
        if (PlanarAlgebra.IsConstant(d)) return Report(operation, "defined on the whole plane; no undefined or vertical points", NullclineStatus.Exact, []);
        var notes = new List<string>();
        var common = PlanarAlgebra.Gcd(n, d, x, y);
        var reducedD = PlanarAlgebra.ExactDivide(d, common, x, y);
        var pieces = new List<string> { $"defined where {PlanarAlgebra.Display(d)} ≠ 0", $"undefined on {PlanarAlgebra.Equation(d)}" };
        if (!PlanarAlgebra.IsConstant(reducedD)) pieces.Add($"vertical (infinite slope) on {PlanarAlgebra.Equation(reducedD)} away from the points where the numerator also vanishes");
        if (!PlanarAlgebra.IsConstant(common)) pieces.Add($"hole along {PlanarAlgebra.Equation(common)}: the factor cancels, so the slope has a finite limit there but is undefined");
        notes.Add("the slope is F = numerator/denominator with the denominator as written");
        return Report(operation, string.Join("; ", pieces), NullclineStatus.Exact, notes);
    }

    private static SymbolicResult SlopeSet(FunctionExpression call, string operation)
    {
        var (x, y) = Variables(call.Arguments[1]);
        var (_, parts) = Slope(call.Arguments[0], x, y);
        if (parts is null) throw new NullclineRefusal(NullclineCodes.Unsupported, "the singular slope set needs a rational slope or system");
        var (g, f) = parts.Value; // dy/dx = g/f
        var notes = new List<string> { "dy/dx = g/f; where f = 0 and g ≠ 0 the slope is vertical, where f = g = 0 it is indeterminate and no arrow is drawn" };
        if (PlanarAlgebra.IsConstant(f)) return Report(operation, f.IsZero ? "the slope is undefined everywhere" : "no vertical or indeterminate point: f never vanishes", NullclineStatus.Exact, notes);
        var common = PlanarAlgebra.Gcd(f, g, x, y);
        var parts2 = new List<string>();
        var vertical = PlanarAlgebra.IsConstant(common) ? f : PlanarAlgebra.ExactDivide(f, common, x, y);
        var components = PlanarAlgebra.IsConstant(vertical) ? [] : PlanarAlgebra.Decompose(vertical.ToExpression(), vertical, x, y);
        parts2.Add("vertical on " + (components.Count == 0 ? "no real curve" : string.Join(" ∪ ", components.Select(c => c.Text(x, y)))) + " away from the indeterminate points");
        if (!PlanarAlgebra.IsConstant(common))
        {
            parts2.Add($"indeterminate along the whole curve {PlanarAlgebra.Equation(common)} (f and g share it)");
            f = PlanarAlgebra.ExactDivide(f, common, x, y);
            g = PlanarAlgebra.ExactDivide(g, common, x, y);
        }
        if (!g.IsZero && !PlanarAlgebra.IsConstant(f) && !PlanarAlgebra.IsConstant(g))
        {
            var solved = ExactPlanarSolver.Solve(f, g, x, y);
            if (solved is { } s)
            {
                var points = s.Real.Select(p => CurveTracer.ExactText(p, x, y)).ToList();
                parts2.Add("indeterminate at " + (points.Count == 0 ? "no real point" : string.Join(", ", points)));
            }
        }
        return Report(operation, string.Join("; ", parts2), NullclineStatus.Exact, notes);
    }

    private static SymbolicResult Check(FunctionExpression call, string operation)
    {
        var (x, y) = Variables(call.Arguments[1]);
        var (slope, _) = Slope(call.Arguments[0], x, y);
        var level = Number(call.Arguments[2], "slope m");
        var candidate = Simplify(call.Arguments[3]);
        var window = Window(call, 4);
        if (!DoubleFunction.TryCompile2(slope, x, y, out var f)) throw new NullclineRefusal(NullclineCodes.Unsupported, "the slope could not be evaluated");
        var trace = CurveTracer.Trace(candidate, x, y, window);
        var target = Math.Atan(level.ToDouble());
        var worst = 0.0;
        (double X, double Y)? offending = null;
        var checkedCount = 0;
        var skipped = 0;
        const double tolerance = 1e-6;
        foreach (var point in trace.Curves.SelectMany(static c => c.Points.Count == 2 ? Subdivide(c.Points[0], c.Points[1], 256) : c.Points))
        {
            var v = f(point.X, point.Y);
            if (!double.IsFinite(v)) { skipped++; continue; }
            checkedCount++;
            var deviation = Math.Abs(Math.Atan(v) - target);
            deviation = Math.Min(deviation, Math.PI - deviation); // slopes are directions modulo π, so a vertical slope is compared by angle
            if (deviation > worst) { worst = deviation; offending = point; }
        }
        if (checkedCount == 0) throw new NullclineRefusal(NullclineCodes.Unsupported, "no point of the candidate curve where the slope is defined lies in the window");
        var notes = new List<string>
        {
            $"{checkedCount} traced points compared; {skipped} skipped where the slope is undefined",
            $"tolerance {Num(tolerance)} rad on the angle between the field direction and the slope {PolynomialRealRoots.Describe(level)}",
        };
        if (worst > tolerance)
            return Report(operation, $"not the isocline: the largest angle deviation is {Num(worst)} rad at {CurveTracer.PointText(offending!.Value.X, offending.Value.Y)}", NullclineStatus.Unverified, notes);
        return Report(operation, $"consistent: the largest angle deviation is {Num(worst)} rad along {Display(candidate)} = 0", NullclineStatuses.Weakest(NullclineStatus.Numerical, trace.Status), notes);
    }

    /// <summary>Points spread evenly along an exact straight segment, all of them on the line.</summary>
    private static IEnumerable<(double X, double Y)> Subdivide((double X, double Y) a, (double X, double Y) b, int pieces)
    {
        for (var i = 0; i <= pieces; i++) yield return (a.X + (b.X - a.X) * i / pieces, a.Y + (b.Y - a.Y) * i / pieces);
    }

    // ---- combined view -------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult View(FunctionExpression call, string operation)
    {
        var s = System(call);
        var window = Window(call, 2);
        var levels = LevelList(call.Arguments[6]);
        var statuses = new List<NullclineStatus>();
        var notes = new List<string>();
        var (slope, parts) = Slope(new FunctionExpression("vector", [s.F, s.G]), s.X, s.Y);
        var (lines, familyNotes, familyStatus) = TraceFamily(slope, parts, levels, s.X, s.Y, window);
        statuses.Add(familyStatus);
        notes.AddRange(familyNotes);
        var sections = new List<string> { "isoclines of dy/dx = g/f: " + string.Join("; ", lines) };
        foreach (var (role, name, node, tag) in new[] { ("y-nullcline", "g", s.RawG, "the slope-0 isocline: horizontal field"), ("x-nullcline", "f", s.RawF, "the infinite-slope isocline where g ≠ 0: vertical field") })
        {
            var (text, status, more) = ZeroSet(node, s.X, s.Y, $"{role} ({name} = 0, {tag})");
            sections.Add(text);
            statuses.Add(status);
        }
        try
        {
            var poly = Polynomial(s);
            var result = poly is not null ? EquilibriumAnalysis.Exact(poly, s.X, s.Y, window) : EquilibriumAnalysis.Numerical(s.F, s.G, s.X, s.Y, window);
            statuses.Add(result.ClassifiedStatus);
            sections.Add("equilibria: " + (result.Points.Count == 0 ? "none in the window" : string.Join("; ", result.Points.Select(static e => $"{e.Text} {e.Type}"))));
        }
        catch (NullclineRefusal refusal) when (refusal.Code == NullclineCodes.SharedComponent)
        {
            sections.Add("equilibria: " + refusal.Message);
            statuses.Add(NullclineStatus.Conditional);
        }
        notes.Add("the weakest status of the isoclines, the nullclines and the equilibria is reported");
        return Report(operation, string.Join(" | ", sections), NullclineStatuses.Weakest(statuses), notes);
    }
}
