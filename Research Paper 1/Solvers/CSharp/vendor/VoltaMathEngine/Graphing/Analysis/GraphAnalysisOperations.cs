using System.Collections.Immutable;
using System.Globalization;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Variations;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Groebner;
using VoltaMathEngine.MinimalSurfaces;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.PolynomialOptimization;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Ui;

namespace VoltaMathEngine.Graphing.Analysis;

/// <summary>
/// Calculator calls that analyse a graph the way a calculus course reads one: what happens at a point (one-sided limits, the kind of break,
/// corners, cusps, vertical tangents, inflection, asymptote behaviour), the analyse-graph tools of a graphing calculator (area between curves, a
/// cobweb of an iteration), the singular points and branches of a real algebraic curve, exact intersections with their multiplicity and the contact
/// order of two graphs, membership of a point in a semialgebraic region, the critical members and bifurcations of a family, derivative and
/// accumulation graphs, the accuracy of a series or Padé approximation, and fractional-derivative and variational views.
/// Each call consumes the engine's existing limit, continuity, Gröbner, envelope, Padé, fractional-calculus and Euler–Lagrange providers rather
/// than repeating them; where a needed provider is missing it refuses with a provider-missing code instead of approximating the answer.
/// </summary>
internal static partial class GraphAnalysisOperations
{
    internal const string PointName = "graph-point-diagnostics";
    internal const string AreaBetweenName = "graph-area-between";
    internal const string CobwebName = "graph-cobweb";
    internal const string SingularName = "algebraic-curve-singular-points";
    internal const string ContactName = "graph-contact-order";
    internal const string IntersectName = "algebraic-curve-intersection";
    internal const string RegionName = "semialgebraic-region-membership";
    internal const string FamilyName = "curve-family-critical-members";
    internal const string BifurcationDiagramName = "bifurcation-diagram-points";
    internal const string DerivativeGraphName = "derivative-graph-diagnostics";
    internal const string AccumulationName = "accumulation-graph";
    internal const string SeriesName = "series-approximation-diagnostics";
    internal const string PadePolesName = "pade-pole-diagnostics";
    internal const string FractionalViewName = "fractional-derivative-view";
    internal const string ExtremalName = "variational-extremal-check";
    internal const string TangentName = "graph-tangent-normal";
    internal const string ArcLengthName = "graph-arc-length";
    internal const string TransportWeakName = "transport-weak-solution";

    public static ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All { get; } =
    [
        (PointName, "What the graph of f does at x = a: the one-sided limits, the kind of break (continuous, hole, jump, infinite, oscillatory, endpoint), whether it has a corner, cusp or vertical tangent, whether a is an inflection point and how a vertical asymptote is approached: graphpoint(f, x, a)", (e, _) => Guard(e, PointName, "graphpoint", 3, 3, Point)),
        (AreaBetweenName, "The area between the graphs of f and g over [a, b]: the crossing points inside, the signed integral of f − g on each piece, and the total area as the sum of their absolute values: areabetween(f, g, x, a, b)", (e, _) => Guard(e, AreaBetweenName, "areabetween", 5, 5, AreaBetween)),
        (CobwebName, "The cobweb of the iteration x → g(x) from x0 for n steps: the iterates, whether they settle on a fixed point or a cycle, and the multiplier |g′| that decides its stability; on the 2D graph it draws the staircase: cobweb(g, x, x0, n)", (e, _) => Guard(e, CobwebName, "cobweb", 4, 4, Cobweb)),
        (SingularName, "The singular points of the real plane curve F(x, y) = 0 with their multiplicity, tangent cone and type (node, acnode, cusp, tacnode, ordinary m-fold point), found exactly from F = F_x = F_y = 0: curvesingular(F, x, y)", (e, _) => Guard(e, SingularName, "curvesingular", 3, 3, Singular)),
        (ContactName, "The order of contact of the graphs of f and g at x = a: the first derivative of f − g that is not zero there, and whether the graphs cross (odd order) or touch (even order): contact(f, g, x, a)", (e, _) => Guard(e, ContactName, "contact", 4, 4, Contact)),
        (IntersectName, "The real intersection points of two plane curves, each implicit, a graph y = f(x) or parametric vector(X(t), Y(t), t, tmin, tmax), with their intersection multiplicity, the complex points and the points at infinity, any shared curve with the intersections of what is left, and whether the list is complete: intersect(F, G, x, y) or intersect(F, G, x, y, vector(xmin, xmax), vector(ymin, ymax))", (e, _) => Guard(e, IntersectName, "intersect", 4, 6, Intersect)),
        (RegionName, "Whether the point (p, q) lies in the region given by polynomial inequalities in x and y, decided exactly, and whether it is interior, on the boundary or outside: regionmember(R, x, y, vector(p, q))", (e, _) => Guard(e, RegionName, "regionmember", 3, 5, Region)),
        (FamilyName, "The members of the family F(x, y, c) = 0 that are singular curves (the parameters where the picture changes), together with the envelope and discriminant extras of the family: familycrit(F, x, y, c)", (e, _) => Guard(e, FamilyName, "familycrit", 4, 4, Family)),
        (BifurcationDiagramName, "The bifurcation points of the equilibrium branches f(x, λ) = 0, found exactly from f = f_x = 0 and classified as fold, transcritical or pitchfork by the derivative conditions: bifurcdiag(f, x, λ)", (e, _) => Guard(e, BifurcationDiagramName, "bifurcdiag", 3, 3, BifurcationDiagram)),
        (DerivativeGraphName, "The derivatives f′, …, f⁽ⁿ⁾ with the points where each one fails to be continuous, so the graphs of f and its derivatives can be read together; on the 2D graph it draws them: derivgraph(f, x, n)", (e, _) => Guard(e, DerivativeGraphName, "derivgraph", 3, 3, DerivativeGraph)),
        (AccumulationName, "The accumulation function F(x) = ∫ f from a to x, and for an infinite or singular end whether the improper integral converges and to what: accumgraph(f, x, a) or accumgraph(f, x, a, b)", (e, _) => Guard(e, AccumulationName, "accumgraph", 3, 4, Accumulation)),
        (SeriesName, "How well the Taylor polynomial of degree n at a approximates f: the polynomial, the measured order of the error from a log-log fit against the expected n + 1, and an upper bound for the radius of convergence from the nearest real singularity: seriesdiag(f, x, a, n)", (e, _) => Guard(e, SeriesName, "seriesdiag", 4, 4, Series)),
        (PadePolesName, "The poles of the Padé approximant [m/n] of f at 0, each marked as a pole of f, stable, on a branch cut or artificial by comparing with the [m+1/n+1] approximant: padepoles(f, x, m, n)", (e, _) => Guard(e, PadePolesName, "padepoles", 4, 4, PadePoles)),
        (FractionalViewName, "The Riemann–Liouville and Caputo derivatives of order α of f side by side, the initial-value terms that separate them, and a Grünwald–Letnikov difference check at a sample point: fracview(f, x, α)", (e, _) => Guard(e, FractionalViewName, "fracview", 3, 3, FractionalView)),
        (ExtremalName, "Whether y(x) is an extremal of the functional with Lagrangian L on [a, b]: the Euler–Lagrange residual and the value of the functional at y and at nearby curves y ± ε sin(π(x − a)/(b − a)): extremalcheck(L, x, y, a, b, yfun)", (e, _) => Guard(e, ExtremalName, "extremalcheck", 6, 6, Extremal)),
        (TransportWeakName, "Whether u(x, t) is a weak solution of the transport equation u_t + c u_x = 0: the classical residual away from the creases where |w| or sign(w) changes, continuity across each |w| crease, and the Rankine–Hugoniot condition that each jump runs along a characteristic; on the 2D graph it draws the creases and characteristics in the (x, t) plane: weakview(u, x, t, c) or weakview(u, x, t, c, vector(xmin, xmax), vector(tmin, tmax))", (e, _) => Guard(e, TransportWeakName, "weakview", 4, 6, TransportView)),
        (TangentName, "The tangent line and the normal line to the graph of f at x = a, with the slope f′(a); a vertical tangent where f′ tends to ±∞ from both sides: graphtangent(f, x, a)", (e, _) => Guard(e, TangentName, "graphtangent", 3, 3, Tangent)),
        (ArcLengthName, "The length of the graph of f over [a, b], ∫ √(1 + f′²) dx, exact when a closed form is found and by adaptive quadrature otherwise: graphlength(f, x, a, b)", (e, _) => Guard(e, ArcLengthName, "graphlength", 4, 4, ArcLength)),
    ];

    private static SymbolicResult Guard(ExpressionNode expression, string operation, string call, int minimum, int maximum, Func<FunctionExpression, SymbolicResult> handler)
    {
        if (expression is not FunctionExpression f || f.Name != call || f.Arguments.Length < minimum || f.Arguments.Length > maximum)
            return SymbolicResult.Failed($"The {operation} operation expects {call} with {(minimum == maximum ? minimum.ToString(CultureInfo.InvariantCulture) : $"{minimum} to {maximum}")} arguments.", operation);
        try { return handler(f); }
        catch (GraphAnalysisRefusal stop) { return SymbolicResult.Failed($"{stop.Code}: {stop.Message}", operation); }
        catch (VariationsStop stop) { return SymbolicResult.Failed($"{(stop.Disposition == VariationsDisposition.ResourceLimited ? GraphAnalysisCodes.ResourceLimited : GraphAnalysisCodes.Unsupported)}: {stop.Message}", operation); }
        catch (GroebnerRefusal stop) { return SymbolicResult.Failed($"{stop.Code}: {stop.Message}", operation); }
        catch (PolynomialOptimizationRefusal stop) { return SymbolicResult.Failed($"{GraphAnalysisCodes.Unsupported}: {stop.Message}", operation); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException or KeyNotFoundException)
        {
            return SymbolicResult.Failed($"{GraphAnalysisCodes.Unsupported}: {ex.Message}", operation);
        }
    }

    private static SymbolicResult Report(string operation, ExpressionNode answer, ApproximationStatus status, IEnumerable<string?> notes)
        => ApproximationOperations.Report(operation, answer, status, notes.OfType<string>().Where(static n => !string.IsNullOrWhiteSpace(n)).Distinct(StringComparer.Ordinal));

    // ---- shared argument readers ------------------------------------------------------------------------------------------------------------------

    private static string Name(ExpressionNode node, string what)
        => node is SymbolExpression s ? s.Name : throw new GraphAnalysisRefusal(GraphAnalysisCodes.InvalidArgument, $"the {what} must be a variable name, not {ReadableMathFormatter.Format(node)}");

    private static int Count(ExpressionNode node, string what, int minimum, int maximum)
    {
        if (!Ex.TryRational(node, out var value) || !value.Denominator.IsOne || value.Numerator < minimum || value.Numerator > maximum)
            throw new GraphAnalysisRefusal(GraphAnalysisCodes.InvalidArgument, $"the {what} must be a whole number from {minimum} to {maximum}");
        return (int)value.Numerator;
    }

    private static double Number(ExpressionNode node, string what)
        => NumericalOperationsBridge.TryConstant(node, out var value) ? value : throw new GraphAnalysisRefusal(GraphAnalysisCodes.InvalidArgument, $"the {what} must be a real number, not {ReadableMathFormatter.Format(node)}");

    private static Func<double, double> Compile(ExpressionNode expression, string variable)
        => DoubleFunction.TryCompile(expression, variable, out var f, out var diagnostic) ? f : throw new GraphAnalysisRefusal(GraphAnalysisCodes.Unsupported, diagnostic);

    private static ExpressionNode Num(double value) => MinimalSurfaceOperations.Num(value);

    private static string Show(ExpressionNode node) => ReadableMathFormatter.Format(node);

    private static string Show(double value) => value.ToString("G10", CultureInfo.InvariantCulture);

    private static string Show(Rational value) => Show(Ex.Rat(value));

    private static ExpressionNode List(IEnumerable<ExpressionNode> items)
    {
        var array = items.ToArray();
        return array.Length == 0 ? Ex.Sym("none") : Ex.Fn("vector", array);
    }

    /// <summary>The simplified derivative; refuses when no exact rule applies.</summary>
    private static ExpressionNode D(ExpressionNode expression, string variable) => VariationalAlgebra.D(expression, variable);

    private static ExpressionNode Simplify(ExpressionNode expression) => VariationalAlgebra.Simplify(expression);

    private static ExpressionNode At(ExpressionNode expression, string variable, ExpressionNode value) => Simplify(Ex.Substitute(expression, variable, value));

    /// <summary>A polynomial in the named variables with rational coefficients, or a refusal naming what is needed.</summary>
    private static ExactPolynomial Polynomial(ExpressionNode expression, IReadOnlyList<string> names, string what)
    {
        try { return ExactPolynomial.FromExpression(expression, names); }
        catch (PolynomialOptimizationRefusal)
        {
            throw new GraphAnalysisRefusal(GraphAnalysisCodes.Unsupported, $"{what} must be a polynomial in {string.Join(" and ", names)} with rational coefficients, not {Show(expression)}");
        }
    }

    private static ExpressionNode Infinity(int sign) => sign > 0 ? Ex.Sym("infinity") : Ex.Neg(Ex.Sym("infinity"));

    /// <summary>A limit as an expression: its value, ±infinity, or the symbols oscillates, undefined and unknown.</summary>
    private static ExpressionNode LimitValue(LimitResult? limit) => limit?.Outcome switch
    {
        LimitOutcome.Finite when limit.Value is { } v => v,
        LimitOutcome.PositiveInfinity => Infinity(1),
        LimitOutcome.NegativeInfinity => Infinity(-1),
        LimitOutcome.Oscillatory => Ex.Sym("oscillates"),
        LimitOutcome.OutsideDomain => Ex.Sym("undefined"),
        LimitOutcome.DoesNotExist => Ex.Sym("dne"),
        _ => Ex.Sym("unknown"),
    };

    private static LimitResult OneSided(ExpressionNode expression, string variable, ExpressionNode point, LimitDirection direction)
    {
        var request = direction == LimitDirection.TwoSided ? expression : Normal(OnSide(expression, variable, point, direction));
        return CalculusLimits.Evaluate(LimitRequest.At(request, variable, point, direction));
    }

    /// <summary>sign(u) written as u/|u|, equal wherever u ≠ 0; the singularity search then sees the break that sign has where u = 0.</summary>
    private static ExpressionNode SignAsQuotient(ExpressionNode node)
    {
        if (node.Children.IsDefaultOrEmpty) return node;
        var rebuilt = SymbolicTraversal.Rebuild(node, [.. node.Children.Select(SignAsQuotient)]);
        return rebuilt is FunctionExpression { Name: "sign", Arguments.Length: 1 } s ? Ex.Div(s.Arguments[0], Ex.Fn("abs", s.Arguments[0])) : rebuilt;
    }

    /// <summary>A floating-point value rounded to 12 significant digits, so a numerically found point does not display 16 digits of noise.</summary>
    private static ExpressionNode Rounded(double value)
        => double.IsFinite(value) ? Num(double.Parse(value.ToString("G12", CultureInfo.InvariantCulture), CultureInfo.InvariantCulture)) : Num(value);

    /// <summary>
    /// An expression in rationals and one square root √c (c a positive rational) brought to the form p + q·√c with rational p and q, by treating √c as
    /// a symbol s, expanding, and reducing with s² = c. Other expressions, and ones with two different roots, are returned unchanged.
    /// </summary>
    private static ExpressionNode ReduceSurd(ExpressionNode expression)
    {
        var roots = new HashSet<Rational>();
        Collect(expression);
        if (roots.Count != 1) return expression;
        var c = roots.Single();
        const string s = "surd_root_symbol";
        try
        {
            var polynomial = ExactPolynomial.FromExpression(Replace(expression), [s]);
            Rational rational = Rational.Zero, irrational = Rational.Zero;
            foreach (var (monomial, coefficient) in polynomial.Terms)
            {
                var k = monomial[0];
                var factor = Rational.One;
                for (var i = 0; i < k / 2; i++) factor *= c;
                if (k % 2 == 0) rational += coefficient * factor; else irrational += coefficient * factor;
            }
            var root = Ex.Fn("sqrt", Ex.Rat(c));
            return irrational == Rational.Zero ? Ex.Rat(rational)
                : rational == Rational.Zero ? Simplify(Ex.Mul(Ex.Rat(irrational), root))
                : Simplify(Ex.Add(Ex.Rat(rational), Ex.Mul(Ex.Rat(irrational), root)));
        }
        catch (Exception error) when (error is PolynomialOptimizationRefusal or InvalidOperationException or ArgumentException or NotSupportedException or FormatException or DivideByZeroException)
        {
            return expression;
        }

        bool IsRoot(ExpressionNode node, out Rational radicand)
        {
            radicand = Rational.Zero;
            if (node is FunctionExpression { Name: "sqrt", Arguments.Length: 1 } f && Ex.TryRational(f.Arguments[0], out radicand)) return radicand > Rational.Zero;
            if (node is BinaryExpression { Operator: "^" } b && Ex.TryRational(b.Right, out var e) && e == new Rational(1, 2) && Ex.TryRational(b.Left, out radicand)) return radicand > Rational.Zero;
            return false;
        }
        void Collect(ExpressionNode node)
        {
            if (IsRoot(node, out var r)) { roots.Add(r); return; }
            if (!node.Children.IsDefaultOrEmpty) foreach (var child in node.Children) Collect(child);
        }
        ExpressionNode Replace(ExpressionNode node)
            => IsRoot(node, out _) ? Ex.Sym(s) : node.Children.IsDefaultOrEmpty ? node : SymbolicTraversal.Rebuild(node, [.. node.Children.Select(Replace)]);
    }

    /// <summary>The canonical rational form when the expression is a rational function, so that a hidden 0 cancels; otherwise the shared simplifier's form.</summary>
    private static ExpressionNode Normal(ExpressionNode expression)
        => RationalForm.TryFrom(expression) is { } rational ? rational.ToExpression() : Simplify(expression);

    /// <summary>
    /// The expression as it reads on one side of the point: each |u| becomes u or −u and each sign(u) becomes ±1, according to the sign u keeps just
    /// on that side (decided exactly from one-sided limits of u/(x − a)^j). The rewritten form equals the original on a punctured one-sided
    /// neighbourhood, which is all a one-sided limit looks at, and the limit rules then see no 0/0 hidden inside an absolute value.
    /// A |u| whose side sign is not decided is left alone.
    /// </summary>
    private static ExpressionNode OnSide(ExpressionNode node, string variable, ExpressionNode point, LimitDirection side)
    {
        if (node.Children.IsDefaultOrEmpty) return node;
        var rebuilt = SymbolicTraversal.Rebuild(node, [.. node.Children.Select(child => OnSide(child, variable, point, side))]);
        if (rebuilt is not FunctionExpression { Name: "abs" or "sign", Arguments.Length: 1 } call) return rebuilt;
        var u = call.Arguments[0];
        if (SideSign(u, variable, point, side) is not { } sign) return rebuilt;
        if (call.Name == "sign") return Ex.Int(sign);
        return sign switch { > 0 => u, < 0 => Ex.Neg(u), _ => Ex.Int(0) };
    }

    /// <summary>The sign u keeps just on one side of the point: from the first one-sided limit of u/(x − a)^j that is not 0, or null when undecided.</summary>
    private static int? SideSign(ExpressionNode u, string variable, ExpressionNode point, LimitDirection side)
    {
        if (!Ex.FreeSymbols(u).Contains(variable)) return NumericalOperationsBridge.TryConstant(u, out var c) ? Math.Sign(c) : null;
        for (var j = 0; j <= 8; j++)
        {
            var quotient = j == 0 ? u : Ex.Div(u, Ex.Pow(Ex.Sub(Ex.Sym(variable), point), j));
            var limit = CalculusLimits.Evaluate(LimitRequest.At(quotient, variable, point, side));
            if (LimitSign(limit) is not { } sign) return null;
            if (sign == 0) continue;
            return side == LimitDirection.FromLeft && j % 2 == 1 ? -sign : sign;
        }
        return 0;
    }

    /// <summary>The sign of a limit: ±1 for a nonzero finite or infinite limit, 0 for a zero limit, null when it is not decided or does not exist.</summary>
    private static int? LimitSign(LimitResult limit)
    {
        switch (limit.Outcome)
        {
            case LimitOutcome.PositiveInfinity: return 1;
            case LimitOutcome.NegativeInfinity: return -1;
            case LimitOutcome.Finite when limit.Value is { } v:
                if (Ex.TryRational(v, out var r)) return r.Numerator.Sign;
                return NumericalOperationsBridge.TryConstant(v, out var d) && d != 0 ? Math.Sign(d) : null;
            default: return null;
        }
    }
}
