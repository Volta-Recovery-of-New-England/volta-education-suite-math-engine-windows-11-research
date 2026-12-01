using System.Collections.Immutable;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Multivariable;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Transforms;
using static VoltaMathEngine.DifferentialEquations.OdeOperations;

namespace VoltaMathEngine.DifferentialEquations;

/// <summary>
/// Higher-order ordinary differential equations. An equation G(x, y, y1, ..., yn) = 0 is written with placeholder symbols for the derivatives (y1 is y',
/// y2 is y''), so no prime syntax is needed. Supported classes are declared per operation; anything outside them is refused with the reason.
/// </summary>
internal static partial class HigherOrderSolvers
{
    internal const string OrderDegree = "ode-order-degree";
    internal const string Reduce = "ode-state-reduction";
    internal const string Undetermined = "ode-undetermined-coefficients";
    internal const string EulerCauchy = "ode-euler-cauchy";
    internal const string CharacteristicRoots = "ode-characteristic-roots";
    internal const string ConditionCheck = "ode-condition-check";
    internal const string BoundaryValue = "ode-two-point-boundary";

    internal static readonly ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =
    [
        (OrderDegree, "Order, polynomial degree in the highest derivative, linearity, homogeneity and autonomy of G(x, y, y1, ..., yn) = 0 written with placeholder derivative symbols", (e, _) => EvaluateOrderDegree(e)),
        (Reduce, "Equivalent first-order state system of an nth-order equation that is linear in its highest derivative", (e, _) => EvaluateReduce(e)),
        (Undetermined, "Closed form of a y'' + b y' + c y = f(x) for forcing built from polynomials, exponentials, cosines and sines, with resonance, and optional initial values", (e, _) => EvaluateUndetermined(e)),
        (EulerCauchy, "Closed form of a x^2 y'' + b x y' + c y = 0 on x > 0 by the indicial equation, with optional initial values", (e, _) => EvaluateEulerCauchy(e)),
        (CharacteristicRoots, "Roots of a r^2 + b r + c with multiplicity, complex roots written re + im i", (e, _) => EvaluateCharacteristicRoots(e)),
        (ConditionCheck, "Consistency of pointwise conditions y^(k)(x0) = v against the order of the equation: duplicates, conflicts, and how many remain", (e, _) => EvaluateConditionCheck(e)),
        (BoundaryValue, "Two-point boundary value problem for a y'' + b y' + c y = f(x): unique solution, one-parameter family, or none", (e, _) => EvaluateBoundary(e)),
        (NthOrder, "Closed form of a_n y^(n) + ... + a_0 y = f(x) with constant coefficients of any order, for forcing built from polynomials, exponentials, cosines and sines, with optional initial values", (e, _) => EvaluateNthOrder(e))
    ];

    private static SymbolicResult Fail(string message, string operation) => SymbolicResult.Failed(message, operation);

    private static bool? ZeroTest(ExpressionNode expression)
    {
        var simplified = Simplify(expression);
        if (Ex.IsZero(simplified)) return true;
        var exact = RationalFunctionIdentity.IsIdenticallyZero(simplified);
        if (exact is not null) return exact;
        // Not a rational function: sampled on a grid. One clearly nonzero sample proves "not zero"; all-zero samples are numerical evidence only.
        var names = Ex.FreeSymbols(simplified).OrderBy(static s => s, StringComparer.Ordinal).ToArray();
        if (names.Length == 0) return TryNumber(simplified, out var constant) ? Math.Abs(constant) < 1e-12 : null;
        if (!DoubleFunction.TryCompileN(simplified, names, out var f)) return null;
        var sampled = 0;
        var seed = 0.37;
        for (var trial = 0; trial < 12; trial++)
        {
            var point = new double[names.Length];
            for (var i = 0; i < point.Length; i++) { seed = (seed * 7.31 + 0.613) % 2.9; point[i] = seed + 0.11; }
            double v;
            try { v = f(point); } catch (Exception) { continue; }
            if (!double.IsFinite(v)) continue;
            sampled++;
            if (Math.Abs(v) > 1e-9 * Math.Max(1, point.Max())) return false;
        }
        return sampled >= 5 ? true : null;
    }

    private static bool TryStates(FunctionExpression call, string operation, out string x, out string[] states, out SymbolicResult? failure)
    {
        x = "";
        states = [];
        failure = null;
        if (call.Arguments[1] is not SymbolExpression xs || call.Arguments[2] is not FunctionExpression { Name: "vector" } list || list.Arguments.Length < 2 || list.Arguments.Any(static a => a is not SymbolExpression))
        {
            failure = Fail("Use the independent variable name, then vector(y, y1, y2, ...) naming the unknown and its derivatives in order (at least y and y1).", operation);
            return false;
        }
        x = xs.Name;
        states = [.. list.Arguments.Cast<SymbolExpression>().Select(static s => s.Name)];
        if (states.Append(x).Distinct(StringComparer.Ordinal).Count() != states.Length + 1)
        {
            failure = Fail("The independent variable and the derivative symbols must all be distinct.", operation);
            return false;
        }
        return true;
    }

    private static int? OrderOf(ExpressionNode simplified, string[] states)
    {
        var free = Ex.FreeSymbols(simplified).ToHashSet(StringComparer.Ordinal);
        for (var k = states.Length - 1; k >= 0; k--) if (free.Contains(states[k])) return k;
        return null;
    }

    // ---- order, degree, linearity ---------------------------------------------------------------------------------------------------

    private static SymbolicResult EvaluateOrderDegree(ExpressionNode expression)
    {
        if (!TryCall(expression, "odeorder", OrderDegree, 3, 3, out var call, out var failure)) return failure!;
        if (!TryStates(call, OrderDegree, out var x, out var states, out var bad)) return bad!;
        var g = Simplify(call.Arguments[0]);
        var order = OrderOf(g, states);
        if (order is null) return Fail("None of the listed unknown/derivative symbols occurs in the equation, so it is not a differential equation.", OrderDegree);
        if (order == 0) return Fail("Only the unknown itself occurs, never a derivative, so this is an algebraic relation and not a differential equation.", OrderDegree);
        var rules = new List<string> { "order-is-the-highest-derivative-symbol-present" };

        ExpressionNode degree = Ex.Sym("undefined");
        var top = states[order.Value];
        var current = g;
        for (var k = 1; k <= 16; k++)
        {
            var next = Diff(current, top);
            if (next is null) break;
            next = Simplify(next);
            var zero = ZeroTest(next);
            if (zero is null) break;
            if (zero == true)
            {
                if (k - 1 >= 1) degree = Ex.Int(k - 1);
                break;
            }
            current = next;
        }
        rules.Add(degree is SymbolExpression
            ? "degree-undefined-the-highest-derivative-does-not-occur-polynomially"
            : "degree-is-the-polynomial-degree-in-the-highest-derivative-found-by-repeated-differentiation");

        bool? linear = true;
        for (var i = 0; i < states.Length && linear != false; i++)
        {
            var di = Diff(g, states[i]);
            if (di is null) { linear = null; continue; }
            for (var j = i; j < states.Length; j++)
            {
                var dij = Diff(di, states[j]);
                if (dij is null) { linear = null; continue; }
                var zero = ZeroTest(dij);
                if (zero == false) { linear = false; break; }
                if (zero is null) linear = null;
            }
        }
        string linearity = linear == true ? "linear" : linear == false ? "nonlinear" : "unknown";

        string homogeneity = "notapplicable";
        if (linear == true)
        {
            var atZero = Simplify(SymbolicEngine.Substitute(g, states.ToDictionary(static s => s, static _ => Ex.Int(0), StringComparer.Ordinal)));
            var zero = ZeroTest(atZero);
            homogeneity = zero == true ? "homogeneous" : zero == false ? "nonhomogeneous" : "unknown";
        }

        var dx = Diff(g, x);
        var autonomousZero = dx is null ? null : ZeroTest(dx);
        var autonomy = autonomousZero == true ? "autonomous" : autonomousZero == false ? "nonautonomous" : "unknown";

        var parameters = Ex.FreeSymbols(g).Where(s => s != x && !states.Contains(s)).Distinct().OrderBy(static s => s, StringComparer.Ordinal).Select(static s => Ex.Sym(s)).ToArray();
        ExpressionNode parameterList = parameters.Length == 0 ? Ex.Sym("none") : Ex.Fn("vector", parameters);
        rules.Add("linear-means-every-second-partial-derivative-over-the-unknown-and-its-derivatives-is-zero");
        return SymbolicResult.Evaluated(Ex.Fn("vector", Ex.Int(order.Value), degree, Ex.Sym(linearity), Ex.Sym(homogeneity), Ex.Sym(autonomy), parameterList), OrderDegree) with { Rules = [.. rules] };
    }

    // ---- reduction to a first-order state system ------------------------------------------------------------------------------------

    private static SymbolicResult EvaluateReduce(ExpressionNode expression)
    {
        if (!TryCall(expression, "odereduce", Reduce, 3, 3, out var call, out var failure)) return failure!;
        if (!TryStates(call, Reduce, out var x, out var states, out var bad)) return bad!;
        var g = Simplify(call.Arguments[0]);
        var order = OrderOf(g, states);
        if (order is null || order == 0) return Fail("The equation must contain at least one derivative symbol to be reduced.", Reduce);
        var n = order.Value;
        var top = states[n];
        var coefficient = Diff(g, top);
        var second = coefficient is null ? null : Diff(coefficient, top);
        if (coefficient is null || second is null || ZeroTest(second) != true)
            return Fail($"The highest derivative {top} does not occur linearly, so the equation cannot be solved for it by this operation; an explicit state system needs it isolated.", Reduce);
        coefficient = Simplify(coefficient);
        var rest = Simplify(SymbolicEngine.Substitute(g, new Dictionary<string, ExpressionNode> { [top] = Ex.Int(0) }));
        var solved = Simplify(Ex.Neg(Ex.Div(rest, coefficient)));
        var field = new ExpressionNode[n];
        for (var i = 0; i < n - 1; i++) field[i] = Ex.Sym(states[i + 1]);
        field[n - 1] = solved;
        var rules = new List<string>
        {
            "state-variables-are-the-unknown-and-its-derivatives-below-the-order-in-the-given-order",
            "each-state-derivative-is-the-next-state-except-the-last-which-is-the-solved-highest-derivative"
        };
        var result = Ex.Fn("vector", field);
        if (Ex.TryRational(coefficient, out _)) return SymbolicResult.Evaluated(result, Reduce) with { Rules = [.. rules] };
        return SymbolicResult.Conditional(result, new Dictionary<string, string>(), Reduce, [new BinaryExpression("!=", coefficient, Ex.Int(0))]) with { Rules = [.. rules, "valid-where-the-coefficient-of-the-highest-derivative-is-not-zero"] };
    }

    // ---- characteristic roots -------------------------------------------------------------------------------------------------------

    private static bool TryQuadratic(FunctionExpression call, string operation, out Rational a, out Rational b, out Rational c, out SymbolicResult? failure)
    {
        b = c = Rational.Zero;
        failure = null;
        if (!Ex.TryRational(call.Arguments[0], out a) || !Ex.TryRational(call.Arguments[1], out b) || !Ex.TryRational(call.Arguments[2], out c))
        {
            failure = Fail("The coefficients a, b and c must be rational numbers.", operation);
            return false;
        }
        if (a == Rational.Zero)
        {
            failure = Fail("The leading coefficient is zero, so the equation is not second order.", operation);
            return false;
        }
        return true;
    }

    private static SymbolicResult EvaluateCharacteristicRoots(ExpressionNode expression)
    {
        if (!TryCall(expression, "odecharroots", CharacteristicRoots, 3, 3, out var call, out var failure)) return failure!;
        if (!TryQuadratic(call, CharacteristicRoots, out var a, out var b, out var c, out var bad)) return bad!;
        var disc = b * b - new Rational(4, 1) * a * c;
        var twoA = new Rational(2, 1) * a;
        if (disc == Rational.Zero)
        {
            var r = Ex.Rat(-b / twoA);
            return SymbolicResult.Evaluated(Ex.Fn("vector", r, r), CharacteristicRoots) with { Rules = ["repeated-real-root-multiplicity-2-gives-exp-and-x-exp"] };
        }
        if (disc > Rational.Zero)
            return SymbolicResult.Evaluated(Ex.Fn("vector", Root(-b, disc, twoA, -1), Root(-b, disc, twoA, 1)), CharacteristicRoots) with { Rules = ["two-distinct-real-roots-ascending-by-the-sign-of-the-radical"] };
        var alpha = Ex.Rat(-b / twoA);
        var beta = SquareRootOver(-disc, a < Rational.Zero ? -twoA : twoA);
        var imaginary = Ex.Mul(beta, Ex.Sym("i"));
        var real = Ex.IsZero(alpha);
        ExpressionNode lower = real ? Ex.Neg(imaginary) : new BinaryExpression("-", alpha, imaginary), upper = real ? imaginary : new BinaryExpression("+", alpha, imaginary);
        return SymbolicResult.Evaluated(Ex.Fn("vector", lower, upper), CharacteristicRoots) with { Rules = ["complex-conjugate-pair-re-minus-im-i-then-re-plus-im-i"] };
    }

    // ---- shared: fitting two constants ----------------------------------------------------------------------------------------------

    private static bool TryFit(ExpressionNode f1, ExpressionNode f2, string x, ExpressionNode x0, ExpressionNode y0, ExpressionNode v0, out ExpressionNode c1, out ExpressionNode c2, out string reason)
    {
        c1 = c2 = Ex.Int(0);
        reason = "";
        var d1 = Diff(f1, x);
        var d2 = Diff(f2, x);
        if (d1 is null || d2 is null) { reason = "The basis could not be differentiated exactly."; return false; }
        ExpressionNode At(ExpressionNode n) => Simplify(Ex.Substitute(n, x, x0));
        var (f1a, f2a, d1a, d2a) = (At(f1), At(f2), At(d1), At(d2));
        var w = Simplify(Ex.Sub(Ex.Mul(f1a, d2a), Ex.Mul(f2a, d1a)));
        if (Ex.IsZero(w)) { reason = "The basis has a zero Wronskian at the starting point, so the initial values cannot be fitted."; return false; }
        c1 = Simplify(Ex.Div(Ex.Sub(Ex.Mul(y0, d2a), Ex.Mul(v0, f2a)), w));
        c2 = Simplify(Ex.Div(Ex.Sub(Ex.Mul(v0, f1a), Ex.Mul(y0, d1a)), w));
        return true;
    }

    private static string? CheckInitial(ExpressionNode solution, string x, ExpressionNode x0, ExpressionNode y0, ExpressionNode v0)
    {
        var d = Diff(solution, x);
        if (d is null) return "The solution could not be differentiated to check the initial slope.";
        double Value(ExpressionNode node) => TryNumber(Simplify(Ex.Substitute(node, x, x0)), out var v) ? v : double.NaN;
        if (!TryNumber(y0, out var wantY) || !TryNumber(v0, out var wantV)) return null;
        var (gotY, gotV) = (Value(solution), Value(d));
        if (!double.IsFinite(gotY) || !double.IsFinite(gotV)) return null;
        if (Math.Abs(gotY - wantY) > 1e-9 * Math.Max(1, Math.Abs(wantY)) || Math.Abs(gotV - wantV) > 1e-9 * Math.Max(1, Math.Abs(wantV)))
            return $"The solution gives y = {gotY:G10} and y' = {gotV:G10} at the starting point, not the requested {wantY:G10} and {wantV:G10}.";
        return null;
    }

    // ---- undetermined coefficients --------------------------------------------------------------------------------------------------

    private readonly record struct Forcing(Rational Coef, int Power, Rational K, Rational W, int Trig);

    private static bool TryLinearArgument(ExpressionNode argument, string x, out Rational slope)
    {
        slope = Rational.Zero;
        if (!RPoly.TryParse(argument, x, out var p) || p.Degree > 1 || p[0] != Rational.Zero) return false;
        slope = p[1];
        return true;
    }

    private static bool Times(Forcing left, Forcing right, out Forcing product)
    {
        product = default;
        if (left.Trig != 0 && right.Trig != 0) return false;
        product = new Forcing(left.Coef * right.Coef, left.Power + right.Power, left.K + right.K, left.W + right.W, Math.Max(left.Trig, right.Trig));
        return product.Power <= 24;
    }

    private static bool TryForcing(ExpressionNode node, string x, out List<Forcing> terms)
    {
        terms = [];
        if (Ex.TryRational(node, out var constant))
        {
            if (constant != Rational.Zero) terms.Add(new Forcing(constant, 0, Rational.Zero, Rational.Zero, 0));
            return true;
        }
        switch (node)
        {
            case SymbolExpression s when s.Name == x:
                terms.Add(new Forcing(Rational.One, 1, Rational.Zero, Rational.Zero, 0));
                return true;
            case UnaryExpression { Operator: "-" } u when TryForcing(u.Operand, x, out var inner):
                terms = [.. inner.Select(static t => t with { Coef = -t.Coef })];
                return true;
            case BinaryExpression { Operator: "+" or "-" } b when TryForcing(b.Left, x, out var l) && TryForcing(b.Right, x, out var r):
                terms = [.. l, .. r.Select(t => b.Operator == "-" ? t with { Coef = -t.Coef } : t)];
                return true;
            case BinaryExpression { Operator: "*" } b when TryForcing(b.Left, x, out var l) && TryForcing(b.Right, x, out var r):
                foreach (var tl in l)
                    foreach (var tr in r)
                    {
                        if (!Times(tl, tr, out var product)) { terms = []; return false; }
                        terms.Add(product);
                    }
                return true;
            case BinaryExpression { Operator: "/" } b when TryForcing(b.Left, x, out var l) && Ex.TryRational(b.Right, out var d) && d != Rational.Zero:
                terms = [.. l.Select(t => t with { Coef = t.Coef / d })];
                return true;
            case BinaryExpression { Operator: "^", Left: SymbolExpression bas } b when bas.Name == x && Ex.TryRational(b.Right, out var e) && e.Denominator.IsOne && e.Numerator.Sign >= 0 && e.Numerator <= 24:
                terms.Add(new Forcing(Rational.One, (int)e.Numerator, Rational.Zero, Rational.Zero, 0));
                return true;
            case BinaryExpression { Operator: "^", Left: NamedConstantExpression { Name: "e" } } b when TryLinearArgument(b.Right, x, out var k):
                terms.Add(new Forcing(Rational.One, 0, k, Rational.Zero, 0));
                return true;
            case FunctionExpression { Name: "exp", Arguments.Length: 1 } f when TryLinearArgument(f.Arguments[0], x, out var k):
                terms.Add(new Forcing(Rational.One, 0, k, Rational.Zero, 0));
                return true;
            case FunctionExpression { Name: "cos" or "sin", Arguments.Length: 1 } f when TryLinearArgument(f.Arguments[0], x, out var w):
            {
                var sine = f.Name == "sin";
                if (w == Rational.Zero)
                {
                    if (!sine) terms.Add(new Forcing(Rational.One, 0, Rational.Zero, Rational.Zero, 0));
                    return true;
                }
                var sign = sine && w < Rational.Zero ? -Rational.One : Rational.One;
                terms.Add(new Forcing(sign, 0, Rational.Zero, w < Rational.Zero ? -w : w, sine ? 2 : 1));
                return true;
            }
            default: return false;
        }
    }

    /// <summary>The polynomial u(x) with L[u e^(lambda x)] = x^m e^(lambda x) for L = a D^2 + b D + c, and the multiplicity of lambda as a characteristic root.</summary>
    private static ComplexRational[] ParticularPolynomial(Rational a, Rational b, Rational c, ComplexRational lambda, int m, out int multiplicity)
    {
        var p0 = ComplexRational.Real(a) * lambda * lambda + ComplexRational.Real(b) * lambda + ComplexRational.Real(c);
        var p1 = ComplexRational.Real(new Rational(2, 1) * a) * lambda + ComplexRational.Real(b);
        ComplexRational Get(ComplexRational[] values, int index) => index >= 0 && index < values.Length ? values[index] : ComplexRational.Zero;
        ComplexRational Scale(Rational factor, ComplexRational value) => ComplexRational.Real(factor) * value;
        ComplexRational Delta(int j) => j == m ? ComplexRational.Real(Rational.One) : ComplexRational.Zero;
        var zero0 = p0.Re == Rational.Zero && p0.Im == Rational.Zero;
        var zero1 = p1.Re == Rational.Zero && p1.Im == Rational.Zero;
        if (!zero0)
        {
            multiplicity = 0;
            var u = new ComplexRational[m + 1];
            for (var j = m; j >= 0; j--)
            {
                var rhs = Delta(j) - p1 * Scale(new Rational(j + 1, 1), Get(u, j + 1)) - Scale(a * new Rational((j + 2) * (j + 1), 1), Get(u, j + 2));
                u[j] = rhs / p0;
            }
            return u;
        }
        if (!zero1)
        {
            multiplicity = 1;
            var v = new ComplexRational[m + 1];
            for (var j = m; j >= 0; j--)
            {
                var rhs = Delta(j) - Scale(a * new Rational(j + 1, 1), Get(v, j + 1));
                v[j] = rhs / p1;
            }
            var u = new ComplexRational[m + 2];
            u[0] = ComplexRational.Zero;
            for (var j = 0; j <= m; j++) u[j + 1] = Scale(Rational.One / new Rational(j + 1, 1), v[j]);
            return u;
        }
        multiplicity = 2;
        var w = new ComplexRational[m + 3];
        for (var j = 0; j < w.Length; j++) w[j] = ComplexRational.Zero;
        w[m + 2] = ComplexRational.Real(Rational.One / (a * new Rational((m + 1) * (m + 2), 1)));
        return w;
    }

    private static RPoly RealPart(ComplexRational[] u) => new(u.Select(static v => v.Re));
    private static RPoly ImaginaryPart(ComplexRational[] u) => new(u.Select(static v => v.Im));

    /// <summary>
    /// Sums the particular solutions of every forcing term. For x^m e^((k + i w) x) the polynomial u with L[u e^(lambda x)] = x^m e^(lambda x) comes from <paramref name="solve"/>;
    /// a cosine or sine forcing takes the real or imaginary part, and terms sharing an exponential are combined before the expression is written.
    /// </summary>
    private static ExpressionNode AssembleParticular(List<Forcing> terms, string x, Func<ComplexRational, int, (ComplexRational[] U, int Multiplicity)> solve, out int maxResonance)
    {
        var groups = new Dictionary<(Rational K, Rational W), (RPoly Cos, RPoly Sin)>();
        maxResonance = 0;
        foreach (var term in terms)
        {
            var lambda = new ComplexRational(term.K, term.W);
            var (u, multiplicity) = solve(lambda, term.Power);
            maxResonance = Math.Max(maxResonance, multiplicity);
            var (re, im) = (RealPart(u).Scale(term.Coef), ImaginaryPart(u).Scale(term.Coef));
            var key = (term.K, term.W);
            groups.TryGetValue(key, out var current);
            var (pc, ps) = (current.Cos ?? RPoly.Zero, current.Sin ?? RPoly.Zero);
            if (term.Trig == 2) { ps = ps.Add(re); pc = pc.Add(im); }
            else if (term.Trig == 1) { pc = pc.Add(re); ps = ps.Sub(im); }
            else pc = pc.Add(re);
            groups[key] = (pc, ps);
        }
        var xe = Ex.Sym(x);
        ExpressionNode? particular = null;
        foreach (var ((k, w), (pc, ps)) in groups.OrderBy(static g => g.Key.K).ThenBy(static g => g.Key.W))
        {
            ExpressionNode? inner = null;
            void Append(ExpressionNode part) => inner = inner is null ? part : Ex.Add(inner, part);
            if (!pc.IsZero) Append(w == Rational.Zero ? pc.ToExpression(x) : Ex.Mul(pc.ToExpression(x), Ex.Fn("cos", Ex.Mul(Ex.Rat(w), xe))));
            if (w != Rational.Zero && !ps.IsZero) Append(Ex.Mul(ps.ToExpression(x), Ex.Fn("sin", Ex.Mul(Ex.Rat(w), xe))));
            if (inner is null) continue;
            var withExp = k == Rational.Zero ? inner : Ex.Mul(Ex.Fn("exp", Ex.Mul(Ex.Rat(k), xe)), inner);
            particular = particular is null ? withExp : Ex.Add(particular, withExp);
        }
        return particular is null ? Ex.Int(0) : OdeTermCollector.Ordered(Simplify(particular));
    }

    private static SymbolicResult EvaluateUndetermined(ExpressionNode expression)
    {
        if (!TryCall(expression, "odeundet", Undetermined, 5, 8, out var call, out var failure)) return failure!;
        var args = call.Arguments;
        if (args.Length >= 6 && args[^1] is SymbolExpression && args.Take(args.Length - 2).All(static c => Ex.TryRational(c, out _)))
            return EvaluateNthOrder(Ex.Fn("odeconstn", Ex.Fn("vector", args.Take(args.Length - 2).ToArray()), args[^2], args[^1]));
        if (args.Length is 6 or 7) return Fail("Initial values need the point, the value and the slope: odeundet(a, b, c, f, x, x0, y0, v0).", Undetermined);
        if (args[4] is not SymbolExpression xs) return Fail("The fifth argument must be the independent variable name.", Undetermined);
        if (!Ex.TryRational(args[0], out var a) || !Ex.TryRational(args[1], out var b) || !Ex.TryRational(args[2], out var c))
            return Fail("The coefficients a, b and c must be rational numbers.", Undetermined);
        if (a == Rational.Zero) return Fail("The leading coefficient is zero, so the equation is not second order.", Undetermined);
        var x = xs.Name;
        var f = Simplify(args[3]);
        if (Ex.FreeSymbols(f).Any(s => s != x)) return Fail("The forcing may depend only on the independent variable.", Undetermined);
        if (!TryForcing(f, x, out var terms))
            return Fail("The forcing is outside the supported family: sums of rational multiples of x^m, exp(kx), cos(wx) and sin(wx) and their products with at most one trigonometric factor, with rational k and w. Another method (variation of parameters) is needed.", Undetermined);

        var rules = new List<string> { "undetermined-coefficients-by-the-complex-exponential-operator-identity" };
        var xe = (ExpressionNode)xs;
        var particular = AssembleParticular(terms, x, (lambda, power) => (ParticularPolynomial(a, b, c, lambda, power, out var multiplicity), multiplicity), out var maxResonance);
        if (maxResonance > 0) rules.Add($"resonance-the-forcing-exponent-is-a-characteristic-root-of-multiplicity-{maxResonance}-so-the-trial-solution-carries-x-to-that-power");

        ExpressionNode homogeneousCall;
        var hasValues = args.Length == 8;
        if (hasValues)
        {
            var dp = Diff(particular, x);
            if (dp is null) return Fail("The particular solution could not be differentiated exactly.", Undetermined);
            var at0 = Simplify(Ex.Substitute(particular, x, args[5]));
            var dat0 = Simplify(Ex.Substitute(dp, x, args[5]));
            homogeneousCall = Ex.Fn("odeconst", args[0], args[1], args[2], xe, args[5], Simplify(Ex.Sub(args[6], at0)), Simplify(Ex.Sub(args[7], dat0)));
        }
        else homogeneousCall = Ex.Fn("odeconst", args[0], args[1], args[2], xe);
        var homogeneous = EvaluateConstantCoefficient(homogeneousCall);
        if (!homogeneous.IsSuccess || homogeneous.Expression is null) return Fail("The homogeneous part could not be solved: " + homogeneous.Diagnostic, Undetermined);
        var solution = Ex.IsZero(particular) ? homogeneous.Expression : Ex.Add(homogeneous.Expression, particular);

        var verdict = Residual(solution, x, 2, y => Ex.Sub(Ex.Add(Ex.Add(Ex.Mul(Ex.Rat(a), y.d2), Ex.Mul(Ex.Rat(b), y.d1)), Ex.Mul(Ex.Rat(c), y.d0)), f), false, hasValues ? [] : ["C1", "C2"]);
        if (verdict == ResidualOutcome.Failed) return Fail("The candidate solution did not satisfy the equation when substituted back, so it was not returned.", Undetermined);
        if (hasValues && CheckInitial(solution, x, args[5], args[6], args[7]) is { } mismatch) return Fail(mismatch, Undetermined);
        rules.Add(OdeSupport.VerificationRule(verdict));
        rules.AddRange(homogeneous.AppliedRules.Where(static r => r.Contains("root")));
        return SymbolicResult.Evaluated(solution, Undetermined) with { Rules = [.. rules.Distinct()] };
    }

    // ---- Euler-Cauchy ---------------------------------------------------------------------------------------------------------------

    private static SymbolicResult EvaluateEulerCauchy(ExpressionNode expression)
    {
        if (!TryCall(expression, "odeeuler", EulerCauchy, 4, 7, out var call, out var failure)) return failure!;
        var args = call.Arguments;
        if (args.Length is 5 or 6) return Fail("Initial values need the point, the value and the slope: odeeuler(a, b, c, x, x0, y0, v0).", EulerCauchy);
        if (args[3] is not SymbolExpression xs) return Fail("The fourth argument must be the independent variable name.", EulerCauchy);
        if (!Ex.TryRational(args[0], out var a) || !Ex.TryRational(args[1], out var b) || !Ex.TryRational(args[2], out var c))
            return Fail("The coefficients a, b and c must be rational numbers.", EulerCauchy);
        if (a == Rational.Zero) return Fail("The leading coefficient is zero, so the equation is not second order.", EulerCauchy);
        var x = xs.Name;
        var xe = (ExpressionNode)xs;
        var middle = b - a;
        var disc = middle * middle - new Rational(4, 1) * a * c;
        var twoA = new Rational(2, 1) * a;
        ExpressionNode f1, f2;
        string kind;
        if (disc == Rational.Zero)
        {
            f1 = Simplify(Ex.Pow(xe, Ex.Rat(-middle / twoA)));
            f2 = Ex.Mul(f1, Ex.Fn("ln", xe));
            kind = "repeated-indicial-root";
        }
        else if (disc > Rational.Zero)
        {
            f1 = Ex.Pow(xe, Root(-middle, disc, twoA, 1));
            f2 = Ex.Pow(xe, Root(-middle, disc, twoA, -1));
            kind = "distinct-real-indicial-roots";
        }
        else
        {
            var alpha = -middle / twoA;
            var beta = SquareRootOver(-disc, a < Rational.Zero ? -twoA : twoA);
            var envelope = alpha == Rational.Zero ? null : Ex.Pow(xe, Ex.Rat(alpha));
            var angle = Ex.Mul(beta, Ex.Fn("ln", xe));
            ExpressionNode cos = Ex.Fn("cos", angle), sin = Ex.Fn("sin", angle);
            f1 = envelope is null ? cos : Ex.Mul(envelope, cos);
            f2 = envelope is null ? sin : Ex.Mul(envelope, sin);
            kind = "complex-conjugate-indicial-roots";
        }
        ExpressionNode c1 = Ex.Sym("C1"), c2 = Ex.Sym("C2");
        var free = args.Length == 4;
        if (!free)
        {
            if (!Ex.TryRational(args[4], out var start) || start <= Rational.Zero) return Fail("The starting point must be a positive rational number: the solution is built on x > 0.", EulerCauchy);
            if (!TryFit(f1, f2, x, args[4], args[5], args[6], out c1, out c2, out var reason)) return Fail(reason, EulerCauchy);
        }
        var solution = Simplify(Ex.Add(Ex.Mul(c1, f1), Ex.Mul(c2, f2)));
        var verdict = Residual(solution, x, 2, y => Ex.Add(Ex.Add(Ex.Mul(Ex.Mul(Ex.Rat(a), Ex.Pow(xe, 2)), y.d2), Ex.Mul(Ex.Mul(Ex.Rat(b), xe), y.d1)), Ex.Mul(Ex.Rat(c), y.d0)), false, free ? ["C1", "C2"] : []);
        if (verdict == ResidualOutcome.Failed) return Fail("The candidate solution did not satisfy the equation when substituted back, so it was not returned.", EulerCauchy);
        if (!free && CheckInitial(solution, x, args[4], args[5], args[6]) is { } mismatch) return Fail(mismatch, EulerCauchy);
        return SymbolicResult.Conditional(solution, new Dictionary<string, string>(), EulerCauchy, [new BinaryExpression(">", xe, Ex.Int(0))]) with
        {
            Rules = ["indicial-equation-from-trying-y-equals-x-to-the-r", kind, "valid-for-x-above-zero-and-for-x-below-zero-write-the-absolute-value-of-x-in-place-of-x", OdeSupport.VerificationRule(verdict)]
        };
    }

    // ---- condition consistency ------------------------------------------------------------------------------------------------------

    private readonly record struct PointCondition(ExpressionNode Point, int Order, ExpressionNode Value);

    private static string KeyOf(ExpressionNode node) => Ex.TryRational(Simplify(node), out var r) ? r.ToString() : Simplify(node).CanonicalForm;

    private static bool? SameValue(ExpressionNode a, ExpressionNode b)
    {
        var (sa, sb) = (Simplify(a), Simplify(b));
        if (Ex.TryRational(sa, out var ra) && Ex.TryRational(sb, out var rb)) return ra == rb;
        if (sa.CanonicalForm == sb.CanonicalForm) return true;
        return ZeroTest(Ex.Sub(sa, sb)) is { } zero ? zero : null;
    }

    private static SymbolicResult? ParseConditions(IEnumerable<ExpressionNode> nodes, int order, string operation, out List<PointCondition> distinct, out int duplicates)
    {
        distinct = [];
        duplicates = 0;
        foreach (var node in nodes)
        {
            if (node is not FunctionExpression { Name: "vector", Arguments.Length: 3 } triple || !Ex.TryRational(triple.Arguments[1], out var k) || !k.Denominator.IsOne || k.Numerator.Sign < 0 || k.Numerator > 64)
                return Fail("Each condition must be vector(x0, k, v) meaning the k-th derivative at x0 equals v, with k a whole number.", operation);
            var kk = (int)k.Numerator;
            if (kk >= order) return Fail($"A condition on derivative order {kk} cannot be prescribed independently for an equation of order {order}: that derivative is determined by the equation.", operation);
            var condition = new PointCondition(triple.Arguments[0], kk, triple.Arguments[2]);
            var clash = -1;
            for (var i = 0; i < distinct.Count; i++)
            {
                if (distinct[i].Order != kk) continue;
                var samePoint = SameValue(distinct[i].Point, condition.Point);
                if (samePoint is null) return Fail("Whether two condition points are the same could not be decided exactly.", operation);
                if (samePoint == true) { clash = i; break; }
            }
            if (clash < 0) { distinct.Add(condition); continue; }
            var sameValue = SameValue(distinct[clash].Value, condition.Value);
            if (sameValue is null) return Fail("Whether two values prescribed at the same point are equal could not be decided exactly.", operation);
            if (sameValue == false)
                return Fail($"The conditions conflict: the derivative of order {kk} at {Simplify(condition.Point).CanonicalForm} is prescribed as both {Simplify(distinct[clash].Value).CanonicalForm} and {Simplify(condition.Value).CanonicalForm}.", operation);
            duplicates++;
        }
        return null;
    }

    private static SymbolicResult EvaluateConditionCheck(ExpressionNode expression)
    {
        if (expression is not FunctionExpression { Name: "odecondcheck" } call || call.Arguments.Length < 2)
            return Fail("Use odecondcheck(order, vector(x0, k, v), ...) with the order of the equation and at least one condition.", ConditionCheck);
        if (!Ex.TryRational(call.Arguments[0], out var n) || !n.Denominator.IsOne || n.Numerator.Sign <= 0 || n.Numerator > 64)
            return Fail("The first argument must be the order of the equation, a positive whole number.", ConditionCheck);
        var order = (int)n.Numerator;
        var bad = ParseConditions(call.Arguments.Skip(1), order, ConditionCheck, out var distinct, out var duplicates);
        if (bad is not null) return bad;
        var status = distinct.Count < order ? "underdetermined" : distinct.Count == order ? "balanced" : "overdetermined";
        var rules = new List<string> { "conflicts-between-values-prescribed-at-the-same-point-and-derivative-order-are-rejected" };
        if (duplicates > 0) rules.Add($"{duplicates}-duplicate-equal-condition{(duplicates == 1 ? "" : "s")}-merged");
        rules.Add("counts-independent-conditions-only-whether-they-fit-a-given-equation-needs-solving");
        return SymbolicResult.Evaluated(Ex.Fn("vector", Ex.Sym(status), Ex.Int(distinct.Count), Ex.Int(duplicates)), ConditionCheck) with { Rules = [.. rules] };
    }

    // ---- two-point boundary value problems ------------------------------------------------------------------------------------------

    private static SymbolicResult EvaluateBoundary(ExpressionNode expression)
    {
        if (!TryCall(expression, "odebvp", BoundaryValue, 9, 9, out var call, out var failure)) return failure!;
        var args = call.Arguments;
        if (args[4] is not SymbolExpression xs) return Fail("The fifth argument must be the independent variable name.", BoundaryValue);
        var x = xs.Name;
        var parsed = ParseConditions([Ex.Fn("vector", args[5], Ex.Int(0), args[6]), Ex.Fn("vector", args[7], Ex.Int(0), args[8])], 2, BoundaryValue, out var conditions, out var duplicates);
        if (parsed is not null) return parsed;
        if (conditions.Count < 2) return Fail("The two boundary conditions are the same condition repeated, so the problem is underdetermined and a boundary value problem needs two distinct points.", BoundaryValue);
        var f = Simplify(args[3]);
        var general = Ex.ReferenceEquals(f, null) || ZeroTest(f) == true
            ? EvaluateConstantCoefficient(Ex.Fn("odeconst", args[0], args[1], args[2], xs))
            : EvaluateUndetermined(Ex.Fn("odeundet", args[0], args[1], args[2], f, xs));
        if (!general.IsSuccess || general.Expression is null) return Fail("The general solution could not be built: " + general.Diagnostic, BoundaryValue);
        var y = general.Expression;
        var particular = Simplify(SymbolicEngine.Substitute(y, new Dictionary<string, ExpressionNode> { ["C1"] = Ex.Int(0), ["C2"] = Ex.Int(0) }));
        // the solution is linear in its constants, so each basis function is its derivative in that constant: no particular part is left to cancel
        var basis1 = Diff(y, "C1") is { } d1 ? Simplify(d1) : Simplify(Ex.Sub(SymbolicEngine.Substitute(y, new Dictionary<string, ExpressionNode> { ["C1"] = Ex.Int(1), ["C2"] = Ex.Int(0) }), particular));
        var basis2 = Diff(y, "C2") is { } d2 ? Simplify(d2) : Simplify(Ex.Sub(SymbolicEngine.Substitute(y, new Dictionary<string, ExpressionNode> { ["C1"] = Ex.Int(0), ["C2"] = Ex.Int(1) }), particular));

        double V(ExpressionNode node, ExpressionNode at) => TryNumber(Simplify(Ex.Substitute(node, x, at)), out var v) ? v : double.NaN;
        var rows = new double[2][];
        var right = new double[2];
        var scale = 1.0;
        for (var i = 0; i < 2; i++)
        {
            var p = conditions[i].Point;
            rows[i] = [V(basis1, p), V(basis2, p)];
            var target = TryNumber(Simplify(conditions[i].Value), out var tv) ? tv : double.NaN;
            right[i] = target - V(particular, p);
            if (rows[i].Any(static v => !double.IsFinite(v)) || !double.IsFinite(right[i])) return Fail("The solution basis or a boundary value is undefined at a boundary point (for example a singular point of the equation).", BoundaryValue);
            scale = Math.Max(scale, Math.Max(Math.Abs(rows[i][0]), Math.Abs(rows[i][1])));
        }
        var tolerance = 1e-10 * scale * scale;
        var det = rows[0][0] * rows[1][1] - rows[0][1] * rows[1][0];
        var rules = new List<string> { "general-solution-then-the-two-boundary-conditions-give-a-2-by-2-linear-system-for-the-constants", "rank-decided-numerically-with-relative-tolerance-1e-10" };
        if (Math.Abs(det) > tolerance)
        {
            var c1 = (right[0] * rows[1][1] - right[1] * rows[0][1]) / det;
            var c2 = (rows[0][0] * right[1] - rows[1][0] * right[0]) / det;
            var (cc1, cc2) = ExactFit(basis1, basis2, particular, x, conditions, c1, c2);
            var unique = Simplify(SymbolicEngine.Substitute(y, new Dictionary<string, ExpressionNode> { ["C1"] = OdeTermCollector.Collect(cc1), ["C2"] = OdeTermCollector.Collect(cc2) }));
            if (BoundaryError(unique, x, conditions) is { } error) return Fail(error, BoundaryValue);
            rules.Add("unique-solution-determinant-of-the-boundary-matrix-is-nonzero");
            return SymbolicResult.Evaluated(unique, BoundaryValue) with { Rules = [.. rules, "boundary-values-checked-by-substitution"] };
        }
        // rank at most one: consistent iff the right sides are proportional the same way as the rows
        var pivotRow = Math.Abs(rows[0][0]) + Math.Abs(rows[0][1]) >= Math.Abs(rows[1][0]) + Math.Abs(rows[1][1]) ? 0 : 1;
        var otherRow = 1 - pivotRow;
        var pivotNorm = Math.Abs(rows[pivotRow][0]) + Math.Abs(rows[pivotRow][1]);
        if (pivotNorm <= tolerance)
        {
            if (Math.Abs(right[0]) > 1e-10 * Math.Max(1, scale) || Math.Abs(right[1]) > 1e-10 * Math.Max(1, scale)) return Fail("No solution: both boundary conditions vanish on every solution of the homogeneous equation but prescribe nonzero values.", BoundaryValue);
            return SymbolicResult.Evaluated(y, BoundaryValue) with { Rules = [.. rules, "every-solution-satisfies-both-conditions-two-parameter-family"] };
        }
        var ratio = Math.Abs(rows[pivotRow][0]) >= Math.Abs(rows[pivotRow][1]) ? rows[otherRow][0] / rows[pivotRow][0] : rows[otherRow][1] / rows[pivotRow][1];
        if (Math.Abs(right[otherRow] - ratio * right[pivotRow]) > 1e-9 * Math.Max(1, Math.Abs(right[pivotRow]) + Math.Abs(right[otherRow])))
            return Fail("No solution: the boundary conditions are inconsistent for this equation (the boundary matrix is singular and the right sides do not match its dependence).", BoundaryValue);
        ExpressionNode family;
        var pivotAtC1 = Math.Abs(rows[pivotRow][0]) >= Math.Abs(rows[pivotRow][1]);
        ExpressionNode? Exact()
        {
            try
            {
                ExpressionNode At(ExpressionNode node) => Simplify(Ex.Substitute(node, x, conditions[pivotRow].Point));
                var (entry1, entry2) = (At(basis1), At(basis2));
                var target = Simplify(Ex.Sub(conditions[pivotRow].Value, At(particular)));
                var (pivot, other, free) = pivotAtC1 ? (entry1, entry2, "C2") : (entry2, entry1, "C1");
                if (Ex.IsZero(pivot)) return null;
                var fit = Simplify(Ex.Div(Ex.Sub(target, Ex.Mul(other, Ex.Sym(free))), pivot));
                var check = Simplify(Ex.Substitute(fit, free, Ex.Literal(0.37)));
                var expected = pivotAtC1 ? right[pivotRow] / rows[pivotRow][0] - 0.37 * rows[pivotRow][1] / rows[pivotRow][0] : right[pivotRow] / rows[pivotRow][1] - 0.37 * rows[pivotRow][0] / rows[pivotRow][1];
                return TryNumber(check, out var got) && Math.Abs(got - expected) <= 1e-8 * Math.Max(1, Math.Abs(expected)) ? fit : null;
            }
            catch (Exception exception) when (exception is ArgumentException or InvalidOperationException or ArithmeticException or NotSupportedException) { return null; }
        }
        var exactFit = Exact();
        if (pivotAtC1)
        {
            var c1 = exactFit ?? Ex.Sub(ExactConstant(right[pivotRow] / rows[pivotRow][0]), Ex.Mul(ExactConstant(rows[pivotRow][1] / rows[pivotRow][0]), Ex.Sym("C2")));
            family = Simplify(SymbolicEngine.Substitute(y, new Dictionary<string, ExpressionNode> { ["C1"] = c1 }));
        }
        else
        {
            var c2 = exactFit ?? Ex.Sub(ExactConstant(right[pivotRow] / rows[pivotRow][1]), Ex.Mul(ExactConstant(rows[pivotRow][0] / rows[pivotRow][1]), Ex.Sym("C1")));
            family = Simplify(SymbolicEngine.Substitute(y, new Dictionary<string, ExpressionNode> { ["C2"] = c2 }));
        }
        rules.Add("nonunique-the-boundary-matrix-is-singular-and-consistent-so-one-constant-stays-free");
        return SymbolicResult.Evaluated(family, BoundaryValue) with { Rules = [.. rules] };
    }

    /// <summary>
    /// The two constants by Cramer's rule on the exact boundary matrix, so values such as sin(pi/6) and cos(1) stay exact instead of becoming decimal fractions. The floating
    /// solution decides whether the system is solvable and is the cross-check; when the exact entries cannot be evaluated or disagree with it, the rational or decimal fallback is used.
    /// </summary>
    private static (ExpressionNode C1, ExpressionNode C2) ExactFit(ExpressionNode basis1, ExpressionNode basis2, ExpressionNode particular, string x, List<PointCondition> conditions, double c1, double c2)
    {
        try
        {
            ExpressionNode At(ExpressionNode node, ExpressionNode point) => Simplify(Ex.Substitute(node, x, point));
            var (p0, p1) = (conditions[0].Point, conditions[1].Point);
            var (a11, a12, a21, a22) = (At(basis1, p0), At(basis2, p0), At(basis1, p1), At(basis2, p1));
            var r1 = Simplify(Ex.Sub(conditions[0].Value, At(particular, p0)));
            var r2 = Simplify(Ex.Sub(conditions[1].Value, At(particular, p1)));
            var det = Simplify(Ex.Sub(Ex.Mul(a11, a22), Ex.Mul(a12, a21)));
            if (Ex.IsZero(det)) return (ExactConstant(c1), ExactConstant(c2));
            var e1 = Simplify(Ex.Div(Ex.Sub(Ex.Mul(r1, a22), Ex.Mul(r2, a12)), det));
            var e2 = Simplify(Ex.Div(Ex.Sub(Ex.Mul(a11, r2), Ex.Mul(a21, r1)), det));
            if (TryNumber(e1, out var v1) && TryNumber(e2, out var v2)
                && Math.Abs(v1 - c1) <= 1e-8 * Math.Max(1, Math.Abs(c1)) && Math.Abs(v2 - c2) <= 1e-8 * Math.Max(1, Math.Abs(c2)))
                return (e1, e2);
        }
        catch (Exception exception) when (exception is ArgumentException or InvalidOperationException or ArithmeticException or NotSupportedException) { }
        return (ExactConstant(c1), ExactConstant(c2));
    }

    private static string? BoundaryError(ExpressionNode solution, string x, List<PointCondition> conditions)
    {
        foreach (var condition in conditions)
        {
            if (!TryNumber(Simplify(Ex.Substitute(solution, x, condition.Point)), out var got) || !TryNumber(Simplify(condition.Value), out var want)) continue;
            if (Math.Abs(got - want) > 1e-8 * Math.Max(1, Math.Abs(want))) return $"The fitted solution gives {got:G10} at {Simplify(condition.Point).CanonicalForm}, not the requested {want:G10}, so it was not returned.";
        }
        return null;
    }

    private static bool TryRationalValue(double value, out Rational rational)
    {
        rational = Rational.Zero;
        if (!double.IsFinite(value) || Math.Abs(value) > 1e9) return false;
        for (long d = 1; d <= 1000; d++)
        {
            var n = Math.Round(value * d);
            if (Math.Abs(value - n / d) <= 1e-12 * Math.Max(1, Math.Abs(value))) { rational = new Rational((long)n, d); return true; }
        }
        return false;
    }

    private static ExpressionNode ExactConstant(double value) => TryRationalValue(value, out var r) ? Ex.Rat(r) : Ex.Literal(value);
}
