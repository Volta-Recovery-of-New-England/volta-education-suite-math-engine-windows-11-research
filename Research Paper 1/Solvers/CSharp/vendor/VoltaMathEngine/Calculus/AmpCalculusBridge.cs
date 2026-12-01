using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Ui;
using GruntzResult = VoltaMathEngine.Calculus.Amp.LimitResult;
using GruntzStatus = VoltaMathEngine.Calculus.Amp.LimitStatus;

namespace VoltaMathEngine.Calculus;

/// <summary>
/// Hands a limit or an indefinite integral that the registered calculus rules left undecided to the exp-log engines: the Gruntz limit
/// algorithm, the verified special-function integral table and the transcendental Risch decision procedure. The bridge only translates;
/// every value, refusal and proof it reports is the engine's. Anything outside the exp-log class it can translate returns null, so the
/// caller keeps its own answer.
/// </summary>
internal static class AmpCalculusBridge
{
    internal const string GruntzRule = "gruntz-limit";
    internal const string SpecialTableRule = "special-function-table";
    internal const string RischRule = "risch-exponential";

    // ---- limits ----

    /// <summary>The Gruntz engine's answer to limit(f, x, point), or null when f or the point is outside what it takes.</summary>
    internal static SymbolicResult? TryLimit(ExpressionNode body, string variable, ExpressionNode point, ExpressionNode original, string operation)
    {
        if (!TryToXL(body, variable, out var e)) return null;
        GruntzResult result;
        try
        {
            if (Infinity(point) is int sign)
                result = sign > 0 ? GruntzEngine.Compute(e) : DirectedLimits.AtMinusInfinity(e);
            else if (Ex.TryRational(point, out var a))
                result = DirectedLimits.AtPoint(e, a, LimitSide.TwoSided);
            else
                return null;
        }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            return null;
        }

        var notes = new List<string> { "Decided by the Gruntz algorithm for exp-log expressions." };
        notes.Add(result.Evidence switch
        {
            AmpStatus.Exact => "Status: exact. Every comparison was decided in exact arithmetic.",
            AmpStatus.Numerical => "Status: numerical. At least one sign of a constant was decided by numeric evaluation, not proven.",
            _ => "Status: formal. A zero test was not proven.",
        });
        foreach (var decision in result.Decisions.Where(static d => d.Contains("numerically", StringComparison.Ordinal) || d.StartsWith("x →", StringComparison.Ordinal) || d.StartsWith("two-sided", StringComparison.Ordinal)))
            notes.Add(Sentence(decision));

        if (result.Status == GruntzStatus.Proven && result.Evidence is AmpStatus.Exact or AmpStatus.Numerical)
        {
            ExpressionNode? value = result.Kind switch
            {
                LimitValueKind.PositiveInfinity => new SymbolExpression("infinity"),
                LimitValueKind.NegativeInfinity => new UnaryExpression("-", new SymbolExpression("infinity")),
                LimitValueKind.Finite when result.Value is not null => TryToNode(result.Value, variable),
                _ => null,
            };
            if (value is null) return null;
            return SymbolicResult.Evaluated(Ex.Tidy(value), operation) with { Rules = [GruntzRule], Notes = notes };
        }
        if (result.Status == GruntzStatus.DomainFailure)
            return SymbolicResult.Failed(result.Message ?? "The expression is undefined near that point.", operation) with { Notes = notes };
        var reason = result.Status switch
        {
            GruntzStatus.ResourceLimited => "The Gruntz algorithm stopped at its resource limit",
            GruntzStatus.Conditional => "The Gruntz algorithm could not decide a zero test",
            _ => "The Gruntz algorithm did not reach a value",
        };
        return SymbolicResult.Incomplete(original, $"{reason}: {result.Message ?? "no further detail"}", operation) with { Notes = notes };
    }

    private static int? Infinity(ExpressionNode point) => point switch
    {
        SymbolExpression { Name: var name } when IsInfinity(name) => 1,
        UnaryExpression { Operator: "-", Operand: SymbolExpression { Name: var name } } when IsInfinity(name) => -1,
        UnaryExpression { Operator: "+", Operand: SymbolExpression { Name: var name } } when IsInfinity(name) => 1,
        _ => null
    };

    private static bool IsInfinity(string name) => name.ToLowerInvariant() is "inf" or "infinity" or "oo";

    // ---- indefinite integrals ----

    /// <summary>
    /// An indefinite integral the elementary rules did not finish: a verified special-function antiderivative when the integrand is a table
    /// pattern, or the Risch procedure's decision when it is a rational function times powers of one exp(g). Null when neither applies.
    /// </summary>
    internal static SymbolicResult? TryIndefinite(ExpressionNode body, string variable, ExpressionNode integral, string operation)
    {
        try
        {
            return TrySpecial(body, variable, integral, operation) ?? TryRisch(body, variable, integral, operation);
        }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            return null;
        }
    }

    private static SymbolicResult? TrySpecial(ExpressionNode body, string variable, ExpressionNode integral, string operation)
    {
        if (!TryMatchSpecial(body, variable, out var k, out var pattern)) return null;
        var outcome = SpecialFunctionIntegrals.Antiderivative(k, pattern);
        if (outcome.Outcome != SpecialOutcome.Antiderivative || outcome.Rule is not { } rule) return null;

        var x = new SymbolExpression(variable);
        ExpressionNode coefficient = Ex.Rat(k * rule.Coefficient.R);
        if (rule.Coefficient.PiHalf != 0)
            coefficient = Ex.Mul(coefficient, rule.Coefficient.PiHalf == 2 ? Ex.Pi : Ex.Pow(Ex.Pi, Ex.Rat(new Rational(rule.Coefficient.PiHalf, 2))));
        var argument = rule.Scale == Rational.One ? (ExpressionNode)x : Ex.Mul(Ex.Rat(rule.Scale), x);
        var name = FunctionName(rule.Function);
        var antiderivative = Ex.Tidy(Ex.Mul(coefficient, Ex.Fn(name, argument)));
        var notes = new List<string>
        {
            $"From the special-function integral table: {ReadableMathFormatter.Format(antiderivative)} + C.",
            "Status: exact. The table entry passed its verifier (its derivative was checked against the integrand).",
            Sentence(rule.Note),
        };
        if (rule.Components.Count > 1)
            notes.Add($"The constant C may differ on each of the {rule.Components.Count} intervals the singularities separate.");

        // Only a function the calculator can evaluate is given as an answer; any other closed form is reported with the integral left unevaluated.
        if (rule.Function == SpecialFn.Erf)
            return SymbolicResult.Evaluated(Ex.Add(antiderivative, Ex.Sym("C")), operation) with { Rules = [SpecialTableRule], Notes = notes };
        var nonElementary = RischNote(body, variable);
        if (nonElementary is not null) notes.Insert(0, nonElementary);
        return SymbolicResult.Incomplete(integral,
            $"No elementary antiderivative{(nonElementary is null ? " was found" : " exists")}. In special functions it is {ReadableMathFormatter.Format(antiderivative)} + C, where {name} is not yet evaluated by the calculator.",
            operation) with { Rules = [SpecialTableRule], Notes = notes };
    }

    private static string FunctionName(SpecialFn function) => function switch
    {
        SpecialFn.Ei => "Ei",
        SpecialFn.Li => "li",
        SpecialFn.Erf => "erf",
        SpecialFn.Erfi => "erfi",
        SpecialFn.Si => "Si",
        SpecialFn.Ci => "Ci",
        SpecialFn.Shi => "Shi",
        SpecialFn.Chi => "Chi",
        SpecialFn.FresnelS => "FresnelS",
        _ => "FresnelC",
    };

    /// <summary>Matches k·exp(A x)/x, k/ln x, k·sin(A x)/x, k·cos(A x)/x, k·sinh(A x)/x, k·cosh(A x)/x and k·exp(±A² x²) with rational k and A.</summary>
    private static bool TryMatchSpecial(ExpressionNode body, string variable, out Rational k, out SpecialIntegrand pattern)
    {
        pattern = default;
        k = Rational.One;
        var factors = new List<(ExpressionNode Node, int Power)>();
        if (!Flatten(body, 1, factors)) return false;
        var rest = new List<(ExpressionNode Node, int Power)>();
        foreach (var (node, power) in factors)
        {
            if (Ex.TryRational(node, out var c))
            {
                if (c == Rational.Zero) return false;
                k *= power > 0 ? c : Rational.One / c;
            }
            else rest.Add((node, power));
        }
        bool IsX(ExpressionNode n) => n is SymbolExpression s && s.Name == variable;
        bool Linear(ExpressionNode n, out Rational a)
        {
            a = Rational.Zero;
            if (!RPoly.TryParse(n, variable, out var p) || p.Degree != 1 || p[0] != Rational.Zero) return false;
            a = p[1];
            return true;
        }

        if (rest.Count == 1 && rest[0] is ({ } only, 1) && only is FunctionExpression { Name: "exp", Arguments.Length: 1 } g
            && RPoly.TryParse(g.Arguments[0], variable, out var q) && q.Degree == 2 && q[0] == Rational.Zero && q[1] == Rational.Zero)
        {
            var square = q[2] < Rational.Zero ? -q[2] : q[2];
            if (!TryRationalSqrt(square, out var a)) return false;
            pattern = new(q[2] < Rational.Zero ? IntegrandKind.GaussianDecay : IntegrandKind.GaussianGrowth, a);
            return true;
        }
        if (rest.Count == 1 && rest[0] is ({ } log, -1) && log is FunctionExpression { Name: "ln" or "log", Arguments.Length: 1 } l && IsX(l.Arguments[0]) && IsNaturalLog(log))
        {
            pattern = new(IntegrandKind.InverseLog, Rational.One);
            return true;
        }
        if (rest.Count != 2) return false;
        var over = rest.FirstOrDefault(r => r.Power == -1 && IsX(r.Node));
        var top = rest.FirstOrDefault(r => r.Power == 1);
        if (over.Node is null || top.Node is not FunctionExpression { Arguments.Length: 1 } f || !Linear(f.Arguments[0], out var scale)) return false;
        IntegrandKind? kind = f.Name switch
        {
            "exp" => IntegrandKind.ExpOverX,
            "sin" => IntegrandKind.SinOverX,
            "cos" => IntegrandKind.CosOverX,
            "sinh" => IntegrandKind.SinhOverX,
            "cosh" => IntegrandKind.CoshOverX,
            _ => null,
        };
        if (kind is null) return false;
        pattern = new(kind.Value, scale);
        return true;
    }

    private static bool IsNaturalLog(ExpressionNode node) => node is FunctionExpression { Name: "ln" } || node is FunctionExpression { Name: "log" } && LogIsNatural;

    /// <summary>Whether log(u) with one argument is the natural logarithm in this calculator.</summary>
    private static bool LogIsNatural => true;

    private static bool TryRationalSqrt(Rational value, out Rational root)
    {
        root = Rational.Zero;
        if (value <= Rational.Zero) return false;
        var n = System.Numerics.BigInteger.Abs(value.Numerator);
        var d = value.Denominator;
        var rn = IntegerSqrt(n);
        var rd = IntegerSqrt(d);
        if (rn * rn != n || rd * rd != d) return false;
        root = new Rational(rn, rd);
        return true;
    }

    private static System.Numerics.BigInteger IntegerSqrt(System.Numerics.BigInteger n)
    {
        if (n < 2) return n;
        var x = (System.Numerics.BigInteger)Math.Sqrt((double)n);
        while (x * x > n) x--;
        while ((x + 1) * (x + 1) <= n) x++;
        return x;
    }

    /// <summary>Splits a product or quotient into factors with power ±1. Integer powers of a factor are repeated.</summary>
    private static bool Flatten(ExpressionNode node, int power, List<(ExpressionNode, int)> factors)
    {
        switch (node)
        {
            case BinaryExpression { Operator: "*" } m:
                return Flatten(m.Left, power, factors) && Flatten(m.Right, power, factors);
            case BinaryExpression { Operator: "/" } d:
                return Flatten(d.Left, power, factors) && Flatten(d.Right, -power, factors);
            case UnaryExpression { Operator: "-" } u:
                factors.Add((Ex.Int(-1), 1));
                return Flatten(u.Operand, power, factors);
            case BinaryExpression { Operator: "^" } p when Ex.TryRational(p.Right, out var e) && e.Denominator == 1 && e.Numerator != 0
                && System.Numerics.BigInteger.Abs(e.Numerator) <= 4 && !Ex.TryRational(p.Left, out _):
                for (var i = 0; i < (int)System.Numerics.BigInteger.Abs(e.Numerator); i++)
                    if (!Flatten(p.Left, e.Numerator > 0 ? power : -power, factors)) return false;
                return true;
            default:
                factors.Add((node, power));
                return true;
        }
    }

    // ---- Risch, exponential monomial ----

    private static SymbolicResult? TryRisch(ExpressionNode body, string variable, ExpressionNode integral, string operation)
    {
        if (!TryExponentialForm(body, variable, out var g, out var coefficients)) return null;
        var result = TranscendentalRisch.Integrate(RischMonomial.Exp(g), coefficients);
        var theta = $"exp({ReadableMathFormatter.Format(g.ToExpression(variable))})";
        switch (result.Outcome)
        {
            case RischOutcome.NonElementary when result.Witness is { } witness:
            {
                var notes = new List<string>
                {
                    $"Proven by the Risch algorithm with θ = {theta}: this integral has no elementary antiderivative.",
                    "Status: exact. The proof is a decision in exact arithmetic, not a failed search.",
                    Sentence(witness.Note),
                };
                return SymbolicResult.Incomplete(integral, "No elementary antiderivative exists; the Risch algorithm proved it.", operation) with { Rules = [RischRule], Notes = notes };
            }
            case RischOutcome.Elementary when result.Antiderivative is { } a && a.ResidualIntegrand.IsZero && a.LogThetaCoefficient == Rational.Zero:
            {
                ExpressionNode total = Ex.Int(0);
                foreach (var (power, coefficient) in a.Terms.OrderBy(static p => p.Key))
                {
                    if (coefficient.IsZero) continue;
                    var exponential = Ex.Fn("exp", power == 1 ? g.ToExpression(variable) : g.Scale(new Rational(power, 1)).ToExpression(variable));
                    total = Ex.Add(total, Ex.Mul(ToNode(coefficient, variable), exponential));
                }
                var notes = new List<string>
                {
                    $"Found by the Risch algorithm with θ = {theta}.",
                    "Status: exact.",
                };
                return SymbolicResult.Evaluated(Ex.Add(Ex.Tidy(total), Ex.Sym("C")), operation) with { Rules = [RischRule], Notes = notes };
            }
            default:
                return null;
        }
    }

    /// <summary>The Risch proof that the integrand has no elementary antiderivative, as one note, or null when the procedure does not apply or does not prove it.</summary>
    private static string? RischNote(ExpressionNode body, string variable)
    {
        try
        {
            if (!TryExponentialForm(body, variable, out var g, out var coefficients)) return null;
            var result = TranscendentalRisch.Integrate(RischMonomial.Exp(g), coefficients);
            return result.Outcome == RischOutcome.NonElementary
                ? $"Proven by the Risch algorithm (θ = exp({ReadableMathFormatter.Format(g.ToExpression(variable))})): no elementary antiderivative exists."
                : null;
        }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            return null;
        }
    }

    /// <summary>
    /// Writes the integrand as Σ c[i]·θ^i with θ = exp(g), g a nonconstant polynomial and each c[i] a rational function of x. Every exp in the
    /// integrand must have an integer multiple of the same g as its argument.
    /// </summary>
    private static bool TryExponentialForm(ExpressionNode body, string variable, out RPoly g, out Dictionary<int, RFunc> coefficients)
    {
        g = RPoly.Zero;
        coefficients = [];
        var arguments = new List<RPoly>();
        foreach (var node in body.TraversePreOrder())
        {
            if (node is FunctionExpression { Name: "exp", Arguments.Length: 1 } e)
            {
                if (!RPoly.TryParse(e.Arguments[0], variable, out var p) || p.Degree < 1) return false;
                arguments.Add(p);
            }
        }
        if (arguments.Count == 0) return false;
        // The base exponent is the argument of smallest leading coefficient magnitude, so the others are its integer multiples.
        var basis = arguments.OrderBy(static p => Math.Abs(p.Lead.ToDouble())).First();
        foreach (var p in arguments)
            if (Multiple(p, basis) is null) return false;
        g = basis;
        var series = Laurent(body, variable, basis);
        if (series is null) return false;
        coefficients = series;
        return coefficients.Count > 0;
    }

    private static int? Multiple(RPoly p, RPoly basis)
    {
        var ratio = p.Lead / basis.Lead;
        if (ratio.Denominator != 1 || System.Numerics.BigInteger.Abs(ratio.Numerator) > 16) return null;
        return basis.Scale(ratio).SameAs(p) ? (int)ratio.Numerator : null;
    }

    /// <summary>The integrand as a Laurent polynomial in θ = exp(basis) over Q(x), or null when it is not one.</summary>
    private static Dictionary<int, RFunc>? Laurent(ExpressionNode node, string variable, RPoly basis)
    {
        static Dictionary<int, RFunc> Single(int power, RFunc c) => c.IsZero ? [] : new() { [power] = c };
        static Dictionary<int, RFunc> Sum(Dictionary<int, RFunc> a, Dictionary<int, RFunc> b, bool subtract)
        {
            var r = new Dictionary<int, RFunc>(a);
            foreach (var (k, v) in b)
            {
                var next = (r.TryGetValue(k, out var u) ? u : RFunc.Zero) + (subtract ? -v : v);
                if (next.IsZero) r.Remove(k); else r[k] = next;
            }
            return r;
        }
        static Dictionary<int, RFunc> Product(Dictionary<int, RFunc> a, Dictionary<int, RFunc> b)
        {
            var r = new Dictionary<int, RFunc>();
            foreach (var (i, u) in a)
                foreach (var (j, v) in b)
                {
                    var next = (r.TryGetValue(i + j, out var w) ? w : RFunc.Zero) + u * v;
                    if (next.IsZero) r.Remove(i + j); else r[i + j] = next;
                }
            return r;
        }

        if (!node.TraversePreOrder().Any(static n => n is FunctionExpression { Name: "exp" }))
            return RPoly.TryParse(node, variable, out var p) ? Single(0, RFunc.FromPoly(p)) : RationalOf(node, variable) is { } f ? Single(0, f) : null;

        switch (node)
        {
            case FunctionExpression { Name: "exp", Arguments.Length: 1 } e:
                return RPoly.TryParse(e.Arguments[0], variable, out var arg) && Multiple(arg, basis) is int multiple ? Single(multiple, RFunc.One) : null;
            case UnaryExpression { Operator: "-" } u:
                return Laurent(u.Operand, variable, basis) is { } inner ? Sum([], inner, true) : null;
            case UnaryExpression { Operator: "+" } u:
                return Laurent(u.Operand, variable, basis);
            case BinaryExpression { Operator: "+" or "-" } s:
            {
                var l = Laurent(s.Left, variable, basis);
                var r = Laurent(s.Right, variable, basis);
                return l is null || r is null ? null : Sum(l, r, s.Operator == "-");
            }
            case BinaryExpression { Operator: "*" } m:
            {
                var l = Laurent(m.Left, variable, basis);
                var r = Laurent(m.Right, variable, basis);
                return l is null || r is null ? null : Product(l, r);
            }
            case BinaryExpression { Operator: "/" } d:
            {
                var l = Laurent(d.Left, variable, basis);
                var r = Laurent(d.Right, variable, basis);
                if (l is null || r is null || r.Count != 1) return null;
                var (power, c) = r.First();
                var inverse = RFunc.One / c;
                return Product(l, Single(-power, inverse));
            }
            case BinaryExpression { Operator: "^" } p when Ex.TryRational(p.Right, out var e) && e.Denominator == 1 && e.Numerator >= 0 && e.Numerator <= 8:
            {
                var b = Laurent(p.Left, variable, basis);
                if (b is null) return null;
                var r = Single(0, RFunc.One);
                for (var i = 0; i < (int)e.Numerator; i++) r = Product(r, b);
                return r;
            }
            default:
                return null;
        }
    }

    /// <summary>A rational function of the variable alone, built from +, −, ·, / and integer powers of polynomials.</summary>
    private static RFunc? RationalOf(ExpressionNode node, string variable)
    {
        if (RPoly.TryParse(node, variable, out var p)) return RFunc.FromPoly(p);
        switch (node)
        {
            case UnaryExpression { Operator: "-" } u:
                return RationalOf(u.Operand, variable) is { } negated ? -negated : null;
            case BinaryExpression { Operator: "+" or "-" or "*" or "/" } s:
            {
                if (RationalOf(s.Left, variable) is not { } left || RationalOf(s.Right, variable) is not { } right) return null;
                return s.Operator switch
                {
                    "+" => left + right,
                    "-" => left - right,
                    "*" => left * right,
                    _ => right.IsZero ? null : left / right,
                };
            }
            case BinaryExpression { Operator: "^" } s when Ex.TryRational(s.Right, out var e) && e.Denominator == 1 && System.Numerics.BigInteger.Abs(e.Numerator) <= 16:
            {
                if (RationalOf(s.Left, variable) is not { } b) return null;
                var power = RFunc.One;
                for (var i = 0; i < (int)System.Numerics.BigInteger.Abs(e.Numerator); i++) power = power * b;
                return e.Numerator < 0 ? (power.IsZero ? null : RFunc.One / power) : power;
            }
            default: return null;
        }
    }

    private static ExpressionNode ToNode(RFunc f, string variable)
    {
        var numerator = f.Num.ToExpression(variable);
        if (f.Den.Degree == 0) return Ex.Tidy(Ex.Mul(Ex.Rat(Rational.One / f.Den[0]), numerator));
        return Ex.Div(numerator, f.Den.ToExpression(variable));
    }

    // ---- translation between calculator expressions and exp-log expressions ----

    /// <summary>Translates numbers, the variable, + − · /, rational powers, sqrt, exp, e^u, ln, sinh, cosh and tanh. Anything else declines.</summary>
    internal static bool TryToXL(ExpressionNode node, string variable, out XL result)
    {
        result = XB.Zero;
        var translated = ToXL(node, variable);
        if (translated is null) return false;
        result = translated;
        return true;
    }

    private static XL? ToXL(ExpressionNode node, string variable)
    {
        if (Ex.TryRational(node, out var r)) return XB.C(r);
        switch (node)
        {
            case SymbolExpression s when s.Name == variable: return XB.X;
            case SymbolExpression { Name: "e" }: return XB.Exp(XB.One);
            case NamedConstantExpression { Name: "e" }: return XB.Exp(XB.One);
            case UnaryExpression { Operator: "-" } u: return ToXL(u.Operand, variable) is { } operand ? XB.Neg(operand) : null;
            case UnaryExpression { Operator: "+" } u: return ToXL(u.Operand, variable);
            case BinaryExpression b:
            {
                if (b.Operator == "^")
                {
                    if (Ex.TryRational(b.Right, out var exponent))
                        return ToXL(b.Left, variable) is { } baseXl ? XB.Pow(baseXl, exponent) : null;
                    var power = ToXL(b.Right, variable);
                    if (power is null) return null;
                    if (b.Left is SymbolExpression { Name: "e" } or NamedConstantExpression { Name: "e" }) return XB.Exp(power);
                    return ToXL(b.Left, variable) is { } baseX ? XB.RealPow(baseX, power) : null;
                }
                var l = ToXL(b.Left, variable);
                var rr = ToXL(b.Right, variable);
                if (l is null || rr is null) return null;
                return b.Operator switch
                {
                    "+" => XB.Add(l, rr),
                    "-" => XB.Sub(l, rr),
                    "*" => XB.Mul(l, rr),
                    "/" when !(rr is XConst { Value: var zero } && zero == Rational.Zero) => XB.Div(l, rr),
                    _ => null,
                };
            }
            case FunctionExpression { Arguments.Length: 1 } f:
            {
                var a = ToXL(f.Arguments[0], variable);
                if (a is null) return null;
                return f.Name switch
                {
                    "exp" => XB.Exp(a),
                    "ln" => XB.Log(a),
                    "log" when LogIsNatural => XB.Log(a),
                    "sqrt" => XB.Pow(a, new Rational(1, 2)),
                    "sinh" => XB.Mul(XB.C(1, 2), XB.Sub(XB.Exp(a), XB.Exp(XB.Neg(a)))),
                    "cosh" => XB.Mul(XB.C(1, 2), XB.Add(XB.Exp(a), XB.Exp(XB.Neg(a)))),
                    "tanh" => XB.Div(XB.Sub(XB.Exp(a), XB.Exp(XB.Neg(a))), XB.Add(XB.Exp(a), XB.Exp(XB.Neg(a)))),
                    _ => null,
                };
            }
            default:
                return null;
        }
    }

    /// <summary>A calculator expression for an exp-log value, or null when it still carries an internal series symbol.</summary>
    private static ExpressionNode? TryToNode(XL e, string variable)
    {
        switch (e)
        {
            case XConst c: return Ex.Rat(c.Value);
            case XVar: return new SymbolExpression(variable);
            case XAdd a:
            {
                ExpressionNode? total = null;
                foreach (var t in a.Terms)
                {
                    if (TryToNode(t, variable) is not { } n) return null;
                    total = total is null ? n : Ex.Add(total, n);
                }
                return total;
            }
            case XMul m:
            {
                ExpressionNode? total = null;
                foreach (var t in m.Factors)
                {
                    if (TryToNode(t, variable) is not { } n) return null;
                    total = total is null ? n : Ex.Mul(total, n);
                }
                return total;
            }
            case XPow p:
                if (TryToNode(p.Base, variable) is not { } b) return null;
                return p.Exponent == new Rational(1, 2) ? Ex.Fn("sqrt", b) : Ex.Pow(b, Ex.Rat(p.Exponent));
            case XExp x:
                if (x.Arg is XConst { Value: var one } && one == Rational.One) return Ex.E;
                return TryToNode(x.Arg, variable) is { } arg ? Ex.Fn("exp", arg) : null;
            case XLog l:
                return TryToNode(l.Arg, variable) is { } inner ? Ex.Fn("ln", inner) : null;
            default:
                return null;
        }
    }

    private static string Sentence(string text)
    {
        text = text.Trim();
        if (text.Length == 0) return text;
        text = char.ToUpperInvariant(text[0]) + text[1..];
        return text.EndsWith('.') ? text : text + ".";
    }
}
