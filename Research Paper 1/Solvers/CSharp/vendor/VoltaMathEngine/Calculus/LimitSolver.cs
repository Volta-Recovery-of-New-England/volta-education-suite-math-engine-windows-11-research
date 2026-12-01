using System.Collections.Immutable;
using System.Numerics;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Solving;
using VoltaMathEngine.Substrate;
using VoltaMathEngine.Symbolics;
using static VoltaMathEngine.Calculus.Ex;

namespace VoltaMathEngine.Calculus;

internal enum LimitKind { Finite, Infinite, Undefined, Bounded, Unknown }

/// <summary>
/// An extended-real limit value used while a limit is evaluated structurally. A finite zero carries the sign it is approached from when known,
/// because that sign decides the infinity of a reciprocal. Bounded values carry no limit and exist only to support squeeze arguments.
/// </summary>
internal sealed record Lv(LimitKind Kind, ExpressionNode? Value = null, int Sign = 0, bool Oscillating = false, string? Note = null, ExpressionNode? Node = null)
{
    internal bool IsZero => Kind == LimitKind.Finite && Ex.IsZero(Value!);
    internal bool IsNonzeroFinite => Kind == LimitKind.Finite && !Ex.IsZero(Value!);
    internal static Lv Finite(ExpressionNode value, int sign = 0) => new(LimitKind.Finite, value, sign);
    internal static Lv Inf(int sign) => new(LimitKind.Infinite, null, sign);
    internal static Lv Undefined(string note) => new(LimitKind.Undefined, null, 0, false, note);
    internal static Lv Unknown(string note) => new(LimitKind.Unknown, null, 0, false, note);
    internal static Lv Bounded(bool oscillating = false) => new(LimitKind.Bounded, null, 0, oscillating);
}

/// <summary>Evaluates one one-sided limit (or the limit at an infinity) by the algebra of limits, with the indeterminate-form strategies.</summary>
internal sealed class LimitSolver
{
    private readonly LimitRequest _request;
    private readonly string _variable;
    private readonly int _side;
    private readonly LimitOptions _options;
    private readonly bool _atInfinity;
    private readonly ExpressionNode? _point;
    private readonly List<CalculusRuleStep> _steps = [];
    private readonly List<TheoremApplication> _theorems = [];
    private readonly HigherDerivatives _derivatives = new();
    private readonly CalculusDifferentiator _differentiator = new();
    private int _lhopital;
    private int _rationalizations;

    internal LimitSolver(LimitRequest request, int side, LimitOptions options)
    {
        _request = request;
        _variable = request.Variable;
        _side = side;
        _options = options;
        _atInfinity = request.IsAtInfinity;
        _point = request.Point is { } p ? SimplifyKeeping(p, []) : null;
    }

    private void Step(string rule, string note, ExpressionNode? input = null, ExpressionNode? output = null) => _steps.Add(new(rule, note, input, output));

    internal LimitResult Run()
    {
        var expression = _request.Expression;
        Lv result;
        try { result = Lim(expression, 0); }
        catch (InvalidOperationException exception) when (exception.Message.StartsWith("limit-budget", StringComparison.Ordinal))
        {
            result = Lv.Unknown("The resource bounds were reached before the limit was decided.");
        }
        if (_steps.Count == 0 && result.Kind != LimitKind.Unknown && !IsConstantNode(expression, _variable))
            Step("limit-direct-substitution", "The expression is continuous at the approach point, so the value is the limit.", expression, result.Value);
        var strategy = StrategyRank.Choose(_steps.Select(static s => s.RuleId));
        var side = _atInfinity ? string.Empty : _side > 0 ? " from the right" : " from the left";
        switch (result.Kind)
        {
            case LimitKind.Finite:
                return Done(LimitOutcome.Finite, SimplifyKeeping(result.Value!, []));
            case LimitKind.Infinite:
                return Done(result.Sign > 0 ? LimitOutcome.PositiveInfinity : LimitOutcome.NegativeInfinity, null);
            case LimitKind.Undefined:
                return Done(LimitOutcome.OutsideDomain, null, "The expression is undefined" + side + " of the point: " + result.Note);
            case LimitKind.Bounded when result.Oscillating:
                return Done(LimitOutcome.Oscillatory, null, "The expression oscillates between fixed bounds without settling.");
            case LimitKind.Bounded:
                return Done(LimitOutcome.Unknown, null, "The expression is bounded, but no registered strategy decides whether it has a limit.");
            default:
                return Done(LimitOutcome.Unknown, null, result.Note ?? "No registered strategy decides this limit.");
        }

        LimitResult Done(LimitOutcome outcome, ExpressionNode? value, string? diagnostic = null)
        {
            var status = outcome == LimitOutcome.Unknown ? CalculusStatus.Unevaluated : CalculusStatus.Exact;
            return new(_request, outcome, value, status, strategy, [.. _steps], [.. _theorems], null, null, null, diagnostic);
        }
    }

    // ---------------------------------------------------------------- core recursion

    private Lv Lim(ExpressionNode node, int depth)
    {
        if (depth > _options.MaxDepth) throw new InvalidOperationException("limit-budget: depth");
        if (IsConstantNode(node, _variable)) return Constant(node);
        var raw = Compute(node, depth);
        return raw with { Node = node };
    }

    private Lv Constant(ExpressionNode node)
    {
        var value = SimplifyKeeping(node, []);
        if (value is BinaryExpression { Operator: "/" } division && IsZero(division.Right)) return Lv.Undefined("division by zero");
        return Lv.Finite(value, IsZero(value) ? 0 : 0);
    }

    private Lv Compute(ExpressionNode node, int depth)
    {
        switch (node)
        {
            case SymbolExpression symbol when symbol.Name == _variable:
                if (_atInfinity) return Lv.Inf(_request.InfinitySign);
                return Lv.Finite(_point!, IsZero(_point!) ? _side : 0);
            case UnaryExpression { Operator: "-", Operand: var operand }:
                return Negate(Lim(operand, depth + 1));
            case UnaryExpression { Operator: "+", Operand: var operand }:
                return Lim(operand, depth + 1);
            case BinaryExpression { Operator: "+" } sum:
                return AddLv(sum, Lim(sum.Left, depth + 1), Lim(sum.Right, depth + 1), depth);
            case BinaryExpression { Operator: "-" } difference:
                return AddLv(difference, Lim(difference.Left, depth + 1), Negate(Lim(difference.Right, depth + 1)), depth);
            case BinaryExpression { Operator: "*" } product:
                return MulLv(product, Lim(product.Left, depth + 1), Lim(product.Right, depth + 1), product.Left, product.Right, depth);
            case BinaryExpression { Operator: "/" } quotient:
                return DivLv(quotient, Lim(quotient.Left, depth + 1), Lim(quotient.Right, depth + 1), quotient.Left, quotient.Right, depth);
            case BinaryExpression { Operator: "^" } power:
                return PowLv(power, power.Left, power.Right, depth);
            case PiecewiseExpression piecewise:
                return PiecewiseLv(piecewise, depth);
            case FunctionExpression function:
                return FunctionLv(function, depth);
            default:
                return Lv.Unknown("No registered limit rule applies to " + node.CanonicalForm + ".");
        }
    }

    // ---------------------------------------------------------------- sign analysis

    /// <summary>The sign of a constant expression: exact when it simplifies to a rational, otherwise by a double evaluation that must clear a safety margin.</summary>
    internal static int? SignOf(ExpressionNode value)
    {
        if (TryRational(value, out var exact)) return exact == Rational.Zero ? 0 : exact > Rational.Zero ? 1 : -1;
        var simplified = SimplifyKeeping(value, []);
        if (TryRational(simplified, out var folded)) return folded == Rational.Zero ? 0 : folded > Rational.Zero ? 1 : -1;
        // b^p with a positive rational p has the sign of b when b is positive and is zero when b is zero; a negative base is left undecided.
        if (simplified is BinaryExpression { Operator: "^" } power && TryRational(power.Right, out var exponent) && exponent > Rational.Zero
            && SignOf(power.Left) is { } baseSign && baseSign >= 0)
            return baseSign;
        if (DoubleFunction.TryCompile(simplified, "\u0001", out var function, out _))
        {
            var number = function(0);
            if (double.IsFinite(number) && Math.Abs(number) > 1e-9) return number > 0 ? 1 : -1;
        }
        return null;
    }

    private static int SignProduct(int a, int b) => a * b;

    /// <summary>
    /// The sign a vanishing quantity is approached with. The first nonzero derivative at the point gives the leading term c (x-a)^m / m!, so the
    /// sign is sign(c) times the side raised to m. At infinity the same analysis runs on u(1/t) as t approaches zero.
    /// </summary>
    internal int ZeroSign(ExpressionNode node)
    {
        var target = node;
        var point = _point;
        var side = _side;
        if (_atInfinity)
        {
            target = Substitute(node, _variable, Div(Int(1), Sym(_variable)));
            point = Int(0);
        }
        for (var order = 1; order <= 6; order++)
        {
            var d = _derivatives.AtPoint(target, _variable, point!, order);
            if (d.Existence != PointExistence.Exists || d.Exact is null) return 0;
            if (SignOf(d.Exact) is not { } sign) return 0;
            if (sign == 0) continue;
            var oriented = side < 0 && order % 2 == 1 ? -sign : sign;
            return oriented;
        }
        return 0;
    }

    private int ResolveSign(Lv zero)
    {
        if (zero.Sign != 0) return zero.Sign;
        if (zero.Node is null) return 0;
        return ZeroSign(zero.Node);
    }

    // ---------------------------------------------------------------- algebra of limits

    private static Lv Negate(Lv value) => value.Kind switch
    {
        LimitKind.Finite => new(LimitKind.Finite, Neg(value.Value!), -value.Sign, false, null, value.Node is null ? null : Neg(value.Node)),
        LimitKind.Infinite => Lv.Inf(-value.Sign),
        _ => value
    };

    private Lv AddLv(ExpressionNode node, Lv a, Lv b, int depth)
    {
        if (a.Kind == LimitKind.Undefined) return a;
        if (b.Kind == LimitKind.Undefined) return b;
        if (a.Kind == LimitKind.Unknown) return a;
        if (b.Kind == LimitKind.Unknown) return b;
        switch (a.Kind, b.Kind)
        {
            case (LimitKind.Finite, LimitKind.Finite):
                {
                    var value = Add(a.Value!, b.Value!);
                    var simplified = SimplifyKeeping(value, []);
                    if (!IsZero(simplified)) return Lv.Finite(simplified);
                    if (IsZero(a.Value!) && IsZero(b.Value!) && a.Sign != 0 && a.Sign == b.Sign) return Lv.Finite(Int(0), a.Sign);
                    return Lv.Finite(Int(0), 0);
                }
            case (LimitKind.Finite, LimitKind.Infinite): return b;
            case (LimitKind.Infinite, LimitKind.Finite): return a;
            case (LimitKind.Infinite, LimitKind.Infinite):
                if (a.Sign == b.Sign) return a;
                return ResolveInfiniteDifference(node, depth);
            case (LimitKind.Bounded, LimitKind.Finite): return a;
            case (LimitKind.Finite, LimitKind.Bounded): return b;
            case (LimitKind.Bounded, LimitKind.Infinite): return b;
            case (LimitKind.Infinite, LimitKind.Bounded): return a;
            case (LimitKind.Bounded, LimitKind.Bounded): return Lv.Bounded();
            default: return Lv.Unknown("No registered limit rule applies to " + node.CanonicalForm + ".");
        }
    }

    private Lv MulLv(ExpressionNode node, Lv a, Lv b, ExpressionNode left, ExpressionNode right, int depth)
    {
        if (a.Kind == LimitKind.Undefined) return a;
        if (b.Kind == LimitKind.Undefined) return b;
        if (a.Kind == LimitKind.Unknown) return a;
        if (b.Kind == LimitKind.Unknown) return b;
        switch (a.Kind, b.Kind)
        {
            case (LimitKind.Finite, LimitKind.Finite):
                {
                    var value = SimplifyKeeping(Mul(a.Value!, b.Value!), []);
                    if (!IsZero(value)) return Lv.Finite(value);
                    var sa = IsZero(a.Value!) ? ResolveSign(a with { Node = left }) : SignOf(a.Value!) ?? 0;
                    var sb = IsZero(b.Value!) ? ResolveSign(b with { Node = right }) : SignOf(b.Value!) ?? 0;
                    return Lv.Finite(Int(0), sa != 0 && sb != 0 ? sa * sb : 0);
                }
            case (LimitKind.Finite, LimitKind.Infinite) when a.IsNonzeroFinite:
                return SignOf(a.Value!) is { } sa1 && sa1 != 0 ? Lv.Inf(sa1 * b.Sign) : Lv.Unknown("The sign of a constant factor could not be established.");
            case (LimitKind.Infinite, LimitKind.Finite) when b.IsNonzeroFinite:
                return MulLv(node, b, a, right, left, depth);
            case (LimitKind.Finite, LimitKind.Infinite) or (LimitKind.Infinite, LimitKind.Finite):
                return ResolveZeroTimesInfinity(node, left, right, depth);
            case (LimitKind.Infinite, LimitKind.Infinite): return Lv.Inf(a.Sign * b.Sign);
            case (LimitKind.Bounded, LimitKind.Finite) when b.IsZero:
                return SqueezeToZero(a, left, right);
            case (LimitKind.Finite, LimitKind.Bounded) when a.IsZero:
                return SqueezeToZero(b, right, left);
            case (LimitKind.Bounded, LimitKind.Finite): return b.IsNonzeroFinite ? a : Lv.Unknown("A bounded factor times a vanishing one was not reduced.");
            case (LimitKind.Finite, LimitKind.Bounded): return a.IsNonzeroFinite ? b : Lv.Unknown("A bounded factor times a vanishing one was not reduced.");
            case (LimitKind.Bounded, LimitKind.Bounded): return Lv.Bounded();
            default:
                return Lv.Unknown("A bounded factor times a divergent one has no registered rule.");
        }
    }

    private Lv SqueezeToZero(Lv bounded, ExpressionNode boundedNode, ExpressionNode vanishingNode)
    {
        Step("limit-squeeze", "The factor " + boundedNode.CanonicalForm + " stays within fixed bounds while " + vanishingNode.CanonicalForm + " tends to zero, so |product| <= M |" + vanishingNode.CanonicalForm + "| tends to zero.",
            Mul(boundedNode, vanishingNode), Int(0));
        _theorems.Add(new("Squeeze theorem",
        [
            new("The first factor is bounded in absolute value by a constant on a neighbourhood of the point", PrerequisiteStatus.Verified, "Bounded elementary function of its argument."),
            new("The bounding functions -M|v| and M|v| both tend to zero", PrerequisiteStatus.Verified, "v tends to zero by the algebra of limits.")
        ]));
        return Lv.Finite(Int(0), 0);
    }

    private Lv DivLv(ExpressionNode node, Lv a, Lv b, ExpressionNode num, ExpressionNode den, int depth)
    {
        if (a.Kind == LimitKind.Undefined) return a;
        if (b.Kind == LimitKind.Undefined) return b;
        if (a.Kind == LimitKind.Unknown) return a;
        if (b.Kind == LimitKind.Unknown) return b;
        switch (b.Kind)
        {
            case LimitKind.Finite when b.IsNonzeroFinite:
                switch (a.Kind)
                {
                    case LimitKind.Finite:
                        {
                            var value = SimplifyKeeping(Div(a.Value!, b.Value!), []);
                            if (!IsZero(value)) return Lv.Finite(value);
                            var sa = ResolveSign(a with { Node = num });
                            var sb = SignOf(b.Value!) ?? 0;
                            return Lv.Finite(Int(0), sa != 0 && sb != 0 ? sa * sb : 0);
                        }
                    case LimitKind.Infinite: return SignOf(b.Value!) is { } sb2 && sb2 != 0 ? Lv.Inf(a.Sign * sb2) : Lv.Unknown("The sign of the denominator limit could not be established.");
                    case LimitKind.Bounded: return a;
                }
                break;
            case LimitKind.Finite:
                if (b.Sign == 0 && b.Node is null && IsConstantNode(den, _variable)) return Lv.Undefined("division by zero");
                if (a.Kind == LimitKind.Finite && a.IsZero) return ResolveRatio(node, num, den, depth);
                if (a.Kind == LimitKind.Finite)
                {
                    var denominatorSign = ResolveSign(b with { Node = den });
                    var numeratorSign = SignOf(a.Value!);
                    if (denominatorSign == 0 || numeratorSign is null or 0) return Lv.Unknown("The sign of a vanishing denominator could not be established.");
                    Step("limit-infinite-divergence", "A nonzero numerator over a denominator tending to zero from a known sign diverges.", node, null);
                    return Lv.Inf(numeratorSign.Value * denominatorSign);
                }
                if (a.Kind == LimitKind.Infinite)
                {
                    var denominatorSign = ResolveSign(b with { Node = den });
                    if (denominatorSign == 0) return Lv.Unknown("The sign of a vanishing denominator could not be established.");
                    return Lv.Inf(a.Sign * denominatorSign);
                }
                return Lv.Unknown("A bounded quantity over a vanishing one has no registered rule.");
            case LimitKind.Infinite:
                switch (a.Kind)
                {
                    case LimitKind.Finite:
                        Step("limit-infinite-divergence", "A finite numerator over a divergent denominator tends to zero.", node, Int(0));
                        return Lv.Finite(Int(0), a.IsZero ? 0 : (SignOf(a.Value!) ?? 0) * b.Sign);
                    case LimitKind.Bounded:
                        return SqueezeToZero(a, num, Div(Int(1), den));
                    case LimitKind.Infinite: return ResolveRatio(node, num, den, depth);
                }
                break;
        }
        return Lv.Unknown("No registered limit rule applies to " + node.CanonicalForm + ".");
    }

    // ---------------------------------------------------------------- powers

    private Lv PowLv(ExpressionNode node, ExpressionNode baseNode, ExpressionNode exponentNode, int depth)
    {
        var b = Lim(baseNode, depth + 1);
        if (b.Kind == LimitKind.Undefined) return b;
        if (IsConstantNode(exponentNode, _variable))
        {
            if (!TryRational(exponentNode, out var exponent))
                return ConstantPower(node, b, exponentNode, null, depth);
            if (exponent.Denominator.IsOne && BigInteger.Abs(exponent.Numerator) <= 4096)
                return IntegerPowerLv(node, b, baseNode, (int)exponent.Numerator);
            return ConstantPower(node, b, exponentNode, exponent, depth);
        }
        var e = Lim(exponentNode, depth + 1);
        if (e.Kind == LimitKind.Undefined) return e;
        return GeneralPower(node, b, e, baseNode, exponentNode, depth);
    }

    private Lv IntegerPowerLv(ExpressionNode node, Lv b, ExpressionNode baseNode, int n)
    {
        if (n == 0) return Lv.Finite(Int(1));
        var even = n % 2 == 0;
        switch (b.Kind)
        {
            case LimitKind.Finite when !b.IsZero:
                return Lv.Finite(SimplifyKeeping(Pow(b.Value!, n), []));
            case LimitKind.Finite:
                {
                    var sign = ResolveSign(b with { Node = baseNode });
                    if (n > 0) return Lv.Finite(Int(0), sign == 0 ? (even ? 1 : 0) : even ? 1 : sign);
                    if (even) { Step("limit-infinite-divergence", "An even negative power of a quantity tending to zero diverges to positive infinity.", node, null); return Lv.Inf(1); }
                    if (sign == 0) return Lv.Unknown("The sign of the base tending to zero could not be established.");
                    Step("limit-infinite-divergence", "An odd negative power of a quantity tending to zero diverges with the sign of that quantity.", node, null);
                    return Lv.Inf(sign);
                }
            case LimitKind.Infinite:
                if (n > 0) return Lv.Inf(even ? 1 : b.Sign);
                return Lv.Finite(Int(0), even ? 1 : b.Sign);
            case LimitKind.Bounded:
                return n > 0 ? Lv.Bounded() : Lv.Unknown("A negative power of a bounded quantity has no registered rule.");
            default:
                return b;
        }
    }

    private Lv ConstantPower(ExpressionNode node, Lv b, ExpressionNode exponentNode, Rational? exponent, int depth)
    {
        var sign = exponent is { } r ? (r > Rational.Zero ? 1 : r < Rational.Zero ? -1 : 0) : SignOf(exponentNode) ?? 0;
        if (sign == 0) return Lv.Unknown("The sign of the exponent could not be established.");
        // The real convention, as in the numerical evaluator: any non-integer power of a negative number is outside the real domain (the real odd
        // root is root(n, x), not x^(1/n)), so the limit through negative values is undefined rather than a matter of branch.
        var evenRoot = exponent is { } q && !q.Denominator.IsOne && q.Denominator.IsEven;
        var integer = exponent is { } whole && whole.Denominator.IsOne;
        var notReal = evenRoot ? "an even root of a negative number is not real" : "a non-integer power of a negative number is not real";
        switch (b.Kind)
        {
            case LimitKind.Finite when b.IsNonzeroFinite:
                {
                    var positive = SignOf(b.Value!);
                    if (positive == 1) return Lv.Finite(SimplifyKeeping(Pow(b.Value!, exponentNode), []));
                    if (positive == -1 && !integer) return Lv.Undefined(notReal);
                    return Lv.Unknown("The sign of the base could not be established for a non-integer power.");
                }
            case LimitKind.Finite:
                {
                    var approach = ResolveSign(b with { Node = node is BinaryExpression bin ? bin.Left : null });
                    if (approach == 1)
                    {
                        if (sign > 0) return Lv.Finite(Int(0), 1);
                        Step("limit-infinite-divergence", "A negative power of a positive quantity tending to zero diverges to positive infinity.", node, null);
                        return Lv.Inf(1);
                    }
                    if (approach == -1 && !integer) return Lv.Undefined(notReal);
                    return Lv.Unknown("The sign of the base tending to zero could not be established for a non-integer power.");
                }
            case LimitKind.Infinite when b.Sign > 0:
                return sign > 0 ? Lv.Inf(1) : Lv.Finite(Int(0), 1);
            case LimitKind.Infinite:
                return integer ? Lv.Unknown("A very large integer power of a negative infinite base has no registered rule.") : Lv.Undefined(notReal);
            default:
                return b.Kind == LimitKind.Bounded ? Lv.Unknown("A bounded base raised to a non-integer power has no registered rule.") : b;
        }
    }

    private Lv GeneralPower(ExpressionNode node, Lv b, Lv e, ExpressionNode baseNode, ExpressionNode exponentNode, int depth)
    {
        if (b.Kind is LimitKind.Unknown or LimitKind.Bounded) return b.Kind == LimitKind.Unknown ? b : Lv.Unknown("A bounded base with a varying exponent has no registered rule.");
        if (e.Kind is LimitKind.Unknown or LimitKind.Bounded) return e.Kind == LimitKind.Unknown ? e : Lv.Unknown("A bounded exponent has no registered rule.");

        var baseSign = b.Kind switch
        {
            LimitKind.Finite when b.IsNonzeroFinite => SignOf(b.Value!) ?? 0,
            LimitKind.Finite => ResolveSign(b with { Node = baseNode }),
            LimitKind.Infinite => b.Sign,
            _ => 0
        };
        if (baseSign != 1) return baseSign == -1 ? Lv.Unknown("A negative base with a varying exponent depends on a branch convention.") : Lv.Unknown("The sign of the base could not be established.");

        if (b.IsNonzeroFinite && e.Kind == LimitKind.Finite) return Lv.Finite(SimplifyKeeping(Pow(b.Value!, e.Value!), []), 0);
        if (b.IsNonzeroFinite && e.Kind == LimitKind.Infinite)
        {
            var comparison = SignOf(Sub(b.Value!, Int(1)));
            if (comparison is null) return Lv.Unknown("The base limit could not be compared with one.");
            if (comparison == 0) return LogTransform(node, baseNode, exponentNode, depth);
            var grows = (comparison > 0) == (e.Sign > 0);
            if (grows) { Step("limit-infinite-divergence", "A base above one to an exponent tending to infinity (or below one to minus infinity) diverges.", node, null); return Lv.Inf(1); }
            return Lv.Finite(Int(0), 1);
        }
        if (b.IsZero)
        {
            if (e.Kind == LimitKind.Finite)
            {
                var exponentSign = e.IsZero ? 0 : SignOf(e.Value!) ?? 0;
                if (e.IsZero) return LogTransform(node, baseNode, exponentNode, depth);
                if (exponentSign > 0) return Lv.Finite(Int(0), 1);
                if (exponentSign < 0) { Step("limit-infinite-divergence", "A negative power of a positive quantity tending to zero diverges.", node, null); return Lv.Inf(1); }
            }
            if (e.Kind == LimitKind.Infinite) return e.Sign > 0 ? Lv.Finite(Int(0), 1) : Lv.Inf(1);
        }
        if (b.Kind == LimitKind.Infinite)
        {
            if (e.Kind == LimitKind.Finite)
            {
                if (e.IsZero) return LogTransform(node, baseNode, exponentNode, depth);
                var exponentSign = SignOf(e.Value!) ?? 0;
                if (exponentSign > 0) return Lv.Inf(1);
                if (exponentSign < 0) return Lv.Finite(Int(0), 1);
            }
            if (e.Kind == LimitKind.Infinite) return e.Sign > 0 ? Lv.Inf(1) : Lv.Finite(Int(0), 1);
        }
        if (b.IsNonzeroFinite && e.IsZero) return Lv.Finite(Int(1));
        return Lv.Unknown("No registered limit rule applies to " + node.CanonicalForm + ".");
    }

    /// <summary>f^g with an indeterminate form becomes exp(g ln f). This is valid only where f is positive, which the callers have established.</summary>
    private Lv LogTransform(ExpressionNode node, ExpressionNode baseNode, ExpressionNode exponentNode, int depth)
    {
        if (_rationalizations + _lhopital > 20) return Lv.Unknown("The resource bounds were reached.");
        var product = Mul(exponentNode, Fn("ln", baseNode));
        Step("limit-log-transform", "The indeterminate power f^g is rewritten as exp(g ln f), valid because f is positive near the point.", node, Fn("exp", product));
        var inner = Lim(product, depth + 1);
        switch (inner.Kind)
        {
            case LimitKind.Finite: return Lv.Finite(SimplifyKeeping(Fn("exp", inner.Value!), []));
            case LimitKind.Infinite: return inner.Sign > 0 ? Lv.Inf(1) : Lv.Finite(Int(0), 1);
            case LimitKind.Undefined: return inner;
            default: return Lv.Unknown("The exponent g ln f has no determined limit.");
        }
    }

    // ---------------------------------------------------------------- functions

    private Lv FunctionLv(FunctionExpression function, int depth)
    {
        var name = function.Name.ToLowerInvariant();
        var args = function.Arguments;
        if (name == "root" && args.Length == 2) return RootLv(function, depth);
        if (name == "log" && args.Length == 2 && IsConstantNode(args[0], _variable))
        {
            var rewritten = Div(Fn("ln", args[1]), Fn("ln", args[0]));
            return Lim(rewritten, depth + 1);
        }
        if (args.Length != 1) return Lv.Unknown("No registered limit rule applies to " + function.CanonicalForm + ".");
        var argument = args[0];
        var u = Lim(argument, depth + 1);
        if (u.Kind == LimitKind.Undefined) return u;
        if (u.Kind == LimitKind.Unknown) return u;
        switch (name)
        {
            case "sqrt": return SqrtLv(u, argument, function);
            case "abs": return AbsLv(u, argument);
            case "exp": return ExpLv(u);
            case "ln" or "log": return LnLv(u, argument);
            case "sin" or "cos": return SinCosLv(name, u, argument, function);
            case "tan" or "cot" or "sec" or "csc": return ReciprocalTrigLv(name, argument, depth);
            case "atan": return AtanLv(u, function);
            case "tanh": return TanhLv(u, function);
            case "sinh" or "asinh": return OddGrowthLv(name, u, function);
            case "cosh": return CoshLv(u, function);
            case "acosh": return AcoshLv(u, argument, function);
            case "asin" or "acos": return AsinAcosLv(name, u, argument, function);
            case "atanh": return AtanhLv(u, argument, function);
        }
        return Lv.Unknown("No registered limit rule applies to " + function.CanonicalForm + ".");
    }

    private Lv ApplyFinite(string name, Lv u, FunctionExpression function)
        => Lv.Finite(SimplifyKeeping(Fn(name, u.Value!), []), 0);

    private Lv SqrtLv(Lv u, ExpressionNode argument, FunctionExpression function)
    {
        switch (u.Kind)
        {
            case LimitKind.Finite when u.IsNonzeroFinite:
                switch (SignOf(u.Value!))
                {
                    case 1: return ApplyFinite("sqrt", u, function);
                    case -1: return Lv.Undefined("the square root of a negative number is not real");
                    default: return Lv.Unknown("The sign of the radicand limit could not be established.");
                }
            case LimitKind.Finite:
                return ResolveSign(u with { Node = argument }) switch
                {
                    1 => Lv.Finite(Int(0), 1),
                    -1 => Lv.Undefined("the radicand is negative near the point"),
                    _ => Lv.Unknown("The sign of the radicand tending to zero could not be established.")
                };
            case LimitKind.Infinite: return u.Sign > 0 ? Lv.Inf(1) : Lv.Undefined("the square root of a negative number is not real");
            default: return Lv.Unknown("A bounded radicand has no registered rule.");
        }
    }

    private Lv RootLv(FunctionExpression function, int depth)
    {
        if (!TryRational(function.Arguments[0], out var index) || !index.Denominator.IsOne || index.Numerator < 2 || index.Numerator > 64)
            return Lv.Unknown("The root index must be a constant integer of at least two.");
        var radicand = function.Arguments[1];
        var u = Lim(radicand, depth + 1);
        if (u.Kind is LimitKind.Undefined or LimitKind.Unknown) return u;
        var even = index.Numerator.IsEven;
        switch (u.Kind)
        {
            case LimitKind.Finite when u.IsNonzeroFinite:
                {
                    var sign = SignOf(u.Value!);
                    if (sign == 1 || (sign == -1 && !even)) return Lv.Finite(SimplifyKeeping(Fn("root", function.Arguments[0], u.Value!), []));
                    return sign == -1 ? Lv.Undefined("an even root of a negative number is not real") : Lv.Unknown("The sign of the radicand limit could not be established.");
                }
            case LimitKind.Finite:
                {
                    var sign = ResolveSign(u with { Node = radicand });
                    if (sign == 0) return Lv.Unknown("The sign of the radicand tending to zero could not be established.");
                    if (sign == -1 && even) return Lv.Undefined("the radicand is negative near the point");
                    return Lv.Finite(Int(0), sign);
                }
            case LimitKind.Infinite:
                return u.Sign > 0 || !even ? Lv.Inf(u.Sign) : Lv.Undefined("an even root of a negative number is not real");
            default:
                return Lv.Unknown("A bounded radicand has no registered rule.");
        }
    }

    private Lv AbsLv(Lv u, ExpressionNode argument)
    {
        switch (u.Kind)
        {
            case LimitKind.Finite when u.IsNonzeroFinite:
                return SignOf(u.Value!) is { } s && s != 0 ? Lv.Finite(SimplifyKeeping(s > 0 ? u.Value! : Neg(u.Value!), [])) : Lv.Unknown("The sign of the limit could not be established.");
            case LimitKind.Finite: return Lv.Finite(Int(0), 1);
            case LimitKind.Infinite: return Lv.Inf(1);
            case LimitKind.Bounded: return Lv.Bounded();
            default: return u;
        }
    }

    private Lv ExpLv(Lv u) => u.Kind switch
    {
        LimitKind.Finite => Lv.Finite(SimplifyKeeping(Fn("exp", u.Value!), [])),
        LimitKind.Infinite => u.Sign > 0 ? Lv.Inf(1) : Lv.Finite(Int(0), 1),
        LimitKind.Bounded => Lv.Unknown("The exponential of a bounded quantity has no registered rule."),
        _ => u
    };

    private Lv LnLv(Lv u, ExpressionNode argument)
    {
        switch (u.Kind)
        {
            case LimitKind.Finite when u.IsNonzeroFinite:
                switch (SignOf(u.Value!))
                {
                    case 1: return Lv.Finite(SimplifyKeeping(Fn("ln", u.Value!), []));
                    case -1: return Lv.Undefined("the logarithm of a negative number is not real");
                    default: return Lv.Unknown("The sign of the argument limit could not be established.");
                }
            case LimitKind.Finite:
                switch (ResolveSign(u with { Node = argument }))
                {
                    case 1: Step("limit-infinite-divergence", "The logarithm of a positive quantity tending to zero tends to minus infinity.", Fn("ln", argument), null); return Lv.Inf(-1);
                    case -1: return Lv.Undefined("the argument is negative near the point");
                    default: return Lv.Unknown("The sign of the argument tending to zero could not be established.");
                }
            case LimitKind.Infinite: return u.Sign > 0 ? Lv.Inf(1) : Lv.Undefined("the logarithm of a negative number is not real");
            default: return Lv.Unknown("A bounded argument has no registered rule.");
        }
    }

    private Lv SinCosLv(string name, Lv u, ExpressionNode argument, FunctionExpression function)
    {
        switch (u.Kind)
        {
            case LimitKind.Finite:
                {
                    var value = SimplifyKeeping(Fn(name, u.Value!), []);
                    if (!IsZero(value)) return Lv.Finite(value);
                    var inner = ResolveSign(u with { Node = argument });
                    var derivativeSign = name == "sin" ? SignOf(Fn("cos", u.Value!)) : SignOf(Neg(Fn("sin", u.Value!)));
                    if (!IsZero(u.Value!) && inner == 0) return Lv.Finite(Int(0), 0);
                    if (IsZero(u.Value!) && name == "sin") return Lv.Finite(Int(0), inner);
                    return Lv.Finite(Int(0), inner != 0 && derivativeSign is { } d && d != 0 ? inner * d : 0);
                }
            case LimitKind.Infinite: return Lv.Bounded(true);
            case LimitKind.Bounded: return Lv.Bounded();
            default: return u;
        }
    }

    private Lv ReciprocalTrigLv(string name, ExpressionNode argument, int depth)
    {
        var rewritten = name switch
        {
            "tan" => Div(Fn("sin", argument), Fn("cos", argument)),
            "cot" => Div(Fn("cos", argument), Fn("sin", argument)),
            "sec" => Div(Int(1), Fn("cos", argument)),
            _ => Div(Int(1), Fn("sin", argument))
        };
        return Lim(rewritten, depth + 1);
    }

    private Lv AtanLv(Lv u, FunctionExpression function) => u.Kind switch
    {
        LimitKind.Finite => Lv.Finite(SimplifyKeeping(Fn("atan", u.Value!), []), IsZero(u.Value!) ? u.Sign : 0),
        LimitKind.Infinite => Lv.Finite(Mul(Int(u.Sign), Div(Pi, Int(2)))),
        LimitKind.Bounded => Lv.Bounded(),
        _ => u
    };

    private Lv TanhLv(Lv u, FunctionExpression function) => u.Kind switch
    {
        LimitKind.Finite => Lv.Finite(SimplifyKeeping(Fn("tanh", u.Value!), []), IsZero(u.Value!) ? u.Sign : 0),
        LimitKind.Infinite => Lv.Finite(Int(u.Sign)),
        LimitKind.Bounded => Lv.Bounded(),
        _ => u
    };

    private Lv OddGrowthLv(string name, Lv u, FunctionExpression function) => u.Kind switch
    {
        LimitKind.Finite => Lv.Finite(SimplifyKeeping(Fn(name, u.Value!), []), IsZero(u.Value!) ? u.Sign : 0),
        LimitKind.Infinite => Lv.Inf(u.Sign),
        _ => Lv.Unknown("A bounded argument has no registered rule.")
    };

    private Lv CoshLv(Lv u, FunctionExpression function) => u.Kind switch
    {
        LimitKind.Finite => Lv.Finite(SimplifyKeeping(Fn("cosh", u.Value!), [])),
        LimitKind.Infinite => Lv.Inf(1),
        _ => Lv.Unknown("A bounded argument has no registered rule.")
    };

    private Lv AcoshLv(Lv u, ExpressionNode argument, FunctionExpression function)
    {
        if (u.Kind == LimitKind.Infinite) return u.Sign > 0 ? Lv.Inf(1) : Lv.Undefined("acosh is undefined below one");
        if (u.Kind != LimitKind.Finite) return Lv.Unknown("A bounded argument has no registered rule.");
        var comparison = SignOf(Sub(u.Value!, Int(1)));
        if (comparison is null) return Lv.Unknown("The argument limit could not be compared with one.");
        if (comparison > 0) return Lv.Finite(SimplifyKeeping(Fn("acosh", u.Value!), []));
        if (comparison < 0) return Lv.Undefined("acosh is undefined below one");
        var approach = ResolveSign(new Lv(LimitKind.Finite, Int(0), 0, false, null, Sub(argument, Int(1))));
        return approach switch { 1 => Lv.Finite(Int(0), 1), -1 => Lv.Undefined("the argument is below one near the point"), _ => Lv.Unknown("The side of one from which the argument approaches could not be established.") };
    }

    private Lv AsinAcosLv(string name, Lv u, ExpressionNode argument, FunctionExpression function)
    {
        if (u.Kind != LimitKind.Finite) return u.Kind == LimitKind.Infinite ? Lv.Undefined("the argument leaves the domain of " + name) : Lv.Unknown("A bounded argument has no registered rule.");
        var magnitude = SignOf(Sub(Int(1), Mul(u.Value!, u.Value!)));
        if (magnitude is null) return Lv.Unknown("The argument limit could not be compared with the domain.");
        if (magnitude > 0) return Lv.Finite(SimplifyKeeping(Fn(name, u.Value!), []), IsZero(u.Value!) && name == "asin" ? u.Sign : 0);
        if (magnitude < 0) return Lv.Undefined("the argument is outside [-1, 1]");
        var edge = SignOf(u.Value!) ?? 0;
        var inside = ResolveSign(new Lv(LimitKind.Finite, Int(0), 0, false, null, edge > 0 ? Sub(Int(1), argument) : Add(argument, Int(1))));
        return inside switch
        {
            1 => Lv.Finite(SimplifyKeeping(Fn(name, u.Value!), [])),
            -1 => Lv.Undefined("the argument leaves [-1, 1] near the point"),
            _ => Lv.Unknown("The side of the domain edge from which the argument approaches could not be established.")
        };
    }

    private Lv AtanhLv(Lv u, ExpressionNode argument, FunctionExpression function)
    {
        if (u.Kind != LimitKind.Finite) return u.Kind == LimitKind.Infinite ? Lv.Undefined("the argument leaves the domain of atanh") : Lv.Unknown("A bounded argument has no registered rule.");
        var magnitude = SignOf(Sub(Int(1), Mul(u.Value!, u.Value!)));
        if (magnitude is null) return Lv.Unknown("The argument limit could not be compared with the domain.");
        if (magnitude > 0) return Lv.Finite(SimplifyKeeping(Fn("atanh", u.Value!), []), IsZero(u.Value!) ? u.Sign : 0);
        if (magnitude < 0) return Lv.Undefined("the argument is outside (-1, 1)");
        var edge = SignOf(u.Value!) ?? 0;
        var inside = ResolveSign(new Lv(LimitKind.Finite, Int(0), 0, false, null, edge > 0 ? Sub(Int(1), argument) : Add(argument, Int(1))));
        if (inside == 1) { Step("limit-infinite-divergence", "atanh diverges at the edge of its domain.", Fn("atanh", argument), null); return Lv.Inf(edge); }
        return inside == -1 ? Lv.Undefined("the argument leaves (-1, 1) near the point") : Lv.Unknown("The side of the domain edge could not be established.");
    }

    // ---------------------------------------------------------------- piecewise

    private Lv PiecewiseLv(PiecewiseExpression piecewise, int depth)
    {
        var remaining = IntervalSet.All;
        foreach (var branch in piecewise.Branches)
        {
            var conditionSet = DoubleFunction.ConditionSet(branch.Condition, _variable);
            if (conditionSet is null) return Lv.Unknown("A piecewise condition could not be turned into intervals.");
            var live = conditionSet.Intersect(remaining);
            if (Covers(live) is { } covered)
            {
                if (!covered) { remaining = remaining.Difference(conditionSet); continue; }
                Step("limit-piecewise-branch", "Near the point the branch with condition " + branch.Condition.CanonicalForm + " applies.", piecewise, branch.Value);
                return Lim(branch.Value, depth + 1);
            }
            return Lv.Unknown("The approach point could not be compared with a piecewise boundary.");
        }
        if (piecewise.Otherwise is { } otherwise && Covers(remaining) is true)
        {
            Step("limit-piecewise-branch", "Near the point the otherwise branch applies.", piecewise, otherwise);
            return Lim(otherwise, depth + 1);
        }
        if (piecewise.Otherwise is null && Covers(remaining) is null) return Lv.Unknown("The approach point could not be compared with a piecewise boundary.");
        return Lv.Undefined("no piecewise branch covers the points near the approach point");
    }

    /// <summary>Whether a set contains every point just beside the approach point on the working side. Null when the point cannot be placed against the set's rational endpoints.</summary>
    private bool? Covers(IntervalSet set)
    {
        foreach (var interval in set.Intervals)
        {
            if (_atInfinity)
            {
                if (_request.InfinitySign > 0 && interval.Upper is null) return true;
                if (_request.InfinitySign < 0 && interval.Lower is null) return true;
                continue;
            }
            if (!TryRational(_point!, out var a)) return null;
            if (_side > 0)
            {
                var lowerOk = interval.Lower is null || interval.Lower.Value <= a;
                var upperOk = interval.Upper is null || interval.Upper.Value > a;
                if (lowerOk && upperOk) return true;
            }
            else
            {
                var lowerOk = interval.Lower is null || interval.Lower.Value < a;
                var upperOk = interval.Upper is null || interval.Upper.Value >= a;
                if (lowerOk && upperOk) return true;
            }
        }
        return _atInfinity || TryRational(_point!, out _) ? false : null;
    }

    // ---------------------------------------------------------------- indeterminate forms

    /// <summary>1/node, written as a single exponential when the node is one so the quotient stays in a form L'Hopital can read.</summary>
    private static ExpressionNode ReciprocalOf(ExpressionNode node) => node switch
    {
        FunctionExpression { Name: "exp", Arguments.Length: 1 } exp => Fn("exp", Neg(exp.Arguments[0])),
        BinaryExpression { Operator: "^" } power when power.Left is NamedConstantExpression { Name: "e" } => Fn("exp", Neg(power.Right)),
        _ => Div(Int(1), node)
    };

    private Lv ResolveZeroTimesInfinity(ExpressionNode node, ExpressionNode left, ExpressionNode right, int depth)
    {
        var leftValue = Lim(left, depth + 1);
        var infinite = leftValue.Kind == LimitKind.Infinite ? left : right;
        var vanishing = ReferenceEquals(infinite, left) ? right : left;
        if (CommonPowerFactor(node, depth) is { } merged) return merged;
        foreach (var rewritten in new[] { Div(vanishing, Div(Int(1), infinite)), Div(infinite, ReciprocalOf(vanishing)) })
        {
            var stepMark = _steps.Count;
            var theoremMark = _theorems.Count;
            var lhopitalMark = _lhopital;
            var rationalizationMark = _rationalizations;
            Step("limit-product-to-quotient", "A product of a vanishing and a divergent factor is rewritten as a quotient.", node, rewritten);
            if (rewritten is not BinaryExpression ratio) { _steps.RemoveRange(stepMark, _steps.Count - stepMark); continue; }
            Lv outcome;
            try { outcome = ResolveRatio(rewritten, ratio.Left, ratio.Right, depth + 1); }
            catch (InvalidOperationException exception) when (exception.Message.StartsWith("limit-budget", StringComparison.Ordinal))
            {
                outcome = Lv.Unknown("The rewritten quotient exceeded the resource bounds.");
            }
            if (outcome.Kind is LimitKind.Finite or LimitKind.Infinite or LimitKind.Undefined) return outcome;
            _steps.RemoveRange(stepMark, _steps.Count - stepMark);
            _theorems.RemoveRange(theoremMark, _theorems.Count - theoremMark);
            _lhopital = lhopitalMark;
            _rationalizations = rationalizationMark;
        }
        return Lv.Unknown("The product of a vanishing and a divergent factor was not resolved.");
    }

    private Lv ResolveInfiniteDifference(ExpressionNode node, int depth)
    {
        Step("limit-simplification", "The difference of two divergent terms is rewritten before evaluating.", node, null);
        if (SafeRationalFunction(node) is { } rational) return rational;
        if (Rationalize(node, depth) is { } rationalized) return rationalized;
        if (SimplifiedForm(node, depth) is { } simplified) return simplified;
        if (CommonPowerFactor(node, depth) is { } factored) return factored;
        return Lv.Unknown("The difference of two divergent terms was not resolved.");
    }

    /// <summary>
    /// A sum of terms c * b1^e1 * b2^e2 * ... with rational exponents, where every base is nonzero near the point and every base raised to a
    /// non-integer power is positive there: b^p * b^q = b^(p+q) holds for such bases, so each base's smallest exponent across the terms is factored
    /// out and the sum becomes (product of b^min) * (sum of the remaining terms). This decides forms such as -8/9 (x^2)^(-5/3) x^2 + 2/3 (x^2)^(-2/3),
    /// whose two terms diverge with opposite signs but share the order (x^2)^(-2/3).
    /// </summary>
    private Lv? CommonPowerFactor(ExpressionNode node, int depth)
    {
        // The factored product is evaluated with the ordinary rules, which may come back here for one of its factors; a node already being
        // factored is not factored again.
        if (!_powerFactoring.Add(node.CanonicalForm)) return null;
        try { return CommonPowerFactorCore(node, depth); }
        finally { _powerFactoring.Remove(node.CanonicalForm); }
    }

    private readonly HashSet<string> _powerFactoring = new(StringComparer.Ordinal);

    private Lv? CommonPowerFactorCore(ExpressionNode node, int depth)
    {
        var signs = new Dictionary<string, int>(StringComparer.Ordinal);
        int SideSign(ExpressionNode b)
        {
            var key = b.CanonicalForm;
            if (signs.TryGetValue(key, out var known)) return known;
            var limit = Lim(b, depth + 1);
            var sign = limit.Kind switch
            {
                LimitKind.Finite when limit.IsNonzeroFinite => SignOf(limit.Value!) ?? 0,
                LimitKind.Finite => ResolveSign(limit with { Node = b }),
                LimitKind.Infinite => limit.Sign,
                _ => 0,
            };
            return signs[key] = sign;
        }
        static ExpressionNode Opposite(ExpressionNode b) => b is UnaryExpression { Operator: "-" } n ? n.Operand : Neg(b);

        var terms = new List<(List<ExpressionNode> Coefficient, List<(ExpressionNode Base, Rational Exponent)> Powers)>();
        // A single product is rewritten only when some factors were actually combined; otherwise the ordinary rules already saw it as it is.
        var merged = false;
        bool Term(ExpressionNode t, bool negative)
        {
            var coefficient = new List<ExpressionNode>();
            var powers = new List<(ExpressionNode, Rational)>();
            bool Factor(ExpressionNode f, Rational e)
            {
                switch (f)
                {
                    case BinaryExpression { Operator: "*" } m: return Factor(m.Left, e) && Factor(m.Right, e);
                    case BinaryExpression { Operator: "/" } d: return Factor(d.Left, e) && Factor(d.Right, -e);
                    case UnaryExpression { Operator: "-" } n when e.Denominator.IsOne:
                        if (!e.Numerator.IsEven) coefficient.Add(Int(-1));
                        return Factor(n.Operand, e);
                }
                if (IsConstantNode(f, _variable))
                {
                    if (!e.Denominator.IsOne || BigInteger.Abs(e.Numerator) > 16) return false;
                    coefficient.Add(e == Rational.One ? f : Pow(f, Rat(e)));
                    return true;
                }
                switch (f)
                {
                    // (b^p)^k and b^q: the exponents multiply when b > 0, which the grouping below requires of any base with a non-integer exponent.
                    case BinaryExpression { Operator: "^" } p when TryRational(p.Right, out var q) && (!q.Denominator.IsOne || p.Left is BinaryExpression { Operator: "^" } inner && TryRational(inner.Right, out var r) && !r.Denominator.IsOne):
                        merged = true;
                        return Factor(p.Left, e * q);
                    // root(n, u) is u^(1/n) where u > 0, and −(−u)^(1/n) where u < 0 and n is odd.
                    case FunctionExpression { Name: "root", Arguments.Length: 2 } root when TryRational(root.Arguments[0], out var index) && index.Denominator.IsOne && index.Numerator >= 2 && index.Numerator <= 64:
                        {
                            var sign = SideSign(root.Arguments[1]);
                            merged = true;
                            if (sign > 0) return Factor(root.Arguments[1], e / index);
                            if (sign < 0 && !index.Numerator.IsEven && e.Denominator.IsOne)
                            {
                                if (!e.Numerator.IsEven) coefficient.Add(Int(-1));
                                return Factor(Opposite(root.Arguments[1]), e / index);
                            }
                            return false;
                        }
                    case FunctionExpression { Name: "sqrt", Arguments.Length: 1 } sqrt:
                        merged = true;
                        return SideSign(sqrt.Arguments[0]) > 0 && Factor(sqrt.Arguments[0], e / new Rational(2, 1));
                }
                powers.Add((f, e));
                return true;
            }
            if (!Factor(t, Rational.One)) return false;
            if (negative) coefficient.Add(Int(-1));
            terms.Add((coefficient, powers));
            return true;
        }
        bool Sum(ExpressionNode n, bool negative) => n switch
        {
            BinaryExpression { Operator: "+" } a => Sum(a.Left, negative) && Sum(a.Right, negative),
            BinaryExpression { Operator: "-" } b => Sum(b.Left, negative) && Sum(b.Right, !negative),
            _ => Term(n, negative),
        };
        // |u| with u tending to 0 from a known sign is u or −u near the point, so it shares a base with u.
        var withoutAbs = DropSignedAbs(node, depth);
        if (withoutAbs is not null) merged = true;
        if (!Sum(withoutAbs ?? node, false) || terms.Count > 12) return null;

        // Group by base. A base that is negative near the point is written as −(its opposite), which needs an integer exponent; a base raised to a
        // non-integer power must be positive. Every base must be nonzero near the point.
        var bases = new Dictionary<string, ExpressionNode>(StringComparer.Ordinal);
        var grouped = new List<(ExpressionNode Coefficient, Dictionary<string, Rational> Powers)>();
        foreach (var (coefficient, powers) in terms)
        {
            var map = new Dictionary<string, Rational>(StringComparer.Ordinal);
            foreach (var (b0, e) in powers)
            {
                var b = b0;
                var sign = SideSign(b);
                if (sign == 0) return null;
                if (sign < 0)
                {
                    if (!e.Denominator.IsOne) return null;
                    if (!e.Numerator.IsEven) coefficient.Add(Int(-1));
                    b = Opposite(b);
                }
                var key = b.CanonicalForm;
                bases[key] = b;
                if (map.TryGetValue(key, out var existing)) { merged = true; map[key] = existing + e; }
                else map[key] = e;
            }
            grouped.Add((coefficient.Count == 0 ? Int(1) : coefficient.Aggregate(Mul), map));
        }
        var minimum = new Dictionary<string, Rational>(StringComparer.Ordinal);
        foreach (var key in bases.Keys) minimum[key] = grouped.Select(t => t.Powers.TryGetValue(key, out var pe) ? pe : Rational.Zero).Min()!;
        var terms2 = grouped;

        // Nothing to factor: a sum would be rewritten as itself.
        if (terms2.Count > 1 && minimum.Values.All(m => m == Rational.Zero)) return null;
        if (terms2.Count == 1 && !merged) return null;

        ExpressionNode PowerOf(ExpressionNode b, Rational e) => e == Rational.One ? b : Pow(b, Rat(e));
        ExpressionNode Product(IEnumerable<ExpressionNode> factors) => factors.DefaultIfEmpty(Int(1)).Aggregate(Mul);
        var outside = Product(minimum.Where(m => m.Value != Rational.Zero).Select(m => PowerOf(bases[m.Key], m.Value)));
        var inside = terms2.Select(t => Mul(t.Coefficient, Product(bases.Keys
            .Select(k => (k, e: (t.Powers.TryGetValue(k, out var pe) ? pe : Rational.Zero) - minimum[k]))
            .Where(x => x.e != Rational.Zero).Select(x => PowerOf(bases[x.k], x.e))))).Aggregate(Add);
        var remainder = SimplifyKeeping(inside, []);
        var rewritten = new BinaryExpression("*", outside, remainder);
        var stepMark = _steps.Count;
        Step("limit-simplification", "Factoring out the common power of each base leaves a single leading order.", node, rewritten);
        Lv result;
        try { result = MulLv(rewritten, Lim(outside, depth + 1), Lim(remainder, depth + 1), outside, remainder, depth); }
        catch (InvalidOperationException exception) when (exception.Message.StartsWith("limit-budget", StringComparison.Ordinal)) { result = Lv.Unknown("budget"); }
        if (result.Kind is LimitKind.Finite or LimitKind.Infinite) return result;
        _steps.RemoveRange(stepMark, _steps.Count - stepMark);
        return null;
    }

    /// <summary>Near the point |u| equals u or -u wherever u tends to zero with a known sign, so those absolute values are dropped before reducing a quotient.</summary>
    private ExpressionNode? DropSignedAbs(ExpressionNode node, int depth)
    {
        var changed = false;
        ExpressionNode Visit(ExpressionNode n)
        {
            switch (n)
            {
                case FunctionExpression { Name: "abs", Arguments.Length: 1 } abs:
                    {
                        var inner = Lim(abs.Arguments[0], depth + 1);
                        if (inner.Kind == LimitKind.Finite && inner.IsZero && ResolveSign(inner with { Node = abs.Arguments[0] }) is var s && s != 0)
                        {
                            changed = true;
                            return s > 0 ? abs.Arguments[0] : Neg(abs.Arguments[0]);
                        }
                        return n;
                    }
                case UnaryExpression u: { var o = Visit(u.Operand); return ReferenceEquals(o, u.Operand) ? n : new UnaryExpression(u.Operator, o); }
                case BinaryExpression b: { var l = Visit(b.Left); var r = Visit(b.Right); return ReferenceEquals(l, b.Left) && ReferenceEquals(r, b.Right) ? n : new BinaryExpression(b.Operator, l, r); }
                default: return n;
            }
        }
        var rewritten = Visit(node);
        if (!changed) return null;
        Step("limit-simplification", "Near the point the absolute value of a quantity tending to zero with a known sign is replaced by that quantity or its negative.", node, rewritten);
        return rewritten;
    }

    private Lv ResolveRatio(ExpressionNode node, ExpressionNode num, ExpressionNode den, int depth)
    {
        if (DropSignedAbs(node, depth) is { } dropped) return Lim(dropped, depth + 1);
        if (SafeRationalFunction(node) is { } rational) return rational;
        if (Cancelled(node, depth) is { } cancelled) return cancelled;
        if (RootOverVanishing(node, num, den, depth) is { } absorbed) return absorbed;
        if (_atInfinity && DividedByDominantPower(node, num, den, depth) is { } scaled) return scaled;
        if (_atInfinity && _request.InfinitySign > 0 && PolynomialOverExponential(node, num, den)) return Lv.Finite(Int(0), 1);
        if (Rationalize(node, depth) is { } rationalized) return rationalized;
        return LHopital(node, num, den, depth);
    }

    /// <summary>
    /// root(n, u)^k / w with w tending to 0 from a known sign s: since w is not 0 near the point, root(n, u)^k / w = root(n, u^k / w^n) for an odd n
    /// (the real odd root is multiplicative and odd) and s * root(n, u^k / w^n) for an even n (|w| = s w is the n-th root of w^n). The rewrite is
    /// exact on the side the limit runs through, and turns 0/0 forms such as root(3, x^2)/x into the limit of a single root.
    /// </summary>
    private Lv? RootOverVanishing(ExpressionNode node, ExpressionNode num, ExpressionNode den, int depth)
    {
        if (_atInfinity) return null;
        var top = num is BinaryExpression { Operator: "-" } minus && IsZero(minus.Right) ? minus.Left : num;
        var k = 1;
        if (top is BinaryExpression { Operator: "^" } power && TryRational(power.Right, out var exponent) && exponent.Denominator.IsOne && exponent > Rational.Zero && exponent.Numerator <= 16)
        {
            k = (int)exponent.Numerator;
            top = power.Left;
        }
        if (top is not FunctionExpression { Name: "root", Arguments.Length: 2 } root || !TryRational(root.Arguments[0], out var index)
            || !index.Denominator.IsOne || index.Numerator < 2 || index.Numerator > 16 || ContainsRoot(den)) return null;
        var n = (int)index.Numerator;
        var sign = ZeroSign(den);
        if (sign == 0) return null;
        var radicand = k == 1 ? root.Arguments[1] : Pow(root.Arguments[1], k);
        ExpressionNode rewritten = Fn("root", root.Arguments[0], SimplifyKeeping(Div(radicand, Pow(den, n)), []));
        if (n % 2 == 0 && sign < 0) rewritten = Neg(rewritten);
        var stepMark = _steps.Count;
        Step("limit-simplification", "Moving the vanishing denominator inside the root as its " + n + "th power gives a single root.", node, rewritten);
        Lv inner;
        try { inner = Lim(rewritten, depth + 1); }
        catch (InvalidOperationException exception) when (exception.Message.StartsWith("limit-budget", StringComparison.Ordinal)) { inner = Lv.Unknown("budget"); }
        if (inner.Kind is LimitKind.Finite or LimitKind.Infinite) return inner;
        _steps.RemoveRange(stepMark, _steps.Count - stepMark);
        return null;
    }

    private static bool ContainsRoot(ExpressionNode node) => node switch
    {
        FunctionExpression { Name: "root" or "sqrt" } => true,
        FunctionExpression function => function.Arguments.Any(ContainsRoot),
        BinaryExpression binary => ContainsRoot(binary.Left) || ContainsRoot(binary.Right),
        UnaryExpression unary => ContainsRoot(unary.Operand),
        _ => false,
    };

    /// <summary>
    /// At infinity a quotient of algebraic expressions is rewritten by dividing numerator and denominator by the same power of the variable,
    /// moving that power inside each square root as its square. The rewrite is exact for the sign of the variable the limit runs through.
    /// </summary>
    private Lv? DividedByDominantPower(ExpressionNode node, ExpressionNode num, ExpressionNode den, int depth)
    {
        for (var k = 1; k <= 3; k++)
        {
            var scaledNum = DivideTermsByPower(num, k);
            var scaledDen = DivideTermsByPower(den, k);
            if (scaledNum is null || scaledDen is null) return null;
            var rewritten = Div(scaledNum, scaledDen);
            var stepMark = _steps.Count;
            Step("limit-simplification", "Dividing numerator and denominator by " + _variable + "^" + k + " exposes the dominant terms.", node, rewritten);
            Lv inner;
            try { inner = Lim(SimplifyKeeping(rewritten, []), depth + 1); }
            catch (InvalidOperationException exception) when (exception.Message.StartsWith("limit-budget", StringComparison.Ordinal))
            {
                inner = Lv.Unknown("budget");
            }
            if (inner.Kind is LimitKind.Finite or LimitKind.Infinite) return inner;
            _steps.RemoveRange(stepMark, _steps.Count - stepMark);
        }
        return null;
    }

    private ExpressionNode? DivideTermsByPower(ExpressionNode expression, int k)
    {
        var power = Pow(Sym(_variable), k);
        switch (expression)
        {
            case BinaryExpression { Operator: "+" or "-" } sum:
                {
                    var l = DivideTermsByPower(sum.Left, k);
                    var r = DivideTermsByPower(sum.Right, k);
                    return l is null || r is null ? null : new BinaryExpression(sum.Operator, l, r);
                }
            case UnaryExpression { Operator: "-" } negation:
                return DivideTermsByPower(negation.Operand, k) is { } inner ? Neg(inner) : null;
            case FunctionExpression { Name: "sqrt", Arguments.Length: 1 } root:
                {
                    var magnitude = Fn("sqrt", Div(root.Arguments[0], Pow(Sym(_variable), 2 * k)));
                    return _request.InfinitySign < 0 && k % 2 == 1 ? Neg(magnitude) : magnitude;
                }
            default:
                return Div(expression, power);
        }
    }

    private static bool IsSingleVariablePolynomial(SparsePolynomial polynomial, string variable)
        => polynomial.Terms.Keys.All(m => m.Exponents.Keys.All(k => k == variable));

    /// <summary>Rational functions are decided by cancelling common factors of (x - a) at a finite point, or by comparing degrees at infinity.</summary>
    private Lv? SafeRationalFunction(ExpressionNode node)
    {
        if (!SolverSupport.TryRationalFunction(node, out var numerator, out var denominator)) return null;
        if (!IsSingleVariablePolynomial(numerator, _variable) || !IsSingleVariablePolynomial(denominator, _variable) || denominator.IsZero) return null;
        if (numerator.IsZero) return null;
        var dn = numerator.DegreeIn(_variable);
        var dd = denominator.DegreeIn(_variable);
        if (_atInfinity)
        {
            var leading = numerator.CoefficientOf(_variable, dn).LeadingCoefficient / denominator.CoefficientOf(_variable, dd).LeadingCoefficient;
            var power = dn - dd;
            var sign = leading > Rational.Zero ? 1 : -1;
            var oriented = _request.InfinitySign < 0 && Math.Abs(power) % 2 == 1 ? -sign : sign;
            if (power > 0) { Step("limit-dominant-term", "The leading terms dominate and the numerator degree exceeds the denominator degree.", node, null); return Lv.Inf(oriented); }
            if (power < 0) { Step("limit-dominant-term", "The leading terms dominate and the denominator degree exceeds the numerator degree.", node, Int(0)); return Lv.Finite(Int(0), oriented); }
            Step("limit-dominant-term", "Equal degrees: the limit is the ratio of the leading coefficients.", node, Rat(leading));
            return Lv.Finite(Rat(leading));
        }
        if (!TryRational(_point!, out var a)) return null;
        var linear = SparsePolynomial.FromTerm(new PolynomialMonomial(new Dictionary<string, int> { [_variable] = 1 }), Rational.One)
            .Add(SparsePolynomial.FromTerm(new PolynomialMonomial(), -a));
        var cancelledAny = false;
        for (var guard = 0; guard < 64; guard++)
        {
            if (!Vanishes(numerator, a) || !Vanishes(denominator, a)) break;
            var nq = numerator.DivideBy(linear, _variable);
            var dq = denominator.DivideBy(linear, _variable);
            if (!nq.Remainder.IsZero || !dq.Remainder.IsZero) return null;
            numerator = nq.Quotient;
            denominator = dq.Quotient;
            cancelledAny = true;
        }
        if (!cancelledAny) return null;
        var reduced = Div(numerator.ToExpression(), denominator.ToExpression());
        Step("limit-rational-reduction", "The common factor (" + _variable + " - " + a + ") cancels away from the point itself, which does not change the limit.", node, reduced);
        return Lim(reduced, 1);
    }

    private bool Vanishes(SparsePolynomial polynomial, Rational at)
    {
        var value = Rational.Zero;
        foreach (var (monomial, coefficient) in polynomial.Terms)
        {
            var power = monomial.Exponents.TryGetValue(_variable, out var e) ? e : 0;
            value += coefficient * IntegerPower(at, power);
        }
        return value == Rational.Zero;
    }

    /// <summary>The shared simplifier may cancel a factor that is also undefined at the point. The cancelled form is used only when the original is defined on the working side.</summary>
    private Lv? Cancelled(ExpressionNode node, int depth)
    {
        if (_atInfinity) return null;
        return SimplifiedForm(node, depth);
    }

    private Lv? SimplifiedForm(ExpressionNode node, int depth)
    {
        SymbolicResult result;
        try { result = SymbolicEngine.Simplify(node, new SymbolicContext(AssumptionContext.Empty)); }
        catch (Exception exception) when (exception is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException) { return null; }
        if (result.Expression is null || result.Status is SymbolicResultStatus.Failed or SymbolicResultStatus.Incomplete) return null;
        if (result.Expression.Equals(node) || result.Expression.CanonicalForm == node.CanonicalForm) return null;
        if (NodeCount(result.Expression) >= NodeCount(node) * 2) return null;
        if (!DomainSafe(node, result)) { Step("limit-simplification", "A simplification was rejected because it would change the domain near the approach point.", node, result.Expression); return null; }
        Step("limit-simplification", "The expression was simplified to an equivalent form on the neighbourhood of the point.", node, result.Expression);
        var inner = Lim(result.Expression, depth + 1);
        return inner.Kind is LimitKind.Finite or LimitKind.Infinite or LimitKind.Undefined or LimitKind.Bounded ? inner : null;
    }

    private bool DomainSafe(ExpressionNode original, SymbolicResult result)
    {
        foreach (var condition in result.ValidityConditions)
            if (HoldsNear(new DomainCondition(condition, DomainRelation.Holds, "Reported by the simplifier."), 1) != PrerequisiteStatus.Verified) return false;
        foreach (var requirement in OriginalRequirements(original))
            if (HoldsNear(requirement, 1) != PrerequisiteStatus.Verified) return false;
        return true;
    }

    private static IEnumerable<DomainCondition> OriginalRequirements(ExpressionNode expression)
    {
        foreach (var node in expression.TraversePreOrder())
        {
            switch (node)
            {
                case BinaryExpression { Operator: "/" } division when !IsConstantNodeStatic(division.Right):
                    yield return new(division.Right, DomainRelation.NonZero, "denominator");
                    break;
                case FunctionExpression { Name: "sqrt", Arguments.Length: 1 } root:
                    yield return new(root.Arguments[0], DomainRelation.NonNegative, "square root");
                    break;
                case FunctionExpression { Name: "root", Arguments: [var index, var radicand] } when TryRational(index, out var n) && n.Denominator.IsOne && n.Numerator.IsEven:
                    yield return new(radicand, DomainRelation.NonNegative, "even root");
                    break;
                // The real convention of the numerical evaluator: a non-integer power of a negative number is outside the real domain (the real odd
                // root is root(n, x), not x^(1/n)).
                case BinaryExpression { Operator: "^", Right: var exponent } power when TryRational(exponent, out var q) && !q.Denominator.IsOne && !IsConstantNodeStatic(power.Left):
                    yield return new(power.Left, DomainRelation.NonNegative, "non-integer power");
                    break;
                case FunctionExpression { Name: "ln" or "log", Arguments.Length: 1 } logarithm:
                    yield return new(logarithm.Arguments[0], DomainRelation.Positive, "logarithm");
                    break;
            }
        }
    }

    private static bool IsConstantNodeStatic(ExpressionNode node) => !node.TraversePreOrder().Any(static n => n is SymbolExpression s && !SolverRequest.IsConstantName(s.Name));

    /// <summary>Whether a condition holds on the whole punctured one-sided neighbourhood, decided from the limit and the sign the subject approaches with.</summary>
    internal PrerequisiteStatus HoldsNear(DomainCondition condition, int depth)
    {
        var (subject, relation) = Normalise(condition);
        if (subject is null) return PrerequisiteStatus.Unknown;
        Lv value;
        try { value = Lim(subject, depth + 1); }
        catch (InvalidOperationException exception) when (exception.Message.StartsWith("limit-budget", StringComparison.Ordinal)) { return PrerequisiteStatus.Unknown; }
        switch (value.Kind)
        {
            case LimitKind.Infinite:
                return relation switch
                {
                    DomainRelation.NonZero => PrerequisiteStatus.Verified,
                    _ => value.Sign > 0 ? PrerequisiteStatus.Verified : PrerequisiteStatus.Disproven
                };
            case LimitKind.Finite when value.IsNonzeroFinite:
                {
                    var sign = SignOf(value.Value!);
                    if (sign is null) return PrerequisiteStatus.Unknown;
                    return relation == DomainRelation.NonZero || sign > 0 ? PrerequisiteStatus.Verified : PrerequisiteStatus.Disproven;
                }
            case LimitKind.Finite:
                {
                    var sign = ResolveSign(value with { Node = subject });
                    if (sign == 0) return PrerequisiteStatus.Unknown;
                    return relation == DomainRelation.NonZero || sign > 0 ? PrerequisiteStatus.Verified : PrerequisiteStatus.Disproven;
                }
            default:
                return PrerequisiteStatus.Unknown;
        }
    }

    private static (ExpressionNode? Subject, DomainRelation Relation) Normalise(DomainCondition condition)
    {
        if (condition.Relation != DomainRelation.Holds) return (condition.Subject, condition.Relation);
        if (condition.Subject is BinaryExpression comparison)
        {
            return comparison.Operator switch
            {
                ">" => (Sub(comparison.Left, comparison.Right), DomainRelation.Positive),
                ">=" => (Sub(comparison.Left, comparison.Right), DomainRelation.NonNegative),
                "<" => (Sub(comparison.Right, comparison.Left), DomainRelation.Positive),
                "<=" => (Sub(comparison.Right, comparison.Left), DomainRelation.NonNegative),
                "!=" => (Sub(comparison.Left, comparison.Right), DomainRelation.NonZero),
                _ => (null, DomainRelation.Holds)
            };
        }
        return (null, DomainRelation.Holds);
    }

    /// <summary>Multiplies by a conjugate to remove a square root from a difference. The conjugate must be nonzero near the point.</summary>
    private Lv? Rationalize(ExpressionNode node, int depth)
    {
        if (_rationalizations >= _options.MaxRationalizations) return null;
        ExpressionNode? transformed = null;
        ExpressionNode? conjugate = null;
        var original = node;
        if (node is BinaryExpression { Operator: "/" } quotient)
        {
            if (ConjugateOf(quotient.Left) is { } numeratorConjugate)
            {
                conjugate = numeratorConjugate.Conjugate;
                transformed = Div(numeratorConjugate.Product, Mul(quotient.Right, numeratorConjugate.Conjugate));
            }
            else if (ConjugateOf(quotient.Right) is { } denominatorConjugate)
            {
                conjugate = denominatorConjugate.Conjugate;
                transformed = Div(Mul(quotient.Left, denominatorConjugate.Conjugate), denominatorConjugate.Product);
            }
        }
        else if (ConjugateOf(node) is { } whole)
        {
            conjugate = whole.Conjugate;
            transformed = Div(whole.Product, whole.Conjugate);
        }
        if (transformed is null || conjugate is null) return null;
        var status = HoldsNear(new DomainCondition(conjugate, DomainRelation.NonZero, "conjugate"), 1);
        if (status != PrerequisiteStatus.Verified) return null;
        _rationalizations++;
        Step("limit-rationalization", "Multiplying numerator and denominator by the conjugate removes the square root. The conjugate is nonzero near the point.", original, transformed);
        var simplified = SimplifyKeeping(transformed, []);
        var inner = Lim(simplified, depth + 1);
        return inner.Kind is LimitKind.Finite or LimitKind.Infinite or LimitKind.Undefined ? inner : null;
    }

    private static (ExpressionNode Product, ExpressionNode Conjugate)? ConjugateOf(ExpressionNode expression)
    {
        if (expression is not BinaryExpression { Operator: "+" or "-" } sum) return null;
        var leftRoot = SquareRootArgument(sum.Left);
        var rightRoot = SquareRootArgument(sum.Right);
        if (leftRoot is null && rightRoot is null) return null;
        var conjugate = new BinaryExpression(sum.Operator == "+" ? "-" : "+", sum.Left, sum.Right);
        var squares = Sub(Square(sum.Left, leftRoot), Square(sum.Right, rightRoot));
        if (sum.Operator == "-") return (Simplify(squares), new BinaryExpression("+", sum.Left, sum.Right));
        return (Simplify(squares), conjugate);
    }

    private static ExpressionNode Simplify(ExpressionNode node) => SimplifyKeeping(node, []);

    private static ExpressionNode? SquareRootArgument(ExpressionNode node)
        => node is FunctionExpression { Name: "sqrt", Arguments.Length: 1 } root ? root.Arguments[0] : null;

    private static ExpressionNode Square(ExpressionNode node, ExpressionNode? rootArgument) => rootArgument ?? Pow(node, 2);

    // ---------------------------------------------------------------- L'Hopital

    /// <summary>
    /// A polynomial over exp(c x) with c positive tends to zero as x grows. Differentiating the numerator until it is constant is the same
    /// repeated application of L'Hopital's rule, done here in one pass so the nesting does not consume the depth budget.
    /// </summary>
    private bool PolynomialOverExponential(ExpressionNode node, ExpressionNode num, ExpressionNode den)
    {
        var exponent = den switch
        {
            FunctionExpression { Name: "exp", Arguments.Length: 1 } exp => exp.Arguments[0],
            BinaryExpression { Operator: "^" } power when power.Left is NamedConstantExpression { Name: "e" } => power.Right,
            _ => null
        };
        if (exponent is null || IsConstantNode(exponent, _variable)) return false;
        var slope = _differentiator.Differentiate(exponent, _variable);
        if (!slope.IsExact || slope.Expression is not { } slopeNode || !IsConstantNode(slopeNode, _variable) || !TryRational(SimplifyKeeping(slopeNode, []), out var rate) || rate <= Rational.Zero) return false;
        var current = num;
        for (var i = 0; i < 12; i++)
        {
            if (IsConstantNode(current, _variable))
            {
                Step("limit-lhopital", "A polynomial over an exponential with a positive rate tends to zero: repeated L'Hopital steps reduce the numerator to a constant while the denominator stays divergent.", node, Int(0));
                return true;
            }
            var next = _differentiator.Differentiate(current, _variable);
            if (!next.IsExact || next.Expression is null) return false;
            current = SimplifyKeeping(next.Expression, []);
        }
        return false;
    }

    private Lv LHopital(ExpressionNode node, ExpressionNode num, ExpressionNode den, int depth)
    {
        if (_lhopital >= _options.MaxLHopitalApplications) return Lv.Unknown("The limit of the derivative quotient needed more than " + _options.MaxLHopitalApplications + " applications of L'Hopital's rule.");
        var numeratorDerivative = _differentiator.Differentiate(num, _variable);
        var denominatorDerivative = _differentiator.Differentiate(den, _variable);
        var prerequisites = new List<TheoremPrerequisite>();
        if (!numeratorDerivative.IsExact || !denominatorDerivative.IsExact)
            return Lv.Unknown("L'Hopital's rule needs exact derivatives of the numerator and denominator.");
        var differentiable = PrerequisiteStatus.Verified;
        var evidence = "The derivative rules apply with every validity condition holding near the point.";
        foreach (var condition in numeratorDerivative.Conditions.Concat(denominatorDerivative.Conditions))
        {
            var status = HoldsNear(condition, depth + 1);
            if (status == PrerequisiteStatus.Disproven) { differentiable = PrerequisiteStatus.Disproven; evidence = "A validity condition fails near the point."; break; }
            if (status == PrerequisiteStatus.Unknown) { differentiable = PrerequisiteStatus.Unknown; evidence = "A validity condition could not be established near the point."; }
        }
        prerequisites.Add(new("Numerator and denominator are differentiable near the point", differentiable, evidence));
        prerequisites.Add(new("The quotient has the form 0/0 or infinity/infinity", PrerequisiteStatus.Verified, "Established by the limits of numerator and denominator."));
        var denominatorLimit = Lim(denominatorDerivative.Expression!, depth + 1);
        var nonvanishing = denominatorLimit.Kind switch
        {
            LimitKind.Infinite => PrerequisiteStatus.Verified,
            LimitKind.Finite when denominatorLimit.IsNonzeroFinite => PrerequisiteStatus.Verified,
            LimitKind.Finite => ResolveSign(denominatorLimit with { Node = denominatorDerivative.Expression }) != 0 ? PrerequisiteStatus.Verified : PrerequisiteStatus.Unknown,
            _ => PrerequisiteStatus.Unknown
        };
        prerequisites.Add(new("The derivative of the denominator is nonzero near the point", nonvanishing, "Decided from the limit and approach sign of the denominator derivative."));
        var application = new TheoremApplication("L'Hopital's rule", [.. prerequisites]);
        if (!application.IsApplicable)
            return Lv.Unknown("L'Hopital's rule was not applied because a hypothesis is " + (application.Status == PrerequisiteStatus.Disproven ? "disproven" : "unknown") + ".");

        _lhopital++;
        var quotient = Div(numeratorDerivative.Expression!, denominatorDerivative.Expression!);
        Step("limit-lhopital", "L'Hopital's rule: the limit of f/g equals the limit of f'/g' when the latter exists in the extended reals.", node, quotient);
        var inner = Lim(SimplifyKeeping(quotient, []), depth + 1);
        if (inner.Kind is LimitKind.Finite or LimitKind.Infinite)
        {
            _theorems.Add(application with { Prerequisites = application.Prerequisites.Add(new("The limit of the derivative quotient exists in the extended reals", PrerequisiteStatus.Verified, "Evaluated by the same limit engine.")) });
            return inner.Kind == LimitKind.Finite ? Lv.Finite(inner.Value!, inner.Sign) : inner;
        }
        if (inner.Kind == LimitKind.Undefined) return Lv.Unknown("The derivative quotient is undefined near the point, so L'Hopital's rule does not conclude.");
        return Lv.Unknown("The derivative quotient has no determined limit, which does not prove the original limit fails to exist.");
    }
}

/// <summary>The function value at a point, kept apart from the limit so a removable hole is reported as a hole.</summary>
internal static class LimitFunctionValue
{
    internal static FunctionValue? At(LimitRequest request)
    {
        if (request.Point is null) return null;
        var expression = request.Expression;
        if (expression.TraversePreOrder().Any(static n => n is PiecewiseExpression))
            return PiecewiseValue(request);
        foreach (var requirement in Requirements(expression))
        {
            var at = Substitute(requirement.Subject, request.Variable, request.Point);
            var sign = LimitSolver.SignOf(at);
            if (sign is null) return new(FunctionValueStatus.Unknown, null, "A domain condition could not be decided at the point.");
            var holds = requirement.Relation switch { DomainRelation.NonZero => sign != 0, DomainRelation.Positive => sign > 0, _ => sign >= 0 };
            if (!holds) return new(FunctionValueStatus.Undefined, null, requirement.Reason + " fails at the point");
        }
        var value = SimplifyKeeping(FoldExactRoots(Substitute(expression, request.Variable, request.Point)), []);
        return new(FunctionValueStatus.Defined, value, null);
    }

    /// <summary>Exact roots the simplifier leaves standing, folded bottom-up: root(n, r) of an exact integer that is a perfect power, and 0^q = 0 for q &gt; 0.</summary>
    private static ExpressionNode FoldExactRoots(ExpressionNode node)
    {
        if (!node.Children.IsDefaultOrEmpty) node = SymbolicTraversal.Rebuild(node, [.. node.Children.Select(FoldExactRoots)]);
        if (node is FunctionExpression { Name: "root", Arguments: [var index, var radicand] } root && TryRational(index, out var n) && n.Denominator.IsOne && n.Numerator >= 1
            && TryRational(radicand, out var r) && r.Denominator.IsOne)
            return NthRootCanonicalizationService.Canonicalize(root, null!) is { Expression: { } folded } result && result.Status == SymbolicResultStatus.Evaluated ? folded : node;
        if (node is BinaryExpression { Operator: "^" } power && TryRational(power.Left, out var b) && b == Rational.Zero && TryRational(power.Right, out var q) && q > Rational.Zero)
            return Int(0);
        return node;
    }

    private static FunctionValue PiecewiseValue(LimitRequest request)
    {
        if (request.Expression is not PiecewiseExpression piecewise || !TryRational(request.Point!, out var point))
            return new(FunctionValueStatus.Unknown, null, "A nested piecewise value is not evaluated at the point.");
        foreach (var branch in piecewise.Branches)
        {
            var set = DoubleFunction.ConditionSet(branch.Condition, request.Variable);
            if (set is null) return new(FunctionValueStatus.Unknown, null, "A piecewise condition could not be turned into intervals.");
            if (set.Contains(point)) return new(FunctionValueStatus.Defined, SimplifyKeeping(Substitute(branch.Value, request.Variable, request.Point!), []), null);
        }
        if (piecewise.Otherwise is null) return new(FunctionValueStatus.Undefined, null, "No piecewise branch applies at the point.");
        return new(FunctionValueStatus.Defined, SimplifyKeeping(Substitute(piecewise.Otherwise, request.Variable, request.Point!), []), null);
    }

    internal static IEnumerable<DomainCondition> Requirements(ExpressionNode expression)
    {
        foreach (var node in expression.TraversePreOrder())
        {
            switch (node)
            {
                case BinaryExpression { Operator: "/" } division: yield return new(division.Right, DomainRelation.NonZero, "a denominator is zero"); break;
                case BinaryExpression { Operator: "^", Right: var exponent } power when TryRational(exponent, out var q) && q < Rational.Zero:
                    yield return new(power.Left, DomainRelation.NonZero, "a negative power of zero"); break;
                case FunctionExpression { Name: "sqrt", Arguments.Length: 1 } root: yield return new(root.Arguments[0], DomainRelation.NonNegative, "a square root of a negative number"); break;
                case FunctionExpression { Name: "root", Arguments: [var index, var radicand] } when TryRational(index, out var n) && n.Denominator.IsOne && n.Numerator.IsEven:
                    yield return new(radicand, DomainRelation.NonNegative, "an even root of a negative number"); break;
                case BinaryExpression { Operator: "^", Right: var exponent } power when TryRational(exponent, out var q) && !q.Denominator.IsOne:
                    yield return new(power.Left, DomainRelation.NonNegative, "a non-integer power of a negative number is not real"); break;
                case FunctionExpression { Name: "ln" or "log", Arguments.Length: 1 } log: yield return new(log.Arguments[0], DomainRelation.Positive, "a logarithm of a non-positive number"); break;
                case FunctionExpression { Name: "tan", Arguments.Length: 1 } tan: yield return new(Fn("cos", tan.Arguments[0]), DomainRelation.NonZero, "tan has a pole"); break;
                case FunctionExpression { Name: "sec", Arguments.Length: 1 } sec: yield return new(Fn("cos", sec.Arguments[0]), DomainRelation.NonZero, "sec has a pole"); break;
                case FunctionExpression { Name: "cot" or "csc", Arguments.Length: 1 } cot: yield return new(Fn("sin", cot.Arguments[0]), DomainRelation.NonZero, "cot or csc has a pole"); break;
            }
        }
    }
}
