using System.Collections.Immutable;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Calculus;

/// <summary>An argument of the form slope * x + offset, with the slope and offset as exact rationals when they are.</summary>
internal readonly record struct LinearArgument(ExpressionNode Slope, ExpressionNode Offset, Rational? SlopeValue, Rational? OffsetValue)
{
    internal bool SlopeIsOne => SlopeValue == Rational.One;

    internal static bool TryGet(ExpressionNode argument, string variable, out LinearArgument linear)
    {
        linear = default;
        if (!Ex.Mentions(argument, variable)) return false;
        if (RPoly.TryParse(argument, variable, out var polynomial))
        {
            if (polynomial.Degree != 1) return false;
            linear = new(Ex.Rat(polynomial[1]), Ex.Rat(polynomial[0]), polynomial[1], polynomial[0]);
            return true;
        }
        if (argument.TraversePreOrder().Any(n => n is BoundExpression or PiecewiseExpression)) return false;
        var derivative = new CalculusDifferentiator().Differentiate(argument, variable, new DerivativeOptions(Simplify: true, MaxNodes: 400));
        if (!derivative.IsExact || derivative.Expression is null || Ex.Mentions(derivative.Expression, variable) || Ex.IsZero(derivative.Expression)) return false;
        var slope = derivative.Expression;
        var offset = Ex.SimplifyKeeping(Ex.Substitute(argument, variable, Ex.Int(0)), []);
        Rational? slopeValue = Ex.TryRational(slope, out var s) ? s : null;
        Rational? offsetValue = Ex.TryRational(offset, out var o) ? o : null;
        linear = new(slope, offset, slopeValue, offsetValue);
        return true;
    }
}

internal sealed record StrategyOutcome(ExpressionNode? Result, string Strategy);

/// <summary>
/// The symbolic antiderivative search. Strategies run in a fixed order; each either returns an antiderivative or nothing. At the top level every
/// candidate is differentiated back to the integrand before it is accepted, so a strategy that is wrong is rejected rather than reported.
/// </summary>
internal sealed partial class IntegrationEngine
{
    private sealed class Budget(int remaining)
    {
        internal int Remaining = remaining;
        internal Dictionary<string, ExpressionNode?> Memo { get; } = new(StringComparer.Ordinal);
        internal HashSet<string> Active { get; } = new(StringComparer.Ordinal);
    }

    private readonly string _x;
    private readonly Budget _budget;
    private readonly int _depth;
    private readonly int _maxDepth;
    private readonly bool _strict;
    private readonly bool _verify;

    internal List<DomainCondition> Conditions { get; } = [];
    internal List<CalculusRuleStep> Steps { get; } = [];
    internal List<string> Attempted { get; } = [];
    internal List<ExpressionNode> Residuals { get; } = [];
    internal string? Selected { get; private set; }
    internal AntiderivativeVerification? PartialVerification { get; private set; }
    internal bool ExhaustedBudget => _budget.Remaining <= 0;

    internal IntegrationEngine(string variable, IntegrationOptions options)
        : this(variable, new Budget(options.MaximumInvocations), 0, options.MaximumDepth, strict: false, options.VerifyResult) { }

    private IntegrationEngine(string variable, Budget budget, int depth, int maxDepth, bool strict, bool verify)
    {
        _x = variable;
        _budget = budget;
        _depth = depth;
        _maxDepth = maxDepth;
        _strict = strict;
        _verify = verify;
    }

    /// <summary>A nested search over another variable. It never accepts a partial result and shares the invocation budget.</summary>
    internal IntegrationEngine Child(string variable) => new(variable, _budget, _depth + 1, _maxDepth, strict: true, verify: false);

    /// <summary>A nested search over the same variable, for a transformed integrand.</summary>
    internal IntegrationEngine Nested() => Child(_x);

    /// <summary>Solves a transformed integrand in the same variable one level down, folding its conditions and steps into this engine on success.</summary>
    internal ExpressionNode? SolveNested(ExpressionNode integrand)
    {
        var child = Nested();
        var result = child.Solve(integrand);
        if (result is not null) Absorb(child);
        return result;
    }

    internal void Absorb(IntegrationEngine child, Func<ExpressionNode, ExpressionNode>? mapCondition = null)
    {
        foreach (var condition in child.Conditions)
            Need(mapCondition is null ? condition.Subject : mapCondition(condition.Subject), condition.Relation, condition.Reason);
        Steps.AddRange(child.Steps);
    }

    internal void Need(ExpressionNode subject, DomainRelation relation, string reason)
    {
        if (!Conditions.Any(c => c.Relation == relation && c.Subject.CanonicalForm == subject.CanonicalForm))
            Conditions.Add(new(subject, relation, reason));
    }

    internal void Step(string rule, string note, ExpressionNode? input = null, ExpressionNode? output = null) => Steps.Add(new(rule, note, input, output));

    /// <summary>The first workable antiderivative of the integrand in the engine's variable, without the constant of integration.</summary>
    internal ExpressionNode? Solve(ExpressionNode integrand)
    {
        integrand = NormalizeExponentials(integrand);
        var key = _x + "|" + integrand.CanonicalForm;
        if (_depth > 0 && _budget.Memo.TryGetValue(key, out var remembered)) return remembered;
        if (_depth > 0 && !_budget.Active.Add(key)) return null;
        try
        {
            var result = SolveUncached(integrand);
            if (_depth > 0) _budget.Memo[key] = result;
            return result;
        }
        finally
        {
            if (_depth > 0) _budget.Active.Remove(key);
        }
    }

    /// <summary>Writes exp(v) as e^v so every exponential rule sees one shape.</summary>
    internal static ExpressionNode NormalizeExponentials(ExpressionNode node)
        => node.TraversePreOrder().Any(static n => n is FunctionExpression { Name: "exp", Arguments.Length: 1 })
            ? Replace(node, static n => n is FunctionExpression { Name: "exp", Arguments.Length: 1 } f ? Ex.Pow(Ex.E, NormalizeExponentials(f.Arguments[0])) : null)
            : node;

    private ExpressionNode? SolveUncached(ExpressionNode integrand)
    {
        if (_budget.Remaining <= 0 || _depth > _maxDepth) return null;
        _budget.Remaining--;
        if (!Ex.Mentions(integrand, _x) && !integrand.TraversePreOrder().Any(n => n is BoundExpression b && b.BinderName == _x))
        {
            Step("constant-integral", "The integrand does not mention " + _x + ", so its antiderivative is the integrand times " + _x + ".", integrand, null);
            return Ex.Mul(integrand, Ex.Sym(_x));
        }
        var form = FactorForm.Parse(integrand, _x);
        foreach (var (id, run) in Strategies(integrand, form))
        {
            if (_depth == 0) Attempted.Add(id);
            var (conditionCount, stepCount) = (Conditions.Count, Steps.Count);
            ExpressionNode? result;
            try { result = run(); }
            catch (Exception exception) when (exception is ArgumentException or InvalidOperationException or ArithmeticException or NotSupportedException)
            {
                result = null;
            }
            if (result is not null && _depth == 0 && _verify && id != "linearity-partial" && !AntiderivativeChecker.Check(integrand, result, _x).Verified)
            {
                Attempted[^1] = id + " (rejected: did not differentiate back to the integrand)";
                result = null;
            }
            if (result is null)
            {
                Conditions.RemoveRange(conditionCount, Conditions.Count - conditionCount);
                Steps.RemoveRange(stepCount, Steps.Count - stepCount);
                continue;
            }
            if (_depth == 0) Selected = id;
            return result;
        }
        return null;
    }

    private IEnumerable<(string Id, Func<ExpressionNode?> Run)> Strategies(ExpressionNode integrand, FactorForm form)
    {
        if (_depth == 0 && RequestedSubstitution is not null) yield return ("u-substitution (requested)", () => USubstitution(integrand, form, onlyRequested: true));
        if (_depth == 0 && RequestedParts is not null) yield return ("integration-by-parts (requested)", () => AutomaticParts(form, onlyRequested: true));
        yield return ("constant-multiple", () => ConstantMultiple(form));
        yield return ("linearity", () => Linearity(integrand, allowPartial: false));
        yield return ("basic-rules", () => BasicRules(form));
        yield return ("rational-function", () => RationalFunctionIntegral(integrand));
        yield return ("quadratic-radical", () => QuadraticRadical(form));
        yield return ("trigonometric", () => Trigonometric(form));
        yield return ("exponential-polynomial", () => ExponentialPolynomial(form));
        yield return ("hyperbolic-exponential-rewrite", () => HyperbolicRewrite(form));
        yield return ("by-parts-logarithm-inverse", () => LogarithmOrInverseByParts(form));
        yield return ("u-substitution", () => USubstitution(integrand, form));
        yield return ("integration-by-parts", () => AutomaticParts(form));
        if (!_strict) yield return ("linearity-partial", () => Linearity(integrand, allowPartial: true));
    }

    // ---- constant multiples and linearity ----

    private ExpressionNode? ConstantMultiple(FactorForm form)
    {
        if (form.HasUnitConstant || form.Factors.Count == 0) return null;
        var constant = form.ConstantPart();
        var inner = form.VariablePart();
        var result = SolveNested(inner);
        if (result is null) return null;
        Step("constant-multiple-integral", "A factor that does not mention " + _x + " moves outside the integral.", constant, null);
        return Ex.Mul(constant, result);
    }

    internal static List<ExpressionNode> Terms(ExpressionNode node)
    {
        var terms = new List<ExpressionNode>();
        void Walk(ExpressionNode n, bool negate)
        {
            switch (n)
            {
                case BinaryExpression { Operator: "+" } sum: Walk(sum.Left, negate); Walk(sum.Right, negate); break;
                case BinaryExpression { Operator: "-" } difference: Walk(difference.Left, negate); Walk(difference.Right, !negate); break;
                case UnaryExpression { Operator: "-", Operand: var operand } when operand is BinaryExpression { Operator: "+" or "-" }: Walk(operand, !negate); break;
                default: terms.Add(negate ? Ex.Neg(n) : n); break;
            }
        }
        Walk(node, false);
        return terms;
    }

    private ExpressionNode? Linearity(ExpressionNode integrand, bool allowPartial)
    {
        var terms = Terms(integrand);
        if (terms.Count < 2) return null;
        if (terms.Count > 64) return null;
        ExpressionNode? sum = null;
        var unsolved = new List<ExpressionNode>();
        var solvedTerms = new List<ExpressionNode>();
        foreach (var term in terms)
        {
            var part = SolveNested(term);
            if (part is null)
            {
                if (!allowPartial) return null;
                unsolved.Add(term);
                continue;
            }
            solvedTerms.Add(term);
            sum = sum is null ? part : part is UnaryExpression { Operator: "-", Operand: var inner } ? Ex.Sub(sum, inner) : Ex.Add(sum, part);
        }
        if (allowPartial)
        {
            if (sum is null || unsolved.Count == 0) return null;
            if (_depth == 0 && _verify)
            {
                var check = AntiderivativeChecker.Check(solvedTerms.Aggregate(Ex.Add), sum, _x);
                if (!check.Verified) return null;
                PartialVerification = check;
            }
            var residual = unsolved.Aggregate(Ex.Add);
            Residuals.Add(residual);
            Step("linearity-partial", "The integral of a sum is the sum of the integrals; the terms with no registered rule stay as an exact integral.", integrand, null);
            return Ex.Add(sum, new BoundExpression("integral", _x, residual));
        }
        Step("linearity", "The integral of a finite sum is the sum of the integrals of its terms.", integrand, sum);
        return sum;
    }

    // ---- basic rules ----

    internal static ExpressionNode DropAbsInLogarithm(ExpressionNode node)
        => node.TraversePreOrder().Any(static n => n is FunctionExpression { Name: "ln", Arguments: [FunctionExpression { Name: "abs", Arguments.Length: 1 }] })
            ? Replace(node, static n => n is FunctionExpression { Name: "ln", Arguments: [FunctionExpression { Name: "abs", Arguments.Length: 1 } inner] } ? Ex.Fn("ln", DropAbsInLogarithm(inner.Arguments[0])) : null)
            : node;

    internal static ExpressionNode LnAbs(ExpressionNode argument) => Ex.Fn("ln", Ex.Fn("abs", argument));

    private ExpressionNode DivideBySlope(ExpressionNode result, LinearArgument linear) => linear.SlopeIsOne ? result : Ex.Div(result, linear.Slope);

    private ExpressionNode? BasicRules(FactorForm form)
    {
        if (!form.HasUnitConstant || form.Factors.Count != 1) return null;
        var (b, e) = form.Factors[0];

        if (LinearArgument.TryGet(b, _x, out var linear))
        {
            if (e == -Rational.One)
            {
                Need(b, DomainRelation.NonZero, "The reciprocal has no value where its denominator is zero");
                Step("reciprocal-integral", "The integral of 1/u is ln|u|, with one constant on each interval that avoids u = 0.", form.ToExpression(), null);
                return DivideBySlope(LnAbs(b), linear);
            }
            var next = e + Rational.One;
            if (!e.Denominator.IsOne) Need(b, e > Rational.Zero ? DomainRelation.NonNegative : DomainRelation.Positive, "A non-integer power is real only for a nonnegative base");
            else if (e < Rational.Zero) Need(b, DomainRelation.NonZero, "A negative integer power is undefined at zero");
            Step(b is SymbolExpression ? "power-rule-integral" : "power-rule-integral-linear-argument", "The integral of u^n is u^(n+1)/(n+1) for n other than -1.", form.ToExpression(), null);
            return DivideBySlope(Ex.Div(Ex.Pow(b, Ex.Rat(next)), Ex.Rat(next)), linear);
        }

        if (b is BinaryExpression { Operator: "^" } exponential && Ex.IsConstantNode(exponential.Left, _x) && LinearArgument.TryGet(exponential.Right, _x, out var exponent))
        {
            var scaledSlope = Ex.Mul(Ex.Rat(e), exponent.Slope);
            if (FactorForm.IsEulerPower(b))
            {
                Step("exponential-integral", "The integral of e^(ax+b) is e^(ax+b)/a.", form.ToExpression(), null);
                return Ex.Div(Ex.Pow(b, Ex.Rat(e)), scaledSlope);
            }
            Need(exponential.Left, DomainRelation.Positive, "An exponential with a constant base needs a positive base");
            Need(Ex.Sub(exponential.Left, Ex.Int(1)), DomainRelation.NonZero, "A base of 1 makes the exponential constant");
            Step("exponential-base-integral", "The integral of c^(ax+b) is c^(ax+b)/(a ln c).", form.ToExpression(), null);
            return Ex.Div(Ex.Pow(b, Ex.Rat(e)), Ex.Mul(scaledSlope, Ex.Fn("ln", exponential.Left)));
        }

        if (e == Rational.One && b is FunctionExpression { Arguments.Length: 1 } function && LinearArgument.TryGet(function.Arguments[0], _x, out var inner))
        {
            var u = function.Arguments[0];
            ExpressionNode? result = function.Name switch
            {
                "sin" => Ex.Neg(Ex.Fn("cos", u)),
                "cos" => Ex.Fn("sin", u),
                "tan" => Ex.Neg(LnAbs(Ex.Fn("cos", u))),
                "cot" => LnAbs(Ex.Fn("sin", u)),
                "sec" => LnAbs(Ex.Add(Ex.Fn("sec", u), Ex.Fn("tan", u))),
                "csc" => Ex.Neg(LnAbs(Ex.Add(Ex.Fn("csc", u), Ex.Fn("cot", u)))),
                "sinh" => Ex.Fn("cosh", u),
                "cosh" => Ex.Fn("sinh", u),
                "tanh" => Ex.Fn("ln", Ex.Fn("cosh", u)),
                "coth" => LnAbs(Ex.Fn("sinh", u)),
                "ln" => Ex.Sub(Ex.Mul(u, Ex.Fn("ln", u)), u),
                "atan" => Ex.Sub(Ex.Mul(u, Ex.Fn("atan", u)), Ex.Div(Ex.Fn("ln", Ex.Add(Ex.Int(1), Ex.Pow(u, 2))), Ex.Int(2))),
                "asin" => Ex.Add(Ex.Mul(u, Ex.Fn("asin", u)), Ex.Fn("sqrt", Ex.Sub(Ex.Int(1), Ex.Pow(u, 2)))),
                "acos" => Ex.Sub(Ex.Mul(u, Ex.Fn("acos", u)), Ex.Fn("sqrt", Ex.Sub(Ex.Int(1), Ex.Pow(u, 2)))),
                "asinh" => Ex.Sub(Ex.Mul(u, Ex.Fn("asinh", u)), Ex.Fn("sqrt", Ex.Add(Ex.Pow(u, 2), Ex.Int(1)))),
                "acosh" => Ex.Sub(Ex.Mul(u, Ex.Fn("acosh", u)), Ex.Fn("sqrt", Ex.Sub(Ex.Pow(u, 2), Ex.Int(1)))),
                "atanh" => Ex.Add(Ex.Mul(u, Ex.Fn("atanh", u)), Ex.Div(Ex.Fn("ln", Ex.Sub(Ex.Int(1), Ex.Pow(u, 2))), Ex.Int(2))),
                _ => null
            };
            if (result is null) return null;
            switch (function.Name)
            {
                case "tan" or "sec": Need(Ex.Fn("cos", u), DomainRelation.NonZero, "The function has poles where the cosine is zero"); break;
                case "cot" or "csc": Need(Ex.Fn("sin", u), DomainRelation.NonZero, "The function has poles where the sine is zero"); break;
                case "ln": Need(u, DomainRelation.Positive, "The real logarithm needs a positive argument"); break;
                case "asin" or "acos": Need(Ex.Sub(Ex.Int(1), Ex.Pow(u, 2)), DomainRelation.Positive, "The integral is real for |u| < 1"); break;
                case "acosh": Need(Ex.Sub(u, Ex.Int(1)), DomainRelation.Positive, "The integral is real for u > 1"); break;
                case "atanh": Need(Ex.Sub(Ex.Int(1), Ex.Pow(u, 2)), DomainRelation.Positive, "The integral is real for |u| < 1"); break;
                case "coth": Need(Ex.Fn("sinh", u), DomainRelation.NonZero, "The function has a pole where the hyperbolic sine is zero"); break;
            }
            Step(function.Name + "-integral", "Standard antiderivative of " + function.Name + " of a linear argument.", form.ToExpression(), null);
            return DivideBySlope(result, inner);
        }
        return null;
    }
}
