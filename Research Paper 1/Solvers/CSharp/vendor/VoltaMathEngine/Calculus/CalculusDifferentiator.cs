using System.Collections.Immutable;
using System.Numerics;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Substrate;
using VoltaMathEngine.Symbolics;
using static VoltaMathEngine.Calculus.Ex;

namespace VoltaMathEngine.Calculus;

/// <summary>What the differentiator may do: simplify through the shared simplifier, and how large a derivative may grow.</summary>
public sealed record DerivativeOptions(bool Simplify = true, int MaxNodes = 20000);

/// <summary>An exact derivative with the rules applied, the conditions it needs and any parts that were kept unevaluated.</summary>
public sealed record DerivativeResult(CalculusStatus Status, ExpressionNode Source, string Variable, ExpressionNode? Expression,
    ImmutableArray<CalculusRuleStep> Steps, ImmutableArray<DomainCondition> Conditions, ImmutableArray<ExpressionNode> UnevaluatedParts,
    ImmutableArray<ExpressionNode> BoundaryPoints, string? Diagnostic = null)
{
    public bool IsExact => Status == CalculusStatus.Exact;
    public IEnumerable<string> RuleIds => Steps.Select(static s => s.RuleId).Distinct(StringComparer.Ordinal);

    internal static DerivativeResult Refused(CalculusStatus status, ExpressionNode source, string variable, string diagnostic)
        => new(status, source, variable, null, [], [], [], [], diagnostic);
}

/// <summary>
/// Symbolic differentiation with respect to one variable. Every other symbol is a constant. Results carry the rule applied at each step and
/// the conditions under which each rule is valid; forms with no registered rule stay as unevaluated <c>diff</c> objects rather than guesses.
/// </summary>
public sealed class CalculusDifferentiator
{
    public DerivativeResult Differentiate(ExpressionNode expression, string variable, DerivativeOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(expression);
        if (string.IsNullOrWhiteSpace(variable)) throw new ArgumentException("A differentiation variable is required.", nameof(variable));
        if (CalculusProviders.ForeignProvider(expression) is { } provider)
            return DerivativeResult.Refused(CalculusStatus.ProviderUnavailable, expression, variable, "provider-unavailable:" + provider);
        var active = options ?? new DerivativeOptions();
        var builder = new Builder(variable, active);
        try
        {
            var raw = builder.D(expression);
            return builder.Finish(expression, raw);
        }
        catch (InvalidOperationException exception) when (exception.Message.StartsWith("derivative-too-large", StringComparison.Ordinal))
        {
            return DerivativeResult.Refused(CalculusStatus.Unsupported, expression, variable, exception.Message);
        }
    }

    /// <summary>
    /// Logarithmic differentiation: ln y is expanded into a sum, differentiated, and multiplied back by y. It is valid only where every base
    /// is positive, which is recorded as a condition and never assumed.
    /// </summary>
    public DerivativeResult DifferentiateLogarithmically(ExpressionNode expression, string variable, DerivativeOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(expression);
        if (CalculusProviders.ForeignProvider(expression) is { } provider)
            return DerivativeResult.Refused(CalculusStatus.ProviderUnavailable, expression, variable, "provider-unavailable:" + provider);
        var builder = new Builder(variable, options ?? new DerivativeOptions());
        var logDerivative = builder.LogarithmicDerivative(expression);
        if (logDerivative is null)
            return DerivativeResult.Refused(CalculusStatus.Unsupported, expression, variable, "Logarithmic differentiation applies to products, quotients and powers of positive factors.");
        var raw = Mul(expression, logDerivative);
        builder.Step("logarithmic-differentiation", "y' = y * (ln y)' where ln y was expanded over the factors.", expression, raw);
        return builder.Finish(expression, raw);
    }

    internal sealed class Builder(string variable, DerivativeOptions options)
    {
        private readonly List<CalculusRuleStep> _steps = [];
        private readonly List<DomainCondition> _conditions = [];
        private readonly List<ExpressionNode> _unevaluated = [];
        private readonly List<ExpressionNode> _boundaries = [];

        internal void Step(string rule, string note, ExpressionNode? input = null, ExpressionNode? output = null) => _steps.Add(new(rule, note, input, output));

        internal void Need(ExpressionNode subject, DomainRelation relation, string reason)
        {
            if (TryRational(subject, out var value))
            {
                var holds = relation switch { DomainRelation.NonZero => value != Rational.Zero, DomainRelation.Positive => value > Rational.Zero, DomainRelation.NonNegative => value >= Rational.Zero, _ => false };
                if (holds) return;
            }
            if (subject is NamedConstantExpression) return;
            if (_conditions.Any(c => c.Relation == relation && c.Subject.Equals(subject))) return;
            _conditions.Add(new(subject, relation, reason));
        }

        internal DerivativeResult Finish(ExpressionNode source, ExpressionNode raw)
        {
            ExpressionNode result = raw;
            var conditions = _conditions.ToList();
            if (options.Simplify && _unevaluated.Count == 0)
            {
                var simplified = Simplified(raw);
                result = simplified.Expression;
                foreach (var extra in simplified.Conditions)
                    if (!conditions.Any(c => c.Relation == extra.Relation && c.Subject.Equals(extra.Subject))) conditions.Add(extra);
            }
            var status = _unevaluated.Count == 0 ? CalculusStatus.Exact
                : _unevaluated.Count == 1 && result.Equals(_unevaluated[0]) ? CalculusStatus.Unevaluated : CalculusStatus.PartiallyUnevaluated;
            return new(status, source, variable, result, [.. _steps], [.. conditions], [.. _unevaluated], [.. _boundaries],
                status == CalculusStatus.Exact ? null : "No registered rule applies to " + string.Join("; ", _unevaluated.Select(static u => u.CanonicalForm)) + ".");
        }

        internal ExpressionNode D(ExpressionNode node)
        {
            var result = Compute(node);
            if (NodeCount(result) > options.MaxNodes) throw new InvalidOperationException("derivative-too-large: the derivative exceeded the node budget.");
            return result;
        }

        private ExpressionNode Unevaluated(ExpressionNode node, string note)
        {
            var placeholder = Fn("diff", node, Sym(variable));
            _unevaluated.Add(placeholder);
            Step("unevaluated", note, node, placeholder);
            return placeholder;
        }

        private ExpressionNode Compute(ExpressionNode node)
        {
            if (IsConstantNode(node, variable))
            {
                if (node is not (LiteralExpression or NumericValueExpression or NamedConstantExpression)) Step("constant", "The expression does not depend on " + variable + ".", node, Int(0));
                return Int(0);
            }
            switch (node)
            {
                case SymbolExpression:
                    Step("identity", "d" + variable + "/d" + variable + " = 1.", node, Int(1));
                    return Int(1);
                case UnaryExpression { Operator: "-", Operand: var operand }:
                    {
                        var inner = D(operand);
                        Step("constant-multiple", "The derivative of a negation is the negation of the derivative.", node, Neg(inner));
                        return Neg(inner);
                    }
                case BinaryExpression { Operator: "+" or "-" } sum:
                    {
                        var (dl, dr) = (D(sum.Left), D(sum.Right));
                        var result = sum.Operator == "+" ? Add(dl, dr) : Sub(dl, dr);
                        Step("sum-rule", "The derivative of a sum or difference is the sum or difference of the derivatives.", node, result);
                        return result;
                    }
                case BinaryExpression { Operator: "*" } product: return Product(product);
                case BinaryExpression { Operator: "/" } quotient: return Quotient(quotient);
                case BinaryExpression { Operator: "^" } power: return Power(power);
                case FunctionExpression { Name: "diff" } nested when nested.Arguments.Length == 2 && nested.Arguments[1] is SymbolExpression inner:
                    return NestedDerivative(nested, inner.Name);
                case FunctionExpression function: return Function(function);
                case PiecewiseExpression piecewise: return Piecewise(piecewise);
                case BoundExpression { BinderKind: "integral" } integral: return Integral(integral);
                default:
                    return Unevaluated(node, "The expression form " + node.GetType().Name + " has no registered derivative rule.");
            }
        }

        private ExpressionNode NestedDerivative(FunctionExpression nested, string innerVariable)
        {
            var inner = new Builder(innerVariable, options).Resolve(nested.Arguments[0]);
            if (inner is null) return Unevaluated(nested, "The inner derivative could not be evaluated, so it cannot be differentiated again.");
            Step("nested-derivative", "The inner derivative was evaluated first and then differentiated.", nested, inner);
            return D(inner);
        }

        internal ExpressionNode? Resolve(ExpressionNode node)
        {
            var raw = D(node);
            return _unevaluated.Count == 0 ? raw : null;
        }

        private ExpressionNode Product(BinaryExpression product)
        {
            var (left, right) = (product.Left, product.Right);
            var (leftConstant, rightConstant) = (IsConstantNode(left, variable), IsConstantNode(right, variable));
            if (leftConstant)
            {
                var result = Mul(left, D(right));
                Step("constant-multiple", "A constant factor passes through the derivative.", product, result);
                return result;
            }
            if (rightConstant)
            {
                var result = Mul(D(left), right);
                Step("constant-multiple", "A constant factor passes through the derivative.", product, result);
                return result;
            }
            var combined = Add(Mul(D(left), right), Mul(left, D(right)));
            Step("product-rule", "(fg)' = f'g + fg'.", product, combined);
            return combined;
        }

        private ExpressionNode Quotient(BinaryExpression quotient)
        {
            var (numerator, denominator) = (quotient.Left, quotient.Right);
            if (IsConstantNode(denominator, variable))
            {
                var result = Div(D(numerator), denominator);
                Need(denominator, DomainRelation.NonZero, "The denominator of a quotient must be nonzero.");
                Step("constant-multiple", "Dividing by a constant passes through the derivative.", quotient, result);
                return result;
            }
            Need(denominator, DomainRelation.NonZero, "The quotient rule requires a nonzero denominator.");
            ExpressionNode combined;
            if (IsConstantNode(numerator, variable))
                combined = Neg(Div(Mul(numerator, D(denominator)), Pow(denominator, 2)));
            else
                combined = Div(Sub(Mul(D(numerator), denominator), Mul(numerator, D(denominator))), Pow(denominator, 2));
            Step("quotient-rule", "(f/g)' = (f'g - fg') / g^2 where g is nonzero.", quotient, combined);
            return combined;
        }

        private ExpressionNode Power(BinaryExpression power)
        {
            var (b, e) = (power.Left, power.Right);
            var (baseConstant, exponentConstant) = (IsConstantNode(b, variable), IsConstantNode(e, variable));
            if (exponentConstant)
            {
                if (TryRational(e, out var exponent) && exponent.Denominator.IsOne)
                {
                    if (exponent.Numerator <= 0) Need(b, DomainRelation.NonZero, "A non-positive integer power of the base requires a nonzero base.");
                    var result = Mul(Mul(Rat(exponent), Pow(b, Rat(exponent - Rational.One))), D(b));
                    Step("power-rule", "(f^n)' = n f^(n-1) f' for an integer exponent n.", power, result);
                    return result;
                }
                Need(b, DomainRelation.Positive, "A non-integer real power is defined and differentiable only for a positive base.");
                var general = Mul(Mul(e, Pow(b, Sub(e, Int(1)))), D(b));
                Step(TryRational(e, out _) ? "power-rule-rational" : "power-rule-symbolic", "(f^c)' = c f^(c-1) f' for a constant exponent c and a positive base.", power, general);
                return general;
            }
            if (baseConstant)
            {
                if (IsEulerConstant(b, variable))
                {
                    var natural = Mul(power, D(e));
                    Step("exponential-natural", "(e^g)' = e^g g'.", power, natural);
                    return natural;
                }
                if (MentionsImaginaryUnit(b))
                {
                    // A non-real constant base cannot satisfy the positive-base precondition, so the principal logarithm of the base is used instead.
                    var complex = Mul(Mul(power, Fn("ln", b)), D(e));
                    Step("exponential-base-complex", "(a^g)' = a^g Ln(a) g' for a constant base a that is not a positive real, with Ln the principal logarithm.", power, complex);
                    return complex;
                }
                if (TryRational(b, out var baseValue) && baseValue == Rational.Zero)
                {
                    // 0^g is 0 wherever g > 0 and undefined elsewhere, so it is a constant on its domain; the positive-base rule would need ln(0).
                    Need(e, DomainRelation.Positive, "Zero raised to a power is defined only for a positive exponent, where it is constantly zero.");
                    var zero = Int(0);
                    Step("exponential-base-zero", "0^g = 0 wherever g > 0, so its derivative is 0 there.", power, zero);
                    return zero;
                }
                Need(b, DomainRelation.Positive, "An exponential with variable exponent requires a positive base.");
                var exponential = Mul(Mul(power, Fn("ln", b)), D(e));
                Step("exponential-base", "(a^g)' = a^g ln(a) g' for a positive constant base a.", power, exponential);
                return exponential;
            }
            Need(b, DomainRelation.Positive, "A variable base with variable exponent is differentiated through its logarithm, which requires a positive base.");
            var logarithmic = Mul(power, Add(Mul(D(e), Fn("ln", b)), Div(Mul(e, D(b)), b)));
            Step("power-rule-general", "(f^g)' = f^g (g' ln f + g f'/f) where f is positive.", power, logarithmic);
            return logarithmic;
        }

        private ExpressionNode Function(FunctionExpression function)
        {
            var name = function.Name.ToLowerInvariant();
            if (name is "log" && function.Arguments.Length == 2) return LogarithmBase(function);
            if (name is "root" && function.Arguments.Length == 2) return Root(function);
            if (name is "spml" && function.Arguments.Length == 3) return MittagLeffler(function);
            if (function.Arguments.Length != 1) return Unevaluated(function, "The function '" + function.Name + "' with " + function.Arguments.Length + " arguments has no registered derivative rule.");
            var u = function.Arguments[0];
            ExpressionNode? outer = name switch
            {
                "sin" => Fn("cos", u),
                "cos" => Neg(Fn("sin", u)),
                "tan" => Reciprocal(Pow(Fn("cos", u), 2), Fn("cos", u)),
                "cot" => Neg(Reciprocal(Pow(Fn("sin", u), 2), Fn("sin", u))),
                "sec" => Mul(Fn("sec", u), Fn("tan", u)),
                "csc" => Neg(Mul(Fn("csc", u), Fn("cot", u))),
                "asin" or "arcsin" => Positive(Div(Int(1), Fn("sqrt", Sub(Int(1), Pow(u, 2)))), Sub(Int(1), Pow(u, 2)), "arcsine requires |u| < 1 for a derivative"),
                "acos" or "arccos" => Neg(Positive(Div(Int(1), Fn("sqrt", Sub(Int(1), Pow(u, 2)))), Sub(Int(1), Pow(u, 2)), "arccosine requires |u| < 1 for a derivative")),
                "atan" or "arctan" => Div(Int(1), Add(Int(1), Pow(u, 2))),
                "sinh" => Fn("cosh", u),
                "cosh" => Fn("sinh", u),
                "tanh" => Div(Int(1), Pow(Fn("cosh", u), 2)),
                "asinh" or "arsinh" or "arcsinh" => Div(Int(1), Fn("sqrt", Add(Pow(u, 2), Int(1)))),
                "acosh" or "arcosh" or "arccosh" => Positive(Div(Int(1), Fn("sqrt", Sub(Pow(u, 2), Int(1)))), Sub(u, Int(1)), "inverse hyperbolic cosine requires u > 1 for a derivative"),
                "atanh" or "artanh" or "arctanh" => Positive(Div(Int(1), Sub(Int(1), Pow(u, 2))), Sub(Int(1), Pow(u, 2)), "inverse hyperbolic tangent requires |u| < 1"),
                "exp" => Fn("exp", u),
                "ln" or "log" => Positive(Div(Int(1), u), u, "the logarithm is differentiable only where its argument is positive"),
                "sqrt" => Positive(Div(Int(1), Mul(Int(2), Fn("sqrt", u))), u, "the square root is differentiable only where its argument is positive"),
                "abs" => NonZero(Div(u, Fn("abs", u)), u, "the absolute value is differentiable only where its argument is nonzero"),
                _ => null
            };
            if (outer is null) return Unevaluated(function, "The function '" + function.Name + "' has no registered derivative rule.");
            var rule = name switch
            {
                "sin" or "cos" or "tan" or "cot" or "sec" or "csc" => "trigonometric-derivative",
                "asin" or "acos" or "atan" or "arcsin" or "arccos" or "arctan" => "inverse-trigonometric-derivative",
                "sinh" or "cosh" or "tanh" => "hyperbolic-derivative",
                "asinh" or "acosh" or "atanh" or "arsinh" or "arcosh" or "artanh" or "arcsinh" or "arccosh" or "arctanh" => "inverse-hyperbolic-derivative",
                "exp" => "exponential-natural",
                "ln" or "log" => "logarithm-derivative",
                "sqrt" => "root-derivative",
                _ => "absolute-value-derivative"
            };
            Step(rule, "The outer derivative of " + function.Name + " evaluated at the argument.", function, outer);
            if (IsVariable(u))
            {
                return outer;
            }
            var inner = D(u);
            var chained = Mul(outer, inner);
            Step("chain-rule", "(f(g))' = f'(g) g'.", function, chained);
            return chained;
        }

        private bool MentionsImaginaryUnit(ExpressionNode node) => variable != "i" && node.TraversePreOrder().Any(n => n is SymbolExpression { Name: "i" });

        private bool IsVariable(ExpressionNode u) => u is SymbolExpression { Name: var n } && n == variable;

        private ExpressionNode Reciprocal(ExpressionNode value, ExpressionNode guard)
        {
            Need(guard, DomainRelation.NonZero, "The derivative is undefined where " + guard.CanonicalForm + " is zero.");
            return Div(Int(1), value);
        }

        private ExpressionNode Positive(ExpressionNode value, ExpressionNode subject, string reason)
        {
            Need(subject, DomainRelation.Positive, reason);
            return value;
        }

        private ExpressionNode NonZero(ExpressionNode value, ExpressionNode subject, string reason)
        {
            Need(subject, DomainRelation.NonZero, reason);
            return value;
        }

        private ExpressionNode LogarithmBase(FunctionExpression function)
        {
            var (b, x) = (function.Arguments[0], function.Arguments[1]);
            if (!IsConstantNode(b, variable) && IsConstantNode(x, variable)) (b, x) = (x, b);
            if (IsConstantNode(b, variable))
            {
                Need(b, DomainRelation.Positive, "A logarithm base must be positive.");
                Need(Sub(b, Int(1)), DomainRelation.NonZero, "A logarithm base must differ from one.");
                Need(x, DomainRelation.Positive, "A logarithm is differentiable only where its argument is positive.");
                var result = Div(D(x), Mul(x, Fn("ln", b)));
                Step("logarithm-derivative", "(log_b u)' = u' / (u ln b).", function, result);
                return result;
            }
            var quotient = Div(Fn("ln", x), Fn("ln", b));
            Step("change-of-base", "log_b(u) = ln(u) / ln(b).", function, quotient);
            return D(quotient);
        }

        private ExpressionNode Root(FunctionExpression function)
        {
            var (index, radicand) = (function.Arguments[0], function.Arguments[1]);
            if (!IsConstantNode(index, variable) || !TryRational(index, out var n) || !n.Denominator.IsOne || n.Numerator < 2)
                return Unevaluated(function, "Only roots with a constant integer index of at least two have a derivative rule.");
            var even = n.Numerator.IsEven;
            Need(radicand, even ? DomainRelation.Positive : DomainRelation.NonZero, even ? "An even root is differentiable only for a positive radicand." : "An odd root is differentiable only for a nonzero radicand.");
            var exponent = Div(Int(1), index);
            var outer = Mul(exponent, Pow(radicand, Sub(exponent, Int(1))));
            if (!even) outer = Mul(exponent, Pow(Fn("abs", radicand), Sub(exponent, Int(1))));
            var result = Mul(outer, D(radicand));
            Step("root-derivative", "(root_n u)' = (1/n) u^(1/n - 1) u'.", function, result);
            return result;
        }

        /// <summary>
        /// d/dz E_{α,β}(z) = (E_{α,α+β−1}(z) − (β − 1) E_{α,α+β}(z))/α, from k/Γ(αk + β) = (1/α)(1/Γ(αk + β − 1) − (β − 1)/Γ(αk + β)) term by term.
        /// The right side is entire, like E itself, so the rule holds at z = 0 as well.
        /// </summary>
        private ExpressionNode MittagLeffler(FunctionExpression function)
        {
            var (alpha, beta, u) = (function.Arguments[0], function.Arguments[1], function.Arguments[2]);
            if (!IsConstantNode(alpha, variable) || !IsConstantNode(beta, variable))
                return Unevaluated(function, "The Mittag-Leffler function has a derivative rule only in its argument, with constant parameters alpha and beta.");
            var outer = Div(Sub(Fn("spml", alpha, Add(alpha, Sub(beta, Int(1))), u), Mul(Sub(beta, Int(1)), Fn("spml", alpha, Add(alpha, beta), u))), alpha);
            Step("mittag-leffler-derivative", "d/dz E_{alpha,beta}(z) = (E_{alpha,alpha+beta-1}(z) - (beta - 1) E_{alpha,alpha+beta}(z))/alpha.", function, outer);
            if (IsVariable(u)) return outer;
            var chained = Mul(outer, D(u));
            Step("chain-rule", "(f(g))' = f'(g) g'.", function, chained);
            return chained;
        }

        private ExpressionNode Piecewise(PiecewiseExpression piecewise)
        {
            var branches = new List<PiecewiseExpression.Branch>();
            foreach (var branch in piecewise.Branches) branches.Add(new(branch.Condition, D(branch.Value)));
            var otherwise = piecewise.Otherwise is null ? null : D(piecewise.Otherwise);
            foreach (var branch in piecewise.Branches)
                foreach (var node in branch.Condition.TraversePreOrder())
                    if (node is BinaryExpression { Operator: "<" or "<=" or ">" or ">=" or "==" or "!=" } comparison)
                        foreach (var side in new[] { comparison.Left, comparison.Right })
                            if (IsConstantNode(side, variable) && TryRational(side, out _) && !_boundaries.Any(b => b.Equals(side))) _boundaries.Add(side);
            var result = new PiecewiseExpression(branches, otherwise);
            Step("piecewise-derivative", "Each branch is differentiated on its own interior; differentiability at a branch boundary is not claimed.", piecewise, result);
            return result;
        }

        private ExpressionNode Integral(BoundExpression integral)
        {
            if (integral.Lower is null || integral.Upper is null)
                return Unevaluated(integral, "An indefinite integral is differentiated by the antiderivative strategies, not by this rule.");
            if (integral.Body.TraversePreOrder().Any(n => n is SymbolExpression { Name: var name } && name == variable && integral.BinderName != variable))
                return Unevaluated(integral, "The integrand depends on " + variable + " beyond the integration variable, which needs differentiation under the integral sign.");
            if (integral.BinderName == variable)
                return IsConstantNode(integral.Lower, variable) && IsConstantNode(integral.Upper, variable) ? Int(0) : Unevaluated(integral, "The integration variable shadows the differentiation variable.");
            var (lower, upper) = (integral.Lower, integral.Upper);
            var body = integral.Body;
            var upperTerm = IsConstantNode(upper, variable) ? Int(0) : Mul(Substitute(body, integral.BinderName, upper), D(upper));
            var lowerTerm = IsConstantNode(lower, variable) ? Int(0) : Mul(Substitute(body, integral.BinderName, lower), D(lower));
            var result = Sub(upperTerm, lowerTerm);
            Step("fundamental-theorem-leibniz", "d/dx of an integral with variable limits is f(upper) upper' - f(lower) lower' where the integrand is continuous.", integral, result);
            return result;
        }

        private static ExpressionNode Substitute(ExpressionNode body, string name, ExpressionNode replacement) => Ex.Substitute(body, name, replacement);

        /// <summary>The derivative of ln(y) for a product, quotient or power y, or null when y has no such factorisation.</summary>
        internal ExpressionNode? LogarithmicDerivative(ExpressionNode y)
        {
            switch (y)
            {
                case BinaryExpression { Operator: "*" } product:
                    {
                        var (a, b) = (LogDerivativeFactor(product.Left), LogDerivativeFactor(product.Right));
                        return a is null || b is null ? null : Add(a, b);
                    }
                case BinaryExpression { Operator: "/" } quotient:
                    {
                        var (a, b) = (LogDerivativeFactor(quotient.Left), LogDerivativeFactor(quotient.Right));
                        return a is null || b is null ? null : Sub(a, b);
                    }
                case BinaryExpression { Operator: "^" }:
                    return LogDerivativeFactor(y);
                default:
                    return null;
            }
        }

        private ExpressionNode? LogDerivativeFactor(ExpressionNode factor)
        {
            if (IsConstantNode(factor, variable)) return Int(0);
            if (factor is BinaryExpression { Operator: "*" or "/" or "^" } and not BinaryExpression { Operator: "^" })
                return LogarithmicDerivative(factor);
            if (factor is BinaryExpression { Operator: "^", Left: var baseNode, Right: var exponent })
            {
                Need(baseNode, DomainRelation.Positive, "Taking the logarithm of a power requires a positive base.");
                var dBase = D(baseNode);
                var dExponent = D(exponent);
                Step("logarithm-of-power", "ln(f^g) = g ln f, so its derivative is g' ln f + g f'/f.", factor, null);
                return Add(Mul(dExponent, Fn("ln", baseNode)), Div(Mul(exponent, dBase), baseNode));
            }
            Need(factor, DomainRelation.Positive, "Taking the logarithm of a factor requires it to be positive.");
            Step("logarithm-of-factor", "(ln f)' = f'/f.", factor, null);
            return Div(D(factor), factor);
        }

        private readonly record struct Simplification(ExpressionNode Expression, IReadOnlyList<DomainCondition> Conditions);

        private static Simplification Simplified(ExpressionNode raw)
        {
            try
            {
                var folded = SpecialValues.Fold(raw);
                var result = SymbolicEngine.Simplify(folded, new SymbolicContext(AssumptionContext.Empty));
                if (result.Expression is null || result.Status is SymbolicResultStatus.Failed or SymbolicResultStatus.Incomplete) return new(folded, []);
                var conditions = result.ValidityConditions.Select(static c => new DomainCondition(c, DomainRelation.Holds, "Introduced by simplification.")).ToArray();
                var refolded = SpecialValues.Fold(result.Expression);
                if (!refolded.Equals(result.Expression) && SymbolicEngine.Simplify(refolded, new SymbolicContext(AssumptionContext.Empty)) is { Expression: { } tidy, Status: not (SymbolicResultStatus.Failed or SymbolicResultStatus.Incomplete) })
                    refolded = tidy;
                return new(refolded, conditions);
            }
            catch (Exception exception) when (exception is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
            {
                return new(raw, []);
            }
        }
    }
}

/// <summary>The structural providers K does not own. K itself owns diff, limit and integral forms; sequences, series, matrices and multivariable forms stay with their groups.</summary>
internal static class CalculusProviders
{
    internal static string? ForeignProvider(ExpressionNode expression)
    {
        foreach (var node in expression.TraversePreOrder())
        {
            if (node is FunctionExpression { Name: var name } && name.ToLowerInvariant() is "diff" or "limit") continue;
            if (node is BoundExpression { BinderKind: "integral" }) continue;
            if (StructuralProviders.Required(node) is { } provider && provider != StructuralProviders.DifferentialCalculus) return provider;
        }
        return null;
    }
}
