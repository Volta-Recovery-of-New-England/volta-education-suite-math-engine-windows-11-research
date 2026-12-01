using System.Collections.Immutable;
using System.Numerics;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Verification;

namespace VoltaMathEngine.Solving;

/// <summary>Shared parsing, evaluation and candidate-checking helpers for the solving strategies.</summary>
internal static class SolverSupport
{
    private static readonly NumericalEvaluator Evaluator = new();
    private static readonly SolverTransformationVerifier Verifier = new();

    internal static ExpressionNode Int(long value) => RationalExpression.From(new Rational(value, 1));
    internal static ExpressionNode Num(Rational value) => RationalExpression.From(value);
    internal static ExpressionNode Sym(string name) => new SymbolExpression(name);
    internal static ExpressionNode PiConstant { get; } = new NamedConstantExpression("pi", Math.PI.ToString("R", System.Globalization.CultureInfo.InvariantCulture));
    internal static ExpressionNode Add(ExpressionNode a, ExpressionNode b) => new BinaryExpression("+", a, b);
    internal static ExpressionNode Sub(ExpressionNode a, ExpressionNode b) => new BinaryExpression("-", a, b);
    internal static ExpressionNode Mul(ExpressionNode a, ExpressionNode b) => new BinaryExpression("*", a, b);
    internal static ExpressionNode Div(ExpressionNode a, ExpressionNode b) => new BinaryExpression("/", a, b);
    internal static ExpressionNode Pow(ExpressionNode a, ExpressionNode b) => new BinaryExpression("^", a, b);
    internal static ExpressionNode Neg(ExpressionNode a) => new UnaryExpression("-", a);
    internal static ExpressionNode Fn(string name, params ExpressionNode[] arguments) => new FunctionExpression(name, arguments);

    /// <summary>Splits an equality into its two sides. Both "=" and "==" are accepted and treated alike.</summary>
    internal static bool TryEquation(ExpressionNode relation, out ExpressionNode left, out ExpressionNode right)
    {
        if (relation is BinaryExpression { Operator: "=" or "==", Left: var l, Right: var r }) { left = l; right = r; return true; }
        left = right = relation;
        return false;
    }

    internal static ExpressionNode Equation(ExpressionNode left, ExpressionNode right) => new BinaryExpression("=", left, right);

    internal static bool IsConstantName(string name) => SolverRequest.IsConstantName(name);

    internal static IEnumerable<string> Symbols(ExpressionNode expression)
        => expression.TraversePreOrder().OfType<SymbolExpression>().Select(static s => s.Name).Where(static n => !IsConstantName(n)).Distinct(StringComparer.Ordinal);

    /// <summary>
    /// The base and argument of a logarithm call. log(2, x) and log(x, 2) are both read with the unknown as the argument and the constant as the base,
    /// and log2(u) and log10(u) have bases 2 and 10, so the order a user types never decides which one is solved.
    /// </summary>
    internal static (ExpressionNode? Base, ExpressionNode Argument) LogarithmParts(FunctionExpression function, string variable)
    {
        if (function.Arguments.Length == 1)
        {
            return function.Name.ToLowerInvariant() switch
            {
                "log2" => (LiteralExpression.Integer(2), function.Arguments[0]),
                "log10" => (LiteralExpression.Integer(10), function.Arguments[0]),
                _ => (null, function.Arguments[0])
            };
        }
        var (first, second) = (function.Arguments[0], function.Arguments[1]);
        return Mentions(first, variable) && !Mentions(second, variable) ? (second, first) : (first, second);
    }

    internal static bool Mentions(ExpressionNode expression, string variable)
        => expression.TraversePreOrder().OfType<SymbolExpression>().Any(s => s.Name == variable);

    internal static bool TryPolynomial(ExpressionNode expression, out SparsePolynomial polynomial)
        => SparsePolynomial.TryFromExpression(expression, out polynomial);

    /// <summary>Writes an expression as numerator over denominator polynomials. Only + - * / and integer powers are followed.</summary>
    internal static bool TryRationalFunction(ExpressionNode expression, out SparsePolynomial numerator, out SparsePolynomial denominator)
    {
        var one = SparsePolynomial.FromTerm(new PolynomialMonomial(), Rational.One);
        if (TryPolynomial(expression, out var polynomial)) { numerator = polynomial; denominator = one; return true; }
        numerator = denominator = one;
        switch (expression)
        {
            case UnaryExpression { Operator: "-", Operand: var operand } when TryRationalFunction(operand, out var n, out var d):
                numerator = n.Scale(-Rational.One); denominator = d; return true;
            case BinaryExpression { Operator: "+" or "-" } sum when TryRationalFunction(sum.Left, out var n1, out var d1) && TryRationalFunction(sum.Right, out var n2, out var d2):
                numerator = n1.Multiply(d2).Add(n2.Multiply(d1), sum.Operator == "+" ? 1 : -1); denominator = d1.Multiply(d2); return true;
            case BinaryExpression { Operator: "*" } product when TryRationalFunction(product.Left, out var n3, out var d3) && TryRationalFunction(product.Right, out var n4, out var d4):
                numerator = n3.Multiply(n4); denominator = d3.Multiply(d4); return true;
            case BinaryExpression { Operator: "/" } quotient when TryRationalFunction(quotient.Left, out var n5, out var d5) && TryRationalFunction(quotient.Right, out var n6, out var d6) && !n6.IsZero:
                numerator = n5.Multiply(d6); denominator = d5.Multiply(n6); return true;
            case BinaryExpression { Operator: "^", Left: var baseNode, Right: LiteralExpression { LiteralKind: LiteralKind.Integer, Value: var exponentText } }
                when int.TryParse(exponentText, out var power) && Math.Abs(power) <= 64 && TryRationalFunction(baseNode, out var n7, out var d7):
                if (power >= 0) { numerator = n7.Power(power); denominator = d7.Power(power); return true; }
                if (n7.IsZero) return false;
                numerator = d7.Power(-power); denominator = n7.Power(-power); return true;
            default:
                return false;
        }
    }

    /// <summary>Rewrites functions the numeric evaluator does not know into forms it does, so a residual can be computed.</summary>
    internal static ExpressionNode ForEvaluation(ExpressionNode node)
    {
        switch (node)
        {
            case UnaryExpression unary: return new UnaryExpression(unary.Operator, ForEvaluation(unary.Operand));
            case BinaryExpression binary: return new BinaryExpression(binary.Operator, ForEvaluation(binary.Left), ForEvaluation(binary.Right));
            case FunctionExpression function:
                var args = function.Arguments.Select(ForEvaluation).ToArray();
                var name = function.Name.ToLowerInvariant();
                switch (name)
                {
                    case "ln" when args.Length == 1: return Fn("log", args[0]);
                    case "exp" when args.Length == 1: return Pow(Sym("e"), args[0]);
                    case "sinh" when args.Length == 1: return Div(Sub(Pow(Sym("e"), args[0]), Pow(Sym("e"), Neg(args[0]))), Int(2));
                    case "cosh" when args.Length == 1: return Div(Add(Pow(Sym("e"), args[0]), Pow(Sym("e"), Neg(args[0]))), Int(2));
                    case "tanh" when args.Length == 1:
                        return Div(Sub(Pow(Sym("e"), args[0]), Pow(Sym("e"), Neg(args[0]))), Add(Pow(Sym("e"), args[0]), Pow(Sym("e"), Neg(args[0]))));
                    case "root" when args.Length == 2: return RootForEvaluation(args[0], args[1]);
                    case "log" when args.Length == 2:
                        var (logBase, logArgument) = HasFreeSymbol(args[0]) && !HasFreeSymbol(args[1]) ? (args[1], args[0]) : (args[0], args[1]);
                        return Div(Fn("log", logArgument), Fn("log", logBase));
                    case "sec" when args.Length == 1: return Div(Int(1), Fn("cos", args[0]));
                    case "csc" when args.Length == 1: return Div(Int(1), Fn("sin", args[0]));
                    case "cot" when args.Length == 1: return Div(Fn("cos", args[0]), Fn("sin", args[0]));
                    default: return new FunctionExpression(function.Name, args);
                }
            default: return node;
        }
    }

    private static bool HasFreeSymbol(ExpressionNode node) => node.TraversePreOrder().OfType<SymbolExpression>().Any(static symbol => !SolverRequest.IsConstantName(symbol.Name));

    private static ExpressionNode RootForEvaluation(ExpressionNode index, ExpressionNode radicand)
    {
        if (index is LiteralExpression { LiteralKind: LiteralKind.Integer, Value: var text } && BigInteger.TryParse(text, out var n) && n > 0)
        {
            if (n == 2) return Fn("sqrt", radicand);
            var exponent = Div(Int(1), index);
            return n.IsEven ? Pow(radicand, exponent) : Mul(Fn("sign", radicand), Pow(Fn("abs", radicand), exponent));
        }
        return Pow(radicand, Div(Int(1), index));
    }

    /// <summary>The residual left minus right at a trial value, or null when the original relation is undefined there.</summary>
    internal static double? Residual(ExpressionNode left, ExpressionNode right, IReadOnlyDictionary<string, ExpressionNode> assignment)
    {
        var l = Number(left, assignment);
        var r = Number(right, assignment);
        return l is null || r is null ? null : l.Value - r.Value;
    }

    internal static double? Number(ExpressionNode expression, IReadOnlyDictionary<string, ExpressionNode> assignment)
    {
        var substituted = SymbolicEngine.Substitute(ForEvaluation(expression), assignment.ToDictionary(p => p.Key, p => ForEvaluation(p.Value)));
        // sign() is not an evaluator function: expand it into an explicit comparison-free form.
        substituted = ExpandSign(substituted);
        try
        {
            var result = Evaluator.Evaluate(substituted, new EvaluationContext(EvaluationIntent.Approximate, DomainPreference: EvaluationDomainPreference.RealOnly));
            if (!result.IsSuccess || result.Value is null) return null;
            if (result.Value.Kind == NumericKind.Complex) return null;
            var value = result.Value.ToDouble();
            return double.IsFinite(value) ? value : null;
        }
        catch (Exception exception) when (exception is ArgumentException or NotSupportedException or InvalidOperationException or ArithmeticException)
        {
            return null;
        }
    }

    private static ExpressionNode ExpandSign(ExpressionNode node)
    {
        switch (node)
        {
            case UnaryExpression unary: return new UnaryExpression(unary.Operator, ExpandSign(unary.Operand));
            case BinaryExpression binary: return new BinaryExpression(binary.Operator, ExpandSign(binary.Left), ExpandSign(binary.Right));
            case FunctionExpression { Name: "sign", Arguments: [var argument] }:
            {
                var inner = ExpandSign(argument);
                var magnitude = Fn("abs", inner);
                var value = Number(inner, new Dictionary<string, ExpressionNode>());
                return value is null ? Div(inner, magnitude) : (value > 0 ? Int(1) : value < 0 ? Int(-1) : Int(0));
            }
            case FunctionExpression function: return new FunctionExpression(function.Name, function.Arguments.Select(ExpandSign));
            default: return node;
        }
    }

    /// <summary>
    /// Checks one candidate against the original equality: exactly when the engine can, otherwise by a residual at double precision.
    /// A candidate outside the real domain is extraneous.
    /// </summary>
    internal static (SolutionVerification Verification, RejectionReason? Rejection, string Detail) CheckCandidate(
        ExpressionNode left, ExpressionNode right, string variable, ExpressionNode value, double? approximation, bool opaque = false)
    {
        if (!opaque)
        {
            var assignment = new Dictionary<string, ExpressionNode> { [variable] = value };
            var check = Verifier.CheckCandidates(Equation(left, right), [assignment])[0];
            if (check.Status == CandidateSolutionStatus.SatisfiesSourceEquation)
                return (SolutionVerification.VerifiedExact, null, check.Evidence);
            if (check.Status == CandidateSolutionStatus.Extraneous && check.Evidence.Contains("domain", StringComparison.OrdinalIgnoreCase))
                return (SolutionVerification.NotChecked, RejectionReason.OutsideDomain, check.Evidence);
            if (check.Status == CandidateSolutionStatus.Extraneous && check.Residual is not null)
                return (SolutionVerification.NotChecked, RejectionReason.FailsOriginalRelation, check.Evidence);
        }

        IReadOnlyDictionary<string, ExpressionNode> trial = opaque && approximation is { } x
            ? new Dictionary<string, ExpressionNode> { [variable] = new NumericValueExpression(NumericValue.Approximate(x)) }
            : new Dictionary<string, ExpressionNode> { [variable] = value };
        var l = Number(left, trial);
        var r = Number(right, trial);
        if (l is null || r is null)
        {
            // Neither the exact check nor the residual could evaluate the relation here, so the value is outside its real domain.
            return (SolutionVerification.NotChecked, RejectionReason.OutsideDomain, "The original relation is undefined at this value.");
        }
        var scale = 1 + Math.Abs(l.Value) + Math.Abs(r.Value);
        return Math.Abs(l.Value - r.Value) <= 1e-8 * scale
            ? (SolutionVerification.VerifiedByResidual, null, "The residual in the original relation is zero within double precision.")
            : (SolutionVerification.NotChecked, RejectionReason.FailsOriginalRelation, "The candidate does not satisfy the original relation.");
    }

    /// <summary>Positive integer square-free decomposition of an integer: value = square^2 * free, trial division bounded.</summary>
    internal static bool TrySquareFree(BigInteger value, out BigInteger square, out BigInteger free)
    {
        square = BigInteger.One;
        free = BigInteger.Abs(value);
        if (free.IsZero) { free = BigInteger.Zero; return true; }
        for (BigInteger p = 2; p * p <= free; p++)
        {
            if (p > 1_000_000) return false;
            var square2 = p * p;
            while ((free % square2).IsZero) { free /= square2; square *= p; }
        }
        return true;
    }

    internal static ImmutableArray<T> Arr<T>(IEnumerable<T> items) => [.. items];
}
