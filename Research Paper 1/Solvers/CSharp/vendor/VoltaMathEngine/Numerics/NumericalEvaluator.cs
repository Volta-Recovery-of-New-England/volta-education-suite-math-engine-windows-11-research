using System.Numerics;
using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Numerics;

public sealed partial class NumericalEvaluator
{
    public EvaluationResult Evaluate(ExpressionNode expression, PrecisionSettings? precision = null)
    {
        var settings = (precision ?? new()).Validate();
        return Evaluate(expression, new EvaluationContext(EvaluationIntent.Exact, settings.Digits, 0, DomainPreference: EvaluationDomainPreference.RealOnly));
    }

    public EvaluationResult Evaluate(ExpressionNode expression, EvaluationContext context)
    {
        ArgumentNullException.ThrowIfNull(expression);
        var validated = (context ?? throw new ArgumentNullException(nameof(context))).Validate();
        var settings = validated.NumericalPrecision;
        try
        {
            var value = EvaluateNode(expression, settings, validated);
            EnsureFinite(value);
            if (validated.Intent == EvaluationIntent.Approximate && value.Exactness == Exactness.Exact)
            {
                var approximate = value.ToDouble();
                if (validated.RequestedPrecision <= 15)
                    approximate = Math.Round(approximate, validated.RequestedPrecision, ToMidpointRounding(validated.Rounding));
                value = NumericValue.Approximate(approximate);
            }
            EnsureFinite(value);
            return EvaluationResult.Success(value, settings, validated, IsBooleanExpression(expression) ? value.ToDouble() != 0 : null);
        }
        catch (DivideByZeroException error) { return EvaluationResult.Failure(NumericFailureKind.DivisionByZero, error.Message, settings, validated); }
        catch (UndefinedEvaluationException error) { return EvaluationResult.Failure(NumericFailureKind.Undefined, error.Message, settings, validated); }
        catch (OverflowException error) { return EvaluationResult.Failure(NumericFailureKind.Overflow, error.Message, settings, validated); }
        catch (ArgumentException error) { return EvaluationResult.Failure(NumericFailureKind.Domain, error.Message, settings, validated); }
        catch (InvalidOperationException error) { return EvaluationResult.Failure(NumericFailureKind.Domain, error.Message, settings, validated); }
        catch (NotSupportedException error) { return EvaluationResult.Failure(NumericFailureKind.Unsupported, error.Message, settings, validated); }
    }

    private static MidpointRounding ToMidpointRounding(RoundingPolicy policy) => policy switch
    {
        RoundingPolicy.ToEven => MidpointRounding.ToEven,
        RoundingPolicy.AwayFromZero => MidpointRounding.AwayFromZero,
        RoundingPolicy.TowardZero => MidpointRounding.ToZero,
        _ => throw new ArgumentOutOfRangeException(nameof(policy))
    };

    private static void EnsureFinite(NumericValue value)
    {
        if (value.Exactness == Exactness.Exact && value.Kind != NumericKind.Complex) return;
        var finite = value.Kind == NumericKind.Complex
            ? double.IsFinite(value.ComplexValue.Real) && double.IsFinite(value.ComplexValue.Imaginary)
            : double.IsFinite(value.ToDouble());
        if (!finite) throw new OverflowException("The evaluation produced a non-finite numeric result.");
    }

    /// <summary>A decimal typed as digits is the exact fraction it names, so 0.1 + 0.2 is 3/10 and not the nearest binary fractions added.</summary>
    private static NumericValue DecimalLiteral(string text)
    {
        var plain = text.Trim();
        var negative = plain.StartsWith('-');
        if (negative) plain = plain[1..];
        // Exponent notation (1E-09) names an exact fraction too: the mantissa's digits times a power of ten.
        var exponent = 0;
        var marker = plain.IndexOfAny(['e', 'E']);
        if (marker > 0 && int.TryParse(plain[(marker + 1)..], System.Globalization.NumberStyles.AllowLeadingSign, System.Globalization.CultureInfo.InvariantCulture, out var power) && Math.Abs(power) <= 4000)
        {
            exponent = power;
            plain = plain[..marker];
        }
        var point = plain.IndexOf('.');
        var digits = point < 0 ? plain : plain.Remove(point, 1);
        if (digits.Length == 0 || !digits.All(char.IsAsciiDigit))
            return NumericValue.Approximate(double.Parse(text, System.Globalization.CultureInfo.InvariantCulture));
        var scale = (point < 0 ? 0 : plain.Length - point - 1) - exponent;
        var numerator = BigInteger.Parse(digits, System.Globalization.CultureInfo.InvariantCulture);
        if (scale < 0) { numerator *= BigInteger.Pow(10, -scale); scale = 0; }
        return NumericValue.Rational(new Rational(negative ? -numerator : numerator, BigInteger.Pow(10, scale)));
    }

    private static NumericValue EvaluateNode(ExpressionNode node, PrecisionSettings precision, EvaluationContext context) => node switch
    {
        NumericValueExpression value => value.Value,
        LiteralExpression literal when literal.LiteralKind == LiteralKind.Boolean => NumericValue.Integer(bool.Parse(literal.Value) ? 1 : 0),
        LiteralExpression literal when literal.LiteralKind == LiteralKind.Integer => NumericValue.Integer(BigInteger.Parse(literal.Value)),
        LiteralExpression literal when literal.LiteralKind == LiteralKind.Decimal => DecimalLiteral(literal.Value),
        NamedConstantExpression constant when constant.ConstantName.Equals("pi", StringComparison.OrdinalIgnoreCase) => NumericValue.Approximate(Math.PI),
        NamedConstantExpression constant when constant.ConstantName.Equals("e", StringComparison.OrdinalIgnoreCase) => NumericValue.Approximate(Math.E),
        SymbolExpression symbol when symbol.Name.Equals("pi", StringComparison.OrdinalIgnoreCase) => NumericValue.Approximate(Math.PI),
        SymbolExpression symbol when symbol.Name == "e" => NumericValue.Approximate(Math.E),
        SymbolExpression symbol when symbol.Name == "tau" => NumericValue.Approximate(2 * Math.PI),
        SymbolExpression symbol when symbol.Name == "euler_gamma" => NumericValue.Approximate(EulerMascheroni),
        SymbolExpression symbol when symbol.Name.Equals("i", StringComparison.OrdinalIgnoreCase) && context.DomainPreference != EvaluationDomainPreference.RealOnly => NumericValue.Complex(Complex.ImaginaryOne, Exactness.Exact),
        BoundExpression bound when TryEvaluateSeries(bound, precision, context, out var series) => series,
        _ when StructuralProviders.Required(node) is { } provider => throw new ProviderUnavailableException(provider),
        PiecewiseExpression piecewise => EvaluatePiecewise(piecewise, precision, context),
        BinaryExpression binary when binary.Operator is "and" or "&&" or "or" or "||" => EvaluateLogical(binary, precision, context),
        UnaryExpression unary when unary.Operator is "!" or "not" => EvaluateLogical(unary, precision, context),
        BinaryExpression binary when TryWithoutCancellation(binary, precision, context, out var stable) => stable,
        BinaryExpression binary => Apply(binary.Operator, EvaluateNode(binary.Left, precision, context), EvaluateNode(binary.Right, precision, context), context),
        UnaryExpression unary when unary.Operator == "-" => Negate(EvaluateNode(unary.Operand, precision, context)),
        FunctionExpression function => ApplyFunction(function, precision, context),
        _ => throw new NotSupportedException("The expression is not supported by the numerical evaluator.")
    };

    /// <summary>The Euler-Mascheroni constant, 0.57721566490153286060651209..., as the nearest double.</summary>
    private const double EulerMascheroni = 0.57721566490153286060651209008;

    private static NumericValue EvaluatePiecewise(PiecewiseExpression piecewise, PrecisionSettings precision, EvaluationContext context)
    {
        foreach (var branch in piecewise.Branches)
        {
            if (EvaluateCondition(branch.Condition, precision, context) == true) return EvaluateNode(branch.Value, precision, context);
        }
        return piecewise.Otherwise is null ? throw new ArgumentException("No piecewise branch applies to the supplied value.") : EvaluateNode(piecewise.Otherwise, precision, context);
    }

    private static NumericValue EvaluateLogical(ExpressionNode expression, PrecisionSettings precision, EvaluationContext context)
    {
        var value = EvaluateCondition(expression, precision, context);
        return value is bool result ? NumericValue.Integer(result ? 1 : 0) : throw new UndefinedEvaluationException("The logical expression could not be resolved.");
    }

    private static bool? EvaluateCondition(ExpressionNode expression, PrecisionSettings precision, EvaluationContext context)
    {
        if (expression is LiteralExpression { LiteralKind: LiteralKind.Boolean, Value: var literal }) return bool.Parse(literal);
        if (expression is UnaryExpression { Operator: "!" or "not", Operand: var operand }) return EvaluateCondition(operand, precision, context) is bool value ? !value : null;
        if (expression is BinaryExpression logicalAnd && logicalAnd.Operator is ("and" or "&&"))
        {
            var a = EvaluateCondition(logicalAnd.Left, precision, context); var b = EvaluateCondition(logicalAnd.Right, precision, context);
            return a == false || b == false ? false : a == true && b == true ? true : null;
        }
        if (expression is BinaryExpression logicalOr && logicalOr.Operator is ("or" or "||"))
        {
            var a = EvaluateCondition(logicalOr.Left, precision, context); var b = EvaluateCondition(logicalOr.Right, precision, context);
            return a == true || b == true ? true : a == false && b == false ? false : null;
        }
        if (expression is BinaryExpression comparison && comparison.Operator is "=" or "==" or "!=" or "<" or "<=" or ">" or ">=")
        {
            var leftValue = EvaluateNode(comparison.Left, precision, context); var rightValue = EvaluateNode(comparison.Right, precision, context);
            if (comparison.Operator is "=" or "==") return AreEqual(leftValue, rightValue);
            if (comparison.Operator == "!=") return !AreEqual(leftValue, rightValue);
            var comparisonResult = CompareOrdered(leftValue, rightValue);
            return comparison.Operator switch { "<" => comparisonResult < 0, "<=" => comparisonResult <= 0, ">" => comparisonResult > 0, ">=" => comparisonResult >= 0, _ => null };
        }
        return null;
    }

    private static bool IsBooleanExpression(ExpressionNode expression) => expression switch
    {
        LiteralExpression { LiteralKind: LiteralKind.Boolean } => true,
        UnaryExpression { Operator: "!" or "not" } => true,
        BinaryExpression { Operator: "=" or "==" or "!=" or "<" or "<=" or ">" or ">=" or "and" or "&&" or "or" or "||" } => true,
        _ => false
    };

    private static NumericValue Remainder(NumericValue left, NumericValue right, EvaluationContext context)
    {
        if (!context.PercentIsRemainder) throw new ArgumentException("A percent sign between two numbers is a remainder. Choose remainder for the percent sign in the Math settings to use it that way.");
        if (left.Kind == NumericKind.Complex || right.Kind == NumericKind.Complex) throw new ArgumentException("A remainder needs real numbers.");
        if (right.ToDouble() == 0) throw new DivideByZeroException("A value cannot be divided by zero.");
        return left.Kind == NumericKind.Integer && right.Kind == NumericKind.Integer
            ? NumericValue.Integer(System.Numerics.BigInteger.Remainder(left.IntegerValue, right.IntegerValue))
            : NumericValue.Approximate(left.ToDouble() % right.ToDouble());
    }

    private static NumericValue Apply(string op, NumericValue left, NumericValue right, EvaluationContext context) => op switch
    {
        "+" => NumericOperations.Add(left, right),
        "-" => NumericOperations.Subtract(left, right),
        "*" => NumericOperations.Multiply(left, right),
        "/" => NumericOperations.Divide(left, right),
        "%" => Remainder(left, right, context),
        "^" when left.Kind != NumericKind.Complex && right.Kind != NumericKind.Complex && IsZero(left) && right.ToDouble() < 0 => throw new DivideByZeroException("Zero cannot be raised to a negative power."),
        "^" when right.Kind == NumericKind.Integer && left.Kind == NumericKind.Complex => PowerComplex(left, right.IntegerValue),
        "^" when right.Kind == NumericKind.Integer && right.IntegerValue >= int.MinValue && right.IntegerValue <= int.MaxValue => PowerValue(left, (int)right.IntegerValue),
        "^" when right.Kind == NumericKind.Rational && left.Kind is NumericKind.Integer or NumericKind.Rational && left.ToDouble() >= 0 && ExactRationalPower(left, right.RationalValue) is { } exactPower => exactPower,
        "^" when context.DomainPreference == EvaluationDomainPreference.RealOnly && left.Kind != NumericKind.Complex && left.ToDouble() < 0 && IsIntegerValued(right) => NumericValue.Approximate(Math.Pow(left.ToDouble(), right.ToDouble())),
        "^" when context.DomainPreference == EvaluationDomainPreference.RealOnly && left.ToDouble() < 0 => throw new ArgumentException("A negative base with a non-integer exponent is outside the real domain."),
        "^" when context.DomainPreference != EvaluationDomainPreference.RealOnly && context.BranchConvention == ComplexBranchConvention.Principal && (left.Kind == NumericKind.Complex || right.Kind == NumericKind.Complex || left.ToDouble() < 0) => NumericValue.Complex(Complex.Pow(ToComplex(left), ToComplex(right))),
        "^" => NumericValue.Approximate(Math.Pow(left.ToDouble(), right.ToDouble())),
        "=" or "==" => NumericValue.Integer(AreEqual(left, right) ? 1 : 0),
        "!=" => NumericValue.Integer(AreEqual(left, right) ? 0 : 1),
        "<" => NumericValue.Integer(CompareOrdered(left, right) < 0 ? 1 : 0),
        "<=" => NumericValue.Integer(CompareOrdered(left, right) <= 0 ? 1 : 0),
        ">" => NumericValue.Integer(CompareOrdered(left, right) > 0 ? 1 : 0),
        ">=" => NumericValue.Integer(CompareOrdered(left, right) >= 0 ? 1 : 0),
        _ => throw new NotSupportedException($"Operator '{op}' is not supported.")
    };

    private static NumericValue Negate(NumericValue value) => value.Kind switch { NumericKind.Integer => NumericValue.Integer(-value.IntegerValue), NumericKind.Rational => NumericValue.Rational(-value.RationalValue), NumericKind.Approximate => NumericValue.Approximate(-value.ApproximateValue), _ => NumericValue.Complex(-value.ComplexValue, value.Exactness) };
    private static bool IsZero(NumericValue value) => value.Kind switch
    {
        NumericKind.Integer => value.IntegerValue.IsZero,
        NumericKind.Rational => value.RationalValue.Numerator.IsZero,
        NumericKind.Approximate => value.ApproximateValue == 0,
        _ => false
    };
    private static NumericValue PowerComplex(NumericValue value, BigInteger exponent)
    {
        if (exponent < 0 || exponent > int.MaxValue) return NumericValue.Complex(Complex.Pow(value.ComplexValue, new Complex((double)exponent, 0)));
        var result = NumericValue.Complex(Complex.One, value.Exactness);
        for (var index = 0; index < (int)exponent; index++) result = NumericOperations.Multiply(result, value);
        return result;
    }
    private static Rational Power(NumericValue value, int exponent)
    {
        var baseValue = value.Kind == NumericKind.Integer ? new Rational(value.IntegerValue, 1) : value.RationalValue;
        var result = Rational.One;
        var factor = baseValue;
        var magnitude = exponent < 0 ? -(long)exponent : exponent;
        while (magnitude > 0)
        {
            if ((magnitude & 1) != 0) result *= factor;
            magnitude >>= 1;
            if (magnitude > 0) factor *= factor;
        }
        return exponent < 0 ? Rational.One / result : result;
    }
    private static NumericValue PowerValue(NumericValue value, int exponent) => value.Kind == NumericKind.Approximate
        ? NumericValue.Approximate(Math.Pow(value.ApproximateValue, exponent))
        : NumericValue.Rational(Power(value, exponent));
    private static NumericValue ApplyFunction(FunctionExpression function, PrecisionSettings precision, EvaluationContext context)
    {
        if (function.Name.Equals("min", StringComparison.OrdinalIgnoreCase) || function.Name.Equals("max", StringComparison.OrdinalIgnoreCase))
        {
            if (function.Arguments.Length < 2) throw new ArgumentException($"{function.Name} requires at least two arguments.");
            var values = function.Arguments.Select(argument => EvaluateNode(argument, precision, context)).ToArray();
            if (values.Any(value => value.Kind == NumericKind.Complex)) throw new ArgumentException($"{function.Name} requires real arguments.");
            var wantsMinimum = function.Name.Equals("min", StringComparison.OrdinalIgnoreCase);
            return values.Aggregate((best, next) =>
            {
                var order = CompareReal(next, best);
                return wantsMinimum ? (order < 0 ? next : best) : (order > 0 ? next : best);
            });
        }
        if (function.Name.Equals("log", StringComparison.OrdinalIgnoreCase) && function.Arguments.Length == 2)
        {
            var number = EvaluateNode(function.Arguments[0], precision, context);
            var logBase = EvaluateNode(function.Arguments[1], precision, context);
            if (number.Kind == NumericKind.Complex || logBase.Kind == NumericKind.Complex) throw new ArgumentException("log requires real arguments.");
            var (operand, radix) = (number.ToDouble(), logBase.ToDouble());
            if (radix <= 0 || radix == 1) throw new UndefinedEvaluationException("A logarithm needs a positive base other than 1.");
            if (operand <= 0) throw new UndefinedEvaluationException("A non-positive logarithm argument is undefined.");
            var quotient = radix == 10 ? Math.Log10(operand) : radix == 2 ? Math.Log2(operand) : Math.Log(operand) / Math.Log(radix);
            var nearest = Math.Round(quotient);
            return NumericValue.Approximate(Math.Abs(quotient - nearest) < 1e-12 * Math.Max(1, Math.Abs(nearest)) ? nearest : quotient);
        }
        if (function.Name.ToLowerInvariant() is "beta" or "spbeta" && function.Arguments.Length == 2)
        {
            var first = EvaluateNode(function.Arguments[0], precision, context);
            var second = EvaluateNode(function.Arguments[1], precision, context);
            if (first.Kind == NumericKind.Complex || second.Kind == NumericKind.Complex) throw new ArgumentException("beta requires real arguments.");
            var betaValue = SpecialFunctions.RealSpecialFunctions.Beta(first.ToDouble(), second.ToDouble());
            if (!double.IsFinite(betaValue)) throw new UndefinedEvaluationException("beta is undefined at this point.");
            return NumericValue.Approximate(betaValue);
        }
        if (function.Arguments.Length == 2 && function.Name.ToLowerInvariant() is "root" or "binomial" or "ncr" or "comb" or "npr" or "perm" or "hypot" or "atan2")
            return ApplyTwoArgument(function, precision, context);
        if (function.Name.ToLowerInvariant() is "hypot" or "atan2") throw new ArgumentException($"{function.Name} requires two arguments.");
        if (function.Arguments.Length != 1) throw new ArgumentException("Only single-argument functions are supported.");
        var argument = EvaluateNode(function.Arguments[0], precision, context);
        if (AliasedFunctionName(function.Name) is { } canonicalName) function = new FunctionExpression(canonicalName, function.Arguments);
        if (function.Name.ToLowerInvariant() is "cbrt")
            return RealRoot(3, argument);
        if (function.Name.ToLowerInvariant() is "factorial" or "fact")
            return Factorial(argument);
        if (function.Name.ToLowerInvariant() is "arg" && argument.Kind != NumericKind.Complex)
            argument = NumericValue.Complex(ToComplex(argument), Exactness.Exact);
        else if (function.Name.ToLowerInvariant() is "re" or "im" or "conj" && argument.Kind != NumericKind.Complex && context.DomainPreference != EvaluationDomainPreference.RealOnly)
            argument = NumericValue.Complex(ToComplex(argument), Exactness.Exact);
        if (argument.Kind == NumericKind.Complex && function.Name.ToLowerInvariant() is "re" or "im" or "conj" or "arg")
        {
            var z = argument.ComplexValue;
            if (function.Name.Equals("arg", StringComparison.OrdinalIgnoreCase) && z.Real == 0 && z.Imaginary == 0)
                throw new UndefinedEvaluationException("The argument of zero is undefined.");
            return function.Name.ToLowerInvariant() switch
            {
                "re" => NumericValue.Approximate(z.Real),
                "im" => NumericValue.Approximate(z.Imaginary),
                "arg" => NumericValue.Approximate(ConvertAngleFromRadians(PrincipalArgument(z), context.AngleUnit)),
                _ => NumericValue.Complex(Complex.Conjugate(z), argument.Exactness)
            };
        }
        if (function.Name.Equals("sqrt", StringComparison.OrdinalIgnoreCase) && ExactSquareRoot(argument) is { } exactRoot)
            return exactRoot;
        if (function.Name.ToLowerInvariant() is "sin" or "cos" or "tan" or "sec" or "csc" or "cot" && argument.Kind != NumericKind.Complex && ExactTrigonometry(function.Name.ToLowerInvariant(), argument.ToDouble(), context.AngleUnit) is { } exactTrigonometry)
            return exactTrigonometry;
        var rounding = function.Name.ToLowerInvariant();
        if (rounding is "floor" or "ceil" or "round" or "sign")
        {
            if (argument.Kind == NumericKind.Complex) throw new ArgumentException($"{function.Name} requires a real argument.");
            return ApplyRounding(rounding, argument);
        }
        if (function.Name.Equals("exp", StringComparison.OrdinalIgnoreCase) && argument.Kind != NumericKind.Complex)
            return NumericValue.Approximate(Math.Exp(argument.ToDouble()));
        if (function.Name.Equals("log", StringComparison.OrdinalIgnoreCase) && context.CommonLogarithm)
            function = new FunctionExpression("log10", function.Arguments);
        else if (function.Name.Equals("ln", StringComparison.OrdinalIgnoreCase))
            function = new FunctionExpression("log", function.Arguments);
        if (function.Name.Equals("log2", StringComparison.OrdinalIgnoreCase) || function.Name.Equals("log10", StringComparison.OrdinalIgnoreCase))
        {
            if (argument.Kind == NumericKind.Complex) throw new ArgumentException($"{function.Name} requires a real argument.");
            var logValue = argument.ToDouble();
            if (logValue < 0) throw new ArgumentException("A negative logarithm argument is outside the real domain.");
            if (logValue == 0) throw new UndefinedEvaluationException("A non-positive logarithm argument is undefined.");
            var logBase = function.Name.Equals("log2", StringComparison.OrdinalIgnoreCase) ? 2d : 10d;
            var exactPower = Math.Round(Math.Log(logValue, logBase));
            return NumericValue.Approximate(Math.Abs(Math.Pow(logBase, exactPower) - logValue) < 1e-12 * Math.Max(1, logValue) ? exactPower : Math.Log(logValue, logBase));
        }
        if (function.Name.ToLowerInvariant() is "lgamma" or "splgamma" or "digamma" or "spdigamma")
        {
            if (argument.Kind == NumericKind.Complex) throw new ArgumentException($"{function.Name} requires a real argument.");
            var wanted = function.Name.ToLowerInvariant();
            var realValue = wanted.EndsWith("lgamma", StringComparison.Ordinal) ? SpecialFunctions.RealSpecialFunctions.LogGamma(argument.ToDouble()) : SpecialFunctions.RealSpecialFunctions.Digamma(argument.ToDouble());
            if (!double.IsFinite(realValue)) throw new UndefinedEvaluationException($"{function.Name} is undefined at this point.");
            return NumericValue.Approximate(realValue);
        }
        if (function.Name.ToLowerInvariant() is "gamma" or "spgamma" or "erf" or "erfc" or "zeta")
        {
            var special = function.Name.ToLowerInvariant() switch
            {
                "erf" => ComplexSpecialFunctions.Erf(ToComplex(argument)),
                "erfc" => ComplexSpecialFunctions.Erfc(ToComplex(argument)),
                "zeta" => ComplexSpecialFunctions.Zeta(ToComplex(argument)),
                _ => ComplexSpecialFunctions.Gamma(ToComplex(argument))
            };
            if (double.IsNaN(special.Real) || double.IsNaN(special.Imaginary)) throw new UndefinedEvaluationException($"{function.Name} is undefined at this point.");
            return argument.Kind == NumericKind.Complex || Math.Abs(special.Imaginary) > 1e-12 * Math.Max(1, Math.Abs(special.Real)) ? NumericValue.Complex(special) : NumericValue.Approximate(special.Real);
        }
        if (function.Name.Equals("abs", StringComparison.OrdinalIgnoreCase))
        {
            if (argument.Kind == NumericKind.Integer) return NumericValue.Integer(System.Numerics.BigInteger.Abs(argument.IntegerValue));
            if (argument.Kind == NumericKind.Rational) return NumericValue.Rational(argument.RationalValue.Numerator.Sign < 0 ? -argument.RationalValue : argument.RationalValue);
            if (argument.Kind == NumericKind.Complex) return NumericValue.Approximate(System.Numerics.Complex.Abs(argument.ComplexValue));
            return NumericValue.Approximate(Math.Abs(argument.ApproximateValue));
        }
        if (function.Name.Equals("log", StringComparison.OrdinalIgnoreCase) && context.DomainPreference != EvaluationDomainPreference.RealOnly && context.BranchConvention == ComplexBranchConvention.Principal && (argument.Kind == NumericKind.Complex || argument.ToDouble() < 0))
            return NumericValue.Complex(Complex.Log(ToComplex(argument)));
        if (function.Name.Equals("sqrt", StringComparison.OrdinalIgnoreCase) && argument.Kind == NumericKind.Complex)
            return NumericValue.Complex(Complex.Sqrt(argument.ComplexValue));
        if (function.Name.Equals("sqrt", StringComparison.OrdinalIgnoreCase) && context.DomainPreference != EvaluationDomainPreference.RealOnly && argument.ToDouble() < 0)
            return NumericValue.Complex(Complex.Sqrt(new Complex(argument.ToDouble(), 0)));
        if (argument.Kind == NumericKind.Complex && context.BranchConvention == ComplexBranchConvention.Principal)
            return ApplyComplexFunction(function.Name, argument.ComplexValue, context.AngleUnit);
        if (function.Name.Equals("asin", StringComparison.OrdinalIgnoreCase) && argument.ToDouble() is < -1 or > 1)
            return context.DomainPreference == EvaluationDomainPreference.RealOnly
                ? throw new ArgumentException("Inverse sine requires a real value between −1 and 1.")
                : ApplyComplexFunction(function.Name, new Complex(argument.ToDouble(), 0), context.AngleUnit);
        if (function.Name.Equals("acos", StringComparison.OrdinalIgnoreCase) && argument.ToDouble() is < -1 or > 1)
            return context.DomainPreference == EvaluationDomainPreference.RealOnly
                ? throw new ArgumentException("Inverse cosine requires a real value between −1 and 1.")
                : ApplyComplexFunction(function.Name, new Complex(argument.ToDouble(), 0), context.AngleUnit);
        // ln of an exact number near 1: the gap to 1 is exact, so ln(1 + 1e-9) keeps all its digits instead of the rounding error of 1 + 1e-9.
        if (function.Name.Equals("log", StringComparison.OrdinalIgnoreCase) && argument.Kind == NumericKind.Rational
            && NumericOperations.Subtract(argument, NumericValue.Integer(1)).ToDouble() is var gapToOne && Math.Abs(gapToOne) < 0.5)
            return NumericValue.Approximate(Log1P(gapToOne));
        var value = argument.ToDouble();
        var radians = context.AngleUnit switch
        {
            AngleUnit.Radians => value,
            AngleUnit.Degrees => value * Math.PI / 180,
            AngleUnit.Gradians => value * Math.PI / 200,
            _ => throw new ArgumentOutOfRangeException(nameof(context))
        };
        var result = function.Name.ToLowerInvariant() switch
        {
            "sin" => Math.Sin(radians),
            "cos" => Math.Cos(radians),
            "tan" => Math.Tan(radians),
            "sec" => 1 / Math.Cos(radians),
            "csc" => 1 / Math.Sin(radians),
            "cot" => 1 / Math.Tan(radians),
            "asin" when value is >= -1 and <= 1 => ConvertAngleFromRadians(Math.Asin(value), context.AngleUnit),
            "acos" when value is >= -1 and <= 1 => ConvertAngleFromRadians(Math.Acos(value), context.AngleUnit),
            "atan" => ConvertAngleFromRadians(Math.Atan(value), context.AngleUnit),
            "sinh" => Math.Sinh(value),
            "cosh" => Math.Cosh(value),
            "tanh" => Math.Tanh(value),
            "asinh" => Math.Asinh(value),
            "acosh" when value >= 1 => Math.Acosh(value),
            "acosh" => throw new ArgumentException("Inverse hyperbolic cosine requires a real value of at least 1."),
            "atanh" when value > -1 && value < 1 => Math.Atanh(value),
            "atanh" => throw new ArgumentException("Inverse hyperbolic tangent requires a real value between −1 and 1."),
            "log" when value > 0 => Math.Log(value),
            "log" when value < 0 => throw new ArgumentException("A negative logarithm argument is outside the real domain."),
            "log" => throw new UndefinedEvaluationException("A non-positive logarithm argument is undefined."),
            "sqrt" when value >= 0 => Math.Sqrt(value),
            "sqrt" => throw new ArgumentException("Square root requires a non-negative real value."),
            _ => throw new NotSupportedException($"Function '{function.Name}' is not supported.")
        };
        return NumericValue.Approximate(result);
    }

    private static string? AliasedFunctionName(string name) => name.ToLowerInvariant() switch
    {
        "arcsin" => "asin", "arccos" => "acos", "arctan" => "atan",
        "arcsinh" => "asinh", "arccosh" => "acosh", "arctanh" => "atanh",
        "real" => "re", "imag" => "im", "conjugate" => "conj", "angle" => "arg",
        _ => null
    };

    /// <summary>
    /// The square root of a whole number or fraction whose top and bottom are both perfect squares is exact, so sqrt(25) is 5 and sqrt(9/4) is 3/2
    /// rather than a decimal. Any other argument returns null and is evaluated as before.
    /// </summary>
    private static NumericValue? ExactSquareRoot(NumericValue argument)
        => argument.Kind is NumericKind.Integer or NumericKind.Rational && argument.ToDouble() >= 0 && RealRoot(2, argument) is { Exactness: Exactness.Exact } root ? root : null;

    /// <summary>
    /// A non-negative exact base to a fractional power is exact when the root it calls for is, so 25^(1/2) is 5 and 8^(2/3) is 4. Null otherwise, and
    /// the power is evaluated as before.
    /// </summary>
    private static NumericValue? ExactRationalPower(NumericValue left, Rational exponent)
    {
        if (exponent.Denominator > 1000 || BigInteger.Abs(exponent.Numerator) > int.MaxValue) return null;
        return RealRoot((int)exponent.Denominator, left) is { Exactness: Exactness.Exact } root ? PowerValue(root, (int)exponent.Numerator) : null;
    }

    /// <summary>sin, cos, tan and their reciprocals at a whole multiple of a quarter turn are exact, so sin(pi) is 0 and tan(pi/2) is undefined rather than float noise.</summary>
    private static NumericValue? ExactTrigonometry(string name, double angle, AngleUnit unit)
    {
        var quarterTurns = unit switch { AngleUnit.Degrees => angle / 90, AngleUnit.Gradians => angle / 100, _ => angle / (Math.PI / 2) };
        var nearest = Math.Round(quarterTurns);
        if (!double.IsFinite(quarterTurns) || Math.Abs(nearest) > 1e9 || Math.Abs(quarterTurns - nearest) > 1e-12 * Math.Max(1, Math.Abs(nearest))) return null;
        // Near zero there is no rounding noise to remove: sin(1e-13) is 1e-13, not 0, and sin x / x near x = 0 depends on it.
        if (nearest == 0 && angle != 0) return null;
        var phase = (int)(((long)nearest % 4 + 4) % 4);
        int[] sine = [0, 1, 0, -1];
        int[] cosine = [1, 0, -1, 0];
        var (sin, cos) = (sine[phase], cosine[phase]);
        NumericValue Reciprocal(int value) => value == 0 ? throw new UndefinedEvaluationException($"{name} is undefined at this angle.") : NumericValue.Integer(value);
        return name switch
        {
            "sin" => NumericValue.Integer(sin),
            "cos" => NumericValue.Integer(cos),
            "tan" => cos == 0 ? throw new UndefinedEvaluationException("tan is undefined at odd multiples of a quarter turn.") : NumericValue.Integer(0),
            "sec" => Reciprocal(cos),
            "csc" => Reciprocal(sin),
            _ => sin == 0 ? throw new UndefinedEvaluationException("cot is undefined at multiples of a half turn.") : NumericValue.Integer(0)
        };
    }

    private static NumericValue ApplyTwoArgument(FunctionExpression function, PrecisionSettings precision, EvaluationContext context)
    {
        var first = EvaluateNode(function.Arguments[0], precision, context);
        var second = EvaluateNode(function.Arguments[1], precision, context);
        if (first.Kind == NumericKind.Complex || second.Kind == NumericKind.Complex) throw new ArgumentException($"{function.Name} requires real arguments.");
        var name = function.Name.ToLowerInvariant();
        if (name == "root")
        {
            if (first.Kind != NumericKind.Integer || first.IntegerValue < 1 || first.IntegerValue > 1000) throw new ArgumentException("root needs a whole degree of at least 1.");
            return RealRoot((int)first.IntegerValue, second);
        }
        if (name == "hypot") return Hypotenuse(first, second);
        if (name == "atan2")
        {
            if (first.ToDouble() == 0 && second.ToDouble() == 0) throw new UndefinedEvaluationException("atan2(0, 0) is undefined because the point is the origin.");
            return NumericValue.Approximate(ConvertAngleFromRadians(Math.Atan2(first.ToDouble(), second.ToDouble()), context.AngleUnit));
        }
        if (first.Kind != NumericKind.Integer || second.Kind != NumericKind.Integer) throw new ArgumentException($"{function.Name} needs whole-number arguments.");
        var (n, k) = (first.IntegerValue, second.IntegerValue);
        if (n < 0 || k < 0 || k > n) throw new ArgumentException($"{function.Name} needs 0 <= k <= n.");
        if (n > 5000) throw new ArgumentException($"{function.Name} is limited to n of at most 5000.");
        var arrangements = BigInteger.One;
        for (var step = 0; step < (int)k; step++) arrangements *= n - step;
        if (name is "npr" or "perm") return NumericValue.Integer(arrangements);
        var divisor = BigInteger.One;
        for (var step = 2; step <= (int)k; step++) divisor *= step;
        return NumericValue.Integer(arrangements / divisor);
    }

    /// <summary>The argument in (-pi, pi]. A negative real axis is pi even when the imaginary part is a signed zero.</summary>
    private static double PrincipalArgument(Complex z) => z.Imaginary == 0 ? (z.Real < 0 ? Math.PI : 0) : z.Phase;

    /// <summary>sqrt(x^2 + y^2) without squaring a large or small value on its own. A perfect square of exact values stays exact, so hypot(3, 4) is 5.</summary>
    private static NumericValue Hypotenuse(NumericValue first, NumericValue second)
    {
        if (first.Exactness == Exactness.Exact && second.Exactness == Exactness.Exact)
        {
            var sum = NumericOperations.Add(NumericOperations.Multiply(first, first), NumericOperations.Multiply(second, second));
            var root = RealRoot(2, sum);
            if (root.Exactness == Exactness.Exact) return root;
        }
        double x = Math.Abs(first.ToDouble()), y = Math.Abs(second.ToDouble());
        var (large, small) = x >= y ? (x, y) : (y, x);
        if (large == 0) return NumericValue.Integer(0);
        var ratio = small / large;
        return NumericValue.Approximate(large * Math.Sqrt(1 + ratio * ratio));
    }

    private static NumericValue Factorial(NumericValue argument)
    {
        if (argument.Kind != NumericKind.Integer) throw new ArgumentException("factorial needs a whole number. Use gamma(x + 1) for other values.");
        if (argument.IntegerValue < 0) throw new UndefinedEvaluationException("factorial is undefined for negative numbers.");
        if (argument.IntegerValue > 5000) throw new ArgumentException("factorial is limited to n of at most 5000.");
        var result = BigInteger.One;
        for (var step = 2; step <= (int)argument.IntegerValue; step++) result *= step;
        return NumericValue.Integer(result);
    }

    /// <summary>The real nth root: an odd degree of a negative number is negative, an even degree is outside the real domain, and a perfect power stays an exact integer or fraction.</summary>
    private static NumericValue RealRoot(int degree, NumericValue radicand)
    {
        if (radicand.Kind == NumericKind.Complex) throw new ArgumentException("root requires a real argument.");
        var negative = radicand.ToDouble() < 0;
        if (negative && degree % 2 == 0) throw new ArgumentException("An even root of a negative number is outside the real domain.");
        if (radicand.Kind is NumericKind.Integer or NumericKind.Rational)
        {
            var rational = radicand.Kind == NumericKind.Integer ? new Rational(radicand.IntegerValue, 1) : radicand.RationalValue;
            var numerator = ExactRoot(BigInteger.Abs(rational.Numerator), degree);
            var denominator = ExactRoot(rational.Denominator, degree);
            if (numerator is { } top && denominator is { } bottom) return NumericValue.Rational(new Rational(negative ? -top : top, bottom));
        }
        var magnitude = Math.Pow(Math.Abs(radicand.ToDouble()), 1.0 / degree);
        return NumericValue.Approximate(negative ? -magnitude : magnitude);
    }

    /// <summary>The whole-number root of a whole number when it has one, found with integer arithmetic so it is exact at any size.</summary>
    private static BigInteger? ExactRoot(BigInteger value, int degree)
    {
        if (value.IsZero || value.IsOne) return value;
        var root = SpecialFunctions.Named.FixedMath.IRoot(value, degree);
        return BigInteger.Pow(root, degree) == value ? root : null;
    }

    private static NumericValue ApplyRounding(string kind, NumericValue argument)
    {
        if (kind == "sign")
        {
            return argument.Kind switch
            {
                NumericKind.Integer => NumericValue.Integer(argument.IntegerValue.Sign),
                NumericKind.Rational => NumericValue.Integer(argument.RationalValue.Numerator.Sign),
                _ => NumericValue.Integer(Math.Sign(argument.ToDouble()))
            };
        }
        if (argument.Kind == NumericKind.Integer) return argument;
        if (argument.Kind == NumericKind.Rational)
        {
            var numerator = argument.RationalValue.Numerator; var denominator = argument.RationalValue.Denominator;
            var floor = BigInteger.Divide(numerator - (numerator.Sign < 0 ? denominator - 1 : 0), denominator);
            if (kind == "floor") return NumericValue.Integer(floor);
            if (kind == "ceil") return NumericValue.Integer(floor + 1);
            var twice = numerator * 2 + denominator * (numerator.Sign < 0 ? -1 : 1);
            return NumericValue.Integer(BigInteger.Divide(twice, denominator * 2));
        }
        var value = argument.ApproximateValue;
        var result = kind switch { "floor" => Math.Floor(value), "ceil" => Math.Ceiling(value), _ => Math.Round(value, MidpointRounding.AwayFromZero) };
        return double.IsFinite(result) && Math.Abs(result) < 1e15 ? NumericValue.Integer(new BigInteger(result)) : NumericValue.Approximate(result);
    }

    private static double ConvertAngleFromRadians(double radians, AngleUnit unit) => unit switch
    {
        AngleUnit.Radians => radians,
        AngleUnit.Degrees => radians * 180 / Math.PI,
        AngleUnit.Gradians => radians * 200 / Math.PI,
        _ => throw new ArgumentOutOfRangeException(nameof(unit))
    };

    private static bool IsIntegerValued(NumericValue value) => value.Kind switch
    {
        NumericKind.Integer => true,
        NumericKind.Rational => value.RationalValue.Denominator == BigInteger.One,
        NumericKind.Approximate => double.IsFinite(value.ApproximateValue) && Math.Truncate(value.ApproximateValue) == value.ApproximateValue,
        _ => false
    };

    private static NumericValue ApplyComplexFunction(string name, Complex value, AngleUnit unit)
    {
        var radians = ConvertAngleToRadians(value, unit);
        var result = name.ToLowerInvariant() switch
        {
            "sin" => Complex.Sin(radians),
            "cos" => Complex.Cos(radians),
            "tan" => Complex.Tan(radians),
            "asin" => ConvertComplexAngleFromRadians(Complex.Asin(value), unit),
            "acos" => ConvertComplexAngleFromRadians(Complex.Acos(value), unit),
            "atan" => ConvertComplexAngleFromRadians(Complex.Atan(value), unit),
            "exp" => Complex.Exp(value),
            "sinh" => Complex.Sinh(value),
            "cosh" => Complex.Cosh(value),
            "tanh" => Complex.Tanh(value),
            "asinh" => Complex.Log(value + Complex.Sqrt(value * value + 1)),
            "acosh" => Complex.Log(value + Complex.Sqrt(value + 1) * Complex.Sqrt(value - 1)),
            "atanh" => (Complex.Log(1 + value) - Complex.Log(1 - value)) / 2,
            _ => throw new NotSupportedException($"Function '{name}' is not supported for complex values.")
        };
        return NumericValue.Complex(result);
    }

    private static Complex ConvertAngleToRadians(Complex value, AngleUnit unit) => unit switch
    {
        AngleUnit.Radians => value,
        AngleUnit.Degrees => value * Math.PI / 180,
        AngleUnit.Gradians => value * Math.PI / 200,
        _ => throw new ArgumentOutOfRangeException(nameof(unit))
    };

    private static Complex ConvertComplexAngleFromRadians(Complex value, AngleUnit unit) => unit switch
    {
        AngleUnit.Radians => value,
        AngleUnit.Degrees => value * 180 / Math.PI,
        AngleUnit.Gradians => value * 200 / Math.PI,
        _ => throw new ArgumentOutOfRangeException(nameof(unit))
    };

    private static Complex ToComplex(NumericValue value) => value.Kind == NumericKind.Complex ? value.ComplexValue : new(value.ToDouble(), 0);

    private static bool AreEqual(NumericValue left, NumericValue right)
        => left.Kind == NumericKind.Complex || right.Kind == NumericKind.Complex
            ? ToComplex(left) == ToComplex(right)
            : CompareReal(left, right) == 0;

    private static int CompareOrdered(NumericValue left, NumericValue right)
    {
        if (left.Kind == NumericKind.Complex || right.Kind == NumericKind.Complex)
            throw new InvalidOperationException("Complex values are not part of the real ordering.");
        return CompareReal(left, right);
    }

    /// <summary>Exact values compare exactly. When a side is approximate, values within 1e-12 relative are equal, so 0.1+0.2 equals 0.3.</summary>
    private static int CompareReal(NumericValue left, NumericValue right)
    {
        if (left.Exactness != Exactness.Exact || right.Exactness != Exactness.Exact)
        {
            double x = left.ToDouble(), y = right.ToDouble();
            if (double.IsFinite(x) && double.IsFinite(y) && Math.Abs(x - y) <= 1e-12 * Math.Max(1, Math.Max(Math.Abs(x), Math.Abs(y)))) return 0;
        }
        return left.CompareTo(right);
    }

    private sealed class UndefinedEvaluationException(string message) : Exception(message);
}
