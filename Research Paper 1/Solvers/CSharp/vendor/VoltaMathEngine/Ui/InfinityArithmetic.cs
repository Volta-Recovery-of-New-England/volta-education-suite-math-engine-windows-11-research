using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Ui;

/// <summary>
/// Arithmetic on the extended real line for expressions that mix infinity with ordinary numbers. A result is given only where
/// the extended reals fix it; a form such as infinity minus infinity is reported as indeterminate, never guessed. Anything this
/// does not cover (functions of infinity, powers of negative infinity) is left to the usual diagnostic.
/// </summary>
public static class InfinityArithmetic
{
    private enum Kind { Finite, PositiveInfinity, NegativeInfinity, Indeterminate, Undefined, Unsupported }

    private sealed record Value(Kind Kind, double Number, string Reason, string Form = "")
    {
        public bool IsInfinite => Kind is Kind.PositiveInfinity or Kind.NegativeInfinity;
        public int Sign => Kind == Kind.PositiveInfinity ? 1 : Kind == Kind.NegativeInfinity ? -1 : Math.Sign(Number);
        public static Value Of(double number, string reason, string text = "") => new(Kind.Finite, number, reason, text);
        public static Value Undefined(string reason) => new(Kind.Undefined, 0, reason);
        public static Value Infinite(int sign, string reason) => new(sign > 0 ? Kind.PositiveInfinity : Kind.NegativeInfinity, 0, reason);
        public static Value Indeterminate(string form) => new(Kind.Indeterminate, 0, "", form);
        public static readonly Value Unsupported = new(Kind.Unsupported, 0, "");
    }

    public static bool MentionsInfinity(ExpressionNode expression) => expression.TraversePreOrder().Any(static node => node is SymbolExpression { Name: var name } && IsInfinityName(name));

    private static bool IsInfinityName(string name) => name.ToLowerInvariant() is "inf" or "infinity" or "oo" or "∞";

    /// <summary>The text to show for an expression that mixes infinity with numbers, or null when it is not covered.</summary>
    public static string? Describe(ExpressionNode expression)
    {
        if (!MentionsInfinity(expression)) return null;
        var value = Evaluate(expression);
        var written = ReadableMathFormatter.Format(expression);
        var other = expression.TraversePreOrder().Any(static node => node is SymbolExpression { Name: var name } && !IsInfinityName(name)) && value.Kind is Kind.PositiveInfinity or Kind.NegativeInfinity or Kind.Finite
            ? "\n\nAny other letter is treated as an ordinary finite number." : "";
        switch (value.Kind)
        {
            case Kind.PositiveInfinity:
                return $"{written} = ∞\n\n{value.Reason}\n\nInfinity is not a number, so this is a statement about growing without bound, not a value you can compute with further.{other}";
            case Kind.NegativeInfinity:
                return $"{written} = −∞\n\n{value.Reason}\n\nInfinity is not a number, so this is a statement about decreasing without bound, not a value you can compute with further.{other}";
            case Kind.Finite:
                return $"{written} = {(value.Form.Length > 0 ? value.Form : value.Number.ToString(System.Globalization.CultureInfo.InvariantCulture))}\n\n{value.Reason}{other}";
            case Kind.Undefined:
                return $"{written} does not exist\n\n{value.Reason}";
            case Kind.Indeterminate:
                return $"{written} is indeterminate\n\nThe form {value.Form} has no single value. Infinity is not a number, so the answer depends on how each part grows.\n\nWrite it as a limit to decide it, for example limit((x^2)/(x^3), x to infinity).";
            default:
                return null;
        }
    }

    private static Value Evaluate(ExpressionNode node)
    {
        if (!MentionsInfinity(node))
        {
            var evaluated = new NumericalEvaluator().Evaluate(node);
            if (evaluated.IsSuccess && evaluated.Value is { Kind: not NumericKind.Complex } number && double.IsFinite(number.ToDouble())) return Value.Of(number.ToDouble(), "");
            return node.TraversePreOrder().Any(static part => part is SymbolExpression) ? Value.Of(double.NaN, "") : Value.Unsupported;
        }
        switch (node)
        {
            case SymbolExpression:
                return Value.Infinite(1, "Infinity is the upper end of the extended real line.");
            case UnaryExpression { Operator: "-", Operand: var negated }:
                return Negate(Evaluate(negated));
            case UnaryExpression { Operator: "+", Operand: var kept }:
                return Evaluate(kept);
            case FunctionExpression { Name: var logName, Arguments.Length: 2 } logarithm when logName.Equals("log", StringComparison.OrdinalIgnoreCase):
                return LogBase(Evaluate(logarithm.Arguments[0]), Evaluate(logarithm.Arguments[1]));
            case FunctionExpression { Arguments.Length: 1 } function:
                return Apply(function.Name.ToLowerInvariant(), Evaluate(function.Arguments[0]));
            case BinaryExpression { Operator: var op, Left: var left, Right: var right } when op is "+" or "-" or "*" or "/" or "^":
                return Combine(op, Evaluate(left), Evaluate(right));
            default:
                return Value.Unsupported;
        }
    }

    private static Value Negate(Value value) => value.Kind switch
    {
        Kind.Finite => Value.Of(-value.Number, value.Reason),
        Kind.PositiveInfinity => Value.Infinite(-1, value.Reason),
        Kind.NegativeInfinity => Value.Infinite(1, value.Reason),
        _ => value
    };

    private static bool Unknown(Value v) => v.Kind == Kind.Finite && double.IsNaN(v.Number);

    private static Value LogBase(Value x, Value b)
    {
        if (x.Kind is Kind.Unsupported or Kind.Indeterminate or Kind.Undefined) return x;
        if (b.Kind != Kind.Finite || double.IsNaN(b.Number) || x.Kind != Kind.PositiveInfinity) return Value.Unsupported;
        if (b.Number <= 0 || b.Number == 1) return Value.Undefined("A logarithm needs a positive base other than 1.");
        return Value.Infinite(b.Number > 1 ? 1 : -1, "The logarithm of something unbounded is unbounded, upward for a base above 1 and downward for a base between 0 and 1.");
    }

    private static Value Combine(string op, Value a, Value b)
    {
        if (a.Kind is Kind.Unsupported or Kind.Indeterminate or Kind.Undefined) return a;
        if (b.Kind is Kind.Unsupported or Kind.Indeterminate or Kind.Undefined) return b;
        if ((Unknown(a) || Unknown(b)) && !(op is "+" or "-" || (op == "/" && Unknown(a) && b.IsInfinite))) return Value.Unsupported;
        return op switch
        {
            "+" => Add(a, b),
            "-" => Add(a, Negate(b)),
            "*" => Multiply(a, b),
            "/" => Divide(a, b),
            _ => Power(a, b)
        };
    }

    private static Value Add(Value a, Value b)
    {
        if (a.IsInfinite && b.IsInfinite) return a.Sign == b.Sign ? Value.Infinite(a.Sign, "Adding two quantities that grow without bound in the same direction still grows without bound.") : Value.Indeterminate("∞ − ∞");
        if (a.IsInfinite) return Value.Infinite(a.Sign, "Adding or subtracting a finite number does not stop infinity from being unbounded.");
        if (b.IsInfinite) return Value.Infinite(b.Sign, "Adding or subtracting a finite number does not stop infinity from being unbounded.");
        return Value.Unsupported;
    }

    private static Value Multiply(Value a, Value b)
    {
        if (!a.IsInfinite && !b.IsInfinite) return Value.Unsupported;
        var finite = a.IsInfinite ? b : a;
        if (finite.Kind == Kind.Finite && finite.Number == 0) return Value.Indeterminate("∞ × 0");
        return Value.Infinite(a.Sign * b.Sign, "A nonzero number times something unbounded is unbounded, in the direction the signs give.");
    }

    private static Value Divide(Value a, Value b)
    {
        if (a.IsInfinite && b.IsInfinite) return Value.Indeterminate("∞ ÷ ∞");
        if (b.IsInfinite) return Value.Of(0, "A finite number divided by something unbounded shrinks to 0.");
        if (b.Number == 0) return Value.Undefined("Division by 0 is not defined, so dividing something unbounded by 0 has no value.");
        return Value.Infinite(a.Sign * Math.Sign(b.Number), "Something unbounded divided by a nonzero number is still unbounded.");
    }

    private static Value Power(Value a, Value b)
    {
        if (a.IsInfinite && b.IsInfinite)
            return a.Kind == Kind.NegativeInfinity ? Value.Undefined("Negative infinity raised to an unbounded power alternates in sign and never settles, so it has no value.")
                : b.Kind == Kind.PositiveInfinity ? Value.Infinite(1, "Something unbounded raised to an unbounded power is unbounded.")
                : Value.Of(0, "Something unbounded raised to a power that falls without bound is 0.");
        if (a.Kind == Kind.PositiveInfinity)
            return b.Number > 0 ? Value.Infinite(1, "A positive power of something unbounded is unbounded.")
                : b.Number < 0 ? Value.Of(0, "A negative power of something unbounded shrinks to 0.") : Value.Indeterminate("∞^0");
        if (a.Kind == Kind.NegativeInfinity)
        {
            if (b.Number == 0) return Value.Indeterminate("∞^0");
            if (b.Number != Math.Floor(b.Number)) return Value.Undefined("A fractional power of negative infinity is not a real number.");
            if (b.Number < 0) return Value.Of(0, "A negative power of something unbounded shrinks to 0.");
            return b.Number % 2 == 0
                ? Value.Infinite(1, "An even power of something unbounded in the negative direction is unbounded in the positive direction.")
                : Value.Infinite(-1, "An odd power keeps the sign, so it stays unbounded in the negative direction.");
        }
        if (a.Number == 1) return Value.Indeterminate("1^∞");
        if (a.Number == 0)
            return b.Kind == Kind.PositiveInfinity ? Value.Of(0, "Zero raised to a power that grows without bound is 0.")
                : Value.Undefined("Zero raised to a power that falls without bound would be 1 divided by 0, which is not defined.");
        if (a.Number < 0) return Value.Undefined("A negative base raised to an unbounded power alternates in sign and never settles, so it has no value.");
        var growing = a.Number > 1 == (b.Kind == Kind.PositiveInfinity);
        return growing
            ? Value.Infinite(1, "A base above 1 raised to a power that grows without bound is unbounded, and so is a base between 0 and 1 raised to a power that falls without bound.")
            : Value.Of(0, "A base above 1 raised to a power that falls without bound is 0, and so is a base between 0 and 1 raised to a power that grows without bound.");
    }

    private static Value AtFinite(string name, double x)
    {
        double? result = name switch
        {
            "exp" => Math.Exp(x),
            "ln" or "log" when x > 0 => Math.Log(x),
            "sqrt" when x >= 0 => Math.Sqrt(x),
            "abs" => Math.Abs(x),
            "sin" => Math.Sin(x),
            "cos" => Math.Cos(x),
            "tan" => Math.Tan(x),
            "atan" or "arctan" => Math.Atan(x),
            "tanh" => Math.Tanh(x),
            "sinh" => Math.Sinh(x),
            "cosh" => Math.Cosh(x),
            _ => null
        };
        return result is { } value && double.IsFinite(value)
            ? Value.Of(value, "The inside is a finite number once the infinity is worked out, so the function is applied to it directly.")
            : Value.Unsupported;
    }

    /// <summary>The truth of a comparison that mentions infinity, or null when the text is not such a comparison.</summary>
    public static string? Compare(ExpressionNode expression)
    {
        if (expression is not BinaryExpression { Operator: "<" or "<=" or ">" or ">=" or "=" or "==" or "!=" } comparison || !MentionsInfinity(expression)) return null;
        var left = Evaluate(comparison.Left);
        var right = Evaluate(comparison.Right);
        static bool HasValue(Value v) => v.Kind is Kind.Finite or Kind.PositiveInfinity or Kind.NegativeInfinity;
        var written = ReadableMathFormatter.Format(expression);
        if (Unknown(left) || Unknown(right)) return null;
        if (!HasValue(left) || !HasValue(right)) return $"{written} cannot be decided\n\nOne side has no single value, so the two sides cannot be compared.";
        static double Rank(Value v) => v.Kind switch { Kind.PositiveInfinity => double.PositiveInfinity, Kind.NegativeInfinity => double.NegativeInfinity, _ => v.Number };
        var (a, b) = (Rank(left), Rank(right));
        var holds = comparison.Operator switch { "<" => a < b, "<=" => a <= b, ">" => a > b, ">=" => a >= b, "!=" => a != b, _ => a == b };
        return $"{written} is {(holds ? "true" : "false")}\n\nOn the extended real line, −∞ lies below every number and ∞ lies above every number, and ∞ equals ∞.";
    }

    private static Value Apply(string name, Value x)
    {
        if (x.Kind is Kind.Unsupported or Kind.Indeterminate or Kind.Undefined) return x;
        if (x.Kind == Kind.Finite) return AtFinite(name, x.Number);
        var positive = x.Kind == Kind.PositiveInfinity;
        switch (name)
        {
            case "asin" or "acos" or "arcsin" or "arccos":
                return Value.Undefined("The input is outside the range from −1 to 1 that this function accepts, so it has no value.");
            case "log10" or "log2":
                return positive ? Value.Infinite(1, "The logarithm grows without bound, though very slowly.") : Value.Undefined("The logarithm of a negative number is not a real number.");
            case "floor" or "ceil" or "ceiling" or "round" or "trunc":
                return Value.Infinite(positive ? 1 : -1, "Rounding does not stop something unbounded from being unbounded.");
            case "sign" or "sgn":
                return Value.Of(positive ? 1 : -1, "The sign of something unbounded is the direction it grows in.", positive ? "1" : "−1");
            case "gamma" or "spgamma":
                return positive ? Value.Infinite(1, "The gamma function grows faster than any power, so it is unbounded.") : Value.Undefined("The gamma function swings between positive and negative values with poles at the negative integers, so it never settles.");
            case "splgamma" or "lgamma":
                return positive ? Value.Infinite(1, "The log-gamma function grows without bound, faster than any power.") : Value.Undefined("The log-gamma function has poles at the negative integers and never settles as the input falls without bound.");
            case "spdigamma" or "digamma":
                return positive ? Value.Infinite(1, "The digamma function grows like the logarithm, so it is unbounded, though very slowly.") : Value.Undefined("The digamma function has poles at the negative integers and never settles as the input falls without bound.");
            case "erf" or "sperf":
                return Value.Of(positive ? 1 : -1, "The error function levels off at 1 as the input grows without bound.", positive ? "1" : "−1");
            case "erfc" or "sperfc":
                return Value.Of(positive ? 0 : 2, positive ? "The complementary error function falls to 0 as the input grows without bound." : "The complementary error function levels off at 2 as the input falls without bound.", positive ? "0" : "2");
            case "sin" or "cos" or "tan" or "cot" or "sec" or "csc":
                return Value.Undefined($"{name} keeps swinging between its highest and lowest values as the input grows without bound, so it never settles on a limit.");
            case "exp":
                return positive ? Value.Infinite(1, "e raised to an ever larger power is unbounded.") : Value.Of(0, "e raised to an ever more negative power shrinks to 0.");
            case "ln" or "log":
                return positive ? Value.Infinite(1, "The logarithm grows without bound, though very slowly.") : Value.Undefined("The logarithm of a negative number is not a real number.");
            case "sqrt":
                return positive ? Value.Infinite(1, "The square root of something unbounded is unbounded.") : Value.Undefined("The square root of a negative number is not a real number.");
            case "abs":
                return Value.Infinite(1, "The absolute value drops the sign, leaving something unbounded in the positive direction.");
            case "atan" or "arctan":
                return Value.Of(positive ? Math.PI / 2 : -Math.PI / 2, "The arctangent levels off as the input grows without bound, approaching a quarter turn.", positive ? "π/2" : "−π/2");
            case "tanh":
                return Value.Of(positive ? 1 : -1, "The hyperbolic tangent levels off at 1 as the input grows without bound.", positive ? "1" : "−1");
            case "sinh":
                return Value.Infinite(positive ? 1 : -1, "The hyperbolic sine grows without bound, with the sign of its input.");
            case "cosh":
                return Value.Infinite(1, "The hyperbolic cosine grows without bound in the positive direction either way.");
            default:
                return Value.Unsupported;
        }
    }
}
