using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Numerics;

/// <summary>
/// Differences whose two sides agree in most of their digits lose those digits when they are subtracted in double precision: 1 - cos(1e-8) is 0
/// although the true value is 5e-17. Each rule here recognises one such shape and evaluates an identity of it that has no subtraction of near-equal
/// numbers. A rule applies only to real values and falls through to the ordinary evaluation otherwise.
/// </summary>
public sealed partial class NumericalEvaluator
{
    private static bool TryWithoutCancellation(BinaryExpression binary, PrecisionSettings precision, EvaluationContext context, out NumericValue value)
    {
        value = default!;
        if (binary.Operator == "/") return TryExpQuotient(binary, precision, context, out value);
        ExpressionNode left, right;
        if (binary.Operator == "-") (left, right) = (binary.Left, binary.Right);
        else if (binary.Operator == "+" && binary.Right is UnaryExpression { Operator: "-", Operand: var negated }) (left, right) = (binary.Left, negated);
        else return false;
        if (Difference(left, right, precision, context) is { } forward) { value = NumericValue.Approximate(forward); return true; }
        if (Difference(right, left, precision, context) is { } backward) { value = NumericValue.Approximate(-backward); return true; }
        return false;
    }

    /// <summary>The value of a - b by a rule that avoids cancellation, or null when no rule fits.</summary>
    private static double? Difference(ExpressionNode a, ExpressionNode b, PrecisionSettings precision, EvaluationContext context)
    {
        var radians = context.AngleUnit == AngleUnit.Radians;
        // 1 - cos u = 2 sin^2(u/2); cosh u - 1 = 2 sinh^2(u/2); exp u - 1 is expm1 u.
        if (radians && Call(b, "cos") is { } cosArgument && IsExactOne(a, precision, context) && Real(cosArgument, precision, context) is { } c)
        {
            var s = Math.Sin(c / 2);
            return 2 * s * s;
        }
        if ((Call(a, "cosh") is not null || Call(a, "exp") is not null) && IsExactOne(b, precision, context))
        {
            if (Call(a, "cosh") is { } coshArgument && Real(coshArgument, precision, context) is { } ch) { var s = Math.Sinh(ch / 2); return 2 * s * s; }
            if (Call(a, "exp") is { } expArgument && Real(expArgument, precision, context) is { } e) return ExpM1(e);
        }

        // f(u) - u for the functions whose series starts with u.
        foreach (var name in new[] { "sinh", "sin", "tan", "atan", "asinh" })
        {
            if (Call(a, name) is not { } argument || argument.CanonicalForm != b.CanonicalForm) continue;
            if (name is "sin" or "tan" && !radians || name == "atan" && !radians) continue;
            if (Real(argument, precision, context) is not { } u) return null;
            return SeriesExcess(name, u);
        }

        // pi/2 - atan u = atan(1/u) for u > 0.
        if (radians && Call(b, "atan") is { } atanArgument && Real(atanArgument, precision, context) is { } t && t > 1
            && Real(a, precision, context) is { } half && Math.Abs(half - Math.PI / 2) <= 4e-16)
            return Math.Atan(1 / t);

        // sqrt(A) - B = (A - B^2) / (sqrt(A) + B), with A - B^2 exact when A and B are exact.
        if (Call(a, "sqrt") is { } radicand && Exact(radicand, precision, context) is { } big && Exact(b, precision, context) is { } small && small.ToDouble() > 0 && big.ToDouble() >= 0)
        {
            var gap = NumericOperations.Subtract(big, NumericOperations.Multiply(small, small)).ToDouble();
            return gap / (Math.Sqrt(big.ToDouble()) + small.ToDouble());
        }
        return null;
    }

    /// <summary>exp(a) / exp(b) is exp(a - b), which stays finite when either side alone would overflow.</summary>
    private static bool TryExpQuotient(BinaryExpression binary, PrecisionSettings precision, EvaluationContext context, out NumericValue value)
    {
        value = default!;
        if (Call(binary.Left, "exp") is not { } top || Call(binary.Right, "exp") is not { } bottom) return false;
        NumericValue a, b;
        try { a = EvaluateNode(top, precision, context); b = EvaluateNode(bottom, precision, context); }
        catch (Exception e) when (e is ArithmeticException or ArgumentException or InvalidOperationException or NotSupportedException) { return false; }
        if (a.Kind == NumericKind.Complex || b.Kind == NumericKind.Complex) return false;
        if (Math.Abs(a.ToDouble()) < 700 && Math.Abs(b.ToDouble()) < 700) return false;
        var result = Math.Exp(NumericOperations.Subtract(a, b).ToDouble());
        if (!double.IsFinite(result)) return false;
        value = NumericValue.Approximate(result);
        return true;
    }

    /// <summary>f(u) - u from the series of f, which starts at the u^3 term, when |u| is small enough for the series; otherwise the direct difference.</summary>
    private static double SeriesExcess(string name, double u)
    {
        var direct = name switch { "sinh" => Math.Sinh(u), "sin" => Math.Sin(u), "tan" => Math.Tan(u), "atan" => Math.Atan(u), _ => Math.Asinh(u) } - u;
        var limit = name == "tan" ? 0.1 : 0.5;
        if (Math.Abs(u) >= limit) return direct;
        var u2 = u * u;
        double sum = 0, term;
        switch (name)
        {
            case "sinh":
            case "sin":
                term = u * u2 / 6;
                for (var k = 1; k < 30 && term != 0; k++)
                {
                    sum += term;
                    if (Math.Abs(term) <= 1e-18 * Math.Abs(sum)) break;
                    term *= (name == "sin" ? -u2 : u2) / ((2 * k + 2) * (2 * k + 3));
                }
                return sum;
            case "atan":
                for (var k = 1; k < 80; k++)
                {
                    term = (k % 2 == 1 ? -1 : 1) * Math.Pow(u, 2 * k + 1) / (2 * k + 1);
                    sum += term;
                    if (Math.Abs(term) <= 1e-18 * Math.Abs(sum)) break;
                }
                return sum;
            case "asinh":
            {
                // asinh u = sum (-1)^k (2k)! / (4^k (k!)^2 (2k+1)) u^(2k+1).
                var coefficient = 1.0;
                for (var k = 1; k < 80; k++)
                {
                    coefficient *= -(2.0 * k - 1) / (2.0 * k);
                    term = coefficient * Math.Pow(u, 2 * k + 1) / (2 * k + 1);
                    sum += term;
                    if (Math.Abs(term) <= 1e-18 * Math.Abs(sum)) break;
                }
                return sum;
            }
            default:
            {
                // tan u - u: the Taylor coefficients 1/3, 2/15, 17/315, 62/2835, 1382/155925, 21844/6081075, 929569/638512875; |u| < 0.1 makes the next term negligible.
                double[] coefficients = [1.0 / 3, 2.0 / 15, 17.0 / 315, 62.0 / 2835, 1382.0 / 155925, 21844.0 / 6081075, 929569.0 / 638512875];
                var power = u * u2;
                foreach (var coefficient in coefficients) { sum += coefficient * power; power *= u2; }
                return sum;
            }
        }
    }

    /// <summary>exp(x) - 1 without cancellation (Kahan's form).</summary>
    internal static double ExpM1(double x)
    {
        var y = Math.Exp(x);
        if (y == 1) return x;
        if (Math.Abs(x) > 0.5 || !double.IsFinite(y)) return y - 1;
        return (y - 1) * x / Math.Log(y);
    }

    /// <summary>ln(1 + x) without cancellation for small x (Goldberg's form).</summary>
    internal static double Log1P(double x)
    {
        var u = 1 + x;
        if (u == 1) return x;
        return Math.Log(u) * x / (u - 1);
    }

    private static ExpressionNode? Call(ExpressionNode node, string name)
        => node is FunctionExpression { Arguments.Length: 1 } call && call.Name.Equals(name, StringComparison.OrdinalIgnoreCase) ? call.Arguments[0] : null;

    private static double? Real(ExpressionNode node, PrecisionSettings precision, EvaluationContext context)
    {
        try
        {
            var value = EvaluateNode(node, precision, context);
            if (value.Kind == NumericKind.Complex) return null;
            var real = value.ToDouble();
            return double.IsFinite(real) ? real : null;
        }
        catch (Exception e) when (e is ArithmeticException or ArgumentException or InvalidOperationException or NotSupportedException or UndefinedEvaluationException) { return null; }
    }

    private static NumericValue? Exact(ExpressionNode node, PrecisionSettings precision, EvaluationContext context)
    {
        if (node.TraversePreOrder().Any(static n => n is FunctionExpression or SymbolExpression or NamedConstantExpression)) return null;
        try
        {
            var value = EvaluateNode(node, precision, context);
            return value.Exactness == Exactness.Exact && value.Kind is NumericKind.Integer or NumericKind.Rational ? value : null;
        }
        catch (Exception e) when (e is ArithmeticException or ArgumentException or InvalidOperationException or NotSupportedException) { return null; }
    }

    private static bool IsExactOne(ExpressionNode node, PrecisionSettings precision, EvaluationContext context)
        => Exact(node, precision, context) is { } one && one.Kind == NumericKind.Integer && one.IntegerValue.IsOne;
}
