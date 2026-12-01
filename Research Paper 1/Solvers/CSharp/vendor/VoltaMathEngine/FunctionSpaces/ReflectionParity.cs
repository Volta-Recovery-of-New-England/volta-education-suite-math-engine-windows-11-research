using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.FunctionSpaces;

/// <summary>How a function behaves under the reflection v ↦ 2m − v about the midpoint m of an interval.</summary>
internal enum Parity { Even, Odd, Unknown }

/// <summary>
/// Exact parity of an expression about the midpoint of an interval, found from its structure alone, so that an integral of an odd function over
/// an interval symmetric about that midpoint is exactly 0 once it converges. The midpoint is m = r·π with r rational: r = 0 for an interval
/// (−a, a) or the whole line, and r = 1/2 for the [0, π] range of the x = cos θ substitution. About m = 0 the variable itself is odd; about any
/// m, cos(k·v) and sin(k·v) with 2·k·r a whole number q are (−1)^q times and −(−1)^q times themselves, because cos(qπ − u) = (−1)^q cos u and
/// sin(qπ − u) = −(−1)^q sin u. Anything not covered is <see cref="Parity.Unknown"/>, never guessed.
/// </summary>
internal static class ReflectionParity
{
    private static readonly HashSet<string> OddFunctions = new(StringComparer.Ordinal)
        { "sin", "tan", "sinh", "tanh", "asin", "arcsin", "atan", "arctan", "asinh", "arcsinh", "atanh", "arctanh", "erf", "sign", "cbrt" };

    private static readonly HashSet<string> EvenFunctions = new(StringComparer.Ordinal) { "cos", "cosh", "sec", "abs" };

    /// <summary>
    /// The midpoint of (a, b) as a rational multiple of π, or null when the interval is not symmetric about such a point. A null end is infinite,
    /// and only the whole line is symmetric among the infinite intervals.
    /// </summary>
    internal static Rational? MidpointOverPi(ExpressionNode? lower, ExpressionNode? upper)
    {
        if (lower is null || upper is null) return lower is null && upper is null ? Rational.Zero : null;
        var sum = Ex.SimplifyKeeping(Ex.Add(lower, upper), []);
        if (Ex.IsZero(sum)) return Rational.Zero;
        var ratio = Ex.SimplifyKeeping(Ex.Div(sum, Ex.Mul(Ex.Int(2), Ex.Pi)), []);
        return Ex.TryRational(ratio, out var r) ? r : null;
    }

    /// <summary>The parity of node in the variable v about the midpoint r·π.</summary>
    internal static Parity Of(ExpressionNode node, string v, Rational midpointOverPi)
    {
        if (!Ex.Mentions(node, v)) return Parity.Even;
        switch (node)
        {
            case SymbolExpression symbol when symbol.Name == v:
                return midpointOverPi.Numerator.IsZero ? Parity.Odd : Parity.Unknown;
            case UnaryExpression { Operator: "-" or "+" } unary:
                return Of(unary.Operand, v, midpointOverPi);
            case BinaryExpression { Operator: "+" or "-" } sum:
            {
                var (left, right) = (Of(sum.Left, v, midpointOverPi), Of(sum.Right, v, midpointOverPi));
                return left == right ? left : Parity.Unknown;
            }
            case BinaryExpression { Operator: "*" or "/" } product:
                return Times(Of(product.Left, v, midpointOverPi), Of(product.Right, v, midpointOverPi));
            case BinaryExpression { Operator: "^" } power:
            {
                var exponent = Of(power.Right, v, midpointOverPi);
                var baseParity = Of(power.Left, v, midpointOverPi);
                if (Ex.Mentions(power.Right, v)) return exponent == Parity.Even && baseParity == Parity.Even ? Parity.Even : Parity.Unknown;
                if (baseParity == Parity.Even) return Parity.Even;
                if (baseParity == Parity.Odd && Ex.TryRational(power.Right, out var n) && n.Denominator.IsOne)
                    return n.Numerator.IsEven ? Parity.Even : Parity.Odd;
                return Parity.Unknown;
            }
            case FunctionExpression { Name: "sin" or "cos", Arguments.Length: 1 } trig when Multiple(trig.Arguments[0], v) is { } k:
            {
                var q = new Rational(2, 1) * k * midpointOverPi;
                if (!q.Denominator.IsOne) return Parity.Unknown;
                var sign = q.Numerator.IsEven ? Parity.Even : Parity.Odd;
                return trig.Name == "cos" ? sign : Times(sign, Parity.Odd);
            }
            case FunctionExpression call:
            {
                var parities = call.Arguments.Select(argument => Of(argument, v, midpointOverPi)).ToList();
                if (parities.All(p => p == Parity.Even)) return Parity.Even;
                if (call.Arguments.Length != 1 || parities[0] != Parity.Odd) return Parity.Unknown;
                return OddFunctions.Contains(call.Name) ? Parity.Odd : EvenFunctions.Contains(call.Name) ? Parity.Even : Parity.Unknown;
            }
            default:
                return Parity.Unknown;
        }
    }

    private static Parity Times(Parity a, Parity b)
        => a == Parity.Unknown || b == Parity.Unknown ? Parity.Unknown : a == b ? Parity.Even : Parity.Odd;

    /// <summary>k when node is k·v (or v, or v·k) with k rational, otherwise null.</summary>
    private static Rational? Multiple(ExpressionNode node, string v) => node switch
    {
        SymbolExpression symbol when symbol.Name == v => Rational.One,
        BinaryExpression { Operator: "*" } product when product.Right is SymbolExpression right && right.Name == v && Ex.TryRational(product.Left, out var k) => k,
        BinaryExpression { Operator: "*" } product when product.Left is SymbolExpression left && left.Name == v && Ex.TryRational(product.Right, out var k) => k,
        _ => null,
    };
}
