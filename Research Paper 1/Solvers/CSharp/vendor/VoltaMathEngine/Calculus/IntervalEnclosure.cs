using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Calculus;

/// <summary>A closed interval of reals known to contain every value an expression takes. Every operation rounds outward.</summary>
internal readonly record struct Enclosure(double Low, double High)
{
    internal double MaxAbs => Math.Max(Math.Abs(Low), Math.Abs(High));
    internal bool ContainsZero => Low <= 0 && High >= 0;
}

/// <summary>
/// A sound but coarse interval evaluator used to bound an expression over a range. It supports sums, products, quotients whose denominator excludes zero,
/// integer and positive-base powers, and the common elementary functions. It returns null for anything else, so a bound is either enclosing or absent.
/// </summary>
internal static class IntervalEnclosure
{
    private const int Slack = 4;

    internal static Enclosure? Of(ExpressionNode node, string variable, double low, double high)
    {
        if (!(low <= high) || !double.IsFinite(low) || !double.IsFinite(high)) return null;
        return Eval(node, variable, new(low, high));
    }

    private static Enclosure Widen(double low, double high)
    {
        for (var i = 0; i < Slack; i++) { low = Math.BitDecrement(low); high = Math.BitIncrement(high); }
        return new(low, high);
    }

    private static Enclosure? Eval(ExpressionNode node, string variable, Enclosure range)
    {
        if (node is SymbolExpression { Name: var name } && name == variable) return range;
        if (Ex.IsConstantNode(node, variable))
        {
            if (!DoubleFunction.TryCompile(node, "\u0001", out var constant, out _)) return null;
            var value = constant(0);
            return double.IsFinite(value) ? Widen(value, value) : null;
        }
        switch (node)
        {
            case UnaryExpression { Operator: "-", Operand: var operand }:
                return Eval(operand, variable, range) is { } inner ? new(-inner.High, -inner.Low) : null;
            case UnaryExpression { Operator: "+", Operand: var plus }:
                return Eval(plus, variable, range);
            case BinaryExpression { Operator: var op } binary:
                return Binary(binary, op, variable, range);
            case FunctionExpression { Arguments.Length: 1 } function:
                return Eval(function.Arguments[0], variable, range) is { } argument ? Function(function.Name.ToLowerInvariant(), argument) : null;
            default:
                return null;
        }
    }

    private static Enclosure? Binary(BinaryExpression node, string op, string variable, Enclosure range)
    {
        if (op == "^") return Power(node, variable, range);
        var left = Eval(node.Left, variable, range);
        var right = Eval(node.Right, variable, range);
        if (left is not { } a || right is not { } b) return null;
        switch (op)
        {
            case "+": return Widen(a.Low + b.Low, a.High + b.High);
            case "-": return Widen(a.Low - b.High, a.High - b.Low);
            case "*":
                {
                    var products = new[] { a.Low * b.Low, a.Low * b.High, a.High * b.Low, a.High * b.High };
                    return products.Any(double.IsNaN) ? null : Widen(products.Min(), products.Max());
                }
            case "/":
                {
                    if (b.ContainsZero) return null;
                    var quotients = new[] { a.Low / b.Low, a.Low / b.High, a.High / b.Low, a.High / b.High };
                    return Widen(quotients.Min(), quotients.Max());
                }
            default: return null;
        }
    }

    private static Enclosure? Power(BinaryExpression node, string variable, Enclosure range)
    {
        if (node.Left is NamedConstantExpression { Name: "e" })
            return Eval(node.Right, variable, range) is { } exponent ? Widen(Math.Exp(exponent.Low), Math.Exp(exponent.High)) : null;
        if (!Ex.IsConstantNode(node.Right, variable) || !Ex.TryRational(node.Right, out var p)) return null;
        var baseRange = Eval(node.Left, variable, range);
        if (baseRange is not { } b) return null;
        if (p.Denominator.IsOne && System.Numerics.BigInteger.Abs(p.Numerator) <= 64)
        {
            var n = (int)p.Numerator;
            var magnitude = Math.Abs(n);
            var lo = Math.Pow(b.Low, magnitude);
            var hi = Math.Pow(b.High, magnitude);
            double min, max;
            if (magnitude % 2 == 0) { max = Math.Max(lo, hi); min = b.ContainsZero ? 0 : Math.Min(lo, hi); }
            else { min = lo; max = hi; }
            if (n >= 0) return Widen(min, max);
            if (min <= 0 && max >= 0) return null;
            return Widen(1 / max, 1 / min);
        }
        if (b.Low < 0) return null;
        var power = p.ToDouble();
        if (power > 0) return Widen(Math.Pow(b.Low, power), Math.Pow(b.High, power));
        return b.Low > 0 ? Widen(Math.Pow(b.High, power), Math.Pow(b.Low, power)) : null;
    }

    private static Enclosure? Function(string name, Enclosure a)
    {
        switch (name)
        {
            case "exp": return Widen(Math.Exp(a.Low), Math.Exp(a.High));
            case "ln": return a.Low > 0 ? Widen(Math.Log(a.Low), Math.Log(a.High)) : null;
            case "sqrt": return a.Low >= 0 ? Widen(Math.Sqrt(a.Low), Math.Sqrt(a.High)) : null;
            case "atan": return Widen(Math.Atan(a.Low), Math.Atan(a.High));
            case "sinh": return Widen(Math.Sinh(a.Low), Math.Sinh(a.High));
            case "abs":
                return a.ContainsZero ? Widen(0, a.MaxAbs) : Widen(Math.Min(Math.Abs(a.Low), Math.Abs(a.High)), a.MaxAbs);
            case "cosh":
                {
                    var top = Math.Max(Math.Cosh(a.Low), Math.Cosh(a.High));
                    return Widen(a.ContainsZero ? 1 : Math.Min(Math.Cosh(a.Low), Math.Cosh(a.High)), top);
                }
            case "sin": return Periodic(a.Low, a.High, Math.Sin, Math.PI / 2);
            case "cos": return Periodic(a.Low, a.High, Math.Cos, 0);
            default: return null;
        }
    }

    /// <summary>
    /// Arguments beyond this magnitude are refused for sine and cosine: the 1e-9 slack in locating peaks and troughs is conservative only while the rounding
    /// error of (x − peak)/(2π) stays well below it.
    /// </summary>
    private const double PeriodicArgumentLimit = 1e6;

    /// <summary>
    /// sin or cos over [low, high], evaluated directly at the endpoints (never through a shifted argument, which would add an absolute error the relative
    /// widening does not cover near a zero), with 1 or −1 included when a peak at <paramref name="peakPhase"/> + 2kπ or a trough at peakPhase + π + 2kπ may lie inside.
    /// </summary>
    private static Enclosure? Periodic(double low, double high, Func<double, double> f, double peakPhase)
    {
        if (Math.Abs(low) > PeriodicArgumentLimit || Math.Abs(high) > PeriodicArgumentLimit) return null;
        if (high - low >= 2 * Math.PI) return new(-1, 1);
        var min = Math.Min(f(low), f(high));
        var max = Math.Max(f(low), f(high));
        const double slack = 1e-9;
        var peak = Math.Ceiling((low - slack - peakPhase) / (2 * Math.PI));
        if (peakPhase + 2 * Math.PI * peak <= high + slack) max = 1;
        var trough = Math.Ceiling((low - slack - peakPhase - Math.PI) / (2 * Math.PI));
        if (peakPhase + Math.PI + 2 * Math.PI * trough <= high + slack) min = -1;
        return Widen(Math.Max(-1, min), Math.Min(1, max));
    }
}
