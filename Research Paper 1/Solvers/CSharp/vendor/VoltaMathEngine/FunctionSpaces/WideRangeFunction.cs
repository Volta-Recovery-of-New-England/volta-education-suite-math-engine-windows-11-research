using System.Globalization;
using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.FunctionSpaces;

/// <summary>
/// Evaluates an expression of one variable as a sign and the logarithm of its magnitude, so a product or quotient whose factors overflow or
/// underflow double precision on their own, as sech x·log log(cosh x + 3) does far out where cosh x overflows, is found from factors that do not.
/// A value is the sign times e raised to the logarithm; undefined points give NaN, as <see cref="Calculus.DoubleFunction"/> does. Only the forms
/// listed here are compiled, and anything else is refused, so the result is never a guess.
/// </summary>
internal static class WideRangeFunction
{
    /// <summary>A real number s·e^L. Sign 0 is zero; a NaN logarithm with a nonzero sign is an undefined value.</summary>
    internal readonly record struct Wide(int Sign, double Log)
    {
        internal static readonly Wide Zero = new(0, double.NegativeInfinity);
        internal static readonly Wide Undefined = new(1, double.NaN);

        internal bool IsUndefined => Sign != 0 && double.IsNaN(Log);

        internal static Wide Of(double value)
            => double.IsNaN(value) ? Undefined : value == 0 ? Zero : new(Math.Sign(value), Math.Log(Math.Abs(value)));

        /// <summary>The value in double precision: ±∞ when it is too large and 0 when it is too small, which is the double nearest it.</summary>
        internal double ToDouble() => IsUndefined ? double.NaN : Sign == 0 ? 0 : Sign * Math.Exp(Log);
    }

    /// <summary>Compiles the expression, or returns false when a form in it has no wide-range rule.</summary>
    internal static bool TryCompile(ExpressionNode expression, string variable, out Func<double, double> function)
    {
        try
        {
            var compiled = Build(expression, variable);
            function = x => compiled(x).ToDouble();
            return true;
        }
        catch (NotSupportedException)
        {
            function = static _ => double.NaN;
            return false;
        }
    }

    /// <summary>
    /// The direct double-precision function, falling back to the wide-range value at points where the direct value is not finite. Where the direct
    /// value is finite the two agree up to rounding, so the direct one is kept.
    /// </summary>
    internal static Func<double, double> WithFallback(Func<double, double> direct, ExpressionNode expression, string variable)
    {
        if (!TryCompile(expression, variable, out var wide)) return direct;
        return x =>
        {
            var value = direct(x);
            return double.IsFinite(value) ? value : wide(x);
        };
    }

    private static Func<double, Wide> Build(ExpressionNode node, string variable)
    {
        switch (node)
        {
            case LiteralExpression { LiteralKind: LiteralKind.Integer or LiteralKind.Decimal } literal:
                {
                    var value = Wide.Of(double.Parse(literal.Value, CultureInfo.InvariantCulture));
                    return _ => value;
                }
            case NumericValueExpression numeric:
                {
                    var value = Wide.Of(numeric.Value.ToDouble());
                    return _ => value;
                }
            case NamedConstantExpression { Name: "pi" }: return _ => Wide.Of(Math.PI);
            case NamedConstantExpression { Name: "e" }: return _ => new Wide(1, 1);
            case SymbolExpression { Name: var name } when name == variable: return Wide.Of;
            case SymbolExpression { Name: "pi" }: return _ => Wide.Of(Math.PI);
            case SymbolExpression { Name: "e" }: return _ => new Wide(1, 1);
            case UnaryExpression { Operator: "-", Operand: var operand }:
                {
                    var inner = Build(operand, variable);
                    return x => Negate(inner(x));
                }
            case BinaryExpression { Operator: "+" } sum:
                {
                    var (l, r) = (Build(sum.Left, variable), Build(sum.Right, variable));
                    return x => Add(l(x), r(x));
                }
            case BinaryExpression { Operator: "-" } difference:
                {
                    var (l, r) = (Build(difference.Left, variable), Build(difference.Right, variable));
                    return x => Add(l(x), Negate(r(x)));
                }
            case BinaryExpression { Operator: "*" } product:
                {
                    var (l, r) = (Build(product.Left, variable), Build(product.Right, variable));
                    return x => Multiply(l(x), r(x));
                }
            case BinaryExpression { Operator: "/" } quotient:
                {
                    var (l, r) = (Build(quotient.Left, variable), Build(quotient.Right, variable));
                    return x => Multiply(l(x), Reciprocal(r(x)));
                }
            case BinaryExpression { Operator: "^" } power:
                {
                    var (l, r) = (Build(power.Left, variable), Build(power.Right, variable));
                    return x => Power(l(x), r(x));
                }
            case FunctionExpression { Arguments.Length: 1 } function: return BuildFunction(function, variable);
            default: throw new NotSupportedException();
        }
    }

    private static Func<double, Wide> BuildFunction(FunctionExpression function, string variable)
    {
        var f = Build(function.Arguments[0], variable);
        // A bounded function of a value that does not fit in double precision is not found here, since its argument is not known to any digits.
        Func<double, Wide> Bounded(Func<double, double> g) => x => { var v = f(x).ToDouble(); return double.IsFinite(v) ? Wide.Of(g(v)) : Wide.Undefined; };
        return function.Name.ToLowerInvariant() switch
        {
            "sin" => Bounded(Math.Sin),
            "cos" => Bounded(Math.Cos),
            "tan" => Bounded(Math.Tan),
            // tanh and arctan tend to ±1 and ±π/2, so an argument that is ±∞ in double precision still gives the double nearest the value.
            "tanh" => x => { var w = f(x); return w.IsUndefined ? Wide.Undefined : Wide.Of(Math.Tanh(w.ToDouble())); },
            "atan" or "arctan" => x => { var w = f(x); return w.IsUndefined ? Wide.Undefined : Wide.Of(Math.Atan(w.ToDouble())); },
            "exp" => x => Exp(f(x)),
            "ln" or "log" => x => Log(f(x)),
            "sqrt" => x => { var w = f(x); return w.IsUndefined || w.Sign < 0 ? Wide.Undefined : w with { Log = 0.5 * w.Log }; },
            "abs" => x => { var w = f(x); return w with { Sign = Math.Abs(w.Sign) }; },
            "sinh" => x => Sinh(f(x)),
            "cosh" => x => Cosh(f(x)),
            "sech" => x => Reciprocal(Cosh(f(x))),
            "csch" => x => Reciprocal(Sinh(f(x))),
            _ => throw new NotSupportedException()
        };
    }

    private static Wide Negate(Wide w) => w with { Sign = -w.Sign };

    private static Wide Multiply(Wide a, Wide b)
    {
        if (a.IsUndefined || b.IsUndefined) return Wide.Undefined;
        if (a.Sign == 0 || b.Sign == 0) return Wide.Zero;
        var log = a.Log + b.Log;
        return double.IsNaN(log) ? Wide.Undefined : new(a.Sign * b.Sign, log);
    }

    private static Wide Reciprocal(Wide w) => w.IsUndefined || w.Sign == 0 ? Wide.Undefined : w with { Log = -w.Log };

    private static Wide Add(Wide a, Wide b)
    {
        if (a.IsUndefined || b.IsUndefined) return Wide.Undefined;
        if (a.Sign == 0) return b;
        if (b.Sign == 0) return a;
        var top = Math.Max(a.Log, b.Log);
        if (double.IsInfinity(top)) return Wide.Undefined;
        var sum = a.Sign * Math.Exp(a.Log - top) + b.Sign * Math.Exp(b.Log - top);
        return sum == 0 ? Wide.Zero : new(Math.Sign(sum), top + Math.Log(Math.Abs(sum)));
    }

    private static Wide Power(Wide b, Wide e)
    {
        if (b.IsUndefined || e.IsUndefined) return Wide.Undefined;
        var r = e.ToDouble();
        if (!double.IsFinite(r)) return Wide.Undefined;
        if (b.Sign == 0) return r > 0 ? Wide.Zero : Wide.Undefined;
        var sign = 1;
        if (b.Sign < 0)
        {
            if (Math.Abs(r - Math.Round(r)) > 1e-12) return Wide.Undefined;
            r = Math.Round(r);
            sign = Math.Abs(r % 2) == 1 ? -1 : 1;
        }
        return r == 0 ? new(1, 0) : new(sign, r * b.Log);
    }

    private static Wide Exp(Wide w)
    {
        if (w.IsUndefined) return Wide.Undefined;
        var v = w.ToDouble();
        return v == double.NegativeInfinity ? Wide.Zero : v == double.PositiveInfinity ? Wide.Undefined : new(1, v);
    }

    /// <summary>log |w| is the stored logarithm, a number of ordinary size even when w itself does not fit in double precision.</summary>
    private static Wide Log(Wide w) => w.IsUndefined || w.Sign <= 0 ? Wide.Undefined : Wide.Of(w.Log);

    /// <summary>Beyond |u| = 20, cosh u = e^|u|·(1 + e^(−2|u|))/2, whose logarithm is |u| − log 2 + log(1 + e^(−2|u|)).</summary>
    private static Wide Cosh(Wide w)
    {
        if (w.IsUndefined) return Wide.Undefined;
        var u = Math.Abs(w.ToDouble());
        if (u < 20) return Wide.Of(Math.Cosh(u));
        return double.IsFinite(u) ? new(1, u - Math.Log(2) + Math.Log(1 + Math.Exp(-2 * u))) : Wide.Undefined;
    }

    /// <summary>Beyond |u| = 20, |sinh u| = e^|u|·(1 − e^(−2|u|))/2.</summary>
    private static Wide Sinh(Wide w)
    {
        if (w.IsUndefined) return Wide.Undefined;
        var v = w.ToDouble();
        var u = Math.Abs(v);
        if (u < 20) return Wide.Of(Math.Sinh(v));
        return double.IsFinite(u) ? new(Math.Sign(v), u - Math.Log(2) + Math.Log(1 - Math.Exp(-2 * u))) : Wide.Undefined;
    }
}
