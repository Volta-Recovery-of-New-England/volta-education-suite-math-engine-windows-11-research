using System.Collections.Concurrent;
using System.Globalization;
using System.Numerics;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Graphing;

/// <summary>
/// Compiles a real expression in a few named variables once into a delegate over doubles, so the thousands of points a surface or curve is sampled at do not each
/// re-parse, substitute, serialize and re-evaluate the text. It answers only where double arithmetic gives the same real value the general evaluator would: anything
/// outside its small vocabulary, or any point where the result is not a finite real number (a domain error, a pole, a complex value), is declined and left to the general
/// evaluator, which reports it properly.
/// </summary>
internal static class Graph3DFastEvaluator
{
    private const int CacheLimit = 256;
    private static readonly ConcurrentDictionary<string, Func<double[], double>?> Cache = new(StringComparer.Ordinal);

    /// <summary>The value at the given variables, or null when the fast path does not apply and the general evaluator must be used.</summary>
    public static double? TryEvaluate(string source, IReadOnlyDictionary<string, double> variables, EvaluationContext context)
    {
        if (context.Intent != EvaluationIntent.Approximate || context.AngleUnit != AngleUnit.Radians || context.CommonLogarithm) return null;
        var complexAllowed = context.DomainPreference != EvaluationDomainPreference.RealOnly && context.BranchConvention == ComplexBranchConvention.Principal;
        var names = variables.Keys.ToArray();
        Array.Sort(names, StringComparer.Ordinal);
        var key = source + "\u0001" + string.Join(",", names);
        if (!Cache.TryGetValue(key, out var compiled))
        {
            compiled = Compile(source, names, complexAllowed);
            if (Cache.Count >= CacheLimit) Cache.Clear();
            Cache[key] = compiled;
        }
        if (compiled is null) return null;
        var values = new double[names.Length];
        for (var i = 0; i < names.Length; i++) values[i] = variables[names[i]];
        var result = compiled(values);
        return double.IsFinite(result) ? result : null;
    }

    private static Func<double[], double>? Compile(string source, string[] names, bool complexAllowed)
    {
        try
        {
            var parsed = new Parsing.MathExpressionParser().Parse(source);
            if (!parsed.IsSuccess || parsed.Expression is null) return null;
            var real = Build(parsed.Expression, names);
            if (real is not null || !complexAllowed) return real;
            // Outside the real vocabulary (the symbol i, gamma, zeta, erf), the expression is evaluated over complex numbers and kept only where the result is real.
            var complex = BuildComplex(parsed.Expression, names);
            if (complex is null) return null;
            return values =>
            {
                var z = complex(values);
                return Math.Abs(z.Imaginary) <= 1e-12 * Math.Max(1, Math.Abs(z.Real)) ? z.Real : double.NaN;
            };
        }
        catch (Exception) { return null; }
    }

    /// <summary>The compiled form of an expression tree over the named variables (values passed in the same order), or null when it uses anything outside the fast vocabulary.</summary>
    public static Func<double[], double>? Compile(ExpressionNode node, params string[] names) => Build(node, names);
    public static Func<double[], Complex>? CompileComplex(ExpressionNode node, params string[] names) => BuildComplex(node, names);

    private static Func<double[], double>? Build(ExpressionNode node, string[] names)
    {
        switch (node)
        {
            case NumericValueExpression { Value: var value } when value.Kind != NumericKind.Complex:
            {
                var number = value.ToDouble();
                return double.IsFinite(number) ? _ => number : null;
            }
            case LiteralExpression { LiteralKind: LiteralKind.Integer or LiteralKind.Decimal } literal when double.TryParse(literal.Value, NumberStyles.Float, CultureInfo.InvariantCulture, out var parsed) && double.IsFinite(parsed):
                return _ => parsed;
            case NamedConstantExpression { Name: "pi" }: return _ => Math.PI;
            case NamedConstantExpression { Name: "e" }: return _ => Math.E;
            case SymbolExpression symbol:
            {
                var index = Array.IndexOf(names, symbol.Name);
                return index < 0 ? null : values => values[index];
            }
            case UnaryExpression { Operator: "-" or "+" } unary:
            {
                var operand = Build(unary.Operand, names);
                if (operand is null) return null;
                return unary.Operator == "-" ? values => -operand(values) : operand;
            }
            case BinaryExpression binary:
            {
                var left = Build(binary.Left, names); var right = Build(binary.Right, names);
                if (left is null || right is null) return null;
                switch (binary.Operator)
                {
                    case "+": return values => left(values) + right(values);
                    case "-": return values => left(values) - right(values);
                    case "*": return values => left(values) * right(values);
                    case "/": return values => { var d = right(values); return d == 0 ? double.NaN : left(values) / d; };
                    case "^": return values => Power(left(values), right(values));
                    default: return null;
                }
            }
            case FunctionExpression { Arguments.Length: 1 } call:
            {
                var argument = Build(call.Arguments[0], names);
                if (argument is null) return null;
                Func<double, double>? function = call.Name.ToLowerInvariant() switch
                {
                    "sin" => Math.Sin,
                    "cos" => Math.Cos,
                    "tan" => Math.Tan,
                    "atan" => Math.Atan,
                    "asin" => static v => v is >= -1 and <= 1 ? Math.Asin(v) : double.NaN,
                    "acos" => static v => v is >= -1 and <= 1 ? Math.Acos(v) : double.NaN,
                    "sinh" => Math.Sinh,
                    "cosh" => Math.Cosh,
                    "tanh" => Math.Tanh,
                    "exp" => Math.Exp,
                    "ln" or "log" => static v => v > 0 ? Math.Log(v) : double.NaN,
                    "sqrt" => static v => v >= 0 ? Math.Sqrt(v) : double.NaN,
                    "abs" => Math.Abs,
                    _ => null
                };
                return function is null ? null : values => function(argument(values));
            }
            default: return null;
        }
    }

    private static double Power(double b, double e)
    {
        if (b == 0 && e <= 0) return double.NaN;
        if (b < 0 && e != Math.Floor(e)) return double.NaN;
        return Math.Pow(b, e);
    }

    private static Func<double[], Complex>? BuildComplex(ExpressionNode node, string[] names)
    {
        switch (node)
        {
            case NumericValueExpression { Value: var value } when value.Kind != NumericKind.Complex:
            {
                var number = new Complex(value.ToDouble(), 0);
                return double.IsFinite(number.Real) ? _ => number : null;
            }
            case LiteralExpression { LiteralKind: LiteralKind.Integer or LiteralKind.Decimal } literal when double.TryParse(literal.Value, NumberStyles.Float, CultureInfo.InvariantCulture, out var parsed) && double.IsFinite(parsed):
            {
                var number = new Complex(parsed, 0);
                return _ => number;
            }
            case NamedConstantExpression { Name: "pi" }: return _ => Math.PI;
            case NamedConstantExpression { Name: "e" }: return _ => Math.E;
            case SymbolExpression symbol:
            {
                var index = Array.IndexOf(names, symbol.Name);
                if (index >= 0) return values => values[index];
                if (symbol.Name.Equals("i", StringComparison.OrdinalIgnoreCase)) return _ => Complex.ImaginaryOne;
                if (symbol.Name.Equals("pi", StringComparison.OrdinalIgnoreCase)) return _ => Math.PI;
                if (symbol.Name.Equals("e", StringComparison.OrdinalIgnoreCase)) return _ => Math.E;
                return null;
            }
            case UnaryExpression { Operator: "-" or "+" } unary:
            {
                var operand = BuildComplex(unary.Operand, names);
                if (operand is null) return null;
                return unary.Operator == "-" ? values => -operand(values) : operand;
            }
            case BinaryExpression binary:
            {
                var left = BuildComplex(binary.Left, names); var right = BuildComplex(binary.Right, names);
                if (left is null || right is null) return null;
                switch (binary.Operator)
                {
                    case "+": return values => left(values) + right(values);
                    case "-": return values => left(values) - right(values);
                    case "*": return values => left(values) * right(values);
                    case "/": return values => { var d = right(values); return d == Complex.Zero ? double.NaN : left(values) / d; };
                    case "^": return values => ComplexPower(left(values), right(values));
                    default: return null;
                }
            }
            case FunctionExpression { Arguments.Length: 1 } call:
            {
                var argument = BuildComplex(call.Arguments[0], names);
                if (argument is null) return null;
                Func<Complex, Complex>? function = call.Name.ToLowerInvariant() switch
                {
                    "sin" => Complex.Sin,
                    "cos" => Complex.Cos,
                    "tan" => Complex.Tan,
                    "asin" => Complex.Asin,
                    "acos" => Complex.Acos,
                    "atan" => Complex.Atan,
                    "exp" => Complex.Exp,
                    "sinh" => Complex.Sinh,
                    "cosh" => Complex.Cosh,
                    "tanh" => Complex.Tanh,
                    "asinh" => static v => Complex.Log(v + Complex.Sqrt(v * v + 1)),
                    "acosh" => static v => Complex.Log(v + Complex.Sqrt(v + 1) * Complex.Sqrt(v - 1)),
                    "atanh" => static v => (Complex.Log(1 + v) - Complex.Log(1 - v)) / 2,
                    "ln" or "log" => static v => v == Complex.Zero ? double.NaN : Complex.Log(v),
                    "sqrt" => Complex.Sqrt,
                    "abs" => static v => Complex.Abs(v),
                    "gamma" or "spgamma" => ComplexSpecialFunctions.Gamma,
                    "erf" => ComplexSpecialFunctions.Erf,
                    "erfc" => ComplexSpecialFunctions.Erfc,
                    "zeta" => ComplexSpecialFunctions.Zeta,
                    _ => null
                };
                return function is null ? null : values => function(argument(values));
            }
            default: return null;
        }
    }

    private static Complex ComplexPower(Complex b, Complex e)
    {
        if (e.Imaginary == 0 && e.Real == Math.Floor(e.Real) && Math.Abs(e.Real) <= 64)
        {
            var n = (int)Math.Abs(e.Real);
            if (b == Complex.Zero) return e.Real > 0 ? Complex.Zero : e.Real == 0 ? double.NaN : double.NaN;
            var result = Complex.One;
            for (var k = 0; k < n; k++) result *= b;
            return e.Real < 0 ? Complex.One / result : result;
        }
        if (b == Complex.Zero) return e.Imaginary == 0 && e.Real > 0 ? Complex.Zero : double.NaN;
        if (b.Imaginary == 0 && e.Imaginary == 0 && b.Real > 0) return Math.Pow(b.Real, e.Real);
        return Complex.Pow(b, e);
    }
}
