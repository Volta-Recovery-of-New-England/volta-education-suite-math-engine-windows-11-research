using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Graphing;

/// <summary>
/// A function of the complex variable z, such as f(z) = (z - 1)/(z + 1), drawn as the surface of its modulus over the plane z = x + i y. The real and
/// imaginary parts of the function are written out as ordinary real expressions in x and y, so the surface is plotted like any other z = g(x, y).
/// </summary>
public static class ComplexSurface
{
    private sealed record Part(string Re, string Im);

    private const int MaxPower = 12;
    private const int MaxLength = 6000;

    /// <summary>The surface source (z = |f(x + i y)|) for a definition f(z) = ... or an expression in z alone; null when the input is not of that kind.</summary>
    public static string? TryRewrite(ExpressionNode expression)
    {
        ArgumentNullException.ThrowIfNull(expression);
        ExpressionNode body;
        if (expression is BinaryExpression { Operator: "=", Left: FunctionExpression { Arguments: [SymbolExpression { Name: "z" }] }, Right: var definition }) body = definition;
        else if (expression is BinaryExpression { Operator: "=" or "<" or ">" or "<=" or ">=" or "≤" or "≥" or "≠" }) return null;
        else body = expression;
        var symbols = body.TraversePreOrder().OfType<SymbolExpression>().Select(static s => s.Name).ToHashSet();
        if (!symbols.Contains("z") || symbols.Contains("x") || symbols.Contains("y")) return null;
        try
        {
            var part = Split(body);
            var source = $"sqrt(({part.Re})^2+({part.Im})^2)";
            return source.Length <= MaxLength ? source : null;
        }
        catch (NotSupportedException) { return Direct(body); }
    }

    /// <summary>Functions with no closed real and imaginary parts (gamma, zeta, erf and the like) are left to the evaluator, which takes complex values: the surface is abs(f(x + i*y)).</summary>
    private static string? Direct(ExpressionNode body)
    {
        var point = new BinaryExpression("+", new SymbolExpression("x"), new BinaryExpression("*", new SymbolExpression("i"), new SymbolExpression("y")));
        var substituted = Symbolics.SubstitutionService.Apply(body, [new KeyValuePair<string, ExpressionNode>("z", point)]);
        if (!substituted.IsSuccess || substituted.Expression is null) return null;
        var source = $"abs({ExpressionSourceSerializer.Serialize(substituted.Expression)})";
        return source.Length <= MaxLength ? source : null;
    }

    private static string Paren(string text) => "(" + text + ")";

    private static Part Add(Part a, Part b) => new($"{Paren(a.Re)}+{Paren(b.Re)}", $"{Paren(a.Im)}+{Paren(b.Im)}");

    private static Part Sub(Part a, Part b) => new($"{Paren(a.Re)}-{Paren(b.Re)}", $"{Paren(a.Im)}-{Paren(b.Im)}");

    private static Part Mul(Part a, Part b) => new(
        $"{Paren(a.Re)}*{Paren(b.Re)}-{Paren(a.Im)}*{Paren(b.Im)}",
        $"{Paren(a.Re)}*{Paren(b.Im)}+{Paren(a.Im)}*{Paren(b.Re)}");

    private static Part Div(Part a, Part b)
    {
        var norm = $"({Paren(b.Re)}^2+{Paren(b.Im)}^2)";
        return new(
            $"({Paren(a.Re)}*{Paren(b.Re)}+{Paren(a.Im)}*{Paren(b.Im)})/{norm}",
            $"({Paren(a.Im)}*{Paren(b.Re)}-{Paren(a.Re)}*{Paren(b.Im)})/{norm}");
    }

    private static string Sinh(string v) => $"((exp({v})-exp(-({v})))/2)";

    private static string Cosh(string v) => $"((exp({v})+exp(-({v})))/2)";

    private static string Modulus(Part a) => $"sqrt({Paren(a.Re)}^2+{Paren(a.Im)}^2)";

    private static Part Split(ExpressionNode node)
    {
        switch (node)
        {
            case SymbolExpression { Name: "z" }: return new("x", "y");
            case SymbolExpression { Name: "i" }: return new("0", "1");
            case NamedConstantExpression { Name: "pi" }: return new("pi", "0");
            case NamedConstantExpression { Name: "e" }: return new("e", "0");
            case UnaryExpression { Operator: "-", Operand: var operand }:
            {
                var inner = Split(operand);
                return new($"-{Paren(inner.Re)}", $"-{Paren(inner.Im)}");
            }
            case BinaryExpression { Operator: "+" } sum: return Add(Split(sum.Left), Split(sum.Right));
            case BinaryExpression { Operator: "-" } difference: return Sub(Split(difference.Left), Split(difference.Right));
            case BinaryExpression { Operator: "*" } product: return Mul(Split(product.Left), Split(product.Right));
            case BinaryExpression { Operator: "/" } quotient: return Div(Split(quotient.Left), Split(quotient.Right));
            case BinaryExpression { Operator: "^", Right: var exponent } power when Ex.TryRational(exponent, out var n) && n.Denominator.IsOne && BigInteger.Abs(n.Numerator) <= MaxPower:
            {
                var baseValue = Split(power.Left);
                var count = (int)BigInteger.Abs(n.Numerator);
                var result = new Part("1", "0");
                for (var k = 0; k < count; k++) result = Mul(result, baseValue);
                return n.Numerator.Sign < 0 ? Div(new("1", "0"), result) : result;
            }
            case FunctionExpression { Arguments.Length: 1 } call:
                return Function(call.Name.ToLowerInvariant(), Split(call.Arguments[0]));
            default:
                if (Ex.TryRational(node, out var value)) return new(value.Denominator.IsOne ? value.Numerator.ToString() : $"({value.Numerator}/{value.Denominator})", "0");
                throw new NotSupportedException();
        }
    }

    private static Part Function(string name, Part w)
    {
        var (a, b) = (Paren(w.Re), Paren(w.Im));
        switch (name)
        {
            case "exp": return new($"exp({a})*cos({b})", $"exp({a})*sin({b})");
            // The plotter's evaluator has exp but not sinh or cosh, so the hyperbolic parts are written with exp.
            case "sin": return new($"sin({a})*{Cosh(b)}", $"cos({a})*{Sinh(b)}");
            case "cos": return new($"cos({a})*{Cosh(b)}", $"-sin({a})*{Sinh(b)}");
            case "sinh": return new($"{Sinh(a)}*cos({b})", $"{Cosh(a)}*sin({b})");
            case "cosh": return new($"{Cosh(a)}*cos({b})", $"{Sinh(a)}*sin({b})");
            case "tan": return Div(Function("sin", w), Function("cos", w));
            case "conj": return new(w.Re, $"-{b}");
            case "re": return new(w.Re, "0");
            case "im": return new(w.Im, "0");
            case "abs": return new(Modulus(w), "0");
            case "sqrt": return new($"sqrt(({Modulus(w)}+{a})/2)", $"sign({b})*sqrt(({Modulus(w)}-{a})/2)");
            case "ln" or "log": return new($"ln({Modulus(w)})", $"2*atan({b}/({Modulus(w)}+{a}))");
            default: throw new NotSupportedException();
        }
    }
}
