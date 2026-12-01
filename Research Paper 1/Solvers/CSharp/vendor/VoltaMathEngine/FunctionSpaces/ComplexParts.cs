using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods;

namespace VoltaMathEngine.FunctionSpaces;

/// <summary>
/// The real and imaginary parts of an expression in real variables, so that a complex-valued function can be measured through real integrals:
/// |f|² = (Re f)² + (Im f)² and f·conj(g) = Re f·Re g + Im f·Im g + i(Im f·Re g − Re f·Im g). Every symbol other than i stands for a real number.
/// Elementary operations are split by their identities (e^(a+ib) = e^a(cos b + i sin b), sin(a + ib) = sin a cosh b + i cos a sinh b, and so on).
/// A function of a real argument stays as it is, with the meaning it has for real functions. A non-integer power of a complex base, or a function
/// of a complex argument without a rule here, has no single real and imaginary part without a branch choice, so the split returns null.
/// </summary>
internal static class ComplexParts
{
    /// <summary>The largest integer power of a complex base that is expanded.</summary>
    internal const int LargestExpandedPower = 12;

    /// <summary>True when the expression names the imaginary unit.</summary>
    internal static bool MentionsImaginaryUnit(ExpressionNode node)
        => node.TraversePreOrder().Any(static n => n is SymbolExpression { Name: "i" } or NamedConstantExpression { Name: "i" });

    /// <summary>(Re, Im) with both simplified, or null when the expression is outside the rules above.</summary>
    internal static (ExpressionNode Re, ExpressionNode Im)? Split(ExpressionNode node)
    {
        if (!MentionsImaginaryUnit(node)) return (node, Ex.Int(0));
        var parts = Parts(node);
        return parts is null ? null : (Ex.SimplifyKeeping(parts.Value.Re, []), Ex.SimplifyKeeping(parts.Value.Im, []));
    }

    private static (ExpressionNode Re, ExpressionNode Im)? Parts(ExpressionNode node)
    {
        if (node is SymbolExpression { Name: "i" } or NamedConstantExpression { Name: "i" }) return (Ex.Int(0), Ex.Int(1));
        if (!MentionsImaginaryUnit(node)) return (node, Ex.Int(0));
        switch (node)
        {
            case UnaryExpression { Operator: "-" } minus:
                return Parts(minus.Operand) is { } m ? (Ex.Neg(m.Re), Ex.Neg(m.Im)) : null;
            case UnaryExpression { Operator: "+" } plus:
                return Parts(plus.Operand);
            case BinaryExpression { Operator: "+" or "-" } sum:
            {
                if (Parts(sum.Left) is not { } l || Parts(sum.Right) is not { } r) return null;
                return sum.Operator == "+" ? (Ex.Add(l.Re, r.Re), Ex.Add(l.Im, r.Im)) : (Ex.Sub(l.Re, r.Re), Ex.Sub(l.Im, r.Im));
            }
            case BinaryExpression { Operator: "*" } product:
                return Parts(product.Left) is { } a && Parts(product.Right) is { } b ? Multiply(a, b) : null;
            case BinaryExpression { Operator: "/" } quotient:
            {
                if (Parts(quotient.Left) is not { } top || Parts(quotient.Right) is not { } bottom) return null;
                if (Ex.IsZero(bottom.Im)) return (Ex.Div(top.Re, bottom.Re), Ex.Div(top.Im, bottom.Re));
                // a/b = a·conj(b)/|b|².
                var size = Ex.Add(Ex.Pow(bottom.Re, 2), Ex.Pow(bottom.Im, 2));
                var scaled = Multiply(top, (bottom.Re, Ex.Neg(bottom.Im)));
                return (Ex.Div(scaled.Re, size), Ex.Div(scaled.Im, size));
            }
            case BinaryExpression { Operator: "^" } power:
                return Power(power.Left, power.Right);
            case FunctionExpression { Arguments.Length: 1 } function:
                return Function(function.Name.ToLowerInvariant(), function.Arguments[0]);
            default:
                return null;
        }
    }

    private static (ExpressionNode Re, ExpressionNode Im) Multiply((ExpressionNode Re, ExpressionNode Im) a, (ExpressionNode Re, ExpressionNode Im) b)
        => (Ex.Sub(Ex.Mul(a.Re, b.Re), Ex.Mul(a.Im, b.Im)), Ex.Add(Ex.Mul(a.Re, b.Im), Ex.Mul(a.Im, b.Re)));

    private static (ExpressionNode Re, ExpressionNode Im)? Power(ExpressionNode @base, ExpressionNode exponent)
    {
        if (!MentionsImaginaryUnit(exponent))
        {
            if (Parts(@base) is not { } z) return null;
            if (Ex.IsZero(z.Im)) return (Ex.Pow(z.Re, exponent), Ex.Int(0));
            if (!Ex.TryRational(exponent, out var r) || !r.Denominator.IsOne || r.Numerator > LargestExpandedPower || r.Numerator < -LargestExpandedPower) return null;
            var n = (int)r.Numerator;
            (ExpressionNode Re, ExpressionNode Im) result = (Ex.Int(1), Ex.Int(0));
            for (var k = 0; k < Math.Abs(n); k++) result = Multiply(result, z);
            if (n >= 0) return result;
            var size = Ex.Add(Ex.Pow(result.Re, 2), Ex.Pow(result.Im, 2));
            return (Ex.Div(result.Re, size), Ex.Div(Ex.Neg(result.Im), size));
        }
        // b^w for a real constant b > 0 is e^(w log b); e itself gives e^w.
        if (@base is SymbolExpression { Name: "e" } or NamedConstantExpression { Name: "e" }) return Function("exp", exponent);
        if (!MentionsImaginaryUnit(@base) && NumericalOperations.TryConstant(@base, out var value) && value > 0)
            return Function("exp", Ex.Mul(exponent, Ex.Fn("ln", @base)));
        return null;
    }

    private static (ExpressionNode Re, ExpressionNode Im)? Function(string name, ExpressionNode argument)
    {
        if (Parts(argument) is not { } z) return null;
        var (a, b) = z;
        if (Ex.IsZero(Ex.SimplifyKeeping(b, [])))
            return name switch
            {
                "conj" or "re" or "real" or "conjugate" => (a, Ex.Int(0)),
                "im" or "imag" => (Ex.Int(0), Ex.Int(0)),
                _ => (Ex.Fn(name, a), Ex.Int(0)),
            };
        return name switch
        {
            "exp" => (Ex.Mul(Ex.Fn("exp", a), Ex.Fn("cos", b)), Ex.Mul(Ex.Fn("exp", a), Ex.Fn("sin", b))),
            "sin" => (Ex.Mul(Ex.Fn("sin", a), Ex.Fn("cosh", b)), Ex.Mul(Ex.Fn("cos", a), Ex.Fn("sinh", b))),
            "cos" => (Ex.Mul(Ex.Fn("cos", a), Ex.Fn("cosh", b)), Ex.Neg(Ex.Mul(Ex.Fn("sin", a), Ex.Fn("sinh", b)))),
            "sinh" => (Ex.Mul(Ex.Fn("sinh", a), Ex.Fn("cos", b)), Ex.Mul(Ex.Fn("cosh", a), Ex.Fn("sin", b))),
            "cosh" => (Ex.Mul(Ex.Fn("cosh", a), Ex.Fn("cos", b)), Ex.Mul(Ex.Fn("sinh", a), Ex.Fn("sin", b))),
            "conj" or "conjugate" => (a, Ex.Neg(b)),
            "re" or "real" => (a, Ex.Int(0)),
            "im" or "imag" => (b, Ex.Int(0)),
            "abs" => (Ex.Fn("sqrt", Ex.Add(Ex.Pow(a, 2), Ex.Pow(b, 2))), Ex.Int(0)),
            _ => null,
        };
    }
}
