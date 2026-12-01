using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Transforms.Laurent;

/// <summary>A quotient of polynomials in z with Gaussian-rational coefficients.</summary>
internal sealed record CRat(ComplexPoly Num, ComplexPoly Den)
{
    internal static CRat Constant(ComplexRational c) => new(new ComplexPoly([c]), new ComplexPoly([ComplexRational.Real(Rational.One)]));
    internal static CRat Z => new(ComplexPolyAlgebra.Monomial(1), Constant(ComplexRational.Real(Rational.One)).Den);

    internal CRat Add(CRat o) => new(Num.Mul(o.Den).Add(o.Num.Mul(Den)), Den.Mul(o.Den));
    internal CRat Mul(CRat o) => new(Num.Mul(o.Num), Den.Mul(o.Den));
    internal CRat Negate() => new(ComplexPolyAlgebra.Negate(Num), Den);
    internal CRat Inverse() => Num.IsZero ? throw new DivideByZeroException() : new(Den, Num);
    internal CRat Pow(int n)
    {
        var r = Constant(ComplexRational.Real(Rational.One));
        var b = n < 0 ? Inverse() : this;
        for (var i = 0; i < Math.Abs(n); i++) r = r.Mul(b);
        return r;
    }

    /// <summary>The reduced form: common factors removed and the denominator made monic.</summary>
    internal CRat Reduced()
    {
        if (Num.IsZero) return Constant(ComplexRational.Zero);
        var g = ComplexPolyAlgebra.Gcd(Num, Den);
        var n = g.Degree >= 1 ? ComplexPolyAlgebra.DivRem(Num, g).Quotient : Num;
        var d = g.Degree >= 1 ? ComplexPolyAlgebra.DivRem(Den, g).Quotient : Den;
        var lead = ComplexRational.Real(Rational.One) / d[d.Degree];
        return new(ComplexPolyAlgebra.Scale(n, lead), ComplexPolyAlgebra.Scale(d, lead));
    }
}

/// <summary>
/// Reads a rational function of cos kθ and sin kθ (k an integer) and rewrites it as a rational function of z = e^{iθ}, using cos kθ = (z^k + z^-k)/2 and
/// sin kθ = (z^k − z^-k)/(2i). Constants may be Gaussian rationals. Powers must be integers.
/// </summary>
internal static class TrigRationalParser
{
    /// <summary>Reads a rational function of the variable itself (no trigonometric functions), with Gaussian-rational constants and integer powers.</summary>
    internal static bool TryParseRational(ExpressionNode node, string variable, out CRat result, out string reason) => TryParse(node, variable, out result, out reason, true);

    internal static bool TryParse(ExpressionNode node, string variable, out CRat result, out string reason, bool rational = false)
    {
        reason = "";
        try
        {
            var r = Read(node, variable, rational);
            if (r is null) { result = null!; reason = rational ? "the integrand is not a rational function of the variable" : "the integrand is not a rational function of cos and sin of integer multiples of the variable"; return false; }
            result = r;
            return true;
        }
        catch (DivideByZeroException)
        {
            result = null!;
            reason = "the integrand divides by zero";
            return false;
        }
    }

    private static CRat Cos(int k)
    {
        k = Math.Abs(k);
        var half = ComplexRational.Real(new Rational(1, 2));
        var zk = ComplexPolyAlgebra.Monomial(k);
        var num = ComplexPolyAlgebra.Monomial(2 * k).Add(new ComplexPoly([ComplexRational.Real(Rational.One)]));
        return new CRat(ComplexPolyAlgebra.Scale(num, half), zk);
    }

    private static CRat Sin(int k)
    {
        var sign = Math.Sign(k);
        k = Math.Abs(k);
        if (k == 0) return CRat.Constant(ComplexRational.Zero);
        var inverseTwoI = new ComplexRational(Rational.Zero, new Rational(-1, 2));
        var num = ComplexPolyAlgebra.Sub(ComplexPolyAlgebra.Monomial(2 * k), new ComplexPoly([ComplexRational.Real(Rational.One)]));
        var r = new CRat(ComplexPolyAlgebra.Scale(num, inverseTwoI), ComplexPolyAlgebra.Monomial(k));
        return sign < 0 ? r.Negate() : r;
    }

    private static bool Multiple(ExpressionNode arg, string variable, out int k)
    {
        k = 0;
        switch (arg)
        {
            case SymbolExpression s when s.Name == variable: k = 1; return true;
            case UnaryExpression { Operator: "-" } u when Multiple(u.Operand, variable, out var inner): k = -inner; return true;
            case BinaryExpression { Operator: "*" } b when LaurentArguments.TryInteger(b.Left, out var c) && Multiple(b.Right, variable, out var inner): k = c * inner; return true;
            case BinaryExpression { Operator: "*" } b when LaurentArguments.TryInteger(b.Right, out var c) && Multiple(b.Left, variable, out var inner): k = c * inner; return true;
            default: return false;
        }
    }

    private static CRat? Read(ExpressionNode node, string variable, bool rational = false)
    {
        if (LaurentArguments.TryGaussian(node, out var constant)) return CRat.Constant(constant);
        switch (node)
        {
            case SymbolExpression s when rational && s.Name == variable: return CRat.Z;
            case FunctionExpression when rational: return null;
            case UnaryExpression { Operator: "-" } u: return Read(u.Operand, variable, rational)?.Negate();
            case UnaryExpression { Operator: "+" } u: return Read(u.Operand, variable, rational);
            case BinaryExpression b:
            {
                if (b.Operator == "^")
                {
                    if (!LaurentArguments.TryInteger(b.Right, out var n) || Math.Abs(n) > 64) return null;
                    return Read(b.Left, variable, rational)?.Pow(n);
                }
                var l = Read(b.Left, variable, rational);
                var r = Read(b.Right, variable, rational);
                if (l is null || r is null) return null;
                return b.Operator switch
                {
                    "+" => l.Add(r),
                    "-" => l.Add(r.Negate()),
                    "*" => l.Mul(r),
                    "/" => l.Mul(r.Inverse()),
                    _ => null
                };
            }
            case FunctionExpression { Arguments.Length: 1 } f when Multiple(f.Arguments[0], variable, out var k):
                return f.Name switch
                {
                    "sin" => Sin(k),
                    "cos" => Cos(k),
                    "tan" => Sin(k).Mul(Cos(k).Inverse()),
                    "cot" => Cos(k).Mul(Sin(k).Inverse()),
                    "sec" => Cos(k).Inverse(),
                    "csc" => Sin(k).Inverse(),
                    _ => null
                };
            default: return null;
        }
    }
}
