using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Transforms;

/// <summary>A complex number with exact rational parts.</summary>
internal readonly record struct ComplexRational(Rational Re, Rational Im)
{
    internal static ComplexRational Zero => new(Rational.Zero, Rational.Zero);
    internal static ComplexRational Real(Rational value) => new(value, Rational.Zero);

    public static ComplexRational operator +(ComplexRational a, ComplexRational b) => new(a.Re + b.Re, a.Im + b.Im);
    public static ComplexRational operator -(ComplexRational a, ComplexRational b) => new(a.Re - b.Re, a.Im - b.Im);
    public static ComplexRational operator *(ComplexRational a, ComplexRational b) => new(a.Re * b.Re - a.Im * b.Im, a.Re * b.Im + a.Im * b.Re);

    public static ComplexRational operator /(ComplexRational a, ComplexRational b)
    {
        var norm = b.Re * b.Re + b.Im * b.Im;
        if (norm == Rational.Zero) throw new DivideByZeroException();
        return new((a.Re * b.Re + a.Im * b.Im) / norm, (a.Im * b.Re - a.Re * b.Im) / norm);
    }

    internal Rational NormSquared => Re * Re + Im * Im;

    internal static ComplexRational Evaluate(RPoly polynomial, ComplexRational x)
    {
        var result = Zero;
        for (var i = polynomial.Degree; i >= 0; i--) result = result * x + Real(polynomial[i]);
        return result;
    }
}

/// <summary>A ratio of two rational polynomials in one variable, built from an expression and reduced by the greatest common divisor.</summary>
internal sealed class RationalFunction
{
    internal RationalFunction(RPoly numerator, RPoly denominator)
    {
        if (denominator.IsZero) throw new DivideByZeroException();
        var gcd = RPoly.Gcd(numerator.IsZero ? denominator : numerator, denominator);
        if (gcd.Degree >= 1)
        {
            numerator = numerator.DivRem(gcd).Quotient;
            denominator = denominator.DivRem(gcd).Quotient;
        }
        var lead = denominator.Lead;
        Numerator = numerator.Scale(Rational.One / lead);
        Denominator = denominator.Scale(Rational.One / lead);
    }

    internal RPoly Numerator { get; }
    internal RPoly Denominator { get; }

    internal static bool TryParse(ExpressionNode node, string variable, out RationalFunction function)
    {
        function = null!;
        if (!TryParseCore(node, variable, out var n, out var d)) return false;
        if (d.IsZero) return false;
        function = new RationalFunction(n, d);
        return true;
    }

    private static bool TryParseCore(ExpressionNode node, string variable, out RPoly num, out RPoly den)
    {
        num = RPoly.Zero; den = RPoly.One;
        if (RPoly.TryParse(node, variable, out var poly)) { num = poly; return true; }
        switch (node)
        {
            case UnaryExpression { Operator: "-", Operand: var operand } when TryParseCore(operand, variable, out var n, out var d):
                num = n.Neg(); den = d; return true;
            case BinaryExpression { Operator: "+" or "-" } sum when TryParseCore(sum.Left, variable, out var ln, out var ld) && TryParseCore(sum.Right, variable, out var rn, out var rd):
                var cross = ld.Mul(rn);
                num = sum.Operator == "+" ? ln.Mul(rd).Add(cross) : ln.Mul(rd).Sub(cross);
                den = ld.Mul(rd); return Bounded(num, den);
            case BinaryExpression { Operator: "*" } product when TryParseCore(product.Left, variable, out var ln, out var ld) && TryParseCore(product.Right, variable, out var rn, out var rd):
                num = ln.Mul(rn); den = ld.Mul(rd); return Bounded(num, den);
            case BinaryExpression { Operator: "/" } quotient when TryParseCore(quotient.Left, variable, out var ln, out var ld) && TryParseCore(quotient.Right, variable, out var rn, out var rd) && !rn.IsZero:
                num = ln.Mul(rd); den = ld.Mul(rn); return Bounded(num, den);
            case BinaryExpression { Operator: "^" } power when Ex.TryRational(power.Right, out var e) && e.Denominator.IsOne && BigInteger.Abs(e.Numerator) <= 24
                && TryParseCore(power.Left, variable, out var bn, out var bd):
                var k = (int)BigInteger.Abs(e.Numerator);
                var (pn, pd) = (bn.Pow(k), bd.Pow(k));
                if (e.Numerator.Sign < 0) { if (pn.IsZero) return false; (pn, pd) = (pd, pn); }
                num = pn; den = pd; return Bounded(num, den);
            default: return false;
        }
    }

    private static bool Bounded(RPoly num, RPoly den) => num.Degree <= 48 && den.Degree <= 48;

    /// <summary>Residue at a rational real point, from the Taylor series of (z - p)^m F at p. Zero when the point is not a pole.</summary>
    internal Rational ResidueAtReal(Rational point)
    {
        var shiftedDen = Shift(Denominator, point);
        var multiplicity = 0;
        while (multiplicity <= shiftedDen.Degree && shiftedDen[multiplicity] == Rational.Zero) multiplicity++;
        if (multiplicity == 0) return Rational.Zero;
        var shiftedNum = Shift(Numerator, point);
        // N(w) / (w^m G(w)) with G(0) != 0: the residue is the coefficient of w^(m-1) in N / G.
        var g = new RPoly(Enumerable.Range(multiplicity, shiftedDen.Degree - multiplicity + 1).Select(i => shiftedDen[i]));
        var series = SeriesQuotient(shiftedNum, g, multiplicity);
        return series[multiplicity - 1];
    }

    /// <summary>The residue of exp(k z) F(z) at a rational point, as the rational number that multiplies exp(k point).</summary>
    internal Rational ResidueWithExponentialAtReal(Rational point, Rational k)
    {
        var shiftedDen = Shift(Denominator, point);
        var multiplicity = 0;
        while (multiplicity <= shiftedDen.Degree && shiftedDen[multiplicity] == Rational.Zero) multiplicity++;
        if (multiplicity == 0) return Rational.Zero;
        var shiftedNum = Shift(Numerator, point);
        var g = new RPoly(Enumerable.Range(multiplicity, shiftedDen.Degree - multiplicity + 1).Select(i => shiftedDen[i]));
        var series = SeriesQuotient(shiftedNum, g, multiplicity);
        // exp(k z) = exp(k point) exp(k w); the residue is the coefficient of w^(m-1) in exp(k w) N / G.
        var total = Rational.Zero;
        var power = Rational.One;
        var factorial = BigInteger.One;
        for (var j = 0; j < multiplicity; j++)
        {
            if (j > 0) { power *= k; factorial *= j; }
            total += series[multiplicity - 1 - j] * power / new Rational(factorial, BigInteger.One);
        }
        return total;
    }

    /// <summary>The coefficients of p(w + point) in w.</summary>
    internal static RPoly Shift(RPoly polynomial, Rational point)
    {
        var result = RPoly.Zero;
        var step = new RPoly([point, Rational.One]);
        for (var i = polynomial.Degree; i >= 0; i--) result = result.Mul(step).Add(RPoly.Const(polynomial[i]));
        return result;
    }

    /// <summary>The first <paramref name="count"/> Taylor coefficients of a / b, where b(0) is not zero.</summary>
    internal static Rational[] SeriesQuotient(RPoly a, RPoly b, int count)
    {
        var result = new Rational[count];
        for (var k = 0; k < count; k++)
        {
            var value = a[k];
            for (var j = 1; j <= k; j++) value -= b[j] * result[k - j];
            result[k] = value / b[0];
        }
        return result;
    }
}
