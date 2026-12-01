using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Calculus;

/// <summary>Reads an expression as a quotient of polynomials with rational coefficients. Only + - * / and integer powers are followed.</summary>
internal static class RationalFunctionParser
{
    internal static bool TryParse(ExpressionNode node, string variable, out RPoly numerator, out RPoly denominator)
    {
        numerator = RPoly.Zero;
        denominator = RPoly.One;
        if (RPoly.TryParse(node, variable, out var polynomial)) { numerator = polynomial; return true; }
        switch (node)
        {
            case UnaryExpression { Operator: "-", Operand: var operand } when TryParse(operand, variable, out var n, out var d):
                numerator = n.Neg(); denominator = d; return true;
            case BinaryExpression { Operator: "+" or "-" } sum when TryParse(sum.Left, variable, out var n1, out var d1) && TryParse(sum.Right, variable, out var n2, out var d2):
                numerator = sum.Operator == "+" ? n1.Mul(d2).Add(n2.Mul(d1)) : n1.Mul(d2).Sub(n2.Mul(d1));
                denominator = d1.Mul(d2);
                return Bounded(numerator, denominator);
            case BinaryExpression { Operator: "*" } product when TryParse(product.Left, variable, out var n3, out var d3) && TryParse(product.Right, variable, out var n4, out var d4):
                numerator = n3.Mul(n4); denominator = d3.Mul(d4); return Bounded(numerator, denominator);
            case BinaryExpression { Operator: "/" } quotient when TryParse(quotient.Left, variable, out var n5, out var d5) && TryParse(quotient.Right, variable, out var n6, out var d6) && !n6.IsZero:
                numerator = n5.Mul(d6); denominator = d5.Mul(n6); return Bounded(numerator, denominator);
            case BinaryExpression { Operator: "^" } power when Ex.TryRational(power.Right, out var e) && e.Denominator.IsOne && System.Numerics.BigInteger.Abs(e.Numerator) <= 24
                && TryParse(power.Left, variable, out var n7, out var d7):
                var k = (int)e.Numerator;
                if (k >= 0) { numerator = n7.Pow(k); denominator = d7.Pow(k); return Bounded(numerator, denominator); }
                if (n7.IsZero) return false;
                numerator = d7.Pow(-k); denominator = n7.Pow(-k); return Bounded(numerator, denominator);
            default:
                return false;
        }
    }

    private static bool Bounded(RPoly numerator, RPoly denominator) => numerator.Degree <= RPoly.MaxParsedDegree && denominator.Degree <= RPoly.MaxParsedDegree;
}

internal sealed partial class IntegrationEngine
{
    private ExpressionNode? RationalFunctionIntegral(ExpressionNode integrand)
    {
        if (!RationalFunctionParser.TryParse(integrand, _x, out var numerator, out var denominator)) return null;
        var common = RPoly.Gcd(numerator, denominator);
        if (common.Degree > 0) { numerator = numerator.DivRem(common).Quotient; denominator = denominator.DivRem(common).Quotient; }
        if (denominator.IsConstant)
        {
            var polynomial = numerator.Scale(Rational.One / denominator.Lead).Antiderivative();
            Step("power-rule-integral", "A polynomial is integrated term by term with the power rule.", integrand, null);
            return polynomial.ToExpression(_x);
        }
        if (!PartialFractionDecomposition.TryDecompose(numerator, denominator, out var quotient, out var terms, out _)) return null;
        var parts = new List<ExpressionNode>();
        if (!quotient.IsZero) parts.Add(quotient.Antiderivative().ToExpression(_x));
        foreach (var term in terms)
        {
            var part = TermIntegral(term);
            if (part is null) return null;
            parts.Add(part);
        }
        Step("partial-fractions", "Polynomial division and partial fractions over the rationals split the integrand into terms of the form A/(x-r)^k and (Bx+C)/q^k.", integrand, null);
        ExpressionNode? sum = null;
        foreach (var part in parts)
            sum = sum is null ? part : part is UnaryExpression { Operator: "-", Operand: var inner } ? Ex.Sub(sum, inner) : Ex.Add(sum, part);
        return sum ?? Ex.Int(0);
    }

    private ExpressionNode? TermIntegral(PartialFractionTerm term)
    {
        var factor = term.Factor;
        var factorExpression = factor.ToExpression(_x);
        var k = term.Power;
        if (factor.Degree == 1)
        {
            var a = term.Numerator[0];
            if (k == 1)
            {
                Need(factorExpression, DomainRelation.NonZero, "A simple pole is excluded from the domain");
                Step("logarithmic-term", "A term A/(x-r) integrates to A ln|x-r|.", null, null);
                return Ex.Mul(Ex.Rat(a), LnAbs(factorExpression));
            }
            Need(factorExpression, DomainRelation.NonZero, "A pole is excluded from the domain");
            Step("power-term", "A term A/(x-r)^k with k above one integrates by the power rule.", null, null);
            return Ex.Div(Ex.Rat(a / new Rational(1 - k, 1)), Ex.Pow(factorExpression, k - 1));
        }
        // factor = x^2 + p x + s
        var p = factor[1];
        var s = factor[0];
        var t = s - p * p / new Rational(4, 1);
        var b = term.Numerator[1];
        var c = term.Numerator[0];
        var shifted = c - b * p / new Rational(2, 1);
        var u = p == Rational.Zero ? Ex.Sym(_x) : Ex.Add(Ex.Sym(_x), Ex.Rat(p / new Rational(2, 1)));
        var positiveDefinite = t > Rational.Zero;
        if (!positiveDefinite) Need(factorExpression, DomainRelation.NonZero, "A real pole of the quadratic factor is excluded from the domain");
        var pieces = new List<ExpressionNode>();
        if (b != Rational.Zero)
        {
            var half = b / new Rational(2, 1);
            if (k == 1)
            {
                pieces.Add(Ex.Mul(Ex.Rat(half), positiveDefinite ? Ex.Fn("ln", factorExpression) : LnAbs(factorExpression)));
                Step("logarithmic-term", "The part of the numerator proportional to the derivative of the quadratic integrates to a logarithm.", null, null);
            }
            else pieces.Add(Ex.Div(Ex.Rat(half / new Rational(1 - k, 1)), Ex.Pow(factorExpression, k - 1)));
        }
        if (shifted != Rational.Zero)
        {
            pieces.Add(Ex.Mul(Ex.Rat(shifted), QuadraticReciprocalPower(u, t, factorExpression, k)));
            Step(positiveDefinite ? "arctangent-term" : "partial-fraction-log-term",
                positiveDefinite ? "A term 1/((x+p/2)^2+t) with t above zero integrates to an arctangent." : "A term 1/((x+p/2)^2-t) integrates to a logarithm of a ratio.", null, null);
        }
        return pieces.Aggregate((ExpressionNode?)null, (acc, piece) => acc is null ? piece : piece is UnaryExpression { Operator: "-", Operand: var inner } ? Ex.Sub(acc, inner) : Ex.Add(acc, piece));
    }

    /// <summary>The integral of 1/(u^2 + t)^k du, by the reduction formula from the arctangent or logarithm base case.</summary>
    private static ExpressionNode QuadraticReciprocalPower(ExpressionNode u, Rational t, ExpressionNode quadratic, int k)
    {
        ExpressionNode Base()
        {
            if (t > Rational.Zero)
            {
                var root = SquareRoot(t);
                return Ex.Mul(Ex.Div(Ex.Int(1), root), Ex.Fn("atan", Ex.Div(u, root)));
            }
            var r = SquareRoot(-t);
            return Ex.Mul(Ex.Div(Ex.Int(1), Ex.Mul(Ex.Int(2), r)), LnAbs(Ex.Div(Ex.Sub(u, r), Ex.Add(u, r))));
        }
        var current = Base();
        for (var j = 2; j <= k; j++)
        {
            var scale = new Rational(1, 1) / (new Rational(2 * (j - 1), 1) * t);
            var head = Ex.Div(u, Ex.Pow(quadratic, j - 1));
            current = Ex.Mul(Ex.Rat(scale), Ex.Add(head, Ex.Mul(Ex.Int(2 * j - 3), current)));
        }
        return current;
    }

    internal static ExpressionNode SquareRoot(Rational value)
        => PolynomialFactoring.TryRationalSquareRoot(value, out var root) ? Ex.Rat(root) : Ex.Fn("sqrt", Ex.Rat(value));
}
