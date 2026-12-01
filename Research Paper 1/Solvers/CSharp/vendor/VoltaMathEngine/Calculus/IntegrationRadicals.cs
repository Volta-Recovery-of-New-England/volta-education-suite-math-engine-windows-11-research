using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Calculus;

internal sealed partial class IntegrationEngine
{
    /// <summary>
    /// Integrands of the form P(x) / sqrt(Q(x)) and P(x) * sqrt(Q(x)) with Q a quadratic: completing the square gives an inverse-sine or logarithm
    /// base case, and a reduction formula handles each power of x in P.
    /// </summary>
    private ExpressionNode? QuadraticRadical(FactorForm form)
    {
        if (!form.HasUnitConstant) return null;
        RPoly? q = null;
        Rational exponent = Rational.Zero;
        var polynomial = RPoly.One;
        foreach (var (b, e) in form.Factors)
        {
            if (q is null && !e.Denominator.IsOne && e.Denominator == 2 && RPoly.TryParse(b, _x, out var candidate) && candidate.Degree == 2)
            {
                q = candidate; exponent = e; continue;
            }
            if (!e.Denominator.IsOne || e < Rational.Zero || !RPoly.TryParse(b, _x, out var factor)) return null;
            polynomial = polynomial.Mul(factor.Pow((int)e.Numerator));
            if (polynomial.Degree > 12) return null;
        }
        if (q is null || exponent < new Rational(-1, 2)) return null;
        // exponent is -1/2 or n + 1/2 for n >= 0; fold the whole part of the exponent into the numerator over sqrt(Q).
        var numerator = polynomial;
        if (exponent > Rational.Zero) numerator = numerator.Mul(q.Pow((int)((exponent + new Rational(1, 2)).Numerator)));
        else if (exponent != new Rational(-1, 2)) return null;
        if (numerator.Degree > 12) return null;

        var alpha = q[2];
        var beta = q[1];
        var gamma0 = q[0];
        var vertexValue = gamma0 - beta * beta / (new Rational(4, 1) * alpha);
        if (vertexValue == Rational.Zero) return null;
        if (alpha < Rational.Zero && vertexValue < Rational.Zero) return null;
        var qExpression = q.ToExpression(_x);
        var root = Ex.Fn("sqrt", qExpression);
        var v = beta == Rational.Zero ? Ex.Sym(_x) : Ex.Add(Ex.Sym(_x), Ex.Rat(beta / (new Rational(2, 1) * alpha)));

        ExpressionNode j0;
        if (alpha > Rational.Zero)
        {
            var sa = SquareRoot(alpha);
            j0 = Ex.Mul(Ex.Div(Ex.Int(1), sa), LnAbs(Ex.Add(Ex.Mul(sa, v), root)));
        }
        else
        {
            var sa = SquareRoot(-alpha);
            var k = SquareRoot(-alpha / vertexValue);
            j0 = Ex.Mul(Ex.Div(Ex.Int(1), sa), Ex.Fn("asin", Ex.Mul(k, v)));
        }
        Need(qExpression, DomainRelation.Positive, "The square root of the quadratic is real and nonzero only where the quadratic is positive");

        var j = new List<ExpressionNode> { j0 };
        for (var n = 1; n <= numerator.Degree; n++)
        {
            ExpressionNode next;
            if (n == 1)
                next = Ex.Div(Ex.Sub(root, Ex.Mul(Ex.Rat(beta / new Rational(2, 1)), j[0])), Ex.Rat(alpha));
            else
            {
                var nn = new Rational(n, 1);
                var head = Ex.Div(Ex.Mul(Ex.Pow(Ex.Sym(_x), n - 1), root), Ex.Rat(nn * alpha));
                var middle = Ex.Mul(Ex.Rat(beta * (new Rational(2 * n - 1, 1)) / (new Rational(2, 1) * nn * alpha)), j[n - 1]);
                var tail = Ex.Mul(Ex.Rat(gamma0 * new Rational(n - 1, 1) / (nn * alpha)), j[n - 2]);
                next = Ex.Sub(Ex.Sub(head, middle), tail);
            }
            j.Add(next);
        }
        ExpressionNode? sum = null;
        for (var n = 0; n <= numerator.Degree; n++)
        {
            if (numerator[n] == Rational.Zero) continue;
            var term = Ex.Mul(Ex.Rat(numerator[n]), j[n]);
            sum = sum is null ? term : Ex.Add(sum, term);
        }
        if (sum is null) return null;
        Step("quadratic-radical", alpha > Rational.Zero
            ? "Completing the square under the root gives a logarithmic base case; a reduction formula handles higher powers of x."
            : "Completing the square under the root gives an inverse-sine base case; a reduction formula handles higher powers of x.", form.ToExpression(), null);
        return sum;
    }
}
