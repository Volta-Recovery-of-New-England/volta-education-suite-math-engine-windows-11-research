using System.Numerics;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Calculus;

internal sealed partial class IntegrationEngine
{
    private static ExpressionNode? Derivative(ExpressionNode expression, string variable)
    {
        var result = new CalculusDifferentiator().Differentiate(expression, variable, new DerivativeOptions(Simplify: true, MaxNodes: 1200));
        return result.IsExact && result.Expression is not null ? result.Expression : null;
    }

    private static ExpressionNode SumOf(IEnumerable<ExpressionNode> parts)
        => parts.Aggregate((ExpressionNode?)null, static (acc, part) => acc is null ? part : part is UnaryExpression { Operator: "-", Operand: var inner } ? Ex.Sub(acc, inner) : Ex.Add(acc, part)) ?? Ex.Int(0);

    /// <summary>
    /// P(x) e^(ax+c) times a product of sines and cosines of one argument: the antiderivative has the same shape with polynomial coefficients of the
    /// same degree, found by solving the linear system that comes from differentiating it. The solution is unique when the exponent or the
    /// frequency is nonzero, and the final result is still differentiated back at the top level.
    /// </summary>
    private ExpressionNode? ExponentialPolynomial(FactorForm form)
    {
        if (!form.HasUnitConstant) return null;
        var polynomial = RPoly.One;
        ExpressionNode? euler = null;
        var a = Rational.Zero;
        ExpressionNode? w = null;
        var wSlope = Rational.Zero;
        var trig = TrigPoly.Constant(Rational.One);
        var hasTrig = false;
        foreach (var (b, e) in form.Factors)
        {
            if (FactorForm.IsEulerPower(b))
            {
                if (euler is not null) return null;
                var v = ((BinaryExpression)b).Right;
                if (!LinearArgument.TryGet(v, _x, out var linear) || linear.SlopeValue is not { } slope) return null;
                a = e * slope;
                euler = e == Rational.One ? b : Ex.Pow(Ex.E, Ex.Mul(Ex.Rat(e), v));
            }
            else if (b is FunctionExpression { Name: "sin" or "cos", Arguments.Length: 1 } function && e.Denominator.IsOne && e.Numerator >= 1 && e.Numerator <= 12)
            {
                var argument = function.Arguments[0];
                if (w is null)
                {
                    if (!LinearArgument.TryGet(argument, _x, out var linear) || linear.SlopeValue is not { } slope) return null;
                    w = argument;
                    wSlope = slope;
                }
                else if (w.CanonicalForm != argument.CanonicalForm) return null;
                trig = trig.Multiply(TrigPoly.Basis(function.Name == "sin", Rational.One).Power((int)e.Numerator));
                hasTrig = true;
            }
            else if (e.Denominator.IsOne && e.Numerator >= 0 && e.Numerator <= 24 && RPoly.TryParse(b, _x, out var factor))
                polynomial = polynomial.Mul(factor.Pow((int)e.Numerator));
            else return null;
        }
        if (euler is null && !hasTrig) return null;
        if (polynomial.Degree > 24) return null;

        var frequencies = hasTrig ? trig.Cos.Keys.Concat(trig.Sin.Keys).Distinct().OrderBy(static f => f).ToList() : [Rational.Zero];
        var n = polynomial.Degree + 1;
        var parts = new List<ExpressionNode>();
        foreach (var f in frequencies)
        {
            var pc = hasTrig ? trig.Cos.GetValueOrDefault(f, Rational.Zero) : Rational.One;
            var ps = f == Rational.Zero ? Rational.Zero : trig.Sin.GetValueOrDefault(f, Rational.Zero);
            var omega = f * wSlope;
            if (a == Rational.Zero && omega == Rational.Zero) return null;
            var matrix = new Rational[2 * n, 2 * n];
            var rhs = new Rational[2 * n];
            for (var i = 0; i < 2 * n; i++)
            {
                rhs[i] = Rational.Zero;
                for (var j = 0; j < 2 * n; j++) matrix[i, j] = Rational.Zero;
            }
            for (var k = 0; k < n; k++)
            {
                matrix[k, k] = a;
                if (k + 1 < n) matrix[k, k + 1] = new Rational(k + 1, 1);
                matrix[k, n + k] = omega;
                rhs[k] = pc * polynomial[k];
                matrix[n + k, n + k] = a;
                if (k + 1 < n) matrix[n + k, n + k + 1] = new Rational(k + 1, 1);
                matrix[n + k, k] = -omega;
                rhs[n + k] = ps * polynomial[k];
            }
            if (!RationalLinearSystem.TrySolve(matrix, rhs, out var solution)) return null;
            var q1 = new RPoly(solution.Take(n));
            var q2 = new RPoly(solution.Skip(n).Take(n));
            if (!q1.IsZero)
                parts.Add(f == Rational.Zero || w is null ? q1.ToExpression(_x) : Ex.Mul(q1.ToExpression(_x), Ex.Fn("cos", TrigPoly.Angle(f, w))));
            if (!q2.IsZero && f != Rational.Zero && w is not null)
                parts.Add(Ex.Mul(q2.ToExpression(_x), Ex.Fn("sin", TrigPoly.Angle(f, w))));
        }
        if (parts.Count == 0) return null;
        var sum = SumOf(parts);
        Step("exponential-polynomial", "The antiderivative of a polynomial times an exponential and sines or cosines has the same form with polynomial coefficients of the same degree; the coefficients come from matching the derivative to the integrand.", form.ToExpression(), null);
        return euler is null ? sum : Ex.Mul(euler, parts.Count == 1 ? parts[0] : sum);
    }

    /// <summary>Writes a power of sinh or cosh of a linear argument as a sum of exponentials, so the exponential rules can integrate it.</summary>
    private ExpressionNode? HyperbolicRewrite(FactorForm form)
    {
        var index = -1;
        for (var i = 0; i < form.Factors.Count; i++)
            if (form.Factors[i].Base is FunctionExpression { Name: "sinh" or "cosh", Arguments.Length: 1 } f && form.Factors[i].Exponent.Denominator.IsOne
                && form.Factors[i].Exponent.Numerator >= 1 && form.Factors[i].Exponent.Numerator <= 8 && LinearArgument.TryGet(f.Arguments[0], _x, out _)) { index = i; break; }
        if (index < 0) return null;
        var (b, e) = form.Factors[index];
        var function = (FunctionExpression)b;
        var n = (int)e.Numerator;
        var u = function.Arguments[0];
        var key = b.CanonicalForm;
        var rest = form.Without(f => f.Base.CanonicalForm == key).ToExpression();
        var terms = new List<ExpressionNode>();
        for (var k = 0; k <= n; k++)
        {
            var binomial = new Rational(Factorial(n) / (Factorial(k) * Factorial(n - k)), BigInteger.One);
            var sign = function.Name == "sinh" && k % 2 == 1 ? -Rational.One : Rational.One;
            var coefficient = binomial * sign / Ex.IntegerPower(new Rational(2, 1), n);
            var multiple = n - 2 * k;
            ExpressionNode exponential = multiple == 0 ? Ex.Int(1) : Ex.Pow(Ex.E, multiple == 1 ? u : Ex.Mul(Ex.Int(multiple), u));
            var term = Ex.Mul(Ex.Rat(coefficient), exponential);
            terms.Add(Ex.IsOne(rest) ? term : Ex.Mul(rest, term));
        }
        var inner = SolveNested(SumOf(terms));
        if (inner is null) return null;
        Step("hyperbolic-exponential-rewrite", "A power of sinh or cosh is written as a sum of exponentials, then integrated term by term.", form.ToExpression(), null);
        return inner;
    }

    private static BigInteger Factorial(int n)
    {
        var result = BigInteger.One;
        for (var i = 2; i <= n; i++) result *= i;
        return result;
    }

    private static readonly HashSet<string> InverseFunctions = ["asin", "acos", "atan", "asinh", "acosh", "atanh"];

    /// <summary>A polynomial times one logarithm or inverse function: integrate by parts with the transcendental factor as u.</summary>
    private ExpressionNode? LogarithmOrInverseByParts(FactorForm form)
    {
        if (!form.HasUnitConstant) return null;
        var polynomial = RPoly.One;
        FunctionExpression? special = null;
        var power = Rational.One;
        foreach (var (b, e) in form.Factors)
        {
            if (b is FunctionExpression { Arguments.Length: 1 } function && (function.Name == "ln" || InverseFunctions.Contains(function.Name)))
            {
                if (special is not null) return null;
                special = function;
                power = e;
            }
            else if (e.Denominator.IsOne && e.Numerator >= 0 && e.Numerator <= 24 && RPoly.TryParse(b, _x, out var factor))
                polynomial = polynomial.Mul(factor.Pow((int)e.Numerator));
            else return null;
        }
        if (special is null || !power.Denominator.IsOne || power < Rational.One) return null;
        var n = (int)power.Numerator;
        var argument = special.Arguments[0];
        if (special.Name == "ln" && LinearArgument.TryGet(argument, _x, out var linear) && linear.SlopeValue is { } slope && linear.OffsetValue is { } offset)
        {
            if (n > 12 || polynomial.Degree > 12) return null;
            Need(argument, DomainRelation.Positive, "The real logarithm needs a positive argument");
            Step("logarithm-power-by-parts", "Integration by parts with u = ln(" + argument.CanonicalForm + ")^n, applied n times; each step lowers the power of the logarithm.", form.ToExpression(), null);
            return LogPowerIntegral(polynomial, argument, slope, offset, n);
        }
        if (n != 1 || polynomial.Degree > 12) return null;
        var w = polynomial.Antiderivative();
        var wExpression = w.ToExpression(_x);
        var d = Derivative(special, _x);
        if (d is null) return null;
        var inner = SolveNested(Ex.Mul(wExpression, d));
        if (inner is null) return null;
        switch (special.Name)
        {
            case "ln": Need(argument, DomainRelation.Positive, "The real logarithm needs a positive argument"); break;
            case "asin" or "acos" or "atanh": Need(Ex.Sub(Ex.Int(1), Ex.Pow(argument, 2)), DomainRelation.Positive, "The inverse function is real for |u| < 1"); break;
            case "acosh": Need(Ex.Sub(argument, Ex.Int(1)), DomainRelation.Positive, "The inverse function is real for u > 1"); break;
        }
        Step("by-parts-logarithm-inverse", "Integration by parts with u = " + special.Name + "(" + argument.CanonicalForm + ") and dv = the polynomial: the derivative of u is algebraic, so the new integral is simpler.", form.ToExpression(), null);
        return Ex.Sub(Ex.Mul(wExpression, special), inner);
    }

    /// <summary>The integral of P(x) ln(ax+c)^n: with W the antiderivative of P and W0 its value at the zero of the argument, the result is (W - W0) ln^n - n a times the integral of ((W - W0)/(ax+c)) ln^(n-1).</summary>
    private ExpressionNode LogPowerIntegral(RPoly p, ExpressionNode argument, Rational slope, Rational offset, int n)
    {
        if (n == 0) return p.IsZero ? Ex.Int(0) : p.Antiderivative().ToExpression(_x);
        var w = p.Antiderivative();
        var w0 = w.Evaluate(-offset / slope);
        var shifted = w.Sub(RPoly.Const(w0));
        var quotient = shifted.DivRem(new RPoly([offset, slope])).Quotient;
        var logPower = n == 1 ? Ex.Fn("ln", argument) : Ex.Pow(Ex.Fn("ln", argument), n);
        var head = shifted.IsZero ? null : Ex.Mul(shifted.ToExpression(_x), logPower);
        var tailPoly = quotient.Scale(new Rational(n, 1) * slope);
        if (tailPoly.IsZero) return head ?? Ex.Int(0);
        var tail = LogPowerIntegral(tailPoly, argument, slope, offset, n - 1);
        return head is null ? Ex.Neg(tail) : Ex.Sub(head, tail);
    }
}
