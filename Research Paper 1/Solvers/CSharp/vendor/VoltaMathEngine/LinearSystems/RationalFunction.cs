using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.LinearSystems;

/// <summary>An element of Q(a): a quotient of polynomials in one parameter, kept with a monic denominator and no common factor.</summary>
internal sealed class RatFunc
{
    private RatFunc(RPoly numerator, RPoly denominator)
    {
        Numerator = numerator;
        Denominator = denominator;
    }

    public RPoly Numerator { get; }
    public RPoly Denominator { get; }
    public bool IsZero => Numerator.IsZero;
    public bool IsPolynomial => Denominator.IsConstant;

    public static RatFunc Zero { get; } = new(RPoly.Zero, RPoly.One);
    public static RatFunc One { get; } = new(RPoly.One, RPoly.One);
    public static RatFunc Parameter { get; } = new(RPoly.X, RPoly.One);
    public static RatFunc Constant(Rational value) => new(RPoly.Const(value), RPoly.One);
    public static RatFunc Of(RPoly polynomial) => new(polynomial, RPoly.One);

    public static RatFunc Of(RPoly numerator, RPoly denominator)
    {
        if (denominator.IsZero) throw new DivideByZeroException("A rational function with denominator 0 was formed.");
        if (numerator.IsZero) return Zero;
        var g = RPoly.Gcd(numerator, denominator);
        if (!g.IsConstant)
        {
            numerator = numerator.DivRem(g).Quotient;
            denominator = denominator.DivRem(g).Quotient;
        }
        var lead = denominator.Lead;
        return new(numerator.Scale(Rational.One / lead), denominator.Scale(Rational.One / lead));
    }

    public RatFunc Add(RatFunc o) => Of(Numerator.Mul(o.Denominator).Add(o.Numerator.Mul(Denominator)), Denominator.Mul(o.Denominator));
    public RatFunc Sub(RatFunc o) => Of(Numerator.Mul(o.Denominator).Sub(o.Numerator.Mul(Denominator)), Denominator.Mul(o.Denominator));
    public RatFunc Mul(RatFunc o) => Of(Numerator.Mul(o.Numerator), Denominator.Mul(o.Denominator));
    public RatFunc Div(RatFunc o) => o.IsZero ? throw new DivideByZeroException("Division by the zero rational function.") : Of(Numerator.Mul(o.Denominator), Denominator.Mul(o.Numerator));
    public RatFunc Neg() => new(Numerator.Neg(), Denominator);

    public bool SameAs(RatFunc o) => Numerator.SameAs(o.Numerator) && Denominator.SameAs(o.Denominator);

    /// <summary>The value at a = t, or null where the denominator vanishes.</summary>
    public Rational? At(Rational t)
    {
        var d = Denominator.Evaluate(t);
        return d == Rational.Zero ? null : Numerator.Evaluate(t) / d;
    }

    public ExpressionNode ToExpression(string parameter)
    {
        var top = Numerator.ToExpression(parameter);
        return Denominator.IsConstant ? top : new BinaryExpression("/", top, Denominator.ToExpression(parameter));
    }

    /// <summary>
    /// Reads an entry as a rational function of the single parameter <paramref name="parameter"/>: numbers, the parameter, + − × ÷ and integer powers.
    /// Another symbol is a second parameter; a function is not a field element.
    /// </summary>
    public static RatFunc Read(ExpressionNode node, string parameter, string where)
    {
        if (Ex.TryRational(node, out var r)) return Constant(r);
        switch (node)
        {
            case SymbolExpression { Name: var name } when name == parameter: return Parameter;
            case SymbolExpression { Name: var name }:
                throw new LinearSystemRefusal(LinearSystemCodes.MultiParameter, $"{where} involves {name} as well as {parameter}; only systems in a single parameter are classified, because with several parameters rank drops can lie on curves and surfaces of parameter values");
            case UnaryExpression { Operator: "-", Operand: var o }: return Read(o, parameter, where).Neg();
            case UnaryExpression { Operator: "+", Operand: var o }: return Read(o, parameter, where);
            case BinaryExpression { Operator: "+", Left: var l, Right: var rr }: return Read(l, parameter, where).Add(Read(rr, parameter, where));
            case BinaryExpression { Operator: "-", Left: var l, Right: var rr }: return Read(l, parameter, where).Sub(Read(rr, parameter, where));
            case BinaryExpression { Operator: "*", Left: var l, Right: var rr }: return Read(l, parameter, where).Mul(Read(rr, parameter, where));
            case BinaryExpression { Operator: "/", Left: var l, Right: var rr }:
                var denominator = Read(rr, parameter, where);
                if (denominator.IsZero) throw new LinearSystemRefusal(LinearSystemCodes.InvalidArgument, $"{where} divides by zero");
                return Read(l, parameter, where).Div(denominator);
            case BinaryExpression { Operator: "^", Left: var b, Right: var e } when Ex.TryRational(e, out var k) && k.Denominator.IsOne && k.Numerator >= -PolynomialRing.MaximumDegree && k.Numerator <= PolynomialRing.MaximumDegree:
                var value = Read(b, parameter, where);
                var power = (int)k.Numerator;
                if (power < 0 && value.IsZero) throw new LinearSystemRefusal(LinearSystemCodes.InvalidArgument, $"{where} divides by zero");
                var result = One;
                for (var i = 0; i < Math.Abs(power); i++) result = result.Mul(value);
                return power < 0 ? One.Div(result) : result;
            default:
                throw new LinearSystemRefusal(LinearSystemCodes.NonFieldCoefficients, $"{where} is not a rational function of {parameter} with rational coefficients");
        }
    }
}
