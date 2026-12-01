using System.Collections.Immutable;
using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.SpecialFunctions;

/// <summary>
/// Calculator-facing special function operation. Real-argument functions return a decimal at double precision; the orthogonal polynomials
/// return an exact rational when the argument is rational. An argument outside a function's domain is refused with the reason.
/// </summary>
public static class SpecialFunctionOperations
{
    public const string Evaluate = "special-function";

    public static readonly ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =
    [
        (Evaluate, "Gamma, log-gamma, beta, error function, digamma, incomplete gamma, Bessel J and orthogonal polynomials at a given argument", (e, _) => EvaluateCall(e)),
        .. Continuation.ContinuationOperations.All,
        .. Hypergeometric.HypergeometricOperations.All,
        .. Transforms.MellinHankel.MellinHankelOperations.All
    ];

    /// <summary>The call names this operation answers.</summary>
    public static IReadOnlyCollection<string> CallNames => Names;

    private static readonly HashSet<string> Names = new(StringComparer.Ordinal)
    {
        "spgamma", "splgamma", "spbeta", "sperf", "sperfc", "spdigamma", "spgammap", "spgammaq", "spbesselj",
        "spbessely", "spbesseli", "spbesselk", "sppolygamma", "spbetainc", "sperfinv", "sperfcinv",
        "legendre", "chebyshevt", "chebyshevu", "hermite", "laguerre"
    };

    public static bool IsSpecialCall(string name) => Names.Contains(name);

    private static bool TryNumber(ExpressionNode node, out double value)
    {
        value = double.NaN;
        if (!DoubleFunction.TryCompile(node, "\u0001", out var f, out _)) return false;
        try { value = f(0); } catch (Exception) { return false; }
        return double.IsFinite(value);
    }

    private static bool TryDegree(ExpressionNode node, out int n)
    {
        n = 0;
        if (!Ex.TryRational(node, out var r) || r.Denominator != 1 || r.Numerator < 0 || r.Numerator > 2000) return false;
        n = (int)r.Numerator;
        return true;
    }

    private static SymbolicResult EvaluateCall(ExpressionNode expression)
    {
        if (expression is not FunctionExpression call || !Names.Contains(call.Name))
            return ContainsSpecialCall(expression) ? Arithmetic(expression) : SymbolicResult.Failed("The special-function operation expects a call such as spgamma(x) or legendre(n, x).", Evaluate);
        var args = call.Arguments;
        switch (call.Name)
        {
            case "legendre" or "chebyshevt" or "chebyshevu" or "hermite" or "laguerre":
                return Polynomial(call);
            case "spbesselj":
                if (args.Length == 2 && Ex.TryRational(args[0], out var halfOrder) && halfOrder.Denominator == 2)
                {
                    if (!TryNumber(args[1], out _) && BesselClosedForm(halfOrder, args[1]) is { } closed)
                        return SymbolicResult.Evaluated(closed, Evaluate) with { Rules = ["besselj-half-integer-closed-form"] };
                    var nu = (double)halfOrder.Numerator / 2;
                    if (!TryNumber(args[1], out var hx) || hx <= 0 || Math.Abs(nu) > RealSpecialFunctions.MaxHalfIntegerOrder)
                        return SymbolicResult.Failed($"spbesselj with a half-integer order is supported for |order| <= {RealSpecialFunctions.MaxHalfIntegerOrder} and a finite argument above 0.", Evaluate);
                    return Real(RealSpecialFunctions.BesselJHalfInteger(nu, hx), "besselj-half-integer-series-recurrence");
                }
                if (args.Length == 2 && TryNumber(args[0], out var realNu) && TryNumber(args[1], out var realX) && !(Ex.TryRational(args[0], out var integral) && integral.Denominator == 1))
                    return Real(RealSpecialFunctions.BesselJReal(realNu, realX), "besselj-series-or-schlaefli-integral", "x > 0 and |order| <= 100");
                if (args.Length != 2 || !Ex.TryRational(args[0], out var order) || order.Denominator != 1 || BigInteger.Abs(order.Numerator) > 1000 || !TryNumber(args[1], out var bx))
                    return SymbolicResult.Failed("spbesselj expects an integer or half-integer order and a finite number.", Evaluate);
                return Real(RealSpecialFunctions.BesselJ((int)order.Numerator, bx), "besselj-integral-trapezoid");
            case "spbessely" or "spbesseli" or "spbesselk" or "sppolygamma":
                if (args.Length != 2 || !TryNumber(args[0], out var first) || !TryNumber(args[1], out var second))
                    return SymbolicResult.Failed($"{call.Name} expects two finite numbers.", Evaluate);
                if (call.Name == "sppolygamma")
                    return first != Math.Floor(first) || first < 1 || first > RealSpecialFunctions.MaxPolygammaOrder
                        ? SymbolicResult.Failed($"sppolygamma supports integer orders from 1 to {RealSpecialFunctions.MaxPolygammaOrder}; use spdigamma for order 0.", Evaluate)
                        : Real(RealSpecialFunctions.Polygamma((int)first, second), "polygamma-recurrence-asymptotic", "x is not zero or a negative integer, and |x| <= 10000");
                if (call.Name == "spbesselk")
                    return Real(RealSpecialFunctions.BesselK(first, second), "besselk-integral-gauss-legendre", "0 < x <= 700 and |order| <= 200");
                if (first != Math.Floor(first))
                    return call.Name == "spbessely"
                        ? Real(RealSpecialFunctions.BesselYReal(first, second), "bessely-schlaefli-integral", "0 < x <= 5000 and |order| <= 100")
                        : Real(RealSpecialFunctions.BesselIReal(first, second), "besseli-series-or-schlaefli-integral", "0 < x <= 700 and |order| <= 100");
                if (Math.Abs(first) > 200)
                    return SymbolicResult.Failed($"{call.Name} supports orders with |order| <= 200.", Evaluate);
                return call.Name == "spbessely"
                    ? Real(RealSpecialFunctions.BesselY((int)first, second), "bessely-integral-gauss-legendre", "0 < x <= 5000")
                    : Real(RealSpecialFunctions.BesselI((int)first, second), "besseli-integral-trapezoid", "|x| <= 700");
            case "spbetainc":
                if (args.Length != 3 || !TryNumber(args[0], out var ba) || !TryNumber(args[1], out var bb) || !TryNumber(args[2], out var bt))
                    return SymbolicResult.Failed("spbetainc expects the shape parameters a and b and a point x in [0, 1].", Evaluate);
                return Real(RealSpecialFunctions.RegularizedBeta(ba, bb, bt), "regularized-beta-continued-fraction", "a > 0, b > 0 and 0 <= x <= 1");
            case "spgammap" or "spgammaq" or "spbeta":
                if (args.Length != 2 || !TryNumber(args[0], out var a) || !TryNumber(args[1], out var b))
                    return SymbolicResult.Failed($"{call.Name} expects two finite numbers.", Evaluate);
                return call.Name switch
                {
                    "spgammap" => Real(RealSpecialFunctions.RegularizedGammaP(a, b), "regularized-gamma-p", "a > 0 and x >= 0"),
                    "spgammaq" => Real(RealSpecialFunctions.RegularizedGammaQ(a, b), "regularized-gamma-q", "a > 0 and x >= 0"),
                    _ => Real(RealSpecialFunctions.Beta(a, b), "beta", "a > 0 and b > 0")
                };
            default:
                if (args.Length != 1 || !TryNumber(args[0], out var x))
                    return SymbolicResult.Failed($"{call.Name} expects one finite number.", Evaluate);
                if (call.Name == "spgamma" && Ex.TryRational(args[0], out var gammaArgument) && ExactGamma(gammaArgument) is { } exactGamma)
                    return SymbolicResult.Evaluated(exactGamma, Evaluate) with { Rules = ["gamma-exact-integer-or-half-integer"] };
                return call.Name switch
                {
                    "spgamma" => Real(RealSpecialFunctions.Gamma(x), "gamma", "x is not zero or a negative integer"),
                    "splgamma" => Real(RealSpecialFunctions.LogGamma(x), "log-gamma", "x is not zero or a negative integer"),
                    "sperf" => Real(RealSpecialFunctions.Erf(x), "erf"),
                    "sperfc" => Real(RealSpecialFunctions.Erfc(x), "erfc"),
                    "sperfinv" => Real(RealSpecialFunctions.ErfInv(x), "erf-inverse-halley", "-1 < y < 1 (the endpoints are infinite)"),
                    "sperfcinv" => Real(RealSpecialFunctions.ErfcInv(x), "erfc-inverse-halley", "0 < y < 2 (the endpoints are infinite)"),
                    _ => Real(RealSpecialFunctions.Digamma(x), "digamma", "x is not zero or a negative integer")
                };
        }
    }

    private static ExpressionNode SqrtPi => new FunctionExpression("sqrt", [new NamedConstantExpression("pi", Math.PI.ToString("R", System.Globalization.CultureInfo.InvariantCulture))]);

    /// <summary>Gamma at a positive integer is a factorial; at a half-integer it is a rational multiple of the square root of pi. Other arguments are left to the decimal value.</summary>
    private static ExpressionNode? ExactGamma(Rational x)
    {
        if (x.Denominator == 1)
        {
            if (x.Numerator <= 0 || x.Numerator > 170) return null;
            BigInteger factorial = 1;
            for (var i = 2; i < (int)x.Numerator; i++) factorial *= i;
            return Ex.Rat(new Rational(factorial, 1));
        }
        if (x.Denominator != 2 || BigInteger.Abs(x.Numerator) > 341) return null;
        var twice = (int)x.Numerator;                    // x = twice / 2
        BigInteger Factorial(BigInteger k) { BigInteger r = 1; for (var i = 2; i <= k; i++) r *= i; return r; }
        Rational coefficient;
        if (twice > 0)
        {
            var n = (twice - 1) / 2;                     // x = n + 1/2
            coefficient = new Rational(Factorial(2 * n), BigInteger.Pow(4, n) * Factorial(n));
        }
        else
        {
            var m = (1 - twice) / 2;                     // x = 1/2 - m
            coefficient = new Rational((m % 2 == 0 ? 1 : -1) * BigInteger.Pow(4, m) * Factorial(m), Factorial(2 * m));
        }
        return coefficient == Rational.One ? SqrtPi : new BinaryExpression("*", Ex.Rat(coefficient), SqrtPi);
    }

    /// <summary>J of order 1/2, -1/2, 3/2 or -3/2 at a symbolic argument, in elementary functions.</summary>
    private static ExpressionNode? BesselClosedForm(Rational order, ExpressionNode x)
    {
        if (order.Denominator != 2 || BigInteger.Abs(order.Numerator) is var magnitude && magnitude != 1 && magnitude != 3) return null;
        ExpressionNode Sin() => new FunctionExpression("sin", [x]);
        ExpressionNode Cos() => new FunctionExpression("cos", [x]);
        var factor = new FunctionExpression("sqrt", [new BinaryExpression("/", Ex.Int(2), new BinaryExpression("*", new NamedConstantExpression("pi", Math.PI.ToString("R", System.Globalization.CultureInfo.InvariantCulture)), x))]);
        ExpressionNode inner = (int)order.Numerator switch
        {
            1 => Sin(),
            -1 => Cos(),
            3 => new BinaryExpression("-", new BinaryExpression("/", Sin(), x), Cos()),
            _ => new UnaryExpression("-", new BinaryExpression("+", new BinaryExpression("/", Cos(), x), Sin()))
        };
        return new BinaryExpression("*", factor, inner);
    }

    private static bool ContainsSpecialCall(ExpressionNode node) => node switch
    {
        FunctionExpression f => Names.Contains(f.Name) || f.Arguments.Any(ContainsSpecialCall),
        BinaryExpression b => ContainsSpecialCall(b.Left) || ContainsSpecialCall(b.Right),
        UnaryExpression u => ContainsSpecialCall(u.Operand),
        _ => false
    };

    /// <summary>Replaces every special-function call by its value, each under that call's own domain rules, then evaluates the arithmetic around them at double precision.</summary>
    private static SymbolicResult Arithmetic(ExpressionNode expression)
    {
        string? failure = null;
        ExpressionNode Fold(ExpressionNode node)
        {
            if (failure is not null) return node;
            switch (node)
            {
                case FunctionExpression f when Names.Contains(f.Name):
                    {
                        var value = EvaluateCall(f);
                        if (!value.IsSuccess || value.Expression is null) { failure = f.Name + ": " + value.Diagnostic; return node; }
                        return value.Expression;
                    }
                case FunctionExpression f: return new FunctionExpression(f.Name, f.Arguments.Select(Fold).ToArray());
                case BinaryExpression b: return new BinaryExpression(b.Operator, Fold(b.Left), Fold(b.Right));
                case UnaryExpression u: return new UnaryExpression(u.Operator, Fold(u.Operand));
                default: return node;
            }
        }
        var folded = Fold(expression);
        if (failure is not null) return SymbolicResult.Failed(failure, Evaluate);
        if (!TryNumber(folded, out var total))
            return SymbolicResult.Failed("The expression combines special-function values with something that is not a finite number (a free variable, a division by zero or an undefined operation).", Evaluate);
        return Real(total, "special-function-arithmetic");
    }

    private static SymbolicResult Real(double value, string rule, string? domain = null)
    {
        if (double.IsNaN(value)) return SymbolicResult.Failed(domain is null ? "The argument is outside the supported range." : "The argument is outside the domain: " + domain + ".", Evaluate);
        if (double.IsInfinity(value)) return SymbolicResult.Failed("The value is too large to represent in double precision.", Evaluate);
        return SymbolicResult.Evaluated(NumericalOperations.Number(value), Evaluate) with { Rules = [rule] };
    }

    private static SymbolicResult Polynomial(FunctionExpression call)
    {
        if (call.Arguments.Length != 2 || !TryDegree(call.Arguments[0], out var n))
            return SymbolicResult.Failed($"{call.Name} expects a degree from 0 to 2000 and an argument.", Evaluate);
        var x = call.Arguments[1];
        if (Ex.TryRational(x, out var q))
        {
            var exact = call.Name switch
            {
                "legendre" => OrthogonalPolynomials.Legendre(n, q),
                "chebyshevt" => OrthogonalPolynomials.ChebyshevT(n, q),
                "chebyshevu" => OrthogonalPolynomials.ChebyshevU(n, q),
                "hermite" => OrthogonalPolynomials.Hermite(n, q, SpecialFunctionSettings.Active.Hermite),
                _ => OrthogonalPolynomials.Laguerre(n, q)
            };
            return SymbolicResult.Evaluated(Ex.Rat(exact), Evaluate) with { Rules = ConventionRules(call.Name) };
        }
        if (!TryNumber(x, out var xv))
        {
            if (n <= 60 && SymbolicPolynomial(call.Name, n) is { } symbolic)
            {
                var dummy = "orthogonal_argument";
                var expression = x is SymbolExpression named ? symbolic.ToExpression(named.Name) : Ex.Substitute(symbolic.ToExpression(dummy), dummy, x);
                return SymbolicResult.Evaluated(expression, Evaluate) with { Rules = ConventionRules(call.Name) };
            }
            return SymbolicResult.Failed("The argument must be a finite number, or a symbolic expression with a degree of at most 60.", Evaluate);
        }
        // A decimal argument is converted to its exact binary rational so the recurrence stays exact and only the final conversion rounds.
        var asRational = ToRational(xv);
        var value = call.Name switch
        {
            "legendre" => OrthogonalPolynomials.Legendre(n, asRational),
            "chebyshevt" => OrthogonalPolynomials.ChebyshevT(n, asRational),
            "chebyshevu" => OrthogonalPolynomials.ChebyshevU(n, asRational),
            "hermite" => OrthogonalPolynomials.Hermite(n, asRational, SpecialFunctionSettings.Active.Hermite),
            _ => OrthogonalPolynomials.Laguerre(n, asRational)
        };
        return Real(value.ToDouble() is var d && double.IsFinite(d) ? d : double.NaN, "three-term-recurrence-exact") with { Rules = ConventionRules(call.Name) };
    }

    /// <summary>
    /// The polynomial of the family in a free variable, from the same recurrences run on exact rational coefficients. Hermite polynomials follow
    /// the given convention, or the active one when none is given.
    /// </summary>
    internal static RPoly? SymbolicPolynomial(string family, int n, HermiteConvention? hermite = null)
    {
        var x = RPoly.X;
        var two = new Rational(2, 1);
        RPoly p0 = RPoly.One;
        RPoly p1;
        Func<int, RPoly, RPoly, RPoly> step;
        switch (family)
        {
            case "legendre": p1 = x; step = (k, a, b) => x.Mul(b).Scale(new Rational(2 * k + 1, k + 1)).Sub(a.Scale(new Rational(k, k + 1))); break;
            case "chebyshevt": p1 = x; step = (_, a, b) => x.Mul(b).Scale(two).Sub(a); break;
            case "chebyshevu": p1 = x.Scale(two); step = (_, a, b) => x.Mul(b).Scale(two).Sub(a); break;
            case "hermite" when (hermite ?? SpecialFunctionSettings.Active.Hermite) == HermiteConvention.Physicists: p1 = x.Scale(two); step = (k, a, b) => x.Mul(b).Scale(two).Sub(a.Scale(new Rational(2 * k, 1))); break;
            case "hermite": p1 = x; step = (k, a, b) => x.Mul(b).Sub(a.Scale(new Rational(k, 1))); break;
            case "laguerre": p1 = RPoly.One.Sub(x); step = (k, a, b) => RPoly.Const(new Rational(2 * k + 1, k + 1)).Sub(x.Scale(new Rational(1, k + 1))).Mul(b).Sub(a.Scale(new Rational(k, k + 1))); break;
            default: return null;
        }
        if (n == 0) return p0;
        var (previous, current) = (p0, p1);
        for (var k = 1; k < n; k++) (previous, current) = (current, step(k, previous, current));
        return current;
    }

    /// <summary>The recurrence rule, plus the active normalization convention where the polynomial family has more than one.</summary>
    private static ImmutableArray<string> ConventionRules(string family) =>
        family == "hermite" ? ["three-term-recurrence-exact", "hermite-convention-" + SpecialFunctionSettings.Active.Hermite.ToString().ToLowerInvariant()] : ["three-term-recurrence-exact"];

    private static Rational ToRational(double value)
    {
        var bits = BitConverter.DoubleToInt64Bits(value);
        var sign = bits < 0 ? -1 : 1;
        var exponent = (int)((bits >> 52) & 0x7FF);
        var mantissa = bits & 0xFFFFFFFFFFFFFL;
        if (exponent == 0) exponent++; else mantissa |= 1L << 52;
        exponent -= 1075;
        var numerator = new BigInteger(mantissa) * sign;
        return exponent >= 0 ? new Rational(numerator * BigInteger.Pow(2, exponent), 1) : new Rational(numerator, BigInteger.Pow(2, -exponent));
    }
}
