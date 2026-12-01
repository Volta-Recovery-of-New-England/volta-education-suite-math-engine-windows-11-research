using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Transforms.Distributions;

/// <summary>
/// Reads a distribution from an expression and writes it back. The forms are smooth functions (polynomials, exp, cos, sin, cosh, sinh, i, pi), delta(u) and
/// delta(u, m) for the m-th derivative, hside(u), sign(u), pv(u) for the principal value of 1/u, pf(u, k) for the finite part of 1/u^k, abs(u)^λ,
/// sokhotski(u, s) for 1/(u + s i0), sums, differences, products with a smooth factor, and sign(u)·abs(u)^μ. A linear argument u = s x + c is allowed
/// everywhere; delta also takes a nonlinear polynomial with real rational coefficients. The output reads back to the same distribution.
/// </summary>
internal static class DistributionSyntax
{
    private static DistributionRefusal Form(string detail) => new(DistributionCodes.InputForm, detail);

    /// <summary>The single free variable of the expression: x when there is none, otherwise the one symbol that is not i, e or pi.</summary>
    internal static string VariableOf(ExpressionNode node)
    {
        var names = node.TraversePreOrder().OfType<SymbolExpression>().Select(s => s.Name).Where(n => n is not ("i" or "e" or "pi")).Distinct().ToList();
        if (names.Count == 0) return "x";
        if (names.Count == 1) return names[0];
        throw Form($"A distribution may depend on one variable; this one mentions {string.Join(", ", names)}.");
    }

    internal static Distribution Read(ExpressionNode node, string x)
    {
        if (Ex.TryRational(node, out var number)) return Distribution.Smooth(ComplexPolynomial.Const(ComplexRational.Real(number)), ComplexRational.Zero);
        switch (node)
        {
            case SymbolExpression { Name: "i" }: return Constant(Distribution.ImaginaryUnit);
            case NamedConstantExpression { Name: "pi" } or SymbolExpression { Name: "pi" }:
                return Constant(Distribution.Real(1)).ScaleBy(Distribution.Real(1), 1);
            case SymbolExpression s when s.Name == x: return Distribution.Smooth(ComplexPolynomial.X, ComplexRational.Zero);
            case UnaryExpression { Operator: "-" } u: return Read(u.Operand, x).Negate();
            case UnaryExpression { Operator: "+" } u: return Read(u.Operand, x);
            case BinaryExpression { Operator: "+" } b: return Read(b.Left, x).Add(Read(b.Right, x));
            case BinaryExpression { Operator: "-" } b: return Read(b.Left, x).Subtract(Read(b.Right, x));
            case BinaryExpression { Operator: "*" } b:
                return TryAbsSign(b.Left, b.Right, x) ?? TryAbsSign(b.Right, b.Left, x) ?? Read(b.Left, x).Multiply(Read(b.Right, x));
            case BinaryExpression { Operator: "/" } b:
            {
                var denominator = Read(b.Right, x);
                if (!IsConstant(denominator))
                    throw new DistributionRefusal(DistributionCodes.NotLocallyIntegrable,
                        "A quotient by a function of the variable is not a distribution: 1/u is not locally integrable at a zero of u. Use pv(u), pf(u, k) or sokhotski(u, 1) to choose one.");
                return Read(b.Left, x).Multiply(Invert(denominator));
            }
            case BinaryExpression { Operator: "^", Left: NamedConstantExpression { Name: "e" } } p: return ExpOf(Read(p.Right, x));
            case BinaryExpression { Operator: "^", Left: SymbolExpression { Name: "e" } } p when x != "e": return ExpOf(Read(p.Right, x));
            case BinaryExpression { Operator: "^", Left: FunctionExpression { Name: "abs", Arguments.Length: 1 } a } p when Ex.TryRational(p.Right, out var lambda):
                return Compose(a.Arguments[0], x, Distribution.FromKernel(Kernel.Abs(lambda, Rational.Zero)));
            case BinaryExpression { Operator: "^" } p when Ex.TryRational(p.Right, out var e) && e.Denominator.IsOne && System.Numerics.BigInteger.Abs(e.Numerator) <= 64:
            {
                var baseValue = Read(p.Left, x);
                var n = (int)e.Numerator;
                if (n < 0) baseValue = Invert(baseValue);
                var r = Distribution.Smooth(ComplexPolynomial.One, ComplexRational.Zero);
                for (var k = 0; k < Math.Abs(n); k++) r = r.Multiply(baseValue);
                return r;
            }
            case FunctionExpression { Name: "exp", Arguments.Length: 1 } f: return ExpOf(Read(f.Arguments[0], x));
            case FunctionExpression { Name: "cos" or "sin" or "cosh" or "sinh" } f when f.Arguments.Length == 1:
            {
                var u = Read(f.Arguments[0], x);
                var hyperbolic = f.Name.EndsWith('h');
                var unit = hyperbolic ? Distribution.Real(1) : Distribution.ImaginaryUnit;
                var plus = ExpOf(u.ScaleBy(unit));
                var minus = ExpOf(u.ScaleBy(ComplexRational.Zero - unit));
                var half = ComplexRational.Real(new Rational(1, 2));
                if (f.Name.StartsWith("cos")) return plus.Add(minus).ScaleBy(half);
                // sin = (e^{iu} − e^{−iu})/(2i) = −(i/2)(…); sinh = (e^u − e^{−u})/2.
                var factor = hyperbolic ? half : ComplexRational.Zero - Distribution.ImaginaryUnit * half;
                return plus.Subtract(minus).ScaleBy(factor);
            }
            case FunctionExpression { Name: "delta", Arguments.Length: 1 or 2 } f:
            {
                var order = 0;
                if (f.Arguments.Length == 2)
                {
                    if (!Ex.TryRational(f.Arguments[1], out var m) || !m.Denominator.IsOne || m.Numerator < 0 || m.Numerator > 200)
                        throw Form("The derivative order of delta(u, m) must be an integer from 0 to 200.");
                    order = (int)m.Numerator;
                }
                var argument = Read(f.Arguments[0], x);
                if (TryRealPolynomial(argument, out var polynomial) && polynomial.Degree >= 2)
                {
                    if (order != 0) throw Form("delta(g, m) for a nonlinear g with m above 0 is not supported; only the plain delta of a nonlinear polynomial is.");
                    return Distribution.DeltaOfPolynomial(polynomial);
                }
                return Compose(f.Arguments[0], x, Distribution.FromKernel(Kernel.Delta(order, Rational.Zero)));
            }
            case FunctionExpression { Name: "hside", Arguments.Length: 1 } f: return Compose(f.Arguments[0], x, Distribution.FromKernel(Kernel.Heaviside(Rational.Zero)));
            case FunctionExpression { Name: "sign", Arguments.Length: 1 } f: return Compose(f.Arguments[0], x, Distribution.FromKernel(Kernel.Sign(Rational.Zero)));
            case FunctionExpression { Name: "abs", Arguments.Length: 1 } f: return Compose(f.Arguments[0], x, Distribution.FromKernel(Kernel.Abs(Rational.One, Rational.Zero)));
            case FunctionExpression { Name: "pv", Arguments.Length: 1 } f: return Compose(f.Arguments[0], x, Distribution.FromKernel(Kernel.FinitePart(1, Rational.Zero)));
            case FunctionExpression { Name: "pf", Arguments.Length: 2 } f:
            {
                if (!Ex.TryRational(f.Arguments[1], out var k) || !k.Denominator.IsOne || k.Numerator < 1 || k.Numerator > 200)
                    throw Form("The power in pf(u, k) must be an integer from 1 to 200.");
                return Compose(f.Arguments[0], x, Distribution.FromKernel(Kernel.FinitePart((int)k.Numerator, Rational.Zero)));
            }
            case FunctionExpression { Name: "sokhotski", Arguments.Length: 2 } f:
            {
                if (!Ex.TryRational(f.Arguments[1], out var s) || (s != Rational.One && s != -Rational.One))
                    throw Form("The second argument of sokhotski(u, s) must be 1 or -1, the sign of the i0 in 1/(u + s i0).");
                var baseDistribution = Distribution.FromKernel(Kernel.FinitePart(1, Rational.Zero))
                    .Add(Distribution.FromKernel(Kernel.Delta(0, Rational.Zero)).ScaleBy(new ComplexRational(Rational.Zero, -s), 1));
                return Compose(f.Arguments[0], x, baseDistribution);
            }
            default:
                throw Form($"This expression is not a distribution form this call reads: {node.CanonicalForm}");
        }
    }

    private static Distribution Constant(ComplexRational c) => Distribution.Smooth(ComplexPolynomial.Const(c), ComplexRational.Zero);

    private static bool IsConstant(Distribution d) => d.Terms.All(t => t.Kernel.Kind == KernelKind.One && t.Poly.IsConstant && t.Exp == ComplexRational.Zero);

    private static Distribution Invert(Distribution d)
    {
        if (d.Terms.Length == 0) throw new DistributionRefusal(DistributionCodes.InputForm, "Division by zero.");
        if (d.Terms.Length != 1 || !IsConstant(d))
            throw Form("A divisor must be a single constant such as 2, i or pi, a product of them, or a power of them; a sum of constants with pi is not in the exact field.");
        var t = d.Terms[0];
        return Distribution.Of([new Term(-t.PiPower, ComplexRational.Zero - t.Phase, ComplexPolynomial.Const(ComplexRational.Real(Rational.One) / t.Poly[0]), ComplexRational.Zero, Kernel.One)]);
    }

    private static bool TryRealPolynomial(Distribution d, out RPoly polynomial)
    {
        polynomial = new RPoly([]);
        if (!d.IsSmoothFunction) return false;
        var sum = ComplexPolynomial.Zero;
        foreach (var t in d.Terms)
        {
            if (t.PiPower != 0 || t.Phase != ComplexRational.Zero || t.Exp != ComplexRational.Zero) return false;
            sum = sum.Add(t.Poly);
        }
        var coefficients = new List<Rational>();
        for (var i = 0; i <= sum.Degree; i++)
        {
            if (sum[i].Im != Rational.Zero) return false;
            coefficients.Add(sum[i].Re);
        }
        polynomial = new RPoly(coefficients);
        return true;
    }

    /// <summary>The kernel at 0, composed with the linear argument s x + c: K(s x + c) is K dilated by s and then translated by −c/s.</summary>
    private static Distribution Compose(ExpressionNode argument, string x, Distribution atZero)
    {
        var u = Read(argument, x);
        if (!TryRealPolynomial(u, out var p) || p.Degree != 1)
            throw Form("The argument of this form must be a linear function s x + c with real rational s and c, s not 0.");
        var slope = p[1];
        var intercept = p[0];
        return atZero.Dilate(slope).Translate(-intercept / slope);
    }

    private static Distribution? TryAbsSign(ExpressionNode signSide, ExpressionNode absSide, string x)
    {
        if (signSide is not FunctionExpression { Name: "sign", Arguments.Length: 1 } sign) return null;
        Rational exponent;
        ExpressionNode inner;
        switch (absSide)
        {
            case FunctionExpression { Name: "abs", Arguments.Length: 1 } a: exponent = Rational.One; inner = a.Arguments[0]; break;
            case BinaryExpression { Operator: "^", Left: FunctionExpression { Name: "abs", Arguments.Length: 1 } a } p when Ex.TryRational(p.Right, out var lambda):
                exponent = lambda; inner = a.Arguments[0]; break;
            default: return null;
        }
        if (!sign.Arguments[0].Equals(inner)) return null;
        return Compose(inner, x, Distribution.FromKernel(Kernel.AbsSign(exponent, Rational.Zero)));
    }

    private static Distribution ExpOf(Distribution argument)
    {
        if (!argument.IsSmoothFunction) throw Form("The argument of exp, cos, sin, cosh and sinh must be a polynomial of degree at most 1 with rational coefficients.");
        var sum = ComplexPolynomial.Zero;
        foreach (var t in argument.Terms)
        {
            if (t.PiPower != 0 || t.Phase != ComplexRational.Zero || t.Exp != ComplexRational.Zero)
                throw Form("The argument of exp, cos, sin, cosh and sinh must have rational coefficients; a factor of pi in the exponent is not in the exact field.");
            sum = sum.Add(t.Poly);
        }
        if (sum.Degree > 1) throw Form("The argument of exp, cos, sin, cosh and sinh must be linear in the variable.");
        return Distribution.Of([new Term(0, sum[0], ComplexPolynomial.One, sum[1], Kernel.One)]);
    }

    // ---- writing ----------------------------------------------------------------------------------------------------------------

    internal static ExpressionNode Write(Distribution d, string x)
    {
        if (d.IsZero) return Ex.Int(0);
        ExpressionNode? sum = null;
        foreach (var t in d.Terms)
        {
            var term = WriteTerm(t, x);
            sum = sum is null ? term : Ex.Add(sum, term);
        }
        return sum!;
    }

    internal static ExpressionNode Complex(ComplexRational c)
    {
        if (c.Im == Rational.Zero) return Ex.Rat(c.Re);
        if (c.Re == Rational.Zero) return c.Im == Rational.One ? Ex.Sym("i") : Ex.Mul(Ex.Rat(c.Im), Ex.Sym("i"));
        return Ex.Add(Ex.Rat(c.Re), c.Im == Rational.One ? Ex.Sym("i") : Ex.Mul(Ex.Rat(c.Im), Ex.Sym("i")));
    }

    private static ExpressionNode PolynomialNode(ComplexPolynomial p, ExpressionNode x)
    {
        ExpressionNode? sum = null;
        for (var j = 0; j <= p.Degree; j++)
        {
            if (ComplexPolynomial.IsZero(p[j])) continue;
            var c = p[j];
            ExpressionNode term = j == 0 ? Complex(c) : (c == ComplexRational.Real(Rational.One) ? Power(x, j) : Ex.Mul(Wrap(c), Power(x, j)));
            sum = sum is null ? term : Ex.Add(sum, term);
        }
        return sum ?? Ex.Int(0);
    }

    private static ExpressionNode Wrap(ComplexRational c) => Complex(c);

    private static ExpressionNode Power(ExpressionNode x, int n) => n == 1 ? x : Ex.Pow(x, n);

    private static ExpressionNode WriteTerm(Term t, string name)
    {
        var x = Ex.Sym(name);
        var factors = new List<ExpressionNode>();
        var polynomialIsOne = t.Poly.IsConstant && t.Poly[0] == ComplexRational.Real(Rational.One);
        var kernel = t.Kernel;
        var shifted = kernel.Center == Rational.Zero ? x : Ex.Sub(x, Ex.Rat(kernel.Center));
        ExpressionNode? kernelNode = kernel.Kind switch
        {
            KernelKind.Delta => kernel.Order == 0 ? Ex.Fn("delta", shifted) : Ex.Fn("delta", shifted, Ex.Int(kernel.Order)),
            KernelKind.Heaviside => Ex.Fn("hside", shifted),
            KernelKind.Sign => Ex.Fn("sign", shifted),
            KernelKind.FinitePart => kernel.Order == 1 ? Ex.Fn("pv", shifted) : Ex.Fn("pf", shifted, Ex.Int(kernel.Order)),
            KernelKind.Abs => Ex.Pow(Ex.Fn("abs", shifted), Ex.Rat(kernel.Exponent)),
            KernelKind.AbsSign => Ex.Mul(Ex.Fn("sign", shifted), Ex.Pow(Ex.Fn("abs", shifted), Ex.Rat(kernel.Exponent))),
            _ => null,
        };
        if (t.PiPower != 0) factors.Add(Ex.Pow(Ex.Sym("pi"), t.PiPower));
        if (t.Phase != ComplexRational.Zero) factors.Add(Ex.Fn("exp", Complex(t.Phase)));
        if (!polynomialIsOne || (factors.Count == 0 && kernelNode is null && t.Exp == ComplexRational.Zero))
            factors.Add(PolynomialNode(t.Poly, x));
        if (t.Exp != ComplexRational.Zero) factors.Add(Ex.Fn("exp", Ex.Mul(Complex(t.Exp), x)));
        if (kernelNode is not null) factors.Add(kernelNode);
        if (factors.Count == 0) return Ex.Int(1);
        return factors.Aggregate(Ex.Mul);
    }
}
