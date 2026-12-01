using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Transforms.Distributions;

/// <summary>One summand P(x) · exp(Quad x² + Lin x + Const) · Scale of a test function. Scale is 1 unless the function came from a Fourier transform.</summary>
internal sealed record GaussTerm(ComplexPolynomial P, ComplexRational Quad, ComplexRational Lin, ComplexRational Const, Complex Scale);

/// <summary>
/// A test function in the Schwartz class, restricted to finite sums of polynomial times Gaussian: every term has exp(−A x² + …) with A &gt; 0. The class is
/// closed under differentiation, multiplication by e^(i b x) and the Fourier transform, which is what the pairing and the transform check need.
/// </summary>
internal sealed class SchwartzFunction
{
    internal IReadOnlyList<GaussTerm> Terms { get; }

    internal SchwartzFunction(IEnumerable<GaussTerm> terms) => Terms = [.. terms];

    /// <summary>True when no term carries an irrational scale, so exact pairings are possible.</summary>
    internal bool IsExact => Terms.All(t => t.Scale == Complex.One);

    internal Complex Evaluate(double x) => Evaluate(new Complex(x, 0));

    internal Complex Evaluate(Complex x)
    {
        var sum = Complex.Zero;
        foreach (var t in Terms)
        {
            var exponent = ToComplex(t.Quad) * x * x + ToComplex(t.Lin) * x + ToComplex(t.Const);
            sum += t.P.Evaluate(x) * Complex.Exp(exponent) * t.Scale;
        }
        return sum;
    }

    private static Complex ToComplex(ComplexRational c) => ComplexPolynomial.ToComplex(c);

    internal SchwartzFunction Derivative()
    {
        var two = ComplexRational.Real(new Rational(2, 1));
        return new(Terms.Select(t =>
        {
            var factor = new ComplexPolynomial([t.Lin, two * t.Quad]);
            return t with { P = t.P.Derivative().Add(t.P.Mul(factor)) };
        }).Where(t => !t.P.IsZeroPolynomial));
    }

    internal SchwartzFunction Derivative(int order)
    {
        var f = this;
        for (var i = 0; i < order; i++) f = f.Derivative();
        return f;
    }

    /// <summary>The product with e^(b x) for a complex rational b.</summary>
    internal SchwartzFunction TimesExp(ComplexRational b) => new(Terms.Select(t => t with { Lin = t.Lin + b }));

    /// <summary>The Fourier transform F(ω) = ∫ φ(t) e^(−iωt) dt, with the irrational √(π/A) factors carried in the scale.</summary>
    internal SchwartzFunction Fourier()
    {
        var i = Distribution.ImaginaryUnit;
        var result = new List<GaussTerm>();
        foreach (var t in Terms)
        {
            var a = -t.Quad.Re;
            var quarter = Rational.One / (new Rational(4, 1) * a);
            var lin = ComplexRational.Zero - i * t.Lin * ComplexRational.Real(Rational.One / (new Rational(2, 1) * a));
            var constant = t.Const + t.Lin * t.Lin * ComplexRational.Real(quarter);
            var scale = t.Scale * Math.Sqrt(Math.PI / ComplexPolynomial.ToDouble(a));
            var gaussian = new SchwartzFunction([new GaussTerm(ComplexPolynomial.One, ComplexRational.Real(-quarter), lin, constant, scale)]);
            var derived = gaussian;
            for (var j = 0; j <= t.P.Degree; j++)
            {
                if (!ComplexPolynomial.IsZero(t.P[j]))
                    result.AddRange(derived.Terms.Select(g => g with { P = g.P.Scale(t.P[j]) }));
                derived = new(derived.Derivative().Terms.Select(g => g with { P = g.P.Scale(i) }));
            }
        }
        return new(result);
    }

    // ---- reading a test function from an expression ----------------------------------------------------------------------------------

    private sealed class NotPolynomial : Exception;

    /// <summary>
    /// Reads polynomial × Gaussian sums in <paramref name="variable"/>. A function that is provably not Schwartz (a polynomial, e^(c x), anything with |x| or a
    /// jump, a rational function) is invalid-test-function. A form this reader does not know is unsupported:test-function-form, not a claim about the function.
    /// </summary>
    internal static SchwartzFunction Parse(ExpressionNode node, string variable)
    {
        List<GaussTerm> terms;
        try { terms = Read(node, variable); }
        catch (NotPolynomial)
        {
            var hasExponential = node.TraversePreOrder().Any(n => n is FunctionExpression { Name: "exp" or "cos" or "sin" or "cosh" or "sinh" });
            if (!hasExponential && node.TraversePreOrder().Any(n => n is BinaryExpression { Operator: "/" or "^" }))
                throw new DistributionRefusal(DistributionCodes.InvalidTestFunction, "A rational function is not in the Schwartz class: it does not decrease faster than every power of 1/|x|.");
            throw new DistributionRefusal(DistributionCodes.TestFunctionForm, "The test function must be a sum of polynomial times exp(−a x² + b x + c) terms with a > 0.");
        }
        var merged = new Dictionary<(ComplexRational, ComplexRational, ComplexRational), ComplexPolynomial>();
        foreach (var t in terms)
        {
            var key = (t.Quad, t.Lin, t.Const);
            merged[key] = merged.TryGetValue(key, out var existing) ? existing.Add(t.P) : t.P;
        }
        var kept = merged.Where(p => !p.Value.IsZeroPolynomial).ToList();
        foreach (var ((quad, _, _), _) in kept)
            if (quad.Im != Rational.Zero || quad.Re >= Rational.Zero)
                throw new DistributionRefusal(DistributionCodes.InvalidTestFunction,
                    "A term of the test function does not decrease like exp(−a x²) with a > 0 (it is a polynomial, e^(c x) or a growing or oscillating Gaussian), so it is not in the Schwartz class.");
        return new(kept.Select(p => new GaussTerm(p.Value, p.Key.Item1, p.Key.Item2, p.Key.Item3, Complex.One)));
    }

    private static GaussTerm Polynomial(ComplexPolynomial p) => new(p, ComplexRational.Zero, ComplexRational.Zero, ComplexRational.Zero, Complex.One);

    private static List<GaussTerm> Product(List<GaussTerm> a, List<GaussTerm> b)
        => [.. a.SelectMany(s => b.Select(t => new GaussTerm(s.P.Mul(t.P), s.Quad + t.Quad, s.Lin + t.Lin, s.Const + t.Const, Complex.One)))];

    private static List<GaussTerm> Exponential(List<GaussTerm> argument, ComplexRational multiplier)
    {
        // exp(m u) for a polynomial u of degree at most 2 (read as terms with no exponential part).
        var u = argument.Aggregate(ComplexPolynomial.Zero, (sum, t) => t.Quad == ComplexRational.Zero && t.Lin == ComplexRational.Zero && t.Const == ComplexRational.Zero ? sum.Add(t.P) : throw new NotPolynomial());
        if (u.Degree > 2) throw new NotPolynomial();
        u = u.Scale(multiplier);
        return [new GaussTerm(ComplexPolynomial.One, u[2], u[1], u[0], Complex.One)];
    }

    private static List<GaussTerm> Read(ExpressionNode node, string x)
    {
        if (Ex.TryRational(node, out var number)) return [Polynomial(ComplexPolynomial.Const(ComplexRational.Real(number)))];
        switch (node)
        {
            case SymbolExpression { Name: "i" }: return [Polynomial(ComplexPolynomial.Const(Distribution.ImaginaryUnit))];
            case SymbolExpression s when s.Name == x: return [Polynomial(ComplexPolynomial.X)];
            case UnaryExpression { Operator: "-" } u: return [.. Read(u.Operand, x).Select(t => t with { P = t.P.Scale(Distribution.Real(-1)) })];
            case UnaryExpression { Operator: "+" } u: return Read(u.Operand, x);
            case BinaryExpression { Operator: "+" } b: return [.. Read(b.Left, x), .. Read(b.Right, x)];
            case BinaryExpression { Operator: "-" } b: return [.. Read(b.Left, x), .. Read(b.Right, x).Select(t => t with { P = t.P.Scale(Distribution.Real(-1)) })];
            case BinaryExpression { Operator: "*" } b: return Product(Read(b.Left, x), Read(b.Right, x));
            case BinaryExpression { Operator: "/" } b when Ex.TryRational(b.Right, out var d) && d != Rational.Zero:
                return [.. Read(b.Left, x).Select(t => t with { P = t.P.Scale(ComplexRational.Real(Rational.One / d)) })];
            case BinaryExpression { Operator: "^", Left: NamedConstantExpression { Name: "e" } } p: return Exponential(Read(p.Right, x), Distribution.Real(1));
            case BinaryExpression { Operator: "^", Left: SymbolExpression { Name: "e" } } p when x != "e": return Exponential(Read(p.Right, x), Distribution.Real(1));
            case BinaryExpression { Operator: "^" } p when Ex.TryRational(p.Right, out var e) && e.Denominator.IsOne && e.Numerator >= 0 && e.Numerator <= 64:
            {
                var b = Read(p.Left, x);
                var r = new List<GaussTerm> { Polynomial(ComplexPolynomial.One) };
                for (var k = 0; k < (int)e.Numerator; k++) r = Product(r, b);
                return r;
            }
            case FunctionExpression { Name: "exp", Arguments.Length: 1 } f: return Exponential(Read(f.Arguments[0], x), Distribution.Real(1));
            case FunctionExpression { Name: "cos", Arguments.Length: 1 } f:
            {
                var u = Read(f.Arguments[0], x);
                var half = ComplexRational.Real(new Rational(1, 2));
                return [.. Exponential(u, Distribution.ImaginaryUnit).Select(t => t with { P = t.P.Scale(half) }), .. Exponential(u, ComplexRational.Zero - Distribution.ImaginaryUnit).Select(t => t with { P = t.P.Scale(half) })];
            }
            case FunctionExpression { Name: "sin", Arguments.Length: 1 } f:
            {
                var u = Read(f.Arguments[0], x);
                var inverse = ComplexRational.Zero - Distribution.ImaginaryUnit * ComplexRational.Real(new Rational(1, 2));
                return [.. Exponential(u, Distribution.ImaginaryUnit).Select(t => t with { P = t.P.Scale(inverse) }), .. Exponential(u, ComplexRational.Zero - Distribution.ImaginaryUnit).Select(t => t with { P = t.P.Scale(ComplexRational.Zero - inverse) })];
            }
            case FunctionExpression { Name: "cosh", Arguments.Length: 1 } f:
            {
                var u = Read(f.Arguments[0], x);
                var half = ComplexRational.Real(new Rational(1, 2));
                return [.. Exponential(u, Distribution.Real(1)).Select(t => t with { P = t.P.Scale(half) }), .. Exponential(u, Distribution.Real(-1)).Select(t => t with { P = t.P.Scale(half) })];
            }
            case FunctionExpression { Name: "sinh", Arguments.Length: 1 } f:
            {
                var u = Read(f.Arguments[0], x);
                var half = ComplexRational.Real(new Rational(1, 2));
                return [.. Exponential(u, Distribution.Real(1)).Select(t => t with { P = t.P.Scale(half) }), .. Exponential(u, Distribution.Real(-1)).Select(t => t with { P = t.P.Scale(ComplexRational.Zero - half) })];
            }
            case FunctionExpression { Name: "abs" or "sign" or "hside" or "delta" or "pv" }:
                throw new DistributionRefusal(DistributionCodes.InvalidTestFunction, "A function with |x|, a jump or a singular kernel is not smooth, so it is not in the Schwartz class.");
            default: throw new NotPolynomial();
        }
    }
}
