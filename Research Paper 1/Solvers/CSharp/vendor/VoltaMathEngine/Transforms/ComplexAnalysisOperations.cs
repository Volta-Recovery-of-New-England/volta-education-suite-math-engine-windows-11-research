using VoltaMathEngine.NumericalMethods;
using System.Collections.Immutable;
using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Multivariable;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Transforms;

/// <summary>
/// Exact complex-analysis objects: evaluation at a Gaussian-rational point, zeros and poles of a rational function with multiplicities, the
/// principal logarithm with one-sided branch-cut values, Cauchy-Riemann (Wirtinger) analysis, isolated-singularity classification from exact
/// Laurent series, and Moebius maps. Every operation states the class it supports and refuses anything outside it.
/// </summary>
public static class ComplexAnalysisOperations
{
    public const string Evaluate = "complex-evaluate";
    public const string ZerosPoles = "complex-zeros-poles";
    public const string Log = "complex-log";
    public const string CauchyRiemann = "complex-cauchy-riemann";
    public const string Singularity = "complex-singularity";
    public const string Mobius = "complex-mobius";

    public static readonly ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =
    [
        (Evaluate, "Exact value of an expression in z, i and conj(z) at a Gaussian-rational point; a pole is reported, not approximated", (e, _) => EvaluateAt(e)),
        (ZerosPoles, "Zeros and poles of a rational function in z with multiplicities; common factors are cancelled first", (e, _) => EvaluateZerosPoles(e)),
        (Log, "Principal logarithm Ln(a + b i) with the argument in (-pi, pi]; one-sided values on the negative real axis", (e, _) => EvaluateLog(e)),
        (CauchyRiemann, "Holomorphy test by the Wirtinger derivative with respect to conj(z), with the complex derivative when it holds", (e, _) => EvaluateCauchyRiemann(e)),
        (Singularity, "Classification of an isolated singularity at a rational real point from the exact Laurent series", (e, _) => EvaluateSingularity(e)),
        (Mobius, "Inverse, pole and image of infinity of w = (a z + b)/(c z + d) with real rational coefficients", (e, _) => EvaluateMobius(e))
    ];

    internal static readonly string[] CallNames = ["cxeval", "cxzp", "cxlog", "cxcr", "cxsing", "cxmobius"];

    private static bool TryCall(ExpressionNode e, string name, string operation, int min, int max, out FunctionExpression call, out SymbolicResult? failure)
    {
        if (e is FunctionExpression f && f.Name == name && f.Arguments.Length >= min && f.Arguments.Length <= max) { call = f; failure = null; return true; }
        call = null!;
        failure = SymbolicResult.Failed(min == max ? $"The {operation} operation expects {name} with {min} arguments." : $"The {operation} operation expects {name} with {min} to {max} arguments.", operation);
        return false;
    }

    // ---- exact complex evaluation ---------------------------------------------------------------------------------------------------

    private sealed class Unsupported(string message) : Exception(message);

    private static ComplexRational Conjugate(ComplexRational c) => new(c.Re, -c.Im);

    private static ComplexRational EvalComplex(ExpressionNode node, IReadOnlyDictionary<string, ComplexRational> env)
    {
        if (Ex.TryRational(node, out var number)) return ComplexRational.Real(number);
        switch (node)
        {
            case SymbolExpression { Name: "i" }: return new(Rational.Zero, Rational.One);
            case SymbolExpression s when env.TryGetValue(s.Name, out var value): return value;
            case SymbolExpression s: throw new Unsupported($"The symbol {s.Name} has no value here.");
            case UnaryExpression { Operator: "-" } negation: { var v = EvalComplex(negation.Operand, env); return new(-v.Re, -v.Im); }
            case UnaryExpression { Operator: "+" } plus: return EvalComplex(plus.Operand, env);
            case BinaryExpression { Operator: "+" } sum: return EvalComplex(sum.Left, env) + EvalComplex(sum.Right, env);
            case BinaryExpression { Operator: "-" } difference: return EvalComplex(difference.Left, env) - EvalComplex(difference.Right, env);
            case BinaryExpression { Operator: "*" } product: return EvalComplex(product.Left, env) * EvalComplex(product.Right, env);
            case BinaryExpression { Operator: "/" } quotient: return EvalComplex(quotient.Left, env) / EvalComplex(quotient.Right, env);
            case BinaryExpression { Operator: "^" } power when Ex.TryRational(power.Right, out var e) && e.Denominator.IsOne && BigInteger.Abs(e.Numerator) <= 512:
                {
                    var b = EvalComplex(power.Left, env);
                    var result = ComplexRational.Real(Rational.One);
                    for (var bits = (int)BigInteger.Abs(e.Numerator); bits > 0; bits >>= 1, b *= b)
                        if ((bits & 1) == 1) result *= b;
                    return e.Numerator.Sign < 0 ? ComplexRational.Real(Rational.One) / result : result;
                }
            case FunctionExpression { Name: "conj", Arguments.Length: 1 } conj: return Conjugate(EvalComplex(conj.Arguments[0], env));
            case FunctionExpression { Name: "re", Arguments.Length: 1 } re: return ComplexRational.Real(EvalComplex(re.Arguments[0], env).Re);
            case FunctionExpression { Name: "im", Arguments.Length: 1 } im: return ComplexRational.Real(EvalComplex(im.Arguments[0], env).Im);
            default: throw new Unsupported("Only rational numbers, i, the variable, conj, re, im, + - * / and integer powers can be evaluated exactly.");
        }
    }

    /// <summary>Double-precision complex evaluation for the forms the exact evaluator does not cover (square roots from a rewritten modulus). Used only to see that a derivative is nonzero at a sample point.</summary>
    private static Complex EvalDouble(ExpressionNode node, IReadOnlyDictionary<string, Complex> env)
    {
        if (Ex.TryRational(node, out var number)) return number.ToDouble();
        switch (node)
        {
            case SymbolExpression { Name: "i" }: return Complex.ImaginaryOne;
            case SymbolExpression s when env.TryGetValue(s.Name, out var value): return value;
            case UnaryExpression { Operator: "-" } negation: return -EvalDouble(negation.Operand, env);
            case UnaryExpression { Operator: "+" } plus: return EvalDouble(plus.Operand, env);
            case BinaryExpression { Operator: "+" } sum: return EvalDouble(sum.Left, env) + EvalDouble(sum.Right, env);
            case BinaryExpression { Operator: "-" } difference: return EvalDouble(difference.Left, env) - EvalDouble(difference.Right, env);
            case BinaryExpression { Operator: "*" } product: return EvalDouble(product.Left, env) * EvalDouble(product.Right, env);
            case BinaryExpression { Operator: "/" } quotient: return EvalDouble(quotient.Left, env) / EvalDouble(quotient.Right, env);
            case BinaryExpression { Operator: "^" } power when Ex.TryRational(power.Right, out var e): return Complex.Pow(EvalDouble(power.Left, env), e.ToDouble());
            case NamedConstantExpression { Name: "pi" }: return Math.PI;
            case NamedConstantExpression { Name: "e" }: return Math.E;
            case BinaryExpression { Operator: "^" } general: return Complex.Pow(EvalDouble(general.Left, env), EvalDouble(general.Right, env));
            case FunctionExpression { Name: "exp", Arguments.Length: 1 } ex: return Complex.Exp(EvalDouble(ex.Arguments[0], env));
            case FunctionExpression { Name: "sin", Arguments.Length: 1 } sn: return Complex.Sin(EvalDouble(sn.Arguments[0], env));
            case FunctionExpression { Name: "cos", Arguments.Length: 1 } cs: return Complex.Cos(EvalDouble(cs.Arguments[0], env));
            case FunctionExpression { Name: "sinh", Arguments.Length: 1 } sh: return Complex.Sinh(EvalDouble(sh.Arguments[0], env));
            case FunctionExpression { Name: "cosh", Arguments.Length: 1 } ch: return Complex.Cosh(EvalDouble(ch.Arguments[0], env));
            case FunctionExpression { Name: "ln", Arguments.Length: 1 } ln: return Complex.Log(EvalDouble(ln.Arguments[0], env));
            case FunctionExpression { Name: "abs", Arguments.Length: 1 } ab: return Complex.Abs(EvalDouble(ab.Arguments[0], env));
            case FunctionExpression { Name: "sqrt", Arguments.Length: 1 } root: return Complex.Sqrt(EvalDouble(root.Arguments[0], env));
            case FunctionExpression { Name: "conj", Arguments.Length: 1 } conj: return Complex.Conjugate(EvalDouble(conj.Arguments[0], env));
            default: throw new Unsupported("That form cannot be evaluated at a sample point.");
        }
    }

    /// <summary>
    /// Double-precision complex value of an expression with several variables, or null where it is not finite. A form the evaluator does not cover is
    /// refused with <see cref="NotSupportedException"/> rather than reported as undefined.
    /// </summary>
    internal static Complex? EvalAt(ExpressionNode node, IReadOnlyDictionary<string, Complex> env)
    {
        Complex value;
        try { value = EvalDouble(node, env); }
        catch (Unsupported) { throw new NotSupportedException("The complex evaluator covers + − × ÷, powers, exp, ln, sqrt, sin, cos, sinh and cosh; this system uses another form."); }
        return double.IsFinite(value.Real) && double.IsFinite(value.Imaginary) ? value : null;
    }

    /// <summary>Double-precision complex value of an expression at a point, for numerical checks and quadrature.</summary>
    internal static System.Numerics.Complex EvalSample(ExpressionNode node, string variable, System.Numerics.Complex point)
        => EvalDouble(node, new Dictionary<string, Complex> { [variable] = point });

    private static ExpressionNode ComplexValue(ComplexRational c) => Ex.Fn("vector", Ex.Rat(c.Re), Ex.Rat(c.Im));

    private static SymbolicResult EvaluateAt(ExpressionNode expression)
    {
        if (!TryCall(expression, "cxeval", Evaluate, 4, 4, out var call, out var failure)) return failure!;
        if (call.Arguments[1] is not SymbolExpression z) return SymbolicResult.Failed("The second argument must be the variable name.", Evaluate);
        if (!Ex.TryRational(call.Arguments[2], out var a) || !Ex.TryRational(call.Arguments[3], out var b)) return SymbolicResult.Failed("The real and imaginary parts of the point must be rational numbers.", Evaluate);
        var point = new ComplexRational(a, b);
        var env = new Dictionary<string, ComplexRational> { [z.Name] = point };
        try
        {
            return SymbolicResult.Evaluated(ComplexValue(EvalComplex(call.Arguments[0], env)), Evaluate) with { Rules = ["exact-gaussian-rational-arithmetic", "result-is-vector-real-imaginary"] };
        }
        catch (DivideByZeroException)
        {
            if (b == Rational.Zero && TryLaurentLimit(call.Arguments[0], z.Name, a, out var limit))
                return SymbolicResult.Evaluated(ComplexValue(ComplexRational.Real(limit)), Evaluate) with { Rules = ["exact-laurent-series", "removable-singularity-value-is-the-limit", "result-is-vector-real-imaginary"] };
            return SymbolicResult.Failed("The expression has a pole at this point (a division by zero occurs), so it has no value there.", Evaluate);
        }
        catch (Unsupported u)
        {
            try
            {
                var value = EvalDouble(call.Arguments[0], new Dictionary<string, Complex> { [z.Name] = new(a.ToDouble(), b.ToDouble()) });
                if (double.IsFinite(value.Real) && double.IsFinite(value.Imaginary))
                    return SymbolicResult.Evaluated(Ex.Fn("vector", NumericalOperations.Number(value.Real), NumericalOperations.Number(value.Imaginary)), Evaluate) with { Rules = ["double-precision-complex-evaluation", "result-is-vector-real-imaginary"] };
                return SymbolicResult.Failed("The value is not finite at this point.", Evaluate);
            }
            catch (Unsupported) { return SymbolicResult.Failed(u.Message, Evaluate); }
        }
    }

    // ---- zeros and poles ------------------------------------------------------------------------------------------------------------

    private static IEnumerable<ExpressionNode> RootsOf(PolyFactor factor)
    {
        var p = factor.Poly;
        var multiplicity = Ex.Int(factor.Multiplicity);
        if (p.Degree == 1)
        {
            yield return Ex.Fn("vector", Ex.Rat(-p[0] / p[1]), Ex.Int(0), multiplicity);
            yield break;
        }
        var a = p[2];
        var b = p[1];
        var c = p[0];
        var disc = b * b - new Rational(4, 1) * a * c;
        var centre = -b / (new Rational(2, 1) * a);
        var scale = Rational.One / (new Rational(2, 1) * (a.Numerator.Sign < 0 ? -a : a));
        if (disc.Numerator.Sign < 0)
        {
            var rootArgument = Ex.Rat(-disc);
            ExpressionNode half = PolynomialFactoring.TryRationalSquareRoot(-disc, out var exact) ? Ex.Rat(exact * scale) : Ex.Mul(Ex.Rat(scale), Ex.Fn("sqrt", rootArgument));
            yield return Ex.Fn("vector", Ex.Rat(centre), Ex.Neg(half), multiplicity);
            yield return Ex.Fn("vector", Ex.Rat(centre), half, multiplicity);
        }
        else
        {
            var radical = Ex.Fn("sqrt", Ex.Rat(disc));
            var root = PolynomialFactoring.TryRationalSquareRoot(disc, out var exact) ? (ExpressionNode?)Ex.Rat(exact * scale) : null;
            var offset = root ?? Ex.Mul(Ex.Rat(scale), radical);
            yield return Ex.Fn("vector", Ex.Sub(Ex.Rat(centre), offset), Ex.Int(0), multiplicity);
            yield return Ex.Fn("vector", Ex.Add(Ex.Rat(centre), offset), Ex.Int(0), multiplicity);
        }
    }

    private static SymbolicResult EvaluateZerosPoles(ExpressionNode expression)
    {
        if (!TryCall(expression, "cxzp", ZerosPoles, 2, 2, out var call, out var failure)) return failure!;
        if (call.Arguments[1] is not SymbolExpression z) return SymbolicResult.Failed("The second argument must be the variable name.", ZerosPoles);
        if (!RationalFunction.TryParse(call.Arguments[0], z.Name, out var function))
            return SymbolicResult.Failed("The function must be a rational function of the variable with rational coefficients.", ZerosPoles);
        if (function.Numerator.IsZero) return SymbolicResult.Failed("The function is identically zero, so every point is a zero.", ZerosPoles);
        var zeros = Roots(function.Numerator, out var zeroReason);
        var poles = Roots(function.Denominator, out var poleReason);
        if (zeros is null || poles is null)
            return SymbolicResult.Failed(zeroReason ?? poleReason ?? "A factor of degree above 2 that is irreducible over the rationals was found; its roots are not located by this operation.", ZerosPoles);
        return SymbolicResult.Evaluated(Ex.Fn("vector", RootList(zeros), RootList(poles)), ZerosPoles)
            with { Rules = ["common-factors-cancelled-first", "entries-are-vector-real-imaginary-multiplicity", "result-is-vector-zeros-poles"] };
    }

    /// <summary>A list of roots; an empty list is the symbol none because a vector needs at least one entry.</summary>
    private static ExpressionNode RootList(List<ExpressionNode> roots) => roots.Count == 0 ? Ex.Sym("none") : Ex.Fn("vector", roots.ToArray());

    /// <summary>Roots of an irreducible factor of any degree by the Durand-Kerner iteration in double precision, as decimal entries.</summary>
    private static IEnumerable<ExpressionNode> NumericRoots(PolyFactor factor)
    {
        var p = factor.Poly;
        var degree = p.Degree;
        var coefficients = Enumerable.Range(0, degree + 1).Select(k => (double)p[k].Numerator / (double)p[k].Denominator / ((double)p[degree].Numerator / (double)p[degree].Denominator)).ToArray();
        Complex Evaluate(Complex x) { Complex acc = 0; for (var k = degree; k >= 0; k--) acc = acc * x + coefficients[k]; return acc; }
        var radius = 1 + coefficients.Take(degree).Max(Math.Abs);
        var roots = Enumerable.Range(0, degree).Select(k => Complex.FromPolarCoordinates(radius * 0.7, 2 * Math.PI * k / degree + 0.4)).ToArray();
        for (var iteration = 0; iteration < 500; iteration++)
        {
            var change = 0.0;
            for (var i = 0; i < degree; i++)
            {
                var denominator = Complex.One;
                for (var j = 0; j < degree; j++) if (j != i) denominator *= roots[i] - roots[j];
                var step = Evaluate(roots[i]) / denominator;
                roots[i] -= step;
                change = Math.Max(change, step.Magnitude);
            }
            if (change < 1e-15) break;
        }
        foreach (var root in roots.OrderBy(r => r.Real).ThenBy(r => r.Imaginary))
        {
            var re = Math.Abs(root.Real) < 1e-12 ? 0 : root.Real;
            var im = Math.Abs(root.Imaginary) < 1e-12 ? 0 : root.Imaginary;
            yield return Ex.Fn("vector", NumericalOperations.Number(re), NumericalOperations.Number(im), Ex.Int(factor.Multiplicity));
        }
    }

    private static List<ExpressionNode>? Roots(RPoly polynomial, out string? reason)
    {
        reason = null;
        var list = new List<ExpressionNode>();
        if (polynomial.IsConstant) return list;
        var factorization = PolynomialFactoring.Factor(polynomial);
        if (factorization.Unfactored.Length > 0)
        {
            foreach (var factor in factorization.Unfactored) list.AddRange(NumericRoots(factor));
        }
        foreach (var factor in factorization.Factors) list.AddRange(RootsOf(factor));
        return list;
    }

    // ---- principal logarithm --------------------------------------------------------------------------------------------------------

    private static SymbolicResult EvaluateLog(ExpressionNode expression)
    {
        if (!TryCall(expression, "cxlog", Log, 2, 3, out var call, out var failure)) return failure!;
        if (!Ex.TryRational(call.Arguments[0], out var a) || !Ex.TryRational(call.Arguments[1], out var b)) return SymbolicResult.Failed("The real and imaginary parts must be rational numbers.", Log);
        var side = 0;
        if (call.Arguments.Length == 3)
        {
            if (!Ex.TryRational(call.Arguments[2], out var s) || !s.Denominator.IsOne || BigInteger.Abs(s.Numerator) != BigInteger.One)
                return SymbolicResult.Failed("The side must be 1 (approach from above the cut) or -1 (from below).", Log);
            side = (int)s.Numerator;
        }
        if (a == Rational.Zero && b == Rational.Zero) return SymbolicResult.Failed("The logarithm of zero is undefined.", Log);
        var onNegativeAxis = b == Rational.Zero && a.Numerator.Sign < 0;
        // Off the cut the principal logarithm is continuous, so either side gives the same value.
        var modulusSquared = a * a + b * b;
        ExpressionNode real = modulusSquared == Rational.One ? Ex.Int(0) : Ex.Mul(Ex.Rat(new Rational(1, 2)), Ex.Fn("ln", Ex.Rat(modulusSquared)));
        ExpressionNode argument;
        if (b == Rational.Zero) argument = a.Numerator.Sign > 0 ? Ex.Int(0) : side < 0 ? Ex.Neg(Ex.Pi) : Ex.Pi;
        else if (a == Rational.Zero) argument = Ex.Mul(Ex.Rat(new Rational(b.Numerator.Sign, 2)), Ex.Pi);
        else if (a == b || a == -b)
        {
            var quarters = a.Numerator.Sign > 0 ? b.Numerator.Sign : 3 * b.Numerator.Sign;
            argument = Ex.Mul(Ex.Rat(new Rational(quarters, 4)), Ex.Pi);
        }
        else
        {
            var atan = Ex.Fn("atan", Ex.Rat(b / a));
            argument = a.Numerator.Sign > 0 ? atan : b.Numerator.Sign > 0 ? Ex.Add(atan, Ex.Pi) : Ex.Sub(atan, Ex.Pi);
        }
        var rules = new List<string> { "principal-branch-argument-in-(-pi,pi]", "result-is-vector-real-imaginary" };
        if (side != 0) rules.Add(side > 0 ? "limit-from-above-the-cut" : "limit-from-below-the-cut");
        else if (onNegativeAxis) rules.Add("on-the-cut-the-value-is-the-limit-from-above");
        if (side != 0 && !onNegativeAxis) rules.Add("the-side-has-no-effect-off-the-cut");
        return SymbolicResult.Evaluated(Ex.Fn("vector", real, argument), Log) with { Rules = [.. rules] };
    }

    // ---- Cauchy-Riemann -------------------------------------------------------------------------------------------------------------

    private const string ConjugateName = "conjugate_of_z";
    private const string ImaginaryName = "imaginary_unit";

    private static ExpressionNode? Rewrite(ExpressionNode node, string z, Func<ExpressionNode, ExpressionNode?> leaf)
    {
        if (leaf(node) is { } replaced) return replaced;
        return node switch
        {
            UnaryExpression u => Rewrite(u.Operand, z, leaf) is { } o ? new UnaryExpression(u.Operator, o) : null,
            BinaryExpression b => Rewrite(b.Left, z, leaf) is { } l && Rewrite(b.Right, z, leaf) is { } r ? new BinaryExpression(b.Operator, l, r) : null,
            FunctionExpression f => RewriteArguments(f, z, leaf),
            _ => node
        };
    }

    private static ExpressionNode? RewriteArguments(FunctionExpression f, string z, Func<ExpressionNode, ExpressionNode?> leaf)
    {
        var arguments = new List<ExpressionNode>();
        foreach (var argument in f.Arguments)
        {
            if (Rewrite(argument, z, leaf) is not { } rewritten) return null;
            arguments.Add(rewritten);
        }
        return new FunctionExpression(f.Name, arguments);
    }

    private static SymbolicResult EvaluateCauchyRiemann(ExpressionNode expression)
    {
        if (!TryCall(expression, "cxcr", CauchyRiemann, 2, 4, out var call, out var failure)) return failure!;
        if (call.Arguments.Length == 3) return SymbolicResult.Failed("A point is given as two rational numbers, the real and imaginary parts.", CauchyRiemann);
        if (call.Arguments[1] is not SymbolExpression zSymbol) return SymbolicResult.Failed("The second argument must be the variable name.", CauchyRiemann);
        var z = zSymbol.Name;
        var conj = Ex.Sym(ConjugateName);
        // abs(u) is sqrt(u * conj(u)), which depends on conj(z) and so is not holomorphic; the conjugate of u swaps z for conj(z).
        var source = Rewrite(call.Arguments[0], z, n => n is FunctionExpression { Name: "abs", Arguments.Length: 1 } ab
            ? Ex.Fn("sqrt", Ex.Mul(ab.Arguments[0], Ex.Substitute(ab.Arguments[0], z, Ex.Fn("conj", zSymbol)))) : n is FunctionExpression { Name: "conj", Arguments: [FunctionExpression { Name: "conj", Arguments: [var inner] }] } ? inner : null) ?? call.Arguments[0];
        // conj(z) becomes an independent variable; re and im are written through z and conj(z). Anything else that mentions conj stays unsupported.
        ExpressionNode? rewritten;
        try { rewritten = Rewrite(source, z, n => n switch
        {
            FunctionExpression { Name: "conj", Arguments.Length: 1 } c when c.Arguments[0] is SymbolExpression s && s.Name == z => conj,
            FunctionExpression { Name: "conj" } => throw new Unsupported("conj is supported only applied directly to the variable."),
            FunctionExpression { Name: "re", Arguments.Length: 1 } r when r.Arguments[0] is SymbolExpression s && s.Name == z => Ex.Div(Ex.Add(zSymbol, conj), Ex.Int(2)),
            FunctionExpression { Name: "im", Arguments.Length: 1 } m when m.Arguments[0] is SymbolExpression s && s.Name == z => Ex.Div(Ex.Sub(zSymbol, conj), Ex.Mul(Ex.Int(2), Ex.Sym("i"))),
            FunctionExpression { Name: "re" or "im" } => throw new Unsupported("re and im are supported only applied directly to the variable."),
            SymbolExpression s when s.Name == ConjugateName || s.Name == ImaginaryName => throw new Unsupported("That symbol name is reserved."),
            _ => null
        }); }
        catch (Unsupported u) { return SymbolicResult.Failed(u.Message, CauchyRiemann); }
        if (rewritten is null) return SymbolicResult.Failed("The expression could not be rewritten.", CauchyRiemann);
        var differentiator = new CalculusDifferentiator();
        var dbar = differentiator.Differentiate(rewritten, ConjugateName);
        var dz = differentiator.Differentiate(rewritten, z);
        if (!dbar.IsExact || dbar.Expression is null || !dz.IsExact || dz.Expression is null)
            return SymbolicResult.Failed("The expression contains a form with no differentiation rule, so holomorphy cannot be decided.", CauchyRiemann);
        var dbarSimple = Ex.SimplifyKeeping(dbar.Expression, []);
        var dzSimple = Ex.SimplifyKeeping(dz.Expression, []);

        if (call.Arguments.Length == 4)
        {
            if (!Ex.TryRational(call.Arguments[2], out var a) || !Ex.TryRational(call.Arguments[3], out var b))
                return SymbolicResult.Failed("The point must be given by rational real and imaginary parts.", CauchyRiemann);
            var env = new Dictionary<string, ComplexRational> { [z] = new(a, b), [ConjugateName] = new(a, -b) };
            try
            {
                var wirtinger = EvalComplex(dbarSimple, env);
                if (wirtinger.Re != Rational.Zero || wirtinger.Im != Rational.Zero)
                    return SymbolicResult.Evaluated(Ex.Fn("vector", Ex.Sym("not_differentiable_at_point"), Ex.Sym("none")), CauchyRiemann) with { Rules = ["wirtinger-derivative-with-respect-to-conj(z)-is-nonzero-at-the-point"] };
                return SymbolicResult.Evaluated(Ex.Fn("vector", Ex.Sym("differentiable_at_point"), ComplexValue(EvalComplex(dzSimple, env))), CauchyRiemann)
                    with { Rules = ["wirtinger-derivative-with-respect-to-conj(z)-vanishes-at-the-point", "derivative-is-the-wirtinger-derivative-with-respect-to-z"] };
            }
            catch (DivideByZeroException) { return SymbolicResult.Failed("The expression has a pole at this point, so it has no derivative there and the Cauchy-Riemann equations do not apply.", CauchyRiemann); }
            catch (Unsupported u) { return SymbolicResult.Failed(u.Message, CauchyRiemann); }
        }

        var holomorphic = Ex.IsZero(dbarSimple) || RationalFunctionIdentity.IsIdenticallyZero(Ex.Substitute(dbarSimple, "i", Ex.Sym(ImaginaryName))) == true;
        if (holomorphic)
        {
            return SymbolicResult.Evaluated(Ex.Fn("vector", Ex.Sym("holomorphic"), dzSimple), CauchyRiemann)
                with { Rules = ["wirtinger-derivative-with-respect-to-conj(z)-is-identically-zero", "cauchy-riemann-equations-hold-on-the-domain"] };
        }
        // A symbolic nonzero is confirmed with exact values at sample points before it is reported, so a failure of the rename never produces a false verdict.
        foreach (var (a, b) in new[] { (2, 1), (1, 3), (-2, 5), (3, -2) })
        {
            var env = new Dictionary<string, ComplexRational> { [z] = new(new Rational(a, 1), new Rational(b, 1)), [ConjugateName] = new(new Rational(a, 1), new Rational(-b, 1)) };
            try
            {
                var value = EvalComplex(dbarSimple, env);
                if (value.Re != Rational.Zero || value.Im != Rational.Zero)
                    return SymbolicResult.Evaluated(Ex.Fn("vector", Ex.Sym("not_holomorphic"), Ex.Sym("none")), CauchyRiemann)
                        with { Rules = ["wirtinger-derivative-with-respect-to-conj(z)-is-nonzero-so-the-cauchy-riemann-equations-fail"] };
            }
            catch (Exception ex) when (ex is DivideByZeroException or Unsupported)
            {
                try
                {
                    var numeric = EvalDouble(dbarSimple, new Dictionary<string, Complex> { [z] = new(a, b), [ConjugateName] = new(a, -b) });
                    if (double.IsFinite(numeric.Real) && double.IsFinite(numeric.Imaginary) && Complex.Abs(numeric) > 1e-9)
                        return SymbolicResult.Evaluated(Ex.Fn("vector", Ex.Sym("not_holomorphic"), Ex.Sym("none")), CauchyRiemann)
                            with { Rules = ["wirtinger-derivative-with-respect-to-conj(z)-is-nonzero-so-the-cauchy-riemann-equations-fail"] };
                }
                catch (Unsupported) { }
            }
        }
        return SymbolicResult.Failed("Holomorphy could not be decided for this expression.", CauchyRiemann);
    }

    // ---- Laurent series and isolated singularities ----------------------------------------------------------------------------------

    private const int MaxOrder = 24;

    private sealed class EssentialSignal : Exception;
    private sealed class Undecidable(string message) : Exception(message);

    /// <summary>A Laurent series with exact rational coefficients. Exponents Val to End-1 are known and every coefficient below Val is zero.</summary>
    private sealed class Laurent
    {
        private Laurent(int val, int end, Rational[] coefficients)
        {
            var start = 0;
            while (start < coefficients.Length && coefficients[start] == Rational.Zero) start++;
            End = end;
            if (start == coefficients.Length)
            {
                Val = end;
                C = [];
                return;
            }
            Val = val + start;
            C = coefficients[start..];
        }

        internal static Rational[] Zeros(int count) => [.. Enumerable.Repeat(Rational.Zero, Math.Max(count, 0))];

        internal int Val { get; }
        internal int End { get; }
        internal Rational[] C { get; }
        internal bool IsZero => C.Length == 0;

        internal static Laurent Create(int val, int end, Rational[] coefficients) => new(val, end, coefficients);
        internal static Laurent Constant(Rational value) => new(0, MaxOrder, [value, .. Zeros(MaxOrder - 1)]);
        internal static Laurent Variable(Rational point) => new(0, MaxOrder, [point, Rational.One, .. Zeros(MaxOrder - 2)]);

        private Rational At(int exponent) => exponent >= Val && exponent < End ? C[exponent - Val] : Rational.Zero;

        internal Laurent Plus(Laurent other)
        {
            var low = IsZero ? other.Val : other.IsZero ? Val : Math.Min(Val, other.Val);
            var end = Math.Min(End, other.End);
            if (end < low) end = low;
            var terms = Zeros(end - low);
            for (var e = low; e < end; e++) terms[e - low] = At(e) + other.At(e);
            return new(low, end, terms);
        }

        internal Laurent Negated() => new(Val, End, C.Select(static c => -c).ToArray());

        internal Laurent Times(Laurent other)
        {
            var low = Val + other.Val;
            var end = Math.Min(End + other.Val, other.End + Val);
            if (IsZero || other.IsZero) return new(end, end, []);
            var length = Math.Max(end - low, 0);
            var terms = Zeros(length);
            for (var n = 0; n < length; n++)
            {
                var sum = Rational.Zero;
                for (var i = 0; i <= n && i < C.Length; i++)
                    if (n - i < other.C.Length) sum += C[i] * other.C[n - i];
                terms[n] = sum;
            }
            return new(low, low + length, terms);
        }

        internal Laurent Inverse()
        {
            if (IsZero) throw new Undecidable("A denominator is zero through the computed order, so the singularity cannot be classified.");
            var length = C.Length;
            var inverse = Zeros(length);
            inverse[0] = Rational.One / C[0];
            for (var n = 1; n < length; n++)
            {
                var sum = Rational.Zero;
                for (var k = 1; k <= n; k++) sum += C[k] * inverse[n - k];
                inverse[n] = -sum * inverse[0];
            }
            return new(-Val, -Val + length, inverse);
        }

        internal Laurent Truncated(int end) => end >= End ? this : new(Val, end, C.Take(Math.Max(end - Val, 0)).ToArray());
    }

    private static Laurent Power(Laurent b, int exponent)
    {
        var result = Laurent.Constant(Rational.One);
        for (var k = 0; k < Math.Abs(exponent); k++) result = result.Times(b);
        return exponent < 0 ? result.Inverse() : result;
    }

    private static Laurent Transcendental(string name, Laurent g)
    {
        if (!g.IsZero && g.Val < 0) throw new EssentialSignal();
        if (!g.IsZero && g.Val == 0) throw new Undecidable("The argument of " + name + " does not vanish at the point, so its value is not rational and the series is not computed.");
        var end = Math.Min(g.End, MaxOrder);
        var sum = Laurent.Create(0, end, Laurent.Zeros(end));
        var term = Laurent.Constant(Rational.One).Truncated(end);
        var factorial = BigInteger.One;
        var powerOfG = term;
        for (var k = 0; k <= end + 1; k++)
        {
            if (k > 0) { powerOfG = powerOfG.Times(g).Truncated(end); factorial *= k; }
            if (powerOfG.IsZero && k > 0) break;
            var coefficient = name switch
            {
                "exp" => Rational.One,
                "sin" => k % 2 == 1 ? (k % 4 == 1 ? Rational.One : -Rational.One) : Rational.Zero,
                _ => k % 2 == 0 ? (k % 4 == 0 ? Rational.One : -Rational.One) : Rational.Zero
            };
            if (coefficient == Rational.Zero) continue;
            sum = sum.Plus(Scaled(powerOfG, coefficient / new Rational(factorial, BigInteger.One)));
        }
        return sum.Truncated(end);
    }

    private static Laurent Scaled(Laurent s, Rational factor) => s.Times(Laurent.Constant(factor));

    private static Laurent ParseSeries(ExpressionNode node, string variable, Rational point, ref bool vanishingDenominator)
    {
        if (Ex.TryRational(node, out var number)) return Laurent.Constant(number);
        switch (node)
        {
            case SymbolExpression s when s.Name == variable: return Laurent.Variable(point);
            case SymbolExpression s: throw new Undecidable($"The symbol {s.Name} is not the variable and is not a number.");
            case UnaryExpression { Operator: "-" } negation: return ParseSeries(negation.Operand, variable, point, ref vanishingDenominator).Negated();
            case UnaryExpression { Operator: "+" } plus: return ParseSeries(plus.Operand, variable, point, ref vanishingDenominator);
            case BinaryExpression { Operator: "+" } sum:
                return ParseSeries(sum.Left, variable, point, ref vanishingDenominator).Plus(ParseSeries(sum.Right, variable, point, ref vanishingDenominator));
            case BinaryExpression { Operator: "-" } difference:
                return ParseSeries(difference.Left, variable, point, ref vanishingDenominator).Plus(ParseSeries(difference.Right, variable, point, ref vanishingDenominator).Negated());
            case BinaryExpression { Operator: "*" } product:
                return ParseSeries(product.Left, variable, point, ref vanishingDenominator).Times(ParseSeries(product.Right, variable, point, ref vanishingDenominator));
            case BinaryExpression { Operator: "/" } quotient:
                {
                    var numerator = ParseSeries(quotient.Left, variable, point, ref vanishingDenominator);
                    var denominator = ParseSeries(quotient.Right, variable, point, ref vanishingDenominator);
                    if (denominator.IsZero) throw new Undecidable("A denominator is zero through the computed order, so the singularity cannot be classified.");
                    if (denominator.Val > 0) vanishingDenominator = true;
                    return numerator.Times(denominator.Inverse());
                }
            case BinaryExpression { Operator: "^", Left: NamedConstantExpression { Name: "e" } } exponential:
                return Transcendental("exp", ParseSeries(exponential.Right, variable, point, ref vanishingDenominator));
            case BinaryExpression { Operator: "^" } power when Ex.TryRational(power.Right, out var e) && e.Denominator.IsOne && BigInteger.Abs(e.Numerator) <= 48:
                {
                    var b = ParseSeries(power.Left, variable, point, ref vanishingDenominator);
                    if (e.Numerator.Sign < 0 && b.Val > 0) vanishingDenominator = true;
                    return Power(b, (int)e.Numerator);
                }
            case FunctionExpression { Name: "exp" or "sin" or "cos", Arguments.Length: 1 } f:
                return Transcendental(f.Name, ParseSeries(f.Arguments[0], variable, point, ref vanishingDenominator));
            default: throw new Undecidable("Only rational numbers, the variable, + - * /, integer powers and exp, sin, cos of such expressions are supported.");
        }
    }

    private static void Flatten(ExpressionNode node, bool inverted, List<(ExpressionNode Node, bool Inverted)> factors)
    {
        switch (node)
        {
            case UnaryExpression { Operator: "-" } negation: Flatten(negation.Operand, inverted, factors); break;
            case BinaryExpression { Operator: "*" } product: Flatten(product.Left, inverted, factors); Flatten(product.Right, inverted, factors); break;
            case BinaryExpression { Operator: "/" } quotient: Flatten(quotient.Left, inverted, factors); Flatten(quotient.Right, !inverted, factors); break;
            default: factors.Add((node, inverted)); break;
        }
    }

    /// <summary>A reason when a sin or cos of a function with a pole divides the expression: its zeros accumulate at the point, so the point is a limit of poles and not an isolated singularity.</summary>
    private static string? AccumulatingPolesReason(ExpressionNode expression, string variable, Rational point)
    {
        var factors = new List<(ExpressionNode Node, bool Inverted)>();
        Flatten(expression, false, factors);
        foreach (var (node, inverted) in factors)
        {
            if (!inverted || node is not FunctionExpression { Name: "sin" or "cos", Arguments.Length: 1 } f) continue;
            var flag = false;
            try
            {
                var g = ParseSeries(f.Arguments[0], variable, point, ref flag);
                if (!g.IsZero && g.Val < 0)
                    return "The point is not an isolated singularity: the zeros of the sin or cos in the denominator accumulate there, so every neighbourhood contains other poles.";
            }
            catch (Exception ex) when (ex is Undecidable or EssentialSignal) { }
        }
        return null;
    }

    /// <summary>A sum with exactly one essential term and every other term meromorphic at the point (a finite principal part) is essential, because the extra terms cannot cancel the infinite principal part.</summary>
    private static bool IsEssentialPlusMeromorphic(ExpressionNode expression, string variable, Rational point)
    {
        var terms = new List<ExpressionNode>();
        void Collect(ExpressionNode node)
        {
            switch (node)
            {
                case BinaryExpression { Operator: "+" } sum: Collect(sum.Left); Collect(sum.Right); break;
                case BinaryExpression { Operator: "-" } difference: Collect(difference.Left); Collect(difference.Right); break;
                case UnaryExpression { Operator: "-" } negated: Collect(negated.Operand); break;
                default: terms.Add(node); break;
            }
        }
        Collect(expression);
        if (terms.Count < 2) return false;
        var essential = 0;
        foreach (var term in terms)
        {
            var flag = false;
            try
            {
                var s = ParseSeries(term, variable, point, ref flag);
                if (s.IsZero) return false;
            }
            catch (EssentialSignal)
            {
                if (!IsEssential(term, variable, point)) return false;
                essential++;
            }
            catch (Undecidable) { return false; }
        }
        return essential == 1;
    }

    private static bool IsEssential(ExpressionNode expression, string variable, Rational point)
    {
        var factors = new List<(ExpressionNode Node, bool Inverted)>();
        Flatten(expression, false, factors);
        var polar = 0;
        foreach (var (node, inverted) in factors)
        {
            string? name = null;
            ExpressionNode? argument = null;
            if (node is FunctionExpression { Name: "exp" or "sin" or "cos", Arguments.Length: 1 } f) (name, argument) = (f.Name, f.Arguments[0]);
            else if (node is BinaryExpression { Operator: "^", Left: NamedConstantExpression { Name: "e" } } e) (name, argument) = ("exp", e.Right);
            if (name is not null)
            {
                var flag = false;
                Laurent g;
                try { g = ParseSeries(argument!, variable, point, ref flag); }
                catch (Undecidable) { return false; }
                if (!g.IsZero && g.Val < 0)
                {
                    if (inverted && name != "exp") return false;
                    polar++;
                    continue;
                }
            }
            var unused = false;
            try { var s = ParseSeries(node, variable, point, ref unused); if (s.IsZero) return false; }
            catch (Exception ex) when (ex is Undecidable or EssentialSignal) { return false; }
        }
        return polar == 1;
    }

    /// <summary>The finite limit at a rational real point when the Laurent series has no negative power there; false for a pole or an undecidable series.</summary>
    private static bool TryLaurentLimit(ExpressionNode expression, string variable, Rational point, out Rational limit)
    {
        limit = Rational.Zero;
        var vanishing = false;
        try
        {
            var series = ParseSeries(expression, variable, point, ref vanishing);
            if (series.IsZero || series.Val < 0) return false;
            limit = series.Val == 0 ? series.C[0] : Rational.Zero;
            return true;
        }
        catch (Exception ex) when (ex is EssentialSignal or Undecidable) { return false; }
    }

    /// <summary>The residue at a rational point read from the exact Laurent series, for sin, cos, exp and rational combinations that are not essential there. False with a reason when the series cannot decide.</summary>
    internal static bool TryLaurentResidue(ExpressionNode expression, string variable, Rational point, out Rational residue, out string reason)
    {
        residue = Rational.Zero;
        reason = "";
        var vanishing = false;
        try
        {
            var series = ParseSeries(expression, variable, point, ref vanishing);
            if (series.IsZero) { reason = "The function vanishes through the series order here, so the residue cannot be read."; return false; }
            var index = -1 - series.Val;
            if (index >= 0 && series.Val + series.C.Length <= -1) { reason = "The series is not known far enough to reach the 1/z coefficient."; return false; }
            residue = index >= 0 && index < series.C.Length ? series.C[index] : Rational.Zero;
            return true;
        }
        catch (EssentialSignal) { reason = "The function has an essential singularity here (an exp, sin or cos of a pole), whose residue needs an infinite series and is not supported."; return false; }
        catch (Undecidable u) { reason = u.Message; return false; }
    }

    /// <summary>A reason string when the expression has a multivalued root, logarithm or fractional power of the variable, whose branch point is not an isolated singularity and has no residue.</summary>
    internal static string? BranchPointReason(ExpressionNode expression, string variable)
    {
        foreach (var node in expression.TraversePreOrder())
        {
            var branch = node switch
            {
                FunctionExpression { Name: "sqrt" or "cbrt" or "ln" or "log" or "root" or "arg" } f => f.Arguments.Any(a => Ex.Mentions(a, variable)),
                BinaryExpression { Operator: "^" } p => Ex.Mentions(p.Left, variable) && Ex.TryRational(p.Right, out var e) && e.Denominator != 1,
                _ => false
            };
            if (branch) return "The function has a branch point (a root, logarithm or fractional power of the variable), so the point is not an isolated singularity and a residue or Laurent classification does not exist.";
        }
        return null;
    }

    private static SymbolicResult EvaluateSingularity(ExpressionNode expression)
    {
        if (!TryCall(expression, "cxsing", Singularity, 3, 3, out var call, out var failure)) return failure!;
        if (call.Arguments[1] is not SymbolExpression z) return SymbolicResult.Failed("The second argument must be the variable name.", Singularity);
        if (!Ex.TryRational(call.Arguments[2], out var point)) return SymbolicResult.Failed("The point must be a rational real number.", Singularity);
        if (BranchPointReason(call.Arguments[0], z.Name) is { } branch) return SymbolicResult.Failed(branch, Singularity);
        var vanishing = false;
        try
        {
            var series = ParseSeries(call.Arguments[0], z.Name, point, ref vanishing);
            if (series.IsZero) return SymbolicResult.Failed($"The function vanishes through order {MaxOrder} at this point, so its behaviour cannot be classified.", Singularity);
            if (series.Val < 0)
                return SymbolicResult.Evaluated(Ex.Fn("vector", Ex.Sym("pole"), Ex.Int(-series.Val), Ex.Rat(series.C[0])), Singularity)
                    with { Rules = ["exact-laurent-series", "result-is-vector-kind-order-coefficient", "pole-value-is-the-leading-laurent-coefficient"] };
            var kind = vanishing ? "removable" : "regular";
            var value = series.Val == 0 ? series.C[0] : Rational.Zero;
            return SymbolicResult.Evaluated(Ex.Fn("vector", Ex.Sym(kind), Ex.Int(series.Val), Ex.Rat(value)), Singularity)
                with { Rules = ["exact-laurent-series", "result-is-vector-kind-order-coefficient", "order-is-the-multiplicity-of-the-zero-of-the-extension", "removable-value-is-the-limit"] };
        }
        catch (EssentialSignal)
        {
            if (IsEssential(call.Arguments[0], z.Name, point))
                return SymbolicResult.Evaluated(Ex.Fn("vector", Ex.Sym("essential"), Ex.Sym("none"), Ex.Sym("none")), Singularity)
                    with { Rules = ["exp-or-sin-or-cos-of-a-function-with-a-pole-times-a-nonzero-meromorphic-factor", "result-is-vector-kind-order-coefficient"] };
            if (IsEssentialPlusMeromorphic(call.Arguments[0], z.Name, point))
                return SymbolicResult.Evaluated(Ex.Fn("vector", Ex.Sym("essential"), Ex.Sym("none"), Ex.Sym("none")), Singularity)
                    with { Rules = ["one-essential-term-plus-terms-with-finite-laurent-principal-parts", "result-is-vector-kind-order-coefficient"] };
            if (AccumulatingPolesReason(call.Arguments[0], z.Name, point) is { } accumulating) return SymbolicResult.Failed(accumulating, Singularity);
            return SymbolicResult.Failed("The expression has an essential-looking term inside a sum or other combination whose classification is not supported.", Singularity);
        }
        catch (Undecidable u) { return SymbolicResult.Failed(u.Message, Singularity); }
    }

    // ---- Moebius maps ---------------------------------------------------------------------------------------------------------------

    private static SymbolicResult EvaluateMobius(ExpressionNode expression)
    {
        if (!TryCall(expression, "cxmobius", Mobius, 4, 4, out var call, out var failure)) return failure!;
        if (!Ex.TryRational(call.Arguments[0], out var a) || !Ex.TryRational(call.Arguments[1], out var b) || !Ex.TryRational(call.Arguments[2], out var c) || !Ex.TryRational(call.Arguments[3], out var d))
            return SymbolicResult.Failed("The four coefficients must be real rational numbers.", Mobius);
        if (a * d - b * c == Rational.Zero) return SymbolicResult.Failed("The determinant a d - b c is zero, so the map is constant and has no inverse.", Mobius);
        var w = Ex.Sym("w");
        var inverse = Ex.Div(Ex.Sub(Ex.Mul(Ex.Rat(d), w), Ex.Rat(b)), Ex.Add(Ex.Mul(Ex.Rat(-c), w), Ex.Rat(a)));
        var infinity = Ex.Sym("infinity");
        var pole = c == Rational.Zero ? infinity : Ex.Rat(-d / c);
        var image = c == Rational.Zero ? infinity : Ex.Rat(a / c);
        return SymbolicResult.Evaluated(Ex.Fn("vector", Ex.SimplifyKeeping(inverse, []), pole, image), Mobius)
            with { Rules = ["result-is-vector-inverse-in-w-pole-image-of-infinity", "extended-plane-point-at-infinity-is-the-symbol-infinity", "the-inverse-has-determinant-a-d-minus-b-c"] };
    }
}
