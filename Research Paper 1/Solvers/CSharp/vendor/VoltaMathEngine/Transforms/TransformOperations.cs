using System.Collections.Immutable;
using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Transforms;

/// <summary>How the discrete Fourier transform is scaled. The forward sign is always the negative exponent, X_k = sum x_j exp(-2 pi i j k / N).</summary>
public enum DftNormalization
{
    /// <summary>No factor on the forward transform.</summary>
    None,
    /// <summary>A factor 1/sqrt(N) so the transform preserves the Euclidean norm.</summary>
    Unitary
}

public sealed record TransformSettings(DftNormalization Normalization)
{
    public static TransformSettings Default { get; } = new(DftNormalization.None);

    private static TransformSettings _active = Default;

    public static TransformSettings Active
    {
        get => Volatile.Read(ref _active);
        set
        {
            ArgumentNullException.ThrowIfNull(value);
            if (!Enum.IsDefined(value.Normalization)) throw new ArgumentException("Unknown normalization.", nameof(value));
            Volatile.Write(ref _active, value);
        }
    }
}

/// <summary>
/// Laplace transforms, residues, circle contour integrals, discrete Fourier transforms, convolution and complex polar forms. Exact results are
/// limited to the families the exact machinery covers and anything else is refused with the reason, not approximated.
/// </summary>
public static class TransformOperations
{
    public const string Laplace = "laplace-transform";
    public const string InverseLaplace = "inverse-laplace-transform";
    public const string Residue = "residue";
    public const string CircleContour = "contour-integral-circle";
    public const string Dft = "dft";
    public const string Fft = "fft";
    public const string Convolution = "convolution";
    public const string ContinuousConvolution = "convolution-continuous";
    public const string ComplexPolar = "complex-polar";
    public const string ComplexRoots = "complex-roots";

    public static readonly ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =
    [
        (Laplace, "Laplace transform of a sum of terms c t^n exp(a t) sin(b t) or cos(b t), with its region of convergence", (e, _) => EvaluateLaplace(e)),
        (InverseLaplace, "Inverse Laplace transform of a proper rational function by partial fractions, checked against the forward integral", (e, _) => EvaluateInverseLaplace(e)),
        (Residue, "Residue of a rational function at a rational point", (e, _) => EvaluateResidue(e)),
        (CircleContour, "Counterclockwise contour integral of a rational function around a circle by the residue theorem", (e, _) => EvaluateContour(e)),
        (Dft, "Discrete Fourier transform by direct summation, real or complex input", (e, _) => EvaluateTransform(e, "dft", Dft, false)),
        (Fft, "Fast Fourier transform for a power-of-two length, checked against the direct sum", (e, _) => EvaluateTransform(e, "fft", Fft, true)),
        (Convolution, "Exact discrete convolution of two lists", (e, _) => EvaluateConvolution(e)),
        (ContinuousConvolution, "Causal convolution integral of f and g over 0..t, computed as the inverse Laplace transform of the product of the transforms", (e, _) => EvaluateContinuousConvolution(e)),
        (ComplexPolar, "Modulus and principal argument of a + b i", (e, _) => EvaluatePolar(e)),
        (ComplexRoots, "Every n-th root of a + b i, principal root first", (e, _) => EvaluateRoots(e)),
        .. ComplexAnalysisOperations.All,
        .. Laurent.LaurentOperations.All,
        .. Laurent.ResidueIntegralOperations.All,
        .. Conformal.ConformalOperations.All,
        .. SeriesTransformOperations.All,
        .. Distributions.DistributionOperations.All,
        .. Distributions.Products.ProductOperations.All
    ];

    private static readonly HashSet<string> CallNames = new(
        ["laplace", "invlaplace", "residue", "contourcircle", "dft", "fft", "convolve", "convcont", "complexpolar", "complexroots", .. ComplexAnalysisOperations.CallNames, .. Laurent.LaurentOperations.CallNames, .. Laurent.ResidueIntegralOperations.CallNames, .. Conformal.ConformalOperations.CallNames, .. SeriesTransformOperations.CallNames, .. Distributions.DistributionOperations.CallNames, .. Distributions.Products.ProductOperations.CallNames],
        StringComparer.Ordinal);

    public static bool IsTransformCall(string name) => CallNames.Contains(name);

    private static bool TryCall(ExpressionNode e, string name, string operation, int count, out FunctionExpression call, out SymbolicResult? failure)
    {
        if (e is FunctionExpression f && f.Name == name && f.Arguments.Length == count) { call = f; failure = null; return true; }
        call = null!;
        failure = SymbolicResult.Failed($"The {operation} operation expects {name} with {count} arguments.", operation);
        return false;
    }

    private static bool TryNumber(ExpressionNode node, out double value)
    {
        value = double.NaN;
        if (!DoubleFunction.TryCompile(node, "\u0001", out var f, out _)) return false;
        try { value = f(0); } catch (Exception) { return false; }
        return double.IsFinite(value);
    }

    private static ExpressionNode Num(double v) => NumericalOperations.Number(v);

    private static ExpressionNode Pair(double re, double im) => Ex.Fn("vector", Num(re), Num(im));

    /// <summary>Floating point leaves 1e-16 residue in transform output (-2.0000000000000004, 3e-16 for 0). Parts within 1e-12 of the largest part snap to the nearest whole number.</summary>
    private static ExpressionNode[] CleanPairs(IReadOnlyList<(double Re, double Im)> values)
    {
        var scale = values.Count == 0 ? 0 : values.Max(static v => Math.Max(Math.Abs(v.Re), Math.Abs(v.Im)));
        double Snap(double part)
        {
            if (!double.IsFinite(part) || scale == 0) return part;
            var tolerance = 1e-12 * scale;
            if (Math.Abs(part) < tolerance) return 0;
            var nearest = Math.Round(part);
            return Math.Abs(part - nearest) < tolerance ? nearest : part;
        }
        return values.Select(v => Pair(Snap(v.Re), Snap(v.Im))).ToArray();
    }

    // ---- Laplace --------------------------------------------------------------------------------------------------------------------

    private enum Trig { None, Sin, Cos }

    private sealed record Term(Rational Coefficient, int Power, Rational Exponent, Trig Trig, Rational Frequency);

    private static SymbolicResult EvaluateLaplace(ExpressionNode expression)
    {
        if (!TryCall(expression, "laplace", Laplace, 3, out var call, out var failure)) return failure!;
        if (call.Arguments[1] is not SymbolExpression t || call.Arguments[2] is not SymbolExpression s || t.Name == s.Name)
            return SymbolicResult.Failed("The second and third arguments must be two distinct names (time, then transform variable).", Laplace);
        var terms = Decompose(call.Arguments[0], t.Name);
        if (terms is null) return EvaluateSymbolicLaplace(call.Arguments[0], t.Name, s.Name);
        if (terms.Count == 0) return SymbolicResult.Evaluated(Ex.Int(0), Laplace);
        ExpressionNode? total = null;
        var abscissa = terms.Max(x => x.Exponent);
        foreach (var term in terms)
        {
            var piece = TermTransform(term, s.Name);
            total = total is null ? piece : Ex.Add(total, piece);
        }
        var condition = new BinaryExpression(">", Ex.Sym(s.Name), Ex.Rat(abscissa));
        var result = SymbolicResult.Conditional(total!, new Dictionary<string, string>(), Laplace, [condition]) with { Rules = ["laplace-table-one-sided"] };
        var verified = VerifyLaplace(call.Arguments[0], t.Name, total!, s.Name, abscissa.ToDouble());
        if (verified == false) return SymbolicResult.Failed("The closed form did not match the numerical transform integral, so it is not returned.", Laplace);
        return verified == true ? result with { Rules = [.. result.AppliedRules, "verified-by-numerical-transform"] } : result;
    }

    /// <summary>The same table with parameters free of t and s (a, k, omega...), taken to be real: each exponential contributes the condition s &gt; a, and the closed form is checked numerically at sample parameter values.</summary>
    private static SymbolicResult EvaluateSymbolicLaplace(ExpressionNode function, string t, string s)
    {
        if (!SymbolicLaplace.TryTransform(function, t, s, out var total, out var abscissas))
            return SymbolicResult.Failed("Only sums of c t^p exp(a t), c t^p exp(a t) sin(b t + p) and c t^p exp(a t) cos(b t + p) (p a rational above -1, or a quotient by t whose 1/t part cancels at t = 0), with parameters that do not depend on t or s, are supported. Nothing is guessed for other forms.", Laplace);
        if (Ex.IsZero(total)) return SymbolicResult.Evaluated(Ex.Int(0), Laplace);
        var conditions = abscissas.Select(a => (ExpressionNode)new BinaryExpression(">", Ex.Sym(s), a)).ToList();
        var result = SymbolicResult.Conditional(total, new Dictionary<string, string>(), Laplace, conditions) with { Rules = ["laplace-table-one-sided", "parameters-assumed-real"] };
        var verified = SymbolicLaplace.Verify(function, total, t, s, abscissas);
        if (verified == false) return SymbolicResult.Failed("The closed form did not match the numerical transform integral at sample parameter values, so it is not returned.", Laplace);
        return verified == true ? result with { Rules = [.. result.AppliedRules, "verified-by-numerical-transform"] } : result;
    }

    private static List<Term>? Decompose(ExpressionNode node, string t)
    {
        switch (node)
        {
            case UnaryExpression { Operator: "-", Operand: var operand }:
                return Decompose(operand, t) is { } inner ? inner.Select(x => x with { Coefficient = -x.Coefficient }).ToList() : null;
            case BinaryExpression { Operator: "+" or "-" } sum:
                var l = Decompose(sum.Left, t);
                var r = Decompose(sum.Right, t);
                if (l is null || r is null) return null;
                if (sum.Operator == "-") r = r.Select(x => x with { Coefficient = -x.Coefficient }).ToList();
                return [.. l, .. r];
            case BinaryExpression { Operator: "*" } product:
                var a = Decompose(product.Left, t);
                var b = Decompose(product.Right, t);
                return a is null || b is null ? null : Multiply(a, b);
            case BinaryExpression { Operator: "/" } quotient when Ex.TryRational(quotient.Right, out var d) && d != Rational.Zero:
                return Decompose(quotient.Left, t) is { } numerator ? numerator.Select(x => x with { Coefficient = x.Coefficient / d }).ToList() : null;
            case BinaryExpression { Operator: "^" } power when Ex.TryRational(power.Right, out var k) && k.Denominator.IsOne && k.Numerator >= 0 && k.Numerator <= 8:
                if (power.Left is NamedConstantExpression { Name: "e" }) return null;
                var baseTerms = Decompose(power.Left, t);
                if (baseTerms is null) return null;
                var acc = new List<Term> { new(Rational.One, 0, Rational.Zero, Trig.None, Rational.Zero) };
                for (var i = 0; i < (int)k.Numerator; i++) { acc = Multiply(acc, baseTerms); if (acc is null) return null; }
                return acc;
            case BinaryExpression { Operator: "^", Left: NamedConstantExpression { Name: "e" } } exponential when RPoly.TryParse(exponential.Right, t, out var arg) && arg.Degree <= 1 && arg[0] == Rational.Zero:
                return [new(Rational.One, 0, arg[1], Trig.None, Rational.Zero)];
            case FunctionExpression { Name: "exp", Arguments.Length: 1 } exp when RPoly.TryParse(exp.Arguments[0], t, out var arg) && arg.Degree <= 1 && arg[0] == Rational.Zero:
                return [new(Rational.One, 0, arg[1], Trig.None, Rational.Zero)];
            case FunctionExpression { Name: "sin" or "cos", Arguments.Length: 1 } trig when RPoly.TryParse(trig.Arguments[0], t, out var arg) && arg.Degree == 1 && arg[0] == Rational.Zero:
                return [new(Rational.One, 0, Rational.Zero, trig.Name == "sin" ? Trig.Sin : Trig.Cos, arg[1])];
            case FunctionExpression { Name: "sinh" or "cosh", Arguments.Length: 1 } hyperbolic when RPoly.TryParse(hyperbolic.Arguments[0], t, out var harg) && harg.Degree == 1 && harg[0] == Rational.Zero:
                return [new(new Rational(1, 2), 0, harg[1], Trig.None, Rational.Zero), new(hyperbolic.Name == "sinh" ? new Rational(-1, 2) : new Rational(1, 2), 0, -harg[1], Trig.None, Rational.Zero)];
            case SymbolExpression { Name: var name } when name == t:
                return [new(Rational.One, 1, Rational.Zero, Trig.None, Rational.Zero)];
            default:
                return Ex.TryRational(node, out var constant) ? (constant == Rational.Zero ? [] : [new(constant, 0, Rational.Zero, Trig.None, Rational.Zero)]) : null;
        }
    }

    private static List<Term>? Multiply(List<Term> left, List<Term> right)
    {
        var result = new List<Term>();
        foreach (var x in left)
            foreach (var y in right)
            {
                if (x.Trig != Trig.None && y.Trig != Trig.None)
                {
                    foreach (var (trig, frequency, factor) in ProductToSum(x.Trig, x.Frequency, y.Trig, y.Frequency))
                    {
                        var coefficient = x.Coefficient * y.Coefficient * factor;
                        if (trig == Trig.Sin && frequency == Rational.Zero) continue;
                        result.Add(trig == Trig.Cos && frequency == Rational.Zero
                            ? new(coefficient, x.Power + y.Power, x.Exponent + y.Exponent, Trig.None, Rational.Zero)
                            : new(coefficient, x.Power + y.Power, x.Exponent + y.Exponent, trig, frequency));
                        if (result[^1].Power > 40) return null;
                    }
                    continue;
                }
                var trigTerm = x.Trig != Trig.None ? x : y;
                result.Add(new(x.Coefficient * y.Coefficient, x.Power + y.Power, x.Exponent + y.Exponent, trigTerm.Trig, trigTerm.Frequency));
                if (result[^1].Power > 40) return null;
            }
        return result;
    }

    /// <summary>sin and cos products as sums of sin and cos of the sum and difference frequencies; a negative frequency is folded into the sign (sin is odd, cos is even).</summary>
    private static IEnumerable<(Trig Trig, Rational Frequency, Rational Factor)> ProductToSum(Trig first, Rational a, Trig second, Rational b)
    {
        static (Trig, Rational, Rational) Fold(Trig kind, Rational frequency, Rational factor)
            => frequency < Rational.Zero ? (kind, -frequency, kind == Trig.Sin ? -factor : factor) : (kind, frequency, factor);
        var half = new Rational(1, 2);
        if (first == Trig.Sin && second == Trig.Sin) return [Fold(Trig.Cos, a - b, half), Fold(Trig.Cos, a + b, -half)];
        if (first == Trig.Cos && second == Trig.Cos) return [Fold(Trig.Cos, a - b, half), Fold(Trig.Cos, a + b, half)];
        var (sinFreq, cosFreq) = first == Trig.Sin ? (a, b) : (b, a);
        return [Fold(Trig.Sin, sinFreq + cosFreq, half), Fold(Trig.Sin, sinFreq - cosFreq, half)];
    }

    private static ExpressionNode TermTransform(Term term, string s)
    {
        var u = new RPoly([-term.Exponent, Rational.One]);
        var factorial = Rational.One;
        for (var i = 2; i <= term.Power; i++) factorial *= new Rational(i, 1);
        var scale = term.Coefficient * factorial;
        if (term.Trig == Trig.None)
            return Ex.Div(Ex.Rat(scale), Ex.Pow(u.ToExpression(s), term.Power + 1));
        // (u + i b)^(n+1) as a real and an imaginary polynomial.
        var (re, im) = (RPoly.One, RPoly.Zero);
        var ib = RPoly.Const(term.Frequency);
        for (var i = 0; i < term.Power + 1; i++) (re, im) = (re.Mul(u).Sub(im.Mul(ib)), re.Mul(ib).Add(im.Mul(u)));
        var numerator = term.Trig == Trig.Sin ? im : re;
        var denominator = u.Mul(u).Add(ib.Mul(ib)).Pow(term.Power + 1);
        return Ex.Div(numerator.Scale(scale).ToExpression(s), denominator.ToExpression(s));
    }

    /// <summary>Compares a closed-form transform to a numerical integral of exp(-s t) f(t) at a point past the abscissa. Null when the check cannot be run.</summary>
    private static bool? VerifyLaplace(ExpressionNode timeFunction, string t, ExpressionNode transform, string s, double abscissa)
    {
        var sample = abscissa + 2.0;
        if (!DoubleFunction.TryCompile(timeFunction, t, out var f, out _)) return null;
        if (!DoubleFunction.TryCompile(transform, s, out var g, out _)) return null;
        return CompareTransform(f, g, sample);
    }

    private static bool? CompareTransform(Func<double, double> f, Func<double, double> transform, double sample)
    {
        const double end = 30;
        const int intervals = 60_000;
        var h = end / intervals;
        double Integrand(double x) => f(x) * Math.Exp(-sample * x);
        double sum;
        double expected;
        try
        {
            sum = Integrand(0) + Integrand(end);
            for (var i = 1; i < intervals; i++) sum += Integrand(i * h) * (i % 2 == 1 ? 4 : 2);
            sum *= h / 3;
            expected = transform(sample);
        }
        catch (Exception) { return null; }
        if (!double.IsFinite(sum) || !double.IsFinite(expected)) return null;
        return Math.Abs(sum - expected) <= 1e-7 * Math.Max(1, Math.Abs(expected));
    }

    // ---- inverse Laplace ------------------------------------------------------------------------------------------------------------

    private static SymbolicResult EvaluateInverseLaplace(ExpressionNode expression)
    {
        if (!TryCall(expression, "invlaplace", InverseLaplace, 3, out var call, out var failure)) return failure!;
        if (call.Arguments[1] is not SymbolExpression s || call.Arguments[2] is not SymbolExpression t || s.Name == t.Name)
            return SymbolicResult.Failed("The second and third arguments must be two distinct names (transform variable, then time).", InverseLaplace);
        if (!RationalFunction.TryParse(call.Arguments[0], s.Name, out var function))
        {
            var fractional = InverseFractionalPowers(call.Arguments[0], s.Name, t.Name);
            return fractional ?? SymbolicResult.Failed("The transform must be a rational function of the variable with rational coefficients, or a sum of c / (s + d)^q with a positive rational q.", InverseLaplace);
        }
        if (!Calculus.PartialFractionDecomposition.TryDecompose(function.Numerator, function.Denominator, out var quotient, out var terms, out var reason))
            return SymbolicResult.Failed("No exact partial fractions: " + reason, InverseLaplace);
        if (!quotient.IsZero)
            return SymbolicResult.Failed("The transform is not proper, so its inverse contains impulse terms that this operation does not represent.", InverseLaplace);
        ExpressionNode? total = null;
        var abscissa = double.NegativeInfinity;
        var time = Ex.Sym(t.Name);
        foreach (var term in terms)
        {
            ExpressionNode piece;
            if (term.Factor.Degree == 1)
            {
                var pole = -term.Factor[0];
                var factorial = Rational.One;
                for (var i = 2; i < term.Power; i++) factorial *= new Rational(i, 1);
                var coefficient = term.Numerator[0] / factorial;
                piece = Ex.Mul(Ex.Rat(coefficient), Ex.Pow(time, term.Power - 1));
                if (pole != Rational.Zero) piece = Ex.Mul(piece, Ex.Fn("exp", Ex.Mul(Ex.Rat(pole), time)));
                abscissa = Math.Max(abscissa, pole.ToDouble());
            }
            else if (term.Factor.Degree == 2 && term.Power > 1 && term.Power <= 8 && RepeatedQuadraticInverse(term, time) is { } repeated)
            {
                piece = repeated.Piece;
                abscissa = Math.Max(abscissa, repeated.Abscissa);
            }
            else if (term.Factor.Degree == 2 && term.Power == 1)
            {
                var a = term.Factor[1] / new Rational(2, 1);
                var w2 = term.Factor[0] - a * a;
                var cosCoefficient = term.Numerator[1];
                var sineNumerator = term.Numerator[0] - term.Numerator[1] * a;
                var oscillating = w2 > Rational.Zero;
                var width = oscillating ? w2 : -w2;
                var root = ExactSqrt(width);
                var rootExpression = root ?? Ex.Fn("sqrt", Ex.Rat(width));
                var argument = Ex.Mul(rootExpression, time);
                var cosPart = Ex.Mul(Ex.Rat(cosCoefficient), Ex.Fn(oscillating ? "cos" : "cosh", argument));
                var sinPart = Ex.Mul(Ex.Div(Ex.Rat(sineNumerator), rootExpression), Ex.Fn(oscillating ? "sin" : "sinh", argument));
                piece = Ex.Mul(Ex.Add(cosPart, sinPart), Ex.Fn("exp", Ex.Mul(Ex.Rat(-a), time)));
                var rootValue = Math.Sqrt(width.ToDouble());
                var real = -a.ToDouble() + (oscillating ? 0 : rootValue);
                abscissa = Math.Max(abscissa, real);
            }
            else return SymbolicResult.Failed("A repeated quadratic factor is not supported by this operation. Nothing is guessed.", InverseLaplace);
            total = total is null ? piece : Ex.Add(total, piece);
        }
        if (total is null) return SymbolicResult.Evaluated(Ex.Int(0), InverseLaplace);
        var result = SymbolicResult.Evaluated(total, InverseLaplace) with { Rules = ["inverse-laplace-partial-fractions"] };
        var verified = DoubleFunction.TryCompile(total, t.Name, out var f, out _) && DoubleFunction.TryCompile(call.Arguments[0], s.Name, out var g, out _)
            ? CompareTransform(f, g, abscissa + 2.0) : null;
        if (verified == false) return SymbolicResult.Failed("The inverse did not reproduce the transform under numerical integration, so it is not returned.", InverseLaplace);
        return verified == true ? result with { Rules = [.. result.AppliedRules, "verified-by-numerical-transform"] } : result;
    }

    /// <summary>Sums of c / (s + d)^q (also written (s + d)^(-q) or 1/sqrt(s + d)) with a positive rational q and rational c and d: the inverse is c t^(q-1) exp(-d t) / Gamma(q).</summary>
    private static SymbolicResult? InverseFractionalPowers(ExpressionNode transform, string s, string t)
    {
        var terms = new List<(Rational C, Rational Q, Rational D)>();
        if (!CollectFractional(transform, s, Rational.One, terms) || terms.Count == 0) return null;
        ExpressionNode? total = null;
        var abscissa = double.NegativeInfinity;
        var time = Ex.Sym(t);
        foreach (var (c, q, d) in terms)
        {
            ExpressionNode piece = Ex.Div(Ex.Rat(c), SymbolicLaplace.GammaOf(q));
            if (q != Rational.One) piece = Ex.Mul(piece, new BinaryExpression("^", time, Ex.Rat(q - Rational.One)));
            if (d != Rational.Zero) piece = Ex.Mul(piece, Ex.Fn("exp", Ex.Mul(Ex.Rat(-d), time)));
            total = total is null ? piece : Ex.Add(total, piece);
            abscissa = Math.Max(abscissa, -d.ToDouble());
        }
        var result = SymbolicResult.Evaluated(total!, InverseLaplace) with { Rules = ["inverse-laplace-fractional-power-table"] };
        if (!DoubleFunction.TryCompile(total!, t, out var f, out _) || !DoubleFunction.TryCompile(transform, s, out var g, out _)) return result;
        // t = x^k, k the least common denominator of the q, removes the t^(q-1) singularities: int f(t) e^(-st) dt = int k x^(k-1) f(x^k) e^(-s x^k) dx.
        var sample = abscissa + 2.0;
        var order = SymbolicLaplace.RootOrder(terms.Select(x => x.Q));
        if (order > 24) return result;
        var end = Math.Pow(30.0, 1.0 / order);
        const int intervals = 60_000;
        var h = end / intervals;
        double Integrand(double x0)
        {
            var x = Math.Max(x0, 1e-7);
            var time0 = Math.Pow(x, order);
            return order * Math.Pow(x, order - 1) * f(time0) * Math.Exp(-sample * time0);
        }
        var sum = Integrand(0) + Integrand(end);
        for (var i = 1; i < intervals; i++) sum += Integrand(i * h) * (i % 2 == 1 ? 4 : 2);
        sum *= h / 3;
        var expected = g(sample);
        if (!double.IsFinite(sum) || !double.IsFinite(expected)) return result;
        if (Math.Abs(sum - expected) > 1e-7 * Math.Max(1, Math.Abs(expected)))
            return SymbolicResult.Failed("The inverse did not reproduce the transform under numerical integration, so it is not returned.", InverseLaplace);
        return result with { Rules = [.. result.AppliedRules, "verified-by-numerical-transform"] };
    }

    private static bool CollectFractional(ExpressionNode node, string s, Rational scale, List<(Rational C, Rational Q, Rational D)> into)
    {
        // (s + d) with unit leading coefficient
        bool Linear(ExpressionNode n, out Rational d)
        {
            d = Rational.Zero;
            if (!RPoly.TryParse(n, s, out var p) || p.Degree != 1 || p[1] != Rational.One) return false;
            d = p[0];
            return true;
        }
        // (s + d)^q for a positive rational q, in any of the spellings 1/(s+d)^q, 1/sqrt(s+d), (s+d)^(-q)
        bool Power(ExpressionNode n, out Rational q, out Rational d)
        {
            q = Rational.One; d = Rational.Zero;
            switch (n)
            {
                case var x when Linear(x, out d): return true;
                case FunctionExpression { Name: "sqrt", Arguments: [var inner] } when Linear(inner, out d): q = new Rational(1, 2); return true;
                case BinaryExpression { Operator: "^", Right: var e } b when Ex.TryRational(e, out var exponent) && exponent > Rational.Zero && Linear(b.Left, out d): q = exponent; return true;
                default: return false;
            }
        }
        switch (node)
        {
            case UnaryExpression { Operator: "-", Operand: var o }: return CollectFractional(o, s, Rational.Zero - scale, into);
            case UnaryExpression { Operator: "+", Operand: var o }: return CollectFractional(o, s, scale, into);
            case BinaryExpression { Operator: "+" or "-" } sum:
                return CollectFractional(sum.Left, s, scale, into) && CollectFractional(sum.Right, s, sum.Operator == "+" ? scale : Rational.Zero - scale, into);
            case BinaryExpression { Operator: "*" } product when !Ex.Mentions(product.Left, s) && Ex.TryRational(product.Left, out var l):
                return CollectFractional(product.Right, s, scale * l, into);
            case BinaryExpression { Operator: "*" } product when !Ex.Mentions(product.Right, s) && Ex.TryRational(product.Right, out var r):
                return CollectFractional(product.Left, s, scale * r, into);
            case BinaryExpression { Operator: "/" } quotient when !Ex.Mentions(quotient.Right, s) && Ex.TryRational(quotient.Right, out var divisor) && divisor != Rational.Zero:
                return CollectFractional(quotient.Left, s, scale / divisor, into);
            case BinaryExpression { Operator: "/" } quotient when !Ex.Mentions(quotient.Left, s) && Ex.TryRational(quotient.Left, out var numerator) && Power(quotient.Right, out var q, out var d):
                into.Add((scale * numerator, q, d)); return true;
            case BinaryExpression { Operator: "^", Right: var e } b when Ex.TryRational(e, out var exponent) && exponent < Rational.Zero && Linear(b.Left, out var d2):
                into.Add((scale, Rational.Zero - exponent, d2)); return true;
            default: return false;
        }
    }

    /// <summary>The inverse of (c1 s + c0) / ((s + a)^2 + k)^m by the recurrences F_m = (-t G_(m-1) + (2m-3) F_(m-1)) / (2 (m-1) k) and G_m = t F_(m-1) / (2 (m-1)), run in the shifted variable.</summary>
    private static (ExpressionNode Piece, double Abscissa)? RepeatedQuadraticInverse(Calculus.PartialFractionTerm term, ExpressionNode time)
    {
        var m = term.Power;
        var a = term.Factor[1] / new Rational(2, 1);
        var k = term.Factor[0] - a * a;
        if (k == Rational.Zero) return null;
        var oscillating = k > Rational.Zero;
        var width = oscillating ? k : -k;
        var root = ExactSqrt(width) ?? Ex.Fn("sqrt", Ex.Rat(width));
        var argument = Ex.Mul(root, time);
        var f = new ExpressionNode[m + 1];
        var g = new ExpressionNode[m + 1];
        f[1] = Ex.Div(Ex.Fn(oscillating ? "sin" : "sinh", argument), root);
        g[1] = Ex.Fn(oscillating ? "cos" : "cosh", argument);
        for (var i = 2; i <= m; i++)
        {
            g[i] = Ex.Mul(Ex.Rat(new Rational(1, 2 * (i - 1))), Ex.Mul(time, f[i - 1]));
            var inner = Ex.Sub(Ex.Mul(Ex.Rat(new Rational(2 * i - 3, 1)), f[i - 1]), Ex.Mul(time, g[i - 1]));
            f[i] = Ex.Mul(Ex.Rat(new Rational(1, 1) / (new Rational(2 * (i - 1), 1) * k)), inner);
        }
        var c1 = term.Numerator.Degree >= 1 ? term.Numerator[1] : Rational.Zero;
        var c0 = term.Numerator[0] - c1 * a;
        var body = Ex.Add(Ex.Mul(Ex.Rat(c1), g[m]), Ex.Mul(Ex.Rat(c0), f[m]));
        var piece = a == Rational.Zero ? body : Ex.Mul(body, Ex.Fn("exp", Ex.Mul(Ex.Rat(-a), time)));
        var rootValue = Math.Sqrt(width.ToDouble());
        return (piece, -a.ToDouble() + (oscillating ? 0 : rootValue));
    }

    private static ExpressionNode? ExactSqrt(Rational value)
    {
        var n = IntegerSqrt(value.Numerator);
        var d = IntegerSqrt(value.Denominator);
        return n is null || d is null ? null : Ex.Rat(new Rational(n.Value, d.Value));
    }

    private static BigInteger? IntegerSqrt(BigInteger value)
    {
        if (value.Sign < 0) return null;
        if (value.IsZero) return BigInteger.Zero;
        var x = (BigInteger)Math.Sqrt((double)value);
        for (var i = 0; i < 4; i++) x = (x + value / x) / 2;
        for (var candidate = x - 2; candidate <= x + 2; candidate++)
            if (candidate.Sign >= 0 && candidate * candidate == value) return candidate;
        return null;
    }

    // ---- residues and contours ------------------------------------------------------------------------------------------------------

    private static SymbolicResult EvaluateResidue(ExpressionNode expression)
    {
        if (!TryCall(expression, "residue", Residue, 3, out var call, out var failure)) return failure!;
        if (call.Arguments[1] is not SymbolExpression z) return SymbolicResult.Failed("The second argument must be the variable name.", Residue);
        if (ComplexAnalysisOperations.BranchPointReason(call.Arguments[0], z.Name) is { } branch) return SymbolicResult.Failed(branch, Residue);
        if (!Ex.TryRational(call.Arguments[2], out var point))
            return NumericResidue(call.Arguments[0], z.Name, call.Arguments[2]) ?? SymbolicResult.Failed("The point must be a rational number or a complex number built from i and rationals.", Residue);
        if (!RationalFunction.TryParse(call.Arguments[0], z.Name, out var function))
        {
            if (!TrySplitExponential(call.Arguments[0], z.Name, out var k, out var rest))
            {
                if (ComplexAnalysisOperations.TryLaurentResidue(call.Arguments[0], z.Name, point, out var laurent, out var why))
                    return SymbolicResult.Evaluated(Ex.Rat(laurent), Residue) with { Rules = ["residue-laurent-coefficient", "exact-laurent-series"] };
                return NumericResidue(call.Arguments[0], z.Name, call.Arguments[2]) ?? SymbolicResult.Failed(why, Residue);
            }
            var factor = rest.ResidueWithExponentialAtReal(point, k);
            return SymbolicResult.Evaluated(ExponentialTerm(factor, k * point), Residue) with { Rules = ["residue-laurent-coefficient", "exponential-taylor-series"] };
        }
        return SymbolicResult.Evaluated(Ex.Rat(function.ResidueAtReal(point)), Residue) with { Rules = ["residue-laurent-coefficient"] };
    }

    /// <summary>
    /// Residue as (1/2 pi i) times the circle integral, by the trapezoid rule, for a complex point or a singularity the exact series cannot reach (essential). The value must agree on the circles of radius 0.4 down to 0.05 that sample stably (at least two), so a second singularity
    /// between those circles is caught; one nearer than 0.05 is not, which the rule name states. Near-rational values are snapped. Null when the function cannot be sampled or the radii disagree.
    /// </summary>
    private static SymbolicResult? NumericResidue(ExpressionNode function, string variable, ExpressionNode pointNode)
    {
        try
        {
            var centre = ComplexAnalysisOperations.EvalSample(pointNode, "residue_point_unused", 0);
            var peak = 0.0;
            System.Numerics.Complex At(double radius, int n)
            {
                System.Numerics.Complex sum = 0;
                for (var k = 0; k < n; k++)
                {
                    var offset = System.Numerics.Complex.FromPolarCoordinates(radius, 2 * Math.PI * (k + 0.37) / n);
                    var value = ComplexAnalysisOperations.EvalSample(function, variable, centre + offset);
                    if (!double.IsFinite(value.Real) || !double.IsFinite(value.Imaginary)) throw new ArithmeticException();
                    peak = Math.Max(peak, value.Magnitude * radius);
                    sum += value * offset;
                }
                return sum / n;
            }
            System.Numerics.Complex Settled(double radius)
            {
                var previous = At(radius, 128);
                for (var n = 256; n <= 65536; n *= 2)
                {
                    var current = At(radius, n);
                    if ((current - previous).Magnitude <= 1e-12 * (1 + current.Magnitude) + 1e-14 * peak) { if (peak > 1e7) throw new ArithmeticException(); return current; }
                    previous = current;
                }
                throw new ArithmeticException();
            }
            var settled = new List<System.Numerics.Complex>();
            foreach (var radius in new[] { 0.4, 0.2, 0.1, 0.05 })
            {
                try { settled.Add(Settled(radius)); } catch (ArithmeticException) { }
            }
            if (settled.Count < 2) return null;
            var values = settled.ToArray();
            var residue = values[0];
            if (values.Any(v => (v - residue).Magnitude > 1e-6 * (1 + residue.Magnitude))) return null;
            ExpressionNode Part(double v)
            {
                if (Math.Abs(v) < 1e-10) return Ex.Rat(Rational.Zero);
                for (long q = 1; q <= 5040; q++)
                {
                    var p = Math.Round(v * q);
                    if (Math.Abs(v - p / q) < 1e-10 * Math.Max(1, Math.Abs(v))) return Ex.Rat(new Rational((long)p, q));
                }
                return NumericalOperations.Number(v);
            }
            var rules = new[] { "residue-circle-trapezoid", "agreement-on-the-circles-of-radius-0.4-down-to-0.05-that-sample-stably" };
            var imaginaryZero = Math.Abs(residue.Imaginary) < 1e-10;
            return SymbolicResult.Evaluated(imaginaryZero ? Part(residue.Real) : Ex.Fn("vector", Part(residue.Real), Part(residue.Imaginary)), Residue)
                with { Rules = imaginaryZero ? rules : [.. rules, "result-is-vector-real-imaginary"] };
        }
        catch (Exception) { return null; }
    }

    /// <summary>The real poles of a contourcircle call that lie inside its circle, for the worked display; null when a pole is not a real linear factor.</summary>
    public static IReadOnlyList<Rational>? ContourPolesInside(FunctionExpression call)
    {
        if (call.Name != "contourcircle" || call.Arguments.Length != 5 || call.Arguments[1] is not SymbolExpression z) return null;
        if (!Ex.TryRational(call.Arguments[2], out var cx) || !Ex.TryRational(call.Arguments[3], out var cy) || !Ex.TryRational(call.Arguments[4], out var radius)) return null;
        var body = call.Arguments[0];
        if (!RationalFunction.TryParse(body, z.Name, out var function))
        {
            if (!TrySplitExponential(body, z.Name, out _, out function)) return null;
        }
        var factorization = PolynomialFactoring.Factor(function.Denominator);
        if (factorization.Unfactored.Length > 0 || factorization.Factors.Any(f => f.Poly.Degree != 1)) return null;
        return factorization.Factors.Select(f => -f.Poly[0]).Where(pole => (pole - cx) * (pole - cx) + cy * cy < radius * radius).Distinct().ToList();
    }

    private static SymbolicResult ExponentialContour(RationalFunction rest, Rational rate, Rational cx, Rational cy, Rational radius)
    {
        var factorization = PolynomialFactoring.Factor(rest.Denominator);
        if (factorization.Unfactored.Length > 0 || factorization.Factors.Any(f => f.Poly.Degree != 1))
            return SymbolicResult.Failed("With an exponential factor, every pole must be a rational real number (complex or irrational poles are not supported).", CircleContour);
        ExpressionNode sum = Ex.Rat(Rational.Zero);
        foreach (var factor in factorization.Factors)
        {
            var pole = -factor.Poly[0];
            var distance = (pole - cx) * (pole - cx) + cy * cy;
            if (distance == radius * radius) return SymbolicResult.Failed("A pole lies exactly on the contour, so the integral is not defined by the residue theorem.", CircleContour);
            if (distance < radius * radius) sum = Ex.Add(sum, ExponentialTerm(rest.ResidueWithExponentialAtReal(pole, rate), rate * pole));
        }
        var imaginary = Ex.Mul(Ex.Mul(Ex.Rat(new Rational(2, 1)), Ex.Pi), sum);
        return SymbolicResult.Evaluated(Ex.Fn("vector", Ex.Rat(Rational.Zero), imaginary), CircleContour) with { Rules = ["residue-theorem", "counterclockwise", "exponential-taylor-series", "result-is-vector-real-imaginary"] };
    }

    /// <summary>exp(k z) times a rational function of z, split into the exponent rate and the rational part.</summary>
    private static bool TrySplitExponential(ExpressionNode node, string variable, out Rational k, out RationalFunction rest)
    {
        rest = null!;
        return TryExponentialParts(node, variable, out k, out var restNode) && RationalFunction.TryParse(restNode, variable, out rest);
    }

    private static bool TryExponentialParts(ExpressionNode node, string variable, out Rational k, out ExpressionNode rest)
    {
        k = default;
        rest = Ex.Rat(Rational.One);
        switch (node)
        {
            case FunctionExpression { Name: "exp", Arguments.Length: 1 } exponential
                when RPoly.TryParse(exponential.Arguments[0], variable, out var exponent) && exponent.Degree == 1 && exponent[0] == Rational.Zero:
                k = exponent[1];
                return true;
            case BinaryExpression { Operator: "*" } product:
                if (TryExponentialParts(product.Left, variable, out k, out var leftRest)) { rest = Ex.Mul(leftRest, product.Right); return true; }
                if (TryExponentialParts(product.Right, variable, out k, out var rightRest)) { rest = Ex.Mul(product.Left, rightRest); return true; }
                return false;
            case BinaryExpression { Operator: "/" } quotient when TryExponentialParts(quotient.Left, variable, out k, out var numeratorRest):
                rest = Ex.Div(numeratorRest, quotient.Right);
                return true;
            default:
                return false;
        }
    }

    private static ExpressionNode ExponentialTerm(Rational factor, Rational exponent) =>
        exponent == Rational.Zero || factor == Rational.Zero ? Ex.Rat(factor) : Ex.Mul(Ex.Rat(factor), Ex.Fn("exp", Ex.Rat(exponent)));

    private static SymbolicResult EvaluateContour(ExpressionNode expression)
    {
        var exact = EvaluateContourExact(expression);
        if (exact.IsSuccess || expression is not FunctionExpression { Name: "contourcircle", Arguments.Length: 5 } call || call.Arguments[1] is not SymbolExpression variable) return exact;
        var why = exact.Diagnostic ?? "";
        if (why.Contains("exactly on the contour", StringComparison.OrdinalIgnoreCase) || why.Contains("center must", StringComparison.OrdinalIgnoreCase)) return exact;
        return NumericCircle(call, variable.Name) ?? exact;
    }

    /// <summary>Trapezoid rule on the circle, which converges geometrically for an analytic integrand; the point count doubles until two successive sums agree. Returns null when the function cannot be evaluated or the sums do not settle (a pole on or very near the circle).</summary>
    private static SymbolicResult? NumericCircle(FunctionExpression call, string variable)
    {
        if (!Ex.TryRational(call.Arguments[2], out var cxr) || !Ex.TryRational(call.Arguments[3], out var cyr) || !Ex.TryRational(call.Arguments[4], out var rr) || rr <= Rational.Zero) return null;
        var (cx, cy, r) = (cxr.ToDouble(), cyr.ToDouble(), rr.ToDouble());
        var peak = 0.0;
        System.Numerics.Complex Integral(int n, double phase = 0.5, double scale = 1)
        {
            System.Numerics.Complex sum = 0;
            for (var k = 0; k < n; k++)
            {
                var offset = System.Numerics.Complex.FromPolarCoordinates(r * scale, 2 * Math.PI * (k + phase) / n);
                var point = new System.Numerics.Complex(cx, cy) + offset;
                var value = ComplexAnalysisOperations.EvalSample(call.Arguments[0], variable, point);
                if (!double.IsFinite(value.Real) || !double.IsFinite(value.Imaginary)) throw new ArithmeticException();
                peak = Math.Max(peak, value.Magnitude);
                sum += value * offset;
            }
            return System.Numerics.Complex.ImaginaryOne * 2 * Math.PI * sum / n;
        }
        try
        {
            var previous = Integral(64);
            for (var n = 128; n <= 131072; n *= 2)
            {
                var current = Integral(n);
                if ((current - previous).Magnitude <= 1e-11 * (1 + current.Magnitude) && n >= 512 && (Integral(n, 0.137) - current).Magnitude <= 1e-9 * (1 + current.Magnitude)
                    && (Integral(n, 0.5, 1 - 1e-6) - current).Magnitude <= 1e-5 * (1 + current.Magnitude) && (Integral(n, 0.5, 1 + 1e-6) - current).Magnitude <= 1e-5 * (1 + current.Magnitude))
                {
                    peak = 0;
                    Integral(n / 2);
                    var coarse = peak;
                    peak = 0;
                    Integral(n * 8);
                    if (peak > 5 * coarse + 1) return SymbolicResult.Failed("The function grows without bound near the contour, so a pole lies on or very close to it and the integral is not defined.", CircleContour);
                    var tolerance = 1e-9 * (1 + current.Magnitude);
                    var real = Math.Abs(current.Real) < tolerance ? 0 : current.Real;
                    var imaginary = Math.Abs(current.Imaginary) < tolerance ? 0 : current.Imaginary;
                    return SymbolicResult.Evaluated(Ex.Fn("vector", NumericalOperations.Number(real), NumericalOperations.Number(imaginary)), CircleContour)
                        with { Rules = ["trapezoid-rule-on-the-circle", "numerical-result-poles-need-not-be-rational", "result-is-vector-real-imaginary"] };
                }
                previous = current;
            }
        }
        catch (Exception) { return null; }
        return SymbolicResult.Failed("The contour sums did not settle, which happens when a pole lies on or very close to the contour.", CircleContour);
    }

    private static SymbolicResult EvaluateContourExact(ExpressionNode expression)
    {
        if (!TryCall(expression, "contourcircle", CircleContour, 5, out var call, out var failure)) return failure!;
        if (call.Arguments[1] is not SymbolExpression z) return SymbolicResult.Failed("The second argument must be the variable name.", CircleContour);
        if (!Ex.TryRational(call.Arguments[2], out var cx) || !Ex.TryRational(call.Arguments[3], out var cy) || !Ex.TryRational(call.Arguments[4], out var radius) || radius <= Rational.Zero)
            return SymbolicResult.Failed("The center must be rational and the radius a positive rational.", CircleContour);
        if (!RationalFunction.TryParse(call.Arguments[0], z.Name, out var function))
        {
            if (!TrySplitExponential(call.Arguments[0], z.Name, out var rate, out var rest))
                return SymbolicResult.Failed("The function must be a rational function of the variable with rational coefficients.", CircleContour);
            return ExponentialContour(rest, rate, cx, cy, radius);
        }
        var factorization = PolynomialFactoring.Factor(function.Denominator);
        if (factorization.Unfactored.Length > 0)
            return SymbolicResult.Failed("The poles are not exactly representable (a denominator factor of degree above two does not split over the rationals).", CircleContour);
        var center = new ComplexRational(cx, cy);
        var sum = ComplexRational.Zero;
        foreach (var factor in factorization.Factors)
        {
            if (factor.Poly.Degree == 1)
            {
                var pole = ComplexRational.Real(-factor.Poly[0]);
                var distance = (pole - center).NormSquared;
                if (distance == radius * radius) return SymbolicResult.Failed("A pole lies exactly on the contour, so the integral is not defined by the residue theorem.", CircleContour);
                if (distance < radius * radius) sum += ComplexRational.Real(function.ResidueAtReal(-factor.Poly[0]));
            }
            else
            {
                var b = factor.Poly[1];
                var discriminant = b * b - new Rational(4, 1) * factor.Poly[0];
                var q = ExactSqrt(-discriminant);
                if (discriminant >= Rational.Zero || q is null || !Ex.TryRational(q, out var spread))
                    return SymbolicResult.Failed("The poles are irrational or not exactly representable, so no exact residue sum is given.", CircleContour);
                var half = new Rational(1, 2);
                var poles = new[] { new ComplexRational(-b * half, spread * half), new ComplexRational(-b * half, -spread * half) };
                foreach (var pole in poles)
                {
                    var distance = (pole - center).NormSquared;
                    if (distance == radius * radius) return SymbolicResult.Failed("A pole lies exactly on the contour, so the integral is not defined by the residue theorem.", CircleContour);
                    if (distance >= radius * radius) continue;
                    if (factor.Multiplicity != 1) return SymbolicResult.Failed("A repeated complex pole inside the contour is not supported by this operation.", CircleContour);
                    var derivative = function.Denominator.Derivative();
                    sum += ComplexRational.Evaluate(function.Numerator, pole) / ComplexRational.Evaluate(derivative, pole);
                }
            }
        }
        // 2 pi i (a + b i) = 2 pi (-b) + 2 pi a i
        var real = Ex.Mul(Ex.Rat(new Rational(-2, 1) * sum.Im), Ex.Pi);
        var imaginary = Ex.Mul(Ex.Rat(new Rational(2, 1) * sum.Re), Ex.Pi);
        return SymbolicResult.Evaluated(Ex.Fn("vector", real, imaginary), CircleContour) with { Rules = ["residue-theorem", "counterclockwise", "result-is-vector-real-imaginary"] };
    }

    // ---- discrete Fourier transform -------------------------------------------------------------------------------------------------

    private static bool TryComplexList(ExpressionNode node, out (double Re, double Im)[] values)
    {
        values = [];
        if (node is not FunctionExpression { Name: "vector" } list || list.Arguments.Length == 0 || list.Arguments.Length > 65_536) return false;
        var result = new (double, double)[list.Arguments.Length];
        for (var i = 0; i < result.Length; i++)
        {
            var item = list.Arguments[i];
            if (item is FunctionExpression { Name: "vector", Arguments.Length: 2 } pair)
            {
                if (!TryNumber(pair.Arguments[0], out var re) || !TryNumber(pair.Arguments[1], out var im)) return false;
                result[i] = (re, im);
            }
            else
            {
                if (!TryNumber(item, out var re)) return false;
                result[i] = (re, 0);
            }
        }
        values = result;
        return true;
    }

    /// <summary>Direct O(N^2) sum with an exact-angle reduction of j k modulo N.</summary>
    internal static (double Re, double Im)[] DirectDft(IReadOnlyList<(double Re, double Im)> x)
    {
        var n = x.Count;
        var result = new (double, double)[n];
        for (var k = 0; k < n; k++)
        {
            double re = 0, im = 0;
            for (var j = 0; j < n; j++)
            {
                var angle = -2 * Math.PI * (((long)j * k) % n) / n;
                var (c, s) = (Math.Cos(angle), Math.Sin(angle));
                re += x[j].Re * c - x[j].Im * s;
                im += x[j].Re * s + x[j].Im * c;
            }
            result[k] = (re, im);
        }
        return result;
    }

    /// <summary>Iterative radix-2 Cooley-Tukey transform; the length must be a power of two.</summary>
    internal static (double Re, double Im)[] RadixTwo(IReadOnlyList<(double Re, double Im)> x)
    {
        var n = x.Count;
        var a = x.ToArray();
        for (int i = 1, j = 0; i < n; i++)
        {
            var bit = n >> 1;
            for (; (j & bit) != 0; bit >>= 1) j ^= bit;
            j ^= bit;
            if (i < j) (a[i], a[j]) = (a[j], a[i]);
        }
        for (var length = 2; length <= n; length <<= 1)
            for (var start = 0; start < n; start += length)
                for (var k = 0; k < length / 2; k++)
                {
                    var angle = -2 * Math.PI * k / length;
                    var (c, s) = (Math.Cos(angle), Math.Sin(angle));
                    var (ur, ui) = a[start + k];
                    var (vr0, vi0) = a[start + k + length / 2];
                    var (vr, vi) = (vr0 * c - vi0 * s, vr0 * s + vi0 * c);
                    a[start + k] = (ur + vr, ui + vi);
                    a[start + k + length / 2] = (ur - vr, ui - vi);
                }
        return a;
    }

    private static SymbolicResult EvaluateTransform(ExpressionNode expression, string name, string operation, bool fast)
    {
        if (!TryCall(expression, name, operation, 1, out var call, out var failure)) return failure!;
        if (!TryComplexList(call.Arguments[0], out var x))
            return SymbolicResult.Failed("The input must be vector(x0, x1, ...) of finite numbers, or of vector(re, im) pairs, with up to 65536 entries.", operation);
        var n = x.Length;
        var isPowerOfTwo = (n & (n - 1)) == 0;
        if (fast && !isPowerOfTwo) return SymbolicResult.Failed("The fast transform needs a power-of-two length. Use dft for other lengths.", operation);
        var result = fast ? RadixTwo(x) : DirectDft(x);
        var scale = TransformSettings.Active.Normalization == DftNormalization.Unitary ? 1 / Math.Sqrt(n) : 1;
        var entries = CleanPairs(result.Select(p => (p.Re * scale, p.Im * scale)).ToArray());
        return SymbolicResult.Evaluated(Ex.Fn("vector", entries), operation) with
        {
            Rules = ["dft-convention:negative-exponent", "normalization:" + TransformSettings.Active.Normalization.ToString().ToLowerInvariant(), fast ? "radix-2" : "direct-sum"]
        };
    }

    // ---- convolution and complex numbers --------------------------------------------------------------------------------------------

    private static SymbolicResult EvaluateContinuousConvolution(ExpressionNode expression)
    {
        if (!TryCall(expression, "convcont", ContinuousConvolution, 3, out var call, out var failure)) return failure!;
        if (call.Arguments[2] is not SymbolExpression t)
            return SymbolicResult.Failed("The third argument must be the time variable name.", ContinuousConvolution);
        var s = Ex.Sym(t.Name == "s" ? "p" : "s");
        var left = EvaluateLaplace(Ex.Fn("laplace", call.Arguments[0], t, s));
        var right = EvaluateLaplace(Ex.Fn("laplace", call.Arguments[1], t, s));
        if (!left.IsSuccess || !right.IsSuccess)
            return SymbolicResult.Failed("Both factors must be in the Laplace-transform class: " + (left.Diagnostic ?? right.Diagnostic), ContinuousConvolution);
        var product = Ex.Mul(left.Expression!, right.Expression!);
        var inverse = EvaluateInverseLaplace(Ex.Fn("invlaplace", product, s, t));
        if (!inverse.IsSuccess) return SymbolicResult.Failed("The product of the transforms has no exact inverse here: " + inverse.Diagnostic, ContinuousConvolution);
        var condition = new BinaryExpression(">=", t, Ex.Int(0));
        return SymbolicResult.Conditional(inverse.Expression!, new Dictionary<string, string>(), ContinuousConvolution, [condition]) with { Rules = ["convolution-theorem-laplace"] };
    }

    private static SymbolicResult EvaluateConvolution(ExpressionNode expression)
    {
        if (!TryCall(expression, "convolve", Convolution, 2, out var call, out var failure)) return failure!;
        // A nested convolve call is evaluated first, which makes convolution chains associative to write.
        ExpressionNode Resolve(ExpressionNode node) => node is FunctionExpression { Name: "convolve" } nested && EvaluateConvolution(nested) is { IsSuccess: true, Expression: { } value } ? value : node;
        call = new FunctionExpression(call.Name, [Resolve(call.Arguments[0]), Resolve(call.Arguments[1])]);
        if (call.Arguments[0] is not FunctionExpression { Name: "vector" } a || call.Arguments[1] is not FunctionExpression { Name: "vector" } b || a.Arguments.Length == 0 || b.Arguments.Length == 0
            || a.Arguments.Length + b.Arguments.Length > 2_000
            || a.Arguments.Concat(b.Arguments).Any(x => x is FunctionExpression { Name: "vector" }))
            return SymbolicResult.Failed("Both inputs must be non-empty vector(...) lists.", Convolution);
        var length = a.Arguments.Length + b.Arguments.Length - 1;
        var entries = new ExpressionNode[length];
        for (var k = 0; k < length; k++)
        {
            ExpressionNode sum = Ex.Int(0);
            for (var i = 0; i < a.Arguments.Length; i++)
            {
                var j = k - i;
                if (j < 0 || j >= b.Arguments.Length) continue;
                sum = Ex.Add(sum, Ex.Mul(a.Arguments[i], b.Arguments[j]));
            }
            entries[k] = sum;
        }
        return SymbolicResult.Evaluated(Ex.Fn("vector", entries), Convolution) with { Rules = ["linear-convolution-full-length"] };
    }

    private static SymbolicResult EvaluatePolar(ExpressionNode expression)
    {
        if (!TryCall(expression, "complexpolar", ComplexPolar, 2, out var call, out var failure)) return failure!;
        if (!TryNumber(call.Arguments[0], out var a) || !TryNumber(call.Arguments[1], out var b)) return SymbolicResult.Failed("The real and imaginary parts must be finite numbers.", ComplexPolar);
        if (a == 0 && b == 0) return SymbolicResult.Failed("The argument of zero is undefined.", ComplexPolar);
        if (Ex.TryRational(call.Arguments[0], out var ra) && Ex.TryRational(call.Arguments[1], out var rb) && ExactPolar(ra, rb) is { } exact)
            return SymbolicResult.Evaluated(exact, ComplexPolar) with { Rules = ["principal-argument-in-(-pi,pi]", "result-is-vector-modulus-argument", "exact-modulus-and-argument"] };
        return SymbolicResult.Evaluated(Ex.Fn("vector", Num(Math.Sqrt(a * a + b * b)), Num(Math.Atan2(b, a))), ComplexPolar)
            with { Rules = ["principal-argument-in-(-pi,pi]", "result-is-vector-modulus-argument"] };
    }

    /// <summary>Modulus and argument of a rational a + b i in closed form: an integer modulus is factored as k sqrt(r), and the argument stays a rational multiple of pi on the axes and the diagonals.</summary>
    private static ExpressionNode? ExactPolar(Rational a, Rational b)
    {
        var square = a * a + b * b;
        ExpressionNode? modulus = null;
        if (square.Denominator == 1 && square.Numerator < new System.Numerics.BigInteger(1_000_000_000_000))
        {
            var n = (long)square.Numerator;
            long k = 1, rest = n;
            for (long p = 2; p * p <= rest; p++)
                while (rest % (p * p) == 0) { rest /= p * p; k *= p; }
            ExpressionNode root = rest == 1 ? Ex.Int(1) : Ex.Fn("sqrt", Ex.Int(rest));
            modulus = rest == 1 ? Ex.Int(k) : k == 1 ? root : Ex.Mul(Ex.Int(k), root);
        }
        int? quarters = null;                      // argument = quarters * pi / 4
        if (b == Rational.Zero) quarters = a > Rational.Zero ? 0 : 4;
        else if (a == Rational.Zero) quarters = b > Rational.Zero ? 2 : -2;
        else if (a == b || a == -b) quarters = a > Rational.Zero ? (b > Rational.Zero ? 1 : -1) : (b > Rational.Zero ? 3 : -3);
        if (modulus is null || quarters is null) return null;
        var pi = new NamedConstantExpression("pi", Math.PI.ToString("R", System.Globalization.CultureInfo.InvariantCulture));
        var q = quarters.Value;
        ExpressionNode argument = q == 0 ? Ex.Int(0) : q == 4 ? pi : Ex.Mul(Ex.Rat(new Rational(q, 4)), pi);
        return Ex.Fn("vector", modulus, argument);
    }

    /// <summary>cos(pi q) with exact zeros and signs at multiples of one half.</summary>
    internal static double CosPi(double q)
    {
        q = Math.IEEERemainder(q, 2);
        if (Math.Abs(q) == 0.5) return 0;
        if (q == 0) return 1;
        if (Math.Abs(q) == 1) return -1;
        return Math.Cos(Math.PI * q);
    }

    /// <summary>sin(pi q) with exact zeros and signs at multiples of one half.</summary>
    internal static double SinPi(double q)
    {
        q = Math.IEEERemainder(q, 2);
        if (q == 0 || Math.Abs(q) == 1) return 0;
        if (q == 0.5) return 1;
        if (q == -0.5) return -1;
        return Math.Sin(Math.PI * q);
    }

    private static SymbolicResult EvaluateRoots(ExpressionNode expression)
    {
        if (!TryCall(expression, "complexroots", ComplexRoots, 3, out var call, out var failure)) return failure!;
        if (!TryNumber(call.Arguments[0], out var a) || !TryNumber(call.Arguments[1], out var b) || !Ex.TryRational(call.Arguments[2], out var degree)
            || !degree.Denominator.IsOne || degree.Numerator < 1 || degree.Numerator > 1024)
            return SymbolicResult.Failed("Expect finite real and imaginary parts and a root count from 1 to 1024.", ComplexRoots);
        if (a == 0 && b == 0) return SymbolicResult.Evaluated(Ex.Fn("vector", Pair(0, 0)), ComplexRoots);
        var n = (int)degree.Numerator;
        var magnitude = Math.Sqrt(a * a + b * b);
        var modulus = Math.Pow(magnitude, 1.0 / n);
        if (n <= 64 && modulus > 0 && double.IsFinite(Math.Pow(modulus, n - 1)))
            modulus -= (Math.Pow(modulus, n) - magnitude) / (n * Math.Pow(modulus, n - 1));
        var turns = Math.Atan2(b, a) / Math.PI;
        var parts = new (double Re, double Im)[n];
        for (var k = 0; k < n; k++)
        {
            var q = (turns + 2 * k) / n;
            parts[k] = (modulus * CosPi(q), modulus * SinPi(q));
        }
        var roots = CleanPairs(parts);
        return SymbolicResult.Evaluated(Ex.Fn("vector", roots), ComplexRoots) with { Rules = ["principal-root-first", "all-branches"] };
    }
}
