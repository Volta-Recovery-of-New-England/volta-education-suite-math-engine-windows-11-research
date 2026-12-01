using System.Collections.Immutable;
using System.Globalization;
using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Transforms.Distributions.Products;

/// <summary>
/// Calculator calls for infinite products and entire-function factorization: <c>infprod</c> (convergence status and value), <c>prodgenus</c> (genus and convergence
/// exponent of a zero sequence), <c>prodeval</c> (a Weierstrass canonical product at a real point), <c>hadamard</c> (the Hadamard factorization of a registered
/// entire function) and <c>mlexpand</c> (the Mittag-Leffler expansion of a registered meromorphic function). A refusal starts with its code.
/// </summary>
internal static class ProductOperations
{
    internal const string InfiniteProductOperation = "infinite-product";
    internal const string GenusOperation = "product-genus";
    internal const string EvaluationOperation = "weierstrass-product-evaluation";
    internal const string HadamardOperation = "hadamard-factorization";
    internal const string MittagLefflerOperation = "mittag-leffler-expansion";

    internal static ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =>
    [
        (InfiniteProductOperation, "Convergence status of a product of rational factors in the index (or the index and (−1)^n), and its value when it converges", (e, _) => Run(e, "infprod", InfiniteProductOperation, 3, 3, InfProd)),
        (GenusOperation, "Genus and convergence exponent of a zero sequence given as a rational function of n, c·n^q or a^n", (e, _) => Run(e, "prodgenus", GenusOperation, 2, 2, Genus)),
        (EvaluationOperation, "A Weierstrass canonical product over real zeros evaluated at a real point, with the extrapolated tail", (e, _) => Run(e, "prodeval", EvaluationOperation, 3, 4, Evaluate)),
        (HadamardOperation, "Hadamard factorization of sin, cos, sinh, cosh of a linear argument, exp of a polynomial, 1/gamma, cos(sqrt z), sin(sqrt z)/sqrt z, or a polynomial", (e, _) => Run(e, "hadamard", HadamardOperation, 1, 1, Hadamard)),
        (MittagLefflerOperation, "Mittag-Leffler expansion of pi cot(pi z), pi csc(pi z) or pi² csc²(pi z) as a sum over the poles", (e, _) => Run(e, "mlexpand", MittagLefflerOperation, 1, 1, MittagLeffler)),
    ];

    internal static readonly string[] CallNames = ["infprod", "prodgenus", "prodeval", "hadamard", "mlexpand"];

    private static SymbolicResult Run(ExpressionNode expression, string name, string operation, int minimum, int maximum, Func<ImmutableArray<ExpressionNode>, SymbolicResult> body)
    {
        if (expression is not FunctionExpression call || call.Name != name || call.Arguments.Length < minimum || call.Arguments.Length > maximum)
            return SymbolicResult.Failed($"The {operation} operation expects {name} with {(minimum == maximum ? minimum.ToString(CultureInfo.InvariantCulture) : $"{minimum} to {maximum}")} arguments.", operation);
        try
        {
            return body(call.Arguments);
        }
        catch (DistributionRefusal refusal)
        {
            return SymbolicResult.Failed(refusal.Message, operation);
        }
        catch (Exception exception) when (exception is ArgumentException or InvalidOperationException or OverflowException or DivideByZeroException or NotSupportedException)
        {
            return SymbolicResult.Failed($"{DistributionCodes.InputForm}: {exception.Message}", operation);
        }
    }

    private static string IndexName(ExpressionNode node)
        => node is SymbolExpression s ? s.Name : throw new DistributionRefusal(DistributionCodes.InputForm, "The index must be a plain name such as n.");

    private static long IntegerArgument(ExpressionNode node, string what, long minimum, long maximum)
    {
        if (!Ex.TryRational(node, out var v) || !v.Denominator.IsOne || v.Numerator < minimum || v.Numerator > maximum)
            throw new DistributionRefusal(DistributionCodes.InputForm, $"{what} must be an integer from {minimum} to {maximum}.");
        return (long)v.Numerator;
    }

    // ---- infprod -----------------------------------------------------------------------------------------------------------------

    private static SymbolicResult InfProd(ImmutableArray<ExpressionNode> args)
    {
        var n = IndexName(args[1]);
        var start = IntegerArgument(args[2], "The start index", 0, 1_000_000);
        var verdict = ProductClassifier.Classify(args[0], n, start);
        var notes = new List<string> { $"Product status: {verdict.Status}" };
        if (verdict.Absolute is { } absolute) notes.Add($"Absolute convergence (Σ|f(n) − 1| < ∞): {(absolute ? "yes" : "no")}");
        notes.AddRange(verdict.Notes);
        ExpressionNode answer;
        if (verdict.ExactValue is { } exact) answer = Ex.Rat(exact);
        else if (verdict.NumericValue is { } numeric && verdict.Status.StartsWith("converges", StringComparison.Ordinal)) answer = Ex.Literal(numeric);
        else if (verdict.NumericValue is { } estimate && verdict.Status == ProductStatuses.Unresolved) answer = Ex.Fn("status", Ex.Sym("unresolved"), Ex.Literal(estimate));
        else answer = Ex.Fn("status", Ex.Sym(verdict.Status.Replace(':', '_').Replace('-', '_')));
        if (verdict.ErrorEstimate > 0) notes.Add($"Extrapolation disagreement between the last two levels: {verdict.ErrorEstimate.ToString("G3", CultureInfo.InvariantCulture)}.");
        if (verdict.Status == ProductStatuses.Unresolved) notes.Add($"Gated: provider-missing:{SeriesConvergenceTests.Capability}.");
        return ApproximationOperations.Report(InfiniteProductOperation, answer, verdict.ValueEvidence, notes);
    }

    // ---- genus --------------------------------------------------------------------------------------------------------------------

    /// <summary>The growth of a zero sequence: |z_n| ~ c n^r (r rational and positive), or geometric (a^n with |a| > 1).</summary>
    private readonly record struct Growth(Rational? Exponent, bool Geometric);

    private static Growth GrowthOf(ExpressionNode zn, string n)
    {
        if (TryGeometric(zn, n)) return new(null, true);
        if (TryPower(zn, n, out var q) && q > Rational.Zero) return new(q, false);
        if (RationalFunction.TryParse(zn, n, out var f))
        {
            var d = f.Numerator.Degree - f.Denominator.Degree;
            if (f.Numerator.IsZero) throw new DistributionRefusal("domain:zero-at-origin", "The zero sequence is 0, a zero at the origin, which is factored out as z^m before the canonical product.");
            if (d >= 1) return new(new Rational(d, 1), false);
            throw new DistributionRefusal("unsupported:zero-growth-form", "The zero sequence does not grow (a rational function of degree at most 0), so the zeros accumulate and the function is not entire.");
        }
        throw new DistributionRefusal("unsupported:zero-growth-form", "The zero sequence must be a rational function of n, c·n^q with q rational, or a^n with |a| > 1.");
    }

    private static bool TryPower(ExpressionNode node, string n, out Rational exponent)
    {
        exponent = Rational.Zero;
        switch (node)
        {
            case BinaryExpression { Operator: "^", Left: SymbolExpression s } p when s.Name == n && Ex.TryRational(p.Right, out var q): exponent = q; return true;
            case FunctionExpression { Name: "sqrt", Arguments.Length: 1 } r when r.Arguments[0] is SymbolExpression s && s.Name == n: exponent = new Rational(1, 2); return true;
            case UnaryExpression { Operator: "-" } u: return TryPower(u.Operand, n, out exponent);
            case BinaryExpression { Operator: "*" } m when Ex.IsConstantNode(m.Left, n) && IsNonzeroConstant(m.Left): return TryPower(m.Right, n, out exponent);
            case BinaryExpression { Operator: "*" } m when Ex.IsConstantNode(m.Right, n) && IsNonzeroConstant(m.Right): return TryPower(m.Left, n, out exponent);
            case BinaryExpression { Operator: "/" } d when Ex.IsConstantNode(d.Right, n) && IsNonzeroConstant(d.Right): return TryPower(d.Left, n, out exponent);
            default: return false;
        }
    }

    private static bool IsNonzeroConstant(ExpressionNode node)
        => DoubleFunction.TryCompile(node, "§", out var f, out _) && f(0) is var v && double.IsFinite(v) && v != 0;

    private static bool TryGeometric(ExpressionNode node, string n)
    {
        switch (node)
        {
            case BinaryExpression { Operator: "^" } p when Ex.IsConstantNode(p.Left, n) && p.Right is SymbolExpression s && s.Name == n:
                return DoubleFunction.TryCompile(p.Left, "§", out var f, out _) && Math.Abs(f(0)) > 1;
            case UnaryExpression { Operator: "-" } u: return TryGeometric(u.Operand, n);
            case BinaryExpression { Operator: "*" } m when Ex.IsConstantNode(m.Left, n) && IsNonzeroConstant(m.Left): return TryGeometric(m.Right, n);
            case BinaryExpression { Operator: "*" } m when Ex.IsConstantNode(m.Right, n) && IsNonzeroConstant(m.Right): return TryGeometric(m.Left, n);
            default: return false;
        }
    }

    private static int GenusFrom(Growth g)
    {
        if (g.Geometric) return 0;
        var exponent = Rational.One / g.Exponent!.Value;
        return (int)BigInteger.Divide(exponent.Numerator, exponent.Denominator);
    }

    private static SymbolicResult Genus(ImmutableArray<ExpressionNode> args)
    {
        var n = IndexName(args[1]);
        var growth = GrowthOf(args[0], n);
        var notes = new List<string>();
        int genus;
        if (growth.Geometric)
        {
            genus = 0;
            notes.Add("The zeros grow like a^n with |a| > 1, so Σ|zₙ|^(−s) converges for every s > 0: convergence exponent 0 and genus 0.");
        }
        else
        {
            var r = growth.Exponent!.Value;
            var exponent = Rational.One / r;
            // Σ n^(−r(p+1)) converges exactly when r(p+1) > 1, so the genus is the least p with p + 1 > 1/r, which is floor(1/r).
            genus = (int)BigInteger.Divide(exponent.Numerator, exponent.Denominator);
            notes.Add($"|zₙ| grows like n^({r}), so Σ|zₙ|^(−s) converges exactly for s > {exponent}: the convergence exponent is {exponent}.");
            notes.Add($"The genus is the least p with Σ|zₙ|^(−(p+1)) < ∞, here p = {genus}.");
        }
        return Exact(GenusOperation, Ex.Int(genus), notes);
    }

    private static SymbolicResult Exact(string operation, ExpressionNode answer, IEnumerable<string> notes) => ApproximationOperations.Report(operation, answer, ApproximationStatus.Exact, notes);

    // ---- Weierstrass canonical product -------------------------------------------------------------------------------------------

    private static double ElementaryFactor(double u, int genus)
    {
        var exponent = 0.0;
        var power = 1.0;
        for (var j = 1; j <= genus; j++) { power *= u; exponent += power / j; }
        return (1 - u) * Math.Exp(exponent);
    }

    private static SymbolicResult Evaluate(ImmutableArray<ExpressionNode> args)
    {
        var n = IndexName(args[1]);
        var growth = GrowthOf(args[0], n);
        var genus = GenusFrom(growth);
        if (!DoubleFunction.TryCompile(args[2], "§", out var point, out _)) throw new DistributionRefusal(DistributionCodes.InputForm, "The evaluation point must be a real number.");
        var z = point(0);
        var length = args.Length == 4 ? IntegerArgument(args[3], "The truncation length N", 100, 100_000) : 1000;
        if (!DoubleFunction.TryCompile(args[0], n, out var zeros, out _)) throw new DistributionRefusal(DistributionCodes.InputForm, "The zero sequence cannot be evaluated at real indices.");
        for (long k = 1; k <= length << 4; k++)
        {
            var value = zeros(k);
            if (!double.IsFinite(value) && !(growth.Geometric && double.IsInfinity(value))) throw new DistributionRefusal(DistributionCodes.InputForm, "The zeros must be real and finite; this sequence is not evaluable at the integers.");
            if (value == 0) throw new DistributionRefusal("domain:zero-at-origin", "A zero at the origin is factored out as z^m, not included in the canonical product.");
        }
        double Partial(long m)
        {
            var p = 1.0;
            for (long k = 1; k <= m; k++) p *= ElementaryFactor(z / zeros(k), genus);
            return p;
        }
        var plain = Partial(length);
        double extrapolated, error;
        if (growth.Geometric)
        {
            extrapolated = Partial(length * 2);
            error = Math.Abs(extrapolated - plain);
        }
        else
        {
            var gamma = (double)growth.Exponent!.Value.Numerator / (double)growth.Exponent.Value.Denominator * (genus + 1) - 1;
            (extrapolated, error) = ProductClassifier.Extrapolate(Partial, gamma, length);
        }
        var notes = new List<string>
        {
            $"Weierstrass canonical product ∏ E_p(z/zₙ) with genus p = {genus}, E_p(u) = (1 − u) exp(u + u²/2 + … + u^p/p).",
            $"Partial product to N = {length}: {plain.ToString("R", CultureInfo.InvariantCulture)}; the remaining tail is extrapolated (Richardson in N), not bounded.",
            $"Extrapolation disagreement between the last two levels: {error.ToString("G3", CultureInfo.InvariantCulture)}.",
        };
        return ApproximationOperations.Report(EvaluationOperation, Ex.Literal(extrapolated), ApproximationStatus.Estimate, notes);
    }

    // ---- Hadamard factorization ---------------------------------------------------------------------------------------------------

    private static ExpressionNode Parse(string text) => new Parsing.MathExpressionParser().Parse(text).Expression!;

    private static string FreshIndex(string z) => z == "k" ? "m" : "k";

    /// <summary>
    /// The coefficient c of an argument that is exactly c·z, as an exact node: a rational, a rational multiple of pi, or refused. The argument is
    /// expanded symbolically as a polynomial in z with coefficients in Q[π, 1/π]. Because π is transcendental that expansion is unique, so the
    /// check is a proof; an argument that merely agrees with c·z at a few points is refused.
    /// </summary>
    private static ExpressionNode LinearCoefficient(ExpressionNode argument, string z)
    {
        var expanded = PiPolynomial(argument, z);
        if (expanded.Count != 1) throw Unsupported();
        var (monomial, coefficient) = expanded.Single();
        if (monomial.Z != 1) throw Unsupported();
        return monomial.Pi switch
        {
            0 => Ex.Rat(coefficient),
            1 => Ex.Mul(Ex.Rat(coefficient), Ex.Pi),
            _ => throw Unsupported()
        };
    }

    private const int MaximumArgumentPower = 32;
    private const int MaximumArgumentTerms = 256;

    /// <summary>The exact expansion Σ c·z^Z·π^Pi of a node built from rationals, z and π by +, −, ·, division by a nonzero monomial in π, and integer powers. Zero coefficients are dropped.</summary>
    private static Dictionary<(int Z, int Pi), Rational> PiPolynomial(ExpressionNode node, string z)
    {
        if (Ex.TryRational(node, out var rational)) return PiMonomial(0, 0, rational);
        if (Ex.IsPiConstant(node, z)) return PiMonomial(0, 1, Rational.One);
        switch (node)
        {
            case SymbolExpression symbol when symbol.Name == z:
                return PiMonomial(1, 0, Rational.One);
            case UnaryExpression { Operator: "-" } negation:
                return PiProduct(PiPolynomial(negation.Operand, z), PiMonomial(0, 0, -Rational.One));
            case BinaryExpression { Operator: "+" or "-" } sum:
            {
                var result = new Dictionary<(int Z, int Pi), Rational>(PiPolynomial(sum.Left, z));
                var sign = sum.Operator == "+" ? Rational.One : -Rational.One;
                foreach (var (key, value) in PiPolynomial(sum.Right, z)) Accumulate(result, key, sign * value);
                return result;
            }
            case BinaryExpression { Operator: "*" } product:
                return PiProduct(PiPolynomial(product.Left, z), PiPolynomial(product.Right, z));
            case BinaryExpression { Operator: "/" } quotient:
                return PiProduct(PiPolynomial(quotient.Left, z), PiReciprocal(PiPolynomial(quotient.Right, z)));
            case BinaryExpression { Operator: "^" } power when Ex.TryRational(power.Right, out var exponent) && exponent.Denominator.IsOne && BigInteger.Abs(exponent.Numerator) <= MaximumArgumentPower:
            {
                var baseValue = PiPolynomial(power.Left, z);
                var count = (int)exponent.Numerator;
                // 0^0 has no single value, so a base that expands to zero is refused rather than read as 1.
                if (baseValue.Count == 0) throw Unsupported();
                if (count < 0) { baseValue = PiReciprocal(baseValue); count = -count; }
                var result = PiMonomial(0, 0, Rational.One);
                for (var index = 0; index < count; index++) result = PiProduct(result, baseValue);
                return result;
            }
            default:
                throw Unsupported();
        }
    }

    private static Dictionary<(int Z, int Pi), Rational> PiMonomial(int zPower, int piPower, Rational coefficient)
    {
        var result = new Dictionary<(int Z, int Pi), Rational>();
        Accumulate(result, (zPower, piPower), coefficient);
        return result;
    }

    /// <summary>1/(c·π^k) for a single nonzero monomial free of z; any other divisor is refused, since its quotient is not a polynomial in z.</summary>
    private static Dictionary<(int Z, int Pi), Rational> PiReciprocal(Dictionary<(int Z, int Pi), Rational> divisor)
    {
        if (divisor.Count != 1) throw Unsupported();
        var (monomial, coefficient) = divisor.Single();
        if (monomial.Z != 0) throw Unsupported();
        return PiMonomial(0, -monomial.Pi, Rational.One / coefficient);
    }

    private static Dictionary<(int Z, int Pi), Rational> PiProduct(Dictionary<(int Z, int Pi), Rational> left, Dictionary<(int Z, int Pi), Rational> right)
    {
        var result = new Dictionary<(int Z, int Pi), Rational>();
        foreach (var (leftKey, leftValue) in left)
        foreach (var (rightKey, rightValue) in right)
            Accumulate(result, (leftKey.Z + rightKey.Z, leftKey.Pi + rightKey.Pi), leftValue * rightValue);
        if (result.Count > MaximumArgumentTerms) throw Unsupported();
        return result;
    }

    private static void Accumulate(Dictionary<(int Z, int Pi), Rational> terms, (int Z, int Pi) key, Rational value)
    {
        var total = (terms.TryGetValue(key, out var existing) ? existing : Rational.Zero) + value;
        if (total == Rational.Zero) terms.Remove(key);
        else terms[key] = total;
    }

    private static DistributionRefusal Unsupported() => new("unsupported:hadamard-form", "The function is not one of the registered entire forms: sin, cos, sinh, cosh of c·z with c rational or a rational multiple of pi, exp of a polynomial, 1/gamma(z), cos(sqrt z), sin(sqrt z)/sqrt z, or a polynomial with rational zeros.");

    private static SymbolicResult Hadamard(ImmutableArray<ExpressionNode> args)
    {
        var f = args[0];
        var names = f.TraversePreOrder().OfType<SymbolExpression>().Select(s => s.Name).Where(s => s is not ("i" or "e" or "pi")).Distinct().ToList();
        if (names.Count != 1) throw new DistributionRefusal(DistributionCodes.InputForm, "The function must depend on exactly one variable.");
        var z = names[0];
        var k = FreshIndex(z);
        var Z = Ex.Sym(z);
        var K = Ex.Sym(k);
        var notes = new List<string>();
        ExpressionNode answer;
        Func<double, double> reconstruct;
        string family;
        double order;
        switch (f)
        {
            case FunctionExpression { Name: "sin" or "cos" or "sinh" or "cosh", Arguments.Length: 1 } trig when !(trig.Arguments[0] is FunctionExpression { Name: "sqrt" }):
            {
                var c = LinearCoefficient(trig.Arguments[0], z);
                var cz = Ex.Mul(c, Z);
                var kpi = Ex.Mul(K, Ex.Pi);
                var oddpi = Ex.Mul(Ex.Sub(Ex.Mul(Ex.Int(2), K), Ex.Int(1)), Ex.Pi);
                var two_cz = Ex.Mul(Ex.Int(2), cz);
                ExpressionNode term = trig.Name switch
                {
                    "sin" => Ex.Sub(Ex.Int(1), Ex.Div(Ex.Pow(cz, 2), Ex.Pow(kpi, 2))),
                    "sinh" => Ex.Add(Ex.Int(1), Ex.Div(Ex.Pow(cz, 2), Ex.Pow(kpi, 2))),
                    "cos" => Ex.Sub(Ex.Int(1), Ex.Div(Ex.Pow(two_cz, 2), Ex.Pow(oddpi, 2))),
                    _ => Ex.Add(Ex.Int(1), Ex.Div(Ex.Pow(two_cz, 2), Ex.Pow(oddpi, 2))),
                };
                var product = Ex.Fn("infprod", term, K, Ex.Int(1));
                var prefactor = trig.Name is "sin" or "sinh" ? cz : null;
                answer = prefactor is null ? product : Ex.Mul(prefactor, product);
                family = trig.Name;
                order = 1;
                notes.Add(trig.Name is "sin" or "sinh"
                    ? $"{trig.Name}(c z) has simple zeros at z = {(trig.Name == "sin" ? "" : "i ")}nπ/c for every integer n; the zero at 0 is the factor c z and the pairs ±nπ/c are grouped so the exponential factors cancel."
                    : $"{trig.Name}(c z) has simple zeros at z = {(trig.Name == "cos" ? "" : "i ")}(2n − 1)π/(2c) for every integer n; the pairs ± are grouped so the exponential factors cancel.");
                reconstruct = _ => double.NaN;
                if (DoubleFunction.TryCompile2(term, z, k, out var term2) && DoubleFunction.TryCompile(prefactor ?? Ex.Int(1), z, out var pre, out _))
                    reconstruct = x => pre(x) * ProductClassifier.Extrapolate(m => { var p = 1.0; for (long j = 1; j <= m; j++) p *= term2(x, j); return p; }, 1).Value;
                break;
            }
            case FunctionExpression { Name: "cos", Arguments.Length: 1 } rc when IsSqrtOf(rc.Arguments[0], z):
            {
                answer = Ex.Fn("infprod", Ex.Sub(Ex.Int(1), Ex.Div(Ex.Mul(Ex.Int(4), Z), Ex.Pow(Ex.Mul(Ex.Sub(Ex.Mul(Ex.Int(2), K), Ex.Int(1)), Ex.Pi), 2))), K, Ex.Int(1));
                family = "cos-sqrt"; order = 0.5;
                notes.Add("cos(√z) is entire in z with simple zeros at z = ((2n − 1)π/2)², n ≥ 1.");
                reconstruct = x => ProductClassifier.Extrapolate(m => { var p = 1.0; for (long j = 1; j <= m; j++) p *= 1 - 4 * x / Math.Pow((2 * j - 1) * Math.PI, 2); return p; }, 1).Value;
                break;
            }
            case BinaryExpression { Operator: "/", Left: FunctionExpression { Name: "sin", Arguments.Length: 1 } sn } q when IsSqrtOf(sn.Arguments[0], z) && IsSqrtOf(q.Right, z):
            {
                answer = Ex.Fn("infprod", Ex.Sub(Ex.Int(1), Ex.Div(Z, Ex.Pow(Ex.Mul(K, Ex.Pi), 2))), K, Ex.Int(1));
                family = "sinc-sqrt"; order = 0.5;
                notes.Add("sin(√z)/√z is entire in z with simple zeros at z = (nπ)², n ≥ 1.");
                reconstruct = x => ProductClassifier.Extrapolate(m => { var p = 1.0; for (long j = 1; j <= m; j++) p *= 1 - x / Math.Pow(j * Math.PI, 2); return p; }, 1).Value;
                break;
            }
            case BinaryExpression when IsReciprocalGamma(f, z):
            {
                var euler = Ex.Sym("euler_gamma");
                var term = Ex.Mul(Ex.Add(Ex.Int(1), Ex.Div(Z, K)), Ex.Fn("exp", Ex.Neg(Ex.Div(Z, K))));
                answer = Ex.Mul(Ex.Mul(Z, Ex.Fn("exp", Ex.Mul(euler, Z))), Ex.Fn("infprod", term, K, Ex.Int(1)));
                family = "reciprocal-gamma"; order = 1;
                notes.Add("1/Γ(z) = z e^(γz) ∏ (1 + z/n) e^(−z/n), with γ the Euler-Mascheroni constant (written euler_gamma); the zeros are the non-positive integers, genus 1.");
                reconstruct = x => x * Math.Exp(0.5772156649015329 * x) * ProductClassifier.Extrapolate(m => { var p = 1.0; for (long j = 1; j <= m; j++) p *= (1 + x / j) * Math.Exp(-x / j); return p; }, 1).Value;
                break;
            }
            case FunctionExpression { Name: "exp", Arguments.Length: 1 } ex:
            {
                var argument = ex.Arguments[0];
                if (argument.TraversePreOrder().Any(node => node is FunctionExpression or BinaryExpression { Operator: "^" } && node != argument && !IsPolynomialPiece(node, z)))
                    throw new DistributionRefusal("unsupported:infinite-order", "The exponent is not a polynomial in the variable (a nested transcendental exponent such as exp(exp z)), so the function has infinite order and no finite genus.");
                if (!RPoly.TryParse(argument, z, out var poly) || poly.Degree < 1)
                    throw new DistributionRefusal("unsupported:infinite-order", "The exponent is not a non-constant polynomial in the variable, so the function is not of finite order in the registered class.");
                answer = f; family = "exp-polynomial"; order = poly.Degree;
                notes.Add($"exp of a polynomial of degree {poly.Degree} has no zeros: the Hadamard form is e^g(z) with g itself, genus {poly.Degree}, order {poly.Degree}.");
                reconstruct = _ => double.NaN;
                if (DoubleFunction.TryCompile(f, z, out var direct, out _)) reconstruct = direct;
                break;
            }
            default:
            {
                if (!RPoly.TryParse(f, z, out var poly) || poly.Degree < 1) throw Unsupported();
                var roots = new List<Rational>();
                var work = poly;
                while (work.Degree >= 1)
                {
                    var found = Distribution.RationalRoots(work).Select(r => (Rational?)r).FirstOrDefault();
                    if (found is not { } root) throw new DistributionRefusal("unsupported:irrational-zero", "The polynomial has a zero that is not rational, which this table cannot write exactly.");
                    roots.Add(root);
                    work = work.DivRem(new RPoly([-root, Rational.One])).Quotient;
                }
                var atOrigin = roots.Count(r => r == Rational.Zero);
                var constant = work.Lead;
                foreach (var r in roots.Where(r => r != Rational.Zero)) constant *= -r;
                ExpressionNode body = Ex.Rat(constant);
                if (atOrigin > 0) body = Ex.Mul(body, Ex.Pow(Z, atOrigin));
                foreach (var r in roots.Where(r => r != Rational.Zero)) body = Ex.Mul(body, Ex.Sub(Ex.Int(1), Ex.Div(Z, Ex.Rat(r))));
                answer = body; family = "polynomial"; order = 0;
                notes.Add("A polynomial is its leading constant times z^m times the finite product ∏ (1 − z/aₖ) over its nonzero zeros: order 0, genus 0, no exponential factor.");
                reconstruct = _ => double.NaN;
                if (DoubleFunction.TryCompile(answer, z, out var direct, out _)) reconstruct = direct;
                break;
            }
        }
        notes.Insert(0, $"Order ρ = {order.ToString(CultureInfo.InvariantCulture)}. Hadamard form for the {family} family: f(z) = z^m e^(g(z)) ∏ E_p(z/zₙ) with p ≤ ρ ≤ max(p, deg g).");
        var status = ApproximationStatus.Exact;
        if (DoubleFunction.TryCompile(f, z, out var original, out _))
        {
            var x = 0.7;
            var got = reconstruct(x);
            var want = original(x);
            if (double.IsFinite(got) && double.IsFinite(want) && Math.Abs(got - want) <= 1e-6 * (1 + Math.Abs(want)))
            {
                notes.Add($"Numerical reconstruction check at z = 0.7: the product gives {got.ToString("G10", CultureInfo.InvariantCulture)} against {want.ToString("G10", CultureInfo.InvariantCulture)} (partial products extrapolated, so the check is an estimate).");
                status = family is "polynomial" or "exp-polynomial" ? ApproximationStatus.Exact : ApproximationStatus.Estimate;
            }
            else
            {
                notes.Add($"The numerical reconstruction check at z = 0.7 disagrees: the product gives {got.ToString("G10", CultureInfo.InvariantCulture)} against {want.ToString("G10", CultureInfo.InvariantCulture)}.");
                status = ApproximationStatus.Unverified;
            }
        }
        else status = ApproximationStatus.Unverified;
        notes.Add("The infinite product is written with infprod(term, index, start).");
        return ApproximationOperations.Report(HadamardOperation, answer, status, notes);
    }

    private static bool IsGammaOf(ExpressionNode node, string z) => node is FunctionExpression { Name: "gamma" or "spgamma", Arguments.Length: 1 } g && g.Arguments[0] is SymbolExpression s && s.Name == z;

    private static bool IsReciprocalGamma(ExpressionNode f, string z)
        => f is BinaryExpression { Operator: "/" } q && Ex.IsOne(q.Left) && IsGammaOf(q.Right, z)
           || f is BinaryExpression { Operator: "^" } p && IsGammaOf(p.Left, z) && Ex.TryRational(p.Right, out var e) && e == -Rational.One;

    private static bool IsSqrtOf(ExpressionNode node, string z)
        => node is FunctionExpression { Name: "sqrt", Arguments.Length: 1 } r && r.Arguments[0] is SymbolExpression s && s.Name == z
           || node is BinaryExpression { Operator: "^", Left: SymbolExpression s2 } p && s2.Name == z && Ex.TryRational(p.Right, out var e) && e == new Rational(1, 2);

    private static bool IsPolynomialPiece(ExpressionNode node, string z) => node is BinaryExpression { Operator: "^" } p && Ex.TryRational(p.Right, out var e) && e.Denominator.IsOne && e.Numerator >= 0;

    // ---- Mittag-Leffler ------------------------------------------------------------------------------------------------------------

    private static SymbolicResult MittagLeffler(ImmutableArray<ExpressionNode> args)
    {
        var f = args[0];
        var names = f.TraversePreOrder().OfType<SymbolExpression>().Select(s => s.Name).Where(s => s is not ("i" or "e" or "pi")).Distinct().ToList();
        if (names.Count != 1) throw new DistributionRefusal(DistributionCodes.InputForm, "The function must depend on exactly one variable.");
        var z = names[0];
        var k = FreshIndex(z);
        var shape = Match(f, z);
        if (shape is null)
            throw new DistributionRefusal("unsupported:meromorphic-form", "The function is not one of the registered forms pi cot(pi z), pi csc(pi z), pi² csc(pi z)².");
        var Z = Ex.Sym(z);
        var K = Ex.Sym(k);
        ExpressionNode answer;
        string poles;
        Func<double, double> sum;
        double gamma;
        switch (shape)
        {
            case "cot":
                answer = Ex.Add(Ex.Div(Ex.Int(1), Z), Ex.Fn("infsum", Ex.Div(Ex.Mul(Ex.Int(2), Z), Ex.Sub(Ex.Pow(Z, 2), Ex.Pow(K, 2))), K, Ex.Int(1)));
                poles = "simple poles at every integer n with residue 1 (the principal part 1/(z − n), grouped over ±n so the series converges)";
                sum = x => 1 / x + ProductClassifier.Extrapolate(m => { var s = 0.0; for (long j = 1; j <= m; j++) s += 2 * x / (x * x - (double)j * j); return s; }, 1).Value;
                gamma = 1;
                break;
            case "csc":
                answer = Ex.Add(Ex.Div(Ex.Int(1), Z), Ex.Fn("infsum", Ex.Mul(Ex.Pow(Ex.Int(-1), K), Ex.Div(Ex.Mul(Ex.Int(2), Z), Ex.Sub(Ex.Pow(Z, 2), Ex.Pow(K, 2)))), K, Ex.Int(1)));
                poles = "simple poles at every integer n with residue (−1)^n";
                sum = x => 1 / x + ProductClassifier.Extrapolate(m => { var s = 0.0; for (long j = 1; j <= m; j++) s += (j % 2 == 0 ? 1 : -1) * 2 * x / (x * x - (double)j * j); return s; }, 2).Value;
                gamma = 2;
                break;
            default:
                answer = Ex.Add(Ex.Div(Ex.Int(1), Ex.Pow(Z, 2)), Ex.Fn("infsum", Ex.Add(Ex.Div(Ex.Int(1), Ex.Pow(Ex.Sub(Z, K), 2)), Ex.Div(Ex.Int(1), Ex.Pow(Ex.Add(Z, K), 2))), K, Ex.Int(1)));
                poles = "double poles at every integer n with principal part 1/(z − n)² and no 1/(z − n) term";
                sum = x => 1 / (x * x) + ProductClassifier.Extrapolate(m => { var s = 0.0; for (long j = 1; j <= m; j++) s += 1 / Math.Pow(x - j, 2) + 1 / Math.Pow(x + j, 2); return s; }, 1).Value;
                gamma = 1;
                break;
        }
        var notes = new List<string>
        {
            $"Mittag-Leffler expansion over the {poles}. infsum(term, index, start) is written, not evaluated.",
            "The expansion is the sum of the principal parts at the poles; the entire remainder is 0 here because the function is bounded on the squares through the half-integers.",
        };
        var status = ApproximationStatus.Estimate;
        if (DoubleFunction.TryCompile(f, z, out var original, out _))
        {
            var x = 0.37;
            var got = sum(x);
            var want = original(x);
            if (Math.Abs(got - want) <= 1e-6 * (1 + Math.Abs(want))) notes.Add($"Numerical check at z = 0.37: the sum gives {got.ToString("G10", CultureInfo.InvariantCulture)} against {want.ToString("G10", CultureInfo.InvariantCulture)} (extrapolated partial sums, so an estimate).");
            else { notes.Add($"The numerical check at z = 0.37 disagrees: {got.ToString("G10", CultureInfo.InvariantCulture)} against {want.ToString("G10", CultureInfo.InvariantCulture)}."); status = ApproximationStatus.Unverified; }
        }
        else status = ApproximationStatus.Unverified;
        _ = gamma;
        return ApproximationOperations.Report(MittagLefflerOperation, answer, status, notes);
    }

    private static string? Match(ExpressionNode f, string z)
    {
        (string Shape, string Text)[] candidates =
        [
            ("cot", "pi*cot(pi*{z})"), ("cot", "pi*cos(pi*{z})/sin(pi*{z})"),
            ("csc", "pi*csc(pi*{z})"), ("csc", "pi/sin(pi*{z})"),
            ("csc2", "pi^2*csc(pi*{z})^2"), ("csc2", "pi^2/sin(pi*{z})^2"),
        ];
        foreach (var (shape, text) in candidates)
            if (Parse(text.Replace("{z}", z)).CanonicalForm == f.CanonicalForm) return shape;
        return null;
    }
}
