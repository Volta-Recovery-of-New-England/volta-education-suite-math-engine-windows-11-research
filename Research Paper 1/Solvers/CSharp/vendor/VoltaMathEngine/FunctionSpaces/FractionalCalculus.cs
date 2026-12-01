using System.Collections.Immutable;
using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.SpecialFunctions.Named;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Transforms;
using VoltaMathEngine.Ui;

namespace VoltaMathEngine.FunctionSpaces;

/// <summary>One term c·x^β of a sum of powers, with an exact coefficient and a rational exponent.</summary>
public sealed record PowerTerm(ExpressionNode Coefficient, Rational Exponent);

/// <summary>The convention of a fractional derivative. The three are different operators and are never converted into one another silently.</summary>
public enum FractionalConvention
{
    /// <summary>Riemann–Liouville, D^α = Dⁿ I^(n−α), with n = ⌈α⌉.</summary>
    RiemannLiouville,

    /// <summary>Caputo, ᶜD^α = I^(n−α) Dⁿ.</summary>
    Caputo,

    /// <summary>Grünwald–Letnikov, the limit of fractional backward differences, used as a first-order approximation of the Riemann–Liouville derivative.</summary>
    GrunwaldLetnikov,
}

/// <summary>
/// A fractional operator's result: a closed form when one was found, a value when a point was given, and for a numerical route the resolutions used,
/// the differences between successive ones, the observed order and the Richardson error estimate.
/// </summary>
public sealed record FractionalResult(
    string Route,
    ExpressionNode? ClosedForm,
    Complex? Value,
    ImmutableArray<int> Levels,
    ImmutableArray<double> Differences,
    double ObservedRate,
    double ErrorEstimate);

/// <summary>
/// A term c·x^γ, or c·x^γ·E_{1,γ+1}(k x) when <paramref name="Rate"/> is set; e^(kx) is the case γ = 0. The exponent is γ = Power + Shift, where the
/// shift is the non-rational part a non-rational order adds (null when the exponent is rational) and <paramref name="ShiftValue"/> is its value.
/// </summary>
internal sealed record FractionalAtom(ExpressionNode Coefficient, Rational Power, ExpressionNode? Rate, ExpressionNode? Shift = null, double ShiftValue = 0);

/// <summary>An order α: its value, its exact rational value when it has one, and the expression it is written as.</summary>
internal readonly record struct FractionalOrder(double Value, Rational? Exact, ExpressionNode Node)
{
    internal static FractionalOrder Of(Rational q) => new(FractionalCalculus.ToDouble(q), q, Ex.Rat(q));

    /// <summary>The order plus a rational shift.</summary>
    internal FractionalOrder Plus(Rational shift)
        => Exact is { } q ? Of(q + shift) : new(Value + FractionalCalculus.ToDouble(shift), null, Ex.SimplifyKeeping(Ex.Add(Node, Ex.Rat(shift)), []));

    internal FractionalOrder Negated => Exact is { } q ? Of(-q) : new(-Value, null, Ex.SimplifyKeeping(Ex.Neg(Node), []));

    /// <summary>The order as the notes write it: the rational number, or the expression it was given as.</summary>
    internal string Text => Exact is { } q ? q.ToString() : ReadableMathFormatter.Format(Node);
}

/// <summary>
/// Fractional integrals and derivatives with base point 0. The Riemann–Liouville integral is I^α f(x) = (1/Γ(α)) ∫₀ˣ (x − t)^(α−1) f(t) dt, the
/// Riemann–Liouville derivative D^α = Dⁿ I^(n−α) and the Caputo derivative I^(n−α) Dⁿ with n = ⌈α⌉. On sums of powers and exponentials they act exactly,
/// through D^α x^β = Γ(β + 1)/Γ(β + 1 − α) x^(β−α) for β &gt; −1 and D^α e^(kx) = x^(−α) E_{1,1−α}(kx); elsewhere they are evaluated by product integration of the
/// defining integral with an error estimate. The Caputo equation ᶜD^α y = f(t, y) is solved with Mittag-Leffler functions when it is linear and by the fractional
/// Adams–Bashforth–Moulton method otherwise.
/// </summary>
public static class FractionalCalculus
{
    /// <summary>The step counts of the Grünwald–Letnikov approximation, each twice the one before.</summary>
    public static readonly ImmutableArray<int> GrunwaldLevels = [100, 200, 400, 800, 1600, 3200];

    /// <summary>The finest step count of the Adams method when none is given.</summary>
    public const int DefaultAdamsSteps = 640;

    /// <summary>The largest step count of the Adams method, whose cost grows like N².</summary>
    public const int MaximumAdamsSteps = 5120;

    /// <summary>The relative difference within which an independent quadrature confirms a closed form.</summary>
    private const double CheckTolerance = 1e-8;

    /// <summary>The point at which a closed form is checked when no evaluation point is given.</summary>
    private const double CheckPoint = 0.7;

    /// <summary>How far below the stated order the observed order of the Adams method may fall before the order is reported as unverified.</summary>
    private const double OrderSlack = 0.25;

    /// <summary>
    /// The panel counts of the product rule for a fractional integral at a point off the exact class, each twice the one before. The integrand is known,
    /// so a level costs O(N), and each mesh contains the one before it.
    /// </summary>
    public static readonly ImmutableArray<int> ProductLevels = [64, 128, 256, 512, 1024, 2048, 4096, 8192, 16384, 32768, 65536];

    /// <summary>Successive product-rule values that agree to this (relative) are converged to rounding.</summary>
    private const double ProductAgreement = 1e-13;

    /// <summary>How many times the error estimate the product rule may differ from the independent quadrature before it is reported as unverified.</summary>
    private const double ProductCheckFactor = 10;

    // ---- sums of powers ---------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// Reads f as a finite sum Σ cₖ x^βₖ with rational βₖ and coefficients free of x (a polynomial, x^(3/2), sqrt(x), c/x^q and products of such
    /// factors). Terms with the same exponent are merged. Null when f is not of that form.
    /// </summary>
    internal static List<PowerTerm>? PowerSum(ExpressionNode f, string x)
    {
        var terms = new List<(bool Negative, ExpressionNode Term)>();
        Terms(f, false, terms);
        var merged = new List<PowerTerm>();
        foreach (var (negative, term) in terms)
        {
            var exponent = Rational.Zero;
            var constants = new List<ExpressionNode>();
            if (!Factor(term, false, x, ref exponent, constants)) return null;
            ExpressionNode c = constants.Count == 0 ? Ex.Int(1) : constants.Aggregate(Ex.Mul);
            if (negative) c = Ex.Neg(c);
            var index = merged.FindIndex(m => m.Exponent == exponent);
            if (index < 0) merged.Add(new(c, exponent));
            else merged[index] = merged[index] with { Coefficient = Ex.Add(merged[index].Coefficient, c) };
        }
        return [.. merged.Select(static m => m with { Coefficient = Ex.SimplifyKeeping(m.Coefficient, []) }).Where(static m => !IsZero(m.Coefficient)).OrderBy(static m => m.Exponent)];
    }

    private static bool IsZero(ExpressionNode node) => Ex.TryRational(node, out var r) && r == Rational.Zero;

    private static void Terms(ExpressionNode node, bool negative, List<(bool, ExpressionNode)> terms)
    {
        switch (node)
        {
            case BinaryExpression { Operator: "+" } sum: Terms(sum.Left, negative, terms); Terms(sum.Right, negative, terms); break;
            case BinaryExpression { Operator: "-" } difference: Terms(difference.Left, negative, terms); Terms(difference.Right, !negative, terms); break;
            case UnaryExpression { Operator: "-" } minus: Terms(minus.Operand, !negative, terms); break;
            default: terms.Add((negative, node)); break;
        }
    }

    private static bool Factor(ExpressionNode node, bool denominator, string x, ref Rational exponent, List<ExpressionNode> constants)
    {
        switch (node)
        {
            case BinaryExpression { Operator: "*" } product:
                return Factor(product.Left, denominator, x, ref exponent, constants) && Factor(product.Right, denominator, x, ref exponent, constants);
            case BinaryExpression { Operator: "/" } quotient:
                return Factor(quotient.Left, denominator, x, ref exponent, constants) && Factor(quotient.Right, !denominator, x, ref exponent, constants);
            case UnaryExpression { Operator: "-" } minus:
                constants.Add(Ex.Int(-1));
                return Factor(minus.Operand, denominator, x, ref exponent, constants);
        }
        if (!Ex.Mentions(node, x))
        {
            constants.Add(denominator ? Ex.Div(Ex.Int(1), node) : node);
            return true;
        }
        Rational power;
        if (node is SymbolExpression s && s.Name == x) power = Rational.One;
        else if (node is FunctionExpression { Name: "sqrt", Arguments: [SymbolExpression { Name: var r }] } && r == x) power = new Rational(1, 2);
        else if (node is BinaryExpression { Operator: "^", Left: SymbolExpression b, Right: var e } && b.Name == x && Ex.TryRational(Ex.SimplifyKeeping(e, []), out var q)) power = q;
        else return false;
        exponent = denominator ? exponent - power : exponent + power;
        return true;
    }

    internal static bool IsInteger(Rational r) => r.Denominator == BigInteger.One;

    /// <summary>An exponent as the notes write it: 2, or (3/2) and (−1) in parentheses so that x^(3/2) reads as one power.</summary>
    internal static string PowerText(Rational r) => IsInteger(r) && r >= Rational.Zero ? r.ToString() : $"({r})";

    internal static double ToDouble(Rational r) => r.ToDouble();

    /// <summary>Γ(q) as an exact expression: (q − 1)! for a positive integer, a rational multiple of √π for a half-integer, gamma(q) otherwise.</summary>
    internal static ExpressionNode GammaNode(Rational q)
    {
        if (IsInteger(q) && q > Rational.Zero)
        {
            var factorial = BigInteger.One;
            for (var k = BigInteger.One; k < q.Numerator; k++) factorial *= k;
            return Ex.Rat(new Rational(factorial, 1));
        }
        if (q.Denominator == 2)
        {
            // Γ(1/2) = √π and Γ(z + 1) = z Γ(z), stepped up or down from 1/2.
            var c = Rational.One;
            for (var z = new Rational(1, 2); z < q; z += Rational.One) c *= z;
            for (var z = new Rational(1, 2); z > q; z -= Rational.One) c /= z - Rational.One;
            return Ex.Mul(Ex.Rat(c), Ex.Fn("sqrt", Ex.Sym("pi")));
        }
        return Ex.Fn("gamma", Ex.Rat(q));
    }

    /// <summary>Γ(p)/Γ(q) for p &gt; 0 as an exact expression: 0 when q is a pole (a non-positive integer), a rational when p − q is an integer.</summary>
    internal static ExpressionNode GammaRatio(Rational p, Rational q)
    {
        if (IsInteger(q) && q <= Rational.Zero) return Ex.Int(0);
        var gap = p - q;
        if (IsInteger(gap) && BigInteger.Abs(gap.Numerator) <= 200)
        {
            var value = Rational.One;
            if (gap >= Rational.Zero) for (var z = q; z < p; z += Rational.One) value *= z;
            else for (var z = p; z < q; z += Rational.One) value /= z;
            return Ex.Rat(value);
        }
        // Integers and half-integers have Γ equal to a rational times √π⁰ or √π¹, so the quotient folds into one rational and a power of √π:
        // Γ(3)/Γ(5/2) = 2/((3/4)√π) is written 8/(3√π).
        if (GammaParts(p) is var (a, s) && GammaParts(q) is var (b, t))
        {
            var rational = Ex.Rat(a / b);
            return (s - t) switch
            {
                0 => rational,
                1 => Ex.Mul(rational, Ex.Fn("sqrt", Ex.Sym("pi"))),
                _ => Ex.Div(rational, Ex.Fn("sqrt", Ex.Sym("pi")))
            };
        }
        return Ex.Div(GammaNode(p), GammaNode(q));
    }

    /// <summary>Γ(q) = c·√π^k for a positive integer (k = 0) or a half-integer (k = 1); null otherwise.</summary>
    private static (Rational Coefficient, int SqrtPiPower)? GammaParts(Rational q)
    {
        if (IsInteger(q) && q > Rational.Zero)
        {
            var factorial = BigInteger.One;
            for (var k = BigInteger.One; k < q.Numerator; k++) factorial *= k;
            return (new Rational(factorial, 1), 0);
        }
        if (q.Denominator != 2 || BigInteger.Abs(q.Numerator) > 401) return null;
        var c = Rational.One;
        for (var z = new Rational(1, 2); z < q; z += Rational.One) c *= z;
        for (var z = new Rational(1, 2); z > q; z -= Rational.One) c /= z - Rational.One;
        return (c, 1);
    }

    /// <summary>
    /// The Riemann–Liouville operator of order <paramref name="order"/> with base point 0 on a sum of powers: a derivative for order &gt; 0, an integral for
    /// order &lt; 0, D^α x^β = Γ(β + 1)/Γ(β + 1 − α) x^(β−α). Null when a term has β ≤ −1, where the operator is not defined.
    /// </summary>
    internal static ExpressionNode? RiemannLiouvillePowers(IReadOnlyList<PowerTerm> terms, string x, Rational order)
    {
        ExpressionNode total = Ex.Int(0);
        foreach (var term in terms)
        {
            if (term.Exponent <= -Rational.One) return null;
            var p = term.Exponent + Rational.One;
            var ratio = GammaRatio(p, p - order);
            total = Ex.Add(total, Ex.Mul(Ex.Mul(term.Coefficient, ratio), Ex.Pow(Ex.Sym(x), Ex.Rat(term.Exponent - order))));
        }
        return Ex.SimplifyKeeping(total, []);
    }

    // ---- sums of powers and exponentials ----------------------------------------------------------------------------------------------------------

    /// <summary>
    /// Reads f as a sum of terms c·x^β (rational β) and c·e^(kx + b) with real constants k and b. Null when a term is neither, or is a product of a
    /// power of x with an exponential.
    /// </summary>
    internal static List<FractionalAtom>? Atoms(ExpressionNode f, string x)
    {
        var terms = new List<(bool Negative, ExpressionNode Term)>();
        Terms(f, false, terms);
        var atoms = new List<FractionalAtom>();
        foreach (var (negative, term) in terms)
        {
            var exponent = Rational.Zero;
            var constants = new List<ExpressionNode>();
            ExpressionNode? rate = null;
            if (!AtomFactor(term, false, x, ref exponent, constants, ref rate)) return null;
            ExpressionNode c = constants.Count == 0 ? Ex.Int(1) : constants.Aggregate(Ex.Mul);
            if (negative) c = Ex.Neg(c);
            if (rate is not null)
            {
                rate = Ex.SimplifyKeeping(rate, []);
                if (IsZero(rate)) rate = null;
                else if (exponent != Rational.Zero) return null;
            }
            var index = rate is null ? atoms.FindIndex(a => a.Rate is null && a.Power == exponent) : -1;
            if (index < 0) atoms.Add(new(c, exponent, rate));
            else atoms[index] = atoms[index] with { Coefficient = Ex.Add(atoms[index].Coefficient, c) };
        }
        return [.. atoms.Select(static a => a with { Coefficient = Ex.SimplifyKeeping(a.Coefficient, []) }).Where(static a => !IsZero(a.Coefficient))];
    }

    private static bool AtomFactor(ExpressionNode node, bool denominator, string x, ref Rational exponent, List<ExpressionNode> constants, ref ExpressionNode? rate)
    {
        switch (node)
        {
            case BinaryExpression { Operator: "*" } product:
                return AtomFactor(product.Left, denominator, x, ref exponent, constants, ref rate) && AtomFactor(product.Right, denominator, x, ref exponent, constants, ref rate);
            case BinaryExpression { Operator: "/" } quotient:
                return AtomFactor(quotient.Left, denominator, x, ref exponent, constants, ref rate) && AtomFactor(quotient.Right, !denominator, x, ref exponent, constants, ref rate);
            case UnaryExpression { Operator: "-" } minus:
                constants.Add(Ex.Int(-1));
                return AtomFactor(minus.Operand, denominator, x, ref exponent, constants, ref rate);
        }
        if (ExponentArgument(node) is { } argument && Ex.Mentions(argument, x))
        {
            // e^(kx + b) with constant k and b: the slope must be free of x and real.
            var slope = Differentiate(argument, x);
            if (slope is null || Ex.Mentions(slope, x) || IntegralSupport.Constant(slope) is not { } k || k.Imaginary != 0) return false;
            var intercept = Ex.SimplifyKeeping(Ex.Substitute(argument, x, Ex.Int(0)), []);
            if (!IsZero(intercept)) constants.Add(Ex.Fn("exp", denominator ? Ex.Neg(intercept) : intercept));
            var signed = denominator ? Ex.Neg(slope) : slope;
            rate = rate is null ? signed : Ex.Add(rate, signed);
            return true;
        }
        return Factor(node, denominator, x, ref exponent, constants);
    }

    private static ExpressionNode? ExponentArgument(ExpressionNode node) => node switch
    {
        FunctionExpression { Name: "exp", Arguments: [var argument] } => argument,
        BinaryExpression { Operator: "^", Left: SymbolExpression { Name: "e" } or NamedConstantExpression { Name: "e" }, Right: var argument } => argument,
        _ => null,
    };

    /// <summary>
    /// The Riemann–Liouville operator of order ν (a derivative for ν &gt; 0, an integral for ν &lt; 0) on one term: the power rule on c·x^β, and
    /// c·x^γ E_{1,γ+1}(kx) ↦ c·x^(γ−ν) E_{1,γ+1−ν}(kx), the power rule applied to each term of the series. Null when the result is zero.
    /// </summary>
    private static FractionalAtom? RiemannLiouvilleAtom(FractionalAtom atom, FractionalOrder order, string x)
    {
        if (atom.Power <= -Rational.One)
            throw new IntegralRefusal(FunctionSpaceCodes.DomainBeta, $"f has the term {x}^{FractionalCalculus.PowerText(atom.Power)}; the power rule needs β > −1, where the defining integral converges at 0.");
        if (atom.Rate is not null) return Lower(atom, order);
        var p = atom.Power + Rational.One;
        // Γ(p)/Γ(p − ν): exact for a rational order. An order written in a form the rational reader does not take can still land p − ν on a pole of Γ
        // (a non-positive integer), where 1/Γ vanishes and so does the term.
        var gap = order.Negated.Plus(p);
        if (order.Exact is null && gap.Value <= 0 && gap.Value == Math.Floor(gap.Value)) return null;
        var ratio = order.Exact is { } q ? GammaRatio(p, p - q) : Ex.Div(GammaNode(p), GammaOf(gap));
        return IsZero(ratio) ? null : Lower(new(Ex.Mul(atom.Coefficient, ratio), atom.Power, null), order);
    }

    /// <summary>The term with its exponent lowered by the order ν.</summary>
    private static FractionalAtom Lower(FractionalAtom atom, FractionalOrder order) => order.Exact is { } q
        ? atom with { Power = atom.Power - q }
        : atom with { Shift = Ex.SimplifyKeeping(atom.Shift is null ? Ex.Neg(order.Node) : Ex.Sub(atom.Shift, order.Node), []), ShiftValue = atom.ShiftValue - order.Value };

    /// <summary>Γ(z) as an expression: <see cref="GammaNode"/> for a rational z, gamma(z) otherwise.</summary>
    private static ExpressionNode GammaOf(FractionalOrder z) => z.Exact is { } q ? GammaNode(q) : Ex.Fn("gamma", z.Node);

    private static bool ZeroExponent(FractionalAtom atom) => atom.Shift is null && atom.Power == Rational.Zero;

    private static double ExponentValue(FractionalAtom atom) => ToDouble(atom.Power) + atom.ShiftValue;

    /// <summary>The exponent plus <paramref name="plus"/> as an expression.</summary>
    private static ExpressionNode ExponentNode(FractionalAtom atom, int plus = 0)
        => atom.Shift is null ? Ex.Rat(atom.Power + new Rational(plus, 1)) : Ex.SimplifyKeeping(Ex.Add(Ex.Rat(atom.Power + new Rational(plus, 1)), atom.Shift), []);

    /// <summary>
    /// The Caputo derivative of order α, n − 1 &lt; α &lt; n, on one term of f: Dⁿ removes the powers xᵏ with k &lt; n, a power β &gt; n − 1 follows the power rule,
    /// and ᶜD^α e^(kx) = kⁿ x^(n−α) E_{1,n+1−α}(kx). A non-integer power β &lt; n − 1 makes Dⁿ f non-integrable at 0, so the derivative is not defined.
    /// </summary>
    private static FractionalAtom? CaputoAtom(FractionalAtom atom, FractionalOrder order, int n, string x)
    {
        if (atom.Power <= -Rational.One)
            throw new IntegralRefusal(FunctionSpaceCodes.DomainBeta, $"f has the term {x}^{FractionalCalculus.PowerText(atom.Power)}; the power rule needs β > −1, where the defining integral converges at 0.");
        // The exponential terms read from f have γ = 0, so Dⁿ e^(kx) = kⁿ e^(kx) and I^(n−α) of it follows the series rule.
        if (atom.Rate is { } k) return Lower(new(Ex.Mul(atom.Coefficient, Ex.Pow(k, Ex.Int(n))), new Rational(n, 1), k), order);
        if (IsInteger(atom.Power) && atom.Power < new Rational(n, 1)) return null;
        if (atom.Power > new Rational(n - 1, 1)) return RiemannLiouvilleAtom(atom, order, x);
        throw new IntegralRefusal(FunctionSpaceCodes.SmoothnessFailed,
            $"f has the term {x}^{FractionalCalculus.PowerText(atom.Power)}, so its derivative of order {n} has the term {x}^{FractionalCalculus.PowerText(atom.Power - new Rational(n, 1))}, which is not integrable at 0; the Caputo derivative of order {order.Text} is not defined, while the Riemann–Liouville derivative is.");
    }

    private static ExpressionNode AtomNode(FractionalAtom atom, string x)
    {
        ExpressionNode result = atom.Coefficient;
        if (!ZeroExponent(atom)) result = Ex.Mul(result, Ex.Pow(Ex.Sym(x), ExponentNode(atom)));
        if (atom.Rate is { } k)
            result = Ex.Mul(result, ZeroExponent(atom)
                ? Ex.Fn("exp", Ex.Mul(k, Ex.Sym(x)))
                : Ex.Fn("spml", Ex.Int(1), ExponentNode(atom, 1), Ex.Mul(k, Ex.Sym(x))));
        return result;
    }

    private static ExpressionNode AtomSum(IEnumerable<FractionalAtom> atoms, string x)
        => Ex.SimplifyKeeping(atoms.Select(a => AtomNode(a, x)).Aggregate((ExpressionNode)Ex.Int(0), Ex.Add), []);

    /// <summary>The value of a sum of terms at x, with the Mittag-Leffler values from their provider and their statuses collected.</summary>
    private static Complex Evaluate(IReadOnlyList<FractionalAtom> atoms, double x, List<ApproximationStatus> statuses)
    {
        var sum = Complex.Zero;
        foreach (var atom in atoms)
        {
            var c = IntegralSupport.Constant(atom.Coefficient)
                ?? throw new IntegralRefusal(FunctionSpaceCodes.InvalidArgument, "A coefficient of the result could not be evaluated as a number.");
            var term = c * (ZeroExponent(atom) ? 1 : Math.Pow(x, ExponentValue(atom)));
            if (atom.Rate is { } k)
            {
                var rate = IntegralSupport.Constant(k)!.Value.Real;
                var b = ExponentValue(atom) + 1;
                var ml = MittagLefflerFunction.Value(1, b, rate * x);
                if (ml.IsRefusal)
                    throw new IntegralRefusal(FunctionSpaceCodes.ResourceLimited, $"The Mittag-Leffler provider refused E_(1,{IntegralSupport.G(b)})({IntegralSupport.G(rate * x)}): {ml.Refusal}");
                statuses.Add(ml.Status);
                term *= ml.Value;
            }
            sum += term;
        }
        return sum;
    }

    // ---- quadrature of the defining integrals -----------------------------------------------------------------------------------------------------

    /// <summary>
    /// The Riemann–Liouville derivative of order μ, 0 &lt; μ &lt; 1, at x &gt; 0 for an absolutely continuous f:
    /// D^μ f(x) = f(0) x^(−μ)/Γ(1 − μ) + (1/Γ(1 − μ)) ∫₀ˣ (x − t)^(−μ) f′(t) dt, the integral by tanh-sinh quadrature.
    /// </summary>
    internal static Complex RiemannLiouvilleDerivative(Func<double, Complex> f, Func<double, Complex> derivative, double mu, double x)
    {
        var g = VoltaMathEngine.SpecialFunctions.RealSpecialFunctions.Gamma(1 - mu);
        var integral = IntegralSupport.IntegrateSingular((t, _, toRight) => Math.Pow(toRight, -mu) * derivative(t), 0, x);
        return (f(0) * Math.Pow(x, -mu) + integral) / g;
    }

    /// <summary>The Riemann–Liouville integral I^α f(x) = (1/Γ(α)) ∫₀ˣ (x − t)^(α−1) f(t) dt for α &gt; 0, by tanh-sinh quadrature.</summary>
    internal static Complex RiemannLiouvilleIntegral(Func<double, Complex> f, double alpha, double x)
        => IntegralSupport.IntegrateSingular((t, _, toRight) => Math.Pow(toRight, alpha - 1) * f(t), 0, x) / VoltaMathEngine.SpecialFunctions.RealSpecialFunctions.Gamma(alpha);

    /// <summary>The symbolic derivative from the calculus provider, simplified; null when it has none.</summary>
    internal static ExpressionNode? Differentiate(ExpressionNode f, string x, int order = 1)
    {
        var current = f;
        for (var k = 0; k < order; k++)
        {
            var result = new CalculusDifferentiator().Differentiate(current, x, new DerivativeOptions(Simplify: true, MaxNodes: 1200));
            if (!result.IsExact || result.Expression is null) return null;
            current = result.Expression;
        }
        return current;
    }

    private static string Prime(int k) => k switch { 0 => "f", 1 => "f′", 2 => "f″", _ => $"f^({k})" };

    private static string Name(FractionalConvention convention) => convention switch
    {
        FractionalConvention.RiemannLiouville => "Riemann–Liouville",
        FractionalConvention.Caputo => "Caputo",
        _ => "Grünwald–Letnikov",
    };

    /// <summary>
    /// The operator at x by quadrature of its definition, independently of the power rule: I^α f for a null convention, ᶜD^α f = I^(n−α) f^(n), and
    /// D^α f = ᶜD^α f + Σ_{k&lt;n} f^(k)(0) x^(k−α)/Γ(k + 1 − α), with the derivatives from the calculus provider.
    /// </summary>
    private static Complex Quadrature(ExpressionNode f, string x, double alpha, FractionalConvention? convention, double at)
    {
        var (integrand, mu, initial) = Reduce(f, x, alpha, convention, at);
        var integral = RiemannLiouvilleIntegral(integrand, mu, at);
        if (convention is null)
            return IntegralSupport.IsFinite(integral) ? integral
                : throw new IntegralRefusal(FunctionSpaceCodes.ResourceLimited, "The tanh-sinh quadrature of the defining integral did not settle, so f may not be integrable on [0, x0].");
        var n = (int)Math.Ceiling(alpha);
        if (!IntegralSupport.IsFinite(integral))
            throw new IntegralRefusal(FunctionSpaceCodes.SmoothnessFailed, $"The integral I^(n−α) of {Prime(n)} did not converge, so {Prime(n)} is not integrable on [0, x] and f is not smooth enough for this derivative.");
        return integral + initial;
    }

    /// <summary>
    /// Every operator here as one fractional integral plus initial-value terms: I^α f is (f, α, 0); ᶜD^α f is (f^(n), n − α, 0); and D^α f is
    /// (f^(n), n − α, Σ_{k&lt;n} f^(k)(0) x^(k−α)/Γ(k + 1 − α)), with the derivatives from the calculus provider and each f^(k)(0), k &lt; n, required finite.
    /// </summary>
    private static (Func<double, Complex> Integrand, double Order, Complex Initial) Reduce(ExpressionNode f, string x, double alpha, FractionalConvention? convention, double at)
    {
        var compiled = IntegralSupport.TryCompile(f, x)
            ?? throw new IntegralRefusal(FunctionSpaceCodes.InvalidArgument, $"f could not be evaluated as a function of {x}.");
        if (convention is null) return (compiled, alpha, Complex.Zero);
        var n = (int)Math.Ceiling(alpha);
        var initial = Complex.Zero;
        var current = f;
        var currentCompiled = compiled;
        for (var k = 0; k < n; k++)
        {
            var value = currentCompiled(0);
            if (!IntegralSupport.IsFinite(value))
                throw new IntegralRefusal(FunctionSpaceCodes.SmoothnessFailed, $"{Prime(k)}(0) is not finite, so f is not smooth enough at 0 for the {Name(convention.Value)} derivative of order {IntegralSupport.G(alpha)} by its defining integral.");
            initial += value * Math.Pow(at, k - alpha) / VoltaMathEngine.SpecialFunctions.RealSpecialFunctions.Gamma(k + 1 - alpha);
            current = Differentiate(current, x)
                ?? throw new IntegralRefusal(FunctionSpaceCodes.SmoothnessFailed, $"The calculus provider has no derivative of order {k + 1} of f, which the {Name(convention.Value)} derivative of order {IntegralSupport.G(alpha)} needs.");
            currentCompiled = IntegralSupport.TryCompile(current, x)
                ?? throw new IntegralRefusal(FunctionSpaceCodes.SmoothnessFailed, $"The derivative of order {k + 1} of f could not be evaluated.");
        }
        return (currentCompiled, n - alpha, convention == FractionalConvention.Caputo ? Complex.Zero : initial);
    }

    // ---- product integration ----------------------------------------------------------------------------------------------------------------------

    private static readonly Lazy<(double[] Nodes, double[] Weights)> PanelRule = new(() => IntegralSupport.GaussLegendre(8, 0, 1));

    /// <summary>
    /// ωₖ = ∫₀^x0 (x0 − t)^(μ−1) φₖ(t) dt for the hat functions φₖ of the mesh, whose last point is x0. On a panel [l, r] of width h, in the distance
    /// s = x0 − t from s₁ = x0 − r to s₂ = x0 − l, the left hat is (s − s₁)/h and the right hat (s₂ − s)/h. Near x0 (s₁ &lt; 2h) the moments of s^(μ−1)
    /// are taken in closed form; farther away, where the closed form loses digits to cancellation (the weight is about h s^(μ−1) while the moments
    /// are about s^μ), the panel integrand is analytic and the 8-point Gauss–Legendre rule integrates it to rounding.
    /// </summary>
    internal static double[] ProductWeights(double[] mesh, double mu)
    {
        var n = mesh.Length - 1;
        var x0 = mesh[n];
        var weights = new double[n + 1];
        for (var k = 0; k < n; k++)
        {
            var h = mesh[k + 1] - mesh[k];
            if (h <= 0) continue;
            var (left, right) = PanelWeights(x0 - mesh[k + 1], h, mu);
            weights[k] += left;
            weights[k + 1] += right;
        }
        return weights;
    }

    /// <summary>The weights of one panel for its left and right mesh point, from s₁ (the distance of its right end to x0) and its width h.</summary>
    private static (double Left, double Right) PanelWeights(double s1, double h, double mu)
    {
        if (s1 >= 2 * h)
        {
            var (nodes, panelWeights) = PanelRule.Value;
            double left = 0, right = 0;
            for (var q = 0; q < nodes.Length; q++)
            {
                var w = panelWeights[q] * Math.Pow(s1 + h * nodes[q], mu - 1);
                left += w * nodes[q];
                right += w * (1 - nodes[q]);
            }
            return (left * h, right * h);
        }
        var s2 = s1 + h;
        var i0 = (Math.Pow(s2, mu) - Math.Pow(s1, mu)) / mu;
        var i1 = (Math.Pow(s2, mu + 1) - Math.Pow(s1, mu + 1)) / (mu + 1);
        return ((i1 - s1 * i0) / h, (s2 * i0 - i1) / h);
    }

    /// <summary>
    /// (1/Γ(μ)) ∫₀^x0 (x0 − t)^(μ−1) g(t) dt with g replaced by its piecewise linear interpolant on the mesh and the weights exact. When g(0) is not
    /// finite (an integrable singularity of g at 0) the first panel uses the value at its midpoint times the exact integral of the kernel over it.
    /// </summary>
    internal static Complex ProductIntegral(Func<double, Complex> g, double mu, double[] mesh)
    {
        var weights = ProductWeights(mesh, mu);
        var x0 = mesh[^1];
        var sum = Complex.Zero;
        var start = 0;
        var g0 = g(mesh[0]);
        if (!IntegralSupport.IsFinite(g0))
        {
            var middle = g(mesh[1] / 2);
            if (!IntegralSupport.IsFinite(middle))
                throw new IntegralRefusal(FunctionSpaceCodes.SmoothnessFailed, $"The integrand is not finite at {IntegralSupport.G(mesh[1] / 2)}, next to 0.");
            // The kernel's integral over the first panel is the sum of its two hat weights; its right part comes off t₁'s weight.
            var (left, right) = PanelWeights(x0 - mesh[1], mesh[1], mu);
            sum += (left + right) * middle;
            weights[1] -= right;
            start = 1;
        }
        for (var k = start; k < mesh.Length; k++)
        {
            var value = g(mesh[k]);
            if (!IntegralSupport.IsFinite(value))
                throw new IntegralRefusal(FunctionSpaceCodes.SmoothnessFailed, $"The integrand is not finite at {IntegralSupport.G(mesh[k])}, inside [0, {IntegralSupport.G(x0)}], so it cannot be interpolated there.");
            sum += weights[k] * value;
        }
        return sum / VoltaMathEngine.SpecialFunctions.RealSpecialFunctions.Gamma(mu);
    }

    /// <summary>
    /// The operator at x0 off the exact class: the fractional integral of <see cref="Reduce"/> by the product rule on the graded mesh tₖ = x0(k/N)^r at
    /// the panel counts of <see cref="ProductLevels"/> (r = 2, or 4 when the integrand is singular at 0), with the error estimated from the halvings of
    /// the mesh and the value checked against independent tanh-sinh quadrature. The status is an estimate, or unverified when the levels stall or the
    /// check disagrees by more than ten times the estimate.
    /// </summary>
    private static IntegralOutcome<FractionalResult> ProductRoute(ExpressionNode f, string x, double alpha, FractionalConvention? convention, double x0, List<string> notes)
    {
        var (integrand, mu, initial) = Reduce(f, x, alpha, convention, x0);
        var singular = !IntegralSupport.IsFinite(integrand(0));
        var r = singular ? 4.0 : 2.0;
        var levels = new List<int>();
        var differences = new List<double>();
        Complex value = Complex.Zero;
        var geometric = false;
        foreach (var n in ProductLevels)
        {
            var current = ProductIntegral(integrand, mu, VolterraEquations.GradedMesh(0, x0, n, r)) + initial;
            if (!IntegralSupport.IsFinite(current))
                throw new IntegralRefusal(FunctionSpaceCodes.ResourceLimited, $"The product rule overflowed at {n} panels; the value is beyond the double range.");
            if (levels.Count > 0) differences.Add(Complex.Abs(current - value));
            levels.Add(n);
            value = current;
            if (differences.Count >= 2 && differences[^1] <= ProductAgreement * Math.Max(1, Complex.Abs(current))) { geometric = true; break; }
        }
        var record = IntegralSupport.Classify(differences, geometric, "values at x0");
        var status = record.Stalled ? ApproximationStatus.Unverified : ApproximationStatus.Estimate;
        var operation = convention switch
        {
            null => "I^α f(x0) = (1/Γ(α)) ∫₀^x0 (x0 − t)^(α−1) f(t) dt",
            FractionalConvention.Caputo => $"ᶜD^α f(x0) = I^(n−α) f^(n)(x0) with n = {(int)Math.Ceiling(alpha)}, the derivative from the calculus provider,",
            _ => $"D^α f(x0) = I^(n−α) f^(n)(x0) + Σ_(k<{(int)Math.Ceiling(alpha)}) f^(k)(0) x0^(k−α)/Γ(k + 1 − α), the derivatives from the calculus provider,",
        };
        notes.Add($"Route: {operation} by product integration: the integrand is replaced by its piecewise linear interpolant on the graded mesh tₖ = x0(k/N)^{IntegralSupport.G(r)} and the weight (x0 − t)^(μ−1), μ = {IntegralSupport.G(mu)}, is integrated exactly against each hat function, at {levels[0]} to {levels[^1]} panels (each mesh halves the one before); the value is the finest level's.");
        if (singular)
            notes.Add("Singular integrand: it is not finite at 0, so the first panel uses its midpoint value and the mesh is graded more strongly toward 0.");
        notes.Add(record.Note);
        var check = RiemannLiouvilleIntegral(integrand, mu, x0) + initial;
        var scale = Math.Max(1, Complex.Abs(value));
        if (!IntegralSupport.IsFinite(check))
            notes.Add("Check: the independent tanh-sinh quadrature of the defining integral did not settle, so the value rests on the product rule and its error estimate alone.");
        else
        {
            var difference = Complex.Abs(check - value);
            var allowed = Math.Max(ProductCheckFactor * record.Estimate, ProductAgreement * scale);
            if (double.IsFinite(record.Estimate) && difference <= allowed)
                notes.Add($"Check: independent tanh-sinh quadrature of the defining integral agrees to {IntegralSupport.G(difference)}, within {IntegralSupport.G(ProductCheckFactor)} times the error estimate.");
            else
            {
                status = ApproximationStatus.Unverified;
                notes.Add($"Check: independent tanh-sinh quadrature of the defining integral differs by {IntegralSupport.G(difference)}, more than {IntegralSupport.G(ProductCheckFactor)} times the error estimate {IntegralSupport.G(record.Estimate)}, so the value is not confirmed.");
            }
        }
        notes.Add(FredholmEquations.RigorousNote);
        return IntegralOutcome<FractionalResult>.Ok(new("product integration on a graded mesh", null, value, [.. levels], [.. differences], record.Rate, record.Estimate), status, notes);
    }

    /// <summary>
    /// The initial-value terms Σ_{k&lt;n} f^(k)(0) x^(k−α)/Γ(k + 1 − α) by which the Riemann–Liouville derivative exceeds the Caputo derivative; null when
    /// a value f^(k)(0) is not a finite number.
    /// </summary>
    private static ExpressionNode? InitialTerms(ExpressionNode f, string x, FractionalOrder alpha, int n)
    {
        ExpressionNode total = Ex.Int(0);
        var current = f;
        for (var k = 0; k < n; k++)
        {
            var atZero = Ex.SimplifyKeeping(Ex.Substitute(current, x, Ex.Int(0)), []);
            if (IntegralSupport.Constant(atZero) is not { } value || !IntegralSupport.IsFinite(value)) return null;
            var exponent = alpha.Negated.Plus(new Rational(k, 1));
            if (!IsZero(atZero)) total = Ex.Add(total, Ex.Div(Ex.Mul(atZero, Ex.Pow(Ex.Sym(x), exponent.Node)), GammaOf(exponent.Plus(Rational.One))));
            if (k + 1 < n)
            {
                if (Differentiate(current, x) is not { } next) return null;
                current = next;
            }
        }
        return Ex.SimplifyKeeping(total, []);
    }

    // ---- argument checks --------------------------------------------------------------------------------------------------------------------------

    private static FractionalOrder Order(ExpressionNode node, bool allowZero)
    {
        if (!NumericalOperations.TryConstant(node, out var value) || !double.IsFinite(value) || value < 0 || (!allowZero && value == 0))
            throw new IntegralRefusal(FunctionSpaceCodes.InvalidArgument, $"The order α must be a real number {(allowZero ? "of at least 0" : "above 0")}.");
        var simplified = Ex.SimplifyKeeping(node, []);
        return Ex.TryRational(simplified, out var exact) ? FractionalOrder.Of(exact) : new(value, null, simplified);
    }

    /// <summary>The note a closed form at a non-rational order carries, which is why its status is numerical rather than exact.</summary>
    private static string NonRationalNote(FractionalOrder order)
        => $"Order: α = {order.Text} is not rational, so the closed form holds exactly but its Γ values at non-rational arguments are evaluated in floating point; the status is numerical.";

    private static void OnlyVariable(ExpressionNode f, string x, string what)
    {
        if (Ex.FreeSymbols(f).Any(s => s != x && s != "pi" && s != "e"))
            throw new IntegralRefusal(FunctionSpaceCodes.InvalidArgument, $"{what} may depend only on {x}.");
    }

    private static void PositivePoint(double? point)
    {
        if (point is { } p && !(p > 0 && double.IsFinite(p)))
            throw new IntegralRefusal(FunctionSpaceCodes.InvalidArgument, "The evaluation point must be a positive number; the base point is 0.");
    }

    private static string ConventionNote(FractionalConvention convention) => convention switch
    {
        FractionalConvention.RiemannLiouville => "Convention: RL (Riemann–Liouville), D^α f = Dⁿ I^(n−α) f with n = ⌈α⌉, base point 0.",
        FractionalConvention.Caputo => "Convention: Caputo, ᶜD^α f = I^(n−α) Dⁿ f with n = ⌈α⌉, base point 0.",
        _ => "Convention: GL (Grünwald–Letnikov), D^α f(x) ≈ h^(−α) Σₖ (−1)ᵏ C(α, k) f(x − kh) with h = x/N, base point 0.",
    };

    // ---- fracint and fracderiv --------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The Riemann–Liouville integral I^α f with base point 0, α ≥ 0 (I^0 is the identity). Exact for sums of powers x^β with β &gt; −1 and of
    /// exponentials e^(kx) (a closed form whose status is numerical when α is not rational, because its Γ values are then floating point); otherwise the
    /// value at the point by product integration on a graded mesh with an error estimate from mesh halving.
    /// </summary>
    public static IntegralOutcome<FractionalResult> Integral(ExpressionNode f, string x, ExpressionNode alphaNode, double? point)
    {
        try
        {
            var order = Order(alphaNode, allowZero: true);
            var alpha = order.Value;
            PositivePoint(point);
            OnlyVariable(f, x, "f");
            var notes = new List<string> { "Convention: RL (Riemann–Liouville) integral I^α f(x) = (1/Γ(α)) ∫₀ˣ (x − t)^(α−1) f(t) dt, base point 0." };
            if (alpha == 0) return Identity(f, x, point, notes, "Order 0: I^0 is the identity, the limit of I^α f as α → 0 for continuous f.");
            if (Atoms(f, x) is { } atoms)
            {
                var result = new List<FractionalAtom>();
                foreach (var atom in atoms)
                    if (RiemannLiouvilleAtom(atom, order.Negated, x) is { } image) result.Add(image);
                notes.Add($"Route: I^α x^β = Γ(β + 1)/Γ(β + 1 + α) x^(β+α) on each power and I^α e^(kx) = x^α E_{{1,1+α}}(kx) on each exponential, α = {order.Text}.");
                return ExactResult(f, x, result, order, null, point, notes, "power and Mittag-Leffler rules, exact");
            }
            if (point is not { } x0)
                throw new IntegralRefusal(FunctionSpaceCodes.InvalidArgument, "The integral is exact only for sums of powers of x and exponentials e^(kx); any other f needs an evaluation point x0.");
            return ProductRoute(f, x, alpha, null, x0, notes);
        }
        catch (IntegralRefusal refusal)
        {
            return IntegralOutcome<FractionalResult>.Refuse(refusal.Code, refusal.Message);
        }
    }

    /// <summary>
    /// The fractional derivative of order α ≥ 0 with base point 0 in the given convention. An integer order is the ordinary derivative in the
    /// Riemann–Liouville and Caputo conventions. For a sum of powers and exponentials the result is a closed form (exact for a rational α, numerical
    /// otherwise); otherwise the value at the
    /// point is found by product integration of the defining integral with an error estimate (Riemann–Liouville, Caputo) or by the first-order
    /// Grünwald–Letnikov sums.
    /// </summary>
    public static IntegralOutcome<FractionalResult> Derivative(ExpressionNode f, string x, ExpressionNode alphaNode, FractionalConvention convention, double? point)
    {
        try
        {
            var order = Order(alphaNode, allowZero: true);
            var alpha = order.Value;
            PositivePoint(point);
            OnlyVariable(f, x, "f");
            var notes = new List<string> { ConventionNote(convention) };
            if (convention == FractionalConvention.GrunwaldLetnikov) return Grunwald(f, x, alpha, point, notes);
            if (alpha == 0) return Identity(f, x, point, notes, "Order 0: the derivative of order 0 is the identity.");
            if (alpha == Math.Floor(alpha))
            {
                var integer = (int)Math.Min(alpha, 64);
                if (integer != alpha) throw new IntegralRefusal(FunctionSpaceCodes.ResourceLimited, "An integer order above 64 is not taken.");
                var derivative = Differentiate(f, x, integer)
                    ?? throw new IntegralRefusal(FunctionSpaceCodes.SmoothnessFailed, $"The calculus provider has no derivative of order {integer} of f.");
                notes.Add($"Integer order: for α = {integer} the Riemann–Liouville and Caputo derivatives are both the ordinary derivative of order {integer}, from the calculus provider.");
                return Closed(derivative, x, point, notes, "ordinary derivative, exact");
            }
            var n = (int)Math.Ceiling(alpha);
            if (InitialTerms(f, x, order, n) is { } initial)
                notes.Add($"Initial-value terms: D^α f − ᶜD^α f = Σ_(k<{n}) f^(k)(0) x^(k−α)/Γ(k + 1 − α) = {ReadableMathFormatter.Format(initial)}.");
            if (Atoms(f, x) is { } atoms)
            {
                var result = new List<FractionalAtom>();
                foreach (var atom in atoms)
                    if ((convention == FractionalConvention.RiemannLiouville ? RiemannLiouvilleAtom(atom, order, x) : CaputoAtom(atom, order, n, x)) is { } image) result.Add(image);
                notes.Add(convention == FractionalConvention.RiemannLiouville
                    ? $"Route: D^α x^β = Γ(β + 1)/Γ(β + 1 − α) x^(β−α) on each power and D^α e^(kx) = x^(−α) E_{{1,1−α}}(kx) on each exponential, α = {order.Text}."
                    : $"Route: ᶜD^α xᵏ = 0 for the integers k < n = {n}, the power rule on the other powers, and ᶜD^α e^(kx) = kⁿ x^(n−α) E_{{1,n+1−α}}(kx), α = {order.Text}.");
                return ExactResult(f, x, result, order, convention, point, notes, "power and Mittag-Leffler rules, exact");
            }
            if (point is not { } x0)
                throw new IntegralRefusal(FunctionSpaceCodes.InvalidArgument, "The derivative is exact only for sums of powers of x and exponentials e^(kx); any other f needs an evaluation point x0.");
            return ProductRoute(f, x, alpha, convention, x0, notes);
        }
        catch (IntegralRefusal refusal)
        {
            return IntegralOutcome<FractionalResult>.Refuse(refusal.Code, refusal.Message);
        }
    }

    private static IntegralOutcome<FractionalResult> Identity(ExpressionNode f, string x, double? point, List<string> notes, string note)
    {
        notes.Add(note);
        return Closed(f, x, point, notes, "identity, exact");
    }

    private static IntegralOutcome<FractionalResult> Closed(ExpressionNode form, string x, double? point, List<string> notes, string route)
    {
        Complex? value = null;
        if (point is { } x0)
        {
            value = IntegralSupport.TryCompile(form, x)?.Invoke(x0);
            if (value is not { } v || !IntegralSupport.IsFinite(v))
                throw new IntegralRefusal(FunctionSpaceCodes.InvalidArgument, $"The result is not finite at {IntegralSupport.G(x0)}.");
        }
        notes.Add(FredholmEquations.RigorousNote);
        return IntegralOutcome<FractionalResult>.Ok(new(route, form, value, [], [], double.NaN, 0), ApproximationStatus.Exact, notes);
    }

    /// <summary>A closed form from the exact rules, checked against quadrature of the defining integral at the point (or at 0.7 without one).</summary>
    private static IntegralOutcome<FractionalResult> ExactResult(ExpressionNode f, string x, List<FractionalAtom> atoms, FractionalOrder order, FractionalConvention? convention,
        double? point, List<string> notes, string route)
    {
        var closed = AtomSum(atoms, x);
        var status = ApproximationStatus.Exact;
        if (order.Exact is null)
        {
            status = ApproximationStatus.Numerical;
            notes.Add(NonRationalNote(order));
        }
        var at = point ?? CheckPoint;
        try
        {
            var expected = Quadrature(f, x, order.Value, convention, at);
            var got = Evaluate(atoms, at, []);
            var difference = Complex.Abs(got - expected) / Math.Max(1, Complex.Abs(got));
            if (difference <= CheckTolerance)
                notes.Add($"Check: quadrature of the defining integral at x = {IntegralSupport.G(at)} agrees with the closed form to {IntegralSupport.G(difference)} (relative).");
            else
            {
                status = ApproximationStatus.Unverified;
                notes.Add($"Check: quadrature of the defining integral at x = {IntegralSupport.G(at)} differs from the closed form by {IntegralSupport.G(difference)} (relative), above {IntegralSupport.G(CheckTolerance)}, so the closed form is not confirmed.");
            }
        }
        catch (IntegralRefusal refusal)
        {
            notes.Add($"Check: the defining integral could not be evaluated by quadrature at x = {IntegralSupport.G(at)} ({refusal.Code}: {refusal.Message}), so the closed form rests on the power rule alone.");
        }
        Complex? value = null;
        if (point is { } x0)
        {
            var statuses = new List<ApproximationStatus> { status };
            value = Evaluate(atoms, x0, statuses);
            status = ApproximationStatuses.Weakest([.. statuses]);
        }
        notes.Add(FredholmEquations.RigorousNote);
        return IntegralOutcome<FractionalResult>.Ok(new(route, closed, value, [], [], double.NaN, 0), status, notes);
    }

    // ---- Grünwald–Letnikov ------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The Grünwald–Letnikov sum h^(−α) Σ_(k=0..N) wₖ f(x − kh) with h = x/N and w₀ = 1, wₖ = wₖ₋₁(1 − (α + 1)/k), a first-order approximation of the
    /// Riemann–Liouville derivative with base point 0.
    /// </summary>
    public static Complex GrunwaldLetnikov(Func<double, Complex> f, double alpha, double x, int steps)
    {
        var h = x / steps;
        var weight = 1.0;
        var sum = f(x);
        for (var k = 1; k <= steps; k++)
        {
            weight *= 1 - (alpha + 1) / k;
            sum += weight * f(k == steps ? 0 : x - k * h);
        }
        return sum / Math.Pow(h, alpha);
    }

    private static IntegralOutcome<FractionalResult> Grunwald(ExpressionNode f, string x, double alpha, double? point, List<string> notes)
    {
        if (point is not { } x0)
            throw new IntegralRefusal(FunctionSpaceCodes.InvalidArgument, "The Grünwald–Letnikov convention is a numerical approximation, so it needs an evaluation point x0.");
        var compiled = IntegralSupport.TryCompile(f, x)
            ?? throw new IntegralRefusal(FunctionSpaceCodes.InvalidArgument, $"f could not be evaluated as a function of {x}.");
        if (!IntegralSupport.IsFinite(compiled(0)))
            throw new IntegralRefusal(FunctionSpaceCodes.SmoothnessFailed, "f is not finite at the base point 0, where the Grünwald–Letnikov sum evaluates it.");
        var levels = new List<int>();
        var differences = new List<double>();
        Complex? previous = null;
        var geometric = false;
        foreach (var n in GrunwaldLevels)
        {
            var value = GrunwaldLetnikov(compiled, alpha, x0, n);
            if (!IntegralSupport.IsFinite(value))
                throw new IntegralRefusal(FunctionSpaceCodes.ResourceLimited, $"The Grünwald–Letnikov sum at {n} steps is not finite; f is not finite on the grid.");
            if (previous is { } prior) differences.Add(Complex.Abs(value - prior));
            levels.Add(n);
            previous = value;
            if (differences.Count >= 2 && differences[^1] <= 1e-13 * Math.Max(1, Complex.Abs(value))) { geometric = true; break; }
        }
        // A first-order method approaches its order from either side, so a steady rate of 0.9 or more counts as algebraic here.
        var record = IntegralSupport.Classify(differences, geometric, "values at x0", minimumRate: 0.9);
        notes.Add($"Route: Grünwald–Letnikov sums at {string.Join(", ", levels)} steps; the value is the finest level's.");
        notes.Add($"Order: the Grünwald–Letnikov approximation is first order; observed order {(double.IsNaN(record.Rate) ? "not measured" : IntegralSupport.G(record.Rate))}.");
        notes.Add(record.Note);
        notes.Add(FredholmEquations.RigorousNote);
        return IntegralOutcome<FractionalResult>.Ok(new("Grünwald–Letnikov sums, first order", null, previous, [.. levels], [.. differences], record.Rate, record.Estimate),
            record.Stalled ? ApproximationStatus.Unverified : ApproximationStatus.Numerical, notes);
    }

    // ---- fracode ----------------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The fractional Adams–Bashforth–Moulton predictor–corrector of Diethelm, Ford and Freed with one corrector pass, for ᶜD^α y = f(t, y),
    /// y(0) = y0, 0 &lt; α ≤ 1, on [0, T] with N steps: the predictor uses the product rectangle weights and the corrector the product trapezoid weights.
    /// Null when a value overflows.
    /// </summary>
    public static Complex? Adams(Func<double, Complex, Complex> f, double alpha, Complex y0, double T, int steps)
    {
        var h = T / steps;
        var history = new Complex[steps + 1];
        history[0] = f(0, y0);
        var y = y0;
        var c1 = Math.Pow(h, alpha) / VoltaMathEngine.SpecialFunctions.RealSpecialFunctions.Gamma(alpha + 1);
        var c2 = Math.Pow(h, alpha) / VoltaMathEngine.SpecialFunctions.RealSpecialFunctions.Gamma(alpha + 2);
        var powA = new double[steps + 2];
        var powA1 = new double[steps + 2];
        for (var k = 0; k < powA.Length; k++)
        {
            powA[k] = Math.Pow(k, alpha);
            powA1[k] = Math.Pow(k, alpha + 1);
        }
        for (var m = 0; m < steps; m++)
        {
            var predictor = Complex.Zero;
            var corrector = Complex.Zero;
            for (var j = 0; j <= m; j++)
            {
                predictor += (powA[m + 1 - j] - powA[m - j]) * history[j];
                var a = j == 0 ? powA1[m] - (m - alpha) * powA[m + 1] : powA1[m - j + 2] + powA1[m - j] - 2 * powA1[m - j + 1];
                corrector += a * history[j];
            }
            var t = (m + 1) * h;
            var guess = y0 + c1 * predictor;
            y = y0 + c2 * (f(t, guess) + corrector);
            if (!IntegralSupport.IsFinite(y)) return null;
            history[m + 1] = f(t, y);
        }
        return y;
    }

    /// <summary>
    /// The Caputo equation ᶜD^α y = f(t, y), y(0) = y0, 0 &lt; α ≤ 1, at t = T. A linear right side λy + Σ c t^β is solved exactly,
    /// y = y0 E_α(λt^α) + Σ c Γ(β + 1) t^(β+α) E_{α,α+β+1}(λt^α); anything else, or any request with a step count, by the Adams method at N/8, N/4, N/2
    /// and N steps with its observed order compared with the stated order min(2, 1 + α).
    /// </summary>
    public static IntegralOutcome<FractionalResult> SolveCaputo(ExpressionNode f, string t, string y, ExpressionNode alphaNode, ExpressionNode y0Node, double T, int? steps)
    {
        try
        {
            if (!NumericalOperations.TryConstant(alphaNode, out var alpha) || !(alpha > 0 && alpha <= 1))
                throw new IntegralRefusal(FunctionSpaceCodes.InvalidArgument, "The order α must satisfy 0 < α ≤ 1: the one initial value y(0) = y0 determines the solution only then, and a higher order needs more initial values.");
            if (t == y) throw new IntegralRefusal(FunctionSpaceCodes.InvalidArgument, "The time variable and the unknown must be different names.");
            if (!(T > 0 && double.IsFinite(T))) throw new IntegralRefusal(FunctionSpaceCodes.InvalidArgument, "The end time T must be a positive number.");
            if (Ex.FreeSymbols(f).Any(s => s != t && s != y && s != "pi" && s != "e"))
                throw new IntegralRefusal(FunctionSpaceCodes.InvalidArgument, $"The right side f may depend only on {t} and {y}.");
            var y0 = IntegralSupport.Constant(y0Node) ?? throw new IntegralRefusal(FunctionSpaceCodes.InvalidArgument, "The initial value y0 must be a number.");
            var notes = new List<string> { $"Convention: Caputo, base point 0, with the integer-order initial value {y}(0) = {IntegralSupport.Text(y0)}." };
            if (steps is null && Linear(f, t, y) is var (lambdaNode, lambda, forcing) && PowerSum(forcing, t) is { } terms)
                return MittagLefflerSolution(t, alpha, alphaNode, y0Node, y0, lambdaNode, lambda, forcing, terms, T, notes);
            return AdamsSolution(f, t, y, alpha, y0, T, steps ?? DefaultAdamsSteps, notes);
        }
        catch (IntegralRefusal refusal)
        {
            return IntegralOutcome<FractionalResult>.Refuse(refusal.Code, refusal.Message);
        }
    }

    /// <summary>f = λy + g(t) with a real constant λ, recognized by a constant ∂f/∂y; null otherwise.</summary>
    private static (ExpressionNode LambdaNode, double Lambda, ExpressionNode Forcing)? Linear(ExpressionNode f, string t, string y)
    {
        var slope = Differentiate(f, y);
        if (slope is null || Ex.Mentions(slope, y) || Ex.Mentions(slope, t) || IntegralSupport.Constant(slope) is not { } lambda || lambda.Imaginary != 0) return null;
        var forcing = Ex.SimplifyKeeping(Ex.Substitute(f, y, Ex.Int(0)), []);
        return Ex.Mentions(forcing, y) ? null : (Ex.SimplifyKeeping(slope, []), lambda.Real, forcing);
    }

    private static IntegralOutcome<FractionalResult> MittagLefflerSolution(string t, double alpha, ExpressionNode alphaNode, ExpressionNode y0Node, Complex y0,
        ExpressionNode lambdaNode, double lambda, ExpressionNode forcing, List<PowerTerm> terms, double T, List<string> notes)
    {
        foreach (var term in terms)
            if (term.Exponent <= -Rational.One)
                throw new IntegralRefusal(FunctionSpaceCodes.DomainBeta, $"The forcing has the term {t}^{FractionalCalculus.PowerText(term.Exponent)}; the power rule needs β > −1, where it is integrable at 0.");
        var exactAlpha = Ex.TryRational(Ex.SimplifyKeeping(alphaNode, []), out var a) ? a : (Rational?)null;
        var tt = Ex.Sym(t);
        var argument = Ex.Mul(lambdaNode, Ex.Pow(tt, alphaNode));
        ExpressionNode closed = lambda == 0 ? y0Node : Ex.Mul(y0Node, Ex.Fn("spml", alphaNode, Ex.Int(1), argument));
        foreach (var term in terms)
        {
            var beta1 = term.Exponent + Rational.One;
            var power = Ex.Pow(tt, Ex.SimplifyKeeping(Ex.Add(Ex.Rat(term.Exponent), alphaNode), []));
            ExpressionNode piece;
            if (lambda != 0) piece = Ex.Mul(Ex.Mul(Ex.Mul(term.Coefficient, GammaNode(beta1)), power), Ex.Fn("spml", alphaNode, Ex.SimplifyKeeping(Ex.Add(alphaNode, Ex.Rat(beta1)), []), argument));
            else if (exactAlpha is { } q) piece = Ex.Mul(Ex.Mul(term.Coefficient, GammaRatio(beta1, beta1 + q)), power);
            else piece = Ex.Mul(Ex.Div(Ex.Mul(term.Coefficient, GammaNode(beta1)), Ex.Fn("gamma", Ex.SimplifyKeeping(Ex.Add(alphaNode, Ex.Rat(beta1)), []))), power);
            closed = Ex.Add(closed, piece);
        }
        closed = Ex.SimplifyKeeping(closed, []);
        var statuses = new List<ApproximationStatus>();
        Complex Y(double s)
        {
            Complex Ml(double b, double z)
            {
                // E_{α,b}(0) = 1/Γ(b): with λ = 0 the solution is the power rule alone, with no series to sum.
                if (z == 0) return 1 / VoltaMathEngine.SpecialFunctions.RealSpecialFunctions.Gamma(b);
                var value = MittagLefflerFunction.Value(alpha, b, z);
                if (value.IsRefusal) throw new IntegralRefusal(FunctionSpaceCodes.ResourceLimited, $"The Mittag-Leffler provider refused E_({IntegralSupport.G(alpha)},{IntegralSupport.G(b)})({IntegralSupport.G(z)}): {value.Refusal}");
                lock (statuses) statuses.Add(value.Status);
                return value.Value;
            }
            var z = lambda * Math.Pow(s, alpha);
            var sum = y0 * Ml(1, z);
            foreach (var term in terms)
            {
                var beta = ToDouble(term.Exponent);
                sum += IntegralSupport.Constant(term.Coefficient)!.Value * VoltaMathEngine.SpecialFunctions.RealSpecialFunctions.Gamma(beta + 1) * Math.Pow(s, beta + alpha) * Ml(alpha + beta + 1, z);
            }
            return sum;
        }
        var g = IntegralSupport.TryCompile(forcing, t)
            ?? throw new IntegralRefusal(FunctionSpaceCodes.InvalidArgument, "The forcing could not be evaluated as a function of time.");
        var gammaAlpha = VoltaMathEngine.SpecialFunctions.RealSpecialFunctions.Gamma(alpha);
        var residual = 0.0;
        foreach (var s in new[] { T / 3, 2 * T / 3, T })
        {
            // The equation in integral form, y = y0 + I^α(λy + g), checked by tanh-sinh quadrature.
            var integral = IntegralSupport.IntegrateSingular((r, _, toRight) => Math.Pow(toRight, alpha - 1) * (lambda * Y(r) + g(r)), 0, s) / gammaAlpha;
            var ys = Y(s);
            var r0 = Complex.Abs(ys - y0 - integral) / Math.Max(1, Complex.Abs(ys));
            residual = double.IsFinite(r0) ? Math.Max(residual, r0) : double.NaN;
            if (double.IsNaN(residual)) break;
        }
        var status = ApproximationStatus.Exact;
        notes.Add($"Route: ᶜD^α y = λ y + g(t) is linear with λ = {IntegralSupport.G(lambda)}, so y = y0 E_α(λ t^α) + Σ c Γ(β + 1) t^(β+α) E_{{α,α+β+1}}(λ t^α) over the terms c t^β of g; values from the Mittag-Leffler provider.");
        notes.Add("Behaviour at 0: the solution has terms in t^α and t^(β+α), so it is not smooth at 0 in general; a smooth solution is the special case.");
        if (double.IsFinite(residual) && residual <= CheckTolerance)
            notes.Add($"Check: the solution satisfies the integral form y = y0 + I^α(λ y + g) by independent tanh-sinh quadrature to {IntegralSupport.G(residual)} (relative) at t = T/3, 2T/3 and T.");
        else
        {
            status = ApproximationStatus.Unverified;
            notes.Add($"Check: the solution does not satisfy the integral form y = y0 + I^α(λ y + g) within {IntegralSupport.G(CheckTolerance)} (relative difference {IntegralSupport.G(residual)}), so it is not confirmed.");
        }
        statuses.Clear();
        var value = Y(T);
        status = ApproximationStatuses.Weakest([status, .. statuses]);
        notes.Add(FredholmEquations.RigorousNote);
        return IntegralOutcome<FractionalResult>.Ok(new("Mittag-Leffler solution, exact", closed, value, [], [], double.NaN, 0), status, notes);
    }

    private static IntegralOutcome<FractionalResult> AdamsSolution(ExpressionNode f, string t, string y, double alpha, Complex y0, double T, int steps, List<string> notes)
    {
        if (steps < 16 || steps % 8 != 0)
            throw new IntegralRefusal(FunctionSpaceCodes.InvalidArgument, "The number of steps N must be a multiple of 8 and at least 16, because the method also runs at N/8, N/4 and N/2 steps to observe its order.");
        if (steps > MaximumAdamsSteps)
            throw new IntegralRefusal(FunctionSpaceCodes.ResourceLimited, $"The method costs O(N²) because fractional derivatives are nonlocal; N is limited to {MaximumAdamsSteps}.");
        var rhs = IntegralSupport.TryCompile2(f, t, y)
            ?? throw new IntegralRefusal(FunctionSpaceCodes.InvalidArgument, $"The right side could not be evaluated as a function of {t} and {y}.");
        if (!IntegralSupport.IsFinite(rhs(0, y0.Real)))
            throw new IntegralRefusal(FunctionSpaceCodes.SmoothnessFailed, $"f(0, y0) is not finite; the Adams method evaluates f at {t} = 0 and its product weights assume f is bounded near 0.");
        int[] levels = [steps / 8, steps / 4, steps / 2, steps];
        var values = new List<Complex>();
        foreach (var n in levels)
        {
            var value = Adams((s, v) => rhs(s, v.Real) + (v.Imaginary == 0 || !IntegralSupport.IsFinite(v) ? 0 : throw new IntegralRefusal(FunctionSpaceCodes.InvalidArgument, "The solution became complex; the method is run for real problems.")), alpha, y0, T, n)
                ?? throw new IntegralRefusal(FunctionSpaceCodes.ResourceLimited, $"The predictor–corrector overflowed at {n} steps; the solution grows beyond the double range before T.");
            values.Add(value);
        }
        var differences = new List<double>();
        for (var k = 1; k < values.Count; k++) differences.Add(Complex.Abs(values[k] - values[k - 1]));
        var geometric = differences[^1] <= 1e-13 * Math.Max(1, Complex.Abs(values[^1]));
        // The stated order 1 + α can be close to 1 and smooth problems approach it from below, so a steady rate of 0.5 or more counts as algebraic and
        // the comparison with the stated order below decides whether the order is verified.
        var record = IntegralSupport.Classify(differences, geometric, "values at T", minimumRate: 0.5);
        var stated = Math.Min(2, 1 + alpha);
        notes.Add($"Route: fractional Adams–Bashforth–Moulton predictor–corrector (Diethelm–Ford–Freed) with one corrector pass, at {string.Join(", ", levels)} steps; the value is the finest level's. The cost grows like N² because the operator is nonlocal.");
        notes.Add($"Order: stated min(2, 1 + α) = {IntegralSupport.G(stated)} when the solution is smooth enough; observed {(double.IsNaN(record.Rate) ? "not measured" : IntegralSupport.G(record.Rate))}.");
        notes.Add(record.Note);
        if (!geometric && !record.Stalled && record.Rate < stated - OrderSlack)
            notes.Add($"{FunctionSpaceCodes.ConvergenceOrderUnverified}: the observed order {IntegralSupport.G(record.Rate)} is below the stated order {IntegralSupport.G(stated)}, so the problem is outside the smoothness the stated order assumes (the solution or f is not smooth enough at 0); the error estimate uses the observed order.");
        notes.Add(FredholmEquations.RigorousNote);
        return IntegralOutcome<FractionalResult>.Ok(new("fractional Adams–Bashforth–Moulton method", null, values[^1], [.. levels], [.. differences], record.Rate, record.Estimate),
            record.Stalled ? ApproximationStatus.Unverified : ApproximationStatus.Numerical, notes);
    }

    // ---- fraclaplace ------------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The Laplace transform of the Caputo derivative, L[ᶜD^α f](s) = s^α F(s) − Σ_(k&lt;n) s^(α−k−1) f^(k)(0) with n = ⌈α⌉, where F comes from the Laplace
    /// provider and the values f^(k)(0) from the calculus provider. A number for s gives the value of the transform there.
    /// </summary>
    public static IntegralOutcome<FractionalResult> CaputoLaplace(ExpressionNode f, string t, ExpressionNode alphaNode, ExpressionNode sNode)
    {
        try
        {
            var alpha = Order(alphaNode, allowZero: false).Value;
            OnlyVariable(f, t, "f");
            string s;
            double? numeric = null;
            if (sNode is SymbolExpression { Name: var name })
            {
                if (name == t) throw new IntegralRefusal(FunctionSpaceCodes.InvalidArgument, "The transform variable must differ from the time variable.");
                s = name;
            }
            else
            {
                if (!NumericalOperations.TryConstant(sNode, out var value) || !double.IsFinite(value))
                    throw new IntegralRefusal(FunctionSpaceCodes.InvalidArgument, "The transform variable must be a name or a real number.");
                numeric = value;
                s = t == "s" ? "p" : "s";
            }
            var transform = TransformOperations.All.First(op => op.Name == TransformOperations.Laplace)
                .Handler(Ex.Fn("laplace", f, Ex.Sym(t), Ex.Sym(s)), new SymbolicContext(AssumptionContext.Empty));
            if (!transform.IsSuccess || transform.Expression is null)
                throw new IntegralRefusal(FunctionSpaceCodes.UnsupportedTransform, $"The Laplace provider has no transform of f: {transform.Diagnostic}");
            var n = (int)Math.Ceiling(alpha);
            var sym = Ex.Sym(s);
            ExpressionNode result = Ex.Mul(Ex.Pow(sym, alphaNode), transform.Expression);
            var current = f;
            for (var k = 0; k < n; k++)
            {
                var atZero = Ex.SimplifyKeeping(Ex.Substitute(current, t, Ex.Int(0)), []);
                if (IntegralSupport.Constant(atZero) is not { } v || !IntegralSupport.IsFinite(v))
                    throw new IntegralRefusal(FunctionSpaceCodes.SmoothnessFailed, $"{Prime(k)}(0) is not finite, and the rule for the Caputo derivative of order {IntegralSupport.G(alpha)} needs f^(k)(0) for k < {n}.");
                if (!IsZero(atZero)) result = Ex.Sub(result, Ex.Mul(atZero, Ex.Pow(sym, Ex.SimplifyKeeping(Ex.Sub(alphaNode, Ex.Int(k + 1)), []))));
                if (k + 1 < n)
                    current = Differentiate(current, t)
                        ?? throw new IntegralRefusal(FunctionSpaceCodes.SmoothnessFailed, $"The calculus provider has no derivative of order {k + 1} of f.");
            }
            result = Ex.SimplifyKeeping(result, []);
            var notes = new List<string>
            {
                ConventionNote(FractionalConvention.Caputo),
                $"Route: L[ᶜD^α f](s) = s^α F(s) − Σ_(k<{n}) s^(α−k−1) f^(k)(0), with F({s}) = {ReadableMathFormatter.Format(transform.Expression)} from the Laplace provider.",
            };
            notes.AddRange(transform.Notes ?? []);
            // The rule holds where F converges and where L[t^(n−α−1)] does, so for s > max(0, every abscissa the Laplace provider reports).
            var abscissa = 0.0;
            foreach (var condition in transform.ValidityConditions)
            {
                if (condition is BinaryExpression { Operator: ">", Left: SymbolExpression { Name: var bounded }, Right: var bound } && bounded == s
                    && IntegralSupport.Constant(bound) is { } b && b.Imaginary == 0 && double.IsFinite(b.Real))
                    abscissa = Math.Max(abscissa, b.Real);
                else
                    throw new IntegralRefusal(FunctionSpaceCodes.UnsupportedTransform, $"The Laplace provider gave the condition {ReadableMathFormatter.Format(condition)}, which this rule cannot read as a half-line s > σ.");
            }
            notes.Add($"Region of convergence: {s} > {IntegralSupport.G(abscissa)}, where F converges and s^α is taken on the positive axis.");
            if (numeric is { } at)
            {
                if (!(at > abscissa))
                    throw new IntegralRefusal(FunctionSpaceCodes.InvalidArgument, $"s = {IntegralSupport.G(at)} lies outside the region of convergence s > {IntegralSupport.G(abscissa)}, where the transform of the Caputo derivative does not exist.");
                result = Ex.SimplifyKeeping(Ex.Substitute(result, s, sNode), []);
                if (IntegralSupport.Constant(result) is not { } value || !IntegralSupport.IsFinite(value))
                    throw new IntegralRefusal(FunctionSpaceCodes.InvalidArgument, $"The transform is not finite at s = {IntegralSupport.G(at)}.");
            }
            notes.Add(FredholmEquations.RigorousNote);
            return IntegralOutcome<FractionalResult>.Ok(new("Laplace rule for the Caputo derivative, exact", result, null, [], [], double.NaN, 0), ApproximationStatus.Exact, notes);
        }
        catch (IntegralRefusal refusal)
        {
            return IntegralOutcome<FractionalResult>.Refuse(refusal.Code, refusal.Message);
        }
    }

    // ---- fracleibniz ------------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The generalized Leibniz rule for the Riemann–Liouville derivative, D^α(fg) = Σ_(k≥0) C(α, k) (D^k f)(D^(α−k) g), summed when it terminates: one
    /// factor is a polynomial (its role is f) and the other a sum of powers and exponentials, so every D^(α−k) g is exact. The result is checked against
    /// quadrature of the derivative of the product.
    /// </summary>
    public static IntegralOutcome<FractionalResult> Leibniz(ExpressionNode f, ExpressionNode g, string x, ExpressionNode alphaNode, double? point)
    {
        try
        {
            var order = Order(alphaNode, allowZero: false);
            var alpha = order.Value;
            PositivePoint(point);
            OnlyVariable(f, x, "f");
            OnlyVariable(g, x, "g");
            var notes = new List<string> { ConventionNote(FractionalConvention.RiemannLiouville) };
            var degree = Degree(f, x);
            if (degree is null && Degree(g, x) is { } swapped)
            {
                (f, g, degree) = (g, f, swapped);
                notes.Add("Roles: the second factor is the polynomial, so it takes the role of f in the series; the product is the same.");
            }
            if (degree is not { } d)
                throw new IntegralRefusal(FunctionSpaceCodes.SmoothnessFailed,
                    "The generalized Leibniz series terminates only when one factor is a polynomial; otherwise it converges only for a factor analytic on a disc reaching from the base point past x, which is not established here, so the series is not summed. fracderiv of the product gives the derivative directly.");
            var gAtoms = Atoms(g, x)
                ?? throw new IntegralRefusal(FunctionSpaceCodes.SmoothnessFailed, "The series needs every D^(α−k) g in closed form, which is available when g is a sum of powers of x and exponentials e^(kx).");
            ExpressionNode total = Ex.Int(0);
            var pieces = new List<(double Binomial, ExpressionNode Derivative, List<FractionalAtom> Atoms)>();
            // C(α, k) = α(α − 1)⋯(α − k + 1)/k!, a rational for a rational order and otherwise kept as the product of its factors.
            var binomial = Rational.One;
            ExpressionNode binomialNode = Ex.Int(1);
            var binomialValue = 1.0;
            var current = f;
            for (var k = 0; k <= d; k++)
            {
                if (k > 0)
                {
                    if (order.Exact is { } q)
                    {
                        binomial = binomial * (q - new Rational(k - 1, 1)) / new Rational(k, 1);
                        binomialNode = Ex.Rat(binomial);
                        binomialValue = ToDouble(binomial);
                    }
                    else
                    {
                        binomialNode = Ex.SimplifyKeeping(Ex.Div(Ex.Mul(binomialNode, order.Plus(new Rational(1 - k, 1)).Node), Ex.Int(k)), []);
                        binomialValue = binomialValue * (alpha - (k - 1)) / k;
                    }
                    current = Differentiate(current, x)!;
                }
                var image = new List<FractionalAtom>();
                foreach (var atom in gAtoms)
                    if (RiemannLiouvilleAtom(atom, order.Plus(new Rational(-k, 1)), x) is { } r) image.Add(r);
                if ((order.Exact is not null && binomial == Rational.Zero) || image.Count == 0) continue;
                pieces.Add((binomialValue, current, image));
                total = Ex.Add(total, Ex.Mul(Ex.Mul(binomialNode, current), AtomSum(image, x)));
            }
            var closed = Ex.SimplifyKeeping(total, []);
            notes.Add($"Route: D^α(f g) = Σ_(k=0..{d}) C(α, k) (D^k f)(D^(α−k) g) with α = {order.Text}; the series stops at k = {d}, the degree of f, and D^(α−k) g follows the power and Mittag-Leffler rules.");
            Complex ValueAt(double at, List<ApproximationStatus> statuses)
            {
                var sum = Complex.Zero;
                foreach (var (b, derivative, atoms) in pieces)
                {
                    var df = IntegralSupport.TryCompile(derivative, x)!(at);
                    sum += b * df * Evaluate(atoms, at, statuses);
                }
                return sum;
            }
            var status = ApproximationStatus.Exact;
            if (order.Exact is null)
            {
                status = ApproximationStatus.Numerical;
                notes.Add(NonRationalNote(order));
            }
            var checkAt = point ?? CheckPoint;
            try
            {
                var expected = Quadrature(Ex.Mul(f, g), x, alpha, FractionalConvention.RiemannLiouville, checkAt);
                var got = ValueAt(checkAt, []);
                var difference = Complex.Abs(got - expected) / Math.Max(1, Complex.Abs(got));
                if (difference <= CheckTolerance)
                    notes.Add($"Check: quadrature of the derivative of the product at x = {IntegralSupport.G(checkAt)} agrees with the series to {IntegralSupport.G(difference)} (relative).");
                else
                {
                    status = ApproximationStatus.Unverified;
                    notes.Add($"Check: quadrature of the derivative of the product at x = {IntegralSupport.G(checkAt)} differs from the series by {IntegralSupport.G(difference)} (relative), so the series is not confirmed.");
                }
            }
            catch (IntegralRefusal refusal)
            {
                notes.Add($"Check: the derivative of the product could not be evaluated by quadrature at x = {IntegralSupport.G(checkAt)} ({refusal.Code}), so the series rests on the power rule alone.");
            }
            Complex? value = null;
            if (point is { } x0)
            {
                var statuses = new List<ApproximationStatus> { status };
                value = ValueAt(x0, statuses);
                status = ApproximationStatuses.Weakest([.. statuses]);
            }
            notes.Add(FredholmEquations.RigorousNote);
            return IntegralOutcome<FractionalResult>.Ok(new("generalized Leibniz series, exact", closed, value, [], [], double.NaN, 0), status, notes);
        }
        catch (IntegralRefusal refusal)
        {
            return IntegralOutcome<FractionalResult>.Refuse(refusal.Code, refusal.Message);
        }
    }

    /// <summary>The degree of f as a polynomial in x (non-negative integer exponents only), or null.</summary>
    private static int? Degree(ExpressionNode f, string x)
    {
        if (PowerSum(f, x) is not { } terms) return null;
        if (terms.Any(term => !IsInteger(term.Exponent) || term.Exponent < Rational.Zero || term.Exponent > new Rational(64, 1))) return null;
        return terms.Count == 0 ? 0 : (int)terms.Max(term => term.Exponent).Numerator;
    }
}
