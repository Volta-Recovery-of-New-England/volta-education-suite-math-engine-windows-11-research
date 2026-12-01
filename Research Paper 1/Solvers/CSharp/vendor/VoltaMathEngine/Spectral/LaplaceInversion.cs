using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Graphing;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Transforms;
using VoltaMathEngine.Transforms.Laurent;

namespace VoltaMathEngine.Spectral;

/// <summary>Whether the contour (Talbot) or the real nodes (Stehfest) were checked against the singularities of F.</summary>
public enum ContourValidity
{
    /// <summary>Every singularity of F lies to the left of the contour, or of the first Stehfest node, and no branch cut crosses it.</summary>
    Valid,

    /// <summary>A singularity lies on or to the right of the contour, or a branch cut crosses it.</summary>
    Invalid,

    /// <summary>Not every singularity of F could be located, so the check could not be made.</summary>
    Unchecked,
}

/// <summary>A located singularity of F: a pole (a zero of a denominator), or a branch point (a zero or pole of the argument of a root, power or logarithm).</summary>
public sealed record SingularPoint(Complex Value, string Kind, string Source);

/// <summary>
/// Where F is not analytic, read from its expression: the singular points, the arguments g of roots, fractional powers and logarithms (whose principal
/// branch cuts are the preimages of (−∞, 0] under g), whether F has a transcendental factor of s (exp, sin, cos, sinh or cosh), and the reason when some
/// singularity could not be located.
/// </summary>
public sealed class SingularityMap
{
    internal SingularityMap(IReadOnlyList<SingularPoint> points, IReadOnlyList<(Func<Complex, Complex> Argument, string Source)> cuts, string? unlocated, bool transcendental)
    {
        Points = points;
        Cuts = cuts;
        Unlocated = unlocated;
        Transcendental = transcendental;
    }

    /// <summary>The located singular points.</summary>
    public IReadOnlyList<SingularPoint> Points { get; }

    /// <summary>The argument of each principal-branch root, power or logarithm; its cut is where the argument lies on (−∞, 0].</summary>
    public IReadOnlyList<(Func<Complex, Complex> Argument, string Source)> Cuts { get; }

    /// <summary>Why some singularity could not be located, or null when all were.</summary>
    public string? Unlocated { get; }

    /// <summary>True when F has an exp, sin, cos, sinh or cosh of s, which can make f non-smooth (a delay) and puts F outside the good class.</summary>
    public bool Transcendental { get; }

    /// <summary>
    /// The good-transform class of the source: every singularity on the negative real axis (0 included) and f smooth for t &gt; 0. Only for such F do
    /// the digit counts 0.6M (Talbot) and 0.9M (Gaver–Stehfest) apply.
    /// </summary>
    public bool GoodClass => Unlocated is null && !Transcendental
        && Points.All(static p => Math.Abs(p.Value.Imaginary) <= 1e-9 * (1 + Complex.Abs(p.Value)) && p.Value.Real <= 1e-12);

    /// <summary>The reason F is outside the good class, for the notes.</summary>
    public string GoodClassReason()
    {
        if (Unlocated is not null) return "not every singularity of F was located";
        if (Transcendental) return "F has an exponential or trigonometric factor of s, so f may have a jump or kink";
        var off = Points.First(static p => !(Math.Abs(p.Value.Imaginary) <= 1e-9 * (1 + Complex.Abs(p.Value)) && p.Value.Real <= 1e-12));
        return $"F has a {off.Kind} at s = {LaplaceInversion.Show(off.Value)}, off the negative real axis";
    }
}

/// <summary>A numerical inverse Laplace transform at one t: the value, the method and order, the error estimate and its parts, and the precision report.</summary>
public sealed record LaplaceInversionResult(
    string Method, double T, double Value, int Order, double TruncationEstimate, double RoundoffEstimate, double DigitsRule, double PrecisionRule,
    double LargestWeight, ContourValidity Contour, string ContourReason)
{
    /// <summary>The error estimate: the larger of the changes from the two next lower orders plus the roundoff estimate. It is an estimate, not a bound.</summary>
    public double ErrorEstimate => TruncationEstimate + RoundoffEstimate;
}

/// <summary>
/// Numerical inversion of the Laplace transform, f(t) = (1/2πi)∫F(s)e^(st) ds, by the fixed Talbot contour and by Gaver–Stehfest, as in Abate and
/// Whitt (INFORMS J. Computing 18(4), 2006), equations 42–43 and 31–32. All arithmetic is IEEE double: the source asks for about M digits of working
/// precision for Talbot with M nodes and about 2.2M digits for Gaver–Stehfest with N = 2M terms, and no multiprecision provider is registered, so
/// orders that need more than double are flagged and requests for more digits than double carries are reported as resource-limited.
/// </summary>
public static class LaplaceInversion
{
    /// <summary>The decimal digits IEEE double carries: 53·log₁₀2.</summary>
    public const double DoubleDigits = 15.954589770191003;

    /// <summary>The most digits a request may ask for and still be answered in double; more is resource-limited and needs a multiprecision provider.</summary>
    public const int MaximumDoubleDigits = 15;

    /// <summary>The largest Talbot M: γ₀ = ½e^(2M/5) overflows double above M ≈ 1770, and long before that the roundoff swamps the sum.</summary>
    public const int MaximumTalbotM = 128;

    /// <summary>The largest Gaver–Stehfest N.</summary>
    public const int MaximumStehfestN = 60;

    /// <summary>The largest Talbot M the automatic choice tries.</summary>
    public const int AutomaticTalbotLimit = 48;

    /// <summary>The largest Gaver–Stehfest N the automatic choice tries.</summary>
    public const int AutomaticStehfestLimit = 30;

    /// <summary>The digits a Talbot request aims for when none are given: double supports about 14 at the best M.</summary>
    public const int DefaultTalbotDigits = 10;

    /// <summary>The digits a Gaver–Stehfest request aims for when none are given: the precision rule 2.2M ≤ 15.95 allows M = 7, about 0.9·7 ≈ 6 digits.</summary>
    public const int DefaultStehfestDigits = 6;

    private const double Epsilon = 2.220446049250313e-16;

    // ---- the two formulas -------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The fixed Talbot sum with M nodes: δ₀ = 2M/5, δₖ = (2kπ/5)(cot(kπ/M) + i), γ₀ = ½e^(δ₀), γₖ = (1 + i(kπ/M)(1 + cot²(kπ/M)) − i cot(kπ/M))e^(δₖ),
    /// f(t) ≈ (2/(5t)) Σₖ₌₀^(M−1) Re(γₖ F(δₖ/t)). Also returns (2/(5t)) Σ|γₖ F(δₖ/t)|, the size the roundoff is measured against.
    /// </summary>
    public static (double Value, double Magnitude) TalbotSum(Func<Complex, Complex> transform, double t, int m)
    {
        if (m < 2) throw new SpectralException(SpectralCodes.InvalidArgument, "M = 1 is meaningless for the Talbot sum; M must be at least 2.");
        var delta0 = 2.0 * m / 5;
        var first = 0.5 * Math.Exp(delta0) * transform(new Complex(delta0 / t, 0));
        var sum = first.Real;
        var magnitude = Complex.Abs(first);
        for (var k = 1; k < m; k++)
        {
            var theta = k * Math.PI / m;
            var cot = Math.Cos(theta) / Math.Sin(theta);
            var delta = new Complex(2 * k * Math.PI / 5 * cot, 2 * k * Math.PI / 5);
            var gamma = new Complex(1, theta * (1 + cot * cot) - cot) * Complex.Exp(delta);
            var term = gamma * transform(delta / t);
            sum += term.Real;
            magnitude += Complex.Abs(term);
        }
        var factor = 2 / (5 * t);
        return (factor * sum, factor * magnitude);
    }

    /// <summary>
    /// The Gaver–Stehfest weights Vᵢ, i = 1..N with N = 2M, in exact rational arithmetic:
    /// Vᵢ = (−1)^(M+i) Σ_(k=⌊(i+1)/2⌋)^(min(i, M)) k^M (2k)! / ((M − k)! k! (k − 1)! (i − k)! (2k − i)!).
    /// </summary>
    public static Rational[] StehfestWeights(int n)
    {
        if (n < 4 || (n & 1) == 1)
            throw new SpectralException(SpectralCodes.InvalidArgument, n == 2
                ? "N = 2 is M = 1 Gaver functional, which is meaningless; N must be an even number of at least 4."
                : "Gaver–Stehfest needs an even N = 2M of at least 4.");
        var m = n / 2;
        var weights = new Rational[n];
        for (var i = 1; i <= n; i++)
        {
            var sum = Rational.Zero;
            for (var k = (i + 1) / 2; k <= Math.Min(i, m); k++)
            {
                var numerator = BigInteger.Pow(k, m) * Factorial(2 * k);
                var denominator = Factorial(m - k) * Factorial(k) * Factorial(k - 1) * Factorial(i - k) * Factorial(2 * k - i);
                sum += new Rational(numerator, denominator);
            }
            weights[i - 1] = ((m + i) & 1) == 0 ? sum : -sum;
        }
        return weights;
    }

    /// <summary>
    /// The Gaver–Stehfest sum f(t) ≈ (ln 2/t) Σᵢ Vᵢ F(i ln 2/t), with (ln 2/t) Σ|Vᵢ F(i ln 2/t)| and max|Vᵢ|, the sizes the roundoff is measured against.
    /// </summary>
    public static (double Value, double Magnitude, double LargestWeight) StehfestSum(Func<double, double> transform, double t, int n)
    {
        var weights = StehfestWeights(n);
        var step = Math.Log(2) / t;
        double sum = 0, magnitude = 0, largest = 0;
        for (var i = 1; i <= n; i++)
        {
            var v = (double)weights[i - 1].Numerator / (double)weights[i - 1].Denominator;
            var term = v * transform(i * step);
            sum += term;
            magnitude += Math.Abs(term);
            largest = Math.Max(largest, Math.Abs(v));
        }
        return (step * sum, step * magnitude, largest);
    }

    // ---- inversion with estimates -----------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// Talbot at one M with its estimate: the truncation part is the larger of |f_M − f_(M−2)| and |f_(M−2) − f_(M−4)| (only the first when M − 4 &lt; 2,
    /// and |f_M − f_(M+2)| when M &lt; 4), and the roundoff part is M·ε·(2/(5t))Σ|γₖF(δₖ/t)|. Two changes guard against a single small step where the
    /// convergence stalls. The contour s(θ) = rθ(cot θ + i), r = 2M/(5t), is checked against the singularities of F.
    /// </summary>
    public static LaplaceInversionResult Talbot(Func<Complex, Complex> transform, SingularityMap singularities, double t, int m)
    {
        RequireTime(t);
        if (m < 2) throw new SpectralException(SpectralCodes.InvalidArgument, "M = 1 is meaningless for the Talbot sum; M must be at least 2.");
        if (m > MaximumTalbotM)
            throw new SpectralException(SpectralCodes.ResourceLimited, $"M = {m} is above {MaximumTalbotM}: the factor e^(2M/5) leaves no correct digits in double ({SpectralCodes.MultiprecisionMissing}).");
        var (validity, reason) = CheckTalbot(singularities, 2.0 * m / (5 * t));
        var (value, magnitude) = TalbotSum(transform, t, m);
        RequireFinite(value, "Talbot");
        var truncation = Truncation(value, m, 2, order => TalbotSum(transform, t, order).Value);
        return new LaplaceInversionResult("fixed Talbot", t, value, m, truncation, m * Epsilon * magnitude, 0.6 * m, m, 0, validity, reason);
    }

    /// <summary>
    /// Gaver–Stehfest at one N with its estimate: the truncation part is the larger of |f_N − f_(N−2)| and |f_(N−2) − f_(N−4)| (only the first when
    /// N − 4 &lt; 4, and |f_N − f_(N+2)| when N = 4), and the roundoff part is ε·(ln 2/t)Σ|VᵢF(i ln 2/t)|. Two changes are needed because the
    /// convergence can stall for a step: for sin t at t = 1 the errors at N = 14 and 16 are 7.0e-5 and 6.4e-5, so their difference alone would
    /// understate both tenfold. The nodes are checked against the singularities of F.
    /// </summary>
    public static LaplaceInversionResult Stehfest(Func<double, double> transform, SingularityMap singularities, double t, int n)
    {
        RequireTime(t);
        if (n > MaximumStehfestN)
            throw new SpectralException(SpectralCodes.ResourceLimited, $"N = {n} is above {MaximumStehfestN}: the weights cost more digits than double has ({SpectralCodes.MultiprecisionMissing}).");
        var (validity, reason) = CheckStehfest(singularities, Math.Log(2) / t, n);
        var (value, magnitude, largest) = StehfestSum(transform, t, n);
        RequireFinite(value, "Gaver–Stehfest");
        var truncation = Truncation(value, n, 4, order => StehfestSum(transform, t, order).Value);
        return new LaplaceInversionResult("Gaver–Stehfest", t, value, n, truncation, Epsilon * magnitude, 0.9 * n / 2, 2.2 * n / 2, largest, validity, reason);
    }

    /// <summary>The orders the truncation estimate compares with: order − 2 and order − 4 while they stay at or above the smallest order, else order + 2.</summary>
    public static int[] ComparisonOrders(int order, int smallest)
        => order - 2 < smallest ? [order + 2] : order - 4 < smallest ? [order - 2] : [order - 2, order - 4];

    private static double Truncation(double value, int order, int smallest, Func<int, double> sum)
    {
        var orders = ComparisonOrders(order, smallest);
        var first = sum(orders[0]);
        var change = Math.Abs(value - first);
        return orders.Length == 1 ? change : Math.Max(change, Math.Abs(first - sum(orders[1])));
    }

    /// <summary>
    /// The Talbot order chosen for a number of digits: M starts near 1.7 times the digits, as the source advises, and is raised in steps of 2 (also
    /// while the contour does not yet enclose the singularities) until the estimate meets the tolerance 10^(−digits)·max(1, |f|) or M reaches its
    /// automatic limit. When none meets it, the order with the smallest estimate is returned and <c>Met</c> is false.
    /// </summary>
    public static (LaplaceInversionResult Result, bool Met) TalbotAutomatic(Func<Complex, Complex> transform, SingularityMap singularities, double t, int digits)
    {
        var start = Math.Max(4, (int)Math.Ceiling(1.7 * Math.Min(digits, MaximumDoubleDigits)));
        LaplaceInversionResult? best = null;
        LaplaceInversionResult? firstInvalid = null;
        for (var m = start; m <= AutomaticTalbotLimit; m += 2)
        {
            var result = Talbot(transform, singularities, t, m);
            if (result.Contour == ContourValidity.Invalid) { firstInvalid ??= result; continue; }
            if (result.ErrorEstimate <= Tolerance(digits, result.Value)) return (result, true);
            if (best is null || result.ErrorEstimate < best.ErrorEstimate) best = result;
        }
        return (best ?? firstInvalid ?? Talbot(transform, singularities, t, start), false);
    }

    /// <summary>
    /// The Gaver–Stehfest order chosen for a number of digits: M starts near 1.1 times the digits (N = 2M), as the source advises, and is raised until
    /// the estimate meets the tolerance or N reaches its automatic limit; otherwise the order with the smallest estimate is returned and <c>Met</c> is false.
    /// </summary>
    public static (LaplaceInversionResult Result, bool Met) StehfestAutomatic(Func<double, double> transform, SingularityMap singularities, double t, int digits)
    {
        var start = Math.Max(4, 2 * (int)Math.Ceiling(1.1 * Math.Min(digits, MaximumDoubleDigits)));
        LaplaceInversionResult? best = null;
        for (var n = start; n <= AutomaticStehfestLimit; n += 2)
        {
            var result = Stehfest(transform, singularities, t, n);
            if (result.Contour == ContourValidity.Invalid) return (result, false);
            if (result.ErrorEstimate <= Tolerance(digits, result.Value)) return (result, true);
            if (best is null || result.ErrorEstimate < best.ErrorEstimate) best = result;
        }
        return (best!, false);
    }

    /// <summary>The tolerance for a number of digits: relative for |f| ≥ 1 and absolute below.</summary>
    public static double Tolerance(int digits, double value) => Math.Pow(10, -digits) * Math.Max(1, Math.Abs(value));

    // ---- singularities and the contour ------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// Locates the singularities of F from its expression: the zeros of every rational denominator (with the poles found by the residue provider's
    /// polynomial root finder), and the zeros and poles of the rational argument of every square root, fractional power and logarithm. Exp, sin, cos,
    /// sinh and cosh are entire, so their singularities are those of their argument. Anything else leaves the map with a reason in <c>Unlocated</c>.
    /// </summary>
    public static SingularityMap Analyze(ExpressionNode transform, string variable)
    {
        var points = new List<SingularPoint>();
        var cuts = new List<(Func<Complex, Complex>, string)>();
        string? unlocated = null;
        var transcendental = false;

        void Fail(string reason) => unlocated ??= reason;

        void ZerosOf(ExpressionNode node, string kind)
        {
            if (!Ex.Mentions(node, variable)) return;
            if (RationalFunction.TryParse(node, variable, out var rational))
            {
                AddRoots(rational.Numerator, kind, node);
                return;
            }
            switch (node)
            {
                case UnaryExpression { Operator: "-", Operand: var operand }: ZerosOf(operand, kind); return;
                case BinaryExpression { Operator: "*" } product: ZerosOf(product.Left, kind); ZerosOf(product.Right, kind); return;
                case BinaryExpression { Operator: "/" } quotient: ZerosOf(quotient.Left, kind); return;
                // a root or fractional power vanishes only where its argument does, which the branch analysis already records
                case FunctionExpression { Name: "sqrt" }: return;
                case BinaryExpression { Operator: "^" } power when Ex.TryRational(power.Right, out var e) && e.Denominator != BigInteger.One: return;
                case BinaryExpression { Operator: "^" } power when Ex.TryRational(power.Right, out var e) && e > Rational.Zero: ZerosOf(power.Left, kind); return;
                case FunctionExpression { Name: "exp" }: return;
                default: Fail($"the zeros of {Text(node)} could not be located"); return;
            }
        }

        void AddRoots(RPoly polynomial, string kind, ExpressionNode source)
        {
            if (polynomial.Degree < 1) return;
            var roots = PoleFinder.Find(ComplexPoly.FromReal(polynomial));
            if (roots is null) { Fail($"the roots of {Text(source)} did not converge"); return; }
            foreach (var root in roots) points.Add(new SingularPoint(root.Value, kind, Text(source)));
        }

        void Branch(ExpressionNode argument)
        {
            if (RationalFunction.TryParse(argument, variable, out var rational))
            {
                AddRoots(rational.Numerator, "branch point", argument);
                AddRoots(rational.Denominator, "branch point", argument);
                var compiled = Compile(argument, variable);
                if (compiled is null) { Fail($"the argument {Text(argument)} of a root or logarithm could not be evaluated"); return; }
                cuts.Add((compiled, Text(argument)));
            }
            else Fail($"the branch cut of a root or logarithm of {Text(argument)} could not be located");
        }

        void Walk(ExpressionNode node)
        {
            if (!Ex.Mentions(node, variable)) return;
            if (RationalFunction.TryParse(node, variable, out var whole))
            {
                AddRoots(whole.Denominator, "pole", node);
                return;
            }
            switch (node)
            {
                case SymbolExpression: return;
                case BinaryExpression { Operator: "^", Left: NamedConstantExpression { Name: "e" } } natural:
                    transcendental = true;
                    Walk(natural.Right);
                    return;
                case UnaryExpression { Operand: var operand }: Walk(operand); return;
                case BinaryExpression { Operator: "+" or "-" or "*" } binary: Walk(binary.Left); Walk(binary.Right); return;
                case BinaryExpression { Operator: "/" } quotient:
                    Walk(quotient.Left);
                    Walk(quotient.Right);
                    ZerosOf(quotient.Right, "pole");
                    return;
                case BinaryExpression { Operator: "^" } power:
                    if (Ex.Mentions(power.Right, variable) || !Ex.TryRational(power.Right, out var exponent)) { Fail($"the power {Text(node)} has a variable or irrational exponent"); return; }
                    Walk(power.Left);
                    if (exponent.Denominator != BigInteger.One) Branch(power.Left);
                    else if (exponent < Rational.Zero) ZerosOf(power.Left, "pole");
                    return;
                case FunctionExpression { Name: "sqrt" or "ln" or "log", Arguments.Length: 1 } root:
                    Walk(root.Arguments[0]);
                    Branch(root.Arguments[0]);
                    return;
                case FunctionExpression { Name: "exp" or "sin" or "cos" or "sinh" or "cosh", Arguments.Length: 1 } entire:
                    transcendental = true;
                    Walk(entire.Arguments[0]);
                    return;
                case FunctionExpression other: Fail($"{Ui.ReadableMathFormatter.Format(other)} is not one of the functions whose singularities can be located"); return;
                default: Fail($"the form {Text(node)} is not one whose singularities can be located"); return;
            }
        }

        Walk(transform);
        return new SingularityMap(points, cuts, unlocated, transcendental);
    }

    /// <summary>
    /// Compiles an expression in one variable to a principal-branch complex function, by writing the variable as x + i·y and compiling with the graphing
    /// evaluator; null when the expression has a form that evaluator does not cover.
    /// </summary>
    public static Func<Complex, Complex>? Compile(ExpressionNode node, string variable)
    {
        var names = (Real: "zre", Imaginary: "zim");
        while (Ex.Mentions(node, names.Real) || Ex.Mentions(node, names.Imaginary)) names = (names.Real + "x", names.Imaginary + "x");
        var point = new BinaryExpression("+", new SymbolExpression(names.Real), new BinaryExpression("*", new SymbolExpression("i"), new SymbolExpression(names.Imaginary)));
        var compiled = Graph3DFastEvaluator.CompileComplex(Ex.Substitute(node, variable, point), names.Real, names.Imaginary);
        return compiled is null ? null : z => compiled([z.Real, z.Imaginary]);
    }

    /// <summary>
    /// The Talbot contour s(θ) = rθ(cot θ + i), θ ∈ (−π, π), encloses z = x + iy on its left when |y| &lt; πr and x &lt; y·cot(y/r) (r at y = 0). A
    /// branch cut crosses the contour when the argument of its root changes the sign of its imaginary part on the negative real axis between two
    /// neighbouring contour points.
    /// </summary>
    public static (ContourValidity Validity, string Reason) CheckTalbot(SingularityMap map, double r)
    {
        foreach (var point in map.Points)
        {
            var (x, y) = (point.Value.Real, point.Value.Imaginary);
            var edge = Math.Abs(y) < 1e-300 ? r : y / Math.Tan(y / r);
            var inside = Math.Abs(y) < Math.PI * r && x < edge - 1e-9 * (1 + Math.Abs(edge));
            if (!inside)
                return (ContourValidity.Invalid, $"the {point.Kind} of F at s = {Show(point.Value)} lies on or to the right of the Talbot contour s(θ) = rθ(cot θ + i) with r = 2M/(5t) = {SpectralFormat.G6(r)}");
        }
        const int samples = 4096;
        foreach (var (argument, source) in map.Cuts)
        {
            Complex? previous = null;
            for (var j = 0; j < samples; j++)
            {
                var theta = -Math.PI + (j + 0.5) * 2 * Math.PI / samples;
                var s = r * theta * new Complex(Math.Cos(theta) / Math.Sin(theta), 1);
                var g = argument(s);
                if (previous is { } p && CrossesCut(p, g))
                    return (ContourValidity.Invalid, $"the branch cut of the root or logarithm of {source} crosses the Talbot contour near s = {Show(s)}");
                previous = g;
            }
        }
        return map.Unlocated is null
            ? (ContourValidity.Valid, $"every singularity of F lies to the left of the contour (r = {SpectralFormat.G6(r)})")
            : (ContourValidity.Unchecked, map.Unlocated);
    }

    /// <summary>
    /// The Stehfest nodes i·ln 2/t lie in the region of convergence when every singularity has real part below the first node, and the principal
    /// branch of each root gives the transform there when no node or point of [ln 2/t, ∞) is on its cut.
    /// </summary>
    public static (ContourValidity Validity, string Reason) CheckStehfest(SingularityMap map, double firstNode, int n)
    {
        foreach (var point in map.Points)
            if (point.Value.Real >= firstNode * (1 - 1e-12))
                return (ContourValidity.Invalid, $"the {point.Kind} of F at s = {Show(point.Value)} is at or to the right of the first Gaver–Stehfest node ln 2/t = {SpectralFormat.G6(firstNode)}, outside the region of convergence");
        foreach (var (argument, source) in map.Cuts)
            for (var j = 0; j <= 2000; j++)
            {
                var s = firstNode * Math.Pow(4.0 * n, j / 2000.0);
                var g = argument(s);
                if (g.Real <= 0 && Math.Abs(g.Imaginary) <= 1e-12 * Math.Max(1, Complex.Abs(g)))
                    return (ContourValidity.Invalid, $"the real nodes meet the branch cut of the root or logarithm of {source} at s = {SpectralFormat.G6(s)}");
            }
        return map.Unlocated is null
            ? (ContourValidity.Valid, $"every singularity of F has real part below the first node ln 2/t = {SpectralFormat.G6(firstNode)}")
            : (ContourValidity.Unchecked, map.Unlocated);
    }

    private static bool CrossesCut(Complex a, Complex b)
    {
        if (b.Real <= 0 && b.Imaginary == 0) return true;
        if (Math.Sign(a.Imaginary) == Math.Sign(b.Imaginary) || a.Imaginary == 0) return false;
        // the real part where the segment from a to b meets the real axis
        var fraction = a.Imaginary / (a.Imaginary - b.Imaginary);
        return a.Real + fraction * (b.Real - a.Real) <= 0;
    }

    internal static string Show(Complex z)
    {
        if (Math.Abs(z.Imaginary) <= 1e-12 * (1 + Math.Abs(z.Real))) return SpectralFormat.G6(z.Real);
        var re = Math.Abs(z.Real) <= 1e-12 * (1 + Math.Abs(z.Imaginary)) ? "" : SpectralFormat.G6(z.Real);
        var im = SpectralFormat.G6(Math.Abs(z.Imaginary));
        return re.Length == 0 ? $"{(z.Imaginary < 0 ? "−" : "")}{im}i" : $"{re} {(z.Imaginary < 0 ? "−" : "+")} {im}i";
    }

    private static string Text(ExpressionNode node) => Ui.ReadableMathFormatter.Format(node);

    private static BigInteger Factorial(int n)
    {
        var result = BigInteger.One;
        for (var k = 2; k <= n; k++) result *= k;
        return result;
    }

    private static void RequireTime(double t)
    {
        if (!(t > 0) || !double.IsFinite(t)) throw new SpectralException(SpectralCodes.InvalidArgument, "the inverse transform is evaluated at a time t > 0.");
    }

    private static void RequireFinite(double value, string method)
    {
        if (!double.IsFinite(value)) throw new SpectralException(SpectralCodes.NonFiniteValue, $"the {method} sum is not finite; F could not be evaluated at every node.");
    }
}
