using System.Collections.Immutable;
using System.Globalization;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Variations;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.FunctionSpaces;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Transforms;

namespace VoltaMathEngine.Spectral;

/// <summary>
/// Calculator calls for the Poisson summation formula and the theta transformation: poissonsum(f, x) and poissonsum(f, x, onesided) check the
/// hypotheses of the formula symbolically, find the Fourier transform of f in closed form from the transform table and add both sides with
/// estimated tails; thetasum(τ) and thetasum(τ, b) sum the Gaussian series on the side where it converges fast. Every value is floating point and
/// carries its status; none is certified, because no interval enclosure provider is registered. Transform convention here: f̂(ξ) = ∫ f(t) e^(−2πiξt) dt.
/// </summary>
public static class PoissonSummationOperations
{
    internal const string PoissonName = "poisson-summation";

    internal const string ThetaName = "theta-transformation";

    public static readonly ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =
    [
        (PoissonName, "The Poisson summation formula Σ f(n) = Σ f̂(m) with its hypotheses proven symbolically, f̂(ξ) = ∫ f(t) e^(−2πiξt) dt, both sides and their difference: poissonsum(f, x), or poissonsum(f, x, onesided) for ½f(0) + Σ_{n≥1} f(n)", (e, _) => Guard(e, PoissonName, "poissonsum", 2, 3, PoissonCall)),
        (ThetaName, "The theta transformation Σ e^(−πτn² + ibn) = τ^(−1/2) Σ e^(−π(m − b/2π)²/τ) for Re τ > 0, summed on the fast side: thetasum(τ) or thetasum(τ, b)", (e, _) => Guard(e, ThetaName, "thetasum", 1, 2, ThetaSummation.Evaluate)),
    ];

    private static SymbolicResult Guard(ExpressionNode expression, string operation, string call, int minimum, int maximum, Func<FunctionExpression, SymbolicResult> handler)
    {
        // The arity check comes first so that a call that is not this one always names the call this operation owns.
        if (expression is not FunctionExpression f || f.Name != call || f.Arguments.Length < minimum || f.Arguments.Length > maximum)
            return SymbolicResult.Failed($"The {operation} operation expects {call} with {minimum.ToString(CultureInfo.InvariantCulture)} to {maximum.ToString(CultureInfo.InvariantCulture)} arguments.", operation);
        try { return handler(f); }
        catch (PoissonStop stop) { return SymbolicResult.Failed(stop.Message, operation); }
        catch (SpectralException spectral) { return SymbolicResult.Failed($"{spectral.Code}: {spectral.Message}", operation); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException or FunctionSpaceRefusal)
        {
            return SymbolicResult.Failed($"refused: {ex.Message}", operation);
        }
    }

    private static string G(double value) => SpectralFormat.G6(value);

    private static string G3(double value) => SpectralFormat.G3(value);

    private static string I(int value) => value.ToString(CultureInfo.InvariantCulture);

    internal static string RigorousNote()
        => $"{SpectralCodes.RigorousIntervalsMissing}: nothing here is certified, because a certified result needs an interval enclosure of the truncation and rounding error, and no interval provider is registered.";

    // ---- poissonsum -------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult PoissonCall(FunctionExpression call)
    {
        if (call.Arguments[1] is not SymbolExpression { Name: var x }) throw new PoissonStop(SpectralCodes.InvalidArgument, "the second argument must be the variable name.");
        var f = call.Arguments[0];
        var oneSided = false;
        if (call.Arguments.Length == 3)
        {
            if (call.Arguments[2] is not SymbolExpression { Name: var flag } || !flag.Equals("onesided", StringComparison.OrdinalIgnoreCase))
                throw new PoissonStop(SpectralCodes.InvalidArgument, "the third argument, when given, must be the word onesided.");
            oneSided = true;
        }
        foreach (var name in Ex.FreeSymbols(f))
            if (name != x) throw new PoissonStop(SpectralCodes.InvalidArgument, $"f depends on {name} as well as {x}; only a function of one variable is summed.");

        if (TryConditionalFamily(f, x, out var frequency))
            return Formal(f, x, frequency, oneSided);

        var hypothesis = PoissonHypotheses.Establish(f, x, oneSided);
        if (!DoubleFunction.TryCompile(f, x, out var values, out var diagnostic))
            throw new PoissonStop(SpectralCodes.InvalidArgument, $"the function could not be evaluated as a real function of {x}: {diagnostic}");

        var transform = DualTransform.Build(oneSided ? EvenExtension(f, x) : f, x, oneSided);
        var origin = values(0);
        if (!double.IsFinite(origin)) throw new PoissonStop(SpectralCodes.NonFiniteValue, $"f is not a finite number at {x} = 0; the sum needs f(n) at every integer.");

        var left = oneSided
            ? PoissonSeries.Sum(origin / 2, n => values(n), "original")
            : PoissonSeries.Sum(origin, n => values(n) + values(-n), "original");
        var scale = oneSided ? 0.5 : 1.0;
        var right = PoissonSeries.Sum(scale * transform.Re(0), m => scale * (transform.Re(m) + transform.Re(-m)), "transformed");
        var imaginary = 0.0;
        for (var m = 0; m <= 200; m++) imaginary = Math.Max(imaginary, Math.Abs(transform.Im(m) + transform.Im(-m)));

        var difference = Math.Abs(left.Value - right.Value);
        var allowed = left.HalfWidth + right.HalfWidth + 1e-11 * Math.Max(1.0, Math.Max(Math.Abs(left.Value), Math.Abs(right.Value)));
        var notes = new List<string>
        {
            "The entries are the sum over the original side, the sum over the transformed side, and their absolute difference.",
            oneSided
                ? $"Original side: ½f(0) + Σ_{{n≥1}} f(n) = {G(left.Value)}. Transformed side: ½ Σ_m ĝ(m) = ∫₀^∞ f + 2 Σ_{{m≥1}} ∫₀^∞ f(x) cos(2πmx) dx = {G(right.Value)}, where ĝ is the transform of the even extension g(x) = f(|x|), so that ∫₀^∞ f(x) cos(2πmx) dx = ĝ(m)/2. The sum is ½f(0) + Σ_{{n≥1}} f(n), not Σ_{{n≥0}} f(n)."
                : $"Original side: Σ_n f(n) over all integers = {G(left.Value)}. Transformed side: Σ_m f̂(m) over all integers = {G(right.Value)}.",
            $"Difference {G3(difference)}; the tail estimates add up to {G3(left.HalfWidth + right.HalfWidth)}.",
            $"Hypothesis proven ({hypothesis.Condition} of the Digital Library of Mathematical Functions, section 1.8): {hypothesis.Statement}",
            $"Convention: f̂(ξ) = ∫ f(t) e^(−2πiξt) dt. The transform was found in closed form by the fourier operation, which uses exp(−iωt), with ω = 2πξ; it is {Ui.ReadableMathFormatter.Format(transform.Closed)} as a function of ω = 2πξ{(oneSided ? " (for the even extension)" : "")}. No transform is computed numerically.",
            $"Original side, {I(left.Terms)} terms each way: {left.Tail}.",
            $"Transformed side, {I(right.Terms)} terms each way: {right.Tail}.",
            $"The imaginary parts of f̂(m) + f̂(−m) cancel: the largest left over for |m| ≤ 200 is {G3(imaginary)}.",
        };
        notes.InsertRange(4, hypothesis.Notes);
        var status = ApproximationStatus.Estimate;
        if (difference <= allowed) notes.Add("The two sides agree within the tail estimates.");
        else
        {
            status = ApproximationStatus.Unverified;
            notes.Add($"{SpectralCodes.Unverified}: the two sides differ by {G3(difference)}, more than the tail estimates and rounding allow ({G3(allowed)}), so the values are not checked against each other.");
        }
        notes.Add(RigorousNote());
        var answer = Ex.Fn("vector", NumericalOperations.Number(left.Value), NumericalOperations.Number(right.Value), NumericalOperations.Number(difference));
        return ApproximationOperations.Report(PoissonName, answer, status, notes);
    }

    /// <summary>g(x) = f(|x|), with |x|^k rewritten as x^k for an even k so that the transform table can read it.</summary>
    private static ExpressionNode EvenExtension(ExpressionNode f, string x)
        => Rewrite(Ex.Substitute(f, x, Ex.Fn("abs", Ex.Sym(x))), x);

    private static ExpressionNode Rewrite(ExpressionNode node, string x)
    {
        if (node is BinaryExpression { Operator: "^", Left: FunctionExpression { Name: "abs", Arguments: [SymbolExpression { Name: var name } inner] }, Right: var power }
            && name == x && Ex.TryRational(power, out var exponent) && exponent.Denominator.IsOne && exponent.Numerator.IsEven)
            return Ex.Pow(inner, power);
        if (node.Children.IsDefaultOrEmpty) return node;
        return SymbolicTraversal.Rebuild(node, [.. node.Children.Select(child => Rewrite(child, x))]);
    }

    /// <summary>
    /// The closed form of the transform of an integrable function, read from the transform table of the fourier operation, with its real and
    /// imaginary parts compiled as functions of ξ (ω = 2πξ).
    /// </summary>
    private sealed class DualTransform
    {
        public required ExpressionNode Closed { get; init; }

        public required Func<double, double> RealPart { get; init; }

        public required Func<double, double> ImaginaryPart { get; init; }

        public double Re(int m) => Value(RealPart, m);

        public double Im(int m) => Value(ImaginaryPart, m);

        private static double Value(Func<double, double> part, int m)
        {
            var value = part(2 * Math.PI * m);
            return double.IsFinite(value) ? value : throw new PoissonStop(SpectralCodes.NonFiniteValue, $"the transform is not a finite number at ξ = {m.ToString(CultureInfo.InvariantCulture)}.");
        }

        internal static DualTransform Build(ExpressionNode g, string x, bool evenExtension)
        {
            var omega = x == "omega" ? "nu" : "omega";
            var handler = SeriesTransformOperations.All.First(static o => o.Name == SeriesTransformOperations.FourierTransform).Handler;
            var result = handler(Ex.Fn("fourier", g, Ex.Sym(x), Ex.Sym(omega)), new SymbolicContext(AssumptionContext.Empty));
            if (result.Status != SymbolicResultStatus.Evaluated || result.Expression is null)
                throw new PoissonStop(PoissonCodes.NoClosedFormTransform,
                    $"the Fourier transform of {(evenExtension ? "the even extension of f" : "f")} is not in the closed-form table (sums of c·t^k·e^(−a t²), c·e^(−a|t|) and (n₁t + n₀)/(t² + b), with shifts, and their products with cos or sin of a linear argument), so the transformed side cannot be summed; no numerical transform is attempted.");
            if (ComplexParts.Split(result.Expression) is not { } parts
                || !DoubleFunction.TryCompile(parts.Re, omega, out var re, out _)
                || !DoubleFunction.TryCompile(parts.Im, omega, out var im, out _))
                throw new PoissonStop(PoissonCodes.NoClosedFormTransform, "the closed form of the transform could not be split into real and imaginary parts that can be evaluated.");
            return new DualTransform { Closed = result.Expression, RealPart = re, ImaginaryPart = im };
        }
    }

    // ---- sums that converge only conditionally ------------------------------------------------------------------------------------------------------

    /// <summary>
    /// f(x) = sin(a x)/(k x) with a not a multiple of π. Its sum over the integers converges, but only conditionally: Σ_{n≥1} sin(an)/n converges by
    /// Dirichlet's test (the partial sums of sin(an) are bounded because a is not a multiple of 2π), and Σ sin²(an)/n diverges because
    /// Σ cos(2an)/n converges while Σ 1/n does not, so Σ |sin(an)/n| ≥ Σ sin²(an)/n diverges. The integral of |sin(ax)/x| over the line diverges
    /// as well, so neither condition for the summation formula applies and the equality can only be written formally. (A function such as t/(t² + b)
    /// is not an example: its sums diverge, they do not converge conditionally.)
    /// </summary>
    private static bool TryConditionalFamily(ExpressionNode f, string x, out double frequency)
    {
        frequency = 0;
        if (f is not BinaryExpression { Operator: "/", Left: FunctionExpression { Name: "sin", Arguments: [var argument] } } quotient) return false;
        if (!RPoly.TryParse(quotient.Right, x, out var denominator) || denominator.Degree != 1 || denominator[0] != Rational.Zero) return false;
        var derivative = new CalculusDifferentiator().Differentiate(argument, x);
        if (!derivative.IsExact || derivative.Expression is null || Ex.Mentions(derivative.Expression, x)) return false;
        if (!NumericalOperations.TryConstant(derivative.Expression, out var a) || !NumericalOperations.TryConstant(Ex.Substitute(argument, x, Ex.Int(0)), out var atZero) || Math.Abs(atZero) > 1e-12) return false;
        var multiple = a / Math.PI;
        if (a == 0 || Math.Abs(multiple - Math.Round(multiple)) < 1e-9) return false;
        frequency = a;
        return true;
    }

    private static SymbolicResult Formal(ExpressionNode f, string x, double a, bool oneSided)
    {
        var notes = new List<string>
        {
            $"{SpectralCodes.Formal}: Σ f(n) for f = {Ui.ReadableMathFormatter.Format(f)} converges only conditionally (Dirichlet's test gives convergence, but Σ|f(n)| diverges), and the integral of |f| over the line diverges, so neither sufficient condition for the summation formula applies. The equality Σ_n f(n) = Σ_m f̂(m) is written formally, with symmetric partial sums, and no numerical value is given for either side.",
            $"{SpectralCodes.SourceLimited}: for f(x) = sin(ax)/(kx) the transform is a rectangle of height π·sign(a)/k on |2πξ| < |a|, with half that height at the ends; this table value was not retrieved here and is context only, never used to raise a status.",
            $"The frequency is a = {G(a)}, which is not a multiple of π, so the sine does not vanish at every integer.",
            oneSided ? "The one-sided form ½f(0) + Σ_{n≥1} f(n) fails for the same reason: it needs f to be integrable on [0, ∞)." : "A conditionally convergent sum is not rearranged: the symmetric partial sums are the only order considered.",
            RigorousNote(),
        };
        // Nothing is computed here, so the shared floating-point wording for an unverified result would be untrue; the formal detail replaces it.
        var (disposition, strength) = ApproximationStatuses.Report(ApproximationStatus.Unverified);
        return VariationsOperations.Report(PoissonName, Ex.Fn("poissonsum", f, Ex.Sym(x)), disposition, strength, [],
            "the identity is written formally and no value was computed for either side", [ApproximationStatuses.StatusLine(ApproximationStatus.Unverified), .. notes]);
    }
}
