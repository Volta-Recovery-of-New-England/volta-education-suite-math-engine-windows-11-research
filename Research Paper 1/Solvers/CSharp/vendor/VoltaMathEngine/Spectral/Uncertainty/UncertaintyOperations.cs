using System.Collections.Immutable;
using System.Globalization;
using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.FunctionSpaces;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Spectral;

/// <summary>
/// Time and frequency spreads, the Heisenberg bound and the Gaussian-window Gabor transform: uncertainty(f, x) gives Δx, Δξ and their product against
/// 1/(4π) for the transform f̂(ξ) = ∫ f(x) e^(−2πixξ) dx; gabor(f, x, x0, xi) and spectrogram(f, x, x0, xi) give V_g f and |V_g f|² at one point.
/// Nothing here is certified, because no interval enclosure provider is registered.
/// </summary>
public static class UncertaintyOperations
{
    internal const string SpreadsName = "uncertainty-spreads";

    internal const string GaborName = "gabor-transform";

    internal const string SpectrogramName = "gabor-spectrogram";

    public static readonly ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =
    [
        (SpreadsName, "The position and frequency spreads Δx and Δξ of f (the standard deviations of |f|² and |f̂|² after normalizing, with f̂(ξ) = ∫ f(x) e^(−2πixξ) dx), their product and its ratio to the Heisenberg bound 1/(4π): uncertainty(f, x)", (e, _) => Guard(e, SpreadsName, "uncertainty", 2, 2, SpreadsCall)),
        (GaborName, "The Gabor transform V_g f(x0, ξ0) = ∫ f(t) g(t − x0) e^(−2πiξ0 t) dt with the normalized Gaussian window g(t) = 2^(1/4) e^(−πt²): gabor(f, x, x0, xi)", (e, _) => Guard(e, GaborName, "gabor", 4, 4, call => GaborCall(call, false))),
        (SpectrogramName, "The spectrogram |V_g f(x0, ξ0)|² of the Gabor transform with the normalized Gaussian window: spectrogram(f, x, x0, xi)", (e, _) => Guard(e, SpectrogramName, "spectrogram", 4, 4, call => GaborCall(call, true))),
    ];

    /// <summary>The bound in the Heisenberg–Pauli–Weyl inequality Δx·Δξ ≥ 1/(4π).</summary>
    internal static readonly double Bound = 1 / (4 * Math.PI);

    private sealed class Stop(string message) : Exception(message);

    private static SymbolicResult Guard(ExpressionNode expression, string operation, string call, int minimum, int maximum, Func<FunctionExpression, SymbolicResult> handler)
    {
        // The arity check comes first so that a call that is not this one always names the call this operation owns.
        if (expression is not FunctionExpression f || f.Name != call || f.Arguments.Length < minimum || f.Arguments.Length > maximum)
            return SymbolicResult.Failed($"The {operation} operation expects {call} with {(minimum == maximum ? minimum.ToString(CultureInfo.InvariantCulture) : $"{minimum} to {maximum}")} arguments.", operation);
        try { return handler(f); }
        catch (Stop stop) { return SymbolicResult.Failed(stop.Message, operation); }
        catch (SpectralException spectral) { return SymbolicResult.Failed($"{spectral.Code}: {spectral.Message}", operation); }
        catch (FunctionSpaceRefusal refusal) { return SymbolicResult.Failed($"{refusal.Code}: {refusal.Message}", operation); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            return SymbolicResult.Failed($"refused: {ex.Message}", operation);
        }
    }

    // ---- argument reading --------------------------------------------------------------------------------------------------------------------------

    private static string G(double value) => value.ToString("G10", CultureInfo.InvariantCulture);

    private static string Show(ExpressionNode node) => Ui.ReadableMathFormatter.Format(node);

    private static string Variable(ExpressionNode node)
        => node is SymbolExpression { Name: var name } && name is not ("i" or "e" or "pi") ? name : throw new Stop($"{SpectralCodes.InvalidArgument}: the second argument must be a variable name.");

    private static double Number(ExpressionNode node, string what)
    {
        if (!NumericalOperations.TryConstant(node, out var value)) throw new Stop($"{SpectralCodes.InvalidArgument}: the {what} must be a real number.");
        return value;
    }

    private static void RequireOneVariable(ExpressionNode f, string x)
    {
        foreach (var name in Ex.FreeSymbols(f))
            if (name != x && name != "i") throw new Stop($"{SpectralCodes.InvalidArgument}: f may depend only on {x}; it also depends on {name}.");
    }

    private static bool IsIdenticallyZero(ExpressionNode f, string x)
    {
        if (Ex.IsZero(Ex.SimplifyKeeping(f, []))) return true;
        return !Ex.Mentions(f, x) && NumericalOperations.TryConstant(f, out var value) && value == 0;
    }

    private static string Convention()
        => "Convention: f̂(ξ) = ∫ f(x) e^(−2πixξ) dx, so that ‖f̂‖₂ = ‖f‖₂. The existing fourier operation uses e^(−iωt) instead, and no shared transform-convention registry exists in the engine, so this result states its convention here and is not converted by a registry.";

    private static string Definition()
        => "Δx² = ∫(x − x̄)²|f|² dx/‖f‖² and Δξ² = ∫(ξ − ξ̄)²|f̂|² dξ/‖f̂‖², each taken about its own mean, and the Heisenberg–Pauli–Weyl inequality is Δx·Δξ ≥ 1/(4π) = " + G(Bound) + ".";

    private static string SourceNote()
        => $"{SpectralCodes.SourceLimited}: the inequality and its equality case (f = C e^(2πibx) e^(−γ(x−a)²) with γ > 0) are quoted from Folland and Sitaram, Theorem 1.1; that source was not retrieved for this result, so the theorem is context only and raises no status.";

    private static string RigorousNote(string what)
        => $"{SpectralCodes.RigorousIntervalsMissing}: {what}; a certified result needs an interval enclosure of the error, and no interval provider is registered.";

    private static ExpressionNode Vector(params ExpressionNode[] values) => Ex.Fn("vector", values);

    // ---- uncertainty ---------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult SpreadsCall(FunctionExpression call)
    {
        var f = call.Arguments[0];
        var x = Variable(call.Arguments[1]);
        RequireOneVariable(f, x);
        if (IsIdenticallyZero(f, x))
            throw new SpectralException(SpectralCodes.InvalidDomain, "f is identically zero, so the densities |f|²/‖f‖² and |f̂|²/‖f̂‖² are not defined.");
        if (GaussianForm.TryRecognize(f, x) is { } gaussian) return GaussianSpreads(gaussian, x);
        if (Ex.Mentions(f, "i"))
            throw new SpectralException(UncertaintyCodes.ComplexValued, "f contains the imaginary unit and is not a constant times the exponential of a quadratic, so its spreads are not computed; only real-valued f and the Gaussian family are handled.");
        return GeneralSpreads(f, x);
    }

    /// <summary>The closed forms for C e^(2πibx) e^(−γ(x−a)²): Δx² = 1/(4γ), Δξ² = γ/(4π²), so Δx·Δξ = 1/(4π) exactly.</summary>
    private static SymbolicResult GaussianSpreads(GaussianForm form, string x)
    {
        if (form.ConstantIsZero)
            throw new SpectralException(SpectralCodes.InvalidDomain, "f is identically zero, so the densities |f|²/‖f‖² and |f̂|²/‖f̂‖² are not defined.");
        if (form.ConstantValue(x) is null)
            throw new Stop($"{SpectralCodes.InvalidArgument}: the constant factor of f could not be evaluated to a finite number.");
        if (!form.Decays)
            throw new SpectralException(SpectralCodes.InvalidDomain, $"f is a constant times e^E with E″ = {Show(form.SecondDerivative)} ≥ 0, so |f|² = |C|²e^(2Re E) does not decay at both ends and f is not in L².");
        var gamma = form.Gamma;
        var gammaValue = -form.SecondDerivativeValue / 2;
        var root = Ex.Fn("sqrt", gamma);
        var dx = Ex.SimplifyKeeping(Ex.Div(Ex.Int(1), Ex.Mul(Ex.Int(2), root)), []);
        var dxi = Ex.SimplifyKeeping(Ex.Div(root, Ex.Mul(Ex.Int(2), Ex.Pi)), []);
        var product = Ex.SimplifyKeeping(Ex.Div(Ex.Int(1), Ex.Mul(Ex.Int(4), Ex.Pi)), []);
        var notes = new List<string>
        {
            Convention(),
            Definition(),
            $"f is recognized as C e^(2πibx) e^(−γ(x−a)²): the exponent has constant second derivative E″ = {Show(form.SecondDerivative)}, so γ = {Show(gamma)} = {G(gammaValue)} > 0. The center a, the modulation b and the constant C change no spread.",
            $"|f|² ∝ e^(−2γ(x−a)²) has variance 1/(4γ), so Δx = {Show(dx)} = {G(1 / (2 * Math.Sqrt(gammaValue)))}. The transform is f̂(ξ) = C√(π/γ) e^(−π²(ξ−b)²/γ) times a phase, so |f̂|² ∝ e^(−2π²(ξ−b)²/γ) has variance γ/(4π²) and Δξ = {Show(dxi)} = {G(Math.Sqrt(gammaValue) / (2 * Math.PI))}.",
            $"Product: Δx·Δξ = {Show(product)} = {G(Bound)}; ratio to 1/(4π): 1. Equality holds, as the theorem predicts for exactly this family; here it is the result of the two closed forms above, not an assumption.",
            SourceNote(),
        };
        return ApproximationOperations.Report(SpreadsName, Vector(dx, dxi, product, Ex.Int(1)), ApproximationStatus.Exact, notes);
    }

    private static NormOutcome Membership(Func<NormOutcome> work, string what)
    {
        try { return work(); }
        catch (FunctionSpaceRefusal refusal)
        {
            return NormOutcome.Refusal(FunctionSpaces.Membership.Undecided, UncertaintyCodes.Undecided, $"{what} could not be examined: {refusal.Message}", []);
        }
    }

    private static SymbolicResult GeneralSpreads(ExpressionNode f, string x)
    {
        var two = new Rational(2, 1);
        var l2 = Membership(() => FunctionNorms.Lp(f, x, null, null, two), "Membership in L²");
        if (l2.Membership == FunctionSpaces.Membership.NotMember)
            throw new SpectralException(SpectralCodes.InvalidDomain, $"f is not in L²: {l2.Message}");
        if (l2.Membership == FunctionSpaces.Membership.Undecided)
            throw new SpectralException(UncertaintyCodes.Undecided, $"whether f is in L² was not decided, so no spread is reported. {l2.Message}");
        if (l2.IsMember && l2.Value == 0)
            throw new SpectralException(SpectralCodes.InvalidDomain, "‖f‖₂ = 0, so f vanishes almost everywhere and the densities are not defined.");

        var xf = Membership(() => FunctionNorms.Lp(Ex.Mul(Ex.Sym(x), f), x, null, null, two), "Membership of x·f in L²");
        // for f in L², ∫ξ²|f̂|² dξ = ‖f′‖²/(4π²), finite exactly when f is in H¹
        var h1 = Membership(() => FunctionNorms.Sobolev(f, x, null, null, 1, null, true), "Membership of f in H¹");
        var infinite = new List<string>();
        if (xf.Membership == FunctionSpaces.Membership.NotMember)
            infinite.Add($"Δx is infinite: x·f is not in L², so the second moment of |f|² diverges. {xf.Message.Replace("|f|", "|x·f|").Replace("f is not in", "x·f is not in")}");
        if (h1.Membership == FunctionSpaces.Membership.NotMember)
            infinite.Add($"Δξ is infinite: f is not in H¹, and for f in L² the second moment ∫ξ²|f̂|² dξ equals ‖f′‖²/(4π²), which is infinite exactly then. {h1.Message}");
        if (infinite.Count > 0)
        {
            var other = new List<string>();
            if (xf.Membership == FunctionSpaces.Membership.Undecided) other.Add("whether x·f is in L² was not decided");
            if (h1.Membership == FunctionSpaces.Membership.Undecided) other.Add("whether f is in H¹ was not decided");
            throw new SpectralException(SpectralCodes.SpreadInfinite, string.Join(" ", infinite) + (other.Count > 0 ? $" ({string.Join("; ", other)}.)" : "") + " The product Δx·Δξ is then not a finite number and nothing is reported for it.");
        }
        if (xf.Membership == FunctionSpaces.Membership.Undecided || h1.Membership == FunctionSpaces.Membership.Undecided)
            throw new SpectralException(UncertaintyCodes.Undecided, "f is in L², but " + string.Join(" and ", new[] { (xf, "x·f in L²"), (h1, "f in H¹") }.Where(static o => o.Item1.Membership == FunctionSpaces.Membership.Undecided).Select(static o => $"whether {o.Item2} was not decided ({o.Item1.Message.TrimEnd('.')})")) + ", so the spreads are not reported.");

        var moments = Moments(f, x, h1);
        if (moments.Exact is { } exact) return ExactSpreads(f, x, exact);
        return NumericalAfterExactFailure(f, x, moments);
    }

    /// <summary>The sentence that says the four integrals came from the frequency side, and how.</summary>
    private static string FrequencyRoute(FrequencyMoments.Moments dual)
    {
        var w = dual.Variable;
        return $"The four integrals were taken on the frequency side: the fourier operation's table gives F({w}) = ∫ f(x) e^(−i{w}x) dx = {Show(dual.Transform)} in closed form, and by Plancherel with that kernel ‖f‖² = (1/2π)∫|F|² d{w}, ∫x|f|² = (1/2π)∫(Re F′·Im F − Im F′·Re F) d{w}, ∫x²|f|² = (1/2π)∫|F′|² d{w} and ‖f′‖² = (1/2π)∫{w}²|F|² d{w}, each integrated term by term over the terms of F.";
    }

    /// <summary>The four integrals of the spreads for a real f: ‖f‖², ∫x|f|², ∫x²|f|² and ‖f′‖², exact when every one is a proven closed form.</summary>
    private sealed record MomentSet(PiecewiseIntegral Norm, PiecewiseIntegral First, PiecewiseIntegral Second, NormOutcome Derivative)
    {
        internal (ExpressionNode Norm, ExpressionNode First, ExpressionNode Second, ExpressionNode Derivative)? Exact
        {
            get
            {
                if (!(Norm.IsFinite && First.IsFinite && Second.IsFinite) || Derivative.Membership != FunctionSpaces.Membership.Member) return null;
                if (new[] { Norm, First, Second }.Any(static m => m.Status != ApproximationStatus.Exact || m.Closed is null)) return null;
                if (Derivative.Status != ApproximationStatus.Exact || Derivative.Closed is null) return null;
                return (Norm.Closed!, First.Closed!, Second.Closed!, Ex.SimplifyKeeping(Ex.Pow(Derivative.Closed, 2), []));
            }
        }
    }

    private static MomentSet Moments(ExpressionNode f, string x, NormOutcome derivative)
    {
        var squared = Ex.Pow(f, 2);
        var norm = PiecewiseIntegrals.Integrate(squared, x, null, null, nonNegative: true);
        var second = PiecewiseIntegrals.Integrate(Ex.Mul(Ex.Pow(Ex.Sym(x), 2), squared), x, null, null, nonNegative: true);
        // x|f|² is not of one sign; it converges absolutely because x·f and f are both in L², which was proven before this point
        var first = PiecewiseIntegrals.Integrate(PiecewiseIntegrals.Split(Ex.Mul(Ex.Sym(x), squared), x, null, null), x, absolutelyConvergent: true);
        return new MomentSet(norm, first, second, derivative);
    }

    private static SymbolicResult ExactSpreads(ExpressionNode f, string x, (ExpressionNode Norm, ExpressionNode First, ExpressionNode Second, ExpressionNode Derivative) m)
    {
        var mean = Ex.SimplifyKeeping(Ex.Div(m.First, m.Norm), []);
        var positionVariance = Ex.SimplifyKeeping(Ex.Sub(Ex.Div(m.Second, m.Norm), Ex.Pow(mean, 2)), []);
        var frequencyVariance = Ex.SimplifyKeeping(Ex.Div(m.Derivative, Ex.Mul(Ex.Mul(Ex.Int(4), Ex.Pow(Ex.Pi, 2)), m.Norm)), []);
        var dx = Ex.SimplifyKeeping(Ex.Fn("sqrt", positionVariance), []);
        var dxi = Ex.SimplifyKeeping(Ex.Fn("sqrt", frequencyVariance), []);
        var product = Ex.SimplifyKeeping(Ex.Mul(dx, dxi), []);
        if (!NumericalOperations.TryConstant(dx, out var dxv) || !NumericalOperations.TryConstant(dxi, out var dxiv) || !NumericalOperations.TryConstant(product, out var pv))
            return NumericalAfterExactFailure(f, x, null);
        if (pv < Bound * (1 - 1e-12))
            throw new SpectralException(SpectralCodes.DiscretizationError, $"the integrals gave Δx·Δξ = {G(pv)}, below 1/(4π) = {G(Bound)}, which no function can have; the integrals disagree with each other, so nothing is reported.");
        var ratio = Ex.SimplifyKeeping(Ex.Mul(Ex.Mul(Ex.Int(4), Ex.Pi), product), []);
        _ = NumericalOperations.TryConstant(ratio, out var ratioValue);
        var notes = new List<string>
        {
            Convention(),
            Definition(),
            $"f is real, so |f̂| is even and ξ̄ = 0. Position: ‖f‖² = {Show(m.Norm)}, ∫x|f|² = {Show(m.First)}, ∫x²|f|² = {Show(m.Second)}; every one is an exact closed form from the integrator, so x̄ = {Show(mean)} and Δx² = {Show(positionVariance)}.",
            $"Frequency: by Plancherel, ∫ξ²|f̂|² dξ = ‖f′‖²/(4π²) for f in H¹ (proven for this f), with ‖f′‖² = {Show(m.Derivative)}, so Δξ² = {Show(frequencyVariance)}.",
            $"Δx = {Show(dx)} = {G(dxv)}; Δξ = {Show(dxi)} = {G(dxiv)}.",
            $"Product: Δx·Δξ = {Show(product)} = {G(pv)}; ratio to 1/(4π): {Show(ratio)} = {G(ratioValue)}. " + (Math.Abs(ratioValue - 1) < 1e-12 ? "Equality holds." : "Equality does not hold, so f is not of the form C e^(2πibx) e^(−γ(x−a)²)."),
            SourceNote(),
        };
        return ApproximationOperations.Report(SpreadsName, Vector(dx, dxi, product, ratio), ApproximationStatus.Exact, notes);
    }

    /// <remarks>
    /// When the grid does not settle and the integrals on the x side were not all evaluated, the four integrals are taken on the frequency side from
    /// the fourier operation's table, if it has the transform; that route runs only then, since its pair integrals cost more than the grid.
    /// </remarks>
    private static SymbolicResult NumericalAfterExactFailure(ExpressionNode f, string x, MomentSet? moments)
    {
        if (!DoubleFunction.TryCompile(f, x, out var function, out var diagnostic))
            throw new Stop($"{SpectralCodes.InvalidArgument}: f could not be evaluated as a real function of {x}: {diagnostic}");
        return NumericalSpreads(function, moments, () => FrequencyMoments.TryCompute(f, x));
    }

    private static SymbolicResult NumericalSpreads(Func<double, double> function, MomentSet? moments, Func<FrequencyMoments.Moments?> frequencySide)
    {
        var outcome = SpreadGrid.Refine(function);
        var notes = new List<string> { Convention(), Definition() };
        double dx, dxi;
        var status = ApproximationStatus.Numerical;
        string method;
        if (outcome.Converged)
        {
            (dx, dxi) = (outcome.Finest.PositionSpread, outcome.Finest.FrequencySpread);
            method = "grid";
            notes.Add($"Method: f was sampled on a uniform grid of N = {outcome.Finest.Count} points on [−{G(outcome.Finest.HalfWidth)}, {G(outcome.Finest.HalfWidth)}] with step h = {G(outcome.Finest.Step)}, f̂ formed with the radix-two FFT scaled by h, and the means and variances taken as sums over the grid. The window was doubled and the step halved (N × 4) {outcome.History.Count - 1} time(s) until both spreads changed by less than {G(SpreadGrid.Tolerance)} (relative).");
            notes.Add($"The last refinement changed Δx by {G(outcome.PositionChange)} and Δξ by {G(outcome.FrequencyChange)} (relative); that observed change is an estimate of the discretization error, not a bound. The grid mean of x is {G(outcome.Finest.PositionMean)} and of ξ is {G(outcome.Finest.FrequencyMean)}.");
        }
        else if (moments is { Norm.IsFinite: true, First.IsFinite: true, Second.IsFinite: true, Derivative.IsMember: true })
        {
            var (m0, m1, m2, d) = (moments.Norm.Value, moments.First.Value, moments.Second.Value, moments.Derivative.Value * moments.Derivative.Value);
            (dx, dxi) = (Math.Sqrt(m2 / m0 - (m1 / m0) * (m1 / m0)), Math.Sqrt(d / (4 * Math.PI * Math.PI * m0)));
            method = "quadrature";
            status = ApproximationStatuses.Weakest(ApproximationStatus.Numerical, moments.Norm.Status, moments.First.Status, moments.Second.Status, moments.Derivative.Status);
            notes.Add($"Method: the grid did not settle (up to N = {SpreadGrid.MaximumCount}, the spreads were still changing by {G(outcome.PositionChange)} and {G(outcome.FrequencyChange)}), so the four integrals ‖f‖², ∫x|f|², ∫x²|f|² and ‖f′‖² were evaluated by the integrator's numerical quadrature, with ∫ξ²|f̂|² dξ = ‖f′‖²/(4π²). Their closed forms were not found, so the result is not exact.");
            notes.Add($"The integrator's error estimates for those four integrals are {G(moments.Norm.ErrorEstimate)}, {G(moments.First.ErrorEstimate)}, {G(moments.Second.ErrorEstimate)} and {G(moments.Derivative.ErrorEstimate)}; the status is the weakest of the integrals' own statuses.");
        }
        else if (frequencySide() is { } dual)
        {
            var (m0, m1, m2, d) = (dual.Norm.Value, dual.First.Value, dual.Second.Value, dual.Derivative.Value);
            (dx, dxi) = (Math.Sqrt(m2 / m0 - (m1 / m0) * (m1 / m0)), Math.Sqrt(d / (4 * Math.PI * Math.PI * m0)));
            method = "frequency side";
            status = ApproximationStatuses.Weakest(ApproximationStatus.Numerical, dual.Norm.Status, dual.First.Status, dual.Second.Status, dual.Derivative.Status);
            notes.Add($"Method: the grid did not settle (up to N = {SpreadGrid.MaximumCount}, the spreads were still changing by {G(outcome.PositionChange)} and {G(outcome.FrequencyChange)}), and the integrals on the x side were not all evaluated. {FrequencyRoute(dual)} Their closed forms were not all found, so the result is not exact.");
            notes.Add($"The integrator's error estimates for those four integrals are {G(dual.Norm.ErrorEstimate)}, {G(dual.First.ErrorEstimate)}, {G(dual.Second.ErrorEstimate)} and {G(dual.Derivative.ErrorEstimate)}; the status is the weakest of the integrals' own statuses.");
        }
        else
        {
            var steps = string.Join("; ", outcome.History.Select(static g => $"N = {g.Count}: Δx = {G(g.PositionSpread)}, Δξ = {G(g.FrequencySpread)}"));
            throw new SpectralException(SpectralCodes.DiscretizationError, $"the grid spreads did not settle to {G(SpreadGrid.Tolerance)} (relative) up to N = {SpreadGrid.MaximumCount} ({steps}), so no value is reported; a slowly decaying tail or a singular point is the usual cause.");
        }
        var product = dx * dxi;
        if (!(product >= Bound))
            throw new SpectralException(SpectralCodes.DiscretizationError, $"the computed Δx·Δξ = {G(product)} is below 1/(4π) = {G(Bound)}, which no function can have, so it is an artifact of the discretization and is not reported.");
        var ratio = product / Bound;
        notes.Add($"Δx = {G(dx)}; Δξ = {G(dxi)}.");
        notes.Add($"Product: Δx·Δξ = {G(product)}; ratio to 1/(4π): {G(ratio)}. Equality is not credited to a computed value; it is credited only when f is recognized as C e^(2πibx) e^(−γ(x−a)²) and the closed forms are used.");
        notes.Add($"Membership: f ∈ L², x·f ∈ L² and f ∈ H¹ were each proven before the spreads were computed ({method}).");
        notes.Add(RigorousNote("the discretization error is observed, not enclosed"));
        notes.Add(SourceNote());
        return ApproximationOperations.Report(SpreadsName, Vector(Num(dx), Num(dxi), Num(product), Num(ratio)), status, notes);
    }

    private static ExpressionNode Num(double value) => NumericalOperations.Number(value);

    // ---- gabor and spectrogram -------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult GaborCall(FunctionExpression call, bool spectrogram)
    {
        var f = call.Arguments[0];
        var x = Variable(call.Arguments[1]);
        var x0 = Number(call.Arguments[2], "window center x0");
        var xi0 = Number(call.Arguments[3], "frequency ξ0");
        RequireOneVariable(f, x);
        var name = spectrogram ? SpectrogramName : GaborName;
        var quadrature = GaborTransform.Integrate(f, x, x0, xi0);
        var form = GaussianForm.TryRecognize(f, x);
        var closed = form is null ? null : GaborTransform.ClosedForm(form, x, x0, xi0);
        var status = ApproximationStatus.Numerical;
        var value = quadrature.Value;
        var notes = new List<string>
        {
            Convention(),
            $"Window: g(t) = 2^(1/4) e^(−πt²), normalized so that ‖g‖₂ = 1. V_g f(x₀, ξ₀) = ∫ f(t) g(t − x₀) e^(−2πiξ₀t) dt at x₀ = {G(x0)}, ξ₀ = {G(xi0)}; the spectrogram is |V_g f|².",
            $"Quadrature: composite 16-point Gauss–Legendre over {quadrature.Pieces} smooth piece(s) of f within {G(GaborTransform.Reach)} of x₀ (the window is below 1e-87 beyond that), {quadrature.Panels} panels on the finest piece, after doubling the panel count until the change was below {G(GaborTransform.Tolerance)} of the integral of the modulus of the integrand ({G(quadrature.Modulus)}). The last change was {G(quadrature.LastChange)}.",
        };
        if (quadrature.SplitNote is not null) notes.Add(quadrature.SplitNote);
        if (!quadrature.Converged)
        {
            status = ApproximationStatuses.Weakest(status, ApproximationStatus.Estimate);
            notes.Add($"The quadrature did not reach the tolerance within {GaborTransform.MaximumDoublings} doublings; the last change {G(quadrature.LastChange)} is an estimate of its error, not a bound.");
        }
        if (!quadrature.SplitComplete)
        {
            status = ApproximationStatuses.Weakest(status, ApproximationStatus.Estimate);
            notes.Add("The search for breakpoints of f was not proven complete, so a discontinuity or kink missed inside a piece would limit the accuracy.");
        }
        if (closed is { } closedValue)
        {
            var gap = (closedValue - quadrature.Value).Magnitude;
            if (gap <= 1e-9 * Math.Max(quadrature.Modulus, closedValue.Magnitude))
            {
                value = closedValue;
                notes.Add($"Closed form: f = C e^(αt² + βt + δ) is a Gaussian, for which V_g f = C 2^(1/4) √(π/A) exp(B²/(4A) + D) with A = π − α, B = β + 2πx₀ − 2πiξ₀ and D = δ − πx₀². It agrees with the quadrature to {G(gap)}; the value is the closed form evaluated in floating point, so it is numerical, not exact.");
            }
            else
            {
                status = ApproximationStatuses.Weakest(status, ApproximationStatus.Unverified);
                notes.Add($"Closed form: the Gaussian formula gives {G(closedValue.Real)} + {G(closedValue.Imaginary)}i but the quadrature gives {G(quadrature.Value.Real)} + {G(quadrature.Value.Imaginary)}i; they differ by {G(gap)}, so neither is confirmed and the quadrature value is returned.");
            }
        }
        notes.Add($"{SpectralCodes.SourceLimited}: Gabor frame theory (the Balian–Low theorem and the density conditions for a lattice of translations and modulations) is not implemented and its sources were not retrieved. This call gives one value of the transform and makes no claim about frames, reconstruction or the sampling density.");
        notes.Add(RigorousNote("the quadrature error is observed from successive panel counts, not enclosed"));
        var answer = spectrogram ? Num(value.Magnitude * value.Magnitude) : ComplexNumber(value);
        if (spectrogram) notes.Add($"V_g f = {G(value.Real)} {(value.Imaginary < 0 ? "−" : "+")} {G(Math.Abs(value.Imaginary))}i, and |V_g f|² = {G(value.Magnitude * value.Magnitude)}.");
        return ApproximationOperations.Report(name, answer, status, notes);
    }

    private static ExpressionNode ComplexNumber(Complex z)
        => z.Imaginary == 0 ? Num(z.Real)
            : z.Imaginary < 0 ? Ex.Sub(Num(z.Real), Ex.Mul(Num(-z.Imaginary), Ex.Sym("i")))
            : Ex.Add(Num(z.Real), Ex.Mul(Num(z.Imaginary), Ex.Sym("i")));
}

/// <summary>Codes this feature uses that are not in the shared list.</summary>
internal static class UncertaintyCodes
{
    /// <summary>Membership of f in L², of x·f in L² or of f in H¹ could neither be proven nor refuted.</summary>
    internal const string Undecided = FunctionSpaces.FunctionSpaceCodes.UndecidedMembership;

    /// <summary>f contains the imaginary unit and is not a Gaussian-family function; only real-valued f is handled outside that family.</summary>
    internal const string ComplexValued = SpectralCodes.InvalidArgument;
}
