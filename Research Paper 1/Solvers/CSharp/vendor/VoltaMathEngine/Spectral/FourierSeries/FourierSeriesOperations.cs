using System.Collections.Immutable;
using System.Globalization;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.FunctionSpaces;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Spectral;

/// <summary>
/// Fourier series of a periodic function: fouriercoef and fouriercoefc (the real and complex coefficients, exact when f is a polynomial on each piece and
/// from the FFT of samples otherwise, or from a sampled signal), fourierpartial and fejer (the partial sum S_N and the Fejér mean at a point),
/// fourierconv (the convergence report at a point: the pointwise theorem when its hypotheses can be verified, L², the jumps, the Gibbs overshoot and the
/// decay of the coefficients) and fouriergibbs (the extreme of S_N beside each jump). Nothing is certified, because no rigorous-interval provider is registered.
/// </summary>
public static class FourierSeriesOperations
{
    internal const string CoefficientsName = "fourier-series-coefficients";

    internal const string ComplexName = "fourier-series-complex-coefficients";

    internal const string PartialName = "fourier-series-partial-sum";

    internal const string FejerName = "fejer-mean";

    internal const string ConvergenceName = "fourier-series-convergence";

    internal const string GibbsName = "fourier-series-gibbs";

    /// <summary>The most harmonics fouriercoef and fouriercoefc list.</summary>
    internal const int MaximumListedN = 128;

    /// <summary>The N at which fourierconv compares the sampled Gibbs maximum with the limit.</summary>
    internal const int ReportN = 201;

    public static readonly ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =
    [
        (CoefficientsName, "The real Fourier coefficients a₀, a₁, b₁, …, a_N, b_N of a periodic function on [a, b] (default (−π, π)), exact when f is a polynomial on each piece and from the FFT of samples otherwise, or of one period of samples: fouriercoef(f, x, N), fouriercoef(f, x, N, a, b) or fouriercoef(vector(samples), N[, period])", (e, _) => Guard(e, CoefficientsName, "fouriercoef", 2, 5, c => CoefficientCall(c, complex: false))),
        (ComplexName, "The complex Fourier coefficients c₀, Re c₁, Im c₁, …, Re c_N, Im c_N with cₙ = (1/2π)∫g e^(−inθ)dθ: fouriercoefc(f, x, N), fouriercoefc(f, x, N, a, b) or fouriercoefc(vector(samples), N[, period])", (e, _) => Guard(e, ComplexName, "fouriercoefc", 2, 5, c => CoefficientCall(c, complex: true))),
        (PartialName, "The partial sum S_N(x0) = ½a₀ + Σ(aₙ cos nθ + bₙ sin nθ) of the Fourier series of a periodic function: fourierpartial(f, x, N, x0) or fourierpartial(f, x, N, x0, a, b)", (e, _) => Guard(e, PartialName, "fourierpartial", 4, 6, c => PartialCall(c, fejer: false))),
        (FejerName, "The Fejér mean σ_N(x0) = Σ(1 − |n|/(N+1))cₙe^(inθ) of the Fourier series of a periodic function, which weights the n-th harmonic by 1 − n/(N+1): fejer(f, x, N, x0) or fejer(f, x, N, x0, a, b)", (e, _) => Guard(e, FejerName, "fejer", 4, 6, c => PartialCall(c, fejer: true))),
        (ConvergenceName, "The convergence report of the Fourier series of a periodic function at x0: the pointwise limit when the hypotheses of the pointwise theorem are verified, L² convergence, the jumps, the Gibbs overshoot and the decay of the coefficients: fourierconv(f, x, x0) or fourierconv(f, x, x0, a, b)", (e, _) => Guard(e, ConvergenceName, "fourierconv", 3, 5, ConvergenceCall)),
        (GibbsName, "The extreme value of the partial sum S_N just after each jump of a periodic function, against its limit f(x+) plus ((2/π)Si(π) − 1)/2 of the jump: fouriergibbs(f, x, N) or fouriergibbs(f, x, N, a, b)", (e, _) => Guard(e, GibbsName, "fouriergibbs", 3, 5, GibbsCall)),
    ];

    /// <summary>A request this layer refuses, with the sentence that says why.</summary>
    private sealed class Stop(string message) : Exception(message);

    private static SymbolicResult Guard(ExpressionNode expression, string operation, string call, int minimum, int maximum, Func<FunctionExpression, SymbolicResult> handler)
    {
        // The arity check comes first so that a call that is not this one always names the call this operation owns.
        if (expression is not FunctionExpression f || f.Name != call || f.Arguments.Length < minimum || f.Arguments.Length > maximum)
            return SymbolicResult.Failed($"The {operation} operation expects {call} with {minimum}..{maximum} arguments.", operation);
        try { return handler(f); }
        catch (Stop stop) { return SymbolicResult.Failed(stop.Message, operation); }
        catch (SpectralException spectral) { return SymbolicResult.Failed($"{spectral.Code}: {spectral.Message}", operation); }
        catch (FunctionSpaceRefusal refusal)
        {
            var code = refusal.Code == FunctionSpaceCodes.NotInSpace ? SpectralCodes.InvalidDomain : refusal.Code;
            return SymbolicResult.Failed($"{code}: {refusal.Message}", operation);
        }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            return SymbolicResult.Failed($"refused: {ex.Message}", operation);
        }
    }

    // ---- argument reading ---------------------------------------------------------------------------------------------------------------------------

    private static string I(int value) => value.ToString(CultureInfo.InvariantCulture);

    private static string G(double value) => SpectralFormat.G6(value);

    private static double Number(ExpressionNode node, string what)
    {
        if (!NumericalOperations.TryConstant(node, out var value)) throw new Stop($"The {what} must be a real number.");
        if (!double.IsFinite(value)) throw new Stop($"{SpectralCodes.InvalidArgument}: the {what} must be finite.");
        return value;
    }

    private static int Whole(ExpressionNode node, string what, int minimum, int maximum)
    {
        if (!NumericalOperations.TryConstant(node, out var value) || value != Math.Floor(value))
            throw new Stop($"The {what} must be a whole number from {I(minimum)} to {I(maximum)}.");
        if (value < minimum) throw new Stop($"{SpectralCodes.InvalidArgument}: the {what} must be at least {I(minimum)}.");
        if (value > maximum) throw new Stop($"{SpectralCodes.ResourceLimited}: the {what} may be at most {I(maximum)}.");
        return (int)value;
    }

    private static PeriodicSource FunctionSource(ExpressionNode body, ExpressionNode variable, ExpressionNode? lower, ExpressionNode? upper)
    {
        if (variable is not SymbolExpression { Name: var x }) throw new Stop("The second argument must be a variable name.");
        var a = lower is null ? -Math.PI : Number(lower, "lower end");
        var b = upper is null ? Math.PI : Number(upper, "upper end");
        if (!(a < b)) throw new Stop($"{SpectralCodes.InvalidArgument}: the interval needs a lower end below the upper end.");
        if (!DoubleFunction.TryCompile(body, x, out var f, out var diagnostic))
            throw new Stop($"The expression could not be evaluated as a real function of {x}: {diagnostic}");
        return new PeriodicSource
        {
            Body = body, Variable = x, Function = f, Lower = a, Upper = b, Period = b - a,
            LowerNode = lower ?? Ex.Neg(Ex.Pi), UpperNode = upper ?? Ex.Pi,
        };
    }

    private static PeriodicSource FunctionSource(FunctionExpression call, int bounds)
        => FunctionSource(call.Arguments[0], call.Arguments[1], bounds < call.Arguments.Length ? call.Arguments[bounds] : null, bounds + 1 < call.Arguments.Length ? call.Arguments[bounds + 1] : null);

    private static ExpressionNode Vector(IEnumerable<ExpressionNode> values) => Ex.Fn("vector", [.. values]);

    private static ExpressionNode Real(double value) => NumericalOperations.Number(value);

    private static SymbolicResult Report(string operation, ExpressionNode answer, ApproximationStatus status, List<string> notes)
    {
        if (status != ApproximationStatus.Exact) notes.Add(FourierSeriesCore.RigorousNote);
        return ApproximationOperations.Report(operation, answer, status, notes);
    }

    // ---- fouriercoef and fouriercoefc ---------------------------------------------------------------------------------------------------------------

    private static SymbolicResult CoefficientCall(FunctionExpression call, bool complex)
    {
        PeriodicSource source;
        int n;
        SeriesCoefficients coefficients;
        if (call.Arguments[0] is FunctionExpression { Name: "vector" } samples)
        {
            if (call.Arguments.Length > 3) throw new Stop($"The sample form takes {(complex ? "fouriercoefc" : "fouriercoef")}(vector(samples), N) or with a period as a third argument.");
            var values = samples.Arguments.Select(s => Number(s, "sample")).ToArray();
            n = Whole(call.Arguments[1], "number of harmonics N", 0, MaximumListedN);
            var period = call.Arguments.Length == 3 ? Number(call.Arguments[2], "period") : 2 * Math.PI;
            if (!(period > 0)) throw new Stop($"{SpectralCodes.InvalidArgument}: the period must be positive.");
            source = new PeriodicSource { Samples = values, Period = period, Lower = 0, Upper = period };
            coefficients = FourierSeriesCore.FromSamples(values, period, n);
        }
        else
        {
            if (call.Arguments.Length == 4) throw new Stop("An interval needs both its ends: give a and b, or neither.");
            if (call.Arguments.Length < 3) throw new Stop("The function form takes fouriercoef(f, x, N) or with the interval ends a and b.");
            source = FunctionSource(call, 3);
            n = Whole(call.Arguments[2], "number of harmonics N", 0, MaximumListedN);
            coefficients = FourierSeriesCore.FromFunction(source, n);
        }
        var notes = new List<string> { source.Convention(), complex
            ? $"The answer lists c₀ = ½a₀, then Re cₙ = aₙ/2 and Im cₙ = −bₙ/2 for n = 1..{I(n)}; cₙ for negative n is the conjugate."
            : $"The answer lists a₀, then aₙ and bₙ for n = 1..{I(n)}, so it has {I(2 * n + 1)} entries." };
        if (n == 0) notes.Add("N = 0: only the constant term ½a₀, the mean of g over a period, is returned.");
        notes.AddRange(coefficients.Notes);
        if (FourierSeriesReport.ParityStatement(source) is { } parity) notes.Add(parity);
        notes.AddRange(DecayNotes(source, coefficients));
        var answer = coefficients.IsExact ? ExactList(coefficients, complex) : Vector(NumericList(coefficients, complex));
        return Report(complex ? ComplexName : CoefficientsName, answer, coefficients.Status, notes);
    }

    private static IEnumerable<ExpressionNode> NumericList(SeriesCoefficients c, bool complex)
    {
        yield return Real(complex ? c.A[0] / 2 : c.A[0]);
        for (var k = 1; k <= c.N; k++)
        {
            yield return Real(complex ? c.A[k] / 2 : c.A[k]);
            yield return Real(complex ? -c.B[k] / 2 : c.B[k]);
        }
    }

    private static ExpressionNode ExactList(SeriesCoefficients c, bool complex)
    {
        ExpressionNode Half(ExpressionNode e) => Ex.SimplifyKeeping(Ex.Div(e, Ex.Int(2)), []);
        var entries = new List<ExpressionNode> { complex ? Half(c.ClosedA![0]!) : c.ClosedA![0]! };
        for (var k = 1; k <= c.N; k++)
        {
            entries.Add(complex ? Half(c.ClosedA![k]!) : c.ClosedA![k]!);
            entries.Add(complex ? Ex.SimplifyKeeping(Ex.Neg(Half(c.ClosedB![k]!)), []) : c.ClosedB![k]!);
        }
        return Vector(entries);
    }

    /// <summary>The decay of the coefficients: proven from the piecewise structure when it is complete, and observed from the samples when there are any.</summary>
    private static IEnumerable<string> DecayNotes(PeriodicSource source, SeriesCoefficients coefficients)
    {
        var notes = new List<string>();
        if (!source.IsSamples && FourierSeriesReport.ProvenDecay(source, FourierSeriesReport.FindJumps(source)) is { } proven) notes.Add(proven);
        if (coefficients.Magnitude is { } magnitude) notes.Add(FourierSeriesReport.ObservedDecay(magnitude));
        return notes;
    }

    // ---- fourierpartial and fejer -------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult PartialCall(FunctionExpression call, bool fejer)
    {
        if (call.Arguments.Length == 5) throw new Stop("An interval needs both its ends: give a and b, or neither.");
        var source = FunctionSource(call, 4);
        var n = Whole(call.Arguments[2], "number of harmonics N", 0, FourierSeriesCore.MaximumN);
        var x0 = Number(call.Arguments[3], "point x0");
        var coefficients = FourierSeriesCore.FromFunction(source, n);
        var theta = source.Theta(x0);
        var value = FourierSeriesCore.Sum(coefficients.A, coefficients.B, n, theta, fejer);
        var status = ApproximationStatuses.Weakest(coefficients.Status, ApproximationStatus.Numerical);
        var notes = new List<string> { source.Convention() };
        notes.Add(fejer
            ? $"σ_N(x0) = Σ over |n| ≤ N of (1 − |n|/(N+1))cₙe^(inθ₀) = c₀ + Σ(1 − n/(N+1))(aₙ cos nθ₀ + bₙ sin nθ₀), the mean of S_0..S_N, at N = {I(n)} and θ₀ = {G(theta)} (x0 = {G(x0)})."
            : $"S_N(x0) = ½a₀ + Σ(aₙ cos nθ₀ + bₙ sin nθ₀) over n = 1..N, at N = {I(n)} and θ₀ = {G(theta)} (x0 = {G(x0)}).");
        if (n == 0) notes.Add(fejer ? "N = 0: σ₀ = c₀ = ½a₀, the mean of g over a period." : "N = 0: S₀ = ½a₀, the mean of g over a period.");
        notes.AddRange(coefficients.Notes);
        if (coefficients.IsExact) notes.Add("The coefficients are exact; the sum of their decimal values is computed in floating point.");
        if (fejer)
        {
            var (low, high) = Range(source);
            var change = double.IsNaN(coefficients.Change) ? 0 : coefficients.Change;
            var tolerance = 1e-9 * Math.Max(Math.Abs(low), Math.Abs(high)) + 10 * change * (n + 1);
            if (value < low - tolerance || value > high + tolerance)
            {
                status = ApproximationStatuses.Weakest(status, ApproximationStatus.Unverified);
                notes.Add($"The mean {G(value)} lies outside [{G(low)}, {G(high)}], the range of f over its samples, which Fejér's theorem rules out; the coefficients or the sampling are not to be relied on.");
            }
            else notes.Add($"The mean {G(value)} lies within [{G(low)}, {G(high)}], the range of f over its samples, as it must (checked on the samples, not proven).");
            notes.Add($"{SpectralCodes.SourceLimited}: Fejér's theorem, that σ_N stays between the infimum and the supremum of f and tends to the mean of the one-sided limits at a jump, is cited as context. Its source was not retrieved, and it is not used to set the status of this result.");
        }
        else if (FiniteValue(source, x0) is { } fx) notes.Add($"For comparison f({G(x0)}) = {G(fx)}; the partial sum differs from it by {SpectralFormat.G3(value - fx)}.");
        return Report(fejer ? FejerName : PartialName, Real(value), status, notes);
    }

    private static (double Low, double High) Range(PeriodicSource source)
    {
        var (low, high) = (double.PositiveInfinity, double.NegativeInfinity);
        const int cells = 4096;
        for (var j = 0; j < cells; j++)
        {
            var v = source.Function!(source.Lower + source.Period * (j + 0.5) / cells);
            if (!double.IsFinite(v)) continue;
            (low, high) = (Math.Min(low, v), Math.Max(high, v));
        }
        return (low, high);
    }

    private static double? FiniteValue(PeriodicSource source, double x)
    {
        var v = source.Function!(x);
        return double.IsFinite(v) ? v : null;
    }

    // ---- fourierconv ----------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult ConvergenceCall(FunctionExpression call)
    {
        if (call.Arguments.Length == 4) throw new Stop("An interval needs both its ends: give a and b, or neither.");
        var source = FunctionSource(call, 3);
        var x0 = Number(call.Arguments[2], "point x0");
        var (integrable, reason) = FourierSeriesCore.Integrable(source);
        var jumps = FourierSeriesReport.FindJumps(source);
        var verdict = FourierSeriesReport.Pointwise(source, jumps, x0, call.Arguments[2]);
        var status = ApproximationStatus.Numerical;
        var notes = new List<string> { source.Convention() };

        notes.Add(verdict.Note);
        double candidate;
        if (verdict.Verified) candidate = (verdict.Left + verdict.Right) / 2;
        else
        {
            status = ApproximationStatus.Conditional;
            var d = 1e-9 * source.Period;
            var l = double.IsFinite(verdict.Left) ? verdict.Left : source.Function!(x0 - d);
            var r = double.IsFinite(verdict.Right) ? verdict.Right : source.Function!(x0 + d);
            if (!double.IsFinite(l) || !double.IsFinite(r)) throw new SpectralException(SpectralCodes.NonFiniteValue, $"f is not finite on either side of x = {G(x0)}, so no candidate value can be shown.");
            candidate = (l + r) / 2;
            notes.Add($"The value shown, {G(candidate)}, is the mean of f at the two sides of x = {G(x0)} (or of its one-sided limits where they were found); it is the value of the series there only if the hypotheses hold.");
        }
        if (!integrable)
        {
            status = ApproximationStatuses.Weakest(status, ApproximationStatus.Conditional);
            notes.Add($"Integrability of f over a period was not established ({reason}); the report assumes it.");
        }

        notes.Add(SquareIntegrable(source));

        var points = jumps.Points;
        if (jumps.Established)
            notes.Add(points.IsEmpty
                ? "Jumps: the periodic extension of f has no jump; a removable discontinuity, where the one-sided limits agree, is not a jump."
                : $"Jumps: the periodic extension of f has {I(points.Length)} jump(s), found from the piecewise structure with a jump at the end of the period counted once: {string.Join("; ", points.Select(j => $"x = {G(j.X)}, from {G(j.Left)} to {G(j.Right)}, size {G(j.Size)}"))}.");
        else
            notes.Add($"Jumps: the jump set is not established ({jumps.Reason}); a scan of samples found {(points.IsEmpty ? "none" : I(points.Length) + ": " + string.Join("; ", points.Select(j => $"x = {G(j.X)}, from {G(j.Left)} to {G(j.Right)}, size {G(j.Size)}")))}, which is not a proof.");

        if (!points.IsEmpty)
        {
            var coefficients = FourierSeriesCore.FromFunction(source, ReportN);
            var (lines, _) = GibbsLines(source, points, coefficients, ReportN);
            notes.AddRange(lines);
            status = ApproximationStatuses.Weakest(status, coefficients.Status);
        }

        if (FourierSeriesReport.ProvenDecay(source, jumps) is { } proven) notes.Add(proven);
        notes.Add(FourierSeriesReport.ObservedDecay(FourierSeriesCore.SampledMagnitude(source)));
        notes.Add($"{SpectralCodes.SourceLimited}: Fejér's theorem, that the means σ_N stay between the infimum and the supremum of f and so converge uniformly for a continuous periodic f, is cited as context. Its source was not retrieved, and it does not raise the status of this report.");
        return Report(ConvergenceName, Real(candidate), status, notes);
    }

    private static string SquareIntegrable(PeriodicSource source)
    {
        try
        {
            var norm = FunctionNorms.Lp(source.Body!, source.Variable, source.LowerNode, source.UpperNode, new Rational(2, 1));
            if (norm.IsMember)
                return "L²: f is in L² over a period and the trigonometric system is complete in L², so S_N → f in the L² norm and Parseval's identity (1/π)∫g(θ)² dθ = ½a₀² + Σ(aₙ² + bₙ²) holds. Pointwise and uniform convergence need more than this.";
            return $"L²: membership of f in L² over a period was not established ({norm.Message}), so L² convergence is not claimed.";
        }
        catch (FunctionSpaceRefusal refusal)
        {
            return $"L²: membership of f in L² over a period was not established ({refusal.Message}), so L² convergence is not claimed.";
        }
    }

    // ---- fouriergibbs ---------------------------------------------------------------------------------------------------------------------------------

    /// <summary>The Gibbs report for each jump: the limit of the overshoot and the extreme of S_N found beside the jump.</summary>
    internal static (List<string> Notes, double[] Extrema) GibbsLines(PeriodicSource source, ImmutableArray<JumpPoint> points, SeriesCoefficients coefficients, int n)
    {
        var fraction = OrthogonalExpansions.GibbsFraction;
        var notes = new List<string>
        {
            $"Gibbs: at a jump of size s the partial sums overshoot by the fraction ((2/π)Si(π) − 1)/2 = {fraction.ToString("G10", CultureInfo.InvariantCulture)} of s, where (2/π)Si(π) = {(1 + 2 * fraction).ToString("G12", CultureInfo.InvariantCulture)}. The overshoot does not shrink as N grows; it moves toward the jump. It is a property of the series, not an error of the method.",
        };
        var extrema = new double[points.Length];
        for (var k = 0; k < points.Length; k++)
        {
            var j = points[k];
            var extremum = FourierSeriesCore.ExtremumAfterJump(coefficients.A, coefficients.B, n, source.Theta(j.X), j.Size > 0);
            extrema[k] = extremum;
            var limit = j.Right + fraction * j.Size;
            notes.Add($"Gibbs at x = {G(j.X)}: the jump is {G(j.Size)}, from {G(j.Left)} to {G(j.Right)}, so the extreme of S_N after the jump tends to f(x+) + {G(fraction)}·({G(j.Size)}) = {G(limit)}. At N = {I(n)} the extreme of S_N on a grid refined around the jump is {G(extremum)}, which is {SpectralFormat.G3(extremum - limit)} from the limit; the overshoot beyond f(x+) is {G((extremum - j.Right) / j.Size)} of the jump.");
        }
        return (notes, extrema);
    }

    private static SymbolicResult GibbsCall(FunctionExpression call)
    {
        if (call.Arguments.Length == 4) throw new Stop("An interval needs both its ends: give a and b, or neither.");
        var source = FunctionSource(call, 3);
        var n = Whole(call.Arguments[2], "number of harmonics N", 1, FourierSeriesCore.MaximumN);
        var jumps = FourierSeriesReport.FindJumps(source);
        if (jumps.Points.IsEmpty)
            throw new Stop(jumps.Established
                ? "The periodic extension of f has no jump, so there is no Gibbs overshoot to report; a removable discontinuity is not a jump."
                : $"No jump was found by a scan of samples, and the jump set was not established ({jumps.Reason}); no Gibbs report is made.");
        var coefficients = FourierSeriesCore.FromFunction(source, n);
        var (lines, extrema) = GibbsLines(source, jumps.Points, coefficients, n);
        var notes = new List<string> { source.Convention(), "The answer lists, for each jump in order of position on the period, the extreme of S_N just after it: the largest value where f steps up and the smallest where it steps down." };
        notes.AddRange(lines);
        if (!jumps.Established) notes.Add($"The jumps come from a scan of samples, not from the piecewise structure ({jumps.Reason}).");
        notes.AddRange(coefficients.Notes);
        return Report(GibbsName, Vector(extrema.Select(Real)), ApproximationStatuses.Weakest(coefficients.Status, ApproximationStatus.Numerical), notes);
    }

    /// <summary>A Gibbs peak: the jump at JumpX, the place X and value of the extreme of S_N after it, and the limit that extreme tends to.</summary>
    internal sealed record GibbsPeak(double JumpX, double X, double Extreme, double Limit);

    /// <summary>The Gibbs view of fouriergibbs on the 2D graph: f and S_N over one period, and the peak beside each jump.</summary>
    internal sealed record GibbsView(IReadOnlyList<(double X, double Y)> Function, IReadOnlyList<(double X, double Y)> PartialSum, IReadOnlyList<GibbsPeak> Peaks, ApproximationStatus Status, IReadOnlyList<string> Notes);

    /// <summary>
    /// fouriergibbs(f, x, N[, a, b]) as a picture: f and the partial sum S_N sampled over one period, and for each jump the extreme of S_N after it
    /// (its value from the same search fouriergibbs reports, its place from the samples) with the limit f(x+) plus the Gibbs fraction of the jump.
    /// </summary>
    internal static (GibbsView? View, string? Error) GibbsPicture(FunctionExpression call, int samples)
    {
        try
        {
            if (call.Arguments.Length is not (3 or 5)) throw new Stop("Write it as fouriergibbs(f, x, N) or fouriergibbs(f, x, N, a, b).");
            var source = FunctionSource(call, 3);
            var n = Whole(call.Arguments[2], "number of harmonics N", 1, FourierSeriesCore.MaximumN);
            var jumps = FourierSeriesReport.FindJumps(source);
            if (jumps.Points.IsEmpty) throw new Stop("The periodic extension of f has no jump, so there is no Gibbs overshoot to draw.");
            var coefficients = FourierSeriesCore.FromFunction(source, n);
            var (lines, extrema) = GibbsLines(source, jumps.Points, coefficients, n);
            var count = Math.Max(samples, 8 * n);
            var lo = source.X(-Math.PI); var hi = source.X(Math.PI);
            var xs = Enumerable.Range(0, count + 1).Select(i => lo + (hi - lo) * i / count).ToList();
            var function = xs.Select(v => (v, source.Function is { } g ? g(v) : double.NaN)).ToList();
            var partial = xs.Select(v => (v, FourierSeriesCore.Sum(coefficients.A, coefficients.B, n, source.Theta(v), fejer: false))).ToList();
            var peaks = new List<GibbsPeak>();
            var lobe = source.Period / n;
            for (var k = 0; k < jumps.Points.Length; k++)
            {
                var j = jumps.Points[k];
                // The place of the extreme: the sample after the jump, within three lobes, whose value is nearest the extreme found by the search.
                var near = Enumerable.Range(1, 600).Select(i => j.X + 3 * lobe * i / 600).Select(v => (X: v, Y: FourierSeriesCore.Sum(coefficients.A, coefficients.B, n, source.Theta(v), fejer: false)));
                var place = (j.Size > 0 ? near.MaxBy(static p => p.Y) : near.MinBy(static p => p.Y)).X;
                peaks.Add(new(j.X, place, extrema[k], j.Right + OrthogonalExpansions.GibbsFraction * j.Size));
            }
            return (new(function, partial, peaks, ApproximationStatuses.Weakest(coefficients.Status, ApproximationStatus.Numerical), lines), null);
        }
        catch (Stop stop) { return (null, stop.Message); }
    }
}
