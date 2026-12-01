using System.Collections.Immutable;
using System.Globalization;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.FunctionSpaces;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Transforms;

namespace VoltaMathEngine.Spectral;

/// <summary>
/// A periodic function in the form the series needs it: either an expression on [a, b] with period T = b − a, or samples over one period with a declared
/// period. Both are mapped to the angle θ = 2π(x − m)/T, where m is the midpoint of [a, b] for an expression and the start of the period for samples,
/// so that the coefficients are those of g(θ) = f(m + Tθ/2π) on a 2π period.
/// </summary>
internal sealed class PeriodicSource
{
    internal ExpressionNode? Body { get; init; }

    internal string Variable { get; init; } = "x";

    internal ExpressionNode? LowerNode { get; init; }

    internal ExpressionNode? UpperNode { get; init; }

    internal double Lower { get; init; }

    internal double Upper { get; init; }

    internal Func<double, double>? Function { get; init; }

    internal double[]? Samples { get; init; }

    internal double Period { get; init; }

    internal bool IsSamples => Samples is not null;

    /// <summary>The value of x at θ = 0: the midpoint of [a, b], or the start of the sampled period.</summary>
    internal double Origin => IsSamples ? 0 : (Lower + Upper) / 2;

    internal bool IsStandard => !IsSamples && Math.Abs(Lower + Math.PI) < 1e-12 && Math.Abs(Upper - Math.PI) < 1e-12;

    internal double Theta(double x) => 2 * Math.PI * (x - Origin) / Period;

    internal double X(double theta) => Origin + Period * theta / (2 * Math.PI);

    /// <summary>The sentence that states the convention and the rescaling, so that no coefficient is read in a different variable than it was computed in.</summary>
    internal string Convention()
    {
        const string series = "Convention: g(θ) ~ ½a₀ + Σ(aₙ cos nθ + bₙ sin nθ), aₙ = (1/π)∫g(θ)cos nθ dθ and bₙ = (1/π)∫g(θ)sin nθ dθ over one period of length 2π; in complex form cₙ = (1/2π)∫g(θ)e^(−inθ) dθ, c₀ = ½a₀, cₙ = (aₙ − i bₙ)/2 and c₋ₙ = conj(cₙ) for n ≥ 1.";
        if (IsSamples)
            return $"{series} The samples cover one period of length T = {SpectralFormat.G6(Period)}, the j-th at x = jT/M for M samples, and θ = 2πx/T, so the series is in θ and g(θ) = f(Tθ/2π); the coefficients are those of g, not of f in x.";
        if (IsStandard) return $"{series} The period is 2π on (−π, π), so θ = {Variable}.";
        return $"{series} f is given on [{SpectralFormat.G6(Lower)}, {SpectralFormat.G6(Upper)}], so its period is T = {SpectralFormat.G6(Period)}, rescaled to 2π by θ = 2π({Variable} − m)/T with m = {SpectralFormat.G6(Origin)} the midpoint of the interval; the coefficients are those of g(θ) = f(m + Tθ/2π), not of f in {Variable}.";
    }
}

/// <summary>The coefficients aₙ, bₙ for n = 0..N, with how they were obtained and which of them cannot be relied on.</summary>
internal sealed class SeriesCoefficients
{
    internal required double[] A { get; init; }

    internal required double[] B { get; init; }

    /// <summary>The closed forms of aₙ and bₙ when every coefficient was integrated exactly, otherwise null.</summary>
    internal ExpressionNode?[]? ClosedA { get; init; }

    internal ExpressionNode?[]? ClosedB { get; init; }

    internal required ApproximationStatus Status { get; init; }

    /// <summary>How much the coefficients with n ≤ N changed between the last two sampling grids; NaN when no refinement was made.</summary>
    internal double Change { get; init; } = double.NaN;

    /// <summary>The number of samples in the grid the values come from; 0 for the exact route.</summary>
    internal int Grid { get; init; }

    /// <summary>|cₙ| for n = 0..M/2 on that grid, which the decay and aliasing checks read; null for the exact route.</summary>
    internal double[]? Magnitude { get; init; }

    /// <summary>The indices n ≤ N whose coefficients are no larger than the aliased tail of the samples.</summary>
    internal ImmutableArray<int> Unreliable { get; init; } = [];

    /// <summary>True when the samples have content in the top eighth of the resolved band, which cannot be told from content folded down from above it.</summary>
    internal bool Aliased { get; init; }

    internal double Edge { get; init; }

    internal required ImmutableArray<string> Notes { get; init; }

    internal bool IsExact => ClosedA is not null;

    internal int N => A.Length - 1;
}

/// <summary>
/// The coefficients of a periodic function, the partial sum and the Fejér mean. A function whose pieces are polynomials is integrated exactly by the
/// trigonometric expansion of the function-space provider; every other function, and every sampled signal, goes through the transforms provider's FFT
/// of equispaced samples. A function is sampled at the midpoints of M equal cells, doubling M until the coefficients stop changing or the sample cap
/// is reached, and the last change is reported as the estimate of the error.
/// </summary>
internal static class FourierSeriesCore
{
    /// <summary>The largest harmonic the exact route is asked for: every N a call accepts, since the coefficients of a piecewise polynomial cost a fixed amount each.</summary>
    internal const int ExactMaximumN = MaximumN;

    /// <summary>The largest N any call accepts.</summary>
    internal const int MaximumN = 2000;

    /// <summary>The most samples one grid may hold.</summary>
    internal const int MaximumGrid = 1 << 20;

    /// <summary>The most samples a sampled signal may carry; a length that is not a power of two uses the direct transform and is held to a smaller bound.</summary>
    internal const int MaximumSignal = 65536;

    internal const int MaximumDirectSignal = 4096;

    /// <summary>The relative size of a coefficient below which it is taken to be roundoff.</summary>
    internal const double Roundoff = 1e-9;

    internal const string RigorousNote = SpectralCodes.RigorousIntervalsMissing
        + ": nothing here is certified; a certified result needs an interval enclosure of the integration or sampling error, and no rigorous-interval provider is registered.";

    private static (double Re, double Im)[] Fft((double Re, double Im)[] x)
        => (x.Length & (x.Length - 1)) == 0 ? TransformOperations.RadixTwo(x) : TransformOperations.DirectDft(x);

    /// <summary>The complex coefficients cₙ, n = 0..M/2, of M samples, taken at θⱼ = θ₀ + 2πj/M.</summary>
    private static (double[] Re, double[] Im) Spectrum(double[] values, double theta0)
    {
        var m = values.Length;
        var transformed = Fft([.. values.Select(static v => (v, 0.0))]);
        var top = m / 2;
        var re = new double[top + 1];
        var im = new double[top + 1];
        for (var n = 0; n <= top; n++)
        {
            // e^(−inθⱼ) = e^(−inθ₀)·e^(−2πinj/M)
            var phase = -n * theta0;
            var (c, s) = (Math.Cos(phase), Math.Sin(phase));
            var (yr, yi) = (transformed[n].Re / m, transformed[n].Im / m);
            re[n] = yr * c - yi * s;
            im[n] = yr * s + yi * c;
        }
        return (re, im);
    }

    private static double[] Magnitudes(double[] re, double[] im) => [.. re.Select((r, n) => Math.Sqrt(r * r + im[n] * im[n]))];

    /// <summary>The functions's values at the midpoints of M equal cells of the period, which never lie on a breakpoint at the ends or at the middle of a symmetric interval.</summary>
    private static double[] Sample(PeriodicSource source, int cells)
    {
        var values = new double[cells];
        var f = source.Function!;
        for (var j = 0; j < cells; j++)
        {
            var x = source.Lower + source.Period * (j + 0.5) / cells;
            var v = f(x);
            if (!double.IsFinite(v))
                throw new SpectralException(SpectralCodes.NonFiniteValue, $"f({SpectralFormat.G6(x)}) is not a finite number, so the integrals over a period cannot be sampled.");
            values[j] = v;
        }
        return values;
    }

    /// <summary>The coefficients of one grid for the call: aₙ = 2 Re cₙ and bₙ = −2 Im cₙ.</summary>
    private static (double[] A, double[] B) RealForm(double[] re, double[] im, int n)
    {
        var a = new double[n + 1];
        var b = new double[n + 1];
        for (var k = 0; k <= n; k++) { a[k] = 2 * re[k]; b[k] = k == 0 ? 0 : -2 * im[k]; }
        return (a, b);
    }

    /// <summary>Whether the top eighth of the band carries content, and the level of it that the coefficients are measured against.</summary>
    internal static (bool Aliased, double Edge, ImmutableArray<int> Unreliable) Alias(double[] magnitude, int n)
    {
        var top = magnitude.Length - 1;
        var reference = magnitude.Max();
        var span = Math.Max(2, (2 * top) / 8);
        var edge = 0.0;
        for (var k = Math.Max(1, top - span + 1); k <= top; k++) edge = Math.Max(edge, magnitude[k]);
        var aliased = reference > 0 && edge > Roundoff * reference;
        var flagged = ImmutableArray.CreateBuilder<int>();
        if (aliased)
            for (var k = 1; k <= Math.Min(n, top); k++)
                if (magnitude[k] <= 10 * edge) flagged.Add(k);
        return (aliased, edge, flagged.ToImmutable());
    }

    /// <summary>The coefficients of a sampled signal. N must stay below the Nyquist index M/2.</summary>
    internal static SeriesCoefficients FromSamples(double[] samples, double period, int n)
    {
        var m = samples.Length;
        if (m < 4) throw new SpectralException(SpectralCodes.InvalidLength, "At least four samples over a period are needed.");
        var pow2 = (m & (m - 1)) == 0;
        if (m > MaximumSignal || (!pow2 && m > MaximumDirectSignal))
            throw new SpectralException(SpectralCodes.ResourceLimited, $"At most {MaximumSignal.ToString(CultureInfo.InvariantCulture)} samples are accepted, or {MaximumDirectSignal.ToString(CultureInfo.InvariantCulture)} when the count is not a power of two.");
        if (samples.Any(static v => !double.IsFinite(v))) throw new SpectralException(SpectralCodes.NonFiniteValue, "Every sample must be a finite number.");
        var top = m / 2;
        if (n >= top)
            throw new SpectralException(SpectralCodes.InvalidArgument, $"{m.ToString(CultureInfo.InvariantCulture)} samples resolve harmonics below the Nyquist index {top.ToString(CultureInfo.InvariantCulture)}; N must be at most {(top - 1).ToString(CultureInfo.InvariantCulture)}.");
        var (re, im) = Spectrum(samples, 0);
        var magnitude = Magnitudes(re, im);
        var (a, b) = RealForm(re, im, n);
        var (aliased, edge, flagged) = Alias(magnitude, n);
        var notes = ImmutableArray.CreateBuilder<string>();
        notes.Add($"The {m.ToString(CultureInfo.InvariantCulture)} samples were transformed by the transforms provider's FFT as cₙ = (1/M)Σ gⱼ e^(−2πinj/M), j = 0..M−1; the transform of equispaced samples is exact for a trigonometric polynomial of degree below M/2 and otherwise folds the harmonics above M/2 onto the lower ones.");
        var status = ApproximationStatus.Numerical;
        if (aliased)
        {
            notes.Add($"{SpectralCodes.Unreliable}: the samples have content in the top eighth of the resolved band (|cₙ| up to {SpectralFormat.G3(edge)} at n near {top.ToString(CultureInfo.InvariantCulture)}), which cannot be told from content folded down from higher harmonics. A coefficient no larger than ten times that level is dominated by the possible fold-over and is not to be relied on; those with n ≤ {n.ToString(CultureInfo.InvariantCulture)} are {Describe(flagged)}.");
            if (!flagged.IsEmpty) status = ApproximationStatus.Unverified;
        }
        return new SeriesCoefficients { A = a, B = b, Status = status, Grid = m, Magnitude = magnitude, Unreliable = flagged, Aliased = aliased, Edge = edge, Notes = notes.ToImmutable() };
    }

    internal static string Describe(ImmutableArray<int> flagged)
        => flagged.IsEmpty ? "none" : flagged.Length <= 8 ? "n = " + string.Join(", ", flagged.Select(static k => k.ToString(CultureInfo.InvariantCulture))) : $"n = {flagged[0].ToString(CultureInfo.InvariantCulture)} to {flagged[^1].ToString(CultureInfo.InvariantCulture)} ({flagged.Length.ToString(CultureInfo.InvariantCulture)} coefficients)";

    /// <summary>Whether f is integrable over a period: refused when it is not, and undecided when the integrator could not say.</summary>
    internal static (bool Established, string? Reason) Integrable(PeriodicSource source)
    {
        try
        {
            var norm = FunctionNorms.Lp(source.Body!, source.Variable, source.LowerNode, source.UpperNode, new Rational(1, 1));
            if (norm.Membership == Membership.NotMember)
                throw new SpectralException(SpectralCodes.InvalidDomain, $"f is not integrable over [{SpectralFormat.G6(source.Lower)}, {SpectralFormat.G6(source.Upper)}]: {norm.Message}");
            return norm.IsMember ? (true, null) : (false, norm.Message);
        }
        catch (FunctionSpaceRefusal refusal)
        {
            return (false, refusal.Message);
        }
    }

    /// <summary>|cₙ|, n = 0..M/2, from one grid of M midpoint samples of f over the period; the decay is read from it.</summary>
    internal static double[] SampledMagnitude(PeriodicSource source, int cells = 1 << 15)
    {
        var (re, im) = Spectrum(Sample(source, cells), -Math.PI + Math.PI / cells);
        return Magnitudes(re, im);
    }

    /// <summary>The coefficients of an expression: exact when the pieces are polynomials and N is within the exact route, otherwise from the FFT with a refinement estimate.</summary>
    internal static SeriesCoefficients FromFunction(PeriodicSource source, int n)
    {
        var notes = ImmutableArray.CreateBuilder<string>();
        if (n <= ExactMaximumN && TryExact(source, n, notes) is { } exact) return exact;
        var (integrable, reason) = Integrable(source);
        if (n > ExactMaximumN)
            notes.Add($"The exact route integrates the trigonometric system up to harmonic {ExactMaximumN.ToString(CultureInfo.InvariantCulture)}; N = {n.ToString(CultureInfo.InvariantCulture)} is beyond it, so the coefficients come from samples.");

        var cells = 4096;
        while (cells < 32 * (n + 1)) cells <<= 1;
        var (re, im) = Spectrum(Sample(source, cells), -Math.PI + Math.PI / cells);
        var change = double.NaN;
        var settled = false;
        while (true)
        {
            var finer = cells * 2;
            var (reFine, imFine) = Spectrum(Sample(source, finer), -Math.PI + Math.PI / finer);
            change = 0;
            var reference = 0.0;
            for (var k = 0; k <= n; k++)
            {
                change = Math.Max(change, Math.Max(Math.Abs(2 * (reFine[k] - re[k])), Math.Abs(2 * (imFine[k] - im[k]))));
                reference = Math.Max(reference, 2 * Math.Sqrt(reFine[k] * reFine[k] + imFine[k] * imFine[k]));
            }
            (re, im, cells) = (reFine, imFine, finer);
            settled = change <= Roundoff * Math.Max(reference, double.Epsilon);
            if (settled || finer >= MaximumGrid) break;
        }
        var magnitude = Magnitudes(re, im);
        var (a, b) = RealForm(re, im, n);
        var (aliased, edge, flagged) = Alias(magnitude, n);
        notes.Add($"The coefficients are sums over {cells.ToString(CultureInfo.InvariantCulture)} samples of f at the midpoints of equal cells of the period, by the transforms provider's FFT, cₙ = (1/M)Σ g(θⱼ)e^(−inθⱼ).");
        var status = ApproximationStatus.Numerical;
        if (settled) notes.Add($"The coefficients with n ≤ {n.ToString(CultureInfo.InvariantCulture)} changed by at most {SpectralFormat.G3(change)} when the grid was doubled from {(cells / 2).ToString(CultureInfo.InvariantCulture)} to {cells.ToString(CultureInfo.InvariantCulture)} samples, which is at the level of roundoff.");
        else
        {
            status = ApproximationStatus.Estimate;
            notes.Add($"The coefficients with n ≤ {n.ToString(CultureInfo.InvariantCulture)} still changed by {SpectralFormat.G3(change)} when the grid was doubled from {(cells / 2).ToString(CultureInfo.InvariantCulture)} to {cells.ToString(CultureInfo.InvariantCulture)} samples, the largest grid allowed; that change is the estimate of the error, not a bound. A function with a jump or a corner converges only algebraically in the number of samples.");
        }
        if (!integrable)
        {
            status = ApproximationStatuses.Weakest(status, ApproximationStatus.Conditional);
            notes.Add($"Integrability of f over a period was not established ({reason}); the coefficients assume it.");
        }
        if (!flagged.IsEmpty)
        {
            status = ApproximationStatuses.Weakest(status, ApproximationStatus.Unverified);
            notes.Add($"{SpectralCodes.Unreliable}: the samples are not fine enough for the coefficients with {Describe(flagged)}.");
        }
        return new SeriesCoefficients { A = a, B = b, Status = status, Change = change, Grid = cells, Magnitude = magnitude, Unreliable = flagged, Aliased = aliased, Edge = edge, Notes = notes.ToImmutable() };
    }

    /// <summary>The exact coefficients of a function that is a polynomial on each piece, integrated by parts by the function-space provider.</summary>
    private static SeriesCoefficients? TryExact(PeriodicSource source, int n, ImmutableArray<string>.Builder notes)
    {
        try
        {
            var system = OrthogonalExpansions.Classical(OrthogonalFamily.Fourier, source.Variable, n, source.LowerNode, source.UpperNode, ExactMaximumN);
            var inner = new List<string>();
            if (OrthogonalExpansions.FourierExact(source.Body!, system, PiecewiseIntegrals.DefaultMaximumPieces, inner) is not { Status: ApproximationStatus.Exact } expansion) return null;
            var a = new double[n + 1];
            var b = new double[n + 1];
            var closedA = new ExpressionNode?[n + 1];
            var closedB = new ExpressionNode?[n + 1];
            a[0] = 2 * expansion.Coefficients[0];
            closedA[0] = expansion.Closed[0] is { } c0 ? Ex.SimplifyKeeping(Ex.Mul(Ex.Int(2), c0), []) : null;
            closedB[0] = Ex.Int(0);
            for (var k = 1; k <= n; k++)
            {
                (a[k], b[k]) = (expansion.Coefficients[2 * k - 1], expansion.Coefficients[2 * k]);
                (closedA[k], closedB[k]) = (expansion.Closed[2 * k - 1], expansion.Closed[2 * k]);
            }
            if (closedA.Any(static c => c is null) || closedB.Any(static c => c is null)) return null;
            notes.Add("f is a polynomial on each piece of the period, so every coefficient was integrated exactly by parts; the values are decimal renderings of the closed forms.");
            return new SeriesCoefficients { A = a, B = b, ClosedA = closedA, ClosedB = closedB, Status = ApproximationStatus.Exact, Notes = notes.ToImmutable() };
        }
        catch (FunctionSpaceRefusal)
        {
            return null;
        }
    }

    // ---- sums ---------------------------------------------------------------------------------------------------------------------------------------

    /// <summary>S_N(θ) = ½a₀ + Σ(aₙ cos nθ + bₙ sin nθ), or the Fejér mean σ_N(θ) = Σ(1 − |n|/(N+1))cₙe^(inθ), which weights the n-th harmonic by 1 − n/(N+1).</summary>
    internal static double Sum(double[] a, double[] b, int n, double theta, bool fejer)
    {
        var total = a[0] / 2;
        for (var k = 1; k <= n; k++)
        {
            var weight = fejer ? 1 - (double)k / (n + 1) : 1;
            total += weight * (a[k] * Math.Cos(k * theta) + b[k] * Math.Sin(k * theta));
        }
        return total;
    }

    /// <summary>
    /// The extreme value of S_N on the right of a jump at θ: the largest value when the function steps up there, the smallest when it steps down. It is
    /// found on a grid refined over the first three lobes after the jump, then by golden-section search around the best grid point.
    /// </summary>
    internal static double ExtremumAfterJump(double[] a, double[] b, int n, double theta, bool rising)
    {
        var width = 3 * Math.PI / (n + 0.5);
        const int cells = 3000;
        double Value(double t) => (rising ? 1 : -1) * Sum(a, b, n, t, false);
        var (bestIndex, best) = (1, double.NegativeInfinity);
        for (var j = 1; j <= cells; j++)
        {
            var v = Value(theta + width * j / cells);
            if (v > best) (bestIndex, best) = (j, v);
        }
        var (lo, hi) = (theta + width * (bestIndex - 1) / cells, theta + width * (bestIndex + 1) / cells);
        var ratio = (Math.Sqrt(5) - 1) / 2;
        for (var iteration = 0; iteration < 80; iteration++)
        {
            var (x1, x2) = (hi - ratio * (hi - lo), lo + ratio * (hi - lo));
            if (Value(x1) < Value(x2)) lo = x1; else hi = x2;
        }
        return (rising ? 1 : -1) * Value((lo + hi) / 2);
    }
}
