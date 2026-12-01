using VoltaMathEngine.Transforms;

namespace VoltaMathEngine.Spectral;

/// <summary>One sampled evaluation of the two spreads: the window half-width, the step, the point count and the spreads themselves.</summary>
internal sealed record GridSpreads(double HalfWidth, double Step, int Count, double PositionSpread, double FrequencySpread, double PositionMean, double FrequencyMean);

/// <summary>The outcome of the grid refinement: the finest evaluation, the spreads' change from the previous one, and whether both changes met the tolerance.</summary>
internal sealed record GridOutcome(GridSpreads Finest, GridSpreads Previous, bool Converged, IReadOnlyList<GridSpreads> History)
{
    internal double PositionChange => Math.Abs(Finest.PositionSpread - Previous.PositionSpread) / Math.Max(Finest.PositionSpread, double.Epsilon);

    internal double FrequencyChange => Math.Abs(Finest.FrequencySpread - Previous.FrequencySpread) / Math.Max(Finest.FrequencySpread, double.Epsilon);
}

/// <summary>
/// The spreads of a real function on a uniform grid. f is sampled at x_k = −L + (k + ½)h, k = 0..N−1, h = 2L/N, so that no sample sits on the origin;
/// f̂(ξ_j) = h Σ f(x_k) e^(−2πi x_k ξ_j) at ξ_j = j/(Nh), j = −N/2..N/2−1, comes from the radix-two FFT of the samples (the phase from the offset of the
/// grid leaves |f̂| unchanged). The means and variances of |f|² and |f̂|² are sums over the grid. The window is widened and the step halved together,
/// N growing by 4 each time, until both spreads change by less than the tolerance between successive grids.
/// </summary>
internal static class SpreadGrid
{
    internal const double StartHalfWidth = 16;

    internal const int StartCount = 512;

    internal const int MaximumCount = 1 << 21;

    internal const double Tolerance = 1e-7;

    internal static GridOutcome Refine(Func<double, double> f)
    {
        var history = new List<GridSpreads>();
        var (halfWidth, count) = (StartHalfWidth, StartCount);
        while (true)
        {
            history.Add(Evaluate(f, halfWidth, count));
            if (history.Count >= 2)
            {
                var (previous, finest) = (history[^2], history[^1]);
                var outcome = new GridOutcome(finest, previous, false, history);
                if (outcome.PositionChange < Tolerance && outcome.FrequencyChange < Tolerance) return outcome with { Converged = true };
                if (count * 4 > MaximumCount) return outcome;
            }
            else if (count * 4 > MaximumCount) return new GridOutcome(history[^1], history[^1], false, history);
            halfWidth *= 2;
            count *= 4;
        }
    }

    internal static GridSpreads Evaluate(Func<double, double> f, double halfWidth, int count)
    {
        var step = 2 * halfWidth / count;
        var samples = new (double Re, double Im)[count];
        var nodes = new double[count];
        for (var k = 0; k < count; k++)
        {
            var x = -halfWidth + (k + 0.5) * step;
            var value = f(x);
            if (!double.IsFinite(value)) throw new SpectralException(SpectralCodes.NonFiniteValue, $"f is not a finite real number at x = {SpectralFormat.G6(x)}, a sample point of the grid.");
            nodes[k] = x;
            samples[k] = (value, 0);
        }
        var (positionMean, positionVariance) = Moments(nodes, samples.Select(static s => s.Re * s.Re).ToArray());
        var spectrum = TransformOperations.RadixTwo(samples);
        var frequencies = new double[count];
        var density = new double[count];
        for (var j = 0; j < count; j++)
        {
            frequencies[j] = (j < count / 2 ? j : j - count) / (count * step);
            density[j] = spectrum[j].Re * spectrum[j].Re + spectrum[j].Im * spectrum[j].Im;
        }
        var (frequencyMean, frequencyVariance) = Moments(frequencies, density);
        return new GridSpreads(halfWidth, step, count, Math.Sqrt(positionVariance), Math.Sqrt(frequencyVariance), positionMean, frequencyMean);
    }

    /// <summary>The mean and the variance (about the mean) of the points under non-negative weights; the mean is subtracted before the second moment is summed.</summary>
    private static (double Mean, double Variance) Moments(double[] points, double[] weights)
    {
        var total = 0.0;
        var first = 0.0;
        for (var k = 0; k < points.Length; k++) { total += weights[k]; first += points[k] * weights[k]; }
        if (!(total > 0) || !double.IsFinite(total)) return (double.NaN, double.NaN);
        var mean = first / total;
        var second = 0.0;
        for (var k = 0; k < points.Length; k++) second += (points[k] - mean) * (points[k] - mean) * weights[k];
        return (mean, second / total);
    }
}
