namespace VoltaMathEngine.Benchmark;

/// <summary>How one frame-rate goal fared across a run of frames.</summary>
public sealed record FrameRateTierResult(int TargetFps, double PercentOnTime, bool Met);

public sealed record FrameRateReport(
    int Frames,
    double AverageFps,
    double MedianFps,
    double OnePercentLowFps,
    int? HighestTierMet,
    IReadOnlyList<FrameRateTierResult> Tiers);

/// <summary>
/// Turns per-frame times into a verdict on the frame-rate goals. A goal is met when at least 99 percent of the
/// frames finish inside the goal's frame time, so one stutter-free average cannot hide a run that keeps hitching.
/// </summary>
public static class FrameRateScoring
{
    public static IReadOnlyList<int> Targets { get; } = [30, 60, 120, 240];

    /// <summary>Share of frames that must make the goal's frame time for the goal to count as held.</summary>
    public const double RequiredPercentOnTime = 99;

    public static FrameRateReport Score(IReadOnlyList<double> frameMilliseconds)
    {
        ArgumentNullException.ThrowIfNull(frameMilliseconds);
        if (frameMilliseconds.Count == 0) throw new ArgumentException("At least one frame is needed to score a run.", nameof(frameMilliseconds));
        if (frameMilliseconds.Any(ms => !double.IsFinite(ms) || ms <= 0)) throw new ArgumentException("Frame times must be positive and finite.", nameof(frameMilliseconds));

        var sorted = frameMilliseconds.OrderBy(ms => ms).ToArray();
        var average = 1000 / frameMilliseconds.Average();
        var median = 1000 / Percentile(sorted, 50);
        var onePercentLow = 1000 / Percentile(sorted, 99);
        var tiers = Targets
            .Select(target =>
            {
                var onTime = 100d * frameMilliseconds.Count(ms => ms <= 1000d / target) / frameMilliseconds.Count;
                return new FrameRateTierResult(target, onTime, onTime >= RequiredPercentOnTime);
            })
            .ToArray();
        return new FrameRateReport(frameMilliseconds.Count, average, median, onePercentLow, tiers.Where(t => t.Met).Select(t => (int?)t.TargetFps).LastOrDefault(), tiers);
    }

    /// <summary>Nearest-rank percentile of an ascending list.</summary>
    internal static double Percentile(IReadOnlyList<double> ascending, double percent) =>
        ascending[Math.Clamp((int)Math.Ceiling(percent / 100 * ascending.Count) - 1, 0, ascending.Count - 1)];
}
