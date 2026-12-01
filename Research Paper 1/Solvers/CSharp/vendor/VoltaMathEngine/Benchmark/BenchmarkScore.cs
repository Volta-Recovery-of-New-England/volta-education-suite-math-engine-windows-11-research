using System.Globalization;

namespace VoltaMathEngine.Benchmark;

/// <summary>A named band of the score scale, from a modest laptop to a supercomputer.</summary>
public sealed record BenchmarkClass(string Name, long AtLeast);

/// <summary>One scene's frame rate result with the number of surface cells it drew.</summary>
public sealed record OrbitSceneResult(string Name, int Cells, FrameRateReport Frames);

/// <summary>
/// The headline number. It adds two parts: calculation points (weighted operations per second) and graphics
/// points (surface cells drawn per second at the slowest 1 percent of frames, so hitching costs score).
/// A workload that failed adds nothing and marks the run incomplete.
/// </summary>
public sealed record BenchmarkScore(long Total, long ComputePoints, long GraphicsPoints, bool IsComplete, BenchmarkClass Class)
{
    /// <summary>Bands by figure count: 5 figures basic, 6 standard, 7 research, 8 and up supercomputer.</summary>
    public static IReadOnlyList<BenchmarkClass> Classes { get; } =
    [
        new("Entry", 0),
        new("Basic", 10_000),
        new("Standard", 100_000),
        new("Research", 1_000_000),
        new("Supercomputer", 10_000_000),
    ];

    /// <summary>Operations-per-second weight for each calculation workload, so heavier work earns more per run.</summary>
    internal static double WeightFor(string workload) => workload switch
    {
        "Arithmetic" => 1,
        "Exact powers" => 4,
        "Functions" => 2,
        "2D plot" => 150,
        _ => 1,
    };

    /// <summary>Scales detail-weighted frame rate into the same range as calculation points.</summary>
    internal const double GraphicsDivisor = 10;

    public static BenchmarkScore Compute(IReadOnlyList<ComputeBenchmarkResult> compute, IReadOnlyList<OrbitSceneResult> orbit)
    {
        ArgumentNullException.ThrowIfNull(compute);
        ArgumentNullException.ThrowIfNull(orbit);
        var computePoints = compute.Where(r => r.Succeeded).Sum(r => r.OperationsPerSecond * WeightFor(r.Name));
        var graphicsPoints = orbit.Sum(s => s.Cells * s.Frames.OnePercentLowFps / GraphicsDivisor);
        var complete = compute.Count > 0 && orbit.Count > 0 && compute.All(r => r.Succeeded);
        var total = (long)Math.Round(computePoints + graphicsPoints);
        return new(total, (long)Math.Round(computePoints), (long)Math.Round(graphicsPoints), complete, ClassFor(total));
    }

    public static BenchmarkClass ClassFor(long total) => Classes.Last(c => total >= c.AtLeast);

    /// <summary>A short form that fits a tile: 24,838 stays whole, then 248.4K, 1.2M, 340M, 1.5B, 2.1T.</summary>
    public static string Abbreviate(long value)
    {
        var magnitude = Math.Abs((double)value);
        if (magnitude < 100_000) return value.ToString("N0", CultureInfo.InvariantCulture);
        string[] suffixes = ["K", "M", "B", "T"];
        var scaled = magnitude;
        var index = -1;
        while (Math.Round(scaled) >= 1000 && index < suffixes.Length - 1 || index < 0) { scaled /= 1000; index++; }
        var text = scaled >= 99.95 ? scaled.ToString("0", CultureInfo.InvariantCulture) : scaled.ToString("0.#", CultureInfo.InvariantCulture);
        return (value < 0 ? "-" : string.Empty) + text + suffixes[index];
    }
}
