using System.Diagnostics;
using VoltaMathEngine.Application;
using VoltaMathEngine.Graphing;

namespace VoltaMathEngine.Benchmark;

/// <summary>One measured workload. A failure is recorded as a failure, never dropped from the report.</summary>
public sealed record ComputeBenchmarkResult(string Name, string Detail, int Operations, double ElapsedMilliseconds, bool Succeeded, string? Failure)
{
    public double OperationsPerSecond => Succeeded && ElapsedMilliseconds > 0 ? Operations / (ElapsedMilliseconds / 1000) : 0;
}

/// <summary>How much work each workload is given, from a quick check to a long soak.</summary>
public enum BenchmarkRigor { Light, Standard, Heavy }

/// <summary>
/// Times the engine on workloads of rising difficulty so a machine can be judged against the rigour of maths
/// it is asked to do. Each workload checks its own answers, so a run that returns wrong results fails.
/// </summary>
public sealed class ComputeBenchmark
{
    private readonly IMathApplicationService _application;

    public ComputeBenchmark(IMathApplicationService application) => _application = application ?? throw new ArgumentNullException(nameof(application));

    public static int Scale(BenchmarkRigor rigor) => rigor switch { BenchmarkRigor.Light => 1, BenchmarkRigor.Standard => 10, BenchmarkRigor.Heavy => 100, _ => throw new ArgumentOutOfRangeException(nameof(rigor)) };

    public async Task<IReadOnlyList<ComputeBenchmarkResult>> RunAsync(BenchmarkRigor rigor, CancellationToken cancellationToken = default)
    {
        var scale = Scale(rigor);
        var results = new List<ComputeBenchmarkResult>
        {
            Evaluate("Arithmetic", "((12+7)*3-4)/5", "53/5", 200 * scale, cancellationToken),
            Evaluate("Exact powers", "2^200+3^100", "1606938044259505653062694103672199063651968615055494942823377", 20 * scale, cancellationToken),
            Evaluate("Functions", "sqrt(2)*pi+log(10)", "6.7454680311", 100 * scale, cancellationToken, leadingDigitsOnly: true),
            await Plot("2D plot", "sin(x)*x^2-cos(3*x)", 2 * scale, cancellationToken).ConfigureAwait(false),
        };
        return results;
    }

    private ComputeBenchmarkResult Evaluate(string name, string input, string? expected, int operations, CancellationToken cancellationToken, bool leadingDigitsOnly = false)
    {
        var clock = Stopwatch.StartNew();
        try
        {
            string? first = null;
            for (var index = 0; index < operations; index++)
            {
                cancellationToken.ThrowIfCancellationRequested();
                var evaluation = _application.Evaluate(input);
                if (evaluation.Parse.IsSuccess is false || evaluation.Evaluation is not { IsSuccess: true } outcome)
                    return new(name, input, index, clock.Elapsed.TotalMilliseconds, false, "The engine could not evaluate this expression.");
                var shown = outcome.Value?.ToString();
                first ??= shown;
                if (shown != first) return new(name, input, index, clock.Elapsed.TotalMilliseconds, false, $"The same expression gave '{first}' and then '{shown}'.");
            }
            clock.Stop();
            if (expected is not null && !(leadingDigitsOnly ? first?.StartsWith(expected, StringComparison.Ordinal) == true : first == expected))
                return new(name, input, operations, clock.Elapsed.TotalMilliseconds, false, $"Expected {expected} but got {first}.");
            return new(name, input, operations, clock.Elapsed.TotalMilliseconds, true, null);
        }
        catch (Exception error) when (error is ArgumentException or InvalidOperationException)
        {
            return new(name, input, 0, clock.Elapsed.TotalMilliseconds, false, error.Message);
        }
    }

    private static async Task<ComputeBenchmarkResult> Plot(string name, string source, int plots, CancellationToken cancellationToken)
    {
        var clock = Stopwatch.StartNew();
        try
        {
            using var page = new GraphPage(new MathApplicationService());
            var points = 0;
            for (var index = 0; index < plots; index++)
            {
                page.SetViewport(new(-10 - index, 10 + index, -50, 50));
                var plot = page.AddPlot(source);
                var result = await page.EvaluatePlotAsync(plot.Id, cancellationToken: cancellationToken).ConfigureAwait(false);
                if (!result.IsCurrent || result.Polyline is not { Points.Count: > 0 } polyline)
                    return new(name, source, index, clock.Elapsed.TotalMilliseconds, false, "The plot produced no points.");
                points += polyline.Points.Count;
            }
            clock.Stop();
            return new(name, $"{source} ({points} points)", plots, clock.Elapsed.TotalMilliseconds, true, null);
        }
        catch (Exception error) when (error is ArgumentException or InvalidOperationException)
        {
            return new(name, source, 0, clock.Elapsed.TotalMilliseconds, false, error.Message);
        }
    }
}
