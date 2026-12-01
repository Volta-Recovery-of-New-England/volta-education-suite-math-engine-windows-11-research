using System.Globalization;
using VoltaMathEngine.Application;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Statistics;

public sealed class SeededRandomContext
{
    public const string Algorithm = "splitmix64-v1";
    private ulong _state;

    public SeededRandomContext(int seed) => (_state, Seed) = ((ulong)(uint)seed + 0x9E3779B97F4A7C15UL, seed);
    public int Seed { get; }

    public double NextDouble()
    {
        var z = NextUInt64();
        return (z >> 11) * (1d / (1UL << 53));
    }

    public int NextInt(int exclusiveMaximum)
    {
        if (exclusiveMaximum < 1) throw new ArgumentOutOfRangeException(nameof(exclusiveMaximum));
        // Unbiased bounded integers by multiply-and-reject on the 64-bit stream: the high word of x * bound is the result, and
        // the few low-word values that would make some outcomes one source value more likely than others are redrawn.
        var bound = (ulong)exclusiveMaximum;
        var high = Math.BigMul(NextUInt64(), bound, out var low);
        if (low < bound)
        {
            var threshold = (0UL - bound) % bound;
            while (low < threshold) high = Math.BigMul(NextUInt64(), bound, out low);
        }
        return (int)high;
    }

    private ulong NextUInt64()
    {
        _state += 0x9E3779B97F4A7C15UL;
        var z = _state;
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9UL;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBUL;
        return z ^ (z >> 31);
    }
}

public sealed class VitalDistributionProvider
{
    public double Cdf(string distribution, double value, double degreesOfFreedom = 1)
    {
        ValidateDistribution(distribution, degreesOfFreedom);
        return distribution.ToLowerInvariant() switch
        {
            "normal" or "z" => NormalCdf(value),
            "t" or "student-t" => StudentTCdf(value, degreesOfFreedom),
            "chi-square" or "chisquare" => RegularizedGammaPair(degreesOfFreedom / 2, value / 2).Lower,
            _ => throw new ArgumentException("The requested distribution is not supported.")
        };
    }

    public double Tail(string distribution, double value, double degreesOfFreedom = 1)
    {
        ValidateDistribution(distribution, degreesOfFreedom);
        return distribution.ToLowerInvariant() switch
        {
            "normal" or "z" => NormalUpperTail(value),
            "t" or "student-t" => value >= 0 ? StudentTSurvival(value, degreesOfFreedom) : 1 - StudentTSurvival(-value, degreesOfFreedom),
            "chi-square" or "chisquare" => RegularizedGammaPair(degreesOfFreedom / 2, value / 2).Upper,
            _ => throw new ArgumentException("The requested distribution is not supported.")
        };
    }

    public double Quantile(string distribution, double probability, double degreesOfFreedom = 1)
    {
        ValidateDistribution(distribution, degreesOfFreedom);
        if (!double.IsFinite(probability) || probability <= 0 || probability >= 1) throw new ArgumentOutOfRangeException(nameof(probability));
        if (distribution.Equals("normal", StringComparison.OrdinalIgnoreCase) || distribution.Equals("z", StringComparison.OrdinalIgnoreCase)) return NormalQuantile(probability);
        if (distribution.Equals("t", StringComparison.OrdinalIgnoreCase) || distribution.Equals("student-t", StringComparison.OrdinalIgnoreCase))
        {
            if (probability == .5) return 0;
            var positive = probability > .5;
            var targetTail = positive ? 1 - probability : probability;
            var lowerTail = 0d;
            var upperTail = 1d;
            while (StudentTSurvival(upperTail, degreesOfFreedom) > targetTail)
            {
                upperTail *= 2;
                if (!double.IsFinite(upperTail)) throw new ArithmeticException("Student-t quantile could not be bracketed in the finite range.");
            }
            for (var index = 0; index < 120; index++)
            {
                var middle = lowerTail + (upperTail - lowerTail) / 2;
                if (StudentTSurvival(middle, degreesOfFreedom) > targetTail) lowerTail = middle;
                else upperTail = middle;
            }
            var quantile = lowerTail + (upperTail - lowerTail) / 2;
            return positive ? quantile : -quantile;
        }
        var lower = distribution.StartsWith("chi", StringComparison.OrdinalIgnoreCase) ? 0d : -64d;
        var upper = distribution.StartsWith("chi", StringComparison.OrdinalIgnoreCase) ? Math.Max(1, degreesOfFreedom) : 64d;
        while (distribution.StartsWith("chi", StringComparison.OrdinalIgnoreCase) && Cdf(distribution, upper, degreesOfFreedom) < probability) upper *= 2;
        for (var index = 0; index < 120; index++)
        {
            var middle = (lower + upper) / 2;
            if (Cdf(distribution, middle, degreesOfFreedom) < probability) lower = middle;
            else upper = middle;
        }
        return (lower + upper) / 2;
    }

    private static void ValidateDistribution(string distribution, double degreesOfFreedom)
    {
        if (string.IsNullOrWhiteSpace(distribution)) throw new ArgumentException("A distribution is required.", nameof(distribution));
        if (!double.IsFinite(degreesOfFreedom) || degreesOfFreedom <= 0) throw new ArgumentOutOfRangeException(nameof(degreesOfFreedom));
    }

    private static double NormalCdf(double value) => NormalUpperTail(-value);

    // P(Z > value). The one-sided tail beyond |value| is erfc(|value| / sqrt 2) / 2 = Q(1/2, value^2 / 2) / 2, formed from the upper regularized
    // gamma function directly so that far-tail probabilities are not lost to cancellation against one.
    private static double NormalUpperTail(double value)
    {
        if (double.IsNaN(value)) return double.NaN;
        if (value == 0) return .5;
        var farTail = .5 * RegularizedGammaPair(.5, value * value / 2).Upper;
        return value > 0 ? farTail : 1 - farTail;
    }

    private static double NormalQuantile(double probability)
    {
        var a = new[] { -39.6968302866538, 220.946098424521, -275.928510446969, 138.357751867269, -30.6647980661472, 2.50662827745924 };
        var b = new[] { -54.4760987982241, 161.585836858041, -155.698979859887, 66.8013118877197, -13.2806815528857 };
        var c = new[] { -.00778489400243029, -.322396458041136, -2.40075827716184, -2.54973253934373, 4.37466414146497, 2.93816398269878 };
        var d = new[] { .00778469570904146, .32246712907004, 2.445134137143, 3.75440866190742 };
        const double low = .02425;
        const double high = 1 - low;
        if (probability < low)
        {
            var q = Math.Sqrt(-2 * Math.Log(probability));
            return (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1);
        }
        if (probability > high)
        {
            var q = Math.Sqrt(-2 * Math.Log(1 - probability));
            var numerator = (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]);
            var denominator = ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1);
            return -numerator / denominator;
        }
        var centered = probability - .5;
        var r = centered * centered;
        return (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * centered / (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1);
    }

    private static double StudentTCdf(double value, double degreesOfFreedom)
    {
        if (value == 0) return .5;
        var tail = StudentTSurvival(Math.Abs(value), degreesOfFreedom);
        return value > 0 ? 1 - tail : tail;
    }

    private static double StudentTSurvival(double value, double degreesOfFreedom)
    {
        if (value <= 0) return .5;
        var ratio = degreesOfFreedom / (degreesOfFreedom + value * value);
        return .5 * RegularizedBeta(ratio, degreesOfFreedom / 2, .5);
    }

    private static double RegularizedBeta(double value, double a, double b)
    {
        if (value <= 0) return 0;
        if (value >= 1) return 1;
        var factor = Math.Exp(LogGamma(a + b) - LogGamma(a) - LogGamma(b) + a * Math.Log(value) + b * Math.Log(1 - value));
        if (value < (a + 1) / (a + b + 2)) return factor * BetaContinuedFraction(a, b, value) / a;
        return 1 - factor * BetaContinuedFraction(b, a, 1 - value) / b;
    }

    private static double BetaContinuedFraction(double a, double b, double value)
    {
        const int maximumIterations = 10_000;
        const double epsilon = 3e-14;
        const double minimum = 1e-300;
        var sum = a + b;
        var aPlusOne = a + 1;
        var aMinusOne = a - 1;
        var c = 1d;
        var d = 1 - sum * value / aPlusOne;
        if (Math.Abs(d) < minimum) d = minimum;
        d = 1 / d;
        var fraction = d;
        for (var iteration = 1; iteration <= maximumIterations; iteration++)
        {
            var m2 = 2 * iteration;
            var coefficient = iteration * (b - iteration) * value / ((aMinusOne + m2) * (a + m2));
            d = 1 + coefficient * d;
            if (Math.Abs(d) < minimum) d = minimum;
            c = 1 + coefficient / c;
            if (Math.Abs(c) < minimum) c = minimum;
            d = 1 / d;
            fraction *= d * c;

            coefficient = -(a + iteration) * (sum + iteration) * value / ((a + m2) * (aPlusOne + m2));
            d = 1 + coefficient * d;
            if (Math.Abs(d) < minimum) d = minimum;
            c = 1 + coefficient / c;
            if (Math.Abs(c) < minimum) c = minimum;
            d = 1 / d;
            var delta = d * c;
            fraction *= delta;
            if (Math.Abs(delta - 1) < epsilon) return fraction;
        }
        throw new ArithmeticException("Regularized beta evaluation did not converge.");
    }

    private static (double Lower, double Upper) RegularizedGammaPair(double shape, double value)
    {
        if (double.IsNaN(value)) return (double.NaN, double.NaN);
        if (value <= 0) return (0, 1);
        if (double.IsPositiveInfinity(value)) return (1, 0);
        if (value < shape + 1)
        {
            var sum = 1 / shape;
            var term = sum;
            for (var index = 1; index < 10000; index++)
            {
                term *= value / (shape + index);
                sum += term;
                if (Math.Abs(term) <= Math.Abs(sum) * 1e-14) break;
            }
            var lower = Math.Clamp(sum * Math.Exp(-value + shape * Math.Log(value) - LogGamma(shape)), 0, 1);
            return (lower, 1 - lower);
        }
        var b = value + 1 - shape;
        var c = 1 / 1e-300;
        var d = 1 / b;
        var h = d;
        for (var index = 1; index < 10000; index++)
        {
            var an = -index * (index - shape);
            b += 2;
            d = an * d + b;
            if (Math.Abs(d) < 1e-300) d = 1e-300;
            c = b + an / c;
            if (Math.Abs(c) < 1e-300) c = 1e-300;
            d = 1 / d;
            var delta = d * c;
            h *= delta;
            if (Math.Abs(delta - 1) <= 1e-14) break;
        }
        var upper = Math.Clamp(Math.Exp(-value + shape * Math.Log(value) - LogGamma(shape)) * h, 0, 1);
        return (1 - upper, upper);
    }

    private static double LogGamma(double value)
    {
        var coefficients = new[] { 676.5203681218851, -1259.1392167224028, 771.32342877765313, -176.61502916214059, 12.507343278686905, -.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7 };
        if (value < .5) return Math.Log(Math.PI) - Math.Log(Math.Sin(Math.PI * value)) - LogGamma(1 - value);
        var z = value - 1;
        var x = .99999999999980993;
        for (var index = 0; index < coefficients.Length; index++) x += coefficients[index] / (z + index + 1);
        var t = z + coefficients.Length - .5;
        return .5 * Math.Log(2 * Math.PI) + (z + .5) * Math.Log(t) - t + Math.Log(x);
    }

}

public sealed class VitalInferenceProvider : IStatisticsInferenceProvider
{
    public StatisticsProviderCapability Capability { get; } = new StatisticsProviderCapability(StatisticsProviderKind.Inference, "probability-vital-inference", true, []).Validate();
    public Task<CommandResult<StatisticalResult>> ExecuteAsync(StatisticalDataset dataset, StatisticalAnalysisRequest request, CancellationToken cancellationToken = default)
        => Task.FromResult(VitalStatisticsProvider.ExecuteInference(dataset, request, cancellationToken));
}

public sealed class VitalSimulationProvider : IStatisticsSimulationProvider
{
    public StatisticsProviderCapability Capability { get; } = new StatisticsProviderCapability(StatisticsProviderKind.Simulation, "probability-vital-simulation", true, []).Validate();
    public Task<CommandResult<StatisticalResult>> ExecuteAsync(StatisticalDataset dataset, StatisticalAnalysisRequest request, CancellationToken cancellationToken = default)
        => Task.FromResult(VitalStatisticsProvider.ExecuteSimulation(dataset, request, cancellationToken));
}

internal static class VitalStatisticsProvider
{
    private sealed record NumericSample(DatasetColumnIdentity Column, IReadOnlyList<DatasetRowIdentity> Rows, IReadOnlyList<double> Values);

    public static CommandResult<StatisticalResult> ExecuteInference(StatisticalDataset dataset, StatisticalAnalysisRequest request, CancellationToken cancellationToken)
    {
        try
        {
            request.Validate(dataset);
            cancellationToken.ThrowIfCancellationRequested();
            var method = Get(request, "statistics.method").ToLowerInvariant();
            var operation = Get(request, "statistics.operation");
            return operation.Equals("hypothesis-test", StringComparison.OrdinalIgnoreCase)
                ? method switch
                {
                    "one-sample-z" or "one-sample-z-test" => Test(dataset, request, "normal", true, cancellationToken),
                    "one-sample-t" or "one-sample-t-test" or "mean-t" => Test(dataset, request, "t", false, cancellationToken),
                    "welch-t" or "two-sample-t" => TwoSampleTest(dataset, request, false, cancellationToken),
                    "pooled-t" => TwoSampleTest(dataset, request, true, cancellationToken),
                    "paired-t" => PairedTest(dataset, request, cancellationToken),
                    "one-proportion-z" or "one-proportion" => OneProportionTest(dataset, request, cancellationToken),
                    "two-proportion-z" or "two-proportion" => TwoProportionTest(dataset, request, cancellationToken),
                    "chi-square-goodness-of-fit" or "chi-square-gof" => ChiSquareGoodnessTest(dataset, request, cancellationToken),
                    "chi-square-independence" => ChiSquareIndependenceTest(dataset, request, cancellationToken),
                    "pearson-correlation" or "correlation" => CorrelationTest(dataset, request, cancellationToken),
                    "permutation-test" => PermutationTest(dataset, request, cancellationToken),
                    _ => CommandResult<StatisticalResult>.Failure(CommandResultStatus.ValidationFailed, "statistics.method.unsupported", "The vital inference provider does not support the requested method.")
                }
                : method switch
                {
                    "one-sample-z" => Interval(dataset, request, "normal", true, cancellationToken),
                    "one-sample-t" or "mean-t" => Interval(dataset, request, "t", false, cancellationToken),
                    "two-sample-welch" or "two-sample-pooled" => TwoSampleInterval(dataset, request, cancellationToken),
                    "paired-t" => PairedInterval(dataset, request, cancellationToken),
                    "one-proportion-wilson" or "one-proportion" => OneProportionInterval(dataset, request, cancellationToken),
                    "two-proportion-wilson" or "two-proportion" => TwoProportionInterval(dataset, request, cancellationToken),
                    "bootstrap-percentile" or "bootstrap-basic" => BootstrapInterval(dataset, request, cancellationToken),
                    "variance-chi-square" or "variance" => VarianceInterval(dataset, request, cancellationToken),
                    _ => CommandResult<StatisticalResult>.Failure(CommandResultStatus.ValidationFailed, "statistics.method.unsupported", "The vital inference provider does not support the requested method.")
                };
        }
        catch (OperationCanceledException) { return CommandResult<StatisticalResult>.Failure(CommandResultStatus.Canceled, "statistics.canceled", "The statistical operation was canceled."); }
        catch (ArgumentException exception) { return CommandResult<StatisticalResult>.Failure(CommandResultStatus.ValidationFailed, "statistics.invalid-request", exception.Message); }
    }

    public static CommandResult<StatisticalResult> ExecuteSimulation(StatisticalDataset dataset, StatisticalAnalysisRequest request, CancellationToken cancellationToken)
    {
        try
        {
            request.Validate(dataset);
            cancellationToken.ThrowIfCancellationRequested();
            var method = Get(request, "statistics.method").ToLowerInvariant();
            var seed = ParseInt(request, "statistics.seed");
            var replicateCount = ParseInt(request, "statistics.replicate-count");
            var sample = ReadSample(dataset, request, request.SelectedColumns[0]);
            var random = new SeededRandomContext(seed);
            var values = new List<NumericValue>();
            var rows = new List<DatasetRowIdentity>();
            if (method is "sample-rows" or "sample")
            {
                var withReplacement = request.Options?.TryGetValue("statistics.with-replacement", out var replacement) == true && bool.Parse(replacement);
                if (!withReplacement && replicateCount > sample.Values.Count) throw new ArgumentException("A sample without replacement cannot exceed the valid source count.");
                var available = Enumerable.Range(0, sample.Values.Count).ToList();
                for (var index = 0; index < replicateCount; index++)
                {
                    cancellationToken.ThrowIfCancellationRequested();
                    var availableIndex = random.NextInt(available.Count);
                    var selected = available[availableIndex];
                    if (!withReplacement) available.RemoveAt(availableIndex);
                    rows.Add(sample.Rows[selected]);
                    values.Add(NumericValue.Approximate(sample.Values[selected]));
                }
            }
            else if (method is "bootstrap" or "bootstrap-mean" or "bootstrap-median")
            {
                var statistic = method.Equals("bootstrap-median", StringComparison.OrdinalIgnoreCase) ? "median" : "mean";
                values.AddRange(BootstrapStatistics(sample.Values, replicateCount, seed, statistic, cancellationToken).Select(NumericValue.Approximate));
            }            else if (method is "normal" or "normal-simulation" or "simulate-normal")
            {
                var mean = ParseOption(request, "statistics.mean");
                var standardDeviation = ParseOption(request, "statistics.standard-deviation");
                if (standardDeviation < 0 || !double.IsFinite(standardDeviation)) throw new ArgumentException("The simulation standard deviation must be finite and non-negative.");
                for (var replicate = 0; replicate < replicateCount; replicate++)
                {
                    cancellationToken.ThrowIfCancellationRequested();
                    var u1 = Math.Max(double.Epsilon, random.NextDouble());
                    var u2 = random.NextDouble();
                    var standardNormal = Math.Sqrt(-2 * Math.Log(u1)) * Math.Cos(2 * Math.PI * u2);
                    values.Add(NumericValue.Approximate(mean + standardDeviation * standardNormal));
                }
            }            else return CommandResult<StatisticalResult>.Failure(CommandResultStatus.ValidationFailed, "statistics.method.unsupported", "The vital simulation provider does not support the requested method.");
            var result = new StatisticalSimulationResult(Guid.NewGuid().ToString("N"), dataset.Id, dataset.Version, [sample.Column], rows, values, seed, replicateCount, SeededRandomContext.Algorithm, method, Exactness.Approximate, []);
            return CommandResult<StatisticalResult>.Success(result);
        }
        catch (OperationCanceledException) { return CommandResult<StatisticalResult>.Failure(CommandResultStatus.Canceled, "statistics.canceled", "The statistical operation was canceled."); }
        catch (ArgumentException exception) { return CommandResult<StatisticalResult>.Failure(CommandResultStatus.ValidationFailed, "statistics.invalid-request", exception.Message); }
    }

    private static CommandResult<StatisticalResult> Interval(StatisticalDataset dataset, StatisticalAnalysisRequest request, string distribution, bool knownSigma, CancellationToken cancellationToken)
    {
        var sample = ReadSample(dataset, request, request.SelectedColumns[0]);
        if (sample.Values.Count < 2) throw new ArgumentException("At least two valid observations are required.");
        var mean = Mean(sample.Values);
        var variance = SampleVariance(sample.Values, mean);
        var alpha = 1 - ParseDouble(request, "statistics.confidence-level");
        var sigma = knownSigma ? ParseOption(request, "statistics.known-sigma") : Math.Sqrt(variance);
        var df = sample.Values.Count - 1;
        var critical = new VitalDistributionProvider().Quantile(distribution, 1 - alpha / 2, knownSigma ? 1 : df);
        var margin = critical * sigma / Math.Sqrt(sample.Values.Count);
        var result = new StatisticalIntervalResult(Guid.NewGuid().ToString("N"), dataset.Id, dataset.Version, [sample.Column], NumericValue.Approximate(mean), NumericValue.Approximate(mean - margin), NumericValue.Approximate(mean + margin), NumericValue.Approximate(1 - alpha), knownSigma ? "one-sample-z" : "one-sample-t", new Dictionary<string, string> { ["degrees-of-freedom"] = df.ToString(CultureInfo.InvariantCulture), ["distribution"] = distribution, ["source-row-count"] = sample.Values.Count.ToString(CultureInfo.InvariantCulture) }, Exactness.Approximate, []);
        cancellationToken.ThrowIfCancellationRequested();
        return CommandResult<StatisticalResult>.Success(result);
    }

    private static CommandResult<StatisticalResult> TwoSampleInterval(StatisticalDataset dataset, StatisticalAnalysisRequest request, CancellationToken cancellationToken)
    {
        if (request.SelectedColumns.Count < 2) throw new ArgumentException("Two-sample intervals require two source columns.");
        var first = ReadSample(dataset, request, request.SelectedColumns[0]); var second = ReadSample(dataset, request, request.SelectedColumns[1]);
        if (first.Values.Count < 2 || second.Values.Count < 2) throw new ArgumentException("Each sample requires at least two valid observations.");
        var mean1 = Mean(first.Values); var mean2 = Mean(second.Values); var variance1 = SampleVariance(first.Values, mean1); var variance2 = SampleVariance(second.Values, mean2); var difference = mean1 - mean2;
        var pooled = Get(request, "statistics.method").Contains("pooled", StringComparison.OrdinalIgnoreCase); var df = pooled ? first.Values.Count + second.Values.Count - 2 : WelchDegreesOfFreedom(variance1, first.Values.Count, variance2, second.Values.Count); var standardError = pooled ? Math.Sqrt(((first.Values.Count - 1) * variance1 + (second.Values.Count - 1) * variance2) / df * (1d / first.Values.Count + 1d / second.Values.Count)) : Math.Sqrt(variance1 / first.Values.Count + variance2 / second.Values.Count);
        var alpha = 1 - ParseDouble(request, "statistics.confidence-level"); var critical = new VitalDistributionProvider().Quantile("t", 1 - alpha / 2, df); var result = new StatisticalIntervalResult(Guid.NewGuid().ToString("N"), dataset.Id, dataset.Version, [first.Column, second.Column], NumericValue.Approximate(difference), NumericValue.Approximate(difference - critical * standardError), NumericValue.Approximate(difference + critical * standardError), NumericValue.Approximate(1 - alpha), pooled ? "two-sample-pooled" : "two-sample-welch", new Dictionary<string, string> { ["degrees-of-freedom"] = df.ToString("G17", CultureInfo.InvariantCulture), ["group-order"] = first.Column.ToString() + ">" + second.Column.ToString() }, Exactness.Approximate, []);
        cancellationToken.ThrowIfCancellationRequested(); return CommandResult<StatisticalResult>.Success(result);
    }

    private static CommandResult<StatisticalResult> PairedInterval(StatisticalDataset dataset, StatisticalAnalysisRequest request, CancellationToken cancellationToken)
    {
        var paired = ReadPaired(dataset, request); if (paired.Values.Count < 2) throw new ArgumentException("At least two complete pairs are required."); var mean = Mean(paired.Values); var variance = SampleVariance(paired.Values, mean); var df = paired.Values.Count - 1; var alpha = 1 - ParseDouble(request, "statistics.confidence-level"); var critical = new VitalDistributionProvider().Quantile("t", 1 - alpha / 2, df); var margin = critical * Math.Sqrt(variance / paired.Values.Count); var result = new StatisticalIntervalResult(Guid.NewGuid().ToString("N"), dataset.Id, dataset.Version, request.SelectedColumns.Take(2).ToArray(), NumericValue.Approximate(mean), NumericValue.Approximate(mean - margin), NumericValue.Approximate(mean + margin), NumericValue.Approximate(1 - alpha), "paired-t", new Dictionary<string, string> { ["degrees-of-freedom"] = df.ToString(CultureInfo.InvariantCulture), ["paired-count"] = paired.Values.Count.ToString(CultureInfo.InvariantCulture) }, Exactness.Approximate, []); cancellationToken.ThrowIfCancellationRequested(); return CommandResult<StatisticalResult>.Success(result);
    }

    private static CommandResult<StatisticalResult> OneProportionInterval(StatisticalDataset dataset, StatisticalAnalysisRequest request, CancellationToken cancellationToken)
    {
        var successes = ParseNonNegative(request, "statistics.success-count"); var trials = ParsePositive(request, "statistics.trial-count"); if (successes > trials) throw new ArgumentException("Success count cannot exceed trial count."); var p = successes / trials; var z = new VitalDistributionProvider().Quantile("normal", 1 - (1 - ParseDouble(request, "statistics.confidence-level")) / 2); var denominator = 1 + z * z / trials; var center = (p + z * z / (2 * trials)) / denominator; var half = z * Math.Sqrt(p * (1 - p) / trials + z * z / (4 * trials * trials)) / denominator; var result = new StatisticalIntervalResult(Guid.NewGuid().ToString("N"), dataset.Id, dataset.Version, request.SelectedColumns, NumericValue.Approximate(p), NumericValue.Approximate(Math.Max(0, center - half)), NumericValue.Approximate(Math.Min(1, center + half)), NumericValue.Approximate(ParseDouble(request, "statistics.confidence-level")), "one-proportion-wilson", new Dictionary<string, string> { ["success-count"] = successes.ToString("G17", CultureInfo.InvariantCulture), ["trial-count"] = trials.ToString("G17", CultureInfo.InvariantCulture) }, Exactness.Approximate, []); cancellationToken.ThrowIfCancellationRequested(); return CommandResult<StatisticalResult>.Success(result);
    }

    private static CommandResult<StatisticalResult> TwoProportionInterval(StatisticalDataset dataset, StatisticalAnalysisRequest request, CancellationToken cancellationToken)
    {
        var successesA = ParseNonNegative(request, "statistics.success-count-a");
        var trialsA = ParsePositive(request, "statistics.trial-count-a");
        var successesB = ParseNonNegative(request, "statistics.success-count-b");
        var trialsB = ParsePositive(request, "statistics.trial-count-b");
        if (successesA > trialsA || successesB > trialsB) throw new ArgumentException("Success counts cannot exceed trial counts.");

        var pA = successesA / trialsA;
        var pB = successesB / trialsB;
        var confidence = ParseDouble(request, "statistics.confidence-level");
        var z = new VitalDistributionProvider().Quantile("normal", 1 - (1 - confidence) / 2);
        var intervalA = WilsonBounds(pA, trialsA, z);
        var intervalB = WilsonBounds(pB, trialsB, z);
        var difference = pA - pB;
        var lower = Math.Max(-1, difference - Math.Sqrt(Math.Pow(pA - intervalA.Lower, 2) + Math.Pow(intervalB.Upper - pB, 2)));
        var upper = Math.Min(1, difference + Math.Sqrt(Math.Pow(intervalA.Upper - pA, 2) + Math.Pow(pB - intervalB.Lower, 2)));
        var result = new StatisticalIntervalResult(Guid.NewGuid().ToString("N"), dataset.Id, dataset.Version, request.SelectedColumns, NumericValue.Approximate(difference), NumericValue.Approximate(lower), NumericValue.Approximate(upper), NumericValue.Approximate(confidence), "two-proportion-wilson", new Dictionary<string, string> { ["group-order"] = "A-B", ["method"] = "newcombe-wilson-score" }, Exactness.Approximate, []);
        cancellationToken.ThrowIfCancellationRequested();
        return CommandResult<StatisticalResult>.Success(result);
    }

    private static (double Lower, double Upper) WilsonBounds(double proportion, double trials, double z)
    {
        var zSquared = z * z;
        var denominator = 1 + zSquared / trials;
        var center = (proportion + zSquared / (2 * trials)) / denominator;
        var halfWidth = z * Math.Sqrt(proportion * (1 - proportion) / trials + zSquared / (4 * trials * trials)) / denominator;
        return (center - halfWidth, center + halfWidth);
    }
    private static CommandResult<StatisticalResult> BootstrapInterval(StatisticalDataset dataset, StatisticalAnalysisRequest request, CancellationToken cancellationToken)
    {
        var sample = ReadSample(dataset, request, request.SelectedColumns[0]);
        var replicateCount = ParseInt(request, "statistics.replicate-count");
        var seed = ParseInt(request, "statistics.seed");
        var statistic = request.Options?.TryGetValue("statistics.statistic", out var configured) == true ? configured : "mean";
        var values = BootstrapStatistics(sample.Values, replicateCount, seed, statistic, cancellationToken);
        var confidence = ParseDouble(request, "statistics.confidence-level");
        var alpha = 1 - confidence;
        var lower = EmpiricalQuantile(values, alpha / 2);
        var upper = EmpiricalQuantile(values, 1 - alpha / 2);
        var estimate = statistic.Equals("median", StringComparison.OrdinalIgnoreCase) ? EmpiricalQuantile(sample.Values, .5) : Mean(sample.Values);
        if (Get(request, "statistics.method").Equals("bootstrap-basic", StringComparison.OrdinalIgnoreCase)) (lower, upper) = (2 * estimate - upper, 2 * estimate - lower);
        var metadata = new Dictionary<string, string> { ["replicate-count"] = replicateCount.ToString(CultureInfo.InvariantCulture), ["seed"] = seed.ToString(CultureInfo.InvariantCulture), ["generator"] = SeededRandomContext.Algorithm, ["statistic"] = statistic };
        var result = new StatisticalIntervalResult(Guid.NewGuid().ToString("N"), dataset.Id, dataset.Version, [sample.Column], NumericValue.Approximate(estimate), NumericValue.Approximate(lower), NumericValue.Approximate(upper), NumericValue.Approximate(confidence), Get(request, "statistics.method"), metadata, Exactness.Approximate, []);
        return CommandResult<StatisticalResult>.Success(result);
    }
    private static CommandResult<StatisticalResult> VarianceInterval(StatisticalDataset dataset, StatisticalAnalysisRequest request, CancellationToken cancellationToken)
    {
        var sample = ReadSample(dataset, request, request.SelectedColumns[0]);
        if (sample.Values.Count < 2) throw new ArgumentException("At least two valid observations are required.");
        var mean = Mean(sample.Values);
        var variance = SampleVariance(sample.Values, mean);
        var df = sample.Values.Count - 1;
        var alpha = 1 - ParseDouble(request, "statistics.confidence-level");
        var provider = new VitalDistributionProvider();
        var lower = df * variance / provider.Quantile("chi-square", 1 - alpha / 2, df);
        var upper = df * variance / provider.Quantile("chi-square", alpha / 2, df);
        var result = new StatisticalIntervalResult(Guid.NewGuid().ToString("N"), dataset.Id, dataset.Version, [sample.Column], NumericValue.Approximate(variance), NumericValue.Approximate(lower), NumericValue.Approximate(upper), NumericValue.Approximate(1 - alpha), "variance-chi-square", new Dictionary<string, string> { ["degrees-of-freedom"] = df.ToString(CultureInfo.InvariantCulture) }, Exactness.Approximate, []);
        cancellationToken.ThrowIfCancellationRequested();
        return CommandResult<StatisticalResult>.Success(result);
    }

    private static CommandResult<StatisticalResult> Test(StatisticalDataset dataset, StatisticalAnalysisRequest request, string distribution, bool knownSigma, CancellationToken cancellationToken)
    {
        var sample = ReadSample(dataset, request, request.SelectedColumns[0]);
        if (sample.Values.Count < 2) throw new ArgumentException("At least two valid observations are required.");
        var mean = Mean(sample.Values);
        var nullMean = request.Options?.TryGetValue("statistics.null-mean", out var rawNull) == true && double.TryParse(rawNull, NumberStyles.Float, CultureInfo.InvariantCulture, out var parsedNull) ? parsedNull : 0;
        var sigma = knownSigma ? ParseOption(request, "statistics.known-sigma") : Math.Sqrt(SampleVariance(sample.Values, mean));
        var statistic = (mean - nullMean) / (sigma / Math.Sqrt(sample.Values.Count));
        var df = sample.Values.Count - 1;
        var alternative = ParseAlternative(request);
        var provider = new VitalDistributionProvider();
        var p = alternative switch { StatisticalAlternative.Less => provider.Cdf(distribution, statistic, knownSigma ? 1 : df), StatisticalAlternative.Greater => provider.Tail(distribution, statistic, knownSigma ? 1 : df), _ => 2 * Math.Min(provider.Cdf(distribution, statistic, knownSigma ? 1 : df), provider.Tail(distribution, statistic, knownSigma ? 1 : df)) };
        var result = new StatisticalTestResult(Guid.NewGuid().ToString("N"), dataset.Id, dataset.Version, [sample.Column], $"mean={nullMean.ToString("G17", CultureInfo.InvariantCulture)}", alternative.ToString(), NumericValue.Approximate(statistic), NumericValue.Approximate(Math.Clamp(p, 0, 1)), NumericValue.Approximate(df), new Dictionary<string, string> { ["distribution"] = distribution, ["source-row-count"] = sample.Values.Count.ToString(CultureInfo.InvariantCulture) }, Exactness.Approximate, []);
        cancellationToken.ThrowIfCancellationRequested();
        return CommandResult<StatisticalResult>.Success(result);
    }

    private static CommandResult<StatisticalResult> PairedTest(StatisticalDataset dataset, StatisticalAnalysisRequest request, CancellationToken cancellationToken)
    {
        var paired = ReadPaired(dataset, request); if (paired.Values.Count < 2) throw new ArgumentException("At least two complete pairs are required."); var mean = Mean(paired.Values); var statistic = mean / Math.Sqrt(SampleVariance(paired.Values, mean) / paired.Values.Count); var df = paired.Values.Count - 1; var provider = new VitalDistributionProvider(); var alternative = ParseAlternative(request); var p = alternative switch { StatisticalAlternative.Less => provider.Cdf("t", statistic, df), StatisticalAlternative.Greater => provider.Tail("t", statistic, df), _ => 2 * Math.Min(provider.Cdf("t", statistic, df), provider.Tail("t", statistic, df)) }; var result = new StatisticalTestResult(Guid.NewGuid().ToString("N"), dataset.Id, dataset.Version, request.SelectedColumns.Take(2).ToArray(), "paired-difference=0", alternative.ToString(), NumericValue.Approximate(statistic), NumericValue.Approximate(Math.Clamp(p, 0, 1)), NumericValue.Approximate(df), new Dictionary<string, string> { ["distribution"] = "t", ["paired-count"] = paired.Values.Count.ToString(CultureInfo.InvariantCulture) }, Exactness.Approximate, []); cancellationToken.ThrowIfCancellationRequested(); return CommandResult<StatisticalResult>.Success(result);
    }

    private static CommandResult<StatisticalResult> OneProportionTest(StatisticalDataset dataset, StatisticalAnalysisRequest request, CancellationToken cancellationToken)
    {
        var successes = ParseNonNegative(request, "statistics.success-count"); var trials = ParsePositive(request, "statistics.trial-count"); var nullP = ParseDouble(request, "statistics.null-proportion"); if (successes > trials || nullP <= 0 || nullP >= 1) throw new ArgumentException("Proportion-test inputs are invalid."); var statistic = (successes / trials - nullP) / Math.Sqrt(nullP * (1 - nullP) / trials); var provider = new VitalDistributionProvider(); var alternative = ParseAlternative(request); var p = alternative switch { StatisticalAlternative.Less => provider.Cdf("normal", statistic), StatisticalAlternative.Greater => provider.Tail("normal", statistic), _ => 2 * Math.Min(provider.Cdf("normal", statistic), provider.Tail("normal", statistic)) }; var result = new StatisticalTestResult(Guid.NewGuid().ToString("N"), dataset.Id, dataset.Version, request.SelectedColumns, $"p={nullP.ToString("G17", CultureInfo.InvariantCulture)}", alternative.ToString(), NumericValue.Approximate(statistic), NumericValue.Approximate(Math.Clamp(p, 0, 1)), null, new Dictionary<string, string> { ["distribution"] = "normal" }, Exactness.Approximate, []); cancellationToken.ThrowIfCancellationRequested(); return CommandResult<StatisticalResult>.Success(result);
    }

    private static CommandResult<StatisticalResult> TwoProportionTest(StatisticalDataset dataset, StatisticalAnalysisRequest request, CancellationToken cancellationToken)
    {
        var successesA = ParseNonNegative(request, "statistics.success-count-a"); var trialsA = ParsePositive(request, "statistics.trial-count-a"); var successesB = ParseNonNegative(request, "statistics.success-count-b"); var trialsB = ParsePositive(request, "statistics.trial-count-b"); if (successesA > trialsA || successesB > trialsB) throw new ArgumentException("Proportion-test inputs are invalid."); var pooled = (successesA + successesB) / (trialsA + trialsB); var statistic = (successesA / trialsA - successesB / trialsB) / Math.Sqrt(pooled * (1 - pooled) * (1 / trialsA + 1 / trialsB)); var provider = new VitalDistributionProvider(); var alternative = ParseAlternative(request); var p = alternative switch { StatisticalAlternative.Less => provider.Cdf("normal", statistic), StatisticalAlternative.Greater => provider.Tail("normal", statistic), _ => 2 * Math.Min(provider.Cdf("normal", statistic), provider.Tail("normal", statistic)) }; var result = new StatisticalTestResult(Guid.NewGuid().ToString("N"), dataset.Id, dataset.Version, request.SelectedColumns, "pA=pB", alternative.ToString(), NumericValue.Approximate(statistic), NumericValue.Approximate(Math.Clamp(p, 0, 1)), null, new Dictionary<string, string> { ["distribution"] = "normal" }, Exactness.Approximate, []); cancellationToken.ThrowIfCancellationRequested(); return CommandResult<StatisticalResult>.Success(result);
    }

    private static CommandResult<StatisticalResult> ChiSquareGoodnessTest(StatisticalDataset dataset, StatisticalAnalysisRequest request, CancellationToken cancellationToken)
    {
        var observed = ParseList(request, "statistics.observed-counts"); var expected = ParseList(request, "statistics.expected-counts"); if (observed.Count != expected.Count || observed.Count < 2 || expected.Any(value => value <= 0)) throw new ArgumentException("Observed and expected counts are invalid."); var statistic = observed.Zip(expected, (actual, target) => (actual - target) * (actual - target) / target).Sum(); var df = observed.Count - 1; var p = new VitalDistributionProvider().Tail("chi-square", statistic, df); var result = new StatisticalTestResult(Guid.NewGuid().ToString("N"), dataset.Id, dataset.Version, request.SelectedColumns, "observed=expected", StatisticalAlternative.Greater.ToString(), NumericValue.Approximate(statistic), NumericValue.Approximate(Math.Clamp(p, 0, 1)), NumericValue.Approximate(df), new Dictionary<string, string> { ["distribution"] = "chi-square" }, Exactness.Approximate, []); cancellationToken.ThrowIfCancellationRequested(); return CommandResult<StatisticalResult>.Success(result);
    }

    private static CommandResult<StatisticalResult> ChiSquareIndependenceTest(StatisticalDataset dataset, StatisticalAnalysisRequest request, CancellationToken cancellationToken)
    {
        if (request.SelectedColumns.Count < 2) throw new ArgumentException("An independence test requires two categorical columns."); var included = new DatasetFilterService().Apply(dataset, request.Filters ?? []).IncludedRows.ToHashSet(); var pairs = dataset.Rows.Where(row => included.Contains(row.Id)).Select(row => (A: row.Get(request.SelectedColumns[0]).Text, B: row.Get(request.SelectedColumns[1]).Text)).Where(pair => pair.A is not null && pair.B is not null).ToArray(); if (pairs.Length == 0) throw new ArgumentException("No complete categorical pairs are available."); var aValues = pairs.Select(pair => pair.A!).Distinct(StringComparer.Ordinal).ToArray(); var bValues = pairs.Select(pair => pair.B!).Distinct(StringComparer.Ordinal).ToArray(); var statistic = 0d; for (var a = 0; a < aValues.Length; a++) for (var b = 0; b < bValues.Length; b++) { var observed = pairs.Count(pair => pair.A == aValues[a] && pair.B == bValues[b]); var rowTotal = pairs.Count(pair => pair.A == aValues[a]); var columnTotal = pairs.Count(pair => pair.B == bValues[b]); var expected = (double)rowTotal * columnTotal / pairs.Length; if (expected > 0) statistic += (observed - expected) * (observed - expected) / expected; } var df = (aValues.Length - 1) * (bValues.Length - 1); var p = new VitalDistributionProvider().Tail("chi-square", statistic, df); var result = new StatisticalTestResult(Guid.NewGuid().ToString("N"), dataset.Id, dataset.Version, request.SelectedColumns.Take(2).ToArray(), "columns-independent", StatisticalAlternative.Greater.ToString(), NumericValue.Approximate(statistic), NumericValue.Approximate(Math.Clamp(p, 0, 1)), NumericValue.Approximate(df), new Dictionary<string, string> { ["distribution"] = "chi-square", ["row-count"] = pairs.Length.ToString(CultureInfo.InvariantCulture) }, Exactness.Approximate, []); cancellationToken.ThrowIfCancellationRequested(); return CommandResult<StatisticalResult>.Success(result);
    }

    private static bool IsConstantSeries(IReadOnlyList<double> values) => values.All(value => value == values[0]);

    private static CommandResult<StatisticalResult> CorrelationTest(StatisticalDataset dataset, StatisticalAnalysisRequest request, CancellationToken cancellationToken)
    {
        var paired = ReadPaired(dataset, request);
        if (paired.Values.Count < 3) throw new ArgumentException("Correlation requires at least three complete pairs.");

        var rowsById = dataset.Rows.ToDictionary(row => row.Id);
        var first = paired.Rows.Select(rowId => rowsById[rowId].Get(request.SelectedColumns[0]).Number!.ToDouble()).ToArray();
        var second = paired.Rows.Select(rowId => rowsById[rowId].Get(request.SelectedColumns[1]).Number!.ToDouble()).ToArray();
        if (IsConstantSeries(first) || IsConstantSeries(second)) throw new ArgumentException("Correlation is undefined because one of the selected variables is constant (zero variance).");
        var correlation = PearsonCorrelation(first, second);
        // |r| = 1 is an exact linear relation: the t statistic is infinite and the two-sided p-value is exactly zero.
        var statistic = Math.Abs(correlation) >= 1
            ? correlation > 0 ? double.PositiveInfinity : double.NegativeInfinity
            : correlation * Math.Sqrt((paired.Values.Count - 2) / (1 - correlation * correlation));
        var df = paired.Values.Count - 2;
        var provider = new VitalDistributionProvider();
        var p = 2 * Math.Min(provider.Cdf("t", statistic, df), provider.Tail("t", statistic, df));
        var result = new StatisticalTestResult(Guid.NewGuid().ToString("N"), dataset.Id, dataset.Version, request.SelectedColumns.Take(2).ToArray(), "correlation=0", StatisticalAlternative.TwoSided.ToString(), NumericValue.Approximate(statistic), NumericValue.Approximate(Math.Clamp(p, 0, 1)), NumericValue.Approximate(df), new Dictionary<string, string> { ["correlation"] = correlation.ToString("G17", CultureInfo.InvariantCulture), ["distribution"] = "t" }, Exactness.Approximate, []);
        cancellationToken.ThrowIfCancellationRequested();
        return CommandResult<StatisticalResult>.Success(result);
    }
    private static CommandResult<StatisticalResult> PermutationTest(StatisticalDataset dataset, StatisticalAnalysisRequest request, CancellationToken cancellationToken)
    {
        if (request.SelectedColumns.Count < 2) throw new ArgumentException("A permutation test requires two source columns.");
        var first = ReadSample(dataset, request, request.SelectedColumns[0]);
        var second = ReadSample(dataset, request, request.SelectedColumns[1]);
        var replicateCount = ParseInt(request, "statistics.replicate-count");
        var seed = ParseInt(request, "statistics.seed");
        var observed = Mean(first.Values) - Mean(second.Values);
        var combined = first.Values.Concat(second.Values).ToArray();
        var totalPermutations = PermutationCount(combined.Length, first.Values.Count);
        var exact = totalPermutations <= 100_000;
        var permutationCount = exact ? totalPermutations : replicateCount;
        var exceedances = 0;
        if (exact)
        {
            foreach (var selected in EnumerateCombinations(combined.Length, first.Values.Count))
            {
                cancellationToken.ThrowIfCancellationRequested();
                var selectedSet = selected.ToHashSet();
                var permutedFirst = Mean(selected.Select(index => combined[index]).ToArray());
                var permutedSecond = Mean(Enumerable.Range(0, combined.Length).Where(index => !selectedSet.Contains(index)).Select(index => combined[index]).ToArray());
                if (Math.Abs(permutedFirst - permutedSecond) >= Math.Abs(observed)) exceedances++;
            }
        }
        else
        {
            var random = new SeededRandomContext(seed);
            var labels = Enumerable.Range(0, combined.Length).ToArray();
            for (var replicate = 0; replicate < replicateCount; replicate++)
            {
                cancellationToken.ThrowIfCancellationRequested();
                for (var index = labels.Length - 1; index > 0; index--) { var swap = random.NextInt(index + 1); (labels[index], labels[swap]) = (labels[swap], labels[index]); }
                var permutedFirst = Mean(labels.Take(first.Values.Count).Select(index => combined[index]).ToArray());
                var permutedSecond = Mean(labels.Skip(first.Values.Count).Select(index => combined[index]).ToArray());
                if (Math.Abs(permutedFirst - permutedSecond) >= Math.Abs(observed)) exceedances++;
            }
        }
        var p = exact ? (double)exceedances / permutationCount : (exceedances + 1d) / (replicateCount + 1d);
        var metadata = new Dictionary<string, string> { ["method"] = "permutation", ["permutation-count"] = permutationCount.ToString(CultureInfo.InvariantCulture), ["tail-convention"] = "two-sided-absolute-statistic" };
        if (!exact) { metadata["replicate-count"] = replicateCount.ToString(CultureInfo.InvariantCulture); metadata["seed"] = seed.ToString(CultureInfo.InvariantCulture); metadata["generator"] = SeededRandomContext.Algorithm; }
        var result = new StatisticalTestResult(Guid.NewGuid().ToString("N"), dataset.Id, dataset.Version, [first.Column, second.Column], "mean1=mean2", StatisticalAlternative.TwoSided.ToString(), NumericValue.Approximate(observed), NumericValue.Approximate(p), null, metadata, exact ? Exactness.Exact : Exactness.Approximate, []);
        return CommandResult<StatisticalResult>.Success(result);
    }

    private static CommandResult<StatisticalResult> TwoSampleTest(StatisticalDataset dataset, StatisticalAnalysisRequest request, bool pooled, CancellationToken cancellationToken)
    {
        if (request.SelectedColumns.Count < 2) throw new ArgumentException("Two-sample tests require two source columns.");
        var first = ReadSample(dataset, request, request.SelectedColumns[0]);
        var second = ReadSample(dataset, request, request.SelectedColumns[1]);
        if (first.Values.Count < 2 || second.Values.Count < 2) throw new ArgumentException("Each sample requires at least two valid observations.");
        var mean1 = Mean(first.Values); var mean2 = Mean(second.Values); var variance1 = SampleVariance(first.Values, mean1); var variance2 = SampleVariance(second.Values, mean2);
        double standardError;
        double df;
        if (pooled)
        {
            df = first.Values.Count + second.Values.Count - 2d;
            var pooledVariance = variance1 * ((first.Values.Count - 1d) / df) + variance2 * ((second.Values.Count - 1d) / df);
            standardError = Math.Sqrt(pooledVariance * (1d / first.Values.Count + 1d / second.Values.Count));
        }
        else
        {
            standardError = Math.Sqrt(variance1 / first.Values.Count + variance2 / second.Values.Count);
            df = WelchDegreesOfFreedom(variance1, first.Values.Count, variance2, second.Values.Count);
        }
        var statistic = (mean1 - mean2) / standardError;
        var provider = new VitalDistributionProvider(); var alternative = ParseAlternative(request); var p = alternative switch { StatisticalAlternative.Less => provider.Cdf("t", statistic, df), StatisticalAlternative.Greater => provider.Tail("t", statistic, df), _ => 2 * Math.Min(provider.Cdf("t", statistic, df), provider.Tail("t", statistic, df)) };
        var result = new StatisticalTestResult(Guid.NewGuid().ToString("N"), dataset.Id, dataset.Version, [first.Column, second.Column], "mean1=mean2", alternative.ToString(), NumericValue.Approximate(statistic), NumericValue.Approximate(Math.Clamp(p, 0, 1)), NumericValue.Approximate(df), new Dictionary<string, string> { ["distribution"] = "t", ["method"] = pooled ? "pooled-t" : "welch-t" }, Exactness.Approximate, []);
        cancellationToken.ThrowIfCancellationRequested();
        return CommandResult<StatisticalResult>.Success(result);
    }

    private static NumericSample ReadPaired(StatisticalDataset dataset, StatisticalAnalysisRequest request)
    {
        if (request.SelectedColumns.Count < 2) throw new ArgumentException("Paired operations require two source columns."); var included = new DatasetFilterService().Apply(dataset, request.Filters ?? []).IncludedRows.ToHashSet(); var rows = new List<DatasetRowIdentity>(); var values = new List<double>(); foreach (var row in dataset.Rows.Where(row => included.Contains(row.Id))) { var first = row.Get(request.SelectedColumns[0]); var second = row.Get(request.SelectedColumns[1]); if (first.Kind == DatasetValueKind.Numeric && second.Kind == DatasetValueKind.Numeric && double.IsFinite(first.Number!.ToDouble()) && double.IsFinite(second.Number!.ToDouble())) { rows.Add(row.Id); values.Add(first.Number.ToDouble() - second.Number.ToDouble()); } } if (values.Count == 0) throw new ArgumentException("No complete numeric pairs are available."); return new(request.SelectedColumns[0], rows, values);
    }

    private static double WelchDegreesOfFreedom(double varianceA, int countA, double varianceB, int countB)
    {
        // The Welch-Satterthwaite ratio is unchanged by a common scale on both variance-over-count terms, so it is formed from scaled terms to avoid overflow and underflow.
        var termA = varianceA / countA; var termB = varianceB / countB; var scale = Math.Max(termA, termB);
        var scaledA = termA / scale; var scaledB = termB / scale;
        var numerator = Math.Pow(scaledA + scaledB, 2); var denominator = Math.Pow(scaledA, 2) / (countA - 1) + Math.Pow(scaledB, 2) / (countB - 1); return numerator / denominator;
    }
    private static NumericSample ReadSample(StatisticalDataset dataset, StatisticalAnalysisRequest request, DatasetColumnIdentity columnId)
    {
        var included = new DatasetFilterService().Apply(dataset, request.Filters ?? []).IncludedRows.ToHashSet();
        var rows = new List<DatasetRowIdentity>(); var values = new List<double>();
        foreach (var row in dataset.Rows.Where(row => included.Contains(row.Id))) if (row.Get(columnId).Kind == DatasetValueKind.Numeric && double.IsFinite(row.Get(columnId).Number!.ToDouble())) { rows.Add(row.Id); values.Add(row.Get(columnId).Number!.ToDouble()); }
        if (values.Count == 0) throw new ArgumentException("The selected source contains no finite numeric observations.");
        return new(columnId, rows, values);
    }

    private static double ParseNonNegative(StatisticalAnalysisRequest request, string key)
    {
        var value = ParseDouble(request, key); return value >= 0 ? value : throw new ArgumentException($"The provider request option '{key}' must be non-negative.");
    }

    private static double ParsePositive(StatisticalAnalysisRequest request, string key) => ParseOption(request, key);
    private static int PermutationCount(int total, int selected)
    {
        var count = 1d;
        for (var index = 1; index <= selected; index++) count = count * (total - selected + index) / index;
        return count > int.MaxValue ? int.MaxValue : (int)Math.Round(count);
    }

    private static IEnumerable<int[]> EnumerateCombinations(int total, int selected)
    {
        var current = new int[selected];
        IEnumerable<int[]> Visit(int offset, int depth)
        {
            if (depth == selected) { yield return current.ToArray(); yield break; }
            for (var index = offset; index <= total - (selected - depth); index++)
            {
                current[depth] = index;
                foreach (var combination in Visit(index + 1, depth + 1)) yield return combination;
            }
        }
        return Visit(0, 0);
    }
    private static IReadOnlyList<double> ParseList(StatisticalAnalysisRequest request, string key)
    {
        var text = Get(request, key); var values = text.Split(',', StringSplitOptions.TrimEntries | StringSplitOptions.RemoveEmptyEntries).Select(value => double.TryParse(value, NumberStyles.Float, CultureInfo.InvariantCulture, out var parsed) && double.IsFinite(parsed) ? parsed : double.NaN).ToArray(); if (values.Length == 0 || values.Any(value => !double.IsFinite(value))) throw new ArgumentException($"The provider request option '{key}' is invalid."); return values;
    }
    private static double Mean(IReadOnlyList<double> values)
    {
        var sum = 0d;
        foreach (var value in values) sum += value;
        if (double.IsFinite(sum)) return sum / values.Count;
        // The running sum overflowed although the mean of finite values is representable: average the values scaled by the largest magnitude.
        var scale = 0d;
        foreach (var value in values) scale = Math.Max(scale, Math.Abs(value));
        var scaledSum = 0d;
        foreach (var value in values) scaledSum += value / scale;
        return scaledSum / values.Count * scale;
    }

    private static double SampleVariance(IReadOnlyList<double> values, double mean)
    {
        if (values.Count < 2) return double.NaN;
        var sum = 0d;
        foreach (var value in values) { var deviation = value - mean; sum += deviation * deviation; }
        if (double.IsFinite(sum) && sum >= 1e-200) return sum / (values.Count - 1);
        var (deviations, factor) = ScaledDeviations(values, mean);
        var scale = 0d;
        foreach (var deviation in deviations) scale = Math.Max(scale, Math.Abs(deviation));
        if (scale == 0) return 0;
        var scaledSum = 0d;
        foreach (var deviation in deviations) { var ratio = deviation / scale; scaledSum += ratio * ratio; }
        var effectiveScale = scale * factor;
        return scaledSum / (values.Count - 1) * effectiveScale * effectiveScale;
    }

    // Deviations from the mean as (deviation / factor, factor); factor is 2 only when a plain deviation would overflow.
    private static (double[] Deviations, double Factor) ScaledDeviations(IReadOnlyList<double> values, double mean)
    {
        var deviations = new double[values.Count];
        for (var index = 0; index < deviations.Length; index++)
        {
            deviations[index] = values[index] - mean;
            if (double.IsFinite(deviations[index])) continue;
            for (var halved = 0; halved < deviations.Length; halved++) deviations[halved] = values[halved] * .5 - mean * .5;
            return (deviations, 2d);
        }
        return (deviations, 1d);
    }

    private static double PearsonCorrelation(IReadOnlyList<double> first, IReadOnlyList<double> second)
    {
        var meanFirst = Mean(first);
        var meanSecond = Mean(second);
        var numerator = 0d; var firstSquares = 0d; var secondSquares = 0d;
        for (var index = 0; index < first.Count; index++)
        {
            var x = first[index] - meanFirst; var y = second[index] - meanSecond;
            numerator += x * y; firstSquares += x * x; secondSquares += y * y;
        }
        var product = firstSquares * secondSquares;
        double correlation;
        if (double.IsFinite(numerator) && double.IsFinite(product) && product >= 1e-200)
        {
            correlation = numerator / Math.Sqrt(product);
        }
        else
        {
            // Rescale each variable by its largest deviation so that the sums stay finite and above underflow; r does not depend on scale.
            var (xs, _) = ScaledDeviations(first, meanFirst);
            var (ys, _) = ScaledDeviations(second, meanSecond);
            var xScale = 0d; var yScale = 0d;
            for (var index = 0; index < xs.Length; index++) { xScale = Math.Max(xScale, Math.Abs(xs[index])); yScale = Math.Max(yScale, Math.Abs(ys[index])); }
            if (xScale == 0 || yScale == 0) return double.NaN;
            numerator = 0; firstSquares = 0; secondSquares = 0;
            for (var index = 0; index < xs.Length; index++)
            {
                var x = xs[index] / xScale; var y = ys[index] / yScale;
                numerator += x * y; firstSquares += x * x; secondSquares += y * y;
            }
            correlation = numerator / Math.Sqrt(firstSquares * secondSquares);
        }
        return Math.Clamp(correlation, -1, 1);
    }

    private static IReadOnlyList<double> BootstrapStatistics(IReadOnlyList<double> values, int replicateCount, int seed, string statistic, CancellationToken cancellationToken)
    {
        if (values.Count == 0) throw new ArgumentException("Bootstrap requires at least one valid observation.");
        if (!statistic.Equals("mean", StringComparison.OrdinalIgnoreCase) && !statistic.Equals("median", StringComparison.OrdinalIgnoreCase)) throw new ArgumentException("The bootstrap statistic must be mean or median.");
        var random = new SeededRandomContext(seed); var results = new double[replicateCount];
        for (var replicate = 0; replicate < replicateCount; replicate++)
        {
            var sample = new double[values.Count];
            for (var index = 0; index < values.Count; index++) { cancellationToken.ThrowIfCancellationRequested(); sample[index] = values[random.NextInt(values.Count)]; }
            results[replicate] = statistic.Equals("median", StringComparison.OrdinalIgnoreCase) ? EmpiricalQuantile(sample, .5) : Mean(sample);
        }
        return results;
    }    private static double EmpiricalQuantile(IReadOnlyList<double> values, double probability)
    {
        var sorted = values.OrderBy(value => value).ToArray(); var position = probability * (sorted.Length - 1); var lower = (int)Math.Floor(position); var upper = (int)Math.Ceiling(position); if (lower == upper) return sorted[lower]; var fraction = position - lower; var span = sorted[upper] - sorted[lower]; return double.IsFinite(span) ? sorted[lower] + span * fraction : sorted[lower] * (1 - fraction) + sorted[upper] * fraction;
    }
    private static string Get(StatisticalAnalysisRequest request, string key) => request.Options?.TryGetValue(key, out var value) == true && !string.IsNullOrWhiteSpace(value) ? value : throw new ArgumentException($"The provider request option '{key}' is required.");
    private static double ParseDouble(StatisticalAnalysisRequest request, string key) => double.TryParse(Get(request, key), NumberStyles.Float, CultureInfo.InvariantCulture, out var value) && double.IsFinite(value) ? value : throw new ArgumentException($"The provider request option '{key}' is invalid.");
    private static double ParseOption(StatisticalAnalysisRequest request, string key) { var value = ParseDouble(request, key); return value > 0 ? value : throw new ArgumentException($"The provider request option '{key}' must be positive."); }
    private static int ParseInt(StatisticalAnalysisRequest request, string key) => int.TryParse(Get(request, key), NumberStyles.Integer, CultureInfo.InvariantCulture, out var value) && value > 0 ? value : throw new ArgumentException($"The provider request option '{key}' is invalid.");
    private static StatisticalAlternative ParseAlternative(StatisticalAnalysisRequest request) => Enum.TryParse<StatisticalAlternative>(request.Options?.GetValueOrDefault("statistics.alternative"), out var value) ? value : StatisticalAlternative.TwoSided;
}

