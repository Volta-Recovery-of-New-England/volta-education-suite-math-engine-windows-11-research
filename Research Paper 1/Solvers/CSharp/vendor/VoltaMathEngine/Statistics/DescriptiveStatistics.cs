using System.Collections.ObjectModel;
using System.Numerics;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Statistics;

public enum QuantileMethod { Linear, Lower, Higher, Midpoint, NearestRank }
public sealed record DescriptiveStatisticsOptions(QuantileMethod QuantileMethod = QuantileMethod.Linear, bool IgnoreMissing = true, string VarianceConvention = "sample-and-population", string SkewnessConvention = "adjusted-fisher", string KurtosisConvention = "excess-moment")
{
    public DescriptiveStatisticsOptions Validate() => string.IsNullOrWhiteSpace(VarianceConvention) || string.IsNullOrWhiteSpace(SkewnessConvention) || string.IsNullOrWhiteSpace(KurtosisConvention) || !SkewnessConvention.Equals("adjusted-fisher", StringComparison.OrdinalIgnoreCase) && !SkewnessConvention.Equals("moment", StringComparison.OrdinalIgnoreCase) || !KurtosisConvention.Equals("excess-moment", StringComparison.OrdinalIgnoreCase) && !KurtosisConvention.Equals("moment", StringComparison.OrdinalIgnoreCase) ? throw new ArgumentException("Descriptive estimator conventions are unsupported or missing.") : this;
}
public sealed record ColumnDescriptiveSummary(
    DatasetColumnIdentity ColumnId,
    long TotalCount,
    long ValidCount,
    long MissingCount,
    long UniqueCount,
    NumericValue? Mean,
    NumericValue? Median,
    NumericValue? Minimum,
    NumericValue? Maximum,
    NumericValue? Range,
    NumericValue? Variance,
    NumericValue? PopulationVariance,
    NumericValue? StandardDeviation,
    IReadOnlyList<NumericValue> Modes,
    NumericValue? GeometricMean,
    NumericValue? HarmonicMean,
    NumericValue? InterquartileRange,
    NumericValue? MedianAbsoluteDeviation,
    NumericValue? Skewness,
    NumericValue? Kurtosis,
    IReadOnlyList<StatisticalDiagnostic> Diagnostics);
public sealed record FrequencySummary(string Value, long Count, IReadOnlyList<DatasetRowIdentity> SourceRows);

public sealed class DescriptiveStatisticsService
{
    public IReadOnlyList<FrequencySummary> FrequencyTable(StatisticalDataset dataset, StatisticalAnalysisRequest request, DatasetColumnIdentity columnId)
    {
        request.Validate(dataset); dataset.Column(columnId);
        var included = new DatasetFilterService().Apply(dataset, request.Filters ?? []).IncludedRows.ToHashSet();
        return dataset.Rows.Where(row => included.Contains(row.Id)).GroupBy(row => ValueKey(row.Get(columnId), QuantileMethod.Linear), StringComparer.Ordinal).Select(group => new FrequencySummary(group.Key, request.FrequencyColumn is { } frequency ? FrequencyTotal(group, frequency) : group.LongCount(), group.Select(row => row.Id).ToArray())).OrderBy(item => item.Value, StringComparer.Ordinal).ToArray();
    }

    public TableSummaryResult SummarizeGrouped(StatisticalDataset dataset, StatisticalAnalysisRequest request, IReadOnlyList<DatasetColumnIdentity> groupingColumns, DescriptiveStatisticsOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(groupingColumns); if (groupingColumns.Count == 0 || groupingColumns.Any(column => dataset.Columns.All(candidate => candidate.Id != column))) throw new ArgumentException("Grouping columns are invalid."); request.Validate(dataset); options = (options ?? new()).Validate();
        var included = new DatasetFilterService().Apply(dataset, request.Filters ?? []).IncludedRows.ToHashSet(); var rows = dataset.Rows.Where(row => included.Contains(row.Id)).GroupBy(row => GroupIdentity(groupingColumns.Select(column => ValueKey(row.Get(column), options.QuantileMethod))), StringComparer.Ordinal).Select(group =>
        {
            var groupLabel = string.Join("|", groupingColumns.Select(column => ValueKey(group.First().Get(column), options.QuantileMethod))); var table = new Dictionary<string, DatasetValue> { ["group"] = DatasetValue.TextValue(groupLabel) }; foreach (var column in request.SelectedColumns) { var summary = SummarizeColumn(dataset, column, group, options, request.WeightColumn, request.FrequencyColumn); table[$"{column}.count"] = DatasetValue.Numeric(NumericValue.Integer(summary.ValidCount)); table[$"{column}.mean"] = summary.Mean is null ? DatasetValue.Missing : DatasetValue.Numeric(summary.Mean); } return new TableSummaryRow(groupLabel, table, group.Select(row => row.Id).ToArray());
        }).ToArray();
        return new("grouped-summary", dataset.Id, dataset.Version, request.SelectedColumns.Concat(groupingColumns).Distinct().ToArray(), rows, Exactness.Approximate, []);
    }

    public IReadOnlyList<ColumnDescriptiveSummary> Summarize(StatisticalDataset dataset, StatisticalAnalysisRequest request, DescriptiveStatisticsOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(dataset);
        request.Validate(dataset);
        options = (options ?? new()).Validate();
        var rows = new DatasetFilterService().Apply(dataset, request.Filters ?? []).IncludedRows.ToHashSet();
        return request.SelectedColumns.Select(columnId => SummarizeColumn(dataset, columnId, dataset.Rows.Where(row => rows.Contains(row.Id)), options, request.WeightColumn, request.FrequencyColumn)).ToArray();
    }

    public ScalarSummaryResult ToResult(StatisticalDataset dataset, StatisticalAnalysisRequest request, DescriptiveStatisticsOptions? options = null)
    {
        options = (options ?? new()).Validate(); var summaries = Summarize(dataset, request, options);
        var values = new Dictionary<string, NumericValue?>(StringComparer.Ordinal);
        foreach (var summary in summaries)
        {
            var prefix = summary.ColumnId.ToString();
            values[$"{prefix}.total"] = NumericValue.Integer(summary.TotalCount);
            values[$"{prefix}.valid"] = NumericValue.Integer(summary.ValidCount);
            values[$"{prefix}.missing"] = NumericValue.Integer(summary.MissingCount);
            values[$"{prefix}.unique"] = NumericValue.Integer(summary.UniqueCount);
            values[$"{prefix}.mean"] = summary.Mean;
            values[$"{prefix}.median"] = summary.Median;
            values[$"{prefix}.minimum"] = summary.Minimum;
            values[$"{prefix}.maximum"] = summary.Maximum;
            values[$"{prefix}.range"] = summary.Range;
            values[$"{prefix}.variance"] = summary.Variance;
            values[$"{prefix}.population-variance"] = summary.PopulationVariance;
            values[$"{prefix}.standard-deviation"] = summary.StandardDeviation;
            values[$"{prefix}.geometric-mean"] = summary.GeometricMean;
            values[$"{prefix}.harmonic-mean"] = summary.HarmonicMean;
            values[$"{prefix}.iqr"] = summary.InterquartileRange;
            values[$"{prefix}.mad"] = summary.MedianAbsoluteDeviation;
            values[$"{prefix}.skewness"] = summary.Skewness;
            values[$"{prefix}.kurtosis"] = summary.Kurtosis;
        }
        var metadata = new Dictionary<string, string>(StringComparer.Ordinal) { ["quantile-method"] = options.QuantileMethod.ToString(), ["variance-convention"] = options.VarianceConvention, ["skewness-convention"] = options.SkewnessConvention, ["kurtosis-convention"] = options.KurtosisConvention };
        return new("summary", dataset.Id, dataset.Version, request.SelectedColumns, values, summaries.Any(summary => summary.Mean?.Exactness == Exactness.Approximate) ? Exactness.Approximate : Exactness.Exact, summaries.SelectMany(summary => summary.Diagnostics).ToArray(), metadata);
    }

    private static ColumnDescriptiveSummary SummarizeColumn(StatisticalDataset dataset, DatasetColumnIdentity columnId, IEnumerable<DatasetRow> rows, DescriptiveStatisticsOptions options, DatasetColumnIdentity? weightColumn = null, DatasetColumnIdentity? frequencyColumn = null)
    {
        var column = dataset.Column(columnId);
        var all = rows.Select(row => row.Get(columnId)).ToArray();
        var missing = all.LongCount(value => value.IsMissing);
        var values = all.Where(value => !value.IsMissing).ToArray();
        var unique = values.Select(value => ValueKey(value, options.QuantileMethod)).Distinct(StringComparer.Ordinal).LongCount();
        if (column.Type != DatasetColumnType.Numeric) return new ColumnDescriptiveSummary(columnId, all.Length, values.Length, missing, unique, null, null, null, null, null, null, null, null, [], null, null, null, null, null, null, []);
        var numbers = values.Where(value => value.Kind == DatasetValueKind.Numeric).Select(value => value.Number!).ToArray();
        var diagnostics = new List<StatisticalDiagnostic>();
        if (missing > 0 && !options.IgnoreMissing) diagnostics.Add(new("statistics.missing-values", "The selected missing-value policy does not permit missing observations.", Application.ErrorSeverity.Error));
        if (values.Any(value => value.Kind != DatasetValueKind.Numeric)) diagnostics.Add(new("statistics.non-numeric", "Some values were excluded because they are incompatible with a numeric column."));
        if (numbers.Length == 0) return new ColumnDescriptiveSummary(columnId, all.Length, 0, missing, unique, null, null, null, null, null, null, null, null, [], null, null, null, null, null, null, diagnostics);
        var sorted = numbers.OrderBy(number => number).ToArray();
        var exact = numbers.All(number => number.Exactness == Exactness.Exact);
        var sourceRows = rows.ToArray();
        var numericRows = sourceRows.Where(row => row.Get(columnId).Kind == DatasetValueKind.Numeric).ToArray();
        var reliabilities = numericRows.Select(row => weightColumn is { } weight ? row.Get(weight).Number?.ToDouble() ?? 0 : 1).ToArray();
        var frequencies = numericRows.Select(row => frequencyColumn is { } frequency ? row.Get(frequency).Number?.ToDouble() ?? 0 : 1).ToArray();
        var weights = reliabilities.Zip(frequencies, static (reliability, frequency) => ObservationMass(reliability, frequency)).ToArray();
        var analyticWeights = frequencyColumn is null;
        var zeroWeightMass = (weightColumn is not null || frequencyColumn is not null) && weights.Length == numbers.Length && weights.All(weight => weight == 0);
        var weighted = weights.Length == numbers.Length && weights.Any(weight => weight != 1) && weights.Sum() > 0;
        NumericValue? mean = zeroWeightMass ? null : weighted ? NumericValue.Approximate(numbers.Zip(weights, (number, weight) => number.ToDouble() * weight).Sum() / weights.Sum()) : exact ? ExactMean(numbers) : NumericValue.Approximate(numbers.Average(number => number.ToDouble()));
        var median = weighted ? WeightedQuantile(numbers, weights, .5, options.QuantileMethod, exact, analyticWeights) : Quantile(sorted, .5, options.QuantileMethod, exact);
        var minimum = sorted[0]; var maximum = sorted[^1];
        var doubles = numbers.Select(number => number.ToDouble()).ToArray(); var sampleWeighted = weighted ? WeightedSampleVariance(doubles, weights, reliabilities, mean!.ToDouble()) : null; var variance = zeroWeightMass ? null : weighted ? (sampleWeighted is { } unbiased ? NumericValue.Approximate(unbiased) : null) : numbers.Length > 1 ? NumericValue.Approximate(SampleVariance(doubles)) : null; var q1 = weighted ? WeightedQuantile(numbers, weights, .25, options.QuantileMethod, exact, analyticWeights) : Quantile(sorted, .25, options.QuantileMethod, exact); var q3 = weighted ? WeightedQuantile(numbers, weights, .75, options.QuantileMethod, exact, analyticWeights) : Quantile(sorted, .75, options.QuantileMethod, exact);
        var deviations = doubles.Select(value => Math.Abs(value - median.ToDouble())).ToArray();
        var medianAbsoluteDeviation = weighted
            ? WeightedQuantile(deviations.Select(NumericValue.Approximate).ToArray(), weights, .5, options.QuantileMethod, exact: false, analyticWeights).ToDouble()
            : Quantile(deviations.OrderBy(value => value).Select(NumericValue.Approximate).ToArray(), .5, options.QuantileMethod, exact: false).ToDouble();
        NumericValue[] modes;
        if (weighted)
        {
            var modeGroups = numbers.Zip(weights, (value, weight) => (value, weight))
                .GroupBy(item => item.value, NumericValueIdentityComparer.Instance)
                .Select(group => (Value: group.Key, Mass: group.Sum(item => item.weight)))
                .OrderByDescending(group => group.Mass)
                .ToArray();
            var modalGroups = modeGroups.TakeWhile(group => group.Mass == modeGroups[0].Mass).ToArray();
            modes = zeroWeightMass || modeGroups.Length > 1 && modalGroups.Length == modeGroups.Length
                ? []
                : modalGroups.Select(group => group.Value).ToArray();
        }
        else
        {
            var modeGroups = numbers.GroupBy(value => value, NumericValueIdentityComparer.Instance).OrderByDescending(group => group.Count()).ToArray();
            modes = modeGroups.Length == 0 || modeGroups[0].Count() == 1
                ? []
                : modeGroups.TakeWhile(group => group.Count() == modeGroups[0].Count()).Select(group => group.Key).ToArray();
        }
        var support = Enumerable.Range(0, numbers.Length).Where(index => weights[index] > 0).ToArray();
        var supportValues = support.Select(index => doubles[index]).ToArray();
        var supportMasses = support.Select(index => weights[index]).ToArray();
        var geometric = !zeroWeightMass && supportValues.All(value => value > 0) ? NumericValue.Approximate(weighted ? Math.Exp(supportValues.Zip(supportMasses, (value, weight) => weight * Math.Log(value)).Sum() / supportMasses.Sum()) : Math.Exp(supportValues.Select(value => Math.Log(value)).Average())) : null;
        var harmonic = !zeroWeightMass && supportValues.All(value => value > 0) ? NumericValue.Approximate(weighted ? supportMasses.Sum() / supportValues.Zip(supportMasses, (value, weight) => weight / value).Sum() : supportValues.Length / supportValues.Sum(value => 1 / value)) : null;
        var momentSkewness = options.SkewnessConvention.Equals("moment", StringComparison.OrdinalIgnoreCase);
        var totalMass = weights.Sum();
        var sampleDenominator = weighted ? WeightedSampleDenominator(weights, reliabilities) : numbers.Length - 1d;
        NumericValue? skewness = null; NumericValue? kurtosis = null;
        if (!zeroWeightMass && supportValues.Length > 0 && supportValues.Any(value => value != supportValues[0]))
        {
            var center = mean!.ToDouble();
            var scale = supportValues.Max(value => Math.Abs(value - center));
            if (scale > 0 && double.IsFinite(scale))
            {
                var (m2, m3, m4) = ScaledCentralMoments(supportValues, supportMasses, center, scale);
                if (m2 > 0)
                {
                    if (momentSkewness) skewness = NumericValue.Approximate(m3 / Math.Pow(m2, 1.5));
                    else if (totalMass > 2 && sampleDenominator > 0)
                        skewness = NumericValue.Approximate(m3 * totalMass / Math.Pow(m2 * totalMass / sampleDenominator, 1.5) * totalMass / ((totalMass - 1) * (totalMass - 2)));
                    var ratio = m4 / (m2 * m2);
                    kurtosis = NumericValue.Approximate(options.KurtosisConvention.Equals("moment", StringComparison.OrdinalIgnoreCase) ? ratio : ratio - 3);
                }
            }
        }
        NumericValue? populationVariance = zeroWeightMass ? null : NumericValue.Approximate(weighted ? WeightedVariance(doubles, weights, mean!.ToDouble()) : PopulationVariance(doubles));
        return new(columnId, all.Length, numbers.Length, missing + values.LongCount(value => value.Kind != DatasetValueKind.Numeric), unique, mean, median, minimum, maximum, RangeOf(minimum, maximum), variance, populationVariance, variance is null ? null : NumericValue.Approximate(Math.Sqrt(variance.ToDouble())), modes, geometric, harmonic, NumericValue.Approximate(q3.ToDouble() - q1.ToDouble()), deviations.Length == 0 ? null : NumericValue.Approximate(medianAbsoluteDeviation), skewness, kurtosis, diagnostics);
    }

    /// <summary>
    /// The weighted quantile on the replicated sample. Frequencies define the replicated dataset directly, so their total is the sample
    /// size. Analytic weights carry no sample size of their own, so they are rescaled to total the number of weighted observations,
    /// which makes the result invariant under multiplying every weight by the same positive constant. The linear method interpolates
    /// between the order statistics at ranks floor and ceiling of (total - 1) p, exactly as on an unweighted sample.
    /// </summary>
    private static NumericValue WeightedQuantile(IReadOnlyList<NumericValue> values, IReadOnlyList<double> weights, double probability, QuantileMethod method, bool exact, bool analyticWeights)
    {
        var ordered = values.Zip(weights, (value, weight) => (Value: value, Weight: weight))
            .Where(item => item.Weight > 0)
            .OrderBy(item => item.Value)
            .ToArray();
        if (ordered.Length == 0) return Quantile(values.OrderBy(value => value).ToArray(), probability, method, exact);

        var total = ordered.Sum(item => item.Weight);
        if (analyticWeights)
        {
            var scale = ordered.Length / total;
            ordered = ordered.Select(item => (item.Value, Weight: item.Weight * scale)).ToArray();
            total = ordered.Length;
        }

        var position = Math.Max(0, (total - 1) * probability);
        double lowerRank;
        double upperRank;
        if (method == QuantileMethod.NearestRank)
            lowerRank = upperRank = Math.Max(0, Math.Ceiling(total * probability) - 1);
        else if (method == QuantileMethod.Lower)
            lowerRank = upperRank = Math.Floor(position);
        else if (method == QuantileMethod.Higher)
            lowerRank = upperRank = Math.Ceiling(position);
        else
        {
            lowerRank = Math.Floor(position);
            upperRank = Math.Ceiling(position);
        }

        var tolerance = total * 1e-12;
        var lower = ValueAtRank(ordered, lowerRank, tolerance);
        var upper = ValueAtRank(ordered, upperRank, tolerance);
        if (lowerRank == upperRank) return lower;
        var fraction = position - lowerRank;
        if (exact && probability == .5 && fraction == .5 && lower.Exactness == Exactness.Exact && upper.Exactness == Exactness.Exact)
            return NumericValue.Rational((ToRational(lower) + ToRational(upper)) / new Rational(2, 1));
        return NumericValue.Approximate(method == QuantileMethod.Midpoint ? Midpoint(lower.ToDouble(), upper.ToDouble()) : Interpolate(lower.ToDouble(), upper.ToDouble(), fraction));
    }

    private static NumericValue ValueAtRank(IReadOnlyList<(NumericValue Value, double Weight)> ordered, double rank, double tolerance)
    {
        var cumulative = 0d;
        foreach (var item in ordered)
        {
            cumulative += item.Weight;
            if (rank + tolerance < cumulative) return item.Value;
        }
        return ordered[^1].Value;
    }

    /// <summary>Linear interpolation that stays finite when the endpoints are finite but their difference is not.</summary>
    private static double Interpolate(double left, double right, double fraction)
    {
        var delta = right - left;
        return double.IsFinite(delta) ? left + delta * fraction : left * (1 - fraction) + right * fraction;
    }

    private static double Midpoint(double left, double right)
    {
        var sum = left + right;
        return double.IsFinite(sum) ? sum / 2 : left / 2 + right / 2;
    }

    private static double ObservationMass(double reliability, double frequency)
    {
        var mass = reliability * frequency;
        if (!double.IsFinite(mass) || mass < 0) throw new ArgumentException("Observation weights must be finite and non-negative.");
        return mass;
    }

    private static long FrequencyTotal(IEnumerable<DatasetRow> rows, DatasetColumnIdentity frequencyColumn)
    {
        var total = BigInteger.Zero;
        foreach (var row in rows)
        {
            var value = row.Get(frequencyColumn);
            if (value.Kind != DatasetValueKind.Numeric) continue;
            var number = value.Number!;
            if (number.Kind == NumericKind.Integer) { total += number.IntegerValue; continue; }
            var count = number.ToDouble();
            if (!double.IsFinite(count) || count != Math.Truncate(count)) throw new ArgumentException("The frequency column must contain whole-number counts.");
            total += new BigInteger(count);
        }
        return checked((long)total);
    }

    private static string GroupIdentity(IEnumerable<string> keys) => string.Concat(keys.Select(key => $"{key.Length}:{key}"));

    private static NumericValue RangeOf(NumericValue minimum, NumericValue maximum)
        => IsExactReal(minimum) && IsExactReal(maximum)
            ? NumericValue.Rational(ToRational(maximum) - ToRational(minimum))
            : NumericValue.Approximate(maximum.ToDouble() - minimum.ToDouble());

    private static bool IsExactReal(NumericValue value) => value.Exactness == Exactness.Exact && value.Kind is NumericKind.Integer or NumericKind.Rational;

    /// <summary>
    /// The mass-weighted central moments m2, m3 and m4 of the standardised deviations z = (x - mean) / scale. Dividing by the largest
    /// deviation first keeps every power finite; the dimensionless ratios built from them do not depend on the scale.
    /// </summary>
    private static (double M2, double M3, double M4) ScaledCentralMoments(IReadOnlyList<double> values, IReadOnlyList<double> masses, double mean, double scale)
    {
        double m2 = 0, m3 = 0, m4 = 0, total = 0;
        for (var index = 0; index < values.Count; index++)
        {
            var z = (values[index] - mean) / scale; var mass = masses[index]; var z2 = z * z;
            m2 += mass * z2; m3 += mass * z2 * z; m4 += mass * z2 * z2; total += mass;
        }
        return (m2 / total, m3 / total, m4 / total);
    }

    private sealed class NumericValueIdentityComparer : IEqualityComparer<NumericValue>
    {
        public static NumericValueIdentityComparer Instance { get; } = new();

        public bool Equals(NumericValue? x, NumericValue? y)
        {
            if (x is null || y is null) return x is null && y is null;
            return IsExactReal(x) && IsExactReal(y) ? x.CompareTo(y) == 0 : x.ToDouble().Equals(y.ToDouble());
        }

        public int GetHashCode(NumericValue obj) => obj.ToDouble().GetHashCode();
    }

    private static Rational ToRational(NumericValue value) => value.Kind == NumericKind.Integer ? new Rational(value.IntegerValue, 1) : value.RationalValue;

    private static NumericValue ExactMean(IReadOnlyList<NumericValue> numbers)
    {
        var sum = Rational.Zero;
        foreach (var number in numbers) sum += number.Kind == NumericKind.Integer ? new Rational(number.IntegerValue, 1) : number.RationalValue;
        return NumericValue.Rational(sum / new Rational(numbers.Count, 1));
    }

    private static NumericValue Quantile(IReadOnlyList<NumericValue> sorted, double probability, QuantileMethod method, bool exact)
    {
        if (method == QuantileMethod.NearestRank) return sorted[Math.Clamp((int)Math.Ceiling(probability * sorted.Count) - 1, 0, sorted.Count - 1)];
        var position = (sorted.Count - 1) * probability;
        var lower = (int)Math.Floor(position); var upper = (int)Math.Ceiling(position);
        if (lower == upper || method == QuantileMethod.Lower) return sorted[lower];
        if (method == QuantileMethod.Higher) return sorted[upper];
        if (method == QuantileMethod.NearestRank) return sorted[(int)Math.Round(position)];
        if (exact && probability == 0.5 && sorted[lower].Exactness == Exactness.Exact && sorted[upper].Exactness == Exactness.Exact)
        {
            var leftExact = sorted[lower].Kind == NumericKind.Integer ? new Rational(sorted[lower].IntegerValue, 1) : sorted[lower].RationalValue;
            var rightExact = sorted[upper].Kind == NumericKind.Integer ? new Rational(sorted[upper].IntegerValue, 1) : sorted[upper].RationalValue;
            return NumericValue.Rational((leftExact + rightExact) / new Rational(2, 1));
        }
        var left = sorted[lower].ToDouble(); var right = sorted[upper].ToDouble();
        return NumericValue.Approximate(method == QuantileMethod.Midpoint ? Midpoint(left, right) : Interpolate(left, right, position - lower));
    }

    private static double SampleVariance(IReadOnlyList<double> values)
    {
        var mean = 0d; var sum = 0d; var count = 0;
        foreach (var value in values) { count++; var delta = value - mean; mean += delta / count; sum += delta * (value - mean); }
        return sum / (count - 1);
    }

    /// <summary>
    /// The unbiased weighted sample variance for observations that carry both a reliability weight w and a frequency f, each counted
    /// with mass c = w f: the sum of c (x - mean)^2 divided by V1 - V2 / V1, where V1 is the total mass and V2 the sum of f w^2.
    /// With frequencies alone the denominator is the replicated sample size minus one; with reliability weights alone it is the
    /// standard reliability correction. Null when the denominator is not positive, since no sample variance is defined then.
    /// </summary>
    private static double? WeightedSampleVariance(IReadOnlyList<double> values, IReadOnlyList<double> masses, IReadOnlyList<double> reliabilities, double mean)
    {
        var denominator = WeightedSampleDenominator(masses, reliabilities);
        if (denominator <= 0) return null;
        return values.Zip(masses, (value, mass) => mass * Math.Pow(value - mean, 2)).Sum() / denominator;
    }

    /// <summary>The weighted sample variance denominator V1 - V2 / V1, or zero when the total mass is not positive.</summary>
    private static double WeightedSampleDenominator(IReadOnlyList<double> masses, IReadOnlyList<double> reliabilities)
    {
        var v1 = masses.Sum();
        if (v1 <= 0) return 0;
        var v2 = masses.Zip(reliabilities, static (mass, reliability) => mass * Math.Abs(reliability)).Sum();
        return v1 - v2 / v1;
    }

    private static double WeightedVariance(IReadOnlyList<double> values, IReadOnlyList<double> weights, double mean)
    {
        var total = weights.Sum(); return total <= 0 ? double.NaN : values.Zip(weights, (value, weight) => weight * Math.Pow(value - mean, 2)).Sum() / total;
    }

    private static double PopulationVariance(IReadOnlyList<double> values)
    {
        if (values.Count == 0) return double.NaN;
        var mean = 0d; var sum = 0d; var count = 0; foreach (var value in values) { count++; var delta = value - mean; mean += delta / count; sum += delta * (value - mean); } return sum / count;
    }

    private static double Quantile(IReadOnlyList<double> sorted, double probability) { if (sorted.Count == 0) return double.NaN; var position = (sorted.Count - 1) * probability; var lower = (int)Math.Floor(position); var upper = (int)Math.Ceiling(position); return lower == upper ? sorted[lower] : Interpolate(sorted[lower], sorted[upper], position - lower); }

    private static string ValueKey(DatasetValue value, QuantileMethod _) => value.Kind switch { DatasetValueKind.Numeric => $"n:{value.Number}", DatasetValueKind.Text => $"t:{value.Text}", DatasetValueKind.Boolean => $"b:{value.Boolean}", _ => "missing" };
}
