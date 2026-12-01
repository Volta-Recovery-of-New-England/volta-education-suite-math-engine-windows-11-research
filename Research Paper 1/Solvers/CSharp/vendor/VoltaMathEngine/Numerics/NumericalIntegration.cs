namespace VoltaMathEngine.Numerics;

public sealed record NumericalIntegralResult(double Value, double EstimatedError, bool IsComplete, string Provenance);

/// <summary>Bounded numerical integration shared by mathematical consumers.</summary>
public sealed class NumericalIntegrationService
{
    public NumericalIntegralResult Integrate(Func<double, double> function, double minimum, double maximum, bool absolute = false, int maximumSubdivisions = 4096, double tolerance = 1e-8)
    {
        ArgumentNullException.ThrowIfNull(function);
        ValidateInterval(minimum, maximum, maximumSubdivisions, tolerance);
        if (absolute) return IntegrateAbsolute(function, minimum, maximum, maximumSubdivisions, tolerance);
        return Refine(function, minimum, maximum, false, maximumSubdivisions, tolerance);
    }

    /// <summary>
    /// Composite Simpson's rule with the interval count doubled until two successive estimates agree within the tolerance. With
    /// <paramref name="absolute"/> it integrates |f| rather than f.
    /// </summary>
    private static NumericalIntegralResult Refine(Func<double, double> function, double minimum, double maximum, bool absolute, int maximumSubdivisions, double tolerance)
    {
        var intervals = 2;
        var previous = Simpson(function, minimum, maximum, intervals, absolute);
        var current = previous;
        var estimatedError = double.PositiveInfinity;
        while (intervals <= maximumSubdivisions / 2)
        {
            intervals *= 2;
            current = Simpson(function, minimum, maximum, intervals, absolute);
            estimatedError = double.IsFinite(current) && double.IsFinite(previous) ? Math.Abs(current - previous) : double.PositiveInfinity;
            if (double.IsFinite(current) && estimatedError <= tolerance) return new(current, estimatedError, true, $"integral:simpson:{minimum:G17}:{maximum:G17}");
            previous = current;
        }
        return new(current, estimatedError, false, $"integral:bounded:{minimum:G17}:{maximum:G17}");
    }

    /// <summary>
    /// The integral of |f|: the interval is split at the sign changes and zeros a sample scan finds, and |f| itself is integrated on every piece. A piece
    /// can still hold sign changes the scan stepped over (for instance between two samples that are both exactly zero), so taking the absolute value of a
    /// signed piece integral would cancel area; integrating |f| never does.
    /// </summary>
    private static NumericalIntegralResult IntegrateAbsolute(Func<double, double> function, double minimum, double maximum, int maximumSubdivisions, double tolerance)
    {
        var roots = FindSignChangeRoots(function, minimum, maximum, Math.Min(maximumSubdivisions, 512));
        var boundaries = new[] { minimum }.Concat(roots).Append(maximum).Distinct().OrderBy(value => value).ToArray();
        var total = 0d;
        var error = 0d;
        var complete = true;
        var perIntervalBudget = Math.Max(2, maximumSubdivisions / Math.Max(1, boundaries.Length - 1));
        for (var index = 0; index + 1 < boundaries.Length; index++)
        {
            var result = Refine(function, boundaries[index], boundaries[index + 1], true, perIntervalBudget, tolerance);
            total += result.Value;
            error += result.EstimatedError;
            complete &= result.IsComplete;
        }
        return new(total, error, complete, complete ? $"integral:absolute-partitioned:{minimum:G17}:{maximum:G17}" : $"integral:absolute-bounded:{minimum:G17}:{maximum:G17}");
    }

    private static IReadOnlyList<double> FindSignChangeRoots(Func<double, double> function, double minimum, double maximum, int samples)
    {
        var roots = new List<double>();
        var previousX = minimum;
        var previous = Safe(function, previousX);
        for (var index = 1; index <= samples; index++)
        {
            var x = minimum + (maximum - minimum) * index / samples;
            var value = Safe(function, x);
            var previousWasZero = double.IsFinite(previous) && previous == 0;
            if (previousWasZero) roots.Add(previousX);
            if (!previousWasZero && double.IsFinite(previous) && double.IsFinite(value) && value != 0 && Math.Sign(previous) != Math.Sign(value))
            {
                var left = previousX;
                var right = x;
                for (var iteration = 0; iteration < 64 && right - left > 1e-12 * Math.Max(1, Math.Abs(x)); iteration++)
                {
                    var middle = (left + right) / 2;
                    var middleValue = Safe(function, middle);
                    if (!double.IsFinite(middleValue)) break;
                    if (Math.Sign(previous) == Math.Sign(middleValue)) left = middle;
                    else right = middle;
                }
                roots.Add((left + right) / 2);
            }
            previousX = x;
            previous = value;
        }
        return roots.Where(double.IsFinite).DistinctBy(value => Math.Round(value, 12)).ToArray();
    }

    public NumericalIntegralResult AreaBetween(Func<double, double> upper, Func<double, double> lower, double minimum, double maximum, int maximumSubdivisions = 4096, double tolerance = 1e-8)
    {
        ArgumentNullException.ThrowIfNull(upper); ArgumentNullException.ThrowIfNull(lower);
        return Integrate(x => upper(x) - lower(x), minimum, maximum, true, maximumSubdivisions, tolerance);
    }

    public NumericalIntegralResult ArcLength(Func<double, double> function, double minimum, double maximum, int maximumSubdivisions = 4096, double tolerance = 1e-8)
    {
        ArgumentNullException.ThrowIfNull(function);
        ValidateInterval(minimum, maximum, maximumSubdivisions, tolerance);
        var count = Math.Min(32, maximumSubdivisions);
        var previous = SampledArcLength(function, minimum, maximum, count);
        if (!double.IsFinite(previous)) return new(0, double.PositiveInfinity, false, "arc-length:undefined");
        while (count < maximumSubdivisions)
        {
            count = Math.Min(maximumSubdivisions, count * 2);
            var current = SampledArcLength(function, minimum, maximum, count);
            if (!double.IsFinite(current)) return new(previous, double.PositiveInfinity, false, "arc-length:undefined");
            var error = Math.Abs(current - previous);
            if (error <= tolerance) return new(current, error, true, "arc-length:adaptive");
            previous = current;
        }
        return new(previous, tolerance, false, "arc-length:bounded");
    }

    public NumericalIntegralResult ArcLength(Func<double, (double X, double Y)> curve, double minimum, double maximum, int maximumSubdivisions = 4096, double tolerance = 1e-8)
    {
        ArgumentNullException.ThrowIfNull(curve);
        ValidateInterval(minimum, maximum, maximumSubdivisions, tolerance);
        var count = Math.Min(32, maximumSubdivisions);
        var previous = SampledArcLength(curve, minimum, maximum, count);
        if (!double.IsFinite(previous)) return new(0, double.PositiveInfinity, false, "arc-length:parametric-undefined");
        while (count < maximumSubdivisions)
        {
            count = Math.Min(maximumSubdivisions, count * 2);
            var current = SampledArcLength(curve, minimum, maximum, count);
            if (!double.IsFinite(current)) return new(previous, double.PositiveInfinity, false, "arc-length:parametric-undefined");
            var error = Math.Abs(current - previous);
            if (error <= tolerance) return new(current, error, true, "arc-length:parametric-adaptive");
            previous = current;
        }
        return new(previous, tolerance, false, "arc-length:parametric-bounded");
    }

    private static double SampledArcLength(Func<double, double> function, double minimum, double maximum, int subdivisions)
    {
        var delta = (maximum - minimum) / subdivisions;
        var previous = Safe(function, minimum);
        if (!double.IsFinite(previous)) return double.NaN;
        var total = 0d;
        for (var index = 1; index <= subdivisions; index++)
        {
            var current = Safe(function, minimum + delta * index);
            if (!double.IsFinite(current)) return double.NaN;
            total += Math.Sqrt(delta * delta + (current - previous) * (current - previous));
            previous = current;
        }
        return total;
    }

    private static double SampledArcLength(Func<double, (double X, double Y)> curve, double minimum, double maximum, int subdivisions)
    {
        var previous = SafePoint(curve, minimum);
        if (previous is null) return double.NaN;
        var total = 0d;
        for (var index = 1; index <= subdivisions; index++)
        {
            var current = SafePoint(curve, minimum + (maximum - minimum) * index / subdivisions);
            if (current is null) return double.NaN;
            total += Math.Sqrt(Math.Pow(current.Value.X - previous.Value.X, 2) + Math.Pow(current.Value.Y - previous.Value.Y, 2));
            previous = current;
        }
        return total;
    }

    private static void ValidateInterval(double minimum, double maximum, int maximumSubdivisions, double tolerance)
    {
        if (!double.IsFinite(minimum) || !double.IsFinite(maximum) || minimum > maximum) throw new ArgumentException("The integration interval is invalid.");
        if (maximumSubdivisions < 2 || !double.IsFinite(tolerance) || tolerance <= 0) throw new ArgumentOutOfRangeException(nameof(maximumSubdivisions));
    }

    private static double Simpson(Func<double, double> function, double minimum, double maximum, int intervals, bool absolute)
    {
        var step = (maximum - minimum) / intervals; var sum = 0d;
        for (var index = 0; index <= intervals; index++)
        {
            var value = Safe(function, minimum + index * step);
            if (!double.IsFinite(value)) return double.NaN;
            if (absolute) value = Math.Abs(value);
            sum += index == 0 || index == intervals ? value : index % 2 == 0 ? 2 * value : 4 * value;
        }
        return sum * step / 3;
    }

    private static double Safe(Func<double, double> function, double value) { try { return function(value); } catch { return double.NaN; } }
    private static (double X, double Y)? SafePoint(Func<double, (double X, double Y)> curve, double value)
    {
        try { var point = curve(value); return double.IsFinite(point.X) && double.IsFinite(point.Y) ? point : null; }
        catch { return null; }
    }
}
