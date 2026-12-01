using System.Globalization;
using VoltaMathEngine.Application;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Parsing;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Graphing;
public sealed class GraphNumericalAnalysisService
{
    private readonly NumericalRootFindingService _roots = new();
    public IReadOnlyList<GraphRootResult> FindRoots(Func<double, double> function, GraphDomainInterval interval, int samples = 256, double tolerance = 1e-9)
    {
        interval.Validate();
        return _roots.FindRoots(function, interval.Minimum, interval.Maximum, samples, tolerance)
            .Select(root => new GraphRootResult(root.X, root.Multiplicity, root.IsExact, root.Provenance)).ToArray();
    }
    public IReadOnlyList<GraphRootResult> FindIntersections(Func<double, double> left, Func<double, double> right, GraphDomainInterval interval, int samples = 256, double tolerance = 1e-9)
    {
        ArgumentNullException.ThrowIfNull(left);
        ArgumentNullException.ThrowIfNull(right);
        interval.Validate();
        var probes = Math.Min(samples, 9);
        var differences = Enumerable.Range(0, probes).Select(index => interval.Minimum + (interval.Maximum - interval.Minimum) * index / Math.Max(1, probes - 1))
            .Select(x => (leftValue: Safe(left, x), rightValue: Safe(right, x)))
            .Where(pair => double.IsFinite(pair.leftValue) && double.IsFinite(pair.rightValue))
            .Select(pair => pair.leftValue - pair.rightValue)
            .Where(double.IsFinite)
            .ToArray();
        if (differences.Length == probes && differences.All(difference => difference == 0)) return [];
        var differenceScale = differences.Select(Math.Abs).DefaultIfEmpty(0).Max();
        if (differenceScale == 0) return FindRoots(x => left(x) - right(x), interval, samples, tolerance);
        return FindRoots(x => (left(x) - right(x)) / differenceScale, interval, samples, tolerance);
    }
    public IReadOnlyList<GraphExtremumResult> FindExtrema(Func<double, double> function, GraphDomainInterval interval, int samples = 256)
    {
        interval.Validate(); if (samples < 2) throw new ArgumentOutOfRangeException(nameof(samples));
        var values = Enumerable.Range(0, samples).Select(index => { var x = interval.Minimum + (interval.Maximum - interval.Minimum) * index / (samples - 1); return (x, y: Safe(function, x)); }).ToArray(); var results = new List<GraphExtremumResult>();
        if (double.IsFinite(values[0].y) && double.IsFinite(values[1].y) && values[0].y != values[1].y) results.Add(new(new(values[0].x, values[0].y), values[0].y < values[1].y ? "endpoint-minimum" : "endpoint-maximum", false, $"extremum:endpoint:{values[0].x:G17}"));
        var finiteDeltas = values.Zip(values.Skip(1)).Where(pair => double.IsFinite(pair.First.y) && double.IsFinite(pair.Second.y)).Select(pair => pair.Second.y - pair.First.y).ToArray();
        var hasPositiveDirection = finiteDeltas.Any(delta => delta > 1e-12);
        var hasNegativeDirection = finiteDeltas.Any(delta => delta < -1e-12);
        if (!hasPositiveDirection || !hasNegativeDirection)
        {
            var linearLast = values[^1]; var linearBeforeLast = values[^2];
            if (double.IsFinite(linearLast.y) && double.IsFinite(linearBeforeLast.y) && linearLast.y != linearBeforeLast.y) results.Add(new(new(linearLast.x, linearLast.y), linearLast.y < linearBeforeLast.y ? "endpoint-minimum" : "endpoint-maximum", false, $"extremum:endpoint:{linearLast.x:G17}"));
            return results;
        }
        for (var index = 1; index < values.Length - 1; index++)
        {
            if (!double.IsFinite(values[index - 1].y) || !double.IsFinite(values[index].y) || !double.IsFinite(values[index + 1].y)) continue;
            var leftDelta = values[index].y - values[index - 1].y;
            var rightDelta = values[index + 1].y - values[index].y;
            var tolerance = 1e-12 * Math.Max(1, Math.Max(Math.Abs(values[index - 1].y), Math.Max(Math.Abs(values[index].y), Math.Abs(values[index + 1].y))));
            var isMaximum = leftDelta > tolerance && rightDelta <= tolerance;
            var isMinimum = leftDelta < -tolerance && rightDelta >= -tolerance;
            if (isMaximum || isMinimum) results.Add(new(new(values[index].x, values[index].y), isMaximum ? "maximum" : "minimum", false, $"extremum:sample:{values[index].x:G17}"));
        }
        var last = values[^1]; var beforeLast = values[^2];
        if (double.IsFinite(last.y) && double.IsFinite(beforeLast.y) && last.y != beforeLast.y) results.Add(new(new(last.x, last.y), last.y < beforeLast.y ? "endpoint-minimum" : "endpoint-maximum", false, $"extremum:endpoint:{last.x:G17}"));
        return results;
    }
    public IReadOnlyList<GraphAsymptoteResult> FindHorizontalAsymptotes(Func<double, double> function, GraphDomainInterval interval, int samples = 16, double tolerance = 1e-6)
    {
        interval.Validate(); if (samples < 2) throw new ArgumentOutOfRangeException(nameof(samples));
        var results = new List<GraphAsymptoteResult>();
        foreach (var side in new[] { -1, 1 })
        {
            var values = Enumerable.Range(1, samples).Select(index => side < 0 ? interval.Minimum + (interval.Maximum - interval.Minimum) / Math.Pow(2, index) : interval.Maximum - (interval.Maximum - interval.Minimum) / Math.Pow(2, index)).Select(x => Safe(function, x)).Where(double.IsFinite).ToArray();
            if (values.Length == 0) continue;
            var value = values[^1];
            var verified = values.All(candidate => Math.Abs(candidate - value) <= tolerance * Math.Max(1, Math.Abs(value)));
            results.Add(new(side < 0 ? "horizontal-left" : "horizontal-right", value, verified, $"asymptote:{(side < 0 ? "left" : "right")}:{value:G17}"));
        }
        return results.GroupBy(result => result.Kind, StringComparer.Ordinal).Select(group => group.OrderByDescending(result => result.Verified).First()).ToArray();
    }
    public IReadOnlyList<GraphAsymptoteResult> FindVerticalAsymptotes(Func<double, double> function, GraphDomainInterval interval, int samples = 256, double threshold = 1e6)
    {
        interval.Validate(); var candidates = new List<GraphAsymptoteResult>(); var previousX = interval.Minimum; var previous = Safe(function, previousX);
        for (var index = 1; index < samples; index++)
        {
            var x = interval.Minimum + (interval.Maximum - interval.Minimum) * index / (samples - 1); var value = Safe(function, x);
            if (!double.IsFinite(previous) || !double.IsFinite(value) || Math.Abs(previous) > threshold || Math.Abs(value) > threshold)
            {
                var estimate = (previousX + x) / 2;
                if (!candidates.Any(item => Math.Abs(item.Value - estimate) < (interval.Maximum - interval.Minimum) / samples))
                {
                    var limit = EstimateLimit(function, estimate, GraphLimitDirection.TwoSided, Math.Max(1e-8, (x - previousX) / 4), 10, 1e-5);
                    candidates.Add(new("vertical", estimate, limit.Exists && limit.IsInfinite, $"asymptote:vertical:{estimate:G17}"));
                }
            }
            previousX = x; previous = value;
        }
        return candidates;
    }
    public IReadOnlyList<GraphAsymptoteResult> FindObliqueAsymptotes(Func<double, double> function, GraphDomainInterval interval, int samples = 16, double tolerance = 1e-6)
    {
        interval.Validate(); if (samples < 3) throw new ArgumentOutOfRangeException(nameof(samples));
        var results = new List<GraphAsymptoteResult>();
        foreach (var side in new[] { -1, 1 })
        {
            var xValues = Enumerable.Range(1, samples).Select(index => side < 0 ? interval.Minimum + (interval.Maximum - interval.Minimum) / Math.Pow(2, index) : interval.Maximum - (interval.Maximum - interval.Minimum) / Math.Pow(2, index)).ToArray();
            var values = xValues.Select(x => Safe(function, x)).ToArray(); if (values.Any(value => !double.IsFinite(value))) continue;
            var slopes = xValues.Zip(values).Zip(xValues.Skip(1).Zip(values.Skip(1)), (left, right) => (right.Second - left.Second) / (right.First - left.First)).ToArray(); if (slopes.Length == 0) continue;
            var slope = slopes[^1]; var intercepts = xValues.Zip(values, (x, y) => y - slope * x).ToArray(); var intercept = intercepts[^1];
            var verified = slopes.All(candidate => Math.Abs(candidate - slope) <= tolerance * Math.Max(1, Math.Abs(slope))) && intercepts.All(candidate => Math.Abs(candidate - intercept) <= tolerance * Math.Max(1, Math.Abs(intercept)));
            results.Add(new(side < 0 ? "oblique-left" : "oblique-right", intercept, verified, $"asymptote:oblique:{(side < 0 ? "left" : "right")}:{slope:G17}:{intercept:G17}", slope));
        }
        return results;
    }
    public GraphLimitResult EstimateLimit(Func<double, double> function, double point, GraphLimitDirection direction = GraphLimitDirection.TwoSided, double initialStep = 1e-2, int samples = 12, double tolerance = 1e-6)
    {
        ArgumentNullException.ThrowIfNull(function);
        if (!double.IsFinite(point) || !double.IsFinite(initialStep) || initialStep <= 0 || samples < 2 || !double.IsFinite(tolerance) || tolerance <= 0) throw new ArgumentException("Limit estimation settings are invalid.");
        if (direction == GraphLimitDirection.TwoSided)
        {
            var left = EstimateLimit(function, point, GraphLimitDirection.Left, initialStep, samples, tolerance);
            var right = EstimateLimit(function, point, GraphLimitDirection.Right, initialStep, samples, tolerance);
            var equal = left.Exists && right.Exists && left.IsInfinite == right.IsInfinite && (left.IsInfinite
                ? Math.Sign(left.Value!.Value) == Math.Sign(right.Value!.Value)
                : Math.Abs(left.Value!.Value - right.Value!.Value) <= tolerance * 100 * Math.Max(1, Math.Abs(left.Value!.Value)));
            return equal ? new(point, direction, left.IsInfinite ? left.Value : (left.Value + right.Value) / 2, true, left.IsInfinite, left.IsComplete && right.IsComplete, $"limit:two-sided:{point:G17}") : new(point, direction, null, false, false, false, $"limit:two-sided-unresolved:{point:G17}");
        }
        var values = new List<double>();
        for (var index = 1; index <= samples; index++)
        {
            var offset = initialStep / Math.Pow(2, index - 1); var x = direction == GraphLimitDirection.Left ? point - offset : point + offset; var value = Safe(function, x);
            if (!double.IsFinite(value)) continue;
            values.Add(value);
        }
        if (values.Count < 2) return new(point, direction, null, false, false, false, $"limit:undefined:{direction}:{point:G17}");
        var last = values[^1]; var finiteConverged = values.Skip(Math.Max(0, values.Count - 4)).All(value => Math.Abs(value - last) <= tolerance * 100 * Math.Max(1, Math.Abs(last)));
        var infinite = Math.Abs(last) > 1e6 && values[^2] != 0 && Math.Sign(last) == Math.Sign(values[^2]) && Math.Abs(last) > Math.Abs(values[^2]) * 1.1;
        return finiteConverged || infinite ? new(point, direction, infinite ? Math.CopySign(double.PositiveInfinity, last) : last, true, infinite, finiteConverged, $"limit:{direction}:{point:G17}") : new(point, direction, last, false, false, false, $"limit:unresolved:{direction}:{point:G17}");
    }
    private static double Safe(Func<double, double> function, double value) { try { var result = function(value); return double.IsFinite(result) ? result : double.NaN; } catch { return double.NaN; } }
}
