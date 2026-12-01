using System.Collections.Immutable;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Solving;

/// <summary>Union, intersection and complement over intervals whose endpoints may be irrational. Results are canonical: sorted, disjoint and non-adjacent.</summary>
public static class ExactIntervals
{
    public static ImmutableArray<SolutionInterval> All { get; } = [new(null, false, null, false)];
    public static ImmutableArray<SolutionInterval> None { get; } = [];

    public static bool IsEmpty(SolutionInterval interval)
    {
        if (interval.Lower is null || interval.Upper is null) return false;
        var comparison = SolutionBound.Compare(interval.Lower, interval.Upper);
        return comparison > 0 || (comparison == 0 && !(interval.LowerClosed && interval.UpperClosed));
    }

    public static ImmutableArray<SolutionInterval> Normalize(IEnumerable<SolutionInterval> intervals)
    {
        var live = intervals.Where(static i => !IsEmpty(i)).ToList();
        live.Sort(CompareStart);
        var result = new List<SolutionInterval>();
        foreach (var next in live)
        {
            if (result.Count == 0) { result.Add(next); continue; }
            var current = result[^1];
            if (!Touches(current, next)) { result.Add(next); continue; }
            var (upper, upperClosed) = LaterEnd(current, next);
            result[^1] = new(current.Lower, current.LowerClosed, upper, upperClosed);
        }
        return [.. result];
    }

    public static ImmutableArray<SolutionInterval> Union(IEnumerable<SolutionInterval> a, IEnumerable<SolutionInterval> b) => Normalize(a.Concat(b));

    public static ImmutableArray<SolutionInterval> Intersect(IEnumerable<SolutionInterval> a, IEnumerable<SolutionInterval> b)
    {
        var result = new List<SolutionInterval>();
        var right = b.ToList();
        foreach (var x in a)
        foreach (var y in right)
        {
            var (lower, lowerClosed) = LaterStart(x, y);
            var (upper, upperClosed) = EarlierEnd(x, y);
            result.Add(new(lower, lowerClosed, upper, upperClosed));
        }
        return Normalize(result);
    }

    public static ImmutableArray<SolutionInterval> Complement(IEnumerable<SolutionInterval> set)
    {
        var sorted = Normalize(set);
        if (sorted.IsEmpty) return All;
        var gaps = new List<SolutionInterval>();
        SolutionBound? cursor = null;
        var cursorClosed = false;
        var atStart = true;
        foreach (var interval in sorted)
        {
            if (interval.Lower is not null)
                gaps.Add(atStart ? new(null, false, interval.Lower, !interval.LowerClosed) : new(cursor, !cursorClosed, interval.Lower, !interval.LowerClosed));
            atStart = false;
            cursor = interval.Upper;
            cursorClosed = interval.UpperClosed;
            if (interval.Upper is null) return Normalize(gaps);
        }
        gaps.Add(new(cursor, !cursorClosed, null, false));
        return Normalize(gaps);
    }

    public static bool Contains(IEnumerable<SolutionInterval> set, SolutionBound point)
        => set.Any(interval =>
            (interval.Lower is null || (SolutionBound.Compare(point, interval.Lower) is var low && (low > 0 || (low == 0 && interval.LowerClosed))))
            && (interval.Upper is null || (SolutionBound.Compare(point, interval.Upper) is var high && (high < 0 || (high == 0 && interval.UpperClosed)))));

    /// <summary>A rational strictly between two bounds, or beyond one bound when the other is unbounded. The bounds must be distinct and ordered.</summary>
    public static Rational SampleBetween(SolutionBound? lower, SolutionBound? upper)
    {
        if (lower is null && upper is null) return Rational.Zero;
        if (lower is null) return upper!.Enclosure().Low - Rational.One;
        if (upper is null) return lower.Enclosure().High + Rational.One;
        var a = lower;
        var b = upper;
        for (var i = 0; i < 1024; i++)
        {
            var low = a.Enclosure().High;
            var high = b.Enclosure().Low;
            if (low < high) return (low + high) / new Rational(2, 1);
            a = a.Refined();
            b = b.Refined();
        }
        throw new InvalidOperationException("No separating rational was found between two bounds.");
    }

    private static int CompareStart(SolutionInterval a, SolutionInterval b)
    {
        if (a.Lower is null && b.Lower is null) return 0;
        if (a.Lower is null) return -1;
        if (b.Lower is null) return 1;
        var comparison = SolutionBound.Compare(a.Lower, b.Lower);
        return comparison != 0 ? comparison : (a.LowerClosed == b.LowerClosed ? 0 : a.LowerClosed ? -1 : 1);
    }

    private static bool Touches(SolutionInterval current, SolutionInterval next)
    {
        if (current.Upper is null || next.Lower is null) return true;
        var comparison = SolutionBound.Compare(next.Lower, current.Upper);
        return comparison < 0 || (comparison == 0 && (current.UpperClosed || next.LowerClosed));
    }

    private static (SolutionBound?, bool) LaterEnd(SolutionInterval a, SolutionInterval b)
    {
        if (a.Upper is null || b.Upper is null) return (null, false);
        var comparison = SolutionBound.Compare(a.Upper, b.Upper);
        if (comparison > 0) return (a.Upper, a.UpperClosed);
        if (comparison < 0) return (b.Upper, b.UpperClosed);
        return (a.Upper, a.UpperClosed || b.UpperClosed);
    }

    private static (SolutionBound?, bool) EarlierEnd(SolutionInterval a, SolutionInterval b)
    {
        if (a.Upper is null) return (b.Upper, b.UpperClosed);
        if (b.Upper is null) return (a.Upper, a.UpperClosed);
        var comparison = SolutionBound.Compare(a.Upper, b.Upper);
        if (comparison < 0) return (a.Upper, a.UpperClosed);
        if (comparison > 0) return (b.Upper, b.UpperClosed);
        return (a.Upper, a.UpperClosed && b.UpperClosed);
    }

    private static (SolutionBound?, bool) LaterStart(SolutionInterval a, SolutionInterval b)
    {
        if (a.Lower is null) return (b.Lower, b.LowerClosed);
        if (b.Lower is null) return (a.Lower, a.LowerClosed);
        var comparison = SolutionBound.Compare(a.Lower, b.Lower);
        if (comparison > 0) return (a.Lower, a.LowerClosed);
        if (comparison < 0) return (b.Lower, b.LowerClosed);
        return (a.Lower, a.LowerClosed && b.LowerClosed);
    }
}
