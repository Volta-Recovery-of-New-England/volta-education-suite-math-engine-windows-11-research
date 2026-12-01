using System.Collections.Immutable;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Substrate;

/// <summary>One interval over the rationals. A null bound is unbounded and always open; an interval with no points is not constructible.</summary>
public sealed record RealInterval
{
    private RealInterval(Rational? lower, bool lowerClosed, Rational? upper, bool upperClosed)
    {
        Lower = lower;
        LowerClosed = lower is not null && lowerClosed;
        Upper = upper;
        UpperClosed = upper is not null && upperClosed;
    }

    public Rational? Lower { get; }
    public bool LowerClosed { get; }
    public Rational? Upper { get; }
    public bool UpperClosed { get; }

    /// <summary>Builds an interval, or null when it would contain no points.</summary>
    public static RealInterval? Create(Rational? lower, bool lowerClosed, Rational? upper, bool upperClosed)
    {
        if (lower is { } lo && upper is { } hi)
        {
            if (lo > hi) return null;
            if (lo == hi && !(lowerClosed && upperClosed)) return null;
        }
        return new(lower, lowerClosed, upper, upperClosed);
    }

    public static RealInterval Point(Rational value) => new(value, true, value, true);
    public static RealInterval All { get; } = new(null, false, null, false);

    public bool Contains(Rational value)
        => (Lower is not { } lo || (LowerClosed ? value >= lo : value > lo)) && (Upper is not { } hi || (UpperClosed ? value <= hi : value < hi));

    public override string ToString()
        => $"{(LowerClosed ? "[" : "(")}{(Lower is { } lo ? lo.ToString() : "-inf")},{(Upper is { } hi ? hi.ToString() : "inf")}{(UpperClosed ? "]" : ")")}";
}

/// <summary>
/// A finite union of intervals in canonical form: sorted, disjoint, and with touching pieces merged, so structural equality is
/// set equality. This is the shared container for domain sets, interval unions and set-valued conditions.
/// </summary>
public sealed class IntervalSet : IEquatable<IntervalSet>
{
    public static IntervalSet Empty { get; } = new([]);
    public static IntervalSet All { get; } = new([RealInterval.All]);

    private IntervalSet(ImmutableArray<RealInterval> intervals) => Intervals = intervals;

    public ImmutableArray<RealInterval> Intervals { get; }
    public bool IsEmpty => Intervals.IsEmpty;

    public static IntervalSet Of(params RealInterval?[] intervals) => Normalize(intervals.Where(static i => i is not null).Select(static i => i!));
    public static IntervalSet Point(Rational value) => new([RealInterval.Point(value)]);

    public bool Contains(Rational value) => Intervals.Any(interval => interval.Contains(value));
    public IntervalSet Union(IntervalSet other) => Normalize(Intervals.Concat(other.Intervals));

    public IntervalSet Intersect(IntervalSet other)
    {
        var pieces = new List<RealInterval>();
        foreach (var a in Intervals)
        foreach (var b in other.Intervals)
        {
            var (lower, lowerClosed) = TighterLower(a, b);
            var (upper, upperClosed) = TighterUpper(a, b);
            if (RealInterval.Create(lower, lowerClosed, upper, upperClosed) is { } piece) pieces.Add(piece);
        }
        return Normalize(pieces);
    }

    public IntervalSet Complement()
    {
        var pieces = new List<RealInterval>();
        Rational? cursor = null;
        var cursorClosed = false;
        var started = false;
        foreach (var interval in Intervals)
        {
            // The gap runs from the previous upper end (flipped closedness) to this lower end (flipped closedness).
            if (!started)
            {
                if (interval.Lower is { } first && RealInterval.Create(null, false, first, !interval.LowerClosed) is { } head) pieces.Add(head);
                started = true;
            }
            else if (RealInterval.Create(cursor, !cursorClosed, interval.Lower, !interval.LowerClosed) is { } gap) pieces.Add(gap);
            cursor = interval.Upper;
            cursorClosed = interval.UpperClosed;
            if (cursor is null) return Normalize(pieces);
        }
        if (!started) return All;
        if (RealInterval.Create(cursor, !cursorClosed, null, false) is { } tail) pieces.Add(tail);
        return Normalize(pieces);
    }

    public IntervalSet Difference(IntervalSet other) => Intersect(other.Complement());
    public bool IsSubsetOf(IntervalSet other) => Difference(other).IsEmpty;

    public bool Equals(IntervalSet? other)
        => other is not null && Intervals.Length == other.Intervals.Length && Intervals.Zip(other.Intervals).All(pair => pair.First == pair.Second);
    public override bool Equals(object? obj) => obj is IntervalSet other && Equals(other);
    public override int GetHashCode() => StringComparer.Ordinal.GetHashCode(ToString());
    public override string ToString() => IsEmpty ? "empty" : string.Join("U", Intervals.Select(static i => i.ToString()));

    private static IntervalSet Normalize(IEnumerable<RealInterval> source)
    {
        var sorted = source.OrderBy(static i => i, Comparer<RealInterval>.Create(CompareLower)).ToList();
        var merged = new List<RealInterval>();
        foreach (var next in sorted)
        {
            if (merged.Count > 0 && Touches(merged[^1], next))
            {
                var current = merged[^1];
                var (upper, upperClosed) = HigherUpper(current, next);
                merged[^1] = RealInterval.Create(current.Lower, current.LowerClosed, upper, upperClosed)!;
            }
            else merged.Add(next);
        }
        return new([.. merged]);
    }

    private static int CompareLower(RealInterval a, RealInterval b)
    {
        if (a.Lower is null || b.Lower is null) return (a.Lower is null ? 0 : 1) - (b.Lower is null ? 0 : 1);
        var order = a.Lower.Value.CompareTo(b.Lower.Value);
        return order != 0 ? order : (b.LowerClosed ? 1 : 0) - (a.LowerClosed ? 1 : 0);
    }

    private static bool Touches(RealInterval current, RealInterval next)
    {
        if (current.Upper is not { } upper) return true;
        if (next.Lower is not { } lower) return true;
        return lower < upper || (lower == upper && (current.UpperClosed || next.LowerClosed));
    }

    private static (Rational?, bool) TighterLower(RealInterval a, RealInterval b)
    {
        if (a.Lower is null) return (b.Lower, b.LowerClosed);
        if (b.Lower is null) return (a.Lower, a.LowerClosed);
        var order = a.Lower.Value.CompareTo(b.Lower.Value);
        return order > 0 ? (a.Lower, a.LowerClosed) : order < 0 ? (b.Lower, b.LowerClosed) : (a.Lower, a.LowerClosed && b.LowerClosed);
    }

    private static (Rational?, bool) TighterUpper(RealInterval a, RealInterval b)
    {
        if (a.Upper is null) return (b.Upper, b.UpperClosed);
        if (b.Upper is null) return (a.Upper, a.UpperClosed);
        var order = a.Upper.Value.CompareTo(b.Upper.Value);
        return order < 0 ? (a.Upper, a.UpperClosed) : order > 0 ? (b.Upper, b.UpperClosed) : (a.Upper, a.UpperClosed && b.UpperClosed);
    }

    private static (Rational?, bool) HigherUpper(RealInterval a, RealInterval b)
    {
        if (a.Upper is null || b.Upper is null) return (null, false);
        var order = a.Upper.Value.CompareTo(b.Upper.Value);
        return order > 0 ? (a.Upper, a.UpperClosed) : order < 0 ? (b.Upper, b.UpperClosed) : (a.Upper, a.UpperClosed || b.UpperClosed);
    }
}
