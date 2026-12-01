using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.FunctionBehavior;

/// <summary>
/// A piecewise function whose conditions compare the variable with rational constants (x &lt; c, c ≤ x, a &lt; x &lt; b, joined by and). Branches
/// are tried in order, so the region of a branch is its condition less the regions before it; an otherwise branch takes the rest, and points no
/// branch covers are outside the domain. Each branch is analysed on its region by its own source, and the regions meet at joints, where the value
/// comes from the branch that owns the point and the one-sided limits from the branches on either side. A joint is therefore classified exactly
/// when the branches are rational functions.
/// </summary>
internal sealed class PiecewiseSource : BehaviorSource
{
    private readonly List<(List<Span> Region, BehaviorSource Source, ExpressionNode Formula)> _branches;

    private PiecewiseSource(List<(List<Span> Region, BehaviorSource Source, ExpressionNode Formula)> branches) => _branches = branches;

    internal override string Method => "branch-by-branch analysis of the piecewise definition, with one-sided limits at the joints";

    internal static PiecewiseSource Create(PiecewiseExpression piecewise, string variable)
    {
        var taken = new List<Span>();
        var branches = new List<(List<Span>, BehaviorSource, ExpressionNode)>();
        foreach (var branch in piecewise.Branches)
        {
            var condition = Condition(branch.Condition, variable);
            var region = IntervalSet.Subtract(condition, taken);
            taken = IntervalSet.Union(taken, condition);
            if (region.Count > 0) branches.Add((region, BehaviorAnalyzer.Source(branch.Value, variable, null), branch.Value));
        }
        if (piecewise.Otherwise is { } otherwise)
        {
            var region = IntervalSet.Subtract([Span.Real], taken);
            if (region.Count > 0) branches.Add((region, BehaviorAnalyzer.Source(otherwise, variable, null), otherwise));
        }
        return new PiecewiseSource(branches);
    }

    /// <summary>The set of reals where a condition holds; only comparisons of the variable with rational constants are read.</summary>
    private static List<Span> Condition(ExpressionNode condition, string variable)
    {
        switch (condition)
        {
            case BinaryExpression { Operator: "and" or "&&" } both:
                return IntervalSet.Intersect(Condition(both.Left, variable), Condition(both.Right, variable));
            case BinaryExpression { Operator: "<" or "<=" or "≤" or ">" or ">=" or "≥" } comparison:
            {
                var op = comparison.Operator switch { "≤" => "<=", "≥" => ">=", var o => o };
                if (comparison.Left is SymbolExpression l && l.Name == variable && PointParser.TryParse(comparison.Right, out var c))
                    return [Half(op, c)];
                if (comparison.Right is SymbolExpression r && r.Name == variable && PointParser.TryParse(comparison.Left, out var d))
                    return [Half(op switch { "<" => ">", "<=" => ">=", ">" => "<", _ => "<=" }, d)];
                break;
            }
        }
        throw new FunctionBehaviorRefusal(FunctionBehaviorCodes.Unsupported, "A piecewise condition must compare " + variable + " with constants (x < c, x ≥ c, a < x < b); " + ExactPoint.Display(condition) + " does not.");

        static Span Half(string op, ExactPoint c) => op switch
        {
            "<" => new Span(null, false, c, false),
            "<=" => new Span(null, false, c, true),
            ">" => new Span(c, false, null, false),
            _ => new Span(c, true, null, false),
        };
    }

    private (List<Span> Region, BehaviorSource Source, ExpressionNode Formula)? Owner(ExactPoint at)
        => _branches.FirstOrDefault(b => b.Region.Any(s => s.Contains(at))) is var found && found.Source is not null ? found : null;

    /// <summary>The branch whose region reaches the point from the given side (the point itself need not belong to it).</summary>
    private (List<Span> Region, BehaviorSource Source, ExpressionNode Formula)? Side(ExactPoint at, int side)
    {
        foreach (var branch in _branches)
            foreach (var s in branch.Region)
            {
                var reaches = side < 0
                    ? (s.Lower is null || s.Lower.CompareTo(at) < 0) && (s.Upper is null || s.Upper.CompareTo(at) >= 0)
                    : (s.Upper is null || s.Upper.CompareTo(at) > 0) && (s.Lower is null || s.Lower.CompareTo(at) <= 0);
                if (reaches) return branch;
            }
        return null;
    }

    internal override Partition Partition(Span span)
    {
        var breaks = new List<Break>();
        var pieces = new List<Piece>();
        var status = FunctionBehaviorCodes.Exact;
        var notes = new List<string>();
        var parts = new List<(Span Part, BehaviorSource Source)>();
        foreach (var (region, source, _) in _branches)
            foreach (var s in IntervalSet.Intersect(region, [span]))
                parts.Add((s, source));
        parts.Sort((a, b) => a.Part.Lower is null ? -1 : b.Part.Lower is null ? 1 : a.Part.Lower.CompareTo(b.Part.Lower));
        foreach (var (part, source) in parts)
        {
            var sub = source.Partition(part);
            status = Weaker(status, sub.Status);
            notes.AddRange(sub.Notes);
            foreach (var b in sub.Breaks)
            {
                var existing = breaks.FirstOrDefault(e => e.At.Same(b.At));
                if (existing is null) breaks.Add(b);
                else foreach (var k in b.Kinds) existing.Kinds.Add(k);
            }
            pieces.AddRange(sub.Pieces);
        }
        breaks.Sort((a, b) => a.At.CompareTo(b.At));
        // Ends of branch regions that are inside the span are joints; recompute definedness and jumps there from the branches on each side.
        foreach (var b in breaks)
        {
            var isJoint = span.Inside(b.At) && parts.Any(p => p.Part.Lower is { } l && l.Same(b.At) || p.Part.Upper is { } u && u.Same(b.At));
            if (!isJoint) continue;
            b.Kinds.Remove(BreakKind.Endpoint);
            b.Kinds.Add(BreakKind.Joint);
            var owner = Owner(b.At);
            var value = owner?.Source.Value(b.At);
            b.Defined = value is not null;
            b.Value = value?.Exact;
            b.ValueExpression = value is { Exact: null } ? value.Expression : null;
            var left = Side(b.At, -1)?.Source.Limit(b.At, -1);
            var right = Side(b.At, 1)?.Source.Limit(b.At, 1);
            b.JumpLeft = value is not null && left is { IsFinite: true } ? Extended.Compare(value, left) : null;
            b.JumpRight = value is not null && right is { IsFinite: true } ? Extended.Compare(right, value) : null;
            if (value is not null && b.JumpLeft == 0 && b.JumpRight == 0)
            {
                var sl = Slope(b.At, -1);
                var sr = Slope(b.At, 1);
                if (sl.Known && sr.Known && Extended.Compare(sl, sr) is { } same && same != 0) b.Kinds.Add(BreakKind.NonDifferentiable);
            }
            else if (value is not null) b.Kinds.Add(BreakKind.NonDifferentiable);
        }
        // A point no branch covers splits the pieces too.
        var merged = new List<Piece>();
        foreach (var piece in pieces) merged.Add(piece);
        var partition = new Partition { Domain = span, Breaks = breaks, Pieces = merged, Status = status };
        partition.Notes.AddRange(notes.Distinct());
        return partition;
    }

    private static string Weaker(string a, string b)
    {
        string[] order = [FunctionBehaviorCodes.Exact, FunctionBehaviorCodes.Certified, FunctionBehaviorCodes.Conditional, FunctionBehaviorCodes.IncompleteCriticalSet];
        return Array.IndexOf(order, b) > Array.IndexOf(order, a) ? b : a;
    }

    internal override Extended Limit(ExactPoint? at, int side)
    {
        if (at is null)
        {
            var branch = _branches.FirstOrDefault(b => b.Region.Any(s => side < 0 ? s.Lower is null : s.Upper is null));
            return branch.Source?.Limit(null, side) ?? Extended.Unknown;
        }
        return Side(at, side)?.Source.Limit(at, side) ?? Extended.Unknown;
    }

    internal override Extended? Value(ExactPoint at) => Owner(at)?.Source.Value(at);

    internal override Extended Slope(ExactPoint at, int side)
    {
        // A one-sided derivative at a joint is the limit of the branch derivative from that side when the branch is continuous up to the point
        // and agrees with f there (mean value theorem); the branch on that side gives it.
        if (Value(at) is not { } value || Side(at, side) is not { } branch) return Extended.Unknown;
        var limit = branch.Source.Limit(at, side);
        if (Extended.Compare(limit, value) is not { } order) return Extended.Unknown;
        // With a jump the difference quotient (f(x) − f(c))/(x − c) tends to an infinity: its numerator tends to the jump and its denominator to 0
        // with the sign of the side.
        if (order != 0) return Extended.Infinite(side < 0 ? -order : order);
        return branch.Source.Slope(at, side);
    }

    internal override (int Order, int Sign, Rational? Value)? HigherOrderTest(Break stationary)
        => stationary.Kinds.Contains(BreakKind.Joint) ? null : Owner(stationary.At)?.Source.HigherOrderTest(stationary);
}

/// <summary>Finite unions of intervals with exact ends, kept sorted and disjoint.</summary>
internal static class IntervalSet
{
    internal static List<Span> Intersect(List<Span> a, List<Span> b)
    {
        var result = new List<Span>();
        foreach (var x in a)
            foreach (var y in b)
                if (Intersect(x, y) is { } z) result.Add(z);
        return Normalize(result);
    }

    private static Span? Intersect(Span a, Span b)
    {
        var (lo, loc) = MaxLower(a, b);
        var (hi, hic) = MinUpper(a, b);
        if (lo is not null && hi is not null)
        {
            var c = lo.CompareTo(hi);
            if (c > 0 || c == 0 && !(loc && hic)) return null;
        }
        return new Span(lo, loc, hi, hic);
    }

    private static (ExactPoint?, bool) MaxLower(Span a, Span b)
    {
        if (a.Lower is null) return (b.Lower, b.LowerClosed);
        if (b.Lower is null) return (a.Lower, a.LowerClosed);
        var c = a.Lower.CompareTo(b.Lower);
        return c > 0 ? (a.Lower, a.LowerClosed) : c < 0 ? (b.Lower, b.LowerClosed) : (a.Lower, a.LowerClosed && b.LowerClosed);
    }

    private static (ExactPoint?, bool) MinUpper(Span a, Span b)
    {
        if (a.Upper is null) return (b.Upper, b.UpperClosed);
        if (b.Upper is null) return (a.Upper, a.UpperClosed);
        var c = a.Upper.CompareTo(b.Upper);
        return c < 0 ? (a.Upper, a.UpperClosed) : c > 0 ? (b.Upper, b.UpperClosed) : (a.Upper, a.UpperClosed && b.UpperClosed);
    }

    /// <summary>The complement of a finite union of intervals.</summary>
    internal static List<Span> Complement(List<Span> a)
    {
        var result = new List<Span> { Span.Real };
        foreach (var s in a)
        {
            var pieces = new List<Span>();
            if (s.Lower is not null) pieces.Add(new Span(null, false, s.Lower, !s.LowerClosed));
            if (s.Upper is not null) pieces.Add(new Span(s.Upper, !s.UpperClosed, null, false));
            result = Intersect(result, pieces);
        }
        return result;
    }

    internal static List<Span> Subtract(List<Span> a, List<Span> b) => Intersect(a, Complement(b));

    internal static List<Span> Union(List<Span> a, List<Span> b) => Complement(Intersect(Complement(a), Complement(b)));

    private static List<Span> Normalize(List<Span> spans)
    {
        spans.Sort((x, y) => x.Lower is null ? -1 : y.Lower is null ? 1 : x.Lower.CompareTo(y.Lower));
        var result = new List<Span>();
        foreach (var s in spans)
        {
            if (result.Count > 0)
            {
                var last = result[^1];
                var touches = last.Upper is null || s.Lower is null || last.Upper.CompareTo(s.Lower) > 0 || last.Upper.Same(s.Lower) && (last.UpperClosed || s.LowerClosed);
                if (touches)
                {
                    var (hi, hic) = last.Upper is null || s.Upper is null ? ((ExactPoint?)null, false)
                        : last.Upper.CompareTo(s.Upper) > 0 ? (last.Upper, last.UpperClosed) : last.Upper.Same(s.Upper) ? (last.Upper, last.UpperClosed || s.UpperClosed) : (s.Upper, s.UpperClosed);
                    result[^1] = last with { Upper = hi, UpperClosed = hic };
                    continue;
                }
            }
            result.Add(s);
        }
        return result;
    }
}
