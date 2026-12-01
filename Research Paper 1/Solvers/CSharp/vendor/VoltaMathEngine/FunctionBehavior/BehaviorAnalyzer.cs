using System.Collections.Immutable;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.FunctionBehavior;

/// <summary>A critical point: a point of the domain inside the interval where f' is zero or does not exist.</summary>
internal sealed record CriticalPoint(ExactPoint At, string Kind, int Multiplicity, Extended? Value);

/// <summary>The classification of a point: its kind, the extremum verdict, the one-sided slopes and the derivative test used.</summary>
internal sealed record PointClassification(ExactPoint At, string Kind, string Extremum, Extended? LeftSlope, Extended? RightSlope, (int Order, int Sign, Rational? Value)? HigherOrder, ImmutableArray<string> Notes);

/// <summary>The image of one monotone part: its ends (finite values or infinities) and whether each end is attained.</summary>
internal sealed record Image(Extended Lower, bool LowerClosed, Extended Upper, bool UpperClosed, MonotoneInterval? Source, ExactPoint? Single)
{
    internal string Text => (LowerClosed ? "[" : "(") + Lower.Text + ", " + Upper.Text + (UpperClosed ? "]" : ")");
}

/// <summary>The injectivity verdict: the images of the monotone parts and, when two overlap, a value y taken twice with the two points.</summary>
internal sealed record InjectivityResult(bool Injective, ImmutableArray<MonotoneInterval> Intervals, ImmutableArray<Image> Images, Extended? WitnessValue, ExactPoint? WitnessA, ExactPoint? WitnessB, string Status, ImmutableArray<string> Notes);

/// <summary>
/// The entry points of the function-behavior analyses. A function is handed to the most exact source that can take it: a piecewise definition
/// branch by branch, a rational function of the variable exactly, a rational function of e^x exactly in t = e^x, anything else through the
/// calculus providers.
/// </summary>
internal static class BehaviorAnalyzer
{
    internal static BehaviorSource Source(ExpressionNode f, string variable, Span? span)
    {
        if (f is PiecewiseExpression piecewise) return PiecewiseSource.Create(piecewise, variable);
        if (RationalBehavior.TryCreate(f, variable) is { } rational) return new RationalSource(rational);
        if ((span is null || ExponentialSource.MapSpan(span) is not null) && ExponentialSource.TryCreate(f, variable) is { } inT) return new ExponentialSource(inT);
        return new GeneralSource(f, variable);
    }

    /// <summary>The span an analysis runs on in the source's own variable (t = e^x maps the span).</summary>
    internal static Span Native(BehaviorSource source, Span span) => source is ExponentialSource ? ExponentialSource.MapSpan(span)! : span;

    internal static (BehaviorSource Source, Partition Partition) Partition(ExpressionNode f, string variable, Span span)
    {
        var source = Source(f, variable, span);
        var partition = source.Partition(span);
        partition.Notes.Insert(0, "method: " + source.Method);
        return (source, partition);
    }

    internal static ImmutableArray<CriticalPoint> CriticalPoints(BehaviorSource source, Partition partition)
    {
        var result = new List<CriticalPoint>();
        foreach (var b in partition.Interior.Where(b => b.Defined))
        {
            var kind = b.Kinds.Contains(BreakKind.Stationary) ? "stationary" : b.Kinds.Contains(BreakKind.NonDifferentiable) ? "non-differentiable" : null;
            if (kind is null) continue;
            result.Add(new CriticalPoint(b.At, kind, b.Multiplicity, b.Value is { } v ? Extended.Of(v) : b.ValueExpression is { } e ? Extended.FromExpression(e) : null));
        }
        return [.. result];
    }

    /// <summary>
    /// Classifies a point. Near c the function lies below f(c) on the left when it increases there and any jump at c goes up (f(c) ≥ f(c−)), and
    /// symmetrically on the other side, so the signs of f' on the two neighbouring pieces and the jumps decide a strict local maximum, a strict local
    /// minimum, or neither. A stationary point of a rational function also gets the higher-order derivative test; a point without a derivative is
    /// named by its one-sided slopes: a corner (finite and different), a vertical tangent (infinite of one sign) or a cusp (infinite of opposite signs).
    /// </summary>
    internal static PointClassification Classify(BehaviorSource source, Partition partition, ExactPoint at)
    {
        var notes = new List<string>();
        var b = partition.Breaks.FirstOrDefault(x => x.At.Same(at));
        var left = partition.Pieces.FirstOrDefault(p => p.Upper is { } u && u.Same(at));
        var right = partition.Pieces.FirstOrDefault(p => p.Lower is { } l && l.Same(at));
        if (b is null)
        {
            var piece = partition.Pieces.FirstOrDefault(p => (p.Lower is null || p.Lower.CompareTo(at) < 0) && (p.Upper is null || p.Upper.CompareTo(at) > 0));
            var word = piece?.Sign switch { 1 => "f' > 0 there, so f is increasing through the point", -1 => "f' < 0 there, so f is decreasing through the point", 0 => "f is constant near the point", _ => "the sign of f' there was not decided" };
            return new PointClassification(at, "regular", "none", null, null, null, ["The point is not a critical point: " + word + "."]);
        }
        if (!b.Defined)
            return new PointClassification(at, b.KindText, "none", null, null, null, ["f is not defined at the point."]);
        int? ls = left?.Sign, rs = right?.Sign;
        // At an end of the domain (an end of the interval, or a side outside the domain of f) only the other side is compared: a one-sided extremum.
        var leftVacuous = left is null || left.Outside;
        var rightVacuous = right is null || right.Outside;
        if (leftVacuous && rightVacuous)
            return new PointClassification(at, "isolated", "none", null, null, null, ["The point is isolated in the domain."]);
        if (leftVacuous || rightVacuous) notes.Add("The point is an end of the domain, so the test compares one side only.");
        // A finite jump decides its side by itself (values just left of c are near f(c−), on the far side of f(c)); without a jump the sign of f' does.
        var leftBelow = leftVacuous || b.JumpLeft == 1 || b.JumpLeft == 0 && ls == 1;
        var leftAbove = leftVacuous || b.JumpLeft == -1 || b.JumpLeft == 0 && ls == -1;
        var rightBelow = rightVacuous || b.JumpRight == -1 || b.JumpRight == 0 && rs == -1;
        var rightAbove = rightVacuous || b.JumpRight == 1 || b.JumpRight == 0 && rs == 1;
        var extremum = leftBelow && rightBelow ? "maximum" : leftAbove && rightAbove ? "minimum"
            : leftBelow && rightAbove || leftAbove && rightBelow ? "none"
            : ls == 0 && rs == 0 && b.JumpLeft == 0 && b.JumpRight == 0 ? "none" : "undecided";
        notes.Add($"first-derivative test: f' is {(leftVacuous ? "absent" : Word(ls))} on the left and {(rightVacuous ? "absent" : Word(rs))} on the right.");
        string kind;
        Extended? sl = null, sr = null;
        (int Order, int Sign, Rational? Value)? higher = null;
        if (b.JumpLeft is not 0 && b.JumpLeft is not null || b.JumpRight is not 0 && b.JumpRight is not null)
        {
            kind = "jump";
            notes.Add("f has a jump at the point.");
        }
        else if (b.Kinds.Contains(BreakKind.Stationary) && !b.Kinds.Contains(BreakKind.NonDifferentiable))
        {
            kind = "stationary";
            higher = source.HigherOrderTest(b);
            if (higher is { } h)
            {
                var named = h.Order % 2 == 0 ? (h.Sign > 0 ? "minimum" : "maximum") : "none";
                notes.Add($"higher-order test: the first nonzero derivative is f^({h.Order}){(h.Value is { } v ? " = " + Solving.PolynomialRealRoots.Describe(v) : "")}, of {(h.Sign > 0 ? "positive" : "negative")} sign and {(h.Order % 2 == 0 ? "even" : "odd")} order, so {(named == "none" ? "no extremum" : "a " + named)}.");
                if (extremum == "undecided") extremum = named;
            }
        }
        else
        {
            sl = source.Slope(at, -1);
            sr = source.Slope(at, 1);
            kind = sl.Infinity != 0 && sr.Infinity != 0 ? (sl.Infinity == sr.Infinity ? "vertical tangent" : "cusp")
                : sl.IsFinite && sr.IsFinite ? (Extended.Compare(sl, sr) == 0 ? "differentiable" : "corner")
                : sl.Infinity != 0 || sr.Infinity != 0 ? "one-sided vertical tangent" : "non-differentiable";
            notes.Add($"one-sided slopes: left {sl.Text}, right {sr.Text}.");
        }
        return new PointClassification(at, kind, extremum, sl, sr, higher, [.. notes]);

        static string Word(int? sign) => sign switch { 1 => "positive", -1 => "negative", 0 => "zero", null => "undecided", _ => "?" };
    }

    /// <summary>The image of one monotone part: the value at a closed end, the one-sided limit at an open or infinite end.</summary>
    internal static Image ImageOf(BehaviorSource source, MonotoneInterval interval)
    {
        Extended End(ExactPoint? point, bool closed, int inward)
            => point is null ? source.Limit(null, -inward) : closed ? source.Value(point) ?? Extended.Unknown : source.Limit(point, inward);
        var a = End(interval.Lower, interval.LowerClosed, 1);
        var b = End(interval.Upper, interval.UpperClosed, -1);
        var ca = interval.LowerClosed && a.IsFinite;
        var cb = interval.UpperClosed && b.IsFinite;
        return interval.Direction == Direction.Decreasing ? new Image(b, cb, a, ca, interval, null) : new Image(a, ca, b, cb, interval, null);
    }

    /// <summary>
    /// Decides whether f is one-to-one on the span. Every piece must have a decided sign and none may be constant; f is then strictly monotone and
    /// continuous on each maximal part, so it is injective exactly when the images of the parts (with any isolated points of the domain) are
    /// disjoint. When two images overlap, a rational y inside both is taken twice by the intermediate value theorem, and for a rational function the
    /// two points with f = y are found exactly as roots of N − yD.
    /// </summary>
    internal static InjectivityResult Injectivity(BehaviorSource source, Partition partition)
    {
        var notes = new List<string>();
        if (partition.Pieces.Any(p => !p.Outside && p.Sign is null))
            throw new FunctionBehaviorRefusal(FunctionBehaviorCodes.Unsupported, "The sign of the derivative was not decided on every piece, so injectivity cannot be decided.");
        var intervals = partition.MonotoneIntervals();
        var images = intervals.Select(i => ImageOf(source, i)).ToList();
        foreach (var b in partition.Breaks.Where(b => b.Defined && partition.Domain.Contains(b.At)))
            if (!intervals.Any(i => Covers(i, b.At)))
            {
                var v = source.Value(b.At)!;
                images.Add(new Image(v, true, v, true, null, b.At));
            }
        var constant = intervals.FirstOrDefault(i => i.Direction == Direction.Constant);
        if (constant is not null)
        {
            var a = constant.Lower ?? constant.Upper;
            var witnesses = Witnesses(constant);
            return new InjectivityResult(false, intervals, [.. images], images[intervals.IndexOf(constant)].Lower, witnesses.A, witnesses.B, partition.Status, ["f is constant on " + partition.ShowSpan(constant.Lower, constant.LowerClosed, constant.Upper, constant.UpperClosed) + "."]);
        }
        var status = partition.Status;
        for (var i = 0; i < images.Count; i++)
            for (var j = i + 1; j < images.Count; j++)
            {
                var overlap = Overlap(images[i], images[j], out var decided);
                if (!decided)
                {
                    notes.Add($"The images {images[i].Text} and {images[j].Text} could not be compared exactly.");
                    throw new FunctionBehaviorRefusal(FunctionBehaviorCodes.Unsupported, "Two images could not be compared exactly, so injectivity cannot be decided.");
                }
                if (overlap is null) continue;
                var (y, a, b) = Witness(source, partition, images[i], images[j], overlap);
                return new InjectivityResult(false, intervals, [.. images], y, a, b, status, [.. notes]);
            }
        return new InjectivityResult(true, intervals, [.. images], null, null, null, status, [.. notes]);

        static (ExactPoint? A, ExactPoint? B) Witnesses(MonotoneInterval i)
        {
            // A constant piece may be the whole line, with no finite end to start from.
            ExactPoint lo = i.Lower ?? (i.Upper is { } u ? ExactPoint.Of(u.Below() - Rational.One) : ExactPoint.Of(Rational.Zero));
            ExactPoint hi = i.Upper ?? ExactPoint.Of(lo.Above() + Rational.One);
            var mid = ExactPoint.Between(lo, hi);
            var second = ExactPoint.Between(ExactPoint.Of(mid), hi);
            return (ExactPoint.Of(mid), ExactPoint.Of(second));
        }
    }

    internal static bool Covers(MonotoneInterval i, ExactPoint p)
        => ((i.Lower is null || i.Lower.CompareTo(p) < 0) || i.LowerClosed && i.Lower.Same(p)) && ((i.Upper is null || i.Upper.CompareTo(p) > 0) || i.UpperClosed && i.Upper.Same(p));

    /// <summary>The intersection of two images, or null when they are disjoint; <paramref name="decided"/> is false when an order could not be decided.</summary>
    private static Image? Overlap(Image a, Image b, out bool decided)
    {
        decided = true;
        int? Cmp(Extended x, Extended y) => Extended.Compare(x, y);
        // Lower end of the intersection: the larger lower end; upper: the smaller upper end.
        var cl = Cmp(a.Lower, b.Lower);
        var cu = Cmp(a.Upper, b.Upper);
        if (cl is null || cu is null) { decided = false; return null; }
        var (lo, loc) = cl > 0 ? (a.Lower, a.LowerClosed) : cl < 0 ? (b.Lower, b.LowerClosed) : (a.Lower, a.LowerClosed && b.LowerClosed);
        var (hi, hic) = cu < 0 ? (a.Upper, a.UpperClosed) : cu > 0 ? (b.Upper, b.UpperClosed) : (a.Upper, a.UpperClosed && b.UpperClosed);
        var c = Cmp(lo, hi);
        if (c is null) { decided = false; return null; }
        if (c > 0 || c == 0 && !(loc && hic)) return null;
        return new Image(lo, loc, hi, hic, null, null);
    }

    /// <summary>A value taken on both parts, and for a rational function the two points where it is taken.</summary>
    private static (Extended Y, ExactPoint? A, ExactPoint? B) Witness(BehaviorSource source, Partition partition, Image first, Image second, Image overlap)
    {
        if (Extended.Compare(overlap.Lower, overlap.Upper) == 0)
        {
            // The images touch at one attained value: it is taken at an end of each part.
            return (overlap.Lower, AttainedAt(source, first, overlap.Lower), AttainedAt(source, second, overlap.Lower));
        }
        var y = Inside(overlap);
        if (source is RationalSource rational)
        {
            var behavior = rational.Behavior;
            var level = behavior.Numerator.Subtract(behavior.Denominator.Scale(y));
            var roots = RationalBehavior.Roots(level, behavior.Variable).Select(r => r.Point).Where(p => !behavior.Excluded(p)).ToList();
            var a = roots.FirstOrDefault(p => first.Source is { } s ? Covers(s, p) : first.Single!.Same(p));
            var b = roots.FirstOrDefault(p => !ReferenceEquals(p, a) && (second.Source is { } s ? Covers(s, p) : second.Single!.Same(p)));
            return (Extended.Of(ExactPoint.Of(y)), a, b);
        }
        return (Extended.Of(ExactPoint.Of(y)), null, null);
    }

    private static ExactPoint? AttainedAt(BehaviorSource source, Image image, Extended value)
    {
        if (image.Single is { } single) return single;
        var i = image.Source!;
        foreach (var end in new[] { (i.Lower, i.LowerClosed), (i.Upper, i.UpperClosed) })
            if (end.Item1 is { } p && end.Item2 && source.Value(p) is { } v && Extended.Compare(v, value) == 0) return p;
        return null;
    }

    /// <summary>A rational strictly inside an image with nonempty interior.</summary>
    private static Rational Inside(Image image)
    {
        var lo = image.Lower;
        var hi = image.Upper;
        if (lo.Infinity < 0 && hi.Infinity > 0) return Rational.Zero;
        if (lo.Infinity < 0) return hi.Exact is { } h ? h.Below() : hi.Enclosure!.Lower - Rational.One;
        if (hi.Infinity > 0) return lo.Exact is { } l ? l.Above() : lo.Enclosure!.Upper + Rational.One;
        if (lo.Exact is { } a && hi.Exact is { } b) return ExactPoint.Between(a, b);
        var low = lo.Exact?.Enclosure.Upper ?? lo.Enclosure!.Upper;
        var high = hi.Exact?.Enclosure.Lower ?? hi.Enclosure!.Lower;
        return (low + high) / new Rational(2, 1);
    }
}
