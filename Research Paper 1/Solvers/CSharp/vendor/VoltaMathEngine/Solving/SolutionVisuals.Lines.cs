using System.Numerics;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Ui;

namespace VoltaMathEngine.Solving;

/// <summary>
/// Number-line pictures: fractions counted in equal parts, the solution set of an inequality, and absolute value as distance. Values come from the
/// exact evaluator, solution sets from the relation solver; the check reads every point, jump, shaded stretch and bracket back against them.
/// </summary>
public static partial class SolutionVisuals
{
    private const int LineTickLimit = 24;
    private const int FractionDenominatorLimit = 12;
    private const int LineValueLimit = 20;

    private static VisualScene? LinePicture(VisualKind kind, ExpressionNode given) => kind switch
    {
        VisualKind.FractionNumberLine => FractionLine(given),
        VisualKind.InequalityLine => InequalityLine(given),
        VisualKind.AbsoluteValue => AbsoluteDistance(given),
        _ => PlanePicture(kind, given)
    };

    private static bool LinePictureAgrees(VisualKind kind, ExpressionNode given, VisualScene scene) => kind switch
    {
        VisualKind.FractionNumberLine => ScalarAgrees(given, scene, out var expected) && FractionLineAgrees(given, scene, expected),
        VisualKind.InequalityLine => InequalityAgrees(given, scene),
        VisualKind.AbsoluteValue => AbsoluteAgrees(given, scene),
        _ => PlaneAgrees(kind, given, scene)
    };

    private static bool OnTicks(RationalLinePanel panel, Rational value)
        => value >= panel.Min && value <= panel.Max && ((value - panel.Min) / panel.Step).Denominator.IsOne;

    private static bool Within(RationalLinePanel panel, Rational value) => value >= panel.Min && value <= panel.Max;

    private static bool WellFormedLine(RationalLinePanel panel)
        => panel.Step > Rational.Zero && panel.Max > panel.Min && ((panel.Max - panel.Min) / panel.Step).Denominator.IsOne && (panel.Max - panel.Min) / panel.Step <= R(LineTickLimit)
            && panel.Points.All(p => Within(panel, p.Value))
            && panel.Jumps.All(j => Within(panel, j.From) && Within(panel, j.To))
            && panel.Rays.All(r => (r.From is not { } from || Within(panel, from)) && (r.To is not { } to || Within(panel, to)))
            && panel.Spans.All(s => Within(panel, s.From) && Within(panel, s.To));

    private static Rational Floor(Rational value) => new(BigInteger.Divide(value.Numerator - (value.Numerator.Sign < 0 ? value.Denominator - 1 : 0), value.Denominator), BigInteger.One);

    private static Rational Ceiling(Rational value) => -Floor(-value);

    private static Rational Abs(Rational value) => value < Rational.Zero ? -value : value;

    private static T? Single1<T>(IReadOnlyList<T> items) where T : class => items.Count == 1 ? items[0] : null;

    // ----- Fractions on a number line -----

    /// <summary>p/q typed with whole numbers, or a/q + b/q and a/q − b/q with the same typed denominator.</summary>
    private static bool FractionTerms(ExpressionNode given, out long denominator, out long start, out long jump)
    {
        denominator = start = jump = 0;
        static bool Part(ExpressionNode node, out long top, out long bottom)
        {
            top = bottom = 0;
            return node is BinaryExpression { Operator: "/", Left: var t, Right: var b } && PositiveInteger(t, 1000, out top) && PositiveInteger(b, FractionDenominatorLimit, out bottom) && bottom >= 2;
        }
        if (Part(given, out var p, out var q))
        {
            (denominator, start, jump) = (q, 0, p);
            return true;
        }
        if (given is not BinaryExpression { Operator: "+" or "-" } binary || !Part(binary.Left, out var a, out var q1) || !Part(binary.Right, out var b, out var q2) || q1 != q2) return false;
        (denominator, start, jump) = (q1, a, binary.Operator == "+" ? b : -b);
        return true;
    }

    private static VisualScene? FractionLine(ExpressionNode given)
    {
        if (!FractionTerms(given, out var q, out var a, out var b) || Exact(given) is not { } answer || answer < Rational.Zero) return null;
        var step = R(1) / R(q);
        var from = R(a) * step;
        var wholes = Ceiling(new[] { from, answer, Rational.One }.Max());
        if (wholes * R(q) > R(LineTickLimit)) return null;
        RationalLinePanel Line(IReadOnlyList<LinePoint> points, IReadOnlyList<LineJump> jumps) => new(Rational.Zero, wholes, step, true, points, jumps, [], []);
        var part = $"1/{q}";
        var landed = VisualNumber.Fraction(answer);
        var typed = $"{a + b}/{q}";
        var same = typed == landed ? "" : $", the same point as {landed}";
        var frames = new List<VisualFrame>
        {
            Frame($"Each whole on the line is cut into {q} equal parts, so each part is {part}.", ReadableMathFormatter.FormatSchool(given),
                Line(a == 0 ? [] : [new LinePoint(from, VisualNumber.Fraction(from))], []))
        };
        if (a == 0)
            frames.Add(Frame($"Count {b} parts of {part} from 0. You land on {typed}{same}.", $"{b}/{q} = {landed}",
                Line([new LinePoint(answer, landed, Highlight: true)], [new LineJump(Rational.Zero, answer, $"{b} × {part}")])));
        else
        {
            var count = Math.Abs(b);
            frames.Add(Frame($"Start at {a}/{q} and jump {count} {(count == 1 ? "part" : "parts")} of {part} to the {(b > 0 ? "right" : "left")}. You land on {typed}{same}.", $"{ReadableMathFormatter.FormatSchool(given)} = {landed}",
                Line([new LinePoint(from, VisualNumber.Fraction(from)), new LinePoint(answer, landed, Highlight: true)], [new LineJump(from, answer, $"{(b > 0 ? "+" : "−")} {count}/{q}")])));
        }
        return new(VisualKind.FractionNumberLine, "a fraction number line", landed, frames);
    }

    private static bool FractionLineAgrees(ExpressionNode given, VisualScene scene, Rational expected)
    {
        if (!FractionTerms(given, out var q, out var a, out var b) || PanelsOf<RationalLinePanel>(scene) is not { } panels) return false;
        var step = R(1) / R(q);
        if (panels.Any(p => !WellFormedLine(p) || p.Step != step || p.Min != Rational.Zero || !p.Max.Denominator.IsOne || p.Rays.Count > 0 || p.Points.Any(point => !OnTicks(p, point.Value)))) return false;
        var start = R(a) * step;
        if (a != 0 && !panels[0].Points.Any(p => p.Value == start)) return false;
        var last = panels[^1];
        if (last.Points.Count(static p => p.Highlight) != 1 || last.Points.Single(static p => p.Highlight).Value != expected) return false;
        // Every jump in every frame starts at the first fraction and lands on the engine's value.
        if (panels.Any(p => p.Jumps.Any(j => j.From != start || j.To != expected))) return false;
        var jump = Single1(last.Jumps);
        return jump is not null && jump.From == start && jump.To - jump.From == R(b) * step && jump.To == expected;
    }

    // ----- Inequalities -----

    private static bool IsComparison(ExpressionNode node) => node is BinaryExpression { Operator: "<" or "<=" or ">" or ">=" };

    /// <summary>Linear inequalities only: each comparison's two sides differ by a first-degree expression in the unknown.</summary>
    private static bool LinearComparisons(ExpressionNode node, string unknown) => node switch
    {
        BinaryExpression { Operator: "and" or "&&", Left: var l, Right: var r } => LinearComparisons(l, unknown) && LinearComparisons(r, unknown),
        BinaryExpression { Operator: "<" or "<=" or ">" or ">=" } c => LinearSide(new BinaryExpression("-", c.Left, c.Right), unknown, out _, out _),
        _ => false
    };

    /// <summary>The solver's solution set when it is one stretch of the line with exact rational ends, at least one of them finite.</summary>
    private static bool EngineInterval(ExpressionNode given, out string name, out Rational? lower, out bool lowerClosed, out Rational? upper, out bool upperClosed)
    {
        (name, lower, lowerClosed, upper, upperClosed) = ("", null, false, null, false);
        var shape = IsComparison(given) || (given is BinaryExpression { Operator: "and" or "&&", Left: var l, Right: var r } && IsComparison(l) && IsComparison(r));
        if (!shape || UnknownName(given) is not { } unknown || !LinearComparisons(given, unknown)) return false;
        var result = RelationSolver.Solve(new SolverRequest(given, [unknown], SolveDomain.Real));
        if (result.Status != SolveStatus.Solved || result.Solutions is not IntervalSolutionSet { Intervals: [var interval] }) return false;
        if (interval.Lower is { Rational: null } || interval.Upper is { Rational: null } || (interval.Lower is null && interval.Upper is null)) return false;
        (name, lower, lowerClosed, upper, upperClosed) = (unknown, interval.Lower?.Rational, interval.Lower is not null && interval.LowerClosed, interval.Upper?.Rational, interval.Upper is not null && interval.UpperClosed);
        return true;
    }

    private static string IntervalText(string name, Rational? lower, bool lowerClosed, Rational? upper, bool upperClosed) => (lower, upper) switch
    {
        ({ } lo, { } hi) => $"{Show(lo)} {(lowerClosed ? "≤" : "<")} {name} {(upperClosed ? "≤" : "<")} {Show(hi)}",
        ({ } lo, null) => $"{name} {(lowerClosed ? "≥" : ">")} {Show(lo)}",
        (null, { } hi) => $"{name} {(upperClosed ? "≤" : "<")} {Show(hi)}",
        _ => name
    };

    private static VisualScene? InequalityLine(ExpressionNode given)
    {
        if (!EngineInterval(given, out var name, out var lower, out var lowerClosed, out var upper, out var upperClosed)) return null;
        var bounds = new List<(Rational Value, bool Closed)>();
        if (lower is { } lo) bounds.Add((lo, lowerClosed));
        if (upper is { } hi) bounds.Add((hi, upperClosed));
        if (bounds.Any(static e => Abs(e.Value) > R(LineValueLimit))) return null;
        var min = Floor(bounds.Min(static e => e.Value)) - R(lower is null ? 5 : 2);
        var max = Ceiling(bounds.Max(static e => e.Value)) + R(upper is null ? 5 : 2);
        if (max - min > R(LineTickLimit)) return null;
        var answer = IntervalText(name, lower, lowerClosed, upper, upperClosed);
        List<LinePoint> Ends(bool highlight) => [.. bounds.Select(e => new LinePoint(e.Value, Show(e.Value), e.Closed, highlight))];
        var reasons = string.Join("; ", bounds.Select(e => e.Closed ? $"{Show(e.Value)} is a solution, so its circle is filled" : $"{Show(e.Value)} is not a solution, so its circle is left open"));
        // Only when the unknown is on one side alone with a negative coefficient does solving divide by a negative number.
        static bool Slope(ExpressionNode side, string unknown, out Rational slope) => LinearSide(side, unknown, out slope, out _);
        var flipped = given is BinaryExpression { Operator: "<" or "<=" or ">" or ">=" } comparison
            && Slope(comparison.Left, name, out var leftSlope) && Slope(comparison.Right, name, out var rightSlope)
            && ((leftSlope < Rational.Zero && rightSlope == Rational.Zero) || (rightSlope < Rational.Zero && leftSlope == Rational.Zero))
            ? " Dividing both sides by a negative number turns the inequality sign around." : "";
        var stretch = (lower, upper) switch
        {
            (null, { } top) => $"every number less than {Show(top)}; the arrow shows the solutions go on forever",
            ({ } bottom, null) => $"every number greater than {Show(bottom)}; the arrow shows the solutions go on forever",
            _ => $"every number between {Show(lower!.Value)} and {Show(upper!.Value)}"
        };
        var frames = new List<VisualFrame>
        {
            Frame($"Solving gives {answer}.{flipped} Mark the boundary: {reasons}.", ReadableMathFormatter.FormatSchool(given),
                new RationalLinePanel(min, max, Rational.One, false, Ends(false), [], [], [])),
            Frame($"Shade {stretch}. Each shaded number makes the inequality true.", answer,
                new RationalLinePanel(min, max, Rational.One, false, Ends(true), [], [new LineRay(lower, upper)], []))
        };
        return new(VisualKind.InequalityLine, "an inequality on a number line", answer, frames);
    }

    private static bool InequalityAgrees(ExpressionNode given, VisualScene scene)
    {
        if (!EngineInterval(given, out var name, out var lower, out var lowerClosed, out var upper, out var upperClosed)) return false;
        if (scene.Answer != IntervalText(name, lower, lowerClosed, upper, upperClosed) || PanelsOf<RationalLinePanel>(scene) is not { } panels) return false;
        var bounds = new List<(Rational Value, bool Closed)>();
        if (lower is { } lo) bounds.Add((lo, lowerClosed));
        if (upper is { } hi) bounds.Add((hi, upperClosed));
        foreach (var panel in panels)
        {
            if (!WellFormedLine(panel) || panel.Jumps.Count > 0 || panel.Spans.Count > 0 || panel.Rays.Count > 1 || panel.Rays.Any(r => r.From != lower || r.To != upper)) return false;
            // Every boundary is marked, filled exactly when the solver includes it, and nothing else is marked.
            if (panel.Points.Count != bounds.Count || bounds.Any(e => !panel.Points.Any(p => p.Value == e.Value && p.Filled == e.Closed))) return false;
        }
        var ray = Single1(panels[^1].Rays);
        return ray is not null && ray.From == lower && ray.To == upper;
    }

    // ----- Absolute value as distance -----

    private static bool AbsoluteOf(ExpressionNode node, out ExpressionNode inside)
    {
        inside = node;
        if (node is not FunctionExpression { Name: "abs" } function || function.Arguments.Length != 1) return false;
        inside = function.Arguments[0];
        return true;
    }

    /// <summary>|x − c| = d typed with the unknown's coefficient 1 or −1: the centre c read off the inside and the distance d evaluated exactly.</summary>
    private static bool DistanceEquation(ExpressionNode given, out string name, out Rational centre, out Rational distance)
    {
        (name, centre, distance) = ("", Rational.Zero, Rational.Zero);
        if (given is not BinaryExpression { Operator: "=", Left: var left, Right: var right }) return false;
        ExpressionNode inside;
        ExpressionNode other;
        if (AbsoluteOf(left, out var l)) (inside, other) = (l, right);
        else if (AbsoluteOf(right, out var r)) (inside, other) = (r, left);
        else return false;
        if (UnknownName(given) is not { } unknown || Exact(other) is not { } d || !LinearSide(inside, unknown, out var slope, out var constant) || Abs(slope) != Rational.One) return false;
        (name, centre, distance) = (unknown, -constant / slope, d);
        return true;
    }

    /// <summary>The relation solver's solutions in increasing order when it gives a finite set of exact rationals.</summary>
    private static List<Rational>? EngineRoots(ExpressionNode equation, string name)
    {
        var result = RelationSolver.Solve(new SolverRequest(equation, [name], SolveDomain.Real));
        if (result.Status != SolveStatus.Solved || result.Solutions is not FiniteSolutionSet set) return null;
        var roots = new List<Rational>();
        foreach (var entry in set.Entries)
        {
            if (Exact(entry.Value) is not { } value) return null;
            roots.Add(value);
        }
        return [.. roots.Distinct().Order()];
    }

    private static string RootsText(string name, IReadOnlyList<Rational> roots) => string.Join(" or ", roots.Select(r => $"{name} = {Show(r)}"));

    private static VisualScene? AbsoluteDistance(ExpressionNode given)
    {
        if (AbsoluteOf(given, out var inside))
        {
            if (Exact(inside) is not { } n || n == Rational.Zero || Abs(n) > R(LineValueLimit) || Exact(given) is not { } size) return null;
            var reach = Ceiling(Abs(n)) + R(1);
            if (R(2) * reach > R(LineTickLimit)) return null;
            var (lo, hi) = n < Rational.Zero ? (n, Rational.Zero) : (Rational.Zero, n);
            var unit = size == Rational.One ? "unit" : "units";
            var frames = new List<VisualFrame>
            {
                Frame($"Absolute value is distance from 0. Mark {Show(n)} and 0 on the line.", ReadableMathFormatter.FormatSchool(given),
                    new RationalLinePanel(-reach, reach, Rational.One, false, [new(Rational.Zero, "0"), new(n, Show(n))], [], [], [])),
                Frame($"{Show(n)} is {Show(size)} {unit} from 0, so |{Show(n)}| = {Show(size)}. A distance is never negative.", $"|{Show(n)}| = {Show(size)}",
                    new RationalLinePanel(-reach, reach, Rational.One, false, [new(Rational.Zero, "0"), new(n, Show(n), Highlight: true)], [], [], [new LineSpan(lo, hi, $"{Show(size)} {unit}")]))
            };
            return new(VisualKind.AbsoluteValue, "distance on a number line", Show(size), frames);
        }
        if (!DistanceEquation(given, out var name, out var centre, out var distance) || EngineRoots(given, name) is not { Count: > 0 } roots) return null;
        var values = roots.Append(centre).ToList();
        if (values.Any(static v => Abs(v) > R(LineValueLimit))) return null;
        var min = Floor(values.Min()) - R(1);
        var max = Ceiling(values.Max()) + R(1);
        if (max - min > R(LineTickLimit)) return null;
        var units = distance == Rational.One ? "unit" : "units";
        var answer = RootsText(name, roots);
        var described = distance == Rational.Zero
            ? $"Only {Show(centre)} itself is 0 units from {Show(centre)}, so {answer}."
            : $"Count {Show(distance)} {units} each way from {Show(centre)}: left to {Show(roots[0])} and right to {Show(roots[^1])}. So {answer}.";
        var gap = centre < Rational.Zero ? $"{name} + {Show(-centre)}" : centre == Rational.Zero ? name : $"{name} − {Show(centre)}";
        var frames2 = new List<VisualFrame>
        {
            Frame($"|{gap}| is the distance from {name} to {Show(centre)}. The equation asks for every number {Show(distance)} {units} from {Show(centre)}.", ReadableMathFormatter.FormatSchool(given),
                new RationalLinePanel(min, max, Rational.One, false, [new(centre, Show(centre))], [], [], [])),
            Frame(described, answer,
                new RationalLinePanel(min, max, Rational.One, false, [new(centre, Show(centre)), .. roots.Select(r => new LinePoint(r, $"{name} = {Show(r)}", Highlight: true))], [], [],
                    [.. roots.Where(r => r != centre).Select(r => r < centre ? new LineSpan(r, centre, Show(distance)) : new LineSpan(centre, r, Show(distance)))]))
        };
        return new(VisualKind.AbsoluteValue, "distance on a number line", answer, frames2);
    }

    private static bool AbsoluteAgrees(ExpressionNode given, VisualScene scene)
    {
        if (PanelsOf<RationalLinePanel>(scene) is not { } panels || panels.Any(static p => !WellFormedLine(p) || p.Jumps.Count > 0 || p.Rays.Count > 0)) return false;
        var last = panels[^1];
        if (AbsoluteOf(given, out var inside))
        {
            if (!ScalarAgrees(given, scene, out var expected) || Exact(inside) is not { } n) return false;
            if (!panels[0].Points.Any(p => p.Value == n) || !panels[0].Points.Any(static p => p.Value == Rational.Zero)) return false;
            // In every frame, only n may be marked as the answer and any span runs from 0 to n.
            var (lo, hi) = n < Rational.Zero ? (n, Rational.Zero) : (Rational.Zero, n);
            if (panels.Any(p => p.Points.Any(q => q.Highlight && q.Value != n) || p.Spans.Any(s => s.From != lo || s.To != hi))) return false;
            var span = Single1(last.Spans);
            return span is not null && span.To - span.From == expected && (span.From == Rational.Zero || span.To == Rational.Zero) && (span.From == n || span.To == n)
                && last.Points.Count(static p => p.Highlight) == 1 && last.Points.Single(static p => p.Highlight).Value == n;
        }
        if (!DistanceEquation(given, out var name, out var centre, out var distance) || EngineRoots(given, name) is not { Count: > 0 } roots) return false;
        if (scene.Answer != RootsText(name, roots) || !panels[0].Points.Any(p => p.Value == centre)) return false;
        // In every frame, only the solver's roots may be marked as answers and every span runs from the centre to a root.
        if (panels.Any(p => p.Points.Any(q => q.Highlight && !roots.Contains(q.Value))
            || p.Spans.Any(s => s.To - s.From != distance || !((s.From == centre && roots.Contains(s.To)) || (s.To == centre && roots.Contains(s.From)))))) return false;
        var marked = last.Points.Where(static p => p.Highlight).Select(static p => p.Value).Order().ToList();
        if (!marked.SequenceEqual(roots) || marked.Any(m => Abs(m - centre) != distance)) return false;
        return last.Spans.Count == roots.Count(r => r != centre) && last.Spans.All(s => s.To - s.From == distance && (s.From == centre || s.To == centre));
    }
}
