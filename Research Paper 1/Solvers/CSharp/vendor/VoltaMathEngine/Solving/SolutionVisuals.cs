using System.Globalization;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Ui;

namespace VoltaMathEngine.Solving;

/// <summary>
/// Turns the engine's own working for an elementary problem into a sequence of pictures. A scene is built only when the problem is small enough to
/// show without hiding anything, and only after the value the picture arrives at has been compared with the engine's. If either test fails there is
/// no scene, and the written solution stands on its own.
/// </summary>
public static partial class SolutionVisuals
{
    /// <summary>The most objects drawn for one quantity. Larger numbers are shown as place-value blocks instead of being cut off.</summary>
    public const int MaxObjects = 144;
    private const int RowLimit = 20;
    private const long LargestPlaceValue = 9999;

    public static string LabelFor(VisualKind kind) => kind switch
    {
        VisualKind.Addition => "Combine objects",
        VisualKind.Subtraction => "Take objects away",
        VisualKind.Multiplication => "Equal groups",
        VisualKind.Division => "Share equally",
        VisualKind.PlaceValue => "Place-value blocks",
        VisualKind.Fractions => "Fraction bars",
        VisualKind.UnknownQuantity => "Balance the equation",
        VisualKind.NumberLine => "Number line",
        VisualKind.OrderOfOperations => "Order of operations",
        VisualKind.TenFrames => "Ten frames",
        VisualKind.AreaModel => "Area model",
        VisualKind.FractionCircles => "Fraction circles",
        VisualKind.FractionWall => "Fraction wall",
        VisualKind.OpenNumberLine => "Open number line",
        _ when IsExtended(kind) => ExtendedLabel(kind),
        _ => kind.ToString()
    };

    /// <summary>Every visual that fits this problem and passes the checks, in a fixed order. Empty when nothing can be shown reliably.</summary>
    public static IReadOnlyList<VisualOption> Options(ExpressionNode given)
    {
        ArgumentNullException.ThrowIfNull(given);
        return [.. Enum.GetValues<VisualKind>().Where(kind => Build(kind, given) is not null).Select(static kind => new VisualOption(kind, LabelFor(kind)))];
    }

    public static VisualScene? Build(VisualKind kind, ExpressionNode given)
    {
        ArgumentNullException.ThrowIfNull(given);
        try
        {
            var scene = kind switch
            {
                VisualKind.Addition => Binary(given, "+", 1, RowLimit, Addition),
                VisualKind.Subtraction => Binary(given, "-", 1, RowLimit, Subtraction),
                VisualKind.Multiplication => Binary(given, "*", 1, 12, Multiplication),
                VisualKind.Division => Binary(given, "/", 1, 60, Division),
                VisualKind.PlaceValue => PlaceValue(given),
                VisualKind.Fractions => Fractions(given),
                VisualKind.UnknownQuantity => Unknown(given),
                VisualKind.NumberLine => Binary(given, "+", 1, RowLimit, static (a, b) => Line(a, b, true)) ?? Binary(given, "-", 1, RowLimit, static (a, b) => Line(a, b, false)),
                VisualKind.OrderOfOperations => Order(given),
                VisualKind.TenFrames => Binary(given, "+", 1, RowLimit, TenFramesAdd) ?? Binary(given, "-", 1, RowLimit, TenFramesSubtract),
                VisualKind.AreaModel => Binary(given, "*", 1, 999, AreaModel),
                VisualKind.FractionCircles => FractionCircles(given),
                VisualKind.FractionWall => FractionWall(given),
                VisualKind.OpenNumberLine => Binary(given, "+", 1, LargestPlaceValue, static (a, b) => OpenLine(a, b, true)) ?? Binary(given, "-", 1, LargestPlaceValue, static (a, b) => OpenLine(a, b, false)),
                _ when IsExtended(kind) => BuildExtended(kind, given),
                _ => null
            };
            return scene is not null && Agrees(kind, given, scene) ? scene : null;
        }
        catch (Exception error) when (error is ArithmeticException or InvalidOperationException or FormatException)
        {
            return null;
        }
    }

    private static string N(long value) => value.ToString(CultureInfo.InvariantCulture);

    private static bool Int(ExpressionNode node, out long value)
    {
        value = 0;
        return node is LiteralExpression { LiteralKind: LiteralKind.Integer, Value: var text } && long.TryParse(text, NumberStyles.None, CultureInfo.InvariantCulture, out value) && value <= 1_000_000;
    }

    private static VisualScene? Binary(ExpressionNode given, string op, long minimum, long maximumOperand, Func<long, long, VisualScene?> build)
        => given is BinaryExpression { Operator: var symbol, Left: var left, Right: var right } && symbol == op && Int(left, out var a) && Int(right, out var b) && a >= minimum && b >= minimum && a <= maximumOperand && b <= maximumOperand ? build(a, b) : null;

    /// <summary>
    /// The scene must arrive at the engine's own value: the written answer, and for every kind that draws a quantity, the quantity the picture
    /// itself shows. A picture whose blocks, counters, cells, sectors, jumps or pans disagree with the engine is rejected even when its answer
    /// text is right.
    /// </summary>
    internal static bool Agrees(VisualKind kind, ExpressionNode given, VisualScene scene)
    {
        if (scene.Frames.Count == 0 || scene.Kind != kind) return false;
        if (IsExtended(kind)) return ExtendedAgrees(kind, given, scene);
        double? engine;
        if (given is BinaryExpression { Operator: "=" }) engine = SolveValue(given);
        else engine = new NumericalEvaluator().Evaluate(given) is { IsSuccess: true, Value: { } value } ? value.ToDouble() : null;
        if (engine is not { } expected) return false;
        if (AnswerValue(scene.Answer) is not { } shown || !Same(shown, expected)) return false;
        return kind switch
        {
            VisualKind.PlaceValue => PlaceValueAgrees(scene, expected),
            VisualKind.TenFrames => TenFramesAgree(scene, expected),
            VisualKind.AreaModel => AreaModelAgrees(given, scene, expected),
            VisualKind.FractionCircles => FractionCirclesAgree(scene, expected),
            VisualKind.FractionWall => FractionWallAgrees(scene, expected),
            VisualKind.NumberLine => scene.Frames[^1].Panels.OfType<NumberLinePanel>().LastOrDefault() is { To: { } landing } && Same(landing, expected),
            VisualKind.OpenNumberLine => OpenLineAgrees(given, scene, expected),
            VisualKind.UnknownQuantity => BalanceAgrees(scene, expected),
            _ => true
        };
    }

    private static bool Same(double shown, double expected) => Math.Abs(shown - expected) <= 1e-9 * Math.Max(1, Math.Abs(expected));

    private static double BlockValue(PlaceValuePanel panel, bool net)
        => Enumerable.Range(0, Math.Min(4, panel.Counts.Count)).Sum(i => (panel.Counts[i] - (net && i < panel.Struck.Count ? panel.Struck[i] : 0)) * Math.Pow(10, i));

    /// <summary>
    /// Every trade keeps its value; every frame that redraws the whole collection keeps the value of the frame before it, except where blocks are
    /// crossed out, whose uncrossed blocks must then be what was there; and the last frame shows the engine's value.
    /// </summary>
    private static bool PlaceValueAgrees(VisualScene scene, double expected)
    {
        PlaceValuePanel? previous = null;
        foreach (var frame in scene.Frames)
        {
            foreach (var trade in frame.Panels.OfType<TradePanel>())
                if (trade.FromCount * Math.Pow(10, trade.FromColumn) != trade.ToCount * Math.Pow(10, trade.ToColumn) || Math.Abs(trade.FromColumn - trade.ToColumn) != 1) return false;
            var blocks = frame.Panels.OfType<PlaceValuePanel>().ToList();
            if (blocks.Any(static b => b.Counts.Count != 4 || b.Struck.Count != 4 || b.Counts.Any(static c => c < 0) || b.Struck.Where((s, i) => s < 0 || s > b.Counts[i]).Any())) return false;
            if (blocks.Count != 1) { previous = null; continue; }
            var current = blocks[0];
            if (previous is not null)
            {
                var struck = current.Struck.Any(static s => s > 0);
                if (!Same(struck ? BlockValue(current, false) : BlockValue(current, true), BlockValue(previous, true))) return false;
            }
            previous = current;
        }
        return scene.Frames[^1].Panels.OfType<PlaceValuePanel>().ToList() is [var last] && Same(BlockValue(last, true), expected);
    }

    private static bool TenFramesAgree(VisualScene scene, double expected)
    {
        if (scene.Frames.SelectMany(static f => f.Panels.OfType<TenFramePanel>()).Any(static p => p.Frames.Any(static f => f.Count > 10))) return false;
        var last = scene.Frames[^1].Panels.OfType<TenFramePanel>().ToList();
        return last.Count > 0 && Same(last.Sum(static p => p.Frames.Sum(static f => f.Count(static i => !i.Struck))), expected);
    }

    private static bool AreaModelAgrees(ExpressionNode given, VisualScene scene, double expected)
    {
        if (given is not BinaryExpression { Operator: "*", Left: var l, Right: var r } || !Int(l, out var a) || !Int(r, out var b)) return false;
        foreach (var panel in scene.Frames.SelectMany(static f => f.Panels.OfType<AreaModelPanel>()))
        {
            if (panel.Across.Sum() != a || panel.Down.Sum() != b || panel.Cells.Count != panel.Across.Count * panel.Down.Count) return false;
            for (var i = 0; i < panel.Cells.Count; i++)
                if (panel.Cells[i] is { } cell && cell != panel.Down[i / panel.Across.Count] * panel.Across[i % panel.Across.Count]) return false;
        }
        return scene.Frames[^1].Panels.OfType<AreaModelPanel>().ToList() is [var final] && final.Cells.All(static c => c is not null) && Same(final.Cells.Sum(static c => c!.Value), expected);
    }

    private static double CircleValue(FractionCircleGroup group) => group.Circles.Sum(static c => (double)(c.Shaded + c.Outlined) / c.Parts);

    private static bool FractionCirclesAgree(VisualScene scene, double expected)
    {
        if (scene.Frames.SelectMany(static f => f.Panels.OfType<FractionCirclesPanel>()).SelectMany(static p => p.Groups).SelectMany(static g => g.Circles)
            .Any(static c => c.Parts < 1 || c.Shaded < 0 || c.Outlined < 0 || c.Struck < 0 || c.Shaded + c.Outlined + c.Struck > c.Parts)) return false;
        return scene.Frames[^1].Panels.OfType<FractionCirclesPanel>().ToList() is [{ Groups: [var answer] }] && AnswerValue(answer.Caption) is { } caption
            && Same(caption, expected) && Same(CircleValue(answer), expected);
    }

    private static bool FractionWallAgrees(VisualScene scene, double expected)
    {
        foreach (var panel in scene.Frames.SelectMany(static f => f.Panels.OfType<FractionWallPanel>()))
            if (panel.Rows.Any(static r => r.Parts < 1 || r.Shaded < 0 || r.Outlined < 0 || r.Struck < 0 || r.Shaded + r.Outlined + r.Struck > r.Parts) || panel.Marks.Any(static m => m.Bottom < 1 || m.Top < 0 || m.Top > m.Bottom)) return false;
        return scene.Frames[^1].Panels.OfType<FractionWallPanel>().ToList() is [{ Rows: [.., var row] }] && Same((double)(row.Shaded + row.Outlined) / row.Parts, expected);
    }

    private static bool OpenLineAgrees(ExpressionNode given, VisualScene scene, double expected)
    {
        if (given is not BinaryExpression { Left: var l } || !Int(l, out var start)) return false;
        var panels = scene.Frames.SelectMany(static f => f.Panels.OfType<OpenNumberLinePanel>()).ToList();
        if (panels.Count == 0 || panels.Any(p => p.Start != start)) return false;
        // A planned run sets the scale every frame is drawn to, so it must be the run that reaches the engine's value and every frame's jumps must
        // be its beginning; otherwise a frame could be drawn to a scale that does not match what it shows.
        foreach (var panel in panels)
            if (panel.Planned is { } planned && (panel.Jumps.Count > planned.Count || !panel.Jumps.SequenceEqual(planned.Take(panel.Jumps.Count)) || !Same(start + planned.Sum(), expected))) return false;
        var final = scene.Frames[^1].Panels.OfType<OpenNumberLinePanel>().LastOrDefault();
        return final is not null && Same(final.Start + final.Jumps.Sum(), expected);
    }

    /// <summary>Weight of one pan with the unknown set to the engine's solution. Struck items have been lifted off; a negative item weighs −1.</summary>
    private static double PanWeight(IEnumerable<VisualGroup> pan, double unknown)
        => pan.SelectMany(static g => g.Items).Where(static i => !i.Struck).Sum(i => i.Label is not null ? unknown : i.Tone == 2 ? -1 : 1);

    /// <summary>
    /// Every balance must hang as its pans weigh when the unknown is the engine's own solution: level only when they are equal, and lower on the
    /// heavier side. The last balance has the unknown alone on the left against the engine's value.
    /// </summary>
    private static bool BalanceAgrees(VisualScene scene, double expected)
    {
        var balances = scene.Frames.SelectMany(static f => f.Panels.OfType<BalancePanel>()).ToList();
        if (balances.Count == 0) return false;
        foreach (var balance in balances)
        {
            var left = PanWeight(balance.Left, expected);
            var right = PanWeight(balance.Right, expected);
            var heavier = Same(left, right) ? 0 : left > right ? -1 : 1;
            if (balance.Tilt != heavier) return false;
        }
        var final = scene.Frames[^1].Panels.OfType<BalancePanel>().LastOrDefault();
        return final is not null && final.Left.SelectMany(static g => g.Items).Where(static i => !i.Struck).ToList() is [{ Label: not null }]
            && final.Right.SelectMany(static g => g.Items).All(static i => i.Label is null) && Same(PanWeight(final.Right, expected), expected);
    }

    private static double? AnswerValue(string answer)
    {
        var text = answer.Replace("−", "-", StringComparison.Ordinal);
        var parts = text.Split('/');
        if (parts.Length == 2 && double.TryParse(parts[0], NumberStyles.Float, CultureInfo.InvariantCulture, out var top) && double.TryParse(parts[1], NumberStyles.Float, CultureInfo.InvariantCulture, out var bottom) && bottom != 0) return top / bottom;
        return double.TryParse(text, NumberStyles.Float, CultureInfo.InvariantCulture, out var number) ? number : null;
    }

    private static double? SolveValue(ExpressionNode equation)
    {
        var name = VariableName(equation);
        if (name is null) return null;
        var result = VoltaMathEngine.Solving.RelationSolver.Solve(new SolverRequest(equation, [name], SolveDomain.Real));
        return result.Status == SolveStatus.Solved && result.Solutions is FiniteSolutionSet { Entries.Length: 1 } set && set.Entries[0].Value is LiteralExpression { LiteralKind: LiteralKind.Integer, Value: var text }
            && long.TryParse(text, NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture, out var number) ? number : null;
    }

    private static string? VariableName(ExpressionNode equation)
        => equation is BinaryExpression ? Symbols(equation).FirstOrDefault() : null;

    private static IEnumerable<string> Symbols(ExpressionNode node)
    {
        if (node is SymbolExpression symbol) yield return symbol.Name;
        foreach (var child in node.Children)
            foreach (var inner in Symbols(child)) yield return inner;
    }

    private static VisualFrame Frame(string description, string equation, params VisualPanel[] panels) => new(description, equation, panels);

    private static ItemsPanel Row(params VisualGroup[] groups) => new(groups);

    // ----- Addition and subtraction with objects -----

    private static VisualScene? Addition(long a, long b)
    {
        if (a + b > RowLimit) return null;
        var sum = a + b;
        return new(VisualKind.Addition, "combining objects", N(sum),
        [
            Frame($"Start with {a} filled objects.", N(a), Row(VisualGroup.Of((int)a))),
            Frame($"Bring in {b} more objects, drawn as outlines so they can be told apart from the first {a}.", $"{a} + {b}", Row(VisualGroup.Of((int)a), VisualGroup.Sign("+"), VisualGroup.Of((int)b, 1))),
            Frame($"Put the two collections together and count them: {sum} objects in all.", $"{a} + {b} = {sum}", new ItemsPanel([new([.. VisualGroup.Of((int)a).Items, .. VisualGroup.Of((int)b, 1).Items])], "= " + N(sum)))
        ]);
    }

    private static VisualScene? Subtraction(long a, long b)
    {
        if (b > a) return null;
        var left = a - b;
        return new(VisualKind.Subtraction, "taking objects away", N(left),
        [
            Frame($"Start with {a} objects.", N(a), Row(VisualGroup.Of((int)a))),
            Frame($"Cross out {b} of them. The crossed-out ones are being taken away.", $"{a} − {b}", Row(VisualGroup.Of((int)a, struck: (int)b))),
            Frame($"Count what is left: {left} objects remain and {b} were taken away.", $"{a} − {b} = {left}", new ItemsPanel([VisualGroup.Of((int)left)], N(left) + " left, " + N(b) + " taken away"))
        ]);
    }

    // ----- Multiplication and division -----

    private static VisualScene? Multiplication(long a, long b)
    {
        var product = a * b;
        if (product > MaxObjects) return null;
        var frames = new List<VisualFrame>();
        for (var k = 1; k <= a; k++)
        {
            var rows = Enumerable.Range(1, k).Select(j => (VisualPanel)new ItemsPanel([VisualGroup.Of((int)b, boxed: true)], N(j * b))).ToArray();
            frames.Add(Frame(k == 1 ? $"Make a group of {b}. The running total is {b}." : $"Add another group of {b}. There are now {k} groups and the running total is {k * b}.",
                string.Join(" + ", Enumerable.Repeat(N(b), k)) + (k == a ? " = " + N(product) : ""), rows));
        }
        var array = Enumerable.Range(0, (int)a).Select(_ => (VisualPanel)new ItemsPanel([VisualGroup.Of((int)b)])).ToArray();
        frames.Add(Frame($"Line the groups up as an array of {a} rows with {b} in each row: {a} × {b} = {product}. Turned around, {b} × {a} is also {product}.", $"{a} × {b} = {product}", array));
        return new(VisualKind.Multiplication, "equal groups and an array", N(product), frames);
    }

    private static VisualScene? Division(long a, long b)
    {
        if (b < 2 || b > 12 || a < b) return null;
        var quotient = a / b;
        var remainder = a % b;
        if (quotient > 12) return null;
        var frames = new List<VisualFrame> { Frame($"Start with {a} objects to share equally among {b} groups.", $"{a} ÷ {b}", Row(VisualGroup.Of((int)a))) };
        for (var round = 1; round <= quotient; round++)
        {
            var left = a - round * b;
            var panels = new List<VisualPanel> { new ItemsPanel([.. Enumerable.Range(0, (int)b).Select(_ => VisualGroup.Of(round, boxed: true))]) };
            if (left > 0) panels.Add(new ItemsPanel([VisualGroup.Of((int)left, 1)], "still to share"));
            frames.Add(Frame($"Round {round}: give one object to each of the {b} groups. Every group now has {round} and {left} objects are left to share.", $"{a} ÷ {b}", [.. panels]));
        }
        var tail = remainder == 0 ? $"Nothing is left over, so each group has {quotient}." : $"Only {remainder} are left, which is fewer than {b}, so stop. Each group has {quotient} and {remainder} are left over as the remainder.";
        var finalPanels = new List<VisualPanel> { new ItemsPanel([.. Enumerable.Range(0, (int)b).Select(_ => VisualGroup.Of((int)quotient, boxed: true))]) };
        if (remainder > 0) finalPanels.Add(new ItemsPanel([VisualGroup.Of((int)remainder, 1)], "remainder"));
        frames.Add(Frame(tail + $" Another way to see it: take away groups of {b} from {a}, {quotient} times.", remainder == 0 ? $"{a} ÷ {b} = {quotient}" : $"{a} ÷ {b} = {quotient} R{remainder}", [.. finalPanels]));
        var exact = remainder == 0 ? N(quotient) : N(a) + "/" + N(b);
        return new(VisualKind.Division, "sharing equally", exact, frames);
    }

    // ----- Number line -----

    private static VisualScene? Line(long a, long b, bool add)
    {
        var end = add ? a + b : a - b;
        if (end < 0 || Math.Max(a, end) > RowLimit) return null;
        var max = Math.Max(a, end) <= 10 ? 10 : RowLimit;
        var sign = add ? "+" : "−";
        var jump = sign + N(b);
        return new(VisualKind.NumberLine, "a number line", N(end),
        [
            Frame($"Start at {a} on the number line.", N(a), new NumberLinePanel(0, (int)max, (int)a, null, null)),
            Frame($"Hop {(add ? "forward" : "back")} {b} spaces, one for each unit of {b}.", $"{a} {sign} {b}", new NumberLinePanel(0, (int)max, (int)a, (int)end, jump)),
            Frame($"You land on {end}.", $"{a} {sign} {b} = {end}", new NumberLinePanel(0, (int)max, (int)a, (int)end, jump))
        ]);
    }

    // ----- Ten frames -----

    /// <summary>Fills five-by-two frames from the top-left, ten counters to a frame, using as many frames as the largest collection needs.</summary>
    private static TenFramePanel TenFrames(IReadOnlyList<VisualItem> counters, int frames, string? trailing = null)
        => new([.. Enumerable.Range(0, frames).Select(f => (IReadOnlyList<VisualItem>)[.. counters.Skip(10 * f).Take(10)])], trailing);

    private static VisualScene? TenFramesAdd(long a, long b)
    {
        var sum = a + b;
        if (sum > RowLimit) return null;
        var frames = sum > 10 ? 2 : 1;
        var first = VisualGroup.Of((int)a).Items;
        var all = (IReadOnlyList<VisualItem>)[.. first, .. VisualGroup.Of((int)b, 1).Items];
        var fill = a < 10 && sum > 10
            ? $"Put {b} outlined counters in next. {10 - a} of them fill the first frame to make ten, and the other {sum - 10} start the second frame."
            : $"Put {b} outlined counters in after them.";
        var total = sum > 10 ? $"One full frame is 10 and the second frame has {sum - 10}, so there are 10 + {sum - 10} = {sum} counters." : $"Count the counters: there are {sum}.";
        return new(VisualKind.TenFrames, "ten frames", N(sum),
        [
            Frame($"Put {a} filled counters in the ten frame{(frames > 1 ? "s" : "")}, filling the top row first.", N(a), TenFrames(first, frames)),
            Frame(fill, $"{a} + {b}", TenFrames(all, frames)),
            Frame(total, sum > 10 ? $"{a} + {b} = 10 + {sum - 10} = {sum}" : $"{a} + {b} = {sum}", TenFrames(all, frames, "= " + N(sum)))
        ]);
    }

    private static VisualScene? TenFramesSubtract(long a, long b)
    {
        if (b > a) return null;
        var left = a - b;
        var frames = a > 10 ? 2 : 1;
        return new(VisualKind.TenFrames, "ten frames", N(left),
        [
            Frame($"Put {a} counters in the ten frame{(frames > 1 ? "s" : "")}, filling the top row first.", N(a), TenFrames(VisualGroup.Of((int)a).Items, frames)),
            Frame($"Cross out {b} counters, starting from the last one. The crossed-out counters are being taken away.", $"{a} − {b}", TenFrames(VisualGroup.Of((int)a, struck: (int)b).Items, frames)),
            Frame($"Count the counters that are left: {left}.", $"{a} − {b} = {left}", TenFrames(VisualGroup.Of((int)left).Items, frames, "= " + N(left)))
        ]);
    }

    // ----- Area model -----

    /// <summary>A whole number split into the values of its non-zero digits, largest first: 203 becomes 200 and 3.</summary>
    private static List<long> PlaceParts(long value)
        => [.. Enumerable.Range(0, 4).Reverse().Select(i => Digits(value)[i] * (long)Math.Pow(10, i)).Where(static part => part > 0)];

    private static VisualScene? AreaModel(long a, long b)
    {
        if (Math.Max(a, b) < 10) return null;
        var across = PlaceParts(a);
        var down = PlaceParts(b);
        var count = across.Count * down.Count;
        if (count is < 2 or > 9) return null;
        var product = a * b;
        var cells = new long?[count];
        var frames = new List<VisualFrame>
        {
            Frame($"Draw a rectangle {a} across and {b} down. Split {a} into {string.Join(" + ", across.Select(N))} and {b} into {string.Join(" + ", down.Select(N))} by place value, which cuts the rectangle into {count} smaller rectangles.",
                $"{a} × {b} = ({string.Join(" + ", across.Select(N))}) × ({string.Join(" + ", down.Select(N))})", new AreaModelPanel(across, down, [.. cells]))
        };
        for (var i = 0; i < count; i++)
        {
            var row = down[i / across.Count];
            var column = across[i % across.Count];
            cells[i] = row * column;
            frames.Add(Frame($"The rectangle {column} across and {row} down has an area of {column} × {row} = {row * column}.", $"{column} × {row} = {row * column}", new AreaModelPanel(across, down, [.. cells])));
        }
        var parts = string.Join(" + ", cells.Select(static c => N(c!.Value)));
        frames.Add(Frame($"Add the areas of the smaller rectangles to get the area of the whole one: {parts} = {product}.", $"{a} × {b} = {parts} = {product}", new AreaModelPanel(across, down, [.. cells])));
        return new(VisualKind.AreaModel, "an area model", N(product), frames);
    }

    // ----- Fraction circles and the fraction wall -----

    /// <summary>The working both fraction pictures share: the operands, their common denominator, the combined count and the simplest form.</summary>
    private sealed record FractionWork(long P, long Q, long R, long S, bool Add, long Common, long Left, long Right, long Numerator, long Top, long Bottom)
    {
        public string Sign => Add ? "+" : "−";
        public string Given => $"{P}/{Q} {Sign} {R}/{S}";
        public string Answer => Bottom == 1 ? N(Top) : $"{Top}/{Bottom}";
    }

    private static FractionWork? Work(ExpressionNode given)
    {
        if (given is not BinaryExpression { Operator: "+" or "-" } binary || !Fraction(binary.Left, out var p, out var q) || !Fraction(binary.Right, out var r, out var s)) return null;
        var add = binary.Operator == "+";
        var common = q / Gcd(q, s) * s;
        if (common > 24) return null;
        var left = p * common / q;
        var right = r * common / s;
        if (!add && left < right) return null;
        var numerator = add ? left + right : left - right;
        var divisor = Gcd(numerator == 0 ? common : numerator, common);
        return new(p, q, r, s, add, common, left, right, numerator, numerator / divisor, common / divisor);
    }

    /// <summary>Whole circles for each full one, then a part-filled circle, all cut into the same number of parts.</summary>
    private static List<FractionCircle> Circles(long parts, long shaded, long outlined)
    {
        var circles = new List<FractionCircle>();
        var total = shaded + outlined;
        for (long start = 0; start < Math.Max(total, 1); start += parts)
        {
            var inShaded = Math.Clamp(shaded - start, 0, parts);
            var inOutlined = Math.Clamp(total - start, 0, parts) - inShaded;
            circles.Add(new FractionCircle((int)parts, (int)inShaded, (int)inOutlined));
        }
        return circles;
    }

    private static VisualScene? FractionCircles(ExpressionNode given)
    {
        if (Work(given) is not { } w) return null;
        var frames = new List<VisualFrame>
        {
            Frame($"Show {w.P}/{w.Q} as a circle cut into {w.Q} equal parts with {w.P} shaded, and {w.R}/{w.S} as a circle cut into {w.S} equal parts with {w.R} outlined and dotted.", w.Given,
                new FractionCirclesPanel([new(Circles(w.Q, w.P, 0), $"{w.P}/{w.Q}"), new(Circles(w.S, 0, w.R), $"{w.R}/{w.S}", w.Sign)]))
        };
        if (w.Q != w.S)
            frames.Add(Frame($"Cut both circles into {w.Common} equal parts so the parts are the same size: {w.P}/{w.Q} = {w.Left}/{w.Common} and {w.R}/{w.S} = {w.Right}/{w.Common}.", $"{w.Left}/{w.Common} {w.Sign} {w.Right}/{w.Common}",
                new FractionCirclesPanel([new(Circles(w.Common, w.Left, 0), $"{w.Left}/{w.Common}"), new(Circles(w.Common, 0, w.Right), $"{w.Right}/{w.Common}", w.Sign)])));
        if (w.Add)
            frames.Add(Frame(w.Numerator > w.Common
                    ? $"Put the parts together: {w.Left} shaded and {w.Right} dotted parts make {w.Numerator} parts. That fills one whole circle of {w.Common} and {w.Numerator - w.Common} more parts of the next, which is {w.Numerator}/{w.Common}."
                    : $"Put the parts together: {w.Left} shaded and {w.Right} dotted parts make {w.Numerator} of the {w.Common} parts, which is {w.Numerator}/{w.Common}.",
                $"{w.Given} = {w.Numerator}/{w.Common}", new FractionCirclesPanel([new(Circles(w.Common, w.Left, w.Right), $"{w.Numerator}/{w.Common}")])));
        else
            frames.Add(Frame($"Take {w.Right} of the {w.Left} shaded parts away. {w.Numerator} of the {w.Common} parts are left, which is {w.Numerator}/{w.Common}.", $"{w.Given} = {w.Numerator}/{w.Common}",
                new FractionCirclesPanel([new([new FractionCircle((int)w.Common, (int)w.Numerator, 0, (int)w.Right)], $"{w.Numerator}/{w.Common}")])));
        var simplified = w.Common != w.Bottom ? $"Join the parts into larger equal parts: {w.Numerator}/{w.Common} is the same amount as {w.Answer}." : $"{w.Numerator}/{w.Common} is already in its simplest form.";
        var mixed = w.Top > w.Bottom && w.Bottom > 1 ? $" That is {w.Top / w.Bottom} whole and {w.Top % w.Bottom}/{w.Bottom}." : "";
        frames.Add(Frame(simplified + mixed + $" The answer is {w.Answer}.", $"{w.Given} = {w.Answer}", new FractionCirclesPanel([new(Circles(w.Bottom, w.Top, 0), w.Answer)])));
        return new(VisualKind.FractionCircles, "fraction circles", w.Answer, frames);
    }

    private static FractionMark Mark(long top, long bottom)
    {
        var divisor = Gcd(top == 0 ? bottom : top, bottom);
        return new(top / divisor, bottom / divisor);
    }

    private static VisualScene? FractionWall(ExpressionNode given)
    {
        if (Work(given) is not { } w || w.Numerator > w.Common) return null;
        FractionWallRow whole = new(1, 0, 0, 0, "1");
        FractionWallRow first = new((int)w.Q, (int)w.P, 0, 0, $"{w.P}/{w.Q}");
        FractionWallRow second = new((int)w.S, 0, (int)w.R, 0, $"{w.R}/{w.S}");
        var combined = w.Add
            ? new FractionWallRow((int)w.Common, (int)w.Left, (int)w.Right, 0, $"{w.Numerator}/{w.Common}")
            : new FractionWallRow((int)w.Common, (int)w.Numerator, 0, (int)w.Right, $"{w.Numerator}/{w.Common}");
        FractionWallRow answer = new((int)w.Bottom, (int)w.Top, 0, 0, w.Answer);
        var marks = new List<FractionMark> { Mark(w.P, w.Q) };
        var frames = new List<VisualFrame>
        {
            Frame($"Every row of the wall is one whole. The row cut into {w.Q} equal parts shows {w.P}/{w.Q} shaded, and the row cut into {w.S} equal parts shows {w.R}/{w.S} outlined and dotted.", w.Given,
                new FractionWallPanel([whole, first, second], [.. marks]))
        };
        marks.Add(Mark(w.Numerator, w.Common));
        frames.Add(Frame(w.Add
                ? $"In the row of {w.Common} equal parts, {w.P}/{w.Q} lines up with {w.Left}/{w.Common} and {w.R}/{w.S} with {w.Right}/{w.Common}. Together they reach {w.Numerator}/{w.Common}."
                : $"In the row of {w.Common} equal parts, {w.P}/{w.Q} lines up with {w.Left}/{w.Common} and {w.R}/{w.S} with {w.Right}/{w.Common}. Taking {w.Right} parts away leaves {w.Numerator}/{w.Common}.",
            $"{w.Given} = {w.Numerator}/{w.Common}", new FractionWallPanel([whole, first, second, combined], [.. marks])));
        frames.Add(Frame(w.Common != w.Bottom ? $"{w.Numerator}/{w.Common} lines up exactly with {w.Answer} on the wall, so they are equal. The answer is {w.Answer}." : $"The answer is {w.Answer}.",
            $"{w.Given} = {w.Answer}", new FractionWallPanel([whole, first, second, combined, answer], [.. marks])));
        return new(VisualKind.FractionWall, "a fraction wall", w.Answer, frames);
    }

    // ----- Open number line -----

    /// <summary>
    /// The jumps that add or take away <paramref name="b"/> by place value: one jump for each thousand, hundred and ten while there are at most
    /// nine of them, otherwise one jump for each place, and the ones in a single jump.
    /// </summary>
    private static List<long> Jumps(long b)
    {
        var digits = Digits(b);
        var unitJumps = digits[1] + digits[2] + digits[3] <= 9;
        var jumps = new List<long>();
        for (var place = 3; place >= 1; place--)
        {
            var size = (long)Math.Pow(10, place);
            if (unitJumps) jumps.AddRange(Enumerable.Repeat(size, digits[place]));
            else if (digits[place] > 0) jumps.Add(digits[place] * size);
        }
        if (digits[0] > 0) jumps.Add(digits[0]);
        return jumps;
    }

    private static VisualScene? OpenLine(long a, long b, bool add)
    {
        if (b < 10) return null;
        var end = add ? a + b : a - b;
        if (end < 0 || end > LargestPlaceValue) return null;
        var sizes = Jumps(b);
        var jumps = sizes.Select(j => add ? j : -j).ToList();
        var sign = add ? "+" : "−";
        var frames = new List<VisualFrame>
        {
            Frame($"Start at {a}. Break {b} into the jumps {string.Join(", ", sizes.Select(N))}.", $"{a} {sign} {b}", new OpenNumberLinePanel(a, [], jumps))
        };
        var at = a;
        var chain = N(a);
        for (var i = 0; i < jumps.Count; i++)
        {
            at += jumps[i];
            chain += $" {sign} {N(sizes[i])}";
            frames.Add(Frame($"Jump {(add ? "forward" : "back")} {sizes[i]} to {at}.", $"{chain} = {at}", new OpenNumberLinePanel(a, [.. jumps.Take(i + 1)], jumps)));
        }
        frames.Add(Frame($"The jumps add up to {b}, and you land on {end}.", $"{a} {sign} {b} = {end}", new OpenNumberLinePanel(a, jumps, jumps)));
        return new(VisualKind.OpenNumberLine, "an open number line", N(end), frames);
    }

    // ----- Place value -----

    private static readonly string[] Unit = ["one", "ten", "hundred", "thousand"];
    private static readonly string[] Units = ["ones", "tens", "hundreds", "thousands"];

    private static int[] Digits(long value) => [.. Enumerable.Range(0, 4).Select(i => (int)(value / (long)Math.Pow(10, i) % 10))];

    private static string Spoken(IReadOnlyList<int> counts)
    {
        var parts = Enumerable.Range(0, 4).Reverse().Where(i => counts[i] > 0).Select(i => N(counts[i]) + " " + (counts[i] == 1 ? Unit[i] : Units[i])).ToList();
        return parts.Count == 0 ? "nothing" : string.Join(" and ", parts);
    }

    private static IReadOnlyList<string> Vertical(string op, long top, long bottom, IReadOnlyList<int> topCells, string[] carries, string[] result)
    {
        var columns = Math.Max(Math.Max(N(top).Length, N(bottom).Length), result.Length);
        columns = Math.Max(columns, 2);
        string Cells(Func<int, string> cell) => string.Concat(Enumerable.Range(0, columns).Reverse().Select(i => cell(i).PadLeft(3)));
        string Present(long number, int i) => i < N(number).Length ? N(Digits(number)[i]) : "";
        var lines = new List<string>();
        if (op == "+") lines.Add("  " + Cells(i => i < carries.Length ? carries[i] ?? "" : ""));
        lines.Add("  " + Cells(i => op == "−" && i < N(top).Length ? N(topCells[i]) : Present(top, i)));
        lines.Add(op + " " + Cells(i => Present(bottom, i)));
        lines.Add("  " + new string('─', 3 * columns));
        lines.Add("  " + Cells(i => i < result.Length ? result[i] : ""));
        return lines;
    }

    private static VisualScene? PlaceValue(ExpressionNode given)
    {
        if (given is not BinaryExpression { Operator: "+" or "-" } binary || !Int(binary.Left, out var a) || !Int(binary.Right, out var b) || a > LargestPlaceValue || b > LargestPlaceValue || b < 1) return null;
        return binary.Operator == "+" ? PlaceValueAdd(a, b) : PlaceValueSubtract(a, b);
    }

    private static PlaceValuePanel Blocks(string label, IReadOnlyList<int> counts, long top, long bottom, string op, string[] carries, string[] result, IReadOnlyList<int>? struck = null)
        => new(label, [.. counts], struck ?? [0, 0, 0, 0], Vertical(op, top, bottom, counts, carries, result));

    private static VisualScene? PlaceValueAdd(long a, long b)
    {
        var sum = a + b;
        if (sum > LargestPlaceValue || (a < 10 && b < 10 && sum < 10)) return null;
        var digitsA = Digits(a);
        var digitsB = Digits(b);
        var counts = Enumerable.Range(0, 4).Select(i => digitsA[i] + digitsB[i]).ToArray();
        var carries = new string[4];
        var written = N(sum).Reverse().Select(static c => c.ToString()).ToArray();
        string[] Revealed(int upTo) => [.. Enumerable.Range(0, written.Length).Select(i => i <= upTo ? written[i] : "")];
        var empty = Revealed(-1);
        var eq = $"{a} + {b}";
        var frames = new List<VisualFrame>
        {
            Frame($"Show {a} as base-ten blocks: {Spoken(digitsA)}.", N(a), Blocks(N(a), digitsA, a, b, "+", carries, empty)),
            Frame($"Show {b} as blocks too, drawn hollow: {Spoken(digitsB)}.", eq, Blocks(N(a), digitsA, a, b, "+", carries, empty), Blocks(N(b), digitsB, a, b, "+", carries, empty) with { Hollow = true }),
            Frame($"Put the blocks together without regrouping yet: {Spoken(counts)}.", eq, Blocks("together", counts, a, b, "+", carries, empty))
        };
        for (var column = 0; column < 3; column++)
        {
            if (counts[column] < 10) continue;
            counts[column] -= 10;
            counts[column + 1] += 1;
            carries[column + 1] = "1";
            frames.Add(Frame($"There are 10 or more {Units[column]}, so regroup 10 {Units[column]} into 1 {Unit[column + 1]}. Now there are {Spoken(counts)}.", eq, new TradePanel(column, 10, column + 1, 1), Blocks("regrouped", counts, a, b, "+", carries, Revealed(column))));
        }
        frames.Add(Frame($"Count the blocks: {Spoken(counts)}, which is {sum}. The written column addition shows the same regrouping.", $"{a} + {b} = {sum}", Blocks(N(sum), counts, a, b, "+", carries, Revealed(9))));
        return new(VisualKind.PlaceValue, "base-ten blocks with carrying", N(sum), frames);
    }

    private static VisualScene? PlaceValueSubtract(long a, long b)
    {
        if (a < 10 || b > a) return null;
        var difference = a - b;
        var counts = Digits(a);
        var take = Digits(b);
        var written = N(difference).Reverse().Select(static c => c.ToString()).ToArray();
        string[] Revealed(bool show) => show ? written : [];
        var eq = $"{a} − {b}";
        var frames = new List<VisualFrame>
        {
            Frame($"Show {a} as base-ten blocks: {Spoken(counts)}.", N(a), Blocks(N(a), counts, a, b, "−", [], Revealed(false))),
            Frame($"To take away {b}, take away {Spoken(take)}.", eq, Blocks(N(a), counts, a, b, "−", [], Revealed(false)), Blocks("take away " + N(b), take, a, b, "−", [], Revealed(false)))
        };
        for (var column = 0; column < 3; column++)
        {
            if (counts[column] >= take[column]) continue;
            var donor = Enumerable.Range(column + 1, 3 - column).FirstOrDefault(i => counts[i] > 0, -1);
            if (donor < 0) return null;
            for (var j = donor; j > column; j--)
            {
                counts[j] -= 1;
                counts[j - 1] += 10;
                frames.Add(Frame($"There are not enough {Units[column]} to take away {take[column]}, so regroup 1 {Unit[j]} into 10 {Units[j - 1]}. Now there are {Spoken(counts)}.", eq, new TradePanel(j, 1, j - 1, 10), Blocks("regrouped", counts, a, b, "−", [], Revealed(false))));
            }
        }
        frames.Add(Frame($"Take away {b}: cross out {Spoken(take)}.", eq, Blocks(N(a), counts, a, b, "−", [], Revealed(false), take)));
        var remaining = Enumerable.Range(0, 4).Select(i => counts[i] - take[i]).ToArray();
        frames.Add(Frame($"What is left is {Spoken(remaining)}, which is {difference}.", $"{a} − {b} = {difference}", Blocks(N(difference), remaining, a, b, "−", [], Revealed(true))));
        return new(VisualKind.PlaceValue, "base-ten blocks with regrouping", N(difference), frames);
    }

    // ----- Fractions -----

    private static bool Fraction(ExpressionNode node, out long top, out long bottom)
    {
        top = bottom = 0;
        return node is BinaryExpression { Operator: "/", Left: var l, Right: var r } && Int(l, out top) && Int(r, out bottom) && bottom is >= 2 and <= 12 && top >= 1 && top <= bottom;
    }

    private static long Gcd(long a, long b) => b == 0 ? a : Gcd(b, a % b);

    private static VisualScene? Fractions(ExpressionNode given)
    {
        if (given is not BinaryExpression { Operator: "+" or "-" } binary || !Fraction(binary.Left, out var p, out var q) || !Fraction(binary.Right, out var r, out var s)) return null;
        var add = binary.Operator == "+";
        var common = q / Gcd(q, s) * s;
        if (common > 24) return null;
        var left = p * common / q;
        var right = r * common / s;
        if (!add && left < right) return null;
        var numerator = add ? left + right : left - right;
        var divisor = Gcd(numerator == 0 ? common : numerator, common);
        var topFinal = numerator / divisor;
        var bottomFinal = common / divisor;
        var sign = add ? "+" : "−";
        var eq = $"{p}/{q} {sign} {r}/{s}";
        var frames = new List<VisualFrame>
        {
            Frame($"Show {p}/{q} as a bar cut into {q} equal parts with {p} shaded, and {r}/{s} as a bar cut into {s} equal parts with {r} outlined and dotted.", eq,
                new FractionBarPanel($"{p}/{q}", (int)q, (int)p, 0, 0, $"{p}/{q}"), new FractionBarPanel($"{r}/{s}", (int)s, 0, (int)r, 0, $"{r}/{s}"))
        };
        if (q != s)
            frames.Add(Frame($"Cut both bars into {common} equal pieces so they can be compared: {p}/{q} = {left}/{common} and {r}/{s} = {right}/{common}.", eq,
                new FractionBarPanel($"{left}/{common}", (int)common, (int)left, 0, 0, $"{left}/{common}"), new FractionBarPanel($"{right}/{common}", (int)common, 0, (int)right, 0, $"{right}/{common}")));
        if (add)
        {
            var bars = new List<VisualPanel>();
            long shadedLeft = left, outlinedLeft = right;
            var first = Math.Min(common, shadedLeft + outlinedLeft);
            bars.Add(new FractionBarPanel("together", (int)common, (int)shadedLeft, (int)(first - shadedLeft), 0, $"{Math.Min(numerator, common)}/{common}"));
            if (numerator > common) bars.Add(new FractionBarPanel("more", (int)common, 0, (int)(numerator - common), 0, $"{numerator - common}/{common}"));
            frames.Add(Frame($"Slide the pieces together: {left} shaded and {right} dotted pieces make {numerator} of the {common} equal pieces, which is {numerator}/{common}.", eq, [.. bars]));
        }
        else frames.Add(Frame($"Take {right} of the {left} shaded pieces away. {left - right} of the {common} pieces are left, which is {numerator}/{common}.", eq,
            new FractionBarPanel("left", (int)common, (int)(left - right), 0, (int)right, $"{numerator}/{common}")));
        var answer = bottomFinal == 1 ? N(topFinal) : $"{topFinal}/{bottomFinal}";
        var mixed = topFinal > bottomFinal && bottomFinal > 1 ? $" As a mixed number that is {topFinal / bottomFinal} and {topFinal % bottomFinal}/{bottomFinal}." : "";
        var simplified = divisor > 1 ? $"Group the pieces: {numerator}/{common} simplifies to {answer}." : $"{numerator}/{common} cannot be simplified.";
        var finalBars = new List<VisualPanel> { new FractionBarPanel("answer", (int)bottomFinal, (int)Math.Min(topFinal, bottomFinal), 0, 0, answer) };
        if (topFinal > bottomFinal) finalBars.Add(new FractionBarPanel("more", (int)bottomFinal, (int)(topFinal - bottomFinal), 0, 0, $"{topFinal - bottomFinal}/{bottomFinal}"));
        frames.Add(Frame(simplified + mixed + $" The answer is {answer}.", $"{eq} = {answer}", [.. finalBars]));
        return new(VisualKind.Fractions, "fraction bars", answer, frames);
    }

    // ----- Unknown quantities -----

    private static VisualScene? Unknown(ExpressionNode given)
    {
        // 7 = x + 3 says the same as x + 3 = 7: the pans swap sides, so the mirrored equation is drawn after a first frame showing the swap.
        if (given is BinaryExpression { Operator: "=", Left: var number, Right: var unknownSide } && Int(number, out var total) && !Int(unknownSide, out _)
            && Unknown(new BinaryExpression("=", unknownSide, number)) is { } mirrored)
        {
            var opening = mirrored.Frames[0].Panels.OfType<BalancePanel>().First();
            var asWritten = ReadableMathFormatter.Format(given);
            var swapped = Frame($"{asWritten} has {total} objects on the left pan and the box on the right. Swap the pans: the balance stays level, and it reads {mirrored.Frames[0].Equation}.",
                asWritten, new BalancePanel(opening.Right, opening.Left, -opening.Tilt));
            return mirrored with { Frames = [swapped, .. mirrored.Frames] };
        }
        if (given is not BinaryExpression { Operator: "=", Left: var left, Right: var rhs } || !Int(rhs, out var c)) return null;
        var name = VariableName(given);
        if (name is null || SolveValue(given) is not { } solved) return null;
        var x = (long)solved;
        if (x < 0) return null;
        var box = new VisualGroup([new VisualItem(0, false, name)]);
        VisualGroup Boxes(int count, int struck = 0) => new([.. Enumerable.Range(0, count).Select(i => new VisualItem(0, i >= count - struck, name))]);
        // The pans hang as they weigh with the unknown at the engine's solution, so the tilt is read from the pans, never assumed.
        int Tilt(IReadOnlyList<VisualGroup> l, IReadOnlyList<VisualGroup> r)
        {
            var difference = PanWeight(r, x) - PanWeight(l, x);
            return difference == 0 ? 0 : difference > 0 ? 1 : -1;
        }
        BalancePanel Balance(IReadOnlyList<VisualGroup> l, IReadOnlyList<VisualGroup> r) => new(l, r, Tilt(l, r));
        var solvedFrame = Frame($"The box {name} is alone on one pan and {x} objects balance it, so {name} = {x}.", $"{name} = {x}", Balance([box], [VisualGroup.Of((int)x)]));
        if (left is BinaryExpression { Operator: "+", Left: var l1, Right: var r1 } && Pair(l1, r1, out var a) && a is >= 1 and <= 12 && c <= 24 && x + a == c)
        {
            return new(VisualKind.UnknownQuantity, "a pan balance with an unknown", N(x),
            [
                Frame($"The box {name} and {a} outlined objects on the left pan balance {c} objects on the right pan.", $"{name} + {a} = {c}", Balance([box, VisualGroup.Of((int)a, 1)], [VisualGroup.Of((int)c)])),
                Frame($"Lift {a} objects off the left pan only and the balance tips: the right pan is now heavier.", $"{name} < {c}", Balance([box, VisualGroup.Of((int)a, 1, struck: (int)a)], [VisualGroup.Of((int)c)])),
                Frame($"Lift {a} objects off the right pan too and the balance is level again. Taking the same amount from both sides keeps it balanced.", $"{name} + {a} − {a} = {c} − {a}", Balance([box, VisualGroup.Of((int)a, 1, struck: (int)a)], [VisualGroup.Of((int)c, struck: (int)a)])),
                solvedFrame
            ]);
        }
        if (left is BinaryExpression { Operator: "-", Left: SymbolExpression, Right: var r2 } && Int(r2, out var a2) && a2 is >= 1 and <= 12 && x <= 24 && x - a2 == c)
        {
            var negatives = VisualGroup.Of((int)a2, 2);
            return new(VisualKind.UnknownQuantity, "a pan balance with an unknown", N(x),
            [
                Frame($"The box {name} with {a2} hatched objects, each taking away one, balances {c} objects.", $"{name} − {a2} = {c}", Balance([box, negatives], [VisualGroup.Of((int)c)])),
                Frame($"Put {a2} outlined objects on both pans. The balance stays level.", $"{name} − {a2} + {a2} = {c} + {a2}", Balance([box, negatives, VisualGroup.Of((int)a2, 1)], [VisualGroup.Of((int)c), VisualGroup.Of((int)a2, 1)])),
                Frame($"Each hatched object and an outlined one make zero, so cross out the {a2} pairs. The right pan holds {c} + {a2} = {x} objects.", $"{name} = {c} + {a2}", Balance([box, VisualGroup.Of((int)a2, 2, struck: (int)a2), VisualGroup.Of((int)a2, 1, struck: (int)a2)], [VisualGroup.Of((int)c), VisualGroup.Of((int)a2, 1)])),
                solvedFrame
            ]);
        }
        if (left is BinaryExpression { Operator: "*", Left: var l3, Right: var r3 } && Pair(l3, r3, out var a3) && a3 is >= 2 and <= 9 && c <= 36 && a3 * x == c)
        {
            var count = (int)a3;
            var groups = Enumerable.Range(0, count).Select(i => VisualGroup.Of((int)x, boxed: true, struck: i == 0 ? 0 : (int)x)).ToList();
            return new(VisualKind.UnknownQuantity, "a pan balance with equal boxes", N(x),
            [
                Frame($"{a3} equal boxes {name} on the left pan balance {c} objects on the right pan.", $"{a3} × {name} = {c}", Balance([Boxes(count)], [VisualGroup.Of((int)c)])),
                Frame($"Share the {c} objects into {a3} equal groups, one for each box: each group has {x}.", $"{a3} × {name} = {a3} × {x}", Balance([Boxes(count)], [.. Enumerable.Range(0, count).Select(_ => VisualGroup.Of((int)x, boxed: true))])),
                Frame($"Lift off all but one box and all but one group. The balance stays level, so one box weighs the same as one group.", $"{name} = {c} ÷ {a3}", Balance([Boxes(count, count - 1)], groups)),
                solvedFrame
            ]);
        }
        return null;
    }

    /// <summary>An integer and a symbol in either order; returns the integer.</summary>
    private static bool Pair(ExpressionNode first, ExpressionNode second, out long number)
    {
        number = 0;
        return (first is SymbolExpression && Int(second, out number)) || (second is SymbolExpression && Int(first, out number));
    }

    // ----- Order of operations -----

    private static bool IntegerArithmetic(ExpressionNode node) => Int(node, out _) || node is BinaryExpression { Operator: "+" or "-" or "*" or "/", Left: var l, Right: var r } && IntegerArithmetic(l) && IntegerArithmetic(r);

    private static VisualScene? Order(ExpressionNode given)
    {
        if (!IntegerArithmetic(given)) return null;
        var moves = ArithmeticWorking.Moves(given);
        if (moves.Count < 2) return null;
        var evaluator = new NumericalEvaluator();
        var chain = ReadableMathFormatter.Format(given);
        var first = ReadableMathFormatter.Format(given);
        var frames = new List<VisualFrame>
        {
            Frame($"The expression is {first}. Work in order: parentheses first, then multiplication and division, then addition and subtraction, going left to right among equals. The first operation to work is {ReadableMathFormatter.Format(moves[0].Target)}.", chain,
                Expression(moves[0].Before, moves[0].Target))
        };
        foreach (var move in moves)
        {
            var value = evaluator.Evaluate(move.Target).Value;
            var valueText = value is { } v ? ReadableMathFormatter.Format(new NumericValueExpression(v)) : "";
            var after = ReadableMathFormatter.Format(move.After);
            chain += " → " + after;
            var panels = new List<VisualPanel> { Expression(move.Before, move.Target) };
            if (Picture(move.Target) is { } picture) panels.Add(picture);
            frames.Add(Frame($"Work {ReadableMathFormatter.Format(move.Target)}. It equals {valueText}. Put {valueText} back into the expression, which now reads {after}.", chain, [.. panels]));
        }
        var last = moves[^1].After;
        var answer = ReadableMathFormatter.Format(last);
        frames.Add(Frame($"Nothing is left to work. The answer is {answer}.", chain, new ExpressionPanel(answer, 0, 0)));
        return new(VisualKind.OrderOfOperations, "order of operations", answer, frames);
    }

    private static ExpressionPanel Expression(ExpressionNode before, ExpressionNode target)
    {
        var text = ReadableMathFormatter.Format(before);
        var part = ReadableMathFormatter.Format(target);
        var index = text.IndexOf(part, StringComparison.Ordinal);
        return index < 0 ? new(text, 0, 0) : new(text, index, part.Length);
    }

    private static ItemsPanel? Picture(ExpressionNode target)
    {
        if (target is not BinaryExpression { Left: var l, Right: var r, Operator: var op } || !Int(l, out var a) || !Int(r, out var b)) return null;
        switch (op)
        {
            case "*" when a is >= 1 and <= 12 && b is >= 1 and <= 12 && a * b <= MaxObjects:
                return new([.. Enumerable.Range(0, (int)a).Select(_ => VisualGroup.Of((int)b, boxed: true))], "= " + N(a * b));
            case "+" when a + b <= RowLimit && a >= 1 && b >= 1:
                return new([VisualGroup.Of((int)a), VisualGroup.Sign("+"), VisualGroup.Of((int)b, 1)], "= " + N(a + b));
            case "-" when a <= RowLimit && b <= a && b >= 1:
                return new([VisualGroup.Of((int)a, struck: (int)b)], "= " + N(a - b));
            default:
                return null;
        }
    }
}
