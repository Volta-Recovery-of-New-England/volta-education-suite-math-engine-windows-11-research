using System.Globalization;
using System.Numerics;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Ui;

namespace VoltaMathEngine.Solving;

/// <summary>
/// Middle-school pictures: algebra tiles, a hanger, integer chips, tape diagrams, and proportional scales. Every picture is drawn from the engine's
/// own answer: the unknown comes from the relation solver and every value from the exact evaluator. The check that follows reads each panel's data
/// back, so a picture that does not balance or keep its ratio at the engine's value is never offered.
/// </summary>
public static partial class SolutionVisuals
{
    private const int TileSideLimit = 30;
    private const int TileCoefficientLimit = 10;
    private const int TileConstantLimit = 20;
    private const int ChipOperandLimit = 15;
    private const int ScaleTickLimit = 20;
    private const int TapePartLimit = 12;

    private static bool IsExtended(VisualKind kind) => kind is VisualKind.AlgebraTiles or VisualKind.IntegerChips or VisualKind.TapeDiagram or VisualKind.DoubleNumberLine or VisualKind.RatioTable or VisualKind.Hanger || IsPicture(kind);

    private static string ExtendedLabel(VisualKind kind) => kind switch
    {
        VisualKind.AlgebraTiles => "Algebra tiles",
        VisualKind.IntegerChips => "Integer chips",
        VisualKind.TapeDiagram => "Tape diagram",
        VisualKind.DoubleNumberLine => "Double number line",
        VisualKind.RatioTable => "Ratio table",
        VisualKind.Hanger => "Hanger diagram",
        _ => PictureLabel(kind)
    };

    private static VisualScene? BuildExtended(VisualKind kind, ExpressionNode given) => kind switch
    {
        VisualKind.AlgebraTiles => TileScene(given, hanger: false),
        VisualKind.Hanger => TileScene(given, hanger: true),
        VisualKind.IntegerChips => Chips(given),
        VisualKind.TapeDiagram => Tape(given),
        VisualKind.DoubleNumberLine => Scales(given, ScaleStyle.DoubleNumberLine),
        VisualKind.RatioTable => Scales(given, ScaleStyle.RatioTable),
        _ => BuildPicture(kind, given)
    };

    /// <summary>
    /// Runs the same check a scene must pass before it is offered: the picture's answer must equal the engine's and its panels must agree with it.
    /// Returns false for a scene of the wrong kind or one that does not hold together.
    /// </summary>
    public static bool Verify(VisualKind kind, ExpressionNode given, VisualScene scene)
    {
        ArgumentNullException.ThrowIfNull(given);
        ArgumentNullException.ThrowIfNull(scene);
        try
        {
            return scene.Kind == kind && Agrees(kind, given, scene);
        }
        catch (Exception error) when (error is ArithmeticException or InvalidOperationException or FormatException)
        {
            return false;
        }
    }

    private static bool ExtendedAgrees(VisualKind kind, ExpressionNode given, VisualScene scene)
    {
        if (scene.Kind != kind || scene.Frames.Count == 0) return false;
        if (IsPicture(kind)) return PictureAgrees(kind, given, scene);
        if (EngineValue(given) is not { } expected || ParseAnswer(scene.Answer) is not { } shown || shown != expected) return false;
        return kind switch
        {
            VisualKind.AlgebraTiles or VisualKind.Hanger => TilesAgree(kind, given, scene, expected),
            VisualKind.IntegerChips => ChipsAgree(given, scene, expected),
            VisualKind.TapeDiagram => TapeAgrees(given, scene, expected),
            VisualKind.DoubleNumberLine or VisualKind.RatioTable => ScalesAgree(kind, given, scene, expected),
            _ => false
        };
    }

    // ----- Engine values -----

    /// <summary>The exact value the engine gives an expression, or null when it is not an exact rational.</summary>
    private static Rational? Exact(ExpressionNode node)
    {
        if (new NumericalEvaluator().Evaluate(node) is not { IsSuccess: true, Value: { Exactness: Exactness.Exact } value }) return null;
        return value.Kind switch
        {
            NumericKind.Integer => new Rational(value.IntegerValue, BigInteger.One),
            NumericKind.Rational => value.RationalValue,
            _ => null
        };
    }

    /// <summary>The single unknown of a relation, or null when there is not exactly one.</summary>
    private static string? UnknownName(ExpressionNode relation)
    {
        var names = SolverSupport.Symbols(relation).Take(2).ToList();
        return names.Count == 1 ? names[0] : null;
    }

    /// <summary>The relation solver's one exact solution, or null when it gives anything else.</summary>
    private static Rational? EngineRoot(ExpressionNode equation, string name)
    {
        var result = RelationSolver.Solve(new SolverRequest(equation, [name], SolveDomain.Real));
        return result.Status == SolveStatus.Solved && result.Solutions is FiniteSolutionSet { Entries.Length: 1 } set ? Exact(set.Entries[0].Value) : null;
    }

    private static Rational? EngineValue(ExpressionNode given)
        => given is BinaryExpression { Operator: "=" } ? UnknownName(given) is { } name ? EngineRoot(given, name) : null : Exact(given);

    /// <summary>Reads one side of an equation as slope times the unknown plus a constant, using the engine's polynomial reader.</summary>
    private static bool LinearSide(ExpressionNode side, string name, out Rational slope, out Rational constant)
    {
        slope = Rational.Zero;
        constant = Rational.Zero;
        if (!SolverSupport.TryPolynomial(side, out var polynomial) || polynomial.TotalDegree > 1) return false;
        foreach (var (monomial, coefficient) in polynomial.Terms)
        {
            if (monomial.Exponents.Count == 0) constant = coefficient;
            else if (monomial.Exponents.Count == 1 && monomial.Exponents.ContainsKey(name)) slope = coefficient;
            else return false;
        }
        return true;
    }

    private static bool Whole(Rational value, int limit, out int number)
    {
        number = 0;
        if (value.Denominator != BigInteger.One || BigInteger.Abs(value.Numerator) > limit) return false;
        number = (int)value.Numerator;
        return true;
    }

    private static string Show(Rational value) => VisualNumber.Format(value);

    private static string Show(int value) => Show(new Rational(value, BigInteger.One));

    private static Rational? ParseAnswer(string answer) => VisualNumber.Parse(answer);

    private static Rational R(long value) => new(value, BigInteger.One);

    // ----- Algebra tiles and the hanger -----

    private static bool IsUnknownTile(TileKind kind) => kind is TileKind.X or TileKind.NegativeX;

    private static TileKind Opposite(TileKind kind) => kind switch
    {
        TileKind.X => TileKind.NegativeX,
        TileKind.NegativeX => TileKind.X,
        TileKind.One => TileKind.NegativeOne,
        _ => TileKind.One
    };

    private static List<Tile> MakeTiles(int unknowns, int ones)
    {
        var tiles = new List<Tile>();
        tiles.AddRange(Enumerable.Repeat(new Tile(unknowns >= 0 ? TileKind.X : TileKind.NegativeX), Math.Abs(unknowns)));
        tiles.AddRange(Enumerable.Repeat(new Tile(ones >= 0 ? TileKind.One : TileKind.NegativeOne), Math.Abs(ones)));
        return tiles;
    }

    /// <summary>The unknown and constant parts a side's tiles stand for, counting only tiles that are not crossed out.</summary>
    private static (int Unknowns, int Ones) Net(IEnumerable<Tile> side)
    {
        int unknowns = 0, ones = 0;
        foreach (var tile in side.Where(static t => !t.Struck))
        {
            switch (tile.Kind)
            {
                case TileKind.X: unknowns++; break;
                case TileKind.NegativeX: unknowns--; break;
                case TileKind.One: ones++; break;
                default: ones--; break;
            }
        }
        return (unknowns, ones);
    }

    private static int CountTiles(IEnumerable<Tile> side, TileKind kind) => side.Count(t => !t.Struck && t.Kind == kind);

    private static void TakeTiles(List<Tile> side, TileKind kind, int count)
    {
        for (var i = side.Count - 1; i >= 0 && count > 0; i--)
        {
            if (side[i].Struck || side[i].Kind != kind) continue;
            side[i] = side[i] with { Struck = true };
            count--;
        }
        if (count > 0) throw new InvalidOperationException("Not enough tiles to take away.");
    }

    /// <summary>Puts tiles on a side. Each new tile that meets an opposite tile makes a zero pair, and both are crossed out.</summary>
    private static void AddTiles(List<Tile> side, TileKind kind, int count)
    {
        var cancelled = Math.Min(CountTiles(side, Opposite(kind)), count);
        TakeTiles(side, Opposite(kind), cancelled);
        for (var i = 0; i < count; i++) side.Add(new Tile(kind, Struck: i < cancelled, Added: true));
    }

    private static List<Tile> CleanTiles(List<Tile> side) => [.. side.Where(static t => !t.Struck).Select(static t => t with { Added = false })];

    private static string Term(int count, string name) => count switch { 1 => name, -1 => "−" + name, _ => Show(count) + name };

    private static string SideText((int Unknowns, int Ones) side, string name)
    {
        if (side.Unknowns == 0) return Show(side.Ones);
        var text = Term(side.Unknowns, name);
        return side.Ones switch { 0 => text, > 0 => $"{text} + {side.Ones}", _ => $"{text} − {-side.Ones}" };
    }

    private static string Signed(int count, string name, bool unknown)
    {
        var magnitude = Math.Abs(count);
        var body = unknown ? (magnitude == 1 ? name : magnitude.ToString(CultureInfo.InvariantCulture) + name) : magnitude.ToString(CultureInfo.InvariantCulture);
        return (count < 0 ? "− " : "+ ") + body;
    }

    private static string TileWords(TileKind kind, int count, string name, bool hanger) => (hanger, kind) switch
    {
        (true, TileKind.X) => count == 1 ? $"one {name} box" : $"{count} {name} boxes",
        (true, _) => count == 1 ? "one triangle" : $"{count} triangles",
        _ => TileWords(kind, count, name)
    };

    private static string TileWords(TileKind kind, int count, string name) => kind switch
    {
        TileKind.X => count == 1 ? $"one {name} tile" : $"{count} {name} tiles",
        TileKind.NegativeX => count == 1 ? $"one −{name} tile" : $"{count} −{name} tiles",
        TileKind.One => count == 1 ? "one 1 tile" : $"{count} one tiles",
        _ => count == 1 ? "one −1 tile" : $"{count} negative one tiles"
    };

    private static VisualScene? TileScene(ExpressionNode given, bool hanger)
    {
        if (given is not BinaryExpression { Operator: "=", Left: var left, Right: var right } || UnknownName(given) is not { } name) return null;
        if (!LinearSide(left, name, out var a, out var b) || !LinearSide(right, name, out var c, out var d)) return null;
        if (!Whole(a, TileCoefficientLimit, out var leftUnknowns) || !Whole(c, TileCoefficientLimit, out var rightUnknowns) || !Whole(b, TileConstantLimit, out var leftOnes) || !Whole(d, TileConstantLimit, out var rightOnes)) return null;
        if (leftUnknowns == rightUnknowns) return null;
        var allPositive = leftUnknowns >= 0 && rightUnknowns >= 0 && leftOnes >= 0 && rightOnes >= 0;
        if (hanger && !allPositive) return null;
        if (EngineRoot(given, name) is not { } root || !Whole(root, TileSideLimit, out var solution)) return null;
        if (hanger && solution < 0) return null;
        var style = hanger ? TileStyle.Hanger : allPositive && solution >= 0 ? TileStyle.Balance : TileStyle.Mat;
        var where = style switch { TileStyle.Hanger => "the hanger stays level", TileStyle.Balance => "the balance stays level", _ => "the two sides stay equal" };

        var sides = new[] { MakeTiles(leftUnknowns, leftOnes), MakeTiles(rightUnknowns, rightOnes) };
        var keep = leftUnknowns > rightUnknowns ? 0 : 1;
        var other = 1 - keep;
        string Equation() => $"{SideText(Net(sides[0]), name)} = {SideText(Net(sides[1]), name)}";
        TileBalancePanel Panel(int groups = 1) => new([.. sides[0]], [.. sides[1]], style, name, groups);
        var frames = new List<VisualFrame>
        {
            Frame(style == TileStyle.Hanger
                    ? $"Each box is {name} and each triangle is 1. The left side holds {SideText(Net(sides[0]), name)} and the right side holds {SideText(Net(sides[1]), name)}, and the bar is level, so the two sides are equal."
                    : $"Show each side with tiles. A long tile is {name} and a small square is 1; hollow, hatched tiles are negative. The left side is {SideText(Net(sides[0]), name)} and the right side is {SideText(Net(sides[1]), name)}.",
                Equation(), Panel())
        };

        void Remove(bool unknown)
        {
            var source = unknown ? other : keep;
            var amount = unknown ? Net(sides[source]).Unknowns : Net(sides[source]).Ones;
            if (amount == 0) return;
            var kind = unknown ? (amount > 0 ? TileKind.X : TileKind.NegativeX) : (amount > 0 ? TileKind.One : TileKind.NegativeOne);
            var count = Math.Abs(amount);
            var before = Equation();
            var change = Signed(-amount, name, unknown);
            var parts = before.Split(" = ");
            string description;
            if (CountTiles(sides[1 - source], kind) >= count)
            {
                TakeTiles(sides[0], kind, count);
                TakeTiles(sides[1], kind, count);
                description = $"Take {TileWords(kind, count, name, style == TileStyle.Hanger)} away from both sides, so {where}.";
            }
            else
            {
                AddTiles(sides[0], Opposite(kind), count);
                AddTiles(sides[1], Opposite(kind), count);
                description = $"There are not enough to take away from the other side, so add {TileWords(Opposite(kind), count, name)} to both sides. Each added tile makes a zero pair with a tile of the opposite sign, and a zero pair is worth 0, so the pairs are crossed out.";
            }
            frames.Add(Frame(description, $"{parts[0]} {change} = {parts[1]} {change}", Panel()));
            sides[0] = CleanTiles(sides[0]);
            sides[1] = CleanTiles(sides[1]);
            frames.Add(Frame($"Remove the crossed-out {(style == TileStyle.Hanger ? "shapes" : "tiles")}. What is left is {Equation()}.", Equation(), Panel()));
        }

        Remove(unknown: true);
        Remove(unknown: false);
        var unknownsLeft = Net(sides[keep]).Unknowns;
        var onesLeft = Net(sides[other]).Ones;
        if (unknownsLeft <= 0 || onesLeft != unknownsLeft * solution) return null;
        if (unknownsLeft > 1)
            frames.Add(Frame($"Split each side into {unknownsLeft} equal groups. Each group pairs one {name} with {Show(solution)}.", $"{Equation()}, so {name} = {Show(onesLeft)} ÷ {unknownsLeft}", Panel(unknownsLeft)));
        sides[keep] = MakeTiles(1, 0);
        sides[other] = MakeTiles(0, solution);
        var check = a * root + b;
        frames.Add(Frame($"One {name} balances {Show(solution)}, so {name} = {Show(solution)}. Check: with {name} = {Show(solution)} both sides of the original equation are {Show(check)}.", $"{name} = {Show(solution)}", Panel()));
        if (frames.Any(f => f.Panels.OfType<TileBalancePanel>().Any(p => p.Left.Count > TileSideLimit || p.Right.Count > TileSideLimit))) return null;
        return new(hanger ? VisualKind.Hanger : VisualKind.AlgebraTiles, hanger ? "a hanger diagram" : "algebra tiles", Show(solution), frames);
    }

    private static Rational SideValue(IEnumerable<Tile> side, Rational x, bool includeStruck)
        => side.Where(t => includeStruck || !t.Struck).Aggregate(Rational.Zero, (sum, tile) => sum + tile.ValueAt(x));

    private static bool TilesAgree(VisualKind kind, ExpressionNode given, VisualScene scene, Rational x)
    {
        if (given is not BinaryExpression { Left: var left, Right: var right } || UnknownName(given) is not { } name) return false;
        if (!LinearSide(left, name, out var a, out var b) || !LinearSide(right, name, out var c, out var d)) return false;
        var panels = scene.Frames.Select(static f => f.Panels.Count == 1 ? f.Panels[0] as TileBalancePanel : null).ToList();
        if (panels.Any(static p => p is null)) return false;
        foreach (var panel in panels)
        {
            if (panel!.Variable != name || (panel.Style == TileStyle.Hanger) != (kind == VisualKind.Hanger)) return false;
            if (panel.Left.Count > TileSideLimit || panel.Right.Count > TileSideLimit) return false;
            if (kind == VisualKind.Hanger && panel.Left.Concat(panel.Right).Any(static t => t.Kind is TileKind.NegativeX or TileKind.NegativeOne)) return false;
            if (SideValue(panel.Left, x, true) != SideValue(panel.Right, x, true) || SideValue(panel.Left, x, false) != SideValue(panel.Right, x, false)) return false;
            if (panel.Groups < 1) return false;
            if (panel.Groups > 1 && !Enum.GetValues<TileKind>().All(k => CountTiles(panel.Left, k) % panel.Groups == 0 && CountTiles(panel.Right, k) % panel.Groups == 0)) return false;
        }
        var first = (Left: Net(panels[0]!.Left), Right: Net(panels[0]!.Right));
        if (R(first.Left.Unknowns) != a || R(first.Left.Ones) != b || R(first.Right.Unknowns) != c || R(first.Right.Ones) != d) return false;
        var last = panels[^1]!;
        var (leftNet, rightNet) = (Net(last.Left), Net(last.Right));
        bool Isolated((int Unknowns, int Ones) unknownSide, (int Unknowns, int Ones) valueSide) => unknownSide == (1, 0) && valueSide.Unknowns == 0 && R(valueSide.Ones) == x;
        return Isolated(leftNet, rightNet) || Isolated(rightNet, leftNet);
    }

    // ----- Integer chips -----

    private static bool SignedInteger(ExpressionNode node, out int value)
    {
        value = 0;
        switch (node)
        {
            case LiteralExpression { LiteralKind: LiteralKind.Integer, Value: var text } when int.TryParse(text, NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture, out var parsed):
                value = parsed;
                return Math.Abs(value) <= ChipOperandLimit;
            case UnaryExpression { Operator: "-", Operand: LiteralExpression { LiteralKind: LiteralKind.Integer, Value: var text } } when int.TryParse(text, NumberStyles.None, CultureInfo.InvariantCulture, out var parsed):
                value = -parsed;
                return parsed <= ChipOperandLimit;
            default:
                return false;
        }
    }

    private static ChipsPanel ChipsFor(int value) => new(Math.Max(0, value), Math.Max(0, -value));

    private static string ChipWords(int count, bool positive) => (count, positive) switch
    {
        (1, true) => "one positive chip",
        (1, false) => "one negative chip",
        (_, true) => $"{count} positive chips",
        _ => $"{count} negative chips"
    };

    private static string Chips(int value) => value == 0 ? "no chips" : ChipWords(Math.Abs(value), value > 0);

    private static string Operand(int value) => value < 0 ? $"({Show(value)})" : Show(value);

    private static VisualScene? Chips(ExpressionNode given)
    {
        if (given is not BinaryExpression { Operator: "+" or "-" } binary || !SignedInteger(binary.Left, out var first) || !SignedInteger(binary.Right, out var second)) return null;
        if (Exact(given) is not { } engine || !Whole(engine, 2 * ChipOperandLimit, out var result)) return null;
        if (first >= 0 && second >= 0 && result >= 0) return null;
        var add = binary.Operator == "+";
        var shown = $"{Show(first)} {(add ? "+" : "−")} {Operand(second)}";
        var frames = new List<VisualFrame> { Frame($"Show {Show(first)} with {Chips(first)}. A filled chip marked + is 1 and a hollow, hatched chip marked − is −1.", Show(first), ChipsFor(first)) };
        if (add)
        {
            var positive = Math.Max(0, first) + Math.Max(0, second);
            var negative = Math.Max(0, -first) + Math.Max(0, -second);
            frames.Add(Frame($"Bring in {Show(second)}: {Chips(second)}.", shown, new ChipsPanel(positive, negative)));
            var pairs = Math.Min(positive, negative);
            if (pairs > 0)
            {
                frames.Add(Frame($"Match each positive chip with a negative chip. That makes {pairs} zero {(pairs == 1 ? "pair" : "pairs")}, and each zero pair is worth 0.", shown, new ChipsPanel(positive, negative, pairs)));
                frames.Add(Frame("Cross out the zero pairs. Removing 0 does not change the value.", shown, new ChipsPanel(positive, negative, pairs, PairsCancelled: true)));
            }
        }
        else
        {
            if (second == 0) return null;
            var positive = Math.Max(0, first);
            var negative = Math.Max(0, -first);
            var have = second > 0 ? positive : negative;
            var needed = Math.Abs(second) - have;
            if (needed > 0)
            {
                positive += needed;
                negative += needed;
                frames.Add(Frame($"To take away {Show(second)} we need {ChipWords(Math.Abs(second), second > 0)}, but there {(have == 1 ? "is" : "are")} only {have}. Add {needed} zero {(needed == 1 ? "pair" : "pairs")}; a zero pair is worth 0, so the value is still {Show(first)}.", shown, new ChipsPanel(positive, negative, needed)));
            }
            var taken = second > 0 ? new ChipsPanel(positive, negative, TakenPositive: second) : new ChipsPanel(positive, negative, TakenNegative: -second);
            frames.Add(Frame($"Take away {ChipWords(Math.Abs(second), second > 0)}.", shown, taken));
        }
        frames.Add(Frame($"{(result == 0 ? "No chips are left" : $"What is left is {Chips(result)}")}, so {shown} = {Show(result)}.", $"{shown} = {Show(result)}", ChipsFor(result)));
        if (frames.Any(f => f.Panels.OfType<ChipsPanel>().Any(p => p.Positive > 2 * ChipOperandLimit || p.Negative > 2 * ChipOperandLimit))) return null;
        return new(VisualKind.IntegerChips, "integer chips", Show(result), frames);
    }

    private static bool ChipsAgree(ExpressionNode given, VisualScene scene, Rational expected)
    {
        if (given is not BinaryExpression { Left: var leftOperand } || Exact(leftOperand) is not { } start) return false;
        var panels = scene.Frames.Select(static f => f.Panels.Count == 1 ? f.Panels[0] as ChipsPanel : null).ToList();
        foreach (var panel in panels)
        {
            if (panel is null || panel.Positive < 0 || panel.Negative < 0 || panel.Pairs < 0 || panel.Pairs > Math.Min(panel.Positive, panel.Negative)) return false;
            if (panel.TakenPositive < 0 || panel.TakenNegative < 0 || panel.TakenPositive > panel.Positive || panel.TakenNegative > panel.Negative) return false;
            if (panel.PairsCancelled && panel.Pairs == 0) return false;
            var value = R(panel.Value);
            if (value != start && value != expected) return false;
        }
        var last = panels[^1]!;
        return R(panels[0]!.Value) == start && R(last.Value) == expected && last.Pairs == 0 && last.TakenPositive == 0 && last.TakenNegative == 0 && (last.Positive == 0 || last.Negative == 0);
    }

    // ----- Tape diagram -----

    /// <summary>
    /// The unknown side (slope a, constant b) and the constant side d of an equation with the unknown on one side only. Returns false when the
    /// unknown is on both sides or neither.
    /// </summary>
    private static bool OneSided(ExpressionNode given, out string name, out Rational a, out Rational b, out Rational d)
    {
        name = "";
        a = b = d = Rational.Zero;
        if (given is not BinaryExpression { Operator: "=", Left: var left, Right: var right } || UnknownName(given) is not { } unknown) return false;
        if (!LinearSide(left, unknown, out var a1, out var b1) || !LinearSide(right, unknown, out var a2, out var b2)) return false;
        name = unknown;
        if (a1 != Rational.Zero && a2 == Rational.Zero) (a, b, d) = (a1, b1, b2);
        else if (a2 != Rational.Zero && a1 == Rational.Zero) (a, b, d) = (a2, b2, b1);
        else return false;
        return true;
    }

    private static TapeSegment Part(string text, TapeFill fill, Rational width, bool known, bool struck = false) => new(text, fill, width, known ? width : null, struck);

    private static VisualScene? Tape(ExpressionNode given)
    {
        if (!OneSided(given, out var name, out var a, out var b, out var d)) return null;
        if (a <= Rational.Zero || a.Numerator > TapePartLimit || a.Denominator > TapePartLimit || b.Denominator != BigInteger.One || d.Denominator != BigInteger.One || d <= Rational.Zero) return null;
        if (BigInteger.Abs(b.Numerator) > 1000 || d.Numerator > 1000) return null;
        var p = (int)a.Numerator;
        var q = (int)a.Denominator;
        if (q > 1 && b != Rational.Zero) return null;
        if (p == 1 && q == 1 && b == Rational.Zero) return null;
        if (b > Rational.Zero && d <= b) return null;
        if (EngineRoot(given, name) is not { } x || x <= Rational.Zero) return null;
        var frames = new List<VisualFrame>();
        var eq = ReadableMathFormatter.FormatSchool(given);
        if (q > 1)
        {
            var count = Math.Max(p, q);
            if (count > TapePartLimit) return null;
            var part = x / R(q);
            TapeRow Row(bool known) => new("", [.. Enumerable.Range(0, count).Select(i => Part(known ? Show(part) : "", i < p ? TapeFill.Solid : TapeFill.Unknown, part, known))]);
            var dBrace = new TapeBrace(0, 0, p - 1, $"{Show(d)}", d);
            frames.Add(Frame($"{name} is cut into {q} equal parts. {p} of those parts, shaded, make {Show(d)}.", eq, new TapePanel([Row(false)], [dBrace, new TapeBrace(0, 0, q - 1, name)])));
            frames.Add(Frame($"{p} equal parts make {Show(d)}, so one part is {Show(d)} ÷ {p} = {Show(part)}.", eq, new TapePanel([Row(true)], [dBrace, new TapeBrace(0, 0, q - 1, name)])));
            frames.Add(Frame($"{name} is {q} parts: {q} × {Show(part)} = {Show(x)}, so {name} = {Show(x)}.", $"{name} = {Show(x)}", new TapePanel([Row(true)], [dBrace, new TapeBrace(0, 0, q - 1, $"{name} = {Show(x)}", x)])));
        }
        else if (b >= Rational.Zero)
        {
            List<TapeSegment> Segments(bool known, bool struck)
            {
                var list = Enumerable.Range(0, p).Select(_ => Part(known ? Show(x) : name, TapeFill.Unknown, x, known)).ToList();
                if (b > Rational.Zero) list.Add(Part(Show(b), TapeFill.Outlined, b, true, struck));
                return list;
            }
            var total = new TapeBrace(0, 0, p - (b > Rational.Zero ? 0 : 1), Show(d), d);
            frames.Add(Frame(b > Rational.Zero ? $"The whole tape is {Show(d)}. It is made of {(p == 1 ? name : $"{p} equal parts, each {name},")} and a piece of {Show(b)}." : $"The whole tape is {Show(d)}, cut into {p} equal parts, each {name}.", eq, new TapePanel([new("", Segments(false, false))], [total])));
            var rest = d - b;
            if (b > Rational.Zero)
                frames.Add(Frame($"Take away the piece of {Show(b)}. What is left is {Show(d)} − {Show(b)} = {Show(rest)}.", eq, new TapePanel([new("", Segments(false, true))], [total, new TapeBrace(0, 0, p - 1, Show(rest), rest)])));
            if (p > 1)
                frames.Add(Frame($"{p} equal parts make {Show(rest)}, so one part is {Show(rest)} ÷ {p} = {Show(x)}.", eq, new TapePanel([new("", Segments(true, b > Rational.Zero))], [new TapeBrace(0, 0, p - 1, Show(rest), rest)])));
            frames.Add(Frame($"So {name} = {Show(x)}.", $"{name} = {Show(x)}", new TapePanel([new("", Segments(true, b > Rational.Zero))], [new TapeBrace(0, 0, 0, $"{name} = {Show(x)}", x)])));
        }
        else
        {
            var taken = -b;
            var whole = d + taken;
            TapeRow Top(bool known) => new("", [.. Enumerable.Range(0, p).Select(_ => Part(known ? Show(x) : name, TapeFill.Unknown, x, known))]);
            var bottom = new TapeRow("", [Part(Show(d), TapeFill.Solid, d, true), Part(Show(taken), TapeFill.Outlined, taken, true)]);
            var term = p == 1 ? name : $"{p}{name}";
            frames.Add(Frame($"Taking {Show(taken)} from {term} leaves {Show(d)}, so {term} is as long as {Show(d)} and {Show(taken)} together.", eq, new TapePanel([Top(false), bottom], [new TapeBrace(1, 0, 1, $"{Show(d)} + {Show(taken)} = {Show(whole)}", whole)])));
            if (p > 1)
                frames.Add(Frame($"{p} equal parts make {Show(whole)}, so one part is {Show(whole)} ÷ {p} = {Show(x)}.", eq, new TapePanel([Top(true), bottom], [new TapeBrace(1, 0, 1, Show(whole), whole)])));
            frames.Add(Frame($"So {name} = {Show(x)}.", $"{name} = {Show(x)}", new TapePanel([Top(true), bottom], [new TapeBrace(0, 0, 0, $"{name} = {Show(x)}", x), new TapeBrace(1, 0, 1, Show(whole), whole)])));
        }
        return new(VisualKind.TapeDiagram, "a tape diagram", Show(x), frames);
    }

    private static bool TapeAgrees(ExpressionNode given, VisualScene scene, Rational expected)
    {
        if (!OneSided(given, out _, out _, out _, out var d)) return false;
        var panels = scene.Frames.Select(static f => f.Panels.Count == 1 ? f.Panels[0] as TapePanel : null).ToList();
        foreach (var panel in panels)
        {
            if (panel is null || panel.Rows.Count == 0 || panel.Rows.Any(static r => r.Segments.Count == 0)) return false;
            if (panel.Rows.SelectMany(static r => r.Segments).Any(static s => s.Width <= Rational.Zero || (s.Value is { } v && v != s.Width))) return false;
            foreach (var brace in panel.Braces)
            {
                if (brace.Row < 0 || brace.Row >= panel.Rows.Count || brace.From < 0 || brace.To < brace.From || brace.To >= panel.Rows[brace.Row].Segments.Count) return false;
                var covered = panel.Rows[brace.Row].Segments.Skip(brace.From).Take(brace.To - brace.From + 1).Aggregate(Rational.Zero, (sum, s) => sum + s.Width);
                if (brace.Value is { } value && value != covered) return false;
            }
        }
        bool Mentions(TapePanel panel, Rational value) => panel.Braces.Any(br => br.Value == value) || panel.Rows.SelectMany(static r => r.Segments).Any(s => s.Value == value && s.Fill == TapeFill.Solid);
        return Mentions(panels[0]!, d) && panels[^1]!.Braces.Any(br => br.Value == expected);
    }

    // ----- Double number line and ratio table -----

    private static bool PositiveInteger(ExpressionNode node, long limit, out long value)
    {
        value = 0;
        return node is LiteralExpression { LiteralKind: LiteralKind.Integer, Value: var text } && long.TryParse(text, NumberStyles.None, CultureInfo.InvariantCulture, out value) && value >= 1 && value <= limit;
    }

    /// <summary>p% of n, typed as p% × n (read as p/100 × n) in either order.</summary>
    private static bool PercentOf(ExpressionNode given, out long percent, out long whole)
    {
        percent = whole = 0;
        if (given is not BinaryExpression { Operator: "*", Left: var left, Right: var right }) return false;
        static bool Rate(ExpressionNode node, out long p) { p = 0; return node is BinaryExpression { Operator: "/", Left: var top, Right: LiteralExpression { LiteralKind: LiteralKind.Integer, Value: "100" } } && PositiveInteger(top, 100, out p); }
        return (Rate(left, out percent) && PositiveInteger(right, 100_000, out whole)) || (Rate(right, out percent) && PositiveInteger(left, 100_000, out whole));
    }

    /// <summary>
    /// A proportion top1/bottom1 = top2/bottom2 with one unknown term. Known is the fraction with two numbers; for the other fraction, the number it
    /// does have and whether the unknown is its top.
    /// </summary>
    private static bool Proportion(ExpressionNode given, out string name, out (long Top, long Bottom) known, out long partner, out bool unknownOnTop)
    {
        name = "";
        known = (0, 0);
        partner = 0;
        unknownOnTop = false;
        if (given is not BinaryExpression { Operator: "=", Left: BinaryExpression { Operator: "/" } left, Right: BinaryExpression { Operator: "/" } right }) return false;
        bool Numbers(BinaryExpression f, out (long, long) pair)
        {
            pair = (0, 0);
            if (!PositiveInteger(f.Left, 10_000, out var t) || !PositiveInteger(f.Right, 10_000, out var b)) return false;
            pair = (t, b);
            return true;
        }
        bool WithUnknown(BinaryExpression f, out string symbol, out long number, out bool top)
        {
            symbol = "";
            number = 0;
            top = false;
            if (f.Left is SymbolExpression s1 && PositiveInteger(f.Right, 10_000, out number)) { symbol = s1.Name; top = true; return true; }
            if (f.Right is SymbolExpression s2 && PositiveInteger(f.Left, 10_000, out number)) { symbol = s2.Name; return true; }
            return false;
        }
        if (Numbers(left, out known) && WithUnknown(right, out name, out partner, out unknownOnTop)) return true;
        return Numbers(right, out known) && WithUnknown(left, out name, out partner, out unknownOnTop);
    }

    private static string Scale(Rational factor) => factor >= Rational.One ? "× " + Show(factor) : "÷ " + Show(Rational.One / factor);

    private static VisualScene? Scales(ExpressionNode given, ScaleStyle style)
    {
        if (PercentOf(given, out var percent, out var whole)) return PercentScales(given, style, percent, whole);
        if (Proportion(given, out var name, out var known, out var partner, out var onTop)) return ProportionScales(given, style, name, known, partner, onTop);
        return null;
    }

    private static VisualScene? PercentScales(ExpressionNode given, ScaleStyle style, long percent, long whole)
    {
        if (Exact(given) is not { } answer) return null;
        var rate = R(whole) / R(100);
        Rational At(Rational p) => p * rate;
        var g = Gcd(percent, 100);
        var kind = style == ScaleStyle.RatioTable ? VisualKind.RatioTable : VisualKind.DoubleNumberLine;
        var eq = $"{percent}% of {whole}";
        var frames = new List<VisualFrame>();
        if (style == ScaleStyle.DoubleNumberLine)
        {
            var step = 100 / g <= ScaleTickLimit ? g : 10;
            var ticks = Enumerable.Range(0, (int)(100 / step) + 1).Select(i => (long)i * step).Append(percent).Distinct().Order().ToList();
            ScalePair Pair(long p, bool reveal) => new(R(p), At(R(p)), Highlight: p == percent && reveal, BottomHidden: p == percent && !reveal);
            frames.Add(Frame($"The top line counts percent and the bottom line counts the amount. 0% matches 0 and 100% matches the whole, {whole}.", eq,
                new PairedScalePanel(style, "percent", "amount", [new(R(0), R(0)), new(R(percent), At(R(percent)), BottomHidden: true), new(R(100), R(whole))], [], "%")));
            frames.Add(Frame($"Mark equal steps on both lines. Each step of {step}% matches {Show(At(R(step)))}, because {whole} ÷ {100 / step} = {Show(At(R(step)))}.", eq,
                new PairedScalePanel(style, "percent", "amount", [.. ticks.Select(t => Pair(t, false))], [], "%")));
            frames.Add(Frame($"{percent}% lines up with {Show(answer)}, so {percent}% of {whole} is {Show(answer)}.", $"{eq} = {Show(answer)}",
                new PairedScalePanel(style, "percent", "amount", [.. ticks.Select(t => Pair(t, true))], [], "%")));
        }
        else
        {
            var columns = new List<long> { 100 };
            if (g != percent) columns.Add(g);
            columns.Add(percent);
            if (columns.Count == 2 && percent == 100) return null;
            ScalePair Column(int i, int revealed) => new(R(columns[i]), At(R(columns[i])), Highlight: i == columns.Count - 1 && revealed >= i, BottomHidden: i > revealed);
            var arrows = Enumerable.Range(1, columns.Count - 1).Select(i => new ScaleArrow(i - 1, i, R(columns[i]) / R(columns[i - 1]))).ToList();
            frames.Add(Frame($"100% of the amount is {whole}. Find the amount that goes with {percent}%.", eq,
                new PairedScalePanel(style, "percent", "amount", [Column(0, 0), new(R(percent), At(R(percent)), BottomHidden: true)], [], "%")));
            for (var i = 1; i < columns.Count; i++)
            {
                var factor = arrows[i - 1].Factor;
                var last = i == columns.Count - 1;
                frames.Add(Frame($"{Scale(factor)} on both rows: {columns[i - 1]}% becomes {columns[i]}% and {Show(At(R(columns[i - 1])))} becomes {Show(At(R(columns[i])))}." + (last ? $" So {percent}% of {whole} is {Show(answer)}." : ""),
                    last ? $"{eq} = {Show(answer)}" : eq,
                    new PairedScalePanel(style, "percent", "amount", [.. Enumerable.Range(0, i + 1).Select(j => Column(j, i))], [.. arrows.Take(i)], "%")));
            }
        }
        return new(kind, style == ScaleStyle.RatioTable ? "a ratio table" : "a double number line", Show(answer), frames);
    }

    private static VisualScene? ProportionScales(ExpressionNode given, ScaleStyle style, string name, (long Top, long Bottom) known, long partner, bool onTop)
    {
        if (EngineRoot(given, name) is not { } x || x <= Rational.Zero) return null;
        var kind = style == ScaleStyle.RatioTable ? VisualKind.RatioTable : VisualKind.DoubleNumberLine;
        var eq = ReadableMathFormatter.FormatSchool(given);
        // The row the two fractions share a number in: the unknown's partner sits in the other row.
        var knownShared = onTop ? known.Bottom : known.Top;
        var target = onTop ? new ScalePair(x, R(partner)) : new ScalePair(R(partner), x);
        var unit = new ScalePair(R(known.Top), R(known.Bottom));
        var frames = new List<VisualFrame>();
        var rows = ("top", "bottom");
        if (style == ScaleStyle.RatioTable)
        {
            var g = Gcd(knownShared, partner);
            var columns = new List<ScalePair> { unit };
            if (g != knownShared && g != partner)
            {
                var down = R(g) / R(knownShared);
                columns.Add(new ScalePair(unit.Top * down, unit.Bottom * down));
            }
            columns.Add(target);
            var arrows = Enumerable.Range(1, columns.Count - 1).Select(i => new ScaleArrow(i - 1, i, onTop ? columns[i].Bottom / columns[i - 1].Bottom : columns[i].Top / columns[i - 1].Top)).ToList();
            if (arrows.Any(a => a.Factor == Rational.One)) return null;
            ScalePair Column(int i, int revealed) => i == columns.Count - 1
                ? columns[i] with { Highlight = revealed >= i, TopHidden = onTop && revealed < i, BottomHidden = !onTop && revealed < i }
                : columns[i];
            frames.Add(Frame($"Each fraction is a column: tops in the top row, bottoms in the bottom row. Equal fractions scale both rows by the same number.", eq,
                new PairedScalePanel(style, rows.Item1, rows.Item2, [Column(0, 0), Column(columns.Count - 1, 0)], [])));
            for (var i = 1; i < columns.Count; i++)
            {
                var last = i == columns.Count - 1;
                frames.Add(Frame($"{Scale(arrows[i - 1].Factor)} on both rows." + (last ? $" So {name} = {Show(x)}." : ""), last ? $"{name} = {Show(x)}" : eq,
                    new PairedScalePanel(style, rows.Item1, rows.Item2, [.. Enumerable.Range(0, i + 1).Select(j => Column(j, i))], [.. arrows.Take(i)])));
            }
        }
        else
        {
            var g = Gcd(knownShared, partner);
            var reach = Math.Max(knownShared, partner);
            var steps = reach / g;
            var step = new ScalePair(unit.Top * R(g) / R(knownShared), unit.Bottom * R(g) / R(knownShared));
            var ticks = new List<ScalePair> { new(R(0), R(0)) };
            if (steps <= ScaleTickLimit) ticks.AddRange(Enumerable.Range(1, (int)steps).Select(i => new ScalePair(step.Top * R(i), step.Bottom * R(i))));
            else ticks.AddRange([unit, target]);
            ScalePair Mark(ScalePair pair, bool reveal) => pair.Top == target.Top && pair.Bottom == target.Bottom
                ? pair with { Highlight = reveal, TopHidden = onTop && !reveal, BottomHidden = !onTop && !reveal }
                : pair;
            frames.Add(Frame($"Put the tops on the top line and the bottoms on the bottom line. {known.Top} on top matches {known.Bottom} below.", eq,
                new PairedScalePanel(style, rows.Item1, rows.Item2, [new(R(0), R(0)), unit, Mark(target, false)], [])));
            frames.Add(Frame(steps <= ScaleTickLimit ? $"Mark equal steps that keep the two lines matched: each step is {Show(step.Top)} on top and {Show(step.Bottom)} below." : "Keep the two lines matched: every mark scales both values by the same number.", eq,
                new PairedScalePanel(style, rows.Item1, rows.Item2, [.. ticks.Select(t => Mark(t, false))], [])));
            frames.Add(Frame($"{Show(R(partner))} lines up with {Show(x)}, so {name} = {Show(x)}.", $"{name} = {Show(x)}",
                new PairedScalePanel(style, rows.Item1, rows.Item2, [.. ticks.Select(t => Mark(t, true))], [])));
        }
        return new(kind, style == ScaleStyle.RatioTable ? "a ratio table" : "a double number line", Show(x), frames);
    }

    private static bool ScalesAgree(VisualKind kind, ExpressionNode given, VisualScene scene, Rational expected)
    {
        var style = kind switch { VisualKind.RatioTable => ScaleStyle.RatioTable, VisualKind.PercentBar => ScaleStyle.PercentBar, _ => ScaleStyle.DoubleNumberLine };
        ScalePair anchor;
        Func<ScalePair, bool> answered;
        if (PercentOf(given, out var percent, out var whole))
        {
            anchor = new(R(100), R(whole));
            answered = pair => pair.Top == R(percent) && pair.Bottom == expected && !pair.BottomHidden;
        }
        else if (Proportion(given, out _, out var known, out var partner, out var onTop))
        {
            anchor = new(R(known.Top), R(known.Bottom));
            answered = pair => onTop ? pair.Top == expected && pair.Bottom == R(partner) && !pair.TopHidden : pair.Bottom == expected && pair.Top == R(partner) && !pair.BottomHidden;
        }
        else return false;
        var panels = scene.Frames.Select(static f => f.Panels.Count == 1 ? f.Panels[0] as PairedScalePanel : null).ToList();
        foreach (var panel in panels)
        {
            if (panel is null || panel.Style != style || panel.Pairs.Count < 2) return false;
            if (panel.Pairs.Any(p => p.Top * anchor.Bottom != p.Bottom * anchor.Top)) return false;
            foreach (var arrow in panel.Arrows)
            {
                if (arrow.From < 0 || arrow.To < 0 || arrow.From >= panel.Pairs.Count || arrow.To >= panel.Pairs.Count) return false;
                var (from, to) = (panel.Pairs[arrow.From], panel.Pairs[arrow.To]);
                if (to.Top != from.Top * arrow.Factor || to.Bottom != from.Bottom * arrow.Factor) return false;
            }
        }
        return panels[0]!.Pairs.Any(p => p.Top == anchor.Top && p.Bottom == anchor.Bottom) && panels[^1]!.Pairs.Any(p => p.Highlight && answered(p));
    }
}
