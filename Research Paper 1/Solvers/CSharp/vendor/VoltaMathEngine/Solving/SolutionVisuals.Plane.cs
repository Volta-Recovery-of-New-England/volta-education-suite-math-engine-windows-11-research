using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Ui;

namespace VoltaMathEngine.Solving;

/// <summary>
/// Coordinate-grid and triangle pictures: a slope triangle on a line, two lines crossing at the solution of a system, and squares on the sides of a
/// right triangle. Each line is the relation solver's own answer for y; every drawn point is checked by substituting it into that answer, and the
/// crossing point is the solver's solution of the system.
/// </summary>
public static partial class SolutionVisuals
{
    private const int PlaneLimit = 10;
    private const int SlopeDenominatorLimit = 6;
    private const int LegLimit = 20;
    private const int HypotenuseLimit = 30;

    private static VisualScene? PlanePicture(VisualKind kind, ExpressionNode given) => kind switch
    {
        VisualKind.SlopeTriangle => SlopeScene(given),
        VisualKind.CrossingLines => Crossing(given),
        VisualKind.PythagoreanSquares => Pythagoras(given),
        _ => null
    };

    private static bool PlaneAgrees(VisualKind kind, ExpressionNode given, VisualScene scene) => kind switch
    {
        VisualKind.SlopeTriangle => SlopeAgrees(given, scene),
        VisualKind.CrossingLines => CrossingAgrees(given, scene),
        VisualKind.PythagoreanSquares => PythagorasAgrees(given, scene),
        _ => false
    };

    // ----- Lines from the engine -----

    /// <summary>
    /// The engine's line for an equation in x and y: the relation solver's answer for y, read as slope times x plus intercept. Equations whose
    /// solved form is not linear in x, or that have no y, are refused.
    /// </summary>
    private static bool EngineLine(ExpressionNode equation, out ExpressionNode solved, out Rational slope, out Rational intercept)
    {
        (solved, slope, intercept) = (equation, Rational.Zero, Rational.Zero);
        if (equation is not BinaryExpression { Operator: "=" }) return false;
        var names = SolverSupport.Symbols(equation).Distinct().ToList();
        if (!names.Contains("y") || names.Any(static n => n is not ("x" or "y"))) return false;
        var result = RelationSolver.Solve(new SolverRequest(equation, ["y"], SolveDomain.Real));
        if (result.Status != SolveStatus.Solved || result.Solutions is not FiniteSolutionSet { Entries.Length: 1 } set) return false;
        solved = set.Entries[0].Value;
        return LinearSide(solved, "x", out slope, out intercept);
    }

    /// <summary>The engine's y at a given x: the point is substituted into the solver's answer and evaluated exactly.</summary>
    private static Rational? EngineY(ExpressionNode solved, Rational x)
        => Exact(SymbolicEngine.Substitute(solved, new Dictionary<string, ExpressionNode>(StringComparer.Ordinal) { ["x"] = RationalExpression.From(x) }));

    private static bool OnEngineLine(ExpressionNode solved, Rational x, Rational y) => EngineY(solved, x) is { } value && value == y;

    private static string Point(Rational x, Rational y) => $"({Show(x)}, {Show(y)})";

    private static int PlaneRange(IEnumerable<Rational> values)
    {
        var reach = values.Select(Abs).DefaultIfEmpty(Rational.Zero).Max();
        return (int)Math.Clamp((long)Ceiling(reach).Numerator + 1, 5, PlaneLimit);
    }

    private static bool InPlane(CoordinatePlanePanel panel, Rational x, Rational y) => x >= R(panel.Min) && x <= R(panel.Max) && y >= R(panel.Min) && y <= R(panel.Max);

    private static bool WellFormedPlane(CoordinatePlanePanel panel)
        => panel.Min < panel.Max && panel.Max - panel.Min <= 2 * PlaneLimit && panel.Horizontal == "x" && panel.Vertical == "y"
            && panel.Points.All(p => InPlane(panel, p.X, p.Y)) && panel.Steps.All(s => s.Run != Rational.Zero && InPlane(panel, s.X, s.Y) && InPlane(panel, s.X + s.Run, s.Y + s.Rise));

    // ----- Slope triangle -----

    private static VisualScene? SlopeScene(ExpressionNode given)
    {
        if (!EngineLine(given, out var solved, out var m, out var b) || m == Rational.Zero || !b.Denominator.IsOne || m.Denominator > SlopeDenominatorLimit || Abs(m) > R(PlaneLimit) || Abs(b) > R(PlaneLimit)) return null;
        var run = new Rational(m.Denominator, System.Numerics.BigInteger.One);
        var rise = m * run;
        (Rational X, Rational Y)? found = null;
        foreach (var x0 in new[] { Rational.Zero, -run, R(-2) * run })
        {
            if (EngineY(solved, x0) is not { } y0 || EngineY(solved, x0 + run) is not { } y1) return null;
            if (new[] { x0, y0, x0 + run, y1 }.All(v => Abs(v) <= R(PlaneLimit))) { found = (x0, y0); break; }
        }
        if (found is not var (sx, sy)) return null;
        var (ex, ey) = (sx + run, sy + rise);
        var range = PlaneRange([b, sx, sy, ex, ey]);
        var line = new PlaneLine(m, b, ReadableMathFormatter.FormatSchool(given));
        CoordinatePlanePanel Plane(IReadOnlyList<PlanePoint> points, IReadOnlyList<SlopeStep> steps) => new("x", "y", -range, range, [line], points, steps);
        var intercept = new PlanePoint(Rational.Zero, b, Point(Rational.Zero, b));
        var start = new PlanePoint(sx, sy, Point(sx, sy));
        var slope = VisualNumber.Fraction(m);
        var upDown = rise > Rational.Zero ? "up" : "down";
        var frames = new List<VisualFrame>
        {
            Frame($"Solved for y, the equation is y = {ReadableMathFormatter.FormatSchool(solved)}. Its graph is a straight line that crosses the y axis at {Point(Rational.Zero, b)}.", ReadableMathFormatter.FormatSchool(given),
                Plane([intercept], [])),
            Frame($"Start on the line at {Point(sx, sy)} and go {Show(run)} to the right. That is the run.", ReadableMathFormatter.FormatSchool(given),
                Plane([start], [new SlopeStep(sx, sy, run, rise, ShowRise: false)])),
            Frame($"Then go {upDown} {Show(Abs(rise))} to land back on the line at {Point(ex, ey)}. That is the rise.", ReadableMathFormatter.FormatSchool(given),
                Plane([start, new PlanePoint(ex, ey, Point(ex, ey))], [new SlopeStep(sx, sy, run, rise)])),
            Frame($"The slope is rise over run: {Show(rise)} ÷ {Show(run)} = {slope}. Every {Show(run)} across, the line goes {upDown} {Show(Abs(rise))}.", $"slope = {slope}",
                Plane([start, new PlanePoint(ex, ey, Point(ex, ey), Highlight: true)], [new SlopeStep(sx, sy, run, rise)]))
        };
        return new(VisualKind.SlopeTriangle, "a slope triangle", slope, frames);
    }

    private static bool SlopeAgrees(ExpressionNode given, VisualScene scene)
    {
        if (!EngineLine(given, out var solved, out var m, out var b) || m == Rational.Zero || ParseAnswer(scene.Answer) is not { } shown || shown != m) return false;
        if (PanelsOf<CoordinatePlanePanel>(scene) is not { } panels) return false;
        foreach (var panel in panels)
        {
            if (!WellFormedPlane(panel) || panel.Lines.Count != 1 || panel.Lines[0].Slope != m || panel.Lines[0].Intercept != b) return false;
            if (panel.Points.Any(p => !OnEngineLine(solved, p.X, p.Y))) return false;
            if (panel.Steps.Any(s => !OnEngineLine(solved, s.X, s.Y) || !OnEngineLine(solved, s.X + s.Run, s.Y + s.Rise))) return false;
        }
        var step = Single1(panels[^1].Steps);
        return step is { ShowRun: true, ShowRise: true } && step.Rise / step.Run == m;
    }

    // ----- Two lines crossing -----

    private static bool SystemOfTwo(ExpressionNode given, out ExpressionNode first, out ExpressionNode second)
    {
        (first, second) = (given, given);
        if (given is not BinaryExpression { Operator: "and" or "&&" }) return false;
        var members = SystemSolver.Equations(given);
        if (members.Count != 2) return false;
        (first, second) = (members[0], members[1]);
        var names = SolverSupport.Symbols(given).Distinct().Order(StringComparer.Ordinal).ToList();
        return names.SequenceEqual(["x", "y"]);
    }

    /// <summary>The system solver's one exact solution, read by name so the order of the unknowns does not matter.</summary>
    private static bool EngineCrossing(ExpressionNode given, out Rational x, out Rational y)
    {
        (x, y) = (Rational.Zero, Rational.Zero);
        var result = RelationSolver.Solve(new SolverRequest(given, ["x", "y"], SolveDomain.Real));
        if (result.Status != SolveStatus.Solved || result.Solutions is not TupleSolutionSet { Tuples.Length: 1 } set) return false;
        var values = set.Tuples[0].Values;
        var (ix, iy) = (set.Unknowns.IndexOf("x"), set.Unknowns.IndexOf("y"));
        if (ix < 0 || iy < 0 || Exact(values[ix].Value) is not { } vx || Exact(values[iy].Value) is not { } vy) return false;
        (x, y) = (vx, vy);
        return true;
    }

    private static string PairText(Rational x, Rational y) => $"x = {Show(x)}, y = {Show(y)}";

    private static VisualScene? Crossing(ExpressionNode given)
    {
        if (!SystemOfTwo(given, out var first, out var second) || !EngineLine(first, out var solved1, out var m1, out var b1) || !EngineLine(second, out var solved2, out var m2, out var b2)) return null;
        if (!EngineCrossing(given, out var x, out var y)) return null;
        if (new[] { x, y, b1, b2 }.Any(static v => Abs(v) > R(PlaneLimit))) return null;
        var range = PlaneRange([x, y, b1, b2]);
        var line1 = new PlaneLine(m1, b1, ReadableMathFormatter.FormatSchool(first));
        var line2 = new PlaneLine(m2, b2, ReadableMathFormatter.FormatSchool(second), Dashed: true);
        CoordinatePlanePanel Plane(IReadOnlyList<PlaneLine> lines, IReadOnlyList<PlanePoint> points) => new("x", "y", -range, range, lines, points, []);
        var answer = PairText(x, y);
        var frames = new List<VisualFrame>
        {
            Frame($"Graph the first equation, {line1.Label}. Solved for y it is y = {ReadableMathFormatter.FormatSchool(solved1)}, drawn as a solid line through {Point(Rational.Zero, b1)}.", line1.Label,
                Plane([line1], [new PlanePoint(Rational.Zero, b1, Point(Rational.Zero, b1))])),
            Frame($"Graph the second equation, {line2.Label}. Solved for y it is y = {ReadableMathFormatter.FormatSchool(solved2)}, drawn as a dashed line through {Point(Rational.Zero, b2)}.", line2.Label,
                Plane([line1, line2], [new PlanePoint(Rational.Zero, b2, Point(Rational.Zero, b2))])),
            Frame($"The lines cross at {Point(x, y)}. That point is on both lines, so it makes both equations true: {answer}.", answer,
                Plane([line1, line2], [new PlanePoint(x, y, Point(x, y), Highlight: true)]))
        };
        return new(VisualKind.CrossingLines, "two lines crossing", answer, frames);
    }

    private static bool CrossingAgrees(ExpressionNode given, VisualScene scene)
    {
        if (!SystemOfTwo(given, out var first, out var second) || !EngineLine(first, out var solved1, out var m1, out var b1) || !EngineLine(second, out var solved2, out var m2, out var b2)) return false;
        if (!EngineCrossing(given, out var x, out var y) || scene.Answer != PairText(x, y) || PanelsOf<CoordinatePlanePanel>(scene) is not { } panels) return false;
        bool IsFirst(PlaneLine line) => line.Slope == m1 && line.Intercept == b1 && !line.Dashed;
        bool IsSecond(PlaneLine line) => line.Slope == m2 && line.Intercept == b2 && line.Dashed;
        foreach (var panel in panels)
        {
            if (!WellFormedPlane(panel) || panel.Steps.Count > 0 || panel.Lines.Count is < 1 or > 2 || !IsFirst(panel.Lines[0]) || (panel.Lines.Count == 2 && !IsSecond(panel.Lines[1]))) return false;
            // Every marked point lies on a drawn line, checked against the solver's own answers for y.
            if (panel.Points.Any(p => !OnEngineLine(solved1, p.X, p.Y) && !(panel.Lines.Count == 2 && OnEngineLine(solved2, p.X, p.Y)))) return false;
        }
        var last = panels[^1];
        var crossing = last.Points.Where(static p => p.Highlight).ToList();
        return last.Lines.Count == 2 && crossing.Count == 1 && crossing[0].X == x && crossing[0].Y == y && OnEngineLine(solved1, x, y) && OnEngineLine(solved2, x, y);
    }

    // ----- Squares on a right triangle -----

    private enum TriangleCase { Sum, Hypotenuse, Leg, Root }

    private static bool LiteralSquare(ExpressionNode node, long limit, out long side)
    {
        side = 0;
        return node is BinaryExpression { Operator: "^", Left: var b, Right: LiteralExpression { LiteralKind: LiteralKind.Integer, Value: "2" } } && PositiveInteger(b, limit, out side);
    }

    private static bool UnknownSquare(ExpressionNode node, out string name)
    {
        name = "";
        if (node is not BinaryExpression { Operator: "^", Left: SymbolExpression symbol, Right: LiteralExpression { LiteralKind: LiteralKind.Integer, Value: "2" } }) return false;
        name = symbol.Name;
        return true;
    }

    /// <summary>
    /// a² + b² with whole-number legs, c² = a² + b² for an unknown hypotenuse, or u² + a² = r² for an unknown leg, with the sides in either order.
    /// For the sum, <paramref name="a"/> and <paramref name="b"/> are the legs; for an unknown leg, <paramref name="b"/> is the hypotenuse.
    /// </summary>
    private static bool TriangleTerms(ExpressionNode given, out TriangleCase form, out long a, out long b, out string name)
    {
        (form, a, b, name) = (TriangleCase.Sum, 0, 0, "");
        if (given is BinaryExpression { Operator: "+", Left: var l, Right: var r } && LiteralSquare(l, LegLimit, out a) && LiteralSquare(r, LegLimit, out b)) return true;
        if (given is FunctionExpression { Name: "sqrt", Arguments: [BinaryExpression { Operator: "+", Left: var rl, Right: var rr }] } && LiteralSquare(rl, LegLimit, out a) && LiteralSquare(rr, LegLimit, out b))
        {
            (form, name) = (TriangleCase.Root, "c");
            return true;
        }
        if (given is not BinaryExpression { Operator: "=", Left: var left, Right: var right }) return false;
        foreach (var (one, other) in new[] { (left, right), (right, left) })
        {
            if (UnknownSquare(one, out name) && other is BinaryExpression { Operator: "+", Left: var p, Right: var q } && LiteralSquare(p, LegLimit, out a) && LiteralSquare(q, LegLimit, out b))
            {
                form = TriangleCase.Hypotenuse;
                return true;
            }
            if (LiteralSquare(one, HypotenuseLimit, out b) && other is BinaryExpression { Operator: "+", Left: var s, Right: var t }
                && ((UnknownSquare(s, out name) && LiteralSquare(t, LegLimit, out a)) || (UnknownSquare(t, out name) && LiteralSquare(s, LegLimit, out a))))
            {
                form = TriangleCase.Leg;
                return true;
            }
        }
        return false;
    }

    /// <summary>The exact hypotenuse for √(a² + b²), as the engine evaluates it. Null when the root does not come out whole or as a fraction.</summary>
    private static Rational? RootLength(ExpressionNode given) => Exact(given) is { } c && c > Rational.Zero ? c : null;

    /// <summary>The positive solution when the solver gives exactly −k and k; the negative one is not a length.</summary>
    private static Rational? PositiveLength(ExpressionNode given, string name)
        => EngineRoots(given, name) is [var negative, var positive] && positive > Rational.Zero && negative == -positive ? positive : null;

    private static VisualScene? Pythagoras(ExpressionNode given)
    {
        if (!TriangleTerms(given, out var form, out var a, out var b, out var name)) return null;
        var (sa, sb) = (R(a), R(b));
        var squareA = Exact(new BinaryExpression("^", LiteralExpression.Integer(a), LiteralExpression.Integer(2)));
        var squareB = Exact(new BinaryExpression("^", LiteralExpression.Integer(b), LiteralExpression.Integer(2)));
        if (squareA is not { } areaA || squareB is not { } areaB) return null;
        RightTrianglePanel Panel(Rational? s0, Rational? s1, Rational? s2, Rational? a0, Rational? a1, Rational? a2, string[] names) => new([s0, s1, s2], [a0, a1, a2], names);
        var frames = new List<VisualFrame>();
        string answer;
        switch (form)
        {
            case TriangleCase.Sum:
            {
                if (Exact(given) is not { } total) return null;
                string[] names = ["", "", "c"];
                var eq = ReadableMathFormatter.FormatSchool(given);
                frames.Add(Frame($"Draw a right triangle whose two shorter sides, the legs, are {a} and {b}.", eq, Panel(sa, sb, null, null, null, null, names)));
                frames.Add(Frame($"Build a square on each leg. Their areas are {a}² = {Show(areaA)} and {b}² = {Show(areaB)}.", eq, Panel(sa, sb, null, areaA, areaB, null, names)));
                frames.Add(Frame($"The square on the longest side, the hypotenuse c, has the same area as the two leg squares together: {Show(areaA)} + {Show(areaB)} = {Show(total)}.", $"{eq} = {Show(total)}",
                    Panel(sa, sb, null, areaA, areaB, total, names)));
                answer = Show(total);
                break;
            }
            case TriangleCase.Root:
            {
                if (RootLength(given) is not { } c) return null;
                var total = areaA + areaB;
                string[] names = ["", "", name];
                var eq = ReadableMathFormatter.FormatSchool(given);
                frames.Add(Frame($"{eq} is the length of the hypotenuse of a right triangle with legs {a} and {b}. Call it {name}.", eq, Panel(sa, sb, null, null, null, null, names)));
                frames.Add(Frame($"Build a square on each leg. Their areas are {a}² = {Show(areaA)} and {b}² = {Show(areaB)}.", eq, Panel(sa, sb, null, areaA, areaB, null, names)));
                frames.Add(Frame($"The square on the hypotenuse has the same area as the two leg squares together: {Show(areaA)} + {Show(areaB)} = {Show(total)}.", $"{name}² = {Show(total)}",
                    Panel(sa, sb, null, areaA, areaB, total, names)));
                frames.Add(Frame($"The hypotenuse is the side of a square of area {Show(total)}, so {eq} = √{Show(total)} = {Show(c)}.", $"{eq} = {Show(c)}",
                    Panel(sa, sb, c, areaA, areaB, total, names)));
                answer = Show(c);
                break;
            }
            case TriangleCase.Hypotenuse:
            {
                if (PositiveLength(given, name) is not { } c) return null;
                var total = areaA + areaB;
                string[] names = ["", "", name];
                var eq = ReadableMathFormatter.FormatSchool(given);
                frames.Add(Frame($"Draw a right triangle with legs {a} and {b}. The hypotenuse, {name}, is the side to find.", eq, Panel(sa, sb, null, null, null, null, names)));
                frames.Add(Frame($"Build a square on each leg. Their areas are {a}² = {Show(areaA)} and {b}² = {Show(areaB)}.", eq, Panel(sa, sb, null, areaA, areaB, null, names)));
                frames.Add(Frame($"The square on the hypotenuse has the same area as the two leg squares together: {Show(areaA)} + {Show(areaB)} = {Show(total)}.", $"{name}² = {Show(total)}",
                    Panel(sa, sb, null, areaA, areaB, total, names)));
                frames.Add(Frame($"{name}² = {Show(total)}, so {name} = {Show(c)}. The equation also has the solution {Show(-c)}, but a length cannot be negative.", $"{name} = {Show(c)}",
                    Panel(sa, sb, c, areaA, areaB, total, names)));
                answer = $"{name} = {Show(c)}";
                break;
            }
            default:
            {
                if (PositiveLength(given, name) is not { } leg) return null;
                var missing = areaB - areaA;
                string[] names = ["", name, ""];
                var eq = ReadableMathFormatter.FormatSchool(given);
                frames.Add(Frame($"Draw a right triangle with one leg {a} and hypotenuse {b}. The other leg, {name}, is the side to find.", eq, Panel(sa, null, sb, null, null, null, names)));
                frames.Add(Frame($"Build a square on each known side. Their areas are {a}² = {Show(areaA)} and {b}² = {Show(areaB)}.", eq, Panel(sa, null, sb, areaA, null, areaB, names)));
                frames.Add(Frame($"The two leg squares together make the hypotenuse square, so the missing square is {Show(areaB)} − {Show(areaA)} = {Show(missing)}.", $"{name}² = {Show(missing)}",
                    Panel(sa, null, sb, areaA, missing, areaB, names)));
                frames.Add(Frame($"{name}² = {Show(missing)}, so {name} = {Show(leg)}. The equation also has the solution {Show(-leg)}, but a length cannot be negative.", $"{name} = {Show(leg)}",
                    Panel(sa, leg, sb, areaA, missing, areaB, names)));
                answer = $"{name} = {Show(leg)}";
                break;
            }
        }
        return new(VisualKind.PythagoreanSquares, "squares on the sides of a right triangle", answer, frames);
    }

    private static bool PythagorasAgrees(ExpressionNode given, VisualScene scene)
    {
        if (!TriangleTerms(given, out var form, out var a, out var b, out var name) || PanelsOf<RightTrianglePanel>(scene) is not { } panels) return false;
        if (panels.Any(static p => p.Sides.Count != 3 || p.Areas.Count != 3 || p.Names.Count != 3)) return false;
        var last = panels[^1];
        foreach (var panel in panels)
            for (var i = 0; i < 3; i++)
            {
                if (panel.Sides[i] is { } side && (side <= Rational.Zero || (panel.Areas[i] is { } area && area != side * side))) return false;
                if (panel.Areas[i] is { } known && known <= Rational.Zero) return false;
                // A side or area once shown never changes from frame to frame.
                if ((panel.Sides[i] is { } s && last.Sides[i] != s) || (panel.Areas[i] is { } q && last.Areas[i] != q)) return false;
            }
        if (last.Areas.Any(static area => area is null) || last.Areas[0]!.Value + last.Areas[1]!.Value != last.Areas[2]!.Value) return false;
        switch (form)
        {
            case TriangleCase.Sum:
                return ScalarAgrees(given, scene, out var expected) && panels[0].Sides[0] == R(a) && panels[0].Sides[1] == R(b) && last.Areas[2] == expected;
            case TriangleCase.Root:
                return RootLength(given) is { } root && scene.Answer == Show(root) && panels[0].Sides[0] == R(a) && panels[0].Sides[1] == R(b) && panels[0].Sides[2] is null && last.Sides[2] == root;
            case TriangleCase.Hypotenuse:
                return PositiveLength(given, name) is { } c && scene.Answer == $"{name} = {Show(c)}" && panels[0].Sides[0] == R(a) && panels[0].Sides[1] == R(b) && panels[0].Sides[2] is null && last.Sides[2] == c;
            default:
                return PositiveLength(given, name) is { } leg && scene.Answer == $"{name} = {Show(leg)}" && panels[0].Sides[0] == R(a) && panels[0].Sides[2] == R(b) && panels[0].Sides[1] is null && last.Sides[1] == leg;
        }
    }
}
