using System.Numerics;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Solving;

/// <summary>
/// More pictures drawn from the engine's own results: number bonds, a hundredths grid, a percent bar and unit cubes, plus number lines,
/// coordinate grids and squares on a right triangle. As with every picture, the check that follows reads the panels back and compares them with
/// the engine, so a picture that disagrees with the engine is never offered.
/// </summary>
public static partial class SolutionVisuals
{
    private const int BondLimit = 100;
    private const int CubeSideLimit = 6;

    private static bool IsPicture(VisualKind kind) => kind is VisualKind.NumberBond or VisualKind.HundredthsGrid or VisualKind.FractionNumberLine or VisualKind.PercentBar
        or VisualKind.SlopeTriangle or VisualKind.CrossingLines or VisualKind.PythagoreanSquares or VisualKind.UnitCubes or VisualKind.InequalityLine or VisualKind.AbsoluteValue;

    private static string PictureLabel(VisualKind kind) => kind switch
    {
        VisualKind.NumberBond => "Number bond",
        VisualKind.HundredthsGrid => "Hundredths grid",
        VisualKind.FractionNumberLine => "Fraction number line",
        VisualKind.PercentBar => "Percent bar",
        VisualKind.SlopeTriangle => "Slope triangle",
        VisualKind.CrossingLines => "Graph both lines",
        VisualKind.PythagoreanSquares => "Squares on the sides",
        VisualKind.UnitCubes => "Unit cubes",
        VisualKind.InequalityLine => "Inequality on a number line",
        VisualKind.AbsoluteValue => "Distance on a number line",
        _ => kind.ToString()
    };

    private static VisualScene? BuildPicture(VisualKind kind, ExpressionNode given) => kind switch
    {
        VisualKind.NumberBond => Bond(given),
        VisualKind.HundredthsGrid => Grid(given),
        VisualKind.PercentBar => PercentBar(given),
        VisualKind.UnitCubes => Cubes(given),
        _ => LinePicture(kind, given)
    };

    private static bool PictureAgrees(VisualKind kind, ExpressionNode given, VisualScene scene) => kind switch
    {
        VisualKind.NumberBond => ScalarAgrees(given, scene, out var expected) && BondAgrees(given, scene, expected),
        VisualKind.HundredthsGrid => ScalarAgrees(given, scene, out var expected) && GridAgrees(scene, expected),
        VisualKind.PercentBar => ScalarAgrees(given, scene, out var expected) && PercentOf(given, out _, out _) && ScalesAgree(kind, given, scene, expected),
        VisualKind.UnitCubes => ScalarAgrees(given, scene, out var expected) && CubesAgree(given, scene, expected),
        _ => LinePictureAgrees(kind, given, scene)
    };

    /// <summary>The scene's answer must read back to the engine's one exact value.</summary>
    private static bool ScalarAgrees(ExpressionNode given, VisualScene scene, out Rational expected)
    {
        expected = Rational.Zero;
        if (EngineValue(given) is not { } value || ParseAnswer(scene.Answer) is not { } shown || shown != value) return false;
        expected = value;
        return true;
    }

    private static List<T>? PanelsOf<T>(VisualScene scene) where T : VisualPanel
    {
        if (scene.Frames.Count == 0 || scene.Frames.Any(static f => f.Panels.Count != 1 || f.Panels[0] is not T)) return null;
        return [.. scene.Frames.Select(static f => (T)f.Panels[0])];
    }

    // ----- Number bond -----

    private static bool BondOperands(ExpressionNode given, out bool adding, out long a, out long b)
    {
        adding = false;
        a = b = 0;
        if (given is not BinaryExpression { Operator: "+" or "-" } binary || !Int(binary.Left, out a) || !Int(binary.Right, out b)) return false;
        adding = binary.Operator == "+";
        return true;
    }

    private static VisualScene? Bond(ExpressionNode given)
    {
        if (!BondOperands(given, out var adding, out var a, out var b) || Exact(given) is not { } answer || answer < Rational.Zero) return null;
        var whole = adding ? answer : R(a);
        if (whole > R(BondLimit)) return null;
        var sign = adding ? "+" : "−";
        var question = $"{a} {sign} {b}";
        var done = $"{question} = {Show(answer)}";
        List<VisualFrame> frames = adding
            ? [
                Frame($"The two parts are {a} and {b}. The whole they make together is still to be found.", question, new NumberBondPanel(answer, R(a), R(b), Hidden: 0)),
                Frame($"Put the parts together: {a} and {b} make {Show(answer)}, so the whole is {Show(answer)}.", done, new NumberBondPanel(answer, R(a), R(b)))
            ]
            : [
                Frame($"The whole is {a} and one part is {b}. The other part is still to be found.", question, new NumberBondPanel(R(a), R(b), answer, Hidden: 2)),
                Frame($"{b} and {Show(answer)} make {a}, so the missing part is {Show(answer)}.", done, new NumberBondPanel(R(a), R(b), answer))
            ];
        return new(VisualKind.NumberBond, "a number bond", Show(answer), frames);
    }

    private static bool BondAgrees(ExpressionNode given, VisualScene scene, Rational expected)
    {
        if (!BondOperands(given, out var adding, out var a, out var b) || PanelsOf<NumberBondPanel>(scene) is not { } panels) return false;
        if (panels.Any(static p => p.Whole != p.First + p.Second || p.First < Rational.Zero || p.Second < Rational.Zero || p.Hidden is < -1 or > 2)) return false;
        var first = panels[0];
        var last = panels[^1];
        if (last.Hidden != -1) return false;
        return adding
            ? first.First == R(a) && first.Second == R(b) && first.Hidden == 0 && last.Whole == expected
            : first.Whole == R(a) && first.First == R(b) && first.Hidden == 2 && last.Second == expected && last.Whole == R(a);
    }

    // ----- Hundredths grid -----

    private static VisualScene? Grid(ExpressionNode given)
    {
        if (given is not LiteralExpression { LiteralKind: LiteralKind.Decimal } || Exact(given) is not { } value) return null;
        if (value <= Rational.Zero || value >= Rational.One || !(value * R(100)).Denominator.IsOne) return null;
        var shaded = (int)(value * R(100)).Numerator;
        var (tenths, hundredths) = (shaded / 10, shaded % 10);
        var text = Show(value);
        var equation = $"{text} = {shaded}/100";
        var frames = new List<VisualFrame>
        {
            Frame("The grid is one whole cut into 100 equal squares. Each square is one hundredth, 0.01, and each column of ten squares is one tenth, 0.1.", text, new HundredthsGridPanel(0, 0))
        };
        if (tenths > 0)
            frames.Add(Frame($"Shade {tenths} full {(tenths == 1 ? "column" : "columns")}: {tenths} {(tenths == 1 ? "tenth is" : "tenths are")} {Show(R(tenths) / R(10))}.", hundredths == 0 ? equation : text, new HundredthsGridPanel(tenths, 0)));
        if (hundredths > 0)
            frames.Add(Frame($"Shade {hundredths} more {(hundredths == 1 ? "square" : "squares")}. {shaded} of the 100 squares are shaded, so {text} is {shaded} hundredths.", equation, new HundredthsGridPanel(tenths, hundredths)));
        return new(VisualKind.HundredthsGrid, "a hundredths grid", text, frames);
    }

    private static bool GridAgrees(VisualScene scene, Rational expected)
    {
        if (PanelsOf<HundredthsGridPanel>(scene) is not { } panels) return false;
        if (panels.Any(static p => p.Tenths is < 0 or > 10 || p.Hundredths is < 0 or > 9 || p.Shaded > 100)) return false;
        for (var i = 1; i < panels.Count; i++)
            if (panels[i].Shaded < panels[i - 1].Shaded) return false;
        return panels[0].Shaded == 0 && R(panels[^1].Shaded) / R(100) == expected;
    }

    // ----- Percent bar -----

    private static VisualScene? PercentBar(ExpressionNode given)
    {
        if (!PercentOf(given, out var percent, out var whole) || Exact(given) is not { } answer || percent == 100) return null;
        var rate = R(whole) / R(100);
        Rational At(long p) => R(p) * rate;
        var g = Gcd(percent, 100);
        var step = 100 / g <= ScaleTickLimit ? g : 10;
        var ticks = Enumerable.Range(0, (int)(100 / step) + 1).Select(i => (long)i * step).Append(percent).Distinct().Order().ToList();
        ScalePair Pair(long p, bool reveal) => new(R(p), At(p), Highlight: p == percent && reveal, BottomHidden: p == percent && !reveal);
        var eq = $"{percent}% of {whole}";
        var frames = new List<VisualFrame>
        {
            Frame($"The whole bar stands for {whole}, which is 100%. Percent is written above the bar and the amount below it.", eq,
                new PairedScalePanel(ScaleStyle.PercentBar, "percent", "amount", [new(R(0), R(0)), Pair(percent, false), new(R(100), R(whole))], [], "%")),
            Frame($"Cut the bar into {100 / step} equal parts. Each part is {step}% and stands for {Show(At(step))}, because {whole} ÷ {100 / step} = {Show(At(step))}.", eq,
                new PairedScalePanel(ScaleStyle.PercentBar, "percent", "amount", [.. ticks.Select(t => Pair(t, false))], [], "%")),
            Frame($"Shade the bar up to {percent}%. The shaded part stands for {Show(answer)}, so {percent}% of {whole} is {Show(answer)}.", $"{eq} = {Show(answer)}",
                new PairedScalePanel(ScaleStyle.PercentBar, "percent", "amount", [.. ticks.Select(t => Pair(t, true))], [], "%"))
        };
        return new(VisualKind.PercentBar, "a percent bar", Show(answer), frames);
    }

    // ----- Unit cubes -----

    private static bool CubeFactors(ExpressionNode given, out long length, out long width, out long height)
    {
        length = width = height = 0;
        return given is BinaryExpression { Operator: "*", Left: BinaryExpression { Operator: "*", Left: var l, Right: var w }, Right: var h }
            && PositiveInteger(l, CubeSideLimit, out length) && PositiveInteger(w, CubeSideLimit, out width) && PositiveInteger(h, CubeSideLimit, out height);
    }

    private static VisualScene? Cubes(ExpressionNode given)
    {
        if (!CubeFactors(given, out var l, out var w, out var h) || Exact(given) is not { } volume || volume > R(MaxObjects)) return null;
        var (length, width, height) = ((int)l, (int)w, (int)h);
        var layer = length * width;
        var question = $"{l} × {w} × {h}";
        var frames = new List<VisualFrame>
        {
            Frame($"Each cube is one cubic unit. The bottom layer is {l} cubes long and {w} cubes wide, so it holds {l} × {w} = {layer} cubes.", question, new UnitCubePanel(length, width, height, 1))
        };
        if (height > 1)
            frames.Add(Frame($"Stack {h} equal layers of {layer} cubes. The prism holds {layer} × {h} = {Show(volume)} cubes, so its volume is {Show(volume)} cubic units.", $"{question} = {Show(volume)}", new UnitCubePanel(length, width, height, height)));
        else
            frames[0] = frames[0] with { Description = frames[0].Description + $" With one layer, the volume is {Show(volume)} cubic units.", Equation = $"{question} = {Show(volume)}" };
        return new(VisualKind.UnitCubes, "unit cubes", Show(volume), frames);
    }

    private static bool CubesAgree(ExpressionNode given, VisualScene scene, Rational expected)
    {
        if (!CubeFactors(given, out var l, out var w, out var h) || PanelsOf<UnitCubePanel>(scene) is not { } panels) return false;
        if (panels.Any(p => p.Length != l || p.Width != w || p.Height != h || p.Layers < 1 || p.Layers > p.Height || p.Cubes > MaxObjects)) return false;
        return panels[0].Layers == 1 && panels[^1].Layers == panels[^1].Height && R(panels[^1].Cubes) == expected;
    }
}
