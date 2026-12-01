using System.Globalization;
using System.Text;

namespace VoltaMathEngine.Solving;

public enum VisualShape { Circle, Square, Triangle, Star, Diamond }

public enum VisualKind { Addition, Subtraction, Multiplication, Division, PlaceValue, Fractions, UnknownQuantity, NumberLine, OrderOfOperations, TenFrames, AreaModel, FractionCircles, FractionWall, OpenNumberLine, AlgebraTiles, IntegerChips, TapeDiagram, DoubleNumberLine, RatioTable, Hanger, NumberBond, HundredthsGrid, FractionNumberLine, PercentBar, SlopeTriangle, CrossingLines, PythagoreanSquares, UnitCubes, InequalityLine, AbsoluteValue }

/// <summary>
/// One object in a picture. Tone 0 is the first quantity (drawn filled), tone 1 the second (drawn as an outline) and tone 2 a negative one (a
/// hatched outline), so none of them depends on colour alone. A labelled item is a container for an unknown such as x.
/// </summary>
public readonly record struct VisualItem(int Tone, bool Struck = false, string? Label = null);

/// <summary>A run of items, optionally inside a box, or an operator sign such as + or = standing between runs.</summary>
public sealed record VisualGroup(IReadOnlyList<VisualItem> Items, bool Boxed = false, string? Label = null, string? Operator = null)
{
    public static VisualGroup Of(int count, int tone = 0, bool boxed = false, string? label = null, int struck = 0)
        => new([.. Enumerable.Range(0, count).Select(i => new VisualItem(tone, i >= count - struck))], boxed, label);

    public static VisualGroup Sign(string text) => new([], Operator: text);
}

/// <summary>One panel of a frame. The renderer draws each kind; the text form describes it in words.</summary>
public abstract record VisualPanel;

public sealed record ItemsPanel(IReadOnlyList<VisualGroup> Groups, string? Trailing = null) : VisualPanel;

/// <summary>
/// Base-ten blocks. Index 0 is ones, then tens, hundreds and thousands. Struck counts are the blocks being taken away. Hollow blocks are a second
/// quantity, drawn as outlines so they are told apart from the first without relying on colour.
/// </summary>
public sealed record PlaceValuePanel(string Label, IReadOnlyList<int> Counts, IReadOnlyList<int> Struck, IReadOnlyList<string> Vertical, bool Hollow = false) : VisualPanel;

/// <summary>
/// A bar cut into equal parts. Shaded parts are the first quantity; outlined parts (a bold inner outline stippled with dots) are the second; struck
/// parts are taken away. Hatching is kept for negative amounts only, so a second quantity that is not negative is never hatched.
/// </summary>
public sealed record FractionBarPanel(string Label, int Parts, int Shaded, int Outlined, int Struck, string Text) : VisualPanel;

public sealed record NumberLinePanel(int Min, int Max, int From, int? To, string? JumpLabel) : VisualPanel;

/// <summary>An expression as text with the operation about to be worked picked out. Start and length are in characters of <see cref="Text"/>.</summary>
public sealed record ExpressionPanel(string Text, int HighlightStart, int HighlightLength) : VisualPanel;

/// <summary>One state of the picture. Description is the sentence a screen reader and the language model both receive.</summary>
public sealed record VisualFrame(string Description, string Equation, IReadOnlyList<VisualPanel> Panels);

/// <summary>
/// A solution drawn as a sequence of frames. It is built only from the engine's own working and is checked against the engine's value before it is
/// offered, so the picture, the equation and the answer cannot disagree.
/// </summary>
public sealed record VisualScene(VisualKind Kind, string Title, string Answer, IReadOnlyList<VisualFrame> Frames, VisualShape Shape = VisualShape.Circle)
{
    /// <summary>The scene as parsed text for the language model: what the student sees, frame by frame, in words. Never an image.</summary>
    public string ToText()
    {
        var text = new StringBuilder("Visual aid, " + Title + ", in " + Frames.Count.ToString(CultureInfo.InvariantCulture) + " frames:\n");
        for (var i = 0; i < Frames.Count; i++)
            text.Append("Frame ").Append(i + 1).Append(": ").Append(Frames[i].Description).Append(" (").Append(Frames[i].Equation).Append(")\n");
        return text.ToString().TrimEnd();
    }
}

/// <summary>A visual the planner can build for a problem, as offered to the user when more than one fits.</summary>
public sealed record VisualOption(VisualKind Kind, string Label);

/// <summary>
/// A trade between neighbouring place-value columns: <see cref="FromCount"/> blocks of column <see cref="FromColumn"/> are handed in for
/// <see cref="ToCount"/> blocks of column <see cref="ToColumn"/>. Columns count from 0 for ones. Both sides always have the same value.
/// </summary>
public sealed record TradePanel(int FromColumn, int FromCount, int ToColumn, int ToCount) : VisualPanel;

/// <summary>Ten frames of five by two cells. Each inner list fills one frame from the top-left, at most ten counters to a frame.</summary>
public sealed record TenFramePanel(IReadOnlyList<IReadOnlyList<VisualItem>> Frames, string? Trailing = null) : VisualPanel;

/// <summary>
/// A rectangle whose sides are split by place value and drawn exactly to scale on both sides, however thin a part is; a label that does not fit
/// its part is placed outside the rectangle with a leader line instead of widening the part. Cells are row-major, one per (down, across) pair;
/// a null cell has not been worked yet.
/// </summary>
public sealed record AreaModelPanel(IReadOnlyList<long> Across, IReadOnlyList<long> Down, IReadOnlyList<long?> Cells) : VisualPanel;

/// <summary>
/// One circle cut into equal sectors: shaded first (the first quantity), then outlined and dotted (the second quantity), then struck (taken away),
/// the rest empty. None of these is hatched; hatching means a negative amount.
/// </summary>
public sealed record FractionCircle(int Parts, int Shaded, int Outlined = 0, int Struck = 0);

/// <summary>One fraction drawn as one or more circles, with its written form and the sign that joins it to the group before.</summary>
public sealed record FractionCircleGroup(IReadOnlyList<FractionCircle> Circles, string Caption, string? Operator = null);

public sealed record FractionCirclesPanel(IReadOnlyList<FractionCircleGroup> Groups) : VisualPanel;

/// <summary>
/// One row of a fraction wall: the whole cut into <see cref="Parts"/> equal pieces, shaded first (the first quantity), then outlined and dotted (the
/// second quantity), then struck (taken away). None of these is hatched; hatching means a negative amount.
/// </summary>
public sealed record FractionWallRow(int Parts, int Shaded, int Outlined, int Struck, string Label);

/// <summary>A point on the wall where two rows line up, as an exact fraction of the whole.</summary>
public sealed record FractionMark(long Top, long Bottom);

/// <summary>Rows of equal length, each one whole, stacked so equal fractions line up. Marks are dashed lines across every row.</summary>
public sealed record FractionWallPanel(IReadOnlyList<FractionWallRow> Rows, IReadOnlyList<FractionMark> Marks) : VisualPanel;

/// <summary>
/// A number line with only the numbers that matter: a start and a run of signed jumps, each landing labelled. Every jump is drawn to one common
/// scale, so its length is in proportion to its value. <see cref="Planned"/> is the whole run of jumps the finished line makes; when given,
/// <see cref="Jumps"/> must begin it, and every frame of the line is laid out from it so the scale and the line stay the same from frame to frame.
/// </summary>
public sealed record OpenNumberLinePanel(long Start, IReadOnlyList<long> Jumps, IReadOnlyList<long>? Planned = null) : VisualPanel;

/// <summary>
/// A pan balance. Each pan holds groups of items; a labelled item weighs the unknown. Tilt is 0 when level, −1 when the left pan sits lower and 1
/// when the right pan does. Struck items have been taken off and weigh nothing.
/// </summary>
public sealed record BalancePanel(IReadOnlyList<VisualGroup> Left, IReadOnlyList<VisualGroup> Right, int Tilt) : VisualPanel;
