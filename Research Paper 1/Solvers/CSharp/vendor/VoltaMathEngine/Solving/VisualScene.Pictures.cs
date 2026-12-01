using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Solving;

/// <summary>
/// A number bond: a whole in the top circle and its two parts below. <see cref="Hidden"/> picks the circle still to be found, shown as a question
/// mark: 0 for the whole, 1 or 2 for a part, and -1 when every circle is filled in. The whole is always the sum of the parts.
/// </summary>
public sealed record NumberBondPanel(Rational Whole, Rational First, Rational Second, int Hidden = -1) : VisualPanel;

/// <summary>
/// A hundredths grid: one whole cut into ten columns of ten squares. <see cref="Tenths"/> full columns are shaded, then <see cref="Hundredths"/>
/// more single squares. The shaded part of the grid is the decimal shown.
/// </summary>
public sealed record HundredthsGridPanel(int Tenths, int Hundredths) : VisualPanel
{
    public int Shaded => Tenths * 10 + Hundredths;
}

/// <summary>
/// A rectangular prism built from unit cubes. <see cref="Layers"/> of the <see cref="Height"/> layers are filled in; the rest of the prism is
/// drawn as a dashed outline. Each layer holds <see cref="Length"/> by <see cref="Width"/> cubes.
/// </summary>
public sealed record UnitCubePanel(int Length, int Width, int Height, int Layers) : VisualPanel
{
    public int Cubes => Length * Width * Layers;
}

/// <summary>A point on a number line. A filled point is included; an open point is a boundary that is not. Highlighted points are the answer.</summary>
public sealed record LinePoint(Rational Value, string Label, bool Filled = true, bool Highlight = false);

/// <summary>A jump along a number line from one value to another, drawn as an arrowed arc with its label.</summary>
public sealed record LineJump(Rational From, Rational To, string Label);

/// <summary>A shaded stretch of a number line. A null end runs off that side of the line and is drawn as an arrow.</summary>
public sealed record LineRay(Rational? From, Rational? To);

/// <summary>A bracket under a number line marking the distance between two values.</summary>
public sealed record LineSpan(Rational From, Rational To, string Label);

/// <summary>
/// A number line from <see cref="Min"/> to <see cref="Max"/> with a tick every <see cref="Step"/>. With <see cref="FractionLabels"/> the ticks are
/// written as fractions, otherwise as whole numbers or decimals.
/// </summary>
public sealed record RationalLinePanel(Rational Min, Rational Max, Rational Step, bool FractionLabels, IReadOnlyList<LinePoint> Points, IReadOnlyList<LineJump> Jumps, IReadOnlyList<LineRay> Rays, IReadOnlyList<LineSpan> Spans) : VisualPanel;

/// <summary>A straight line on a coordinate grid, through (0, <see cref="Intercept"/>) with the given slope. A second line is drawn dashed.</summary>
public sealed record PlaneLine(Rational Slope, Rational Intercept, string Label, bool Dashed = false);

/// <summary>A labelled point on a coordinate grid. A highlighted point is the answer.</summary>
public sealed record PlanePoint(Rational X, Rational Y, string Label, bool Highlight = false);

/// <summary>A slope triangle starting at (X, Y): across by <see cref="Run"/>, then up or down by <see cref="Rise"/>. Each leg can be shown or not yet.</summary>
public sealed record SlopeStep(Rational X, Rational Y, Rational Run, Rational Rise, bool ShowRun = true, bool ShowRise = true);

/// <summary>A square coordinate grid from <see cref="Min"/> to <see cref="Max"/> on both axes, with lines, points and slope triangles.</summary>
public sealed record CoordinatePlanePanel(string Horizontal, string Vertical, int Min, int Max, IReadOnlyList<PlaneLine> Lines, IReadOnlyList<PlanePoint> Points, IReadOnlyList<SlopeStep> Steps) : VisualPanel;

/// <summary>
/// A right triangle with a square drawn on each side. Index 0 and 1 are the legs and index 2 the hypotenuse. A null side or area is not known
/// yet and is shown by its name or a question mark. Wherever both a side and its area are known, the area is the side squared.
/// </summary>
public sealed record RightTrianglePanel(IReadOnlyList<Rational?> Sides, IReadOnlyList<Rational?> Areas, IReadOnlyList<string> Names) : VisualPanel;
