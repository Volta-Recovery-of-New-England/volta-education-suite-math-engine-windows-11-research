using System.Globalization;
using System.Numerics;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Solving;

/// <summary>An algebra tile. x tiles are long and unit tiles small; negative tiles are drawn hollow and hatched, never told apart by colour alone.</summary>
public enum TileKind { X, NegativeX, One, NegativeOne }

/// <summary>
/// One tile on a side of an equation. Struck tiles are being removed on this step, either as a zero pair or as the same amount taken from both
/// sides; they are drawn crossed out and faded. Added tiles were put on both sides on this step and are marked so the move can be followed.
/// </summary>
public readonly record struct Tile(TileKind Kind, bool Struck = false, bool Added = false)
{
    /// <summary>The tile's value when the unknown is <paramref name="x"/>.</summary>
    public Rational ValueAt(Rational x) => Kind switch
    {
        TileKind.X => x,
        TileKind.NegativeX => -x,
        TileKind.One => Rational.One,
        _ => -Rational.One
    };
}

/// <summary>How a two-sided equation picture is drawn: a balance beam with pans, an equation mat for sides that hold negative tiles, or a hanger.</summary>
public enum TileStyle { Balance, Mat, Hanger }

/// <summary>
/// The two sides of a linear equation as tiles. When <see cref="Groups"/> is more than one, each side is split into that many equal groups.
/// Every frame must balance at the engine's solution, with and without the struck tiles, which the scene check confirms.
/// </summary>
public sealed record TileBalancePanel(IReadOnlyList<Tile> Left, IReadOnlyList<Tile> Right, TileStyle Style, string Variable, int Groups = 1) : VisualPanel;

/// <summary>
/// Integer chips on a mat. Positive chips are filled and marked +, negative chips hollow, hatched and marked −. The first <see cref="Pairs"/>
/// positive and negative chips stand in columns as zero pairs, ringed; cancelled pairs are crossed out. Taken chips are removed from the end of
/// their row, crossed out and faded.
/// </summary>
public sealed record ChipsPanel(int Positive, int Negative, int Pairs = 0, bool PairsCancelled = false, int TakenPositive = 0, int TakenNegative = 0) : VisualPanel
{
    /// <summary>The value the chips on the mat stand for once taken chips are gone. Zero pairs add nothing, whether or not they are cancelled.</summary>
    public int Value => Positive - TakenPositive - (Negative - TakenNegative);
}

/// <summary>
/// How a tape segment is drawn: filled for a known amount, a plain outline for the unknown, and a bold inner outline with dots for a second known
/// amount. Hatching is kept for negative amounts, so a positive amount is never hatched.
/// </summary>
public enum TapeFill { Solid, Unknown, Outlined }

/// <summary>A piece of a tape. Width is in the tape's common unit; Value is the amount it stands for when the picture knows it.</summary>
public sealed record TapeSegment(string Text, TapeFill Fill, Rational Width, Rational? Value = null, bool Struck = false);

public sealed record TapeRow(string Label, IReadOnlyList<TapeSegment> Segments);

/// <summary>A bracket under segments <see cref="From"/> to <see cref="To"/> (inclusive) of one row, naming their total.</summary>
public sealed record TapeBrace(int Row, int From, int To, string Text, Rational? Value = null);

/// <summary>A tape diagram: rows of segments on one common scale, with brackets naming totals.</summary>
public sealed record TapePanel(IReadOnlyList<TapeRow> Rows, IReadOnlyList<TapeBrace> Braces) : VisualPanel;

/// <summary>How two proportional scales are drawn: two number lines that share ticks, a ratio table, or a percent bar.</summary>
public enum ScaleStyle { DoubleNumberLine, RatioTable, PercentBar }

/// <summary>A pair of matching values on the two scales. A hidden value is still to be found and is shown as a question mark.</summary>
public sealed record ScalePair(Rational Top, Rational Bottom, bool Highlight = false, bool TopHidden = false, bool BottomHidden = false);

/// <summary>An arrow between two columns of a ratio table: both values in column <see cref="To"/> are those in <see cref="From"/> times <see cref="Factor"/>.</summary>
public sealed record ScaleArrow(int From, int To, Rational Factor);

/// <summary>
/// Two quantities that grow in proportion, as a double number line, a ratio table or a percent bar. Every pair must keep the same ratio, which the
/// scene check confirms. <see cref="TopSuffix"/> is written after top values, such as a percent sign.
/// </summary>
public sealed record PairedScalePanel(ScaleStyle Style, string TopLabel, string BottomLabel, IReadOnlyList<ScalePair> Pairs, IReadOnlyList<ScaleArrow> Arrows, string TopSuffix = "") : VisualPanel;

/// <summary>
/// Writes an exact value the way a picture shows it: a whole number, a terminating decimal of up to three places, or otherwise a fraction, with a
/// true minus sign. Every form reads back to the same exact value.
/// </summary>
public static class VisualNumber
{
    private const int DecimalPlaces = 3;

    public static string Format(Rational value)
    {
        var sign = value.Numerator.Sign < 0 ? "−" : "";
        var top = BigInteger.Abs(value.Numerator);
        var bottom = value.Denominator;
        if (bottom.IsOne) return sign + top.ToString(CultureInfo.InvariantCulture);
        var scale = BigInteger.One;
        for (var places = 1; places <= DecimalPlaces; places++)
        {
            scale *= 10;
            if (!(scale % bottom).IsZero) continue;
            var digits = (top * (scale / bottom)).ToString(CultureInfo.InvariantCulture).PadLeft(places + 1, '0');
            return sign + digits[..^places] + "." + digits[^places..];
        }
        return $"{sign}{top.ToString(CultureInfo.InvariantCulture)}/{bottom.ToString(CultureInfo.InvariantCulture)}";
    }

    /// <summary>Writes an exact value as a whole number or a fraction in lowest terms, never as a decimal, with a true minus sign.</summary>
    public static string Fraction(Rational value)
    {
        var sign = value.Numerator.Sign < 0 ? "−" : "";
        var top = BigInteger.Abs(value.Numerator).ToString(CultureInfo.InvariantCulture);
        return value.Denominator.IsOne ? sign + top : $"{sign}{top}/{value.Denominator.ToString(CultureInfo.InvariantCulture)}";
    }

    public static Rational? Parse(string text)
    {
        var plain = text.Replace("−", "-", StringComparison.Ordinal).Trim();
        var parts = plain.Split('/');
        if (parts.Length == 2)
            return BigInteger.TryParse(parts[0], NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture, out var top) && BigInteger.TryParse(parts[1], NumberStyles.None, CultureInfo.InvariantCulture, out var bottom) && !bottom.IsZero ? new Rational(top, bottom) : null;
        if (parts.Length != 1) return null;
        var point = plain.IndexOf('.', StringComparison.Ordinal);
        var places = point < 0 ? 0 : plain.Length - point - 1;
        return BigInteger.TryParse(point < 0 ? plain : plain.Remove(point, 1), NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture, out var whole) && places <= 18 ? new Rational(whole, BigInteger.Pow(10, places)) : null;
    }
}
