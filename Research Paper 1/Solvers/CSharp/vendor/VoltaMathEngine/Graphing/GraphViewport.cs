using System.Numerics;

namespace VoltaMathEngine.Graphing;

public readonly record struct GraphCoordinate(double X, double Y)
{
    public bool IsFinite => double.IsFinite(X) && double.IsFinite(Y);
}

public readonly record struct GraphScreenPoint(double X, double Y)
{
    public bool IsFinite => double.IsFinite(X) && double.IsFinite(Y);
}

public readonly record struct GraphSize(double Width, double Height)
{
    public GraphSize Validate() => Width is <= 0 or > 1_000_000 || Height is <= 0 or > 1_000_000
        ? throw new ArgumentOutOfRangeException(nameof(Width), "Graph dimensions must be positive and bounded.") : this;
}

public static class GraphAxisScale
{
    private const int MaximumTicks = 2048;

    public static double ChooseTickStep(double span, int desiredTicks = 8)
    {
        if (!double.IsFinite(span) || span <= 0 || desiredTicks < 2) throw new ArgumentOutOfRangeException(nameof(span));
        var raw = span / desiredTicks;
        var magnitude = Math.Pow(10, Math.Floor(Math.Log10(raw)));
        var normalized = raw / magnitude;
        var factor = normalized <= 1 ? 1 : normalized <= 2 ? 2 : normalized <= 5 ? 5 : 10;
        return factor * magnitude;
    }

    public static string FormatTick(double value, double step)
    {
        if (!double.IsFinite(value) || !double.IsFinite(step) || step <= 0) throw new ArgumentOutOfRangeException(nameof(step));
        var decimals = Math.Clamp((int)Math.Ceiling(-Math.Log10(step)) + 1, 0, 8);
        if (Math.Abs(value) <= step * Math.Pow(10, -decimals) * .5) value = 0;
        return value.ToString(decimals == 0 ? "0" : $"0.{new string('#', decimals)}", System.Globalization.CultureInfo.InvariantCulture);
    }

    public static IReadOnlyList<double> EnumerateTicks(double minimum, double maximum, double step)
    {
        if (!double.IsFinite(minimum) || !double.IsFinite(maximum) || minimum > maximum || !double.IsFinite(step) || step <= 0)
            throw new ArgumentOutOfRangeException(nameof(step));

        var first = Math.Ceiling(minimum / step) * step;
        if (!double.IsFinite(first)) first = minimum;
        var ticks = new List<double>(Math.Min(MaximumTicks, 32));
        for (var index = 0; index < MaximumTicks && double.IsFinite(first); index++)
        {
            var value = first + index * step;
            if (!double.IsFinite(value) || value > maximum) break;
            if (ticks.Count == 0 || value > ticks[^1]) ticks.Add(value);
            if (value == first && index > 0) break;
        }
        return ticks;
    }
}

public sealed record GraphViewport(
    double MinimumX = -10,
    double MaximumX = 10,
    double MinimumY = -10,
    double MaximumY = 10,
    bool PreserveAspect = true,
    bool ShowAxes = true,
    double Scale = 1)
{
    public static GraphViewport Interpolate(GraphViewport from, GraphViewport to, double progress)
    {
        ArgumentNullException.ThrowIfNull(from);
        ArgumentNullException.ThrowIfNull(to);
        from.Validate();
        to.Validate();
        if (!double.IsFinite(progress)) throw new ArgumentOutOfRangeException(nameof(progress));
        var amount = Math.Clamp(progress, 0, 1);
        return new GraphViewport(
            Lerp(from.MinimumX, to.MinimumX, amount),
            Lerp(from.MaximumX, to.MaximumX, amount),
            Lerp(from.MinimumY, to.MinimumY, amount),
            Lerp(from.MaximumY, to.MaximumY, amount),
            amount < .5 ? from.PreserveAspect : to.PreserveAspect,
            amount < .5 ? from.ShowAxes : to.ShowAxes,
            Lerp(from.Scale, to.Scale, amount)).Validate();
    }

    public GraphViewport Validate()
    {
        if (!double.IsFinite(MinimumX) || !double.IsFinite(MaximumX) || !double.IsFinite(MinimumY) || !double.IsFinite(MaximumY))
            throw new ArgumentOutOfRangeException(nameof(MinimumX), "Viewport bounds must be finite.");
        if (MinimumX >= MaximumX || MinimumY >= MaximumY || !double.IsFinite(MaximumX - MinimumX) || !double.IsFinite(MaximumY - MinimumY)) throw new ArgumentException("Viewport bounds must be ordered and numerically bounded.");
        if (!double.IsFinite(Scale) || Scale <= 0 || Scale > 1_000_000) throw new ArgumentOutOfRangeException(nameof(Scale));
        return this;
    }

    public GraphViewport Pan(double deltaX, double deltaY)
    {
        if (!double.IsFinite(deltaX) || !double.IsFinite(deltaY)) throw new ArgumentOutOfRangeException(nameof(deltaX));
        return (this with
        {
            MinimumX = MinimumX + deltaX, MaximumX = MaximumX + deltaX,
            MinimumY = MinimumY + deltaY, MaximumY = MaximumY + deltaY
        }).Validate();
    }

    public GraphViewport Zoom(double factor, GraphCoordinate? anchor = null)
    {
        if (!double.IsFinite(factor) || factor <= 0) throw new ArgumentOutOfRangeException(nameof(factor));
        var point = anchor ?? new GraphCoordinate((MinimumX + MaximumX) / 2, (MinimumY + MaximumY) / 2);
        if (!point.IsFinite) throw new ArgumentOutOfRangeException(nameof(anchor));
        return (this with
        {
            MinimumX = point.X + (MinimumX - point.X) * factor,
            MaximumX = point.X + (MaximumX - point.X) * factor,
            MinimumY = point.Y + (MinimumY - point.Y) * factor,
            MaximumY = point.Y + (MaximumY - point.Y) * factor,
            Scale = Scale / factor
        }).Validate();
    }

    public GraphProjection CreateProjection(GraphSize size)
    {
        Validate(); size.Validate();
        var effective = this;
        if (PreserveAspect)
        {
            var worldWidth = MaximumX - MinimumX;
            var worldHeight = MaximumY - MinimumY;
            var pixelsPerWorld = Math.Min(size.Width / worldWidth, size.Height / worldHeight);
            var centeredWidth = size.Width / pixelsPerWorld;
            var centeredHeight = size.Height / pixelsPerWorld;
            effective = this with
            {
                MinimumX = (MinimumX + MaximumX - centeredWidth) / 2,
                MaximumX = (MinimumX + MaximumX + centeredWidth) / 2,
                MinimumY = (MinimumY + MaximumY - centeredHeight) / 2,
                MaximumY = (MinimumY + MaximumY + centeredHeight) / 2
            };
        }
        return new(effective, size);
    }

    private static double Lerp(double from, double to, double progress) => from + (to - from) * progress;
}

public sealed class GraphProjection
{
    public GraphProjection(GraphViewport viewport, GraphSize size) { Viewport = viewport.Validate(); Size = size.Validate(); }
    public GraphViewport Viewport { get; }
    public GraphSize Size { get; }
    public GraphScreenPoint ToScreen(GraphCoordinate coordinate)
    {
        if (!coordinate.IsFinite) throw new ArgumentException("Coordinate must be finite.", nameof(coordinate));
        var x = (coordinate.X - Viewport.MinimumX) / (Viewport.MaximumX - Viewport.MinimumX) * Size.Width;
        var y = Size.Height - (coordinate.Y - Viewport.MinimumY) / (Viewport.MaximumY - Viewport.MinimumY) * Size.Height;
        var result = new GraphScreenPoint(x, y); if (!result.IsFinite) throw new OverflowException("The coordinate transform exceeded the finite screen range."); return result;
    }
    public GraphCoordinate ToWorld(GraphScreenPoint point)
    {
        if (!point.IsFinite) throw new ArgumentException("Screen point must be finite.", nameof(point));
        var result = new GraphCoordinate(
            Viewport.MinimumX + point.X / Size.Width * (Viewport.MaximumX - Viewport.MinimumX),
            Viewport.MinimumY + (Size.Height - point.Y) / Size.Height * (Viewport.MaximumY - Viewport.MinimumY));
        if (!result.IsFinite) throw new OverflowException("The coordinate transform exceeded the finite world range."); return result;
    }
}

public readonly record struct GraphSegment(GraphCoordinate Start, GraphCoordinate End)
{
    public bool IsFinite => Start.IsFinite && End.IsFinite;
}

public static class GraphClipping
{
    public static IReadOnlyList<GraphSegment> ClipPolyline(IEnumerable<GraphCoordinate> points, GraphViewport viewport)
    {
        ArgumentNullException.ThrowIfNull(points); var source = points.ToArray(); var clipped = new List<GraphSegment>(); for (var index = 1; index < source.Length; index++) if (TryClipSegment(new(source[index - 1], source[index]), viewport, out var segment)) { if (clipped.Count > 0 && clipped[^1].End == segment.Start && AreCollinear(clipped[^1], segment)) clipped[^1] = new(clipped[^1].Start, segment.End); else clipped.Add(segment); } return clipped;
    }
    private static bool AreCollinear(GraphSegment left, GraphSegment right)
    {
        var firstX = left.End.X - left.Start.X; var firstY = left.End.Y - left.Start.Y; var secondX = right.End.X - right.Start.X; var secondY = right.End.Y - right.Start.Y;
        var scale = Math.Sqrt(firstX * firstX + firstY * firstY) * Math.Sqrt(secondX * secondX + secondY * secondY);
        return Math.Abs(firstX * secondY - firstY * secondX) <= 1e-12 * Math.Max(1, scale);
    }
    public static bool IsInside(GraphCoordinate coordinate, GraphViewport viewport) => coordinate.IsFinite && coordinate.X >= viewport.MinimumX && coordinate.X <= viewport.MaximumX && coordinate.Y >= viewport.MinimumY && coordinate.Y <= viewport.MaximumY;
    public static bool TryClipSegment(GraphSegment segment, GraphViewport viewport, out GraphSegment clipped)
    {
        clipped = default;
        viewport.Validate();
        if (!segment.IsFinite) return false;
        var x0 = segment.Start.X; var y0 = segment.Start.Y; var dx = segment.End.X - x0; var dy = segment.End.Y - y0;
        var enter = 0d; var leave = 1d;
        // Liang–Barsky against the four edges in turn. This runs for every plotted segment on every frame,
        // so the edge terms are passed directly rather than through per-call arrays.
        if (!ClipEdge(-dx, x0 - viewport.MinimumX, ref enter, ref leave)
            || !ClipEdge(dx, viewport.MaximumX - x0, ref enter, ref leave)
            || !ClipEdge(-dy, y0 - viewport.MinimumY, ref enter, ref leave)
            || !ClipEdge(dy, viewport.MaximumY - y0, ref enter, ref leave)) return false;
        clipped = new(new(x0 + enter * dx, y0 + enter * dy), new(x0 + leave * dx, y0 + leave * dy));
        return clipped.IsFinite;
    }
    private static bool ClipEdge(double p, double q, ref double enter, ref double leave)
    {
        if (p == 0) return q >= 0;
        var value = q / p;
        if (p < 0) enter = Math.Max(enter, value); else leave = Math.Min(leave, value);
        return enter <= leave;
    }
}
