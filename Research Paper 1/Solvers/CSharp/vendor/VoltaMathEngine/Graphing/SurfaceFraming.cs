using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Graphing;

/// <summary>
/// Keeps any z = g(x, y) readable. When a few points of the window are far higher or lower than nearly everything else (a spike at a pole, a steep wall, a function that
/// grows to a hundred thousand), the surface is cut off just outside the range most of it occupies, so those points cannot flatten the rest. A surface whose heights
/// are of one scale is left exactly as it was.
/// </summary>
public static class SurfaceFraming
{
    private const int Steps = 40;

    /// <summary>The source to draw over the window x0, x1, y0, y1, and the sentence saying what was cut off (null when nothing was).</summary>
    public static (string Source, string? Note) Frame(string source, double[] window)
    {
        if (window is not { Length: 4 }) return (source, null);
        var context = new EvaluationContext(EvaluationIntent.Approximate);
        var samples = new List<(double X, double Y, double Z)>();
        var grid = new double?[Steps + 1, Steps + 1];
        for (var i = 0; i <= Steps; i++)
            for (var j = 0; j <= Steps; j++)
            {
                var (x, y) = (window[0] + (window[1] - window[0]) * i / Steps, window[2] + (window[3] - window[2]) * j / Steps);
                if (Evaluate(source, x, y, context) is { } height) { samples.Add((x, y, height)); grid[i, j] = height; }
            }
        if (samples.Count < 100) return (source, null);
        var heights = samples.Select(sample => sample.Z).ToList();
        heights.Sort();
        var low = heights[(int)(heights.Count * 0.15)]; var high = heights[(int)(heights.Count * 0.85)];
        var spread = high - low;
        if (!(spread > 1e-12)) return (source, null);
        // A surface that is positive over most of the window (its lowest 15% still above zero) is cut at five times its median height; otherwise the cut sits a full
        // spread beyond the range most of it occupies. A median just above zero is not enough: sin(x) + cos(y) has one, and five times it would flatten the waves.
        var median = heights[heights.Count / 2];
        var upper = low > 0 ? median * 5 : high + spread; var lower = low - spread;
        // A part of the surface beyond a cut may still have a shape of its own: inside the ring of poles of 1/(x^2+y^2-c) the surface is a dome whose top is
        // -1/c, below the band the outside occupies. A cut above such a dome would flatten all of it, so the cut moves past the dome's top by one band.
        var band = upper - lower;
        if (Turn(grid, lower, high: false) is { } dome) lower = Math.Min(lower, dome - band);
        if (Turn(grid, upper, high: true) is { } pit) upper = Math.Max(upper, pit + band);
        var needsUpper = heights[^1] > upper;
        // A cut is for heights that run away: a pole, or growth that would squash the rest. A tall but finite feature such as a bump on a flat floor is the surface's
        // shape, and cutting it at five times a median near zero would flatten it. So when the highest points stay bounded under a closer look, the top is cut only
        // when the cut is mild (what it removes is at most ten times the band the surface keeps) and the highest point sits on the window's edge, where the growth
        // goes on past the window (a polynomial bowl). A highest point inside the window is a peak the surface turns back from, and it is drawn whole.
        if (needsUpper && !RunsAway(source, samples, window, context, high: true) && (heights[^1] - upper > 10 * (upper - lower) || !ExtremeOnEdge(samples, window, high: true))) needsUpper = false;
        var framed = source;
        var notes = new List<string>();
        if (needsUpper)
        {
            framed = FormattableString.Invariant($"(({framed})+{upper:R}-abs(({framed})-{upper:R}))/2");
            notes.Add(FormattableString.Invariant($"above {upper:0.###}"));
        }
        var needsLower = heights[0] < lower;
        if (needsLower && !RunsAway(source, samples, window, context, high: false) && (lower - heights[0] > 10 * (upper - lower) || !ExtremeOnEdge(samples, window, high: false))) needsLower = false;
        if (needsLower)
        {
            framed = FormattableString.Invariant($"(({framed})+{lower:R}+abs(({framed})-{lower:R}))/2");
            notes.Add(FormattableString.Invariant($"below {lower:0.###}"));
        }
        return notes.Count == 0 ? (source, null) : (framed, "Heights " + string.Join(" and ", notes) + " are cut off so the rest of the surface stays readable.");
    }

    private static double? Evaluate(string source, double x, double y, EvaluationContext context) =>
        Graph3DFastEvaluator.TryEvaluate(source, new Dictionary<string, double> { ["x"] = x, ["y"] = y }, context) is { } z && double.IsFinite(z) ? z : null;

    /// <summary>The most extreme turning point beyond a cut: with <paramref name="high"/> false, the lowest interior sample below <paramref name="cut"/> that is no
    /// lower than any of its eight neighbours (the top of a dome the cut would flatten); with it true, the highest interior sample above the cut that is no higher
    /// than its neighbours. Null when there is none.</summary>
    private static double? Turn(double?[,] grid, double cut, bool high)
    {
        double? found = null;
        for (var i = 1; i < Steps; i++)
            for (var j = 1; j < Steps; j++)
            {
                if (grid[i, j] is not { } z || (high ? z <= cut : z >= cut)) continue;
                var turning = true;
                for (var di = -1; di <= 1 && turning; di++)
                    for (var dj = -1; dj <= 1 && turning; dj++)
                        if ((di, dj) != (0, 0) && (grid[i + di, j + dj] is not { } n || (high ? n < z : n > z))) turning = false;
                if (turning && (found is null || (high ? z > found : z < found))) found = z;
            }
        return found;
    }

    /// <summary>True when the highest sample (lowest when <paramref name="high"/> is false) lies on the window's boundary.</summary>
    private static bool ExtremeOnEdge(List<(double X, double Y, double Z)> samples, double[] window, bool high)
    {
        var (x, y, _) = high ? samples.MaxBy(sample => sample.Z) : samples.MinBy(sample => sample.Z);
        var (tx, ty) = (1e-9 * (window[1] - window[0]), 1e-9 * (window[3] - window[2]));
        return Math.Abs(x - window[0]) <= tx || Math.Abs(x - window[1]) <= tx || Math.Abs(y - window[2]) <= ty || Math.Abs(y - window[3]) <= ty;
    }

    /// <summary>True when one of the three most extreme samples (highest, or lowest when <paramref name="high"/> is false) is near a singularity: a closer grid
    /// around it, kept inside the window, meets a point where the function is undefined or more than twice as far from zero.</summary>
    private static bool RunsAway(string source, List<(double X, double Y, double Z)> samples, double[] window, EvaluationContext context, bool high)
    {
        var stepX = (window[1] - window[0]) / Steps; var stepY = (window[3] - window[2]) / Steps;
        foreach (var (x, y, z) in (high ? samples.OrderByDescending(sample => sample.Z) : samples.OrderBy(sample => sample.Z)).Take(3))
            for (var i = 0; i <= 8; i++)
                for (var j = 0; j <= 8; j++)
                {
                    var (u, v) = (Math.Clamp(x + stepX * (i - 4) / 4, window[0], window[1]), Math.Clamp(y + stepY * (j - 4) / 4, window[2], window[3]));
                    var local = Evaluate(source, u, v, context);
                    if (local is null || (high ? local > z + Math.Abs(z) : local < z - Math.Abs(z))) return true;
                }
        return false;
    }
}
