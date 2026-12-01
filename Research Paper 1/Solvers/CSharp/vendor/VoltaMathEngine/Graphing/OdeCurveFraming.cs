namespace VoltaMathEngine.Graphing;

/// <summary>Chooses a window that shows a whole solved curve, so a new solution does not start out of sight.</summary>
public static class OdeCurveFraming
{
    /// <summary>Returns the current view when the curve already fits in it, otherwise a padded window around the curve. Null when the curve has no finite points.</summary>
    public static GraphViewport? Fit(IReadOnlyList<GraphPathSample> samples, GraphViewport current)
    {
        var points = samples.Where(sample => sample.Coordinate is { IsFinite: true }).Select(sample => sample.Coordinate!.Value).ToArray();
        if (points.Length == 0) return null;
        var (minX, maxX, minY, maxY) = (points.Min(p => p.X), points.Max(p => p.X), points.Min(p => p.Y), points.Max(p => p.Y));
        if (minX >= current.MinimumX && maxX <= current.MaximumX && minY >= current.MinimumY && maxY <= current.MaximumY) return current;
        static (double Low, double High) Padded(double low, double high) { var pad = Math.Max((high - low) * 0.1, 1); return (low - pad, high + pad); }
        var (x0, x1) = Padded(minX, maxX);
        var (y0, y1) = Padded(minY, maxY);
        return new GraphViewport(x0, x1, y0, y1, PreserveAspect: false);
    }
}
