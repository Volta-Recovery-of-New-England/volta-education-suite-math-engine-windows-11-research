namespace VoltaMathEngine.Graphing;

/// <summary>
/// The iterates of a minimiser of f(x, y) drawn on the 2D graph as a path through the plane, found by the same routine the 3D graph uses. Written
/// descent(f, vector(x0, y0), steps) or newton(f, vector(x0, y0), steps); a newton call whose second argument is a plain number stays the one-variable picture.
/// </summary>
public static class OptimizationVisual2D
{
    public static bool IsOptimization(string? text)
    {
        var start = text?.TrimStart();
        if (start is null) return false;
        if (start.StartsWith("descent(", StringComparison.OrdinalIgnoreCase)) return true;
        return start.StartsWith("newton(", StringComparison.OrdinalIgnoreCase) && start.Contains("vector(", StringComparison.OrdinalIgnoreCase);
    }

    public static OdeCurveResult TryBuild(string text)
    {
        var result = OptimizationPath.TryBuild(text);
        if (result.Path is not { } path) return new(null, result.Error, null);
        var points = path.Vertices.Select((vertex, index) => new GraphPathSample(index, new GraphCoordinate(vertex.Position.X, vertex.Position.Y))).ToArray();
        return points.Length < 2 ? new(null, "The path is too short to draw.", result.Note) : new(points, null, result.Note);
    }
}
