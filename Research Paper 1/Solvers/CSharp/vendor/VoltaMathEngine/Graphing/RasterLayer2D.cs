namespace VoltaMathEngine.Graphing;

/// <summary>The pictures the 2D graph paints as pixels under its curves: domaincolor(...) and heatmap(...). Each is kept as an ordinary stored source and painted from the current view.</summary>
public static class RasterLayer2D
{
    public static bool IsRaster(string? text) => DomainColoring2D.IsDomainColor(text) || HeatMap2D.IsHeatMap(text);

    public static OdeCurveResult TryBuild(string text) => DomainColoring2D.IsDomainColor(text) ? DomainColoring2D.TryBuild(text) : HeatMap2D.TryBuild(text);

    public static byte[]? Render(string text, GraphViewport viewport, int width, int height)
        => DomainColoring2D.IsDomainColor(text) ? DomainColoring2D.Render(text, viewport, width, height) : HeatMap2D.IsHeatMap(text) ? HeatMap2D.Render(text, viewport, width, height) : null;
}
