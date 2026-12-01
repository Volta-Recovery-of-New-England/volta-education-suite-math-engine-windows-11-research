namespace VoltaMathEngine.Ui;

public enum LiquidGlassLayer { Filter, Overlay, Specular, Content }

public sealed record LiquidGlassRenderProfile(
    double BackdropOpacity,
    double OverlayOpacity,
    double SpecularOpacity,
    double BlurRadius,
    double DistortionScale,
    bool UsesSystemBackdrop,
    bool ReducedEffects)
{
    public static LiquidGlassRenderProfile Premium => new(.72, .16, .34, 18, 3.5, true, false);

    public LiquidGlassRenderProfile Validate()
    {
        if (BackdropOpacity is < 0 or > 1) throw new ArgumentOutOfRangeException(nameof(BackdropOpacity));
        if (OverlayOpacity is < 0 or > 1) throw new ArgumentOutOfRangeException(nameof(OverlayOpacity));
        if (SpecularOpacity is < 0 or > 1) throw new ArgumentOutOfRangeException(nameof(SpecularOpacity));
        if (BlurRadius is < 0 or > 64) throw new ArgumentOutOfRangeException(nameof(BlurRadius));
        if (DistortionScale is < 0 or > 12) throw new ArgumentOutOfRangeException(nameof(DistortionScale));
        return this;
    }

    public LiquidGlassRenderProfile WithReducedEffects(bool reduced) => reduced
        ? this with { BackdropOpacity = 1, OverlayOpacity = .24, SpecularOpacity = .12, BlurRadius = 0, DistortionScale = 0, UsesSystemBackdrop = false, ReducedEffects = true }
        : this with { ReducedEffects = false };
}

public static class LiquidGlassLayerOrder
{
    public static IReadOnlyList<LiquidGlassLayer> Ordered { get; } =
        [LiquidGlassLayer.Filter, LiquidGlassLayer.Overlay, LiquidGlassLayer.Specular, LiquidGlassLayer.Content];
}
