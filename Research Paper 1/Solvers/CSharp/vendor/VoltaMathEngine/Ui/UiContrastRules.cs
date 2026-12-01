namespace VoltaMathEngine.Ui;

public readonly record struct UiRgb(byte Red, byte Green, byte Blue);

public static class UiContrastRules
{
    public static double Ratio(UiRgb foreground, UiRgb background)
    {
        var foregroundLuminance = RelativeLuminance(foreground);
        var backgroundLuminance = RelativeLuminance(background);
        var lighter = Math.Max(foregroundLuminance, backgroundLuminance);
        var darker = Math.Min(foregroundLuminance, backgroundLuminance);
        return (lighter + 0.05) / (darker + 0.05);
    }

    public static double RequireReadable(UiRgb foreground, UiRgb background, bool largeText = false)
    {
        var ratio = Ratio(foreground, background);
        var minimum = largeText ? 3 : 4.5;
        return ratio >= minimum ? ratio : throw new ArgumentException($"The foreground/background pair has insufficient contrast ({ratio:F2}; minimum {minimum:F1}).");
    }

    private static double RelativeLuminance(UiRgb color) =>
        (0.2126 * Linearize(color.Red / 255d)) +
        (0.7152 * Linearize(color.Green / 255d)) +
        (0.0722 * Linearize(color.Blue / 255d));

    private static double Linearize(double channel) => channel <= 0.03928 ? channel / 12.92 : Math.Pow((channel + 0.055) / 1.055, 2.4);
}
