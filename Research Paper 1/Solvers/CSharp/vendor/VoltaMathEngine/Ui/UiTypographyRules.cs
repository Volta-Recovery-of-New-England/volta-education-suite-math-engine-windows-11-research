namespace VoltaMathEngine.Ui;

public static class UiScalePreferences
{
    private static double _currentScale = 1d;
    public static event Action<double>? Changed;
    public static double CurrentScale => _currentScale;

    /// <summary>The scales the interface zoom steps through; the same set the Appearance page offers.</summary>
    public static IReadOnlyList<double> Steps { get; } = [0.75, 0.9, 1.0, 1.1, 1.25, 1.5, 1.75, 2.0];

    /// <summary>The next step above (direction above zero) or below (direction below zero) the current scale, held at the ends.</summary>
    public static double Step(double current, int direction)
    {
        if (direction > 0) return Steps.FirstOrDefault(step => step > current + 1e-9, Steps[^1]);
        if (direction < 0) return Steps.LastOrDefault(step => step < current - 1e-9, Steps[0]);
        return current;
    }
    public static void SetScale(double scale)
    {
        if (scale is < 0.75 or > 2.5 || double.IsNaN(scale) || double.IsInfinity(scale)) throw new ArgumentOutOfRangeException(nameof(scale));
        if (Math.Abs(_currentScale - scale) < 0.0001) return;
        _currentScale = scale;
        Changed?.Invoke(scale);
    }
}

public enum UiTextRole { Heading1, Body, Muted, Control, MathematicalInput }

public sealed record UiTypographyRule(
    UiTextRole Role,
    string FontFamily,
    double FontSize,
    double LineHeight,
    bool Wraps,
    bool UsesMathematicalFont)
{
    public UiTypographyRule Validate()
    {
        if (string.IsNullOrWhiteSpace(FontFamily)) throw new ArgumentException("A typography rule requires a font family.", nameof(FontFamily));
        if (FontSize is <= 0 or > 96 || double.IsNaN(FontSize)) throw new ArgumentOutOfRangeException(nameof(FontSize));
        if (LineHeight < FontSize || LineHeight > FontSize * 2.5 || double.IsNaN(LineHeight)) throw new ArgumentOutOfRangeException(nameof(LineHeight));
        if (Role == UiTextRole.MathematicalInput != UsesMathematicalFont) throw new ArgumentException("Mathematical input must be the only role using mathematical typography.");
        return this;
    }
}

public static class UiTypographyRules
{
    public static IReadOnlyList<UiTypographyRule> Default { get; } =
    [
        new(UiTextRole.Heading1, "Times New Roman", 24, 30, false, false),
        new(UiTextRole.Body, "Times New Roman", 15, 22, true, false),
        new(UiTextRole.Muted, "Times New Roman", 15, 22, true, false),
        new(UiTextRole.Control, "Times New Roman", 15, 20, false, false),
        new(UiTextRole.MathematicalInput, "Cambria Math", 19, 26, false, true)
    ];

    public static IReadOnlyList<UiTypographyRule> Validate()
    {
        var rules = Default.Select(rule => rule.Validate()).ToArray();
        if (rules.Select(rule => rule.Role).Distinct().Count() != rules.Length) throw new InvalidOperationException("Typography roles must be unique.");
        return rules;
    }

    public static IReadOnlyList<UiTypographyRule> Scale(double scale)
    {
        if (scale is < 0.75 or > 2.5 || double.IsNaN(scale)) throw new ArgumentOutOfRangeException(nameof(scale));
        return Default.Select(rule => rule with
        {
            FontSize = rule.FontSize * scale,
            LineHeight = rule.LineHeight * scale
        }).Select(rule => rule.Validate()).ToArray();
    }
}
