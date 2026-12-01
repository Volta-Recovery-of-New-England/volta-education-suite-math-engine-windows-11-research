namespace VoltaMathEngine.Ui;

public sealed record MathFontFallbackPolicy(string Primary, IReadOnlyList<string> Fallbacks)
{
    public IReadOnlyList<string> Families => [Primary, .. Fallbacks];
    public static MathFontFallbackPolicy Default { get; } = new("Cambria Math", ["Segoe UI Symbol", "Times New Roman"]);
}

public sealed record MathTypographyMetrics(double FontSize, double Baseline, double OperatorSpacing, double Scale)
{
    public static MathTypographyMetrics Create(double scale = 1) => scale is > 0 and <= 4 && !double.IsNaN(scale)
        ? new(18 * scale, 14 * scale, 5 * scale, scale)
        : throw new ArgumentOutOfRangeException(nameof(scale));
}

public sealed record MathGlyphResolution(char Source, string Display, string AccessibleText, string FontFamily, bool IsSupported, string? Diagnostic);

public sealed class MathGlyphCatalog
{
    private static readonly IReadOnlyDictionary<char, (string Display, string Accessible)> CoreGlyphs = new Dictionary<char, (string, string)>
    {
        ['+'] = ("+", "plus"), ['-'] = ("−", "minus"), ['*'] = ("×", "multiplication"), ['/'] = ("÷", "division"),
        ['^'] = ("^", "exponent"), ['='] = ("=", "equals"), ['π'] = ("π", "pi"), ['√'] = ("√", "square root"),
        ['('] = ("(", "open parenthesis"), [')'] = (")", "close parenthesis"), [','] = (",", "comma")
    };

    public MathGlyphResolution Resolve(char value, MathFontFallbackPolicy? policy = null)
    {
        var selected = policy ?? MathFontFallbackPolicy.Default;
        if (CoreGlyphs.TryGetValue(value, out var glyph)) return new(value, glyph.Display, glyph.Accessible, selected.Primary, true, null);
        if (char.IsLetterOrDigit(value) || char.IsWhiteSpace(value)) return new(value, value.ToString(), value.ToString(), selected.Primary, true, null);
        return new(value, "□", $"unsupported symbol U+{(int)value:X4}", selected.Primary, false, "glyph-missing");
    }

    public IReadOnlyList<MathGlyphResolution> ResolveText(string text, MathFontFallbackPolicy? policy = null)
    {
        ArgumentNullException.ThrowIfNull(text);
        return text.Select(character => Resolve(character, policy)).ToArray();
    }
}
