using VoltaMathEngine.Parsing;

namespace VoltaMathEngine.Ui;

public sealed record MathTemplatePlaceholder(string Id, int Offset, int Length);

public sealed record MathTemplateDefinition(
    string Id,
    string Source,
    IReadOnlyList<MathTemplatePlaceholder> Placeholders,
    MathPaletteAvailability Availability = MathPaletteAvailability.Available,
    string? ProviderId = null);

/// <summary>
/// Shared source-compatible template insertion over the existing structured editor.
/// Placeholder metadata is editor state; submitted source remains authoritative.
/// </summary>
public sealed class MathTemplateInsertionService
{
    private readonly Dictionary<string, MathTemplateDefinition> _templates = new(StringComparer.Ordinal)
    {
        ["fraction"] = new("fraction", "(x)/(x)", [new("numerator", 1, 1), new("denominator", 6, 1)]),
        ["square-root"] = new("square-root", "sqrt(x)", [new("radicand", 5, 1)]),
        ["power"] = new("power", "(x)^(x)", [new("base", 1, 1), new("exponent", 6, 1)]),
        ["nth-root"] = new("nth-root", "root(x,n)", [new("radicand", 5, 1), new("index", 7, 1)]),
        ["derivative"] = new("derivative", "diff(f,x)", [new("function", 5, 1), new("variable", 7, 1)], MathPaletteAvailability.Available, "differential-calculus"),
        ["partial-derivative"] = new("partial-derivative", "partial(f,x)", [new("function", 8, 1), new("variable", 10, 1)], MathPaletteAvailability.Available, "multivariable-calculus"),
        ["integral"] = new("integral", "integral(f,x)", [new("integrand", 9, 1), new("variable", 11, 1)], MathPaletteAvailability.Available, "differential-calculus"),
        ["limit"] = new("limit", "limit(f,x,a)", [new("function", 6, 1), new("variable", 8, 1), new("approach", 10, 1)], MathPaletteAvailability.Available, "differential-calculus"),
        ["summation"] = new("summation", "summation(a,n,1,N)", [new("term", 10, 1), new("index", 12, 1), new("lower", 14, 1), new("upper", 16, 1)], MathPaletteAvailability.Available, "sequence-series-engine"),
        ["product"] = new("product", "product(a,n,1,N)", [new("term", 8, 1), new("index", 10, 1), new("lower", 12, 1), new("upper", 14, 1)], MathPaletteAvailability.Available, "sequence-series-engine"),
        ["matrix-2x2"] = new("matrix-2x2", "matrix(row(a,b),row(c,d))", [new("entry-1-1", 11, 1), new("entry-1-2", 13, 1), new("entry-2-1", 20, 1), new("entry-2-2", 22, 1)], MathPaletteAvailability.Available, "matrix-operations"),
        ["piecewise"] = new("piecewise", "piecewise(x>0,x,0)", [new("condition", 9, 1), new("value", 13, 1), new("otherwise", 15, 1)]),
        ["statistics.mean-three-values"] = new("statistics.mean-three-values", "mean(x_1,x_2,x_3)", [new("first-value", 5, 3), new("second-value", 9, 3), new("third-value", 13, 3)]),
        ["geometry.circle-area"] = new("geometry.circle-area", "pi*(r)^2", [new("radius", 4, 1)]),
        ["finance.simple-interest"] = new("finance.simple-interest", "A=P*(1+r*t)",[new("principal", 2, 1), new("rate", 6, 1), new("time", 8, 1)])
    };

    public IReadOnlyList<MathTemplateDefinition> Templates => _templates.Values.OrderBy(template => template.Id, StringComparer.Ordinal).ToArray();

    public StructuredEditResult Insert(MathInputController input, string templateId, MathCursorPosition position)
    {
        ArgumentNullException.ThrowIfNull(input);
        if (string.IsNullOrWhiteSpace(templateId) || !_templates.TryGetValue(templateId, out var template))
            return StructuredEditResult.Failure(input.Snapshot().Text, input.Snapshot().ParseResult, "The requested mathematical template is unavailable.");
        // Insertion builds source only; evaluation is refused by the evaluator until the owning provider registers.
        if (template.Availability == MathPaletteAvailability.Unsupported)
            return StructuredEditResult.Failure(input.Snapshot().Text, input.Snapshot().ParseResult, "unsupported: no provider exists for this template.");
        if (template.Availability != MathPaletteAvailability.Available)
            return StructuredEditResult.Failure(input.Snapshot().Text, input.Snapshot().ParseResult, "display-only: this template cannot be inserted as evaluable source.");
        return StructuredExpressionEditing.Insert(input, position, template.Source);
    }

    public void Register(MathTemplateDefinition template)
    {
        ArgumentNullException.ThrowIfNull(template);
        if (string.IsNullOrWhiteSpace(template.Id) || string.IsNullOrWhiteSpace(template.Source) || template.Placeholders is null ||
            template.Placeholders.Any(item => item is null || string.IsNullOrWhiteSpace(item.Id) || item.Offset < 0 || item.Length < 1 || item.Offset + item.Length > template.Source.Length) ||
            !Enum.IsDefined(template.Availability) || template.Availability == MathPaletteAvailability.ProviderGated && string.IsNullOrWhiteSpace(template.ProviderId))
            throw new ArgumentException("Math templates require valid stable identity, source, placeholders, and availability.", nameof(template));
        if (_templates.ContainsKey(template.Id)) throw new ArgumentException($"Math template '{template.Id}' is already registered.", nameof(template));
        _templates.Add(template.Id, template);
    }

    public bool TryGet(string templateId, out MathTemplateDefinition? template) => _templates.TryGetValue(templateId, out template);
}
