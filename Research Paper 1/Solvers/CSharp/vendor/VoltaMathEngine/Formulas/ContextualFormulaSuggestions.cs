namespace VoltaMathEngine.Formulas;

public sealed record FormulaSuggestionContext(string? DomainId = null, string? CategoryId = null,
    IReadOnlySet<string>? AvailableSymbols = null, IReadOnlyList<string>? RecentFormulaIds = null,
    FormulaMathematicalType? SelectedMathematicalType = null);

public sealed record FormulaSuggestion(FormulaLibraryEntry Formula, int Score, IReadOnlyList<string> Reasons,
    FormulaCoverageStatus Availability, string ProviderId);

/// <summary>Ranks formulas from explicit topic, symbol, and recent-use context only.</summary>
public sealed class ContextualFormulaSuggestions(FormulaCategoryTaxonomy taxonomy)
{
    private readonly FormulaCategoryTaxonomy _taxonomy = (taxonomy ?? throw new ArgumentNullException(nameof(taxonomy))).Validate();

    public IReadOnlyList<FormulaSuggestion> Suggest(IEnumerable<FormulaLibraryEntry> entries, FormulaSuggestionContext context, int limit = 10)
    {
        ArgumentNullException.ThrowIfNull(entries);
        ArgumentNullException.ThrowIfNull(context);
        if (limit < 1) throw new ArgumentOutOfRangeException(nameof(limit));
        var recent = context.RecentFormulaIds?.ToHashSet(StringComparer.Ordinal) ?? new HashSet<string>(StringComparer.Ordinal);
        var symbols = context.AvailableSymbols ?? new HashSet<string>(StringComparer.Ordinal);
        if (context.DomainId is not null && !_taxonomy.Categories.Any(item => item.DomainId == context.DomainId))
            throw new ArgumentException("Unknown suggestion domain.", nameof(context));
        if (context.CategoryId is not null && !_taxonomy.Categories.Any(item => item.Id == context.CategoryId))
            throw new ArgumentException("Unknown suggestion category.", nameof(context));
        if (context.SelectedMathematicalType is { } selectedType && !Enum.IsDefined(selectedType)) throw new ArgumentException("Unknown selected mathematical type.", nameof(context));
        return entries.Select(entry => entry.Validate()).Select(entry =>
        {
            var reasons = new List<string>();
            var score = 0;
            if (context.DomainId is not null && entry.Categories.Any(id => _taxonomy.Categories.Any(category => category.Id == id && category.DomainId == context.DomainId))) { score += 40; reasons.Add("matching-domain"); }
            if (context.CategoryId is not null && entry.Categories.Contains(context.CategoryId, StringComparer.Ordinal)) { score += 60; reasons.Add("matching-category"); }
            if (context.SelectedMathematicalType is { } type && entry.MathematicalType == type) { score += 25; reasons.Add("matching-object-type"); }
            var formulaSymbols = new HashSet<string>(entry.Variables.SelectMany(variable => new[] { variable.Name }.Concat(variable.Aliases ?? [])), StringComparer.Ordinal);
            var overlap = formulaSymbols.Count(symbols.Contains);
            if (overlap > 0) { score += overlap * 10; reasons.Add("shared-symbols"); }
            if (recent.Contains(entry.Id)) { score += 5; reasons.Add("recent-reference"); }
            var (availability, providerId) = AvailabilityOf(entry);
            if (availability == FormulaCoverageStatus.ProviderGated) reasons.Add("provider-gated:" + providerId);
            return new FormulaSuggestion(entry, score, reasons, availability, providerId);
        }).Where(item => item.Score > 0).OrderByDescending(item => item.Score).ThenBy(item => item.Formula.Id, StringComparer.Ordinal).Take(limit).ToArray();
    }

    // Availability and provider are what the taxonomy says about the formula's categories; a gated category gates the formula.
    private (FormulaCoverageStatus Availability, string ProviderId) AvailabilityOf(FormulaLibraryEntry entry)
    {
        var categories = entry.Categories.Select(id => _taxonomy.Categories.FirstOrDefault(category => category.Id == id)).Where(category => category is not null).Select(category => category!).ToArray();
        var gated = categories.FirstOrDefault(category => category.Availability != FormulaCoverageStatus.Executable);
        var decisive = gated ?? categories.FirstOrDefault();
        return decisive is null ? (FormulaCoverageStatus.ProviderGated, "unclassified") : (decisive.Availability, decisive.ProviderId);
    }
}
