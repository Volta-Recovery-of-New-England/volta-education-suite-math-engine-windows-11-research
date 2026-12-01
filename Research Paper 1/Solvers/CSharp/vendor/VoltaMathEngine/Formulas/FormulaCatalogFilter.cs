namespace VoltaMathEngine.Formulas;

public sealed record FormulaCatalogFilterQuery(
    IReadOnlyList<string>? DomainIds = null,
    IReadOnlyList<string>? CategoryIds = null,
    FormulaMathematicalType? MathematicalType = null,
    IReadOnlyList<string>? RequiredSolveTargets = null,
    FormulaDimension? RequiredOutputDimension = null,
    IReadOnlyDictionary<string, FormulaDimension?>? RequiredVariableDimensions = null,
    FormulaEvaluationSuitability? RequiredSuitability = null);

/// <summary>Applies strict, intersecting topic and capability constraints to a formula catalog.</summary>
public sealed class FormulaCatalogFilter(FormulaCategoryTaxonomy taxonomy)
{
    private readonly FormulaCategoryTaxonomy _taxonomy = (taxonomy ?? throw new ArgumentNullException(nameof(taxonomy))).Validate();

    public IReadOnlyList<FormulaLibraryEntry> Filter(IEnumerable<FormulaLibraryEntry> entries, FormulaCatalogFilterQuery query)
    {
        ArgumentNullException.ThrowIfNull(entries);
        ArgumentNullException.ThrowIfNull(query);
        var domains = Normalize(query.DomainIds, "domain");
        var categories = Normalize(query.CategoryIds, "category");
        var targets = Normalize(query.RequiredSolveTargets, "solve target");
        if (query.RequiredVariableDimensions?.Keys.Any(string.IsNullOrWhiteSpace) == true)
            throw new ArgumentException("Variable dimension filters require named variables.", nameof(query));
        query.RequiredOutputDimension?.Validate();
        if (query.RequiredVariableDimensions is not null)
            foreach (var dimension in query.RequiredVariableDimensions.Values) dimension?.Validate();
        if (query.MathematicalType is { } type && !Enum.IsDefined(type)) throw new ArgumentException("Unknown mathematical type.", nameof(query));
        if (query.RequiredSuitability is { } suitability && (!Enum.IsDefined(suitability) || suitability == FormulaEvaluationSuitability.None))
            throw new ArgumentException("A valid evaluation suitability is required.", nameof(query));
        if (domains.Length + categories.Length + targets.Length == 0 && query.MathematicalType is null && query.RequiredOutputDimension is null &&
            (query.RequiredVariableDimensions?.Count ?? 0) == 0 && query.RequiredSuitability is null)
            throw new ArgumentException("At least one topic or capability constraint is required.", nameof(query));

        var domainByCategory = _taxonomy.Categories.ToDictionary(item => item.Id, item => item.DomainId, StringComparer.Ordinal);
        foreach (var category in categories)
            if (!domainByCategory.ContainsKey(category)) throw new ArgumentException($"Unknown formula category '{category}'.", nameof(query));
        foreach (var domain in domains)
            if (!_taxonomy.Categories.Any(item => item.DomainId == domain)) throw new ArgumentException($"Unknown formula domain '{domain}'.", nameof(query));

        return entries.Select(entry => entry.Validate())
            .Where(entry => domains.Length == 0 || entry.Categories.Any(category => domainByCategory.TryGetValue(category, out var domain) && domains.Contains(domain, StringComparer.Ordinal)))
            .Where(entry => categories.Length == 0 || entry.Categories.Intersect(categories, StringComparer.Ordinal).Any())
            .Where(entry => query.MathematicalType is null || entry.MathematicalType == query.MathematicalType)
            .Where(entry => targets.All(target => entry.SupportedSolveTargets.Contains(target, StringComparer.Ordinal)))
            .Where(entry => query.RequiredOutputDimension is null || SameDimension(entry.OutputDimension, query.RequiredOutputDimension))
            .Where(entry => query.RequiredVariableDimensions is null || query.RequiredVariableDimensions.All(required =>
                entry.Variables.Any(variable => variable.Name == required.Key && SameDimension(variable.Dimension, required.Value))))
            .Where(entry => query.RequiredSuitability is null || (entry.EvaluationSuitability & query.RequiredSuitability.Value) == query.RequiredSuitability.Value)
            .OrderBy(entry => entry.Id, StringComparer.Ordinal).ToArray();
    }

    private static string[] Normalize(IReadOnlyList<string>? values, string label)
    {
        if (values is null) return [];
        if (values.Any(string.IsNullOrWhiteSpace)) throw new ArgumentException($"Formula {label} filters must not be blank.");
        return values.Distinct(StringComparer.Ordinal).OrderBy(value => value, StringComparer.Ordinal).ToArray();
    }

    private static bool SameDimension(FormulaDimension? left, FormulaDimension? right) => left is not null && right is not null &&
        left.Exponents.Count == right.Exponents.Count && left.Exponents.All(item => right.Exponents.TryGetValue(item.Key, out var exponent) && exponent == item.Value);
}
