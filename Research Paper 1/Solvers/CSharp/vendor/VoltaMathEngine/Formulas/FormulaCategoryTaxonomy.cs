namespace VoltaMathEngine.Formulas;

public sealed record FormulaCategoryDefinition(
    string Id,
    string DomainId,
    string Title,
    string? ParentCategoryId,
    FormulaCoverageStatus Availability,
    string ProviderId);

/// <summary>Stable domain taxonomy shared by formulas, palettes, and discovery filters.</summary>
public sealed record FormulaCategoryTaxonomy(IReadOnlyList<FormulaCategoryDefinition> Categories)
{
    public FormulaCategoryTaxonomy Validate()
    {
        if (Categories is null || Categories.Any(category => category is null)) throw new ArgumentException("Formula taxonomy categories are required.");
        if (Categories.Any(category => string.IsNullOrWhiteSpace(category.Id) || string.IsNullOrWhiteSpace(category.DomainId) ||
            string.IsNullOrWhiteSpace(category.Title) || !Enum.IsDefined(category.Availability) || string.IsNullOrWhiteSpace(category.ProviderId)))
            throw new ArgumentException("Formula taxonomy categories require stable domain, title, availability, and provider data.");
        if (Categories.Select(category => category.Id).Distinct(StringComparer.Ordinal).Count() != Categories.Count)
            throw new ArgumentException("Formula taxonomy category identifiers must be unique.");

        var byId = Categories.ToDictionary(category => category.Id, StringComparer.Ordinal);
        foreach (var category in Categories)
        {
            if (category.ParentCategoryId is null)
            {
                if (category.DomainId != category.Id) throw new ArgumentException("Root taxonomy nodes must identify their own domain.");
                continue;
            }
            if (!byId.TryGetValue(category.ParentCategoryId, out var parent))
                throw new ArgumentException($"Formula category '{category.Id}' references missing parent '{category.ParentCategoryId}'.");
            if (parent.DomainId != category.DomainId) throw new ArgumentException("Formula categories must inherit their parent's domain.");
        }

        var state = new Dictionary<string, byte>(StringComparer.Ordinal);
        void Visit(string id)
        {
            if (state.TryGetValue(id, out var marker))
            {
                if (marker == 1) throw new ArgumentException("Formula taxonomy cannot contain parent cycles.");
                if (marker == 2) return;
            }
            state[id] = 1;
            var parent = byId[id].ParentCategoryId;
            if (parent is not null) Visit(parent);
            state[id] = 2;
        }
        foreach (var id in byId.Keys) Visit(id);
        return this;
    }

    public IReadOnlyList<FormulaCategoryDefinition> GetDomain(string domainId)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(domainId);
        Validate();
        return Categories.Where(category => category.DomainId.Equals(domainId, StringComparison.Ordinal))
            .OrderBy(category => category.Id, StringComparer.Ordinal).ToArray();
    }
}

public static class Mu2FormulaCategoryTaxonomy
{
    public static FormulaCategoryTaxonomy Create() => new FormulaCategoryTaxonomy(
    [
        Root("algebra", "calculator-cas", FormulaCoverageStatus.Executable),
        Child("algebra.linear", "algebra", "Linear relations", "calculator-cas", FormulaCoverageStatus.Executable),
        Child("algebra.quadratic", "algebra", "Quadratic relations", "calculator-cas", FormulaCoverageStatus.Executable),
        Child("algebra.identities", "algebra", "Algebraic identities", "calculator-cas", FormulaCoverageStatus.Executable),
        Child("algebra.exponents", "algebra", "Exponent relations", "calculator-cas", FormulaCoverageStatus.Executable),
        Root("geometry", "geometry-engine", FormulaCoverageStatus.Executable),
        Child("geometry.planar", "geometry", "Planar geometry", "geometry-engine", FormulaCoverageStatus.Executable),
        Child("geometry.solid", "geometry", "Solid geometry", "geometry-engine", FormulaCoverageStatus.Executable),
        Child("geometry.area", "geometry", "Area", "geometry-engine", FormulaCoverageStatus.Executable),
        Child("geometry.measurement", "geometry", "Geometric measurement", "geometry-engine", FormulaCoverageStatus.Executable),
        Root("statistics", "statistics-engine", FormulaCoverageStatus.Executable),
        Child("statistics.descriptive", "statistics", "Descriptive statistics", "statistics-engine", FormulaCoverageStatus.Executable),
        Child("statistics.inference", "statistics", "Statistical inference", "statistics-engine", FormulaCoverageStatus.Executable),
        Child("statistics.regression", "statistics", "Regression", "statistics-engine", FormulaCoverageStatus.Executable),
        Root("finance", "finance-workflow", FormulaCoverageStatus.Executable),
        Child("finance.time-value", "finance", "Time value", "finance-workflow", FormulaCoverageStatus.Executable),
        Child("finance.credit", "finance", "Credit and repayment", "finance-workflow", FormulaCoverageStatus.Executable),
        Child("finance.investment", "finance", "Investment returns", "finance-workflow", FormulaCoverageStatus.Executable),
        Root("calculus", "differential-calculus", FormulaCoverageStatus.ProviderGated),
        Child("calculus.differential", "calculus", "Differential calculus", "differential-calculus", FormulaCoverageStatus.ProviderGated),
        Child("calculus.integral", "calculus", "Integral calculus", "differential-calculus", FormulaCoverageStatus.ProviderGated),
        Root("vector-calculus", "vector-calculus", FormulaCoverageStatus.ProviderGated),
        Child("vector-calculus.gradient", "vector-calculus", "Gradient", "vector-calculus", FormulaCoverageStatus.ProviderGated),
        Child("vector-calculus.divergence", "vector-calculus", "Divergence", "vector-calculus", FormulaCoverageStatus.ProviderGated),
        Child("vector-calculus.curl", "vector-calculus", "Curl", "vector-calculus", FormulaCoverageStatus.ProviderGated),
        Root("linear-algebra", "matrix-operations", FormulaCoverageStatus.ProviderGated),
        Child("linear-algebra.matrix", "linear-algebra", "Matrices", "matrix-operations", FormulaCoverageStatus.ProviderGated),
        Child("linear-algebra.vector", "linear-algebra", "Vectors", "matrix-operations", FormulaCoverageStatus.ProviderGated),
        Root("probability", "probability-engine", FormulaCoverageStatus.ProviderGated),
        Child("probability.events", "probability", "Events", "probability-engine", FormulaCoverageStatus.ProviderGated),
        Child("probability.distributions", "probability", "Distributions", "probability-engine", FormulaCoverageStatus.ProviderGated),
        Root("engineering", "unit-dimension-system", FormulaCoverageStatus.ProviderGated),
        Child("engineering.dimensions", "engineering", "Dimensions", "unit-dimension-system", FormulaCoverageStatus.ProviderGated),
        Root("sequences", "sequence-series-engine", FormulaCoverageStatus.ProviderGated),
        Child("sequences.series", "sequences", "Series", "sequence-series-engine", FormulaCoverageStatus.ProviderGated),
        Root("sets", "set-operation-engine", FormulaCoverageStatus.ProviderGated),
        Child("sets.operations", "sets", "Set operations", "set-operation-engine", FormulaCoverageStatus.ProviderGated),
        Root("transforms", "transform-engine", FormulaCoverageStatus.ProviderGated),
        Child("transforms.signal", "transforms", "Signal transforms", "transform-engine", FormulaCoverageStatus.ProviderGated),
        Root("abstract-algebra", "abstract-algebra-engine", FormulaCoverageStatus.ProviderGated),
        Child("abstract-algebra.groups", "abstract-algebra", "Groups", "abstract-algebra-engine", FormulaCoverageStatus.ProviderGated)
    ]).Validate();

    private static FormulaCategoryDefinition Root(string domainId, string providerId, FormulaCoverageStatus availability)
        => new(domainId, domainId, domainId, null, availability, providerId);

    private static FormulaCategoryDefinition Child(string id, string domainId, string title, string providerId, FormulaCoverageStatus availability)
        => new(id, domainId, title, domainId, availability, providerId);
}
