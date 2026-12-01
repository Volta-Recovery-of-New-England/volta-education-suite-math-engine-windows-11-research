using System.Text.Json;
using System.Text.Json.Serialization;

namespace VoltaMathEngine.Formulas;

public enum FormulaCoverageStatus { Executable, DisplayOnly, ProviderGated, Unsupported }

public sealed record FormulaCoverageCategory(string Id, IReadOnlyList<string> FormulaIds);

public sealed record FormulaCoverageEntry(
    string FormulaId,
    FormulaCoverageStatus Status,
    IReadOnlyList<string> CategoryIds,
    string? ProviderId = null,
    string? AvailabilityNote = null,
    string? SourceCitation = null);

/// <summary>Enumerates formula coverage and execution readiness independently of formula content.</summary>
public sealed record FormulaCoverageManifest(int ManifestVersion,
    IReadOnlyList<FormulaCoverageCategory> Categories,
    IReadOnlyList<FormulaCoverageEntry> Entries)
{
    public string Serialize() => JsonSerializer.Serialize(this, new JsonSerializerOptions
    {
        WriteIndented = true,
        Converters = { new JsonStringEnumConverter() }
    });

    public FormulaCoverageManifest Validate(IReadOnlyList<FormulaLibraryEntry> formulas)
    {
        ArgumentNullException.ThrowIfNull(formulas);
        if (ManifestVersion < 1 || Categories is null || Entries is null || Categories.Any(category => category is null) || Entries.Any(entry => entry is null))
            throw new ArgumentException("Formula coverage manifest is incomplete.");
        if (formulas.Any(formula => formula is null)) throw new ArgumentException("Formula catalogs cannot contain null entries.", nameof(formulas));
        if (Categories.Any(category => string.IsNullOrWhiteSpace(category.Id) || category.FormulaIds is null) ||
            Entries.Any(entry => string.IsNullOrWhiteSpace(entry.FormulaId) || !Enum.IsDefined(entry.Status) || entry.CategoryIds is null))
            throw new ArgumentException("Formula coverage entries require stable IDs and metadata collections.");
        if (Categories.Select(category => category.Id).Distinct(StringComparer.Ordinal).Count() != Categories.Count)
            throw new ArgumentException("Formula coverage category IDs must be unique.");
        if (Entries.Select(entry => entry.FormulaId).Distinct(StringComparer.Ordinal).Count() != Entries.Count)
            throw new ArgumentException("Formula coverage formula IDs must be unique.");
        if (Categories.Any(category => category.FormulaIds.Distinct(StringComparer.Ordinal).Count() != category.FormulaIds.Count) ||
            Entries.Any(entry => entry.CategoryIds.Distinct(StringComparer.Ordinal).Count() != entry.CategoryIds.Count))
            throw new ArgumentException("Formula coverage references must not be duplicated.");
        if (formulas.Select(formula => formula.Id).Distinct(StringComparer.Ordinal).Count() != formulas.Count)
            throw new ArgumentException("Formula catalog IDs must be unique.");

        var formulaIds = formulas.Select(formula => formula.Id).ToHashSet(StringComparer.Ordinal);
        var categoryIds = Categories.Select(category => category.Id).ToHashSet(StringComparer.Ordinal);
        if (Entries.Any(entry => !formulaIds.Contains(entry.FormulaId)) || formulaIds.Except(Entries.Select(entry => entry.FormulaId), StringComparer.Ordinal).Any())
            throw new ArgumentException("Coverage entries must enumerate every formula exactly once.");
        if (Categories.Any(category => category.FormulaIds.Count == 0 || category.FormulaIds.Any(id => !formulaIds.Contains(id))))
            throw new ArgumentException("Formula categories must be non-empty and reference only declared formulas.");
        if (Entries.Any(entry => entry.CategoryIds.Count == 0 || entry.CategoryIds.Any(id => !categoryIds.Contains(id))))
            throw new ArgumentException("Every formula must reference at least one declared category.");
        if (Entries.Any(entry => (entry.Status is FormulaCoverageStatus.Executable or FormulaCoverageStatus.ProviderGated) && string.IsNullOrWhiteSpace(entry.ProviderId)))
            throw new ArgumentException("Executable or provider-gated formulas require a stable provider identifier.");
        if (Entries.Any(entry => (entry.Status is FormulaCoverageStatus.DisplayOnly or FormulaCoverageStatus.Unsupported) && string.IsNullOrWhiteSpace(entry.AvailabilityNote)))
            throw new ArgumentException("Display-only and unsupported formulas require a status explanation.");

        var formulasById = formulas.ToDictionary(formula => formula.Id, StringComparer.Ordinal);
        foreach (var entry in Entries)
        {
            var formula = formulasById[entry.FormulaId].Validate();
            if (!formula.Categories.ToHashSet(StringComparer.Ordinal).SetEquals(entry.CategoryIds))
                throw new ArgumentException($"Coverage categories do not match formula metadata for '{entry.FormulaId}'.");
            if (string.IsNullOrWhiteSpace(formula.UsageGuidance))
                throw new ArgumentException($"Formula '{entry.FormulaId}' is missing required usage guidance.");
        }
        foreach (var category in Categories)
        foreach (var formulaId in category.FormulaIds)
            if (!Entries.Any(entry => entry.FormulaId == formulaId && entry.CategoryIds.Contains(category.Id, StringComparer.Ordinal)))
                throw new ArgumentException($"Category '{category.Id}' contains an orphan formula reference '{formulaId}'.");
        return this;
    }
}
