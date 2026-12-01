namespace VoltaMathEngine.Formulas;

public enum FormulaUnitValidationStatus { NotRequested, ProviderUnavailable, InvalidRequest }

public sealed record FormulaUnitValidationResult(FormulaUnitValidationStatus Status, string? ProviderId, string? Diagnostic);

/// <summary>Defines the unit-validation boundary without performing conversions owned by the future unit provider.</summary>
public static class FormulaUnitValidationService
{
    public const string ProviderId = "unit-dimension-system";

    public static FormulaUnitValidationResult Validate(FormulaLibraryEntry entry, IReadOnlyDictionary<string, string>? suppliedUnits)
    {
        ArgumentNullException.ThrowIfNull(entry);
        entry.Validate();
        if (suppliedUnits is null || suppliedUnits.Count == 0)
            return new(FormulaUnitValidationStatus.NotRequested, null, null);
        foreach (var (variable, unit) in suppliedUnits)
        {
            if (string.IsNullOrWhiteSpace(unit) || !entry.Variables.Any(definition => definition.Name == variable))
                return new(FormulaUnitValidationStatus.InvalidRequest, null, "formula-unit-binding-invalid");
        }
        return new(FormulaUnitValidationStatus.ProviderUnavailable, ProviderId, "provider-unavailable:" + ProviderId);
    }
}
