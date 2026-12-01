using System.Text.Json;

namespace VoltaMathEngine.Ai;

public enum ToolTrust { DeterministicVerified, DeterministicUnverified }
public sealed record ToolField(string Name, string Type, bool Required, int? MaxLength = null, decimal? Minimum = null, decimal? Maximum = null)
{
    public ToolField Validate()
    {
        if (string.IsNullOrWhiteSpace(Name) || string.IsNullOrWhiteSpace(Type) || Name.Any(char.IsWhiteSpace) || MaxLength is <= 0 || Minimum > Maximum) throw new ArgumentException("Tool fields require stable names and types.");
        return this;
    }
}
public sealed record MathToolContract(string Id, string Purpose, IReadOnlyList<ToolField> Arguments, IReadOnlyList<ToolField> Results, string Capability, ToolTrust Trust)
{
    public MathToolContract Validate()
    {
        if (string.IsNullOrWhiteSpace(Id) || string.IsNullOrWhiteSpace(Purpose) || string.IsNullOrWhiteSpace(Capability) || Id.Any(char.IsWhiteSpace)) throw new ArgumentException("Tool contract identity and purpose are required.");
        if (Arguments.Count == 0 || Results.Count == 0) throw new ArgumentException("Tool contracts require argument and result schemas.");
        foreach (var field in Arguments.Concat(Results)) field.Validate();
        if (Arguments.Select(field => field.Name).Distinct(StringComparer.Ordinal).Count() != Arguments.Count) throw new ArgumentException("Tool argument names must be unique.");
        return this;
    }
}
public sealed record ProviderToolDescription(string Name, string Description, IReadOnlyDictionary<string, string> InputTypes, IReadOnlyDictionary<string, bool> RequiredInputs)
{
    public string Serialize() => JsonSerializer.Serialize(this);
}
public static class ToolContractTranslator
{
    public static ProviderToolDescription ToProviderDescription(MathToolContract contract)
    {
        contract.Validate();
        return new(contract.Id, contract.Purpose, contract.Arguments.ToDictionary(field => field.Name, field => field.Type, StringComparer.Ordinal), contract.Arguments.ToDictionary(field => field.Name, field => field.Required, StringComparer.Ordinal));
    }
}
