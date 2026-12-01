using System.Text.Json;

namespace VoltaMathEngine.Verification;

public sealed record VerificationRunEvidence(string Capability, int CasesRun, int CasesPassed, int FailureCount,
    IReadOnlyList<string> Oracles, IReadOnlyList<string> Limitations)
{
    public VerificationRunEvidence Validate()
    {
        if (string.IsNullOrWhiteSpace(Capability) || CasesRun < 1 || CasesPassed < 0 || CasesPassed > CasesRun || FailureCount < 0 ||
            Oracles is null || Limitations is null || Oracles.Count == 0 || Oracles.Any(string.IsNullOrWhiteSpace) || Limitations.Any(string.IsNullOrWhiteSpace))
            throw new ArgumentException("Verification run evidence must be complete and bounded.");
        if (CasesPassed + FailureCount < CasesRun) throw new ArgumentException("Every verification case must have a recorded outcome.");
        return this;
    }
}

public sealed record VerificationProviderGate(string Capability, string ProviderId, string RequiredDependency);

public sealed record VerificationRunManifest(int SchemaVersion, IReadOnlyList<VerificationRunEvidence> Evidence,
    IReadOnlyList<VerificationProviderGate> ProviderGates)
{
    public VerificationRunManifest Validate()
    {
        if (SchemaVersion != 1 || Evidence is null || Evidence.Count == 0 || ProviderGates is null ||
            Evidence.Any(item => item is null) || ProviderGates.Any(item => item is null)) throw new ArgumentException("A supported verification manifest requires evidence and provider gates.");
        foreach (var item in Evidence) item.Validate();
        if (Evidence.Select(item => item.Capability).Distinct(StringComparer.Ordinal).Count() != Evidence.Count)
            throw new ArgumentException("Verification capability evidence must be unique.");
        if (ProviderGates.Any(item => string.IsNullOrWhiteSpace(item.Capability) || string.IsNullOrWhiteSpace(item.ProviderId) || string.IsNullOrWhiteSpace(item.RequiredDependency)))
            throw new ArgumentException("Provider gates require a capability, provider, and dependency.");
        return this;
    }

    public string Serialize() => JsonSerializer.Serialize(Validate(), new JsonSerializerOptions(JsonSerializerDefaults.Web) { WriteIndented = true }) + Environment.NewLine;
}
