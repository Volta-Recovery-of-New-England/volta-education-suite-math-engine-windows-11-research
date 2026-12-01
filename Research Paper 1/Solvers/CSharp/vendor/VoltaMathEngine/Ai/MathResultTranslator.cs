using System.Text.Json;

namespace VoltaMathEngine.Ai;

public sealed record ModelToolPayload(
    string SchemaVersion,
    bool IsSuccess,
    MathToolOutcome Outcome,
    IReadOnlyDictionary<string, string> Data,
    VoltaMathEngine.Verification.VerificationStatus Verification,
    IReadOnlyList<string> ProvenanceReferences,
    IReadOnlyList<string> DerivationReferences,
    IReadOnlyList<string> Warnings,
    string SupplementalHint)
{
    public string Serialize() => JsonSerializer.Serialize(this);
}
public static class MathResultTranslator
{
    public static ModelToolPayload Translate(MathToolResult result)
    {
        result.Validate();
        return new("math-tool-result.v1", result.IsSuccess, result.Outcome, new Dictionary<string, string>(result.Data, StringComparer.Ordinal), result.Verification, result.ProvenanceReferences.ToArray(), result.DerivationReferences.ToArray(), result.Warnings.ToArray(), result.DisplaySummary);
    }
    public static ContextItem ToContextItem(MathToolResult result)
    {
        var payload = Translate(result);
        return new(ContextItemType.ToolResult, payload.Serialize(), "math-engine:result-translation", 90, 1, result.Verification == VoltaMathEngine.Verification.VerificationStatus.Verified ? ContextVerification.Verified : ContextVerification.Unknown, Math.Max(1, payload.Serialize().Length / 4));
    }
}
