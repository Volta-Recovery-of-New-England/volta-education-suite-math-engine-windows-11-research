using System.Text.Json;

namespace VoltaMathEngine.Ai;

public enum AiClaimState { Verified, Unverified, Indeterminate }
public sealed record AiResponseSegment(string Content, AiClaimState State, IReadOnlyList<string> EvidenceReferences)
{
    public AiResponseSegment Validate()
    {
        if (string.IsNullOrWhiteSpace(Content) || EvidenceReferences.Any(string.IsNullOrWhiteSpace)) throw new ArgumentException("AI response segments require content and valid evidence references.");
        if (State == AiClaimState.Verified && EvidenceReferences.Count == 0) throw new ArgumentException("Verified claims require evidence references.");
        return this;
    }
}
public sealed record AiResponseDocument(IReadOnlyList<AiResponseSegment> Segments)
{
    public AiClaimState OverallState => Segments.Count == 0 ? AiClaimState.Indeterminate : Segments.Any(segment => segment.State == AiClaimState.Unverified) ? AiClaimState.Unverified : Segments.Any(segment => segment.State == AiClaimState.Indeterminate) ? AiClaimState.Indeterminate : AiClaimState.Verified;
    public AiResponseDocument Validate() { foreach (var segment in Segments) segment.Validate(); return this; }
    public string Serialize() => JsonSerializer.Serialize(Validate());
}
