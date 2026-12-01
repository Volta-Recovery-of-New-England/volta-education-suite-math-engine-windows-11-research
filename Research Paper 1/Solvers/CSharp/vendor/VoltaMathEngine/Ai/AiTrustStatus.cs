namespace VoltaMathEngine.Ai;

public enum AiTrustStatusKind { VerifiedAnswer, UnverifiedExplanation, AiUnavailable, Timeout, RuntimeFailure, UnsupportedModel }
public sealed record AiTrustStatus(AiTrustStatusKind Kind, string? ProviderId, string? ModelId, string? Reason, string? EvidenceReference)
{
    public AiTrustStatus Validate()
    {
        if (Kind == AiTrustStatusKind.VerifiedAnswer && string.IsNullOrWhiteSpace(EvidenceReference)) throw new ArgumentException("Verified answer status requires evidence.");
        if (Reason?.Length > 256) throw new ArgumentException("Trust status reason is too long.");
        return this;
    }
    public bool IsVerified => Kind == AiTrustStatusKind.VerifiedAnswer;
}
