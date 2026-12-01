using VoltaMathEngine.Expressions;
using VoltaMathEngine.Verification;

namespace VoltaMathEngine.Ai;

public sealed record MathematicalClaim(string Text, ExpressionNode? Left, ExpressionNode? Right, AssumptionSet Assumptions, IReadOnlyList<string> EvidenceReferences);
public sealed class MathematicalClaimVerifierHook
{
    private readonly ExpressionEquivalenceVerifier _verifier = new();
    public AiResponseSegment Verify(MathematicalClaim claim)
    {
        if (string.IsNullOrWhiteSpace(claim.Text)) throw new ArgumentException("Claim text is required.");
        if (claim.Left is null || claim.Right is null) return new(claim.Text, AiClaimState.Unverified, claim.EvidenceReferences);
        var result = _verifier.Verify(claim.Left, claim.Right, claim.Assumptions);
        var state = result.Status switch { VerificationStatus.Verified => AiClaimState.Verified, VerificationStatus.Indeterminate => AiClaimState.Indeterminate, _ => AiClaimState.Unverified };
        var evidence = claim.EvidenceReferences.Concat(result.Evidence.Select(item => $"verification:{item.Strategy}")).Distinct(StringComparer.Ordinal).ToArray();
        return new(claim.Text, state, evidence);
    }
}
