namespace VoltaMathEngine.Ai;

public sealed record AuthorityResolution(MathToolResult AuthoritativeResult, MathToolResult? ModelResult, bool HasConflict, string Diagnostic);
public sealed class MathAuthorityResolver
{
    public AuthorityResolution Resolve(MathToolResult engineResult, MathToolResult? modelResult)
    {
        engineResult.Validate();
        if (modelResult is null) return new(engineResult, null, false, "engine-authoritative");
        modelResult.Validate();
        var conflict = engineResult.IsSuccess && engineResult.Verification == VoltaMathEngine.Verification.VerificationStatus.Verified && (!modelResult.IsSuccess || !engineResult.Data.SequenceEqual(modelResult.Data));
        return new(engineResult, modelResult, conflict, conflict ? "model-conflicts-with-verified-engine-result" : "engine-authoritative");
    }
}
