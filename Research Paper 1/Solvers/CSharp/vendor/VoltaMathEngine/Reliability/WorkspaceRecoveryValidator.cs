namespace VoltaMathEngine.Reliability;

public enum RecoveryValidationState { Valid, Corrupt, Incompatible, Ambiguous }
public sealed record RecoveryCandidate(string WorkspaceId, string SchemaVersion, string Content, string? AuthoritativeRevision);
public sealed record RecoveryValidationResult(RecoveryValidationState State, bool PreserveOriginal, string? Diagnostic, RecoveryCandidate? Candidate);

public sealed class WorkspaceRecoveryValidator
{
    private readonly Version _supportedSchema;
    public WorkspaceRecoveryValidator(string supportedSchema = "1.0")
    {
        if (!Version.TryParse(supportedSchema, out var parsed)) throw new ArgumentException("Supported schema version is invalid.", nameof(supportedSchema));
        _supportedSchema = parsed;
    }
    public RecoveryValidationResult Validate(RecoveryCandidate candidate, string? authoritativeRevision)
    {
        if (candidate is null || string.IsNullOrWhiteSpace(candidate.WorkspaceId) || string.IsNullOrWhiteSpace(candidate.Content)) return new(RecoveryValidationState.Corrupt, true, "candidate-content-invalid", candidate);
        if (!Version.TryParse(candidate.SchemaVersion, out var schema) || schema > _supportedSchema) return new(RecoveryValidationState.Incompatible, true, "candidate-schema-unsupported", candidate);
        if (authoritativeRevision is not null && candidate.AuthoritativeRevision is not null && !candidate.AuthoritativeRevision.Equals(authoritativeRevision, StringComparison.Ordinal)) return new(RecoveryValidationState.Ambiguous, true, "candidate-revision-conflict", candidate);
        return new(RecoveryValidationState.Valid, true, null, candidate);
    }
}
