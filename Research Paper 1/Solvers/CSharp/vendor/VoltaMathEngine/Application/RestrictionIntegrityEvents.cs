namespace VoltaMathEngine.Application;

public enum IntegrityEventDisposition { Open, Acknowledged, Resolved }
public sealed record RestrictionIntegrityEvent(
    string EventType,
    string DetectorId,
    RestrictionDetectionState State,
    RestrictionDetectionSeverity Severity,
    string SessionId,
    string PolicyId,
    string CorrelationId,
    DateTimeOffset Timestamp,
    IReadOnlyList<string> SanitizedEvidence,
    IntegrityEventDisposition Disposition = IntegrityEventDisposition.Open)
{
    public RestrictionIntegrityEvent Validate()
    {
        if (EventType != "restriction.integrity" || string.IsNullOrWhiteSpace(DetectorId) || string.IsNullOrWhiteSpace(SessionId) || string.IsNullOrWhiteSpace(PolicyId) || string.IsNullOrWhiteSpace(CorrelationId) || SanitizedEvidence is null || SanitizedEvidence.Count > 8 || SanitizedEvidence.Any(string.IsNullOrWhiteSpace) || SanitizedEvidence.Any(evidence => evidence.Length > 128))
            throw new ArgumentException("Restriction integrity event is invalid.");
        return this;
    }

    public DiagnosticEvent ToDiagnosticEvent() => new(EventType, Timestamp, VoltaErrorCategory.Policy, Severity switch
    {
        RestrictionDetectionSeverity.Critical => ErrorSeverity.Error,
        RestrictionDetectionSeverity.Warning => ErrorSeverity.Warning,
        _ => ErrorSeverity.Information
    }, CorrelationId, DetectorId, new Dictionary<string, string>(StringComparer.Ordinal)
    {
        ["state"] = State.ToString(),
        ["severity"] = Severity.ToString(),
        ["sessionId"] = SessionId,
        ["policyId"] = PolicyId,
        ["evidence"] = string.Join(" | ", SanitizedEvidence)
    });
}

public static class RestrictionIntegrityEvents
{
    public static RestrictionIntegrityEvent FromDetection(RestrictedSession? session, RestrictionDetectionResult result, string correlationId, DateTimeOffset? timestamp = null)
    {
        ArgumentNullException.ThrowIfNull(result);
        if (session is null) throw new ArgumentException("A session is required for an integrity event.", nameof(session));
        var evidence = result.Evidence.Select(value => new string(value.Where(character => !char.IsControl(character)).Take(128).ToArray())).Where(value => value.Length > 0).Take(8).ToArray();
        return new RestrictionIntegrityEvent("restriction.integrity", "restricted-state-integrity", result.State, result.Severity, session.SessionId, session.Policy.PolicyId, correlationId, timestamp ?? DateTimeOffset.UtcNow, evidence).Validate();
    }
}
