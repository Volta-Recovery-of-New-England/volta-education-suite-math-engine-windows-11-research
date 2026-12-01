namespace VoltaMathEngine.Application;

public sealed record SessionCapabilitySnapshotEntry(string Capability, PolicyDecisionOutcome Outcome, string Reason, string? PolicyId, string? RuleId, bool RuntimeAvailable);
public sealed record SessionCapabilitySnapshot(string Version, DateTimeOffset CapturedAt, IReadOnlyList<SessionCapabilitySnapshotEntry> Entries)
{
    public SessionCapabilitySnapshot Validate()
    {
        if (Version != "1" || Entries.Count > 128 || Entries.Any(entry => string.IsNullOrWhiteSpace(entry.Capability) || string.IsNullOrWhiteSpace(entry.Reason))) throw new ArgumentException("Capability snapshot is invalid.");
        return this;
    }

    public static SessionCapabilitySnapshot Capture(TeacherPolicy policy, PolicyExecutionContext context, IReadOnlyList<string> capabilities, IReadOnlySet<string> runtimeSupported, IPolicyDecisionService decisionService, DateTimeOffset? capturedAt = null)
    {
        ArgumentNullException.ThrowIfNull(policy);
        ArgumentNullException.ThrowIfNull(context);
        ArgumentNullException.ThrowIfNull(decisionService);
        var entries = capabilities.Distinct(StringComparer.Ordinal).Take(128).Select(capability =>
        {
            var runtimeAvailable = runtimeSupported.Contains(capability);
            var decision = decisionService.Decide(new(policy, context, capability, runtimeSupported));
            return new SessionCapabilitySnapshotEntry(capability, decision.Outcome, decision.Reason, decision.PolicyId, decision.RuleId, runtimeAvailable);
        }).ToArray();
        return new SessionCapabilitySnapshot("1", capturedAt ?? DateTimeOffset.UtcNow, entries).Validate();
    }
}
