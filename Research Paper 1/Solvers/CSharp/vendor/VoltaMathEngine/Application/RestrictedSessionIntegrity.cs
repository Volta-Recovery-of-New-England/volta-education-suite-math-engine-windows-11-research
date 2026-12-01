namespace VoltaMathEngine.Application;

public sealed record RestrictedSessionIntegrityResult(bool IsIntact, IReadOnlyList<string> Issues)
{
    public static RestrictedSessionIntegrityResult Intact { get; } = new(true, []);
}

public static class RestrictedSessionIntegrity
{
    public static RestrictedSessionIntegrityResult Check(RestrictedSession? session)
    {
        if (session is null) return new(false, ["restricted session is absent"]);
        var issues = new List<string>();
        if (session.State != RestrictedSessionState.Active) issues.Add("restricted session is not active");
        if (session.Policy.Validity != TeacherPolicyValidity.Active || !TeacherPolicyValidator.Validate(session.Policy).IsValid) issues.Add("bound policy is invalid");
        if (session.Policy.Scope != "restricted-session" || session.Policy.SessionReference != session.SessionId) issues.Add("session identity is not bound to policy");
        if (session.ExecutionContext.Role != PolicyExecutionRole.RestrictedUser || session.ExecutionContext.Scope.Kind != TeacherPolicyScopeKind.RestrictedSession || session.ExecutionContext.Scope.SessionReference != session.SessionId) issues.Add("execution context is inconsistent");
        if (!string.Equals(session.ExecutionContext.Scope.IssuerReference, session.Policy.IssuerReference, StringComparison.Ordinal)) issues.Add("execution context issuer is not bound to policy");
        if (session.CapabilitySnapshot is null) issues.Add("capability snapshot is absent");
        else
        {
            try { session.CapabilitySnapshot.Validate(); }
            catch (ArgumentException error) { issues.Add(error.Message); }
            if (session.CapabilitySnapshot.Entries.Select(entry => entry.Capability).Distinct(StringComparer.Ordinal).Count() != session.CapabilitySnapshot.Entries.Count) issues.Add("capability snapshot contains duplicates");
            var runtimeSupported = session.CapabilitySnapshot.Entries.Where(entry => entry.RuntimeAvailable).Select(entry => entry.Capability).ToHashSet(StringComparer.Ordinal);
            var decisionService = new CentralPolicyDecisionService();
            foreach (var entry in session.CapabilitySnapshot.Entries)
            {
                if (!string.Equals(entry.PolicyId, session.Policy.PolicyId, StringComparison.Ordinal)) issues.Add("capability snapshot policy binding is inconsistent");
                var decision = decisionService.Decide(new(session.Policy, session.ExecutionContext, entry.Capability, runtimeSupported));
                if (entry.Outcome != decision.Outcome || !string.Equals(entry.PolicyId, decision.PolicyId, StringComparison.Ordinal) || !string.Equals(entry.RuleId, decision.RuleId, StringComparison.Ordinal))
                    issues.Add("capability snapshot decision is inconsistent with policy and runtime");
            }
        }
        return issues.Count == 0 ? RestrictedSessionIntegrityResult.Intact : new(false, issues);
    }
}
