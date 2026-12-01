namespace VoltaMathEngine.Application;

public enum RestrictedSessionState { NotStarted, Active, Ended, Invalid }
public sealed record RestrictedSessionTransitionResult(RestrictedSessionState State, RestrictedSession? Session, string? Diagnostic)
{
    public bool Succeeded => State is RestrictedSessionState.Active or RestrictedSessionState.Ended;
}
public sealed record RestrictedSession(
    string SessionId,
    TeacherPolicy Policy,
    PolicyExecutionContext ExecutionContext,
    string CapabilitySnapshotReference,
    bool IsOffline,
    string CorrelationId,
    DateTimeOffset StartedAt,
    RestrictedSessionState State,
    DateTimeOffset? EndedAt = null,
    SessionCapabilitySnapshot? CapabilitySnapshot = null)
{
    public static RestrictedSession Start(TeacherPolicy policy, string capabilitySnapshotReference, bool isOffline, string correlationId, DateTimeOffset? startedAt = null)
    {
        ArgumentNullException.ThrowIfNull(policy);
        if (policy.Validity != TeacherPolicyValidity.Active || !TeacherPolicyValidator.Validate(policy).IsValid || !policy.Scope.Equals("restricted-session", StringComparison.OrdinalIgnoreCase) || string.IsNullOrWhiteSpace(policy.SessionReference))
            throw new ArgumentException("A restricted session requires an active restricted-session policy.", nameof(policy));
        if (string.IsNullOrWhiteSpace(capabilitySnapshotReference) || string.IsNullOrWhiteSpace(correlationId)) throw new ArgumentException("Restricted session references are required.");
        policy = Snapshot(policy);
        var sessionId = policy.SessionReference!;
        var context = new PolicyExecutionContext(PolicyExecutionRole.RestrictedUser, new(TeacherPolicyScopeKind.RestrictedSession, policy.IssuerReference, sessionId));
        return new(sessionId, policy, context, capabilitySnapshotReference, isOffline, correlationId, startedAt ?? DateTimeOffset.UtcNow, RestrictedSessionState.Active);
    }

    public RestrictedSession End(DateTimeOffset? endedAt = null)
        => State == RestrictedSessionState.Active ? this with { State = RestrictedSessionState.Ended, EndedAt = endedAt ?? DateTimeOffset.UtcNow } : this;

    public RestrictedSession MarkOffline()
        => State == RestrictedSessionState.Active ? this with { IsOffline = true } : this;

    public RestrictedSession UpdatePolicy(TeacherPolicy policy, PolicyAuthenticityResult authenticity)
    {
        ArgumentNullException.ThrowIfNull(policy);
        ArgumentNullException.ThrowIfNull(authenticity);
        if (State != RestrictedSessionState.Active || authenticity.State != PolicyAuthenticityState.Trusted || policy.Validity != TeacherPolicyValidity.Active || !policy.Scope.Equals("restricted-session", StringComparison.OrdinalIgnoreCase) || !string.Equals(policy.SessionReference, SessionId, StringComparison.Ordinal) || !TeacherPolicyValidator.Validate(policy).IsValid)
            throw new ArgumentException("Only a trusted active policy for the same session can replace the bound policy.");
        var snapshot = Snapshot(policy);
        return this with { Policy = snapshot, ExecutionContext = new(PolicyExecutionRole.RestrictedUser, new(TeacherPolicyScopeKind.RestrictedSession, snapshot.IssuerReference, SessionId)) };
    }

    private static TeacherPolicy Snapshot(TeacherPolicy policy) => policy with
    {
        Rules = policy.Rules.Select(rule => rule with { Parameters = new Dictionary<string, string>(rule.Parameters, StringComparer.Ordinal) }).ToArray()
    };
}

public sealed class RestrictedSessionLifecycle
{
    public RestrictedSession? Current { get; private set; }
    public RestrictedSessionTransitionResult Start(TeacherPolicy policy, string capabilitySnapshotReference, bool isOffline, string correlationId, DateTimeOffset? startedAt = null)
    {
        if (Current?.State == RestrictedSessionState.Active) return new(RestrictedSessionState.Invalid, Current, "a restricted session is already active");
        try
        {
            Current = RestrictedSession.Start(policy, capabilitySnapshotReference, isOffline, correlationId, startedAt);
            return new(RestrictedSessionState.Active, Current, null);
        }
        catch (ArgumentException error) { Current = null; return new(RestrictedSessionState.Invalid, null, error.Message); }
    }

    public RestrictedSessionTransitionResult StartValidated(TeacherPolicy policy, string capabilitySnapshotReference, bool isOffline, string correlationId, PolicyAuthenticityResult? authenticity, IReadOnlyList<string> requiredCapabilities, IReadOnlySet<string> runtimeSupported, IPolicyDecisionService? decisionService, DateTimeOffset? startedAt = null)
    {
        var context = policy is null ? null : new PolicyExecutionContext(PolicyExecutionRole.RestrictedUser, new(TeacherPolicyScopeKind.RestrictedSession, policy.IssuerReference, policy.SessionReference));
        var validation = RestrictedSessionStartValidator.Validate(policy, context, authenticity, requiredCapabilities, runtimeSupported, decisionService);
        if (!validation.IsValid) return new(RestrictedSessionState.Invalid, null, string.Join("; ", validation.Reasons));
        if (Current?.State == RestrictedSessionState.Active) return new(RestrictedSessionState.Invalid, Current, "a restricted session is already active");
        try
        {
            var started = RestrictedSession.Start(policy!, capabilitySnapshotReference, isOffline, correlationId, startedAt);
            var complete = started with { CapabilitySnapshot = SessionCapabilitySnapshot.Capture(started.Policy, started.ExecutionContext, requiredCapabilities, runtimeSupported, decisionService!, startedAt) };
            Current = complete;
            return new(RestrictedSessionState.Active, complete, null);
        }
        catch (ArgumentException error) { Current = null; return new(RestrictedSessionState.Invalid, null, error.Message); }
    }

    public RestrictedSessionTransitionResult End(DateTimeOffset? endedAt = null)
    {
        if (Current?.State != RestrictedSessionState.Active) return new(RestrictedSessionState.Invalid, Current, "no active restricted session exists");
        Current = Current.End(endedAt);
        var ended = Current;
        Current = null;
        return new(RestrictedSessionState.Ended, ended, null);
    }

    public RestrictedSessionTransitionResult LoseConnectivity()
    {
        if (Current?.State != RestrictedSessionState.Active) return new(RestrictedSessionState.Invalid, Current, "no bound active session can transition offline");
        Current = Current.MarkOffline();
        return new(RestrictedSessionState.Active, Current, "bound restrictions remain active offline");
    }

    public PolicyOperationResult<T> Execute<T>(Func<T> operation)
    {
        ArgumentNullException.ThrowIfNull(operation);
        if (Current?.State != RestrictedSessionState.Active)
            return new(new(PolicyDecisionOutcome.Denied, "restricted session is not active", Current?.Policy.PolicyId, null), default, false);
        return new(new(PolicyDecisionOutcome.Allowed, "restricted session is active", Current.Policy.PolicyId, null), operation(), true);
    }
}
