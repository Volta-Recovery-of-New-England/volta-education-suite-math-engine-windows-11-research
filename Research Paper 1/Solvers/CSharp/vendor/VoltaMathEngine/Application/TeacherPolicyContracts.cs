namespace VoltaMathEngine.Application;

public enum TeacherPolicyRuleDecision { Allow, Deny }
public enum TeacherPolicyRuleEffect { Allow, Deny, Constrain }
public enum TeacherPolicyRuleValidationStatus { Unvalidated, Valid, Invalid }
public enum TeacherPolicyValidity { Draft, Active, Expired, Revoked }
public enum TeacherPolicyValidationStatus { Unvalidated, Valid, Invalid }
public enum TeacherPolicyScopeKind { Unmanaged, RestrictedSession }
public enum PolicyAuthorityRole { None, Teacher, AuthorizedController }
public enum PolicyManagementOperation { Create, Update, Revoke }
public enum PolicyExecutionRole { Unmanaged, RestrictedUser }
public enum PolicyDecisionOutcome { Allowed, Denied, Constrained, Unavailable }

public sealed record TeacherPolicyRule(
    string RuleId,
    string Capability,
    TeacherPolicyRuleEffect Effect,
    IReadOnlyDictionary<string, string> Parameters,
    string Reason,
    string? PriorityReference,
    TeacherPolicyRuleValidationStatus ValidationStatus = TeacherPolicyRuleValidationStatus.Unvalidated)
{
    public int Priority { get; init; }
    public TeacherPolicyRule(string capability, TeacherPolicyRuleDecision decision, string reason = "")
        : this($"{capability}:{decision}", capability, decision == TeacherPolicyRuleDecision.Allow ? TeacherPolicyRuleEffect.Allow : TeacherPolicyRuleEffect.Deny, new Dictionary<string, string>(StringComparer.Ordinal), reason, null) { }

    public TeacherPolicyRule(string capability, TeacherPolicyRuleEffect effect, IReadOnlyDictionary<string, string>? parameters = null, string reason = "", string? priorityReference = null)
        : this($"{capability}:{effect}", capability, effect, parameters ?? new Dictionary<string, string>(StringComparer.Ordinal), reason, priorityReference) { }
}

public sealed record TeacherPolicy(
    string PolicyId,
    string Version,
    string IssuerReference,
    IReadOnlyList<TeacherPolicyRule> Rules,
    string Scope,
    TeacherPolicyValidity Validity,
    TeacherPolicyValidationStatus ValidationStatus = TeacherPolicyValidationStatus.Unvalidated,
    string? SessionReference = null);

public sealed record TeacherPolicyValidationResult(bool IsValid, IReadOnlyList<string> Errors)
{
    public static TeacherPolicyValidationResult Valid { get; } = new(true, []);
}

public sealed record TeacherPolicyActivationResult(TeacherPolicy Policy, bool Activated, IReadOnlyList<string> Errors);

public static class TeacherPolicyValidator
{
    public static TeacherPolicyValidationResult Validate(TeacherPolicy? policy)
    {
        if (policy is null) return Invalid("policy is required");
        var errors = new List<string>();
        if (string.IsNullOrWhiteSpace(policy.PolicyId)) errors.Add("policy identity is required");
        if (string.IsNullOrWhiteSpace(policy.Version)) errors.Add("policy version is required");
        else if (!policy.Version.Equals("1", StringComparison.Ordinal)) errors.Add("policy version is unsupported");
        if (string.IsNullOrWhiteSpace(policy.IssuerReference)) errors.Add("issuer reference is required");
        if (string.IsNullOrWhiteSpace(policy.Scope)) errors.Add("policy scope is required");
        if (policy.Rules is null || policy.Rules.Count == 0) errors.Add("at least one policy rule is required");
        else
        {
            foreach (var rule in policy.Rules)
            {
                if (string.IsNullOrWhiteSpace(rule.RuleId)) errors.Add("rule identities are required");
                if (string.IsNullOrWhiteSpace(rule.Capability) || rule.Capability.Any(char.IsWhiteSpace)) errors.Add("rule capability identities must be non-empty and contain no whitespace");
                if (rule.Effect == TeacherPolicyRuleEffect.Constrain && rule.Parameters.Count == 0) errors.Add($"constrained rule '{rule.RuleId}' requires parameters");
                if (rule.Effect != TeacherPolicyRuleEffect.Constrain && rule.Parameters.Count > 0) errors.Add($"allow/deny rule '{rule.RuleId}' cannot contain constraint parameters");
            }

            foreach (var group in policy.Rules.GroupBy(rule => rule.Capability, StringComparer.Ordinal))
                if (group.GroupBy(rule => rule.Priority).Any(priority => priority.Select(rule => rule.Effect).Distinct().Count() > 1)) errors.Add($"conflicting decisions exist for capability '{group.Key}' at the same priority");
        }

        return errors.Count == 0 ? TeacherPolicyValidationResult.Valid : Invalid(errors.ToArray());
    }

    public static TeacherPolicyActivationResult ValidateAndActivate(TeacherPolicy policy, PolicyAuthenticityResult? authenticity = null)
    {
        ArgumentNullException.ThrowIfNull(policy);
        var validation = Validate(policy);
        if (validation.IsValid && authenticity is { State: not PolicyAuthenticityState.Trusted })
            return new(policy with { Validity = TeacherPolicyValidity.Draft, ValidationStatus = TeacherPolicyValidationStatus.Invalid }, false, [$"policy authenticity is {authenticity.State.ToString().ToLowerInvariant()}"]);
        return validation.IsValid
            ? new(policy with { Validity = TeacherPolicyValidity.Active, ValidationStatus = TeacherPolicyValidationStatus.Valid }, true, [])
            : new(policy with { Validity = TeacherPolicyValidity.Draft, ValidationStatus = TeacherPolicyValidationStatus.Invalid }, false, validation.Errors);
    }

    private static TeacherPolicyValidationResult Invalid(params string[] errors) => new(false, errors);
}

public sealed record TeacherPolicyEvaluation(bool Allowed, string Reason, bool IsConstrained = false);

public sealed record TeacherPolicyApplicabilityRequest(TeacherPolicyScopeKind Kind, string? IssuerReference = null, string? SessionReference = null);
public sealed record TeacherPolicyApplicabilityResult(bool Applicable, string Reason);
public sealed record PolicyIdentityContext(string? SubjectReference, IReadOnlySet<PolicyAuthorityRole> Roles, bool IsAuthenticated);
public sealed record PolicyAuthorizationResult(bool Authorized, string Reason);
public sealed record PolicyExecutionContext(PolicyExecutionRole Role, TeacherPolicyApplicabilityRequest Scope);
public sealed record PolicyCapabilityDecision(bool Allowed, string Reason, bool IsRestricted);
public sealed record PolicyDecisionRequest(TeacherPolicy? Policy, PolicyExecutionContext? Context, string Capability, IReadOnlySet<string>? RuntimeSupported = null);
public sealed record PolicyDecision(PolicyDecisionOutcome Outcome, string Reason, string? PolicyId, string? RuleId)
{
    public bool Allowed => Outcome is PolicyDecisionOutcome.Allowed or PolicyDecisionOutcome.Constrained;
}
public interface IPolicyDecisionService { PolicyDecision Decide(PolicyDecisionRequest request); }
public sealed record PolicyOperationResult<T>(PolicyDecision Decision, T? Value, bool Executed);
public sealed record PolicyViolationEvent(
    string EventType,
    string Capability,
    string? PolicyId,
    string? RuleId,
    string? SessionReference,
    PolicyDecisionOutcome Outcome,
    string CorrelationId,
    DateTimeOffset Timestamp,
    IReadOnlyDictionary<string, string> SanitizedContext)
{
    public DiagnosticEvent ToDiagnosticEvent() => new(
        EventType,
        Timestamp,
        VoltaErrorCategory.Policy,
        ErrorSeverity.Warning,
        CorrelationId,
        "policy-enforcement",
        new Dictionary<string, string>(SanitizedContext, StringComparer.Ordinal)
        {
            ["capability"] = Capability,
            ["outcome"] = Outcome.ToString(),
            ["policyId"] = PolicyId ?? "unknown",
            ["ruleId"] = RuleId ?? "unknown",
            ["sessionReference"] = SessionReference ?? "unknown"
        });

    public PolicyViolationEvent Validate()
    {
        if (EventType != "policy.violation" || string.IsNullOrWhiteSpace(Capability) || string.IsNullOrWhiteSpace(CorrelationId))
            throw new ArgumentException("Policy violation event identity is invalid.");
        if (SanitizedContext.Count > 8 || SanitizedContext.Keys.Any(string.IsNullOrWhiteSpace) || SanitizedContext.Values.Any(value => value.Length > 128))
            throw new ArgumentException("Policy violation event context is invalid.");
        return this;
    }
}

public static class PolicyViolationEvents
{
    public static PolicyViolationEvent Create(PolicyDecisionRequest request, PolicyDecision decision, string correlationId, DateTimeOffset? timestamp = null)
    {
        ArgumentNullException.ThrowIfNull(request);
        ArgumentNullException.ThrowIfNull(decision);
        var context = new Dictionary<string, string>(StringComparer.Ordinal)
        {
            ["scope"] = request.Context?.Scope.Kind.ToString() ?? "unknown"
        };
        if (!string.IsNullOrWhiteSpace(request.Context?.Scope.IssuerReference)) context["issuer"] = Sanitize(request.Context.Scope.IssuerReference!);
        return new PolicyViolationEvent("policy.violation", Sanitize(request.Capability), decision.PolicyId, decision.RuleId, Sanitize(request.Context?.Scope.SessionReference), decision.Outcome, Sanitize(correlationId), timestamp ?? DateTimeOffset.UtcNow, context).Validate();
    }

    private static string Sanitize(string? value) => string.IsNullOrWhiteSpace(value) ? "unknown" : new string(value.Where(character => !char.IsControl(character)).Take(128).ToArray());
}

public static class PolicyExecutionGuard
{
    public static PolicyOperationResult<T> Execute<T>(PolicyDecisionRequest request, IPolicyDecisionService decisionService, Func<T> operation, IDiagnosticSink? violationSink = null, string? correlationId = null)
    {
        ArgumentNullException.ThrowIfNull(decisionService);
        ArgumentNullException.ThrowIfNull(operation);
        var decision = decisionService.Decide(request);
        if (!decision.Allowed)
        {
            if (violationSink is not null && !string.IsNullOrWhiteSpace(correlationId)) violationSink.Write(PolicyViolationEvents.Create(request, decision, correlationId).ToDiagnosticEvent());
            return new(decision, default, false);
        }
        return new(decision, operation(), true);
    }
}

public static class PolicyManagementAuthorizer
{
    public static PolicyAuthorizationResult Authorize(PolicyIdentityContext? context, PolicyManagementOperation operation)
    {
        if (context is null || !context.IsAuthenticated) return new(false, "identity context is absent or unauthenticated");
        if (string.IsNullOrWhiteSpace(context.SubjectReference)) return new(false, "identity subject is required");
        if (context.Roles.Contains(PolicyAuthorityRole.Teacher) || context.Roles.Contains(PolicyAuthorityRole.AuthorizedController)) return new(true, $"identity authorized for {operation.ToString().ToLowerInvariant()} policy");
        return new(false, "identity lacks policy-management authority");
    }
}

public static class PolicyCapabilityGate
{
    public static PolicyCapabilityDecision Decide(TeacherPolicy? policy, PolicyExecutionContext? context, string capability)
    {
        if (policy is null || context is null) return new(false, "policy execution context is invalid", false);
        if (RestrictedRoleScopeFailure(context) is { } failure) return new(false, failure, true);
        var applicability = TeacherPolicyScopeMatcher.Evaluate(policy, context.Scope);
        if (!applicability.Applicable) return new(false, applicability.Reason, context.Role == PolicyExecutionRole.RestrictedUser);
        var evaluation = TeacherPolicyEvaluator.Evaluate(policy, capability);
        return new(evaluation.Allowed, evaluation.Reason, context.Role == PolicyExecutionRole.RestrictedUser);
    }

    internal static string? RestrictedRoleScopeFailure(PolicyExecutionContext context)
        => context.Role == PolicyExecutionRole.RestrictedUser && context.Scope.Kind != TeacherPolicyScopeKind.RestrictedSession
            ? "restricted user requires a restricted session scope"
            : null;
}

public sealed class CentralPolicyDecisionService : IPolicyDecisionService
{
    public PolicyDecision Decide(PolicyDecisionRequest request)
    {
        ArgumentNullException.ThrowIfNull(request);
        if (request.Policy is null || request.Context is null) return new(PolicyDecisionOutcome.Denied, "policy execution context is invalid", null, null);
        if (PolicyCapabilityGate.RestrictedRoleScopeFailure(request.Context) is { } scopeFailure) return new(PolicyDecisionOutcome.Denied, scopeFailure, request.Policy.PolicyId, null);
        if (request.RuntimeSupported is not null && !request.RuntimeSupported.Contains(request.Capability)) return new(PolicyDecisionOutcome.Unavailable, "capability is unavailable in the runtime", request.Policy.PolicyId, null);
        var applicability = TeacherPolicyScopeMatcher.Evaluate(request.Policy, request.Context.Scope);
        if (!applicability.Applicable) return new(PolicyDecisionOutcome.Denied, applicability.Reason, request.Policy.PolicyId, null);
        var evaluation = TeacherPolicyEvaluator.Evaluate(request.Policy, request.Capability);
        var rule = request.Policy.Rules.Where(candidate => candidate.Capability.Equals(request.Capability, StringComparison.Ordinal)).OrderByDescending(candidate => candidate.Priority).FirstOrDefault();
        var outcome = evaluation.IsConstrained ? PolicyDecisionOutcome.Constrained : evaluation.Allowed ? PolicyDecisionOutcome.Allowed : PolicyDecisionOutcome.Denied;
        return new(outcome, evaluation.Reason, request.Policy.PolicyId, rule?.RuleId);
    }
}

public static class TeacherPolicyScopeMatcher
{
    public static TeacherPolicyApplicabilityResult Evaluate(TeacherPolicy policy, TeacherPolicyApplicabilityRequest request)
    {
        ArgumentNullException.ThrowIfNull(policy);
        ArgumentNullException.ThrowIfNull(request);
        if (!TeacherPolicyValidator.Validate(policy).IsValid) return new(false, "policy is invalid");
        if (policy.Validity != TeacherPolicyValidity.Active) return new(false, $"policy is {policy.Validity.ToString().ToLowerInvariant()}");

        if (policy.Scope.Equals("local", StringComparison.OrdinalIgnoreCase))
            return request.Kind == TeacherPolicyScopeKind.Unmanaged ? new(true, "local policy applies to unmanaged scope") : new(false, "local policy does not apply to restricted session");
        if (!policy.Scope.Equals("restricted-session", StringComparison.OrdinalIgnoreCase)) return new(false, "policy scope is unknown");
        if (request.Kind != TeacherPolicyScopeKind.RestrictedSession) return new(false, "restricted-session policy requires a restricted session");
        if (!string.Equals(policy.IssuerReference, request.IssuerReference, StringComparison.Ordinal)) return new(false, "policy issuer does not match session");
        if (policy.SessionReference is not null && !string.Equals(policy.SessionReference, request.SessionReference, StringComparison.Ordinal)) return new(false, "policy session does not match");
        return new(true, "restricted-session policy applies");
    }
}

public static class TeacherPolicyEvaluator
{
    public static TeacherPolicyEvaluation Evaluate(TeacherPolicy policy, string capability)
    {
        ArgumentNullException.ThrowIfNull(policy);
        if (policy.ValidationStatus == TeacherPolicyValidationStatus.Invalid) return new(false, "policy validation failed");
        if (!TeacherPolicyValidator.Validate(policy).IsValid) return new(false, "policy is invalid");
        if (policy.Validity != TeacherPolicyValidity.Active) return new(false, $"policy is {policy.Validity.ToString().ToLowerInvariant()}");
        if (string.IsNullOrWhiteSpace(capability)) return new(false, "capability identity is required");

        var rule = policy.Rules
            .Where(candidate => candidate.Capability.Equals(capability, StringComparison.Ordinal))
            .OrderByDescending(candidate => candidate.Priority)
            .FirstOrDefault();
        if (rule is null) return new(true, "no matching restriction");
        if (rule.Effect == TeacherPolicyRuleEffect.Constrain) return new(true, string.IsNullOrWhiteSpace(rule.Reason) ? "policy constrained capability" : rule.Reason, true);
        return new(rule.Effect == TeacherPolicyRuleEffect.Allow, string.IsNullOrWhiteSpace(rule.Reason) ? $"policy {rule.Effect.ToString().ToLowerInvariant()}ed capability" : rule.Reason);
    }
}

public sealed class TeacherPolicyCapabilityPolicy : ICapabilityPolicy
{
    private readonly TeacherPolicy _policy;
    private readonly CapabilityRegistry _registry;
    private readonly IReadOnlySet<string>? _supported;

    public TeacherPolicyCapabilityPolicy(TeacherPolicy policy, CapabilityRegistry registry, IReadOnlySet<string>? supported = null)
    {
        _policy = policy ?? throw new ArgumentNullException(nameof(policy));
        _registry = registry ?? throw new ArgumentNullException(nameof(registry));
        _supported = supported;
    }

    public CapabilityPolicyDecision Decide(string capabilityId)
    {
        if (string.IsNullOrWhiteSpace(capabilityId) || capabilityId.Any(char.IsWhiteSpace)) return new(false, "capability identity is malformed");
        try { _registry.Get(capabilityId); }
        catch (KeyNotFoundException) { return new(false, "capability is not registered"); }
        if (_supported is not null && !_supported.Contains(capabilityId)) return new(false, "capability is unsupported by the runtime");

        var evaluation = TeacherPolicyEvaluator.Evaluate(_policy, capabilityId);
        return new(evaluation.Allowed, evaluation.Reason);
    }
}
