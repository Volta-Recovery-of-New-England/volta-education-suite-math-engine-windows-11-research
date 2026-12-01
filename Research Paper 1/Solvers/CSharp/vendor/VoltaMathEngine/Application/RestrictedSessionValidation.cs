namespace VoltaMathEngine.Application;

public sealed record RestrictedSessionStartValidation(bool IsValid, IReadOnlyList<string> Reasons)
{
    public static RestrictedSessionStartValidation Valid { get; } = new(true, []);
}

public static class RestrictedSessionStartValidator
{
    public static RestrictedSessionStartValidation Validate(
        TeacherPolicy? policy,
        PolicyExecutionContext? context,
        PolicyAuthenticityResult? authenticity,
        IReadOnlyList<string> requiredCapabilities,
        IReadOnlySet<string> runtimeSupported,
        IPolicyDecisionService? decisionService)
    {
        var reasons = new List<string>();
        if (policy is null || !TeacherPolicyValidator.Validate(policy).IsValid || policy.Validity != TeacherPolicyValidity.Active) reasons.Add("policy is missing or invalid");
        if (context is null || context.Role != PolicyExecutionRole.RestrictedUser || context.Scope.Kind != TeacherPolicyScopeKind.RestrictedSession) reasons.Add("restricted execution context is missing");
        if (authenticity?.State != PolicyAuthenticityState.Trusted) reasons.Add("policy authenticity is not trusted");
        if (decisionService is null) reasons.Add("policy enforcement service is unavailable");
        if (policy is not null && context is not null && decisionService is not null)
            foreach (var capability in requiredCapabilities)
            {
                if (!runtimeSupported.Contains(capability)) { reasons.Add($"capability is unsupported: {capability}"); continue; }
                var decision = decisionService.Decide(new(policy, context, capability, runtimeSupported));
                if (!decision.Allowed) reasons.Add($"capability is restricted: {capability}");
            }
        return reasons.Count == 0 ? RestrictedSessionStartValidation.Valid : new(false, reasons);
    }
}
