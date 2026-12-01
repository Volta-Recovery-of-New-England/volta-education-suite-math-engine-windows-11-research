namespace VoltaMathEngine.Application;

public sealed record PolicyProviderDescriptor(string Id, bool Available, string? AuthorityReference = null);
public sealed record PolicyRetrievalRequest(string Scope, string? SessionReference, string CorrelationId)
{
    public PolicyRetrievalRequest Validate() => string.IsNullOrWhiteSpace(Scope) || string.IsNullOrWhiteSpace(CorrelationId)
        ? throw new ArgumentException("Policy retrieval scope and correlation identity are required.")
        : this;
}
public enum PolicyProviderFailureKind { None, Unavailable, Failed, Canceled, InvalidPolicy }
public enum PolicyRetrievalState { Policy, NoPolicy, NotModified, Offline, Error, InvalidPolicy, Canceled }
public sealed record PolicyRetrievalResult(TeacherPolicy? Policy, PolicyProviderFailureKind Failure, string? Diagnostic, string? AuthenticityReference, PolicyRetrievalState? ExplicitState = null)
{
    public PolicyRetrievalState State => ExplicitState ?? Failure switch
    {
        PolicyProviderFailureKind.Canceled => PolicyRetrievalState.Canceled,
        PolicyProviderFailureKind.Unavailable => PolicyRetrievalState.Offline,
        PolicyProviderFailureKind.InvalidPolicy => PolicyRetrievalState.InvalidPolicy,
        PolicyProviderFailureKind.Failed => PolicyRetrievalState.Error,
        _ => Policy is null ? PolicyRetrievalState.NoPolicy : PolicyRetrievalState.Policy
    };
    public bool IsSuccess => State == PolicyRetrievalState.Policy;
    public bool RetryRecommended => State is PolicyRetrievalState.Offline or PolicyRetrievalState.Error;
    public static PolicyRetrievalResult Success(TeacherPolicy policy, string? authenticityReference = null)
        => new(policy ?? throw new ArgumentNullException(nameof(policy)), PolicyProviderFailureKind.None, null, authenticityReference);
    public static PolicyRetrievalResult NoPolicy(string? diagnostic = null) => new(null, PolicyProviderFailureKind.None, diagnostic, null, PolicyRetrievalState.NoPolicy);
    public static PolicyRetrievalResult NotModified(string? authenticityReference = null) => new(null, PolicyProviderFailureKind.None, "policy is not modified", authenticityReference, PolicyRetrievalState.NotModified);
    public static PolicyRetrievalResult FailureResult(PolicyProviderFailureKind failure, string diagnostic)
        => failure is PolicyProviderFailureKind.None ? throw new ArgumentException("A failure result requires a failure kind.", nameof(failure)) : new(null, failure, diagnostic, null);
}

public interface ITeacherPolicyProvider
{
    PolicyProviderDescriptor Descriptor { get; }
    Task<PolicyRetrievalResult> RetrieveAsync(PolicyRetrievalRequest request, CancellationToken cancellationToken = default);
}

public enum PolicyAuthenticityState { Trusted, Untrusted, Unknown, Error }
public sealed record PolicyAuthenticityRequest(TeacherPolicy Policy, string? EvidenceReference);
public sealed record PolicyAuthenticityResult(PolicyAuthenticityState State, string? Diagnostic, string? EvidenceReference);
public interface IPolicyAuthenticityVerifier
{
    PolicyAuthenticityResult Verify(PolicyAuthenticityRequest request);
}

public sealed class MockPolicyAuthenticityVerifier(PolicyAuthenticityState state, string? diagnostic = null) : IPolicyAuthenticityVerifier
{
    public PolicyAuthenticityResult Verify(PolicyAuthenticityRequest request)
    {
        ArgumentNullException.ThrowIfNull(request);
        return new(state, diagnostic, request.EvidenceReference);
    }
}

public sealed class MockTeacherPolicyProvider : ITeacherPolicyProvider
{
    private readonly TeacherPolicy? _policy;
    private readonly PolicyProviderFailureKind _failure;
    private readonly string? _diagnostic;
    private readonly string? _authenticityReference;
    public PolicyProviderDescriptor Descriptor { get; }

    public MockTeacherPolicyProvider(TeacherPolicy? policy, bool available = true, PolicyProviderFailureKind failure = PolicyProviderFailureKind.None, string? diagnostic = null, string? authenticityReference = null, string providerId = "mock-policy")
    {
        Descriptor = new(providerId, available, authenticityReference);
        _policy = policy;
        _failure = failure;
        _diagnostic = diagnostic;
        _authenticityReference = authenticityReference;
    }

    public async Task<PolicyRetrievalResult> RetrieveAsync(PolicyRetrievalRequest request, CancellationToken cancellationToken = default)
    {
        request.Validate();
        await Task.Yield();
        if (cancellationToken.IsCancellationRequested) return PolicyRetrievalResult.FailureResult(PolicyProviderFailureKind.Canceled, "policy retrieval was canceled");
        if (!Descriptor.Available) return PolicyRetrievalResult.FailureResult(PolicyProviderFailureKind.Unavailable, "policy provider is unavailable");
        if (_failure != PolicyProviderFailureKind.None) return PolicyRetrievalResult.FailureResult(_failure, _diagnostic ?? "policy provider failed");
        if (_policy is null) return PolicyRetrievalResult.NoPolicy("policy provider returned no policy");
        if (!TeacherPolicyValidator.Validate(_policy).IsValid) return PolicyRetrievalResult.FailureResult(PolicyProviderFailureKind.InvalidPolicy, "policy provider returned an invalid policy");
        return PolicyRetrievalResult.Success(_policy, _authenticityReference);
    }
}
