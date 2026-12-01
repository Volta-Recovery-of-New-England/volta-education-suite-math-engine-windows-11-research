namespace VoltaMathEngine.Ai;

public sealed record ToolInvocationRequest(string ToolId, IReadOnlyDictionary<string, string> Arguments, IReadOnlySet<string> Capabilities, string CorrelationId)
{
    public ToolInvocationRequest Validate()
    {
        if (string.IsNullOrWhiteSpace(ToolId) || string.IsNullOrWhiteSpace(CorrelationId)) throw new ArgumentException("Tool invocation identity is required.");
        return this;
    }
}
public sealed record ToolGatewayResponse(ToolInvocationResult Result, string ToolId, string CorrelationId, string Provenance, string Diagnostic);
public sealed class ToolInvocationGateway
{
    private readonly MathToolRegistry _registry;
    private readonly IToolCapabilityPolicy _policy;
    public ToolInvocationGateway(MathToolRegistry registry, IToolCapabilityPolicy policy)
    {
        _registry = registry ?? throw new ArgumentNullException(nameof(registry));
        _policy = policy ?? throw new ArgumentNullException(nameof(policy));
    }
    public ToolGatewayResponse Invoke(ToolInvocationRequest request)
    {
        request.Validate();
        if (!_registry.TryResolve(request.ToolId, out var tool) || tool is null)
        {
            var missing = new ToolInvocationResult(false, null, "Tool is not registered.");
            return new(missing, request.ToolId, request.CorrelationId, $"gateway:{request.ToolId}:{request.CorrelationId}", missing.Diagnostic!);
        }
        if (!_policy.Allows(tool.Contract.Capability))
        {
            var denied = new ToolInvocationResult(false, null, "permission-denied");
            return new(denied, request.ToolId, request.CorrelationId, $"gateway:{request.ToolId}:{request.CorrelationId}", denied.Diagnostic!);
        }
        var authorizedCapabilities = new HashSet<string>(StringComparer.Ordinal) { tool.Contract.Capability };
        var result = _registry.Execute(request.ToolId, request.Arguments, authorizedCapabilities);
        var diagnostic = result.IsSuccess ? "invoked" : result.Diagnostic ?? "tool-failed";
        return new(result, request.ToolId, request.CorrelationId, $"gateway:{request.ToolId}:{request.CorrelationId}", diagnostic);
    }
}
