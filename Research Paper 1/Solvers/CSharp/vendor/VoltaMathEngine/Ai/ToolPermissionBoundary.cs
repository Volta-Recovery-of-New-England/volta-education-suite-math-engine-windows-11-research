using VoltaMathEngine.Application;

namespace VoltaMathEngine.Ai;

public interface IToolCapabilityPolicy
{
    bool Allows(string capability);
}
public sealed class CapabilityToolPolicy : IToolCapabilityPolicy
{
    private readonly IReadOnlySet<string>? _allowed;
    private readonly ICapabilityPolicy? _centralPolicy;
    public CapabilityToolPolicy(IReadOnlySet<string> allowed) => _allowed = allowed ?? throw new ArgumentNullException(nameof(allowed));
    public CapabilityToolPolicy(ICapabilityPolicy centralPolicy) => _centralPolicy = centralPolicy ?? throw new ArgumentNullException(nameof(centralPolicy));
    public bool Allows(string capability) => _centralPolicy?.Decide(capability).Allowed ?? _allowed!.Contains(capability);
}
public sealed class ToolPermissionBoundary
{
    private readonly MathToolRegistry _registry;
    private readonly IToolCapabilityPolicy _policy;
    public ToolPermissionBoundary(MathToolRegistry registry, IToolCapabilityPolicy policy) { _registry = registry; _policy = policy; }
    public IReadOnlyList<MathToolContract> VisibleInventory() => _registry.Inventory().Where(tool => _policy.Allows(tool.Capability)).ToArray();
    public ToolGatewayResponse Invoke(ToolInvocationRequest request)
    {
        request.Validate();
        if (!_registry.TryResolve(request.ToolId, out var tool) || tool is null) return new(new(false, null, "permission-denied-or-unregistered"), request.ToolId, request.CorrelationId, $"permission-boundary:{request.ToolId}", "permission-denied-or-unregistered");
        if (!_policy.Allows(tool.Contract.Capability)) return new(new(false, null, "permission-denied"), request.ToolId, request.CorrelationId, $"permission-boundary:{request.ToolId}", "permission-denied");
        return new ToolInvocationGateway(_registry, _policy).Invoke(request);
    }
}
