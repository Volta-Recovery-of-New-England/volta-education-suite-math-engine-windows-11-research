namespace VoltaMathEngine.Ai;

public enum CapabilityResolutionState { Supported, Degraded, Unavailable }
public sealed record ModelCapabilityResolution(CapabilityResolutionState State, IReadOnlySet<string> MissingCapabilities, string? Alternative)
{
    public string Reason => MissingCapabilities.Count == 0 ? "capabilities-supported" : $"missing-capabilities:{string.Join(",", MissingCapabilities.Order(StringComparer.Ordinal))}";
}
public static class ModelCapabilityResolver
{
    public static ModelCapabilityResolution Resolve(ModelMetadata model, IEnumerable<string> requiredCapabilities, string? alternative = null)
    {
        var missing = requiredCapabilities.Where(capability => !model.Capabilities.Contains(capability)).ToHashSet(StringComparer.Ordinal);
        if (missing.Count == 0) return new(CapabilityResolutionState.Supported, missing, null);
        return new(alternative is null ? CapabilityResolutionState.Unavailable : CapabilityResolutionState.Degraded, missing, alternative);
    }
}
