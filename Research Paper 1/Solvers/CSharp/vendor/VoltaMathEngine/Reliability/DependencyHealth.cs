namespace VoltaMathEngine.Reliability;

public enum DependencyHealthState { Healthy, Degraded, Unavailable, Failed }
public sealed record DependencyHealth(string Id, bool Required, DependencyHealthState State, string? Reason)
{
    public bool AllowsCoreOperation => Required ? State == DependencyHealthState.Healthy : true;
}

public sealed class DependencyHealthRegistry
{
    private readonly Dictionary<string, DependencyHealth> _dependencies = new(StringComparer.Ordinal);
    public void Register(DependencyHealth dependency)
    {
        if (dependency is null || string.IsNullOrWhiteSpace(dependency.Id)) throw new ArgumentException("Dependency identity is required.", nameof(dependency));
        if (!_dependencies.TryAdd(dependency.Id, dependency)) throw new InvalidOperationException($"Dependency '{dependency.Id}' is already registered.");
    }
    public void Update(string id, DependencyHealthState state, string? reason = null)
    {
        if (!_dependencies.TryGetValue(id, out var dependency)) throw new KeyNotFoundException("Dependency is not registered.");
        _dependencies[id] = dependency with { State = state, Reason = reason };
    }
    public bool Contains(string id) => _dependencies.ContainsKey(id);
    public DependencyHealth Get(string id) => _dependencies.TryGetValue(id, out var dependency) ? dependency : throw new KeyNotFoundException("Dependency is not registered.");
    public bool CanRunCore() => _dependencies.Values.Where(dependency => dependency.Required).All(dependency => dependency.State == DependencyHealthState.Healthy);
    public string? CoreBlockedReason()
    {
        var blocking = _dependencies.Values.Where(dependency => dependency.Required && dependency.State != DependencyHealthState.Healthy).OrderBy(dependency => dependency.Id, StringComparer.Ordinal).FirstOrDefault();
        return blocking is null ? null : $"{blocking.Id} is {blocking.State.ToString().ToLowerInvariant()}" + (string.IsNullOrWhiteSpace(blocking.Reason) ? "" : $" ({blocking.Reason})");
    }
    public IReadOnlyList<DependencyHealth> Snapshot() => _dependencies.Values.OrderBy(dependency => dependency.Id, StringComparer.Ordinal).ToArray();
}
