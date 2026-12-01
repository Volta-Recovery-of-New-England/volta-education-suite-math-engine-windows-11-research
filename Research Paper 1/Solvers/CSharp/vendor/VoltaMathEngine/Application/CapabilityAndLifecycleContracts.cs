using System.Collections.Concurrent;

namespace VoltaMathEngine.Application;

public sealed record CapabilityDefinition(string Id, string Owner, string Description, IReadOnlyList<string> Dependencies)
{
    public CapabilityDefinition(string id, string owner, string description) : this(id, owner, description, []) { }
}

public sealed class CapabilityRegistry
{
    private readonly Dictionary<string, CapabilityDefinition> _definitions = new(StringComparer.Ordinal);
    public void Register(CapabilityDefinition definition)
    {
        if (string.IsNullOrWhiteSpace(definition.Id)) throw new ArgumentException("Capability identity is required.", nameof(definition));
        if (!_definitions.TryAdd(definition.Id, definition)) throw new InvalidOperationException($"Capability '{definition.Id}' is already registered.");
    }
    public CapabilityDefinition Get(string id) => _definitions.TryGetValue(id, out var definition) ? definition : throw new KeyNotFoundException($"Capability '{id}' is not registered.");
    public IReadOnlyList<CapabilityDefinition> All() => _definitions.Values.OrderBy(definition => definition.Id, StringComparer.Ordinal).ToArray();
}

public enum CapabilityAvailabilityState { Available, Unsupported, Restricted, TemporarilyUnavailable, DependencyUnavailable, ConfigurationUnavailable }
public sealed record CapabilityAvailability(string Id, CapabilityAvailabilityState State, string Reason, string Source)
{
    public bool IsAvailable => State == CapabilityAvailabilityState.Available;
}
public sealed record CapabilityRuntimeSnapshot(IReadOnlySet<string> Supported, IReadOnlySet<string> TemporarilyUnavailable, IReadOnlySet<string> ConfigurationUnavailable)
{
    public static CapabilityRuntimeSnapshot Empty => new(new HashSet<string>(StringComparer.Ordinal), new HashSet<string>(StringComparer.Ordinal), new HashSet<string>(StringComparer.Ordinal));
}
public sealed record CapabilityPolicyDecision(bool Allowed, string Reason);
public interface ICapabilityPolicy { CapabilityPolicyDecision Decide(string capabilityId); }
public sealed class AllowAllCapabilityPolicy : ICapabilityPolicy { public CapabilityPolicyDecision Decide(string capabilityId) => new(true, "no policy restriction"); }

public sealed class CapabilityResolver
{
    public IReadOnlyList<CapabilityAvailability> Resolve(CapabilityRegistry registry, CapabilityRuntimeSnapshot runtime, ICapabilityPolicy? policy = null)
    {
        ArgumentNullException.ThrowIfNull(registry); ArgumentNullException.ThrowIfNull(runtime); policy ??= new AllowAllCapabilityPolicy();
        return registry.All().Select(definition => ResolveOne(definition, registry, runtime, policy, new HashSet<string>(StringComparer.Ordinal))).ToArray();
    }
    private static CapabilityAvailability ResolveOne(CapabilityDefinition definition, CapabilityRegistry registry, CapabilityRuntimeSnapshot runtime, ICapabilityPolicy policy, HashSet<string> visiting)
    {
        if (!visiting.Add(definition.Id)) return new(definition.Id, CapabilityAvailabilityState.DependencyUnavailable, "capability dependency cycle", "registry");
        try
        {
            if (!runtime.Supported.Contains(definition.Id)) return new(definition.Id, CapabilityAvailabilityState.Unsupported, "runtime does not support capability", "runtime");
            if (runtime.ConfigurationUnavailable.Contains(definition.Id)) return new(definition.Id, CapabilityAvailabilityState.ConfigurationUnavailable, "configuration is unavailable", "configuration");
            if (runtime.TemporarilyUnavailable.Contains(definition.Id)) return new(definition.Id, CapabilityAvailabilityState.TemporarilyUnavailable, "runtime service is temporarily unavailable", "runtime");
            foreach (var dependencyId in definition.Dependencies)
            {
                var dependency = ResolveOne(registry.Get(dependencyId), registry, runtime, policy, visiting);
                if (!dependency.IsAvailable) return new(definition.Id, CapabilityAvailabilityState.DependencyUnavailable, $"dependency '{dependencyId}' is {dependency.State}", "dependency");
            }
            var decision = policy.Decide(definition.Id);
            return decision.Allowed ? new(definition.Id, CapabilityAvailabilityState.Available, "capability is available", "runtime+policy") : new(definition.Id, CapabilityAvailabilityState.Restricted, decision.Reason, "policy");
        }
        finally { visiting.Remove(definition.Id); }
    }
}

public sealed record ServiceDefinition(string Id, bool Optional, IReadOnlyList<string> Dependencies)
{
    public ServiceDefinition(string id, bool optional = false) : this(id, optional, []) { }
}

public sealed class ServiceInitializationPlanner
{
    public IReadOnlyList<string> Order(IEnumerable<ServiceDefinition> definitions)
    {
        var items = (definitions ?? throw new ArgumentNullException(nameof(definitions))).ToDictionary(item => item.Id, StringComparer.Ordinal);
        var result = new List<string>(); var visiting = new HashSet<string>(StringComparer.Ordinal); var visited = new HashSet<string>(StringComparer.Ordinal);
        foreach (var item in items.Values.OrderBy(item => item.Id, StringComparer.Ordinal)) Visit(item);
        return result;
        void Visit(ServiceDefinition item)
        {
            if (visited.Contains(item.Id)) return;
            if (!visiting.Add(item.Id)) throw new InvalidOperationException("Service dependency cycle detected.");
            foreach (var dependency in item.Dependencies.OrderBy(value => value, StringComparer.Ordinal))
            {
                if (!items.TryGetValue(dependency, out var prerequisite)) throw new InvalidOperationException($"Service '{item.Id}' requires missing service '{dependency}'.");
                Visit(prerequisite);
            }
            visiting.Remove(item.Id); visited.Add(item.Id); result.Add(item.Id);
        }
    }
}

public enum BackgroundOperationState { Queued, Running, Canceling, Completed, Failed, Canceled }
public sealed record BackgroundOperationSnapshot(Guid Id, BackgroundOperationState State, double Progress, string? Message, string? Owner, string? Error);

public sealed class BackgroundOperationManager
{
    private sealed class Operation(Guid id, string? owner, Func<CancellationToken, IProgress<double>, Task<object?>> work, Func<ValueTask>? cleanup)
    {
        public readonly object Gate = new(); public readonly CancellationTokenSource Cancellation = new(); public readonly Guid Id = id; public readonly string? Owner = owner; public readonly Func<CancellationToken, IProgress<double>, Task<object?>> Work = work; public readonly Func<ValueTask>? Cleanup = cleanup; public BackgroundOperationSnapshot Snapshot = new(id, BackgroundOperationState.Queued, 0, null, owner, null);
    }
    private readonly ConcurrentDictionary<Guid, Operation> _operations = new();
    public BackgroundOperationSnapshot Start(string? owner, Func<CancellationToken, IProgress<double>, Task<object?>> work, Func<ValueTask>? cleanup = null)
    {
        ArgumentNullException.ThrowIfNull(work); var operation = new Operation(Guid.NewGuid(), owner, work, cleanup); _operations[operation.Id] = operation; _ = RunAsync(operation); return operation.Snapshot;
    }
    public BackgroundOperationSnapshot Get(Guid id) => _operations.TryGetValue(id, out var operation) ? operation.Snapshot : throw new KeyNotFoundException("Operation is not registered.");
    public bool Cancel(Guid id)
    {
        if (!_operations.TryGetValue(id, out var operation)) return false;
        lock (operation.Gate) { if (operation.Snapshot.State is BackgroundOperationState.Completed or BackgroundOperationState.Failed or BackgroundOperationState.Canceled) return false; operation.Snapshot = operation.Snapshot with { State = BackgroundOperationState.Canceling }; operation.Cancellation.Cancel(); return true; }
    }
    private async Task RunAsync(Operation operation)
    {
        lock (operation.Gate) operation.Snapshot = operation.Snapshot with { State = BackgroundOperationState.Running };
        try
        {
            var progress = new Progress<double>(value => { lock (operation.Gate) operation.Snapshot = operation.Snapshot with { Progress = Math.Clamp(value, 0, 1) }; });
            await operation.Work(operation.Cancellation.Token, progress);
            lock (operation.Gate) operation.Snapshot = operation.Snapshot with { State = operation.Cancellation.IsCancellationRequested ? BackgroundOperationState.Canceled : BackgroundOperationState.Completed, Progress = operation.Cancellation.IsCancellationRequested ? operation.Snapshot.Progress : 1 };
        }
        catch (OperationCanceledException) { lock (operation.Gate) operation.Snapshot = operation.Snapshot with { State = BackgroundOperationState.Canceled }; }
        catch (Exception) { lock (operation.Gate) operation.Snapshot = operation.Snapshot with { State = BackgroundOperationState.Failed, Error = "background-operation-failed" }; }
        finally { if (operation.Cleanup is not null) { try { await operation.Cleanup(); } catch { } } }
    }
}

public enum VoltaErrorCategory { Math, Ai, Persistence, Setup, Policy, Ui, Lifecycle, Unknown }
public sealed record VoltaError(VoltaErrorCategory Category, string Code, string SafeMessage, string CorrelationId, bool IsRecoverable, ErrorSeverity Severity = ErrorSeverity.Error, RecoveryAction Recovery = RecoveryAction.None, string? TechnicalReference = null);
public static class VoltaErrorMapper
{
    public static VoltaError Map(Exception error, VoltaErrorCategory category, string? correlationId = null, bool recoverable = false) => new(category, CodeFor(error), SafeMessageFor(error), correlationId ?? $"error-{Guid.NewGuid():N}", recoverable, recoverable ? ErrorSeverity.Warning : ErrorSeverity.Error, recoverable ? RecoveryAction.Retry : RecoveryAction.None);
    private static string CodeFor(Exception error) => error switch { OperationCanceledException => "operation-canceled", ArgumentException => "invalid-input", UnauthorizedAccessException => "access-denied", IOException => "io-failure", _ => "unexpected-failure" };
    private static string SafeMessageFor(Exception error) => error switch { OperationCanceledException => "The operation was canceled.", ArgumentException => "The supplied input is invalid.", UnauthorizedAccessException => "The operation is not permitted.", IOException => "The required resource could not be accessed.", _ => "The operation failed." };
}
