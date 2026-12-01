using VoltaMathEngine.Application;

namespace VoltaMathEngine.Statistics;

public enum StatisticsProviderKind { Inference, Simulation }

public sealed record StatisticsProviderCapability(
    StatisticsProviderKind Kind,
    string ProviderId,
    bool IsAvailable,
    IReadOnlyList<StatisticalDiagnostic> Diagnostics)
{
    public StatisticsProviderCapability Validate()
    {
        if (string.IsNullOrWhiteSpace(ProviderId)) throw new ArgumentException("Statistics provider identity is required.");
        return this;
    }
}

public interface IStatisticsProvider
{
    StatisticsProviderCapability Capability { get; }
    Task<CommandResult<StatisticalResult>> ExecuteAsync(StatisticalDataset dataset, StatisticalAnalysisRequest request, CancellationToken cancellationToken = default);
}

public interface IStatisticsInferenceProvider : IStatisticsProvider { }
public interface IStatisticsSimulationProvider : IStatisticsProvider { }

public sealed class UnavailableStatisticsProvider : IStatisticsInferenceProvider, IStatisticsSimulationProvider
{
    private readonly StatisticsProviderKind _kind;
    public UnavailableStatisticsProvider(StatisticsProviderKind kind, string providerId = "unavailable")
    {
        _kind = kind;
        Capability = new StatisticsProviderCapability(kind, providerId, false, [new("statistics.provider.unavailable", "The statistical provider is unavailable.", ErrorSeverity.Warning)]).Validate();
    }

    public StatisticsProviderCapability Capability { get; }

    public Task<CommandResult<StatisticalResult>> ExecuteAsync(StatisticalDataset dataset, StatisticalAnalysisRequest request, CancellationToken cancellationToken = default)
    {
        ArgumentNullException.ThrowIfNull(dataset);
        ArgumentNullException.ThrowIfNull(request);
        cancellationToken.ThrowIfCancellationRequested();
        return Task.FromResult(CommandResult<StatisticalResult>.Failure(CommandResultStatus.ValidationFailed, "statistics.provider.unavailable", $"The {_kind.ToString().ToLowerInvariant()} provider is unavailable."));
    }
}

public sealed class StatisticsProviderRegistry
{
    private readonly Dictionary<StatisticsProviderKind, IStatisticsProvider> _providers = [];

    public static StatisticsProviderRegistry CreateVitalProviders()
    {
        var registry = new StatisticsProviderRegistry();
        registry.Register(new VitalInferenceProvider());
        registry.Register(new VitalSimulationProvider());
        return registry;
    }

    public void Register(IStatisticsProvider provider)
    {
        ArgumentNullException.ThrowIfNull(provider);
        provider.Capability.Validate();
        if (!_providers.TryAdd(provider.Capability.Kind, provider)) throw new InvalidOperationException($"A provider for '{provider.Capability.Kind}' is already registered.");
    }

    public StatisticsProviderCapability Capability(StatisticsProviderKind kind) =>
        _providers.TryGetValue(kind, out var provider)
            ? provider.Capability
            : new StatisticsProviderCapability(kind, "unregistered", false, [new("statistics.provider.unregistered", "No statistical provider has been registered.", ErrorSeverity.Warning)]);

    public Task<CommandResult<StatisticalResult>> ExecuteAsync(StatisticsProviderKind kind, StatisticalDataset dataset, StatisticalAnalysisRequest request, CancellationToken cancellationToken = default) =>
        _providers.TryGetValue(kind, out var provider)
            ? provider.ExecuteAsync(dataset, request, cancellationToken)
            : Task.FromResult(CommandResult<StatisticalResult>.Failure(CommandResultStatus.ValidationFailed, "statistics.provider.unregistered", "No statistical provider has been registered."));
}
