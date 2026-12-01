using VoltaMathEngine.Ai;

namespace VoltaMathEngine.Installation;

public enum OllamaAvailability { NotInstalled, Unreachable, InstalledNoModels, Ready }
public sealed record OllamaProvisioningState(OllamaAvailability Availability, IReadOnlyList<ModelMetadata> Models, string? Reason, bool CanContinueWithoutAi);

public sealed class OllamaProvisioningService
{
    private readonly OllamaModelProvider _provider;
    public OllamaProvisioningService(OllamaModelProvider provider) => _provider = provider ?? throw new ArgumentNullException(nameof(provider));
    public async Task<OllamaProvisioningState> DetectAsync(CancellationToken cancellationToken = default)
    {
        var result = await _provider.ProbeAsync(cancellationToken);
        if (result.Failure == RuntimeFailureKind.Canceled) return new(OllamaAvailability.Unreachable, [], "probe-canceled", true);
        if (result.Failure == RuntimeFailureKind.ProviderUnavailable) return new(OllamaAvailability.NotInstalled, [], result.Diagnostic, true);
        if (!result.IsSuccess) return new(OllamaAvailability.Unreachable, [], result.Diagnostic, true);
        var models = result.Value!;
        return new(models.Count == 0 ? OllamaAvailability.InstalledNoModels : OllamaAvailability.Ready, models, models.Count == 0 ? "no-models" : null, true);
    }
}
