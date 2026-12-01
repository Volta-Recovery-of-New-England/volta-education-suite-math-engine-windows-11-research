using VoltaMathEngine.Ai;

namespace VoltaMathEngine.Ach;

/// <summary>
/// The application's single AI session: the gate, the model host and the router built on them. Nothing here loads a model until the user has turned
/// AI on and acknowledged the session disclaimer, and a machine without the tier's model simply reports that once.
/// </summary>
public sealed class AchSession
{
    public static AchSession Shared { get; } = new(AchModelCatalog.CreateDefault().Find("S")!);

    public AchSession(AchModelTier tier, Func<IAchModel?>? loader = null)
    {
        Tier = tier;
        Gate = new AchAiGate();
        Thresholds = AchThresholds.Default;
        Host = new AchRuntimeHost(loader ?? (() => LoadOllama(tier)), Gate, Thresholds);
        Router = new AchRouter(AchDefaults.Capabilities(), Thresholds, Host);
        Annotator = new AchExplanationAnnotator(Host, Thresholds);
    }

    public AchModelTier Tier { get; }
    public AchAiGate Gate { get; }
    public AchThresholds Thresholds { get; }
    public AchRuntimeHost Host { get; }
    public AchRouter Router { get; }
    public AchExplanationAnnotator Annotator { get; }

    /// <summary>Finds the tier's model in the local Ollama install. Returns null, never throws, when Ollama or the model is missing.</summary>
    internal static IAchModel? LoadOllama(AchModelTier tier)
    {
        try
        {
            var provider = new OllamaModelProvider();
            using var timeout = new CancellationTokenSource(TimeSpan.FromSeconds(10));
            var probe = provider.ProbeAsync(timeout.Token).GetAwaiter().GetResult();
            // The provider only serves IDs exactly as it listed them (for example with a :latest tag), so the matched listing is what is used.
            // The tier's own model first; the listed fallback only when that one is not installed.
            var installed = probe.IsSuccess ? new[] { tier.ProviderModelId, tier.FallbackModelId }.Where(static id => id is not null)
                .Select(id => probe.Value!.FirstOrDefault(m => m.Id.Equals(id, StringComparison.OrdinalIgnoreCase) || m.Id.StartsWith(id + ":", StringComparison.OrdinalIgnoreCase)))
                .FirstOrDefault(static m => m is not null) : null;
            return installed is null ? null : new ProviderAchModel(provider, installed.Id);
        }
        catch (Exception)
        {
            return null;
        }
    }
}
