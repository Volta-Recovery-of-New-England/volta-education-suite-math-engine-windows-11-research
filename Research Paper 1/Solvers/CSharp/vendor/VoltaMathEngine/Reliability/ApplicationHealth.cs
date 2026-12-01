using VoltaMathEngine.Installation;

namespace VoltaMathEngine.Reliability;

public static class ApplicationHealth
{
    public const string MathCore = "math-core";
    public const string NotesProcessor = "notes-processor";
    public const string AiProvider = "ai-provider";

    public static DependencyHealthRegistry CreateDefault()
    {
        var registry = new DependencyHealthRegistry();
        registry.Register(new(MathCore, true, DependencyHealthState.Healthy, null));
        registry.Register(new(NotesProcessor, false, DependencyHealthState.Unavailable, "not-started"));
        registry.Register(new(AiProvider, false, DependencyHealthState.Unavailable, "not-probed"));
        return registry;
    }

    public static void EnsureMathCore(DependencyHealthRegistry registry)
    {
        ArgumentNullException.ThrowIfNull(registry);
        if (!registry.Contains(MathCore)) registry.Register(new(MathCore, true, DependencyHealthState.Healthy, null));
    }

    public static void ApplyOllama(DependencyHealthRegistry registry, OllamaProvisioningState state)
    {
        ArgumentNullException.ThrowIfNull(registry);
        ArgumentNullException.ThrowIfNull(state);
        var (health, reason) = state.Availability switch
        {
            OllamaAvailability.Ready => (DependencyHealthState.Healthy, (string?)null),
            OllamaAvailability.InstalledNoModels => (DependencyHealthState.Degraded, state.Reason ?? "no-models"),
            OllamaAvailability.Unreachable => (DependencyHealthState.Failed, state.Reason ?? "unreachable"),
            _ => (DependencyHealthState.Unavailable, state.Reason ?? "provider-not-installed")
        };
        registry.Update(AiProvider, health, reason);
    }

    public static string Describe(DependencyHealth dependency) => dependency.Id switch
    {
        MathCore => $"Calculation engine: {Word(dependency.State)}",
        NotesProcessor => $"Document editor: {Word(dependency.State)}",
        AiProvider => $"Local AI: {Word(dependency.State)}",
        _ => $"{dependency.Id}: {Word(dependency.State)}"
    } + (string.IsNullOrWhiteSpace(dependency.Reason) ? "" : $" ({dependency.Reason})");

    private static string Word(DependencyHealthState state) => state switch
    {
        DependencyHealthState.Healthy => "ready",
        DependencyHealthState.Degraded => "limited",
        DependencyHealthState.Unavailable => "unavailable",
        _ => "failed"
    };
}
