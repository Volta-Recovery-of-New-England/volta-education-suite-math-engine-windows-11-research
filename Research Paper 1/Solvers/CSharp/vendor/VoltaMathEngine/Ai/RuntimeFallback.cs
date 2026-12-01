namespace VoltaMathEngine.Ai;

public enum AiAvailability { Available, Unavailable }
public sealed record AiFallbackState(AiAvailability Availability, string? FailureCategory, bool CanRetry);
public sealed record AiFallbackResult<T>(bool UsedAi, T? Value, AiFallbackState State);
public sealed class RuntimeFallbackCoordinator
{
    public AiFallbackState Inspect(IReadOnlyList<ProviderDescriptor> providers) => providers.Any(provider => provider.Available) ? new(AiAvailability.Available, null, true) : new(AiAvailability.Unavailable, "no-usable-provider", true);
    public async Task<AiFallbackResult<T>> ExecuteOrFallbackAsync<T>(IReadOnlyList<ProviderDescriptor> providers, Func<Task<T>> operation, T deterministicFallback, Func<Task<bool>>? retry = null)
    {
        var state = Inspect(providers);
        if (state.Availability == AiAvailability.Unavailable) return new(false, deterministicFallback, state);
        try { return new(true, await operation().ConfigureAwait(false), state); }
        catch { return new(false, deterministicFallback, new(AiAvailability.Unavailable, "runtime-failure", retry is not null)); }
    }
}
