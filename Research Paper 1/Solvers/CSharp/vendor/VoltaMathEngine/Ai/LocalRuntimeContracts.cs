namespace VoltaMathEngine.Ai;

public sealed record ProviderDescriptor(string Id, string DisplayName, IReadOnlySet<string> Capabilities, bool Available);
public sealed record ModelMetadata(string Id, string ProviderId, string? Format, long? SizeBytes, int? ContextWindow, IReadOnlySet<string> Capabilities, bool Available);
public sealed record InferenceRequest(string ModelId, IReadOnlyList<string> Messages, double Temperature = 0, int MaxTokens = 256, string? CorrelationId = null)
{
    public InferenceRequest Validate() => string.IsNullOrWhiteSpace(ModelId) || Messages.Count == 0 || MaxTokens is < 1 or > 1_000_000 || Temperature is < 0 or > 2 ? throw new ArgumentException("Inference request is invalid or outside supported limits.") : this;
}
public sealed record InferenceResponse(string Text, string ModelId, string? CorrelationId);
public sealed record InferenceChunk(string Text, bool IsFinal, string? Error = null);
public enum RuntimeFailureKind { ProviderUnavailable, InvalidRequest, ProviderFailure, Canceled, MalformedResponse }
public sealed record RuntimeResult<T>(T? Value, RuntimeFailureKind? Failure, string? Diagnostic)
{
    public bool IsSuccess => Value is not null && Failure is null;
    public static RuntimeResult<T> Success(T value) => new(value, null, null);
    public static RuntimeResult<T> Failed(RuntimeFailureKind failure, string diagnostic) => new(default, failure, diagnostic);
}
public interface IModelProvider
{
    ProviderDescriptor Descriptor { get; }
    IReadOnlyList<ModelMetadata> DiscoverModels();
    Task<RuntimeResult<InferenceResponse>> InferAsync(InferenceRequest request, CancellationToken cancellationToken);
    IAsyncEnumerable<InferenceChunk> StreamAsync(InferenceRequest request, CancellationToken cancellationToken);
}
public enum ModelLifecycleState { Unloaded, Loading, Ready, Busy, Unloading, Failed }
public sealed class LocalRuntime
{
    private readonly Dictionary<string, IModelProvider> _providers = new(StringComparer.OrdinalIgnoreCase);
    public ModelLifecycleState State { get; private set; } = ModelLifecycleState.Unloaded;
    public void Register(IModelProvider provider) { if (!_providers.TryAdd(provider.Descriptor.Id, provider)) throw new InvalidOperationException($"Provider '{provider.Descriptor.Id}' is already registered."); }
    public IReadOnlyList<ProviderDescriptor> Providers => _providers.Values.Select(provider => provider.Descriptor).OrderBy(provider => provider.Id, StringComparer.OrdinalIgnoreCase).ToArray();
    public IReadOnlyList<ModelMetadata> DiscoverModels() => _providers.Values.SelectMany(provider => provider.DiscoverModels()).ToArray();
    public async Task<RuntimeResult<InferenceResponse>> InferAsync(string providerId, InferenceRequest request, CancellationToken cancellationToken = default)
    {
        if (!_providers.TryGetValue(providerId, out var provider) || !provider.Descriptor.Available) return RuntimeResult<InferenceResponse>.Failed(RuntimeFailureKind.ProviderUnavailable, "The requested local provider is unavailable.");
        try { request.Validate(); State = ModelLifecycleState.Busy; var result = await provider.InferAsync(request, cancellationToken); State = result.IsSuccess ? ModelLifecycleState.Ready : ModelLifecycleState.Failed; return result; }
        catch (OperationCanceledException) { State = ModelLifecycleState.Ready; return RuntimeResult<InferenceResponse>.Failed(RuntimeFailureKind.Canceled, "Inference was canceled."); }
        catch (Exception error) { State = ModelLifecycleState.Failed; return RuntimeResult<InferenceResponse>.Failed(RuntimeFailureKind.ProviderFailure, error.Message); }
    }
    public void Unload() => State = ModelLifecycleState.Unloaded;
}
