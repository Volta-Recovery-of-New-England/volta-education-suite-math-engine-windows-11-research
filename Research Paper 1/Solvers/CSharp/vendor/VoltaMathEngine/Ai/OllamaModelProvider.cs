using System.Net;
using System.Net.Http.Json;
using System.Text.Json;

namespace VoltaMathEngine.Ai;

public sealed class OllamaModelProvider : IModelProvider
{
    private readonly HttpClient _client;
    private readonly ProviderDescriptor _descriptor;
    private ProbeState _probeState = new(false, Array.Empty<ModelMetadata>());

    public OllamaModelProvider(HttpClient? client = null)
    {
        _client = client ?? new HttpClient();
        _client.BaseAddress ??= new Uri("http://127.0.0.1:11434/");
        _descriptor = new("ollama", "Ollama", new HashSet<string> { "streaming", "structured-output", "tool-use" }, false);
    }
    public ProviderDescriptor Descriptor => _descriptor with { Available = Volatile.Read(ref _probeState).Available };
    public async Task<RuntimeResult<IReadOnlyList<ModelMetadata>>> ProbeAsync(CancellationToken cancellationToken = default)
    {
        try
        {
            using var response = await _client.GetAsync("api/tags", cancellationToken);
            if (response.StatusCode != HttpStatusCode.OK) return Unavailable(response.StatusCode.ToString());
            using var document = JsonDocument.Parse(await response.Content.ReadAsStringAsync(cancellationToken));
            if (document.RootElement.ValueKind != JsonValueKind.Object ||
                !document.RootElement.TryGetProperty("models", out var models) ||
                models.ValueKind != JsonValueKind.Array) return Malformed();
            var discovered = new List<ModelMetadata>();
            foreach (var model in models.EnumerateArray())
            {
                if (model.ValueKind != JsonValueKind.Object) return Malformed();
                var hasName = model.TryGetProperty("name", out var name);
                var hasModel = model.TryGetProperty("model", out var modelName);
                if ((hasName && name.ValueKind != JsonValueKind.String) ||
                    (hasModel && modelName.ValueKind != JsonValueKind.String)) return Malformed();
                var id = hasName ? name.GetString() : hasModel ? modelName.GetString() : null;
                if (!string.IsNullOrWhiteSpace(id)) discovered.Add(new(id, "ollama", "ollama", null, null, new HashSet<string> { "streaming", "structured-output" }, true));
            }
            var state = new ProbeState(true, discovered.ToArray());
            Volatile.Write(ref _probeState, state);
            return RuntimeResult<IReadOnlyList<ModelMetadata>>.Success(state.Models.ToArray());
        }
        catch (OperationCanceledException) { return Invalidate(RuntimeFailureKind.Canceled, "Ollama probe was canceled."); }
        catch (HttpRequestException) { return Unavailable("connection-failed"); }
        catch (JsonException) { return Malformed(); }
    }
    public IReadOnlyList<ModelMetadata> DiscoverModels() => Volatile.Read(ref _probeState).Models.ToArray();
    public async Task<RuntimeResult<InferenceResponse>> InferAsync(InferenceRequest request, CancellationToken cancellationToken)
    {
        request.Validate();
        var state = Volatile.Read(ref _probeState);
        if (!state.Available) return RuntimeResult<InferenceResponse>.Failed(RuntimeFailureKind.ProviderUnavailable, "Ollama is unavailable.");
        if (!state.Models.Any(model => model.Id.Equals(request.ModelId, StringComparison.OrdinalIgnoreCase))) return RuntimeResult<InferenceResponse>.Failed(RuntimeFailureKind.ProviderUnavailable, "The requested Ollama model is unavailable.");
        try
        {
            using var response = await _client.PostAsJsonAsync("api/generate", new { model = request.ModelId, prompt = string.Join("\n", request.Messages), stream = false, think = false, options = new { temperature = request.Temperature, num_predict = request.MaxTokens } }, cancellationToken);
            if (response.StatusCode != HttpStatusCode.OK) return RuntimeResult<InferenceResponse>.Failed(RuntimeFailureKind.ProviderFailure, $"Ollama returned {(int)response.StatusCode}.");
            using var document = JsonDocument.Parse(await response.Content.ReadAsStringAsync(cancellationToken));
            if (!document.RootElement.TryGetProperty("response", out var text) || text.ValueKind != JsonValueKind.String) return RuntimeResult<InferenceResponse>.Failed(RuntimeFailureKind.MalformedResponse, "Ollama generation response is malformed.");
            return RuntimeResult<InferenceResponse>.Success(new(text.GetString() ?? "", request.ModelId, request.CorrelationId));
        }
        catch (OperationCanceledException) { return RuntimeResult<InferenceResponse>.Failed(RuntimeFailureKind.Canceled, "Ollama inference was canceled."); }
        catch (HttpRequestException) { return RuntimeResult<InferenceResponse>.Failed(RuntimeFailureKind.ProviderFailure, "Ollama request failed."); }
        catch (JsonException) { return RuntimeResult<InferenceResponse>.Failed(RuntimeFailureKind.MalformedResponse, "Ollama generation response is malformed."); }
    }
    public async IAsyncEnumerable<InferenceChunk> StreamAsync(InferenceRequest request, [System.Runtime.CompilerServices.EnumeratorCancellation] CancellationToken cancellationToken)
    {
        var result = await InferAsync(request, cancellationToken);
        yield return result.IsSuccess ? new(result.Value!.Text, true) : new("", true, result.Diagnostic);
    }
    private RuntimeResult<IReadOnlyList<ModelMetadata>> Unavailable(string diagnostic) => Invalidate(RuntimeFailureKind.ProviderUnavailable, diagnostic);
    private RuntimeResult<IReadOnlyList<ModelMetadata>> Malformed() => Invalidate(RuntimeFailureKind.MalformedResponse, "Ollama model list is malformed.");

    private RuntimeResult<IReadOnlyList<ModelMetadata>> Invalidate(RuntimeFailureKind failure, string diagnostic)
    {
        Volatile.Write(ref _probeState, new(false, Array.Empty<ModelMetadata>()));
        return RuntimeResult<IReadOnlyList<ModelMetadata>>.Failed(failure, diagnostic);
    }

    private sealed record ProbeState(bool Available, IReadOnlyList<ModelMetadata> Models);
}
