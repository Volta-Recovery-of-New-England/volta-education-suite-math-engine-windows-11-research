namespace VoltaMathEngine.Ai;

public sealed record MockModelScenario(
    string ModelId,
    IReadOnlyList<InferenceChunk> Chunks,
    IReadOnlyList<MockToolCall> ToolCalls,
    RuntimeFailureKind? Failure = null,
    string? FailureDiagnostic = null,
    TimeSpan? Delay = null,
    bool MalformedResponse = false)
{
    public MockModelScenario Validate()
    {
        if (string.IsNullOrWhiteSpace(ModelId) || Chunks is null || Chunks.Count == 0)
            throw new ArgumentException("A mock model scenario requires a model and at least one chunk.");
        if (Failure is null && Chunks.All(chunk => !chunk.IsFinal))
            throw new ArgumentException("A successful mock model scenario must contain a final chunk.");
        if (Delay is { } delay && delay < TimeSpan.Zero)
            throw new ArgumentOutOfRangeException(nameof(Delay));
        return this;
    }
}

public sealed record MockToolCall(string Name, IReadOnlyDictionary<string, string> Arguments)
{
    public MockToolCall Validate() => string.IsNullOrWhiteSpace(Name) || Arguments is null
        ? throw new ArgumentException("A mock tool call requires a name and arguments.")
        : this;
}

public sealed record MockModelRequest(InferenceRequest Request, DateTimeOffset ReceivedAt);

public sealed class MockModelProvider : IModelProvider, IModelLifecycleProvider
{
    private readonly Dictionary<string, ModelMetadata> _models = new(StringComparer.OrdinalIgnoreCase);
    private readonly Dictionary<string, MockModelScenario> _scenarios = new(StringComparer.OrdinalIgnoreCase);
    private readonly List<MockModelRequest> _requests = [];
    private readonly object _gate = new();

    public MockModelProvider(
        string providerId = "mock",
        string displayName = "Mock model provider",
        IEnumerable<ModelMetadata>? models = null)
    {
        if (string.IsNullOrWhiteSpace(providerId)) throw new ArgumentException("Provider ID is required.", nameof(providerId));
        Descriptor = new(providerId, displayName, new HashSet<string>(StringComparer.OrdinalIgnoreCase) { "streaming", "tool-use", "structured-output" }, true);
        foreach (var model in models ?? []) RegisterModel(model);
    }

    public ProviderDescriptor Descriptor { get; }
    public bool IsLoaded { get; private set; }
    public IReadOnlyList<MockToolCall> LastToolCalls { get; private set; } = [];
    public IReadOnlyList<MockModelRequest> ReceivedRequests
    {
        get { lock (_gate) return _requests.ToArray(); }
    }

    public void RegisterModel(ModelMetadata model)
    {
        if (model is null || !model.ProviderId.Equals(Descriptor.Id, StringComparison.OrdinalIgnoreCase))
            throw new ArgumentException("The model must belong to this provider.", nameof(model));
        if (!_models.TryAdd(model.Id, model)) throw new InvalidOperationException($"Model '{model.Id}' is already registered.");
    }

    public void Script(string modelId, MockModelScenario scenario)
    {
        if (!modelId.Equals(scenario.Validate().ModelId, StringComparison.OrdinalIgnoreCase))
            throw new ArgumentException("The scenario model does not match the scripted model.", nameof(scenario));
        if (!_models.ContainsKey(modelId)) throw new KeyNotFoundException($"Model '{modelId}' is not registered.");
        foreach (var call in scenario.ToolCalls) call.Validate();
        _scenarios[modelId] = scenario;
        LastToolCalls = scenario.ToolCalls.ToArray();
    }

    public IReadOnlyList<ModelMetadata> DiscoverModels() => _models.Values.OrderBy(model => model.Id, StringComparer.OrdinalIgnoreCase).ToArray();

    public async Task<RuntimeResult<InferenceResponse>> InferAsync(InferenceRequest request, CancellationToken cancellationToken)
    {
        request.Validate();
        Capture(request);
        if (!IsLoaded) return RuntimeResult<InferenceResponse>.Failed(RuntimeFailureKind.ProviderUnavailable, "The mock provider is not loaded.");
        if (!_models.ContainsKey(request.ModelId)) return RuntimeResult<InferenceResponse>.Failed(RuntimeFailureKind.ProviderUnavailable, "The requested mock model is unavailable.");
        if (!_scenarios.TryGetValue(request.ModelId, out var scenario)) return RuntimeResult<InferenceResponse>.Failed(RuntimeFailureKind.MalformedResponse, "No mock response is scripted for the requested model.");
        await ApplyDelayAsync(scenario, cancellationToken);
        if (scenario.Failure is { } failure) return RuntimeResult<InferenceResponse>.Failed(failure, scenario.FailureDiagnostic ?? "Scripted mock failure.");
        if (scenario.MalformedResponse) return RuntimeResult<InferenceResponse>.Failed(RuntimeFailureKind.MalformedResponse, "Scripted mock response is malformed.");
        var aggregated = await StreamAggregator.AggregateAsync(Enumerate(scenario, cancellationToken), request.ModelId, request.CorrelationId, cancellationToken);
        return aggregated;
    }

    public async IAsyncEnumerable<InferenceChunk> StreamAsync(InferenceRequest request, [System.Runtime.CompilerServices.EnumeratorCancellation] CancellationToken cancellationToken)
    {
        request.Validate();
        Capture(request);
        if (!IsLoaded)
        {
            yield return new("", true, "The mock provider is not loaded.");
            yield break;
        }
        if (!_models.ContainsKey(request.ModelId))
        {
            yield return new("", true, "The requested mock model is unavailable.");
            yield break;
        }
        if (!_scenarios.TryGetValue(request.ModelId, out var scenario))
        {
            yield return new("", true, "No mock response is scripted for the requested model.");
            yield break;
        }
        await ApplyDelayAsync(scenario, cancellationToken);
        if (scenario.Failure is { } failure)
        {
            yield return new("", true, scenario.FailureDiagnostic ?? failure.ToString());
            yield break;
        }
        if (scenario.MalformedResponse)
        {
            yield return new("{malformed", true);
            yield break;
        }
        foreach (var chunk in scenario.Chunks)
        {
            cancellationToken.ThrowIfCancellationRequested();
            yield return chunk;
        }
    }

    public async Task LoadAsync(string modelId, CancellationToken cancellationToken)
    {
        cancellationToken.ThrowIfCancellationRequested();
        if (!_models.ContainsKey(modelId)) throw new KeyNotFoundException($"Model '{modelId}' is not registered.");
        await Task.CompletedTask;
        IsLoaded = true;
    }

    public Task UnloadAsync(CancellationToken cancellationToken)
    {
        cancellationToken.ThrowIfCancellationRequested();
        IsLoaded = false;
        return Task.CompletedTask;
    }

    private void Capture(InferenceRequest request)
    {
        lock (_gate) _requests.Add(new(request, DateTimeOffset.UtcNow));
    }

    private static async Task ApplyDelayAsync(MockModelScenario scenario, CancellationToken cancellationToken)
    {
        if (scenario.Delay is { } delay && delay > TimeSpan.Zero) await Task.Delay(delay, cancellationToken);
    }

    private static async IAsyncEnumerable<InferenceChunk> Enumerate(MockModelScenario scenario, [System.Runtime.CompilerServices.EnumeratorCancellation] CancellationToken cancellationToken)
    {
        foreach (var chunk in scenario.Chunks)
        {
            cancellationToken.ThrowIfCancellationRequested();
            yield return chunk;
            await Task.Yield();
        }
    }
}
