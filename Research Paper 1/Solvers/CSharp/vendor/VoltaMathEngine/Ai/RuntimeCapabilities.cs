using System.Runtime.InteropServices;

namespace VoltaMathEngine.Ai;

public sealed record ContextBudget(int Capacity, int Used, int Remaining)
{
    public static ContextBudget Calculate(int capacity, IEnumerable<string> messages)
    {
        if (capacity < 1) throw new ArgumentOutOfRangeException(nameof(capacity));
        var used = messages.Sum(message => message.Length);
        return new(capacity, used, capacity - used);
    }
}
public sealed class ContextWindowPolicy
{
    public RuntimeResult<InferenceRequest> Validate(InferenceRequest request, int? capacity)
    {
        if (capacity is null) return RuntimeResult<InferenceRequest>.Success(request);
        var budget = ContextBudget.Calculate(capacity.Value, request.Messages);
        return budget.Remaining >= 0 ? RuntimeResult<InferenceRequest>.Success(request) : RuntimeResult<InferenceRequest>.Failed(RuntimeFailureKind.InvalidRequest, "The inference request exceeds the configured context window.");
    }
}
public sealed record HardwareProfile(string Architecture, int LogicalProcessors, ulong TotalMemoryBytes, ulong AvailableMemoryBytes, AcceleratorProfile Accelerator, bool FactsComplete, long? AvailableDiskBytes = null);
public sealed record AcceleratorProfile(bool Detected, bool Supported, string? Name, ulong? MemoryBytes, string State = "none-detected");
public static class HardwareCapabilityDetector
{
    public static HardwareProfile Detect()
    {
        var memory = GC.GetGCMemoryInfo();
        var total = memory.TotalAvailableMemoryBytes > 0 ? (ulong)memory.TotalAvailableMemoryBytes : 0UL;
        var available = total;
        if (OperatingSystem.IsWindows()) { var status = new MemoryStatus { Length = (uint)Marshal.SizeOf<MemoryStatus>() }; if (GlobalMemoryStatusEx(ref status)) { total = status.TotalPhysical; available = status.AvailablePhysical; } }
        var accelerator = Environment.GetEnvironmentVariable("CUDA_PATH") is null ? new AcceleratorProfile(false, false, null, null) : new AcceleratorProfile(true, false, "CUDA", null, "detected-unsupported");
        return new(RuntimeInformation.OSArchitecture.ToString(), Environment.ProcessorCount, total, available, accelerator, total > 0 && available > 0);
    }
    [DllImport("kernel32.dll", SetLastError = true)] private static extern bool GlobalMemoryStatusEx(ref MemoryStatus status);
    [StructLayout(LayoutKind.Sequential)] private struct MemoryStatus { public uint Length; public uint MemoryLoad; public ulong TotalPhysical; public ulong AvailablePhysical; public ulong TotalPageFile; public ulong AvailablePageFile; public ulong TotalVirtual; public ulong AvailableVirtual; public ulong AvailableExtendedVirtual; }
}
public sealed record ModelResourceRequirements(long? DiskBytes, long? MinimumMemoryBytes, long? RecommendedMemoryBytes, IReadOnlySet<string> RequiredAccelerators, string Source, string Confidence);
public sealed record CompatibilityResult(bool IsCompatible, bool IsUnknown, IReadOnlyList<string> Reasons);
public static class ModelCompatibilityValidator
{
    public static CompatibilityResult Validate(ModelMetadata model, ProviderDescriptor provider, HardwareProfile hardware, ModelResourceRequirements? requirements = null)
    {
        var reasons = new List<string>();
        if (!model.ProviderId.Equals(provider.Id, StringComparison.OrdinalIgnoreCase)) reasons.Add("Model provider does not match the selected provider.");
        if (!model.Available || !provider.Available) reasons.Add("Model or provider is unavailable.");
        if (requirements?.MinimumMemoryBytes is long minimum && hardware.AvailableMemoryBytes < (ulong)minimum) reasons.Add("Available memory is below the model minimum.");
        if (requirements?.RequiredAccelerators.Any() == true && !hardware.Accelerator.Supported) reasons.Add("A required accelerator is not available.");
        var unknown = model.ContextWindow is null || model.Format is null || requirements is null;
        return new(reasons.Count == 0 && !unknown, reasons.Count == 0 && unknown, reasons);
    }
}
public interface IModelLifecycleProvider
{
    Task LoadAsync(string modelId, CancellationToken cancellationToken);
    Task UnloadAsync(CancellationToken cancellationToken);
}
public sealed class ModelLifecycleController
{
    private readonly IModelLifecycleProvider _provider;
    private string? _loadedModelId;
    public ModelLifecycleController(IModelLifecycleProvider provider) => _provider = provider;
    public ModelLifecycleState State { get; private set; } = ModelLifecycleState.Unloaded;
    public async Task<bool> LoadAsync(string modelId, CancellationToken cancellationToken = default)
    {
        if (State == ModelLifecycleState.Busy) return string.Equals(_loadedModelId, modelId, StringComparison.Ordinal);
        if (State == ModelLifecycleState.Ready && string.Equals(_loadedModelId, modelId, StringComparison.Ordinal)) return true;
        if (State == ModelLifecycleState.Ready)
        {
            State = ModelLifecycleState.Unloading;
            try { await _provider.UnloadAsync(cancellationToken); _loadedModelId = null; }
            catch { State = ModelLifecycleState.Failed; return false; }
        }
        State = ModelLifecycleState.Loading;
        try { await _provider.LoadAsync(modelId, cancellationToken); _loadedModelId = modelId; State = ModelLifecycleState.Ready; return true; }
        catch { _loadedModelId = null; State = ModelLifecycleState.Failed; return false; }
    }
    public async Task UnloadAsync(CancellationToken cancellationToken = default)
    {
        if (State == ModelLifecycleState.Unloaded) return;
        State = ModelLifecycleState.Unloading;
        try { await _provider.UnloadAsync(cancellationToken); _loadedModelId = null; State = ModelLifecycleState.Unloaded; }
        catch { State = ModelLifecycleState.Failed; }
    }
}
public static class StreamAggregator
{
    public static async Task<RuntimeResult<InferenceResponse>> AggregateAsync(IAsyncEnumerable<InferenceChunk> chunks, string modelId, string? correlationId, CancellationToken cancellationToken = default)
    {
        var text = new System.Text.StringBuilder();
        try { var completed = false; await foreach (var chunk in chunks.WithCancellation(cancellationToken)) { if (chunk.Error is not null) return RuntimeResult<InferenceResponse>.Failed(RuntimeFailureKind.ProviderFailure, chunk.Error); text.Append(chunk.Text); if (chunk.IsFinal) { completed = true; break; } } return completed ? RuntimeResult<InferenceResponse>.Success(new(text.ToString(), modelId, correlationId)) : RuntimeResult<InferenceResponse>.Failed(RuntimeFailureKind.MalformedResponse, "The inference stream ended before a final response chunk."); }
        catch (OperationCanceledException) { return RuntimeResult<InferenceResponse>.Failed(RuntimeFailureKind.Canceled, "Generation was canceled."); }
        catch (Exception error) { return RuntimeResult<InferenceResponse>.Failed(RuntimeFailureKind.ProviderFailure, error.Message); }
    }
}
