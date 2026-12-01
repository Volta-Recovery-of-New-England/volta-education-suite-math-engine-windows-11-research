using VoltaMathEngine.Ai;

namespace VoltaMathEngine.Lab;

/// <summary>One bounded question to the connected local model. Any failure, timeout or missing model gives null, and callers fall back.</summary>
public static class LabModelCall
{
    public static async Task<string?> AskAsync(LocalRuntime runtime, LabAiConnection connection, string instruction, string request, int maxTokens, TimeSpan timeout, CancellationToken cancellationToken = default)
    {
        ArgumentNullException.ThrowIfNull(runtime);
        ArgumentNullException.ThrowIfNull(connection);
        if (!connection.IsReady || connection.ProviderId is null || connection.ModelId is null) return null;
        var message = new InferenceRequest(connection.ModelId, [instruction, request], 0, maxTokens, Guid.NewGuid().ToString("N"));
        var run = await BoundedAiOperation.RunAsync(timeout, token => runtime.InferAsync(connection.ProviderId, message, token), cancellationToken).ConfigureAwait(false);
        return run.State == BoundedOperationState.Completed && run.Value is { IsSuccess: true, Value: { } response } && !string.IsNullOrWhiteSpace(response.Text) ? response.Text.Trim() : null;
    }
}
