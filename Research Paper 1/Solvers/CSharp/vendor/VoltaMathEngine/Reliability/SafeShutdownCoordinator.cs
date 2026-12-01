namespace VoltaMathEngine.Reliability;

public enum ShutdownState { NotStarted, Cleaning, Completed, TimedOut, Failed }
public sealed record ShutdownResult(ShutdownState State, bool PreservedRecoveryReference, string? Diagnostic);

public sealed class SafeShutdownCoordinator
{
    private readonly object _gate = new();
    private Task<ShutdownResult>? _shutdownTask;

    public Task<ShutdownResult> ShutdownAsync(string? recoveryReference, TimeSpan limit, Func<CancellationToken, Task>? cleanup = null, CancellationToken cancellationToken = default)
    {
        if (limit <= TimeSpan.Zero) throw new ArgumentOutOfRangeException(nameof(limit));
        TaskCompletionSource<ShutdownResult> completion;
        lock (_gate)
        {
            if (_shutdownTask is not null) return _shutdownTask;
            completion = new(TaskCreationOptions.RunContinuationsAsynchronously);
            _shutdownTask = completion.Task;
        }

        _ = PublishShutdownResultAsync(recoveryReference, limit, cleanup, completion, cancellationToken);
        return completion.Task;
    }

    private static async Task PublishShutdownResultAsync(
        string? recoveryReference,
        TimeSpan limit,
        Func<CancellationToken, Task>? cleanup,
        TaskCompletionSource<ShutdownResult> completion,
        CancellationToken cancellationToken)
    {
        try
        {
            completion.TrySetResult(await RunShutdownAsync(recoveryReference, limit, cleanup, cancellationToken).ConfigureAwait(false));
        }
        catch (Exception error)
        {
            completion.TrySetException(error);
        }
    }

    private static async Task<ShutdownResult> RunShutdownAsync(
        string? recoveryReference,
        TimeSpan limit,
        Func<CancellationToken, Task>? cleanup,
        CancellationToken cancellationToken)
    {
        using var timeout = new CancellationTokenSource(limit);
        using var linked = CancellationTokenSource.CreateLinkedTokenSource(timeout.Token, cancellationToken);
        try
        {
            if (cleanup is not null)
            {
                var cleanupTask = cleanup(linked.Token);
                try
                {
                    await cleanupTask.WaitAsync(timeout.Token);
                }
                catch
                {
                    // A timed-out cleanup may still be unwinding after its cancellation
                    // signal. Observe any eventual fault so shutdown cannot create an
                    // unobserved exception while the caller receives the bounded result.
                    _ = cleanupTask.ContinueWith(
                        task => _ = task.Exception,
                        CancellationToken.None,
                        TaskContinuationOptions.OnlyOnFaulted | TaskContinuationOptions.ExecuteSynchronously,
                        TaskScheduler.Default);
                    throw;
                }
            }
            return new(ShutdownState.Completed, recoveryReference is not null, null);
        }
        catch (OperationCanceledException) when (timeout.IsCancellationRequested && !cancellationToken.IsCancellationRequested)
        {
            return new(ShutdownState.TimedOut, recoveryReference is not null, "shutdown-cleanup-timeout");
        }
        catch (OperationCanceledException) { return new(ShutdownState.Failed, recoveryReference is not null, "shutdown-canceled"); }
        catch { return new(ShutdownState.Failed, recoveryReference is not null, "shutdown-cleanup-failed"); }
    }
}
