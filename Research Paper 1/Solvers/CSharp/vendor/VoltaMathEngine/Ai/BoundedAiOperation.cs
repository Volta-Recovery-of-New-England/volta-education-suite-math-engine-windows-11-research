namespace VoltaMathEngine.Ai;

public enum BoundedOperationState { Completed, TimedOut, Canceled, Failed }
public sealed record BoundedOperationResult<T>(BoundedOperationState State, T? Value, string? Diagnostic);
public static class BoundedAiOperation
{
    public static async Task<BoundedOperationResult<T>> RunAsync<T>(TimeSpan timeout, Func<CancellationToken, Task<T>> operation, CancellationToken cancellationToken = default)
    {
        if (timeout <= TimeSpan.Zero || operation is null) throw new ArgumentException("A finite operation timeout is required.");
        using var timeoutSource = new CancellationTokenSource(timeout);
        using var linked = CancellationTokenSource.CreateLinkedTokenSource(cancellationToken, timeoutSource.Token);
        try
        {
            var operationTask = operation(linked.Token);
            var cancellationTask = Task.Delay(Timeout.InfiniteTimeSpan, linked.Token);
            await Task.WhenAny(operationTask, cancellationTask).ConfigureAwait(false);
            if (!operationTask.IsCompleted)
            {
                ObserveFault(operationTask);
                return timeoutSource.IsCancellationRequested && !cancellationToken.IsCancellationRequested
                    ? new(BoundedOperationState.TimedOut, default, "operation-timeout")
                    : new(BoundedOperationState.Canceled, default, "operation-canceled");
            }

            var value = await operationTask.ConfigureAwait(false);
            return new(BoundedOperationState.Completed, value, null);
        }
        catch (OperationCanceledException) when (timeoutSource.IsCancellationRequested && !cancellationToken.IsCancellationRequested) { return new(BoundedOperationState.TimedOut, default, "operation-timeout"); }
        catch (OperationCanceledException) { return new(BoundedOperationState.Canceled, default, "operation-canceled"); }
        catch (Exception error) { return new(BoundedOperationState.Failed, default, error.GetType().Name); }
    }

    private static void ObserveFault<T>(Task<T> operationTask)
    {
        _ = operationTask.ContinueWith(
            static task => _ = task.Exception,
            CancellationToken.None,
            TaskContinuationOptions.OnlyOnFaulted | TaskContinuationOptions.ExecuteSynchronously,
            TaskScheduler.Default);
    }
}
