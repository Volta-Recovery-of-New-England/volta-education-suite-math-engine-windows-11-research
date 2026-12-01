namespace VoltaMathEngine.Reliability;

public sealed record FailureBoundaryResult(bool IsHandled, bool ShouldTerminate, string CorrelationId, string SafeDiagnostic);

public sealed class GlobalFailureBoundary
{
    private int _handling;
    private readonly Action<FailureBoundaryResult>? _sink;

    public GlobalFailureBoundary(Action<FailureBoundaryResult>? sink = null) => _sink = sink;

    public FailureBoundaryResult Handle(Exception error, string boundary)
    {
        ArgumentNullException.ThrowIfNull(error);
        var correlationId = $"failure-{Guid.NewGuid():N}";
        if (Interlocked.Exchange(ref _handling, 1) != 0)
            return new(false, true, correlationId, "recursive-unhandled-failure");
        try
        {
            var result = new FailureBoundaryResult(true, true, correlationId, $"unhandled-failure boundary={Sanitize(boundary)}");
            _sink?.Invoke(result);
            return result;
        }
        catch
        {
            return new(false, true, correlationId, "unhandled-failure-boundary-failed");
        }
        finally { Volatile.Write(ref _handling, 0); }
    }

    private static string Sanitize(string boundary) => string.IsNullOrWhiteSpace(boundary) ? "unknown" : new string(boundary.Where(char.IsLetterOrDigit).Take(32).ToArray());
}
