namespace VoltaMathEngine.Ai;

public enum ToolErrorCategory { Validation, Denied, Unsupported, Computation, Timeout, Cancellation, Internal }
public sealed record ToolExecutionError(ToolErrorCategory Category, string SafeDetail, string CorrelationId)
{
    public ToolExecutionError Validate()
    {
        if (string.IsNullOrWhiteSpace(CorrelationId) || string.IsNullOrWhiteSpace(SafeDetail) || SafeDetail.Length > 256) throw new ArgumentException("Tool error is invalid.");
        return this;
    }
}
public static class ToolErrorMapper
{
    public static ToolExecutionError Map(ToolInvocationResult result, string correlationId)
    {
        if (result.IsSuccess) throw new ArgumentException("Successful results do not map to errors.");
        var diagnostic = result.Diagnostic ?? "internal-error";
        var category = diagnostic switch
        {
            var value when value.StartsWith("missing-argument", StringComparison.Ordinal) || value.StartsWith("unknown-argument", StringComparison.Ordinal) || value.StartsWith("invalid-", StringComparison.Ordinal) || value.StartsWith("argument-too-large", StringComparison.Ordinal) || value.StartsWith("number-out-of-range", StringComparison.Ordinal) => ToolErrorCategory.Validation,
            var value when value.Contains("permission", StringComparison.Ordinal) || value.Contains("capability", StringComparison.Ordinal) => ToolErrorCategory.Denied,
            var value when value.Contains("unsupported", StringComparison.Ordinal) => ToolErrorCategory.Unsupported,
            var value when value.Contains("timeout", StringComparison.Ordinal) => ToolErrorCategory.Timeout,
            var value when value.Contains("cancel", StringComparison.Ordinal) => ToolErrorCategory.Cancellation,
            _ => ToolErrorCategory.Internal
        };
        var safe = category == ToolErrorCategory.Internal ? "The tool could not complete." : diagnostic.Split(':')[0];
        return new ToolExecutionError(category, safe, correlationId).Validate();
    }
}
