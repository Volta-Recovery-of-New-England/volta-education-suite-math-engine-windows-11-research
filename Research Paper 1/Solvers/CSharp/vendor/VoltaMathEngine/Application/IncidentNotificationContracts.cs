namespace VoltaMathEngine.Application;

public sealed record IncidentNotificationRequest(string IncidentId, string SessionId, string PolicyId, RestrictionDetectionState State, RestrictionDetectionSeverity Severity, string CorrelationId, IReadOnlyList<string> Evidence)
{
    public IncidentNotificationRequest Validate()
    {
        if (string.IsNullOrWhiteSpace(IncidentId) || string.IsNullOrWhiteSpace(SessionId) || string.IsNullOrWhiteSpace(PolicyId) || string.IsNullOrWhiteSpace(CorrelationId) || Evidence.Count > 8 || Evidence.Any(string.IsNullOrWhiteSpace) || Evidence.Any(value => value.Length > 128)) throw new ArgumentException("Incident notification payload is invalid.");
        return this;
    }
}
public enum IncidentNotificationState { Sent, Queued, Unavailable, RetryableFailure, PermanentFailure }
public sealed record IncidentNotificationResult(IncidentNotificationState State, string? Diagnostic, bool RetryRecommended);
public interface IIncidentNotifier
{
    bool IsAvailable { get; }
    IncidentNotificationResult Notify(IncidentNotificationRequest request);
}

public sealed class MockIncidentNotifier(bool available = true, IncidentNotificationState state = IncidentNotificationState.Sent) : IIncidentNotifier
{
    public bool IsAvailable { get; } = available;
    public IncidentNotificationRequest? LastRequest { get; private set; }
    public IncidentNotificationResult Notify(IncidentNotificationRequest request)
    {
        request.Validate();
        LastRequest = request;
        if (!IsAvailable) return new(IncidentNotificationState.Unavailable, "incident notifier is unavailable", true);
        return state switch
        {
            IncidentNotificationState.RetryableFailure => new(state, "incident notification failed temporarily", true),
            IncidentNotificationState.PermanentFailure => new(state, "incident notification failed permanently", false),
            IncidentNotificationState.Queued => new(state, "incident notification queued", true),
            _ => new(IncidentNotificationState.Sent, null, false)
        };
    }
}
