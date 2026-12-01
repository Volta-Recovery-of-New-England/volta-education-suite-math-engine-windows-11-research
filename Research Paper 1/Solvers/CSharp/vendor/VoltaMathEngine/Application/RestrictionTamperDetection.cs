namespace VoltaMathEngine.Application;

public enum RestrictionDetectionState { Normal, Suspicious, Violated, Indeterminate }
public enum RestrictionDetectionSeverity { None, Advisory, Warning, Critical }
public sealed record RestrictionDetectionResult(RestrictionDetectionState State, RestrictionDetectionSeverity Severity, IReadOnlyList<string> Evidence);
public interface IRestrictionIntegrityDetector
{
    RestrictionDetectionResult Inspect(RestrictedSession? session);
}

public sealed class RestrictedStateIntegrityDetector : IRestrictionIntegrityDetector
{
    public RestrictionDetectionResult Inspect(RestrictedSession? session)
    {
        if (session is null) return new(RestrictionDetectionState.Indeterminate, RestrictionDetectionSeverity.Warning, ["session state is unavailable"]);
        var integrity = RestrictedSessionIntegrity.Check(session);
        if (integrity.IsIntact) return new(RestrictionDetectionState.Normal, RestrictionDetectionSeverity.None, []);
        var critical = integrity.Issues.Any(issue => issue.Contains("policy", StringComparison.OrdinalIgnoreCase) || issue.Contains("identity", StringComparison.OrdinalIgnoreCase) || issue.Contains("context", StringComparison.OrdinalIgnoreCase));
        return new(critical ? RestrictionDetectionState.Violated : RestrictionDetectionState.Suspicious, critical ? RestrictionDetectionSeverity.Critical : RestrictionDetectionSeverity.Warning, integrity.Issues);
    }
}
