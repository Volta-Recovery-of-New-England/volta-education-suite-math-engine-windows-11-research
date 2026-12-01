namespace VoltaMathEngine.Application;

public enum IntegrityResponseAction { Continue, ContinueWithWarning, DenyAffectedCapability, EndRestrictedSession, SafeExit }
public sealed record IntegrityFailureResponse(IReadOnlyList<IntegrityResponseAction> Actions, bool PreserveLocalData, bool AllowSafeExit, string Reason);

public static class IntegrityFailureResponses
{
    public static IntegrityFailureResponse Resolve(RestrictionDetectionResult detection, bool notificationAvailable)
    {
        ArgumentNullException.ThrowIfNull(detection);
        return detection.State switch
        {
            RestrictionDetectionState.Normal => new([IntegrityResponseAction.Continue], true, true, "restricted state is coherent"),
            RestrictionDetectionState.Suspicious => new([IntegrityResponseAction.ContinueWithWarning], true, true, "restricted state requires review"),
            RestrictionDetectionState.Violated => new([IntegrityResponseAction.DenyAffectedCapability, IntegrityResponseAction.EndRestrictedSession], true, true, notificationAvailable ? "restricted state invariant was violated" : "restricted state invariant was violated; notification unavailable"),
            _ => new([IntegrityResponseAction.DenyAffectedCapability, IntegrityResponseAction.EndRestrictedSession, IntegrityResponseAction.SafeExit], true, true, "restricted state could not be determined")
        };
    }
}
