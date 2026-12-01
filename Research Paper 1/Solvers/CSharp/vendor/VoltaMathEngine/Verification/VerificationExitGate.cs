namespace VoltaMathEngine.Verification;

public sealed record VerificationExitGateResult(bool Passed, IReadOnlyList<string> MissingClasses, IReadOnlyList<string> FailingCapabilities);

/// <summary>Judges a manifest against the evidence classes it must cover; failing or absent evidence fails the gate.</summary>
public static class VerificationExitGate
{
    public static VerificationExitGateResult Evaluate(VerificationRunManifest manifest, IReadOnlyDictionary<string, string> requiredClassCapabilities)
    {
        manifest.Validate();
        var missing = requiredClassCapabilities.Where(pair => manifest.Evidence.All(item => item.Capability != pair.Value))
            .Select(pair => pair.Key).OrderBy(name => name, StringComparer.Ordinal).ToList();
        var failing = manifest.Evidence.Where(item => item.FailureCount > 0 || item.CasesPassed < item.CasesRun)
            .Select(item => item.Capability).ToList();
        return new(missing.Count == 0 && failing.Count == 0, missing, failing);
    }
}
