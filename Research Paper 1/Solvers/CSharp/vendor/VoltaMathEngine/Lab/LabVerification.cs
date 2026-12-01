using VoltaMathEngine.Expressions;
using VoltaMathEngine.Verification;

namespace VoltaMathEngine.Lab;

/// <summary>One line of what a check actually did: a label and either text or an expression to show as MathPrint.</summary>
public sealed record LabCheckLine(string Label, string? Text = null, ExpressionNode? Expression = null);

/// <summary>What one check compared and found, so the person can open it and see the real operands.</summary>
public sealed record LabCheckRecord(string Reference, IReadOnlyList<LabCheckLine> Lines);

public enum LabVerificationState { Verified, PartiallyVerified, Unverified }

public enum LabUnverifiedReason { None, NoIndependentCheck, CheckFailed, Unsupported, PartialCoverage }

/// <summary>
/// The verification state of one result as the verification layer produced it. A verified state requires
/// evidence references, so presentation code cannot invent one.
/// </summary>
public sealed class LabVerification
{
    private LabVerification(LabVerificationState state, LabUnverifiedReason reason, IReadOnlyList<string> evidence, IReadOnlyList<LabCheckRecord>? records = null)
    {
        State = state;
        Reason = reason;
        EvidenceReferences = evidence;
        Records = records ?? [];
    }

    /// <summary>The operands and findings of each check, keyed by the same references as <see cref="EvidenceReferences"/>.</summary>
    public IReadOnlyList<LabCheckRecord> Records { get; }

    public LabCheckRecord? RecordFor(string reference) => Records.FirstOrDefault(record => record.Reference == reference);

    public LabVerificationState State { get; }
    public LabUnverifiedReason Reason { get; }
    public IReadOnlyList<string> EvidenceReferences { get; }

    public static LabVerification Verified(IReadOnlyList<string> evidence, IReadOnlyList<LabCheckRecord>? records = null)
    {
        ArgumentNullException.ThrowIfNull(evidence);
        if (evidence.Count == 0 || evidence.Any(string.IsNullOrWhiteSpace)) throw new ArgumentException("A verified result requires evidence references.", nameof(evidence));
        return new(LabVerificationState.Verified, LabUnverifiedReason.None, evidence.ToArray(), records);
    }

    public static LabVerification Partial(LabUnverifiedReason reason, IReadOnlyList<string> evidence, IReadOnlyList<LabCheckRecord>? records = null)
    {
        ArgumentNullException.ThrowIfNull(evidence);
        if (reason == LabUnverifiedReason.None) throw new ArgumentException("A partial state needs a reason.", nameof(reason));
        return new(LabVerificationState.PartiallyVerified, reason, evidence.ToArray(), records);
    }

    public static LabVerification Unverified(LabUnverifiedReason reason)
    {
        if (reason == LabUnverifiedReason.None) throw new ArgumentException("An unverified state needs a reason.", nameof(reason));
        return new(LabVerificationState.Unverified, reason, []);
    }

    /// <summary>Maps the layer's status without ever promoting it: only Verified with evidence becomes verified.</summary>
    public static LabVerification FromStatus(VerificationStatus status, IReadOnlyList<string> evidence, bool hasPartialEvidence = false)
    {
        ArgumentNullException.ThrowIfNull(evidence);
        return status switch
        {
            VerificationStatus.Verified when evidence.Count > 0 => Verified(evidence),
            VerificationStatus.Verified => Unverified(LabUnverifiedReason.NoIndependentCheck),
            VerificationStatus.Invalid or VerificationStatus.VerificationError => Unverified(LabUnverifiedReason.CheckFailed),
            _ when hasPartialEvidence && evidence.Count > 0 => Partial(LabUnverifiedReason.PartialCoverage, evidence),
            _ => Unverified(LabUnverifiedReason.NoIndependentCheck)
        };
    }
}

/// <summary>What the badge shows. It reads a verification state and never sets one.</summary>
public sealed record LabVerificationBadge(LabVerificationState State, LabMessage Label, LabMessage Meaning, string AutomationName, IReadOnlyList<string>? Checks = null, IReadOnlyList<LabCheckRecord?>? Records = null)
{
    /// <summary>How many checks ran, for example "2 checks ran:"; null when none did.</summary>
    public string? CheckCount => Checks is { Count: > 0 } ? (Checks.Count == 1 ? LabMessages.ChecksRunOne.Text : string.Format(System.Globalization.CultureInfo.InvariantCulture, LabMessages.ChecksRunMany.Text, Checks.Count)) : null;

    public static LabVerificationBadge For(LabVerification verification)
    {
        ArgumentNullException.ThrowIfNull(verification);
        return verification.State switch
        {
            LabVerificationState.Verified => new(verification.State, LabMessages.BadgeVerified, LabMessages.BadgeVerifiedMeaning, "verification-badge:verified", LabEvidence.Describe(verification.EvidenceReferences), LabEvidence.RecordsFor(verification)),
            LabVerificationState.PartiallyVerified => new(verification.State, LabMessages.BadgePartiallyVerified, LabMessages.BadgePartiallyVerifiedMeaning, "verification-badge:partial", LabEvidence.Describe(verification.EvidenceReferences), LabEvidence.RecordsFor(verification)),
            _ => new(verification.State, LabMessages.BadgeUnverified, LabMessages.BadgeUnverifiedMeaning, "verification-badge:unverified")
        };
    }
}

/// <summary>The explanation shown beside a result that is not fully verified, with next steps. Null when verified.</summary>
public sealed record LabUnverifiedBanner(LabMessage Reason, IReadOnlyList<LabMessage> NextSteps, LabMessage Dismiss)
{
    public static LabUnverifiedBanner? For(LabVerification verification)
    {
        ArgumentNullException.ThrowIfNull(verification);
        if (verification.State == LabVerificationState.Verified) return null;
        var reason = verification.Reason switch
        {
            LabUnverifiedReason.CheckFailed => LabMessages.BannerCheckFailed,
            LabUnverifiedReason.Unsupported => LabMessages.BannerUnsupported,
            LabUnverifiedReason.PartialCoverage => LabMessages.BannerPartial,
            _ => LabMessages.BannerNoCheck
        };
        return new(reason, [LabMessages.NextStepViewTrace, LabMessages.NextStepSimplerForm], LabMessages.BannerDismiss);
    }
}

/// <summary>Plain-language descriptions of the checks the lab can report, so the badge says what was actually done.</summary>
public static class LabEvidence
{
    private static readonly Dictionary<string, LabMessage> Known = new(StringComparer.Ordinal)
    {
        ["solution-substitution"] = LabMessages.EvidenceSolutionSubstitution,
        ["antiderivative-differentiation"] = LabMessages.EvidenceAntiderivativeDifferentiation,
        ["antiderivative-sampling"] = LabMessages.EvidenceAntiderivativeSampling,
        ["finite-difference-sampling"] = LabMessages.EvidenceFiniteDifference,
        ["limit-sampling"] = LabMessages.EvidenceLimitSampling,
        ["higher-precision-agreement"] = LabMessages.EvidenceHigherPrecision
    };

    public static IReadOnlyList<string> Describe(IReadOnlyList<string> references) =>
        references.Select(reference => Describe(reference)).Distinct(StringComparer.Ordinal).ToArray();

    /// <summary>The recorded operands for each described check, in the same order as <see cref="Describe(IReadOnlyList{string})"/>.</summary>
    public static IReadOnlyList<LabCheckRecord?> RecordsFor(LabVerification verification) =>
        verification.EvidenceReferences.GroupBy(reference => Describe(reference), StringComparer.Ordinal).Select(group => verification.RecordFor(group.First())).ToArray();

    private static string Describe(string reference)
    {
        if (Known.TryGetValue(reference, out var message)) return message.Text;
        var words = reference.Replace('-', ' ').Replace('_', ' ').Trim();
        return string.Format(System.Globalization.CultureInfo.InvariantCulture, LabMessages.EvidenceEquivalence.Text, words);
    }
}