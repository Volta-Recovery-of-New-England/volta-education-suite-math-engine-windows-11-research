namespace VoltaMathEngine.NumberTheory.Research.Core;

/// <summary>
/// Result statuses used by the V2028 Group 1 R-subgroup specifications (section 6 of each feature page).
/// Statuses are transcribed from the finalized specs and are never promoted by the solvers.
/// </summary>
public enum ResearchStatus
{
    /// <summary>Exact value computed by the solver's own exact arithmetic ("proven" in the specs).</summary>
    Proven,

    /// <summary>Exhaustive search complete up to the stated bound.</summary>
    BoundedSearchComplete,

    /// <summary>
    /// A value that would be exact or search-complete but rests on at least one unreviewed premise (a lemma or bound
    /// labeled "derived, reviewer-check required", an uncertified factorization, ...), listed in Conditions.
    /// </summary>
    Partial,

    /// <summary>Numerical or statistical evidence only; no theorem is claimed.</summary>
    Heuristic,

    /// <summary>Statement taken from the literature and not reproduced by the solver.</summary>
    CitedOnly,

    /// <summary>Pattern fitted from data and not proved.</summary>
    ConjecturalPattern,

    /// <summary>Detection-only outcome (a positive detection is exact; a negative one proves nothing).</summary>
    DetectionOnly,

    /// <summary>The computation exceeded the declared budget; no value is returned.</summary>
    ResourceLimited,
}

/// <summary>
/// A solver output with its spec status. <see cref="Conditions"/> lists every unreviewed premise the value rests on,
/// for example a lemma labeled "derived, reviewer-check required"; such labels are carried forward, never dropped.
/// Statuses are never promoted: <see cref="Status"/> is computed, so a result with any condition reports
/// <see cref="ResearchStatus.Partial"/> in place of Proven or BoundedSearchComplete, however it was built
/// (constructor, factory or <c>with</c>).
/// </summary>
public sealed record ResearchResult<T>(T? Value, ResearchStatus RequestedStatus, string Provenance, IReadOnlyList<string> Conditions)
{
    public ResearchStatus Status =>
        Conditions.Count > 0 && RequestedStatus is ResearchStatus.Proven or ResearchStatus.BoundedSearchComplete
            ? ResearchStatus.Partial
            : RequestedStatus;

    public static ResearchResult<T> Exact(T value, string provenance) =>
        new(value, ResearchStatus.Proven, provenance, Array.Empty<string>());

    public static ResearchResult<T> Limited(string provenance) =>
        new(default, ResearchStatus.ResourceLimited, provenance, Array.Empty<string>());

    public bool HasValue => Status != ResearchStatus.ResourceLimited;
}

/// <summary>Spec labels that solvers attach as conditions.</summary>
public static class SpecLabels
{
    public const string DerivedReviewerCheck = "derived, reviewer-check required";
}
