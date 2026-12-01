using VoltaMathEngine.Calculus.Amp;

namespace VoltaMathEngine.DifferentialEquations.Dynamics;

/// <summary>
/// Diagnostics returned when a dynamical-systems route needs a capability that is not registered. Each is a structured stop: the route refuses and
/// no local substitute is attempted.
/// </summary>
internal static class DynamicsProviders
{
    /// <summary>A sign claim on a sign-restricted region needs a certificate with Putinar or S-procedure multipliers, which is not implemented.</summary>
    internal const string RegionCertificate = "provider-missing:region-sum-of-squares-multipliers";
}

/// <summary>
/// What became of one condition or criterion. It sits beside <see cref="AmpStatus"/> rather than extending it, so the strength ordering that
/// <see cref="AmpStatusRules.Weakest"/> relies on is untouched.
/// </summary>
internal enum DynamicsDisposition
{
    /// <summary>Every hypothesis was decided and the claim holds.</summary>
    Proven,
    /// <summary>A hypothesis was decided false; the failing hypothesis is named.</summary>
    Failed,
    /// <summary>A hypothesis could not be decided by any available route.</summary>
    Unknown,
    /// <summary>A numerical result did not meet its tolerance or budget.</summary>
    Unverified,
    /// <summary>The request exceeded the resource profile.</summary>
    ResourceLimited,
    /// <summary>The route needs a capability that is not registered.</summary>
    ProviderMissing,
    /// <summary>The input violates a precondition of the method.</summary>
    Refused,
    /// <summary>Independently proven criteria disagree on the same domain.</summary>
    Contradiction,
}

/// <summary>
/// One decided (or undecided) condition, with the route that decided it. <see cref="HoldsNumerically"/> marks a condition that holds in floating point
/// only: its disposition is then Unverified and its status Numerical, because agreement in double precision is numerical evidence, not a proof, so its
/// line reads "not verified". A condition refuted in floating point stays Failed, and one whose sign is not resolved stays Unknown.
/// </summary>
internal sealed record DynamicsCondition(string Name, DynamicsDisposition Disposition, AmpStatus Status, string Route, string Detail, bool HoldsNumerically = false)
{
    internal bool IsProven => Disposition == DynamicsDisposition.Proven;

    /// <summary>A condition that holds in floating point only, reported as not verified with the numerical evidence in its detail.</summary>
    internal static DynamicsCondition Numerically(string name, string route, string detail) =>
        new(name, DynamicsDisposition.Unverified, AmpStatus.Numerical, route, detail + "; agreement in double precision is numerical evidence, not a proof", true);

    internal static DynamicsCondition Missing(string name, string provider, string detail) =>
        new(name, DynamicsDisposition.ProviderMissing, AmpStatus.Formal, provider, detail);
}
