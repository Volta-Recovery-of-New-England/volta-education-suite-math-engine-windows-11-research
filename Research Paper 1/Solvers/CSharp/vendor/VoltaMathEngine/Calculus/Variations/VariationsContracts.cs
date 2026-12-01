using VoltaMathEngine.Calculus.Amp;

namespace VoltaMathEngine.Calculus.Variations;

/// <summary>
/// Diagnostics returned when a route of the calculus of variations or multivariate analysis needs a capability that is not registered. Each is a
/// structured stop: the route refuses and no local substitute is attempted.
/// </summary>
internal static class VariationsProviders
{
    /// <summary>Solving a partial differential equation, needed to go past the Euler–Lagrange equation of a problem in several independent variables.</summary>
    internal const string PartialDifferentialEquations = "provider-missing:partial-differential-equation-solver";
}

/// <summary>What became of one condition or claim of the calculus of variations.</summary>
internal enum VariationsDisposition
{
    /// <summary>Every hypothesis was decided and the claim holds.</summary>
    Proven,
    /// <summary>A hypothesis was decided false; the failing hypothesis is named.</summary>
    Failed,
    /// <summary>A hypothesis could not be decided by any available route.</summary>
    Unknown,
    /// <summary>A numerical result did not meet its tolerance, or a bound could not be established.</summary>
    Unverified,
    /// <summary>The request exceeded the resource profile.</summary>
    ResourceLimited,
    /// <summary>The route needs a capability that is not registered.</summary>
    ProviderMissing,
    /// <summary>The input violates a precondition of the method.</summary>
    Refused,
}

/// <summary>One decided (or undecided) condition, with how it was decided.</summary>
internal sealed record VariationsCondition(string Name, VariationsDisposition Disposition, AmpStatus Status, string Detail)
{
    internal bool IsProven => Disposition == VariationsDisposition.Proven;

    internal static VariationsCondition Exact(string name, string detail) => new(name, VariationsDisposition.Proven, AmpStatus.Exact, detail);

    internal static VariationsCondition Missing(string name, string provider, string detail) =>
        new(name, VariationsDisposition.ProviderMissing, AmpStatus.Formal, $"{detail} ({provider})");
}

/// <summary>Thrown inside an analysis to stop it with a disposition other than a plain refusal.</summary>
internal sealed class VariationsStop(VariationsDisposition disposition, string detail) : Exception(detail)
{
    internal VariationsDisposition Disposition { get; } = disposition;
}
