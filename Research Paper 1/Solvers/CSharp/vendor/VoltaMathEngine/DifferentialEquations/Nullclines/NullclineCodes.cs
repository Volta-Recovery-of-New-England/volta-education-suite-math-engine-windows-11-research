using VoltaMathEngine.NumericalMethods.Approximation;

namespace VoltaMathEngine.DifferentialEquations.Nullclines;

/// <summary>
/// The codes the nullcline and isocline calls answer or refuse with. A status leads the notes of an answer ("status: exact"); a refusal is written
/// as the code, a colon and a sentence.
/// </summary>
public static class NullclineCodes
{
    // ---- refusals

    /// <summary>A malformed request: a variable that is not a name, a window whose ends are not rational or are out of order, a bad level list.</summary>
    public const string InvalidArgument = "invalid:argument";

    /// <summary>The right-hand side depends on the time variable t, so the nullclines move with time.</summary>
    public const string NonAutonomous = "unsupported:non-autonomous";

    /// <summary>The system does not have exactly two state variables and two components.</summary>
    public const string DimensionNotTwo = "unsupported:dimension-not-two";

    /// <summary>A component cannot be solved for either variable as a graph.</summary>
    public const string NotExplicit = "unsupported:not-explicit";

    /// <summary>The two nullclines share a curve, so the equilibria form a curve rather than isolated points.</summary>
    public const string SharedComponent = "unsupported:shared-component";

    /// <summary>An equilibrium whose Jacobian has an eigenvalue with zero real part; linearization does not decide its type.</summary>
    public const string NonHyperbolic = "unsupported:non-hyperbolic";

    /// <summary>The input is outside what this implementation decides, such as a non-polynomial system where an exact route is required.</summary>
    public const string Unsupported = "unsupported:form";

    /// <summary>A symbolic parameter appears where the call needs numbers; the parameter comparison call takes it instead.</summary>
    public const string Parameters = "unsupported:parameters";

    /// <summary>A size, depth or time limit of this implementation or of a provider stopped the computation.</summary>
    public const string ResourceLimited = "resource-limited";
}

/// <summary>How much a nullcline or isocline result can be trusted, from strongest to weakest; a result carries the weakest label of its parts.</summary>
public enum NullclineStatus
{
    /// <summary>Every set, point and sign was decided in exact arithmetic.</summary>
    Exact,
    /// <summary>Proven with exact rational interval arithmetic or exact isolating boxes.</summary>
    Certified,
    /// <summary>Holds under a condition stated in the notes that was not confirmed.</summary>
    Conditional,
    /// <summary>Computed in floating point with checked residuals; no error bound and no completeness claim.</summary>
    Numerical,
    /// <summary>The traced polylines are numerical, and how the pieces join (near a degenerate singular point, or with incomplete seeding) is not known.</summary>
    TopologyUndetermined,
    /// <summary>A size, depth or time limit stopped the computation before it finished.</summary>
    ResourceLimited,
    /// <summary>A check failed; the value is returned but must not be relied on.</summary>
    Unverified,
}

/// <summary>The weakest-label-wins rule and the wording of each label.</summary>
public static class NullclineStatuses
{
    public static NullclineStatus Weakest(params NullclineStatus[] parts) => parts.Length == 0 ? NullclineStatus.Exact : parts.Max();

    public static NullclineStatus Weakest(IEnumerable<NullclineStatus> parts) => Weakest(parts.ToArray());

    public static string Word(NullclineStatus status) => status switch
    {
        NullclineStatus.Exact => "exact",
        NullclineStatus.Certified => "certified",
        NullclineStatus.Conditional => "conditional",
        NullclineStatus.Numerical => "numerical",
        NullclineStatus.TopologyUndetermined => "topology-undetermined",
        NullclineStatus.ResourceLimited => "resource-limited",
        _ => "unverified",
    };

    /// <summary>The shared approximation label the calculator report carries; topology-undetermined has no counterpart and maps to unverified.</summary>
    internal static ApproximationStatus Strength(NullclineStatus status) => status switch
    {
        NullclineStatus.Exact => ApproximationStatus.Exact,
        NullclineStatus.Certified => ApproximationStatus.Certified,
        NullclineStatus.Conditional => ApproximationStatus.Conditional,
        NullclineStatus.Numerical => ApproximationStatus.Numerical,
        NullclineStatus.ResourceLimited => ApproximationStatus.ResourceLimited,
        _ => ApproximationStatus.Unverified,
    };
}

/// <summary>A refusal with a nullcline code, caught by the call guard and turned into a failed result.</summary>
internal sealed class NullclineRefusal(string code, string message) : Exception(message)
{
    internal string Code { get; } = code;
}
