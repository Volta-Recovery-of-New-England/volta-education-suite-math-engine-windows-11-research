using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Calculus.Variations;

namespace VoltaMathEngine.NumericalMethods.Approximation;

/// <summary>
/// How much a quadrature, approximation or generalized eigenvalue result can be trusted, from strongest to weakest. A result built from several parts
/// carries the weakest label of any part (<see cref="ApproximationStatuses.Weakest"/>).
/// </summary>
public enum ApproximationStatus
{
    /// <summary>Every step was done in exact rational arithmetic.</summary>
    Exact,
    /// <summary>An interval enclosure checked in exact arithmetic bounds the error. Nothing in this area produces it yet.</summary>
    Certified,
    /// <summary>Computed in floating point with a checked residual or a known exactness property; no error bound is claimed.</summary>
    Numerical,
    /// <summary>An error figure is given, but it is an estimate (a difference of two rules, a sample maximum), not a bound.</summary>
    Estimate,
    /// <summary>The error figure is a statistical confidence statement, not a bound.</summary>
    Probabilistic,
    /// <summary>The result holds only under a stated condition that was not confirmed, such as an asymptotic formula used below its range.</summary>
    Conditional,
    /// <summary>A check failed or could not be made; the value is returned but must not be relied on.</summary>
    Unverified,
    /// <summary>A size or iteration limit stopped the computation before it finished.</summary>
    ResourceLimited,
}

/// <summary>The weakest-label-wins rule and the wording of each label.</summary>
public static class ApproximationStatuses
{
    /// <summary>The weakest of the given labels; with no labels, <see cref="ApproximationStatus.Unverified"/>, since nothing was checked.</summary>
    public static ApproximationStatus Weakest(params ApproximationStatus[] parts) => parts.Length == 0 ? ApproximationStatus.Unverified : parts.Max();

    /// <summary>The weakest of the given labels.</summary>
    public static ApproximationStatus Weakest(IEnumerable<ApproximationStatus> parts) => Weakest(parts.ToArray());

    /// <summary>The label as it is written in a result.</summary>
    public static string Word(ApproximationStatus status) => status switch
    {
        ApproximationStatus.Exact => "exact",
        ApproximationStatus.Certified => "certified",
        ApproximationStatus.Numerical => "numerical",
        ApproximationStatus.Estimate => "estimate",
        ApproximationStatus.Probabilistic => "probabilistic",
        ApproximationStatus.Conditional => "conditional",
        ApproximationStatus.Unverified => "unverified",
        _ => "resource-limited",
    };

    /// <summary>One sentence that says what the label means, for the notes of a calculator result.</summary>
    public static string StatusLine(ApproximationStatus status) => status switch
    {
        ApproximationStatus.Exact => "Status: exact. Every step was done in exact arithmetic.",
        ApproximationStatus.Certified => "Status: certified. An enclosure checked in exact arithmetic bounds the error.",
        ApproximationStatus.Numerical => "Status: numerical. Computed in floating point; no error bound is claimed.",
        ApproximationStatus.Estimate => "Status: estimate. The error figure is an estimate, not a bound.",
        ApproximationStatus.Probabilistic => "Status: probabilistic. The error figure is a confidence statement, not a bound.",
        ApproximationStatus.Conditional => "Status: conditional. The result holds only under the condition stated.",
        ApproximationStatus.Unverified => "Status: unverified. A check failed or could not be made.",
        _ => "Status: resource-limited. A limit stopped the computation before it finished.",
    };

    /// <summary>
    /// The disposition and proof strength a calculator result is reported with. Exact and certified results are answers; every floating-point label gives an
    /// incomplete result that still carries its value, so the calculator never presents a numerical figure as a decided one.
    /// </summary>
    internal static (VariationsDisposition Disposition, AmpStatus Strength) Report(ApproximationStatus status) => status switch
    {
        ApproximationStatus.Exact => (VariationsDisposition.Proven, AmpStatus.Exact),
        ApproximationStatus.Certified => (VariationsDisposition.Proven, AmpStatus.Certified),
        ApproximationStatus.Numerical => (VariationsDisposition.Unverified, AmpStatus.Numerical),
        ApproximationStatus.Estimate => (VariationsDisposition.Unverified, AmpStatus.Estimate),
        ApproximationStatus.ResourceLimited => (VariationsDisposition.ResourceLimited, AmpStatus.Numerical),
        _ => (VariationsDisposition.Unverified, AmpStatus.Numerical),
    };
}

/// <summary>Codes for requests this area refuses. Each is written as <c>unsupported:</c> followed by the reason.</summary>
public static class ApproximationCodes
{
    public const string WeightNonpositive = "unsupported:weight-nonpositive";
    public const string WeightMomentsInfinite = "unsupported:weight-moments-infinite";
    public const string OscillatoryHighFrequency = "unsupported:oscillatory-high-frequency";
    public const string NonBoundedFunction = "unsupported:non-bounded-function";
    public const string PadeSingular = "unsupported:pade-singular";
    public const string RngUnavailable = "unsupported:rng-unavailable";
    public const string SingularPencil = "unsupported:singular-pencil-kcf";
    public const string Discontinuous = "unsupported:discontinuous-function";
    public const string DenseRouteTooLarge = "unsupported:dense-route-too-large";
    /// <summary>A malformed request: an invalid interval, count, tolerance or weight.</summary>
    public const string InvalidArgument = "unsupported:invalid-argument";
    /// <summary>The integrand or function returned a value that is not a finite number where one was needed.</summary>
    public const string NonFiniteValue = "unsupported:non-finite-value";
    /// <summary>A request above a size limit of this implementation.</summary>
    public const string SizeLimit = "unsupported:size-limit";
    /// <summary>The Kronrod extension of the Gauss rule for this weight has complex nodes or negative weights.</summary>
    public const string KronrodNotReal = "unsupported:kronrod-extension-not-real";
}
