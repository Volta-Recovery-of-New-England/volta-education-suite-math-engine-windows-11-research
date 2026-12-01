using VoltaMathEngine.NumericalMethods.Approximation;

namespace VoltaMathEngine.Spectral;

/// <summary>
/// The codes that spectral differentiation, spectral collocation and numerical Laplace inversion refuse or qualify a result with. A refusal is written
/// as the code, a colon and a sentence, so a program can match the code and a person can read the reason; a qualified result carries the code at the
/// start of a note.
/// </summary>
public static class SpectralCodes
{
    /// <summary>A malformed request: a point count below 2, an odd Stehfest count, an interval with a ≥ b, a time t ≤ 0, or a variable that is not a name.</summary>
    public const string InvalidArgument = ApproximationCodes.InvalidArgument;

    /// <summary>The function or a coefficient could not be evaluated to a finite number at a node.</summary>
    public const string NonFiniteValue = ApproximationCodes.NonFiniteValue;

    // ---- spectral collocation

    /// <summary>An eigenmode beyond about 2N/π modes of an N-point Chebyshev discretization: reported with its residual and never promoted to numerical.</summary>
    public const string Unreliable = "unreliable";

    /// <summary>A singular Sturm–Liouville problem: an infinite interval, a coefficient with a pole at an endpoint or inside, or p or w vanishing on [a, b].</summary>
    public const string SingularSturmLiouville = "unsupported:singular-sl";

    /// <summary>A partial differential equation: a coefficient or right side that depends on a second independent variable, or a partial derivative.</summary>
    public const string PartialDifferentialEquation = "unsupported:pde";

    /// <summary>A discretization whose dense matrices exceed the memory budget, or an order that cannot be raised further in the available precision.</summary>
    public const string ResourceLimited = "resource-limited";

    /// <summary>The function is not periodic on [0, 2π], so Fourier differentiation on a periodic grid does not apply.</summary>
    public const string NotPeriodic = "unsupported:not-periodic";

    /// <summary>
    /// Doubling N did not bring the requested quantities into agreement within the node budget; the observed convergence order is reported with the
    /// last values.
    /// </summary>
    public const string NotConverged = "not-converged";

    // ---- numerical Laplace inversion

    /// <summary>F has a singularity to the right of or on the Talbot contour for the requested t, or at or to the right of the first Stehfest node.</summary>
    public const string InvalidContour = "invalid:contour";

    /// <summary>Talbot and Gaver–Stehfest disagree beyond their error estimates and neither result can be preferred.</summary>
    public const string Unverified = "unverified";

    /// <summary>Not every singularity of F could be located, so the contour could not be checked against them; the value holds only if F has none to the right.</summary>
    public const string ContourUnchecked = "unchecked:contour";

    /// <summary>F lies outside the good-transform class (a singularity off the negative real axis, or f not smooth), so the digit counts of the method do not apply.</summary>
    public const string NoDigitGuarantee = "no-digit-guarantee";

    // ---- Fourier series, Poisson summation, wavelets and the uncertainty principle

    /// <summary>The function is not integrable over a period, a signal or function is identically zero, a scale is not positive, or a function is not in L².</summary>
    public const string InvalidDomain = "invalid:domain";

    /// <summary>A signal length that is odd or shorter than the filter, or a level count the length cannot support.</summary>
    public const string InvalidLength = "invalid:length";

    /// <summary>The hypotheses of the pointwise convergence theorem (one-sided limits and one-sided derivatives at the point) could not be established there.</summary>
    public const string PointwiseUnknown = "pointwise-unknown";

    /// <summary>A claim that rests on a theorem whose source was not retrieved. It is stated as context and never used to raise a status.</summary>
    public const string SourceLimited = "source-limited";

    /// <summary>A rate of decay or convergence proven from the stated hypotheses, without an explicit constant.</summary>
    public const string OProven = "O-proven";

    /// <summary>Neither sufficient condition for Poisson summation could be established for the function.</summary>
    public const string HypothesisUnverified = "hypothesis-unverified";

    /// <summary>A sum that converges only conditionally was manipulated formally; no numerical value is given for it.</summary>
    public const string Formal = "formal";

    /// <summary>A filter outside the orthogonal class (biorthogonal and other non-orthogonal families are not supported).</summary>
    public const string NonOrthogonal = "unsupported:non-orthogonal";

    /// <summary>A computed spread product below 1/(4π), or a grid that never resolved the spreads to the tolerance: an artifact of the discretization.</summary>
    public const string DiscretizationError = "discretization-error";

    /// <summary>The variance of |f|² or of |f̂|² is infinite, proven by divergence of the second moment.</summary>
    public const string SpreadInfinite = "spread-infinite";

    // ---- providers this feature depends on and does not have

    /// <summary>Working precision above IEEE double is needed (the weights or the contour exponent cost more digits than double has) and no multiprecision provider is registered.</summary>
    public const string MultiprecisionMissing = "provider-missing:multiprecision";

    /// <summary>A certified status would need an interval enclosure of the discretization error, and no rigorous-interval provider is registered.</summary>
    public const string RigorousIntervalsMissing = "provider-missing:rigorous-intervals";
}
