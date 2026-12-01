namespace VoltaMathEngine.Acceleration;

/// <summary>
/// The codes that extrapolation, sequence transformations, summability methods, coefficient asymptotics, recurrence asymptotics and oscillatory or
/// singular integrals refuse or qualify a result with. A refusal is written as the code, a colon and a sentence, so a program can match the code and
/// a person can read the reason.
/// </summary>
public static class AccelerationCodes
{
    /// <summary>A malformed request: an empty sequence, a bad count, a bad interval or a variable that is not a name.</summary>
    public const string InvalidArgument = "invalid:argument";

    /// <summary>A value of the function or the sequence is not a finite number.</summary>
    public const string InvalidDomain = "invalid:domain";

    // ---- extrapolation and sequence transformations

    /// <summary>The extrapolated value rests on an error expansion the caller declared and that was not checked against the data.</summary>
    public const string ExpansionAssumed = "numerical:expansion-assumed";

    /// <summary>The sequence is not in the class the transformation accelerates; the input value is returned with the observed reason.</summary>
    public const string NotAccelerated = "not-accelerated";

    /// <summary>The sequence diverges, so no limit is claimed; a summability method is the tool for it.</summary>
    public const string Divergent = "divergent";

    // ---- summability

    /// <summary>The named method does not sum the series, as far as the data show.</summary>
    public const string NotSummable = "not-summable:method";

    /// <summary>The Borel transform has a singularity on the ray of integration, so the Borel sum is not defined without a choice of side.</summary>
    public const string StokesLine = "stokes-line";

    // ---- coefficient asymptotics

    /// <summary>An essential singularity is outside singularity analysis; it needs a saddle point method.</summary>
    public const string Essential = "unsupported:essential";

    /// <summary>An entire function has no singularity to analyze.</summary>
    public const string Entire = "not-applicable:entire";

    /// <summary>The form of the generating function is outside the structures the singularity scan understands.</summary>
    public const string UnsupportedForm = "unsupported:form";

    // ---- recurrences

    /// <summary>A recurrence of order other than 2.</summary>
    public const string UnsupportedOrder = "unsupported:order";

    /// <summary>The case is classified but its expansion is not computed in this release.</summary>
    public const string NotExecuted = "not-executed";

    /// <summary>g₀ = 0 changes the form of the solutions.</summary>
    public const string G0Zero = "invalid:g0-zero";

    /// <summary>A forward recursion that follows the recessive solution loses it to rounding.</summary>
    public const string UnstableForward = "unstable-forward";

    // ---- integrals

    /// <summary>The finite part of ∫ x^s at s = −1 is undefined, because a logarithm appears.</summary>
    public const string FinitePartUndefined = "finite-part-undefined";

    /// <summary>The integral diverges under the requested interpretation.</summary>
    public const string DivergentIntegral = "divergent";

    /// <summary>A stationary point of the phase has an order above the highest handled.</summary>
    public const string StationaryPhaseHighOrder = "unsupported:stationary-phase-high-order";

    /// <summary>A size, degree or iteration limit stopped the computation.</summary>
    public const string ResourceLimited = "resource-limited";
}
