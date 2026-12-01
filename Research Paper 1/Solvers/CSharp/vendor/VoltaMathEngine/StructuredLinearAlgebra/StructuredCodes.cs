namespace VoltaMathEngine.StructuredLinearAlgebra;

/// <summary>
/// The codes that regularization of ill-posed problems, structured matrices, variational eigenvalue bounds, convergence theorems and radial basis
/// function interpolation refuse or qualify a result with. A refusal is written as the code, a colon and a sentence.
/// </summary>
public static class StructuredCodes
{
    /// <summary>A malformed request: a bad size, a bad count, mismatched lengths or a variable that is not a name.</summary>
    public const string InvalidArgument = "invalid:argument";

    /// <summary>A value is not a finite number.</summary>
    public const string InvalidDomain = "invalid:domain";

    /// <summary>A request above a size limit of this implementation.</summary>
    public const string ResourceLimited = "resource-limited";

    // ---- regularization

    /// <summary>The noise level is below the smallest residual any regularized solution reaches, so the discrepancy principle has no solution.</summary>
    public const string NoiseBelowFloor = "invalid:noise-below-residual-floor";

    /// <summary>The noise level is at least the norm of the data, so the discrepancy principle selects the zero solution.</summary>
    public const string NoiseAboveData = "regularization:zero-solution";

    /// <summary>The L-curve corner is a heuristic with no convergence guarantee; it is reported as a diagnostic.</summary>
    public const string Heuristic = "regularization:heuristic";

    /// <summary>A randomized low-rank approximation needs a seeded random number provider, which this engine does not have.</summary>
    public const string RandomUnavailable = "provider-missing:seeded-sampling";

    /// <summary>The parameter rule's optimum lies at an end of the searched range, so no interior choice was found and the extreme λ is refused.</summary>
    public const string ExtremeParameter = "regularization:extreme-parameter";

    /// <summary>A heuristic rule and the discrepancy principle, given the noise level, chose residuals that differ by more than ten percent.</summary>
    public const string RuleDisagreement = "regularization:rule-disagreement";

    /// <summary>The data are at the noise level from the first singular direction on, so they determine no component of the solution.</summary>
    public const string InconclusiveData = "inconclusive:data";

    // ---- structured matrices

    /// <summary>The fast solver is stable only for symmetric positive definite Toeplitz matrices; for others its stability is unknown.</summary>
    public const string WeakStabilityUnknown = "weak-stability:unknown";

    /// <summary>The circulant has an eigenvalue that is zero to working precision.</summary>
    public const string Singular = "singular";

    // ---- variational eigenvalue bounds

    /// <summary>A bound that holds only under a condition the caller supplied and that was not checked.</summary>
    public const string ConditionAssumed = "conditional:caller-bound";

    /// <summary>The matrix is not symmetric (or, if complex, not Hermitian), so the variational characterization does not apply.</summary>
    public const string NotSymmetric = "unsupported:nonhermitian";

    /// <summary>A two-sided bound was asked for without the input its missing half needs, so only the proved half is returned.</summary>
    public const string Conditional = "conditional";

    // ---- convergence theorems

    /// <summary>Dominated convergence applies: a dominating integrable function was shown.</summary>
    public const string JustifiedDct = "justified:dct";

    /// <summary>Monotone convergence applies: the sequence is nonnegative and increasing.</summary>
    public const string JustifiedMct = "justified:mct";

    /// <summary>Fubini's theorem applies: the absolute integral over the product is finite.</summary>
    public const string JustifiedFubini = "justified:fubini";

    /// <summary>The interchange fails: the two sides were computed exactly and differ.</summary>
    public const string NotJustified = "not-justified";

    /// <summary>No hypothesis of a theorem could be established and no counterexample was found.</summary>
    public const string Unverified = "unverified";

    /// <summary>Fatou's inequality ∫ lim inf fₙ ≤ lim inf ∫ fₙ is strict: mass escapes in the limit.</summary>
    public const string FatouStrict = "fatou:strict";

    /// <summary>The two sides of Fatou's inequality agree numerically.</summary>
    public const string FatouEqual = "fatou:equal";

    /// <summary>Only Lebesgue measure on an interval or a box is supported.</summary>
    public const string UnsupportedMeasure = "unsupported:measure-space";

    // ---- radial basis functions

    /// <summary>The interpolation matrix is too ill-conditioned for its solution to carry any correct digits in double precision.</summary>
    public const string IllConditioned = "unreliable:ill-conditioned";

    /// <summary>The flat limit ε → 0 needs a stable basis (RBF-QR or contour-Padé), which is not implemented.</summary>
    public const string FlatLimit = "unsupported:flat-limit";

    /// <summary>A polynomial term added to the radial expansion (augmentation) was asked for; it is not implemented.</summary>
    public const string UnsupportedAugmentation = "unsupported:augmentation";

    /// <summary>The nodes or the shape parameter make the interpolation problem ill-posed: repeated nodes or a negative shape parameter.</summary>
    public const string InvalidParameters = "invalid:parameters";
}
