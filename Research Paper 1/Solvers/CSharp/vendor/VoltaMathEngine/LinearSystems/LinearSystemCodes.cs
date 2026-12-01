namespace VoltaMathEngine.LinearSystems;

/// <summary>
/// The codes that the linear-system calls answer or refuse with. A status code leads the notes of an answer ("status: inconsistent"); a refusal is
/// written as the code, a colon and a sentence.
/// </summary>
public static class LinearSystemCodes
{
    // ---- refusals

    /// <summary>A malformed request: a bad shape, mismatched lengths, an unknown that is not a name, or a mode word that is not recognised.</summary>
    public const string InvalidArgument = "invalid:argument";

    /// <summary>An equation is not linear in the unknowns after expansion: a product or power of unknowns, or an unknown inside a function.</summary>
    public const string Nonlinear = "unsupported:nonlinear";

    /// <summary>A coefficient is not a rational number (or, where parameters are allowed, not a polynomial in the parameters with rational coefficients).</summary>
    public const string NonFieldCoefficients = "unsupported:non-field-coefficients";

    /// <summary>The matrix holds more than one symbolic parameter, so rank drops may lie on loci of higher codimension.</summary>
    public const string MultiParameter = "unsupported:multi-parameter-rank-loci";

    /// <summary>A size, degree or bit-length limit of this implementation stopped the computation.</summary>
    public const string ResourceLimited = "resource-limited";

    // ---- statuses

    public const string Exact = "exact";
    public const string Numerical = "numerical";
    public const string Unverified = "unverified";
    public const string Certified = "certified";

    /// <summary>The equations contradict each other: rank A &lt; rank [A | b].</summary>
    public const string Inconsistent = "inconsistent";

    /// <summary>A uniqueness question was asked about a system with no solution.</summary>
    public const string InconsistentSystem = "inconsistent-system";

    /// <summary>One or more equations were rejected by the normalizer; the term that made each nonlinear is named.</summary>
    public const string NonlinearTerm = "unsupported:nonlinear-term";

    /// <summary>A declared unknown occurs in no equation; it is kept as a column of zeros, so it is free.</summary>
    public const string UnknownNotFound = "unknown-not-found";

    /// <summary>κ∞(A)·u &gt; 10⁻²: no digits of the floating-point solution are promised.</summary>
    public const string IllConditioned = "ill-conditioned";

    /// <summary>LU met a pivot no larger than rounding error in the matrix scale.</summary>
    public const string SingularToWorkingPrecision = "singular-to-working-precision";

    /// <summary>The least-squares matrix lacks full column rank; the minimum-norm minimizer is returned.</summary>
    public const string RankDeficientLeastSquares = "rank-deficient-ls";

    /// <summary>The numerical rank is below the exact rank, or κ₂·ε ≥ 1.</summary>
    public const string NearSingular = "near-singular";

    /// <summary>The exact rank of the data and the numerical rank of its double rounding differ; both are reported and no verdict is merged.</summary>
    public const string ExactNumericalMismatch = "exact-vs-numerical-mismatch";

    /// <summary>The relative backward error is above the threshold.</summary>
    public const string BackwardErrorLarge = "backward-error-large";

    /// <summary>κ₂(A)·ε ≥ 1, so the residual says nothing about the forward error.</summary>
    public const string ForwardErrorUnbounded = "forward-error-unbounded";
}

/// <summary>Stops a linear-system call with a code and a sentence.</summary>
internal sealed class LinearSystemRefusal(string code, string message) : Exception(message)
{
    public string Code { get; } = code;
}
