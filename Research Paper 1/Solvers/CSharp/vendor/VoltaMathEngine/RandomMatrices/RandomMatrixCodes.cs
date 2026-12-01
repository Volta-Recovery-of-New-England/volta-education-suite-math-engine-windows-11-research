namespace VoltaMathEngine.RandomMatrices;

/// <summary>
/// The codes that the random matrix calls refuse or qualify a result with. A refusal is written as the code, a colon and a sentence; a qualifying
/// code appears the same way in the notes of a result.
/// </summary>
public static partial class RandomMatrixCodes
{
    /// <summary>A malformed request: a bad size, a word that is not one of the choices, or a value that is not a number.</summary>
    public const string InvalidArgument = "invalid:argument";

    // ---- sampling and the ensembles

    /// <summary>Drawing a random matrix needs a random number generator, and the engine has none; no local generator is substituted.</summary>
    public const string RngMissing = "capability-missing:rng";

    /// <summary>The classical ensembles exist for β = 1, 2 and 4 only; other β need the tridiagonal model.</summary>
    public const string BetaNotClassical = "unsupported:beta-not-in-1-2-4";

    /// <summary>β must be positive.</summary>
    public const string BetaNonpositive = "beta:nonpositive";

    /// <summary>β = 0 removes the eigenvalue repulsion, and the Mehta integral is then a plain Gaussian integral, not an ensemble constant.</summary>
    public const string BetaZero = "degenerate:beta-zero";

    /// <summary>A dense matrix larger than the cap.</summary>
    public const string DenseTooLarge = "unsupported:dense-too-large";

    /// <summary>A Wishart matrix with fewer samples than dimensions is singular.</summary>
    public const string SingularWishart = "degenerate:singular-wishart";

    /// <summary>A sampled quaternion matrix whose Kramers pairs did not come out degenerate (sampler only).</summary>
    public const string KramersBroken = "failure:kramers-broken";

    /// <summary>A Jacobi ensemble eigenvalue came out complex from rounding (sampler only).</summary>
    public const string JacobiComplex = "failure:jacobi-complex";

    /// <summary>A Metropolis run of the Dyson gas whose chains did not agree.</summary>
    public const string McmcUnconverged = "mcmc:unconverged";

    /// <summary>A Monte Carlo study with fewer than 100 trials.</summary>
    public const string TooFewTrials = "mc:too-few-trials";

    // ---- limit laws

    /// <summary>The Marchenko–Pastur ratio c = p/n must be positive.</summary>
    public const string InvalidRatio = "invalid:ratio";

    /// <summary>For c &gt; 1 the Marchenko–Pastur law has an atom of mass 1 − 1/c at zero.</summary>
    public const string AtomAtZero = "atom:zero-mass";

    /// <summary>The square-root endpoint of the density limits the quadrature, so the CDF near an edge has fewer correct digits.</summary>
    public const string EndpointDegraded = "quadrature:endpoint-degraded";

    /// <summary>Some sample eigenvalues lie outside the support of the limit law.</summary>
    public const string OutsideSupport = "empirical:outside-support";

    // ---- the Mehta integral and the Dyson gas

    /// <summary>The tensor-product Gauss–Hermite check would need too many points.</summary>
    public const string TensorTooLarge = "unsupported:tensor-too-large";

    /// <summary>For odd β the integrand |Δ|^β has kinks, so the Gauss–Hermite check is not exact and is not used.</summary>
    public const string NonsmoothIntegrand = "quadrature:nonsmooth";

    /// <summary>Two points coincide, so the joint density is zero and its logarithm is −∞.</summary>
    public const string CoincidentPoints = "density:coincident-points";

    // ---- kernels and Fredholm determinants

    /// <summary>The discretized kernel has an eigenvalue outside [0, 1], so it is not the kernel of a determinantal process.</summary>
    public const string KernelNotPsd = "failure:kernel-not-psd";

    /// <summary>The finite-N Hermite kernel failed its projection check ∫K(x, x)dx = N.</summary>
    public const string ProjectionDefect = "failure:projection-defect";

    /// <summary>An infinite interval was cut off where the kernel is negligible.</summary>
    public const string Truncated = "unbounded-domain:truncated";

    /// <summary>The kernel is not negligible at the ends of the truncated domain, so the truncation error is not controlled.</summary>
    public const string DomainTruncated = "domain:truncated";

    /// <summary>The determinant is so small that rounding in the eigenvalues near 1 dominates it.</summary>
    public const string Cancellation = "precision:cancellation";

    /// <summary>The requested precision needs multiprecision arithmetic, which the engine does not have.</summary>
    public const string NeedsMultiprecision = "precision:needs-mp";

    /// <summary>The Gauss–Legendre values converge only algebraically, so the kernel is not analytic on the interval.</summary>
    public const string NonAnalyticKernel = "kernel:non-analytic";

    /// <summary>The quadrature reached its node cap without the determinant settling.</summary>
    public const string NotConverged = "converge:not-reached";

    /// <summary>The kernel has no finite value on the diagonal.</summary>
    public const string DiagonalMissing = "kernel:diagonal-missing";

    // ---- Tracy–Widom and Painlevé II

    /// <summary>A Tracy–Widom value below 10⁻⁸ comes from the Painlevé route, since the Fredholm route loses relative accuracy there.</summary>
    public const string LeftTail = "precision:left-tail";

    /// <summary>The argument is below the floor where the Painlevé integration starts to lose digits.</summary>
    public const string LeftFloor = "range:left-floor";

    /// <summary>The quantile lies outside the bracket the distribution is tabulated on.</summary>
    public const string QuantileOutOfBracket = "quantile:out-of-bracket";

    /// <summary>The Tracy–Widom call covers β = 1 and β = 2; β = 4 is given by twbeta in the tridiagonal normalization.</summary>
    public const string BetaTw = "unsupported:beta-tw";

    /// <summary>Only β = 1, 2 and 4 have closed forms in Painlevé II; other β need the stochastic Airy operator.</summary>
    public const string TwClosedForm = "unsupported:tw-closed-form";

    /// <summary>The backward integration of Painlevé II amplifies a small change in its starting data beyond the accuracy asked for.</summary>
    public const string UnstableShooting = "unstable:shooting";

    /// <summary>The Painlevé II solution grew without bound: a pole of a nearby solution was hit.</summary>
    public const string BlowUp = "blow-up";

    // ---- equilibrium measures

    /// <summary>The density of the one-cut ansatz goes negative, so the support has more than one interval.</summary>
    public const string MultiCut = "regime:multi-cut";

    /// <summary>The density vanishes inside the support: the transition between one and two cuts.</summary>
    public const string Critical = "regime:critical";

    /// <summary>The mass condition has no positive solution.</summary>
    public const string NoMassSolution = "no-solution:mass";

    /// <summary>Only even potentials are supported.</summary>
    public const string NonEven = "non-even:unsupported";

    // ---- orthogonal polynomial asymptotics

    /// <summary>The symbol has a zero or a jump, so the strong Szegő theorem does not apply; that is the Fisher–Hartwig case.</summary>
    public const string FisherHartwig = "fisher-hartwig:unsupported";

    /// <summary>The symbol is not smooth enough for the strong Szegő constant to converge.</summary>
    public const string NotSmooth = "hypothesis:not-smooth";

    /// <summary>The Toeplitz matrix is too ill-conditioned for its determinant to be trusted.</summary>
    public const string ToeplitzIllConditioned = "numerical:toeplitz-illconditioned";

    /// <summary>The Plancherel–Rotach angle is within n^(−1/3) of the turning point, where the oscillatory formula breaks down.</summary>
    public const string TurningPoint = "regime:turning-point";

    /// <summary>The scaled recurrence underflowed.</summary>
    public const string RecurrenceUnderflow = "numerical:recurrence-underflow";

    /// <summary>The weight is not analytic in a neighbourhood of the line.</summary>
    public const string WeightNotAnalytic = "weight:not-analytic";

    /// <summary>The asymptotic regime is not reached at the sizes double precision allows.</summary>
    public const string AsymptoticNotReached = "asymptotic:not-reached";

    /// <summary>The Riemann–Hilbert jump condition Y₊ = Y₋J failed by more than 10⁻¹⁰.</summary>
    public const string JumpFailed = "check:jump-failed";

    /// <summary>det Y differs from 1 by more than 10⁻¹⁰.</summary>
    public const string DetFailed = "check:det-failed";

    // ---- the Deift–Zhou statement

    /// <summary>The potential is outside the regime the cited theorem covers.</summary>
    public const string RegimeNotCovered = "regime:not-covered";

    /// <summary>A line of the statement rests on a source that was not checked here.</summary>
    public const string CitedUnverified = "cited:unverified";

    /// <summary>The string equation residual is too large.</summary>
    public const string StringResidualFailed = "check:string-residual-failed";

    /// <summary>Recurrence coefficients supplied from a forward recursion of the string equation, which is unstable.</summary>
    public const string StringRecursionUnstable = "numerical:string-recursion-unstable";

    // ---- free probability

    /// <summary>The moment sequence fails the Hankel positivity test, so no probability measure has these moments.</summary>
    public const string MomentsNotPositive = "moments:not-positive-definite";

    /// <summary>The moments grow too fast for the conversion to be meaningful in floating point.</summary>
    public const string MomentGrowth = "unbounded:moment-growth";

    // ---- sample covariance spectra

    /// <summary>p ≥ n: the sample covariance is singular and n − p eigenvalues are zero.</summary>
    public const string PAtLeastN = "regime:p-ge-n";

    /// <summary>The Tracy–Widom edge test is calibrated for Gaussian entries.</summary>
    public const string NonGaussian = "assumption:non-gaussian";

    /// <summary>p or n is below 50, where the Tracy–Widom threshold is only roughly calibrated.</summary>
    public const string FiniteSize = "threshold:finite-size";

    /// <summary>The spike sizes come from inverting the BBP map on data, so they are estimates.</summary>
    public const string BbpRealData = "bbp:real-data-numerical";

    /// <summary>One spike inflates the median, so σ² from the median is slightly biased upward.</summary>
    public const string OneSpikeBias = "sigma2:one-spike-bias";

    /// <summary>A spike at or below 1 + √c leaves no outlier.</summary>
    public const string Subcritical = "bbp:subcritical-undetectable";

    // ---- gap probabilities

    /// <summary>The interval was not stated as a length or a half-length; the two conventions differ by (log 2)/4 in the constant.</summary>
    public const string IntervalMismatch = "convention:interval-mismatch";

    // ---- Monte Carlo verdicts

    /// <summary>The Monte Carlo estimate is inconsistent with the reference value.</summary>
    public const string McInconsistent = "mc:inconsistent";

    /// <summary>A finite-N bias is the same size as the Monte Carlo error or larger.</summary>
    public const string McBias = "mc:bias";

    /// <summary>A replayed stream did not reproduce its recorded hash.</summary>
    public const string HashMismatch = "reproducibility:hash-mismatch";
}

/// <summary>A refusal raised inside a random matrix call, turned into a failed result by the call guard.</summary>
internal sealed class RandomMatrixRefusal(string code, string message) : Exception(message)
{
    internal string Code { get; } = code;
}
