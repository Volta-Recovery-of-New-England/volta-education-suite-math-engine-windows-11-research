namespace VoltaMathEngine.FunctionSpaces;

/// <summary>
/// The codes that function-space norms, orthogonal expansions, integral equations, fractional operators and Stieltjes integrals refuse or qualify a
/// result with. A refusal is written as the code, a colon and a sentence, so a program can match the code and a person can read the reason.
/// </summary>
public static class FunctionSpaceCodes
{
    /// <summary>A malformed request: an invalid interval, order, count, weight or variable.</summary>
    public const string InvalidArgument = "invalid:argument";

    // ---- norms, inner products and membership

    /// <summary>The norm is infinite, or a weak derivative that the Sobolev norm needs does not exist.</summary>
    public const string NotInSpace = "not-in-space";

    /// <summary>A p below 1 was asked for as a norm; for 0 &lt; p &lt; 1 the quantity is not a norm.</summary>
    public const string InvalidPRange = "invalid:p-range";

    /// <summary>The convergence of the integral that decides membership could not be settled.</summary>
    public const string UndecidedMembership = "undecided:membership";

    /// <summary>A domain outside the supported intervals.</summary>
    public const string UnsupportedDomain = "unsupported:domain";

    // ---- orthogonal expansions

    /// <summary>A declared system failed the orthogonality check.</summary>
    public const string NotOrthogonal = "not-orthogonal";

    /// <summary>Parseval's identity was asked for a system with no completeness certificate; Bessel's inequality is returned instead.</summary>
    public const string CompletenessUnproven = "completeness-unproven";

    /// <summary>The Gram matrix of a non-orthogonal basis is too ill-conditioned for the declared bound.</summary>
    public const string IllConditioned = "ill-conditioned";

    /// <summary>The Sturm–Liouville solver could not certify an eigenpair that an eigenfunction expansion needs, so no coefficients are claimed.</summary>
    public const string EigenpairBlocked = "blocked:eigenpair";

    /// <summary>The result exists only as numbers on a grid, so there is no expression to return; the call that gives those numbers is named.</summary>
    public const string NoClosedForm = "unsupported:closed-form";

    // ---- integral equations

    /// <summary>λ is a characteristic value of the Fredholm operator, so the alternative's second case holds.</summary>
    public const string ResonantCharacteristicValue = "resonant:characteristic-value";

    /// <summary>An integral equation of the first kind outside the supported Abel type, with no regularization asked for.</summary>
    public const string IllPosedFirstKind = "ill-posed:first-kind";

    /// <summary>A Tikhonov-regularized result, labelled as such with its parameter.</summary>
    public const string Regularized = "regularized";

    /// <summary>Successive discretizations did not show convergence at the expected rate.</summary>
    public const string ConvergenceStalled = "convergence-stalled";

    /// <summary>A kernel outside the classes the method supports.</summary>
    public const string UnsupportedKernel = "unsupported:kernel";

    /// <summary>The Abel inversion needs f(0) = 0 and enough smoothness, and the check failed.</summary>
    public const string FSmoothnessFailed = "precondition-failed:f-smoothness";

    /// <summary>The Laplace route could not invert the transform.</summary>
    public const string LaplaceInversionFailed = "laplace-inversion-failed";

    // ---- fractional calculus

    /// <summary>A fractional derivative was asked for without a convention: RL, Caputo or GL.</summary>
    public const string InvalidConvention = "invalid:convention";

    /// <summary>The power rule was asked for outside β &gt; −1.</summary>
    public const string DomainBeta = "domain:beta";

    /// <summary>The function is not smooth enough for the Caputo derivative of the requested order.</summary>
    public const string SmoothnessFailed = "precondition-failed:smoothness";

    /// <summary>The ordinary Leibniz or chain rule was asked for on a fractional operator.</summary>
    public const string NaiveRule = "unsupported:naive-rule";

    /// <summary>The fractional Adams method was run outside the smoothness assumptions of its stated order.</summary>
    public const string ConvergenceOrderUnverified = "convergence-order-unverified";

    // ---- Riemann–Stieltjes integrals

    /// <summary>f and α are discontinuous from the same side at a common point, so the integral does not exist.</summary>
    public const string DoesNotExist = "does-not-exist";

    /// <summary>Another configuration of common discontinuities, refused without a claim that the integral does not exist.</summary>
    public const string CommonDiscontinuity = "unsupported:common-discontinuity";

    /// <summary>An integrator outside the piecewise-smooth class with finitely many jumps, other than the registered self-similar cases.</summary>
    public const string UnsupportedIntegrator = "unsupported:integrator";

    /// <summary>The integrator has unbounded variation on the interval.</summary>
    public const string NotBoundedVariation = "not-bounded-variation";

    /// <summary>A jump at an endpoint without a recorded convention.</summary>
    public const string InvalidEndpointConvention = "invalid:endpoint-convention";

    // ---- shared

    /// <summary>A size, iteration or precision limit stopped the computation.</summary>
    public const string ResourceLimited = "resource-limited";

    /// <summary>No rigorous interval arithmetic is registered, so no result in this area is certified.</summary>
    public const string RigorousIntervalsMissing = "provider-missing:rigorous-intervals";

    /// <summary>The Laplace provider has no transform of the function, so a rule built on its transform cannot be applied.</summary>
    public const string UnsupportedTransform = "unsupported:transform";
}
