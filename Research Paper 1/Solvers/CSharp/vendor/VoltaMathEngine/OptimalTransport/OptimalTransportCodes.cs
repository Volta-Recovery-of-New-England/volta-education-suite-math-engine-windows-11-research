using VoltaMathEngine.Numerics;
namespace VoltaMathEngine.OptimalTransport;

/// <summary>
/// The codes that optimal transport and the probability metrics refuse or qualify a result with. A refusal is written as the code, a colon and a
/// sentence; a qualifying code appears the same way in the notes of a result.
/// </summary>
public static class OptimalTransportCodes
{
    /// <summary>A malformed request: a bad size, mismatched lengths or a value that is not a number.</summary>
    public const string InvalidArgument = "invalid:argument";

    // ---- discrete measures and the transport problem

    /// <summary>The two measures do not carry the same total mass, so no transport plan between them exists.</summary>
    public const string MarginalMismatch = "ot:marginal-mismatch";

    /// <summary>A weight is negative.</summary>
    public const string NegativeWeight = "ot:negative-weight";

    /// <summary>A cost entry is not a finite number.</summary>
    public const string NonfiniteCost = "ot:nonfinite-cost";

    /// <summary>The problem is larger than the exact solver accepts.</summary>
    public const string SizeCapExceeded = "ot:size-cap-exceeded";

    /// <summary>The solver stopped at its pivot or iteration limit.</summary>
    public const string IterationLimit = "unsolved:iteration-limit";

    /// <summary>The solution did not pass its exact check.</summary>
    public const string ResidualAboveTolerance = "unsolved:residual-above-tolerance";

    /// <summary>The optimal plan found is induced by a map: no source atom is split.</summary>
    public const string MongeMapExists = "monge:map-exists";

    /// <summary>The optimal plan found splits a source atom, so it is not induced by a map.</summary>
    public const string MongeAtomSplit = "monge:infeasible-atom-split";

    /// <summary>More than one transport plan is optimal.</summary>
    public const string PlanNonUnique = "plan:non-unique";

    /// <summary>More than one pair of dual potentials is optimal, beyond the shift fixed by f₁ = 0.</summary>
    public const string DualNonUnique = "dual:non-unique";

    /// <summary>Every number in the certificate is an exact rational and every optimality condition was checked exactly.</summary>
    public const string RationalCertified = "exact:rational-certified";

    /// <summary>The value is exact for costs rounded from floating point, not for the costs as stated.</summary>
    public const string FloatCertified = "exact:float-certified";

    /// <summary>A closed form evaluated in floating point.</summary>
    public const string ClosedFormFloat = "closed-form:float";

    /// <summary>The measures were given as distribution objects, which this engine does not have.</summary>
    public const string DistributionObjectsMissing = "provider-missing:distribution-objects";

    // ---- Kantorovich–Rubinstein duality

    /// <summary>The ground cost is not a metric, so the Lipschitz form of W₁ does not hold.</summary>
    public const string NotAMetric = "w1:not-a-metric";

    /// <summary>Duality between continuous measures is a theorem this engine states but does not compute.</summary>
    public const string ContinuousDuality = "unsupported:continuous-duality";

    // ---- Wasserstein distances

    /// <summary>The ground cost is not a metric, so the root of the transport cost is not a Wasserstein distance.</summary>
    public const string GroundCostNotMetric = "wasserstein:ground-cost-not-metric";

    /// <summary>For p below 1 the transport cost itself is the distance, and no root is taken.</summary>
    public const string PBelowOne = "wasserstein:p-below-1";

    /// <summary>W∞ is not computed.</summary>
    public const string PInfinity = "unsupported:p-infinity";

    // ---- the real line

    /// <summary>The quantile formula holds only on the real line.</summary>
    public const string DimensionNotOne = "ot1d:dimension-not-1";

    /// <summary>The integral of the quantile functions was evaluated by quadrature.</summary>
    public const string QuadratureEstimate = "ot1d:quadrature-estimate";

    /// <summary>The monotone coupling splits a source atom, so it is not induced by a map.</summary>
    public const string MapNeedsAtomlessSource = "ot1d:map-needs-atomless-source";

    /// <summary>For p below 1 the cost is concave and the monotone coupling is not optimal in general.</summary>
    public const string LineCostConcave = "unsupported:p-below-1";

    /// <summary>A function given as a quantile function decreases somewhere on (0, 1).</summary>
    public const string QuantileNotMonotone = "ot1d:quantile-not-monotone";

    // ---- Gaussian measures

    /// <summary>A covariance matrix is not positive semidefinite.</summary>
    public const string NotPsd = "gaussian:not-psd";

    /// <summary>The source covariance is singular, so the transport map is not defined.</summary>
    public const string MapUndefinedSingular = "gaussian:map-undefined-singular";

    /// <summary>The means and covariances have different dimensions.</summary>
    public const string GaussianDimensionMismatch = "gaussian:dimension-mismatch";

    /// <summary>The computed map failed its check A S₀ A = S₁.</summary>
    public const string MapCheckFailed = "gaussian:map-check-failed";

    /// <summary>The closed form holds only for Gaussian measures.</summary>
    public const string NonGaussian = "unsupported:non-gaussian";

    // ---- Brenier's theorem

    /// <summary>Brenier's theorem needs a source that is absolutely continuous; an atomic source is not.</summary>
    public const string BrenierAtomicSource = "brenier:hypothesis-unmet-atomic-source";

    /// <summary>A Gaussian source with a singular covariance is not absolutely continuous.</summary>
    public const string BrenierSingularSource = "brenier:hypothesis-unmet-singular-source";

    /// <summary>Brenier's theorem concerns the squared Euclidean cost.</summary>
    public const string BrenierNonQuadratic = "brenier:non-quadratic-cost";

    /// <summary>A plan failed the two-point cyclical monotonicity test.</summary>
    public const string CyclicalMonotoneViolated = "brenier:cyclical-monotone-violated";

    /// <summary>Solving the Monge–Ampère equation for a density needs a solver this engine does not have.</summary>
    public const string MongeAmpereMissing = "provider-missing:monge-ampere";

    // ---- displacement interpolation

    /// <summary>The optimal plan is not unique, so the interpolation shown is one of several.</summary>
    public const string GeodesicNonUnique = "geodesic:non-unique";

    /// <summary>Displacement interpolation is computed for the squared Euclidean cost only.</summary>
    public const string GeodesicCostNotQuadratic = "geodesic:cost-not-squared-euclidean";

    /// <summary>The time is outside [0, 1].</summary>
    public const string TimeOutOfRange = "geodesic:t-out-of-range";

    // ---- barycenters

    /// <summary>A barycenter on a fixed grid is an upper bound for the barycenter with free support.</summary>
    public const string FixedSupportUpperBound = "barycenter:fixed-support-upper-bound";

    /// <summary>The fixed point iteration stopped before its residual met the tolerance.</summary>
    public const string BarycenterNotConverged = "barycenter:not-converged";

    /// <summary>A perturbation lowered the objective, so the point found is not a local minimum.</summary>
    public const string BarycenterNotOptimal = "barycenter:not-optimal";

    /// <summary>More than one barycenter attains the optimum.</summary>
    public const string BarycenterNonUnique = "barycenter:non-unique";

    /// <summary>Every input covariance is singular, so uniqueness of the barycenter is not claimed.</summary>
    public const string BarycenterUniquenessNotClaimed = "barycenter:uniqueness-not-claimed";

    // ---- entropic transport

    /// <summary>The entropic plan is biased away from the unregularized optimum.</summary>
    public const string EntropicBiased = "approximate:entropic-biased";

    /// <summary>Sinkhorn stopped at its iteration cap before the marginals met the tolerance.</summary>
    public const string NotConverged = "approximate:not-converged";

    /// <summary>The contraction factor gives no usable rate: the kernel has a zero entry or the factor is too close to 1.</summary>
    public const string ContractionVacuous = "sinkhorn:contraction-vacuous";

    /// <summary>The kernel e^(−C/ε) underflows to zero in floating point.</summary>
    public const string KernelUnderflow = "sinkhorn:kernel-underflow";

    // ---- probability metrics

    /// <summary>Kullback–Leibler divergence is infinite where the first measure has mass and the second has none.</summary>
    public const string KlSupportMismatch = "kl:support-mismatch";

    /// <summary>The divergence was taken against a smoothed second measure.</summary>
    public const string KlSmoothed = "kl:smoothed";

    /// <summary>The Gram matrix of the kernel on the support has a negative eigenvalue.</summary>
    public const string KernelNotPd = "mmd:kernel-not-pd";

    /// <summary>A Gaussian or Laplace kernel needs a stated bandwidth; there is no default.</summary>
    public const string BandwidthRequired = "mmd:bandwidth-required";

    /// <summary>Atoms at the same point were merged before the metric was computed.</summary>
    public const string MergeDuplicateAtoms = "metric:merge-duplicate-atoms-first";

    /// <summary>The two measures carry different total mass.</summary>
    public const string UnbalancedMass = "metric:unbalanced-mass";

    /// <summary>The two measures on the line carry different total mass, so no coupling of them exists.</summary>
    public const string LineUnbalancedMass = "ot1d:unbalanced-mass";

    /// <summary>The p-th moment of a law given by its quantile function is infinite, so W_p is infinite or undefined.</summary>
    public const string MomentInfinite = "ot1d:moment-infinite";

    /// <summary>Second moments were not declared, so Brenier's theorem cannot be applied.</summary>
    public const string BrenierMomentsUnknown = "brenier:moments-unknown";

    /// <summary>The ground cost is too large for the metric check, so whether it is a metric was not decided.</summary>
    public const string MetricUnchecked = "metric:unchecked";

    /// <summary>The Lipschitz program was solved for a matrix that is not a metric, so its value is not W₁.</summary>
    public const string LipschitzFormNotValid = "w1:lipschitz-form-not-valid";

    /// <summary>A barycenter with free support was asked for; only a fixed grid or the line is supported.</summary>
    public const string FreeSupport = "unsupported:free-support";

    /// <summary>A certified one-sided bound: the true value is at least this number (weak duality).</summary>
    public const string LowerBound = "lower-bound";

    /// <summary>A certified one-sided bound: the true value is at most this number (a feasible plan).</summary>
    public const string UpperBound = "upper-bound";

    /// <summary>An estimate with no certified bracket, such as a plan supplied without its potentials.</summary>
    public const string Heuristic = "heuristic";

    /// <summary>The entropic parameter is below 10⁻³·max C, where Sinkhorn needs many iterations and the kernel may underflow.</summary>
    public const string EpsilonSmall = "sinkhorn:epsilon-small";

    /// <summary>The linear programming solver ended with status number N (its name is given in the message).</summary>
    public static string LpStatus(NumericalMethods.LpStatus status) => $"unsolved:lp-status-{(int)status}";
}

/// <summary>A refusal raised inside optimal transport code and reported as the code, a colon and the message.</summary>
internal sealed class TransportRefusal(string code, string message) : Exception(message)
{
    internal string Code { get; } = code;
}
