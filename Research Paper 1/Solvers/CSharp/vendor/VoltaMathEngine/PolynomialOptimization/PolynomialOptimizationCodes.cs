using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.PolynomialOptimization;

/// <summary>
/// The codes that semialgebraic sets, sums of squares, Positivstellensatz certificates, moment matrices, the moment–SOS hierarchy, copositivity and
/// Lyapunov searches refuse or qualify a result with. A refusal is written as the code, a colon and a sentence.
/// </summary>
public static class PolynomialOptimizationCodes
{
    /// <summary>A malformed request: a bad size, a bad count, mismatched lengths or a variable that is not a name.</summary>
    public const string InvalidArgument = "invalid:argument";

    /// <summary>A coefficient is a floating-point number, which this area does not rationalize silently.</summary>
    public const string InexactCoefficient = "input:inexact-coefficient";

    /// <summary>An argument that must be a polynomial in the declared variables is not one.</summary>
    public const string NonPolynomial = "input:non-polynomial";

    /// <summary>A request above a size limit of this implementation, such as the Gram-basis cap.</summary>
    public const string SizeCap = "set:size-cap-exceeded";

    /// <summary>A point coordinate is an algebraic number, and exact algebraic evaluation is not wired to this area.</summary>
    public const string AlgebraicPoint = "unsupported:algebraic-point";

    /// <summary>A nonzero negative constant among the inequalities makes the set empty.</summary>
    public const string EmptyByConstant = "set:empty-by-constant";

    // ---- membership

    public const string Inside = "member:inside";
    public const string Boundary = "member:boundary";
    public const string Outside = "member:outside";
    public const string UndecidedFloat = "member:undecided-float";

    // ---- the semidefinite solver

    /// <summary>The solver stopped before its gap and centring tests were met; any value it produced is discarded.</summary>
    public const string NotConverged = "solver:not-converged";

    /// <summary>The coefficient-matching system has no solution, decided exactly.</summary>
    public const string InfeasibleLinear = "solver:infeasible-linear";

    /// <summary>The relaxation is unbounded, so it gives no lower bound at this order.</summary>
    public const string Unbounded = "solver:unbounded";

    // ---- certificates

    public const string CertifiedExact = "rounding:certified-exact";
    public const string NoInteriorPoint = "rounding:no-interior-point";
    public const string NotPositiveDefinite = "rounding:not-positive-definite";
    public const string ProjectionFailed = "rounding:projection-failed";
    public const string RationalMayNotExist = "rounding:rational-sos-may-not-exist";

    public const string SosNumericBound = "sos:numeric-bound";
    public const string SosProvedNotSos = "sos:proved-not-sos";
    public const string SosNumericFeasible = "sos:numeric-feasible";
    public const string NonnegRefutedByDegree = "nonneg:refuted-by-degree";
    public const string NonnegRefutedByWitness = "nonneg:refuted-by-witness";
    public const string Hilbert17Certified = "hilbert17:certified-exact";
    public const string Hilbert17NotFound = "hilbert17:not-found-within-kmax";
    public const string UnsupportedSizeCap = "unsupported:size-cap";
    public const string SosCertified = "sos:certified-exact";
    public const string SosUndecided = "sos:undecided";

    // ---- moments

    public const string MomentPsd = "moment:psd";
    public const string MomentNotPsd = "moment:not-psd";
    public const string MomentInconsistent = "moment:inconsistent-index";
    public const string MomentNoMeasure = "moment:psd-but-no-measure";
    public const string MomentMeasureUnknown = "moment:measure-unknown";
    public const string RankGapSmall = "rank:numeric-gap-small";

    // ---- hierarchy and status vocabulary

    public const string OptimalProven = "optimal:proven";
    public const string OptimalHierarchy = "optimal:hierarchy-level";
    public const string BoundHierarchy = "bound:hierarchy-level";

    /// <summary>An exact lower bound with no feasible point to compare it with.</summary>
    public const string BoundProven = "bound:proven";
    public const string BoundProvenHeuristic = "bound:proven+heuristic-upper";
    public const string BoundHierarchyFeasible = "bound:hierarchy-level-numeric+feasible-upper";
    public const string RejectedNotConverged = "bound:rejected:solver-not-converged";
    public const string RejectedWeakDuality = "bound:rejected:weak-duality-violated";
    public const string HeuristicLocalOnly = "value:heuristic-local-only";

    public const string ExtractVerified = "extract:ok-verified";
    public const string ExtractNotFlat = "extract:not-flat";
    public const string ExtractFailed = "extract:failed-verification";
    public const string ExtractRankGap = "extract:rank-gap-indecisive";

    public const string FiniteHolds = "convergence:finite-conditions-hold-at-minimizer";
    public const string FiniteNotClaimed = "convergence:finite-not-claimed";
    public const string ConvergenceNotEstablished = "convergence:not-established";

    /// <summary>The module is certified Archimedean, so the hierarchy converges asymptotically (cited); no finite order is implied.</summary>
    public const string ConvergenceAsymptotic = "convergence:asymptotic-archimedean";

    // ---- quadratic modules and Positivstellensatz

    public const string ArchimedeanCertified = "archimedean:certified";
    public const string ArchimedeanUnknown = "archimedean:unknown";
    public const string ArchimedeanRefuted = "archimedean:refuted-noncompact";
    public const string MemberCertified = "member:certified-exact";
    public const string MemberNumeric = "member:numeric-only";
    public const string MemberNotFound = "member:not-found-at-order-t";
    public const string PutinarNotApplicable = "putinar:not-applicable";
    public const string PutinarNeedsStrict = "putinar:needs-strict-positivity";
    public const string PsatzInfeasible = "psatz:infeasible-certified";
    public const string PsatzPositive = "psatz:positive-certified";
    public const string PsatzNumeric = "psatz:numeric-only";
    public const string PsatzNone = "psatz:none-at-order-t";

    // ---- sparsity

    public const string SparseOk = "sparse:ok";
    public const string SparseNoRip = "sparse:no-rip";
    public const string SparseWeaker = "sparse:weaker-than-dense";

    // ---- copositivity

    public const string CopositiveYes = "copositive:yes-exact";
    public const string CopositiveNo = "copositive:no-exact";
    public const string CopositiveConditional = "copositive:conditional-singular-skipped";
    public const string CopositivePolya = "copositive:polya-level-r";
    public const string CopositiveParrilo = "copositive:parrilo-level-r";
    public const string CopositiveUndecided = "copositive:undecided";

    // ---- Lyapunov

    public const string LyapunovNumeric = "lyapunov:certified-numeric";
    public const string LyapunovExact = "lyapunov:certified-exact";
    public const string LyapunovNone = "lyapunov:none-found";
    public const string LyapunovMarginSmall = "lyapunov:margin-too-small";
}

/// <summary>A refusal with a stable code, caught by the calculator calls and written as the code, a colon and the sentence.</summary>
public sealed class PolynomialOptimizationRefusal(string code, string message) : Exception(message)
{
    public string Code { get; } = code;
}
