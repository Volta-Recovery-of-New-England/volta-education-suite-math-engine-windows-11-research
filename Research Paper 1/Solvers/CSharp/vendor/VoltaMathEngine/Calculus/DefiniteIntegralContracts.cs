using System.Collections.Immutable;
using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Calculus;

public enum IntegralOrientation { Forward, Reversed, Degenerate, Symbolic }

public enum IntegralKind { Ordinary, Improper }

/// <summary>What an integral over its whole range does. Numerical trouble is <see cref="Unknown"/>, never silently <see cref="Divergent"/>.</summary>
public enum IntegralConvergence
{
    NotApplicable,
    Convergent,
    DivergesToPositiveInfinity,
    DivergesToNegativeInfinity,
    /// <summary>Some part diverges and the parts do not share one infinite direction; divergent parts are never cancelled against each other.</summary>
    Divergent,
    Oscillatory,
    PrincipalValueOnly,
    Unknown
}

/// <summary>
/// Where a value came from. <see cref="FundamentalTheorem"/> means every hypothesis was established. <see cref="SampledAntiderivative"/> means the value is F(b) - F(a)
/// for an antiderivative F that was checked by differentiation only at sample points, so the theorem is not cited as justification.
/// </summary>
public enum IntegralValueBasis { None, FundamentalTheorem, SampledAntiderivative, Degenerate, Numerical }

public enum IntegralPointTreatment { Removable, Jump, ImproperEndpoint, Unresolved }

/// <summary>A point where the integrand fails to be continuous inside or at the edge of the range, and how the integral treats it.</summary>
public sealed record IntegralSingularity(ExpressionNode Point, double Approximation, ContinuityKind Continuity, IntegralPointTreatment Treatment, string Explanation);

/// <summary>
/// One piece of the range between consecutive special points. A null bound is an infinite end. The limits of the antiderivative at each end are kept,
/// so a divergence is visible at the end that causes it.
/// </summary>
public sealed record IntegralSegment(
    ExpressionNode? Lower,
    ExpressionNode? Upper,
    IntegralConvergence Convergence,
    ExpressionNode? Value,
    ExpressionNode? LowerLimit,
    ExpressionNode? UpperLimit,
    string Note);

/// <summary>An integral over an oriented range with respect to one variable. A null bound is infinite and is accepted only when improper integrals are allowed.</summary>
public sealed record DefiniteIntegralRequest
{
    public DefiniteIntegralRequest(ExpressionNode integrand, string variable, ExpressionNode? lower, ExpressionNode? upper, bool allowImproper = false)
    {
        Integrand = integrand ?? throw new ArgumentNullException(nameof(integrand));
        ArgumentException.ThrowIfNullOrWhiteSpace(variable);
        Variable = variable;
        Lower = lower;
        Upper = upper;
        AllowImproper = allowImproper;
        if ((lower is not null && Ex.Mentions(lower, variable)) || (upper is not null && Ex.Mentions(upper, variable)))
            throw new ArgumentException("The bounds must not mention the variable of integration.");
    }

    public ExpressionNode Integrand { get; }
    public string Variable { get; }
    public ExpressionNode? Lower { get; }
    public ExpressionNode? Upper { get; }
    public bool AllowImproper { get; }
    public bool HasInfiniteBound => Lower is null || Upper is null;

    /// <summary>Reads a definite <c>integral</c> object; the symbols inf and infinity (and a leading minus) mark infinite bounds.</summary>
    public static DefiniteIntegralRequest? FromObject(BoundExpression integral, bool allowImproper = false)
    {
        if (integral.BinderKind != "integral" || integral.Lower is null || integral.Upper is null) return null;
        var lower = Bound(integral.Lower, out var lowerInfinite, out var lowerSign);
        var upper = Bound(integral.Upper, out var upperInfinite, out var upperSign);
        if (lowerInfinite && lowerSign > 0) return null;
        if (upperInfinite && upperSign < 0) return null;
        return new(integral.Body, integral.BinderName, lowerInfinite ? null : lower, upperInfinite ? null : upper, allowImproper || lowerInfinite || upperInfinite);
    }

    private static ExpressionNode Bound(ExpressionNode node, out bool infinite, out int sign)
    {
        infinite = false;
        sign = 1;
        var inner = node;
        if (inner is UnaryExpression { Operator: "-", Operand: var operand }) { sign = -1; inner = operand; }
        if (inner is SymbolExpression { Name: "inf" or "infinity" or "∞" }) infinite = true;
        return node;
    }
}

public sealed record DefiniteIntegralOptions
{
    /// <summary>The provider asked for any numerical work. The default is explicitly unavailable.</summary>
    public IQuadratureProvider Quadrature { get; init; } = UnavailableQuadratureProvider.Instance;

    /// <summary>Controls for the antiderivative search that precedes the fundamental-theorem evaluation.</summary>
    public IntegrationOptions Integration { get; init; } = new();

    /// <summary>When true the exact path is skipped and the value is computed numerically.</summary>
    public bool NumericalOnly { get; init; }

    /// <summary>When true an exact value is also computed numerically; a disagreement rejects the exact value.</summary>
    public bool CrossCheck { get; init; }

    /// <summary>Requested absolute accuracy for numerical results.</summary>
    public double Tolerance { get; init; } = 1e-10;

    public int MaximumEvaluations { get; init; } = 200_000;

    /// <summary>Digits the numerical result must be accurate to when more than double precision is wanted; zero means double precision.</summary>
    public int PrecisionDigits { get; init; }

    public int MaximumPrecisionDigits { get; init; } = 120;

    /// <summary>An explicit fixed-partition rule to use in place of adaptive quadrature.</summary>
    public FixedPartitionPlan? FixedPartition { get; init; }

    /// <summary>When true the numerical result is re-run at a tighter tolerance on a finer segmentation and compared.</summary>
    public bool VerifyNumerically { get; init; } = true;
}

public enum NumericalAgreement { NotChecked, Agrees, Disagrees, SingleEvaluation }

/// <summary>The outcome of re-running a numerical integral by an independent route.</summary>
public sealed record NumericalVerification(NumericalAgreement Agreement, double Reference, double Difference, string Route, string Note);

public sealed record NumericalSegmentReport(double Lower, double Upper, QuadratureOutcome Outcome);

/// <summary>
/// A numerical integral with everything needed to judge it: who computed it, what was asked for and what was achieved, the segmentation around known
/// singular points, how each run ended, and whether it is ordinary or improper. A lone value is never the whole result.
/// </summary>
public sealed record NumericalIntegralReport(
    double Value,
    string ProviderId,
    string Method,
    double RequestedTolerance,
    double AchievedError,
    QuadratureErrorKind ErrorKind,
    bool Converged,
    QuadratureTermination Termination,
    IntegralKind Kind,
    int RequestedDigits,
    int AchievedDigits,
    ImmutableArray<int> PrecisionAttempts,
    ImmutableArray<NumericalSegmentReport> Segments,
    NumericalVerification Verification,
    string? Diagnostic)
{
    public bool IsCertifiedEnclosure => Converged && ErrorKind == QuadratureErrorKind.Certified;
}

/// <summary>A definite integral result. <see cref="Status"/> is Exact only when the value came from the fundamental theorem with every hypothesis verified.</summary>
public sealed record DefiniteIntegralResult(
    CalculusStatus Status,
    DefiniteIntegralRequest Request,
    IntegralOrientation Orientation,
    IntegralKind Kind,
    IntegralConvergence Convergence,
    IntegralValueBasis Basis,
    ExpressionNode? ExactValue,
    NumericalIntegralReport? Numerical,
    ImmutableArray<IntegralSegment> Segments,
    ImmutableArray<IntegralSingularity> Singularities,
    AntiderivativeResult? Antiderivative,
    ImmutableArray<TheoremApplication> Theorems,
    ImmutableArray<CalculusRuleStep> Steps,
    string? Diagnostic = null,
    SubstitutionBounds? Substitution = null)
{
    public bool IsExact => Status == CalculusStatus.Exact && ExactValue is not null;

    /// <summary>True when the value rests on a fully established theorem, not on a sampled check of the antiderivative.</summary>
    public bool IsProven => IsExact && Basis is IntegralValueBasis.FundamentalTheorem or IntegralValueBasis.Degenerate;

    /// <summary>True when the integral is improper by its range or by an unbounded integrand but the request did not ask for improper treatment.</summary>
    public bool RequiresImproperRequest => Kind == IntegralKind.Improper && !Request.AllowImproper;

    public bool HasApproximation => Numerical is { Converged: true };

    /// <summary>The typed region for signed-area shading. Calculation authority stays here; the same result object feeds the Calculator and the Graph.</summary>
    public IntegralAreaRegion ToAreaRegion()
        => new(Request.Integrand, Request.Variable, Request.Lower, Request.Upper, Orientation, Kind, Status, Basis, ExactValue,
            HasApproximation ? Numerical!.Value : null, HasApproximation ? Numerical!.AchievedError : null, Segments, Singularities);

    /// <summary>The unevaluated exact object, for callers that keep it as an expression.</summary>
    public ExpressionNode ToExpression()
        => IsExact ? ExactValue! : new BoundExpression("integral", Request.Variable, Request.Integrand, Request.Lower, Request.Upper);
}

/// <summary>The bounds an explicit substitution u(x) carries the range to. The value itself is computed from the antiderivative in x, so these are for inspection.</summary>
public sealed record SubstitutionBounds(ExpressionNode Substitution, ExpressionNode Lower, ExpressionNode Upper, bool IsLinear, string Note);

/// <summary>
/// What Group B needs to shade a signed area: the integrand, the oriented range, the typed result and whether it is exact or approximate. Graphing reads this;
/// it does not recompute the integral.
/// </summary>
public sealed record IntegralAreaRegion(
    ExpressionNode Integrand,
    string Variable,
    ExpressionNode? Lower,
    ExpressionNode? Upper,
    IntegralOrientation Orientation,
    IntegralKind Kind,
    CalculusStatus Status,
    IntegralValueBasis Basis,
    ExpressionNode? ExactValue,
    double? ApproximateValue,
    double? ApproximateError,
    ImmutableArray<IntegralSegment> Segments,
    ImmutableArray<IntegralSingularity> Singularities);
