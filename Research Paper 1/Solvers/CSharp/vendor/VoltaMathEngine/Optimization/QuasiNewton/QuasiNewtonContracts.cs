using System.Collections.Immutable;
using System.Globalization;

namespace VoltaMathEngine.Optimization.QuasiNewton;

/// <summary>The value and gradient of an objective at one point. An objective returns null where it has no finite value or gradient.</summary>
internal readonly record struct ObjectiveValue(double F, double[] G);

/// <summary>
/// How strong a quasi-Newton result is, strongest first. A result is never stronger than its weakest part, so combining parts takes the largest value.
/// <see cref="Numerical"/> is a stationarity test met in floating point; <see cref="Conditional"/> an exit that holds only if a further condition does
/// (a small step or a small decrease is not stationarity, and many skipped curvature pairs mean the line search did not deliver what it should);
/// <see cref="ResourceLimited"/> a budget ran out; <see cref="Unverified"/> the method failed to make progress; <see cref="Unsupported"/> the request
/// was refused before any solve.
/// </summary>
internal enum QuasiNewtonStatus { Numerical, Conditional, ResourceLimited, Unverified, Unsupported }

internal static class QuasiNewtonStatusRules
{
    /// <summary>The weakest of the parts. With no parts nothing was shown, which is the weakest status of all.</summary>
    internal static QuasiNewtonStatus Weakest(params QuasiNewtonStatus[] parts) => parts.Length == 0 ? QuasiNewtonStatus.Unsupported : parts.Max();

    internal static string Word(QuasiNewtonStatus status) => status switch
    {
        QuasiNewtonStatus.Numerical => "numerical",
        QuasiNewtonStatus.Conditional => "conditional",
        QuasiNewtonStatus.ResourceLimited => "resource-limited",
        QuasiNewtonStatus.Unverified => "unverified",
        _ => "unsupported",
    };
}

/// <summary>Machine-readable codes for refusals and gated routes.</summary>
internal static class QuasiNewtonCodes
{
    internal const string GradientRequired = "unsupported:gradient-required";
    internal const string InfeasibleBounds = "unsupported:infeasible-bounds";
    internal const string UnknownOption = "unsupported:unknown-option";
    internal const string InvalidOption = "unsupported:invalid-option";
    internal const string InvalidStart = "unsupported:invalid-start";
    internal const string Dimension = "unsupported:dimension";
    internal const string UnknownMethod = "unsupported:unknown-method";
}

/// <summary>Why a run stopped. Only the two stationarity tests are evidence that the point is first-order stationary.</summary>
internal enum StopReason
{
    /// <summary>‖∇f‖∞ ≤ τ_g, for an unconstrained run.</summary>
    GradientNorm,
    /// <summary>‖P(x − ∇f) − x‖∞ ≤ τ_g, for a bound-constrained run.</summary>
    ProjectedGradientNorm,
    /// <summary>The relative decrease of f over the window fell to τ_f.</summary>
    RelativeDecrease,
    /// <summary>The accepted step was at most τ_x relative to the point.</summary>
    SmallStep,
    IterationLimit,
    EvaluationLimit,
    /// <summary>The Wolfe search failed, and so did the one restart along −∇f.</summary>
    LineSearchFailure,
    /// <summary>The objective or its gradient was not finite where it had to be.</summary>
    NonFinite,
    /// <summary>The request was refused before any iteration.</summary>
    Refused,
}

internal static class StopReasons
{
    internal static bool IsStationary(StopReason reason) => reason is StopReason.GradientNorm or StopReason.ProjectedGradientNorm;

    internal static QuasiNewtonStatus Status(StopReason reason) => reason switch
    {
        StopReason.GradientNorm or StopReason.ProjectedGradientNorm => QuasiNewtonStatus.Numerical,
        StopReason.RelativeDecrease or StopReason.SmallStep => QuasiNewtonStatus.Conditional,
        StopReason.IterationLimit or StopReason.EvaluationLimit => QuasiNewtonStatus.ResourceLimited,
        StopReason.LineSearchFailure or StopReason.NonFinite => QuasiNewtonStatus.Unverified,
        _ => QuasiNewtonStatus.Unsupported,
    };

    internal static string Describe(StopReason reason) => reason switch
    {
        StopReason.GradientNorm => "gradient norm below tolerance",
        StopReason.ProjectedGradientNorm => "projected-gradient norm below tolerance",
        StopReason.RelativeDecrease => "relative decrease below tolerance",
        StopReason.SmallStep => "step below tolerance",
        StopReason.IterationLimit => "iteration limit",
        StopReason.EvaluationLimit => "evaluation limit",
        StopReason.LineSearchFailure => "line-search failure",
        StopReason.NonFinite => "non-finite value",
        _ => "refused",
    };
}

/// <summary>
/// Options shared by the quasi-Newton methods. Every value is reported with the result. τ_f and τ_x default to the unit roundoff, so those two exits
/// fire only when no further progress can be measured in double precision; the stationarity test is checked before them.
/// </summary>
internal sealed record QuasiNewtonOptions
{
    /// <summary>The number m of curvature pairs kept.</summary>
    internal int Memory { get; init; } = 10;
    /// <summary>A pair is admitted only when sᵀy &gt; ε‖s‖‖y‖.</summary>
    internal double CurvatureEpsilon { get; init; } = 1e-10;
    internal double C1 { get; init; } = 1e-4;
    internal double C2 { get; init; } = 0.9;
    /// <summary>τ_g: the stationarity test is ‖∇f‖∞ ≤ τ_g, or the projected-gradient mapping for a bounded run.</summary>
    internal double GradientTolerance { get; init; } = 1e-8;
    /// <summary>τ_f: the run stops when (f_{k−w} − f_k) / max(|f_{k−w}|, |f_k|) ≤ τ_f over the last w accepted steps.</summary>
    internal double DecreaseTolerance { get; init; } = 2.220446049250313e-16;
    /// <summary>w, the window of the decrease test.</summary>
    internal int DecreaseWindow { get; init; } = 5;
    /// <summary>τ_x: the run stops when ‖s‖∞ ≤ τ_x ‖x‖∞ for the accepted step s.</summary>
    internal double StepTolerance { get; init; } = 2.220446049250313e-16;
    internal int MaximumIterations { get; init; } = 10_000;
    internal int MaximumEvaluations { get; init; } = 50_000;
    /// <summary>The cap on evaluations inside one Wolfe search.</summary>
    internal int LineSearchEvaluations { get; init; } = 40;
    /// <summary>A run whose skipped pairs reach this fraction of the attempted updates is reported as conditional.</summary>
    internal double SkipFraction { get; init; } = 0.1;
    /// <summary>The dispatcher picks L-BFGS when the dimension exceeds this, full-memory BFGS otherwise. It cannot exceed the BFGS limit.</summary>
    internal int SwitchDimension { get; init; } = 100;
    /// <summary>Lower bounds; −∞ entries leave a coordinate free below. Null for an unconstrained problem.</summary>
    internal double[]? Lower { get; init; }
    /// <summary>Upper bounds; +∞ entries leave a coordinate free above.</summary>
    internal double[]? Upper { get; init; }
    /// <summary>Keep every iterate in the trace. Off by default, since it costs n numbers per iteration.</summary>
    internal bool RecordIterates { get; init; }

    internal bool Bounded => Lower is not null || Upper is not null;

    /// <summary>The first problem with the options, or null when they are all valid.</summary>
    internal string? Problem()
    {
        if (Memory < 1) return "the memory m must be at least 1";
        if (Memory > LimitedMemoryBfgs.MemoryLimit) return $"the memory m must be at most {LimitedMemoryBfgs.MemoryLimit.ToString("N0", CultureInfo.InvariantCulture)}";
        if (!(CurvatureEpsilon >= 0) || !double.IsFinite(CurvatureEpsilon)) return "the curvature threshold ε must be finite and nonnegative";
        if (!(C1 > 0 && C1 < C2 && C2 < 1)) return "the Wolfe constants need 0 < c1 < c2 < 1";
        if (!(GradientTolerance > 0) || !double.IsFinite(GradientTolerance)) return "the gradient tolerance must be positive and finite";
        if (!(DecreaseTolerance >= 0) || !double.IsFinite(DecreaseTolerance)) return "the decrease tolerance must be finite and nonnegative";
        if (!(StepTolerance >= 0) || !double.IsFinite(StepTolerance)) return "the step tolerance must be finite and nonnegative";
        if (DecreaseWindow < 1) return "the decrease window must be at least 1";
        if (MaximumIterations < 1 || MaximumEvaluations < 1 || LineSearchEvaluations < 1) return "the iteration and evaluation limits must be at least 1";
        if (!(SkipFraction > 0 && SkipFraction <= 1)) return "the skip fraction must lie in (0, 1]";
        if (SwitchDimension < 1 || SwitchDimension > LimitedMemoryBfgs.DenseLimit) return $"the switch dimension must lie between 1 and {LimitedMemoryBfgs.DenseLimit}, the largest problem BFGS accepts";
        return null;
    }

    /// <summary>The options as reported with a result.</summary>
    internal string Describe(string method)
    {
        static string N(double v) => v.ToString("G6", CultureInfo.InvariantCulture);
        var parts = new List<string>();
        if (method == LimitedMemoryBfgs.LimitedName || method == LimitedMemoryBfgs.BoundedName) parts.Add($"m = {Memory}");
        parts.Add($"ε = {N(CurvatureEpsilon)}");
        parts.Add($"c1 = {N(C1)}, c2 = {N(C2)} (strong Wolfe)");
        parts.Add($"τ_g = {N(GradientTolerance)}, τ_f = {N(DecreaseTolerance)} over {DecreaseWindow} steps, τ_x = {N(StepTolerance)}");
        parts.Add($"at most {MaximumIterations} iterations, {MaximumEvaluations} evaluations and {LineSearchEvaluations} per line search");
        return string.Join("; ", parts);
    }
}

/// <summary>What the run did, and why it stopped.</summary>
internal sealed record QuasiNewtonDiagnostics(StopReason Reason, double GradientNorm, int Iterations, int Evaluations, int SkippedPairs, int AdmittedPairs, int Restarts);

/// <summary>One accepted step: the iteration number, f and ‖∇f‖∞ after it, the step length, and the point when iterates are recorded.</summary>
internal sealed record QuasiNewtonIteration(int Iteration, double F, double GradientNorm, double StepLength, double[]? X);

/// <summary>
/// The result of a quasi-Newton run. <see cref="GradientNorm"/> is the raw ‖∇f‖∞; <see cref="ProjectedGradientNorm"/> is set only for a bounded run.
/// <see cref="Status"/> is the weakest of the stop reason's status and the curvature-pair status, never stronger than either.
/// </summary>
internal sealed record QuasiNewtonResult(
    string Method,
    QuasiNewtonStatus Status,
    string? Code,
    double[] X,
    double F,
    double[] Gradient,
    double GradientNorm,
    double? ProjectedGradientNorm,
    QuasiNewtonDiagnostics Diagnostics,
    int Memory,
    int HistoryCount,
    QuasiNewtonOptions Options,
    ImmutableArray<QuasiNewtonIteration> Trace,
    ImmutableArray<string> Notes,
    string Detail)
{
    /// <summary>True only for a stop by the stationarity test of the method's mode.</summary>
    internal bool Converged => StopReasons.IsStationary(Diagnostics.Reason);

    internal static QuasiNewtonResult Refusal(string method, string code, string detail, QuasiNewtonOptions options, double[]? x = null, IEnumerable<string>? notes = null) =>
        new(method, QuasiNewtonStatus.Unsupported, code, x ?? [], double.NaN, [], double.NaN, null, new(StopReason.Refused, double.NaN, 0, 0, 0, 0, 0),
            options.Memory, 0, options, [], [.. notes ?? []], detail);
}
