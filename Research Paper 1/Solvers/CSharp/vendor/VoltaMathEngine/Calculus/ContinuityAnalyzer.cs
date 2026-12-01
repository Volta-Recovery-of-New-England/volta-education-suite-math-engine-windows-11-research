using System.Collections.Immutable;
using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Calculus;

public enum ContinuityKind
{
    Continuous,
    ContinuousFromLeft,
    ContinuousFromRight,
    Removable,
    Jump,
    Infinite,
    Oscillatory,
    /// <summary>The expression is not defined on either side of the point, so continuity there is not a question the expression can answer.</summary>
    OutsideDomain,
    /// <summary>The expression is defined on one side only and does not match the function value there.</summary>
    OneSidedDiscontinuity,
    Undetermined
}

/// <summary>Continuity at one point, with the limit, the function value and the classification kept as separate facts.</summary>
public sealed record ContinuityResult(ExpressionNode Point, ContinuityKind Kind, LimitResult Limit, FunctionValue? FunctionValue, string Explanation)
{
    public bool IsContinuous => Kind == ContinuityKind.Continuous;
}

public enum IntervalContinuityStatus { Continuous, HasDiscontinuity, Undetermined }

/// <summary>Continuity over an interval: the discontinuities found, and whether the search for them was complete.</summary>
public sealed record IntervalContinuityResult(CalculusInterval Interval, IntervalContinuityStatus Status, ImmutableArray<ContinuityResult> Candidates,
    ImmutableArray<ContinuityResult> Discontinuities, SingularityReport Singularities, ImmutableArray<TheoremPrerequisite> Prerequisites)
{
    public bool IsVerifiedContinuous => Status == IntervalContinuityStatus.Continuous;
}

/// <summary>
/// Classifies continuity at a point (removable, jump, infinite, oscillatory) and over an interval. A function is called continuous on an interval
/// only when the singularity search was complete and every candidate in the interval was shown to be a point of continuity.
/// </summary>
public static class ContinuityAnalyzer
{
    public static ContinuityResult AtPoint(ExpressionNode expression, string variable, ExpressionNode point)
    {
        ArgumentNullException.ThrowIfNull(expression);
        ArgumentNullException.ThrowIfNull(point);
        var limit = CalculusLimits.Evaluate(LimitRequest.At(expression, variable, point));
        var value = limit.FunctionValue;
        ContinuityResult Make(ContinuityKind kind, string explanation) => new(point, kind, limit, value, explanation);

        if (limit.Outcome == LimitOutcome.Unknown) return Make(ContinuityKind.Undetermined, "The limit at the point was not decided: " + limit.Diagnostic);
        if (value is null || value.Status == FunctionValueStatus.Unknown) return Make(ContinuityKind.Undetermined, "The value at the point was not decided: " + value?.Reason);

        switch (limit.Outcome)
        {
            case LimitOutcome.Finite:
                if (value.Status == FunctionValueStatus.Undefined) return Make(ContinuityKind.Removable, "The limit exists but the expression is undefined at the point: a removable hole.");
                return LimitEquality.SameValue(limit.Value!, value.Value!)
                    ? Make(ContinuityKind.Continuous, "The function is defined at the point, the limit exists, and they are equal.")
                    : Make(ContinuityKind.Removable, "The limit exists but differs from the function value: a removable discontinuity.");
            case LimitOutcome.PositiveInfinity or LimitOutcome.NegativeInfinity:
                return Make(ContinuityKind.Infinite, "The expression grows without bound at the point.");
            case LimitOutcome.Oscillatory:
                return Make(ContinuityKind.Oscillatory, "The expression oscillates without settling at the point.");
            case LimitOutcome.OutsideDomain:
                return Make(ContinuityKind.OutsideDomain, "The expression is undefined on both sides of the point.");
        }

        var left = limit.Left;
        var right = limit.Right;
        if (left is null || right is null) return Make(ContinuityKind.Undetermined, "The one-sided limits are not available.");
        if (left.Outcome is LimitOutcome.PositiveInfinity or LimitOutcome.NegativeInfinity || right.Outcome is LimitOutcome.PositiveInfinity or LimitOutcome.NegativeInfinity)
            return Make(ContinuityKind.Infinite, "At least one side grows without bound at the point.");
        if (left.Outcome == LimitOutcome.Oscillatory || right.Outcome == LimitOutcome.Oscillatory)
            return Make(ContinuityKind.Oscillatory, "At least one side oscillates at the point.");

        var leftMatches = SideMatches(left, value);
        var rightMatches = SideMatches(right, value);
        if (left.Outcome == LimitOutcome.OutsideDomain || right.Outcome == LimitOutcome.OutsideDomain)
        {
            if (rightMatches) return Make(ContinuityKind.ContinuousFromRight, "The expression is defined only to the right of the point and the right limit equals the value there.");
            if (leftMatches) return Make(ContinuityKind.ContinuousFromLeft, "The expression is defined only to the left of the point and the left limit equals the value there.");
            return Make(ContinuityKind.OneSidedDiscontinuity, "The expression is defined on one side only and its limit there does not equal the value at the point.");
        }
        if (left.Outcome == LimitOutcome.Finite && right.Outcome == LimitOutcome.Finite)
        {
            if (rightMatches) return Make(ContinuityKind.ContinuousFromRight, "A jump: the one-sided limits differ, and the value equals the right limit.");
            if (leftMatches) return Make(ContinuityKind.ContinuousFromLeft, "A jump: the one-sided limits differ, and the value equals the left limit.");
            return Make(ContinuityKind.Jump, "A jump: the one-sided limits are finite and different.");
        }
        return Make(ContinuityKind.Undetermined, "The one-sided limits could not be compared.");
    }

    private static bool SideMatches(LimitResult side, FunctionValue value)
        => side.Outcome == LimitOutcome.Finite && value.Status == FunctionValueStatus.Defined && LimitEquality.SameValue(side.Value!, value.Value!);

    /// <summary>
    /// Continuity on an interval. Candidates are the singularities inside the interval and, for closed ends, the endpoints. The interval is reported
    /// continuous only when the search was complete and every candidate is continuous (one-sided at an end of the interval).
    /// </summary>
    public static IntervalContinuityResult OnInterval(ExpressionNode expression, string variable, CalculusInterval interval)
    {
        ArgumentNullException.ThrowIfNull(expression);
        ArgumentNullException.ThrowIfNull(interval);
        var report = SingularityAnalyzer.Find(expression, variable, interval);
        var candidates = new List<ContinuityResult>();
        var points = report.Points.Select(static p => p.Point).ToList();
        if (interval.Lower is { } lower && interval.LowerClosed && !points.Any(p => p.Equals(lower))) points.Add(lower);
        if (interval.Upper is { } upper && interval.UpperClosed && !points.Any(p => p.Equals(upper))) points.Add(upper);

        foreach (var point in points)
        {
            var result = AtPoint(expression, variable, point);
            var isLowerEnd = interval.Lower is { } lo && lo.Equals(point);
            var isUpperEnd = interval.Upper is { } hi && hi.Equals(point);
            if (isLowerEnd && interval.LowerClosed && result.Kind == ContinuityKind.ContinuousFromRight) result = result with { Kind = ContinuityKind.Continuous };
            if (isUpperEnd && interval.UpperClosed && result.Kind == ContinuityKind.ContinuousFromLeft) result = result with { Kind = ContinuityKind.Continuous };
            candidates.Add(result);
        }

        var discontinuities = candidates.Where(static c => c.Kind is not ContinuityKind.Continuous and not ContinuityKind.Undetermined).ToImmutableArray();
        var undetermined = candidates.Any(static c => c.Kind == ContinuityKind.Undetermined);

        var interiorSample = interval.Interior();
        var sampleDefined = DoubleFunction.TryCompile(expression, variable, out var f, out _) && double.IsFinite(f(interiorSample));
        var prerequisites = ImmutableArray.CreateBuilder<TheoremPrerequisite>();
        var verified = discontinuities.IsEmpty && !undetermined && report.IsComplete && sampleDefined;
        prerequisites.Add(new("Every point where the expression could fail to be continuous was found", report.IsComplete ? PrerequisiteStatus.Verified : PrerequisiteStatus.Unknown,
            report.IsComplete ? "The singularity search is complete." : string.Join(" ", report.Notes)));
        prerequisites.Add(new("The expression is continuous at every candidate point in the interval",
            !discontinuities.IsEmpty ? PrerequisiteStatus.Disproven : undetermined ? PrerequisiteStatus.Unknown : PrerequisiteStatus.Verified,
            !discontinuities.IsEmpty ? discontinuities[0].Explanation : string.Empty));

        var status = !discontinuities.IsEmpty ? IntervalContinuityStatus.HasDiscontinuity : verified ? IntervalContinuityStatus.Continuous : IntervalContinuityStatus.Undetermined;
        return new(interval, status, [.. candidates], discontinuities, report, prerequisites.ToImmutable());
    }
}
