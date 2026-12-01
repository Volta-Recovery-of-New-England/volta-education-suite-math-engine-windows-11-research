using VoltaMathEngine.Calculus;

namespace VoltaMathEngine.Graphing;

/// <summary>
/// Maps the exact continuity analyser's classification onto the graph's discontinuity kinds, so a marker drawn on the graph and the calculator's
/// continuity answer name the same thing. Removable is a hole, a finite pair of different one-sided limits is a jump, an unbounded side is infinite,
/// a side without a limit that keeps oscillating is oscillatory, and a point defined on one side only is an endpoint.
/// </summary>
public static class DiscontinuityKinds
{
    /// <summary>The graph's kind for a continuity result, or null when the function is continuous at the point.</summary>
    public static DiscontinuityKind? FromContinuity(ContinuityResult result)
    {
        ArgumentNullException.ThrowIfNull(result);
        var left = result.Limit.Left?.Outcome;
        var right = result.Limit.Right?.Outcome;
        var oneSided = left == LimitOutcome.OutsideDomain || right == LimitOutcome.OutsideDomain;
        return result.Kind switch
        {
            ContinuityKind.Continuous => null,
            ContinuityKind.Removable => DiscontinuityKind.Hole,
            ContinuityKind.Jump => DiscontinuityKind.Jump,
            ContinuityKind.Infinite => DiscontinuityKind.Infinite,
            ContinuityKind.Oscillatory => DiscontinuityKind.Oscillatory,
            // Continuous from one side: an endpoint of the domain when the other side is undefined, otherwise a jump whose value sits on one side.
            ContinuityKind.ContinuousFromLeft or ContinuityKind.ContinuousFromRight => oneSided ? DiscontinuityKind.Endpoint : DiscontinuityKind.Jump,
            ContinuityKind.OneSidedDiscontinuity => DiscontinuityKind.Endpoint,
            _ => DiscontinuityKind.Unresolved,
        };
    }

    /// <summary>The lower-case word used for a kind in calculator answers; "continuous" when there is no break.</summary>
    public static string Label(DiscontinuityKind? kind) => kind switch
    {
        null => "continuous",
        DiscontinuityKind.Hole => "removable",
        DiscontinuityKind.Jump => "jump",
        DiscontinuityKind.Infinite => "infinite",
        DiscontinuityKind.Endpoint => "endpoint",
        DiscontinuityKind.Oscillatory => "oscillatory",
        _ => "unresolved",
    };
}
