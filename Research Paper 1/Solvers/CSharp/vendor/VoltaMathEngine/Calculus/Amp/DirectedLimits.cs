using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Calculus.Amp;

internal enum LimitSide { Right, Left, TwoSided }

/// <summary>
/// Limits at a finite point and at −∞, reduced to the +∞ engine by an exact change of variable: x → −x for −∞, x → a ± 1/x for a one-sided limit at a.
/// Every decision the +∞ engine records applies to the substituted expression, and the substitution is noted at the head of the decision list.
/// A two-sided limit is the common value of the two one-sided limits; when they differ the result is a domain failure naming both.
/// </summary>
internal static class DirectedLimits
{
    internal static LimitResult AtMinusInfinity(XL e)
    {
        var substituted = XB.Substitute(e, n => n is XVar ? XB.Neg(XB.X) : null);
        return Tag(GruntzEngine.Compute(substituted), "x → −∞ computed as the +∞ limit after x ↦ −x");
    }

    internal static LimitResult AtPoint(XL e, Rational a, LimitSide side)
    {
        if (side == LimitSide.TwoSided)
        {
            var right = AtPoint(e, a, LimitSide.Right);
            var left = AtPoint(e, a, LimitSide.Left);
            if (right.Status != LimitStatus.Proven || left.Status != LimitStatus.Proven)
                return right.Status != LimitStatus.Proven ? right : left;
            if (right.Kind == left.Kind && (right.Kind == LimitValueKind.PositiveInfinity || right.Kind == LimitValueKind.NegativeInfinity || right.Value?.Key == left.Value?.Key))
                return right with { Decisions = [.. right.Decisions, "two-sided: both one-sided limits agree"] };
            return new(LimitStatus.DomainFailure, LimitValueKind.None, null, [], [.. right.Decisions, .. left.Decisions],
                AmpStatus.Formal, $"The one-sided limits differ: right {Describe(right)}, left {Describe(left)}.");
        }
        var sign = side == LimitSide.Right ? Rational.One : -Rational.One;
        var inverse = XB.Pow(XB.X, -Rational.One);
        var replacement = XB.Add(XB.C(a), XB.Mul(XB.C(sign), inverse));
        var substituted = XB.Substitute(e, n => n is XVar ? replacement : null);
        return Tag(GruntzEngine.Compute(substituted), $"x → {a}{(side == LimitSide.Right ? "+" : "−")} computed as the +∞ limit after x ↦ {a} {(sign > Rational.Zero ? "+" : "−")} 1/x");
    }

    private static string Describe(LimitResult r) => r.Kind switch
    {
        LimitValueKind.Finite => r.Value?.Key ?? "finite",
        LimitValueKind.PositiveInfinity => "+∞",
        LimitValueKind.NegativeInfinity => "−∞",
        _ => "undetermined",
    };

    private static LimitResult Tag(LimitResult r, string note) => r with { Decisions = [note, .. r.Decisions] };
}
