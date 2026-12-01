using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Graphing.Analysis;

internal static partial class GraphAnalysisOperations
{
    /// <summary>
    /// graphpoint(f, x, a). The kind of break comes from the exact continuity analyser and is mapped onto the graph's discontinuity kinds; the shape of
    /// the graph at a comes from the one-sided limits of the difference quotient (f(x) − f(a))/(x − a), which is the definition of the one-sided
    /// derivatives (the limits of f′ are not used, since f′ can fail to have a limit where the derivative exists); inflection is a change of the sign
    /// of f″ across a, read from its one-sided limits and, when both are 0, from the first nonzero derivative at a.
    /// </summary>
    private static SymbolicResult Point(FunctionExpression call)
    {
        var f = call.Arguments[0];
        var x = Name(call.Arguments[1], "variable");
        var a = call.Arguments[2];
        if (Ex.FreeSymbols(a).Count > 0) throw new GraphAnalysisRefusal(GraphAnalysisCodes.InvalidArgument, $"the point must be a number, not {Show(a)}");

        var continuity = ContinuityAnalyzer.AtPoint(f, x, a);
        var left = continuity.Limit.Left ?? OneSided(f, x, a, LimitDirection.FromLeft);
        var right = continuity.Limit.Right ?? OneSided(f, x, a, LimitDirection.FromRight);
        var exact = new List<bool> { continuity.Limit.IsExact || continuity.Kind != ContinuityKind.Undetermined, left.IsExact, right.IsExact };
        var notes = new List<string?> { continuity.Explanation };

        var kind = DiscontinuityKinds.FromContinuity(continuity);
        var kindName = continuity.Kind == ContinuityKind.OutsideDomain ? "outsidedomain" : DiscontinuityKinds.Label(kind);
        var value = continuity.FunctionValue is { Status: FunctionValueStatus.Defined, Value: { } v } ? Simplify(v) : Ex.Sym("undefined");
        var continuous = continuity.Kind is ContinuityKind.Continuous;
        var defined = continuity.FunctionValue?.Status == FunctionValueStatus.Defined;
        var twoSided = left.Outcome != LimitOutcome.OutsideDomain && right.Outcome != LimitOutcome.OutsideDomain;

        // Shape: one-sided derivatives from the difference quotient.
        var shape = "undecided";
        if (continuity.Kind == ContinuityKind.Undetermined) notes.Add("Continuity at the point was not decided, so neither the shape nor inflection is claimed.");
        else if (!defined) { shape = "nondifferentiable"; notes.Add("f is not defined at the point, so it has no derivative there."); }
        else if (!continuous && continuity.Kind is not (ContinuityKind.ContinuousFromLeft or ContinuityKind.ContinuousFromRight))
        { shape = "nondifferentiable"; notes.Add("f is not continuous at the point, so it has no derivative there."); }
        else
        {
            var quotient = Ex.Div(Ex.Sub(f, value), Ex.Sub(Ex.Sym(x), a));
            var dl = twoSided || left.Outcome != LimitOutcome.OutsideDomain ? OneSided(quotient, x, a, LimitDirection.FromLeft) : null;
            var dr = twoSided || right.Outcome != LimitOutcome.OutsideDomain ? OneSided(quotient, x, a, LimitDirection.FromRight) : null;
            if (dl is not null) exact.Add(dl.IsExact);
            if (dr is not null) exact.Add(dr.IsExact);
            if (!twoSided || !continuous)
            {
                // Only one side is defined, or f is continuous from one side only: report the one-sided derivative that exists.
                var side = continuity.Kind switch
                {
                    ContinuityKind.ContinuousFromLeft => dl,
                    ContinuityKind.ContinuousFromRight => dr,
                    _ => left.Outcome != LimitOutcome.OutsideDomain ? dl : dr,
                };
                shape = side?.Outcome switch
                {
                    LimitOutcome.Finite => "onesided",
                    LimitOutcome.PositiveInfinity or LimitOutcome.NegativeInfinity => "onesidedvertical",
                    _ => "undecided",
                };
                notes.Add($"Only the {(ReferenceEquals(side, dl) ? "left" : "right")} derivative is defined: {Show(LimitValue(side))}.");
            }
            else
            {
                shape = Shape(dl!, dr!);
                notes.Add($"One-sided derivatives: left {Show(LimitValue(dl))}, right {Show(LimitValue(dr))}.");
            }
        }

        // Inflection: a change in the sign of f'' across a, at a point where f is continuous.
        var inflection = "undecided";
        if (continuity.Kind == ContinuityKind.Undetermined) { }
        else if (!continuous || !twoSided) inflection = "noinflection";
        else
        {
            var second = D(D(f, x), x);
            if (Ex.TryRational(second, out var constant) && constant == Rational.Zero)
            {
                inflection = "noinflection";
                notes.Add("f″ is identically 0 near the point, so the concavity cannot change.");
            }
            else if (ConcavitySign(second, x, a, LimitDirection.FromLeft, exact) is { } l && ConcavitySign(second, x, a, LimitDirection.FromRight, exact) is { } r)
            {
                inflection = l != r && l != 0 && r != 0 ? "inflection" : "noinflection";
                notes.Add(l == 0 && r == 0 ? "f″ is 0 on both sides of the point, so the concavity does not change." : $"f″ has sign {Sign(l)} just left of the point and {Sign(r)} just right of it.");
            }
            else notes.Add("The sign of f″ on the two sides could not be decided, so inflection is not claimed either way.");
        }

        // Asymptote behaviour.
        int? leftInfinite = left.Outcome switch { LimitOutcome.PositiveInfinity => 1, LimitOutcome.NegativeInfinity => -1, _ => null };
        int? rightInfinite = right.Outcome switch { LimitOutcome.PositiveInfinity => 1, LimitOutcome.NegativeInfinity => -1, _ => null };
        if (leftInfinite is not null || rightInfinite is not null)
            notes.Add(leftInfinite is { } li && rightInfinite is { } ri
                ? li == ri
                    ? $"Vertical asymptote x = {Show(a)}, approached towards {(li > 0 ? "+∞" : "−∞")} from both sides (even behaviour)."
                    : $"Vertical asymptote x = {Show(a)}, approached towards opposite infinities from the two sides (odd behaviour): left {(li > 0 ? "+∞" : "−∞")}, right {(ri > 0 ? "+∞" : "−∞")}."
                : $"Vertical asymptote x = {Show(a)} from the {(leftInfinite is not null ? "left" : "right")} side only.");

        var status = exact.All(static e => e) && continuity.Kind != ContinuityKind.Undetermined && shape != "undecided" && inflection != "undecided" ? ApproximationStatus.Exact : ApproximationStatus.Unverified;
        var answer = Ex.Fn("vector", Ex.Sym(kindName), LimitValue(left), LimitValue(right), value, Ex.Sym(shape), Ex.Sym(inflection));
        notes.Insert(0, $"Read as vector(kind of break, left limit, right limit, f(a), shape, inflection). Kind of break: {kindName}.");
        return Report(PointName, answer, status, notes);
    }

    private static string Sign(int s) => s > 0 ? "+" : s < 0 ? "−" : "0";

    /// <summary>The shape of a graph at a point where f is continuous, from its two one-sided derivatives.</summary>
    private static string Shape(LimitResult left, LimitResult right)
    {
        static int? Infinite(LimitResult r) => r.Outcome switch { LimitOutcome.PositiveInfinity => 1, LimitOutcome.NegativeInfinity => -1, _ => null };
        var li = Infinite(left); var ri = Infinite(right);
        if (li is { } l && ri is { } r) return l == r ? "verticaltangent" : "cusp";
        if (left.Outcome == LimitOutcome.Finite && right.Outcome == LimitOutcome.Finite && left.Value is { } a && right.Value is { } b)
            return LimitEquality.SameValue(a, b) ? "smooth" : "corner";
        if ((li is not null && right.Outcome == LimitOutcome.Finite) || (ri is not null && left.Outcome == LimitOutcome.Finite)) return "corner";
        if (left.Outcome is LimitOutcome.Oscillatory or LimitOutcome.DoesNotExist || right.Outcome is LimitOutcome.Oscillatory or LimitOutcome.DoesNotExist) return "nondifferentiable";
        return "undecided";
    }

    /// <summary>
    /// The sign of f″ on one side of a, near a: the sign of the first one-sided limit of f″/(x − a)^j (j = 0, 1, …, 10) that is not 0, corrected by
    /// (−1)^j on the left where (x − a)^j has that sign. This needs no smoothness of f at a, unlike a higher-derivative test. Null when undecided.
    /// </summary>
    private static int? ConcavitySign(ExpressionNode second, string x, ExpressionNode a, LimitDirection side, List<bool> exact)
    {
        if (Normal(OnSide(second, x, a, side)) is var onSide && Ex.TryRational(onSide, out var zero) && zero == Rational.Zero) return 0;
        for (var j = 0; j <= 10; j++)
        {
            var quotient = j == 0 ? second : Ex.Div(second, Ex.Pow(Ex.Sub(Ex.Sym(x), a), j));
            var limit = OneSided(quotient, x, a, side);
            exact.Add(limit.IsExact);
            if (LimitSign(limit) is not { } sign) return null;
            if (sign == 0) continue;
            return side == LimitDirection.FromLeft && j % 2 == 1 ? -sign : sign;
        }
        return 0;
    }
}
