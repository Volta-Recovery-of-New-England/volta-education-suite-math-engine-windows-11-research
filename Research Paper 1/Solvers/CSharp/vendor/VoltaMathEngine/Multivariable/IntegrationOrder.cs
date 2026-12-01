using System.Collections.Immutable;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Multivariable;

public enum ReorderStatus { Reordered, Unsupported }

/// <summary>The same region and integrand written in another nesting order, as one or more pieces whose integrals add.</summary>
public sealed record ReorderedIntegral(ReorderStatus Status, IteratedIntegral Original, ImmutableArray<string> NewOrder, ImmutableArray<IteratedIntegral> Pieces, string? Diagnostic = null)
{
    public bool IsReordered => Status == ReorderStatus.Reordered && !Pieces.IsDefaultOrEmpty;
}

/// <summary>How closely a reordered integral covers the same region as the original, found by sampling membership across a bounding box.</summary>
public sealed record ReorderEquivalence(bool Equivalent, int PointsTested, int Mismatches, string? Note = null);

/// <summary>
/// Changes the order of integration where the region is simple enough to rewrite exactly: boxes in any dimension, and two-dimensional regions
/// whose bounds are affine in the outer variable. Anything else is reported as unsupported with the original preserved, never approximated.
/// </summary>
public static class IntegrationOrder
{
    public static ReorderedIntegral Reorder(IteratedIntegral integral, IReadOnlyList<string> newOrder)
    {
        ArgumentNullException.ThrowIfNull(integral);
        var order = newOrder.ToImmutableArray();
        if (order.Length != integral.Dimension || !order.OrderBy(static v => v, StringComparer.Ordinal).SequenceEqual(integral.Variables.OrderBy(static v => v, StringComparer.Ordinal), StringComparer.Ordinal))
            return Refuse(integral, order, "The new order must list every integration variable exactly once.");
        if (order.SequenceEqual(integral.Variables)) return new(ReorderStatus.Reordered, integral, order, [integral]);

        if (integral.IsRectangular)
        {
            var levels = order.Select(v => integral.Levels.First(l => l.Variable == v));
            return new(ReorderStatus.Reordered, integral, order, [new IteratedIntegral(integral.Integrand, [.. levels])]);
        }
        if (integral.Dimension == 2) return ReorderTwo(integral, order);
        return Refuse(integral, order, "Only boxes and two-dimensional regions with affine bounds can be reordered exactly.");
    }

    private static ReorderedIntegral Refuse(IteratedIntegral integral, ImmutableArray<string> order, string diagnostic)
        => new(ReorderStatus.Unsupported, integral, order, [], diagnostic);

    // y in [g1(x), g2(x)], x in [a, b]  ->  x in pieces of y
    private static ReorderedIntegral ReorderTwo(IteratedIntegral integral, ImmutableArray<string> order)
    {
        var (outer, inner) = (integral.Levels[0], integral.Levels[1]);
        var (x, y) = (outer.Variable, inner.Variable);
        if (Ex.Mentions(outer.Lower, y) || Ex.Mentions(outer.Upper, y) || Ex.Mentions(outer.Lower, x) || Ex.Mentions(outer.Upper, x))
            return Refuse(integral, order, "The outer bounds must be constants.");
        if (!Affine(inner.Lower, x, out var m1, out var c1) || !Affine(inner.Upper, x, out var m2, out var c2))
            return Refuse(integral, order, "The inner bounds must be affine in the outer variable; other bound shapes are not reordered.");
        var a = outer.Lower;
        var b = outer.Upper;
        if (!Numeric(a, out var aValue) || !Numeric(b, out var bValue) || !Numeric(m1, out var m1v) || !Numeric(c1, out var c1v) || !Numeric(m2, out var m2v) || !Numeric(c2, out var c2v))
            return Refuse(integral, order, "The bounds must be numeric constants to decide which constraint binds.");
        if (aValue > bValue) return Refuse(integral, order, "The outer bounds are reversed, so the orientation is not rewritten.");
        double G1(double t) => m1v * t + c1v;
        double G2(double t) => m2v * t + c2v;
        if (G1(aValue) > G2(aValue) + 1e-12 || G1(bValue) > G2(bValue) + 1e-12)
            return Refuse(integral, order, "The lower inner bound exceeds the upper one inside the outer range, so the region is not a signed simple region.");

        ExpressionNode At(ExpressionNode slope, ExpressionNode intercept, ExpressionNode t) => Ex.SimplifyKeeping(Ex.Add(Ex.Mul(slope, t), intercept), []);
        var corners = new (double Value, ExpressionNode Expression)[]
        {
            (G1(aValue), At(m1, c1, a)), (G2(aValue), At(m2, c2, a)), (G1(bValue), At(m1, c1, b)), (G2(bValue), At(m2, c2, b))
        };
        var distinct = new List<(double Value, ExpressionNode Expression)>();
        foreach (var corner in corners.OrderBy(static c => c.Value))
            if (distinct.Count == 0 || Math.Abs(corner.Value - distinct[^1].Value) > 1e-12 * Math.Max(1.0, Math.Abs(corner.Value))) distinct.Add(corner);
        if (distinct.Count < 2) return new(ReorderStatus.Reordered, integral, order, []);

        var pieces = new List<IteratedIntegral>();
        var yVar = Ex.Sym(y);
        for (var i = 0; i + 1 < distinct.Count; i++)
        {
            var mid = 0.5 * (distinct[i].Value + distinct[i + 1].Value);
            var lowers = new List<(double Value, ExpressionNode Expression)> { (aValue, a) };
            var uppers = new List<(double Value, ExpressionNode Expression)> { (bValue, b) };
            // g1(x) <= y  and  y <= g2(x)
            if (m1v > 0) uppers.Add(((mid - c1v) / m1v, Ex.SimplifyKeeping(Ex.Div(Ex.Sub(yVar, c1), m1), [])));
            else if (m1v < 0) lowers.Add(((mid - c1v) / m1v, Ex.SimplifyKeeping(Ex.Div(Ex.Sub(yVar, c1), m1), [])));
            else if (mid < c1v) continue;
            if (m2v > 0) lowers.Add(((mid - c2v) / m2v, Ex.SimplifyKeeping(Ex.Div(Ex.Sub(yVar, c2), m2), [])));
            else if (m2v < 0) uppers.Add(((mid - c2v) / m2v, Ex.SimplifyKeeping(Ex.Div(Ex.Sub(yVar, c2), m2), [])));
            else if (mid > c2v) continue;
            var lower = lowers.MaxBy(static l => l.Value);
            var upper = uppers.MinBy(static u => u.Value);
            if (upper.Value <= lower.Value) continue;
            pieces.Add(new IteratedIntegral(integral.Integrand,
            [
                new(y, distinct[i].Expression, distinct[i + 1].Expression),
                new(x, lower.Expression, upper.Expression)
            ]));
        }
        return new(ReorderStatus.Reordered, integral, order, [.. pieces]);
    }

    private static bool Numeric(ExpressionNode node, out double value)
    {
        value = 0;
        if (!DoubleFunction.TryCompile(node, "\u0000", out var f, out _)) return false;
        value = f(0);
        return double.IsFinite(value);
    }

    /// <summary>Reads g(x) = m x + c, checking by exact simplification that nothing else remains.</summary>
    private static bool Affine(ExpressionNode bound, string variable, out ExpressionNode slope, out ExpressionNode intercept)
    {
        var atZero = Ex.SimplifyKeeping(Ex.Substitute(bound, variable, Ex.Int(0)), []);
        var atOne = Ex.SimplifyKeeping(Ex.Substitute(bound, variable, Ex.Int(1)), []);
        intercept = atZero;
        slope = Ex.SimplifyKeeping(Ex.Sub(atOne, atZero), []);
        if (Ex.Mentions(slope, variable) || Ex.Mentions(intercept, variable)) return false;
        var rebuilt = Ex.Add(Ex.Mul(slope, Ex.Sym(variable)), intercept);
        if (Ex.IsZero(Ex.SimplifyKeeping(Ex.Sub(bound, rebuilt), []))) return true;
        // The simplifier may not collapse every affine form, so confirm at independent points.
        if (!DoubleFunction.TryCompileN(bound, [variable], out var original) || !DoubleFunction.TryCompileN(rebuilt, [variable], out var check)) return false;
        return new[] { -2.5, 0.37, 3.1, 11.0 }.All(t => Math.Abs(original([t]) - check([t])) <= 1e-9 * Math.Max(1.0, Math.Abs(original([t]))));
    }

    /// <summary>Whether the pieces cover exactly the original region: random points of a box are compared for membership in each.</summary>
    public static ReorderEquivalence CheckEquivalent(ReorderedIntegral reordered, int samples = 2000)
    {
        if (!reordered.IsReordered) return new(false, 0, 0, reordered.Diagnostic);
        var original = reordered.Original;
        var variables = original.Variables;
        var box = BoundingBox(original);
        if (box is null) return new(false, 0, 0, "The region has no finite bounding box.");
        var rng = new Random(20260416);
        var mismatches = 0;
        var tested = 0;
        var point = new double[variables.Length];
        for (var s = 0; s < samples; s++)
        {
            for (var i = 0; i < point.Length; i++) point[i] = box[i].Lower + (box[i].Upper - box[i].Lower) * rng.NextDouble();
            var inOriginal = Contains(original, point);
            var inPieces = reordered.Pieces.Count(p => Contains(p, point, variables));
            tested++;
            if (inPieces > 1 || (inOriginal ? inPieces != 1 : inPieces != 0)) mismatches++;
        }
        return new(mismatches == 0, tested, mismatches);
    }

    private static bool Contains(IteratedIntegral integral, double[] point, ImmutableArray<string>? canonical = null)
    {
        var names = integral.Variables;
        var values = new double[names.Length];
        var order = canonical ?? names;
        for (var i = 0; i < names.Length; i++) values[i] = point[order.IndexOf(names[i])];
        for (var k = 0; k < names.Length; k++)
        {
            var outer = names.Take(k).ToImmutableArray();
            Func<double[], double> lower, upper;
            if (outer.IsEmpty)
            {
                if (!DoubleFunction.TryCompile(integral.Levels[k].Lower, "\u0000", out var lc, out _) || !DoubleFunction.TryCompile(integral.Levels[k].Upper, "\u0000", out var uc, out _)) return false;
                (lower, upper) = (_ => lc(0), _ => uc(0));
            }
            else if (!DoubleFunction.TryCompileN(integral.Levels[k].Lower, outer, out lower) || !DoubleFunction.TryCompileN(integral.Levels[k].Upper, outer, out upper)) return false;
            var prefix = values.Take(k).ToArray();
            if (values[k] < lower(prefix) || values[k] > upper(prefix)) return false;
        }
        return true;
    }

    private static (double Lower, double Upper)[]? BoundingBox(IteratedIntegral integral)
    {
        var names = integral.Variables;
        var box = new (double Lower, double Upper)[names.Length];
        // Evaluate each bound over the corners of the outer boxes found so far; affine bounds attain their extremes there.
        for (var k = 0; k < names.Length; k++)
        {
            var outer = names.Take(k).ToImmutableArray();
            var lowerMin = double.PositiveInfinity;
            var upperMax = double.NegativeInfinity;
            foreach (var corner in Corners(box, k))
            {
                double lo, hi;
                if (outer.IsEmpty)
                {
                    if (!DoubleFunction.TryCompile(integral.Levels[k].Lower, "\u0000", out var lc, out _) || !DoubleFunction.TryCompile(integral.Levels[k].Upper, "\u0000", out var uc, out _)) return null;
                    (lo, hi) = (lc(0), uc(0));
                }
                else
                {
                    if (!DoubleFunction.TryCompileN(integral.Levels[k].Lower, outer, out var l) || !DoubleFunction.TryCompileN(integral.Levels[k].Upper, outer, out var u)) return null;
                    (lo, hi) = (l(corner), u(corner));
                }
                if (!double.IsFinite(lo) || !double.IsFinite(hi)) return null;
                lowerMin = Math.Min(lowerMin, lo);
                upperMax = Math.Max(upperMax, hi);
            }
            box[k] = (lowerMin, upperMax);
        }
        return box;
    }

    private static IEnumerable<double[]> Corners((double Lower, double Upper)[] box, int count)
    {
        for (var mask = 0; mask < (1 << count); mask++)
            yield return [.. Enumerable.Range(0, count).Select(i => (mask >> i & 1) == 0 ? box[i].Lower : box[i].Upper)];
    }
}
