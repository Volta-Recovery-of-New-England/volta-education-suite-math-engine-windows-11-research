using System.Collections.Immutable;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Multivariable;

/// <summary>
/// Exact sign facts about a bound or a gap on an interval. A fact is proven or disproven only when the expression is simple enough to decide
/// exactly: constants, square roots of provable quantities, and polynomials of degree at most two over rational endpoints. Everything else is
/// unknown, never guessed.
/// </summary>
internal static class IntervalProof
{
    /// <summary>True when the expression is at least zero on the whole interval, false when it is negative somewhere on it, null when undecided.</summary>
    public static bool? NonNegative(ExpressionNode expression, string variable, Rational lower, Rational upper)
    {
        var e = Ex.SimplifyKeeping(expression, []);
        if (Ex.TryRational(e, out var constant)) return constant >= Rational.Zero;
        if (e is FunctionExpression { Name: "sqrt", Arguments.Length: 1 } root) return NonNegative(root.Arguments[0], variable, lower, upper) is true ? true : null;
        if (e is BinaryExpression { Operator: "*" } product && Ex.TryRational(product.Left, out var scale) && scale > Rational.Zero) return NonNegative(product.Right, variable, lower, upper);
        if (e is BinaryExpression { Operator: "+" } sum)
        {
            var left = NonNegative(sum.Left, variable, lower, upper);
            var right = NonNegative(sum.Right, variable, lower, upper);
            if (left is true && right is true) return true;
        }
        return Quadratic(e, variable, lower, upper);
    }

    private static bool? Quadratic(ExpressionNode e, string variable, Rational lower, Rational upper)
    {
        if (e.TraversePreOrder().OfType<SymbolExpression>().Any(s => s.Name != variable)) return null;
        if (!TryValue(e, variable, Rational.Zero, out var atZero) || !TryValue(e, variable, Rational.One, out var atOne) || !TryValue(e, variable, -Rational.One, out var atMinusOne)) return null;
        var two = new Rational(2, 1);
        var c0 = atZero;
        var c1 = (atOne - atMinusOne) / two;
        var c2 = (atOne + atMinusOne) / two - c0;
        var x = Ex.Sym(variable);
        var model = Ex.Add(Ex.Add(Ex.Rat(c0), Ex.Mul(Ex.Rat(c1), x)), Ex.Mul(Ex.Rat(c2), Ex.Mul(x, x)));
        if (RationalFunctionIdentity.IsIdenticallyZero(Ex.Sub(e, model)) is not true) return null;

        Rational At(Rational t) => c0 + c1 * t + c2 * t * t;
        var points = new List<Rational> { lower, upper };
        if (c2 > Rational.Zero)
        {
            var vertex = -c1 / (two * c2);
            if (vertex > lower && vertex < upper) points.Add(vertex);
        }
        return points.All(p => At(p) >= Rational.Zero);
    }

    private static bool TryValue(ExpressionNode e, string variable, Rational at, out Rational value)
        => Ex.TryRational(Ex.SimplifyKeeping(Ex.Substitute(e, variable, Ex.Rat(at)), []), out value);
}

/// <summary>The numeric extent of an iterated region, sampled so a theorem hypothesis about the region can be refuted by a witness.</summary>
internal static class RegionSampling
{
    private static bool TryCompile(ExpressionNode node, string[] names, out Func<double[], double> function)
    {
        if (names.Length == 0)
        {
            var ok = DoubleFunction.TryCompile(node, "0000", out var constant, out _);
            function = _ => constant!(0);
            return ok;
        }
        return DoubleFunction.TryCompileN(node, names, out function!);
    }

    public static List<double[]> Points(IReadOnlyList<IteratedLevel> levels, int perAxis)
    {
        var result = new List<double[]>();
        var names = levels.Select(static l => l.Variable).ToArray();
        void Walk(int index, double[] prefix)
        {
            if (index == levels.Count) { result.Add(prefix); return; }
            var prior = names.Take(index).ToArray();
            if (!TryCompile(levels[index].Lower, prior, out var lowerFunction) || !TryCompile(levels[index].Upper, prior, out var upperFunction)) return;
            var lower = lowerFunction(prefix);
            var upper = upperFunction(prefix);
            if (!double.IsFinite(lower) || !double.IsFinite(upper)) return;
            for (var k = 0; k < perAxis; k++)
            {
                var t = perAxis == 1 ? 0.5 : (k + 0.5) / perAxis;
                Walk(index + 1, [.. prefix, lower + (upper - lower) * t]);
            }
        }
        Walk(0, []);
        return result;
    }
}

/// <summary>Whether the bounds of an iterated region are well defined and ordered, decided exactly where possible.</summary>
internal static class RegionOrdering
{
    public sealed record Verdict(bool? Ordered, string Evidence);

    /// <summary>Checks every level: the bound expressions are defined on the earlier levels' ranges and the upper bound is never below the lower bound.</summary>
    public static Verdict Check(IReadOnlyList<IteratedLevel> levels)
    {
        var ranges = new Dictionary<string, (Rational Lower, Rational Upper)>(StringComparer.Ordinal);
        var unknown = new List<string>();
        for (var k = 0; k < levels.Count; k++)
        {
            var level = levels[k];
            var gap = Ex.SimplifyKeeping(Ex.Sub(level.Upper, level.Lower), []);
            var earlier = levels.Take(k).Select(static l => l.Variable).ToArray();
            var gapVariables = gap.TraversePreOrder().OfType<SymbolExpression>().Select(static s => s.Name).Where(n => earlier.Contains(n)).Distinct().ToArray();
            bool? gapOrdered;
            if (gapVariables.Length == 0) gapOrdered = Ex.TryRational(gap, out var value) ? value >= Rational.Zero : null;
            else if (gapVariables.Length == 1 && ranges.TryGetValue(gapVariables[0], out var range)) gapOrdered = IntervalProof.NonNegative(gap, gapVariables[0], range.Lower, range.Upper);
            else gapOrdered = null;
            if (gapOrdered is false) return new(false, "The upper bound of " + level.Variable + " is below its lower bound somewhere in the region.");
            if (gapOrdered is null) unknown.Add("the order of the bounds of " + level.Variable);

            foreach (var bound in new[] { level.Lower, level.Upper })
                if (!Defined(bound, earlier, ranges)) unknown.Add("that the bounds of " + level.Variable + " are defined");

            if (Ex.TryRational(level.Lower, out var lo) && Ex.TryRational(level.Upper, out var hi)) ranges[level.Variable] = (lo, hi);
        }
        return unknown.Count == 0
            ? new(true, "Every upper bound is proven not below its lower bound and every bound is defined on the region.")
            : new(null, "Not established: " + string.Join("; ", unknown.Distinct()) + ".");
    }

    private static bool Defined(ExpressionNode bound, string[] earlier, Dictionary<string, (Rational Lower, Rational Upper)> ranges)
    {
        switch (bound)
        {
            case SymbolExpression: return true;
            case UnaryExpression { Operator: "-" or "+" } unary: return Defined(unary.Operand, earlier, ranges);
            case BinaryExpression { Operator: "+" or "-" or "*" } binary: return Defined(binary.Left, earlier, ranges) && Defined(binary.Right, earlier, ranges);
            case BinaryExpression { Operator: "/" } division: return Ex.TryRational(division.Right, out var d) && d != Rational.Zero && Defined(division.Left, earlier, ranges);
            case BinaryExpression { Operator: "^" } power:
                return Ex.TryRational(power.Right, out var exponent) && exponent.Denominator == System.Numerics.BigInteger.One && exponent.Numerator.Sign >= 0 && Defined(power.Left, earlier, ranges);
            case FunctionExpression { Name: "sqrt", Arguments.Length: 1 } root:
            {
                var argument = Ex.SimplifyKeeping(root.Arguments[0], []);
                if (!Defined(argument, earlier, ranges)) return false;
                var variables = argument.TraversePreOrder().OfType<SymbolExpression>().Select(static s => s.Name).Where(n => n is not ("pi" or "e")).Distinct().ToArray();
                if (variables.Length == 0) return Ex.TryRational(argument, out var constant) && constant >= Rational.Zero;
                return variables.Length == 1 && ranges.TryGetValue(variables[0], out var range) && IntervalProof.NonNegative(argument, variables[0], range.Lower, range.Upper) is true;
            }
            default:
                return Ex.TryRational(bound, out _) || (bound is SymbolExpression { Name: "pi" });
        }
    }
}
