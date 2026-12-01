using System.Numerics;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Graphing;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Numerics;

/// <summary>
/// Single-variable sums and products: <c>summation(term, n, from, to)</c> and <c>product(term, n, from, to)</c>. Finite ranges are added or multiplied
/// term by term, exactly while the range is short. An infinite upper limit on a sum is followed until the terms vanish, or estimated from the
/// partial sums when they settle slowly. Bounds that are not numbers still belong to the symbolic sequence provider.
/// </summary>
public sealed partial class NumericalEvaluator
{
    public const int MaximumSeriesTerms = 200000;
    private const int ExactSeriesTerms = 2000;
    private const int SlowSeriesTerms = 40000;

    /// <summary>The number a finite or convergent infinite sum or product is worth, or false when its limits are not plain numbers.</summary>
    private static bool TryEvaluateSeries(BoundExpression bound, PrecisionSettings precision, EvaluationContext context, out NumericValue value)
    {
        value = default!;
        if (bound.BinderKind is not ("summation" or "product") || bound.Lower is null || bound.Upper is null) return false;
        var product = bound.BinderKind == "product";
        var infinite = bound.Upper is SymbolExpression { Name: var name } && name.ToLowerInvariant() is "inf" or "infinity" or "oo";
        long first;
        long last = 0;
        try
        {
            if (!TryWhole(EvaluateNode(bound.Lower, precision, context), out first)) throw new UndefinedEvaluationException("The first index of a sum or product must be a whole number.");
            if (!infinite && !TryWhole(EvaluateNode(bound.Upper, precision, context), out last)) throw new UndefinedEvaluationException("The last index of a sum or product must be a whole number.");
        }
        catch (Exception error) when (error is NotSupportedException or ArgumentException) { return false; }

        if (infinite)
        {
            value = NumericValue.Approximate(product ? InfiniteProduct(bound, first, precision, context) : InfiniteSum(SeriesTerm(bound, precision, context), first, "sum"));
            return true;
        }

        var count = last - first + 1;
        if (count > MaximumSeriesTerms) throw new UndefinedEvaluationException($"A sum or product may have at most {MaximumSeriesTerms} terms.");
        if (count <= 0) { value = NumericValue.Integer(product ? 1 : 0); return true; }
        if (count > ExactSeriesTerms)
        {
            var term = SeriesTerm(bound, precision, context);
            double total = product ? 1 : 0, carry = 0;
            for (var k = first; k <= last; k++)
            {
                var next = term(k);
                if (product) total *= next;
                else
                {
                    var adjusted = next - carry;
                    var sum = total + adjusted;
                    carry = sum - total - adjusted;
                    total = sum;
                }
            }
            value = NumericValue.Approximate(total);
            return true;
        }

        var exact = NumericValue.Integer(product ? 1 : 0);
        for (var k = first; k <= last; k++) exact = Apply(product ? "*" : "+", exact, TermValue(bound, k, precision, context), context);
        value = exact;
        return true;
    }

    private static NumericValue TermValue(BoundExpression bound, long index, PrecisionSettings precision, EvaluationContext context)
    {
        var substituted = SubstitutionService.Apply(bound.Body, [new(bound.BinderName, LiteralExpression.Integer(index))]);
        return substituted.Expression is null
            ? throw new UndefinedEvaluationException(substituted.Diagnostic ?? "The term could not be written for this index.")
            : EvaluateNode(substituted.Expression, precision, context);
    }

    private static Func<long, double> SeriesTerm(BoundExpression bound, PrecisionSettings precision, EvaluationContext context)
    {
        var compiled = Graph3DFastEvaluator.Compile(bound.Body, bound.BinderName);
        return index =>
        {
            if (compiled is not null && compiled([index]) is var fast && double.IsFinite(fast)) return fast;
            var value = TermValue(bound, index, precision, context);
            return value.Kind == NumericKind.Complex ? throw new UndefinedEvaluationException("A term of a real sum must be real.") : value.ToDouble();
        };
    }

    /// <summary>
    /// An infinite product is the exponential of the sum of the logarithms of its factors, which converges exactly when the product converges to a
    /// non-zero value. A zero factor makes the product zero; negative factors (finitely many, or the product diverges) flip the sign.
    /// </summary>
    private static double InfiniteProduct(BoundExpression bound, long first, PrecisionSettings precision, EvaluationContext context)
    {
        var factor = SeriesTerm(bound, precision, context);
        var negative = false;
        var zero = false;
        var logarithms = InfiniteSum(k =>
        {
            var f = factor(k);
            if (!double.IsFinite(f)) return double.NaN;
            if (f == 0) { zero = true; return 0; }
            if (f < 0) { negative = !negative; f = -f; }
            return Math.Abs(f - 1) < 0.5 ? Log1P(f - 1) : Math.Log(f);
        }, first, "product");
        if (zero) return 0;
        var result = Math.Exp(logarithms);
        if (!double.IsFinite(result)) throw new UndefinedEvaluationException("The product grows without bound.");
        return negative ? -result : result;
    }

    private static double InfiniteSum(Func<long, double> term, long first, string what)
    {
        var checkpoints = new[] { SlowSeriesTerms / 64, SlowSeriesTerms / 32, SlowSeriesTerms / 16, SlowSeriesTerms / 8, SlowSeriesTerms / 4, SlowSeriesTerms / 2, SlowSeriesTerms };
        var partial = new double[checkpoints.Length];
        double total = 0, carry = 0;
        var quiet = 0;
        var next = 0;
        for (var i = 1; i <= SlowSeriesTerms; i++)
        {
            var current = term(first + i - 1);
            if (!double.IsFinite(current)) throw new UndefinedEvaluationException($"A term of the {what} is undefined, so it has no value.");
            var adjusted = current - carry;
            var sum = total + adjusted;
            carry = sum - total - adjusted;
            total = sum;
            if (Math.Abs(total) > 1e150) throw new UndefinedEvaluationException($"The {what} diverges.");
            quiet = Math.Abs(current) <= 1e-17 * Math.Max(1, Math.Abs(total)) ? quiet + 1 : 0;
            if (quiet >= 12 && i > 12) return total;
            if (next < checkpoints.Length && i == checkpoints[next]) partial[next++] = total;
        }

        var low = Extrapolate(partial[^4], partial[^3], partial[^2]);
        var high = Extrapolate(partial[^3], partial[^2], partial[^1]);
        if (low is null || high is null || Math.Abs(low.Value - high.Value) > 1e-6 * Math.Max(1, Math.Abs(high.Value)))
            throw new UndefinedEvaluationException($"The {what} does not settle within the first {SlowSeriesTerms} terms; it may diverge.");
        // One Aitken step removes only the leading power of the tail. A power-law tail has further powers (n^-s, n^-s-1, ...), and each is a
        // geometric component across the doubling checkpoints, so the epsilon algorithm on all seven removes three of them.
        var refined = Epsilon(partial);
        var check = Epsilon(partial[1..]);
        return refined is { } r && check is { } c && double.IsFinite(r) && Math.Abs(r - c) <= Math.Max(Math.Abs(low.Value - high.Value), 1e-12 * Math.Abs(r)) * 4
            ? r : high.Value;
    }

    /// <summary>Wynn's epsilon algorithm: the highest even column built from the partial sums, or null if a difference vanishes.</summary>
    private static double? Epsilon(double[] sums)
    {
        var n = sums.Length;
        var previous = new double[n + 1];
        var current = (double[])sums.Clone();
        double? best = null;
        for (var column = 1; column < n; column++)
        {
            var next = new double[n - column];
            for (var j = 0; j < next.Length; j++)
            {
                var difference = current[j + 1] - current[j];
                if (difference == 0) return column % 2 == 1 ? current[j + 1] : best;
                next[j] = previous[j + 1] + 1 / difference;
            }
            previous = current;
            current = next;
            if (column % 2 == 0) best = current[^1];
        }
        return best;
    }

    /// <summary>Aitken's estimate from partial sums at n, 2n and 4n terms; it is exact for a tail that shrinks by a constant ratio and handles power-law tails by the same step.</summary>
    private static double? Extrapolate(double s1, double s2, double s3)
    {
        var d1 = s2 - s1;
        var d2 = s3 - s2;
        if (d1 == 0 || d2 == 0) return d2 == 0 ? s3 : null;
        var ratio = d2 / d1;
        return Math.Abs(ratio) >= 0.95 ? null : s3 + d2 * ratio / (1 - ratio);
    }

    private static bool TryWhole(NumericValue value, out long whole)
    {
        whole = 0;
        switch (value.Kind)
        {
            case NumericKind.Integer when BigInteger.Abs(value.IntegerValue) <= long.MaxValue / 4:
                whole = (long)value.IntegerValue;
                return true;
            case NumericKind.Approximate or NumericKind.Rational when value.ToDouble() is var real && Math.Abs(real) < long.MaxValue / 4d && real == Math.Floor(real):
                whole = (long)real;
                return true;
            default:
                return false;
        }
    }
}
