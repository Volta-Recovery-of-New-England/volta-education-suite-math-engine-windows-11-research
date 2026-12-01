using System.Numerics;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Acceleration;

/// <summary>An exact transformed value and the exact difference used as its error estimate.</summary>
public readonly record struct ExactTransformValue(Rational Value, Rational Estimate);

/// <summary>
/// The sequence transformations of <see cref="SequenceTransforms"/> carried out in exact rational arithmetic. Every transformation here is a rational
/// function of the partial sums, so on exact input the computed value is the transformation's value itself, with no rounding error: the only error left is
/// the transformation's own truncation error, which the estimate measures. Double precision, by contrast, loses digits wherever the weights grow, as in
/// Levin's transformation, whose binomial weights reach about 2ᵏ. The numbers grow with each step, so a computation whose numerator or denominator passes
/// <see cref="MaximumBits"/> bits stops with <see cref="ExactTooLargeException"/> and the caller keeps the double-precision result.
/// </summary>
public static class ExactTransforms
{
    /// <summary>The largest numerator or denominator allowed, in bits (about 79,000 decimal digits).</summary>
    public const int MaximumBits = 1 << 18;

    /// <summary>Aitken's Δ² on the last three terms, with the estimate taken as in <see cref="SequenceTransforms.Aitken"/>; null when Δ²s is zero.</summary>
    public static ExactTransformValue? Aitken(IReadOnlyList<Rational> s)
    {
        var n = s.Count - 1;
        if (AitkenAt(s, n) is not { } value) return null;
        var other = n >= 3 && AitkenAt(s, n - 1) is { } previous ? previous : s[n];
        return new(value, Abs(value - other));
    }

    private static Rational? AitkenAt(IReadOnlyList<Rational> s, int n)
    {
        var d = Check(s[n] - s[n - 1]);
        var dd = Check(s[n] - s[n - 1] - s[n - 1] + s[n - 2]);
        return dd == Rational.Zero ? null : Check(s[n] - d * d / dd);
    }

    /// <summary>The ε table, column by column, ended at the column before a zero difference, as in <see cref="SequenceTransforms.EpsilonTable"/>.</summary>
    public static List<Rational[]> EpsilonTable(IReadOnlyList<Rational> s)
    {
        var columns = new List<Rational[]> { s.ToArray() };
        var previous = Enumerable.Repeat(Rational.Zero, s.Count + 1).ToArray();
        var current = s.ToArray();
        for (var k = 1; k < s.Count; k++)
        {
            var next = new Rational[current.Length - 1];
            for (var j = 0; j < next.Length; j++)
            {
                var difference = Check(current[j + 1] - current[j]);
                if (difference == Rational.Zero) return columns;
                next[j] = Check(previous[j + 1] + Rational.One / difference);
            }
            previous = current;
            current = next;
            columns.Add(next);
        }
        return columns;
    }

    /// <summary>
    /// Wynn's ε entry in an even column from the last or first window, with the estimate of <see cref="SequenceTransforms.Wynn"/>; null when the exact
    /// table does not reach the column.
    /// </summary>
    public static ExactTransformValue? Wynn(IReadOnlyList<Rational> s, int column, bool lastWindow)
    {
        var table = EpsilonTable(s);
        if (column >= table.Count) return null;
        var entries = table[column];
        var index = lastWindow ? entries.Length - 1 : 0;
        Rational other;
        if (entries.Length >= 2) other = index == entries.Length - 1 ? entries[index - 1] : entries[index + 1];
        else
        {
            var back = table[column - 2];
            other = back[Math.Min(index + 1, back.Length - 1)];
        }
        return new(entries[index], Abs(entries[index] - other));
    }

    /// <summary>The highest even column the exact ε table reaches.</summary>
    public static int HighestEvenColumn(IReadOnlyList<Rational> s) => (EpsilonTable(s).Count - 1) / 2 * 2;

    /// <summary>Levin's transformation of the first <paramref name="count"/> partial sums and of one fewer, as in <see cref="SequenceTransforms.Levin"/>.</summary>
    public static ExactTransformValue? Levin(IReadOnlyList<Rational> s, LevinKind kind, int count)
    {
        if (LevinValue(s, kind, count) is not { } value) return null;
        return LevinValue(s, kind, count - 1) is { } shorter ? new(value, Abs(value - shorter)) : null;
    }

    private static Rational? LevinValue(IReadOnlyList<Rational> s, LevinKind kind, int count)
    {
        var k = count - 1;
        var numerator = Rational.Zero;
        var denominator = Rational.Zero;
        var binomial = BigInteger.One;
        var power = BigInteger.Pow(k + 1, Math.Max(k - 1, 0));
        for (var j = 0; j <= k; j++)
        {
            if (j > 0) binomial = binomial * (k - j + 1) / j;
            if (Omega(s, kind, j) is not { } omega || omega == Rational.Zero) return null;
            // ((j + 1)/(k + 1))^(k − 1); for k = 0 the exponent is −1, and the single weight cancels in the quotient anyway.
            var weight = k >= 1 ? new Rational(BigInteger.Pow(j + 1, k - 1), power) : Rational.One;
            var c = Check(new Rational(j % 2 == 0 ? binomial : -binomial, BigInteger.One) * weight / omega);
            numerator = Check(numerator + c * s[j]);
            denominator = Check(denominator + c);
        }
        return denominator == Rational.Zero ? null : Check(numerator / denominator);
    }

    private static Rational Term(IReadOnlyList<Rational> s, int j) => j == 0 ? s[0] : s[j] - s[j - 1];

    private static Rational? Omega(IReadOnlyList<Rational> s, LevinKind kind, int j)
    {
        switch (kind)
        {
            case LevinKind.U: return new Rational(j + 1, 1) * Term(s, j);
            case LevinKind.T: return Term(s, j);
            default:
                var a = Term(s, j);
                var b = Term(s, j + 1);
                return a == b ? null : Check(a * b / (a - b));
        }
    }

    /// <summary>The Euler transform Σ (−1)ᵏ 2^(−k−1) Δᵏa₀ and the size of its last term, as in <see cref="SequenceTransforms.EulerTransform"/>.</summary>
    public static ExactTransformValue Euler(IReadOnlyList<Rational> a)
    {
        var differences = a.ToArray();
        var sum = Rational.Zero;
        var last = Rational.Zero;
        var scale = new Rational(1, 2);
        for (var k = 0; k < a.Count; k++)
        {
            last = Check((k % 2 == 0 ? scale : -scale) * differences[0]);
            sum = Check(sum + last);
            scale = scale / new Rational(2, 1);
            for (var j = 0; j < differences.Length - 1 - k; j++) differences[j] = Check(differences[j + 1] - differences[j]);
        }
        return new(sum, Abs(last));
    }

    // ---- shared ------------------------------------------------------------------------------------------------------------------------------------

    internal static Rational Abs(Rational value) => value.Numerator.Sign < 0 ? -value : value;

    private static Rational Check(Rational value)
    {
        if (value.Numerator.GetBitLength() > MaximumBits || value.Denominator.GetBitLength() > MaximumBits) throw new ExactTooLargeException();
        return value;
    }

    /// <summary>log₁₀|value| for a nonzero rational, accurate to about 15 digits however large its parts are.</summary>
    internal static double Log10(Rational value) => BigInteger.Log10(BigInteger.Abs(value.Numerator)) - BigInteger.Log10(value.Denominator);

    /// <summary>
    /// The decimal nearest the rational with <paramref name="digits"/> significant digits (at most 28), or null when the value lies outside the range
    /// where a decimal keeps that many digits.
    /// </summary>
    internal static decimal? ToDecimal(Rational value, int digits)
    {
        if (value == Rational.Zero) return 0m;
        digits = Math.Clamp(digits, 1, 28);
        var exponent = (int)Math.Floor(Log10(value));
        var scale = digits - 1 - exponent;
        if (scale < 0 || scale > 28) return null;
        var scaled = value.Numerator * BigInteger.Pow(10, scale);
        var quotient = BigInteger.DivRem(BigInteger.Abs(scaled), value.Denominator, out var remainder);
        if (remainder * 2 >= value.Denominator) quotient += 1;
        if (quotient.GetBitLength() > 96) return null;
        var mask = (BigInteger.One << 32) - 1;
        return new decimal((int)(uint)(quotient & mask), (int)(uint)((quotient >> 32) & mask), (int)(uint)((quotient >> 64) & mask),
            value.Numerator.Sign < 0, (byte)scale);
    }
}

/// <summary>An exact computation outgrew <see cref="ExactTransforms.MaximumBits"/>.</summary>
public sealed class ExactTooLargeException() : Exception("The exact computation outgrew its size limit.");
