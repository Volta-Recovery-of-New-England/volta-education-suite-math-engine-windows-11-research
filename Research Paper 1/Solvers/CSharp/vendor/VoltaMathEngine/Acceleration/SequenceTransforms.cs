using System.Collections.Immutable;
using System.Globalization;

namespace VoltaMathEngine.Acceleration;

/// <summary>How a sequence approaches its limit, read from the ratios rₙ = Δsₙ/Δsₙ₋₁ of its last terms.</summary>
public enum ConvergenceClass
{
    /// <summary>Too few terms, or the differences vanish, so nothing can be read.</summary>
    Undetermined,
    /// <summary>rₙ tends to a ρ with 0 &lt; ρ &lt; 1: geometric convergence from one side.</summary>
    Linear,
    /// <summary>rₙ tends to a ρ with −1 ≤ ρ &lt; 0: the terms alternate in sign.</summary>
    Alternating,
    /// <summary>rₙ tends to 1: the error shrinks like a power of n, which Aitken and the ε algorithm do not accelerate.</summary>
    Logarithmic,
    /// <summary>|rₙ| tends to a value above 1: the differences grow and there is no limit.</summary>
    Divergent,
}

/// <summary>The class, the last ratio and the extrapolated limit of the ratios it was read from.</summary>
public sealed record SequenceClassification(ConvergenceClass Class, double LastRatio, double LimitRatio, string Reason);

/// <summary>A transformed value with its error estimate, the class of the input, and the reason when the transformation was not applied.</summary>
/// <param name="Value">The accelerated value, or the last input value when <see cref="Accelerated"/> is false.</param>
/// <param name="ErrorEstimate">The difference between the last two accelerated values. It is an estimate, not a bound.</param>
/// <param name="Accelerated">False when the input was returned unchanged.</param>
/// <param name="Window">Which terms the value was built from, as "s_i … s_j" with zero-based indices.</param>
/// <param name="Reference">A value computed for comparison when the transformation is not expected to help (the ε value of a logarithmic sequence).</param>
public sealed record TransformResult(
    double Value,
    double ErrorEstimate,
    bool Accelerated,
    SequenceClassification Classification,
    string Window,
    double Reference,
    string? Refusal,
    string Message);

/// <summary>The kind of remainder estimate in Levin's transformation.</summary>
public enum LevinKind
{
    /// <summary>ωₙ = (n + 1) aₙ: for logarithmic convergence.</summary>
    U,
    /// <summary>ωₙ = aₙ: for alternating series.</summary>
    T,
    /// <summary>ωₙ = aₙaₙ₊₁/(aₙ − aₙ₊₁): for both, at the cost of one term.</summary>
    V,
}

/// <summary>
/// Sequence transformations on a list of partial sums s₀, s₁, …, sₙ: Aitken's Δ², Wynn's ε algorithm (whose even columns are Shanks transforms and equal
/// Padé approximants on power series partial sums), Levin's u, t and v transformations with β = 1, and the Euler transform of an alternating series. A
/// sequence that diverges is refused; a logarithmic one is not accelerated by Aitken or ε, so those return the input with the reason. The error figure is
/// the difference between the last two accelerated values, which is an estimate and can be far too small.
/// </summary>
public static class SequenceTransforms
{
    /// <summary>The fewest partial sums any transformation here accepts.</summary>
    public const int MinimumTerms = 3;

    /// <summary>
    /// Reads the class from the last four partial sums. The ratio rₙ is extrapolated to its limit by rₙ + (n − 1)(rₙ − rₙ₋₁), which is exact for
    /// rₙ = ρ − c/n, so a logarithmic sequence such as Σ 1/k² (rₙ ≈ 1 − 2/n) is told apart from a linear one with ρ close to 1.
    /// </summary>
    public static SequenceClassification Classify(IReadOnlyList<double> s)
    {
        if (s.Count < 4) return new(ConvergenceClass.Undetermined, double.NaN, double.NaN, "Classifying needs at least four partial sums.");
        var n = s.Count - 1;
        var d1 = s[n] - s[n - 1];
        var d2 = s[n - 1] - s[n - 2];
        var d3 = s[n - 2] - s[n - 3];
        if (d1 == 0 && d2 == 0)
            return new(ConvergenceClass.Undetermined, double.NaN, double.NaN, "The last differences are zero, so the sequence has already reached its value.");
        if (d2 == 0 || d3 == 0)
            return new(ConvergenceClass.Undetermined, double.NaN, double.NaN, "A difference of zero inside the window leaves the ratios undefined.");
        var r = d1 / d2;
        var rPrevious = d2 / d3;
        var limit = r + (n - 1) * (r - rPrevious);
        // A drift that would carry the ratio across 1 is not evidence of a limit beyond it; the measured ratio decides then.
        if (Math.Abs(r) > 1 + 1e-9 && Math.Abs(rPrevious) > 1 + 1e-9)
            return new(ConvergenceClass.Divergent, r, limit, $"The last ratios Δsₙ/Δsₙ₋₁ are {G(rPrevious)} and {G(r)}, above 1 in size, so the differences grow.");
        if (r < 0)
            return new(ConvergenceClass.Alternating, r, limit, $"The last ratio Δsₙ/Δsₙ₋₁ is {G(r)}, negative, so the differences alternate in sign.");
        if (Math.Abs(limit - 1) <= 0.05 || r >= 1)
            return new(ConvergenceClass.Logarithmic, r, limit, $"The ratios Δsₙ/Δsₙ₋₁ ({G(rPrevious)}, {G(r)}) extrapolate to {G(limit)}, within 0.05 of 1, so the convergence is logarithmic.");
        return new(ConvergenceClass.Linear, r, limit, $"The ratios Δsₙ/Δsₙ₋₁ ({G(rPrevious)}, {G(r)}) extrapolate to {G(limit)}, between 0 and 1, so the convergence is linear.");
    }

    /// <summary>Aitken's Δ² on the last three partial sums: s − (Δs)²/Δ²s.</summary>
    public static TransformResult Aitken(IReadOnlyList<double> s)
    {
        if (Invalid(s, out var refusal)) return refusal!;
        var classification = Classify(s);
        if (classification.Class == ConvergenceClass.Divergent) return DivergentResult(s, classification);
        var n = s.Count - 1;
        var value = AitkenAt(s, n);
        var window = $"s_{n - 2} … s_{n}";
        if (!double.IsFinite(value))
            return NotAccelerated(s, classification, window, double.NaN, "The second difference is zero, so the Δ² formula is undefined; the last partial sum is returned.");
        if (classification.Class == ConvergenceClass.Logarithmic)
            return NotAccelerated(s, classification, window, value,
                $"{classification.Reason} Aitken's Δ² does not accelerate logarithmic convergence; levin with u does.");
        var estimate = n >= 3 && double.IsFinite(AitkenAt(s, n - 1)) ? Math.Abs(value - AitkenAt(s, n - 1)) : Math.Abs(value - s[n]);
        return new(value, estimate, true, classification, window, double.NaN, null, "Aitken's Δ² on the last three partial sums.");
    }

    private static double AitkenAt(IReadOnlyList<double> s, int n)
    {
        var d = s[n] - s[n - 1];
        var dd = s[n] - 2 * s[n - 1] + s[n - 2];
        return dd == 0 ? double.NaN : s[n] - d * d / dd;
    }

    /// <summary>
    /// The columns of Wynn's ε table: column 0 is the input, column k has one entry fewer than column k − 1, and εₖ⁽ʲ⁾ = εₖ₋₂⁽ʲ⁺¹⁾ + 1/(εₖ₋₁⁽ʲ⁺¹⁾ − εₖ₋₁⁽ʲ⁾).
    /// Only the even columns approximate the limit. A zero difference ends the table at the column before it.
    /// </summary>
    public static ImmutableArray<ImmutableArray<double>> EpsilonTable(IReadOnlyList<double> s)
    {
        var columns = new List<double[]> { s.ToArray() };
        var previous = new double[s.Count + 1];
        var current = s.ToArray();
        for (var k = 1; k < s.Count; k++)
        {
            var next = new double[current.Length - 1];
            for (var j = 0; j < next.Length; j++)
            {
                var difference = current[j + 1] - current[j];
                if (difference == 0 || !double.IsFinite(difference)) return [.. columns.Select(c => c.ToImmutableArray())];
                next[j] = previous[j + 1] + 1 / difference;
            }
            previous = current;
            current = next;
            columns.Add(next);
        }
        return [.. columns.Select(c => c.ToImmutableArray())];
    }

    /// <summary>
    /// Wynn's ε algorithm. <paramref name="order"/> is the even column to read (default: the highest the data allow) and <paramref name="lastWindow"/>
    /// chooses the entry built from the last terms (default) or from the first. Column 2k uses 2k + 1 consecutive partial sums.
    /// </summary>
    public static TransformResult Wynn(IReadOnlyList<double> s, int? order = null, bool lastWindow = true)
    {
        if (Invalid(s, out var refusal)) return refusal!;
        var classification = Classify(s);
        if (classification.Class == ConvergenceClass.Divergent) return DivergentResult(s, classification);
        var table = EpsilonTable(s);
        var highestEven = (table.Length - 1) / 2 * 2;
        if (highestEven < 2)
            return NotAccelerated(s, classification, $"s_0 … s_{s.Count - 1}", double.NaN, "A zero difference in the partial sums stops the ε table before its second column; the last partial sum is returned.");
        var column = order ?? highestEven;
        if (column < 2 || column % 2 != 0)
            return Refused(s, AccelerationCodes.InvalidArgument, "The ε order must be an even number of at least 2; odd columns are auxiliary and do not approximate the limit.");
        if (column > highestEven)
            return Refused(s, AccelerationCodes.InvalidArgument, $"Column {column} needs {column + 1} partial sums with nonzero differences; the data allow column {highestEven} at most.");
        var entries = table[column];
        var index = lastWindow ? entries.Length - 1 : 0;
        var value = entries[index];
        var window = $"s_{index} … s_{index + column}";
        var estimate = EpsilonEstimate(table, column, index);
        if (classification.Class == ConvergenceClass.Logarithmic)
            return NotAccelerated(s, classification, window, value,
                $"{classification.Reason} The ε algorithm does not accelerate logarithmic convergence; levin with u does.");
        return new(value, estimate, true, classification, window, double.NaN, null,
            $"Wynn's ε algorithm, column {column}, built from the {(lastWindow ? "last" : "first")} {column + 1} partial sums.");
    }

    /// <summary>The difference between the chosen entry and its neighbour in the same column, or the entry two columns back when the column has one entry.</summary>
    private static double EpsilonEstimate(ImmutableArray<ImmutableArray<double>> table, int column, int index)
    {
        var entries = table[column];
        if (entries.Length >= 2)
        {
            var neighbour = index == entries.Length - 1 ? entries[index - 1] : entries[index + 1];
            return Math.Abs(entries[index] - neighbour);
        }
        var back = table[column - 2];
        return Math.Abs(entries[index] - back[Math.Min(index + 1, back.Length - 1)]);
    }

    /// <summary>
    /// Levin's transformation of all the partial sums with β = 1 and n counted from 0, with aⱼ = sⱼ − sⱼ₋₁ (a₀ = s₀). The v form needs aⱼ₊₁, so it
    /// uses one partial sum fewer. The error figure is the difference from the same transformation of one partial sum fewer.
    /// </summary>
    public static TransformResult Levin(IReadOnlyList<double> s, LevinKind kind)
    {
        if (Invalid(s, out var refusal)) return refusal!;
        var classification = Classify(s);
        if (classification.Class == ConvergenceClass.Divergent) return DivergentResult(s, classification);
        var count = kind == LevinKind.V ? s.Count - 1 : s.Count;
        if (count < MinimumTerms)
            return Refused(s, AccelerationCodes.InvalidArgument, $"Levin's {Name(kind)} transformation needs at least {MinimumTerms + (kind == LevinKind.V ? 1 : 0)} partial sums.");
        var value = LevinValue(s, kind, count);
        if (!double.IsFinite(value))
            return NotAccelerated(s, classification, $"s_0 … s_{count - 1}", double.NaN, "A remainder estimate is zero, so the transformation is undefined; the last partial sum is returned.");
        var shorter = LevinValue(s, kind, count - 1);
        var estimate = double.IsFinite(shorter) ? Math.Abs(value - shorter) : double.NaN;
        return new(value, estimate, true, classification, $"s_0 … s_{count - 1}", double.NaN, null,
            $"Levin's {Name(kind)} transformation of order {count - 1} with β = 1.");
    }

    private static double LevinValue(IReadOnlyList<double> s, LevinKind kind, int count)
    {
        var k = count - 1;
        double numerator = 0, denominator = 0;
        for (var j = 0; j <= k; j++)
        {
            var omega = Omega(s, kind, j);
            if (omega == 0 || !double.IsFinite(omega)) return double.NaN;
            var c = (j % 2 == 0 ? 1 : -1) * Binomial(k, j) * Math.Pow((j + 1.0) / (k + 1.0), k - 1);
            numerator += c * s[j] / omega;
            denominator += c / omega;
        }
        return denominator == 0 ? double.NaN : numerator / denominator;
    }

    private static double Term(IReadOnlyList<double> s, int j) => j == 0 ? s[0] : s[j] - s[j - 1];

    private static double Omega(IReadOnlyList<double> s, LevinKind kind, int j) => kind switch
    {
        LevinKind.U => (j + 1) * Term(s, j),
        LevinKind.T => Term(s, j),
        _ => Term(s, j) * Term(s, j + 1) / (Term(s, j) - Term(s, j + 1)),
    };

    private static double Binomial(int n, int k)
    {
        var result = 1.0;
        for (var i = 1; i <= k; i++) result = result * (n - k + i) / i;
        return result;
    }

    private static string Name(LevinKind kind) => kind switch { LevinKind.U => "u", LevinKind.T => "t", _ => "v" };

    /// <summary>
    /// The Euler transform of the alternating series Σ (−1)ᵏ aₖ from its magnitudes a₀, a₁, …: S = Σ (−1)ᵏ 2^(−k−1) Δᵏa₀ with forward differences. Most
    /// useful when the aₖ are smooth and decrease slowly. The error figure is the size of the last term added.
    /// </summary>
    public static TransformResult EulerTransform(IReadOnlyList<double> a)
    {
        if (a.Count < 2)
            return new(double.NaN, double.NaN, false, new(ConvergenceClass.Undetermined, double.NaN, double.NaN, ""), "", double.NaN, AccelerationCodes.InvalidArgument,
                "The Euler transform needs at least two terms.");
        if (a.Any(v => !double.IsFinite(v)))
            return new(double.NaN, double.NaN, false, new(ConvergenceClass.Undetermined, double.NaN, double.NaN, ""), "", double.NaN, AccelerationCodes.InvalidDomain,
                "Every term must be a finite number.");
        var differences = a.ToArray();
        var sum = 0.0;
        var last = 0.0;
        var scale = 0.5;
        for (var k = 0; k < a.Count; k++)
        {
            last = (k % 2 == 0 ? 1 : -1) * scale * differences[0];
            sum += last;
            scale /= 2;
            for (var j = 0; j < differences.Length - 1 - k; j++) differences[j] = differences[j + 1] - differences[j];
        }
        var partial = new List<double>();
        var running = 0.0;
        for (var k = 0; k < a.Count; k++) { running += (k % 2 == 0 ? 1 : -1) * a[k]; partial.Add(running); }
        var classification = Classify(partial);
        return new(sum, Math.Abs(last), true, classification, $"a_0 … a_{a.Count - 1}", double.NaN, null,
            $"The Euler transform of Σ (−1)ᵏ aₖ through Δ^{a.Count - 1}a₀.");
    }

    /// <summary>
    /// Chooses a transformation from the class: the ε algorithm for linear and alternating sequences and Levin's u for logarithmic ones. A divergent
    /// sequence is refused, and an undetermined one is returned unchanged.
    /// </summary>
    public static (TransformResult Result, string Method) Accelerate(IReadOnlyList<double> s)
    {
        if (Invalid(s, out var refusal)) return (refusal!, "none");
        var classification = Classify(s);
        return classification.Class switch
        {
            ConvergenceClass.Divergent => (DivergentResult(s, classification), "none"),
            ConvergenceClass.Logarithmic => (Levin(s, LevinKind.U), "levin u"),
            ConvergenceClass.Linear or ConvergenceClass.Alternating => (Wynn(s), "wynn"),
            _ => (NotAccelerated(s, classification, $"s_0 … s_{s.Count - 1}", double.NaN, classification.Reason), "none"),
        };
    }

    // ---- shared ------------------------------------------------------------------------------------------------------------------------------------

    private static bool Invalid(IReadOnlyList<double> s, out TransformResult? refusal)
    {
        refusal = null;
        if (s.Count < MinimumTerms)
            refusal = Refused(s, AccelerationCodes.InvalidArgument, $"A sequence transformation needs at least {MinimumTerms} partial sums.");
        else if (s.Any(v => !double.IsFinite(v)))
            refusal = Refused(s, AccelerationCodes.InvalidDomain, "Every partial sum must be a finite number.");
        return refusal is not null;
    }

    private static TransformResult Refused(IReadOnlyList<double> s, string code, string message)
        => new(double.NaN, double.NaN, false, new(ConvergenceClass.Undetermined, double.NaN, double.NaN, ""), "", double.NaN, code, message);

    private static TransformResult DivergentResult(IReadOnlyList<double> s, SequenceClassification classification)
        => new(double.NaN, double.NaN, false, classification, "", double.NaN, AccelerationCodes.Divergent,
            $"{classification.Reason} A divergent sequence has no limit to accelerate toward; a summability method (cesaro, abelsum or borelsum) assigns a value to a divergent series under a named rule.");

    private static TransformResult NotAccelerated(IReadOnlyList<double> s, SequenceClassification classification, string window, double reference, string reason)
        => new(s[^1], Math.Abs(s[^1] - s[^2]), false, classification, window, reference, AccelerationCodes.NotAccelerated, reason);

    private static string G(double value) => value.ToString("G6", CultureInfo.InvariantCulture);
}
