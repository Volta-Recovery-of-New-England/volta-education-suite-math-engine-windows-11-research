using System.Collections.Immutable;
using System.Globalization;
using System.Numerics;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Acceleration;

/// <summary>The (C, 1) mean of the partial sums of a finite list of terms.</summary>
/// <param name="Exact">The mean as an exact fraction when every term was exact; null otherwise.</param>
/// <param name="Value">The mean in floating point.</param>
/// <param name="Oscillation">|σ_N − σ_{N−1}|, the last change of the means.</param>
/// <param name="EarlierOscillation">The same change at half the length, to see whether it shrinks.</param>
/// <param name="Settling">True when the change of the means shrinks with N, as it must for a summable series.</param>
public sealed record CesaroResult(Rational? Exact, double Value, int Terms, double Oscillation, double EarlierOscillation, bool Settling, string? Refusal, string Message);

/// <summary>A value assigned to a series by a named summability method, with the checks behind it.</summary>
/// <param name="Value">The assigned value; NaN when refused.</param>
/// <param name="ErrorEstimate">The disagreement between two independent estimates. It is an estimate, not a bound.</param>
/// <param name="Agreed">True when the two estimates agreed to the stated tolerance.</param>
/// <param name="Notes">The method, the best truncation and any caveat, in reading order.</param>
public sealed record SummationResult(double Value, double ErrorEstimate, bool Agreed, ImmutableArray<string> Notes, string? Refusal, string Message);

/// <summary>The optimal truncation of an asymptotic series: stop at the first smallest term.</summary>
/// <param name="Index">The index N of the first smallest term; the sum runs over n = 0, …, N.</param>
/// <param name="Sum">Σₙ₌₀ᴺ aₙxⁿ.</param>
/// <param name="SmallestTerm">|a_N x^N|.</param>
/// <param name="Reached">False when the terms were still decreasing at the last one supplied, so the minimum was not seen.</param>
public sealed record TruncationResult(int Index, double Sum, double SmallestTerm, bool Reached);

/// <summary>
/// Summability methods for a series Σ aₙ, each always named with the value it gives: the Cesàro (C, 1) mean of the partial sums, the Abel limit of
/// Σ aₙrⁿ as r → 1⁻ (by extrapolation in 1 − r), and the Borel sum ∫₀^∞ e^(−t) B(xt) dt of Σ aₙxⁿ with B(t) = Σ aₙtⁿ/n! continued by Padé
/// approximants (Borel–Padé). Each method is regular: on a convergent series it gives the ordinary sum. A value is a statement about the method, and
/// different methods can disagree or fail; a refusal from the data is an observation about the terms supplied, not a proof.
/// </summary>
public static class Summability
{
    /// <summary>The most terms a list or an expression may supply.</summary>
    public const int MaximumTerms = 100_000;

    /// <summary>The most terms of Σ aₙrⁿ summed directly before the inner sum is accelerated instead.</summary>
    public const int DirectLimit = 2_000_000;

    // ---- Cesàro ------------------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The (C, 1) mean σ_N = (s₀ + … + s_N)/(N + 1) of the partial sums of the given terms, exact when every term is a fraction. A finite list cannot prove
    /// that the means converge: the result says whether the change of the means shrinks, which is what a Cesàro-summable series shows.
    /// </summary>
    public static CesaroResult Cesaro(IReadOnlyList<double> terms, IReadOnlyList<Rational>? exact = null)
    {
        if (terms.Count < 4)
            return new(null, double.NaN, terms.Count, double.NaN, double.NaN, false, AccelerationCodes.InvalidArgument, "The Cesàro mean needs at least four terms to say whether the means settle.");
        if (terms.Count > MaximumTerms)
            return new(null, double.NaN, terms.Count, double.NaN, double.NaN, false, AccelerationCodes.ResourceLimited, $"At most {MaximumTerms} terms are accepted.");
        if (terms.Any(t => !double.IsFinite(t)))
            return new(null, double.NaN, terms.Count, double.NaN, double.NaN, false, AccelerationCodes.InvalidDomain, "Every term must be a finite number.");

        var means = new double[terms.Count];
        Rational? exactMean = null;
        if (exact is not null && exact.Count == terms.Count)
        {
            var s = Rational.Zero;
            var total = Rational.Zero;
            var exactMeans = new Rational[terms.Count];
            for (var k = 0; k < exact.Count; k++)
            {
                s += exact[k];
                total += s;
                exactMeans[k] = total / new Rational(k + 1, 1);
            }
            exactMean = exactMeans[^1];
            for (var k = 0; k < means.Length; k++) means[k] = exactMeans[k].ToDouble();
        }
        else
        {
            double s = 0, total = 0;
            for (var k = 0; k < terms.Count; k++)
            {
                s += terms[k];
                total += s;
                means[k] = total / (k + 1);
            }
        }

        var n = means.Length - 1;
        var half = n / 2;
        var oscillation = Math.Abs(means[n] - means[n - 1]);
        var earlier = Math.Abs(means[half] - means[half - 1]);
        var scale = Math.Max(1, Math.Abs(means[n]));
        // The means of a (C, 1)-summable series change by o(1); a change that stays the same size from N/2 to N is the sign of a series it does not sum.
        var settling = oscillation <= 1e-12 * scale || oscillation <= 0.75 * earlier;
        if (!settling)
            return new(exactMean, means[n], terms.Count, oscillation, earlier, false, AccelerationCodes.NotSummable,
                $"The (C, 1) means do not settle on the terms supplied: their last change is {G(oscillation)}, against {G(earlier)} at half the length. This is observed, not proven; Abel summation (abelsum) is stronger.");
        return new(exactMean, means[n], terms.Count, oscillation, earlier, true, null,
            $"The (C, 1) mean of the {terms.Count} partial sums s₀ … s_{n}; their change shrinks from {G(earlier)} at half the length to {G(oscillation)}.");
    }

    // ---- Abel --------------------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// f(r) = Σ aₙrⁿ for one r in (0, 1). The sum is direct while the terms fall below rounding within <see cref="DirectLimit"/> terms; otherwise the
    /// first partial sums are accelerated by the ε algorithm, with two columns compared for the error figure.
    /// </summary>
    public static SummationResult AbelPower(Func<int, double> term, double r)
    {
        if (!(r > 0 && r < 1))
            return Refused(AccelerationCodes.InvalidArgument, "The Abel parameter r must lie strictly between 0 and 1.");
        var (sum, terms, done, failure) = DirectPowerSum(term, r);
        if (failure is not null) return Refused(AccelerationCodes.InvalidDomain, failure);
        if (done)
            return new(sum, 0, true, [$"Σ aₙrⁿ summed directly through {terms} terms, until the terms fell below rounding."], null, "");

        // Too close to 1 for a direct sum: accelerate the first partial sums, as the inner series converges linearly with ratio r.
        var partial = new List<double>();
        double s = 0;
        for (var k = 0; k < 64; k++)
        {
            var a = term(k);
            if (!double.IsFinite(a)) return Refused(AccelerationCodes.InvalidDomain, $"The term a_{k} is not a finite number.");
            s += a * Math.Pow(r, k);
            partial.Add(s);
        }
        var table = SequenceTransforms.EpsilonTable(partial);
        var top = (table.Length - 1) / 2 * 2;
        if (top < 2) return Refused(AccelerationCodes.NotAccelerated, "The partial sums of Σ aₙrⁿ stop the ε table early, so the inner sum could not be accelerated.");
        // A table that ends at column 2 met a zero difference there: the column is constant, as for a geometric sum, so its last two entries are compared.
        var value = table[top][^1];
        var check = top >= 4 ? table[top - 2][^1] : table[top][^2];
        var estimate = Math.Abs(value - check);
        var agreed = estimate <= 1e-9 * Math.Max(1, Math.Abs(value));
        return new(value, estimate, agreed,
            [$"Σ aₙrⁿ would need more than {DirectLimit} terms at r = {G(r)}, so its first 64 partial sums were accelerated by the ε algorithm (column {top}, checked against {(top >= 4 ? $"column {top - 2}" : "its previous entry")})."],
            null, "");
    }

    /// <summary>
    /// The Abel sum lim_{r→1⁻} Σ aₙrⁿ. f(r) is computed at 1 − r = 2⁻³, …, 2⁻¹² and extrapolated to 1 − r = 0 by Richardson's tableau in powers of
    /// 1 − r, which is the expansion when f is analytic at r = 1. Values that grow like 1/(1 − r) mean the method does not sum the series.
    /// </summary>
    public static SummationResult Abel(Func<int, double> term)
    {
        var steps = Enumerable.Range(3, 10).Select(k => Math.Pow(2, -k)).ToArray();
        var values = new double[steps.Length];
        for (var i = 0; i < steps.Length; i++)
        {
            var (sum, _, done, failure) = DirectPowerSum(term, 1 - steps[i]);
            if (failure is not null) return Refused(AccelerationCodes.InvalidDomain, failure);
            if (!done) return Refused(AccelerationCodes.ResourceLimited, $"Σ aₙrⁿ did not reach rounding level within {DirectLimit} terms at r = {G(1 - steps[i])}.");
            values[i] = sum;
        }
        // A pole at r = 1 shows as (1 − r)·f(r) tending to a nonzero constant.
        var scaledLast = values[^1] * steps[^1];
        var scaledEarlier = values[^4] * steps[^4];
        var grows = Math.Abs(values[^1]) > 4 * Math.Abs(values[^4]) && Math.Abs(scaledLast - scaledEarlier) <= 0.25 * Math.Abs(scaledLast) && Math.Abs(scaledLast) > 1e-12;
        if (grows)
            return Refused(AccelerationCodes.NotSummable,
                $"Σ aₙrⁿ grows like 1/(1 − r) as r → 1 (f(r)·(1 − r) ≈ {G(scaledLast)}), so the Abel limit does not exist. This is observed on the values computed, not proven.");

        var result = Extrapolation.Richardson(values, 2, Enumerable.Range(1, values.Length - 1).Select(k => (double)k).ToArray());
        var diagonal = result.Columns.Select(c => c[^1]).ToArray();
        var value = diagonal[^1];
        // The diagonal stops improving once rounding dominates; the error figure is the smallest change along it, at the entry it was read from.
        var best = diagonal.Length - 1;
        var bestChange = double.PositiveInfinity;
        for (var k = 2; k < diagonal.Length; k++)
        {
            var change = Math.Abs(diagonal[k] - diagonal[k - 1]);
            if (change < bestChange) { bestChange = change; best = k; }
        }
        value = diagonal[best];
        var agreed = bestChange <= 1e-8 * Math.Max(1, Math.Abs(value));
        if (!agreed && bestChange > 1e-3 * Math.Max(1, Math.Abs(value)))
            return Refused(AccelerationCodes.NotSummable,
                $"The values of Σ aₙrⁿ do not settle as r → 1 (the extrapolated limits differ by {G(bestChange)}). This is observed on the values computed, not proven.");
        return new(value, bestChange, agreed,
            [$"Abel summation: Σ aₙrⁿ at 1 − r = 2⁻³ … 2⁻¹², extrapolated to r = 1 in powers of 1 − r; the error figure is the change between the last diagonal entries used."],
            null, "");
    }

    private static (double Sum, int Terms, bool Done, string? Failure) DirectPowerSum(Func<int, double> term, double r)
    {
        double sum = 0, compensation = 0, power = 1, largest = 0;
        var quiet = 0;
        for (var n = 0; n < DirectLimit; n++)
        {
            var a = term(n);
            if (!double.IsFinite(a)) return (double.NaN, n, false, $"The term a_{n} is not a finite number.");
            var value = a * power;
            largest = Math.Max(largest, Math.Abs(value));
            // Neumaier summation keeps the rounding of a long alternating sum at the level of one term.
            var t = sum + value;
            compensation += Math.Abs(sum) >= Math.Abs(value) ? sum - t + value : value - t + sum;
            sum = t;
            quiet = Math.Abs(value) <= 1e-18 * Math.Max(largest, Math.Abs(sum + compensation)) ? quiet + 1 : 0;
            if (quiet >= 32 && n > 64) return (sum + compensation, n + 1, true, null);
            power *= r;
            if (power == 0) return (sum + compensation, n + 1, true, null);
        }
        return (sum + compensation, DirectLimit, false, null);
    }

    // ---- Borel and Borel–Padé ----------------------------------------------------------------------------------------------------------------------

    /// <summary>The first smallest term of Σ aₙxⁿ and the sum through it.</summary>
    public static TruncationResult BestTruncation(IReadOnlyList<double> coefficients, double x)
    {
        var index = 0;
        var smallest = double.PositiveInfinity;
        var sum = 0.0;
        var power = 1.0;
        var sums = new double[coefficients.Count];
        for (var n = 0; n < coefficients.Count; n++)
        {
            var term = coefficients[n] * power;
            sum += term;
            sums[n] = sum;
            if (Math.Abs(term) < smallest) { smallest = Math.Abs(term); index = n; }
            power *= x;
        }
        return new(index, sums[index], smallest, index < coefficients.Count - 1);
    }

    /// <summary>
    /// The Borel–Padé sum of Σ aₙxⁿ: the Borel transform B(t) = Σ (aₙ/n!) tⁿ is continued by two robust Padé approximants of different orders, and
    /// ∫₀^∞ e^(−t) B(xt) dt is computed for each. Agreement gives the value; disagreement gives it as unverified. A pole of both approximants on the
    /// ray of integration, with a residue that is not negligible, is a singularity of B there: the Borel sum then depends on the side the ray passes,
    /// so it is refused as a Stokes line. A convergent series is summed directly, as Borel summation is regular.
    /// </summary>
    public static SummationResult BorelPade(IReadOnlyList<double> coefficients, double x)
    {
        if (coefficients.Count < 4)
            return Refused(AccelerationCodes.InvalidArgument, "Borel summation needs at least four coefficients.");
        if (coefficients.Count > RationalApproximation.MaximumPadeOrder + 1)
            return Refused(AccelerationCodes.ResourceLimited, $"At most {RationalApproximation.MaximumPadeOrder + 1} coefficients are used by the Padé step.");
        if (coefficients.Any(c => !double.IsFinite(c)) || !double.IsFinite(x))
            return Refused(AccelerationCodes.InvalidDomain, "Every coefficient and x must be finite numbers.");
        if (x == 0) return new(coefficients[0], 0, true, ["At x = 0 the series is its first coefficient."], null, "");

        var notes = new List<string>();
        var truncation = BestTruncation(coefficients, x);
        var lastTerm = Math.Abs(coefficients[^1] * Math.Pow(x, coefficients.Count - 1));
        var direct = 0.0;
        for (var n = 0; n < coefficients.Count; n++) direct += coefficients[n] * Math.Pow(x, n);
        if (!truncation.Reached && lastTerm <= 1e-16 * Math.Max(1, Math.Abs(direct)))
        {
            notes.Add($"The terms aₙxⁿ fall below rounding by n = {coefficients.Count - 1}, so the series converges at x = {G(x)} and its Borel sum is the ordinary sum (Borel summation is regular).");
            return new(direct, lastTerm, true, [.. notes], null, "");
        }
        notes.Add(truncation.Reached
            ? $"Best truncation: stopping at the first smallest term, n = {truncation.Index} with |aₙxⁿ| = {G(truncation.SmallestTerm)}, gives {G(truncation.Sum)}."
            : $"The terms aₙxⁿ are still decreasing at n = {coefficients.Count - 1}, so the smallest term was not reached; the last partial sum is {G(direct)}.");

        var borel = new double[coefficients.Count];
        for (var n = 0; n < borel.Length; n++) borel[n] = coefficients[n] / Factorial(n);
        var total = borel.Length - 1;
        var first = Pade(borel, total);
        var second = Pade(borel, total - 2);
        if (first.IsRefused || second.IsRefused)
            return Refused(AccelerationCodes.NotSummable, $"No Padé approximant of the Borel transform could be built: {(first.IsRefused ? first.Message : second.Message)}");

        // Singularities of B on the ray {xt : t > 0}.
        var ray = x > 0 ? 0.0 : Math.PI;
        var stable = new List<Complex>();
        foreach (var (pole, residue) in first.PolesAndZeros.Poles.Zip(first.PolesAndZeros.Residues))
        {
            if (!second.PolesAndZeros.Poles.Any(q => Complex.Abs(q - pole) <= 1e-4 * Math.Max(1, Complex.Abs(pole)))) continue;
            if (Complex.Abs(residue) <= 1e-8 * Math.Max(1, borel.Max(Math.Abs))) continue;
            stable.Add(pole);
        }
        foreach (var pole in stable)
        {
            var angle = Math.Abs(Math.IEEERemainder(pole.Phase - ray, 2 * Math.PI));
            if (angle <= 1e-6)
                return Refused(AccelerationCodes.StokesLine,
                    $"The Borel transform has a singularity at t = {G(pole.Real)} on the ray of integration (both Padé approximants have this pole), so x = {G(x)} is on a Stokes line: the Laplace integral is defined only after choosing to pass the singularity above or below, and the two lateral sums differ.");
        }

        var a = Laplace(first, x);
        var b = Laplace(second, x);
        if (!double.IsFinite(a.Value))
            return Refused(AccelerationCodes.NotSummable, $"The Laplace integral of the continued Borel transform did not converge: {a.Message}");
        var difference = double.IsFinite(b.Value) ? Math.Abs(a.Value - b.Value) : double.PositiveInfinity;
        var agreed = difference <= 1e-8 * Math.Max(1, Math.Abs(a.Value));
        notes.Insert(0, $"Borel–Padé summation: B(t) = Σ (aₙ/n!) tⁿ continued by robust Padé approximants of type [{first.M}/{first.N}] and [{second.M}/{second.N}], then ∫₀^∞ e^(−t) B(xt) dt.");
        if (stable.Count > 0)
        {
            var nearest = stable.Min(Complex.Abs);
            notes.Add($"The Borel sum is one function with this asymptotic series, not the only one: functions differing by terms of size e^(−{G(nearest)}/|x|) ≈ {G(Math.Exp(-nearest / Math.Abs(x)))} share it, from the singularity of B at distance {G(nearest)}.");
        }
        else notes.Add("The Borel sum is one function with this asymptotic series; others differ from it by exponentially small terms.");
        if (!agreed) notes.Add($"The two Padé orders disagree by {G(difference)}, so the value is not confirmed.");
        return new(a.Value, difference, agreed, [.. notes], null, "");
    }

    /// <summary>The direct Padé approximant of the original series at x, [⌊M/2⌋/⌈M/2⌉] from all the coefficients, exact when they are integers.</summary>
    public static (double Value, int M, int N) DirectPade(IReadOnlyList<double> coefficients, double x)
    {
        var total = coefficients.Count - 1;
        var m = total / 2;
        var n = total - m;
        if (coefficients.All(c => c == Math.Floor(c) && Math.Abs(c) < 9e15))
        {
            var exact = RationalApproximation.PadeExact(coefficients.Select(c => new Rational(new BigInteger(c), BigInteger.One)).ToArray(), m, n);
            if (!exact.IsRefused) return (exact.Evaluate(x), exact.ReducedM, exact.ReducedN);
        }
        var robust = RationalApproximation.PadeRobust(coefficients, m, n, 1e-13);
        return robust.IsRefused ? (double.NaN, m, n) : (robust.Evaluate(x), robust.M, robust.N);
    }

    private static NumericalPadeApproximant Pade(double[] borel, int total)
    {
        var m = total / 2;
        return RationalApproximation.PadeRobust(borel.Take(total + 1).ToArray(), m, total - m, 1e-12);
    }

    private static QuadratureResult Laplace(NumericalPadeApproximant pade, double x)
        => QuadratureRules.DoubleExponential(t => Math.Exp(-t) * pade.Evaluate(x * t), 0, double.PositiveInfinity, 1e-13);

    private static double Factorial(int n)
    {
        var f = 1.0;
        for (var k = 2; k <= n; k++) f *= k;
        return f;
    }

    private static SummationResult Refused(string code, string message) => new(double.NaN, double.NaN, false, [], code, message);

    private static string G(double value) => value.ToString("G6", CultureInfo.InvariantCulture);
}
