using System.Globalization;
using System.Numerics;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.FunctionSpaces;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Calculus;

namespace VoltaMathEngine.Spectral;

/// <summary>
/// The theta transformation Σ_n e^(−πτn² + ibn) = τ^(−1/2) Σ_m e^(−π(m − b/(2π))²/τ) for Re τ &gt; 0 (principal square root). It is the Poisson
/// summation formula for the Gaussian f(t) = e^(−πτt² + ibt), whose transform under f̂(ξ) = ∫ f(t) e^(−2πiξt) dt is τ^(−1/2) e^(−π(ξ − b/(2π))²/τ). That f is a
/// Gaussian times a unimodular factor, so it and every derivative are integrable, which satisfies the first sufficient condition of the summation
/// formula. The series is added on the side whose terms fall faster: the original for |τ| ≥ 1, the transformed one for |τ| &lt; 1. The number of terms
/// comes from a Gaussian tail bound, not from a fixed count.
/// </summary>
internal static class ThetaSummation
{
    /// <summary>Digits asked of the truncation: the tail beyond the last term is bounded by 10^−17.</summary>
    private const int Digits = 17;

    /// <summary>The most terms either way before the request is stopped as resource-limited.</summary>
    private const int MaximumHalfTerms = 1_000_000;

    /// <summary>The largest dual term count at which the other side is also summed as a check.</summary>
    private const int CheckTerms = 5000;

    internal static SymbolicResult Evaluate(FunctionExpression call)
    {
        var tau = ReadComplex(call.Arguments[0], "τ");
        var b = 0.0;
        if (call.Arguments.Length == 2)
        {
            if (!NumericalOperations.TryConstant(call.Arguments[1], out b) || !double.IsFinite(b))
                throw new PoissonStop(SpectralCodes.InvalidArgument, "b must be a finite real number.");
        }
        if (!(tau.Real > 0))
            throw new PoissonStop(SpectralCodes.InvalidDomain, $"the series needs Re τ > 0 to converge, but Re τ = {SpectralFormat.G6(tau.Real)}.");
        var modulus = tau.Magnitude;
        var sigma = tau.Real;
        var dualSigma = tau.Real / (modulus * modulus);

        // e^{ibn} has period 2π in b for integer n, so b is reduced to (−π, π]; b = 2πk is then exactly b = 0.
        var cycles = b / (2 * Math.PI);
        var shift = Math.Round(cycles);
        var beta = cycles - shift;
        var notes = new List<string>();
        if (Math.Abs(beta) <= 1e-12 * Math.Max(1.0, Math.Abs(cycles))) { beta = 0; if (shift != 0) notes.Add($"b = 2π·{SpectralFormat.G6(shift)}: e^(ibn) = 1 at every integer n, so the value is the same as for b = 0."); }
        else if (shift != 0) notes.Add($"b is reduced modulo 2π to b/(2π) = {SpectralFormat.G6(beta)} (e^(ibn) has period 2π in b for integer n).");

        var useOriginal = modulus >= 1;
        // Only the chosen side must be affordable; the other one is a cross-check and is summed only when it is cheap.
        var original = useOriginal ? Original(tau, beta, sigma) : Cheap(() => Original(tau, beta, sigma, CheckTerms));
        var dual = useOriginal ? Cheap(() => Dual(tau, beta, dualSigma, CheckTerms)) : Dual(tau, beta, dualSigma);
        Complex value;
        int terms;
        double bound;
        string side;
        if (useOriginal)
        {
            (value, terms, bound) = (original!.Value, original.Half, original.Bound);
            side = "original";
        }
        else
        {
            (value, terms, bound) = (dual!.Value, dual.Half, dual.Bound);
            side = "dual";
        }

        var selfDual = tau.Imaginary == 0 && tau.Real == 1 && beta == 0;
        var status = ApproximationStatus.Numerical;
        var results = new List<string>
        {
            "Transformation: Σ_n e^(−πτn² + ibn) = τ^(−1/2) Σ_m e^(−π(m − b/(2π))²/τ), over all integers, with the principal square root. It is the Poisson summation formula for f(t) = e^(−πτt² + ibt) with f̂(ξ) = ∫ f(t) e^(−2πiξt) dt = τ^(−1/2) e^(−π(ξ − b/(2π))²/τ). That f and all its derivatives are integrable for Re τ > 0, so the first sufficient condition of the summation formula holds.",
            useOriginal
                ? $"The original series was summed (|τ| = {SpectralFormat.G6(modulus)} ≥ 1): its terms have size e^(−π·{SpectralFormat.G6(sigma)}·n²). Terms n = −{terms.ToString(CultureInfo.InvariantCulture)}..{terms.ToString(CultureInfo.InvariantCulture)}, {(2 * terms + 1).ToString(CultureInfo.InvariantCulture)} in all."
                : $"The dual series was summed (|τ| = {SpectralFormat.G6(modulus)} < 1): its terms have size e^(−π·{SpectralFormat.G6(dualSigma)}·(m − b/(2π))²), with Re(1/τ) = {SpectralFormat.G6(dualSigma)}. Terms m = −{terms.ToString(CultureInfo.InvariantCulture)}..{terms.ToString(CultureInfo.InvariantCulture)}, {(2 * terms + 1).ToString(CultureInfo.InvariantCulture)} in all.",
            string.Create(CultureInfo.InvariantCulture, $"Truncation: the terms beyond the last one added are bounded in total by {bound:G3} (a Gaussian tail bound: consecutive terms shrink by at least a fixed ratio, so the tail is at most twice the first omitted term over one minus that ratio). The count is the least one that brings this below 1e-{Digits}; for τ = 1 and b = 0 it is the first n with e^(−πn²) below 10^(−d), n > √(d ln 10/π)."),
        };
        if (selfDual) results.Add("τ = 1 and b = 0 (mod 2π): the transformation maps the series to itself, so both sides are the same series.");

        // The other side, when it is cheap, is an independent check of the identity.
        var other = useOriginal ? dual : original;
        if (other is not null)
        {
            var gap = (value - other.Value).Magnitude;
            var allowed = 1e-12 * Math.Max(1.0, value.Magnitude) + bound + other.Bound;
            results.Add($"The {(useOriginal ? "dual" : "original")} series with {(2 * other.Half + 1).ToString(CultureInfo.InvariantCulture)} terms gives {Format(other.Value)}; the two sides differ by {SpectralFormat.G3(gap)}.");
            if (gap > allowed)
            {
                status = ApproximationStatus.Unverified;
                results.Add($"{SpectralCodes.Unverified}: the two sides differ by more than the truncation and rounding allow ({SpectralFormat.G3(allowed)}).");
            }
        }
        else results.Add($"The {(useOriginal ? "dual" : "original")} series would need more than {(2 * CheckTerms + 1).ToString(CultureInfo.InvariantCulture)} terms, so it was not summed; adding terms of the slow side is never used.");

        notes.AddRange(results);
        notes.Add(PoissonSummationOperations.RigorousNote());
        notes.Add($"Computed on the {side} side in floating point; the truncation bound above does not include rounding.");
        var answer = Answer(value, tau.Imaginary == 0);
        return ApproximationOperations.Report(PoissonSummationOperations.ThetaName, answer, status, notes);
    }

    private static string Format(Complex value) => value.Imaginary == 0 || Math.Abs(value.Imaginary) <= 1e-15 * Math.Abs(value.Real)
        ? SpectralFormat.G6(value.Real)
        : $"{SpectralFormat.G6(value.Real)} + {SpectralFormat.G6(value.Imaginary)}i";

    private static ExpressionNode Answer(Complex value, bool realTau)
    {
        if (realTau || Math.Abs(value.Imaginary) <= 1e-15 * Math.Abs(value.Real)) return NumericalOperations.Number(value.Real);
        return Ex.Add(NumericalOperations.Number(value.Real), Ex.Mul(NumericalOperations.Number(value.Imaginary), Ex.Sym("i")));
    }

    private static Complex ReadComplex(ExpressionNode node, string what)
    {
        if (ComplexParts.Split(node) is not { } parts
            || !NumericalOperations.TryConstant(parts.Re, out var re)
            || !NumericalOperations.TryConstant(parts.Im, out var im))
            throw new PoissonStop(SpectralCodes.InvalidArgument, $"{what} must be a number, real or complex.");
        return new Complex(re, im);
    }

    private sealed record Side(Complex Value, int Half, double Bound);

    /// <summary>The other side as a check, or null when it would need more than the check allows (or more than the cap).</summary>
    private static Side? Cheap(Func<Side> sum)
    {
        try { return sum(); }
        catch (PoissonStop stop) when (stop.Code == SpectralCodes.ResourceLimited) { return null; }
    }

    /// <summary>The least N with 2 e^(−πσ(N+1)²)/(1 − e^(−πσ(2N+3))) below 10^−digits, which bounds Σ_{|n|&gt;N} |e^(−πτn²)|.</summary>
    private static (int Half, double Bound) Count(double sigma, double offset, int limit = MaximumHalfTerms)
    {
        // Terms beyond the cut sit at distance at least cut + offset from the centre; consecutive ones shrink by at most e^(−πσ(2·cut + 2·offset + 1)).
        double Tail(int cut)
        {
            var near = cut + offset;
            var ratio = Math.Exp(-Math.PI * sigma * (2 * near + 1));
            return 2 * Math.Exp(-Math.PI * sigma * near * near) / (1 - ratio);
        }
        var target = Math.Pow(10, -Digits);
        var guess = (int)Math.Min(limit + 1.0, Math.Max(0, Math.Floor(Math.Sqrt(Digits * Math.Log(10) / (Math.PI * sigma))) - 2));
        var cut = guess;
        if (cut > limit) cut = limit + 1;
        while (cut > limit || Tail(cut) > target)
        {
            if (cut >= limit)
                throw new PoissonStop(SpectralCodes.ResourceLimited, $"the series needs more than {limit.ToString(CultureInfo.InvariantCulture)} terms each way for 17 digits, because its Gaussian terms decay too slowly (rate {SpectralFormat.G3(sigma)}).");
            cut++;
        }
        return (cut, Tail(cut));
    }

    private static Side Original(Complex tau, double beta, double sigma, int limit = MaximumHalfTerms)
    {
        var (half, bound) = Count(sigma, 1, limit);
        var b = 2 * Math.PI * beta;
        Complex sum = 0;
        for (var n = half; n >= -half; n--)
            sum += Complex.Exp(new Complex(-Math.PI * tau.Real * n * (double)n, -Math.PI * tau.Imaginary * n * (double)n + b * n));
        return new(sum, half, bound);
    }

    private static Side Dual(Complex tau, double beta, double dualSigma, int limit = MaximumHalfTerms)
    {
        // m ranges over the integers within `cut` of zero; |m − β| ≥ |m| − 1/2 with |β| ≤ 1/2, so the omitted terms sit at distance at least cut + 1/2.
        var (half, bound) = Count(dualSigma, 0.5, limit);
        var inverse = Complex.One / tau;
        Complex sum = 0;
        for (var m = half; m >= -half; m--)
        {
            var d = m - beta;
            sum += Complex.Exp(-Math.PI * d * d * inverse);
        }
        return new(sum / Complex.Sqrt(tau), half, bound / Complex.Sqrt(tau).Magnitude);
    }
}
