using System.Numerics;
using VoltaMathEngine.NumericalMethods.Approximation;

namespace VoltaMathEngine.SpecialFunctions.Named;

/// <summary>
/// The Mittag-Leffler function E_{α,β}(z) = Σ_{k≥0} z^k / Γ(αk + β) for α &gt; 0, real β and complex z; it is entire in z.
/// Evaluation:
/// (1) the defining series, with each term formed in logarithms, while |z|^(1/α) ≤ 3 (the largest term is then below e^3 and little is lost to cancellation),
/// and beyond that radius whenever the series is short and the sum of the absolute values of its terms is within a factor 1000 of the value (so at most
/// three digits are lost to cancellation): for a large α the terms fall off so fast that this holds far past the radius 3;
/// (2) otherwise, for α ≤ 2, the inverse Laplace transform E(z) = Σ (1/α) e^(s_k) s_k^(1−β) + (1/2πi) ∫ e^s s^(α−β)/(s^α − z) ds, in the manner of Garrappa: the integral
/// runs over the parabola s = μ(1 + iu)² by the trapezoidal rule, the poles s_k = z^(1/α) e^(2πik/α) on the principal sheet that lie to the right of the parabola are added
/// as residues, and μ is raised from 1/2 until no pole is within 0.35 of the parabola (measured in √(s/μ));
/// (3) for α &gt; 2 the multiplication theorem E_{α,β}(z) = (1/m) Σ_{h&lt;m} E_{α/m,β}(z^(1/m) e^(2πih/m)) with m = ⌈α/2⌉, so every contour integral has α/m ≤ 2.
/// For α = 1 and an integer β ≤ 1 the value is the closed form z^(1−β) e^z, which is exponentially small for Re z → −∞ where no contour sum could resolve it.
/// The contour sum is a sum of terms of size up to e^μ, so when the value is small the rounding error is not small relative to it. The size of that error is estimated
/// from the sum of the absolute values of the terms: a relative error estimate above 1e-9 labels the value an estimate, and above 1e-6 the call is refused.
/// Series terms and residues are carried with a common logarithmic scale, so a value is refused as resource-limited:overflow or resource-limited:underflow
/// when its modulus is shown to lie above the largest double or below the smallest normal double; a value that cannot be placed on either side of a
/// range limit falls back on the precision refusal above.
/// Declared range: α &gt; 0, β and z finite.
/// </summary>
public static class MittagLefflerFunction
{
    private const double SeriesRadius = 3;
    private const int LongSeriesTerms = 20_000;
    private const double PoleClearance = 0.35;
    private const double LogMax = 709.782712893384;
    private const double LogMinNormal = -708.3964185322641;
    private const double Unit = 1.2e-16;

    /// <summary>A residue (1/α) e^s s^(1−β) as log|residue|, its phase, and a bound on the error of log|residue| from the rounding of the pole.</summary>
    private readonly record struct Residue(double Log, double Phase, double LogError);

    /// <summary>ln(e^a + e^b).</summary>
    private static double LogAdd(double a, double b)
    {
        if (double.IsNegativeInfinity(a)) return b;
        if (double.IsNegativeInfinity(b)) return a;
        var high = Math.Max(a, b);
        return high + Math.Log(1 + Math.Exp(Math.Min(a, b) - high));
    }

    private const string Convention = "Convention: E_{alpha,beta}(z) = sum over k >= 0 of z^k / Gamma(alpha k + beta), alpha > 0, beta real; entire in z.";

    /// <summary>E_{α,β}(z).</summary>
    public static NamedValue Value(double alpha, double beta, Complex z)
    {
        if (!double.IsFinite(alpha) || !double.IsFinite(beta) || !double.IsFinite(z.Real) || !double.IsFinite(z.Imaginary))
            return NamedValue.Refuse("domain:outside-supported", "alpha, beta and z must be finite.");
        if (alpha <= 0) return NamedValue.Refuse("domain:outside-supported", "alpha must be positive.");
        return Evaluate(alpha, beta, z, false);
    }

    internal static NamedValue Evaluate(double alpha, double beta, Complex z, bool forceContour)
    {
        if (z == Complex.Zero)
        {
            if (beta >= 1 && beta <= 20 && beta == Math.Floor(beta))
            {
                double factorial = 1;
                for (var k = 2; k < (int)beta; k++) factorial *= k;
                return NamedValue.Ok(1 / factorial, ApproximationStatus.Exact, Convention, "E(0) = 1/Gamma(beta), exact for a positive integer beta.");
            }
            var g = ReciprocalGamma.Value(beta);
            return NamedValue.Ok(g, g == 0 ? ApproximationStatus.Exact : ApproximationStatus.Numerical, Convention, "E(0) = 1/Gamma(beta).");
        }
        var radius = Math.Exp(ComplexLog.LogModulus(z) / alpha);
        if (!forceContour && radius <= SeriesRadius)
        {
            var (sum, scale, terms, _) = Series(alpha, beta, z, 400_000);
            if (!double.IsFinite(sum.Real) || !double.IsFinite(sum.Imaginary)) return NamedValue.Refuse("resource-limited", "The series did not converge within its term limit.");
            return Finish(sum, scale, ApproximationStatus.Numerical, $"Method: defining series, {terms} terms, each formed in logarithms.");
        }
        // Past the radius 3 the series is still used when it is short (its terms peak near alpha k = |z|^(1/alpha)) and loses at most three digits.
        if (!forceContour && (Math.E * radius + 40) / alpha < LongSeriesTerms)
        {
            var (sum, scale, terms, absolute) = Series(alpha, beta, z, LongSeriesTerms);
            if (double.IsFinite(sum.Real) && double.IsFinite(sum.Imaginary) && double.IsFinite(absolute) && absolute <= 1e3 * Complex.Abs(sum))
                return Finish(sum, scale, ApproximationStatus.Numerical, $"Method: defining series, {terms} terms, each formed in logarithms; the sum of the absolute values of the terms is {absolute / Complex.Abs(sum):G3} times the value.");
        }
        // E_{1,beta}(z) = sum over k >= 1 - beta of z^k / (k + beta - 1)! = z^(1-beta) e^z for an integer beta <= 1; the phase is formed from Im z and arg z
        // separately.
        if (!forceContour && alpha == 1 && beta <= 1 && beta == Math.Floor(beta))
        {
            var power = 1 - beta;
            var unit = Complex.FromPolarCoordinates(1, z.Imaginary) * Complex.FromPolarCoordinates(1, power * z.Phase);
            return Finish(unit, z.Real + power * ComplexLog.LogModulus(z), ApproximationStatus.Numerical, "Method: closed form E_{1,beta}(z) = z^(1-beta) e^z for an integer beta <= 1.");
        }
        var m = alpha <= 2 ? 1 : (int)Math.Ceiling(alpha / 2);
        var reducedAlpha = alpha / m;
        var arg = Complex.FromPolarCoordinates(Math.Exp(ComplexLog.LogModulus(z) / m), z.Phase / m);
        var parts = new List<(Complex Value, double Absolute, double Scale, Residue Dominant, double RestLog)>();
        for (var h = 0; h < m; h++)
        {
            var point = m == 1 ? z : arg * Complex.FromPolarCoordinates(1, 2 * Math.PI * h / m);
            var part = Contour(reducedAlpha, beta, point, out var absolute, out var partScale, out var overflow, out var dominant, out var restLog);
            if (overflow) return NamedValue.Refuse("resource-limited:overflow", "|E| is far beyond the largest double: a pole of the Laplace transform has a real part beyond the double range.");
            parts.Add((part, absolute, partScale, dominant, restLog));
        }
        // Each part carries its own logarithmic scale; all are brought to the largest before they are added.
        var common = parts.Max(static p => p.Scale);
        Complex total = Complex.Zero;
        double noise = 0;
        foreach (var (part, absolute, partScale, _, _) in parts)
        {
            var factor = Math.Exp(partScale - common);
            total += part * factor;
            noise += absolute * factor;
        }
        total /= m;
        noise = noise * Unit / m;
        if (!double.IsFinite(total.Real) || !double.IsFinite(total.Imaginary)) return NamedValue.Refuse("resource-limited", "The value is not a finite double.");
        var magnitude = Complex.Abs(total);
        var relative = magnitude > 0 ? noise / magnitude : double.PositiveInfinity;
        var noiseText = common == 0 ? $"{noise:E1} absolute" : $"{relative:E1} relative";
        // A modulus known to within a factor of two that lies outside the double range is refused as such, whatever the digits beyond it.
        var logAbs = common + Math.Log(magnitude);
        if (relative < 0.5 && (logAbs > LogMax || logAbs < LogMinNormal)) return Finish(total, common, ApproximationStatus.Estimate);
        // |E| ≤ |sum| + error: when even that bound is below the normal range, so is the value. The error is linear in the shift of each pole, which
        // bounds it only while that shift moves log|residue| by less than 1/2, or the residue is itself below the range.
        if (common + Math.Log(magnitude + noise) < LogMinNormal
            && parts.All(static p => p.Dominant.LogError <= 0.5 || p.Dominant.Log + p.Dominant.LogError < LogMinNormal))
            return NamedValue.Refuse("resource-limited:underflow", "|E| is below the smallest normal double, where it would lose its relative accuracy.");
        // A far pole carries the rounding of z into its exponent, so the digits of e^s can all be lost while log|e^s| = Re s is known to within about |s|
        // times the rounding unit. When the largest residue, so lowered, still outweighs the bound on everything else by a factor two, |E| is at least
        // half of it over m, and when that lies beyond the double range so does the value.
        var topIndex = 0;
        for (var i = 1; i < parts.Count; i++)
            if (parts[i].Dominant.Log > parts[topIndex].Dominant.Log) topIndex = i;
        var top = parts[topIndex].Dominant;
        var lower = top.Log - top.LogError - Math.Log(2.0 * m);
        if (lower > LogMax)
        {
            var restLog = double.NegativeInfinity;
            for (var i = 0; i < parts.Count; i++)
            {
                restLog = LogAdd(restLog, parts[i].RestLog);
                if (i != topIndex) restLog = LogAdd(restLog, parts[i].Dominant.Log + parts[i].Dominant.LogError);
            }
            if (restLog <= top.Log - top.LogError - Math.Log(2))
                return NamedValue.Refuse("resource-limited:overflow", $"|E| is at least e^{lower:G6}, beyond the largest double.");
        }
        if (relative > 1e-6)
            return NamedValue.Refuse("resource-limited", $"The value is exponentially small compared with the terms of the contour sum, so double precision cannot resolve it (estimated rounding error {noiseText}).");
        var status = relative > 1e-9 ? ApproximationStatus.Estimate : ApproximationStatus.Numerical;
        var method = (m == 1 ? "" : $"multiplication theorem with m = {m} and ") + "inverse Laplace transform on a parabolic contour with residues of the poles to its right (trapezoidal rule)";
        return Finish(total, common, status, "Method: " + method + ".", $"Estimated rounding error: {noiseText}.");
    }

    /// <summary>The value scaled · e^logScale, refused when its modulus lies outside the normal double range.</summary>
    private static NamedValue Finish(Complex scaled, double logScale, ApproximationStatus status, params string[] notes)
    {
        string[] all = [Convention, ApproximationStatuses.StatusLine(status), .. notes];
        var magnitude = Complex.Abs(scaled);
        if (magnitude == 0) return NamedValue.Ok(Complex.Zero, status, all);
        var logAbs = logScale + Math.Log(magnitude);
        if (logAbs > LogMax) return NamedValue.Refuse("resource-limited:overflow", $"|E| is about e^{logAbs:G6}, beyond the largest double.");
        if (logAbs < LogMinNormal) return NamedValue.Refuse("resource-limited:underflow", $"|E| is about e^{logAbs:G6}, below the smallest normal double, where it would lose its relative accuracy.");
        return NamedValue.Ok(logScale == 0 ? scaled : Complex.FromPolarCoordinates(Math.Exp(logAbs), scaled.Phase), status, all);
    }

    /// <summary>
    /// The defining series as Sum · e^Scale. The logarithms of the terms are formed first; Scale is 0 unless the largest of them lies outside ±700, and
    /// then it is that largest logarithm, so terms far outside the double range are summed without overflow or underflow.
    /// </summary>
    private static (Complex Sum, double Scale, int Terms, double Absolute) Series(double alpha, double beta, Complex z, int limit)
    {
        var ln = ComplexLog.LogModulus(z);
        var phase = z.Phase;
        var minimum = (int)Math.Max(0, Math.Ceiling((Math.Max(3, Math.Exp(ln / alpha)) - beta) / alpha)) + 2;
        var logs = new List<(int K, int Sign, double Log)>();
        var peak = double.NegativeInfinity;
        var count = -1;
        for (var k = 0; k < limit; k++)
        {
            var (sign, log) = ReciprocalGamma.Log(alpha * k + beta);
            if (sign == 0) continue;
            var term = k * ln + log;
            logs.Add((k, sign, term));
            if (term > peak) peak = term;
            // The terms fall off faster than geometrically past the peak, so the rest is below 1e-19 of the largest term.
            if (k > minimum && term < peak - 43.75) { count = k + 1; break; }
        }
        if (count < 0) return (new Complex(double.NaN, double.NaN), 0, limit, double.NaN);
        var scale = peak is >= -700 and <= 700 ? 0 : peak;
        var sum = Complex.Zero;
        var absolute = 0.0;
        foreach (var (k, sign, term) in logs)
        {
            // The first term is 1/Gamma(beta), exact for a positive integer beta; the others are formed in logarithms.
            var magnitude = scale == 0 && k == 0 && beta >= 1 && beta <= 20 && beta == Math.Floor(beta) ? 1 / Factorial((int)beta - 1) : Math.Exp(term - scale);
            sum += sign * Complex.FromPolarCoordinates(magnitude, k * phase);
            absolute += magnitude;
        }
        return (sum, scale, count, absolute);
    }

    private static double Factorial(int n)
    {
        double result = 1;
        for (var i = 2; i <= n; i++) result *= i;
        return result;
    }

    /// <summary>
    /// The value for 0 &lt; α ≤ 2, with the sum of the absolute values of the summands as a measure of the rounding error. Also the largest residue and
    /// the logarithm of a bound on the modulus of everything else in the value.
    /// </summary>
    private static Complex Contour(double alpha, double beta, Complex z, out double absolute, out double scale, out bool overflow, out Residue dominant, out double restLog)
    {
        overflow = false;
        dominant = new Residue(double.NegativeInfinity, 0, 0);
        restLog = double.NegativeInfinity;
        absolute = 0;
        scale = 0;
        var argz = z.Phase;
        var logRadius = ComplexLog.LogModulus(z) / alpha;
        var poles = new List<(double Log, double Angle)>();
        var kLow = (int)Math.Ceiling((-Math.PI * alpha - argz) / (2 * Math.PI));
        var kHigh = (int)Math.Floor((Math.PI * alpha - argz) / (2 * Math.PI));
        for (var k = kLow; k <= kHigh; k++)
        {
            var angle = (argz + 2 * Math.PI * k) / alpha;
            if (Math.Abs(angle) < Math.PI) poles.Add((logRadius, angle));
        }
        // A pole whose modulus is itself beyond the double range, in the right half-plane, gives a residue e^s far outside it.
        foreach (var (log, angle) in poles)
            if (log > LogMax && Math.Cos(angle) > 0) { overflow = true; return Complex.Zero; }

        // The parabola parameter: the smallest on the grid that keeps every pole at least PoleClearance from Re w = 1, where w = sqrt(s/mu).
        var mu = 1.0;
        if (poles.Count > 0)
        {
            var best = -1.0;
            var chosen = 0.5;
            var found = false;
            var candidate = 0.5;
            for (var i = 0; i < 48 && !found; i++, candidate *= 1.25)
            {
                var clearance = double.MaxValue;
                foreach (var (log, angle) in poles)
                {
                    var rootRadius = Math.Exp((log - Math.Log(candidate)) / 2);
                    clearance = Math.Min(clearance, Math.Abs(rootRadius * Math.Cos(angle / 2) - 1));
                }
                if (clearance > best) { best = clearance; chosen = candidate; }
                if (clearance >= PoleClearance) { found = true; chosen = candidate; }
            }
            mu = chosen;
        }

        // The residues (1/alpha) e^s s^(1-beta) are formed in logarithms, log|residue| = Re s + (1 - beta) log|s| - log alpha. When the largest lies
        // beyond 700 the value is returned as value * e^scale with scale equal to it.
        var residues = new List<Residue>();
        foreach (var (log, angle) in poles)
        {
            var rootRadius = Math.Exp((log - Math.Log(mu)) / 2);
            if (rootRadius * Math.Cos(angle / 2) <= 1) continue; // left of the parabola: not a residue
            if (double.IsInfinity(Math.Exp(log))) continue; // Re s is far below -745 here (a pole with Re s beyond the range was refused above)
            var s = Complex.FromPolarCoordinates(1, angle) * Math.Exp(log);
            // A relative error d in the pole moves s by |s| d. The pole carries the rounding of z (or of z^(1/m) e^(2 pi i h/m)) amplified by 1/alpha, and
            // the rounding of log|s| and of its angle, each relative to their size.
            var logError = Unit * Math.Exp(log) * (4 + 2 / alpha + 2 * Math.Abs(log) + 2 * Math.Abs(angle));
            residues.Add(new Residue(s.Real + (1 - beta) * log - Math.Log(alpha), s.Imaginary + (1 - beta) * angle, logError));
        }
        foreach (var r in residues)
        {
            if (r.Log > 700 && r.Log > scale) scale = r.Log;
            if (r.Log > dominant.Log) dominant = r;
        }
        foreach (var r in residues)
            if (r != dominant) restLog = LogAdd(restLog, r.Log + r.LogError);
        var value = Complex.Zero;
        foreach (var r in residues)
        {
            if (r.Log - scale < -745) continue;
            var residue = Complex.FromPolarCoordinates(Math.Exp(r.Log - scale), r.Phase);
            value += residue;
            absolute += Complex.Abs(residue) * (1 + r.LogError / Unit);
        }

        var clearanceMin = 1.0;
        foreach (var (log, angle) in poles)
        {
            var rootRadius = Math.Exp((log - Math.Log(mu)) / 2);
            clearanceMin = Math.Min(clearanceMin, Math.Abs(rootRadius * Math.Cos(angle / 2) - 1));
        }
        var step = Math.Min(0.12, 0.15 * clearanceMin) / (1 + mu * clearanceMin / 8);
        var logMu = Math.Log(mu);
        Complex Integrand(double u)
        {
            var w = new Complex(1, u);
            var s = mu * w * w;
            var logS = logMu + 2 * Complex.Log(w);
            var numerator = Complex.Exp(s + (alpha - beta) * logS);
            var denominator = Complex.Exp(alpha * logS) - z;
            return numerator * w / denominator;
        }

        var sum = Integrand(0);
        var absSum = Complex.Abs(sum);
        var peak = absSum;
        foreach (var direction in new[] { 1.0, -1.0 })
        {
            var quiet = 0;
            for (var j = 1; j < 200_000; j++)
            {
                var f = Integrand(direction * j * step);
                sum += f;
                var size = Complex.Abs(f);
                absSum += size;
                if (size > peak) peak = size;
                if (size < 1e-19 * peak && j * step > 1) { if (++quiet >= 3) break; } else quiet = 0;
            }
        }
        var shrink = Math.Exp(-scale);
        var integral = mu / Math.PI * step * sum * shrink;
        absolute += mu / Math.PI * step * absSum * shrink;
        // The trapezoidal sum is bounded by the sum of the moduli of its terms, with a factor two for its truncation and rounding.
        restLog = LogAdd(restLog, Math.Log(2 * mu / Math.PI * step * absSum));
        return value + integral;
    }
}
