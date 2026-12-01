using System.Numerics;
using VoltaMathEngine.SpecialFunctions;
using VoltaMathEngine.Transforms.Laurent;

namespace VoltaMathEngine.RandomMatrices;

/// <summary>
/// Asymptotics of orthogonal polynomials checked against exact values: the Plancherel–Rotach form of the Hermite functions for the weight e^(−x²), the strong
/// Szegő limit of Toeplitz determinants for smooth positive symbols, and the Fisher–Hartwig root symbol |1 − e^(iθ)|^(2α), for which the Szegő hypothesis fails.
/// </summary>
internal static class OrthogonalPolynomialAsymptotics
{
    // ---- Plancherel–Rotach ------------------------------------------------------------------------------------------------------------------------

    /// <summary>The smallest normal double; e^(−x²/2) below it has lost precision (and below about e^(−745) it is zero).</summary>
    private const double SmallestNormal = 2.2250738585072014e-308;

    internal sealed record HermiteValue(double Value, bool Underflow);

    /// <summary>
    /// ψ_n(x) = e^(−x²/2)H_n(x)/√(2ⁿ n! √π), orthonormal on ℝ, by ψ_(k+1) = √(2/(k+1)) x ψ_k − √(k/(k+1)) ψ_(k−1). Scaled: the recurrence starts from 1 and
    /// carries log|scale| separately, starting at −x²/2 − (ln π)/4 and rescaling whenever a value passes 10¹⁵⁰. Unscaled: it starts from π^(−1/4)e^(−x²/2)
    /// and reports underflow when that start is below the normal range.
    /// </summary>
    internal static HermiteValue Hermite(int n, double x, bool scaled)
    {
        double logScale, previous = 0, current;
        if (scaled)
        {
            logScale = -x * x / 2 - Math.Log(Math.PI) / 4;
            current = 1;
        }
        else
        {
            var start = Math.Pow(Math.PI, -0.25) * Math.Exp(-x * x / 2);
            if (start < SmallestNormal) return new HermiteValue(start, true);
            logScale = 0;
            current = start;
        }
        for (var k = 0; k < n; k++)
        {
            var next = Math.Sqrt(2.0 / (k + 1)) * x * current - Math.Sqrt((double)k / (k + 1)) * previous;
            previous = current;
            current = next;
            if (scaled && Math.Abs(current) > 1e150)
            {
                previous /= 1e150;
                current /= 1e150;
                logScale += Math.Log(1e150);
            }
        }
        if (!scaled) return new HermiteValue(current, false);
        if (current == 0) return new HermiteValue(0, false);
        return new HermiteValue(Math.Sign(current) * Math.Exp(logScale + Math.Log(Math.Abs(current))), false);
    }

    /// <summary>The amplitude (2/(π²n))^(1/4)(sin φ)^(−1/2) of the Plancherel–Rotach form.</summary>
    internal static double Amplitude(int n, double phi) => Math.Pow(2 / (Math.PI * Math.PI * n), 0.25) / Math.Sqrt(Math.Sin(phi));

    /// <summary>The leading Plancherel–Rotach form at x = √(2n + 1) cos φ: amplitude × sin[(n/2 + 1/4)(sin 2φ − 2φ) + 3π/4].</summary>
    internal static double Leading(int n, double phi) => Amplitude(n, phi) * Math.Sin((n / 2.0 + 0.25) * (Math.Sin(2 * phi) - 2 * phi) + 3 * Math.PI / 4);

    /// <summary>The turning-point margin: φ within n^(−1/3) of 0 or π is in the Airy layer, where |x − √(2n+1)| is of order n^(−1/6).</summary>
    internal static double TurningMargin(int n) => Math.Pow(n, -1.0 / 3);

    internal sealed record PlancherelPoint(double Phi, double X, double Exact, double Leading, double ScaledError, bool Underflow);

    internal static PlancherelPoint Plancherel(int n, double phi, bool scaled)
    {
        var x = Math.Sqrt(2.0 * n + 1) * Math.Cos(phi);
        var exact = Hermite(n, x, scaled);
        var lead = Leading(n, phi);
        return new PlancherelPoint(phi, x, exact.Value, lead, n * (exact.Value - lead) / Amplitude(n, phi), exact.Underflow);
    }

    // ---- Toeplitz determinants and the strong Szegő limit -----------------------------------------------------------------------------------------

    internal const int SymbolSamples = 4096;

    /// <summary>How a symbol was classified before any determinant is taken.</summary>
    internal enum SymbolClass { Smooth, Vanishing, Jump, NotSmooth, NotFinite }

    internal sealed record SymbolAnalysis(
        SymbolClass Class,
        double Minimum,
        double Maximum,
        double JumpRatio,
        double LogTail,
        Complex[] Coefficients,
        Complex[] LogCoefficients,
        double V0,
        double LogE,
        double SobolevHalf);

    /// <summary>
    /// Samples f at 4096 (and for the jump test 8192) equally spaced angles. A zero or a sign change is a Fisher–Hartwig singularity (seen directly, or as coefficients of log f decaying only like 1/k while min f is below 10⁻² max f); so is a jump, seen as the
    /// largest step between neighbouring samples not halving when the grid is refined. Otherwise the Fourier coefficients V_k of log f are taken by FFT, and the
    /// symbol is smooth enough for the strong Szegő theorem when they have decayed to rounding level by k = 1024 (the theorem needs Σ|k||V_k|² finite; an
    /// analytic symbol has geometric decay).
    /// </summary>
    internal static SymbolAnalysis Analyse(Func<double, double> f)
    {
        var m = SymbolSamples;
        var values = new double[m];
        for (var j = 0; j < m; j++) values[j] = f(2 * Math.PI * j / m);
        var fine = new double[2 * m];
        for (var j = 0; j < 2 * m; j++) fine[j] = j % 2 == 0 ? values[j / 2] : f(Math.PI * j / m);
        var min = fine.Min();
        var max = fine.Max();
        if (fine.Any(v => !double.IsFinite(v))) return Empty(SymbolClass.NotFinite, min, max);
        if (min <= 0) return Empty(SymbolClass.Vanishing, min, max);
        var step = MaxStep(values);
        var fineStep = MaxStep(fine);
        var ratio = step == 0 ? 0 : fineStep / step;
        if (step > 1e-6 * max && ratio > 0.75) return Empty(SymbolClass.Jump, min, max, ratio);
        var coefficients = Transform(values);
        var logs = Transform([.. values.Select(v => Math.Log(v))]);
        var largest = Enumerable.Range(0, m / 2).Max(k => logs[k].Magnitude);
        var tail = Enumerable.Range(m / 4, m / 4).Max(k => logs[k].Magnitude);
        double logE = 0, sobolev = 0;
        for (var k = 1; k < m / 2; k++)
        {
            // for a real symbol V_(−k) is the conjugate of V_k, so k V_k V_(−k) = k|V_k|²
            var term = k * logs[k].Magnitude * logs[k].Magnitude;
            logE += term;
            sobolev += term;
        }
        // a zero between the samples leaves f positive on the grid, but log f then has a logarithmic singularity, whose coefficients decay only like 1/k
        // (|V_k| ≈ α/k for |θ − θ₀|^(2α)), and f dips far below its maximum
        var cls = tail <= 1e-13 * Math.Max(1, largest) ? SymbolClass.Smooth
            : min <= 1e-2 * max && tail * (m / 4) >= 1e-2 ? SymbolClass.Vanishing
            : SymbolClass.NotSmooth;
        return new SymbolAnalysis(cls, min, max, ratio, tail, coefficients, logs, logs[0].Real, logE, sobolev);
    }

    private static SymbolAnalysis Empty(SymbolClass cls, double min, double max, double ratio = 0) => new(cls, min, max, ratio, 0, [], [], 0, 0, 0);

    private static double MaxStep(double[] v)
    {
        var largest = 0.0;
        for (var j = 0; j < v.Length; j++) largest = Math.Max(largest, Math.Abs(v[(j + 1) % v.Length] - v[j]));
        return largest;
    }

    /// <summary>c_k = (1/M)Σ f(θ_j)e^(−ikθ_j), indexed k = 0 … M − 1 (negative k at M + k).</summary>
    private static Complex[] Transform(double[] values)
    {
        var a = values.Select(v => new Complex(v, 0)).ToArray();
        LaurentSampling.Fft(a, false);
        for (var k = 0; k < a.Length; k++) a[k] /= a.Length;
        return a;
    }

    internal static Complex Coefficient(Complex[] c, int k) => k >= 0 ? c[k] : c[c.Length + k];

    internal sealed record Determinant(double Log, int Sign);

    /// <summary>log|det| and the sign of det of the n×n Toeplitz matrix [c_(j−k)], by LU with partial pivoting in complex arithmetic.</summary>
    internal static Determinant Toeplitz(Func<int, Complex> c, int n)
    {
        var m = new Complex[n, n];
        for (var j = 0; j < n; j++) for (var k = 0; k < n; k++) m[j, k] = c(j - k);
        var log = 0.0;
        var phase = Complex.One;
        for (var k = 0; k < n; k++)
        {
            var pivot = k;
            for (var i = k + 1; i < n; i++) if (m[i, k].Magnitude > m[pivot, k].Magnitude) pivot = i;
            if (m[pivot, k] == Complex.Zero) return new Determinant(double.NegativeInfinity, 0);
            if (pivot != k)
            {
                for (var j = 0; j < n; j++) (m[k, j], m[pivot, j]) = (m[pivot, j], m[k, j]);
                phase = -phase;
            }
            var p = m[k, k];
            log += Math.Log(p.Magnitude);
            phase *= p / p.Magnitude;
            for (var i = k + 1; i < n; i++)
            {
                var factor = m[i, k] / p;
                if (factor == Complex.Zero) continue;
                for (var j = k; j < n; j++) m[i, j] -= factor * m[k, j];
            }
        }
        // the determinant of a Hermitian matrix is real; the phase is ±1 up to rounding
        return new Determinant(log, phase.Real >= 0 ? 1 : -1);
    }

    /// <summary>eˣ − 1 without cancellation for small x.</summary>
    internal static double ExpMinusOne(double x)
        => Math.Abs(x) < 1e-5 ? x + x * x / 2 + x * x * x / 6 : Math.Exp(x) - 1;

    /// <summary>I_k(x) by its power series Σ (x/2)^(2m+k)/(m!(m+k)!), summed until the terms are below rounding.</summary>
    internal static double BesselISeries(int k, double x)
    {
        var half = x / 2;
        var term = Math.Pow(half, k);
        for (var j = 1; j <= k; j++) term /= j;
        var sum = term;
        for (var m = 1; m < 500; m++)
        {
            term *= half * half / (m * (double)(m + k));
            sum += term;
            if (Math.Abs(term) <= 1e-18 * Math.Abs(sum)) break;
        }
        return sum;
    }

    // ---- the Fisher–Hartwig root symbol ------------------------------------------------------------------------------------------------------------

    /// <summary>c_k of |1 − e^(iθ)|^(2α) = (2 − 2cos θ)^α: (−1)^k Γ(1 + 2α)/(Γ(1 + α + k)Γ(1 + α − k)), with the reflection formula once 1 + α − k ≤ 0.</summary>
    internal static double FisherHartwigCoefficient(double alpha, int k)
    {
        k = Math.Abs(k);
        if (1 + alpha - k > 0)
            return (k % 2 == 0 ? 1 : -1) * Math.Exp(RealSpecialFunctions.LogGamma(1 + 2 * alpha) - RealSpecialFunctions.LogGamma(1 + alpha + k) - RealSpecialFunctions.LogGamma(1 + alpha - k))
                * Math.Sign(RealSpecialFunctions.Gamma(1 + 2 * alpha)) * Math.Sign(RealSpecialFunctions.Gamma(1 + alpha - k));
        // 1/Γ(1 + α − k) = Γ(k − α) sin(π(1 + α − k))/π and sin(π(1 + α − k)) = −(−1)^k sin(πα), so c_k = −Γ(1 + 2α)Γ(k − α) sin(πα)/(πΓ(1 + α + k))
        var s = Math.Sin(Math.PI * alpha);
        if (alpha == Math.Floor(alpha)) return 0;
        return -Math.Sign(RealSpecialFunctions.Gamma(1 + 2 * alpha)) * s / Math.PI
            * Math.Exp(RealSpecialFunctions.LogGamma(1 + 2 * alpha) + RealSpecialFunctions.LogGamma(k - alpha) - RealSpecialFunctions.LogGamma(1 + alpha + k));
    }

    /// <summary>log D_n for the root symbol from the closed form D_n = Π_(k=0)^(n−1) Γ(k + 1)Γ(k + 1 + 2α)/Γ(k + 1 + α)².</summary>
    internal static double FisherHartwigLogProduct(double alpha, int n)
    {
        var sum = 0.0;
        for (var k = 0; k < n; k++)
            sum += RealSpecialFunctions.LogGamma(k + 1) + RealSpecialFunctions.LogGamma(k + 1 + 2 * alpha) - 2 * RealSpecialFunctions.LogGamma(k + 1 + alpha);
        return sum;
    }

    /// <summary>
    /// log G(1 + z) for real z &gt; −1, G the Barnes G-function: for z ≥ 0 by DLMF 5.17.4,
    /// log G(1 + z) = (z/2) log 2π − z(z + 1)/2 + z log Γ(1 + z) − ∫₀^z log Γ(1 + t) dt, the integral by 40-point Gauss–Legendre on unit panels;
    /// for −1 &lt; z &lt; 0 by G(2 + z) = Γ(1 + z) G(1 + z).
    /// </summary>
    internal static double LogBarnesG1p(double z)
    {
        if (z <= -1) throw new ArgumentOutOfRangeException(nameof(z));
        if (z < 0) return LogBarnesG1p(z + 1) - RealSpecialFunctions.LogGamma(1 + z);
        var integral = 0.0;
        for (var a = 0.0; a < z; a += 1)
        {
            var (x, w) = FunctionSpaces.IntegralSupport.GaussLegendre(40, a, Math.Min(z, a + 1));
            for (var i = 0; i < x.Length; i++) integral += w[i] * RealSpecialFunctions.LogGamma(1 + x[i]);
        }
        return z / 2 * Math.Log(2 * Math.PI) - z * (z + 1) / 2 + z * RealSpecialFunctions.LogGamma(1 + z) - integral;
    }

    /// <summary>log E for the root symbol: E = G(1 + α)²/G(1 + 2α), the constant in D_n ~ E n^(α²) (Widom; Deift–Its–Krasovsky (1.10)).</summary>
    internal static double FisherHartwigLogConstant(double alpha) => 2 * LogBarnesG1p(alpha) - LogBarnesG1p(2 * alpha);

    /// <summary>c_k by the midpoint rule with M = 2²⁰ nodes on (2 sin(θ/2))^(2α) cos kθ; it converges like M^(−1−2α) because of the zero at θ = 0.</summary>
    internal static double[] FisherHartwigMidpoint(double alpha, int kmax, int nodes = 1 << 20)
    {
        var sums = new double[kmax + 1];
        for (var j = 0; j < nodes; j++)
        {
            var theta = 2 * Math.PI * (j + 0.5) / nodes;
            var f = Math.Pow(2 * Math.Sin(theta / 2), 2 * alpha);
            var c = Math.Cos(theta);
            double previous = 1, current = c;
            sums[0] += f;
            for (var k = 1; k <= kmax; k++)
            {
                sums[k] += f * current;
                (previous, current) = (current, 2 * c * current - previous);
            }
        }
        return [.. sums.Select(s => s / nodes)];
    }
}
