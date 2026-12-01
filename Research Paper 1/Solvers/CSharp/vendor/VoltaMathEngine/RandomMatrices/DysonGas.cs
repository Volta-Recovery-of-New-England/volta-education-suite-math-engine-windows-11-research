using System.Numerics;
using VoltaMathEngine.FunctionSpaces;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.SpecialFunctions;

namespace VoltaMathEngine.RandomMatrices;

/// <summary>
/// The joint eigenvalue density of the Gaussian β-ensembles, Π_{i&lt;j}|λᵢ − λⱼ|^β exp(−(β/4)Σλᵢ²), its normalization, and expectations under it.
/// The normalization comes from the Mehta integral ∫ Π|xᵢ − xⱼ|^{2γ} exp(−Σxᵢ²/2) dx = (2π)^{N/2} Π_{j=1}^N Γ(1 + jγ)/Γ(1 + γ) with β = 2γ, and the
/// change of scale λ = x√(2/β), which multiplies it by (2/β)^{N/2 + βN(N−1)/4}. When γ is a whole or half-whole number every Γ value is a rational
/// times a power of √π, so the integral is exact.
/// </summary>
internal static class DysonGas
{
    /// <summary>The Mehta integral in the weight exp(−Σx²/2), in floating point through log Γ.</summary>
    internal static double LogMehta(int n, double beta)
    {
        var g = beta / 2;
        var s = n / 2.0 * Math.Log(2 * Math.PI);
        for (var j = 1; j <= n; j++) s += RealSpecialFunctions.LogGamma(1 + j * g) - RealSpecialFunctions.LogGamma(1 + g);
        return s;
    }

    /// <summary>log Z for the weight exp(−(β/4)Σλ²): the Mehta integral rescaled by λ = x√(2/β).</summary>
    internal static double LogZ(int n, double beta) => LogMehta(n, beta) + (n / 2.0 + beta * n * (n - 1) / 4.0) * Math.Log(2 / beta);

    /// <summary>
    /// The Mehta integral as (rational) · 2^{e₂/2} · π^{e_π/2} when β is a whole number, so that every Γ(1 + jβ/2) is a factorial or a half-integer
    /// Γ value; null otherwise.
    /// </summary>
    internal static (Rational Coefficient, int TwoHalves, int PiHalves)? ExactMehta(int n, double beta)
    {
        if (beta != Math.Floor(beta) || beta < 1 || beta > 40) return null;
        var b = (int)beta;
        // Γ(1 + m/2) = r · π^{p/2} with p ∈ {0, 1}.
        var coefficient = Rational.One;
        var piHalves = n; // from (2π)^{N/2}
        var twoHalves = n;
        var (r1, p1) = HalfGamma(2 + b); // Γ(1 + β/2) = Γ((2 + β)/2)
        for (var j = 1; j <= n; j++)
        {
            var (r, p) = HalfGamma(2 + j * b);
            coefficient = coefficient * r / r1;
            piHalves += p - p1;
        }
        return (coefficient, twoHalves, piHalves);
    }

    /// <summary>Γ(m/2) for a whole m ≥ 1 as r · π^{p/2}.</summary>
    private static (Rational R, int P) HalfGamma(int m)
    {
        if (m % 2 == 0)
        {
            BigInteger f = BigInteger.One;
            for (var i = 2; i < m / 2; i++) f *= i;
            return (new Rational(f, 1), 0);
        }
        // Γ(k + 1/2) = (2k)!/(4^k k!) √π with m = 2k + 1.
        var k = (m - 1) / 2;
        BigInteger num = BigInteger.One, den = BigInteger.One;
        for (var i = 1; i <= 2 * k; i++) num *= i;
        for (var i = 1; i <= k; i++) den *= 4 * i;
        return (new Rational(num, den), 1);
    }

    /// <summary>log of the unordered joint density at the points; −∞ when two points coincide.</summary>
    internal static double LogDensity(double[] x, double beta)
    {
        var n = x.Length;
        var s = 0.0;
        for (var i = 0; i < n; i++)
            for (var j = i + 1; j < n; j++)
            {
                var d = Math.Abs(x[i] - x[j]);
                if (d == 0) return double.NegativeInfinity;
                s += beta * Math.Log(d);
            }
        for (var i = 0; i < n; i++) s -= beta / 4 * x[i] * x[i];
        return s - LogZ(n, beta);
    }

    /// <summary>Gauss–Hermite nodes and weights for the weight e^{−t²} (Golub–Welsch through the symmetric tridiagonal Jacobi matrix).</summary>
    internal static (double[] Nodes, double[] Weights) GaussHermite(int m)
    {
        var j = new double[m, m];
        for (var i = 0; i + 1 < m; i++) j[i, i + 1] = j[i + 1, i] = Math.Sqrt((i + 1) / 2.0);
        var (values, vectors) = PolynomialOptimization.NumericKernels.SymmetricEigen(j);
        var nodes = new double[m];
        var weights = new double[m];
        for (var k = 0; k < m; k++)
        {
            nodes[k] = values[k];
            weights[k] = Math.Sqrt(Math.PI) * vectors[0, k] * vectors[0, k];
        }
        return (nodes, weights);
    }

    /// <summary>
    /// E Σᵢ f(λᵢ) under the joint density for an even whole β, by the tensor Gauss–Hermite rule with m nodes per coordinate in the weight
    /// exp(−(β/4)λ²); the ratio of the weighted sums of f·|Δ|^β and |Δ|^β, so the normalization cancels.
    /// </summary>
    internal static (double Value, double Normalization) TensorExpectation(int n, double beta, int m, Func<double[], double> observable)
    {
        var (t, w) = GaussHermite(m);
        var scale = 2 / Math.Sqrt(beta);
        var x = t.Select(v => v * scale).ToArray();
        var idx = new int[n];
        var point = new double[n];
        double numerator = 0, denominator = 0;
        var total = (long)Math.Pow(m, n);
        for (long c = 0; c < total; c++)
        {
            var r = c;
            var weight = 1.0;
            for (var k = 0; k < n; k++) { idx[k] = (int)(r % m); r /= m; point[k] = x[idx[k]]; weight *= w[idx[k]]; }
            var vandermonde = 1.0;
            for (var i = 0; i < n; i++) for (var j = i + 1; j < n; j++) vandermonde *= Math.Pow(Math.Abs(point[i] - point[j]), beta);
            var mass = weight * vandermonde;
            denominator += mass;
            numerator += mass * observable(point);
        }
        // Normalization in the weight exp(−(β/4)λ²): each coordinate's Jacobian is the scale.
        return (numerator / denominator, denominator * Math.Pow(scale, n));
    }

    /// <summary>
    /// The N = 2 Mehta integral ∫∫|x − y|^β e^{−(x² + y²)/2} by the rotation u = (x − y)/√2, v = (x + y)/√2: the v integral is √(2π) and the u integral
    /// 2^{β/2}·2∫₀^∞ u^β e^{−u²/2} du is done by Gauss–Legendre on [0, 14] in s = √u, which keeps the kink at u = 0 off the interior of the rule.
    /// </summary>
    internal static double TwoPointQuadrature(double beta)
    {
        var (s, w) = IntegralSupport.GaussLegendre(120, 0, Math.Sqrt(14));
        var sum = 0.0;
        for (var i = 0; i < s.Length; i++)
        {
            var u = s[i] * s[i];
            sum += w[i] * 2 * s[i] * Math.Pow(u, beta) * Math.Exp(-u * u / 2);
        }
        return Math.Sqrt(2 * Math.PI) * Math.Pow(2, beta / 2) * 2 * sum;
    }
}
