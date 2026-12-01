namespace VoltaMathEngine.RandomMatrices;

/// <summary>
/// Equilibrium measures of even quartic potentials V(x) = V₀ + c₁x²/2 + c₃x⁴/4: the probability measure μ on ℝ that minimises
/// I(μ) = −∬log|x − y| dμ(x)dμ(y) + ∫V dμ. The Euler–Lagrange conditions are U(x) = 2∫log|x − y| dμ(y) − V(x) = ℓ on the support and U ≤ ℓ off it.
/// One cut: the support is [−a, a] and the density is h(x)√(a² − x²)/(2π) with h(x) = c₃x² + c₁ + c₃a²/2, where u = a² is the positive root of the
/// mass condition 3c₃u²/16 + c₁u/4 = 1; the ansatz is valid while h ≥ 0, that is h(0) ≥ 0. Two cuts (c₁ &lt; −2√c₃): in s = x² the measure is a semicircle
/// on [b², a²] with centre −c₁/c₃ and radius 2/√c₃, and the density is (c₃/(2π))|x|√((a² − x²)(x² − b²)).
/// The logarithmic potential is evaluated, not assumed: in the variable y = centre + radius·cos θ the measure is f(θ)dθ on [0, π], f is expanded in cosines
/// by the trapezoid rule, and log|z − cos θ| is integrated term by term from its Chebyshev series, which is exact for |z| ≤ 1 (log(1/2) − Σ(2/k)cos kφ cos kθ)
/// and for |z| &gt; 1 (log(|w|/2) − Σ(2/k)w^(−k)cos kθ with z = (w + 1/w)/2). A wrong density gives a potential that is not constant on the support.
/// </summary>
internal static class EquilibriumMeasure
{
    /// <summary>|h(0)| at or below this is the critical (one- to two-cut) transition.</summary>
    internal const double CriticalTolerance = 1e-10;

    /// <summary>The largest spread of U over the support points that still passes the Euler–Lagrange check.</summary>
    internal const double EulerLagrangeTolerance = 1e-10;

    /// <summary>The largest |mass − 1| that passes the mass check.</summary>
    internal const double MassTolerance = 1e-12;

    private const int CosineTerms = 16;
    private const int CosineSamples = 64;

    internal sealed record Potential(double C1, double C3, double V0)
    {
        internal double Value(double x) => V0 + C1 * x * x / 2 + C3 * x * x * x * x / 4;
        internal double Slope(double x) => C1 * x + C3 * x * x * x;
        internal double Curvature(double x) => C1 + 3 * C3 * x * x;
    }

    internal enum Regime { OneCut, Critical, MultiCut }

    /// <summary>The outcome of the one-cut solve: a² and h(0) decide the regime before any measure is built.</summary>
    internal sealed record OneCutSolve(double A2, double H0, Regime Regime);

    /// <summary>
    /// A measure written as f(θ)dθ on [0, π] in the variable s = centre + radius·cos θ, where s = x (one cut) or s = x² (two cuts, each half of the mass on one
    /// side). <see cref="Cosines"/> are the cosine coefficients of f.
    /// </summary>
    internal sealed class Measure
    {
        internal required Potential V { get; init; }
        internal required bool TwoCut { get; init; }
        internal required double A { get; init; }
        internal required double B { get; init; }
        internal required double H0 { get; init; }
        internal required double Center { get; init; }
        internal required double Radius { get; init; }
        internal required Func<double, double> F { get; init; }
        internal required double[] Cosines { get; init; }

        /// <summary>∫log|x − y| dμ(y).</summary>
        internal double LogPotential(double x)
        {
            var s = TwoCut ? x * x : x;
            return Math.PI * Cosines[0] * Math.Log(Radius) + LogCosine((s - Center) / Radius, Cosines);
        }

        /// <summary>U(x) = 2∫log|x − y| dμ(y) − V(x).</summary>
        internal double U(double x) => 2 * LogPotential(x) - V.Value(x);

        internal double Density(double x)
        {
            var ax = Math.Abs(x);
            if (!TwoCut) return ax >= A ? 0 : (V.C3 * x * x + H0) * Math.Sqrt(A * A - x * x) / (2 * Math.PI);
            return ax <= B || ax >= A ? 0 : V.C3 / (2 * Math.PI) * ax * Math.Sqrt((A * A - x * x) * (x * x - B * B));
        }

        /// <summary>The moment ∫x^k dμ by 64-point Gauss–Legendre quadrature in θ, where the integrand is a trigonometric polynomial.</summary>
        internal double Moment(int k)
        {
            if (k % 2 == 1) return 0;
            var (nodes, weights) = Rule.Value;
            var sum = 0.0;
            for (var i = 0; i < nodes.Length; i++)
            {
                var s = Center + Radius * Math.Cos(nodes[i]);
                sum += weights[i] * F(nodes[i]) * (TwoCut ? 2 * Math.Pow(s, k / 2) : Math.Pow(s, k));
            }
            return sum;
        }

        /// <summary>∫V dμ.</summary>
        internal double MeanPotential() => V.V0 * Moment(0) + V.C1 * Moment(2) / 2 + V.C3 * Moment(4) / 4;

        /// <summary>The largest cosine coefficient beyond the degree of f; f is a trigonometric polynomial of degree 4 (one cut) or 2 (two cuts).</summary>
        internal double CosineTail => Cosines.Skip(TwoCut ? 3 : 5).Select(Math.Abs).Max();
    }

    private static readonly Lazy<(double[] Nodes, double[] Weights)> Rule = new(() => FunctionSpaces.IntegralSupport.GaussLegendre(64, 0, Math.PI));

    /// <summary>The positive root of 3c₃u²/16 + c₁u/4 − 1 = 0, or null when there is none.</summary>
    internal static double? MassRoot(double c1, double c3)
    {
        if (c3 == 0) return c1 > 0 ? 4 / c1 : null;
        var qa = 3 * c3 / 16;
        var qb = c1 / 4;
        var disc = qb * qb + 4 * qa;
        if (disc < 0) return null;
        var root = qb >= 0 ? 2 / (qb + Math.Sqrt(disc)) : (-qb + Math.Sqrt(disc)) / (2 * qa);
        return root > 0 && double.IsFinite(root) ? root : null;
    }

    internal static OneCutSolve SolveOneCut(Potential v)
    {
        var u = MassRoot(v.C1, v.C3) ?? throw new InvalidOperationException("no positive root");
        var h0 = v.C1 + v.C3 * u / 2;
        var regime = Math.Abs(h0) <= CriticalTolerance ? Regime.Critical : h0 < 0 ? Regime.MultiCut : Regime.OneCut;
        return new OneCutSolve(u, h0, regime);
    }

    internal static Measure OneCut(Potential v, OneCutSolve solve)
    {
        var a = Math.Sqrt(solve.A2);
        double F(double theta)
        {
            var x = a * Math.Cos(theta);
            var s = Math.Sin(theta);
            return (v.C3 * x * x + solve.H0) * a * a * s * s / (2 * Math.PI);
        }
        return new Measure { V = v, TwoCut = false, A = a, B = 0, H0 = solve.H0, Center = 0, Radius = a, F = F, Cosines = Cosines(F) };
    }

    /// <summary>The symmetric two-cut measure for c₁ &lt; −2√c₃; null when the potential is not in that regime.</summary>
    internal static Measure? TwoCut(Potential v)
    {
        if (v.C3 <= 0) return null;
        var center = -v.C1 / v.C3;
        var radius = 2 / Math.Sqrt(v.C3);
        var b2 = center - radius;
        if (b2 <= CriticalTolerance) return null;
        var c3 = v.C3;
        double F(double theta)
        {
            var s = Math.Sin(theta);
            return c3 * radius * radius / (4 * Math.PI) * s * s;
        }
        return new Measure
        {
            V = v, TwoCut = true, A = Math.Sqrt(center + radius), B = Math.Sqrt(b2), H0 = v.C1 + v.C3 * (center + radius) / 2,
            Center = center, Radius = radius, F = F, Cosines = Cosines(F),
        };
    }

    /// <summary>Cosine coefficients of f on [0, π] by the trapezoid rule with 64 intervals, exact for trigonometric polynomials of degree below 64.</summary>
    private static double[] Cosines(Func<double, double> f)
    {
        var samples = new double[CosineSamples + 1];
        for (var j = 0; j <= CosineSamples; j++) samples[j] = f(Math.PI * j / CosineSamples);
        var c = new double[CosineTerms];
        for (var k = 0; k < CosineTerms; k++)
        {
            var sum = 0.0;
            for (var j = 0; j <= CosineSamples; j++)
            {
                var weight = j == 0 || j == CosineSamples ? 0.5 : 1;
                sum += weight * samples[j] * Math.Cos(k * Math.PI * j / CosineSamples);
            }
            c[k] = (k == 0 ? 1.0 : 2.0) * sum / CosineSamples;
        }
        return c;
    }

    /// <summary>∫₀^π log|z − cos θ| f(θ) dθ for f(θ) = Σ c_k cos kθ, from the Chebyshev series of the logarithm.</summary>
    internal static double LogCosine(double z, double[] c)
    {
        if (Math.Abs(z) <= 1)
        {
            var phi = Math.Acos(z);
            var sum = -Math.PI * Math.Log(2) * c[0];
            for (var k = 1; k < c.Length; k++) sum -= Math.PI / k * c[k] * Math.Cos(k * phi);
            return sum;
        }
        var w = z + Math.Sign(z) * Math.Sqrt(z * z - 1);
        var total = Math.PI * c[0] * Math.Log(Math.Abs(w) / 2);
        var power = 1.0;
        for (var k = 1; k < c.Length; k++)
        {
            power /= w;
            total -= Math.PI / k * c[k] * power;
        }
        return total;
    }

    // ---- the Euler–Lagrange check ----------------------------------------------------------------------------------------------------------------

    internal sealed record EulerLagrange(double Ell, double Spread, double[] SupportPoints, double[] OutsidePoints, double[] OutsideGaps, bool Passed, bool Regular);

    /// <summary>
    /// U at nine support points (one cut: x = ±0.8a, ±0.6a, ±0.4a, ±0.2a, 0; two cuts: five points on the right cut and four on the left), ℓ their mean and the spread
    /// max − min; then U − ℓ at ±1.05a, ±1.5a, ±2a (and in the gap for two cuts), which must be ≤ 0, and strictly negative for a regular measure.
    /// </summary>
    internal static EulerLagrange Check(Measure m)
    {
        double[] inside = m.TwoCut
            ? [.. new[] { 0.1, 0.3, 0.5, 0.7, 0.9 }.Select(t => m.B + t * (m.A - m.B)), .. new[] { 0.2, 0.4, 0.6, 0.8 }.Select(t => -(m.B + t * (m.A - m.B)))]
            : [.. Enumerable.Range(-4, 9).Select(j => 0.2 * j * m.A)];
        var values = inside.Select(m.U).ToArray();
        var ell = values.Average();
        var spread = values.Max() - values.Min();
        var outside = new List<double>();
        foreach (var t in new[] { 1.05, 1.5, 2.0 }) { outside.Add(t * m.A); outside.Add(-t * m.A); }
        if (m.TwoCut) { outside.Add(0); outside.Add(m.B / 2); outside.Add(-m.B / 2); }
        var gaps = outside.Select(x => m.U(x) - ell).ToArray();
        var passed = spread <= EulerLagrangeTolerance && gaps.All(g => g <= EulerLagrangeTolerance);
        var regular = gaps.All(g => g < -EulerLagrangeTolerance);
        return new EulerLagrange(ell, spread, inside, [.. outside], gaps, passed, regular);
    }

    // ---- the discrete Coulomb gas ----------------------------------------------------------------------------------------------------------------

    internal sealed record Gas(double[] Points, double Energy, double Gradient, int Iterations, bool Converged);

    /// <summary>
    /// Minimises H(x) = −Σ_{j≠k} log|x_j − x_k| + N Σ V(x_j) over N ordered points by Newton's method with a Levenberg shift and a backtracking line search.
    /// The minimiser's empirical measure tends to the equilibrium measure; for V = x²/2 it is √(2/N) times the zeros of the Hermite polynomial H_N.
    /// </summary>
    internal static Gas Coulomb(Potential v, int n, double start)
    {
        var x = new double[n];
        for (var j = 0; j < n; j++) x[j] = -start * Math.Cos(Math.PI * (j + 0.5) / n);
        var energy = Energy(v, x);
        var g = new double[n];
        var gradient = Gradient(v, x, g);
        var iterations = 0;
        while (gradient > 1e-11 * n && iterations < 200)
        {
            iterations++;
            var hessian = Hessian(v, x);
            double[]? step = null;
            for (var shift = 0.0; step is null; shift = shift == 0 ? 1e-8 * n : shift * 10)
            {
                if (shift > 1e12) break;
                step = Cholesky(hessian, shift, g);
            }
            if (step is null) break;
            var t = 1.0;
            double[] trial;
            double trialEnergy;
            while (true)
            {
                trial = [.. x.Select((xi, i) => xi - t * step[i])];
                trialEnergy = Ordered(trial) ? Energy(v, trial) : double.PositiveInfinity;
                if (trialEnergy <= energy + 1e-14 * Math.Abs(energy) || t < 1e-12) break;
                t /= 2;
            }
            if (t < 1e-12) break;
            x = trial;
            energy = trialEnergy;
            gradient = Gradient(v, x, g);
        }
        return new Gas(x, energy, gradient, iterations, gradient <= 1e-11 * n);
    }

    private static bool Ordered(double[] x)
    {
        for (var i = 1; i < x.Length; i++) if (!(x[i] > x[i - 1])) return false;
        return true;
    }

    private static double Energy(Potential v, double[] x)
    {
        var n = x.Length;
        var e = 0.0;
        for (var j = 0; j < n; j++)
        {
            e += n * v.Value(x[j]);
            for (var k = j + 1; k < n; k++) e -= 2 * Math.Log(Math.Abs(x[j] - x[k]));
        }
        return e;
    }

    private static double Gradient(Potential v, double[] x, double[] g)
    {
        var n = x.Length;
        var largest = 0.0;
        for (var j = 0; j < n; j++)
        {
            var s = n * v.Slope(x[j]);
            for (var k = 0; k < n; k++) if (k != j) s -= 2 / (x[j] - x[k]);
            g[j] = s;
            largest = Math.Max(largest, Math.Abs(s));
        }
        return largest;
    }

    private static double[,] Hessian(Potential v, double[] x)
    {
        var n = x.Length;
        var h = new double[n, n];
        for (var j = 0; j < n; j++)
        {
            var d = n * v.Curvature(x[j]);
            for (var k = 0; k < n; k++)
            {
                if (k == j) continue;
                var r = x[j] - x[k];
                var term = 2 / (r * r);
                d += term;
                h[j, k] = -term;
            }
            h[j, j] = d;
        }
        return h;
    }

    /// <summary>Solves (H + shift·I)d = g by Cholesky; null when the shifted matrix is not positive definite.</summary>
    private static double[]? Cholesky(double[,] h, double shift, double[] g)
    {
        var n = g.Length;
        var l = new double[n, n];
        for (var i = 0; i < n; i++)
        {
            for (var j = 0; j <= i; j++)
            {
                var s = h[i, j] + (i == j ? shift : 0);
                for (var k = 0; k < j; k++) s -= l[i, k] * l[j, k];
                if (i == j)
                {
                    if (!(s > 0)) return null;
                    l[i, i] = Math.Sqrt(s);
                }
                else l[i, j] = s / l[j, j];
            }
        }
        var y = new double[n];
        for (var i = 0; i < n; i++)
        {
            var s = g[i];
            for (var k = 0; k < i; k++) s -= l[i, k] * y[k];
            y[i] = s / l[i, i];
        }
        var d = new double[n];
        for (var i = n - 1; i >= 0; i--)
        {
            var s = y[i];
            for (var k = i + 1; k < n; k++) s -= l[k, i] * d[k];
            d[i] = s / l[i, i];
        }
        return d;
    }
}
