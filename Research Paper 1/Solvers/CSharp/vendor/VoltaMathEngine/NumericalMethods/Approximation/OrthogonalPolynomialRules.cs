using System.Globalization;
using System.Numerics;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.SpecialFunctions;

namespace VoltaMathEngine.NumericalMethods.Approximation;

/// <summary>
/// Recurrence coefficients of the monic orthogonal polynomials of a positive measure: p₋₁ = 0, p₀ = 1 and p_{k+1}(x) = (x − α_k) p_k(x) − β_k p_{k−1}(x).
/// <see cref="Mu0"/> is the zeroth moment ∫dμ, which is not a recurrence coefficient; <c>Beta[0]</c> is 0 by convention and β_k = ‖p_k‖² / ‖p_{k−1}‖² for k ≥ 1.
/// The weight and interval are stated with every set, and <see cref="Route"/> names how the numbers were obtained.
/// </summary>
public sealed record RecurrenceCoefficients(
    IReadOnlyList<double> Alpha,
    IReadOnlyList<double> Beta,
    double Mu0,
    string Weight,
    string Interval,
    string Route,
    ApproximationStatus Status,
    string? Refusal = null,
    string Message = "",
    double ErrorFigure = double.NaN)
{
    public int Count => Alpha.Count;
    public bool IsRefused => Refusal is not null;
}

/// <summary>Recurrence coefficients in exact rational arithmetic, with the same conventions as <see cref="RecurrenceCoefficients"/>.</summary>
public sealed record ExactRecurrence(IReadOnlyList<Rational> Alpha, IReadOnlyList<Rational> Beta, string Weight, string Interval, string Route);

/// <summary>
/// A quadrature rule Σ w_i f(x_i) for ∫ f dμ. <see cref="ExactnessDegree"/> is the largest degree of polynomial the rule integrates exactly in exact arithmetic:
/// 2n − 1 for n-point Gauss, 2n − 2 for Gauss–Radau and 2n − 3 for Gauss–Lobatto.
/// </summary>
public sealed record GaussRule(
    IReadOnlyList<double> Nodes,
    IReadOnlyList<double> Weights,
    int ExactnessDegree,
    string Kind,
    string Route,
    string Weight,
    string Interval,
    ApproximationStatus Status,
    string? Refusal = null,
    string Message = "",
    int RequestedPoints = 0)
{
    public int Count => Nodes.Count;
    public bool IsRefused => Refusal is not null;

    /// <summary>Σ w_i f(x_i).</summary>
    public double Apply(Func<double, double> f)
    {
        ArgumentNullException.ThrowIfNull(f);
        var sum = 0.0;
        for (var i = 0; i < Nodes.Count; i++) sum += Weights[i] * f(Nodes[i]);
        return sum;
    }
}

/// <summary>A positive discrete measure Σ w_i δ(x − x_i).</summary>
public sealed record DiscreteMeasure(IReadOnlyList<double> Points, IReadOnlyList<double> Weights);

/// <summary>Which eigensolver Golub–Welsch uses.</summary>
public enum GaussEigenRoute
{
    /// <summary>Implicit QL on the tridiagonal Jacobi matrix, tracking only the first eigenvector components: O(n²).</summary>
    Tridiagonal,
    /// <summary>A dense symmetric eigensolver on the Jacobi matrix: O(n³), refused above the dense dimension bound.</summary>
    Dense,
}

/// <summary>
/// Recurrence coefficients for classical and general positive weights, and Gauss, Gauss–Radau and Gauss–Lobatto rules by Golub–Welsch. Classical weights
/// have closed forms. A general weight is discretized by double-exponential quadrature, which resolves integrable endpoint singularities and infinite
/// intervals, and the coefficients come from Lanczos on the discrete measure. Modified moments against a known family go through the modified Chebyshev
/// algorithm. Raw moments are never the default: in floating point their conditioning is measured and reported, and rational raw moments are processed exactly.
/// </summary>
public static class OrthogonalPolynomialRules
{
    private const double Eps = 2.220446049250313e-16;

    /// <summary>The largest number of recurrence coefficients or Gauss points any route here computes.</summary>
    public const int MaximumCount = 20_000;

    // ---------------------------------------------------------------- classical closed forms

    /// <summary>
    /// The Jacobi weight (1 − x)^a (1 + x)^b on [−1, 1], a, b &gt; −1. μ₀ = 2^{a+b+1} Γ(a+1) Γ(b+1) / Γ(a+b+2). Legendre is a = b = 0, Chebyshev of the
    /// first kind a = b = −1/2, of the second kind a = b = 1/2, and Gegenbauer with parameter λ is a = b = λ − 1/2.
    /// </summary>
    public static RecurrenceCoefficients Jacobi(int n, double a, double b)
    {
        var weight = string.Create(CultureInfo.InvariantCulture, $"(1 − x)^{a:G17} (1 + x)^{b:G17}");
        if (!Valid(n, out var refusal)) return Refused(weight, "[−1, 1]", "closed form", refusal);
        if (!(a > -1) || !(b > -1) || !double.IsFinite(a) || !double.IsFinite(b))
            return Refused(weight, "[−1, 1]", "closed form", "The Jacobi weight needs both exponents greater than −1; otherwise its zeroth moment is infinite.", ApproximationCodes.WeightMomentsInfinite);
        var alpha = new double[n];
        var beta = new double[n];
        for (var k = 0; k < n; k++)
        {
            double s = 2.0 * k + a + b;
            alpha[k] = k == 0 ? (b - a) / (a + b + 2) : (b * b - a * a) / (s * (s + 2));
            if (k == 1) beta[k] = 4 * (1 + a) * (1 + b) / ((2 + a + b) * (2 + a + b) * (3 + a + b));
            else if (k >= 2) beta[k] = 4 * k * (k + a) * (k + b) * (k + a + b) / (s * s * (s + 1) * (s - 1));
        }
        var mu0 = JacobiMu0(a, b);
        return new(alpha, beta, mu0, weight, "[−1, 1]", "closed form", ApproximationStatus.Numerical,
            Message: "Closed-form Jacobi coefficients, monic normalization, evaluated in double precision.");
    }

    /// <summary>The Legendre weight 1 on [−1, 1]: α_k = 0, β_k = k² / (4k² − 1), μ₀ = 2.</summary>
    public static RecurrenceCoefficients Legendre(int n) => Jacobi(n, 0, 0) with { Weight = "1" };

    /// <summary>The Gegenbauer weight (1 − x²)^{λ − 1/2} on [−1, 1], λ &gt; −1/2.</summary>
    public static RecurrenceCoefficients Gegenbauer(int n, double lambda) => Jacobi(n, lambda - 0.5, lambda - 0.5);

    /// <summary>The generalized Laguerre weight x^a e^{−x} on [0, ∞), a &gt; −1: α_k = 2k + a + 1, β_k = k(k + a), μ₀ = Γ(a + 1).</summary>
    public static RecurrenceCoefficients Laguerre(int n, double a = 0)
    {
        var weight = string.Create(CultureInfo.InvariantCulture, $"x^{a:G17} e^(−x)");
        if (!Valid(n, out var refusal)) return Refused(weight, "[0, ∞)", "closed form", refusal);
        if (!(a > -1) || !double.IsFinite(a))
            return Refused(weight, "[0, ∞)", "closed form", "The Laguerre weight needs a > −1; otherwise its zeroth moment is infinite.", ApproximationCodes.WeightMomentsInfinite);
        var alpha = Enumerable.Range(0, n).Select(k => 2.0 * k + a + 1).ToArray();
        var beta = Enumerable.Range(0, n).Select(k => k * (k + a)).ToArray();
        return new(alpha, beta, Math.Exp(SpecialFunctionsLog(a + 1)), weight, "[0, ∞)", "closed form", ApproximationStatus.Numerical,
            Message: "Closed-form Laguerre coefficients, monic normalization.");
    }

    /// <summary>
    /// The Hermite weight on (−∞, ∞): e^{−x²} with β_k = k/2 and μ₀ = √π for the physicists' convention, e^{−x²/2} with β_k = k and μ₀ = √(2π) for the
    /// probabilists'. α_k = 0 in both.
    /// </summary>
    public static RecurrenceCoefficients Hermite(int n, HermiteConvention convention = HermiteConvention.Physicists)
    {
        var physicists = convention == HermiteConvention.Physicists;
        var weight = physicists ? "e^(−x²)" : "e^(−x²/2)";
        if (!Valid(n, out var refusal)) return Refused(weight, "(−∞, ∞)", "closed form", refusal);
        var beta = Enumerable.Range(0, n).Select(k => physicists ? k / 2.0 : k).ToArray();
        return new(new double[n], beta, physicists ? Math.Sqrt(Math.PI) : Math.Sqrt(2 * Math.PI), weight, "(−∞, ∞)", "closed form", ApproximationStatus.Numerical,
            Message: "Closed-form Hermite coefficients, monic normalization.");
    }

    /// <summary>The Jacobi recurrence in exact rational arithmetic for rational exponents a, b &gt; −1 (μ₀ involves Γ and is not rational, so it is not included).</summary>
    public static ExactRecurrence? JacobiExact(int n, Rational a, Rational b)
    {
        var minusOne = new Rational(-1, 1);
        if (n < 1 || n > 2000 || a <= minusOne || b <= minusOne) return null;
        var one = Rational.One; var two = new Rational(2, 1); var four = new Rational(4, 1);
        var alpha = new Rational[n];
        var beta = new Rational[n];
        beta[0] = Rational.Zero;
        for (var k = 0; k < n; k++)
        {
            var kk = new Rational(k, 1);
            var s = two * kk + a + b;
            alpha[k] = k == 0 ? (b - a) / (a + b + two) : (b * b - a * a) / (s * (s + two));
            if (k == 1) beta[k] = four * (one + a) * (one + b) / ((two + a + b) * (two + a + b) * (new Rational(3, 1) + a + b));
            else if (k >= 2) beta[k] = four * kk * (kk + a) * (kk + b) * (kk + a + b) / (s * s * (s + one) * (s - one));
        }
        return new(alpha, beta, $"(1 − x)^{a} (1 + x)^{b}", "[−1, 1]", "exact closed form");
    }

    /// <summary>The Laguerre recurrence in exact rational arithmetic for rational a &gt; −1.</summary>
    public static ExactRecurrence? LaguerreExact(int n, Rational a)
    {
        if (n < 1 || n > 2000 || a <= new Rational(-1, 1)) return null;
        var alpha = Enumerable.Range(0, n).Select(k => new Rational(2 * k + 1, 1) + a).ToArray();
        var beta = Enumerable.Range(0, n).Select(k => new Rational(k, 1) * (new Rational(k, 1) + a)).ToArray();
        return new(alpha, beta, $"x^{a} e^(−x)", "[0, ∞)", "exact closed form");
    }

    /// <summary>The Hermite recurrence in exact rational arithmetic.</summary>
    public static ExactRecurrence? HermiteExact(int n, HermiteConvention convention = HermiteConvention.Physicists)
    {
        if (n < 1 || n > 2000) return null;
        var physicists = convention == HermiteConvention.Physicists;
        var beta = Enumerable.Range(0, n).Select(k => new Rational(k, physicists ? 2 : 1)).ToArray();
        return new(Enumerable.Repeat(Rational.Zero, n).ToArray(), beta, physicists ? "e^(−x²)" : "e^(−x²/2)", "(−∞, ∞)", "exact closed form");
    }

    /// <summary>The recurrence of a weight on [−1, 1] carried to [lo, hi] by x ↦ lo + (hi − lo)(x + 1)/2, with the weight function composed with the inverse map.</summary>
    public static RecurrenceCoefficients MapToInterval(RecurrenceCoefficients rc, double lo, double hi)
    {
        ArgumentNullException.ThrowIfNull(rc);
        if (rc.IsRefused) return rc;
        var half = (hi - lo) / 2; var mid = (hi + lo) / 2;
        return rc with
        {
            Alpha = rc.Alpha.Select(v => mid + half * v).ToArray(),
            Beta = rc.Beta.Select(v => half * half * v).ToArray(),
            Mu0 = rc.Mu0 * Math.Abs(half),
            Interval = string.Create(CultureInfo.InvariantCulture, $"[{lo:G17}, {hi:G17}]"),
        };
    }

    // ---------------------------------------------------------------- moments

    /// <summary>
    /// The modified Chebyshev algorithm: from the 2n modified moments m_l = ∫ π_l dμ against a reference family π with recurrence
    /// π_{l+1} = (x − a_l) π_l − b_l π_{l−1} (given by <paramref name="reference"/>, which needs at least 2n coefficients), the first n pairs (α_k, β_k) in O(n²).
    /// The sensitivity of the result to rounding in the moments is measured by rerunning on perturbed moments; when the forward error that implies is
    /// above 1e-12 relative, the status is unverified.
    /// </summary>
    public static RecurrenceCoefficients FromModifiedMoments(IReadOnlyList<double> moments, RecurrenceCoefficients reference, string weight = "given by modified moments", string interval = "as for the reference family")
    {
        ArgumentNullException.ThrowIfNull(moments);
        ArgumentNullException.ThrowIfNull(reference);
        return MomentRoute(moments, reference.Alpha, reference.Beta, weight, interval, "modified Chebyshev");
    }

    /// <summary>
    /// The Chebyshev algorithm on raw moments m_l = ∫ x^l dμ. The moment map is exponentially ill-conditioned, so this is never the default: the measured
    /// sensitivity decides whether the result is numerical or unverified.
    /// </summary>
    public static RecurrenceCoefficients FromRawMoments(IReadOnlyList<double> moments, string weight = "given by raw moments", string interval = "unstated")
    {
        ArgumentNullException.ThrowIfNull(moments);
        var zeros = new double[moments.Count];
        return MomentRoute(moments, zeros, zeros, weight, interval, "raw-moment Chebyshev");
    }

    /// <summary>
    /// The Chebyshev algorithm on rational raw moments in exact arithmetic, which removes the ill-conditioning entirely. Returns null when the moments do
    /// not define a positive measure up to the requested length (a Hankel determinant is zero or negative); <paramref name="terminatedAt"/> then says where.
    /// </summary>
    public static ExactRecurrence? FromRawMomentsExact(IReadOnlyList<Rational> moments, out int terminatedAt, string weight = "given by raw moments", string interval = "unstated")
    {
        ArgumentNullException.ThrowIfNull(moments);
        terminatedAt = -1;
        var n = moments.Count / 2;
        if (n < 1 || n > 400) return null;
        var zeros = new Rational[2 * n];
        Array.Fill(zeros, Rational.Zero);
        var (alpha, beta, stop) = ChebyshevAlgorithm(moments, zeros, zeros, n, static (x, y) => x + y, static (x, y) => x - y, static (x, y) => x * y, static (x, y) => x / y, static x => x > Rational.Zero, Rational.Zero);
        if (stop >= 0) { terminatedAt = stop; return null; }
        return new(alpha, beta, weight, interval, "exact raw-moment Chebyshev");
    }

    private static RecurrenceCoefficients MomentRoute(IReadOnlyList<double> moments, IReadOnlyList<double> a, IReadOnlyList<double> b, string weight, string interval, string route)
    {
        var n = moments.Count / 2;
        if (n < 1) return Refused(weight, interval, route, "At least two moments are needed for one recurrence pair.");
        if (n > 2000) return Refused(weight, interval, route, "At most 4000 moments are accepted.");
        if (a.Count < 2 * n || b.Count < 2 * n) return Refused(weight, interval, route, $"The reference family needs at least {2 * n} recurrence coefficients for {2 * n} moments.");
        if (moments.Take(2 * n).Any(static m => !double.IsFinite(m)))
            return Refused(weight, interval, route, "A moment is not finite.", ApproximationCodes.WeightMomentsInfinite);
        if (!(moments[0] > 0)) return Refused(weight, interval, route, "The zeroth moment must be positive.", ApproximationCodes.WeightNonpositive);
        var (alpha, beta, stop) = ChebyshevAlgorithm(moments, a, b, n, static (x, y) => x + y, static (x, y) => x - y, static (x, y) => x * y, static (x, y) => x / y, static x => x > 0, 0.0);
        if (stop == 0) return Refused(weight, interval, route, "The moments do not define a positive measure.", ApproximationCodes.WeightNonpositive);
        var count = stop < 0 ? n : stop;
        alpha = alpha.Take(count).ToArray(); beta = beta.Take(count).ToArray();

        // Sensitivity: perturb each moment by a few units in the last place with two sign patterns and see how far the coefficients move.
        var worst = 0.0;
        foreach (var pattern in new Func<int, double>[] { static l => l % 2 == 0 ? 1 : -1, static l => (l / 2) % 2 == 0 ? 1 : -1 })
        {
            var perturbed = moments.Take(2 * count).Select((m, l) => m * (1 + 4 * Eps * pattern(l))).ToArray();
            var (pa, pb, _) = ChebyshevAlgorithm(perturbed, a, b, count, static (x, y) => x + y, static (x, y) => x - y, static (x, y) => x * y, static (x, y) => x / y, static x => x > 0, 0.0);
            var scale = Math.Max(1, alpha.Select(Math.Abs).DefaultIfEmpty(0).Max());
            for (var k = 0; k < count; k++)
            {
                if (k < pa.Length && double.IsFinite(pa[k])) worst = Math.Max(worst, Math.Abs(pa[k] - alpha[k]) / scale); else worst = double.PositiveInfinity;
                if (k >= 1) worst = k < pb.Length && double.IsFinite(pb[k]) ? Math.Max(worst, Math.Abs(pb[k] - beta[k]) / Math.Abs(beta[k])) : double.PositiveInfinity;
            }
        }
        var status = worst <= 1e-12 ? ApproximationStatus.Numerical : ApproximationStatus.Unverified;
        var terminated = stop > 0 ? $" The moments define a positive measure only up to {stop} coefficients, so the recurrence stops there." : "";
        var message = string.Create(CultureInfo.InvariantCulture,
            $"{route} algorithm on {2 * n} moments. Perturbing the moments by 4 units in the last place moved the coefficients by up to {worst:G3} relative{(status == ApproximationStatus.Unverified ? ", so they are not reliable at this length in double precision; give the moments as exact fractions or use a discretized weight" : "")}.{terminated}");
        return new(alpha, beta, moments[0], weight, interval, route, status, Message: message, ErrorFigure: worst);
    }

    /// <summary>
    /// The (modified) Chebyshev algorithm with σ_{k,l} = ∫ p_k π_l dμ. Returns the first index k at which σ_{k,k} is not positive (the measure is not positive
    /// there, or the moments ran out of precision), or −1 when all n pairs were computed.
    /// </summary>
    private static (T[] Alpha, T[] Beta, int Stop) ChebyshevAlgorithm<T>(IReadOnlyList<T> m, IReadOnlyList<T> a, IReadOnlyList<T> b, int n,
        Func<T, T, T> add, Func<T, T, T> sub, Func<T, T, T> mul, Func<T, T, T> div, Func<T, bool> positive, T zero)
    {
        var alpha = new T[n];
        var beta = new T[n];
        Array.Fill(beta, zero);
        var width = 2 * n;
        var prev = new T[width];   // σ_{k−2, ·}
        Array.Fill(prev, zero);
        var cur = m.Take(width).ToArray(); // σ_{k−1, ·}, starting with σ_{0, l} = m_l
        if (!positive(cur[0])) return (alpha, beta, 0);
        alpha[0] = add(a[0], div(cur[1], cur[0]));
        for (var k = 1; k < n; k++)
        {
            var next = new T[width];
            Array.Fill(next, zero);
            for (var l = k; l <= width - k - 1; l++)
            {
                var v = sub(cur[l + 1], mul(sub(alpha[k - 1], a[l]), cur[l]));
                v = sub(v, mul(beta[k - 1], prev[l]));
                v = add(v, mul(b[l], cur[l - 1]));
                next[l] = v;
            }
            if (!positive(next[k])) return (alpha, beta, k);
            alpha[k] = sub(add(a[k], div(next[k + 1], next[k])), div(cur[k], cur[k - 1]));
            beta[k] = div(next[k], cur[k - 1]);
            prev = cur; cur = next;
        }
        return (alpha, beta, -1);
    }

    // ---------------------------------------------------------------- discrete measures

    /// <summary>
    /// Lanczos with full reorthogonalization on a discrete measure: the Jacobi matrix of the measure is the tridiagonal form of diag(x) started from √w.
    /// When the measure has fewer than n support points the recurrence stops at that count, which is reported.
    /// </summary>
    public static RecurrenceCoefficients Lanczos(DiscreteMeasure measure, int n, string weight = "discrete measure", string interval = "the support points")
        => Discrete(measure, n, weight, interval, lanczos: true);

    /// <summary>The discretized Stieltjes procedure on a discrete measure: inner products of the recurrence evaluated at the support points.</summary>
    public static RecurrenceCoefficients Stieltjes(DiscreteMeasure measure, int n, string weight = "discrete measure", string interval = "the support points")
        => Discrete(measure, n, weight, interval, lanczos: false);

    private static RecurrenceCoefficients Discrete(DiscreteMeasure measure, int n, string weight, string interval, bool lanczos)
    {
        ArgumentNullException.ThrowIfNull(measure);
        var route = lanczos ? "Lanczos" : "Stieltjes";
        if (!Valid(n, out var refusal)) return Refused(weight, interval, route, refusal);
        var x = measure.Points; var w = measure.Weights;
        if (x.Count != w.Count || x.Count == 0) return Refused(weight, interval, route, "The measure needs the same positive number of points and weights.");
        if (x.Any(static v => !double.IsFinite(v)) || w.Any(static v => !double.IsFinite(v))) return Refused(weight, interval, route, "A point or weight is not finite.");
        if (w.Any(static v => v < 0) || w.All(static v => v == 0)) return Refused(weight, interval, route, "Every weight must be nonnegative and at least one positive.", ApproximationCodes.WeightNonpositive);
        var support = x.Where((_, i) => w[i] > 0).Distinct().Count();
        var count = Math.Min(n, support);
        var (alpha, beta) = lanczos ? LanczosCore(x, w, count) : StieltjesCore(x, w, count);
        count = alpha.Length;
        var mu0 = w.Sum();
        var message = count < n
            ? $"The measure has {support} support points, so the recurrence stops after {count} coefficients and the Gauss rule can have at most {count} nodes."
            : $"{route} on a discrete measure with {x.Count} points.";
        return new(alpha, beta, mu0, weight, interval, route, ApproximationStatus.Numerical, Message: message);
    }

    private static (double[] Alpha, double[] Beta) LanczosCore(IReadOnlyList<double> x, IReadOnlyList<double> w, int n)
    {
        var m = x.Count;
        var mu0 = w.Sum();
        var q = new List<double[]>(n);
        var first = new double[m];
        for (var i = 0; i < m; i++) first[i] = Math.Sqrt(w[i] / mu0);
        q.Add(first);
        var alpha = new List<double>(n);
        var beta = new List<double>(n) { 0 };
        for (var k = 0; k < n; k++)
        {
            var qk = q[k];
            var v = new double[m];
            for (var i = 0; i < m; i++) v[i] = x[i] * qk[i];
            var a = 0.0;
            for (var i = 0; i < m; i++) a += qk[i] * v[i];
            alpha.Add(a);
            if (k == n - 1) break;
            for (var i = 0; i < m; i++) v[i] -= a * qk[i] + (k > 0 ? Math.Sqrt(beta[k]) * q[k - 1][i] : 0);
            // Two passes of full reorthogonalization keep the basis orthonormal to working precision.
            for (var pass = 0; pass < 2; pass++)
                foreach (var qj in q)
                {
                    var dot = 0.0;
                    for (var i = 0; i < m; i++) dot += qj[i] * v[i];
                    for (var i = 0; i < m; i++) v[i] -= dot * qj[i];
                }
            var norm2 = 0.0;
            for (var i = 0; i < m; i++) norm2 += v[i] * v[i];
            var scale = x.Max(static v => Math.Abs(v));
            if (norm2 <= (64 * Eps * Math.Max(scale, 1e-300)) * (64 * Eps * Math.Max(scale, 1e-300)) * m) break;
            beta.Add(norm2);
            var inv = 1 / Math.Sqrt(norm2);
            for (var i = 0; i < m; i++) v[i] *= inv;
            q.Add(v);
        }
        return (alpha.ToArray(), beta.Take(alpha.Count).ToArray());
    }

    private static (double[] Alpha, double[] Beta) StieltjesCore(IReadOnlyList<double> x, IReadOnlyList<double> w, int n)
    {
        var m = x.Count;
        var p0 = new double[m];
        var p1 = Enumerable.Repeat(1.0, m).ToArray();
        var alpha = new List<double>(n);
        var beta = new List<double>(n) { 0 };
        var normPrev = 0.0;
        for (var k = 0; k < n; k++)
        {
            double norm = 0, first = 0;
            for (var i = 0; i < m; i++) { var t = w[i] * p1[i] * p1[i]; norm += t; first += t * x[i]; }
            if (!(norm > 0)) break;
            if (k > 0) beta.Add(norm / normPrev);
            alpha.Add(first / norm);
            if (k == n - 1) break;
            var bk = k > 0 ? beta[k] : 0;
            for (var i = 0; i < m; i++) { var next = (x[i] - alpha[k]) * p1[i] - bk * p0[i]; p0[i] = p1[i]; p1[i] = next; }
            normPrev = norm;
        }
        return (alpha.ToArray(), beta.Take(alpha.Count).ToArray());
    }

    // ---------------------------------------------------------------- general weights by discretization

    /// <summary>
    /// The recurrence of a weight function w on [lo, hi] (either end may be infinite). The weight is discretized by double-exponential quadrature
    /// (tanh–sinh on a finite interval, exp–sinh on a half line, sinh–sinh on the whole line), which places nodes densely near the ends so integrable
    /// endpoint singularities are resolved, and the coefficients come from Lanczos on the discrete measure. The step is halved until two levels agree to
    /// about 1e-13; the coefficients are then checked to reproduce the discrete measure's first 2n moments.
    /// For a weight singular at a finite end, put the singular end on the left when possible: nodes there are placed at their exact distance from the end,
    /// while near the right end x = hi − d is rounded.
    /// </summary>
    public static RecurrenceCoefficients FromWeight(Func<double, double> weight, double lo, double hi, int n, string description = "w(x)", int maximumLevel = 9)
    {
        ArgumentNullException.ThrowIfNull(weight);
        var interval = Interval(lo, hi);
        const string route = "double-exponential discretization and Lanczos";
        if (!Valid(n, out var refusal)) return Refused(description, interval, route, refusal);
        if (n > 400) return Refused(description, interval, route, "The discretization route computes at most 400 coefficients.");
        if (double.IsNaN(lo) || double.IsNaN(hi) || !(lo < hi)) return Refused(description, interval, route, "The interval must have its lower end below its upper end.");

        RecurrenceCoefficients? last = null;
        double[]? lastAlpha = null, lastBeta = null;
        var change = double.PositiveInfinity;
        for (var level = 3; level <= maximumLevel; level++)
        {
            var disc = Discretize(weight, lo, hi, Math.Pow(2, -level), 2 * n - 1, out var problem, out var tail);
            if (problem is not null) return Refused(description, interval, route, problem.Value.Message, problem.Value.Code);
            if (tail > 1e-3)
                return Refused(description, interval, route,
                    string.Create(CultureInfo.InvariantCulture, $"The moments up to degree {2 * n - 1} do not settle: the ends of the double-exponential range still carry {tail:G3} of the total, so they are infinite or decay too slowly to resolve in double precision."),
                    ApproximationCodes.WeightMomentsInfinite);
            var (alpha, beta) = LanczosCore(disc.Points, disc.Weights, n);
            if (alpha.Length < n) continue;
            if (lastAlpha is not null)
            {
                var scale = Math.Max(1, alpha.Max(Math.Abs));
                change = 0;
                for (var k = 0; k < n; k++)
                {
                    change = Math.Max(change, Math.Abs(alpha[k] - lastAlpha[k]) / scale);
                    if (k >= 1) change = Math.Max(change, Math.Abs(beta[k] - lastBeta![k]) / beta[k]);
                }
            }
            lastAlpha = alpha; lastBeta = beta;
            var mu0 = disc.Weights.Sum();
            last = new(alpha, beta, mu0, description, interval, route, ApproximationStatus.Numerical);
            // The ends must carry a negligible share: where x rounds to a finite end the range stops, and the mass beyond is far smaller than the
            // mass in the last quarter unit of t, which is what is measured.
            if (change <= 1e-13 && tail <= 1e-10)
            {
                var residual = MomentResidual(alpha, beta, mu0, disc);
                var status = residual <= 1e-10 ? ApproximationStatus.Numerical : ApproximationStatus.Unverified;
                return last with
                {
                    Status = status,
                    ErrorFigure = change,
                    Message = string.Create(CultureInfo.InvariantCulture,
                        $"Double-exponential discretization with step 2^−{level} ({disc.Points.Count} nodes) and Lanczos. The last halving of the step changed the coefficients by {change:G3} relative; the Gauss rule from them reproduces the first {2 * n} moments of the discretized weight to {residual:G3}{(status == ApproximationStatus.Unverified ? ", which is not to working precision" : "")}."),
                };
            }
        }
        if (last is null) return Refused(description, interval, route, "The weight has too few points of positive mass to discretize.", ApproximationCodes.WeightNonpositive);
        return last with
        {
            Status = ApproximationStatus.ResourceLimited,
            ErrorFigure = change,
            Message = string.Create(CultureInfo.InvariantCulture,
                $"The discretization did not settle by step 2^−{maximumLevel}: the last halving still changed the coefficients by {change:G3} relative. The values returned are from the finest level."),
        };
    }

    /// <summary>Gauss-rule moments against the discrete measure's moments for degrees 0..2n − 1, relative to the absolute moments.</summary>
    private static double MomentResidual(double[] alpha, double[] beta, double mu0, DiscreteMeasure disc)
    {
        var n = alpha.Length;
        var rule = GolubWelsch(alpha, beta, mu0, n);
        if (rule is null) return double.PositiveInfinity;
        var worst = 0.0;
        var scale = Math.Max(1, disc.Points.Max(Math.Abs));
        for (var j = 0; j <= 2 * n - 1; j++)
        {
            double fromRule = 0, fromMeasure = 0, absolute = 0;
            for (var i = 0; i < rule.Value.Nodes.Length; i++) fromRule += rule.Value.Weights[i] * Math.Pow(rule.Value.Nodes[i] / scale, j);
            for (var i = 0; i < disc.Points.Count; i++) { var t = disc.Weights[i] * Math.Pow(disc.Points[i] / scale, j); fromMeasure += t; absolute += Math.Abs(t); }
            if (absolute > 0) worst = Math.Max(worst, Math.Abs(fromRule - fromMeasure) / absolute);
        }
        return worst;
    }

    /// <summary>
    /// Double-exponential nodes and weights for ∫ g(x) w(x) dx on [lo, hi]. <paramref name="tail"/> is the share of Σ w_i (1 + |x_i|^degree) carried by
    /// nodes with |t| in the outermost unit of the range, which must be negligible for the moments to be finite and resolved.
    /// </summary>
    private static DiscreteMeasure Discretize(Func<double, double> weight, double lo, double hi, double h, int degree, out (string Message, string? Code)? problem, out double tail)
    {
        problem = null;
        tail = 0;
        var points = new List<double>();
        var weights = new List<double>();
        var total = 0.0;
        var kind = double.IsFinite(lo) && double.IsFinite(hi) ? 0 : double.IsFinite(lo) ? 1 : double.IsFinite(hi) ? 2 : 3;
        var steps = (int)Math.Ceiling(7.0 / h);
        var center = double.IsFinite(lo) && double.IsFinite(hi) ? (lo + hi) / 2 : 0;
        var scale = double.IsFinite(lo) && double.IsFinite(hi) ? Math.Max(1, (hi - lo) / 2) : 1;
        for (var j = -steps; j <= steps; j++)
        {
            var t = j * h;
            var u = Math.PI / 2 * Math.Sinh(t);
            double x, dx;
            switch (kind)
            {
                case 0:
                    {
                        var half = (hi - lo) / 2;
                        var e = Math.Exp(-2 * Math.Abs(u));
                        var distance = half * 2 * e / (1 + e); // distance from the nearer end, exact for small values
                        dx = half * Math.PI / 2 * Math.Cosh(t) * 4 * e / ((1 + e) * (1 + e));
                        if (distance <= 0 || dx <= 0) continue;
                        x = u < 0 ? lo + distance : hi - distance;
                        if (x <= lo || x >= hi) continue;
                        break;
                    }
                case 1:
                case 2:
                    {
                        if (u > 709 || u < -740) continue;
                        var r = Math.Exp(u);
                        if (r == 0 || double.IsInfinity(r)) continue;
                        x = kind == 1 ? lo + r : hi - r;
                        if (kind == 1 && x <= lo || kind == 2 && x >= hi) continue;
                        dx = Math.PI / 2 * Math.Cosh(t) * r;
                        break;
                    }
                default:
                    {
                        if (Math.Abs(u) > 709) continue;
                        x = Math.Sinh(u);
                        dx = Math.PI / 2 * Math.Cosh(t) * Math.Cosh(u);
                        break;
                    }
            }
            if (!double.IsFinite(x) || !double.IsFinite(dx)) continue;
            double wx;
            try { wx = weight(x); }
            catch (Exception) { wx = double.NaN; }
            if (double.IsNaN(wx))
            {
                problem = (string.Create(CultureInfo.InvariantCulture, $"The weight is undefined at x = {x:G17}."), null);
                return new([], []);
            }
            if (wx < 0)
            {
                problem = (string.Create(CultureInfo.InvariantCulture, $"The weight is negative at x = {x:G17} (value {wx:G6})."), ApproximationCodes.WeightNonpositive);
                return new([], []);
            }
            if (double.IsPositiveInfinity(wx))
            {
                problem = (string.Create(CultureInfo.InvariantCulture, $"The weight is infinite at x = {x:G17}, inside the interval."), ApproximationCodes.WeightMomentsInfinite);
                return new([], []);
            }
            var mass = wx * dx * h;
            if (mass == 0) continue;
            var size = mass * (1 + Math.Pow(Math.Abs((x - center) / scale), degree));
            if (!double.IsFinite(size))
            {
                problem = ("The moments overflow double precision; they are infinite or too large for this route.", ApproximationCodes.WeightMomentsInfinite);
                return new([], []);
            }
            total += size;
            points.Add(x); weights.Add(mass);
        }
        if (points.Count == 0 || total == 0)
        {
            problem = ("The weight is zero everywhere it was sampled.", ApproximationCodes.WeightNonpositive);
            return new([], []);
        }
        tail = TailShare(points, weights, center, scale, degree, Math.Max(1, (int)Math.Ceiling(0.25 / h)));
        return new(points, weights);
    }

    /// <summary>
    /// The share of Σ w_i (1 + |x_i|^degree) held by the nodes in the last quarter unit of t at each end of the range used. The nodes are stored in
    /// increasing t; when the moments are finite the double-exponential masses there are vanishingly small.
    /// </summary>
    private static double TailShare(List<double> points, List<double> weights, double center, double scale, int degree, int edgeCount)
    {
        var total = 0.0;
        var sizes = new double[points.Count];
        for (var i = 0; i < points.Count; i++) { sizes[i] = weights[i] * (1 + Math.Pow(Math.Abs((points[i] - center) / scale), degree)); total += sizes[i]; }
        var count = points.Count;
        var edge = Math.Min(edgeCount, count / 2);
        var tailMass = 0.0;
        for (var i = 0; i < edge; i++) tailMass += sizes[i] + sizes[count - 1 - i];
        return tailMass / total;
    }

    // ---------------------------------------------------------------- Gauss rules

    /// <summary>
    /// The n-point Gauss rule by Golub–Welsch: the nodes are the eigenvalues of the Jacobi matrix (α on the diagonal, √β off it) and the weights are μ₀ times
    /// the squared first eigenvector components. Exact for degree 2n − 1. n = 1 gives the node α₀ with weight μ₀.
    /// </summary>
    public static GaussRule Gauss(RecurrenceCoefficients rc, int n, GaussEigenRoute eigenRoute = GaussEigenRoute.Tridiagonal)
    {
        ArgumentNullException.ThrowIfNull(rc);
        if (rc.IsRefused) return RefusedRule(rc, n, "gauss", rc.Message, rc.Refusal);
        if (n < 1) return RefusedRule(rc, n, "gauss", "A Gauss rule needs at least one node.");
        var used = Math.Min(n, rc.Count);
        if (used < 1) return RefusedRule(rc, n, "gauss", "No recurrence coefficients are available.");
        var route = "Golub–Welsch, " + (eigenRoute == GaussEigenRoute.Dense ? "dense symmetric eigensolver" : "tridiagonal QL") + ", from " + rc.Route;
        if (eigenRoute == GaussEigenRoute.Dense && used > LinearResourceProfile.Standard.MaximumDimension)
            return RefusedRule(rc, n, "gauss",
                $"The dense eigensolver is limited to {LinearResourceProfile.Standard.MaximumDimension} nodes; the tridiagonal route computes {used} nodes in O(n²).", ApproximationCodes.DenseRouteTooLarge);
        var result = eigenRoute == GaussEigenRoute.Dense ? GolubWelschDense(rc.Alpha, rc.Beta, rc.Mu0, used) : GolubWelsch(rc.Alpha, rc.Beta, rc.Mu0, used);
        if (result is null) return RefusedRule(rc, n, "gauss", "The tridiagonal eigensolver did not converge within its iteration limit.", status: ApproximationStatus.ResourceLimited);
        var note = used < n ? $" Only {used} recurrence coefficients are available, so the rule has {used} nodes instead of {n}." : "";
        return new(result.Value.Nodes, result.Value.Weights, 2 * used - 1, "gauss", route, rc.Weight, rc.Interval, ApproximationStatuses.Weakest(rc.Status, ApproximationStatus.Numerical),
            Message: $"{used}-point Gauss rule, exact for polynomials of degree up to {2 * used - 1}.{note}", RequestedPoints: n);
    }

    /// <summary>
    /// The (n + 1)-point Gauss–Radau rule with one node fixed at <paramref name="fixedNode"/>, which must lie outside the open support (typically an end of
    /// the interval). Needs n + 1 recurrence coefficients. Exact for degree 2n.
    /// </summary>
    public static GaussRule Radau(RecurrenceCoefficients rc, int n, double fixedNode)
    {
        ArgumentNullException.ThrowIfNull(rc);
        if (rc.IsRefused) return RefusedRule(rc, n + 1, "gauss-radau", rc.Message, rc.Refusal);
        if (n < 1 || rc.Count < n + 1) return RefusedRule(rc, n + 1, "gauss-radau", $"A Gauss–Radau rule with {n + 1} nodes needs {n + 1} recurrence coefficients and n ≥ 1.");
        var (pn, pn1) = MonicPair(rc, n, fixedNode);
        if (pn == 0 || !double.IsFinite(pn) || !double.IsFinite(pn1)) return RefusedRule(rc, n + 1, "gauss-radau", "The fixed node is a zero of p_n, so no Radau rule with that node exists.");
        var alpha = rc.Alpha.Take(n + 1).ToArray();
        alpha[n] = fixedNode - rc.Beta[n] * pn1 / pn;
        var beta = rc.Beta.Take(n + 1).ToArray();
        var result = GolubWelsch(alpha, beta, rc.Mu0, n + 1);
        if (result is null) return RefusedRule(rc, n + 1, "gauss-radau", "The tridiagonal eigensolver did not converge within its iteration limit.", status: ApproximationStatus.ResourceLimited);
        var nodes = result.Value.Nodes;
        // The fixed node is recovered by the eigensolver; replace it by its exact value.
        var closest = Enumerable.Range(0, nodes.Length).MinBy(i => Math.Abs(nodes[i] - fixedNode));
        nodes[closest] = fixedNode;
        return new(nodes, result.Value.Weights, 2 * n, "gauss-radau", "Golub–Welsch on the Radau-modified Jacobi matrix, from " + rc.Route, rc.Weight, rc.Interval,
            ApproximationStatuses.Weakest(rc.Status, ApproximationStatus.Numerical),
            Message: string.Create(CultureInfo.InvariantCulture, $"{n + 1}-point Gauss–Radau rule with a node at {fixedNode:G17}, exact for degree up to {2 * n}."), RequestedPoints: n + 1);
    }

    /// <summary>
    /// The (n + 1)-point Gauss–Lobatto rule with nodes fixed at <paramref name="left"/> and <paramref name="right"/>, outside the open support on either side.
    /// Needs n + 1 recurrence coefficients. Exact for degree 2n − 1.
    /// </summary>
    public static GaussRule Lobatto(RecurrenceCoefficients rc, int n, double left, double right)
    {
        ArgumentNullException.ThrowIfNull(rc);
        if (rc.IsRefused) return RefusedRule(rc, n + 1, "gauss-lobatto", rc.Message, rc.Refusal);
        if (n < 1 || rc.Count < n + 1 || !(left < right)) return RefusedRule(rc, n + 1, "gauss-lobatto", $"A Gauss–Lobatto rule with {n + 1} nodes needs {n + 1} recurrence coefficients, n ≥ 1 and left < right.");
        var (pl, pl1) = MonicPair(rc, n, left);
        var (pr, pr1) = MonicPair(rc, n, right);
        // Solve [p_n(l) p_{n−1}(l); p_n(r) p_{n−1}(r)] [α; β] = [l p_n(l); r p_n(r)].
        var det = pl * pr1 - pl1 * pr;
        if (det == 0 || !double.IsFinite(det)) return RefusedRule(rc, n + 1, "gauss-lobatto", "The Lobatto modification is singular for these end nodes.");
        var a = (left * pl * pr1 - pl1 * right * pr) / det;
        var b = (pl * right * pr - left * pl * pr) / det;
        if (!(b > 0)) return RefusedRule(rc, n + 1, "gauss-lobatto", "The end nodes must lie outside the open support on either side; the modified coefficient is not positive.");
        var alpha = rc.Alpha.Take(n + 1).ToArray();
        alpha[n] = a;
        var beta = rc.Beta.Take(n + 1).ToArray();
        beta[n] = b;
        var result = GolubWelsch(alpha, beta, rc.Mu0, n + 1);
        if (result is null) return RefusedRule(rc, n + 1, "gauss-lobatto", "The tridiagonal eigensolver did not converge within its iteration limit.", status: ApproximationStatus.ResourceLimited);
        var nodes = result.Value.Nodes;
        nodes[0] = left; nodes[^1] = right;
        return new(nodes, result.Value.Weights, 2 * n - 1, "gauss-lobatto", "Golub–Welsch on the Lobatto-modified Jacobi matrix, from " + rc.Route, rc.Weight, rc.Interval,
            ApproximationStatuses.Weakest(rc.Status, ApproximationStatus.Numerical),
            Message: string.Create(CultureInfo.InvariantCulture, $"{n + 1}-point Gauss–Lobatto rule with nodes at {left:G17} and {right:G17}, exact for degree up to {2 * n - 1}."), RequestedPoints: n + 1);
    }

    /// <summary>
    /// Gauss–Legendre for large n by Newton iteration on the three-term recurrence from Tricomi's asymptotic node estimates, with the weights from the
    /// derivative. This is O(n²) because each evaluation runs the recurrence; it is not the O(n) Hale–Townsend or Glaser–Liu–Rokhlin method. When
    /// <paramref name="crossCheck"/> is set, the rule is compared with Golub–Welsch and the status is conditional if they differ by more than 1e-13 in a
    /// node or 50 n ε (at least 1e-12) in a weight, measured against the largest weight.
    /// </summary>
    public static GaussRule LegendreByNewton(int n, bool crossCheck = true)
    {
        var rc = Legendre(Math.Max(1, Math.Min(n, MaximumCount)));
        if (n < 1 || n > MaximumCount) return RefusedRule(rc, n, "gauss", $"The number of nodes must be between 1 and {MaximumCount}.");
        var nodes = new double[n];
        var weights = new double[n];
        for (var i = 0; i < (n + 1) / 2; i++)
        {
            var k = i + 1;
            var theta = Math.PI * (4.0 * k - 1) / (4.0 * n + 2);
            var x = (1 - (n - 1.0) / (8.0 * n * n * n)) * Math.Cos(theta);
            double pn = 0, pn1 = 0;
            for (var iteration = 0; iteration < 12; iteration++)
            {
                (pn, pn1) = LegendrePair(n, x);
                var derivative = n * (pn1 - x * pn) / ((1 - x) * (1 + x));
                var step = pn / derivative;
                x -= step;
                if (Math.Abs(step) <= 2 * Eps * Math.Abs(x) + 1e-300) break;
            }
            (pn, pn1) = LegendrePair(n, x);
            var d = n * (pn1 - x * pn) / ((1 - x) * (1 + x));
            nodes[n - 1 - i] = x; nodes[i] = -x;
            weights[i] = weights[n - 1 - i] = 2 / ((1 - x) * (1 + x) * d * d);
        }
        if (n % 2 == 1) nodes[n / 2] = 0;
        var status = ApproximationStatus.Numerical;
        var message = $"{n}-point Gauss–Legendre by Newton on the recurrence from Tricomi's estimates (an O(n²) method, not the O(n) asymptotic methods).";
        if (crossCheck)
        {
            var gw = GolubWelsch(rc.Alpha, rc.Beta, rc.Mu0, n);
            if (gw is null) { status = ApproximationStatus.Conditional; message += " The Golub–Welsch cross-check did not converge, so it was not made."; }
            else
            {
                var nodeGap = Enumerable.Range(0, n).Max(i => Math.Abs(gw.Value.Nodes[i] - nodes[i]));
                // Golub–Welsch weights come from squared eigenvector components, which are accurate relative to the largest weight but not relative to the
                // small weights near ±1, so the weights are compared on that absolute scale.
                var weightGap = Enumerable.Range(0, n).Max(i => Math.Abs(gw.Value.Weights[i] - weights[i])) / weights.Max();
                // The Golub–Welsch weight error grows roughly in proportion to n, so the tolerance does too.
                var weightTolerance = Math.Max(1e-12, 50 * n * Eps);
                var agree = nodeGap <= 1e-13 && weightGap <= weightTolerance;
                if (!agree) status = ApproximationStatus.Conditional;
                message += string.Create(CultureInfo.InvariantCulture,
                    $" Golub–Welsch agrees to {nodeGap:G3} in the nodes and {weightGap:G3} in the weights relative to the largest weight{(agree ? "" : ", which is outside the tolerance, so the rule is conditional")}.");
            }
        }
        return new(nodes, weights, 2 * n - 1, "gauss", "Newton on the Legendre recurrence", "1", "[−1, 1]", status, Message: message, RequestedPoints: n);
    }

    // ---------------------------------------------------------------- monic and orthonormal forms

    /// <summary>p_k(x) for the monic family of <paramref name="rc"/>.</summary>
    public static double MonicValue(RecurrenceCoefficients rc, int k, double x) => MonicPair(rc, k, x).Pk;

    /// <summary>‖p_k‖² = μ₀ β₁ ⋯ β_k.</summary>
    public static double MonicNormSquared(RecurrenceCoefficients rc, int k)
    {
        ArgumentNullException.ThrowIfNull(rc);
        var v = rc.Mu0;
        for (var j = 1; j <= k; j++) v *= rc.Beta[j];
        return v;
    }

    /// <summary>The orthonormal polynomial p_k(x) / ‖p_k‖.</summary>
    public static double OrthonormalValue(RecurrenceCoefficients rc, int k, double x) => MonicValue(rc, k, x) / Math.Sqrt(MonicNormSquared(rc, k));

    private static (double Pk, double Pk1) MonicPair(RecurrenceCoefficients rc, int k, double x)
    {
        double previous = 0, current = 1;
        for (var j = 0; j < k; j++)
        {
            var next = (x - rc.Alpha[j]) * current - (j > 0 ? rc.Beta[j] * previous : 0);
            previous = current; current = next;
        }
        return (current, previous);
    }

    private static (double Pn, double Pn1) LegendrePair(int n, double x)
    {
        double p0 = 1, p1 = x;
        if (n == 0) return (1, 0);
        for (var k = 2; k <= n; k++) { var p2 = ((2.0 * k - 1) * x * p1 - (k - 1.0) * p0) / k; p0 = p1; p1 = p2; }
        return (p1, p0);
    }

    internal static (double[] Nodes, double[] Weights)? GolubWelsch(IReadOnlyList<double> alpha, IReadOnlyList<double> beta, double mu0, int n)
    {
        var diagonal = alpha.Take(n).ToArray();
        var off = Enumerable.Range(1, n - 1).Select(k => Math.Sqrt(beta[k])).ToArray();
        var eigen = SymmetricTridiagonal.Solve(diagonal, off);
        if (eigen is null) return null;
        return (eigen.Values, eigen.FirstComponents.Select(v => mu0 * v * v).ToArray());
    }

    private static (double[] Nodes, double[] Weights)? GolubWelschDense(IReadOnlyList<double> alpha, IReadOnlyList<double> beta, double mu0, int n)
    {
        var data = new double[n * n];
        for (var i = 0; i < n; i++)
        {
            data[i * n + i] = alpha[i];
            if (i + 1 < n) data[i * n + i + 1] = data[(i + 1) * n + i] = Math.Sqrt(beta[i + 1]);
        }
        var system = DenseSpectral.SymmetricEigenSystem(new DenseMatrix(n, n, data));
        if (!system.IsOk) return null;
        var values = system.Value!.Values.ToArray();
        var vectors = system.Value.Vectors;
        var order = Enumerable.Range(0, n).OrderBy(i => values[i]).ToArray();
        return (order.Select(i => values[i]).ToArray(), order.Select(i => mu0 * vectors[0, i] * vectors[0, i]).ToArray());
    }

    // ---------------------------------------------------------------- helpers

    private static double SpecialFunctionsLog(double x) => RealSpecialFunctions.LogGamma(x);

    /// <summary>
    /// μ₀ for the Jacobi weight. Small integer exponents (Legendre among them) and the two Chebyshev weights are evaluated in closed form, since the
    /// log-gamma route costs a few units in the last place; other exponents go through log Γ.
    /// </summary>
    private static double JacobiMu0(double a, double b)
    {
        if (a == -0.5 && b == -0.5) return Math.PI;
        if (a == 0.5 && b == 0.5) return Math.PI / 2;
        if (a == Math.Floor(a) && b == Math.Floor(b) && a >= 0 && b >= 0 && a + b <= 60)
        {
            // 2^{a+b+1} a! b! / (a+b+1)! = 2^{a+b+1} / ((a+b+1) C(a+b, a)).
            int ia = (int)a, ib = (int)b;
            var binomial = 1.0;
            for (var k = 1; k <= ia; k++) binomial = binomial * (ib + k) / k;
            return Math.Pow(2, ia + ib + 1) / ((ia + ib + 1) * binomial);
        }
        return Math.Exp((a + b + 1) * Math.Log(2) + SpecialFunctionsLog(a + 1) + SpecialFunctionsLog(b + 1) - SpecialFunctionsLog(a + b + 2));
    }

    private static bool Valid(int n, out string refusal)
    {
        refusal = $"The number of coefficients must be between 1 and {MaximumCount}.";
        return n >= 1 && n <= MaximumCount;
    }

    internal static string Interval(double lo, double hi)
        => string.Create(CultureInfo.InvariantCulture, $"{(double.IsFinite(lo) ? "[" + lo.ToString("G17", CultureInfo.InvariantCulture) : "(−∞")}, {(double.IsFinite(hi) ? hi.ToString("G17", CultureInfo.InvariantCulture) + "]" : "∞)")}");

    private static RecurrenceCoefficients Refused(string weight, string interval, string route, string message, string? code = null)
        => new([], [], double.NaN, weight, interval, route, ApproximationStatus.Unverified, code ?? "refused", message);

    private static GaussRule RefusedRule(RecurrenceCoefficients rc, int n, string kind, string message, string? code = null, ApproximationStatus status = ApproximationStatus.Unverified)
        => new([], [], 0, kind, rc.Route, rc.Weight, rc.Interval, status, status == ApproximationStatus.ResourceLimited ? "resource-limited" : code ?? "refused", message, n);

    internal static double ToDouble(Rational r)
    {
        var shift = Math.Max(0L, Math.Max((long)r.Numerator.GetBitLength(), (long)r.Denominator.GetBitLength()) - 900);
        var num = shift > 0 ? r.Numerator >> (int)shift : r.Numerator;
        var den = shift > 0 ? r.Denominator >> (int)shift : r.Denominator;
        if (den.IsZero) return r.Numerator.Sign * double.PositiveInfinity;
        return (double)num / (double)den;
    }

    /// <summary>An exact recurrence in double precision, with μ₀ supplied.</summary>
    public static RecurrenceCoefficients ToDouble(ExactRecurrence exact, double mu0)
    {
        ArgumentNullException.ThrowIfNull(exact);
        return new(exact.Alpha.Select(ToDouble).ToArray(), exact.Beta.Select(ToDouble).ToArray(), mu0, exact.Weight, exact.Interval, exact.Route, ApproximationStatus.Numerical,
            Message: "Exact rational coefficients rounded to double precision.");
    }

}
