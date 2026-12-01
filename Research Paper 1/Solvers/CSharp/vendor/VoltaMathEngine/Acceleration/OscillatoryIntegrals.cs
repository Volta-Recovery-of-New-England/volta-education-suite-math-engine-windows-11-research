using System.Globalization;
using System.Numerics;
using VoltaMathEngine.NumericalMethods.Approximation;

namespace VoltaMathEngine.Acceleration;

/// <summary>An integral under a named interpretation, with an error estimate.</summary>
/// <param name="Value">The value; NaN when refused.</param>
/// <param name="ErrorEstimate">An estimate of the error, not a bound.</param>
/// <param name="Interpretation">Which integral this is: "ordinary", "Cauchy principal value" or "Hadamard finite part".</param>
/// <param name="Method">How it was computed.</param>
public sealed record SingularIntegralResult(double Value, double ErrorEstimate, string Interpretation, string Method, string? Refusal, string Message);

/// <summary>
/// Oscillatory and singular integrals. The Filon-type rule integrates g(x)·cos(ωx) or g(x)·sin(ωx) over [a, b] by interpolating g at Chebyshev roots
/// and integrating the interpolant against e^(iωx) with exact moments μₖ = ∫₀¹ uᵏe^(iΩu) du, μₖ = (e^(iΩ) − kμₖ₋₁)/(iΩ). That recurrence multiplies an
/// error by k/Ω each step, so it is unstable when Ω is small against the degree; then the rule is replaced by adaptive Gauss–Kronrod, which is accurate
/// for a slowly oscillating integrand. The principal value folds the interval about the pole so the odd part cancels, and the Hadamard finite part
/// continues ∫₀ᵇ xˢ g(x) dx analytically in s. Every result names its interpretation, and none is certified.
/// </summary>
public static class OscillatoryIntegrals
{
    /// <summary>The default interpolation degree, so the rule uses nine Chebyshev roots.</summary>
    public const int DefaultDegree = 8;

    /// <summary>The highest degree accepted: the monomial interpolation system loses accuracy beyond it.</summary>
    public const int MaximumDegree = 16;

    /// <summary>
    /// ∫ₐᵇ g(x)·cos(ωx) dx (or sin) by the Filon-type rule of the given degree. The error figure is the difference from the rule of twice the degree
    /// (capped at <see cref="MaximumDegree"/>), or from the second-kind points when the degree is already at the cap.
    /// </summary>
    public static SingularIntegralResult Filon(Func<double, double> g, double a, double b, double omega, bool sine, int degree = DefaultDegree)
    {
        ArgumentNullException.ThrowIfNull(g);
        if (!double.IsFinite(a) || !double.IsFinite(b) || a >= b)
            return Refused(AccelerationCodes.InvalidArgument, "The Filon-type rule needs a finite interval with a < b.", "ordinary");
        if (!double.IsFinite(omega))
            return Refused(AccelerationCodes.InvalidArgument, "The frequency must be a finite number.", "ordinary");
        if (degree < 1)
            return Refused(AccelerationCodes.InvalidArgument, "The degree must be at least 1.", "ordinary");
        if (degree > MaximumDegree)
            return Refused(AccelerationCodes.ResourceLimited, $"The degree is limited to {MaximumDegree}, beyond which the interpolation system loses its accuracy.", "ordinary");

        var length = b - a;
        var scaled = Math.Abs(omega) * length;
        var name = sine ? "sin" : "cos";
        // Forward moments amplify an error by about d!/Ω^d; below Ω ≈ 2d that loses digits, and the integrand oscillates slowly enough for Kronrod.
        if (scaled < 2.0 * degree)
        {
            var direct = QuadratureRules.Adaptive(x => g(x) * (sine ? Math.Sin(omega * x) : Math.Cos(omega * x)), a, b, relativeTolerance: 1e-12);
            if (direct.Refusal is not null || !double.IsFinite(direct.Value))
                return Refused(direct.Refusal ?? AccelerationCodes.InvalidDomain, direct.Message, "ordinary");
            return new(direct.Value, direct.ErrorEstimate, "ordinary",
                $"adaptive Gauss–Kronrod: ω(b − a) = {G(scaled)} is small against the degree {degree}, where the moment recurrence is unstable", null, "");
        }

        var value = Rule(g, a, b, omega, sine, degree, firstKind: true, out var failure);
        if (failure is not null) return Refused(AccelerationCodes.InvalidDomain, failure, "ordinary");
        var checkDegree = Math.Min(2 * degree, MaximumDegree);
        var check = checkDegree > degree
            ? Rule(g, a, b, omega, sine, checkDegree, firstKind: true, out failure)
            : Rule(g, a, b, omega, sine, degree, firstKind: false, out failure);
        var estimate = failure is null ? Math.Abs(value - check) : double.NaN;
        var against = checkDegree > degree ? $"degree {checkDegree}" : "the Chebyshev extreme points";
        return new(value, estimate, "ordinary",
            $"Filon-type rule: g interpolated at {degree + 1} Chebyshev roots, integrated exactly against e^(iωx); error estimated against {against}", null,
            $"∫ g(x)·{name}(ωx) dx with ω = {G(omega)}.");
    }

    /// <summary>One Filon-type rule on nodes of the first kind (Chebyshev roots) or the second kind (extreme points).</summary>
    internal static double Rule(Func<double, double> g, double a, double b, double omega, bool sine, int degree, bool firstKind, out string? failure)
    {
        failure = null;
        var m = degree + 1;
        var length = b - a;
        var nodes = new double[m];
        var values = new double[m];
        for (var j = 0; j < m; j++)
        {
            nodes[j] = firstKind ? (1 - Math.Cos((2 * j + 1) * Math.PI / (2 * m))) / 2 : (1 - Math.Cos(j * Math.PI / degree)) / 2;
            values[j] = g(a + length * nodes[j]);
            if (!double.IsFinite(values[j])) { failure = $"g is not finite at x = {G(a + length * nodes[j])}."; return double.NaN; }
        }
        var c = SolveVandermonde(nodes, values);
        // x = a + L·u, so ∫ₐᵇ g e^(iωx) dx = L e^(iωa) Σ cₖ μₖ(Ω) with Ω = ωL.
        var big = omega * length;
        var iw = new Complex(0, big);
        var e = Complex.Exp(iw);
        var mu = (e - 1) / iw;
        var total = c[0] * mu;
        for (var k = 1; k < m; k++)
        {
            mu = (e - k * mu) / iw;
            total += c[k] * mu;
        }
        var integral = length * Complex.Exp(new Complex(0, omega * a)) * total;
        return sine ? integral.Imaginary : integral.Real;
    }

    /// <summary>Monomial coefficients of the interpolant through (xⱼ, yⱼ), by Gaussian elimination with partial pivoting.</summary>
    private static double[] SolveVandermonde(double[] x, double[] y)
    {
        var n = x.Length;
        var matrix = new double[n, n + 1];
        for (var i = 0; i < n; i++)
        {
            var power = 1.0;
            for (var k = 0; k < n; k++) { matrix[i, k] = power; power *= x[i]; }
            matrix[i, n] = y[i];
        }
        for (var col = 0; col < n; col++)
        {
            var pivot = col;
            for (var r = col + 1; r < n; r++) if (Math.Abs(matrix[r, col]) > Math.Abs(matrix[pivot, col])) pivot = r;
            if (pivot != col)
                for (var k = 0; k <= n; k++) (matrix[col, k], matrix[pivot, k]) = (matrix[pivot, k], matrix[col, k]);
            for (var r = col + 1; r < n; r++)
            {
                var factor = matrix[r, col] / matrix[col, col];
                for (var k = col; k <= n; k++) matrix[r, k] -= factor * matrix[col, k];
            }
        }
        var c = new double[n];
        for (var i = n - 1; i >= 0; i--)
        {
            var sum = matrix[i, n];
            for (var k = i + 1; k < n; k++) sum -= matrix[i, k] * c[k];
            c[i] = sum / matrix[i, i];
        }
        return c;
    }

    /// <summary>
    /// The Cauchy principal value of ∫ₐᵇ h over a simple pole at c ∈ (a, b): with d = min(c − a, b − c), the symmetric part ∫₀ᵈ [h(c + u) + h(c − u)] du
    /// has the pole's odd part cancelled, and the rest of the interval is an ordinary integral. A pole of even order does not cancel and is divergent.
    /// </summary>
    public static SingularIntegralResult PrincipalValue(Func<double, double> h, double a, double b, double c)
    {
        ArgumentNullException.ThrowIfNull(h);
        const string interpretation = "Cauchy principal value";
        if (!double.IsFinite(a) || !double.IsFinite(b) || !double.IsFinite(c) || !(a < c && c < b))
            return Refused(AccelerationCodes.InvalidArgument, "The pole c must lie strictly inside a finite interval (a, b).", interpretation);
        var d = Math.Min(c - a, b - c);
        double Folded(double u) => h(c + u) + h(c - u);
        // An even singularity leaves a folded integrand that grows like 1/u² or 1/u; a simple pole leaves a bounded one.
        var near = Folded(1e-7 * d);
        var nearer = Folded(1e-9 * d);
        if (!double.IsFinite(near) || !double.IsFinite(nearer) || Math.Abs(nearer) > 50 * Math.Max(1, Math.Abs(near)))
            return Refused(AccelerationCodes.DivergentIntegral, "The singularity at c is not a simple pole: the symmetric sum h(c + u) + h(c − u) grows as u → 0, so the principal value diverges.", interpretation);
        var middle = QuadratureRules.Adaptive(Folded, 0, d, relativeTolerance: 1e-12);
        if (middle.Refusal is not null || !double.IsFinite(middle.Value))
            return Refused(middle.Refusal ?? AccelerationCodes.InvalidDomain, middle.Message, interpretation);
        var value = middle.Value;
        var error = middle.ErrorEstimate;
        if (c - a > d)
        {
            var left = QuadratureRules.Adaptive(h, a, c - d, relativeTolerance: 1e-12);
            if (left.Refusal is not null || !double.IsFinite(left.Value)) return Refused(left.Refusal ?? AccelerationCodes.InvalidDomain, left.Message, interpretation);
            value += left.Value; error += left.ErrorEstimate;
        }
        if (b - c > d)
        {
            var right = QuadratureRules.Adaptive(h, c + d, b, relativeTolerance: 1e-12);
            if (right.Refusal is not null || !double.IsFinite(right.Value)) return Refused(right.Refusal ?? AccelerationCodes.InvalidDomain, right.Message, interpretation);
            value += right.Value; error += right.ErrorEstimate;
        }
        return new(value, error, interpretation, $"symmetric subtraction: the interval is folded about c = {G(c)} so the odd part of the pole cancels, then Gauss–Kronrod", null, "");
    }

    /// <summary>
    /// The Hadamard finite part of ∫₀ᵇ xˢ g(x) dx for g analytic at 0 with Taylor coefficients gₖ, by analytic continuation in s: the terms gₖxᵏ with
    /// s + k ≤ −1 are integrated in closed form, gₖ b^(s+k+1)/(s+k+1), and the rest is an ordinary integral. FP ∫₀¹ xˢ dx = 1/(s + 1). When s + k = −1
    /// for a nonzero gₖ a logarithm appears and the finite part is undefined. Near 0, where g minus its Taylor terms cancels, the remainder is
    /// integrated from the further Taylor terms.
    /// </summary>
    /// <param name="taylor">g₀, g₁, … at least through the first k with s + k &gt; −1; more terms make the treatment near 0 more accurate.</param>
    public static SingularIntegralResult FinitePart(Func<double, double> g, IReadOnlyList<double> taylor, double s, double b)
    {
        ArgumentNullException.ThrowIfNull(g);
        const string interpretation = "Hadamard finite part";
        if (!double.IsFinite(s) || !double.IsFinite(b) || b <= 0)
            return Refused(AccelerationCodes.InvalidArgument, "The exponent must be a finite number and the upper limit positive.", interpretation);
        var subtract = s > -1 ? 0 : (int)Math.Floor(-1 - s) + 1;
        if (taylor.Count < subtract)
            return Refused(AccelerationCodes.UnsupportedForm, $"The finite part needs the Taylor coefficients of g through order {subtract - 1}, which could not be computed.", interpretation);
        for (var k = 0; k < subtract; k++)
        {
            if (Math.Abs(s + k + 1) <= 1e-12 && taylor[k] != 0)
                return Refused(AccelerationCodes.FinitePartUndefined,
                    $"s + {k} = −1 with a nonzero Taylor coefficient g_{k}, so ∫ x^(s+{k}) contributes a logarithm and the finite part by analytic continuation in s is undefined (it has a pole there).",
                    interpretation);
        }
        var closed = 0.0;
        for (var k = 0; k < subtract; k++) if (taylor[k] != 0) closed += taylor[k] * Math.Pow(b, s + k + 1) / (s + k + 1);

        double Remainder(double x)
        {
            var t = 0.0;
            var power = 1.0;
            for (var k = 0; k < subtract; k++) { t += taylor[k] * power; power *= x; }
            return Math.Pow(x, s) * (g(x) - t);
        }
        // On [0, δ] the remainder is Σ_{k ≥ subtract} gₖ x^(s+k), integrated term by term; δ is chosen so the first omitted term is negligible.
        var extra = taylor.Count - subtract;
        var delta = b;
        var tail = 0.0;
        if (subtract > 0)
        {
            delta = extra >= 2 ? Math.Min(b, 0.05 * Math.Max(b, 1)) : Math.Min(b, 1e-3);
            for (var k = subtract; k < taylor.Count; k++) tail += taylor[k] * Math.Pow(delta, s + k + 1) / (s + k + 1);
        }
        var rest = 0.0;
        var error = 0.0;
        if (delta < b || subtract == 0)
        {
            var lower = subtract == 0 ? 0 : delta;
            var q = QuadratureRules.DoubleExponential(Remainder, lower, b, 1e-13);
            if (q.Refusal is not null || !double.IsFinite(q.Value)) return Refused(q.Refusal ?? AccelerationCodes.InvalidDomain, q.Message, interpretation);
            rest = q.Value;
            error = q.ErrorEstimate;
        }
        var truncation = subtract > 0 && taylor.Count > subtract ? Math.Abs(taylor[^1]) * Math.Pow(delta, s + taylor.Count + 1) : 0;
        var note = s > -1
            ? "The ordinary integral converges (s > −1), so the finite part is the ordinary integral."
            : $"The ordinary integral diverges at 0 (s ≤ −1); this is the finite part, defined by analytic continuation in s.";
        return new(closed + tail + rest, error + truncation, interpretation,
            subtract == 0 ? "tanh-sinh quadrature" : $"the Taylor terms of g through order {subtract - 1} integrated in closed form by analytic continuation, the rest by tanh-sinh", null, note);
    }

    private static SingularIntegralResult Refused(string code, string message, string interpretation) => new(double.NaN, double.NaN, interpretation, "", code, message);

    private static string G(double value) => value.ToString("G6", CultureInfo.InvariantCulture);
}
