using System.Numerics;
using VoltaMathEngine.NumericalMethods.Approximation;

namespace VoltaMathEngine.SpecialFunctions.Named;

/// <summary>
/// Carlson's symmetric elliptic integrals R_F, R_D, R_J and R_C for complex arguments (DLMF 19.16), by Carlson's duplication algorithms
/// (Carlson 1995; DLMF 19.36). The domain is that of DLMF 19.16: x, y, z in the plane cut along the negative real axis, at most one of them zero,
/// and p nonzero; a negative real p in R_J, or a negative real y in R_C, gives the Cauchy principal value. R_J uses the duplication only where
/// Carlson's published conditions hold. Elsewhere the integral is split at a real N: the part from N to infinity is R_J at the shifted arguments,
/// which meet the conditions, and the part from 0 to N is integrated numerically (tanh–sinh, with the pole of a principal value subtracted
/// symmetrically). An argument x, y or z on the negative real axis puts a branch point of the integrand on the path of integration, which is
/// outside DLMF 19.16 and is refused with the code ambiguous:branch-cut-side.
/// </summary>
public static class CarlsonIntegrals
{
    private const int MaxSteps = 200;

    /// <summary>The relative error r of Carlson's stopping rule for R_J (Carlson 1995, (25)).</summary>
    private const double Tolerance = 1e-16;

    private const string Note = "Convention: Carlson symmetric forms (DLMF 19.16) with principal square roots; x, y, z off the negative real axis; a negative real p in R_J, or y in R_C, gives the Cauchy principal value.";

    /// <summary>The note attached to a Cauchy principal value of R_J, and of the Legendre integrals of the third kind built from it.</summary>
    internal const string PrincipalNote = "Principal value: the integrand has a simple pole on the path of integration, so the result is the Cauchy principal value (DLMF 19.16.2, 19.2.7), the mean of the limits from either side of the pole.";

    private static bool OnNegativeAxis(Complex z) => z.Imaginary == 0 && z.Real < 0;

    private static bool Finite(Complex z) => double.IsFinite(z.Real) && double.IsFinite(z.Imaginary);

    private static NamedValue? CheckFinite(params Complex[] arguments) =>
        arguments.All(Finite) ? null : NamedValue.Refuse("domain:outside-supported", "The arguments must be finite.");

    private static NamedValue? CheckCut(params Complex[] arguments)
    {
        foreach (var a in arguments)
            if (OnNegativeAxis(a))
                return NamedValue.Refuse("ambiguous:branch-cut-side", $"The argument {a.Real:R} lies on the negative real axis, outside the domain of DLMF 19.16: the integrand has a branch point on the path of integration, so the value depends on the side. Give a small imaginary part to choose one.");
        return null;
    }

    private static int Zeros(Complex x, Complex y, Complex z) => (x == Complex.Zero ? 1 : 0) + (y == Complex.Zero ? 1 : 0) + (z == Complex.Zero ? 1 : 0);

    /// <summary>R_F(x, y, z) = (1/2) ∫ from 0 to ∞ of dt / sqrt((t + x)(t + y)(t + z)); at most one argument may be zero.</summary>
    public static NamedValue RF(Complex x, Complex y, Complex z)
    {
        if ((CheckFinite(x, y, z) ?? CheckCut(x, y, z)) is { } refusal) return refusal;
        if (Zeros(x, y, z) > 1) return NamedValue.Refuse("pole", "R_F diverges when two arguments are zero.");
        return Wrap(Rf(x, y, z), "R_F by the duplication theorem with a fifth-order series");
    }

    /// <summary>R_D(x, y, z) = (3/2) ∫ from 0 to ∞ of dt / ((t + z) sqrt((t + x)(t + y)(t + z))); z must be nonzero and x, y not both zero.</summary>
    public static NamedValue RD(Complex x, Complex y, Complex z)
    {
        if ((CheckFinite(x, y, z) ?? CheckCut(x, y, z)) is { } refusal) return refusal;
        if (z == Complex.Zero || (x == Complex.Zero && y == Complex.Zero)) return NamedValue.Refuse("pole", "R_D diverges when z is zero or when x and y are both zero.");
        return Wrap(Rd(x, y, z), "R_D by the duplication theorem with a fifth-order series");
    }

    /// <summary>
    /// R_J(x, y, z, p) = (3/2) ∫ from 0 to ∞ of dt / ((t + p) sqrt((t + x)(t + y)(t + z))); p must be nonzero, and a negative real p gives the
    /// Cauchy principal value.
    /// </summary>
    public static NamedValue RJ(Complex x, Complex y, Complex z, Complex p)
    {
        if ((CheckFinite(x, y, z, p) ?? CheckCut(x, y, z)) is { } refusal) return refusal;
        if (p == Complex.Zero) return NamedValue.Refuse("pole", "R_J diverges when p is zero.");
        if (Zeros(x, y, z) > 1) return NamedValue.Refuse("pole", "R_J diverges when two of x, y, z are zero.");
        var value = Rj(x, y, z, p, out var failure, out var method);
        if (failure is not null) return NamedValue.Refuse("resource-limited", failure);
        var result = Wrap(value, method);
        return OnNegativeAxis(p) && !result.IsRefusal ? result.With(PrincipalNote) : result;
    }

    /// <summary>R_C(x, y) = (1/2) ∫ from 0 to ∞ of dt / ((t + y) sqrt(t + x)); a negative real y gives the Cauchy principal value.</summary>
    public static NamedValue RC(Complex x, Complex y)
    {
        if ((CheckFinite(x, y) ?? CheckCut(x)) is { } refusal) return refusal;
        if (y == Complex.Zero) return NamedValue.Refuse("pole", "R_C diverges when y is zero.");
        if (OnNegativeAxis(y))
        {
            var principal = Wrap(RcPrincipal(x, y), "Cauchy principal value for y < 0: R_C(x, y) = sqrt(x/(x - y)) R_C(x - y, -y) (Carlson 1995, (21); DLMF 19.2.20)");
            return principal.IsRefusal ? principal : principal.With("Principal value: the integrand has a simple pole on the path of integration, at t = -y, so the result is the Cauchy principal value (DLMF 19.2.17).");
        }
        return Wrap(Rc(x, y), "R_C by the duplication theorem with a seventh-order series");
    }

    private static NamedValue Wrap(Complex value, string method)
    {
        if (!Finite(value)) return NamedValue.Refuse("resource-limited", "The result is outside the double range.");
        return NamedValue.Ok(value, ApproximationStatus.Numerical, Note, ApproximationStatuses.StatusLine(ApproximationStatus.Numerical), "Method: " + method + ".");
    }

    /// <summary>R_C(x, y) for a negative real y, as a principal value; x lies off the negative real axis.</summary>
    private static Complex RcPrincipal(Complex x, Complex y) => x == Complex.Zero ? Complex.Zero : Complex.Sqrt(x) / Complex.Sqrt(x - y) * Rc(x - y, -y);

    /// <summary>
    /// R_J(x, y, z, p) for x, y, z off the negative real axis with at most one of them zero, and p nonzero; a negative real p gives the principal
    /// value. <paramref name="failure"/> is null on success and otherwise says why no value could be given.
    /// </summary>
    internal static Complex Rj(Complex x, Complex y, Complex z, Complex p, out string? failure, out string method)
    {
        failure = null;
        // R_J with p equal to one of x, y, z is R_D, whose duplication holds on the whole cut plane (Carlson 1995, (34)).
        if (p == x || p == y || p == z)
        {
            method = "R_J(x, y, z, z) = R_D(x, y, z) by the duplication theorem with a fifth-order series";
            return p == z ? Rd(x, y, z) : p == y ? Rd(x, z, y) : Rd(y, z, x);
        }
        // R_J is homogeneous of degree -3/2, so the arguments are scaled by a power of two to modulus about 1.
        var largest = Math.Max(Math.Max(x.Magnitude, y.Magnitude), Math.Max(z.Magnitude, p.Magnitude));
        var exponent = Math.ILogB(largest);
        var s = Math.ScaleB(1.0, -exponent);
        x *= s; y *= s; z *= s; p *= s;
        var factor = Math.Pow(2, -1.5 * exponent);
        Complex value;
        if (OnNegativeAxis(p))
        {
            if (RealNonnegative(x) && RealNonnegative(y) && RealNonnegative(z))
            {
                value = RealPrincipal(x.Real, y.Real, z.Real, -p.Real);
                method = "Cauchy principal value for p < 0 by Carlson's transformation to R_J with a positive fourth argument, R_F and R_C (Carlson 1995, (33); DLMF 19.20.14)";
            }
            else
            {
                value = Shifted(x, y, z, p, out failure);
                method = "Cauchy principal value for p < 0: tanh-sinh quadrature of the defining integral from 0 to N with the pole subtracted symmetrically (Gauss-Kronrod near the pole), plus the duplication theorem for R_J at the arguments shifted by N";
            }
        }
        else if (MeetsConditions(x, y, z, p))
        {
            value = Duplication(x, y, z, p);
            method = "R_J by Carlson's duplication algorithm with a fifth-order series (Carlson 1995)";
        }
        else
        {
            value = Shifted(x, y, z, p, out failure);
            method = "R_J outside the conditions of Carlson's algorithm: tanh-sinh quadrature of the defining integral from 0 to N, plus the duplication theorem for R_J at the arguments shifted by N";
        }
        if (failure is null && !Finite(value)) failure = "The duplication did not settle.";
        return value * factor;
    }

    private static bool RealNonnegative(Complex c) => c.Imaginary == 0 && c.Real >= 0;

    /// <summary>Carlson's conditions of validity for the duplication algorithm for R_J (Carlson 1995, Section 2, the algorithm for R_J).</summary>
    internal static bool MeetsConditions(Complex x, Complex y, Complex z, Complex p)
    {
        if (x.Real >= 0 && y.Real >= 0 && z.Real >= 0 && p.Real > 0) return true;
        if (p == Complex.Zero || OnNegativeAxis(p)) return false;
        if (RealNonnegative(x) && RealNonnegative(y) && RealNonnegative(z)) return true;
        static bool Conjugates(Complex a, Complex b) => a.Imaginary != 0 && a == Complex.Conjugate(b);
        return (RealNonnegative(x) && Conjugates(y, z)) || (RealNonnegative(y) && Conjugates(x, z)) || (RealNonnegative(z) && Conjugates(x, y));
    }

    /// <summary>Carlson's duplication algorithm for R_J (Carlson 1995, (24) to (32)); the caller has checked the conditions of validity.</summary>
    private static Complex Duplication(Complex x, Complex y, Complex z, Complex p)
    {
        var a0 = (x + y + z + 2 * p) / 5;
        var delta = (p - x) * (p - y) * (p - z);
        var q = Math.Pow(Tolerance / 4, -1.0 / 6) * Math.Max(Math.Max((a0 - x).Magnitude, (a0 - y).Magnitude), Math.Max((a0 - z).Magnitude, (a0 - p).Magnitude));
        var (xm, ym, zm, pm, am) = (x, y, z, p, a0);
        double pow4 = 1;
        var sum = Complex.Zero;
        for (var i = 0; i < MaxSteps; i++)
        {
            if (pow4 * q < am.Magnitude)
            {
                var t = pow4 / am;
                var bx = (a0 - x) * t;
                var by = (a0 - y) * t;
                var bz = (a0 - z) * t;
                var bp = (-bx - by - bz) / 2;
                var e2 = bx * by + bx * bz + by * bz - 3 * bp * bp;
                var e3 = bx * by * bz + 2 * e2 * bp + 4 * bp * bp * bp;
                var e4 = (2 * bx * by * bz + e2 * bp + 3 * bp * bp * bp) * bp;
                var e5 = bx * by * bz * bp * bp;
                var series = (24024 - 5148 * e2 + 2457 * e2 * e2 + 4004 * e3 - 4158 * e2 * e3 - 3276 * e4 + 2772 * e5) / 24024;
                return pow4 * series / (am * Complex.Sqrt(am)) + 6 * sum;
            }
            var sx = Complex.Sqrt(xm);
            var sy = Complex.Sqrt(ym);
            var sz = Complex.Sqrt(zm);
            var sp = Complex.Sqrt(pm);
            var lambda = sx * sy + sx * sz + sy * sz;
            var d = (sp + sx) * (sp + sy) * (sp + sz);
            var e = delta * (pow4 * pow4 * pow4) / (d * d);
            sum += RcOnePlus(e) * pow4 / d;
            pow4 *= 0.25;
            am = (am + lambda) / 4;
            xm = (xm + lambda) / 4;
            ym = (ym + lambda) / 4;
            zm = (zm + lambda) / 4;
            pm = (pm + lambda) / 4;
        }
        return new Complex(double.NaN, double.NaN);
    }

    /// <summary>R_C(1, 1 + e), as a principal value when 1 + e is a negative real (Carlson 1995, (21)).</summary>
    private static Complex RcOnePlus(Complex e)
    {
        var w = 1 + e;
        if (w == Complex.Zero) return new Complex(double.NaN, double.NaN);
        return OnNegativeAxis(w) ? RcPrincipal(Complex.One, w) : Rc(Complex.One, w);
    }

    /// <summary>
    /// The principal value R_J(x, y, z, -q) for real x, y, z ≥ 0 (at most one zero) and q &gt; 0 (Carlson 1995, (33); DLMF 19.20.14): with y the middle
    /// value, (y + q) R_J(x, y, z, -q) = (P - y) R_J(x, y, z, P) - 3 R_F(x, y, z) + 3 sqrt(xyz / (xz + Pq)) R_C(xz + Pq, Pq), P - y = (z - y)(y - x)/(y + q).
    /// </summary>
    private static Complex RealPrincipal(double x, double y, double z, double q)
    {
        Span<double> v = [x, y, z];
        v.Sort();
        (x, y, z) = (v[0], v[1], v[2]);
        var excess = (z - y) * (y - x) / (y + q);
        var big = y + excess;
        var c = x * z + big * q;
        var first = excess == 0 ? Complex.Zero : excess * Duplication(x, y, z, big);
        return (first - 3 * Rf(x, y, z) + 3 * Math.Sqrt(x * y * z / c) * Rc(c, big * q)) / (y + q);
    }

    /// <summary>
    /// R_J = (3/2) ∫ from 0 to N of the integrand + R_J(x + N, y + N, z + N, p + N), exact for every real N ≥ 0 because t + x stays in the cut plane
    /// for real t ≥ 0; N is chosen so that the shifted arguments have positive real parts and meet Carlson's first condition. A negative real p
    /// gives the principal value, with the pole subtracted symmetrically on a short interval around it.
    /// </summary>
    private static Complex Shifted(Complex x, Complex y, Complex z, Complex p, out string? failure)
    {
        failure = null;
        var lowest = Math.Min(Math.Min(x.Real, y.Real), Math.Min(z.Real, p.Real));
        var n = Math.Max(0, -lowest) + 1;
        var tail = Duplication(x + n, y + n, z + n, p + n);
        var roots = new[] { x, y, z };
        // The integrand at t = anchor + offset, with each t + a formed as (anchor + a) + offset so that a branch point or pole close to an end of a
        // panel keeps its true distance from the node.
        Complex G(double anchor, double offset) => 1 / (Complex.Sqrt(anchor + x + offset) * Complex.Sqrt(anchor + y + offset) * Complex.Sqrt(anchor + z + offset));
        Complex F(double anchor, double offset) => G(anchor, offset) / (anchor + p + offset);
        var cuts = new List<double> { 0, n };
        foreach (var a in new[] { x, y, z, p })
            if (-a.Real > 0 && -a.Real < n) cuts.Add(-a.Real);
        var integral = Complex.Zero;
        var principal = OnNegativeAxis(p);
        double low = 0, high = 0;
        if (principal)
        {
            var t0 = -p.Real;
            var h = 0.5 * Math.Min(Math.Min(t0, n - t0), roots.Min(r => (t0 + r).Magnitude));
            if (!(h > 0)) { failure = "The pole of the principal value coincides with a branch point of the integrand."; return Complex.NaN; }
            (low, high) = (t0 - h, t0 + h);
            cuts.RemoveAll(c => c > low && c < high);
            cuts.Add(low);
            cuts.Add(high);
            var piece = PrincipalPiece(G, t0, h, roots, out var settled);
            if (!settled) { failure = "The Gauss-Kronrod rule around the pole of the principal value did not settle."; return Complex.NaN; }
            integral += piece;
        }
        cuts.Sort();
        for (var i = 0; i + 1 < cuts.Count; i++)
        {
            var (a, b) = (cuts[i], cuts[i + 1]);
            if (!(b > a) || (principal && a == low && b == high)) continue;
            if (!TanhSinh(F, a, b, 0, out var part)) { failure = "The tanh-sinh quadrature of the defining integral from 0 to N did not settle."; return Complex.NaN; }
            integral += part;
        }
        return 1.5 * integral + tail;
    }

    private static readonly Lazy<KronrodRule> Kronrod = new(() => QuadratureRules.GaussKronrodLegendre(15));

    /// <summary>
    /// The principal value of ∫ from t0 - h to t0 + h of G(t) / (t - t0) dt = (1/2) ∫ from -1 to 1 of (G(t0 + hξ) - G(t0 - hξ)) / ξ dξ, whose integrand is
    /// even and analytic (its value at ξ = 0 is 2h G'(t0)), by the 15-point Gauss and 31-point Kronrod rules.
    /// </summary>
    private static Complex PrincipalPiece(Func<double, double, Complex> g, double t0, double h, Complex[] roots, out bool settled)
    {
        var rule = Kronrod.Value;
        var g0 = g(t0, 0);
        var derivative = -0.5 * g0 * roots.Aggregate(Complex.Zero, (sum, r) => sum + 1 / (t0 + r));
        Complex kronrod = 0, gauss = 0;
        double magnitude = 0;
        for (var i = 0; i < rule.Nodes.Count; i++)
        {
            var xi = rule.Nodes[i];
            // The rule's middle node is zero up to rounding; the difference quotient there is replaced by its limit.
            var value = Math.Abs(xi) < 1e-8 ? h * derivative : (g(t0, h * xi) - g(t0, -h * xi)) / (2 * xi);
            kronrod += rule.KronrodWeights[i] * value;
            gauss += rule.GaussWeights[i] * value;
            magnitude += Math.Abs(rule.KronrodWeights[i]) * value.Magnitude;
        }
        settled = Finite(kronrod) && (kronrod - gauss).Magnitude <= 1e-12 * magnitude;
        return kronrod;
    }

    private const double HalfPi = Math.PI / 2;
    private const double MaxAbscissa = 6.0;

    /// <summary>
    /// Tanh–sinh quadrature of f on [a, b], f given as f(anchor, offset) for the point anchor + offset; the nodes near each end are offsets from that
    /// end, so an integrable singularity at or near an end is resolved. Panels that do not settle by level 8 are halved, to a depth of 12.
    /// </summary>
    private static bool TanhSinh(Func<double, double, Complex> f, double a, double b, int depth, out Complex result)
    {
        var c = (a + b) / 2;
        var half = (b - a) / 2;
        var sum = HalfPi * f(c, 0);
        var magnitude = sum.Magnitude;
        var previous = Complex.Zero;
        result = Complex.NaN;
        for (var level = 0; level <= 8; level++)
        {
            var step = Math.ScaleB(1.0, -level);
            var stride = level == 0 ? 1 : 2;
            for (var k = 1; k * step <= MaxAbscissa; k += stride)
            {
                var u = k * step;
                var v = HalfPi * Math.Sinh(u);
                var e = Math.Exp(-2 * v);
                var distance = 2 * e / (1 + e);
                var weight = HalfPi * Math.Cosh(u) * 4 * e / ((1 + e) * (1 + e));
                var offset = half * distance;
                var atA = f(a, offset);
                var atB = f(b, -offset);
                sum += weight * (atA + atB);
                magnitude += weight * (atA.Magnitude + atB.Magnitude);
            }
            var estimate = half * step * sum;
            if (!Finite(estimate)) return false;
            if (level >= 3 && (estimate - previous).Magnitude <= 1e-13 * half * step * magnitude)
            {
                result = estimate;
                return true;
            }
            previous = estimate;
        }
        if (depth >= 12) return false;
        if (!TanhSinh(f, a, c, depth + 1, out var left) || !TanhSinh(f, c, b, depth + 1, out var right)) return false;
        result = left + right;
        return true;
    }

    internal static Complex Rf(Complex x, Complex y, Complex z)
    {
        Complex a = default;
        for (var i = 0; i < MaxSteps; i++)
        {
            var sx = Complex.Sqrt(x);
            var sy = Complex.Sqrt(y);
            var sz = Complex.Sqrt(z);
            var lambda = sx * sy + sx * sz + sy * sz;
            x = (x + lambda) / 4;
            y = (y + lambda) / 4;
            z = (z + lambda) / 4;
            a = (x + y + z) / 3;
            var dx = (a - x) / a;
            var dy = (a - y) / a;
            var dz = (a - z) / a;
            if (Math.Max(Complex.Abs(dx), Math.Max(Complex.Abs(dy), Complex.Abs(dz))) < 0.0025)
            {
                var e2 = dx * dy - dz * dz;
                var e3 = dx * dy * dz;
                return (1 + (e2 / 24 - 0.1 - 3.0 / 44 * e3) * e2 + e3 / 14) / Complex.Sqrt(a);
            }
        }
        return new Complex(double.NaN, double.NaN);
    }

    internal static Complex Rd(Complex x, Complex y, Complex z)
    {
        const double c1 = 3.0 / 14, c2 = 1.0 / 6, c3 = 9.0 / 22, c4 = 3.0 / 26, c5 = 0.25 * c3, c6 = 1.5 * c4;
        var sum = Complex.Zero;
        double factor = 1;
        for (var i = 0; i < MaxSteps; i++)
        {
            var sx = Complex.Sqrt(x);
            var sy = Complex.Sqrt(y);
            var sz = Complex.Sqrt(z);
            var lambda = sx * sy + sx * sz + sy * sz;
            sum += factor / (sz * (z + lambda));
            factor *= 0.25;
            x = (x + lambda) / 4;
            y = (y + lambda) / 4;
            z = (z + lambda) / 4;
            var a = (x + y + 3 * z) / 5;
            var dx = (a - x) / a;
            var dy = (a - y) / a;
            var dz = (a - z) / a;
            if (Math.Max(Complex.Abs(dx), Math.Max(Complex.Abs(dy), Complex.Abs(dz))) < 0.0015)
            {
                var ea = dx * dy;
                var eb = dz * dz;
                var ec = ea - eb;
                var ed = ea - 6 * eb;
                var ee = ed + ec + ec;
                return 3 * sum + factor * (1 + ed * (-c1 + c5 * ed - c6 * dz * ee) + dz * (c2 * ee + dz * (-c3 * ec + dz * c4 * ea))) / (a * Complex.Sqrt(a));
            }
        }
        return new Complex(double.NaN, double.NaN);
    }

    internal static Complex Rc(Complex x, Complex y)
    {
        for (var i = 0; i < MaxSteps; i++)
        {
            var lambda = 2 * Complex.Sqrt(x) * Complex.Sqrt(y) + y;
            x = (x + lambda) / 4;
            y = (y + lambda) / 4;
            var a = (x + y + y) / 3;
            var s = (y - a) / a;
            if (Complex.Abs(s) < 0.0012)
                return (1 + s * s * (0.3 + s * (1.0 / 7 + s * (0.375 + s * 9.0 / 22)))) / Complex.Sqrt(a);
        }
        return new Complex(double.NaN, double.NaN);
    }
}

/// <summary>
/// The Legendre complete and incomplete elliptic integrals of the first, second and third kind, in the parameter m = k² (not the modulus k).
/// K(m) = ∫ from 0 to π/2 of dθ / sqrt(1 − m sin²θ), E(m) = ∫ of sqrt(1 − m sin²θ) dθ, Π(n|m) = ∫ of dθ / ((1 − n sin²θ) sqrt(1 − m sin²θ)); the incomplete forms
/// run from 0 to φ and extend to every real φ by F(jπ + r) = 2jK + F(r), and likewise for E and Π.
/// Evaluation is through Carlson's R_F, R_D and R_J (DLMF 19.25). K and E for real m &gt; 1 and every form beyond m s² &gt; 1 lie on a cut of m, so a side
/// is needed (m + i0 is above). With a real n &gt; 1 (or n sin²φ &gt; 1 for the incomplete form) the integrand has a pole on the path and the result is the
/// Cauchy principal value: K(m) − Π(m/n | m) (DLMF 19.6.5) for the complete form with real m &lt; 1, and otherwise the principal value of R_J.
/// </summary>
public static class EllipticIntegrals
{
    private const string Convention = "Convention: parameter m = k^2 (not the modulus k); K(m) = integral of dtheta/sqrt(1 - m sin^2 theta), Pi(n|m) = integral of dtheta/((1 - n sin^2 theta) sqrt(1 - m sin^2 theta)); cut on m > 1.";

    private const double TinyImaginary = 1e-290;

    /// <summary>Whether an imaginary part must be injected to follow the requested side of the cut.</summary>
    private static Complex Sided(Complex m, CutSide side) =>
        m.Imaginary == 0 && m.Real > 1 && side != CutSide.None ? new Complex(m.Real, side == CutSide.Above ? TinyImaginary : -TinyImaginary) : m;

    private static NamedValue Done(Complex value, string method, bool onCut, CutSide side, params string[] extra)
    {
        if (!double.IsFinite(value.Real) || !double.IsFinite(value.Imaginary)) return NamedValue.Refuse("resource-limited", "The result is outside the double range.");
        var notes = new List<string> { Convention, ApproximationStatuses.StatusLine(ApproximationStatus.Numerical), "Method: " + method + "." };
        if (onCut) notes.Add($"Side: m taken as the limit from {(side == CutSide.Above ? "above (Im m -> 0+)" : "below (Im m -> 0-)")}.");
        notes.AddRange(extra);
        return NamedValue.Ok(value, ApproximationStatus.Numerical, [.. notes]);
    }

    private static NamedValue? Validate(Complex m, CutSide side, out bool onCut)
    {
        onCut = m.Imaginary == 0 && m.Real > 1;
        if (!double.IsFinite(m.Real) || !double.IsFinite(m.Imaginary)) return NamedValue.Refuse("domain:outside-supported", "The parameter must be finite.");
        if (onCut && side == CutSide.None)
            return NamedValue.Refuse("ambiguous:branch-cut-side", $"m = {m.Real:R} lies on the branch cut [1, infinity); give the side, above (+0i) or below (-0i).");
        return null;
    }

    /// <summary>The complete integral of the first kind K(m).</summary>
    public static NamedValue K(Complex m, CutSide side = CutSide.None)
    {
        if (Validate(m, side, out var onCut) is { } refusal) return refusal;
        if (m == Complex.One) return NamedValue.Refuse("pole", "K(1) diverges logarithmically.");
        var value = CarlsonIntegrals.Rf(0, 1 - Sided(m, side), 1);
        return Done(value, "K(m) = R_F(0, 1 - m, 1)", onCut, side);
    }

    /// <summary>The complete integral of the second kind E(m).</summary>
    public static NamedValue E(Complex m, CutSide side = CutSide.None)
    {
        if (Validate(m, side, out var onCut) is { } refusal) return refusal;
        if (m == Complex.One) return NamedValue.Ok(1, ApproximationStatus.Exact, Convention, "E(1) = 1.");
        var ms = Sided(m, side);
        var one = 1 - ms;
        var value = CarlsonIntegrals.Rf(0, one, 1) - ms / 3 * CarlsonIntegrals.Rd(0, one, 1);
        return Done(value, "E(m) = R_F(0, 1 - m, 1) - (m/3) R_D(0, 1 - m, 1)", onCut, side);
    }

    /// <summary>The complete integral of the third kind Π(n|m).</summary>
    public static NamedValue Pi(Complex n, Complex m, CutSide side = CutSide.None)
    {
        if (Validate(m, side, out var onCut) is { } refusal) return refusal;
        if (!double.IsFinite(n.Real) || !double.IsFinite(n.Imaginary)) return NamedValue.Refuse("domain:outside-supported", "The characteristic must be finite.");
        if (m == Complex.One) return NamedValue.Refuse("pole", "Pi(n|1) diverges.");
        if (n == Complex.One) return NamedValue.Refuse("pole", "Pi(1|m) diverges.");
        if (n == Complex.Zero) return K(m, side);
        var ms = Sided(m, side);
        var principal = n.Imaginary == 0 && n.Real > 1;
        if (principal && m.Imaginary == 0 && m.Real < 1)
        {
            var kv = CarlsonIntegrals.Rf(0, 1 - ms, 1);
            var other = Pi(m.Real / n.Real, m, side);
            if (other.IsRefusal) return other;
            return Done(kv - other.Value, "Cauchy principal value for n > 1: Pi(n|m) = K(m) - Pi(m/n|m) (DLMF 19.6.5)", onCut, side, CarlsonIntegrals.PrincipalNote);
        }
        var oneMinusM = 1 - ms;
        var rj = CarlsonIntegrals.Rj(0, oneMinusM, 1, 1 - n, out var failure, out var rjMethod);
        if (failure is not null) return NamedValue.Refuse("resource-limited", failure);
        var value = CarlsonIntegrals.Rf(0, oneMinusM, 1) + n / 3 * rj;
        var method = "Pi(n|m) = R_F(0, 1 - m, 1) + (n/3) R_J(0, 1 - m, 1, 1 - n), with " + rjMethod;
        return principal ? Done(value, method, onCut, side, CarlsonIntegrals.PrincipalNote) : Done(value, method, onCut, side);
    }

    private static (double Remainder, long Periods) ReduceAmplitude(double phi)
    {
        var periods = (long)Math.Round(phi / Math.PI);
        return (phi - periods * Math.PI, periods);
    }

    /// <summary>The incomplete integral of the first kind F(φ|m) for real φ.</summary>
    public static NamedValue F(double phi, Complex m, CutSide side = CutSide.None) => Incomplete(1, 0, phi, m, side);

    /// <summary>The incomplete integral of the second kind E(φ|m) for real φ.</summary>
    public static NamedValue E(double phi, Complex m, CutSide side = CutSide.None) => Incomplete(2, 0, phi, m, side);

    /// <summary>The incomplete integral of the third kind Π(n; φ|m) for real φ.</summary>
    public static NamedValue Pi(Complex n, double phi, Complex m, CutSide side = CutSide.None) => Incomplete(3, n, phi, m, side);

    private static NamedValue Incomplete(int kind, Complex n, double phi, Complex m, CutSide side)
    {
        if (!double.IsFinite(phi)) return NamedValue.Refuse("domain:outside-supported", "The amplitude must be finite.");
        if (Math.Abs(phi) > 1e9) return NamedValue.Refuse("resource-limited", "The amplitude must satisfy |phi| <= 1e9.");
        if (!double.IsFinite(m.Real) || !double.IsFinite(m.Imaginary)) return NamedValue.Refuse("domain:outside-supported", "The parameter must be finite.");
        if (kind == 3 && (!double.IsFinite(n.Real) || !double.IsFinite(n.Imaginary))) return NamedValue.Refuse("domain:outside-supported", "The characteristic must be finite.");
        var (r, periods) = ReduceAmplitude(phi);
        var s = Math.Sin(r);
        var c = Math.Cos(r);
        var s2 = s * s;
        // m s^2 crosses 1 only for real m > 1 here (or for complex m, which has no cut in these arguments).
        var onCut = m.Imaginary == 0 && (m.Real > 1 && s2 * m.Real > 1 || m.Real > 1 && periods != 0);
        if (onCut && side == CutSide.None)
            return NamedValue.Refuse("ambiguous:branch-cut-side", $"m = {m.Real:R} puts this amplitude on the branch cut; give the side, above (+0i) or below (-0i).");
        var ms = Sided(m, side);
        var y = 1 - ms * s2;
        Complex value;
        string method;
        var principal = false;
        switch (kind)
        {
            case 1:
                value = s * CarlsonIntegrals.Rf(c * c, y, 1);
                method = "F(phi|m) = sin(phi) R_F(cos^2 phi, 1 - m sin^2 phi, 1)";
                break;
            case 2:
                value = s * CarlsonIntegrals.Rf(c * c, y, 1) - ms * s2 * s / 3 * CarlsonIntegrals.Rd(c * c, y, 1);
                method = "E(phi|m) = sin(phi) R_F - (m sin^3(phi)/3) R_D";
                break;
            default:
            {
                var p = 1 - n * s2;
                if (p == Complex.Zero)
                    return NamedValue.Refuse("pole", "The integrand has a pole at the end of the path (n sin^2 phi = 1), where the integral diverges.");
                principal = n.Imaginary == 0 && (p.Real < 0 || (n.Real > 1 && periods != 0));
                var rj = CarlsonIntegrals.Rj(c * c, y, 1, p, out var failure, out var rjMethod);
                if (failure is not null) return NamedValue.Refuse("resource-limited", failure);
                value = s * CarlsonIntegrals.Rf(c * c, y, 1) + n * s2 * s / 3 * rj;
                method = "Pi(n;phi|m) = sin(phi) R_F + (n sin^3(phi)/3) R_J(cos^2 phi, 1 - m sin^2 phi, 1, 1 - n sin^2 phi), with " + rjMethod;
                break;
            }
        }
        var extra = new List<string>();
        if (periods != 0)
        {
            NamedValue complete = kind switch
            {
                1 => K(m, side),
                2 => E(m, side),
                _ => Pi(n, m, side)
            };
            if (complete.IsRefusal) return complete;
            value += 2 * periods * complete.Value;
            extra.Add($"Periodic extension: phi = {periods}*pi + {r:R}, so the result adds {2 * periods} times the complete integral.");
        }
        if (principal) extra.Add(CarlsonIntegrals.PrincipalNote);
        return Done(value, method, onCut, side, [.. extra]);
    }

    /// <summary>The arithmetic–geometric mean with the right choice of square root, used to cross-check K(m) = π / (2 AGM(1, sqrt(1 − m))).</summary>
    public static Complex Agm(Complex a, Complex b)
    {
        for (var i = 0; i < 80; i++)
        {
            var next = (a + b) / 2;
            var root = Complex.Sqrt(a * b);
            // Right choice: |a - b| must not exceed |a + b|.
            if (Complex.Abs(root - next) > Complex.Abs(root + next)) root = -root;
            a = next;
            b = root;
            if (Complex.Abs(a - b) <= 1e-16 * Complex.Abs(a)) break;
        }
        return a;
    }
}
