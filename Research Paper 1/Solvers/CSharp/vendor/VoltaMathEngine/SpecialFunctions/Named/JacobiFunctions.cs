using System.Numerics;
using VoltaMathEngine.NumericalMethods.Approximation;

namespace VoltaMathEngine.SpecialFunctions.Named;

/// <summary>
/// The Jacobi elliptic functions sn, cn, dn and the amplitude am for a complex argument u and a real or complex parameter m = k² (not the modulus k).
/// sn(u|m) = sin am(u|m), cn = cos am, dn = sqrt(1 − m sn²); with K = K(m) and K′ = K(1 − m) the periods are (DLMF Table 22.4.1)
/// sn: 4K and 2iK′, cn: 4K and 2K + 2iK′, dn: 2K and 4iK′, and each has simple poles at 2jK + (2l + 1)iK′.
/// Evaluation for a real m: for 0 &lt; m &lt; 1 the real functions come from the descending Landen (arithmetic–geometric mean) transformation
/// (Abramowitz and Stegun 16.4), the argument is reduced modulo the real and imaginary periods, and the complex value follows from the
/// addition theorem with the imaginary argument (A&amp;S 16.21); for m &lt; 0 and m &gt; 1 the imaginary-modulus and reciprocal-modulus
/// transformations of DLMF 22.17 reduce to that case. For a complex m the reciprocal-modulus transformation (DLMF 22.17.2–4) brings |m| ≤ 1 and
/// Jacobi's imaginary transformation (DLMF 22.6.12–14) brings Re m ≤ 1/2, where the nome q = exp(−πK′/K) satisfies |q| &lt; 0.07; the argument is
/// reduced modulo 2K and 2iK′ and the functions are quotients of theta functions (DLMF 22.2.4–6), each theta series summed as exponentials of one
/// combined exponent. The nome is checked against m = θ₂⁴/θ₃⁴ and K = (π/2) θ₃², and a failed check is refused rather than returned.
/// The amplitude for real u and 0 ≤ m ≤ 1 is the Landen angle; otherwise it is the branch of −i log(cn + i sn) continuous from am(0) = 0 along the
/// straight segment from 0 to u, which is the integral of dn along that segment.
/// </summary>
public static class JacobiFunctions
{
    private const string Convention = "Convention: parameter m = k^2 (not the modulus k); sn(u|m) = sin(am(u|m)); periods sn: 4K and 2iK', cn: 4K and 2K + 2iK', dn: 2K and 4iK' with K = K(m), K' = K(1-m); simple poles at 2jK + (2l+1)iK'.";

    private const string LandenMethod = "Method: descending Landen transformation with the addition theorem for an imaginary argument.";

    private const string ThetaMethod = "Method: reciprocal-modulus and imaginary transformations to |m| <= 1, Re m <= 1/2, reduction modulo 2K and 2iK', and quotients of theta functions with the nome q = exp(-pi K'/K), checked against m = theta2^4/theta3^4.";

    private const string AmplitudeBranch = "Branch: am(u|m) is continued from am(0|m) = 0 along the straight segment from 0 to u, where it is the integral of dn; it equals -i log(cn + i sn) up to a multiple of 2 pi fixed by that continuation.";

    private readonly record struct Trio(Complex Sn, Complex Cn, Complex Dn);

    private static readonly Complex I = Complex.ImaginaryOne;

    /// <summary>sn(u|m).</summary>
    public static NamedValue Sn(Complex u, Complex m) => Select(u, m, 0);

    /// <summary>cn(u|m).</summary>
    public static NamedValue Cn(Complex u, Complex m) => Select(u, m, 1);

    /// <summary>dn(u|m).</summary>
    public static NamedValue Dn(Complex u, Complex m) => Select(u, m, 2);

    private static NamedValue? Check(Complex u, Complex m)
    {
        if (!double.IsFinite(u.Real) || !double.IsFinite(u.Imaginary) || !double.IsFinite(m.Real) || !double.IsFinite(m.Imaginary))
            return NamedValue.Refuse("domain:outside-supported", "The argument and parameter must be finite.");
        if (Complex.Abs(u) > 1e8) return NamedValue.Refuse("resource-limited", "The argument must satisfy |u| <= 1e8.");
        if (Complex.Abs(m) > 1e12) return NamedValue.Refuse("resource-limited", "The parameter must satisfy |m| <= 1e12.");
        return null;
    }

    private static NamedValue Select(Complex u, Complex m, int which)
    {
        if (Check(u, m) is { } refusal) return refusal;
        Trio trio;
        var notes = new List<string> { Convention, ApproximationStatuses.StatusLine(ApproximationStatus.Numerical) };
        var status = ApproximationStatus.Numerical;
        if (m.Imaginary == 0)
        {
            trio = Evaluate(u, m.Real, out var pole);
            if (pole) return PoleRefusal();
            notes.Add(LandenMethod);
        }
        else
        {
            var parameter = ThetaParameter.Of(m);
            if (parameter.Failure is { } failure) return NamedValue.Refuse("resource-limited", failure);
            trio = parameter.Evaluate(u, out var pole, out var lost);
            if (pole) return PoleRefusal();
            notes.Add(ThetaMethod);
            if (lost > 1e-11)
            {
                status = ApproximationStatus.Estimate;
                notes[1] = ApproximationStatuses.StatusLine(status);
                notes.Add($"Reduction: the argument was reduced by many periods, so about {lost:G2} of absolute accuracy in the reduced argument is lost; the value is labelled an estimate.");
            }
        }
        var value = which == 0 ? trio.Sn : which == 1 ? trio.Cn : trio.Dn;
        if (!double.IsFinite(value.Real) || !double.IsFinite(value.Imaginary)) return NamedValue.Refuse("resource-limited", "The result is outside the double range.");
        if (u.Imaginary == 0 && m.Imaginary == 0) value = new Complex(value.Real, 0);
        return new NamedValue(value, status, notes);
    }

    private static NamedValue PoleRefusal() => NamedValue.Refuse("pole", "The argument is at a pole of the Jacobi functions, 2jK + (2l+1)iK'.");

    /// <summary>The amplitude am(u|m) for real u and real m: the angle with F(am|m) = u for 0 ≤ m ≤ 1, and otherwise as for a complex argument.</summary>
    public static NamedValue Am(double u, double m)
    {
        if (!double.IsFinite(u) || !double.IsFinite(m)) return NamedValue.Refuse("domain:outside-supported", "The argument and parameter must be finite.");
        if (m < 0 || m > 1) return Am(new Complex(u, 0), new Complex(m, 0));
        if (Math.Abs(u) > 1e8) return NamedValue.Refuse("resource-limited", "The argument must satisfy |u| <= 1e8.");
        double value;
        if (m < 1e-9) value = u - m / 4 * (u - Math.Sin(u) * Math.Cos(u));
        else if (m == 1) value = Math.Atan(Math.Sinh(u));
        else value = Landen(u, m).Am;
        return NamedValue.Ok(value, ApproximationStatus.Numerical, Convention, ApproximationStatuses.StatusLine(ApproximationStatus.Numerical), "Method: descending Landen transformation.");
    }

    /// <summary>
    /// The amplitude am(u|m) for complex u and m: the branch of −i log(cn + i sn) continuous from am(0) = 0 along the straight segment from 0 to u, the
    /// integral of dn along it. It is refused with ambiguous:path-crosses-singularity when the segment meets a pole of dn, a branch point of am.
    /// </summary>
    public static NamedValue Am(Complex u, Complex m)
    {
        if (Check(u, m) is { } refusal) return refusal;
        if (u.Imaginary == 0 && m.Imaginary == 0 && m.Real >= 0 && m.Real <= 1) return Am(u.Real, m.Real);
        if (u == Complex.Zero) return NamedValue.Ok(0, ApproximationStatus.Exact, Convention, AmplitudeBranch, "am(0|m) = 0.");
        ThetaParameter? parameter = null;
        if (m.Imaginary != 0)
        {
            parameter = ThetaParameter.Of(m);
            if (parameter.Failure is { } failure) return NamedValue.Refuse("resource-limited", failure);
        }
        var lost = 0.0;
        bool At(Complex t, out Complex phase, out Complex dn)
        {
            bool pole;
            Trio trio;
            if (parameter is null) trio = Evaluate(t, m.Real, out pole);
            else
            {
                trio = parameter.Evaluate(t, out pole, out var l);
                lost = Math.Max(lost, l);
            }
            phase = trio.Cn + I * trio.Sn;
            dn = trio.Dn;
            return !pole && double.IsFinite(phase.Real) && double.IsFinite(phase.Imaginary) && double.IsFinite(dn.Real) && double.IsFinite(dn.Imaginary) && phase != Complex.Zero;
        }
        // The segment is cut into pieces whose number grows with |u| and with the scale of m; each piece is accepted when the change of the
        // principal logarithm, shifted by the multiple of 2 pi nearest Simpson's rule for the integral of dn, agrees with Simpson's rule, and
        // Simpson's and the trapezoid rule agree; otherwise it is halved. A piece that cannot be resolved this way runs into a pole of dn.
        var pieces = (int)Math.Min(400_000, Math.Ceiling(8 + 4 * u.Magnitude * (1 + Math.Sqrt(m.Magnitude))));
        if (pieces >= 400_000) return NamedValue.Refuse("resource-limited", "The argument is too long a path for following the amplitude; |u| (1 + sqrt|m|) must stay below about 1e5.");
        if (!At(Complex.Zero, out var w0, out var d0)) return NamedValue.Refuse("resource-limited", "The functions could not be evaluated at 0.");
        var total = Complex.Zero;
        var budget = 4_000_000;
        for (var j = 0; j < pieces; j++)
        {
            var t0 = u * j / pieces;
            var t1 = u * (j + 1) / pieces;
            if (!At(t1, out var w1, out var d1))
                return NamedValue.Refuse("ambiguous:path-crosses-singularity", "The segment from 0 to u passes through a pole of dn, where am has a logarithmic branch point, so the continuation is not defined.");
            if (!Follow(t0, w0, d0, t1, w1, d1, 0, ref total, ref budget))
                return budget <= 0
                    ? NamedValue.Refuse("resource-limited", "Following the amplitude along the segment needed too many steps.")
                    : NamedValue.Refuse("ambiguous:path-crosses-singularity", "The segment from 0 to u passes through or too close to a pole of dn, where am has a logarithmic branch point, so the continuation is not defined.");
            (w0, d0) = (w1, d1);
        }
        bool Follow(Complex a, Complex wa, Complex da, Complex b, Complex wb, Complex db, int depth, ref Complex sum, ref int left)
        {
            if (--left <= 0 || depth > 60) return false;
            var mid = (a + b) / 2;
            if (!At(mid, out var wm, out var dm)) return false;
            var h = b - a;
            var simpson = h / 6 * (da + 4 * dm + db);
            var trapezoid = h / 4 * (da + 2 * dm + db);
            var step = -I * Complex.Log(wb / wa);
            var turns = Math.Round((simpson - step).Real / (2 * Math.PI));
            var candidate = step + 2 * Math.PI * turns;
            if ((candidate - simpson).Magnitude < 0.25 && (simpson - trapezoid).Magnitude < 0.25)
            {
                sum += candidate;
                return true;
            }
            return Follow(a, wa, da, mid, wm, dm, depth + 1, ref sum, ref left) && Follow(mid, wm, dm, b, wb, db, depth + 1, ref sum, ref left);
        }
        // The value is the principal logarithm at u plus the multiple of 2 pi the continuation fixed, so the rounding of the steps does not accumulate.
        var principal = -I * Complex.Log(w0);
        var value = principal + 2 * Math.PI * Math.Round((total - principal).Real / (2 * Math.PI));
        if (u.Imaginary == 0 && m.Imaginary == 0) value = new Complex(value.Real, 0);
        var status = lost > 1e-11 ? ApproximationStatus.Estimate : ApproximationStatus.Numerical;
        var notes = new List<string> { Convention, ApproximationStatuses.StatusLine(status), AmplitudeBranch, parameter is null ? LandenMethod : ThetaMethod };
        if (lost > 1e-11) notes.Add($"Reduction: the argument was reduced by many periods, so about {lost:G2} of absolute accuracy in the reduced argument is lost; the value is labelled an estimate.");
        return new NamedValue(value, status, notes);
    }

    private static (double Am, double K) Landen(double x, double m)
    {
        var a = new List<double> { 1 };
        var c = new List<double> { Math.Sqrt(m) };
        var b = Math.Sqrt(1 - m);
        for (var n = 0; n < 60; n++)
        {
            var an = a[n];
            var next = (an + b) / 2;
            c.Add((an - b) / 2);
            b = Math.Sqrt(an * b);
            a.Add(next);
            if (Math.Abs(c[n + 1]) <= 1e-17 * next) break;
        }
        var count = a.Count - 1;
        var phi = Math.ScaleB(a[count] * x, count);
        for (var n = count; n >= 1; n--)
            phi = (phi + Math.Asin(Math.Clamp(c[n] * Math.Sin(phi) / a[n], -1, 1))) / 2;
        return (phi, Math.PI / (2 * a[count]));
    }

    private static (double Sn, double Cn, double Dn) RealTrio(double x, double m)
    {
        if (m < 1e-9)
        {
            var sin = Math.Sin(x);
            var cos = Math.Cos(x);
            var shift = m / 4 * (x - sin * cos);
            return (sin - shift * cos, cos + shift * sin, 1 - m / 2 * sin * sin);
        }
        if (m == 1) return (Math.Tanh(x), 1 / Math.Cosh(x), 1 / Math.Cosh(x));
        var (am, _) = Landen(x, m);
        var s = Math.Sin(am);
        var c = Math.Cos(am);
        return (s, c, Math.Sqrt(1 - m + m * c * c));
    }

    private static double CompleteK(double m)
    {
        if (m < 1e-9) return Math.PI / 2 * (1 + m / 4);
        return Landen(0, m).K;
    }

    private static Trio Evaluate(Complex u, double m, out bool pole)
    {
        pole = false;
        if (m > 1)
        {
            var root = Math.Sqrt(m);
            var inner = Evaluate(u * root, 1 / m, out pole);
            return new Trio(inner.Sn / root, inner.Dn, inner.Cn);
        }
        if (m < 0)
        {
            var mu = -m;
            var nu = mu / (1 + mu);
            var root = Math.Sqrt(1 + mu);
            var inner = Evaluate(u * root, nu, out pole);
            if (pole || inner.Dn == Complex.Zero) { pole = true; return default; }
            return new Trio(inner.Sn / inner.Dn / root, inner.Cn / inner.Dn, 1 / inner.Dn);
        }
        if (m == 0) return new Trio(Complex.Sin(u), Complex.Cos(u), Complex.One);
        if (m == 1) return new Trio(Complex.Tanh(u), 1 / Complex.Cosh(u), 1 / Complex.Cosh(u));
        var x = u.Real;
        var y = u.Imaginary;
        var k = CompleteK(m);
        if (y == 0)
        {
            var xr = x - 4 * k * Math.Round(x / (4 * k));
            var (s0, c0, d0) = RealTrio(xr, m);
            return new Trio(s0, c0, d0);
        }
        var m1 = 1 - m;
        var k1 = CompleteK(m1);
        var xr2 = x - 4 * k * Math.Round(x / (4 * k));
        var yr = y - 4 * k1 * Math.Round(y / (4 * k1));
        var (s, c, d) = RealTrio(xr2, m);
        var (s1, c1, d1) = RealTrio(yr, m1);
        var denominator = c1 * c1 + m * s * s * s1 * s1;
        if (denominator < 1e-26) { pole = true; return default; }
        return new Trio(
            new Complex(s * d1, s1 * c1 * c * d) / denominator,
            new Complex(c * c1, -s * s1 * d * d1) / denominator,
            new Complex(d * d1 * c1, -m * s * s1 * c) / denominator);
    }

    /// <summary>
    /// A complex parameter prepared for the theta-function evaluation: the chain of transformations that brings it to |m| ≤ 1 and Re m ≤ 1/2, the
    /// quarter periods K and K′ there, the logarithm of the nome and the theta constants. <see cref="Failure"/> is set when the nome fails its check.
    /// </summary>
    private sealed class ThetaParameter
    {
        private const int Terms = 12;

        // The reciprocal-modulus transformation, when used, is the outer one and the imaginary transformation the inner one.
        private readonly bool _reciprocal;
        private readonly bool _imaginary;
        private readonly Complex _root;
        private readonly Complex _k;
        private readonly Complex _kPrime;
        private readonly Complex _logNome;
        private readonly Complex _theta3;
        private readonly Complex _theta4;
        private readonly Complex _theta2Reduced;

        public string? Failure { get; }

        private ThetaParameter(Complex m)
        {
            if (m.Magnitude > 1)
            {
                _reciprocal = true;
                _root = Complex.Sqrt(m);
                m = 1 / m;
            }
            if (m.Real > 0.5)
            {
                _imaginary = true;
                m = 1 - m;
            }
            _k = CarlsonIntegrals.Rf(0, 1 - m, 1);
            _kPrime = CarlsonIntegrals.Rf(0, m, 1);
            var tau = I * _kPrime / _k;
            _logNome = I * Math.PI * tau;
            if (!(tau.Imaginary > 0) || !double.IsFinite(tau.Real))
            {
                Failure = "The quarter periods of the parameter do not give a nome inside the unit disc.";
                return;
            }
            _theta3 = Sum(Complex.Zero, 0, 1, out _);
            _theta4 = Sum(Complex.Zero, 0, -1, out _);
            _theta2Reduced = Sum(Complex.Zero, 1, 1, out _);
            var mCheck = Complex.Exp(_logNome) * Complex.Pow(_theta2Reduced / _theta3, 4);
            var kCheck = Math.PI / 2 * _theta3 * _theta3;
            if (!((mCheck - m).Magnitude <= 1e-12 * Math.Max(m.Magnitude, 1e-300)) || !((kCheck - _k).Magnitude <= 1e-12 * _k.Magnitude))
                Failure = "The nome failed its check against m = theta2^4/theta3^4 and K = (pi/2) theta3^2, so the theta-function evaluation is not trusted.";
        }

        public static ThetaParameter Of(Complex m) => new(m);

        /// <summary>
        /// Σ over integers n of s^n exp((n² + odd·n) log q + (2n + odd) i ζ): with odd = 0 this is θ₃ (s = 1) or θ₄ (s = −1); with odd = 1 it is θ₂ (s = 1)
        /// or i θ₁ (s = −1), each without the factor q^(1/4). <paramref name="magnitude"/> is the sum of the moduli of the terms.
        /// </summary>
        private Complex Sum(Complex zeta, int odd, int sign, out double magnitude)
        {
            var sum = Complex.Zero;
            magnitude = 0;
            for (var n = -Terms; n <= Terms; n++)
            {
                var term = Complex.Exp((double)(n * n + odd * n) * _logNome + (2 * n + odd) * I * zeta);
                if (sign < 0 && (n & 1) != 0) term = -term;
                sum += term;
                magnitude += term.Magnitude;
            }
            return sum;
        }

        public Trio Evaluate(Complex u, out bool pole, out double lost)
        {
            lost = 0;
            pole = false;
            if (_reciprocal)
            {
                var inner = Core(u * _root, _imaginary, out pole, out lost);
                return pole ? default : new Trio(inner.Sn / _root, inner.Dn, inner.Cn);
            }
            return Core(u, _imaginary, out pole, out lost);
        }

        private Trio Core(Complex u, bool imaginary, out bool pole, out double lost)
        {
            if (!imaginary) return Theta(u, out pole, out lost);
            // Jacobi's imaginary transformation: sn(u|m) = -i sn(iu|1-m)/cn(iu|1-m), cn(u|m) = 1/cn(iu|1-m), dn(u|m) = dn(iu|1-m)/cn(iu|1-m).
            var inner = Theta(I * u, out pole, out lost);
            if (pole) return default;
            var scale = Math.Max(1, Math.Max(inner.Sn.Magnitude, inner.Dn.Magnitude));
            if (inner.Cn.Magnitude <= 1e-13 * scale) { pole = true; return default; }
            return new Trio(-I * inner.Sn / inner.Cn, 1 / inner.Cn, inner.Dn / inner.Cn);
        }

        private Trio Theta(Complex u, out bool pole, out double lost)
        {
            pole = false;
            var a = 2 * _k;
            var b = 2 * I * _kPrime;
            var det = a.Real * b.Imaginary - a.Imaginary * b.Real;
            var alpha = (u.Real * b.Imaginary - u.Imaginary * b.Real) / det;
            var beta = (a.Real * u.Imaginary - a.Imaginary * u.Real) / det;
            var ja = Math.Round(alpha);
            var jb = Math.Round(beta);
            var reduced = u - ja * a - jb * b;
            lost = 2.3e-16 * (Math.Abs(ja) * a.Magnitude + Math.Abs(jb) * b.Magnitude);
            // A shift by 2K negates sn and cn; a shift by 2iK' negates cn and dn.
            var oddA = Math.Abs(ja % 2) == 1;
            var oddB = Math.Abs(jb % 2) == 1;
            double sSign = oddA ? -1 : 1, cSign = oddA ^ oddB ? -1 : 1, dSign = oddB ? -1 : 1;
            // sn is odd and cn, dn are even, so the reduced argument is taken with Im zeta >= 0, where every theta term stays bounded.
            if (beta - jb < 0)
            {
                reduced = -reduced;
                sSign = -sSign;
            }
            var zeta = Math.PI * reduced / (2 * _k);
            var t4 = Sum(zeta, 0, -1, out var size4);
            if (t4.Magnitude <= 1e-13 * size4) { pole = true; return default; }
            var t3 = Sum(zeta, 0, 1, out _);
            var t2 = Sum(zeta, 1, 1, out _);
            var t1 = -I * Sum(zeta, 1, -1, out _);
            return new Trio(
                sSign * _theta3 / _theta2Reduced * t1 / t4,
                cSign * _theta4 / _theta2Reduced * t2 / t4,
                dSign * _theta4 / _theta3 * t3 / t4);
        }
    }

    /// <summary>The real and imaginary quarter periods K(m) and K′(m) = K(1 − m), for 0 &lt; m &lt; 1.</summary>
    internal static (double K, double KPrime) QuarterPeriods(double m) => (CompleteK(m), CompleteK(1 - m));
}
