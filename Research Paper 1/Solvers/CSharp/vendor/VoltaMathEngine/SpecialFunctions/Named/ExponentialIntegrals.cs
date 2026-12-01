using System.Numerics;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.SpecialFunctions.Hypergeometric;

namespace VoltaMathEngine.SpecialFunctions.Named;

/// <summary>
/// The exponential integrals E₁, Eₙ, E_p, Ei and li for complex arguments (DLMF chapters 6 and 8.19).
/// E₁(z) = ∫ from z to ∞ of e^(−t)/t dt, with the principal branch and the cut on (−∞, 0]; an argument on the cut needs a side, E₁(−x ± i0) = −Ei(x) ∓ iπ.
/// E_p(z) = z^(p−1) Γ(1−p, z), which is ∫ from 1 to ∞ of e^(−zt)/t^p dt for Re z &gt; 0, for any real or complex order p, with the principal branch of z^(p−1)
/// and the same cut; for an integer order n ≤ 0 it is e^(−z) times a polynomial in 1/z and has no cut.
/// Ei(x) for x &gt; 0 is the Cauchy principal value of ∫ from −∞ to x of e^t/t dt, Ei(−x) = −E₁(x), and for a non-real z, Ei(z) = −E₁(−z) + iπ sgn(Im z).
/// li(x) = Ei(ln x).
/// Evaluation: the power series E_p(z) = z^(p−1) Γ(1−p) − Σ (−z)^k/(k! (1−p+k)) (DLMF 8.19.10, and its logarithmic limit 8.19.8 at an integer order) summed in
/// 400-bit fixed point, where it loses about 1.44 (|z| + Re z) bits, with the pole of Γ(1−p) and the term k = n−1 combined in closed form when p is within 1/4 of a
/// positive integer n; the continued fraction e^(−z)/(z + p − 1·p/(z + p + 2 − 2(p+1)/(z + p + 4 − …))) by the modified Lentz method, which converges in a few steps
/// when |p| is large; and, when Re(1−p) exceeds |z|, Γ(1−p, z) = Γ(1−p) − γ(1−p, z) with the series of γ. Values are formed through their logarithms, so a value
/// outside the double range is refused with resource-limited:overflow or resource-limited:underflow rather than returned as infinity or zero.
/// E₁ has no zeros on its principal sheet (an argument-principle count over the cut plane finds none), so its relative accuracy holds everywhere on that sheet.
/// </summary>
public static class ExponentialIntegrals
{
    private const double EulerGamma = 0.57721566490153286061;

    private const string E1Convention = "Convention: E1(z) = integral from z to infinity of e^-t/t dt, principal branch, cut on (-infinity, 0]; on the cut E1(-x +- i0) = -Ei(x) -+ i pi.";

    private const int MaxContinuedFractionSteps = 200_000;

    private const double LogMax = 709.782712893384;

    private const double LogMinNormal = -708.3964185322641;

    private const double Epsilon = 1.1102230246251565e-16;

    /// <summary>E₁(z). A negative real z lies on the cut and needs <paramref name="side"/>.</summary>
    public static NamedValue E1(Complex z, CutSide side = CutSide.None) => En(1, z, side);

    /// <summary>E₁(z) as a bare number for the other integrals: a value below the double range is 0 and one above it is infinite.</summary>
    internal static Complex E1Value(Complex z, CutSide side = CutSide.None)
    {
        var value = E1(z, side);
        if (!value.IsRefusal) return value.Value;
        if (value.Refusal!.StartsWith("resource-limited:underflow", StringComparison.Ordinal)) return Complex.Zero;
        if (value.Refusal.StartsWith("resource-limited:overflow", StringComparison.Ordinal)) return new Complex(double.PositiveInfinity, 0);
        return value.Value;
    }

    /// <summary>Eₙ(z) for an integer order n.</summary>
    public static NamedValue En(long n, Complex z, CutSide side = CutSide.None) => Ep(new Complex(n, 0), z, side);

    /// <summary>E_p(z) = z^(p−1) Γ(1−p, z) for a real or complex order p. A negative real z lies on the cut and needs <paramref name="side"/>, except at an integer p ≤ 0.</summary>
    public static NamedValue Ep(Complex p, Complex z, CutSide side = CutSide.None)
    {
        if (!double.IsFinite(z.Real) || !double.IsFinite(z.Imaginary)) return NamedValue.Refuse("domain:outside-supported", "The argument must be finite.");
        if (!double.IsFinite(p.Real) || !double.IsFinite(p.Imaginary)) return NamedValue.Refuse("domain:outside-supported", "The order must be finite.");
        var integer = p.Imaginary == 0 && Math.Floor(p.Real) == p.Real;
        var n = p.Real;
        var label = integer ? n.ToString("R", System.Globalization.CultureInfo.InvariantCulture) : Format(p);
        var convention = integer && n == 1
            ? E1Convention
            : integer
                ? $"Convention: E_{label}(z) = z^({label}-1) Gamma(1-{label}, z) = integral from 1 to infinity of e^(-z t)/t^{label} dt" + (n >= 1 ? ", principal branch, cut on (-infinity, 0]." : ", entire in 1/z; no branch cut.")
                : $"Convention: E_p(z) = z^(p-1) Gamma(1-p, z) with p = {label}, the principal branch of z^(p-1), cut on (-infinity, 0]; for Re z > 0 it is the integral from 1 to infinity of e^(-z t)/t^p dt.";
        if (z == Complex.Zero)
        {
            if (p.Real > 1) return NamedValue.Ok(1 / (p - 1), integer ? ApproximationStatus.Exact : ApproximationStatus.Numerical, convention, $"E_p(0) = 1/(p-1) for Re p > 1.");
            return NamedValue.Refuse("pole", integer && n == 1 ? "E1(0) diverges logarithmically." : "E_p has no finite value at 0 when Re p <= 1.");
        }
        var noCut = integer && n <= 0;
        var onCut = z.Imaginary == 0 && z.Real < 0;
        if (onCut && !noCut && side == CutSide.None)
            return NamedValue.Refuse("ambiguous:branch-cut-side", $"E_{label}({z.Real:R}) lies on the branch cut; give the side, above (+0i) or below (-0i).");
        var logModulus = ComplexLog.LogModulus(z);
        var shifted = Complex.Abs(z + p);
        var sizeLog = double.IsFinite(shifted) ? Math.Log(shifted + Math.Sqrt(Complex.Abs(p)) + 1) : ComplexLog.LogModulus(z + p);
        if (z.Real < 0 && -z.Real - sizeLog > LogMax + 6)
            return NamedValue.Refuse("resource-limited:overflow", "The value is above the double range: |E_p(z)| is about e^(-Re z)/|z + p|.");

        Scaled value;
        string method;
        var error = 0.0;
        if (logModulus > Math.Log(1e20 * (1 + Complex.Abs(p))))
        {
            // E_p(z) = e^(-z)/z (1 - p/z + p(p+1)/z^2 - ...) for |arg z| < 3 pi/2 (DLMF 8.11.2); with |z| > 1e20 (1 + |p|) the first omitted term is below
            // 1e-60, and 1/z is the same on both sides of the cut. |E_p| = e^(-Re z)/|z| to that accuracy decides the range.
            var logSize = -z.Real - logModulus;
            if (logSize > LogMax) return NamedValue.Refuse("resource-limited:overflow", "The value is above the double range.");
            if (logSize < LogMinNormal) return NamedValue.Refuse("resource-limited:underflow", "The value is below the normal double range, where it would lose its relative accuracy.");
            // Inside the range e^(-z)/z is formed as (e^(-z/2)/(z/2)) (1/2) e^(-z/2): halving is exact, so the exponential keeps its exact argument, and each
            // factor stays a normal double where |z| or e^(-Re z) alone would not.
            var half = z / 2;
            var exponential = Complex.Exp(-half);
            var inverse = 1 / half / 2;
            var series = 1 - p * inverse * (1 - (p + 1) * inverse * (1 - (p + 2) * inverse));
            value = Scaled.Of(exponential / half * 0.5 * exponential * series);
            method = "asymptotic expansion e^(-z)/z (1 - p/z + p(p+1)/z^2 - p(p+1)(p+2)/z^3) for |z| > 1e20 (1 + |p|)";
        }
        else if (integer && n <= 0 && -n <= 100_000 && -n <= Complex.Abs(z) + 1)
        {
            value = NonPositiveOrder((int)-n, z);
            method = "e^(-z) times a polynomial in 1/z from the recurrence n E(n+1) = e^(-z) - z E(n)";
        }
        else if (integer && n >= 1 && n <= 1000)
        {
            (value, method) = Core((int)n, z, side);
        }
        else if (InSeriesRegion(z))
        {
            (value, error) = GeneralSeries(p, z, side);
            method = "power series in 400-bit fixed point, with the gamma term formed through its logarithm";
        }
        else if (1 - p.Real > Complex.Abs(z) - 1 && LowerGammaComplement(p, z, side) is { } lower)
        {
            (value, error) = lower;
            method = "Gamma(1-p) z^(p-1) minus the series of the lower incomplete gamma function";
        }
        else
        {
            var fraction = ContinuedFraction(p, z);
            if (fraction is null) return NamedValue.Refuse("resource-limited", "The continued fraction did not converge within its step limit.");
            value = fraction.Value;
            method = "continued fraction by the modified Lentz method";
        }

        if (value.IsNaN) return NamedValue.Refuse("resource-limited", "The evaluation did not produce a finite value.");
        if (value.LogModulus > LogMax) return NamedValue.Refuse("resource-limited:overflow", "The value is above the double range.");
        if (value.LogModulus < LogMinNormal) return NamedValue.Refuse("resource-limited:underflow", "The value is below the normal double range, where it would lose its relative accuracy.");
        var status = error <= 1e-9 ? ApproximationStatus.Numerical : ApproximationStatus.Estimate;
        var notes = new List<string> { convention, ApproximationStatuses.StatusLine(status), "Method: " + method + "." };
        if (status == ApproximationStatus.Estimate) notes.Add($"Rounding-error estimate: about {error:0.#e+0} relative, from cancellation among the terms.");
        if (onCut && !noCut) notes.Add($"Side: limit from {(side == CutSide.Above ? "above (Im z -> 0+)" : "below (Im z -> 0-)")}.");
        return NamedValue.Ok(value.ToComplex(), status, [.. notes]);
    }

    private static string Format(Complex p) =>
        p.Imaginary == 0 ? p.Real.ToString("R", System.Globalization.CultureInfo.InvariantCulture)
            : $"{p.Real.ToString("R", System.Globalization.CultureInfo.InvariantCulture)}{(p.Imaginary < 0 ? "-" : "+")}{Math.Abs(p.Imaginary).ToString("R", System.Globalization.CultureInfo.InvariantCulture)}i";

    /// <summary>Where the fixed-point power series keeps enough of its 400 bits: small |z|, or near the negative real axis.</summary>
    private static bool InSeriesRegion(Complex z) => !((z.Real >= 0 && Complex.Abs(z) >= 2) || 1.44 * (Complex.Abs(z) + z.Real) > 330);

    /// <summary>
    /// E_{−m}(z) = m! e^(−z) Σ_{k=0}^{m} z^(k−m−1)/k!, from the recurrence n E_{n+1} = e^(−z) − z E_n starting at E_0 = e^(−z)/z, with e^(−z) kept apart.
    /// Each step multiplies the carried error by (j+1)/|z|, so it is used only when m ≤ |z| + 1.
    /// </summary>
    private static Scaled NonPositiveOrder(int m, Complex z)
    {
        var e = 1 / z;
        for (var j = 0; j < m; j++)
            e = (1 + (j + 1) * e) / z;
        return new Scaled(e, -z);
    }

    private static Complex Ln(Complex z, CutSide side) =>
        z.Imaginary == 0 && z.Real < 0 ? new Complex(Math.Log(-z.Real), side == CutSide.Below ? -Math.PI : Math.PI) : Complex.Log(z);

    private static (Scaled Value, string Method) Core(int n, Complex z, CutSide side)
    {
        if (!InSeriesRegion(z))
        {
            var value = ContinuedFraction(n, z);
            return (value ?? Scaled.NaN, "continued fraction by the modified Lentz method");
        }
        return (Scaled.Of(Series(n, z, side)), "power series in 400-bit fixed point");
    }

    /// <summary>The continued fraction for E_p(z), returned with the factor e^(−z) kept in the exponent; null when it does not settle.</summary>
    private static Scaled? ContinuedFraction(Complex p, Complex z)
    {
        var tiny = 1e-300;
        var b = z + p;
        var c = new Complex(1 / tiny, 0);
        var d = 1 / b;
        var h = d;
        for (var i = 1; i <= MaxContinuedFractionSteps; i++)
        {
            var a = -(double)i * (p - 1 + i);
            b += 2;
            d = 1 / (a * d + b);
            c = b + a / c;
            var delta = c * d;
            h *= delta;
            if (Complex.Abs(delta - 1) < 1e-16) return new Scaled(h, -z);
        }
        return null;
    }

    /// <summary>Σ over k ≥ 1 of (−1)^(k+1) z^k/(k k!), the entire part of E₁.</summary>
    internal static Complex Cin(Complex z)
    {
        var x = FixedComplex.From(z);
        var u = x;
        var sum = x;
        var tolerance = BigInteger.One << 8;
        var limit = 2 * Complex.Abs(z) + 10;
        for (var k = 2; k < 100_000; k++)
        {
            u = u * x / k;
            var term = u / k;
            sum += k % 2 == 0 ? FixedComplex.Zero - term : term;
            if (k > limit && u.Size < tolerance) break;
        }
        return sum.ToComplex();
    }

    private static Complex Series(int n, Complex z, CutSide side)
    {
        var ln = Ln(z, side);
        if (n == 1) return -EulerGamma - ln + Cin(z);
        // E_n(z) = (-z)^(n-1)/(n-1)! (-ln z + psi(n)) - sum over k != n-1 of (-z)^k / ((k - n + 1) k!)
        var y = FixedComplex.From(-z);
        var u = FixedComplex.One;
        var sum = FixedComplex.Zero;
        var head = FixedComplex.Zero;
        var tolerance = BigInteger.One << 8;
        var limit = 2 * Complex.Abs(z) + n + 10;
        for (var k = 0; k < 100_000; k++)
        {
            if (k > 0) u = u * y / k;
            if (k == n - 1) head = u;
            else
            {
                var weight = k - n + 1;
                sum += u / weight;
            }
            if (k > limit && u.Size < tolerance) break;
        }
        if (Complex.Abs(z) < 1e-6)
        {
            var psiDouble = -EulerGamma;
            for (var j = 1; j < n; j++) psiDouble += 1.0 / j;
            return head.ToComplex() * (-ln + psiDouble) - sum.ToComplex();
        }
        // head carries a large factor when |z| is big, so the logarithm and digamma are formed in fixed point too.
        var psi = -FixedMath.EulerGamma;
        for (var j = 1; j < n; j++) psi += FixedMath.One / j;
        var (lnRe, lnIm) = FixedMath.Log(z, side == CutSide.Below);
        var bracket = new FixedComplex(psi - lnRe, -lnIm);
        return (head * bracket - sum).ToComplex();
    }

    /// <summary>
    /// E_p(z) = z^(p−1) Γ(1−p) − Σ_k (−z)^k/(k! (1−p+k)) for any order, with the sum in fixed point and the gamma term through its logarithm. When p is within 1/4
    /// of a positive integer n, the gamma term and the term k = n−1 (both near a pole) are replaced by their sum, written with δ = n − p as
    /// (−1)^(n−1) z^(n−1)/(n−1)! (e^g − 1)/δ, g = δ(ψ(n) − ln z) + Σ_{k≥2} (2ζ(k)[k even] − ζ(k, n)) δ^k/k, which is finite at δ = 0 (DLMF 8.19.8).
    /// </summary>
    private static (Scaled Value, double Error) GeneralSeries(Complex p, Complex z, CutSide side)
    {
        var ln = Ln(z, side);
        var nearest = Math.Round(p.Real);
        var near = nearest >= 1 && Complex.Abs(p - nearest) < 0.25;
        var skip = near && nearest - 1 < int.MaxValue ? (long)nearest - 1 : -1;
        // The fixed-point sum: terms (−z)^k/k! divided exactly by 1 − p + k.
        var y = FixedComplex.From(-z);
        var u = FixedComplex.One;
        var sum = FixedComplex.Zero;
        var tolerance = BigInteger.One << 8;
        var limit = 2.7 * Complex.Abs(z) + 60;
        var reP = FixedMath.FromDouble(p.Real);
        var imP = FixedMath.FromDouble(p.Imaginary);
        for (var k = 0; k < 1_000_000; k++)
        {
            if (k > 0) u = u * y / k;
            if (k != skip)
            {
                var cRe = FixedMath.FromInt(1 + k) - reP;
                var cIm = -imP;
                var norm = FixedMath.Mul(cRe, cRe) + FixedMath.Mul(cIm, cIm);
                if (!norm.IsZero)
                {
                    var w = u * new FixedComplex(cRe, -cIm);
                    sum += new FixedComplex(w.Re * FixedMath.One / norm, w.Im * FixedMath.One / norm);
                }
            }
            if (k > limit && u.Size < tolerance) break;
        }
        var series = sum.ToComplex();
        Complex logGammaTerm;
        double gammaError;
        if (near)
        {
            var delta = nearest - p;
            var n = nearest;
            var q = Digamma(n) - ln;
            var power = Complex.One;
            for (var k = 2; k <= 60; k++)
            {
                var c = -Polylogarithm.HurwitzZeta(k, n) / k;
                if (k % 2 == 0) c += 2 * Polylogarithm.HurwitzZeta(k, 1) / k;
                var term = c * power * delta;
                q += term;
                power *= delta;
                if (Complex.Abs(term) < 1e-18 * Complex.Abs(q)) break;
            }
            var g = delta * q;
            var sign = n % 2 == 1 ? 1.0 : -1.0; // (−1)^(n−1)
            var logPrefactor = (n - 1) * ln - HypergeometricGamma.LogGamma(n);
            // (e^g − 1)/δ = q (e^g − 1)/g, kept in logarithms when e^g is large.
            Complex logFactor = g.Real > 30 ? g - Complex.Log(delta) + Complex.Log(1 - Complex.Exp(-g)) : Complex.Log(q * Expm1OverX(g));
            logGammaTerm = logPrefactor + logFactor + (sign < 0 ? new Complex(0, Math.PI) : Complex.Zero);
            gammaError = Epsilon * (Complex.Abs(logPrefactor) + Complex.Abs(g) + 20);
        }
        else
        {
            var logGamma = LogGammaOneMinus(p);
            logGammaTerm = (p - 1) * ln + logGamma;
            gammaError = Epsilon * (Complex.Abs((p - 1) * ln) + Complex.Abs(logGamma) + 20);
        }
        var head = new Scaled(Complex.One, logGammaTerm);
        var value = head - Scaled.Of(series);
        var error = ErrorOf(value, head.LogModulus, gammaError, Math.Log(Math.Max(Complex.Abs(series), double.Epsilon)), 1e-30);
        return (value, error);
    }

    /// <summary>
    /// E_p(z) = z^(p−1) Γ(1−p) − e^(−z) Σ_{k≥0} z^k/((1−p)(2−p)…(k+1−p)), used when Re(1−p) exceeds |z| − 1 so that the terms soon decrease; null when the
    /// series has not settled within its step limit, which happens only when |z| is within a few √|p| of |1 − p| for a very large |p|.
    /// </summary>
    private static (Scaled Value, double Error)? LowerGammaComplement(Complex p, Complex z, CutSide side)
    {
        const int maxTerms = 50_000_000;
        var ln = Ln(z, side);
        var logGammaTerm = (p - 1) * ln + LogGammaOneMinus(p);
        var term = 1 / (1 - p);
        var sum = term;
        var absolute = Complex.Abs(term);
        var converged = false;
        var k = 1;
        for (; k < maxTerms; k++)
        {
            term *= z / (k + 1 - p);
            sum += term;
            absolute += Complex.Abs(term);
            if (Complex.Abs(term) < 1e-18 * Complex.Abs(sum) && Complex.Abs(z) < Complex.Abs(k + 2 - p))
            {
                converged = true;
                break;
            }
        }
        if (!converged) return null;
        var head = new Scaled(Complex.One, logGammaTerm);
        var lower = new Scaled(sum, -z);
        var value = head - lower;
        var lowerLog = Math.Log(absolute) - z.Real;
        // Each term carries the rounding of the k products that formed it.
        var error = ErrorOf(value, head.LogModulus, Epsilon * (Complex.Abs(logGammaTerm) + 20), lowerLog, Epsilon * (Complex.Abs(z) + 40 + k));
        return (value, error);
    }

    /// <summary>ln Γ(1 − p), with the reflection formula's sine taken after removing the integer part of 1 − p exactly, so a large |p| keeps its accuracy.</summary>
    private static Complex LogGammaOneMinus(Complex p)
    {
        var w = 1 - p;
        if (w.Real >= 0.5) return HypergeometricGamma.LogGamma(w);
        var m = Math.Round(w.Real);
        var f = w - m;
        // ln Γ(w) = ln π − ln sin(πw) − ln Γ(1 − w), and sin(πw) = (−1)^m sin(πf).
        var logSine = LogSinPi(f) + (Math.IEEERemainder(m, 2) != 0 ? new Complex(0, Math.PI) : Complex.Zero);
        return Math.Log(Math.PI) - logSine - HypergeometricGamma.LogGamma(p);
    }

    /// <summary>ln sin(πf) for |Re f| ≤ 1/2, without overflow far from the real axis.</summary>
    private static Complex LogSinPi(Complex f)
    {
        var w = Math.PI * f;
        if (Math.Abs(w.Imaginary) < 30) return Complex.Log(Complex.Sin(w));
        var i = Complex.ImaginaryOne;
        if (w.Imaginary >= 0) return Complex.Log(i / 2) - i * w + Complex.Log(1 - Complex.Exp(2 * i * w));
        return -Complex.Log(2 * i) + i * w + Complex.Log(1 - Complex.Exp(-2 * i * w));
    }

    /// <summary>The relative error of a difference of two parts, from each part's size (as a logarithm) and its own relative error.</summary>
    private static double ErrorOf(Scaled value, double logFirst, double firstError, double logSecond, double secondError)
    {
        var v = value.LogModulus;
        if (double.IsNegativeInfinity(v)) return double.PositiveInfinity;
        return firstError * Math.Exp(Math.Min(logFirst - v, 700)) + secondError * Math.Exp(Math.Min(logSecond - v, 700));
    }

    /// <summary>(e^g − 1)/g, with the series for small g.</summary>
    private static Complex Expm1OverX(Complex g)
    {
        if (Complex.Abs(g) > 0.5) return (Complex.Exp(g) - 1) / g;
        var sum = Complex.One;
        var term = Complex.One;
        for (var j = 2; j < 40; j++)
        {
            term *= g / j;
            sum += term;
            if (Complex.Abs(term) < 1e-18) break;
        }
        return sum;
    }

    /// <summary>ψ(n) for a positive integer n: the harmonic sum for small n, the asymptotic series otherwise.</summary>
    private static double Digamma(double n)
    {
        if (n < 20)
        {
            var sum = -EulerGamma;
            for (var j = 1; j < n; j++) sum += 1.0 / j;
            return sum;
        }
        var inverse = 1 / n;
        var square = inverse * inverse;
        // ψ(n) = ln n − 1/(2n) − Σ B_2k/(2k n^2k)
        return Math.Log(n) - 0.5 * inverse - square * (1.0 / 12 - square * (1.0 / 120 - square * (1.0 / 252 - square * (1.0 / 240 - square * (1.0 / 132)))));
    }

    /// <summary>A complex number m·e^L, which carries values far outside the double range until the end.</summary>
    private readonly record struct Scaled(Complex Mantissa, Complex Log)
    {
        internal static readonly Scaled NaN = new(new Complex(double.NaN, double.NaN), Complex.Zero);

        internal static Scaled Of(Complex value) => new(value, Complex.Zero);

        internal bool IsNaN => double.IsNaN(Mantissa.Real) || double.IsNaN(Mantissa.Imaginary) || double.IsNaN(Log.Real) || double.IsNaN(Log.Imaginary);

        internal double LogModulus => Mantissa == Complex.Zero ? double.NegativeInfinity : Math.Log(Complex.Abs(Mantissa)) + Log.Real;

        internal Complex ToComplex() => Mantissa * Complex.Exp(Log);

        public static Scaled operator -(Scaled a, Scaled b)
        {
            if (b.Mantissa == Complex.Zero) return a;
            if (a.Mantissa == Complex.Zero) return new Scaled(-b.Mantissa, b.Log);
            var scale = Math.Max(a.LogModulus, b.LogModulus);
            var difference = a.Mantissa * Complex.Exp(a.Log - scale) - b.Mantissa * Complex.Exp(b.Log - scale);
            return new Scaled(difference, scale);
        }
    }

    // ---- Ei and li ----------------------------------------------------------------------------------------------------------------------

    /// <summary>Ei(z). A real argument gives the real principal value (Ei(−x) = −E₁(x)); a non-real z uses Ei(z) = −E₁(−z) + iπ sgn(Im z), so the cut of the continuation lies on (−∞, 0).</summary>
    public static NamedValue Ei(Complex z)
    {
        const string convention = "Convention: Ei(x) for x > 0 is the Cauchy principal value of the integral from -infinity to x of e^t/t dt; Ei(-x) = -E1(x); for non-real z, Ei(z) = -E1(-z) + i pi sgn(Im z).";
        if (!double.IsFinite(z.Real) || !double.IsFinite(z.Imaginary)) return NamedValue.Refuse("domain:outside-supported", "The argument must be finite.");
        if (z == Complex.Zero) return NamedValue.Refuse("pole", "Ei(0) is -infinity; Ei(x) - ln|x| tends to Euler's constant as x -> 0.");
        if (z.Imaginary == 0 && z.Real < 0)
        {
            var e1 = E1(-z.Real);
            return e1.IsRefusal ? e1 : NamedValue.Ok(-e1.Value.Real, e1.Status, convention, ApproximationStatuses.StatusLine(e1.Status), "Method: Ei(-x) = -E1(x).");
        }
        if (z.Imaginary == 0)
        {
            if (z.Real > 700)
            {
                // Ei(x) = -Re E1(-x + i0); it stays below the largest double up to x of about 716.2, where e^x/x reaches it.
                var above = E1(new Complex(-z.Real, 0), CutSide.Above);
                return above.IsRefusal
                    ? above
                    : NamedValue.Ok(-above.Value.Real, above.Status, convention, ApproximationStatuses.StatusLine(above.Status), "Method: Ei(x) = -Re E1(-x + i0).");
            }
            var value = EulerGamma + Math.Log(z.Real) - Cin(-z.Real).Real;
            return NamedValue.Ok(value, ApproximationStatus.Numerical, convention, ApproximationStatuses.StatusLine(ApproximationStatus.Numerical), "Method: Ei(x) = gamma + ln x + sum x^k/(k k!) in 400-bit fixed point.");
        }
        var minus = E1(-z);
        if (minus.IsRefusal && minus.Refusal!.StartsWith("resource-limited:underflow", StringComparison.Ordinal))
            return NamedValue.Ok(new Complex(0, Math.PI * Math.Sign(z.Imaginary)), ApproximationStatus.Numerical, convention, ApproximationStatuses.StatusLine(ApproximationStatus.Numerical),
                "Method: Ei(z) = -E1(-z) + i pi sgn(Im z), where E1(-z) is below the double range; the real part is that tiny value and shows as 0.");
        if (minus.IsRefusal) return minus;
        var result = -minus.Value + new Complex(0, Math.PI * Math.Sign(z.Imaginary));
        return NamedValue.Ok(result, minus.Status, convention, ApproximationStatuses.StatusLine(minus.Status), "Method: Ei(z) = -E1(-z) + i pi sgn(Im z).");
    }

    /// <summary>The logarithmic integral li(x) = Ei(ln x) for x &gt; 0, x ≠ 1.</summary>
    public static NamedValue Li(double x)
    {
        const string convention = "Convention: li(x) = Ei(ln x) for x > 0, the principal value of the integral from 0 to x of dt/ln t for x > 1; li(0) = 0.";
        if (!double.IsFinite(x) || x < 0) return NamedValue.Refuse("domain:outside-supported", "li is defined here for x >= 0.");
        if (x == 0) return NamedValue.Ok(0, ApproximationStatus.Exact, convention);
        if (x == 1) return NamedValue.Refuse("pole", "li(1) is -infinity.");
        var ei = Ei(Math.Log(x));
        return ei.IsRefusal ? ei : ei with { Notes = [convention, .. ei.Notes.Skip(1)] };
    }
}
