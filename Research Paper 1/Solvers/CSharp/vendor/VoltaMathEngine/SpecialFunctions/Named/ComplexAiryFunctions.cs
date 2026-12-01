using System.Numerics;
using VoltaMathEngine.NumericalMethods.Approximation;

namespace VoltaMathEngine.SpecialFunctions.Named;

/// <summary>Ai, Ai′, Bi and Bi′ at one complex argument, with the method that produced them and its status.</summary>
public readonly record struct AiryValues(Complex Ai, Complex AiPrime, Complex Bi, Complex BiPrime, ApproximationStatus Status, string Method);

/// <summary>
/// The Airy functions Ai and Bi, the solutions of w″ = z w with Ai(0) = 1/(3^(2/3) Γ(2/3)) and Ai decaying as z → +∞ (DLMF 9.2), for a complex argument.
/// Both are entire, so there is no branch cut. For |z| ≤ <see cref="SeriesRadius"/> the Maclaurin series Ai = c₁f − c₂g, Bi = √3 (c₁f + c₂g) is summed in 400-bit
/// fixed-point arithmetic, which absorbs the cancellation of at most about e^((2/3)|z|^(3/2)) and is rounded once at the end. Beyond that radius the expansions of
/// DLMF 9.7.5 and 9.7.9 are used for Ai and Ai′ (the first for |ph z| ≤ 2π/3, the second for the sector around the negative axis), and Bi comes from the
/// connection formula Bi(z) = e^(iπ/6) Ai(z e^(2πi/3)) + e^(−iπ/6) Ai(z e^(−2πi/3)) (DLMF 9.2.10). The asymptotic expansions are summed to their smallest term
/// without a rigorous remainder bound, so that route is labelled estimate; the series route is numerical.
/// </summary>
public static class ComplexAiryFunctions
{
    /// <summary>Largest |z| summed by the power series.</summary>
    public const double SeriesRadius = 15;

    /// <summary>The convention line every Airy result carries.</summary>
    public const string Convention = "Convention: Ai and Bi as in DLMF 9.2, w'' = z w, Ai(0) = 1/(3^(2/3) Gamma(2/3)); entire functions, no branch cut.";

    private static readonly Lazy<(BigInteger C1, BigInteger C2, BigInteger Root3)> Constants = new(() => (FixedMath.AiryC1, FixedMath.AiryC2, FixedMath.Sqrt(FixedMath.FromInt(3))));

    public static NamedValue Ai(Complex z) => Pick(z, v => v.Ai, "Ai");

    public static NamedValue AiPrime(Complex z) => Pick(z, v => v.AiPrime, "Ai'");

    public static NamedValue Bi(Complex z) => Pick(z, v => v.Bi, "Bi");

    public static NamedValue BiPrime(Complex z) => Pick(z, v => v.BiPrime, "Bi'");

    private static NamedValue Pick(Complex z, Func<AiryValues, Complex> select, string name)
    {
        if (!IsFinite(z)) return NamedValue.Refuse("domain:outside-supported", "The argument must be finite.");
        var values = Evaluate(z);
        var value = select(values);
        if (!IsFinite(value)) return NamedValue.Refuse("resource-limited", $"{name}({z}) is outside the range of a double.");
        return NamedValue.Ok(value, values.Status, Convention, ApproximationStatuses.StatusLine(values.Status), "Method: " + values.Method + ".");
    }

    private static bool IsFinite(Complex z) => double.IsFinite(z.Real) && double.IsFinite(z.Imaginary);

    /// <summary>All four values at z. Components that overflow a double come back infinite.</summary>
    public static AiryValues Evaluate(Complex z)
    {
        if (Complex.Abs(z) <= SeriesRadius) return Series(z);
        var (ai, aip) = AiAsymptotic(z);
        var rotated = Complex.FromPolarCoordinates(1, 2 * Math.PI / 3);
        var (a1, a1p) = AiAsymptotic(z * rotated);
        var (a2, a2p) = AiAsymptotic(z * Complex.Conjugate(rotated));
        var p6 = Complex.FromPolarCoordinates(1, Math.PI / 6);
        var bi = p6 * a1 + Complex.Conjugate(p6) * a2;
        var bip = p6 * rotated * a1p + Complex.Conjugate(p6 * rotated) * a2p;
        return new AiryValues(ai, aip, bi, bip, ApproximationStatus.Estimate, "asymptotic expansion (DLMF 9.7) with the connection formula for Bi");
    }

    private static AiryValues Series(Complex z)
    {
        var (c1, c2, root3) = Constants.Value;
        var x = FixedComplex.From(z);
        var cube = x * x * x;
        var t = FixedComplex.One;
        var f = FixedComplex.One;
        var fpSum = FixedComplex.Zero;
        var w = FixedComplex.One;
        var gSum = FixedComplex.One;
        var gp = FixedComplex.One;
        var tolerance = BigInteger.One << 12;
        for (var k = 1; k < 4000; k++)
        {
            fpSum += t / (3 * k - 1);
            t = t * cube / ((BigInteger)(3 * k - 1) * (3 * k));
            f += t;
            w = w * cube / ((BigInteger)(3 * k) * (3 * k + 1));
            gSum += w;
            gp += w * (3 * k + 1);
            if (t.Size < tolerance && w.Size * (3 * k + 1) < tolerance && k > 3) break;
        }
        var fp = x * x * fpSum;
        var g = x * gSum;
        var c1f = Scale(f, c1);
        var c2g = Scale(g, c2);
        var c1fp = Scale(fp, c1);
        var c2gp = Scale(gp, c2);
        var ai = (c1f - c2g).ToComplex();
        var aip = (c1fp - c2gp).ToComplex();
        var bi = Scale(c1f + c2g, root3).ToComplex();
        var bip = Scale(c1fp + c2gp, root3).ToComplex();
        return new AiryValues(ai, aip, bi, bip, ApproximationStatus.Numerical, "Maclaurin series in 400-bit fixed point");
    }

    private static FixedComplex Scale(FixedComplex a, BigInteger scalar) => new(FixedMath.Mul(a.Re, scalar), FixedMath.Mul(a.Im, scalar));

    // ---- asymptotic expansions ---------------------------------------------------------------------------------------------------------

    private static double[] CoefficientsU(int count)
    {
        var u = new double[count];
        u[0] = 1;
        for (var k = 1; k < count; k++)
            u[k] = u[k - 1] * (6.0 * k - 5) * (6.0 * k - 3) * (6.0 * k - 1) / ((2.0 * k - 1) * 216.0 * k);
        return u;
    }

    private const int MaxTerms = 400;

    private static readonly double[] U = CoefficientsU(MaxTerms);

    private static double V(int k) => -(6.0 * k + 1) / (6.0 * k - 1) * U[k];

    /// <summary>The alternating sum of c_k s^k over k = first, first + step, ..., stopped at the smallest term.</summary>
    private static Complex Sum(Func<int, double> coefficient, Complex inverse, int first, int step)
    {
        var sum = Complex.Zero;
        var previous = double.PositiveInfinity;
        var power = Complex.Pow(inverse, first);
        var stepPower = Complex.Pow(inverse, step);
        for (var i = 0; first + step * i < MaxTerms; i++)
        {
            var term = coefficient(first + step * i) * power * (i % 2 == 1 ? -1 : 1);
            var magnitude = Complex.Abs(term);
            if (magnitude > previous) break;
            sum += term;
            previous = magnitude;
            if (magnitude < 1e-18 * Complex.Abs(sum)) break;
            power *= stepPower;
        }
        return sum;
    }

    private static (Complex Ai, Complex AiPrime) AiAsymptotic(Complex z)
    {
        var sqrtPi = Math.Sqrt(Math.PI);
        if (Math.Abs(z.Phase) <= 2 * Math.PI / 3)
        {
            var log = Complex.Log(z);
            var zeta = 2.0 / 3.0 * z * Complex.Sqrt(z);
            var quarter = Complex.Exp(0.25 * log);
            var inverse = 1 / zeta;
            var a = Sum(i => U[i], inverse, 0, 1);
            var b = Sum(V, inverse, 0, 1);
            var envelope = Complex.Exp(-zeta);
            return (envelope / (2 * sqrtPi * quarter) * a, -quarter * envelope / (2 * sqrtPi) * b);
        }
        else
        {
            var w = -z;
            var log = Complex.Log(w);
            var zeta = 2.0 / 3.0 * w * Complex.Sqrt(w);
            var quarter = Complex.Exp(0.25 * log);
            var inverse = 1 / zeta;
            var phase = zeta - Math.PI / 4;
            var (sin, cos) = (Complex.Sin(phase), Complex.Cos(phase));
            var p = Sum(i => U[i], inverse, 0, 2);
            var q = Sum(i => U[i], inverse, 1, 2);
            var pv = Sum(V, inverse, 0, 2);
            var qv = Sum(V, inverse, 1, 2);
            return ((cos * p + sin * q) / (sqrtPi * quarter), quarter / sqrtPi * (sin * pv - cos * qv));
        }
    }

    // ---- zeros -------------------------------------------------------------------------------------------------------------------------

    /// <summary>The k-th zero of Ai on the negative axis, a_k, k ≥ 1, counted from the origin (DLMF 9.9.6 for the start, then Newton on Ai/Ai′).</summary>
    public static NamedValue AiZero(int k) => Zero(k, 4 * k - 1, static v => v.Ai, static v => v.AiPrime, "Ai");

    /// <summary>The k-th zero of Bi on the negative axis, b_k, k ≥ 1, counted from the origin.</summary>
    public static NamedValue BiZero(int k) => Zero(k, 4 * k - 3, static v => v.Bi, static v => v.BiPrime, "Bi");

    private static NamedValue Zero(int k, int numerator, Func<AiryValues, Complex> value, Func<AiryValues, Complex> derivative, string name)
    {
        if (k < 1 || k > 1_000_000) return NamedValue.Refuse("domain:outside-supported", $"The zero index must be from 1 to 1000000, got {k}.");
        var t = 3 * Math.PI * numerator / 8;
        var x = -Math.Pow(t, 2.0 / 3) * (1 + 5.0 / 48 / (t * t) - 5.0 / 36 / Math.Pow(t, 4) + 77125.0 / 82944 / Math.Pow(t, 6));
        for (var i = 0; i < 60; i++)
        {
            var v = Evaluate(new Complex(x, 0));
            var step = value(v).Real / derivative(v).Real;
            x -= step;
            if (Math.Abs(step) <= 4e-16 * Math.Abs(x)) break;
        }
        var final = Evaluate(new Complex(x, 0));
        var residual = Math.Abs(value(final).Real) / Math.Abs(derivative(final).Real);
        var status = residual <= 1e-12 * Math.Abs(x) ? final.Status : ApproximationStatus.Unverified;
        return NamedValue.Ok(x, status, Convention, $"Zero: the {k}-th zero of {name} on the negative real axis, counted from the origin.", ApproximationStatuses.StatusLine(status));
    }
}
