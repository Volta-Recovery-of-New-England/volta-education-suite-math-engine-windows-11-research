using VoltaMathEngine.FunctionSpaces;
using VoltaMathEngine.SpecialFunctions;

namespace VoltaMathEngine.RandomMatrices;

/// <summary>
/// The Hastings–McLeod solution of Painlevé II, q″ = xq + 2q³ with q(x) ~ Ai(x) as x → +∞, and the Tracy–Widom distributions built from it:
/// F₂(s) = exp(−∫_s^∞ (x − s) q(x)² dx), F₁(s) = √F₂(s) exp(−½∫_s^∞ q(x) dx), with densities f₂ = F₂ R and f₁ = F₁ (q + R)/2 where R(s) = ∫_s^∞ q².
/// <para>
/// The equation is integrated backward from x₀ = 12, where q = Ai to within Ai³ ≈ 10⁻³⁶, by a Taylor series method of order 30. The right-hand side is a
/// polynomial, so the Taylor coefficients follow from a recurrence with no derivative estimates, and each step's polynomial doubles as dense output with the
/// full accuracy of the step. R, B = ∫x q² and C = ∫q are carried as extra components, started from their tails beyond x₀:
/// ∫_{x₀}^∞ Ai² = Ai′² − x₀Ai², ∫_{x₀}^∞ x Ai² = −(x₀²Ai² − x₀Ai′² + Ai Ai′)/3, and ∫_{x₀}^∞ Ai by Gauss–Legendre quadrature. F₂(s) = exp(−(B(s) − sR(s))).
/// </para>
/// <para>
/// The backward integration is unstable along the one-parameter family q ~ k Ai: a relative change ε in the starting data grows like
/// exp((2√2/3)|s|^{3/2}). The linearized equation v″ = (x + 6q²)v with v = q at x₀ is integrated alongside, together with the matching changes of R, B and C,
/// so the relative error that a starting error ε causes in F₁ and F₂ is known at every s.
/// </para>
/// </summary>
internal sealed class HastingsMcLeod
{
    internal const double Start = 12;
    internal const double End = -8.5;

    /// <summary>The lowest argument the Painlevé route is used at.</summary>
    internal const double Floor = -8;

    /// <summary>
    /// The relative error assumed in the starting data: the rounding of the constants below plus the rounding of the first steps. The backward
    /// integration amplifies it along the solution k·Ai, and comparison with a 50-digit integration shows the error has exactly that shape.
    /// </summary>
    internal const double DataError = 1e-15;

    // Ai(12), Ai′(12) and ∫₁₂^∞ Ai to 25 digits (mpmath), so that the starting data is exact to rounding and the amplified error comes from the
    // integration alone.
    private const double AiStart = 1.393184688875360839049035e-13;
    private const double AiPrimeStart = -4.854736554985308462993654e-13;
    private const double AiTailStart = 3.953145915043153262957707e-14;

    private const int Order = 30;

    // Component layout of a step's Taylor coefficients.
    private const int Q = 0, R = 1, B = 2, C = 3, V = 4, VR = 5, VB = 6, VC = 7, Components = 8;

    private sealed record Step(double X0, double H, double[][] Coefficients);

    private readonly List<Step> steps = [];

    internal bool BlewUp { get; private set; }

    internal double BlowUpAt { get; private set; } = double.NaN;

    private static readonly Lazy<HastingsMcLeod> Shared = new(() => new HastingsMcLeod());

    internal static HastingsMcLeod Instance => Shared.Value;

    internal sealed record Values(double Q, double DQ, double R, double F2, double F1, double F2Error, double F1Error, double Amplification)
    {
        internal double Density2 => F2 * R;
        internal double Density1 => F1 * (Q + R) / 2;
    }

    private HastingsMcLeod()
    {
        const double ai = AiStart, aip = AiPrimeStart, tailC = AiTailStart;
        var state = new double[Components + 2];
        // q, R, B, C, v, VR, VB, VC, then q′ and v′.
        state[Q] = ai;
        state[R] = aip * aip - Start * ai * ai;
        state[B] = -(Start * Start * ai * ai - Start * aip * aip + ai * aip) / 3;
        state[C] = tailC;
        // v = q at the start (a relative change of the data); its tails are the first-order changes of R, B and C, i.e. 2× their values for R and B, 1× for C.
        state[V] = ai;
        state[VR] = 2 * state[R];
        state[VB] = 2 * state[B];
        state[VC] = tailC;
        state[Components] = aip;
        state[Components + 1] = aip;
        var x = Start;
        while (x > End)
        {
            var c = Coefficients(x, state);
            var h = -StepSize(c);
            if (x + h < End) h = End - x;
            // Step by exactly the distance between the two grid points. Advancing by h while recording fl(x + h) puts the state up to 10⁻¹⁵ off
            // its abscissa at every step, a bias that accumulates to a relative error of 10⁻¹⁴ in q by x = 8 and is then amplified backward.
            var next = x + h;
            h = next - x;
            steps.Add(new Step(x, h, c));
            for (var k = 0; k < Components; k++) state[k] = Horner(c[k], h);
            state[Components] = HornerDerivative(c[Q], h);
            state[Components + 1] = HornerDerivative(c[V], h);
            x = next;
            if (!double.IsFinite(state[Q]) || Math.Abs(state[Q]) > 1e8) { BlewUp = true; BlowUpAt = x; break; }
        }
    }

    /// <summary>The Taylor coefficients of every component about x₀ from the state there.</summary>
    private static double[][] Coefficients(double x0, double[] state)
    {
        var a = new double[Order + 1];
        var v = new double[Order + 1];
        a[0] = state[Q]; a[1] = state[Components];
        v[0] = state[V]; v[1] = state[Components + 1];
        var sq = new double[Order + 1];
        var cube = new double[Order + 1];
        var sqv = new double[Order + 1];
        var qv = new double[Order + 1];
        for (var k = 0; k <= Order - 2; k++)
        {
            double s = 0, cu = 0, s2v = 0;
            for (var i = 0; i <= k; i++) s += a[i] * a[k - i];
            sq[k] = s;
            for (var i = 0; i <= k; i++) { cu += sq[i] * a[k - i]; s2v += sq[i] * v[k - i]; }
            cube[k] = cu;
            sqv[k] = s2v;
            var previousA = k >= 1 ? a[k - 1] : 0;
            var previousV = k >= 1 ? v[k - 1] : 0;
            a[k + 2] = (x0 * a[k] + previousA + 2 * cube[k]) / ((k + 2.0) * (k + 1.0));
            v[k + 2] = (x0 * v[k] + previousV + 6 * sqv[k]) / ((k + 2.0) * (k + 1.0));
        }
        for (var k = Order - 1; k <= Order; k++)
        {
            double s = 0;
            for (var i = 0; i <= k; i++) s += a[i] * a[k - i];
            sq[k] = s;
        }
        for (var k = 0; k <= Order; k++)
        {
            double s = 0;
            for (var i = 0; i <= k; i++) s += a[i] * v[k - i];
            qv[k] = s;
        }
        var r = new double[Order + 1];
        var b = new double[Order + 1];
        var c = new double[Order + 1];
        var vr = new double[Order + 1];
        var vb = new double[Order + 1];
        var vc = new double[Order + 1];
        r[0] = state[R]; b[0] = state[B]; c[0] = state[C];
        vr[0] = state[VR]; vb[0] = state[VB]; vc[0] = state[VC];
        for (var k = 0; k < Order; k++)
        {
            r[k + 1] = -sq[k] / (k + 1);
            b[k + 1] = -(x0 * sq[k] + (k >= 1 ? sq[k - 1] : 0)) / (k + 1);
            c[k + 1] = -a[k] / (k + 1);
            vr[k + 1] = -2 * qv[k] / (k + 1);
            vb[k + 1] = -2 * (x0 * qv[k] + (k >= 1 ? qv[k - 1] : 0)) / (k + 1);
            vc[k + 1] = -v[k] / (k + 1);
        }
        return [a, r, b, c, v, vr, vb, vc];
    }

    /// <summary>The step at which the last two terms of the q and v series fall below 10⁻¹⁷ of the leading terms, capped at ½.</summary>
    private static double StepSize(double[][] c)
    {
        var h = 0.5;
        foreach (var series in new[] { c[Q], c[V] })
        {
            var scale = Math.Max(Math.Abs(series[0]), Math.Abs(series[1]));
            if (scale == 0) continue;
            for (var k = Order - 1; k <= Order; k++)
            {
                var t = Math.Abs(series[k]) / scale;
                if (t > 0) h = Math.Min(h, Math.Pow(1e-17 / t, 1.0 / k));
            }
        }
        return 0.9 * h;
    }

    private static double Horner(double[] c, double t)
    {
        var s = 0.0;
        for (var k = c.Length - 1; k >= 0; k--) s = s * t + c[k];
        return s;
    }

    private static double HornerDerivative(double[] c, double t)
    {
        var s = 0.0;
        for (var k = c.Length - 1; k >= 1; k--) s = s * t + k * c[k];
        return s;
    }

    /// <summary>Whether s lies in the range the integration covers.</summary>
    internal bool Covers(double s) => s <= Start && s >= (BlewUp ? BlowUpAt : End);

    /// <summary>q, q′, R, F₂ and F₁ at s, with the relative errors in F₂ and F₁ that the starting data error causes, and the amplification |v/q|.</summary>
    internal Values At(double s)
    {
        if (s > Start)
        {
            // Beyond x₀, q = Ai to double precision, and the tails are used directly.
            var (ai, aip, _, _) = RealSpecialFunctions.Airy(s);
            var r = aip * aip - s * ai * ai;
            var b = -(s * s * ai * ai - s * aip * aip + ai * aip) / 3;
            var f2 = Math.Exp(-(b - s * r));
            var (nodes, weights) = IntegralSupport.GaussLegendre(60, s, s + 28);
            var tail = 0.0;
            for (var i = 0; i < nodes.Length; i++) tail += weights[i] * RealSpecialFunctions.AiryAi(nodes[i]);
            return new Values(ai, aip, r, f2, Math.Sqrt(f2) * Math.Exp(-tail / 2), 0, 0, 1);
        }
        if (!Covers(s)) throw new RandomMatrixRefusal(RandomMatrixCodes.LeftFloor, $"s = {s:G6} is below {End}, where the backward integration of Painlevé II stops.");
        var step = steps.First(st => s <= st.X0 && s >= st.X0 + st.H);
        var t = s - step.X0;
        var c = step.Coefficients;
        var q = Horner(c[Q], t);
        var dq = HornerDerivative(c[Q], t);
        var rr = Horner(c[R], t);
        var bb = Horner(c[B], t);
        var cc = Horner(c[C], t);
        var v = Horner(c[V], t);
        var vr = Horner(c[VR], t);
        var vb = Horner(c[VB], t);
        var vc = Horner(c[VC], t);
        var logF2 = -(bb - s * rr);
        var logF1 = logF2 / 2 - cc / 2;
        var dLogF2 = -(vb - s * vr);
        var dLogF1 = dLogF2 / 2 - vc / 2;
        return new Values(q, dq, rr, Math.Exp(logF2), Math.Exp(logF1), Math.Abs(dLogF2) * DataError, Math.Abs(dLogF1) * DataError, Math.Abs(v / q));
    }

    /// <summary>The number of Taylor steps taken, for the notes.</summary>
    internal int StepCount => steps.Count;
}
