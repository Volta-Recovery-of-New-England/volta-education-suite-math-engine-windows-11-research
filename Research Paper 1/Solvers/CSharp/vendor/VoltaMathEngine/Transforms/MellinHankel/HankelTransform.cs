using System.Globalization;
using System.Numerics;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.SpecialFunctions;

namespace VoltaMathEngine.Transforms.MellinHankel;

/// <summary>
/// The Hankel transform H_nu[f](k) = integral of f(r) J_nu(k r) r dr over (0, infinity), evaluated by the double-exponential rule of Ogata (2005) for
/// integrals of a smooth function times J_nu: the nodes pi psi(h xi_j) / h with psi(t) = t tanh((pi/2) sinh t) cluster at the zeros j_(nu,j) = pi xi_j of J_nu, which is
/// what makes the oscillatory tail converge. The step h is halved until two sums agree, and the difference is the error estimate. The self-inverse property and
/// its hypotheses are those of DLMF 10.22.77 after the map f(r) -> sqrt(r) f(r).
/// </summary>
internal static class HankelTransform
{
    /// <summary>Orders handled: -1 &lt; nu &lt;= 50.</summary>
    internal const double MaximumOrder = 50;

    private const double MaximumNode = 4800;

    internal static MhResult Forward(Func<double, double> f, double k, double nu, bool inverse)
    {
        var notes = new List<string> { MellinHankelCodes.HankelText };
        if (!(k > 0) || !double.IsFinite(k)) return MhResult.Refuse(MellinHankelCodes.Invalid, "k must be a positive number.", notes);
        if (!double.IsFinite(nu) || nu <= -1)
            return MhResult.Refuse(MellinHankelCodes.HankelHypothesis, "The order must satisfy nu > -1; Hankel's inversion theorem is not stated for nu <= -1.", notes);
        if (nu > MaximumOrder) return MhResult.Refuse(MellinHankelCodes.Invalid, $"Orders above {MaximumOrder:G3} are not supported.", notes);

        var hypothesis = CheckInversionHypotheses(f, nu);
        if (inverse && hypothesis.Refusal is { } refusal)
        {
            notes.AddRange(hypothesis.Notes);
            return MhResult.Refuse(refusal, hypothesis.Detail!, notes);
        }
        notes.AddRange(hypothesis.Notes);

        // The integrand in x = k r: integral of g(x) J_nu(x) dx with g(x) = f(x/k) (x/k) / k.
        double G(double x)
        {
            var v = f(x / k);
            return double.IsFinite(v) ? v * (x / k) / k : double.NaN;
        }
        var zeros = new BesselZeros(nu);
        var previous = double.NaN;
        var value = 0.0;
        double h = 0.1;
        var error = double.PositiveInfinity;
        var converged = false;
        var terms = 0;
        for (var round = 0; round < 7; round++, h /= 2)
        {
            var sum = Sum(G, nu, h, zeros, out terms, out var bad);
            if (bad) return MhResult.Refuse(MellinHankelCodes.NonFinite, "f was not finite at a node of the rule.", notes);
            value = sum;
            if (!double.IsNaN(previous))
            {
                error = Math.Abs(sum - previous);
                if (error <= 1e-12 * Math.Max(Math.Abs(sum), 1e-300) || error <= 1e-300) { converged = true; break; }
            }
            previous = sum;
        }
        var status = converged ? ApproximationStatus.Estimate : ApproximationStatus.ResourceLimited;
        notes.Add(string.Create(CultureInfo.InvariantCulture, $"Route: Ogata double-exponential rule with the zeros of J_{nu:G4}; last step h = {(converged ? h : h * 2):G3}, {terms} nodes."));
        notes.Add(string.Create(CultureInfo.InvariantCulture, $"Error estimate {error:G3}, the change between the last two step sizes; an estimate, not a bound."));
        if (!converged) notes.Add("The sums did not agree to 1e-12 at the smallest step, so the value is incomplete.");
        notes.Add($"Not certified: {MellinHankelCodes.ProviderMissingIntervals}.");
        return new(value, status, notes, null, null);
    }

    private static double Psi(double t) => t * Math.Tanh(Math.PI / 2 * Math.Sinh(t));

    private static double PsiDerivative(double t)
    {
        var s = Math.PI * Math.Sinh(t);
        var half = s / 2;
        // psi'(t) = (pi t cosh t + sinh(pi sinh t)) / (1 + cosh(pi sinh t)); for large t this is 1.
        if (half > 300) return 1;
        return (Math.PI * t * Math.Cosh(t) + Math.Sinh(s)) / (1 + Math.Cosh(s));
    }

    private static double Sum(Func<double, double> g, double nu, double h, BesselZeros zeros, out int terms, out bool bad)
    {
        bad = false;
        terms = 0;
        var sum = 0.0;
        var absolute = 0.0;
        var quiet = 0;
        for (var j = 1; ; j++)
        {
            var zero = zeros.Get(j);
            if (double.IsNaN(zero) || zero > MaximumNode) break;
            var t = h * zero / Math.PI;
            var x = Math.PI * Psi(t) / h;
            if (x > MaximumNode || t > 3.7) break;
            if (!(x > 0)) continue;
            var weight = zeros.Weight(j);
            var gx = g(x);
            if (!double.IsFinite(gx)) { bad = true; return double.NaN; }
            var term = Math.PI * weight * gx * RealSpecialFunctions.BesselJReal(nu, x) * PsiDerivative(t);
            if (!double.IsFinite(term)) { bad = true; return double.NaN; }
            sum += term;
            terms++;
            absolute += Math.Abs(term);
            if (Math.Abs(term) <= 1e-19 * absolute && t > 2) { if (++quiet >= 3) break; } else quiet = 0;
        }
        return sum;
    }

    /// <summary>
    /// The sufficient conditions for Hankel inversion, checked after f(r) -> sqrt(r) f(r): for nu &gt;= -1/2 the mapped function is absolutely integrable on (0, infinity); for
    /// -1 &lt; nu &lt; -1/2 it is, and in addition x^(nu + 1/2) times it is integrable near 0. The tests are on the exponents of f at the two ends, which are read from
    /// the logarithmic slope, so a function whose slope does not settle gives unverified-hypothesis. Both cases are the sufficient conditions DLMF 10.22(v) states
    /// for 10.22.77 (checked against DLMF 1.2.8), which cites Titchmarsh (1986a, Theorem 135) and Akhiezer (1988, p. 62). DLMF states no condition for nu &lt;= -1.
    /// </summary>
    internal static (string? Refusal, string? Detail, List<string> Notes) CheckInversionHypotheses(Func<double, double> f, double nu)
    {
        var notes = new List<string>();
        var (zeroKind, alpha) = EndBehaviour.Probe(f, true);
        var (infKind, beta) = EndBehaviour.Probe(f, false);
        if (zeroKind == EndKind.Unknown || infKind == EndKind.Unknown)
        {
            notes.Add("Inversion hypotheses: unverified, because the logarithmic slope of f does not settle at both ends.");
            return (MellinHankelCodes.UnverifiedHypothesis, "The integrability conditions for the self-inverse property could not be checked because the logarithmic slope of f does not settle at both ends.", notes);
        }
        if (zeroKind == EndKind.Growing || infKind == EndKind.Growing)
        {
            notes.Add("Inversion hypotheses: failed, f grows faster than any power at an end.");
            return (MellinHankelCodes.HankelHypothesis, "f grows faster than any power at an end, so sqrt(r) f(r) is not integrable.", notes);
        }
        // sqrt(r) f(r) ~ r^(alpha + 1/2): integrable at 0 when alpha + 1/2 > -1, at infinity when beta + 1/2 < -1.
        var zeroOk = zeroKind == EndKind.Vanishing || alpha + 0.5 > -1 + 1e-6;
        var infOk = infKind == EndKind.Vanishing || beta + 0.5 < -1 - 1e-6;
        var extraOk = true;
        if (nu < -0.5 && zeroKind == EndKind.Power) extraOk = nu + 0.5 + alpha + 0.5 > -1 + 1e-6;
        if (zeroOk && infOk && extraOk)
        {
            notes.Add("Inversion hypotheses: hold. After f(r) -> sqrt(r) f(r) the function is absolutely integrable (DLMF 10.22.77), judged from the exponents of f at the two ends.");
            return (null, null, notes);
        }
        var why = !zeroOk ? "sqrt(r) f(r) is not integrable near 0" : !infOk ? "sqrt(r) f(r) is not integrable at infinity" : "x^(nu + 1/2) sqrt(r) f(r) is not integrable near 0";
        notes.Add($"Inversion hypotheses: failed, {why}. The forward value is still the integral where it converges, but it is not shown to be self-inverse.");
        return (MellinHankelCodes.HankelHypothesis, $"The self-inverse hypotheses fail: {why}.", notes);
    }
}

/// <summary>The positive zeros j_(nu,k) of J_nu with the Ogata weights Y_nu(j) / J_(nu+1)(j), found in order by scanning for a sign change and refining.</summary>
internal sealed class BesselZeros(double nu)
{
    private readonly List<double> zeros = [];
    private readonly Dictionary<int, double> weights = [];

    private double J(double x) => RealSpecialFunctions.BesselJReal(nu, x);

    internal double Get(int index)
    {
        while (zeros.Count < index)
        {
            var next = Next(zeros.Count == 0 ? 0 : zeros[^1]);
            if (double.IsNaN(next)) return double.NaN;
            zeros.Add(next);
        }
        return zeros[index - 1];
    }

    internal double Weight(int index)
    {
        if (weights.TryGetValue(index, out var w)) return w;
        var zero = Get(index);
        // Y_nu(j) J_(nu+1)(j) = 2 / (pi j) at a zero of J_nu (the Wronskian), so the weight needs J only.
        var next = RealSpecialFunctions.BesselJReal(nu + 1, zero);
        w = 2 / (Math.PI * zero * next * next);
        weights[index] = w;
        return w;
    }

    private double Next(double previous)
    {
        // Zeros are about pi apart. Try Newton from previous + pi, accept it if it lies a sensible distance on and J changes sign across it.
        if (previous > 0)
        {
            var guess = previous + Math.PI;
            var root = Newton(guess);
            if (!double.IsNaN(root) && root > previous + 1.5 && root < previous + Math.PI + 1.2 && ChangesSign(root)) return root;
        }
        // Scan.
        var step = 0.05;
        var a = previous + (previous > 0 ? 1.0 : 1e-6);
        var fa = J(a);
        for (var x = a + step; x < previous + 12 + (previous > 0 ? 0 : 60); x += step)
        {
            var fx = J(x);
            if (double.IsNaN(fx)) return double.NaN;
            if (fa == 0) return a;
            if (Math.Sign(fa) != Math.Sign(fx)) return Bisect(a, x, fa);
            a = x;
            fa = fx;
        }
        return double.NaN;
    }

    private bool ChangesSign(double root)
    {
        var d = 1e-6 * Math.Max(1, root);
        return Math.Sign(J(root - d)) != Math.Sign(J(root + d));
    }

    private double Newton(double x)
    {
        for (var i = 0; i < 40; i++)
        {
            var f = J(x);
            var derivative = nu / x * f - J(nu + 1, x);
            if (!double.IsFinite(f) || derivative == 0) return double.NaN;
            var step = f / derivative;
            x -= step;
            if (!(x > 0)) return double.NaN;
            if (Math.Abs(step) < 1e-14 * x) return x;
        }
        return double.NaN;
    }

    private static double J(double order, double x) => RealSpecialFunctions.BesselJReal(order, x);

    private double Bisect(double a, double b, double fa)
    {
        for (var i = 0; i < 80; i++)
        {
            var mid = 0.5 * (a + b);
            var fm = J(mid);
            if (Math.Sign(fm) == Math.Sign(fa)) { a = mid; fa = fm; } else b = mid;
            if (b - a < 1e-14 * b) break;
        }
        var root = 0.5 * (a + b);
        // Polish with Newton, which converges quadratically from here.
        var polished = Newton(root);
        return !double.IsNaN(polished) && Math.Abs(polished - root) < 1e-8 ? polished : root;
    }
}
