using System.Numerics;
using VoltaMathEngine.NumericalMethods.Approximation;

namespace VoltaMathEngine.Transforms.Laurent;

/// <summary>
/// The default cross-check of a residue-method integral: the original integrand is integrated by the quadrature rules of the approximation area, without
/// any use of residues. A simple real pole is subtracted before integrating, and its principal value is added back from the Dirichlet integral
/// PV ∫ e^{iax}/(x − p) dx = iπ·sgn(a)·e^{iap}. A Fourier-type integral is summed piece by piece between zeros of the cosine or sine and accelerated by repeated
/// averaging of the partial sums. The result is an estimate and never raises the label of the residue value.
/// </summary>
public static class ResidueIntegralChecks
{
    /// <summary>The checker used when a call does not supply one.</summary>
    public static QuadratureCheck? Default(ResidueIntegralProblem problem) => problem.Method switch
    {
        ResidueIntegralMethod.TrigonometricRational => Trigonometric(problem),
        ResidueIntegralMethod.RealLineRational => RealLine(problem),
        ResidueIntegralMethod.FourierType => Fourier(problem),
        ResidueIntegralMethod.KeyholePower => Keyhole(problem, power: true),
        ResidueIntegralMethod.KeyholeLogarithm => Keyhole(problem, power: false),
        _ => null
    };

    private static QuadratureCheck? Trigonometric(ResidueIntegralProblem p)
    {
        // The integrand is smooth and periodic, so the trapezoid rule converges geometrically; it is refined until two successive sums agree.
        var previous = PeriodicTrapezoid(p, 64);
        for (var n = 128; n <= 1 << 17; n *= 2)
        {
            var next = PeriodicTrapezoid(p, n);
            var difference = Complex.Abs(next - previous);
            if (Complex.IsFinite(next) && difference <= 1e-13 * (1 + Complex.Abs(next)))
                return new(next, difference, $"periodic trapezoid rule with {n} nodes on [0, 2π]");
            previous = next;
        }
        var re = QuadratureRules.Adaptive(t => p.Integrand(t).Real, 0, 2 * Math.PI, relativeTolerance: 1e-10);
        var im = QuadratureRules.Adaptive(t => p.Integrand(t).Imaginary, 0, 2 * Math.PI, relativeTolerance: 1e-10);
        if (re.IsRefused || im.IsRefused || !double.IsFinite(re.Value + im.Value)) return null;
        return new(new Complex(re.Value, im.Value), Math.Max(re.ErrorEstimate, im.ErrorEstimate), "adaptive Gauss-Kronrod on [0, 2π]");
    }

    private static Complex PeriodicTrapezoid(ResidueIntegralProblem p, int nodes)
    {
        var sum = Complex.Zero;
        for (var k = 0; k < nodes; k++) sum += p.Integrand(2 * Math.PI * (k + 0.5) / nodes);
        return sum * (2 * Math.PI / nodes);
    }

    /// <summary>Exp-sinh quadrature on [0, ∞), loosening the requested tolerance step by step when the integrand's algebraic tail keeps the stricter ones from being met.</summary>
    private static HalfLineResult HalfLine(Func<double, double> original)
    {
        // At the far end of the substitution the numerator and denominator of a rational integrand overflow and complex division gives NaN, although the
        // integrand itself has decayed to 0 there. A non-finite value at such a distance is read as 0.
        double f(double x)
        {
            var v = original(x);
            return !double.IsFinite(v) && Math.Abs(x) > 1e8 ? 0.0 : v;
        }
        var result = QuadratureRules.ExpSinh(f, 0, double.PositiveInfinity, 1e-13);
        if (!result.IsRefused && double.IsFinite(result.Value)) return new(result.Value, result.ErrorEstimate, false);
        // An algebraic tail such as 1/x² defeats the exp-sinh substitution at strict tolerances. Split at 1 instead and map the tail with x = 1/u, which
        // turns it into an integral over (0, 1] that tanh-sinh handles.
        var head = QuadratureRules.TanhSinh(f, 0, 1, 1e-13);
        var tail = QuadratureRules.TanhSinh(u => f(1 / u) / (u * u), 0, 1, 1e-13);
        if (head.IsRefused || tail.IsRefused || !double.IsFinite(head.Value + tail.Value)) return new(double.NaN, double.NaN, true);
        return new(head.Value + tail.Value, head.ErrorEstimate + tail.ErrorEstimate, false);
    }

    private readonly record struct HalfLineResult(double Value, double ErrorEstimate, bool IsRefused);

    private static double Regular(ResidueIntegralProblem p, double x)
    {
        var value = p.Integrand(x).Real;
        foreach (var (position, residue) in p.RealPoles) value -= residue / (x - position);
        return value;
    }

    private static QuadratureCheck? RealLine(ResidueIntegralProblem p)
    {
        var r = HalfLine(x => Regular(p, x) + Regular(p, -x));
        if (r.IsRefused || !double.IsFinite(r.Value)) return null;
        return new(new Complex(r.Value, 0), r.ErrorEstimate, p.RealPoles.Count == 0 ? "exp-sinh on [0, ∞) of f(x) + f(−x)" : "exp-sinh on [0, ∞) of the pole-subtracted f(x) + f(−x), poles added back as principal values");
    }

    private static QuadratureCheck? Keyhole(ResidueIntegralProblem p, bool power)
    {
        Func<double, double> f = power ? x => Math.Pow(x, p.Alpha - 1) * p.Integrand(x).Real : x => p.Integrand(x).Real * Math.Log(x);
        var r = HalfLine(f);
        if (r.IsRefused || !double.IsFinite(r.Value)) return null;
        return new(new Complex(r.Value, 0), r.ErrorEstimate, "exp-sinh on [0, ∞)");
    }

    private static QuadratureCheck? Fourier(ResidueIntegralProblem p)
    {
        var a = Math.Abs(p.Frequency);
        double B(double x)
        {
            var v = p.Integrand(x).Real;
            foreach (var (position, residue) in p.RealPoles) v -= residue / (x - position);
            return v;
        }
        var cosine = OscillatorySum(x => B(x) + B(-x), a, cosine: true, out var e1);
        var sine = OscillatorySum(x => B(x) - B(-x), a, cosine: false, out var e2);
        if (!double.IsFinite(cosine + sine)) return null;
        var observed = new Complex(cosine, sine);
        foreach (var (position, residue) in p.RealPoles) observed += Complex.ImaginaryOne * Math.PI * residue * Complex.Exp(Complex.ImaginaryOne * a * position);
        if (p.Frequency < 0) observed = Complex.Conjugate(observed);
        return new(observed, Math.Max(e1, e2), "piecewise Gauss-Kronrod between zeros with repeated averaging");
    }

    /// <summary>∫₀^∞ h(x)·cos(ax) dx or ∫₀^∞ h(x)·sin(ax) dx as a sum over the half periods, accelerated by repeated averaging.</summary>
    private static double OscillatorySum(Func<double, double> h, double a, bool cosine, out double error)
    {
        const int pieces = 60;
        var partial = new double[pieces];
        var sum = 0.0;
        var lo = 0.0;
        for (var k = 0; k < pieces; k++)
        {
            var hi = cosine ? (k + 0.5) * Math.PI / a : (k + 1) * Math.PI / a;
            var r = QuadratureRules.Adaptive(x => h(x) * (cosine ? Math.Cos(a * x) : Math.Sin(a * x)), lo, hi, relativeTolerance: 1e-13);
            if (r.IsRefused) { error = double.NaN; return double.NaN; }
            sum += r.Value;
            partial[k] = sum;
            lo = hi;
        }
        var level = partial.Skip(pieces - 24).ToArray();
        var previousEstimate = level[^1];
        while (level.Length > 1)
        {
            previousEstimate = level[^1];
            level = level.Zip(level.Skip(1), (u, v) => (u + v) / 2).ToArray();
        }
        error = Math.Abs(level[0] - previousEstimate);
        return level[0];
    }
}
