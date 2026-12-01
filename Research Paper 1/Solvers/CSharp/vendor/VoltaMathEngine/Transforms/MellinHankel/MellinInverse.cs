using System.Globalization;
using System.Numerics;
using VoltaMathEngine.NumericalMethods.Approximation;

namespace VoltaMathEngine.Transforms.MellinHankel;

/// <summary>The two error components of a numerical inverse Mellin transform and the line it was taken on.</summary>
internal sealed record InverseDetail(double Truncation, double Discretization, double Cutoff, int Evaluations, double Line, bool Jump);

/// <summary>
/// The inverse Mellin transform f(x) = (1/(2 pi i)) integral of x^(-s) F(s) ds along Re s = c (DLMF 1.14.34). F a ratio a^s/s is recognised and inverted in
/// closed form, with the midpoint value and a flag at the jump. Otherwise the line integral is cut at |Im s| = T, where T grows until the tail estimate is small,
/// and evaluated by Gauss-Kronrod panels that are halved once. The truncation tail and the discretization are reported as two separate components.
/// </summary>
internal static class MellinInverse
{
    private const double MaximumCutoff = 3000;

    /// <summary>The Gauss-Kronrod rule on [-1, 1] used in each panel.</summary>
    private static readonly LocalRule Rule = QuadratureRules.KronrodLocalRule(7);

    internal static (MhResult Result, InverseDetail? Detail) Invert(Func<Complex, Complex> F, double x, double c)
    {
        var notes = new List<string> { MellinHankelCodes.MellinText, string.Create(CultureInfo.InvariantCulture, $"Inversion line Re s = {c:G6}.") };
        if (!(x > 0) || !double.IsFinite(x)) return (MhResult.Refuse(MellinHankelCodes.Invalid, "x must be a positive number.", notes), null);
        if (TryJump(F, x, c, notes) is { } jump) return jump;
        // The line must avoid poles: F finite at sample points along it.
        foreach (var t in new[] { 0.0, 0.5, 1, 3, 10, -0.5, -1, -3, -10 })
        {
            var v = F(new Complex(c, t));
            if (!(double.IsFinite(v.Real) && double.IsFinite(v.Imaginary)))
                return (MhResult.Refuse(MellinHankelCodes.OutsideStrip, $"F is not finite at s = {c.ToString("G6", CultureInfo.InvariantCulture)} + {t.ToString("G3", CultureInfo.InvariantCulture)}i, so the line meets a pole or leaves the domain of F; c must lie strictly inside the strip.", notes), null);
        }
        var logX = Math.Log(x);
        var scale = Math.Exp(-c * logX) / (2 * Math.PI);
        var evaluations = 0;
        Complex G(double t)
        {
            evaluations++;
            return F(new Complex(c, t)) * Complex.Exp(new Complex(0, -t * logX));
        }

        // Grow the cutoff until the tail on both sides is small against the value.
        double cutoff = 10;
        Complex value = default;
        double tail = double.PositiveInfinity;
        double discretization = 0;
        while (true)
        {
            var coarse = Integrate(G, -cutoff, cutoff, logX, 1);
            var fine = Integrate(G, -cutoff, cutoff, logX, 2);
            value = fine * scale;
            discretization = Complex.Abs(fine - coarse) * scale;
            var plus = TailBound(t => Complex.Abs(F(new Complex(c, t))), cutoff);
            var minus = TailBound(t => Complex.Abs(F(new Complex(c, -t))), cutoff);
            if (plus is null || minus is null)
                return (MhResult.Refuse(MellinHankelCodes.NotAbsolutelyConvergent, $"|F(c + i t)| does not decay faster than 1/t at |t| = {cutoff:G3}, so the integral along the line is not absolutely convergent and the symmetric limit of DLMF 1.14.34 cannot be checked by a tail bound.", notes), null);
            tail = (plus.Value + minus.Value) * scale;
            if (tail <= 1e-15 * Math.Max(Complex.Abs(value), 1e-300) || tail <= 1e-300) break;
            if (cutoff >= MaximumCutoff)
            {
                notes.Add(string.Create(CultureInfo.InvariantCulture, $"The cutoff reached the limit |Im s| = {MaximumCutoff:G4} with a tail estimate of {tail:G3}; the value is incomplete."));
                var limited = new MhResult(value, ApproximationStatus.ResourceLimited, notes, null, null);
                return (limited, new InverseDetail(tail, discretization, cutoff, evaluations, c, false));
            }
            cutoff = Math.Min(cutoff * 2, MaximumCutoff);
        }
        notes.Add(string.Create(CultureInfo.InvariantCulture, $"Truncation component (label: estimate): tail beyond |Im s| = {cutoff:G4} estimated at {tail:G3}, from the local decay rate of |F| (an asymptotic estimate, not an inequality, so it is labelled estimate; a Stirling remainder bound would need {MellinHankelCodes.ProviderMissingIntervals})."));
        notes.Add(string.Create(CultureInfo.InvariantCulture, $"Discretization component (label: estimate): {discretization:G3}, from halving the panels (node doubling); an estimate."));
        notes.Add(string.Create(CultureInfo.InvariantCulture, $"Both components are labelled estimate, so the weaker label governs. Integrand evaluations: {evaluations}."));
        notes.Add("Strip: not derived from F alone; the result is the inverse transform on the line given, which is the right inverse only if F is analytic between the line and the strip of the original function.");
        return (new MhResult(value, ApproximationStatus.Estimate, notes, null, null), new InverseDetail(tail, discretization, cutoff, evaluations, c, false));
    }

    /// <summary>Composite Gauss-Kronrod over [a, b] with panels no wider than 1 / <paramref name="refine"/> and no wider than 2 / (|ln x| + 1) radians of phase.</summary>
    private static Complex Integrate(Func<double, Complex> g, double a, double b, double logX, int refine)
    {
        var width = Math.Min(1.0, 2.0 / (Math.Abs(logX) + 1)) / refine;
        var panels = (int)Math.Ceiling((b - a) / width);
        var h = (b - a) / panels;
        var total = Complex.Zero;
        for (var p = 0; p < panels; p++)
        {
            var mid = a + (p + 0.5) * h;
            var half = h / 2;
            var sum = Complex.Zero;
            for (var i = 0; i < Rule.Nodes.Count; i++) sum += Rule.PrimaryWeights[i] * g(mid + half * Rule.Nodes[i]);
            total += sum * half;
        }
        return total;
    }

    /// <summary>
    /// An estimate of the integral of m(t) over t from T to infinity, from the local decay rate d = -d(ln m)/dt measured between T and 1.25 T. If m ~ t^(-p) then d T = p
    /// and the tail is T m(T) / (p - 1); an exponential rate gives m(T) / d. Null when the decay is slower than t^(-1.2), where the tail cannot be bounded this way.
    /// </summary>
    private static double? TailBound(Func<double, double> m, double T)
    {
        var at = m(T);
        var further = m(1.25 * T);
        if (!(at > 0) || !(further > 0)) return at == 0 || further == 0 ? 0 : null;
        var d = Math.Log(at / further) / (0.25 * T);
        var p = d * T;
        if (!(p > 1.2)) return null;
        return at / (d - 1 / T);
    }

    /// <summary>F = a^s / s: the transform of 1 on (0, a) for Re s &gt; 0 and of -1 on (a, infinity) for Re s &lt; 0, with the midpoint at the jump.</summary>
    private static (MhResult, InverseDetail?)? TryJump(Func<Complex, Complex> F, double x, double c, List<string> notes)
    {
        var a = F(Complex.One);
        if (!(Math.Abs(a.Imaginary) < 1e-12 * Math.Abs(a.Real)) || !(a.Real > 0) || !double.IsFinite(a.Real)) return null;
        foreach (var s in new[] { new Complex(1.3, 0.4), new Complex(2.2, -1.1), new Complex(-0.7, 0.9), new Complex(0.4, 3), new Complex(-2.5, -0.6) })
        {
            var expected = Complex.Exp(s * Math.Log(a.Real)) / s;
            var actual = F(s);
            if (!(Complex.Abs(actual - expected) <= 1e-11 * Complex.Abs(expected))) return null;
        }
        notes.Add(string.Create(CultureInfo.InvariantCulture, $"Table entry: F(s) = {a.Real:G6}^s / s. Matched by sampling at six points, not proved symbolically."));
        if (c == 0) return (MhResult.Refuse(MellinHankelCodes.OutsideStrip, "Re s = 0 passes through the pole of F, so no strip contains it.", notes), null);
        var positive = c > 0;
        notes.Add(positive ? "Strip 0 < Re s < infinity: the inverse is 1 on (0, a) and 0 beyond." : "Strip -infinity < Re s < 0: the inverse is 0 on (0, a) and -1 beyond.");
        var atJump = Math.Abs(x - a.Real) <= 1e-12 * a.Real;
        double value;
        if (atJump)
        {
            value = positive ? 0.5 : -0.5;
            notes.Add($"{MellinHankelCodes.MidpointFlag}: x is at the jump, so the value is the midpoint (f(u+) + f(u-)) / 2 of DLMF 1.14.34.");
        }
        else if (positive) value = x < a.Real ? 1 : 0;
        else value = x < a.Real ? 0 : -1;
        notes.Add($"Not certified: {MellinHankelCodes.ProviderMissingIntervals}.");
        return (new MhResult(value, ApproximationStatus.Estimate, notes, null, null), new InverseDetail(0, 0, 0, 0, c, atJump));
    }
}
