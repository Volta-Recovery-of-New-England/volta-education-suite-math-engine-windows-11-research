using System.Globalization;
using System.Numerics;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.SpecialFunctions.Hypergeometric;

namespace VoltaMathEngine.Transforms.MellinHankel;

/// <summary>A closed-form Mellin pair that a function was matched to: the transform and its fundamental strip.</summary>
internal sealed record MellinTableEntry(string Name, Strip Strip, Func<Complex, Complex> Transform);

/// <summary>
/// The forward Mellin transform M[f](s) = integral of x^(s-1) f(x) over (0, infinity) (DLMF 1.14.32). A function is first matched to a table of closed-form
/// pairs, with shift and scale carried by the parameters of each family; otherwise the strip is stated by the caller or derived from the behaviour at the two
/// ends, and the integral is evaluated by double-exponential quadrature in u = ln x.
/// </summary>
internal static class MellinTransform
{
    // Sample points for matching a function to a table family.
    private static readonly double[] Fit = [0.5, 2];
    private static readonly double[] Check = [0.15, 0.3, 0.8, 1.3, 3.1, 7.7];

    private static Complex Gamma(Complex z) => HypergeometricGamma.Gamma(z);

    private static double SnapParameter(double v)
    {
        var rounded = Math.Round(v * 1e6) / 1e6;
        return (Math.Abs(v - rounded) < 1e-9 ? rounded : v) + 0.0;
    }

    /// <summary>
    /// Matches f to x^a exp(-p x^q) (q = 1 or 2, p &gt; 0), x^a (1 + x^q)^(-b) (q = 1 or 2, b &gt; 0), sin(p x) or cos(p x) by solving for the parameters at
    /// two points and confirming the fit at six more to 1e-10. This is identification by sampling, not a proof that f equals the table function.
    /// </summary>
    internal static bool TryTable(Func<double, double> f, out MellinTableEntry entry)
    {
        entry = null!;
        var values = Fit.Select(x => Safe(f, x)).ToArray();
        if (values.All(v => double.IsFinite(v) && v > 0))
        {
            var l1 = Math.Log(values[0]);
            var l2 = Math.Log(values[1]);
            foreach (var q in new[] { 1.0, 2.0 })
            {
                // ln f = a ln x - p x^q at the two points; solve the 2 x 2 system.
                var det = Math.Log(Fit[0]) * -Math.Pow(Fit[1], q) - Math.Log(Fit[1]) * -Math.Pow(Fit[0], q);
                if (Math.Abs(det) < 1e-12) continue;
                var a = (l1 * -Math.Pow(Fit[1], q) - l2 * -Math.Pow(Fit[0], q)) / det;
                var p = (Math.Log(Fit[0]) * l2 - Math.Log(Fit[1]) * l1) / det;
                a = SnapParameter(a);
                p = SnapParameter(p);
                if (!(p > 0) || !double.IsFinite(a) || Math.Abs(a) > 60 || p > 1e6) continue;
                if (!Check.All(x => Close(f(x), Math.Pow(x, a) * Math.Exp(-p * Math.Pow(x, q)), 1e-10))) continue;
                var (a0, p0, q0) = (a, p, q);
                entry = new($"x^{Text(a0)} exp(-{Text(p0)} x^{Text(q0)})", new Strip(-a0, double.PositiveInfinity),
                    s => Complex.Exp(-(s + a0) / q0 * Math.Log(p0)) * Gamma((s + a0) / q0) / q0);
                return true;
            }
            foreach (var q in new[] { 1.0, 2.0 })
            {
                // ln f = a ln x - b ln(1 + x^q).
                var m11 = Math.Log(Fit[0]); var m12 = -Math.Log(1 + Math.Pow(Fit[0], q));
                var m21 = Math.Log(Fit[1]); var m22 = -Math.Log(1 + Math.Pow(Fit[1], q));
                var det = m11 * m22 - m12 * m21;
                if (Math.Abs(det) < 1e-12) continue;
                var a = SnapParameter((l1 * m22 - m12 * l2) / det);
                var b = SnapParameter((m11 * l2 - m21 * l1) / det);
                if (!(b > 0) || !double.IsFinite(a) || Math.Abs(a) > 60 || b > 1e3) continue;
                if (!Check.All(x => Close(f(x), Math.Pow(x, a) * Math.Pow(1 + Math.Pow(x, q), -b), 1e-10))) continue;
                var (a0, b0, q0) = (a, b, q);
                entry = new($"x^{Text(a0)} (1 + x^{Text(q0)})^(-{Text(b0)})", new Strip(-a0, q0 * b0 - a0),
                    s => { var u = (s + a0) / q0; return Gamma(u) * Gamma(b0 - u) / Gamma(b0) / q0; });
                return true;
            }
        }
        // sin(p x) and cos(p x): p from small-argument values, then the same six-point check.
        {
            var p = Math.Abs(f(1e-7)) / 1e-7;
            if (p > 1e-3 && p < 1e4 && double.IsFinite(p) && Check.All(x => Close(f(x), Math.Sin(p * x), 1e-9)))
            {
                var p0 = p;
                entry = new($"sin({Text(p0)} x)", new Strip(-1, 1), s => Gamma(s) * Complex.Sin(Math.PI * s / 2) * Complex.Exp(-s * Math.Log(p0)));
                return true;
            }
            var c = Math.Acos(Math.Clamp(Safe(f, 0.01), -1, 1)) / 0.01;
            if (c > 1e-3 && c < 300 && Check.All(x => Close(f(x), Math.Cos(c * x), 1e-9)))
            {
                var p0 = c;
                entry = new($"cos({Text(p0)} x)", new Strip(0, 1), s => Gamma(s) * Complex.Cos(Math.PI * s / 2) * Complex.Exp(-s * Math.Log(p0)));
                return true;
            }
        }
        return false;
    }

    private static string Text(double v) => v.ToString("G6", CultureInfo.InvariantCulture);

    private static double Safe(Func<double, double> f, double x)
    {
        try { return f(x); } catch (Exception e) when (e is ArithmeticException or InvalidOperationException) { return double.NaN; }
    }

    private static bool Close(double actual, double expected, double relative) => double.IsFinite(actual) && Math.Abs(actual - expected) <= relative * Math.Max(Math.Abs(expected), 1e-300);

    /// <summary>The strip from the behaviour at the two ends: (-alpha, -beta) for f = O(x^alpha) at 0 and O(x^beta) at infinity (DLMF 1.14(iv)).</summary>
    internal static MhResult? DeriveStrip(Func<double, double> f, out Strip strip, out string description)
    {
        strip = default;
        var (zeroKind, alpha) = EndBehaviour.Probe(f, true);
        var (infKind, beta) = EndBehaviour.Probe(f, false);
        description = $"behaviour at 0: {Describe(zeroKind, alpha)}; at infinity: {Describe(infKind, beta)}";
        if (zeroKind == EndKind.Unknown || infKind == EndKind.Unknown)
            return MhResult.Refuse(MellinHankelCodes.UnverifiedHypothesis, $"The strip could not be derived because the logarithmic slope of f did not settle at both ends ({description}). Give the strip as two more arguments, a and b, to state it.");
        if (zeroKind == EndKind.Growing || infKind == EndKind.Growing)
            return MhResult.Refuse(MellinHankelCodes.EmptyStrip, $"f grows faster than any power at an end ({description}), so x^(s-1) f(x) is integrable for no s and the Mellin transform does not exist.");
        strip = new Strip(zeroKind == EndKind.Vanishing ? double.NegativeInfinity : -alpha, infKind == EndKind.Vanishing ? double.PositiveInfinity : -beta);
        if (strip.IsEmpty)
            return MhResult.Refuse(MellinHankelCodes.EmptyStrip, $"The derived strip is empty ({strip}; {description}), so the Mellin transform does not exist.");
        return null;
    }

    private static string Describe(EndKind kind, double exponent) => kind switch
    {
        EndKind.Power => $"x^{Text(exponent)}",
        EndKind.Vanishing => "vanishes faster than any power",
        EndKind.Growing => "grows faster than any power",
        _ => "no settled exponent",
    };

    /// <summary>M[f](s). <paramref name="stated"/> is a strip the caller asserts; it is used as given and the result is then conditional on it.</summary>
    internal static MhResult Forward(Func<double, double> f, Complex s, Strip? stated)
    {
        var notes = new List<string> { MellinHankelCodes.MellinText };
        if (stated is null && TryTable(f, out var entry))
        {
            notes.Add($"Table entry: {entry.Name}. Matched by sampling at eight points, not proved symbolically.");
            notes.Add($"Fundamental strip: {entry.Strip}.");
            if (entry.Strip.IsEmpty) return MhResult.Refuse(MellinHankelCodes.EmptyStrip, $"The strip {entry.Strip} is empty.", notes);
            if (!entry.Strip.Contains(s.Real)) return MhResult.Refuse(MellinHankelCodes.OutsideStrip, $"Re s = {Text(s.Real)} is not inside the fundamental strip {entry.Strip}.", notes);
            var value = entry.Transform(s);
            if (!(double.IsFinite(value.Real) && double.IsFinite(value.Imaginary))) return MhResult.Refuse(MellinHankelCodes.NonFinite, "The closed form is not finite at s.", notes);
            notes.Add("Closed form evaluated in double precision; no quadrature was used.");
            notes.Add($"Not certified: {MellinHankelCodes.ProviderMissingIntervals}.");
            return new(value, ApproximationStatus.Estimate, notes, null, null);
        }
        Strip strip;
        ApproximationStatus statusCap;
        if (stated is { } given)
        {
            strip = given;
            statusCap = ApproximationStatus.Conditional;
            notes.Add($"Fundamental strip {strip} was stated by the caller and not verified; the result is conditional on it.");
        }
        else
        {
            if (DeriveStrip(f, out strip, out var how) is { } refusal) return refusal with { Notes = [.. notes, .. refusal.Notes] };
            statusCap = ApproximationStatus.Estimate;
            notes.Add($"Fundamental strip {strip}, derived from the logarithmic slope of f ({how}). The exponents are numerical estimates, and integrability away from the two ends is assumed.");
        }
        if (strip.IsEmpty) return MhResult.Refuse(MellinHankelCodes.EmptyStrip, $"The strip {strip} is empty.", notes);
        if (!strip.Contains(s.Real)) return MhResult.Refuse(MellinHankelCodes.OutsideStrip, $"Re s = {Text(s.Real)} is not inside the fundamental strip {strip}.", notes);
        return Quadrature(f, s, statusCap, notes);
    }

    /// <summary>The integral of e^(s u) f(e^u) over u in the real line, as two exp-sinh integrals on (0, inf) and (-inf, 0), real and imaginary parts apart.</summary>
    private static MhResult Quadrature(Func<double, double> f, Complex s, ApproximationStatus cap, List<string> notes)
    {
        // Integrand in u. Beyond |u| = 700 e^u leaves double range, so the integrand is taken as zero there and the neglected tail is estimated.
        double Part(double u, bool imaginary)
        {
            if (Math.Abs(u) > 700) return 0;
            var fx = f(Math.Exp(u));
            if (!double.IsFinite(fx)) return double.NaN;
            var phase = s.Imaginary * u;
            if (fx == 0) return 0;
            var wave = imaginary ? Math.Sin(phase) : Math.Cos(phase);
            var exponent = s.Real * u;
            // Beyond +-300 the product e^(s u) f is formed through logarithms so a huge power times a tiny f does not become infinity times zero.
            return Math.Abs(exponent) < 300 ? Math.Exp(exponent) * fx * wave : Math.Sign(fx) * Math.Exp(exponent + Math.Log(Math.Abs(fx))) * wave;
        }
        var parts = new List<QuadratureResult>();
        foreach (var imaginary in new[] { false, true })
        {
            if (imaginary && s.Imaginary == 0) { parts.Add(new(0, 0, "estimate", ApproximationStatus.Estimate, 0, "none", 0, 1, null, "")); parts.Add(parts[^1]); continue; }
            parts.Add(QuadratureRules.ExpSinh(u => Part(u, imaginary), 0, double.PositiveInfinity, 1e-13, 12));
            parts.Add(QuadratureRules.ExpSinh(w => Part(-w, imaginary), 0, double.PositiveInfinity, 1e-13, 12));
        }
        foreach (var part in parts)
            if (part.IsRefused && part.Refusal!.StartsWith("unsupported:", StringComparison.Ordinal))
                return MhResult.Refuse(MellinHankelCodes.NonFinite, "The integrand was not finite on the way: " + part.Message, notes);
        var re = parts[0].Value + parts[1].Value;
        var im = parts[2].Value + parts[3].Value;
        var error = parts.Sum(static p => p.ErrorEstimate);
        // The edge of the range: the size of the integrand at |u| = 700 divided by its decay rate bounds how much the cutoff can have dropped.
        var edge = Math.Max(Math.Abs(Part(700, false)), Math.Abs(Part(-700, false))) + Math.Max(Math.Abs(Part(699.5, true)), Math.Abs(Part(-699.5, true)));
        error += edge;
        var status = ApproximationStatuses.Weakest([cap, .. parts.Select(static p => p.Status)]);
        var limited = parts.Any(static p => p.Status == ApproximationStatus.ResourceLimited);
        notes.Add("Route: exp-sinh quadrature in u = ln x on each half line (double-exponential, node doubling), real and imaginary parts separately.");
        notes.Add(string.Create(CultureInfo.InvariantCulture, $"Error estimate {error:G3} (node doubling plus the value at the cutoff |u| = 700); an estimate, not a bound."));
        if (limited) notes.Add("A quadrature stopped at its level limit before it met the tolerance.");
        notes.Add($"Not certified: {MellinHankelCodes.ProviderMissingIntervals}.");
        return new(new Complex(re, im), status, notes, null, null);
    }
}
