using System.Globalization;
using System.Numerics;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.SpecialFunctions.Hypergeometric;

namespace VoltaMathEngine.Transforms.MellinHankel;

/// <summary>Which table family a transform F(s) was matched to.</summary>
internal enum GammaFamily
{
    /// <summary>F(s) = C p^(-(s+a)/q) Gamma((s+a)/q) / q, the transform of C x^a exp(-p x^q); its poles are on the left.</summary>
    Gamma,
    /// <summary>F(s) = C Gamma(u) Gamma(b-u) / (Gamma(b) q) with u = (s+a)/q, the transform of C x^a (1 + x^q)^(-b); poles on both sides.</summary>
    Beta,
}

/// <summary>A transform F(s) matched to a closed-form pair, with the strip of the function it inverts to.</summary>
internal sealed record GammaProduct(GammaFamily Kind, double C, double A, double P, double B, int Q, Strip Strip, Func<Complex, Complex> Template)
{
    internal string Name => Kind == GammaFamily.Gamma
        ? string.Create(CultureInfo.InvariantCulture, $"{C:G6} x^{A:G6} exp(-{P:G6} x^{Q})")
        : string.Create(CultureInfo.InvariantCulture, $"{C:G6} x^{A:G6} (1 + x^{Q})^(-{B:G6})");
}

/// <summary>
/// Inversion of a table transform by the sum of residues of x^(-s) F(s), closing the vertical line to the left or to the right. F is identified by sampling,
/// the arc of the closing contour is checked for decay at three radii from the actual F, and the series is summed term by term. Whatever cannot be shown falls
/// back to the line integral of <see cref="MellinInverse"/>, with the reason in the notes.
/// </summary>
internal static class MellinResidues
{
    private static readonly (double, double)[] Pairs = [(0.3718, 1.9131), (0.8123, 2.4467), (1.2371, 3.1759)];
    private static readonly Complex[] Check = [0.9, new(1.7, 0.8), new(2.9, -1.3), 3.6, new(0.45, 2), new(5.2, 0.3), new(1.1, -0.6)];

    private static Complex Gamma(Complex z) => HypergeometricGamma.Gamma(z);

    private static double Snap(double v)
    {
        var rounded = Math.Round(v * 1e6) / 1e6;
        return (Math.Abs(v - rounded) < 1e-9 ? rounded : v) + 0.0;
    }

    private static Func<Complex, Complex> GammaTemplate(double a, double p, int q)
        => s => Complex.Exp(-(s + a) / q * Math.Log(p)) * Gamma((s + a) / q) / q;

    private static Func<Complex, Complex> BetaTemplate(double a, double b, int q)
        => s => { var u = (s + a) / q; return Gamma(u) * Gamma(b - u) / Gamma(b) / q; };

    private static Complex Safe(Func<Complex, Complex> F, Complex s)
    {
        try { return F(s); } catch (Exception e) when (e is ArithmeticException or InvalidOperationException) { return new Complex(double.NaN, double.NaN); }
    }

    private static bool Finite(Complex v) => double.IsFinite(v.Real) && double.IsFinite(v.Imaginary);

    private static bool IsReal(Complex v) => Finite(v) && Math.Abs(v.Imaginary) <= 1e-9 * Math.Max(Math.Abs(v.Real), 1e-300);

    /// <summary>The scale C that makes C times the template equal F, if one scale makes them agree to 1e-9 at every usable check point.</summary>
    private static double? Scale(Func<Complex, Complex> F, Func<Complex, Complex> template, double s1)
    {
        var t1 = Safe(template, s1);
        var f1 = Safe(F, s1);
        if (!Finite(t1) || !Finite(f1) || t1 == Complex.Zero) return null;
        var ratio = f1 / t1;
        if (!IsReal(ratio) || ratio.Real == 0) return null;
        var scale = Snap(ratio.Real);
        var used = 0;
        foreach (var s in Check)
        {
            var t = Safe(template, s);
            var f = Safe(F, s);
            if (!Finite(t) || !Finite(f) || Complex.Abs(f) < 1e-280) continue;
            used++;
            if (Complex.Abs(f - scale * t) > 1e-9 * Complex.Abs(f)) return null;
        }
        return used >= 4 ? scale : null;
    }

    /// <summary>
    /// Matches F to the Gamma or Beta family by the shift ratio F(s + q) / F(s), which is linear in s for the first family and a Moebius map for the second, then
    /// confirms the identity at seven more points, two of them with the imaginary part away from zero. Identification by sampling, not proof. A line c that
    /// does not cut the strip is reported by the caller, not here.
    /// </summary>
    internal static GammaProduct? Identify(Func<Complex, Complex> F, double c)
    {
        foreach (var q in new[] { 1, 2 })
            foreach (var (s1, s2) in Pairs)
            {
                var f1 = Safe(F, s1); var f2 = Safe(F, s2);
                var g1 = Safe(F, s1 + q); var g2 = Safe(F, s2 + q);
                if (!IsReal(f1) || !IsReal(f2) || !IsReal(g1) || !IsReal(g2) || f1.Real == 0 || f2.Real == 0) continue;
                double r1 = g1.Real / f1.Real, r2 = g2.Real / f2.Real;
                // Gamma family: R(s) = (s + a) / (q p).
                var m = (r2 - r1) / (s2 - s1);
                if (m > 1e-12 && double.IsFinite(m))
                {
                    var a = Snap(r1 / m - s1);
                    var p = Snap(1 / (q * m));
                    if (p > 0 && Math.Abs(a) < 60 && p < 1e6)
                    {
                        var template = GammaTemplate(a, p, q);
                        if (Scale(F, template, s1) is { } scale)
                            return new(GammaFamily.Gamma, scale, a, p, 0, q, new Strip(-a, double.PositiveInfinity), template);
                    }
                }
                // Beta family: R / (1 + R) = (s + a) / K with K = q (b - 1).
                if (Math.Abs(1 + r1) < 1e-9 && Math.Abs(1 + r2) < 1e-9)
                {
                    // b = 1: F = C pi / (q sin(pi (s + a) / q)); the phase comes from F(s1) sin(w (s1 + a)) = F(s2) sin(w (s2 + a)).
                    var w = Math.PI / q;
                    var A = f1.Real * Math.Sin(w * s1) - f2.Real * Math.Sin(w * s2);
                    var B = f1.Real * Math.Cos(w * s1) - f2.Real * Math.Cos(w * s2);
                    if (Math.Abs(A) + Math.Abs(B) < 1e-300) continue;
                    var a0 = Math.Atan2(-A, B) / w;
                    var a = Snap(a0 + q * (Math.Floor((-c - a0) / q) + 1));
                    var template = BetaTemplate(a, 1, q);
                    if (Scale(F, template, s1) is { } scale)
                        return new(GammaFamily.Beta, scale, a, 0, 1, q, new Strip(-a, q - a), template);
                    continue;
                }
                var w1 = r1 / (1 + r1); var w2 = r2 / (1 + r2);
                var k = (w2 - w1) / (s2 - s1);
                if (!(Math.Abs(k) > 1e-12) || !double.IsFinite(k)) continue;
                var K = 1 / k;
                var aa = Snap(w1 * K - s1);
                var bb = Snap(K / q + 1);
                if (!(bb > 0) || bb > 1e3 || Math.Abs(aa) > 60) continue;
                var betaTemplate = BetaTemplate(aa, bb, q);
                if (Scale(F, betaTemplate, s1) is { } betaScale)
                    return new(GammaFamily.Beta, betaScale, aa, 0, bb, q, new Strip(-aa, q * bb - aa), betaTemplate);
            }
        return null;
    }

    /// <summary>
    /// The largest of pi R |x^(-s) F(s)| on the closing half circle, which bounds the arc integral, at three radii that cross the real axis midway between two
    /// poles. The check is on the actual F, not on the matched template. A bound that keeps falling at 10, 20 and 40 pole spacings is accepted as decay; this is a
    /// numerical observation, not a proof.
    /// </summary>
    private static (bool Decays, string Text) ArcDecay(Func<Complex, Complex> F, double x, double c, bool left, GammaProduct match)
    {
        var bounds = new List<double>();
        var logX = Math.Log(x);
        foreach (var n in new[] { 10, 20, 40 })
        {
            var crossing = left ? match.Strip.Lower - match.Q * (n + 0.5) : match.Strip.Upper + match.Q * (n + 0.5);
            var radius = Math.Abs(c - crossing);
            var peak = 0.0;
            const int Samples = 361;
            for (var i = 0; i < Samples; i++)
            {
                var theta = (left ? Math.PI / 2 : -Math.PI / 2) + Math.PI * i / (Samples - 1);
                var s = new Complex(c + radius * Math.Cos(theta), radius * Math.Sin(theta));
                var value = Safe(F, s);
                if (!Finite(value)) return (false, $"F was not finite on the arc of radius {radius:G4}");
                var size = Complex.Abs(Complex.Exp(-s * logX) * value);
                if (!double.IsFinite(size)) return (false, $"the integrand overflowed on the arc of radius {radius:G4}");
                peak = Math.Max(peak, size);
            }
            bounds.Add(Math.PI * radius * peak);
        }
        var text = string.Create(CultureInfo.InvariantCulture, $"bound pi R max|x^(-s) F(s)| on the arc is {bounds[0]:G3} at 10 pole spacings, {bounds[1]:G3} at 20 and {bounds[2]:G3} at 40");
        var decays = bounds[2] < bounds[1] && bounds[1] < bounds[0] && bounds[2] <= 0.1 * bounds[0] || bounds[2] == 0;
        return (decays, text);
    }

    private static (MhResult Result, InverseDetail? Detail) Fallback(Func<Complex, Complex> F, double x, double c, List<string> notes, string reason)
    {
        notes.Add($"Residue route not used: {reason} Falling back to the line integral.");
        var (numeric, detail) = MellinInverse.Invert(F, x, c);
        return (numeric with { Notes = [.. notes, .. numeric.Notes.Skip(1)] }, detail);
    }

    /// <summary>The inverse of a table transform at x on the line Re s = c, by the sum of residues, or by the line integral where the residue route cannot be shown.</summary>
    internal static MhResult Invert(Func<Complex, Complex> F, double x, double c)
    {
        var notes = new List<string> { MellinHankelCodes.MellinText, string.Create(CultureInfo.InvariantCulture, $"Inversion line Re s = {c:G6}.") };
        if (!(x > 0) || !double.IsFinite(x)) return MhResult.Refuse(MellinHankelCodes.Invalid, "x must be a positive number.", notes);
        if (!double.IsFinite(c)) return MhResult.Refuse(MellinHankelCodes.Invalid, "The inversion line c must be a finite real number.", notes);
        var match = Identify(F, c);
        if (match is null) return Fallback(F, x, c, notes, "F did not match the Gamma or Beta table families at eight sample points.").Result;
        notes.Add($"Table entry: F is the transform of {match.Name}, matched by sampling at eight points, not proved symbolically. Its strip is {match.Strip}.");
        if (!match.Strip.Contains(c))
            return MhResult.Refuse(MellinHankelCodes.OutsideStrip, $"The line Re s = {c:G6} is not inside the strip {match.Strip}, so the inverse there is not the table function.", notes);

        bool left;
        double y;
        if (match.Kind == GammaFamily.Gamma)
        {
            left = true;
            y = match.P * Math.Pow(x, match.Q);
            notes.Add("Closing to the left: the poles of Gamma((s + a)/q) at s = -a - q n are the only ones, and the series converges for every x > 0. There are no poles to the right, and Gamma grows there, so closing to the right would be wrong.");
        }
        else
        {
            var power = Math.Pow(x, match.Q);
            if (Math.Abs(Math.Log(power)) < 1e-9) return Fallback(F, x, c, notes, "x^q = 1 is the edge of the series' disc of convergence, where the arc does not shrink.").Result;
            left = power < 1;
            y = left ? power : 1 / power;
            notes.Add(left
                ? "Closing to the left because x^q < 1: the poles of Gamma(u) at s = -a - q n give a series in x^q with radius of convergence 1."
                : "Closing to the right because x^q > 1: the poles of Gamma(b - u) at s = q b - a + q n give a series in x^(-q) with radius of convergence 1, and the orientation is clockwise.");
        }

        var (decays, arcText) = ArcDecay(F, x, c, left, match);
        notes.Add($"Arc decay (Gamma decay by the reflection formula, checked on the actual F at radii that cross between poles, so no pole lies on the arc): {arcText}. A numerical check at three radii, labelled estimate.");
        if (!decays) return Fallback(F, x, c, notes, "the arc bound did not fall at all three radii.").Result;

        // Series: term_0 and the ratio between terms.
        double term;
        Func<int, double> ratio;
        string series;
        if (match.Kind == GammaFamily.Gamma)
        {
            term = match.C * Math.Pow(x, match.A);
            ratio = n => -y / (n + 1);
            series = string.Create(CultureInfo.InvariantCulture, $"f(x) = sum over n of the residue at s = -a - q n = {match.C:G6} x^{match.A:G6} sum_n (-{match.P:G6} x^{match.Q})^n / n!");
        }
        else
        {
            term = match.C * Math.Pow(x, left ? match.A : match.A - match.Q * match.B);
            var b = match.B;
            ratio = n => -(b + n) / (n + 1) * y;
            series = left
                ? string.Create(CultureInfo.InvariantCulture, $"f(x) = sum of residues at s = -a - q n = {match.C:G6} x^{match.A:G6} sum_n (-1)^n (b)_n / n! x^({match.Q} n), with b = {b:G6}")
                : string.Create(CultureInfo.InvariantCulture, $"f(x) = minus the sum of residues at s = q b - a + q n = {match.C:G6} x^{match.A - match.Q * match.B:G6} sum_n (-1)^n (b)_n / n! x^(-{match.Q} n), with b = {b:G6}");
        }
        double sum = 0, peak = 0, last = 0;
        var terms = 0;
        var converged = false;
        for (var n = 0; n < 20000; n++)
        {
            sum += term;
            peak = Math.Max(peak, Math.Abs(term));
            last = Math.Abs(term);
            terms = n + 1;
            if (n > 2 * Math.Abs(y) + 2 && last <= 1e-18 * Math.Max(Math.Abs(sum), 1e-300)) { converged = true; break; }
            if (n > 2 * Math.Abs(y) + 2 && last == 0) { converged = true; break; }
            term *= ratio(n);
            if (!double.IsFinite(term)) break;
        }
        notes.Add(series + ".");
        if (!converged || !double.IsFinite(sum)) return Fallback(F, x, c, notes, "the series did not converge to 1e-18 within 20000 terms.").Result;
        var rounding = 1.1e-16 * peak;
        if (rounding > 1e-10 * Math.Max(Math.Abs(sum), 1e-300))
            return Fallback(F, x, c, notes, string.Create(CultureInfo.InvariantCulture, $"the terms cancel (largest term {peak:G3}, sum {sum:G3}), which would cost the digits.")).Result;
        notes.Add(string.Create(CultureInfo.InvariantCulture, $"Summed {terms} terms; the last term is {last:G3} and the rounding error is about {rounding:G3}. Both are estimates."));
        notes.Add("Series label: this series converges where it is used, so it is not a formal or an asymptotic series; had it diverged, the sum would be asymptotic and the label estimate. The result is labelled estimate because the table match, the arc check and the term count are each estimates.");
        // The line integral is an independent check, never the returned value.
        var (line, _) = MellinInverse.Invert(F, x, c);
        if (!line.Refused)
            notes.Add(string.Create(CultureInfo.InvariantCulture, $"Cross-check: the line integral gives {line.Value.Real:G12}, which differs from the series by {Math.Abs(line.Value.Real - sum):G3} (its label: {line.Status.ToString().ToLowerInvariant()}). It is not used for the returned value."));
        notes.Add($"Not certified: {MellinHankelCodes.ProviderMissingIntervals}.");
        return new(sum, ApproximationStatus.Estimate, notes, null, null);
    }

    /// <summary>
    /// For a Gamma-family F, the inverse is C x^a G^{1,0}_{0,1}(p x^q | 0), since exp(-z) is that Meijer G function. This values it with the Meijer G provider, which
    /// works from its own Mellin-Barnes integral, and states the difference from the line integral. The value is not used for the returned result.
    /// </summary>
    internal static string? MeijerNote(Func<Complex, Complex> F, double x, double c, Complex lineValue)
    {
        var match = Identify(F, c);
        if (match is not { Kind: GammaFamily.Gamma } || !match.Strip.Contains(c)) return null;
        var z = match.P * Math.Pow(x, match.Q);
        if (!(z > 0) || !double.IsFinite(z)) return null;
        var g = MeijerG.Evaluate(1, 0, Array.Empty<Complex>(), [Complex.Zero], z);
        if (g.Refused) return $"Meijer G cross-check unavailable: {g.Code}.";
        var value = match.C * Math.Pow(x, match.A) * g.Value;
        var difference = Complex.Abs(value - lineValue);
        return string.Create(CultureInfo.InvariantCulture, $"Meijer G cross-check: F is the transform of {match.Name} = {match.C:G6} x^{match.A:G6} G^(1,0)_(0,1)({match.P:G6} x^{match.Q} | 0); the Meijer G provider gives {value.Real:G12}, which differs from the line integral by {difference:G3} (provider route: {g.Route}; its label: {g.Status.ToString().ToLowerInvariant()}). The Meijer value is not used for the returned result.");
    }
}
