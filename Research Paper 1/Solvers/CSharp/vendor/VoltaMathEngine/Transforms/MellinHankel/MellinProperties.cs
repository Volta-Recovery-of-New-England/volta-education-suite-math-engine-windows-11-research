using System.Globalization;
using System.Numerics;
using VoltaMathEngine.NumericalMethods.Approximation;

namespace VoltaMathEngine.Transforms.MellinHankel;

/// <summary>
/// The operational rules of the Mellin transform (DLMF 1.14(iv)): multiplication by a power, dilation, differentiation and the convolution theorem. Each rule
/// takes F = M[f] from the table or from quadrature, moves its strip as the rule says, and carries the weaker label of the steps it used. The table match is by
/// sampling, so a table-based result is an estimate; exact would need every step exact, and none is.
/// </summary>
internal static class MellinProperties
{
    private static string Text(double v) => v.ToString("G6", CultureInfo.InvariantCulture);

    /// <summary>The fundamental strip of f, from the table or from its behaviour at the two ends.</summary>
    private static MhResult? ResolveStrip(Func<double, double> f, out Strip strip, List<string> notes)
    {
        if (MellinTransform.TryTable(f, out var entry))
        {
            strip = entry.Strip;
            notes.Add($"Table entry for f: {entry.Name}, matched by sampling at eight points, not proved symbolically. Fundamental strip of f: {strip}.");
            return null;
        }
        var refusal = MellinTransform.DeriveStrip(f, out strip, out var how);
        if (refusal is not null) return refusal with { Notes = [.. notes, .. refusal.Notes] };
        notes.Add($"Fundamental strip of f: {strip}, derived from the logarithmic slope of f ({how}); an estimate.");
        return null;
    }

    private static void Finish(List<string> notes, string direct)
    {
        notes.Add(direct);
        notes.Add("The label is the weakest of the steps used. A table match by sampling is an estimate, so the result cannot be exact.");
        notes.Add($"Not certified: {MellinHankelCodes.ProviderMissingIntervals}.");
    }

    /// <summary>The direct integral of g over the stated strip, reported as a difference from the rule's value. It is never used for the returned value.</summary>
    private static string DirectCheck(Func<double, double> g, Complex s, Strip strip, Complex ruleValue)
    {
        var direct = MellinTransform.Forward(g, s, strip);
        if (direct.Refused) return $"Direct check by quadrature of the transformed function could not run ({direct.Refusal}); the rule's value stands alone.";
        // The quadrature states its own error estimate in its notes; where that is not small against its value (an oscillating integrand that does not converge
        // absolutely, say) the comparison means nothing and is not made.
        var errorLine = direct.Notes.FirstOrDefault(static n => n.StartsWith("Error estimate ", StringComparison.Ordinal));
        if (errorLine is not null
            && double.TryParse(errorLine["Error estimate ".Length..].Split(' ', ',')[0], NumberStyles.Float, CultureInfo.InvariantCulture, out var error)
            && !(error <= 1e-6 * Math.Max(Complex.Abs(direct.Value), 1e-300)))
            return string.Create(CultureInfo.InvariantCulture, $"Direct check by quadrature is inconclusive: its own error estimate is {error:G3} against a value of size {Complex.Abs(direct.Value):G3}, so no comparison is made; the rule's value stands alone.");
        var difference = Complex.Abs(direct.Value - ruleValue);
        return string.Create(CultureInfo.InvariantCulture, $"Cross-check: quadrature of the transformed function directly gives {direct.Value.Real:G12} + {direct.Value.Imaginary:G12} i, which differs from the rule by {difference:G3}. The cross-check is not used for the returned value.");
    }

    /// <summary>M[x^a f](s) = F(s + a), on the strip of f moved by -a.</summary>
    internal static MhResult Shift(Func<double, double> f, double a, Complex s)
    {
        var notes = new List<string> { MellinHankelCodes.MellinText };
        if (!double.IsFinite(a)) return MhResult.Refuse(MellinHankelCodes.Invalid, "The exponent a must be a finite real number.", notes);
        if (ResolveStrip(f, out var strip, notes) is { } refusal) return refusal;
        var moved = new Strip(strip.Lower - a, strip.Upper - a);
        notes.Add($"Rule: M[x^a f](s) = F(s + a) with a = {Text(a)}; the strip moves by -a, from {strip} to {moved}.");
        if (moved.IsEmpty) return MhResult.Refuse(MellinHankelCodes.EmptyStrip, $"The shifted strip {moved} is empty.", notes);
        if (!moved.Contains(s.Real)) return MhResult.Refuse(MellinHankelCodes.OutsideStrip, $"Re s = {Text(s.Real)} is not inside the shifted strip {moved}.", notes);
        var inner = MellinTransform.Forward(f, s + a, null);
        if (inner.Refused) return inner with { Notes = [.. notes, .. inner.Notes.Skip(1)] };
        notes.AddRange(inner.Notes.Skip(1).Where(static n => !n.StartsWith("Not certified", StringComparison.Ordinal)));
        Finish(notes, DirectCheck(x => { var fx = f(x); return fx == 0 ? 0 : Math.Pow(x, a) * fx; }, s, moved, inner.Value));
        return new(inner.Value, inner.Status, notes, null, null);
    }

    /// <summary>M[f(lambda x)](s) = lambda^(-s) F(s) for lambda &gt; 0, on the same strip.</summary>
    internal static MhResult Scale(Func<double, double> f, double lambda, Complex s)
    {
        var notes = new List<string> { MellinHankelCodes.MellinText };
        if (!(lambda > 0) || !double.IsFinite(lambda)) return MhResult.Refuse(MellinHankelCodes.Invalid, "The scale lambda must be a positive finite number; for lambda < 0 the rule needs the transform of f on the negative axis.", notes);
        if (ResolveStrip(f, out var strip, notes) is { } refusal) return refusal;
        notes.Add($"Rule: M[f(lambda x)](s) = lambda^(-s) F(s) with lambda = {Text(lambda)}; the strip is unchanged: {strip}.");
        if (!strip.Contains(s.Real)) return MhResult.Refuse(MellinHankelCodes.OutsideStrip, $"Re s = {Text(s.Real)} is not inside the strip {strip}.", notes);
        var inner = MellinTransform.Forward(f, s, null);
        if (inner.Refused) return inner with { Notes = [.. notes, .. inner.Notes.Skip(1)] };
        notes.AddRange(inner.Notes.Skip(1).Where(static n => !n.StartsWith("Not certified", StringComparison.Ordinal)));
        var value = Complex.Exp(-s * Math.Log(lambda)) * inner.Value;
        Finish(notes, DirectCheck(x => f(lambda * x), s, strip, value));
        return new(value, inner.Status, notes, null, null);
    }

    /// <summary>
    /// M[f'](s) = -(s - 1) F(s - 1), on the strip of f moved by +1, provided x^(s-1) f(x) tends to 0 at 0 and at infinity. The boundary term is probed on
    /// decades of x; if it does not clearly vanish the call is refused as an unverified hypothesis rather than assumed.
    /// </summary>
    internal static MhResult Derivative(Func<double, double> f, Func<double, double> fPrime, Complex s)
    {
        var notes = new List<string> { MellinHankelCodes.MellinText };
        if (ResolveStrip(f, out var strip, notes) is { } refusal) return refusal;
        var moved = new Strip(strip.Lower + 1, strip.Upper + 1);
        notes.Add($"Rule: M[f'](s) = -(s - 1) F(s - 1); the strip moves by +1, from {strip} to {moved}. It assumes f is continuously differentiable on (0, infinity); that is not checked.");
        if (!moved.Contains(s.Real)) return MhResult.Refuse(MellinHankelCodes.OutsideStrip, $"Re s = {Text(s.Real)} is not inside the shifted strip {moved}.", notes);
        var sigma = s.Real;
        double Boundary(double x) => Math.Pow(x, sigma - 1) * f(x);
        var atZero = BoundaryVanishes(Boundary, true, out var zeroText);
        var atInfinity = BoundaryVanishes(Boundary, false, out var infinityText);
        notes.Add($"Boundary term x^(s-1) f(x) at Re s = {Text(sigma)}: at 0, {zeroText}; at infinity, {infinityText}.");
        if (!atZero || !atInfinity)
            return MhResult.Refuse(MellinHankelCodes.UnverifiedHypothesis, $"The boundary term x^(s-1) f(x) was not seen to vanish at {(atZero ? "" : "0")}{(!atZero && !atInfinity ? " and " : "")}{(atInfinity ? "" : "infinity")} for Re s = {Text(sigma)}, so integration by parts is not justified. The formula may still hold by analytic continuation, but this rule does not show it.", notes);
        var inner = MellinTransform.Forward(f, s - 1, null);
        if (inner.Refused) return inner with { Notes = [.. notes, .. inner.Notes.Skip(1)] };
        notes.AddRange(inner.Notes.Skip(1).Where(static n => !n.StartsWith("Not certified", StringComparison.Ordinal)));
        var value = -(s - 1) * inner.Value;
        // The boundary probe is itself an estimate, so the result is no stronger than that.
        var status = ApproximationStatuses.Weakest([inner.Status, ApproximationStatus.Estimate]);
        Finish(notes, DirectCheck(fPrime, s, moved, value));
        return new(value, status, notes, null, null);
    }

    /// <summary>
    /// Whether g(x) tends to 0 toward 0 (<paramref name="atZero"/>) or infinity, judged from the largest |g| on each of six decades, 1e6 to 1e12 from the end.
    /// It must be finite, fall by a factor of two or more across the range, and never rise by more than 20 percent from one decade to the next (an oscillation's
    /// envelope may wobble). A slow decay such as 1/ln x is therefore not accepted; it is not verified, which is the honest answer.
    /// </summary>
    private static bool BoundaryVanishes(Func<double, double> g, bool atZero, out string description)
    {
        var envelope = new double[6];
        for (var decade = 0; decade < 6; decade++)
        {
            var peak = 0.0;
            for (var j = 0; j < 24; j++)
            {
                var exponent = 6 + decade + j / 24.0 * 0.97;
                var x = Math.Pow(10, atZero ? -exponent : exponent);
                double value;
                try { value = g(x); } catch (Exception e) when (e is ArithmeticException or InvalidOperationException) { value = double.NaN; }
                if (!double.IsFinite(value)) { description = $"not finite near x = {x:G3}"; return false; }
                peak = Math.Max(peak, Math.Abs(value));
            }
            envelope[decade] = peak;
        }
        description = string.Create(CultureInfo.InvariantCulture, $"largest |value| per decade falls from {envelope[0]:G3} to {envelope[5]:G3}");
        if (envelope[5] == 0 || envelope[0] == 0) return true;
        for (var i = 1; i < 6; i++)
            if (envelope[i] > 1.2 * envelope[i - 1]) return false;
        return envelope[5] <= 0.5 * envelope[0];
    }

    /// <summary>(f *M g)(x) = integral of f(t) g(x/t) dt/t has transform F(s) G(s) on the intersection of the two strips.</summary>
    internal static MhResult Convolution(Func<double, double> f, Func<double, double> g, Complex s)
    {
        var notes = new List<string> { MellinHankelCodes.MellinText };
        var fNotes = new List<string>();
        if (ResolveStrip(f, out var fStrip, fNotes) is { } fRefusal) return fRefusal with { Notes = [.. notes, .. fNotes, .. fRefusal.Notes] };
        var gNotes = new List<string>();
        if (ResolveStrip(g, out var gStrip, gNotes) is { } gRefusal) return gRefusal with { Notes = [.. notes, .. gNotes, .. gRefusal.Notes] };
        notes.AddRange(fNotes.Select(static n => "f: " + n));
        notes.AddRange(gNotes.Select(static n => "g: " + n));
        var common = new Strip(Math.Max(fStrip.Lower, gStrip.Lower), Math.Min(fStrip.Upper, gStrip.Upper));
        notes.Add($"Rule: M[f *M g](s) = F(s) G(s) on the intersection of the strips, {fStrip} and {gStrip}, which is {(common.IsEmpty ? "empty" : common.ToString())}. The convolution is the integral of f(t) g(x/t) dt/t.");
        if (common.IsEmpty)
            return MhResult.Refuse(MellinHankelCodes.EmptyStrip, $"The strips {fStrip} and {gStrip} do not overlap, so the Mellin convolution has no transform by this theorem.", notes);
        if (!common.Contains(s.Real)) return MhResult.Refuse(MellinHankelCodes.OutsideStrip, $"Re s = {Text(s.Real)} is not inside the common strip {common}.", notes);
        var F = MellinTransform.Forward(f, s, null);
        if (F.Refused) return F with { Notes = [.. notes, .. F.Notes.Skip(1)] };
        var G = MellinTransform.Forward(g, s, null);
        if (G.Refused) return G with { Notes = [.. notes, .. G.Notes.Skip(1)] };
        var value = F.Value * G.Value;
        notes.Add(string.Create(CultureInfo.InvariantCulture, $"F(s) = {F.Value.Real:G12} + {F.Value.Imaginary:G12} i; G(s) = {G.Value.Real:G12} + {G.Value.Imaginary:G12} i. Both integrals converge absolutely on the common strip, which is what lets the order of integration be swapped."));
        notes.Add("The label is the weaker of the two transforms. A table match by sampling is an estimate, so the result cannot be exact.");
        notes.Add($"Not certified: {MellinHankelCodes.ProviderMissingIntervals}.");
        return new(value, ApproximationStatuses.Weakest([F.Status, G.Status]), notes, null, null);
    }
}
