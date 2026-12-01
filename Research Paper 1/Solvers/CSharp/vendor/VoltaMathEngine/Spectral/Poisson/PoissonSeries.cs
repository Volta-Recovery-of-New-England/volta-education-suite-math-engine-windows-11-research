using System.Globalization;

namespace VoltaMathEngine.Spectral;

/// <summary>A sum of a series with the half-width of the tail estimate and how many terms were added.</summary>
internal readonly record struct SeriesValue(double Value, double HalfWidth, int Terms, string Tail);

/// <summary>
/// Adds the terms of a series whose general term is real, ordered from the middle outwards: head + Σ_{n≥1} pair(n). Terms are added in order with
/// compensated summation up to a checkpoint; if the last terms are already below 1e-17 of the sum, the tail is taken as a few times the last term.
/// Otherwise the terms are assumed to decay like C·n^(−p), p is read from the terms near N/4, N/2 and N, and the tail is bracketed by comparing the sum
/// with the integral of C·x^(−p) from N+1 and from N. The bracket is an estimate, not a bound: the decay law is fitted, not proven, so the status
/// of a result built from it is never better than an estimate.
/// </summary>
internal static class PoissonSeries
{
    private static readonly int[] Checkpoints = [64, 512, 4096, 32768, 262144];

    internal static SeriesValue Sum(double head, Func<int, double> pair, string side)
    {
        double sum = head, compensation = 0;
        var n = 0;
        foreach (var checkpoint in Checkpoints)
        {
            double scale = 0;
            while (n < checkpoint)
            {
                n++;
                var term = Term(pair, n, side);
                var y = term - compensation;
                var t = sum + y;
                compensation = (t - sum) - y;
                sum = t;
                if (n > checkpoint - 4) scale = Math.Max(scale, Math.Abs(term));
            }
            if (scale <= 1e-17 * Math.Max(1.0, Math.Abs(sum)))
                return new(sum, 4 * scale, n, string.Create(CultureInfo.InvariantCulture, $"the terms are below {scale:G3} by n = {n}, so the tail is taken as {4 * scale:G3}"));
        }
        // Slow decay: fit C n^(-p) at N, N/2 and N/4.
        var last = Checkpoints[^1];
        double Window(int at) { double m = 0; for (var k = 0; k < 4; k++) m = Math.Max(m, Math.Abs(Term(pair, at - k, side))); return m; }
        var sign = Math.Sign(Term(pair, last, side));
        for (var k = 0; k < 8; k++)
            foreach (var at in new[] { last - k, last / 2 - k, last / 4 - k })
                if (Math.Sign(Term(pair, at, side)) != sign && Term(pair, at, side) != 0)
                    throw new PoissonStop(SpectralCodes.ResourceLimited, $"the {side} sum did not settle within {last.ToString(CultureInfo.InvariantCulture)} terms: its terms still change sign, so its tail cannot be estimated.");
        double a1 = Window(last), a2 = Window(last / 2), a4 = Window(last / 4);
        if (!(a1 > 0 && a2 > 0 && a4 > 0))
            throw new PoissonStop(SpectralCodes.ResourceLimited, $"the {side} sum did not settle within {last.ToString(CultureInfo.InvariantCulture)} terms.");
        var p1 = Math.Log(a2 / a1) / Math.Log(2);
        var p2 = Math.Log(a4 / a2) / Math.Log(2);
        if (!(p1 > 1.05 && p2 > 1.05))
            throw new PoissonStop(SpectralCodes.ResourceLimited, $"the {side} sum did not settle within {last.ToString(CultureInfo.InvariantCulture)} terms: its terms fall like n^(−{Math.Min(p1, p2):G3}) at best, which does not converge fast enough to estimate a tail.");
        var lastTerm = Math.Abs(Term(pair, last, side));
        (double Low, double High) Bracket(double p)
        {
            var c = lastTerm * Math.Pow(last, p);
            return (c * Math.Pow(last + 1.0, 1 - p) / (p - 1), c * Math.Pow(last, 1 - p) / (p - 1));
        }
        var (lo1, hi1) = Bracket(p1);
        var (lo2, hi2) = Bracket(p2);
        var mid1 = (lo1 + hi1) / 2;
        var mid2 = (lo2 + hi2) / 2;
        var half = (hi1 - lo1) / 2 + Math.Abs(mid1 - mid2);
        return new(sum + sign * mid1, half, last,
            string.Create(CultureInfo.InvariantCulture, $"the terms fall like n^(−{p1:G4}); the tail was bracketed by comparison with the integral of C·x^(−p) fitted near n = {last}, giving {sign * mid1:G4} ± {half:G3} (an estimate, not a bound)"));
    }

    private static double Term(Func<int, double> pair, int n, string side)
    {
        var value = pair(n);
        if (!double.IsFinite(value)) throw new PoissonStop(SpectralCodes.NonFiniteValue, $"the {side} sum has a term that is not a finite number at n = {n.ToString(CultureInfo.InvariantCulture)}.");
        return value;
    }
}
