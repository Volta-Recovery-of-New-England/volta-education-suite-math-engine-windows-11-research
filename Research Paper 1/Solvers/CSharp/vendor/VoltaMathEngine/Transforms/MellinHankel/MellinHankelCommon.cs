using System.Globalization;
using System.Numerics;
using VoltaMathEngine.NumericalMethods.Approximation;

namespace VoltaMathEngine.Transforms.MellinHankel;

/// <summary>Codes this area refuses with, and the convention names it records in every result.</summary>
internal static class MellinHankelCodes
{
    internal const string UnverifiedHypothesis = "unverified-hypothesis";
    internal const string OutsideStrip = "invalid:outside-strip";
    internal const string EmptyStrip = "invalid:empty-strip";
    internal const string HankelHypothesis = "unsupported:hankel-inversion-hypothesis";
    internal const string Invalid = "unsupported:invalid-argument";
    internal const string NotAbsolutelyConvergent = "unverified-hypothesis:not-absolutely-convergent";
    internal const string ResourceLimited = "resource-limited:node-count";
    internal const string NonFinite = "unsupported:non-finite-value";
    internal const string ProviderMissingComplexBessel = "provider-missing:complex-argument-bessel";
    internal const string ProviderMissingIntervals = "provider-missing:rigorous-intervals";
    internal const string MidpointFlag = "flag:midpoint-at-jump";

    internal const string MellinConvention = "mellin-dlmf-1.14.32";
    internal const string HankelConvention = "hankel-r-dr";

    internal const string MellinText = "Convention mellin-dlmf-1.14.32: M[f](s) is the integral over x from 0 to infinity of x^(s-1) f(x) dx, on its fundamental strip; the inverse is (1/(2 pi i)) times the integral of x^(-s) F(s) ds along Re s = c inside the strip.";
    internal const string HankelText = "Convention hankel-r-dr: H_nu[f](k) is the integral over r from 0 to infinity of f(r) J_nu(k r) r dr, with no factor of 2 pi, and it is its own inverse. The form of DLMF 10.22.76, with kernel J_nu(x y) (x y)^(1/2) dx, is a different convention (hankel-dlmf-10.22.76), reached by f(r) -> sqrt(r) f(r).";
}

/// <summary>The open interval a &lt; Re s &lt; b on which a Mellin transform exists. The ends may be infinite.</summary>
internal readonly record struct Strip(double Lower, double Upper)
{
    internal bool IsEmpty => !(Lower < Upper);
    internal bool Contains(double sigma) => sigma > Lower && sigma < Upper;
    public override string ToString() => string.Create(CultureInfo.InvariantCulture, $"{End(Lower)} < Re s < {End(Upper)}");
    private static string End(double value) => double.IsPositiveInfinity(value) ? "infinity" : double.IsNegativeInfinity(value) ? "-infinity" : (value == 0 ? 0.0 : value).ToString("G6", CultureInfo.InvariantCulture);
}

/// <summary>What a transform computed: a value, the label it carries, the notes that explain it, or a refusal.</summary>
internal sealed record MhResult(Complex Value, ApproximationStatus Status, List<string> Notes, string? Refusal, string? Detail)
{
    internal bool Refused => Refusal is not null;
    internal static MhResult Refuse(string code, string detail, IEnumerable<string>? notes = null) => new(Complex.Zero, ApproximationStatus.Unverified, [.. notes ?? []], code, detail);
}

/// <summary>How a function behaves at one end of (0, infinity).</summary>
internal enum EndKind
{
    /// <summary>f behaves like x^exponent.</summary>
    Power,
    /// <summary>f is zero or goes to zero faster than any power.</summary>
    Vanishing,
    /// <summary>f grows faster than any power.</summary>
    Growing,
    /// <summary>The probes did not settle.</summary>
    Unknown,
}

internal static class EndBehaviour
{
    /// <summary>
    /// Reads the exponent e of f ~ x^e at 0 (<paramref name="atZero"/>) or at infinity from the logarithmic slope at widely spaced points. The slope must
    /// agree to 1e-3 at three scales; a slope that keeps changing (a logarithm, an oscillation) is reported as unknown. A value that is zero at a probe counts
    /// as vanishing faster than any power, which covers compact support and underflow; a value that is not finite counts as growing.
    /// </summary>
    internal static (EndKind Kind, double Exponent) Probe(Func<double, double> f, bool atZero)
    {
        double[] points = atZero ? [1e-6, 1e-9, 1e-12] : [1e6, 1e9, 1e12];
        var slopes = new List<double>();
        foreach (var x in points)
        {
            var low = Safe(f, x);
            var high = Safe(f, 2 * x);
            if (double.IsNaN(low) || double.IsNaN(high)) return (EndKind.Unknown, 0);
            if (double.IsInfinity(low) || double.IsInfinity(high)) return (EndKind.Growing, 0);
            if (low == 0 || high == 0) return (EndKind.Vanishing, 0);
            slopes.Add((Math.Log(Math.Abs(high)) - Math.Log(Math.Abs(low))) / Math.Log(2));
        }
        if (slopes.Max() - slopes.Min() < 1e-3) return (EndKind.Power, Snap(slopes[^1]));
        // Toward the end the slope grows without bound (exponential or faster behaviour); its sign decides decay or growth.
        var last = slopes[^1];
        if (Math.Abs(last) > 50 && Math.Abs(last) > 2 * Math.Abs(slopes[0]))
        {
            var decaying = atZero ? last < 0 : last < 0;
            // At 0 the probes run toward 0, so a slope of large positive size means f falls to zero as x falls (log f ~ e^(...)).
            if (atZero) decaying = last > 0;
            return (decaying ? EndKind.Vanishing : EndKind.Growing, 0);
        }
        return (EndKind.Unknown, 0);
    }

    private static double Safe(Func<double, double> f, double x)
    {
        try { return f(x); } catch (Exception e) when (e is ArithmeticException or InvalidOperationException) { return double.NaN; }
    }

    /// <summary>Rounds an exponent to the nearest twelfth when it is within 1e-5 of one, so that 0.4999999 reads as 1/2.</summary>
    private static double Snap(double e) => Math.Abs(e * 12 - Math.Round(e * 12)) < 1.2e-4 ? Math.Round(e * 12) / 12 : e;
}
