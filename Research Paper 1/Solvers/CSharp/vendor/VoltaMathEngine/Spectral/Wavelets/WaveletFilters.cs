using System.Globalization;

namespace VoltaMathEngine.Spectral;

/// <summary>
/// One condition on a scaling filter, with the value found and the tolerance it was judged against. For a filter proved in exact arithmetic the value is
/// exactly zero and there is no tolerance.
/// </summary>
internal sealed record FilterCondition(string Label, double Deviation, double Tolerance, bool Holds, bool Exact);

/// <summary>The result of checking a scaling filter: its conditions, its wavelet filter and its vanishing moments.</summary>
internal sealed record FilterReport(
    double[] H, double[] G, IReadOnlyList<FilterCondition> Conditions, int VanishingMoments, int? FirstNonzeroMoment, double FirstNonzeroValue,
    bool Exact, (long P, long Q)[]? ExactNumerators, long ExactDenominator)
{
    internal bool Valid => Conditions.All(static c => c.Holds);
}

/// <summary>
/// A scaling filter h of an orthogonal wavelet is valid when Σhₖ = √2, Σhₖ² = 1 and Σₖ hₖh_(k+2m) = 0 for every m ≠ 0 with overlap. The wavelet filter is
/// gₖ = (−1)^k h_(L−1−k), and h has p vanishing moments when Σ(−1)^k k^j hₖ = 0 for j = 0 .. p − 1 and the sum for j = p is not zero.
/// The two named filters are held as exact numerators over d√2 with numerators in ℤ[√3], and their conditions are proved by integer arithmetic there; a
/// filter given as numbers is checked in floating point against a tolerance and never rescaled.
/// </summary>
internal static class WaveletFilters
{
    /// <summary>The absolute tolerance the three conditions are judged against for a filter given as numbers.</summary>
    internal const double Tolerance = 1e-12;

    /// <summary>The relative tolerance a vanishing-moment sum is judged against, relative to Σ|k^j hₖ|.</summary>
    internal const double MomentTolerance = 1e-10;

    internal const int MaximumLength = 64;

    internal const string SumLabel = "Σhₖ = √2";

    internal const string NormLabel = "Σhₖ² = 1";

    internal const string ShiftLabel = "Σₖ hₖh(k+2m) = 0 for every m ≠ 0";

    internal static readonly string[] NonOrthogonalPrefixes = ["bior", "rbio", "cdf", "jpeg", "spline"];

    /// <summary>Haar: h = (1, 1)/√2. Daubechies D4: h = (1 + √3, 3 + √3, 3 − √3, 1 − √3)/(4√2). Numerators are p + q√3.</summary>
    private static readonly Dictionary<string, ((long P, long Q)[] Numerators, long Denominator)> Named = new(StringComparer.Ordinal)
    {
        ["haar"] = ([(1, 0), (1, 0)], 1),
        ["db1"] = ([(1, 0), (1, 0)], 1),
        ["db2"] = ([(1, 1), (3, 1), (3, -1), (1, -1)], 4),
        ["d4"] = ([(1, 1), (3, 1), (3, -1), (1, -1)], 4),
    };

    internal static bool IsNonOrthogonalName(string name) => NonOrthogonalPrefixes.Any(prefix => name.StartsWith(prefix, StringComparison.Ordinal));

    internal static bool TryNamed(string name, out FilterReport report)
    {
        if (!Named.TryGetValue(name, out var table)) { report = null!; return false; }
        report = CheckExact(table.Numerators, table.Denominator);
        return true;
    }

    // ---- exact arithmetic in ℤ[√3] ---------------------------------------------------------------------------------------------------------------

    private static (long P, long Q) Multiply((long P, long Q) a, (long P, long Q) b) => (a.P * b.P + 3 * a.Q * b.Q, a.P * b.Q + a.Q * b.P);

    private static (long P, long Q) Add((long P, long Q) a, (long P, long Q) b) => (a.P + b.P, a.Q + b.Q);

    /// <summary>The numerator of √2·hₖ is aₖ/d, so Σh = √2 ⇔ Σa = 2d, Σh² = 1 ⇔ Σa² = 2d², and each shift sum is zero ⇔ Σ aₖa_(k+2m) = 0.</summary>
    private static FilterReport CheckExact((long P, long Q)[] a, long d)
    {
        var length = a.Length;
        var sum = (P: 0L, Q: 0L);
        var norm = (P: 0L, Q: 0L);
        foreach (var x in a) { sum = Add(sum, x); norm = Add(norm, Multiply(x, x)); }
        var conditions = new List<FilterCondition>
        {
            new(SumLabel, 0, 0, sum == (2 * d, 0), true),
            new(NormLabel, 0, 0, norm == (2 * d * d, 0), true),
        };
        var shiftsHold = true;
        for (var m = 1; 2 * m < length; m++)
        {
            var acc = (P: 0L, Q: 0L);
            for (var k = 0; k + 2 * m < length; k++) acc = Add(acc, Multiply(a[k], a[k + 2 * m]));
            if (acc != (0, 0)) shiftsHold = false;
        }
        conditions.Add(new(ShiftLabel, 0, 0, shiftsHold, true));
        var p = 0;
        int? first = null;
        var firstValue = 0.0;
        for (var j = 0; j < length; j++)
        {
            var moment = (P: 0L, Q: 0L);
            for (var k = 0; k < length; k++) moment = Add(moment, Multiply((((k & 1) == 0 ? 1L : -1L) * Pow(k, j), 0), a[k]));
            if (moment == (0, 0)) { p++; continue; }
            first = j;
            firstValue = (moment.P + moment.Q * Math.Sqrt(3)) / (d * Math.Sqrt(2));
            break;
        }
        var h = a.Select(x => (x.P + x.Q * Math.Sqrt(3)) / (d * Math.Sqrt(2))).ToArray();
        return new FilterReport(h, WaveletFilter(h), conditions, p, first, firstValue, true, a, d);
    }

    private static long Pow(int k, int j)
    {
        long value = 1;
        for (var i = 0; i < j; i++) value *= k;
        return value;
    }

    // ---- floating point --------------------------------------------------------------------------------------------------------------------------

    /// <summary>gₖ = (−1)^k h_(L−1−k).</summary>
    internal static double[] WaveletFilter(double[] h)
    {
        var length = h.Length;
        var g = new double[length];
        for (var k = 0; k < length; k++) g[k] = ((k & 1) == 0 ? 1 : -1) * h[length - 1 - k];
        return g;
    }

    /// <summary>Checks the three conditions with the tolerance and counts the vanishing moments, without changing h.</summary>
    internal static FilterReport Check(double[] h)
    {
        var length = h.Length;
        var sum = 0.0;
        var norm = 0.0;
        foreach (var x in h) { sum += x; norm += x * x; }
        var worstShift = 0.0;
        var worstM = 0;
        for (var m = 1; 2 * m < length; m++)
        {
            var acc = 0.0;
            for (var k = 0; k + 2 * m < length; k++) acc += h[k] * h[k + 2 * m];
            if (worstM == 0 || Math.Abs(acc) > Math.Abs(worstShift)) { worstShift = acc; worstM = m; }
        }
        var conditions = new List<FilterCondition>
        {
            new(SumLabel, sum - Math.Sqrt(2), Tolerance, Math.Abs(sum - Math.Sqrt(2)) <= Tolerance, false),
            new(NormLabel, norm - 1, Tolerance, Math.Abs(norm - 1) <= Tolerance, false),
            new(worstM == 0 ? ShiftLabel : $"{ShiftLabel} (largest at m = {worstM.ToString(CultureInfo.InvariantCulture)})", worstShift, Tolerance, Math.Abs(worstShift) <= Tolerance, false),
        };
        var p = 0;
        int? first = null;
        var firstValue = 0.0;
        for (var j = 0; j < length; j++)
        {
            double moment = 0, scale = 0;
            for (var k = 0; k < length; k++)
            {
                var term = Math.Pow(k, j) * h[k];
                moment += ((k & 1) == 0 ? 1 : -1) * term;
                scale += Math.Abs(term);
            }
            if (Math.Abs(moment) <= MomentTolerance * Math.Max(1, scale)) { p++; continue; }
            first = j;
            firstValue = moment;
            break;
        }
        return new FilterReport(h, WaveletFilter(h), conditions, p, first, firstValue, false, null, 0);
    }

    /// <summary>The filter as exact expression text, entry by entry, for a filter proved in exact arithmetic.</summary>
    internal static string[] ExactEntries(FilterReport report, bool wavelet)
    {
        var a = report.ExactNumerators!;
        var length = a.Length;
        var d = report.ExactDenominator;
        var texts = new string[length];
        for (var k = 0; k < length; k++)
        {
            var source = wavelet ? a[length - 1 - k] : a[k];
            var sign = wavelet && (k & 1) == 1 ? -1 : 1;
            var p = sign * source.P;
            var q = sign * source.Q;
            var numerator = q == 0
                ? p.ToString(CultureInfo.InvariantCulture)
                : p == 0 ? $"{q.ToString(CultureInfo.InvariantCulture)}*sqrt(3)"
                : $"{p.ToString(CultureInfo.InvariantCulture)}{(q < 0 ? "-" : "+")}{Math.Abs(q).ToString(CultureInfo.InvariantCulture)}*sqrt(3)";
            texts[k] = $"({numerator})/({(d == 1 ? "" : d.ToString(CultureInfo.InvariantCulture) + "*")}sqrt(2))";
        }
        return texts;
    }
}
