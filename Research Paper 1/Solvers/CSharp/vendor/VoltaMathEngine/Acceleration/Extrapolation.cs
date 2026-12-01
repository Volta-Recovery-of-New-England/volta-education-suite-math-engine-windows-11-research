using System.Collections.Immutable;
using System.Globalization;

namespace VoltaMathEngine.Acceleration;

/// <summary>The Romberg tableau for an integral, with the ratio test that decided whether the extrapolation is valid.</summary>
/// <param name="Value">The extrapolated value, or the finest trapezoid value when the extrapolation was refused.</param>
/// <param name="Trapezoid">The trapezoid values T(h), T(h/2), … for 1, 2, 4, … panels.</param>
/// <param name="Table">Row j holds R(j, 0), …, R(j, j).</param>
/// <param name="Ratio">(T(h) − T(h/2)) / (T(h/2) − T(h/4)) at the deepest triple above rounding level, or NaN when there was none.</param>
/// <param name="Accelerated">True when the ratio test passed and the value is the diagonal entry.</param>
/// <param name="Converged">True when two diagonal entries agreed to the tolerance.</param>
/// <param name="ErrorEstimate">The difference of the last two diagonal entries, or of the last two trapezoid values when refused.</param>
/// <param name="Refusal">The code when a value was not finite; null otherwise.</param>
public sealed record RombergResult(
    double Value,
    ImmutableArray<double> Trapezoid,
    ImmutableArray<ImmutableArray<double>> Table,
    double Ratio,
    bool Accelerated,
    bool Converged,
    double ErrorEstimate,
    string? Refusal,
    string Message);

/// <summary>Repeated Richardson extrapolation of a sequence with a declared error expansion.</summary>
/// <param name="Value">The last entry of the last column.</param>
/// <param name="Columns">Column k removes the first k declared error terms.</param>
/// <param name="ErrorEstimate">The difference of the last two entries of the last column with two or more entries, or NaN when no such column exists.</param>
public sealed record RichardsonResult(double Value, ImmutableArray<ImmutableArray<double>> Columns, double ErrorEstimate, string? Refusal, string Message);

/// <summary>
/// Richardson extrapolation and Romberg integration. Romberg takes the step ratio 2, so the tableau is R(j, k) = (4ᵏR(j, k−1) − R(j−1, k−1))/(4ᵏ − 1).
/// It is valid only when the trapezoid error has an expansion in even powers of h, which the ratio test checks against the data: the quotient
/// (T(h) − T(h/2))/(T(h/2) − T(h/4)) must be near 4. A singular endpoint (√x gives quotients near 2^1.5) or a periodic integrand (the trapezoid rule
/// converges faster than any power) fails the test, and then the trapezoid value is returned without extrapolation. Nothing here is certified.
/// </summary>
public static class Extrapolation
{
    /// <summary>The ratio test accepts quotients in [4 − RatioBand, 4 + RatioBand].</summary>
    public const double RatioBand = 0.4;

    /// <summary>The most halvings Romberg takes: 2^20 panels.</summary>
    public const int MaximumLevels = 20;

    /// <summary>
    /// The Romberg tableau for ∫ₐᵇ f. Levels are added until two diagonal entries agree to the relative tolerance, or until
    /// <paramref name="levels"/> halvings. At least four trapezoid values are computed, so the ratio test always has a triple.
    /// </summary>
    public static RombergResult Romberg(Func<double, double> f, double a, double b, int levels = MaximumLevels, double relativeTolerance = 1e-13)
    {
        ArgumentNullException.ThrowIfNull(f);
        if (!double.IsFinite(a) || !double.IsFinite(b) || a == b)
            return new(double.NaN, [], [], double.NaN, false, false, double.NaN, AccelerationCodes.InvalidArgument, "Romberg needs a finite interval of positive length.");
        levels = Math.Clamp(levels, 3, MaximumLevels);

        var trapezoid = new List<double>();
        var table = new List<double[]>();
        var h = b - a;
        var fa = f(a);
        var fb = f(b);
        if (!double.IsFinite(fa) || !double.IsFinite(fb))
            return new(double.NaN, [], [], double.NaN, false, false, double.NaN, AccelerationCodes.InvalidDomain,
                $"The integrand is not finite at {(double.IsFinite(fa) ? "b" : "a")}; Romberg needs a value at both ends. A tanh-sinh rule (quadrule with tanhsinh) handles an endpoint singularity.");
        var t = h * (fa + fb) / 2;
        trapezoid.Add(t);
        table.Add([t]);
        var converged = false;
        for (var j = 1; j <= levels; j++)
        {
            // T(h/2) = T(h)/2 + (h/2) Σ f at the new midpoints.
            var panels = 1 << (j - 1);
            var step = h / panels;
            var sum = 0.0;
            for (var i = 0; i < panels; i++)
            {
                var y = f(a + (i + 0.5) * step);
                if (!double.IsFinite(y))
                    return new(double.NaN, [.. trapezoid], Rows(table), double.NaN, false, false, double.NaN, AccelerationCodes.InvalidDomain,
                        $"The integrand is not finite at x = {G(a + (i + 0.5) * step)}.");
                sum += y;
            }
            t = trapezoid[^1] / 2 + step / 2 * sum;
            trapezoid.Add(t);
            var row = new double[j + 1];
            row[0] = t;
            for (var k = 1; k <= j; k++)
            {
                var four = Math.Pow(4, k);
                row[k] = (four * row[k - 1] - table[j - 1][k - 1]) / (four - 1);
            }
            table.Add(row);
            if (j >= 3)
            {
                var change = Math.Abs(row[j] - table[j - 1][j - 1]);
                if (change <= relativeTolerance * Math.Max(1, Math.Abs(row[j]))) { converged = true; break; }
            }
        }

        var ratio = DeepestRatio(trapezoid);
        var accelerated = double.IsFinite(ratio) && Math.Abs(ratio - 4) <= RatioBand;
        var last = table[^1];
        if (accelerated)
        {
            var estimate = Math.Abs(last[^1] - table[^2][^1]);
            return new(last[^1], [.. trapezoid], Rows(table), ratio, true, converged, estimate, null,
                converged ? "The diagonal entries agree to the tolerance." : "The level limit was reached before two diagonal entries agreed.");
        }
        var trapezoidChange = Math.Abs(trapezoid[^1] - trapezoid[^2]);
        if (double.IsNaN(ratio))
        {
            // Every difference is at rounding level: the trapezoid rule is already exact for this integrand to double precision.
            return new(trapezoid[^1], [.. trapezoid], Rows(table), ratio, false, true, trapezoidChange, null,
                "The trapezoid values agree to rounding level, so there is nothing to extrapolate; the trapezoid value is returned.");
        }
        return new(trapezoid[^1], [.. trapezoid], Rows(table), ratio, false, false, trapezoidChange, null,
            $"The ratio (T(h) − T(h/2))/(T(h/2) − T(h/4)) is {G(ratio)}, not near 4, so the trapezoid error has no expansion in h²; the trapezoid value with {(1 << (trapezoid.Count - 1)).ToString(CultureInfo.InvariantCulture)} panels is returned.");
    }

    /// <summary>The ratio at the deepest triple whose two differences are both above rounding level, or NaN when there is none.</summary>
    internal static double DeepestRatio(IReadOnlyList<double> t)
    {
        for (var j = t.Count - 1; j >= 2; j--)
        {
            var near = t[j - 1] - t[j];
            var far = t[j - 2] - t[j - 1];
            var floor = 1e3 * double.Epsilon + 64 * 2.220446049250313e-16 * Math.Max(Math.Abs(t[j]), 1e-300);
            if (Math.Abs(near) > floor && Math.Abs(far) > floor) return far / near;
        }
        return double.NaN;
    }

    /// <summary>
    /// Repeated Richardson extrapolation of A₀, A₁, … computed at steps h, h/t, h/t², …, under the declared expansion A(h) = A + Σ cₖ h^(pₖ). Column k
    /// removes the term h^(pₖ): A⁽ᵏ⁾ⱼ = (t^(pₖ) A⁽ᵏ⁻¹⁾ⱼ − A⁽ᵏ⁻¹⁾ⱼ₋₁)/(t^(pₖ) − 1). The expansion is the caller's and is not checked.
    /// </summary>
    public static RichardsonResult Richardson(IReadOnlyList<double> values, double ratio, IReadOnlyList<double> exponents)
    {
        if (values.Count < 2)
            return new(double.NaN, [], double.NaN, AccelerationCodes.InvalidArgument, "Richardson extrapolation needs at least two values.");
        if (!double.IsFinite(ratio) || ratio <= 1)
            return new(double.NaN, [], double.NaN, AccelerationCodes.InvalidArgument, "The step ratio must be a number greater than 1.");
        if (exponents.Count == 0 || exponents.Any(p => !double.IsFinite(p) || p <= 0))
            return new(double.NaN, [], double.NaN, AccelerationCodes.InvalidArgument, "The error exponents must be positive numbers.");
        if (values.Any(v => !double.IsFinite(v)))
            return new(double.NaN, [], double.NaN, AccelerationCodes.InvalidDomain, "Every value must be a finite number.");

        var columns = new List<double[]> { values.ToArray() };
        // One column per declared exponent. Repeating an exponent would not remove the next term, and guessing p + step would be an undeclared expansion.
        for (var k = 0; k < values.Count - 1; k++)
        {
            var p = exponents[k];
            var factor = Math.Pow(ratio, p);
            var previous = columns[^1];
            var next = new double[previous.Length - 1];
            for (var j = 0; j < next.Length; j++) next[j] = (factor * previous[j + 1] - previous[j]) / (factor - 1);
            columns.Add(next);
            if (k + 1 >= exponents.Count) break;
        }
        var lastColumn = columns[^1];
        var estimate = columns.Count >= 2 ? Math.Abs(columns[^1][^1] - columns[^2][^1]) : double.NaN;
        return new(lastColumn[^1], [.. columns.Select(c => c.ToImmutableArray())], estimate, null,
            $"{columns.Count - 1} error term{(columns.Count - 1 == 1 ? "" : "s")} removed under the declared expansion.");
    }

    private static ImmutableArray<ImmutableArray<double>> Rows(List<double[]> table) => [.. table.Select(r => r.ToImmutableArray())];

    private static string G(double value) => value.ToString("G6", CultureInfo.InvariantCulture);
}
