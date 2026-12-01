using System.Numerics;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Transforms.Laurent;

/// <summary>
/// The sampled Laurent expansion of a function about a centre on a circle |z − z₀| = ρ, by the trapezoid rule through a radix-2 FFT. The trapezoid sum with N nodes
/// returns ã_n = Σ_j a_(n+jN) ρ^(jN), the true coefficient plus aliased ones, so the node count is doubled until the change is small. The aliasing is also
/// estimated from the two tails of the Cauchy inequality with the maxima of |f| sampled on a smaller and a larger circle. Both figures are estimates: the
/// sampled maxima are not bounds, and whether the two extra circles lie inside the annulus is not verified. The status is therefore at best an estimate.
/// </summary>
internal static class LaurentSampling
{
    internal const int MaxNodes = 1 << 17;
    internal const double Tolerance = 1e-11;

    internal static void Fft(Complex[] a, bool inverse)
    {
        var n = a.Length;
        for (int i = 1, j = 0; i < n; i++)
        {
            var bit = n >> 1;
            for (; (j & bit) != 0; bit >>= 1) j ^= bit;
            j ^= bit;
            if (i < j) (a[i], a[j]) = (a[j], a[i]);
        }
        for (var length = 2; length <= n; length <<= 1)
        {
            var angle = 2 * Math.PI / length * (inverse ? 1 : -1);
            var step = Complex.FromPolarCoordinates(1, angle);
            for (var i = 0; i < n; i += length)
            {
                var w = Complex.One;
                for (var k = 0; k < length / 2; k++)
                {
                    var u = a[i + k];
                    var v = a[i + k + length / 2] * w;
                    a[i + k] = u + v;
                    a[i + k + length / 2] = u - v;
                    w = k % 32 == 31 ? Complex.FromPolarCoordinates(1, angle * (k + 1)) : w * step;
                }
            }
        }
    }

    private sealed record Pass(Complex[] Coefficients, double MaxAbs, bool Finite);

    private static Pass Transform(Func<Complex, Complex?> f, Complex centre, double rho, int nodes, int order)
    {
        var samples = new Complex[nodes];
        var max = 0.0;
        for (var k = 0; k < nodes; k++)
        {
            var angle = 2 * Math.PI * k / nodes;
            var value = f(centre + Complex.FromPolarCoordinates(rho, angle));
            if (value is not { } v || !double.IsFinite(v.Real) || !double.IsFinite(v.Imaginary)) return new([], 0, false);
            samples[k] = v;
            max = Math.Max(max, v.Magnitude);
        }
        Fft(samples, false);
        var result = new Complex[2 * order + 1];
        for (var n = -order; n <= order; n++)
        {
            var c = samples[((n % nodes) + nodes) % nodes] / nodes;
            result[n + order] = c / Complex.Pow(rho, n);
        }
        return new(result, max, true);
    }

    private static double SampledMax(Func<Complex, Complex?> f, Complex centre, double rho, int nodes)
    {
        var max = 0.0;
        for (var k = 0; k < nodes; k++)
            if (f(centre + Complex.FromPolarCoordinates(rho, 2 * Math.PI * (k + 0.5) / nodes)) is { } v && double.IsFinite(v.Magnitude)) max = Math.Max(max, v.Magnitude);
        return max;
    }

    // Changes are judged in the size a_n rho^n has on the circle, so rounding noise in a high power is not magnified by rho^(-n).
    private static bool ScaledConverged(double[] change, Complex[] coefficients, double rho, int order)
    {
        var scale = 1e-300;
        var worst = 0.0;
        for (var i = 0; i < coefficients.Length; i++)
        {
            var factor = Math.Pow(rho, i - order);
            scale = Math.Max(scale, coefficients[i].Magnitude * factor);
            worst = Math.Max(worst, change[i] * factor);
        }
        return worst <= Tolerance * scale;
    }

    internal static LaurentOutcome Expand(Func<Complex, Complex?> f, Complex centre, double rho, int order)
    {
        if (!(rho > 0) || !double.IsFinite(rho)) return LaurentOutcome.Refused("invalid:annulus-radius-not-positive");
        if (order < 0 || order > LaurentRational.MaxOrder) return LaurentOutcome.Refused($"resource-limited:order-above-{LaurentRational.MaxOrder}");
        var nodes = 64;
        while (nodes < 4 * (order + 1)) nodes <<= 1;
        var current = Transform(f, centre, rho, nodes, order);
        if (!current.Finite) return LaurentOutcome.Refused("invalid:annulus-contains-singularity (the function is not finite at a sample on the circle)");
        double[] change;
        Pass next;
        while (true)
        {
            next = Transform(f, centre, rho, nodes * 2, order);
            if (!next.Finite) return LaurentOutcome.Refused("invalid:annulus-contains-singularity (the function is not finite at a sample on the circle)");
            change = new double[current.Coefficients.Length];
            for (var i = 0; i < change.Length; i++) change[i] = (next.Coefficients[i] - current.Coefficients[i]).Magnitude;
            nodes *= 2;
            current = next;
            if (ScaledConverged(change, current.Coefficients, rho, order) || nodes >= MaxNodes) break;
        }
        var converged = ScaledConverged(change, current.Coefficients, rho, order);
        var rho1 = rho / 1.4;
        var rho2 = rho * 1.4;
        var m1 = SampledMax(f, centre, rho1, nodes / 2);
        var m2 = SampledMax(f, centre, rho2, nodes / 2);
        var r = rho / rho2;
        var s = rho1 / rho;
        var cauchy = new double[2 * order + 1];
        for (var n = -order; n <= order; n++)
            cauchy[n + order] = m2 * Math.Pow(rho2, -n) * Math.Pow(r, nodes) / (1 - Math.Pow(r, nodes)) + m1 * Math.Pow(rho1, -n) * Math.Pow(s, nodes) / (1 - Math.Pow(s, nodes));
        var status = converged ? ApproximationStatus.Estimate : ApproximationStatus.ResourceLimited;
        var series = new LaurentSeries(centre, null, Radius.Zero, Radius.Infinity, -order, order, current.Coefficients, null, status, "trapezoid-fft")
        {
            ObservedChange = change,
            CauchyEstimate = cauchy,
            Nodes = nodes,
        };
        series.Notes.Add($"Sampled on |z − z₀| = {rho:G6} with {nodes} nodes, doubled from {nodes / 2}. The observed change in each coefficient and the two-tail Cauchy figure are estimates, not bounds.");
        series.Notes.Add("The annulus that holds the circle is not known to the sampled route, so the inner and outer radii are not reported. Rerun on another radius to confirm the coefficients do not change.");
        if (!converged) series.Notes.Add($"The change between {nodes / 2} and {nodes} nodes did not fall below {Tolerance:G2} of the largest coefficient before the node limit.");
        return new(series, null);
    }

    /// <summary>
    /// Classification at the centre from sampled coefficients on two radii. The coefficients of a punctured disc are the same on every circle inside it, so a
    /// mismatch between the two radii means the disc is not free of other singularities at that size. Finitely many nonzero negative coefficients below a clear
    /// gap read as a pole; nonzero coefficients all the way to the lowest index read as an essential singularity. Both readings are estimates.
    /// </summary>
    /// <summary>Whether two sampled series agree, comparing a_n times rho^n so that large powers do not magnify rounding noise.</summary>
    internal static bool Consistent(LaurentSeries a, LaurentSeries b, double rhoA, double rhoB, bool negativeOnly)
    {
        var scale = 1e-300;
        for (var n = -a.High; n <= a.High; n++)
            scale = Math.Max(scale, Math.Max(a.Coefficient(n).Magnitude * Math.Pow(rhoA, n), b.Coefficient(n).Magnitude * Math.Pow(rhoB, n)));
        for (var n = -a.High; n <= (negativeOnly ? 0 : a.High); n++)
        {
            var x = a.Coefficient(n);
            var y = b.Coefficient(n);
            if ((x - y).Magnitude * Math.Pow(Math.Min(rhoA, rhoB), n) > 1e-6 * scale) return false;
        }
        return true;
    }

    internal static SingularityClass Classify(LaurentSeries wide, LaurentSeries narrow, double wideRadius)
    {
        var order = wide.High;
        var narrowRadius = wideRadius / 2;
        if (!Consistent(wide, narrow, wideRadius, narrowRadius, true)) return new(SingularityKind.Undetermined, 0, ApproximationStatus.Unverified, "The coefficients differ between the two radii, so the circles do not lie in one punctured disc around the centre.");
        // Compare each coefficient in its size on the circle, a_n times rho^n, so the noise floor is the same for every index.
        var scale = 1e-300;
        for (var n = -order; n <= order; n++) scale = Math.Max(scale, narrow.Coefficient(n).Magnitude * Math.Pow(narrowRadius, n));
        var threshold = 1e-10;
        var lowestNonzero = 0;
        for (var n = -order; n < 0; n++)
            if (narrow.Coefficient(n).Magnitude * Math.Pow(narrowRadius, n) > threshold * scale) { lowestNonzero = n; break; }
        if (lowestNonzero == 0)
            return new(SingularityKind.Regular, 0, ApproximationStatus.Estimate, "No negative power with a coefficient above the noise level. The point is regular, or removable if the function is undefined there.");
        // A pole of order m has no coefficient below -m, so the gap is to the lowest index tested.
        return lowestNonzero > -order + Math.Min(3, order / 4)
            ? new(SingularityKind.Pole, -lowestNonzero, ApproximationStatus.Estimate, $"Nonzero negative coefficients stop at index {lowestNonzero}; the {lowestNonzero - (-order)} lower indices tested are at the noise level.")
            : new(SingularityKind.Essential, 0, ApproximationStatus.Estimate, $"Negative coefficients stay above the noise level down to index {-order}, the lowest tested. This is the sampled signature of an essential singularity, not a proof; a pole of order above {order} would look the same.");
    }
}
