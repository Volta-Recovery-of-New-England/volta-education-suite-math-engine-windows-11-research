using System.Numerics;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Transforms.Laurent;

/// <summary>An annulus boundary radius. The exact square is kept when the singularity moduli are exactly known; otherwise the value is a numerical figure.</summary>
internal readonly record struct Radius(double Value, Rational? SquareExact)
{
    internal static Radius Zero => new(0, Rational.Zero);
    internal static Radius Infinity => new(double.PositiveInfinity, null);
    internal bool IsInfinite => double.IsPositiveInfinity(Value);
    internal bool IsExact => IsInfinite || SquareExact is not null;
    public override string ToString() => IsInfinite ? "∞" : SquareExact is { } sq && sq.Denominator.IsOne && IsPerfectSquare(sq.Numerator, out var root) ? root.ToString()
        : SquareExact is { } sq2 ? $"sqrt({sq2})" : Value.ToString("G10", System.Globalization.CultureInfo.InvariantCulture) + " (numerical)";

    private static bool IsPerfectSquare(BigInteger n, out BigInteger root)
    {
        root = (BigInteger)Math.Sqrt((double)n);
        for (var d = -1; d <= 1; d++)
            if ((root + d) * (root + d) == n && root + d >= 0) { root += d; return true; }
        return false;
    }
}

internal enum SingularityKind { Regular, Removable, Pole, Essential, NotIsolated, Undetermined }

/// <summary>The class of the singularity at the centre. <see cref="Order"/> is the pole order (the most negative index is −Order) and 0 otherwise.</summary>
internal sealed record SingularityClass(SingularityKind Kind, int Order, ApproximationStatus Status, string Basis);

/// <summary>
/// A Laurent series f(z) = Σ aₙ (z − z₀)ⁿ with its centre and the open annulus r &lt; |z − z₀| &lt; R it is valid in. The annulus is part of the identity of the
/// expansion. Coefficients are available for the indices Low through High; the residue is a₋₁. An object at infinity is the object of f(1/z) at 0, flagged.
/// </summary>
internal sealed class LaurentSeries
{
    internal LaurentSeries(Complex centre, ComplexRational? exactCentre, Radius inner, Radius outer, int low, int high, IReadOnlyList<Complex> values,
        IReadOnlyList<ComplexRational>? exactValues, ApproximationStatus status, string route)
    {
        Centre = centre; ExactCentre = exactCentre; Inner = inner; Outer = outer; Low = low; High = high; Values = values; ExactValues = exactValues; Status = status; Route = route;
    }

    internal Complex Centre { get; }
    internal ComplexRational? ExactCentre { get; }
    internal bool AtInfinity { get; set; }
    internal Radius Inner { get; }
    internal Radius Outer { get; }
    internal int Low { get; }
    internal int High { get; }
    internal IReadOnlyList<Complex> Values { get; }
    internal IReadOnlyList<ComplexRational>? ExactValues { get; }
    internal ApproximationStatus Status { get; }
    internal string Route { get; }
    /// <summary>Per-coefficient error figures for a sampled series: the observed change when the node count doubled. Null for an exact series.</summary>
    internal IReadOnlyList<double>? ObservedChange { get; init; }
    /// <summary>Per-coefficient aliasing figures from the two-tail Cauchy estimate with sampled maxima. An estimate, not a bound.</summary>
    internal IReadOnlyList<double>? CauchyEstimate { get; init; }
    internal int Nodes { get; init; }
    internal SingularityClass? Class { get; set; }
    internal List<string> Notes { get; } = [];

    internal bool Has(int n) => n >= Low && n <= High;
    internal Complex Coefficient(int n) => Has(n) ? Values[n - Low] : throw new ArgumentOutOfRangeException(nameof(n), $"Index {n} is outside {Low}..{High}.");
    internal ComplexRational? ExactCoefficient(int n) => ExactValues is not null && Has(n) ? ExactValues[n - Low] : null;
    internal Complex Residue => Coefficient(-1);
    internal bool ContainsCentre => Inner.SquareExact == Rational.Zero || Inner.Value == 0;
}

/// <summary>Real-coefficient polynomial roots in floating point, by Durand–Kerner with a Newton polish. Used only where the exact machinery has no closed form.</summary>
internal static class PolynomialRootFinder
{
    internal static Complex[]? Roots(IReadOnlyList<double> coefficients, int iterationLimit = 2000)
    {
        var n = coefficients.Count - 1;
        if (n < 1) return [];
        var lead = coefficients[n];
        if (lead == 0 || !coefficients.All(double.IsFinite)) return null;
        var monic = coefficients.Select(c => c / lead).ToArray();
        var radius = 1 + monic.Take(n).Max(Math.Abs);
        var z = new Complex[n];
        for (var k = 0; k < n; k++) z[k] = Complex.FromPolarCoordinates(radius * 0.5 + 0.1, 2 * Math.PI * k / n + 0.4);
        for (var iteration = 0; iteration < iterationLimit; iteration++)
        {
            var change = 0.0;
            for (var k = 0; k < n; k++)
            {
                var value = Horner(monic, z[k]);
                var denominator = Complex.One;
                for (var j = 0; j < n; j++) if (j != k) denominator *= z[k] - z[j];
                if (denominator == Complex.Zero) { z[k] += 1e-8; continue; }
                var step = value / denominator;
                z[k] -= step;
                change = Math.Max(change, step.Magnitude / Math.Max(1, z[k].Magnitude));
            }
            if (change < 1e-15) break;
            if (iteration == iterationLimit - 1 && change > 1e-9) return null;
        }
        var derivative = Enumerable.Range(1, n).Select(i => monic[i] * i).ToArray();
        for (var k = 0; k < n; k++)
            for (var polish = 0; polish < 4; polish++)
            {
                var d = Horner(derivative, z[k]);
                if (d == Complex.Zero) break;
                var step = Horner(monic, z[k]) / d;
                if (!double.IsFinite(step.Real) || !double.IsFinite(step.Imaginary) || step.Magnitude > 1e-6 * Math.Max(1, z[k].Magnitude)) break;
                z[k] -= step;
            }
        return z;
    }

    internal static Complex Horner(IReadOnlyList<double> c, Complex z)
    {
        var r = Complex.Zero;
        for (var i = c.Count - 1; i >= 0; i--) r = r * z + c[i];
        return r;
    }
}
