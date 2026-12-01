using System.Numerics;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Transforms.Conformal;

/// <summary>
/// A conformal map between two named regions, with its formula, its inverse and its derivative. A map built here carries exact region
/// descriptions, so composition can check that the range of the first map lies inside the domain of the second instead of assuming it.
/// </summary>
internal sealed record ConformalMap(
    string Name,
    string Formula,
    Region Domain,
    Region Range,
    Func<Complex, Complex> Forward,
    Func<Complex, Complex> Inverse,
    Func<Complex, Complex> Derivative,
    Mat2? Matrix = null);

/// <summary>What checking a conformal map on sample points found. The checks are floating point, so the verdict is a numerical one.</summary>
internal sealed record ConformalCheck(bool Passed, int Points, double MinimumDerivative, double RoundTripError, int OutsideRange, string Message);

/// <summary>A refusal with a machine code, or a map.</summary>
internal sealed record ConformalMapResult(ConformalMap? Map, string? Refusal, string Message)
{
    internal bool IsRefused => Refusal is not null;
    internal static ConformalMapResult Ok(ConformalMap map) => new(map, null, "");
    internal static ConformalMapResult Refuse(string code, string message) => new(null, code, message);
}

/// <summary>Standard conformal maps, Möbius maps from three point pairs, composition, and checks.</summary>
internal static class ConformalMaps
{
    private static ComplexRational Gaussian(long re, long im = 0) => new(new Rational(re, 1), new Rational(im, 1));

    /// <summary>
    /// The Möbius map that sends the three distinct points z1, z2, z3 to w1, w2, w3, in exact arithmetic. A null point is the point at infinity.
    /// The matrix is found by composing the maps that send each triple to (0, 1, ∞).
    /// </summary>
    internal static ConformalMapResult MobiusFromPoints(ComplexRational?[] z, ComplexRational?[] w)
    {
        if (z.Length != 3 || w.Length != 3) return ConformalMapResult.Refuse("invalid:points", "Three source points and three image points are needed.");
        if (HasRepeat(z) || HasRepeat(w)) return ConformalMapResult.Refuse("invalid:points", "The three source points must be distinct and so must the three image points.");
        var m = StandardToZeroOneInfinity(w).Adjugate * StandardToZeroOneInfinity(z);
        return ConformalMapResult.Ok(FromMatrix("mobius", m, null, null));
    }

    private static bool HasRepeat(ComplexRational?[] points)
    {
        for (var i = 0; i < points.Length; i++)
            for (var j = i + 1; j < points.Length; j++)
                if ((points[i] is null && points[j] is null) || (points[i] is { } a && points[j] is { } b && a == b)) return true;
        return false;
    }

    private static Mat2 StandardToZeroOneInfinity(ComplexRational?[] p)
    {
        var one = Mat2.One;
        var zero = ComplexRational.Zero;
        if (p[0] is null) { var (z2, z3) = (p[1]!.Value, p[2]!.Value); return new(zero, z2 - z3, one, Mat2.Neg(z3)); }
        if (p[1] is null) { var (z1, z3) = (p[0]!.Value, p[2]!.Value); return new(one, Mat2.Neg(z1), one, Mat2.Neg(z3)); }
        if (p[2] is null) { var (z1, z2) = (p[0]!.Value, p[1]!.Value); return new(one, Mat2.Neg(z1), zero, z2 - z1); }
        var (a, b, c) = (p[0]!.Value, p[1]!.Value, p[2]!.Value);
        return new(b - c, Mat2.Neg(a * (b - c)), b - a, Mat2.Neg(c * (b - a)));
    }

    /// <summary>A Möbius map as a conformal map. Its domain and range are the whole sphere unless regions are given.</summary>
    internal static ConformalMap FromMatrix(string name, Mat2 m, Region? domain, Region? range)
    {
        var inverse = m.Adjugate;
        var det = Mat2.ToComplex(m.Determinant);
        var (a, b, c, d) = (Mat2.ToComplex(m.A), Mat2.ToComplex(m.B), Mat2.ToComplex(m.C), Mat2.ToComplex(m.D));
        return new(name, $"w = ({Mat2.Text(m.A)} z + {Mat2.Text(m.B)}) / ({Mat2.Text(m.C)} z + {Mat2.Text(m.D)})", domain ?? new WholeSphere(), range ?? new WholeSphere(),
            z => m.Apply(z), w => inverse.Apply(w), z => det / ((c * z + d) * (c * z + d)), m);
    }

    /// <summary>The upper half-plane onto the open unit disk, w = (z − i)/(z + i).</summary>
    internal static ConformalMap Cayley()
    {
        var m = new Mat2(Mat2.One, Mat2.Neg(Mat2.I), Mat2.One, Mat2.I);
        var unitDisk = HermitianRegion.Disk(ComplexRational.Zero, new Rational(1, 1));
        return FromMatrix("cayley", m, HermitianRegion.UpperHalfPlane, unitDisk) with { Name = "cayley" };
    }

    /// <summary>The open unit disk onto the upper half-plane, the inverse of <see cref="Cayley"/>.</summary>
    internal static ConformalMap CayleyInverse()
    {
        var c = Cayley();
        return c.Matrix is { } m
            ? FromMatrix("cayley-inverse", m.Adjugate, c.Range, c.Domain)
            : throw new InvalidOperationException();
    }

    /// <summary>The strip a·π &lt; Im z &lt; b·π onto the sector a·π &lt; arg w &lt; b·π by w = e^z, where b − a ≤ 2.</summary>
    internal static ConformalMapResult Exponential(Rational low, Rational high)
    {
        if (!(high > low) || high - low > new Rational(2, 1)) return ConformalMapResult.Refuse("invalid:strip", "The strip must have 0 < b - a <= 2 so that exp is one-to-one on it.");
        return ConformalMapResult.Ok(new("exp", "w = exp(z)", new StripRegion(low, high), new SectorRegion(low, high), Complex.Exp, Complex.Log, Complex.Exp));
    }

    /// <summary>The sector a·π &lt; arg z &lt; b·π onto the strip a·π &lt; Im w &lt; b·π by the principal logarithm, with the sector inside one turn.</summary>
    internal static ConformalMapResult Logarithm(Rational low, Rational high)
    {
        if (!(high > low) || high - low > new Rational(2, 1)) return ConformalMapResult.Refuse("invalid:sector", "The sector must have 0 < b - a <= 2.");
        var lowAngle = low.ToDouble() * Math.PI;
        // Log takes arguments in (-π, π]; shift by whole turns so the chosen sector's own angles are reported.
        var turns = Math.Round(((lowAngle + (double)(high - low).Numerator / (double)(high - low).Denominator * Math.PI / 2) / (2 * Math.PI)));
        Complex Log(Complex z) { var l = Complex.Log(z); return new(l.Real, l.Imaginary + 2 * Math.PI * turns); }
        return ConformalMapResult.Ok(new("log", "w = log(z)", new SectorRegion(low, high), new StripRegion(low, high), Log, Complex.Exp, z => 1 / z));
    }

    /// <summary>The sector a·π &lt; arg z &lt; b·π onto the sector p·a·π &lt; arg w &lt; p·b·π by w = z^p, one-to-one when p·(b − a) ≤ 2.</summary>
    internal static ConformalMapResult Power(Rational p, Rational low, Rational high)
    {
        if (!(p > Rational.Zero)) return ConformalMapResult.Refuse("invalid:exponent", "The exponent must be positive.");
        if (!(high > low) || high - low > new Rational(2, 1)) return ConformalMapResult.Refuse("invalid:sector", "The sector must have 0 < b - a <= 2.");
        if (p * (high - low) > new Rational(2, 1)) return ConformalMapResult.Refuse("unsupported:not-one-to-one", "The image sector would be wider than a full turn, so the power map is not one-to-one on this sector.");
        var q = p.ToDouble();
        var lowAngle = low.ToDouble() * Math.PI;
        var width = (double)(high - low).Numerator / (double)(high - low).Denominator * Math.PI;
        var mid = lowAngle + width / 2;
        Complex Pow(Complex z) => Complex.FromPolarCoordinates(Math.Pow(z.Magnitude, q), q * Angle(z, mid));
        Complex Root(Complex w) => Complex.FromPolarCoordinates(Math.Pow(w.Magnitude, 1 / q), Angle(w, q * mid) / q);
        return ConformalMapResult.Ok(new("power", $"w = z^({Frac(p)})", new SectorRegion(low, high), new SectorRegion(p * low, p * high), Pow, Root, z => q * Pow(z) / z));
    }

    /// <summary>The argument of z taken in (centre − π, centre + π].</summary>
    private static double Angle(Complex z, double centre)
    {
        var theta = Math.Atan2(z.Imaginary, z.Real);
        return theta + 2 * Math.PI * Math.Round((centre - theta) / (2 * Math.PI));
    }

    /// <summary>The Joukowski map w = z + 1/z from the exterior of the unit disk onto the plane with the slit [−2, 2] removed.</summary>
    internal static ConformalMap Joukowski()
    {
        var exterior = new HermitianRegion(new(Mat2.Neg(Mat2.One), ComplexRational.Zero, ComplexRational.Zero, Gaussian(1)));
        Complex Inverse(Complex w)
        {
            var root = Complex.Sqrt(w * w - 4);
            var a = (w + root) / 2;
            var b = (w - root) / 2;
            return a.Magnitude >= b.Magnitude ? a : b;
        }
        return new("joukowski", "w = z + 1/z", exterior, new SlitPlaneRegion(new Rational(2, 1)), z => z + 1 / z, Inverse, z => 1 - 1 / (z * z));
    }

    /// <summary>The upper half-plane onto the first quadrant by w = sqrt(z); the second map in a chain shows composition of power and Möbius maps.</summary>
    internal static ConformalMap Named(string name) => NamedResult(name).Map ?? throw new ArgumentException($"Unknown map {name}.");

    internal static ConformalMapResult NamedResult(string name) => name switch
    {
        "cayley" => ConformalMapResult.Ok(Cayley()),
        "cayleyinv" => ConformalMapResult.Ok(CayleyInverse()),
        "joukowski" => ConformalMapResult.Ok(Joukowski()),
        "expstrip" => Exponential(Rational.Zero, Rational.One),
        "logupper" => Logarithm(Rational.Zero, Rational.One),
        "sqrtupper" => Power(new Rational(1, 2), Rational.Zero, Rational.One),
        "squarequad" => Power(new Rational(2, 1), Rational.Zero, new Rational(1, 2)),
        _ => ConformalMapResult.Refuse("unsupported:map", $"The map '{name}' is not one of cayley, cayleyinv, joukowski, expstrip, logupper, sqrtupper, squarequad."),
    };

    /// <summary>
    /// The map that applies <paramref name="first"/> and then <paramref name="second"/>. It is accepted only when the range of the first is provably inside
    /// the domain of the second: the two regions are the same set, or the range sector or strip lies inside the domain sector or strip. Otherwise it is
    /// refused rather than composed on a guess.
    /// </summary>
    internal static ConformalMapResult Compose(ConformalMap first, ConformalMap second)
    {
        if (!Contained(first.Range, second.Domain))
            return ConformalMapResult.Refuse("unsupported:domain-containment",
                $"The range of the first map is {first.Range.Description}, which is not shown to lie inside the domain of the second map, {second.Domain.Description}.");
        var matrix = first.Matrix is { } a && second.Matrix is { } b ? b * a : (Mat2?)null;
        return ConformalMapResult.Ok(new($"{second.Name} after {first.Name}", $"{second.Formula} applied to ({first.Formula})", first.Domain, second.Range,
            z => second.Forward(first.Forward(z)), w => first.Inverse(second.Inverse(w)), z => second.Derivative(first.Forward(z)) * first.Derivative(z), matrix));
    }

    private static bool Contained(Region inner, Region outer)
    {
        if (outer is WholeSphere) return true;
        if (inner.SameSetAs(outer)) return true;
        if (inner is HermitianRegion hi && hi.AsSector() is { } si) inner = si;
        if (outer is HermitianRegion ho && ho.AsSector() is { } so) outer = so;
        return (inner, outer) switch
        {
            (SectorRegion s, SectorRegion t) => s.Low >= t.Low && s.High <= t.High,
            (StripRegion s, StripRegion t) => s.Low >= t.Low && s.High <= t.High,
            _ => false,
        };
    }

    /// <summary>Checks a map on sample points of its domain: the derivative is nonzero, the points land in the range, and the inverse returns them.</summary>
    internal static ConformalCheck Check(ConformalMap map)
    {
        var points = map.Domain.Sample();
        var minimum = double.PositiveInfinity;
        var worst = 0.0;
        var outside = 0;
        foreach (var z in points)
        {
            var w = map.Forward(z);
            var derivative = map.Derivative(z);
            minimum = Math.Min(minimum, derivative.Magnitude);
            if (double.IsFinite(w.Real) && double.IsFinite(w.Imaginary) && !map.Range.Contains(w)) outside++;
            var back = map.Inverse(w);
            if (double.IsFinite(back.Real) && double.IsFinite(back.Imaginary)) worst = Math.Max(worst, (back - z).Magnitude / (1 + z.Magnitude));
        }
        var passed = points.Count > 0 && minimum > 0 && outside == 0 && worst < 1e-9;
        return new(passed, points.Count, minimum, worst, outside,
            $"{points.Count} sample points in {map.Domain.Description}: smallest |f'| {minimum:G4}, {outside} landed outside {map.Range.Description}, largest round-trip error {worst:G3}.");
    }

    private static string Frac(Rational r) => r.Denominator.IsOne ? r.Numerator.ToString() : $"{r.Numerator}/{r.Denominator}";
}

/// <summary>The whole Riemann sphere, the domain and range of a general Möbius map.</summary>
internal sealed class WholeSphere : Region
{
    internal override string Description => "the whole Riemann sphere";
    internal override bool Contains(Complex z) => true;
    internal override IReadOnlyList<Complex> Sample() => [new(0.3, 0.2), new(-1.4, 2.1), new(2.7, -0.9), new(-0.6, -1.8), new(5, 0.5), new(0.1, 7)];
    protected override bool Equal(Region other) => other is WholeSphere;
}
