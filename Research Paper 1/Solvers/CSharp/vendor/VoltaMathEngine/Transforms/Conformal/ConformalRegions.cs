using System.Globalization;
using System.Numerics;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Transforms.Conformal;

/// <summary>A 2 × 2 matrix with exact Gaussian-rational entries, acting on the Riemann sphere as a Möbius map (a z + b) / (c z + d).</summary>
internal readonly record struct Mat2(ComplexRational A, ComplexRational B, ComplexRational C, ComplexRational D)
{
    internal ComplexRational Determinant => A * D - B * C;

    /// <summary>The adjugate, which is the inverse up to the scalar factor of the determinant.</summary>
    internal Mat2 Adjugate => new(D, Neg(B), Neg(C), A);

    internal Mat2 ConjugateTranspose => new(Conj(A), Conj(C), Conj(B), Conj(D));

    public static Mat2 operator *(Mat2 x, Mat2 y) => new(x.A * y.A + x.B * y.C, x.A * y.B + x.B * y.D, x.C * y.A + x.D * y.C, x.C * y.B + x.D * y.D);

    internal static ComplexRational Neg(ComplexRational c) => new(-c.Re, -c.Im);

    internal static ComplexRational Conj(ComplexRational c) => new(c.Re, -c.Im);

    internal static ComplexRational I => new(Rational.Zero, Rational.One);

    internal static ComplexRational One => ComplexRational.Real(Rational.One);

    internal static Complex ToComplex(ComplexRational c) => new(c.Re.ToDouble(), c.Im.ToDouble());

    internal Complex Apply(Complex z)
    {
        var (a, b, c, d) = (ToComplex(A), ToComplex(B), ToComplex(C), ToComplex(D));
        if (double.IsInfinity(z.Real) || double.IsInfinity(z.Imaginary)) return c == Complex.Zero ? new(double.PositiveInfinity, 0) : a / c;
        var denominator = c * z + d;
        return denominator == Complex.Zero ? new(double.PositiveInfinity, 0) : (a * z + b) / denominator;
    }

    internal static string Text(ComplexRational c)
    {
        static string R(Rational r) => r.Denominator.IsOne ? r.Numerator.ToString(CultureInfo.InvariantCulture) : $"{r.Numerator}/{r.Denominator}";
        if (c.Im == Rational.Zero) return R(c.Re);
        if (c.Re == Rational.Zero) return c.Im == Rational.One ? "i" : $"{R(c.Im)}i";
        return $"({R(c.Re)}{(c.Im < Rational.Zero ? "-" : "+")}{R(c.Im < Rational.Zero ? -c.Im : c.Im)}i)";
    }

    public override string ToString() => $"[[{Text(A)}, {Text(B)}], [{Text(C)}, {Text(D)}]]";
}

/// <summary>An open subset of the extended complex plane that a conformal map is defined on or onto.</summary>
internal abstract class Region
{
    internal abstract string Description { get; }

    /// <summary>True when the finite point is inside the open region.</summary>
    internal abstract bool Contains(Complex z);

    /// <summary>Points inside the region, spread over it, for checks.</summary>
    internal abstract IReadOnlyList<Complex> Sample();

    /// <summary>True when the two descriptions are the same set; false when they differ or cannot be compared.</summary>
    internal bool SameSetAs(Region other) => Canonical(this).Equal(Canonical(other));

    protected abstract bool Equal(Region other);

    private static Region Canonical(Region r) => r is HermitianRegion h && h.AsSector() is { } s ? s : r;
}

/// <summary>
/// The set {z : A|z|² + B z̄ + B̄ z + D &lt; 0} on the Riemann sphere, given by the exact Hermitian matrix [[A, B], [B̄, D]]. It is an open disk, the exterior of a
/// disk (with the point at infinity) or an open half-plane, and a Möbius map takes it to another such set by a congruence of the matrix.
/// </summary>
internal sealed class HermitianRegion : Region
{
    internal HermitianRegion(Mat2 form)
    {
        if (form.A.Im != Rational.Zero || form.D.Im != Rational.Zero || form.C != Mat2.Conj(form.B)) throw new ArgumentException("The form must be Hermitian.");
        Form = form;
    }

    internal Mat2 Form { get; }
    private Rational A => Form.A.Re;
    private ComplexRational B => Form.B;
    private Rational D => Form.D.Re;

    internal static HermitianRegion Disk(ComplexRational centre, Rational radiusSquared)
        => new(new(Mat2.One, Mat2.Neg(centre), Mat2.Neg(Mat2.Conj(centre)), ComplexRational.Real(centre.NormSquared - radiusSquared)));

    internal static HermitianRegion UpperHalfPlane => new(new(ComplexRational.Zero, new(Rational.Zero, new(-1, 2)), new(Rational.Zero, new(1, 2)), ComplexRational.Zero));

    /// <summary>The image of this region under the Möbius map with matrix <paramref name="m"/>.</summary>
    internal HermitianRegion Push(Mat2 m) => Pull(m.Adjugate);

    /// <summary>The set of points that the Möbius map with matrix <paramref name="m"/> sends into this region.</summary>
    internal HermitianRegion Pull(Mat2 m) => new(m.ConjugateTranspose * Form * m);

    internal double Value(Complex z)
    {
        var a = A.ToDouble();
        var d = D.ToDouble();
        var b = Mat2.ToComplex(B);
        return a * (z.Real * z.Real + z.Imaginary * z.Imaginary) + 2 * (Complex.Conjugate(b) * z).Real + d;
    }

    internal override bool Contains(Complex z) => Value(z) < 0;

    internal override string Description
    {
        get
        {
            if (A == Rational.Zero)
                return B == ComplexRational.Zero ? "empty or the whole plane" : $"the open half-plane {Rational2(2 * 1)}Re(({Mat2.Text(Mat2.Conj(B))}) z) + ({Text(D)}) < 0";
            var centre = new ComplexRational(-B.Re / A, -B.Im / A);
            var radiusSquared = centre.NormSquared - D / A;
            var circle = $"centre {Mat2.Text(centre)} and radius squared {Text(radiusSquared)}";
            if (radiusSquared <= Rational.Zero) return "empty";
            return A > Rational.Zero ? $"the open disk with {circle}" : $"the exterior of the disk with {circle}, with the point at infinity";
        }
    }

    private static string Rational2(int n) => n.ToString(CultureInfo.InvariantCulture);

    private static string Text(Rational r) => r.Denominator.IsOne ? r.Numerator.ToString(CultureInfo.InvariantCulture) : $"{r.Numerator}/{r.Denominator}";

    /// <summary>A half-plane through the origin whose edge is along the real or imaginary axis, as the equivalent sector; otherwise null.</summary>
    internal SectorRegion? AsSector()
    {
        if (A != Rational.Zero || D != Rational.Zero || B == ComplexRational.Zero) return null;
        // Re(conj(B) z) < 0 is the half-plane whose outward normal is B.
        if (B.Im == Rational.Zero) return B.Re > Rational.Zero ? new(new(1, 2), new(3, 2)) : new(new(-1, 2), new(1, 2));
        if (B.Re == Rational.Zero) return B.Im > Rational.Zero ? new(Rational.One, new(2, 1)) : new(Rational.Zero, Rational.One);
        return null;
    }

    protected override bool Equal(Region other)
    {
        if (other is not HermitianRegion h) return false;
        // Equal as sets exactly when the matrices are positive multiples of each other.
        var x = new[] { Form.A, Form.B, Form.C, Form.D };
        var y = new[] { h.Form.A, h.Form.B, h.Form.C, h.Form.D };
        Rational? factor = null;
        for (var k = 0; k < 4; k++)
        {
            if (x[k] == ComplexRational.Zero || y[k] == ComplexRational.Zero)
            {
                if (x[k] != y[k]) return false;
                continue;
            }
            ComplexRational ratio;
            try { ratio = x[k] / y[k]; } catch (DivideByZeroException) { return false; }
            if (ratio.Im != Rational.Zero || ratio.Re <= Rational.Zero) return false;
            if (factor is { } f && f != ratio.Re) return false;
            factor = ratio.Re;
        }
        return factor is not null;
    }

    internal override IReadOnlyList<Complex> Sample()
    {
        var points = new List<Complex>();
        var a = A.ToDouble();
        var d = D.ToDouble();
        var b = Mat2.ToComplex(B);
        if (a == 0)
        {
            // Half-plane 2 Re(conj(b) z) + d < 0: start on the edge and move along the inward normal.
            var normal = -b / Complex.Abs(b);
            var edge = -d / (2 * Complex.Abs(b)) * (b / Complex.Abs(b));
            var tangent = Complex.ImaginaryOne * normal;
            foreach (var t in new[] { 0.1, 1.0, 5.0 })
                foreach (var s in new[] { -3.0, 0.0, 2.0 }) points.Add(edge + t * normal + s * tangent);
            return points;
        }
        var centre = -b / a;
        var rho = Math.Sqrt(Math.Max(0, (b * Complex.Conjugate(b)).Real / (a * a) - d / a));
        foreach (var fraction in new[] { 0.0, 0.5, 0.9 })
            for (var k = 0; k < 4; k++)
            {
                var angle = 0.3 + k * Math.PI / 2;
                points.Add(a > 0 ? centre + fraction * rho * Complex.FromPolarCoordinates(1, angle) : centre + (1.1 + 4 * fraction) * rho * Complex.FromPolarCoordinates(1, angle));
            }
        return points;
    }
}

/// <summary>The strip a·π &lt; Im z &lt; b·π, with a and b rational multiples of π given by their coefficients.</summary>
internal sealed class StripRegion(Rational low, Rational high) : Region
{
    internal Rational Low { get; } = low;
    internal Rational High { get; } = high;
    private double L => Low.ToDouble() * Math.PI;
    private double H => High.ToDouble() * Math.PI;
    internal override string Description => $"the strip {Text(Low)}π < Im z < {Text(High)}π";
    internal override bool Contains(Complex z) => z.Imaginary > L && z.Imaginary < H;
    internal override IReadOnlyList<Complex> Sample()
        => [.. new[] { -3.0, 0.0, 0.7, 4.0 }.SelectMany(x => new[] { 0.1, 0.5, 0.9 }.Select(t => new Complex(x, L + t * (H - L))))];
    protected override bool Equal(Region other) => other is StripRegion s && s.Low == Low && s.High == High;
    internal static string Text(Rational r) => r.Denominator.IsOne ? r.Numerator.ToString(CultureInfo.InvariantCulture) : $"({r.Numerator}/{r.Denominator})";
}

/// <summary>The open sector a·π &lt; arg z &lt; b·π with 0 &lt; b − a ≤ 2; a width of 2 is the plane cut along a ray.</summary>
internal sealed class SectorRegion(Rational low, Rational high) : Region
{
    internal Rational Low { get; } = low;
    internal Rational High { get; } = high;
    private double L => Low.ToDouble() * Math.PI;
    private double H => High.ToDouble() * Math.PI;
    internal override string Description => (High - Low) == new Rational(2, 1)
        ? $"the plane cut along the ray arg z = {StripRegion.Text(Low)}π"
        : $"the sector {StripRegion.Text(Low)}π < arg z < {StripRegion.Text(High)}π";
    internal override bool Contains(Complex z)
    {
        if (z == Complex.Zero) return false;
        var theta = Math.Atan2(z.Imaginary, z.Real);
        for (var k = -3; k <= 3; k++)
        {
            var t = theta + 2 * Math.PI * k;
            if (t > L && t < H) return true;
        }
        return false;
    }
    internal override IReadOnlyList<Complex> Sample()
        => [.. new[] { 0.3, 1.0, 3.0 }.SelectMany(r => new[] { 0.1, 0.5, 0.9 }.Select(t => Complex.FromPolarCoordinates(r, L + t * (H - L))))];
    protected override bool Equal(Region other) => other is SectorRegion s && s.Low == Low && s.High == High;
}

/// <summary>The plane with the segment [−c, c] of the real axis removed, which is the range of the Joukowski map for c = 2.</summary>
internal sealed class SlitPlaneRegion(Rational halfLength) : Region
{
    internal Rational HalfLength { get; } = halfLength;
    private double C => HalfLength.ToDouble();
    internal override string Description => $"the plane with the slit [-{StripRegion.Text(HalfLength)}, {StripRegion.Text(HalfLength)}] removed, with the point at infinity";
    internal override bool Contains(Complex z) => !(z.Imaginary == 0 && Math.Abs(z.Real) <= C);
    internal override IReadOnlyList<Complex> Sample()
        => [new(0, 0.5), new(0, -0.5), new(3, 0), new(-3, 0), new(2, 2), new(-1, -0.2), new(0.5, 0.05), new(C + 0.5, 0), new(-C - 0.5, 0.01), new(0, 10)];
    protected override bool Equal(Region other) => other is SlitPlaneRegion s && s.HalfLength == HalfLength;
}
