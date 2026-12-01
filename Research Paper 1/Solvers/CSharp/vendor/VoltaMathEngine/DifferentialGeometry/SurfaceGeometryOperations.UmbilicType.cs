using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Variations;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.DifferentialGeometry;

/// <summary>
/// The type of an isolated umbilic, read from the first-order behaviour of A = E·Mt − F·Lt and B = E·Nt − G·Lt at the point.
/// <para>
/// The principal directions are the null lines of Q(w) = A w_u² + B w_u w_v + C′ w_v², with C′ = F·Nt − G·Mt = (F·B − G·A)/E. Since A = B = 0
/// at an umbilic, the linear part of Q in the displacement d is q(d)(w) = (∇A·d) w_u² + (∇B·d) w_u w_v + (∇C′·d) w_v², with
/// ∇C′ = (F∇B − G∇A)/E there. In an orthonormal tangent frame q is (up to a positive factor) the traceless part of the derivative of the second
/// fundamental form, which by the Codazzi equations is the cubic term C(X, Y) = aX³ + 3bX²Y + 3cXY² + dY³ of the Monge form
/// z = ½κ(X² + Y²) + C/6. Three readings follow, each invariant under a change of parameters:
/// </para>
/// <list type="bullet">
/// <item>the index of the principal line field, ½·sign(A_u·B_v − A_v·B_u), since twice the principal angle is the argument of the traceless
/// Hessian (z_XX − z_YY)/2 + i·z_XY;</item>
/// <item>the number of principal lines through the point, the number of real roots of q(d)(d), a binary cubic in d (three for a star or a
/// monstar, one for a lemon);</item>
/// <item>elliptic, hyperbolic or parabolic, by whether C has three, one or a repeated real root. In the orthogonal frame r_u, E·r_v − F·r_u the
/// cubic is, up to a positive factor and a positive rescaling of one axis, ((m₂ − n₁)/W)x³ + 3m₁x²y + 3m₂xy² + (n₂ + W·m₁)y³ with
/// m₁ = A_u, m₂ = E·A_v − F·A_u, n₁ = E·B_u − 2F·A_u and n₂ = E(E·B_v − F·B_u) − 2F(E·A_v − F·A_u).</item>
/// </list>
/// Index −½ is a star; index +½ with three lines is a monstar and with one line a lemon (Berry and Hannay, Umbilic points on Gaussian random
/// surfaces, 1977; Porteous, Geometric Differentiation, ch. 15). The monkey saddle's planar point is an elliptic star, and the four umbilics of a
/// triaxial ellipsoid are lemons.
/// </summary>
internal static partial class SurfaceGeometryOperations
{
    /// <summary>The relative size below which a determinant or discriminant computed in floating point is not trusted for its sign.</summary>
    internal const double UmbilicTypeTolerance = 1e-9;

    /// <summary>
    /// The type of one umbilic. <paramref name="Index"/> is ±½ (or a multiple of ½ read off a ring for a degenerate umbilic); <paramref name="Lines"/>
    /// is 1 or 3; <paramref name="Darboux"/> is star, lemon or monstar; <paramref name="Cubic"/> is elliptic, hyperbolic or parabolic. A field is null
    /// where it could not be decided, and <paramref name="Undecided"/> says why.
    /// </summary>
    internal sealed record UmbilicType(double? Index, int? Lines, string? Darboux, string? Cubic, bool Exact, bool IndexFromRing, string? Undecided);

    /// <summary>The symbolic first partial derivatives of A and B, built once per surface and compiled for floating point.</summary>
    private sealed class UmbilicDerivatives
    {
        internal UmbilicDerivatives(Surface surface, ExactForms forms, ExpressionNode a, ExpressionNode b)
        {
            Au = Clean(VariationalAlgebra.D(a, surface.U));
            Av = Clean(VariationalAlgebra.D(a, surface.V));
            Bu = Clean(VariationalAlgebra.D(b, surface.U));
            Bv = Clean(VariationalAlgebra.D(b, surface.V));
            Forms = forms;
            _surface = surface;
            _compiled = [.. new[] { forms.E, forms.F, forms.G, Au, Av, Bu, Bv }.Select(e => CompileOrRefuse(e, surface))];
        }

        private readonly Surface _surface;
        private readonly Func<double[], double>[] _compiled;
        internal ExactForms Forms { get; }
        internal ExpressionNode Au { get; }
        internal ExpressionNode Av { get; }
        internal ExpressionNode Bu { get; }
        internal ExpressionNode Bv { get; }

        /// <summary>E, F, G, A_u, A_v, B_u, B_v at a point, in floating point.</summary>
        internal double[] At(double u, double v)
        {
            double[] at = [u, v];
            return [.. _compiled.Select(f => f(at))];
        }

        /// <summary>The same seven values decided as rationals at an exact point, or null when any of them is not a rational there.</summary>
        internal Rational[]? ExactAt(ExpressionNode u, ExpressionNode v)
        {
            var values = new Rational[7];
            ExpressionNode[] nodes = [Forms.E, Forms.F, Forms.G, Au, Av, Bu, Bv];
            for (var k = 0; k < 7; k++)
            {
                try
                {
                    if (!Ex.TryRational(Clean(VariationalAlgebra.Substitute(nodes[k], _surface.Names, [u, v])), out values[k])) return null;
                }
                catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException) { return null; }
            }
            return values;
        }
    }

    /// <summary>The three quantities whose signs type an umbilic: the Jacobian of (A, B), the discriminant of the line cubic q(d)(d) and the discriminant of the Monge cubic, with a size for each.</summary>
    private readonly record struct UmbilicInvariants<T>(T Jacobian, T JacobianScale, T LineDiscriminant, T LineScale, T CubicDiscriminant, T CubicScale);

    private static UmbilicInvariants<double> Invariants(double[] x)
    {
        double e = x[0], f = x[1], g = x[2], au = x[3], av = x[4], bu = x[5], bv = x[6];
        var w = e * g - f * f;
        var cu = (f * bu - g * au) / e;
        var cv = (f * bv - g * av) / e;
        double[] line = [au, av + bu, bv + cu, cv];
        double m1 = au, m2 = e * av - f * au, n1 = e * bu - 2 * f * au, n2 = e * (e * bv - f * bu) - 2 * f * (e * av - f * au);
        double[] cubic = [(m2 - n1) / w, 3 * m1, 3 * m2, n2 + w * m1];
        static double Scale(double[] c) => Math.Pow(c.Sum(Math.Abs), 4);
        return new(au * bv - av * bu, Math.Abs(au * bv) + Math.Abs(av * bu), Discriminant(line), Scale(line), Discriminant(cubic), Scale(cubic));
    }

    private static UmbilicInvariants<Rational> Invariants(Rational[] x)
    {
        Rational e = x[0], f = x[1], g = x[2], au = x[3], av = x[4], bu = x[5], bv = x[6];
        var two = new Rational(2, 1);
        var three = new Rational(3, 1);
        var w = e * g - f * f;
        var cu = (f * bu - g * au) / e;
        var cv = (f * bv - g * av) / e;
        Rational[] line = [au, av + bu, bv + cu, cv];
        Rational m1 = au, m2 = e * av - f * au, n1 = e * bu - two * f * au, n2 = e * (e * bv - f * bu) - two * f * (e * av - f * au);
        Rational[] cubic = [(m2 - n1) / w, three * m1, three * m2, n2 + w * m1];
        return new(au * bv - av * bu, Rational.Zero, Discriminant(line), Rational.Zero, Discriminant(cubic), Rational.Zero);
    }

    /// <summary>The discriminant of αx³ + βx²y + γxy² + δy³: positive for three distinct real roots, negative for one, zero for a repeated root.</summary>
    private static double Discriminant(double[] c)
    {
        double a = c[0], b = c[1], g = c[2], d = c[3];
        return b * b * g * g - 4 * a * g * g * g - 4 * b * b * b * d - 27 * a * a * d * d + 18 * a * b * g * d;
    }

    private static Rational Discriminant(Rational[] c)
    {
        Rational a = c[0], b = c[1], g = c[2], d = c[3];
        return b * b * g * g - new Rational(4, 1) * a * g * g * g - new Rational(4, 1) * b * b * b * d - new Rational(27, 1) * a * a * d * d + new Rational(18, 1) * a * b * g * d;
    }

    /// <summary>
    /// The type of the umbilic at (u, v). With an exact point at which E, F, G and the first partials of A and B are rationals, every sign is decided
    /// exactly; otherwise in floating point, and a sign within <see cref="UmbilicTypeTolerance"/> of its scale is left undecided. A degenerate umbilic
    /// (A_u·B_v − A_v·B_u = 0) has its index read off the winding of the principal line field on a ring of <paramref name="ringSamples"/> points.
    /// </summary>
    private static UmbilicType ClassifyUmbilic(UmbilicDerivatives derivatives, LociField field, double u, double v, ExpressionNode? exactU, ExpressionNode? exactV, double ringU, double ringV, int ringSamples)
    {
        int? jacobianSign, lineSign, cubicSign;
        var exact = false;
        if (exactU is not null && exactV is not null && derivatives.ExactAt(exactU, exactV) is { } rationals && rationals[0].Numerator.Sign > 0 && (rationals[0] * rationals[2] - rationals[1] * rationals[1]).Numerator.Sign > 0)
        {
            var r = Invariants(rationals);
            (jacobianSign, lineSign, cubicSign, exact) = (r.Jacobian.Numerator.Sign, r.LineDiscriminant.Numerator.Sign, r.CubicDiscriminant.Numerator.Sign, true);
        }
        else
        {
            var values = derivatives.At(u, v);
            if (!values.All(double.IsFinite) || !(values[0] > 0) || !(values[0] * values[2] - values[1] * values[1] > 0))
                return new(null, null, null, null, false, false, "the first partial derivatives of A and B are not finite there");
            var d = Invariants(values);
            static int? Sign(double value, double scale) => Math.Abs(value) > UmbilicTypeTolerance * scale ? Math.Sign(value) : null;
            (jacobianSign, lineSign, cubicSign) = (Sign(d.Jacobian, d.JacobianScale), Sign(d.LineDiscriminant, d.LineScale), Sign(d.CubicDiscriminant, d.CubicScale));
            // A sign that is exactly 0 in floating point with a zero scale is a true 0 of the first-order terms, not a rounding doubt.
            if (d.JacobianScale == 0) jacobianSign = 0;
            if (d.LineScale == 0) lineSign = 0;
            if (d.CubicScale == 0) cubicSign = 0;
        }

        var reasons = new List<string>();
        double? index = jacobianSign switch { > 0 => 0.5, < 0 => -0.5, _ => null };
        var fromRing = false;
        if (jacobianSign == 0 || jacobianSign is null)
        {
            index = RingIndex(field, u, v, ringU, ringV, ringSamples);
            fromRing = index is not null;
            if (index is null) reasons.Add(jacobianSign == 0 ? "A_u·B_v − A_v·B_u = 0 and the winding of the principal lines on the ring is not a multiple of ½" : "A_u·B_v − A_v·B_u is too close to 0 to sign and the winding on the ring is not a multiple of ½");
        }
        int? lines = lineSign switch { > 0 => 3, < 0 => 1, _ => null };
        if (lines is null) reasons.Add(lineSign == 0 ? "the line cubic q(d)(d) has a repeated root, so the count of principal lines through the point is not decided at first order" : "the discriminant of the line cubic is too close to 0 to sign");
        var cubic = cubicSign switch { > 0 => "elliptic", < 0 => "hyperbolic", 0 => "parabolic", _ => null };
        if (cubic is null) reasons.Add("the discriminant of the Monge cubic is too close to 0 to sign");

        string? darboux = null;
        if (index == -0.5)
        {
            if (lines == 1) reasons.Add("index −½ with a single principal line contradicts the first-order theory, so the type is left open");
            else darboux = "star";
        }
        else if (index == 0.5 && lines is { } count)
            darboux = count == 3 ? "monstar" : "lemon";
        else if (index is { } other && Math.Abs(other) != 0.5)
            reasons.Add($"the index is {G(other)}, not ±½, so the umbilic is not one of the three generic Darboux types");
        return new(index, lines, darboux, cubic, exact && !fromRing, fromRing, reasons.Count == 0 ? null : string.Join("; ", reasons));
    }

    /// <summary>
    /// The index of the principal line field around (u, v): the total turning of one null line of Q, followed continuously (each step takes the
    /// null line within a right angle of the last) around an ellipse with semi-axes <paramref name="ringU"/> and <paramref name="ringV"/>, divided by 2π.
    /// Returned only when it is within 0.05 of a multiple of ½ and Q stays nonzero on the ring.
    /// </summary>
    private static double? RingIndex(LociField field, double u, double v, double ringU, double ringV, int samples)
    {
        double? previous = null;
        var total = 0.0;
        for (var k = 0; k <= samples; k++)
        {
            var angle = 2 * Math.PI * k / samples;
            var q = field.At(u + ringU * Math.Cos(angle), v + ringV * Math.Sin(angle));
            if (!q.Regular) return null;
            double a = q.A, b = q.B, c = q.F * q.Nt - q.G * q.Mt;
            // Q is (g w) × (h w), whose discriminant is W times a sum of squares; a negative value can only be rounding.
            var disc = b * b - 4 * a * c;
            var size = Math.Abs(a) + Math.Abs(b) + Math.Abs(c);
            if (!(size > 0) || disc < -1e-12 * size * size) return null;
            var root = Math.Sqrt(Math.Max(0, disc));
            // The two null lines of a w_u² + b w_u w_v + c w_v², each taken from the longer of its two parallel forms so that neither collapses to (0, 0).
            static double Angle((double X, double Y) p, (double X, double Y) r) => p.X * p.X + p.Y * p.Y >= r.X * r.X + r.Y * r.Y ? Math.Atan2(p.Y, p.X) : Math.Atan2(r.Y, r.X);
            double[] lines = [Angle((-b + root, 2 * a), (2 * c, -b - root)), Angle((-b - root, 2 * a), (2 * c, -b + root))];
            if (previous is not { } last) { previous = lines[0]; continue; }
            // Lines are defined modulo π: of the two families, follow the one whose line turns least from the previous one.
            var delta = lines.Select(t => { var d = t - last; return d - Math.PI * Math.Round(d / Math.PI); }).MinBy(Math.Abs);
            total += delta;
            previous = last + delta;
        }
        var index = total / (2 * Math.PI);
        var halves = Math.Round(2 * index) / 2;
        return Math.Abs(index - halves) <= 0.05 ? halves : null;
    }
}
