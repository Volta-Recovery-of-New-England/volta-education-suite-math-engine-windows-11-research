using System.Collections.Immutable;
using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.DifferentialEquations.Dynamics;

/// <summary>
/// An exact real number r + t·√w in Q(√w). The radicand is carried by every value so that mixing two fields is caught. When √w is rational the
/// field is built with radicand 1 and the radical part stays zero, so the representation is always unique and the zero and sign tests are exact.
/// </summary>
internal readonly record struct SurdReal(Rational A, Rational B, Rational W)
{
    internal static SurdReal Of(Rational value, Rational w) => new(value, Rational.Zero, w);

    internal bool IsZero => A == Rational.Zero && B == Rational.Zero;
    internal bool IsRational => B == Rational.Zero;

    public static SurdReal operator +(SurdReal x, SurdReal y) { Same(x, y); return new(x.A + y.A, x.B + y.B, x.W); }
    public static SurdReal operator -(SurdReal x, SurdReal y) { Same(x, y); return new(x.A - y.A, x.B - y.B, x.W); }
    public static SurdReal operator -(SurdReal x) => new(-x.A, -x.B, x.W);
    public static SurdReal operator *(SurdReal x, SurdReal y) { Same(x, y); return new(x.A * y.A + x.B * y.B * x.W, x.A * y.B + x.B * y.A, x.W); }
    public static SurdReal operator *(Rational s, SurdReal x) => new(s * x.A, s * x.B, x.W);

    /// <summary>1/(r + t√w) = (r − t√w)/(r² − t²w). The norm is nonzero for a nonzero value because √w is irrational whenever t can be nonzero.</summary>
    internal SurdReal Inverse()
    {
        var norm = A * A - B * B * W;
        if (norm == Rational.Zero) throw new DivideByZeroException("The surd is zero.");
        return new(A / norm, -B / norm, W);
    }

    public static SurdReal operator /(SurdReal x, SurdReal y) => x * y.Inverse();

    /// <summary>The exact sign: r + t√w with r and t of opposite signs is compared by squares, r² against t²w.</summary>
    internal int Sign()
    {
        var r = A.Numerator.Sign;
        var t = B.Numerator.Sign;
        if (t == 0) return r;
        if (r == 0 || r == t) return t;
        var square = A * A;
        var radical = B * B * W;
        return square > radical ? r : t;
    }

    internal double Approximate() => ExactMatrix.ToDouble(A) + ExactMatrix.ToDouble(B) * Math.Sqrt(ExactMatrix.ToDouble(W));

    public override string ToString() => B == Rational.Zero ? A.ToString() : A == Rational.Zero ? $"({B})√{W}" : $"{A} + ({B})√{W}";

    private static void Same(SurdReal x, SurdReal y)
    {
        if (x.W != y.W) throw new InvalidOperationException("Surds from different quadratic fields cannot be combined.");
    }
}

/// <summary>An exact complex number a + b√w + i(c + d√w) in Q(√w)(i): four rationals and the shared radicand, with field operations.</summary>
internal readonly record struct SurdComplex(Rational A, Rational B, Rational C, Rational D, Rational W)
{
    internal SurdComplex(SurdReal re, SurdReal im) : this(re.A, re.B, im.A, im.B, re.W)
    {
        if (re.W != im.W) throw new InvalidOperationException("The real and imaginary parts belong to different quadratic fields.");
    }

    internal SurdReal Re => new(A, B, W);
    internal SurdReal Im => new(C, D, W);
    internal bool IsZero => Re.IsZero && Im.IsZero;

    internal static SurdComplex Of(Rational value, Rational w) => new(SurdReal.Of(value, w), SurdReal.Of(Rational.Zero, w));
    internal static SurdComplex Of(SurdReal value) => new(value, SurdReal.Of(Rational.Zero, value.W));
    internal static SurdComplex I(Rational w) => new(SurdReal.Of(Rational.Zero, w), SurdReal.Of(Rational.One, w));

    internal SurdComplex Conjugate() => new(Re, -Im);

    public static SurdComplex operator +(SurdComplex x, SurdComplex y) => new(x.Re + y.Re, x.Im + y.Im);
    public static SurdComplex operator -(SurdComplex x, SurdComplex y) => new(x.Re - y.Re, x.Im - y.Im);
    public static SurdComplex operator -(SurdComplex x) => new(-x.Re, -x.Im);
    public static SurdComplex operator *(SurdComplex x, SurdComplex y) => new(x.Re * y.Re - x.Im * y.Im, x.Re * y.Im + x.Im * y.Re);
    public static SurdComplex operator *(SurdReal s, SurdComplex x) => new(s * x.Re, s * x.Im);
    public static SurdComplex operator *(Rational s, SurdComplex x) => new(s * x.Re, s * x.Im);

    internal SurdComplex Inverse()
    {
        var norm = Re * Re + Im * Im;
        if (norm.IsZero) throw new DivideByZeroException("The complex surd is zero.");
        var inverse = norm.Inverse();
        return new(Re * inverse, -(Im * inverse));
    }

    public static SurdComplex operator /(SurdComplex x, SurdComplex y) => x * y.Inverse();

    internal Complex Approximate() => new(Re.Approximate(), Im.Approximate());

    public override string ToString() => $"{Re} + i({Im})";
}

/// <summary>Exact and double-precision derivatives of a polynomial field at a point: the Jacobian A, the bilinear B and the trilinear C.</summary>
internal static class VectorFieldDerivatives
{
    internal sealed record ExactTensors(Rational[,] A, Rational[,,] B, Rational[,,,] C);
    internal sealed record DoubleTensors(double[,] A, double[,,] B, double[,,,] C);

    /// <summary>The exact tensors at a point of the state. Every symbol other than the state variables must have a value in <paramref name="values"/>.</summary>
    internal static ExactTensors? Exact(PolynomialVectorField field, IReadOnlyDictionary<string, Rational> values)
    {
        var n = field.Dimension;
        var a = new Rational[n, n];
        var b = new Rational[n, n, n];
        var c = new Rational[n, n, n, n];
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
            {
                var dj = field.Components[i].Derivative(field.Variables[j]);
                if (PolynomialVectorField.Evaluate(dj, values) is not { } aij) return null;
                a[i, j] = aij;
                for (var k = 0; k < n; k++)
                {
                    var djk = dj.Derivative(field.Variables[k]);
                    if (PolynomialVectorField.Evaluate(djk, values) is not { } bijk) return null;
                    b[i, j, k] = bijk;
                    for (var l = 0; l < n; l++)
                    {
                        if (PolynomialVectorField.Evaluate(djk.Derivative(field.Variables[l]), values) is not { } cijkl) return null;
                        c[i, j, k, l] = cijkl;
                    }
                }
            }
        return new(a, b, c);
    }

    internal static DoubleTensors? Double(PolynomialVectorField field, IReadOnlyDictionary<string, double> values)
    {
        var n = field.Dimension;
        var a = new double[n, n];
        var b = new double[n, n, n];
        var c = new double[n, n, n, n];
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
            {
                var dj = field.Components[i].Derivative(field.Variables[j]);
                a[i, j] = PolynomialVectorField.EvaluateDouble(dj, values);
                for (var k = 0; k < n; k++)
                {
                    var djk = dj.Derivative(field.Variables[k]);
                    b[i, j, k] = PolynomialVectorField.EvaluateDouble(djk, values);
                    for (var l = 0; l < n; l++) c[i, j, k, l] = PolynomialVectorField.EvaluateDouble(djk.Derivative(field.Variables[l]), values);
                }
            }
        foreach (var value in a) if (!double.IsFinite(value)) return null;
        foreach (var value in b) if (!double.IsFinite(value)) return null;
        foreach (var value in c) if (!double.IsFinite(value)) return null;
        return new(a, b, c);
    }

    internal static Complex[] Bilinear(double[,,] b, IReadOnlyList<Complex> u, IReadOnlyList<Complex> v)
    {
        var n = u.Count;
        var result = new Complex[n];
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
                for (var k = 0; k < n; k++)
                    if (b[i, j, k] != 0) result[i] += b[i, j, k] * u[j] * v[k];
        return result;
    }

    internal static Complex[] Trilinear(double[,,,] c, IReadOnlyList<Complex> u, IReadOnlyList<Complex> v, IReadOnlyList<Complex> w)
    {
        var n = u.Count;
        var result = new Complex[n];
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
                for (var k = 0; k < n; k++)
                    for (var l = 0; l < n; l++)
                        if (c[i, j, k, l] != 0) result[i] += c[i, j, k, l] * u[j] * v[k] * w[l];
        return result;
    }

    /// <summary>The inner product ⟨p, v⟩ = p̄ᵀv.</summary>
    internal static Complex Inner(IReadOnlyList<Complex> p, IReadOnlyList<Complex> v)
    {
        var sum = Complex.Zero;
        for (var i = 0; i < p.Count; i++) sum += Complex.Conjugate(p[i]) * v[i];
        return sum;
    }
}

/// <summary>The exact planar first Lyapunov coefficient and its independent invariant cross-check.</summary>
/// <param name="FirstLyapunov">
/// l₁ = (1/(2ω²))·Re(i·g₂₀·g₁₁ + ω·g₂₁) with the g coefficients read from z = ξ₁ + iξ₂ after the change of coordinates x = x* + Tξ that brings
/// the Jacobian to [[0, −ω], [ω, 0]]. The columns of T are (b, −a) and (0, −ω) for the Jacobian [[a, b], [c, −a]].
/// </param>
/// <param name="InvariantFirstLyapunov">
/// The multilinear formula evaluated with the eigenvector q = T·(1, −i)ᵀ/2 that the planar coordinates induce and an independently computed p with
/// Aᵀp = −iωp, ⟨p, q⟩ = 1. It equals <paramref name="FirstLyapunov"/> exactly.
/// </param>
/// <param name="UnitNormalizedFirstLyapunov">
/// The multilinear formula with ⟨q, q⟩ = 1, the normalisation of the n-dimensional route. Rescaling q by κ multiplies l₁ by |κ|², so this value is
/// <paramref name="FirstLyapunov"/> divided by <paramref name="NormalizationFactor"/> = ⟨T(1, −i)ᵀ/2, T(1, −i)ᵀ/2⟩ = (a² + b² + ω²)/4 &gt; 0.
/// </param>
internal sealed record PlanarHopfCoefficient(
    DynamicsDisposition Disposition,
    AmpStatus Status,
    string Detail,
    Rational OmegaSquared,
    SurdReal? Omega,
    SurdReal? FirstLyapunov,
    SurdReal? InvariantFirstLyapunov,
    SurdReal? UnitNormalizedFirstLyapunov,
    Rational NormalizationFactor,
    int? Sign,
    SurdComplex? G20,
    SurdComplex? G11,
    SurdComplex? G21)
{
    internal static PlanarHopfCoefficient Refused(string detail, Rational omegaSquared) =>
        new(DynamicsDisposition.Refused, AmpStatus.Exact, detail, omegaSquared, null, null, null, null, Rational.Zero, null, null, null, null);
}

/// <summary>
/// The first Lyapunov coefficient from the invariant formula in double precision. This is a computed value: Proven with status Numerical means the
/// value was computed and exceeds its stated bound, and Unverified means it does not. The sign is a claim resting on floating point, so every consumer
/// reports it as holding only numerically, not verified, and never as proven.
/// </summary>
/// <param name="FirstLyapunov">l₁ with ⟨q, q⟩ = 1 and ⟨p, q⟩ = 1.</param>
/// <param name="ErrorBound">
/// The stated floating-point error bound: 100·(S/(2ω))·(n·u·κ + r) + 10⁻¹⁴·S/(2ω), where S is the sum of the magnitudes of the three terms of the
/// formula, u the unit roundoff, κ the largest condition number among the real-embedded solves, and r the relative residual of the two eigenvector
/// computations. It is a rounding-error estimate, not an interval enclosure; the sign is reported only when |l₁| exceeds it.
/// </param>
internal sealed record NumericalHopfCoefficient(
    DynamicsDisposition Disposition,
    AmpStatus Status,
    string Detail,
    double Omega,
    double FirstLyapunov,
    double ErrorBound,
    int? Sign,
    ImmutableArray<Complex> Q,
    ImmutableArray<Complex> P,
    ImmutableArray<Complex> Eigenvalues)
{
    internal static NumericalHopfCoefficient Refused(string detail, ImmutableArray<Complex> eigenvalues = default) =>
        new(DynamicsDisposition.Refused, AmpStatus.Numerical, detail, double.NaN, double.NaN, double.NaN, null, [], [], eigenvalues.IsDefault ? [] : eigenvalues);
}

/// <summary>
/// The first Lyapunov coefficient l₁ of a Hopf point. The planar route is exact in Q(√w)(i) with w = det A; the n-dimensional route evaluates the
/// invariant multilinear formula in double precision, with complex linear solves done through the real 2n×2n embedding and the dense solver.
/// </summary>
internal static class HopfCoefficient
{
    private const double UnitRoundoff = 1.1102230246251565e-16;
    private static readonly Rational Two = new(2, 1);
    private static readonly Rational Three = new(3, 1);

    /// <summary>
    /// The exact planar l₁ at a rational equilibrium of a field whose parameters are all substituted. Refuses unless trace A = 0 and det A &gt; 0.
    /// </summary>
    internal static PlanarHopfCoefficient Planar(PolynomialVectorField field, IReadOnlyList<Rational> point)
    {
        ArgumentNullException.ThrowIfNull(field);
        ArgumentNullException.ThrowIfNull(point);
        if (field.Dimension != 2) return PlanarHopfCoefficient.Refused("the planar route needs a two-dimensional field", Rational.Zero);
        if (point.Count != 2) return PlanarHopfCoefficient.Refused("the point needs two coordinates", Rational.Zero);
        if (!field.Parameters.IsEmpty)
            return PlanarHopfCoefficient.Refused($"every parameter must have a value; unsubstituted: {string.Join(", ", field.Parameters)}", Rational.Zero);
        if (field.EvaluateAt(point) is not { } residual || residual.Any(static v => v != Rational.Zero))
            return PlanarHopfCoefficient.Refused("the point is not an equilibrium of the field", Rational.Zero);
        var tensors = VectorFieldDerivatives.Exact(field, field.Point(point))!;
        var (a, b, c, d) = (tensors.A[0, 0], tensors.A[0, 1], tensors.A[1, 0], tensors.A[1, 1]);
        var trace = a + d;
        var w = a * d - b * c;
        if (trace != Rational.Zero) return PlanarHopfCoefficient.Refused($"not a Hopf point: trace A = {trace} is not zero", w);
        if (w <= Rational.Zero) return PlanarHopfCoefficient.Refused($"not a Hopf point: det A = {w} is not positive, so the eigenvalues are not a purely imaginary pair", w);

        // Q(√w): when w is a perfect rational square, √w is folded into the rational part and the radicand is 1.
        var radicand = PolynomialFactoring.TryRationalSquareRoot(w, out var root) ? Rational.One : w;
        var omega = radicand == Rational.One ? SurdReal.Of(root, radicand) : new SurdReal(Rational.Zero, Rational.One, radicand);
        SurdReal R(Rational value) => SurdReal.Of(value, radicand);
        SurdComplex Cx(Rational value) => SurdComplex.Of(value, radicand);
        var i = SurdComplex.I(radicand);
        var half = new Rational(1, 2);

        // T has columns (b, −a) and (0, −ω); b ≠ 0 because bc = −w − a² < 0.
        var t = new[,] { { R(b), R(Rational.Zero) }, { R(-a), -omega } };
        var omegaInverse = omega.Inverse();
        var tInverse = new[,] { { R(Rational.One / b), R(Rational.Zero) }, { -(R(a / b) * omegaInverse), -omegaInverse } };

        // Second and third derivatives of the transformed field G(ξ) = T⁻¹F(x* + Tξ).
        var g2 = new SurdReal[2, 2, 2];
        var g3 = new SurdReal[2, 2, 2, 2];
        for (var m = 0; m < 2; m++)
            for (var al = 0; al < 2; al++)
                for (var be = 0; be < 2; be++)
                {
                    var second = R(Rational.Zero);
                    for (var r = 0; r < 2; r++)
                        for (var j = 0; j < 2; j++)
                            for (var k = 0; k < 2; k++)
                                if (tensors.B[r, j, k] != Rational.Zero) second += tensors.B[r, j, k] * (tInverse[m, r] * t[j, al] * t[k, be]);
                    g2[m, al, be] = second;
                    for (var ga = 0; ga < 2; ga++)
                    {
                        var third = R(Rational.Zero);
                        for (var r = 0; r < 2; r++)
                            for (var j = 0; j < 2; j++)
                                for (var k = 0; k < 2; k++)
                                    for (var l = 0; l < 2; l++)
                                        if (tensors.C[r, j, k, l] != Rational.Zero) third += tensors.C[r, j, k, l] * (tInverse[m, r] * t[j, al] * t[k, be] * t[l, ga]);
                        g3[m, al, be, ga] = third;
                    }
                }

        // z = ξ₁ + iξ₂, so ξ₁ = (z + z̄)/2 and ξ₂ = −i(z − z̄)/2: ∂ξ/∂z = (1/2, −i/2) and ∂ξ/∂z̄ = (1/2, i/2). g_kl = ∂ᵏ∂̄ˡ(G₁ + iG₂) at 0.
        var dz = new[] { Cx(half), -(half * i) };
        var dzBar = new[] { Cx(half), half * i };
        var g20 = Cx(Rational.Zero);
        var g11 = Cx(Rational.Zero);
        var g21 = Cx(Rational.Zero);
        for (var al = 0; al < 2; al++)
            for (var be = 0; be < 2; be++)
            {
                var gc = new SurdComplex(g2[0, al, be], g2[1, al, be]);
                g20 += gc * dz[al] * dz[be];
                g11 += gc * dz[al] * dzBar[be];
                for (var ga = 0; ga < 2; ga++)
                    g21 += new SurdComplex(g3[0, al, be, ga], g3[1, al, be, ga]) * dz[al] * dz[be] * dzBar[ga];
            }
        var planar = (i * g20 * g11 + omega * g21).Re * R(Rational.One / (Two * w));

        // The invariant multilinear formula, with q induced by T and p computed independently from Aᵀp = −iωp.
        var q = new[] { Cx(half * b), new SurdComplex(R(-half * a), half * omega) };
        var p = new[] { Cx(c), new SurdComplex(R(-a), -omega) };
        var pq = Inner(p, q);
        p = [p[0] / pq.Conjugate(), p[1] / pq.Conjugate()];
        var qBar = new[] { q[0].Conjugate(), q[1].Conjugate() };
        SurdComplex[] B(SurdComplex[] u, SurdComplex[] v)
        {
            var result = new[] { Cx(Rational.Zero), Cx(Rational.Zero) };
            for (var r = 0; r < 2; r++)
                for (var j = 0; j < 2; j++)
                    for (var k = 0; k < 2; k++)
                        if (tensors.B[r, j, k] != Rational.Zero) result[r] += tensors.B[r, j, k] * (u[j] * v[k]);
            return result;
        }
        SurdComplex[] C(SurdComplex[] u, SurdComplex[] v, SurdComplex[] x)
        {
            var result = new[] { Cx(Rational.Zero), Cx(Rational.Zero) };
            for (var r = 0; r < 2; r++)
                for (var j = 0; j < 2; j++)
                    for (var k = 0; k < 2; k++)
                        for (var l = 0; l < 2; l++)
                            if (tensors.C[r, j, k, l] != Rational.Zero) result[r] += tensors.C[r, j, k, l] * (u[j] * v[k] * x[l]);
            return result;
        }
        var aInverse = new ExactMatrix(2, 2, [a, b, c, d]).Inverse().Value!;
        SurdComplex[] ApplyInverseA(SurdComplex[] v) =>
            [aInverse[0, 0] * v[0] + aInverse[0, 1] * v[1], aInverse[1, 0] * v[0] + aInverse[1, 1] * v[1]];
        // trace A = 0 gives A² = −wI (Cayley–Hamilton), so (2iωI − A)(2iωI + A) = −3wI and (2iωI − A)⁻¹ = −(2iωI + A)/(3w): no inverse is formed.
        var twoIOmega = Two * (omega * i);
        var resolventScale = -Rational.One / (Three * w);
        SurdComplex[] ApplyResolvent(SurdComplex[] v) =>
            [resolventScale * ((twoIOmega + Cx(a)) * v[0] + Cx(b) * v[1]), resolventScale * (Cx(c) * v[0] + (twoIOmega + Cx(d)) * v[1])];
        var t1 = Inner(p, C(q, q, qBar));
        var t2 = Inner(p, B(q, ApplyInverseA(B(q, qBar))));
        var t3 = Inner(p, B(qBar, ApplyResolvent(B(q, q))));
        var invariant = (t1 - Two * t2 + t3).Re * omegaInverse * R(half);
        var normalization = (a * a + b * b + w) / new Rational(4, 1);
        var unit = R(Rational.One / normalization) * invariant;

        var sign = planar.Sign();
        var detail = $"ω² = {w}; l₁ = {planar} in the planar coordinates (sign {sign}); the invariant formula with the induced q gives {invariant}; " +
                     $"with ⟨q, q⟩ = 1 it gives {unit} (factor {normalization})";
        return new(DynamicsDisposition.Proven, AmpStatus.Exact, detail, w, omega, planar, invariant, unit, normalization, sign, g20, g11, g21);
    }

    private static SurdComplex Inner(SurdComplex[] p, SurdComplex[] v)
    {
        var sum = p[0].Conjugate() * v[0];
        for (var k = 1; k < p.Length; k++) sum += p[k].Conjugate() * v[k];
        return sum;
    }

    /// <summary>
    /// The invariant formula in double precision for a field of any dimension at a numeric point. Every symbol other than the state variables must
    /// have a value in <paramref name="parameters"/>. When <paramref name="omegaSquared"/> is supplied (for example from an exact location) it is used
    /// for ω after checking that ±iω are eigenvalues; otherwise ω is the imaginary part of the eigenvalue pair closest to the imaginary axis.
    /// </summary>
    internal static NumericalHopfCoefficient Numerical(PolynomialVectorField field, IReadOnlyList<double> point,
        IReadOnlyDictionary<string, double>? parameters = null, double? omegaSquared = null)
    {
        ArgumentNullException.ThrowIfNull(field);
        ArgumentNullException.ThrowIfNull(point);
        var n = field.Dimension;
        if (n < 2) return NumericalHopfCoefficient.Refused("a Hopf point needs at least two state variables");
        if (point.Count != n) return NumericalHopfCoefficient.Refused("the point needs one coordinate per state variable");
        var values = new Dictionary<string, double>(StringComparer.OrdinalIgnoreCase);
        if (parameters is not null) foreach (var (name, value) in parameters) values[name] = value;
        for (var k = 0; k < n; k++) values[field.Variables[k]] = point[k];
        if (field.Parameters.FirstOrDefault(name => !values.ContainsKey(name)) is { } missing)
            return NumericalHopfCoefficient.Refused($"the parameter {missing} has no value");
        if (VectorFieldDerivatives.Double(field, values) is not { } tensors) return NumericalHopfCoefficient.Refused("a derivative is not finite at the point");

        var a = new DenseMatrix(n, n, Enumerable.Range(0, n * n).Select(k => tensors.A[k / n, k % n]));
        var scale = Math.Max(1.0, a.FrobeniusNorm());
        var spectrum = DenseSpectral.Eigenvalues(a);
        if (!spectrum.IsOk) return NumericalHopfCoefficient.Refused("the eigenvalues could not be computed: " + spectrum.Diagnostic);
        var eigenvalues = spectrum.Value!.ToImmutableArray();
        var tolerance = 1e-7 * scale;
        if (eigenvalues.Any(l => Complex.Abs(l) <= tolerance))
            return NumericalHopfCoefficient.Refused("the Jacobian has an eigenvalue at zero, so it is not invertible and the point is not a Hopf point", eigenvalues);
        var candidates = eigenvalues.Where(l => l.Imaginary > tolerance).OrderBy(static l => Math.Abs(l.Real)).ToList();
        if (candidates.Count == 0 || Math.Abs(candidates[0].Real) > tolerance)
            return NumericalHopfCoefficient.Refused("not a Hopf point: no eigenvalue pair lies on the imaginary axis", eigenvalues);
        var omega = candidates[0].Imaginary;
        if (omegaSquared is { } supplied)
        {
            if (!(supplied > 0)) return NumericalHopfCoefficient.Refused("not a Hopf point: the supplied ω² is not positive", eigenvalues);
            var exact = Math.Sqrt(supplied);
            if (Math.Abs(exact - omega) > 1e-6 * Math.Max(1, exact)) return NumericalHopfCoefficient.Refused("the supplied ω does not match the eigenvalues", eigenvalues);
            omega = exact;
        }

        var identity = DenseMatrix.Identity(n);
        var transpose = a.Transpose();
        // (A − iωI)q = 0 and (Aᵀ + iωI)p = 0 in the real embedding: rows [Re; Im] of the complex equation.
        var (q, qResidual) = NullVector(Embed(a, -omega * identity), n);
        var (p, pResidual) = NullVector(Embed(transpose, omega * identity), n);
        if (q is null || p is null) return NumericalHopfCoefficient.Refused("the eigenvectors could not be computed", eigenvalues);
        var qNorm = Math.Sqrt(q.Sum(static v => v.Magnitude * v.Magnitude));
        for (var k = 0; k < n; k++) q[k] /= qNorm;
        var pq = VectorFieldDerivatives.Inner(p, q);
        if (Complex.Abs(pq) < 1e-12) return NumericalHopfCoefficient.Refused("⟨p, q⟩ vanishes, so the eigenvalue pair is not simple", eigenvalues);
        for (var k = 0; k < n; k++) p[k] /= Complex.Conjugate(pq);
        var qBar = q.Select(Complex.Conjugate).ToArray();

        var zero = DenseMatrix.Zero(n, n);
        var bqqBar = VectorFieldDerivatives.Bilinear(tensors.B, q, qBar);
        var first = SolveComplex(a, zero, bqqBar);
        var bqq = VectorFieldDerivatives.Bilinear(tensors.B, q, q);
        var second = SolveComplex(-1.0 * a, 2 * omega * identity, bqq);
        if (first.X is null || second.X is null) return NumericalHopfCoefficient.Refused("a linear solve failed: " + (first.Diagnostic ?? second.Diagnostic), eigenvalues);
        var t1 = VectorFieldDerivatives.Inner(p, VectorFieldDerivatives.Trilinear(tensors.C, q, q, qBar));
        var t2 = VectorFieldDerivatives.Inner(p, VectorFieldDerivatives.Bilinear(tensors.B, q, first.X));
        var t3 = VectorFieldDerivatives.Inner(p, VectorFieldDerivatives.Bilinear(tensors.B, qBar, second.X));
        var l1 = (t1 - 2 * t2 + t3).Real / (2 * omega);

        var magnitude = (Complex.Abs(t1) + 2 * Complex.Abs(t2) + Complex.Abs(t3)) / (2 * omega);
        var condition = Math.Max(first.Condition, second.Condition);
        var relativeResidual = (qResidual + pResidual) / scale + Math.Abs(candidates[0].Real) / scale + first.Residual + second.Residual;
        var bound = 100 * magnitude * (n * UnitRoundoff * condition + relativeResidual) + 1e-14 * magnitude;
        int? sign = Math.Abs(l1) > bound ? Math.Sign(l1) : null;
        var detail = $"ω = {omega:R}; l₁ = {l1:R} with ⟨q, q⟩ = 1; stated error bound {bound:E3}" +
                     (sign is null ? "; |l₁| does not exceed the bound, so the sign is undecided" : $"; sign {sign}");
        return new(sign is null ? DynamicsDisposition.Unverified : DynamicsDisposition.Proven, AmpStatus.Numerical, detail, omega, l1, bound, sign,
            [.. q], [.. p], eigenvalues);
    }

    /// <summary>The real 2n×2n matrix of the complex matrix X + iY acting on (Re v, Im v): [[X, −Y], [Y, X]].</summary>
    internal static DenseMatrix Embed(DenseMatrix x, DenseMatrix y)
    {
        var n = x.Rows;
        var data = new double[4 * n * n];
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
            {
                data[i * 2 * n + j] = x[i, j];
                data[i * 2 * n + n + j] = -y[i, j];
                data[(n + i) * 2 * n + j] = y[i, j];
                data[(n + i) * 2 * n + n + j] = x[i, j];
            }
        return new DenseMatrix(2 * n, 2 * n, data);
    }

    /// <summary>A null vector of the complex matrix whose real embedding is given: the right singular vector of the smallest singular value.</summary>
    private static (Complex[]? Vector, double Residual) NullVector(DenseMatrix embedded, int n)
    {
        var svd = DenseSpectral.SingularValueDecomposition(embedded);
        if (!svd.IsOk) return (null, double.NaN);
        var s = svd.Value!.SingularValues;
        var smallest = 0;
        for (var k = 1; k < s.Length; k++) if (s[k] < s[smallest]) smallest = k;
        var column = svd.Value.V.Column(smallest);
        var vector = new Complex[n];
        for (var k = 0; k < n; k++) vector[k] = new Complex(column[k], column[n + k]);
        return (vector, s[smallest]);
    }

    private sealed record ComplexSolve(Complex[]? X, double Residual, double Condition, string? Diagnostic);

    /// <summary>Solves (X + iY)v = b through the real 2n×2n embedding and the dense LU solver.</summary>
    private static ComplexSolve SolveComplex(DenseMatrix x, DenseMatrix y, IReadOnlyList<Complex> b)
    {
        var n = x.Rows;
        var embedded = Embed(x, y);
        var rhs = new double[2 * n];
        for (var k = 0; k < n; k++) { rhs[k] = b[k].Real; rhs[n + k] = b[k].Imaginary; }
        var solved = embedded.Solve(rhs);
        if (!solved.IsOk) return new(null, double.NaN, double.PositiveInfinity, solved.Diagnostic ?? "the solve failed");
        var v = new Complex[n];
        for (var k = 0; k < n; k++) v[k] = new Complex(solved.Value![k], solved.Value[n + k]);
        var rhsNorm = Math.Max(1e-300, Math.Sqrt(rhs.Sum(static r => r * r)));
        return new(v, solved.Residual / rhsNorm, DenseSpectral.ConditionNumber(embedded), null);
    }
}
