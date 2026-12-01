using System.Numerics;
using VoltaMathEngine.NumericalMethods.Approximation;

namespace VoltaMathEngine.SpecialFunctions.Named;

/// <summary>Which of the four Weierstrass functions is asked for.</summary>
public enum WeierstrassKind
{
    /// <summary>The elliptic function ℘.</summary>
    P,

    /// <summary>The derivative ℘′.</summary>
    PPrime,

    /// <summary>The quasi-periodic zeta function ζ, with ζ′ = −℘.</summary>
    Zeta,

    /// <summary>The entire sigma function σ, with σ′/σ = ζ.</summary>
    Sigma,
}

/// <summary>
/// The Weierstrass functions ℘, ℘′, ζ and σ for a lattice 2ω₁ℤ + 2ω₃ℤ with Im(ω₃/ω₁) &gt; 0 (ω₂ = −ω₁ − ω₃), given either by its invariants g₂ and g₃ or by its half-periods.
/// ℘′² = 4℘³ − g₂℘ − g₃, Δ = g₂³ − 27g₃², η_j = ζ(ω_j), and Legendre's relation η₁ω₃ − η₃ω₁ = πi/2 holds (DLMF 23.2.14).
/// Evaluation:
/// (1) the lattice is put in a Gauss-reduced basis r₁, r₃ with τ = r₃/r₁, |Re τ| ≤ 1/2 and |τ| ≥ 1, so the nome p = e^(2πiτ) has |p| ≤ e^(−π√3);
/// (2) the argument is reduced modulo the lattice to w with coordinates of modulus at most 1/2, and ζ and σ are corrected by the quasi-periods;
/// (3) at w, with c = π/(2r₁) and v = cw, σ(w) = c⁻¹ exp(η₁w²/(2r₁)) θ₁(v)/θ₁′(0), ζ = σ′/σ, ℘ = −ζ′ and ℘′ (DLMF 23.6), with θ₁ written as its product over
/// the nome and its logarithmic derivatives as Lambert series, so every series converges at least as fast as e^(−π Im τ)ᵏ and no term is large;
/// (4) g₂ = (4/3)c⁴E₄(τ), g₃ = (8/27)c⁶E₆(τ), η₁ = c²r₁E₂(τ)/3 and Δ = (π/r₁)¹² p ∏(1 − pⁿ)²⁴ (the eta product, which keeps its relative accuracy where
/// g₂³ − 27g₃² cancels); η₃ = ζ(r₃) is computed separately, so Legendre's relation is a check and not an input;
/// (5) from invariants, Δ is formed exactly from the given doubles; the half-periods come from Carlson R_F of the differences of the roots of 4t³ − g₂t − g₃,
/// or, where the modular invariant j = 1728g₂³/Δ is large (a tall cell), from solving j(τ) for τ, and are refined by Newton's method on g₂ and g₃.
/// Only an exactly zero discriminant (including g₂ = g₃ = 0) is refused as degenerate.
/// </summary>
public static class WeierstrassFunctions
{
    private static readonly Complex I = Complex.ImaginaryOne;
    private const double Rounding = 2.3e-16;

    private const string Convention = "Convention: lattice 2 w1 Z + 2 w3 Z with Im(w3/w1) > 0 and w2 = -w1 - w3; (p')^2 = 4 p^3 - g2 p - g3; Delta = g2^3 - 27 g3^2; eta_j = zeta(w_j); Legendre: eta1 w3 - eta3 w1 = pi i/2.";

    private const string CellMethod = "argument reduced modulo the lattice in a Gauss-reduced basis (|Re tau| <= 1/2, |tau| >= 1), then sigma through the product of theta1 over the nome and zeta, p and p' through its Lambert series (DLMF 23.6), with eta1 = pi^2 E2(tau)/(12 r1)";

    /// <summary>
    /// A lattice resolved from half-periods: the oriented half-periods, a Gauss-reduced basis r₁ = a₁ω₁ + b₁ω₃, r₃ = a₃ω₁ + b₃ω₃ of the same lattice, the invariants,
    /// the quasi-periods of both bases, τ = r₃/r₁ and log Δ.
    /// </summary>
    internal sealed record Lattice(Complex Omega1, Complex Omega3, bool Reoriented, Complex Reduced1, Complex Reduced3, Complex G2, Complex G3, Complex EtaReduced1, Complex EtaReduced3,
        Complex Eta1, Complex Eta3, Complex Tau, Complex LogDelta, double A1, double B1, double A3, double B3);

    // ---------------------------------------------------------------- the four functions

    /// <summary>℘, ℘′, ζ or σ at z for the invariants g₂ and g₃.</summary>
    public static NamedValue FromInvariants(WeierstrassKind kind, Complex g2, Complex g3, Complex z)
    {
        if (!Finite(g2) || !Finite(g3) || !Finite(z)) return NamedValue.Refuse("domain:outside-supported", "The invariants and the argument must be finite.");
        var disc = ExactDiscriminant(g2, g3);
        if (disc.Mantissa == Complex.Zero) return DegenerateRefusal();
        if (z == Complex.Zero) return AtLatticePoint(kind);
        var found = LatticeOf(g2, g3, disc, out var refusal);
        if (found is null) return refusal!;
        var (lattice, backward, route) = found.Value;
        return Evaluate(kind, lattice, z, backward, "Method: " + route + "; then " + CellMethod + ".", BackwardNote(backward));
    }

    /// <summary>℘, ℘′, ζ or σ at z for the lattice with half-periods ω₁ and ω₃.</summary>
    public static NamedValue FromHalfPeriods(WeierstrassKind kind, Complex omega1, Complex omega3, Complex z)
    {
        if (!Finite(omega1) || !Finite(omega3) || !Finite(z)) return NamedValue.Refuse("domain:outside-supported", "The half-periods and the argument must be finite.");
        var lattice = Resolve(omega1, omega3, out var refusal);
        if (lattice is null) return refusal!;
        return Evaluate(kind, lattice, z, 0, "Method: " + CellMethod + ".", OrientationNote(lattice));
    }

    private static NamedValue DegenerateRefusal() =>
        NamedValue.Refuse("degenerate:discriminant-zero", "The discriminant g2^3 - 27 g3^2 of the given invariants is exactly zero, so the lattice degenerates and the Weierstrass functions reduce to trigonometric or rational functions.");

    private static string OrientationNote(Lattice lattice) =>
        lattice.Reoriented ? "Reorientation: w1 and w3 were swapped so that Im(w3/w1) > 0." : "Orientation: Im(w3/w1) > 0 as given.";

    private static string BackwardNote(double backward) =>
        $"Backward error: the half-periods found reproduce g2, g3 and Delta to a relative error of {backward:0.0e+00}.";

    /// <summary>Sigma is entire with a simple zero at every lattice point, so it is exactly 0 there; p, p' and zeta have a pole.</summary>
    private static NamedValue AtLatticePoint(WeierstrassKind kind) => kind == WeierstrassKind.Sigma
        ? NamedValue.Ok(0, ApproximationStatus.Exact, Convention, "sigma is zero at every lattice point 2 m w1 + 2 n w3.")
        : NamedValue.Refuse("pole", "p, p' and zeta have a pole at every lattice point 2 m w1 + 2 n w3, including the origin.");

    /// <summary>
    /// Reduces z modulo the lattice, evaluates in the reduced cell and applies the quasi-periodicity of ζ and σ. The value is labelled an estimate when the
    /// rounding in the reduction (and, from invariants, the backward error of the lattice) could move it by more than 1e-11 relative, and refused past 1e-4.
    /// </summary>
    private static NamedValue Evaluate(WeierstrassKind kind, Lattice lattice, Complex z, double backward, string method, string note)
    {
        var r1 = lattice.Reduced1;
        var r3 = lattice.Reduced3;
        var h = z / 2;
        var det = r1.Real * r3.Imaginary - r1.Imaginary * r3.Real;
        var x = (h.Real * r3.Imaginary - h.Imaginary * r3.Real) / det;
        var y = (r1.Real * h.Imaginary - r1.Imaginary * h.Real) / det;
        if (!(Math.Abs(x) <= 1e9) || !(Math.Abs(y) <= 1e9)) return NamedValue.Refuse("resource-limited", "The argument is more than 1e9 periods from the origin.");
        var m = Math.Round(x);
        var n = Math.Round(y);
        var shift = 2 * (m * r1 + n * r3);
        // The same shift in the half-periods as stored, 2(M w1 + N w3) with integers M and N, so that w = z - 2(M w1 + N w3) is formed with one rounding.
        if (Math.Abs(m) * Math.Max(Math.Abs(lattice.A1), Math.Abs(lattice.B1)) + Math.Abs(n) * Math.Max(Math.Abs(lattice.A3), Math.Abs(lattice.B3)) > 4e15)
            return NamedValue.Refuse("resource-limited", "The argument is too many periods from the origin, in the basis given, to reduce exactly in double precision.");
        var bigM = m * lattice.A1 + n * lattice.A3;
        var bigN = m * lattice.B1 + n * lattice.B3;
        var w = new Complex(
            Exact(z.Real, -2 * bigM, lattice.Omega1.Real, -2 * bigN, lattice.Omega3.Real),
            Exact(z.Imaginary, -2 * bigM, lattice.Omega1.Imaginary, -2 * bigN, lattice.Omega3.Imaginary));
        if (w == Complex.Zero) return AtLatticePoint(kind);
        var cell = Cell(r1, lattice.Tau, lattice.EtaReduced1, w);

        // The error in the reduced argument: its final rounding, and from invariants the error of the lattice itself, which the shift multiplies.
        var periods = 2 * (Math.Abs(m) * r1.Magnitude + Math.Abs(n) * r3.Magnitude);
        var moved = Rounding * w.Magnitude + backward * (periods + z.Magnitude);
        var c = (Math.PI / (2 * r1)).Magnitude;
        var quasi = 2 * (m * lattice.EtaReduced1 + n * lattice.EtaReduced3);
        var quasiError = (Rounding + backward) * 2 * (Math.Abs(m) * lattice.EtaReduced1.Magnitude + Math.Abs(n) * lattice.EtaReduced3.Magnitude);
        Complex value;
        double error, size;
        switch (kind)
        {
            case WeierstrassKind.P:
                value = cell.P;
                error = moved * cell.DP.Magnitude + backward * value.Magnitude;
                size = Math.Max(value.Magnitude, c * c);
                break;
            case WeierstrassKind.PPrime:
                value = cell.DP;
                error = moved * (6 * cell.P * cell.P - lattice.G2 / 2).Magnitude + backward * value.Magnitude;
                size = Math.Max(value.Magnitude, c * c * c);
                break;
            case WeierstrassKind.Zeta:
                value = cell.Zeta + quasi;
                error = moved * cell.P.Magnitude + quasiError + backward * value.Magnitude;
                size = Math.Max(value.Magnitude, c);
                break;
            default:
            {
                // sigma(w + 2 m r1 + 2 n r3) = (-1)^(m + n + mn) exp(2 (m eta1 + n eta3)(w + m r1 + n r3)) sigma(w), formed in logarithms.
                var logSigma = cell.LogSigma;
                error = moved * (cell.Zeta + quasi).Magnitude + backward;
                if (m != 0 || n != 0)
                {
                    var exponent = quasi * (w + shift / 2);
                    logSigma += exponent;
                    if (m % 2 != 0 || n % 2 != 0) logSigma += new Complex(0, Math.PI);
                    error += (Rounding + backward) * exponent.Magnitude;
                }
                error += Rounding * logSigma.Magnitude;
                if (logSigma.Real > 709) return NamedValue.Refuse("resource-limited", "sigma at this argument is larger than the largest double.");
                if (logSigma.Real < -708) return NamedValue.Refuse("resource-limited:underflow", "sigma at this argument is smaller than the smallest normal double, although z is not a lattice point.");
                value = Complex.Exp(logSigma);
                size = 1;
                break;
            }
        }
        if (!Finite(value)) return NamedValue.Refuse("resource-limited", "The value is not a finite double.");
        // For sigma the error is already relative (an error in log sigma); for the others it is compared with the value or the scale of the lattice.
        var relative = error / size;
        if (!(relative <= 1e-4))
            return NamedValue.Refuse("resource-limited", $"Reducing the argument modulo the lattice{(backward > 0 ? ", with the lattice found from the invariants," : "")} could change the value by about {relative:0.0e+00} relative, so fewer than four digits would be correct.");
        var status = relative > 1e-11 ? ApproximationStatus.Estimate : ApproximationStatus.Numerical;
        var notes = new List<string> { Convention, ApproximationStatuses.StatusLine(status), method, note };
        if (status == ApproximationStatus.Estimate)
            notes.Add($"Reduction: z is ({m}, {n}) periods from the reduced cell, and the rounding in that reduction{(backward > 0 ? " and the backward error of the lattice" : "")} could change the value by about {relative:0.0e+00} relative.");
        return NamedValue.Ok(value, status, notes.ToArray());
    }

    /// <summary>
    /// ℘, ℘′, ζ and log σ at w in the reduced cell of the basis r₁, r₃ = τr₁ (|Re w|, |Im w| measured in the basis at most about 1/2), from θ₁(v | τ) with v = πw/(2r₁):
    /// with a = e^(2iv), b = p/a and L_k = 1/(1 − p^k), θ₁′/θ₁ = cot v − 2i Σ L_k((pa)^k − b^k) and log(θ₁(v)/θ₁′(0)) = log sin v + Σ log(1 − pⁿa) + log(1 − pⁿ⁻¹b) − 2 log(1 − pⁿ).
    /// </summary>
    private static (Complex P, Complex DP, Complex Zeta, Complex LogSigma) Cell(Complex r1, Complex tau, Complex eta1, Complex w)
    {
        var c = Math.PI / (2 * r1);
        var v = c * w;
        // p and p' are even and odd, zeta and sigma odd; with Im v >= 0 every power below is at most 1 in modulus.
        var flip = v.Imaginary < 0;
        if (flip)
        {
            v = -v;
            w = -w;
        }
        var twoPiITau = new Complex(0, 2 * Math.PI) * tau;
        var nome = Complex.Exp(twoPiITau);
        var a = Complex.Exp(2 * I * v);
        var b = Complex.Exp(twoPiITau - 2 * I * v);
        var pa = Complex.Exp(twoPiITau + 2 * I * v);
        Complex cot, csc2, logSin;
        if (v.Imaginary < 1)
        {
            var sin = Complex.Sin(v);
            cot = Complex.Cos(v) / sin;
            csc2 = 1 / (sin * sin);
            logSin = Complex.Log(sin);
        }
        else
        {
            // sin v = e^(-iv)(a - 1)/(2i), with |a| < e^(-2), so nothing overflows however large Im v is.
            var oneMinusA = 1 - a;
            cot = -I * (1 + a) / oneMinusA;
            csc2 = -4 * a / (oneMinusA * oneMinusA);
            logSin = -I * v + Complex.Log((a - 1) / (2 * I));
        }
        Complex s1 = Complex.Zero, s2 = Complex.Zero, s3 = Complex.Zero, logProduct = Complex.Zero;
        Complex nomeK = nome, paK = pa, bK = b, nomeB = b;
        for (var k = 1; k <= 2000; k++)
        {
            var lk = 1 / (1 - nomeK);
            var minus = paK - bK;
            var plus = paK + bK;
            s1 += lk * minus;
            s2 += k * lk * plus;
            s3 += (double)k * k * lk * minus;
            // n = k: log(1 - p^n a) + log(1 - p^(n-1) b) - 2 log(1 - p^n), with p^n a = paK's first factor walk below.
            logProduct += Complex.Log(1 - nomeK * a) + Complex.Log(1 - nomeB) - 2 * Complex.Log(1 - nomeK);
            var largest = Math.Max(Math.Max(paK.Magnitude, bK.Magnitude), Math.Max(nomeB.Magnitude, nomeK.Magnitude));
            if (largest * k * k < 1e-20) break;
            nomeK *= nome;
            paK *= pa;
            bK *= b;
            nomeB *= nome;
        }
        var zeta = eta1 * w / r1 + c * (cot - 2 * I * s1);
        var p = -eta1 / r1 + c * c * (csc2 - 4 * s2);
        var dp = -c * c * c * (2 * csc2 * cot + 8 * I * s3);
        var logSigma = -Complex.Log(c) + eta1 * w * w / (2 * r1) + logSin + logProduct;
        if (flip)
        {
            zeta = -zeta;
            dp = -dp;
            logSigma += new Complex(0, Math.PI);
        }
        return (p, dp, zeta, logSigma);
    }

    // ---------------------------------------------------------------- invariants, periods, roots

    /// <summary>One quantity of the lattice with half-periods ω₁, ω₃: <c>g2</c>, <c>g3</c>, <c>eta1</c>, <c>eta3</c>, <c>delta</c>, <c>e1</c>, <c>e2</c>, <c>e3</c>.</summary>
    public static NamedValue OfHalfPeriods(string what, Complex omega1, Complex omega3)
    {
        if (!Finite(omega1) || !Finite(omega3)) return NamedValue.Refuse("domain:outside-supported", "The half-periods must be finite.");
        var lattice = Resolve(omega1, omega3, out var refusal);
        if (lattice is null) return refusal!;
        if (what == "delta")
        {
            if (lattice.LogDelta.Real > 709) return NamedValue.Refuse("resource-limited", "Delta is larger than the largest double.");
            if (lattice.LogDelta.Real < -708) return NamedValue.Refuse("resource-limited:underflow", "Delta is smaller than the smallest normal double, although the lattice is not degenerate.");
        }
        var value = what switch
        {
            "g2" => lattice.G2,
            "g3" => lattice.G3,
            "eta1" => lattice.Eta1,
            "eta3" => lattice.Eta3,
            "delta" => Complex.Exp(lattice.LogDelta),
            "e1" => Root(lattice, 1),
            "e2" => Root(lattice, 2),
            "e3" => Root(lattice, 3),
            _ => throw new ArgumentException("invalid:kind: The quantity must be one of g2, g3, eta1, eta3, delta, e1, e2, e3."),
        };
        return NamedValue.Ok(value, ApproximationStatus.Numerical, Convention, ApproximationStatuses.StatusLine(ApproximationStatus.Numerical),
            "Method: Gauss-reduced basis; g2 and g3 from the Eisenstein series E4 and E6, eta1 from E2 and eta3 = zeta(r3) from the theta series, Delta from the eta product (pi/r1)^12 q prod(1 - q^n)^24, and e_j = p(w_j) in the reduced cell.",
            OrientationNote(lattice));
    }

    /// <summary>e_j = ℘(ω_j) for j = 1, 2, 3 (ω₂ = −ω₁ − ω₃): ω_j is congruent modulo 2Λ to one of r₁, r₃, r₁ + r₃, where ℘ is evaluated with no reduction error.</summary>
    private static Complex Root(Lattice lattice, int j)
    {
        // w1 = b3 r1 - b1 r3 and w3 = -a3 r1 + a1 r3.
        var (u1, u3) = j switch
        {
            1 => (lattice.B3, -lattice.B1),
            3 => (-lattice.A3, lattice.A1),
            _ => (-lattice.B3 + lattice.A3, lattice.B1 - lattice.A1),
        };
        var half = Math.Abs(u1 % 2) * lattice.Reduced1 + Math.Abs(u3 % 2) * lattice.Reduced3;
        return Cell(lattice.Reduced1, lattice.Tau, lattice.EtaReduced1, half).P;
    }

    /// <summary>One quantity of the lattice with invariants g₂, g₃: <c>omega1</c>, <c>omega3</c>, <c>eta1</c>, <c>eta3</c>, <c>delta</c>, <c>e1</c>, <c>e2</c>, <c>e3</c>.</summary>
    public static NamedValue OfInvariants(string what, Complex g2, Complex g3)
    {
        if (!Finite(g2) || !Finite(g3)) return NamedValue.Refuse("domain:outside-supported", "The invariants must be finite.");
        var disc = ExactDiscriminant(g2, g3);
        if (disc.Mantissa == Complex.Zero) return DegenerateRefusal();
        if (what == "delta")
        {
            var (delta, lossless) = RoundedDiscriminant(g2, g3);
            if (!Finite(delta)) return NamedValue.Refuse("resource-limited", "Delta is larger than the largest double.");
            if (delta.Magnitude < 2.2250738585072014e-308) return NamedValue.Refuse("resource-limited:underflow", "Delta is smaller than the smallest normal double, although it is not zero.");
            // Exact only when the double holds every bit of the exact value; otherwise it is the correctly rounded value.
            return lossless
                ? NamedValue.Ok(delta, ApproximationStatus.Exact, Convention, "Delta = g2^3 - 27 g3^2, computed exactly from the given g2 and g3; the double holds it exactly.")
                : NamedValue.Ok(delta, ApproximationStatus.Numerical, Convention, ApproximationStatuses.StatusLine(ApproximationStatus.Numerical), "Delta = g2^3 - 27 g3^2, computed exactly from the given g2 and g3 and rounded once to the nearest double.");
        }
        var found = LatticeOf(g2, g3, disc, out var refusal);
        if (found is null) return refusal!;
        var (lattice, backward, route) = found.Value;
        var realCase = g2.Imaginary == 0 && g3.Imaginary == 0 && disc.Mantissa.Real > 0;
        var (w1, w3) = realCase ? Rectangular(lattice) : (lattice.Omega1, lattice.Omega3);
        if (realCase && (w1 != lattice.Omega1 || w3 != lattice.Omega3))
        {
            lattice = Resolve(w1, w3, out refusal);
            if (lattice is null) return refusal!;
        }
        var value = what switch
        {
            "omega1" => lattice.Omega1,
            "omega3" => lattice.Omega3,
            "eta1" => lattice.Eta1,
            "eta3" => lattice.Eta3,
            "e1" => Root(lattice, 1),
            "e2" => Root(lattice, 2),
            "e3" => Root(lattice, 3),
            _ => throw new ArgumentException("invalid:kind: The quantity must be one of omega1, omega3, eta1, eta3, delta, e1, e2, e3."),
        };
        var note = realCase
            ? "Lattice: real with Delta > 0 (rectangular): e1 > e2 > e3, w1 > 0 real and w3 positive imaginary (DLMF 23.5)."
            : "Lattice: no real ordering of the roots; the half-periods are a basis with Im(w3/w1) > 0 and the roots are e_j = p(w_j).";
        // The half-periods move with the backward error; past 1e-11 the value is labelled an estimate and past 1e-4 LatticeOf has refused.
        var status = backward > 1e-11 ? ApproximationStatus.Estimate : ApproximationStatus.Numerical;
        return NamedValue.Ok(value, status, Convention, ApproximationStatuses.StatusLine(status), "Method: " + route + ".", note, BackwardNote(backward));
    }

    /// <summary>For a rectangular lattice, the basis with w1 real and positive and w3 on the positive imaginary axis, taken from the reduced basis.</summary>
    private static (Complex, Complex) Rectangular(Lattice lattice)
    {
        Complex? real = null, imaginary = null;
        foreach (var r in new[] { lattice.Reduced1, lattice.Reduced3 })
        {
            if (Math.Abs(r.Imaginary) <= 1e-12 * Math.Abs(r.Real)) real = new Complex(Math.Abs(r.Real), 0);
            else if (Math.Abs(r.Real) <= 1e-12 * Math.Abs(r.Imaginary)) imaginary = new Complex(0, Math.Abs(r.Imaginary));
        }
        return real is { } a && imaginary is { } b ? (a, b) : (lattice.Omega1, lattice.Omega3);
    }

    private static bool Finite(Complex z) => double.IsFinite(z.Real) && double.IsFinite(z.Imaginary);

    // ---------------------------------------------------------------- the lattice of given invariants

    /// <summary>
    /// The lattice with invariants g₂, g₃ and the backward error of the half-periods found: the largest of the relative errors with which they reproduce g₂, g₃
    /// (measured against max(|g₂|^(1/4), |g₃|^(1/6))) and Δ.
    /// </summary>
    private static (Lattice Lattice, double Backward, string Route)? LatticeOf(Complex g2, Complex g3, (Complex Mantissa, int Exponent) disc, out NamedValue? refusal)
    {
        refusal = null;
        // Scale by a power of two to invariants of unit size, exactly; the lattice of (g2 2^(-4k), g3 2^(-6k)) is 2^k times the lattice of (g2, g3).
        var size = Math.Max(Math.Pow(Complex.Abs(g2), 0.25), Math.Pow(Complex.Abs(g3), 1.0 / 6));
        var k = (int)Math.Round(Math.Log2(size));
        var h2 = new Complex(Math.ScaleB(g2.Real, -4 * k), Math.ScaleB(g2.Imaginary, -4 * k));
        var h3 = new Complex(Math.ScaleB(g3.Real, -6 * k), Math.ScaleB(g3.Imaginary, -6 * k));
        var logDisc = Complex.Log(disc.Mantissa) + disc.Exponent * Math.Log(2);
        var logDiscScaled = logDisc - 12 * k * Math.Log(2);
        (Complex W1, Complex W3)? basis;
        string route;
        var logJ = h2 == Complex.Zero ? double.NegativeInfinity : Math.Log(1728) + 3 * Math.Log(h2.Magnitude) - logDiscScaled.Real;
        if (h3 != Complex.Zero && logJ > Math.Log(1e5))
        {
            basis = TallBasis(h2, h3, logDiscScaled);
            route = "half-periods from the modular invariant j = 1728 g2^3/Delta, with Delta formed exactly from the given g2 and g3, solved for tau by Newton's method on its q-series";
            if (basis is null)
            {
                refusal = NamedValue.Refuse("resource-limited", "Newton's method for tau from the modular invariant j did not converge.");
                return null;
            }
        }
        else
        {
            var real = g2.Imaginary == 0 && g3.Imaginary == 0 && disc.Mantissa.Real > 0;
            basis = HalfPeriodsOf(h2, h3, real, out refusal);
            if (basis is null) return null;
            basis = Polish(basis.Value.W1, basis.Value.W3, h2, h3);
            route = "half-periods from Carlson R_F of the differences of the roots of 4t^3 - g2 t - g3, refined by Newton's method on g2 and g3 through the Eisenstein series";
        }
        var w1 = basis.Value.W1 * Math.ScaleB(1.0, -k);
        var w3 = basis.Value.W3 * Math.ScaleB(1.0, -k);
        var lattice = Resolve(w1, w3, out refusal);
        if (lattice is null) return null;
        var backward = Math.Max(
            Math.Max((lattice.G2 - g2).Magnitude / Math.Pow(size, 4), (lattice.G3 - g3).Magnitude / Math.Pow(size, 6)),
            (Complex.Exp(lattice.LogDelta - logDisc) - 1).Magnitude);
        // The check itself is rounded, so a lattice found from invariants is never treated as exact.
        backward = Math.Max(backward, Rounding);
        if (!(backward <= 1e-4))
        {
            refusal = NamedValue.Refuse("resource-limited", $"The half-periods found reproduce the invariants only to a relative error of {backward:0.0e+00}.");
            return null;
        }
        return (lattice, backward, route);
    }

    /// <summary>
    /// For a tall cell: τ with j(τ) = E₄³/(q∏(1 − qⁿ)²⁴) = 1728g₂³/Δ by Newton's method on 3 log E₄ − log(q∏(1 − qⁿ)²⁴) − log j, whose derivative is −2πi E₆/E₄
    /// (Ramanujan's q dE₄/dq = (E₂E₄ − E₆)/3), from τ₀ = i log j/(2π); then c² = (π/(2ω₁))² = (9/2)(g₃/g₂)(E₄/E₆), from g₂ = (4/3)c⁴E₄ and g₃ = (8/27)c⁶E₆.
    /// </summary>
    private static (Complex, Complex)? TallBasis(Complex h2, Complex h3, Complex logDisc)
    {
        var target = Math.Log(1728) + 3 * Complex.Log(h2) - logDisc;
        var tau = I * target / (2 * Math.PI);
        var converged = false;
        for (var iteration = 0; iteration < 60 && !converged; iteration++)
        {
            if (!(tau.Imaginary > 0.5)) return null;
            var s = Eisenstein(tau);
            var f = 3 * Complex.Log(s.E4) - s.LogEta24 - target;
            var step = f / (new Complex(0, -2 * Math.PI) * s.E6 / s.E4);
            tau -= step;
            converged = step.Magnitude <= 1e-15 * tau.Magnitude;
        }
        if (!converged || !(tau.Imaginary > 0.5)) return null;
        var series = Eisenstein(tau);
        var c = Complex.Sqrt(4.5 * (h3 / h2) * (series.E4 / series.E6));
        var w1 = Math.PI / (2 * c);
        return Finite(w1) && Finite(tau * w1) ? (w1, tau * w1) : null;
    }

    /// <summary>
    /// Newton's method on (c², τ) for g₂ = (4/3)c⁴E₄(τ) and g₃ = (8/27)c⁶E₆(τ) in the reduced basis of (ω₁, ω₃), with the τ-derivatives from Ramanujan's identities
    /// q dE₂/dq-free forms q dE₄/dq = (E₂E₄ − E₆)/3 and q dE₆/dq = (E₂E₆ − E₄²)/2; a step is kept only when it lowers the residual. The result is mapped back to the
    /// basis given.
    /// </summary>
    private static (Complex, Complex) Polish(Complex omega1, Complex omega3, Complex h2, Complex h3)
    {
        var red = Reduce(omega1, omega3);
        var cStart = Math.PI / (2 * red.R1);
        var s = cStart * cStart;
        var tau = red.R3 / red.R1;
        var twoPiI = new Complex(0, 2 * Math.PI);
        double Residual(Complex ss, Complex tt, out Complex f2, out Complex f3, out EisensteinSeries e)
        {
            e = Eisenstein(tt);
            f2 = 4.0 / 3 * ss * ss * e.E4 - h2;
            f3 = 8.0 / 27 * ss * ss * ss * e.E6 - h3;
            return Math.Max(f2.Magnitude, f3.Magnitude);
        }
        var residual = Residual(s, tau, out var r2, out var r3, out var series);
        for (var iteration = 0; iteration < 8 && residual > 0; iteration++)
        {
            var a = 8.0 / 3 * s * series.E4;
            var b = 4.0 / 3 * s * s * twoPiI * (series.E2 * series.E4 - series.E6) / 3;
            var c = 8.0 / 9 * s * s * series.E6;
            var d = 8.0 / 27 * s * s * s * twoPiI * (series.E2 * series.E6 - series.E4 * series.E4) / 2;
            var det = a * d - b * c;
            var nextS = s - (r2 * d - b * r3) / det;
            var nextTau = tau - (a * r3 - c * r2) / det;
            if (!Finite(nextS) || !Finite(nextTau) || !(nextTau.Imaginary > 0.5)) break;
            var next = Residual(nextS, nextTau, out var n2, out var n3, out var nextSeries);
            if (!(next < residual)) break;
            (s, tau, residual, r2, r3, series) = (nextS, nextTau, next, n2, n3, nextSeries);
        }
        var cNew = Complex.Sqrt(s);
        if ((cNew + cStart).Magnitude < (cNew - cStart).Magnitude) cNew = -cNew;
        var r1 = Math.PI / (2 * cNew);
        var r3New = tau * r1;
        return (red.B3 * r1 - red.B1 * r3New, -red.A3 * r1 + red.A1 * r3New);
    }

    /// <summary>The roots e of 4t³ − g₂t − g₃ with Cardano's formula, polished by Newton's method.</summary>
    private static Complex[] Roots(Complex g2, Complex g3)
    {
        var p = -g2 / 4;
        var q = -g3 / 4;
        var d = Complex.Sqrt(q * q / 4 + p * p * p / 27);
        var a = -q / 2 + d;
        var b = -q / 2 - d;
        var cube = Complex.Abs(a) >= Complex.Abs(b) ? a : b;
        var u = Complex.Pow(cube, 1.0 / 3);
        var roots = new Complex[3];
        for (var k = 0; k < 3; k++)
        {
            var w = u * Complex.FromPolarCoordinates(1, 2 * Math.PI * k / 3);
            var t = w == Complex.Zero ? Complex.Zero : w - p / (3 * w);
            for (var i = 0; i < 4; i++)
            {
                var f = 4 * t * t * t - g2 * t - g3;
                var df = 12 * t * t - g2;
                if (df != Complex.Zero) t -= f / df;
            }
            roots[k] = t;
        }
        return roots;
    }

    /// <summary>A first basis of the lattice of invariants of unit size: R_F(0, e_j − e_k, e_j − e_l), chosen among the candidates by recomputing the invariants.</summary>
    private static (Complex W1, Complex W3)? HalfPeriodsOf(Complex g2, Complex g3, bool rectangular, out NamedValue? refusal)
    {
        refusal = null;
        var roots = Roots(g2, g3);
        if (rectangular)
        {
            var r = roots.Select(t => t.Real).OrderByDescending(t => t).ToArray();
            var w1 = CarlsonIntegrals.RF(Complex.Zero, r[0] - r[1], r[0] - r[2]);
            var w3 = CarlsonIntegrals.RF(Complex.Zero, r[0] - r[2], r[1] - r[2]);
            if (w1.IsRefusal) { refusal = w1; return null; }
            if (w3.IsRefusal) { refusal = w3; return null; }
            return (w1.Value, Complex.ImaginaryOne * w3.Value);
        }
        var differences = new List<Complex>();
        for (var i = 0; i < 3; i++)
            for (var j = 0; j < 3; j++)
                if (i != j) differences.Add(roots[i] - roots[j]);
        var candidates = new List<Complex>();
        for (var i = 0; i < differences.Count; i++)
            for (var j = i + 1; j < differences.Count; j++)
            {
                var rf = CarlsonIntegrals.RF(Complex.Zero, differences[i], differences[j]);
                if (rf.IsRefusal) continue;
                foreach (var phase in new[] { Complex.One, Complex.ImaginaryOne, -Complex.One, -Complex.ImaginaryOne })
                    candidates.Add(rf.Value * phase);
            }
        var best = double.MaxValue;
        (Complex, Complex)? found = null;
        foreach (var a in candidates)
            foreach (var b in candidates)
            {
                var ratio = b / a;
                if (ratio.Imaginary <= 1e-9 * Complex.Abs(ratio)) continue;
                if (!InvariantsOf(a, b, out var h2, out var h3)) continue;
                var error = Math.Max(Complex.Abs(h2 - g2), Complex.Abs(h3 - g3));
                if (error < best)
                {
                    best = error;
                    found = (a, b);
                }
            }
        // A loose test: Newton's method refines the basis, and the backward error of the result decides.
        if (found is null || best > 1e-4)
        {
            refusal = NamedValue.Refuse("resource-limited", "No basis of the lattice could be identified from the Carlson periods of this pair of invariants.");
            return null;
        }
        return found;
    }

    private static bool InvariantsOf(Complex omega1, Complex omega3, out Complex g2, out Complex g3)
    {
        var red = Reduce(omega1, omega3);
        var tau = red.R3 / red.R1;
        g2 = g3 = Complex.Zero;
        if (!(tau.Imaginary > 0.5)) return false;
        var series = Eisenstein(tau);
        var c2 = Math.PI / (2 * red.R1) * (Math.PI / (2 * red.R1));
        g2 = 4.0 / 3 * c2 * c2 * series.E4;
        g3 = 8.0 / 27 * c2 * c2 * c2 * series.E6;
        return Finite(g2) && Finite(g3);
    }

    // ---------------------------------------------------------------- lattices and series

    private readonly record struct Reduction(Complex R1, Complex R3, double A1, double B1, double A3, double B3);

    /// <summary>Gauss reduction with integer bookkeeping: r₁ = a₁ω₁ + b₁ω₃ and r₃ = a₃ω₁ + b₃ω₃ (determinant 1), |Re(r₃/r₁)| ≤ 1/2, |r₃/r₁| ≥ 1 and Re r₁ ≥ 0.</summary>
    private static Reduction Reduce(Complex omega1, Complex omega3)
    {
        double a1 = 1, b1 = 0, a3 = 0, b3 = 1;
        var r1 = omega1;
        var r3 = omega3;
        for (var step = 0; step < 5000; step++)
        {
            var tau = r3 / r1;
            var k = Math.Round(tau.Real);
            if (k != 0)
            {
                r3 -= k * r1;
                a3 -= k * a1;
                b3 -= k * b1;
                tau = r3 / r1;
            }
            if (Complex.Abs(tau) >= 1 - 1e-15) break;
            (r1, r3) = (r3, -r1);
            (a1, b1, a3, b3) = (a3, b3, -a1, -b1);
        }
        if (r1.Real < 0 || (r1.Real == 0 && r1.Imaginary < 0))
        {
            (a1, b1, a3, b3) = (-a1, -b1, -a3, -b3);
        }
        // The loop accumulates rounding; the reduced basis is recomputed from its integer coefficients with one rounding per component.
        r1 = new Complex(Exact(0, a1, omega1.Real, b1, omega3.Real), Exact(0, a1, omega1.Imaginary, b1, omega3.Imaginary));
        r3 = new Complex(Exact(0, a3, omega1.Real, b3, omega3.Real), Exact(0, a3, omega1.Imaginary, b3, omega3.Imaginary));
        return new Reduction(r1, r3, a1, b1, a3, b3);
    }

    /// <summary>
    /// z + m·a + n·b with a single rounding up to a term of order 2⁻¹⁰⁶(|m·a| + |n·b|): the products are split exactly with a fused multiply-add and the five
    /// parts summed with Neumaier's compensation.
    /// </summary>
    private static double Exact(double z, double m, double a, double n, double b)
    {
        var h1 = m * a;
        var l1 = Math.FusedMultiplyAdd(m, a, -h1);
        var h2 = n * b;
        var l2 = Math.FusedMultiplyAdd(n, b, -h2);
        double sum = 0, compensation = 0;
        void Add(double t)
        {
            var next = sum + t;
            compensation += Math.Abs(sum) >= Math.Abs(t) ? sum - next + t : t - next + sum;
            sum = next;
        }
        Add(z);
        Add(h1);
        Add(h2);
        Add(l1);
        Add(l2);
        return sum + compensation;
    }

    /// <summary>Orients and reduces the lattice, and computes its invariants, quasi-periods and discriminant.</summary>
    internal static Lattice? Resolve(Complex omega1, Complex omega3, out NamedValue? refusal)
    {
        refusal = null;
        if (omega1 == Complex.Zero || omega3 == Complex.Zero)
        {
            refusal = NamedValue.Refuse("invalid:lattice", "A half-period is zero.");
            return null;
        }
        var ratio = omega3 / omega1;
        if (Math.Abs(ratio.Imaginary) <= 1e-14 * Complex.Abs(ratio))
        {
            refusal = NamedValue.Refuse("invalid:lattice", "w3/w1 is real, so w1 and w3 do not span a lattice; Im(w3/w1) must be nonzero.");
            return null;
        }
        var reoriented = ratio.Imaginary < 0;
        if (reoriented) (omega1, omega3) = (omega3, omega1);
        var red = Reduce(omega1, omega3);
        if (Math.Max(Math.Max(Math.Abs(red.A1), Math.Abs(red.B1)), Math.Max(Math.Abs(red.A3), Math.Abs(red.B3))) > 4e15)
        {
            refusal = NamedValue.Refuse("resource-limited", "The half-periods are too nearly commensurable to reduce the lattice in double precision.");
            return null;
        }
        var (r1, r3) = (red.R1, red.R3);
        var tau = r3 / r1;
        var series = Eisenstein(tau);
        var c = Math.PI / (2 * r1);
        var c2 = c * c;
        var g2 = 4.0 / 3 * c2 * c2 * series.E4;
        var g3 = 8.0 / 27 * c2 * c2 * c2 * series.E6;
        var eta1r = c2 * r1 / 3 * series.E2;
        var eta3r = Cell(r1, tau, eta1r, r3).Zeta;
        var logDelta = 12 * Complex.Log(Math.PI / r1) + series.LogEta24;
        if (!Finite(g2) || !Finite(g3) || !Finite(eta1r) || !Finite(eta3r))
        {
            refusal = NamedValue.Refuse("resource-limited", "The invariants or quasi-periods of this lattice are outside the range of double.");
            return null;
        }
        // w1 = b3 r1 - b1 r3 and w3 = -a3 r1 + a1 r3 (the determinant is 1), and the quasi-period map is additive.
        var eta1 = red.B3 * eta1r - red.B1 * eta3r;
        var eta3 = -red.A3 * eta1r + red.A1 * eta3r;
        return new Lattice(omega1, omega3, reoriented, r1, r3, g2, g3, eta1r, eta3r, eta1, eta3, tau, logDelta, red.A1, red.B1, red.A3, red.B3);
    }

    /// <summary>E₂, E₄, E₆ and log(q∏(1 − qⁿ)²⁴) at τ, q = e^(2πiτ), as Lambert series (DLMF 23.6.2, 23.6.3, 27.7).</summary>
    private readonly record struct EisensteinSeries(Complex E2, Complex E4, Complex E6, Complex LogEta24);

    private static EisensteinSeries Eisenstein(Complex tau)
    {
        var logQ = new Complex(0, 2 * Math.PI) * tau;
        var q = Complex.Exp(logQ);
        Complex s1 = Complex.Zero, s3 = Complex.Zero, s5 = Complex.Zero, logs = Complex.Zero;
        var power = q;
        for (var n = 1; n <= 2000; n++)
        {
            var f = power / (1 - power);
            s1 += n * f;
            s3 += (double)n * n * n * f;
            s5 += Math.Pow(n, 5) * f;
            logs += Complex.Log(1 - power);
            if (power.Magnitude * Math.Pow(n, 5) < 1e-21) break;
            power *= q;
        }
        return new EisensteinSeries(1 - 24 * s1, 1 + 240 * s3, 1 - 504 * s5, logQ + 24 * logs);
    }

    // ---------------------------------------------------------------- the exact discriminant

    /// <summary>A dyadic rational M·2^E, exact for every finite double and closed under sums and products.</summary>
    private readonly record struct Dyadic(BigInteger M, int E)
    {
        public static Dyadic Of(double d)
        {
            if (d == 0) return new Dyadic(BigInteger.Zero, 0);
            var bits = BitConverter.DoubleToInt64Bits(d);
            var exponent = (int)((bits >> 52) & 0x7FF);
            var mantissa = bits & 0xFFFFFFFFFFFFFL;
            if (exponent == 0) exponent = 1;
            else mantissa |= 1L << 52;
            return new Dyadic(bits < 0 ? -mantissa : mantissa, exponent - 1075);
        }

        public static Dyadic operator *(Dyadic a, Dyadic b) => new(a.M * b.M, a.E + b.E);

        public static Dyadic operator *(int k, Dyadic a) => new(k * a.M, a.E);

        public static Dyadic operator +(Dyadic a, Dyadic b)
        {
            if (a.M.IsZero) return b;
            if (b.M.IsZero) return a;
            var e = Math.Min(a.E, b.E);
            return new Dyadic((a.M << (a.E - e)) + (b.M << (b.E - e)), e);
        }

        public static Dyadic operator -(Dyadic a, Dyadic b) => a + new Dyadic(-b.M, b.E);
    }

    /// <summary>
    /// g₂³ − 27g₃² computed exactly from the given doubles and returned as a complex mantissa of at most 62 bits and a power of two, so that it neither overflows
    /// nor loses its relative accuracy where the two terms cancel. The mantissa is zero exactly when the discriminant is zero.
    /// </summary>
    private static (Complex Mantissa, int Exponent) ExactDiscriminant(Complex g2, Complex g3)
    {
        var (re, im) = DiscriminantParts(g2, g3);
        if (re.M.IsZero && im.M.IsZero) return (Complex.Zero, 0);
        var e = re.M.IsZero ? im.E : im.M.IsZero ? re.E : Math.Min(re.E, im.E);
        var mr = re.M.IsZero ? BigInteger.Zero : re.M << (re.E - e);
        var mi = im.M.IsZero ? BigInteger.Zero : im.M << (im.E - e);
        var bits = Math.Max(BigInteger.Abs(mr).GetBitLength(), BigInteger.Abs(mi).GetBitLength());
        var shift = (int)Math.Max(0, bits - 62);
        return (new Complex((double)(mr >> shift), (double)(mi >> shift)), e + shift);
    }

    /// <summary>g₂³ − 27g₃², each part computed exactly and then rounded once to the nearest double, and whether that rounding lost nothing.</summary>
    private static (Complex Value, bool Lossless) RoundedDiscriminant(Complex g2, Complex g3)
    {
        var (re, im) = DiscriminantParts(g2, g3);
        var (r, i) = (Nearest(re), Nearest(im));
        return (new Complex(r, i), (Dyadic.Of(r) - re).M.IsZero && (Dyadic.Of(i) - im).M.IsZero);
    }

    private static (Dyadic Re, Dyadic Im) DiscriminantParts(Complex g2, Complex g3)
    {
        var x = Dyadic.Of(g2.Real);
        var y = Dyadic.Of(g2.Imaginary);
        var u = Dyadic.Of(g3.Real);
        var v = Dyadic.Of(g3.Imaginary);
        // Re g2^3 = x^3 - 3 x y^2, Im g2^3 = 3 x^2 y - y^3, Re g3^2 = u^2 - v^2, Im g3^2 = 2 u v.
        return (x * x * x - 3 * (x * y * y) - 27 * (u * u - v * v), 3 * (x * x * y) - y * y * y - 54 * (u * v));
    }

    /// <summary>The double nearest a dyadic rational: 62 leading bits with a sticky bit for the rest, so that the one conversion to 53 bits rounds correctly.</summary>
    private static double Nearest(Dyadic d)
    {
        if (d.M.IsZero) return 0;
        var magnitude = BigInteger.Abs(d.M);
        var shift = (int)Math.Max(0, magnitude.GetBitLength() - 62);
        var top = magnitude >> shift;
        if (shift > 0 && !(magnitude & ((BigInteger.One << shift) - 1)).IsZero) top |= 1;
        var value = Math.ScaleB((double)(long)top, d.E + shift);
        return d.M.Sign < 0 ? -value : value;
    }
}
