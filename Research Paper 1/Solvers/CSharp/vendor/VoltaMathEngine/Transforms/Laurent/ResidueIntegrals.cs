using System.Globalization;
using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.DifferentialEquations.Analytic;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Transforms.Laurent;

/// <summary>
/// Real definite integrals by residues. Each method checks the hypotheses of the lemma that removes its auxiliary contour before it evaluates anything, finds
/// the poles of the integrand exactly where they are Gaussian rationals and numerically otherwise, and sums residues. The label is exact only when every pole
/// that the sum uses is a verified Gaussian rational and the counts of poles in each region were decided exactly; every other value is numerical. An
/// independent quadrature check runs on every result and a disagreement refuses the result.
/// </summary>
public static partial class ResidueIntegrals
{
    private const double RelativeCheckTolerance = 1e-7;

    // ---- trigonometric rational integrals ----------------------------------------------------------------------------------------------

    /// <summary>∫₀^{2π} R(cos θ, sin θ) dθ for R a rational function of cos kθ and sin kθ with Gaussian-rational constants.</summary>
    public static ResidueIntegralResult TrigonometricRational(ExpressionNode integrand, string variable, ResidueIntegralChecker? checker = null)
    {
        const ResidueIntegralMethod method = ResidueIntegralMethod.TrigonometricRational;
        if (!TrigRationalParser.TryParse(integrand, variable, out var parsed, out var why))
            return ResidueIntegralResult.Refused(method, "unsupported:no-contour-method (" + why + ")");
        var r = parsed.Reduced();
        // ∫ R dθ = ∮ R(z) dz/(iz) = 2π Σ Res(R(z)/z) over the poles inside |z| = 1.
        var h = new CRat(r.Num, r.Den.Mul(ComplexPolyAlgebra.Monomial(1))).Reduced();
        var sampler = LaurentArguments.Sampler(integrand, variable);
        var problem = new ResidueIntegralProblem(method, t => sampler(new Complex(t, 0)) ?? Complex.NaN, 0, 0, []);
        if (r.Num.IsZero) return Finish(method, "integral", Complex.Zero, Rational.Zero, ApproximationStatus.Exact, [], "unit circle", ["the integrand is zero"], problem, checker, []);

        var poles = PoleFinder.Find(h.Den);
        if (poles is null) return ResidueIntegralResult.Refused(method, "resource-limited:root-finding (the iteration for the poles did not converge)");
        foreach (var pole in poles)
        {
            var onCircle = pole.Exact is { } e ? e.NormSquared == Rational.One : Math.Abs(Complex.Abs(pole.Value) - 1) < 1e-9;
            if (onCircle) return ResidueIntegralResult.Refused(method, $"invalid:pole-on-contour (a pole of the integrand lies on the unit circle at z = {Describe(pole)})");
        }
        var expected = ExactCountInsideUnitDisk(h.Den, poles);
        if (expected is null)
        {
            var near = poles.FirstOrDefault(p => Math.Abs(Complex.Abs(p.Value) - 1) < 1e-6);
            return near is not null
                ? ResidueIntegralResult.Refused(method, $"invalid:pole-on-contour (a pole of the integrand is within 1e-6 of the unit circle at z = {Describe(near)}, and the exact zero count cannot separate it)")
                : ResidueIntegralResult.Refused(method, "unverified:pole-location-undecided (the exact count of poles inside the unit circle could not be completed)");
        }
        var inside = poles.Where(p => p.Exact is { } e ? e.NormSquared < Rational.One : Complex.Abs(p.Value) < 1).ToList();
        if (inside.Sum(p => p.Order) != expected.Value)
            return ResidueIntegralResult.Refused(method, $"unverified:pole-location-undecided (the exact count inside the unit circle is {expected}, but the located poles give {inside.Sum(p => p.Order)})");

        var used = new List<ResiduePole>();
        var sum = Complex.Zero;
        var exactSum = ComplexRational.Zero;
        var exact = true;
        foreach (var pole in inside)
        {
            Complex residue;
            if (pole.Exact is { } c)
            {
                var res = PoleResidues.ResidueExact(h.Num, h.Den, c, pole.Order);
                exactSum += res;
                residue = ComplexPoly.ToComplex(res);
            }
            else
            {
                exact = false;
                residue = PoleResidues.Residue(h.Num, h.Den, pole);
            }
            if (!Complex.IsFinite(residue)) return ResidueIntegralResult.Refused(method, "unverified:residue-not-finite");
            sum += residue;
            used.Add(new(pole.Value, pole.Order, residue, "inside"));
        }
        var value = 2 * Math.PI * sum;
        var lemmas = new List<string> { "no pole of the integrand on |z| = 1 (exact zero count by the Schur-Cohn reduction)", $"{expected} pole(s) inside the unit circle counted with multiplicity, matching the located poles" };
        if (exact)
        {
            var twice = exactSum + exactSum;
            if (twice.Im == Rational.Zero) return Finish(method, "integral", value, twice.Re, ApproximationStatus.Exact, used, "unit circle", lemmas, problem, checker, []);
            value = 2 * Math.PI * ComplexPoly.ToComplex(exactSum);
        }
        return Finish(method, "integral", value, null, ApproximationStatus.Numerical, used, "unit circle", lemmas, problem, checker, []);
    }

    // ---- shared finishing --------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The exact number of zeros in the open unit disk. The Schur-Cohn reduction cannot decide a polynomial whose leading and constant coefficients have
    /// equal modulus, which is the usual case for the reciprocal-symmetric denominators of trigonometric integrals, so the count is bracketed instead: the
    /// exact counts inside radius 1−ε and radius 1+ε must agree, and then no zero lies in between and the count for radius 1 is that common value.
    /// </summary>
    private static int? ExactCountInsideUnitDisk(ComplexPoly p, List<Pole> poles)
    {
        if (SchurCohn.CountInsideUnitDisk(p) is { } direct) return direct;
        var gap = Math.Min(0.5, poles.Select(q => Math.Abs(Complex.Abs(q.Value) - 1)).DefaultIfEmpty(0.5).Min());
        if (gap < 1e-9) return null;
        foreach (var divisor in new[] { 2, 3, 5, 7 })
        {
            var epsilon = new Rational((long)Math.Floor(gap / divisor * 1e9), 1_000_000_000);
            if (epsilon <= Rational.Zero) continue;
            var below = SchurCohn.CountInsideUnitDisk(p.Compose(ComplexRational.Zero, Rational.One - epsilon));
            var above = SchurCohn.CountInsideUnitDisk(p.Compose(ComplexRational.Zero, Rational.One + epsilon));
            if (below is { } b && above is { } a && a == b) return b;
        }
        return null;
    }

    private static string Describe(Pole pole) => pole.Exact is { } e ? LaurentArguments.Format(e) : LaurentArguments.Format(pole.Value);

    /// <summary>Runs the cross-check and builds the result; a disagreement beyond the quadrature error refuses the result.</summary>
    private static ResidueIntegralResult Finish(ResidueIntegralMethod method, string kind, Complex value, Rational? exactPi, ApproximationStatus status, List<ResiduePole> poles,
        string closure, IReadOnlyList<string> lemmas, ResidueIntegralProblem problem, ResidueIntegralChecker? checker, List<string> notes)
    {
        QuadratureCheck? check;
        try { check = (checker ?? ResidueIntegralChecks.Default)(problem); }
        catch (NotSupportedException ex) { check = null; notes.Add("The quadrature check could not evaluate the integrand: " + ex.Message); }
        double? difference = null;
        if (check is null) notes.Add("The quadrature cross-check could not be run.");
        else
        {
            difference = Complex.Abs(check.Observed - value);
            var tolerance = Math.Max(20 * check.ErrorEstimate, RelativeCheckTolerance * (1 + Complex.Abs(value)));
            if (!(difference <= tolerance))
                return new ResidueIntegralResult
                {
                    Method = method, Kind = kind, Value = value, Status = ApproximationStatus.Unverified, Poles = poles, Closure = closure, Lemmas = lemmas, Check = check, CheckDifference = difference,
                    Notes = notes,
                    Refusal = string.Create(CultureInfo.InvariantCulture, $"blocked:quadrature-disagreement (the residue value {Format(value)} and the quadrature value {Format(check.Observed)} differ by {difference:G6}, beyond the allowed {tolerance:G3}; {check.Rule})")
                };
            notes.Add(string.Create(CultureInfo.InvariantCulture, $"Quadrature cross-check ({check.Rule}) agrees to {difference:G3} with its own error estimate {check.ErrorEstimate:G3}. It is numerical evidence and does not change the label."));
        }
        return new ResidueIntegralResult
        {
            Method = method, Kind = kind, Value = value, ExactPiMultiple = exactPi, Status = status, Poles = poles, Closure = closure, Lemmas = lemmas, Check = check, CheckDifference = difference, Notes = notes
        };
    }

    private static string Format(Complex c) => Math.Abs(c.Imaginary) <= 1e-12 * (1 + Math.Abs(c.Real)) ? c.Real.ToString("G12", CultureInfo.InvariantCulture) : LaurentArguments.Format(c);
}
