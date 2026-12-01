using System.Globalization;
using System.Numerics;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods.Approximation;

namespace VoltaMathEngine.Transforms.Laurent;

public static partial class ResidueIntegrals
{
    // ---- keyhole contours ------------------------------------------------------------------------------------------------------------
    //
    // Convention for both methods: the branch cut of z^β and of log z lies along the positive real axis, with arg z in (0, 2π). So log z = ln|z| + i·arg z,
    // z^β = exp(β·log z), the upper lip of the cut (arg 0) carries the real-axis values and the lower lip (arg 2π) carries them times e^{2πiβ} for z^β and
    // shifted by 2πi for log z. The contour is counter-clockwise: out along the upper lip, round the big circle, back along the lower lip, round the small circle.

    private sealed record KeyholeData(CRat R, int Excess, List<Pole> Poles, Func<double, Complex> Sample);

    /// <summary>The hypotheses shared by both keyhole methods: a real rational integrand, no pole on [0, ∞), and a pole set that is verified.</summary>
    private static ResidueIntegralResult? PrepareKeyhole(ResidueIntegralMethod method, ExpressionNode integrand, string variable, out KeyholeData? data)
    {
        data = null;
        if (!TrigRationalParser.TryParseRational(integrand, variable, out var parsed, out var why))
            return ResidueIntegralResult.Refused(method, "unsupported:no-contour-method (" + why + ")");
        var r = parsed.Reduced();
        if (!HasRealCoefficients(r.Num) || !HasRealCoefficients(r.Den))
            return ResidueIntegralResult.Refused(method, "unsupported:no-contour-method (the rational factor has non-real coefficients; only real rational factors are handled)");
        var sampler = LaurentArguments.Sampler(integrand, variable);
        Complex Sample(double x) => sampler(new Complex(x, 0)) ?? Complex.NaN;
        if (r.Num.IsZero)
        {
            data = new KeyholeData(r, int.MaxValue, [], Sample);
            return null;
        }
        var poles = PoleFinder.Find(r.Den);
        if (poles is null) return ResidueIntegralResult.Refused(method, "resource-limited:root-finding (the iteration for the poles did not converge)");
        var refusal = ClassifyPoles(r.Den, poles, out var classes);
        if (refusal is not null) return ResidueIntegralResult.Refused(method, refusal);
        foreach (var pole in classes!.Real)
        {
            var onPositiveAxis = pole.Exact is { } e ? e.Re.Numerator.Sign >= 0 : pole.Value.Real >= 0;
            if (onPositiveAxis)
                return ResidueIntegralResult.Refused(method, $"invalid:pole-on-positive-axis (the integrand has a pole at x = {DescribeReal(pole)} on [0, ∞), which is the integration path itself and the branch cut)");
        }
        data = new KeyholeData(r, r.Den.Degree - r.Num.Degree, poles, Sample);
        return null;
    }

    private static string KeyholeRole(Pole pole) => pole.Value.Imaginary > 0 ? "upper half-plane" : pole.Value.Imaginary < 0 ? "lower half-plane" : "negative real axis (arg = π)";

    /// <summary>
    /// ∫₀^∞ x^(α−1) R(x) dx for a real rational R with no pole on [0, ∞), 0 &lt; α &lt; (degree of denominator − degree of numerator) and α not an integer.
    /// Around the keyhole, (1 − e^{2πiα})·I = 2πi·Σ Res(z^(α−1) R(z)) over every pole of R, so I = 2πi/(1 − e^{2πiα}) · Σ Res, which equals
    /// −π e^{−iπα}/sin(πα) · Σ Res. The branch cut and the argument range are stated in the notes of the result.
    /// </summary>
    public static ResidueIntegralResult KeyholePower(ExpressionNode integrand, string variable, double alpha, ResidueIntegralChecker? checker = null)
    {
        const ResidueIntegralMethod method = ResidueIntegralMethod.KeyholePower;
        if (!double.IsFinite(alpha)) return ResidueIntegralResult.Refused(method, "invalid:alpha-range (the exponent α must be a finite real number)");
        var failure = PrepareKeyhole(method, integrand, variable, out var data);
        if (failure is not null) return failure;
        var problem = new ResidueIntegralProblem(method, data!.Sample, 0, alpha, []);
        var closure = "keyhole around the positive real axis";
        if (data.R.Num.IsZero)
            return Finish(method, "integral", Complex.Zero, Numerics.Rational.Zero, ApproximationStatus.Exact, [], closure, ["the integrand is zero"], problem, checker, []);
        if (!(alpha > 0 && alpha < data.Excess))
            return ResidueIntegralResult.Refused(method, string.Create(CultureInfo.InvariantCulture, $"invalid:alpha-range (the integral converges only for 0 < α < {data.Excess}, the excess of the degree of the denominator over the numerator; α = {alpha:G6} was given)"));
        if (alpha == Math.Floor(alpha))
            return ResidueIntegralResult.Refused(method, "invalid:alpha-integer (for an integer α the factor 1 − e^(2πiα) vanishes and one keyhole with x^(α−1) gives no information; use the logarithm form, cxlogint, for ∫ R(x) dx)");

        var used = new List<ResiduePole>();
        var sum = Complex.Zero;
        foreach (var pole in data.Poles)
        {
            var residue = PoleResidues.Residue(data.R.Num, data.R.Den, pole, PoleResidues.PowerSeries(alpha - 1, pole.Value, pole.Order));
            if (!Complex.IsFinite(residue)) return ResidueIntegralResult.Refused(method, "unverified:residue-not-finite");
            sum += residue;
            used.Add(new(pole.Value, pole.Order, residue, KeyholeRole(pole)));
        }
        var factor = 2 * Math.PI * Complex.ImaginaryOne / (Complex.One - Complex.Exp(2 * Math.PI * Complex.ImaginaryOne * alpha));
        var value = factor * sum;
        if (Math.Abs(value.Imaginary) > 1e-9 * (1 + Math.Abs(value.Real)))
            return ResidueIntegralResult.Refused(method, $"unverified:non-real-value (the residue sum gives imaginary part {value.Imaginary:G3} for a real integrand)");
        value = new Complex(value.Real, 0);
        var lemmas = new List<string>
        {
            "no pole of R on [0, ∞), which is the integration path and the branch cut (exact sign test for Gaussian-rational poles, an exact Sturm count of real zeros otherwise)",
            string.Create(CultureInfo.InvariantCulture, $"0 < α = {alpha:G6} < {data.Excess}: the small circle contributes a quantity of order ε^α → 0 and the large circle of order R^(α − {data.Excess}) → 0"),
            $"{data.Poles.Sum(p => p.Order)} pole(s) of R counted with multiplicity, all enclosed by the keyhole"
        };
        var notes = new List<string>
        {
            "Branch: z^(α−1) = exp((α−1)·(ln|z| + i·arg z)) with arg z in (0, 2π), so the cut lies along the positive real axis; the lower lip carries the factor e^(2πiα).",
            "Formula: ∫₀^∞ x^(α−1) R(x) dx = 2πi/(1 − e^(2πiα)) · Σ Res(z^(α−1) R(z)) = −π e^(−iπα)/sin(πα) · Σ Res, over all poles of R.",
            "The value involves e^(2πiα) and sin(πα) and is labelled numerical."
        };
        return Finish(method, "integral", value, null, ApproximationStatus.Numerical, used, closure, lemmas, problem, checker, notes);
    }

    /// <summary>
    /// ∫₀^∞ R(x) log x dx and ∫₀^∞ R(x) dx for a real rational R with no pole on [0, ∞) and a degree excess of at least 2. With f(z) = R(z) (log z)² around
    /// the keyhole, ∮ f = −4πi ∫R ln x + 4π² ∫R = 2πi Σ Res(R (log z)²), so with 2πiΣ = A + iB: ∫R dx = A/(4π²) and ∫R ln x = −B/(4π). The value of the result is
    /// ∫R ln x; ∫R dx is <see cref="ResidueIntegralResult.Companion"/>. As a check, f(z) = R(z) log z gives ∫R dx = −Σ Res(R log z) independently, and the two
    /// must agree.
    /// </summary>
    public static ResidueIntegralResult KeyholeLogarithm(ExpressionNode integrand, string variable, ResidueIntegralChecker? checker = null)
    {
        const ResidueIntegralMethod method = ResidueIntegralMethod.KeyholeLogarithm;
        var failure = PrepareKeyhole(method, integrand, variable, out var data);
        if (failure is not null) return failure;
        var problem = new ResidueIntegralProblem(method, data!.Sample, 0, 0, []);
        var closure = "keyhole around the positive real axis";
        if (data.R.Num.IsZero)
            return Finish(method, "integral", Complex.Zero, Numerics.Rational.Zero, ApproximationStatus.Exact, [], closure, ["the integrand is zero"], problem, checker, []);
        if (data.Excess < 2)
            return ResidueIntegralResult.Refused(method, $"invalid:degree-condition (the degree of the denominator exceeds that of the numerator by {data.Excess}; R(x) log x is integrable at infinity and the large circle vanishes only when the excess is at least 2)");

        var used = new List<ResiduePole>();
        var squared = Complex.Zero;
        var single = Complex.Zero;
        foreach (var pole in data.Poles)
        {
            var residue2 = PoleResidues.Residue(data.R.Num, data.R.Den, pole, PoleResidues.LogSeries(pole.Value, 2, pole.Order));
            var residue1 = PoleResidues.Residue(data.R.Num, data.R.Den, pole, PoleResidues.LogSeries(pole.Value, 1, pole.Order));
            if (!Complex.IsFinite(residue2) || !Complex.IsFinite(residue1)) return ResidueIntegralResult.Refused(method, "unverified:residue-not-finite");
            squared += residue2;
            single += residue1;
            used.Add(new(pole.Value, pole.Order, residue2, KeyholeRole(pole)));
        }
        var total = 2 * Math.PI * Complex.ImaginaryOne * squared;
        var plain = total.Real / (4 * Math.PI * Math.PI);
        var logarithmic = -total.Imaginary / (4 * Math.PI);
        var viaSingle = -single;
        if (Math.Abs(viaSingle.Imaginary) > 1e-9 * (1 + Math.Abs(plain)) || Math.Abs(viaSingle.Real - plain) > 1e-9 * (1 + Math.Abs(plain)))
            return ResidueIntegralResult.Refused(method, $"unverified:keyhole-inconsistent (the two keyhole evaluations of ∫R dx disagree: {plain:G10} from R·log²z and {LaurentArguments.Format(viaSingle)} from R·log z)");

        // ∫R dx is a by-product of the same contour, so it gets its own quadrature check by the default rules.
        var companionCheck = ResidueIntegralChecks.Default(new ResidueIntegralProblem(ResidueIntegralMethod.KeyholePower, data.Sample, 0, 1.0, []));
        if (companionCheck is not null && Math.Abs(companionCheck.Observed.Real - plain) > Math.Max(20 * companionCheck.ErrorEstimate, RelativeCheckTolerance * (1 + Math.Abs(plain))))
            return ResidueIntegralResult.Refused(method, string.Create(CultureInfo.InvariantCulture, $"blocked:quadrature-disagreement (the by-product ∫R dx = {plain:G12} and its quadrature value {companionCheck.Observed.Real:G12} differ)"));

        var lemmas = new List<string>
        {
            "no pole of R on [0, ∞), which is the integration path and the branch cut (exact sign test for Gaussian-rational poles, an exact Sturm count of real zeros otherwise)",
            $"degree of the denominator exceeds that of the numerator by {data.Excess} (at least 2): the large circle contributes O(R^(1−{data.Excess}) (ln R)²) → 0, and the small circle O(ε (ln ε)²) → 0",
            $"{data.Poles.Sum(p => p.Order)} pole(s) of R counted with multiplicity, all enclosed by the keyhole"
        };
        var notes = new List<string>
        {
            "Branch: log z = ln|z| + i·arg z with arg z in (0, 2π), so the cut lies along the positive real axis; the lower lip carries log x + 2πi.",
            "Formula: integrating R(z)(log z)² around the keyhole gives −4πi ∫R ln x dx + 4π² ∫R dx = 2πi Σ Res(R (log z)²); the real part gives ∫R dx and the imaginary part gives ∫R ln x dx.",
            string.Create(CultureInfo.InvariantCulture, $"By-product: the integral of R(x) over (0, ∞) is {plain:G15}; the keyhole of R(z) log z gives the same value as −Σ Res(R log z), which agrees."),
            "The values involve logarithms of the poles and are labelled numerical."
        };
        var result = Finish(method, "integral", new Complex(logarithmic, 0), null, ApproximationStatus.Numerical, used, closure, lemmas, problem, checker, notes);
        return result.IsRefused ? result : result with { Companion = new Complex(plain, 0) };
    }
}
