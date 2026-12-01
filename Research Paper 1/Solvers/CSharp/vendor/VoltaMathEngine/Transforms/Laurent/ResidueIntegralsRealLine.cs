using System.Globalization;
using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.DifferentialEquations.Analytic;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Transforms.Laurent;

/// <summary>The poles of a rational function split by the real axis. <see cref="Real"/> holds every pole on the axis.</summary>
internal sealed record PoleClassification(List<Pole> Upper, List<Pole> Lower, List<Pole> Real, bool RealCoefficients);

public static partial class ResidueIntegrals
{
    private const double RealAxisTolerance = 1e-9;

    // ---- rational integrals over the real line -----------------------------------------------------------------------------------------

    /// <summary>
    /// ∫ P(x)/Q(x) dx over the real line by closing in the upper half-plane. The degree of Q must exceed that of P by at least two. A simple real pole is
    /// indented and the result is the Cauchy principal value (half the residue); a real pole of higher order is refused because the principal value is
    /// not claimed there. The integrand must have real coefficients.
    /// </summary>
    public static ResidueIntegralResult RealLineRational(ExpressionNode integrand, string variable, ResidueIntegralChecker? checker = null)
    {
        const ResidueIntegralMethod method = ResidueIntegralMethod.RealLineRational;
        if (!TrigRationalParser.TryParseRational(integrand, variable, out var parsed, out var why))
            return ResidueIntegralResult.Refused(method, "unsupported:no-contour-method (" + why + ")");
        var r = parsed.Reduced();
        if (!HasRealCoefficients(r.Num) || !HasRealCoefficients(r.Den))
            return ResidueIntegralResult.Refused(method, "unsupported:no-contour-method (the integrand has non-real coefficients; only real rational integrands are handled)");
        var sampler = LaurentArguments.Sampler(integrand, variable);
        Complex Sample(double x) => sampler(new Complex(x, 0)) ?? Complex.NaN;
        if (r.Num.IsZero)
            return Finish(method, "integral", Complex.Zero, Rational.Zero, ApproximationStatus.Exact, [], "upper half-plane", ["the integrand is zero"],
                new ResidueIntegralProblem(method, Sample, 0, 0, []), checker, []);

        var excess = r.Den.Degree - r.Num.Degree;
        if (excess < 2)
            return ResidueIntegralResult.Refused(method, $"invalid:degree-condition (the degree of the denominator exceeds that of the numerator by {excess}; the arc at infinity vanishes only when the excess is at least 2)");

        var poles = PoleFinder.Find(r.Den);
        if (poles is null) return ResidueIntegralResult.Refused(method, "resource-limited:root-finding (the iteration for the poles did not converge)");
        var refusal = ClassifyPoles(r.Den, poles, out var classes);
        if (refusal is not null) return ResidueIntegralResult.Refused(method, refusal);
        var higher = classes!.Real.FirstOrDefault(p => p.Order > 1);
        if (higher is not null)
            return ResidueIntegralResult.Refused(method, $"divergent:higher-order-real-pole (the integrand has a pole of order {higher.Order} at x = {DescribeReal(higher)} on the real axis, where it is not integrable and no principal value is claimed)");

        var used = new List<ResiduePole>();
        var sum = Complex.Zero;
        var exact = true;
        var exactSum = ComplexRational.Zero;
        foreach (var pole in classes.Upper)
        {
            var residue = ResidueAt(r, pole, ref exact, ref exactSum, 2);
            if (!Complex.IsFinite(residue)) return ResidueIntegralResult.Refused(method, "unverified:residue-not-finite");
            sum += 2 * Math.PI * Complex.ImaginaryOne * residue;
            used.Add(new(pole.Value, pole.Order, residue, "upper half-plane"));
        }
        var realResidues = new List<(double, double)>();
        foreach (var pole in classes.Real)
        {
            var residue = ResidueAt(r, pole, ref exact, ref exactSum, 1);
            if (!Complex.IsFinite(residue)) return ResidueIntegralResult.Refused(method, "unverified:residue-not-finite");
            sum += Math.PI * Complex.ImaginaryOne * residue;
            used.Add(new(pole.Value, pole.Order, residue, "real axis, indented, half residue"));
            realResidues.Add((pole.Value.Real, residue.Real));
        }
        var kind = classes.Real.Count == 0 ? "integral" : "principal-value";
        var lemmas = new List<string>
        {
            $"degree of the denominator exceeds the degree of the numerator by {excess} (at least 2), so the arc in the upper half-plane contributes nothing as its radius grows",
            $"{classes.Upper.Sum(p => p.Order)} pole(s) in the upper half-plane counted with multiplicity, equal to the number in the lower half-plane (conjugate symmetry of a real integrand)"
        };
        if (classes.Real.Count > 0)
            lemmas.Add($"{classes.Real.Count} simple pole(s) on the real axis, each bypassed by a small upper semicircle that contributes half its residue as the radius shrinks (indentation lemma)");
        var problem = new ResidueIntegralProblem(method, Sample, 0, 0, realResidues);
        var imaginary = sum.Imaginary;
        if (Math.Abs(imaginary) > 1e-9 * (1 + Math.Abs(sum.Real)))
            return ResidueIntegralResult.Refused(method, $"unverified:non-real-value (the residue sum has imaginary part {imaginary:G3} for a real integrand)");
        var value = new Complex(sum.Real, 0);
        if (exact)
        {
            // value = π·(2i·ΣUpper + i·ΣReal), and i·(a + bi) = −b + ai, so the real multiple of π is minus the imaginary part of the weighted sum.
            if (exactSum.Re == Rational.Zero)
                return Finish(method, kind, value, -exactSum.Im, ApproximationStatus.Exact, used, "upper half-plane", lemmas, problem, checker, []);
        }
        else if (classes.Real.Count == 0 && AlgebraicRealLineValue(r, value.Real) is { } form)
        {
            lemmas.Add("the denominator splits over the rationals into quadratic factors and even quartic factors x^4 + p x^2 + m^2, and the residues at the upper roots of each factor are summed exactly in square roots of rationals");
            var finished = Finish(method, kind, value, null, ApproximationStatus.Exact, used, "upper half-plane", lemmas, problem, checker, []);
            return finished.IsRefused ? finished : finished with { ExactForm = form };
        }
        return Finish(method, kind, value, null, ApproximationStatus.Numerical, used, "upper half-plane", lemmas, problem, checker, []);
    }

    private static bool HasRealCoefficients(ComplexPoly p) => p.Coefficients.All(c => c.Im == Rational.Zero);

    /// <summary>The residue of the rational function at a pole. <paramref name="weight"/> scales the exact accumulator (2 for a full residue times 2πi, 1 for half).</summary>
    private static Complex ResidueAt(CRat r, Pole pole, ref bool exact, ref ComplexRational exactSum, int weight)
    {
        if (pole.Exact is { } c)
        {
            var res = PoleResidues.ResidueExact(r.Num, r.Den, c, pole.Order);
            for (var k = 0; k < weight; k++) exactSum += res;
            return ComplexPoly.ToComplex(res);
        }
        exact = false;
        return PoleResidues.Residue(r.Num, r.Den, pole);
    }

    private static string DescribeReal(Pole pole) => pole.Exact is { } e ? LaurentArguments.Format(e) : pole.Value.Real.ToString("G12", CultureInfo.InvariantCulture);

    /// <summary>
    /// Splits the poles by the real axis and checks the split exactly where it can. A Gaussian-rational pole is placed by the sign of its exact imaginary part.
    /// For a real polynomial the count of distinct real zeros comes from an exact Sturm sequence and must equal the number of poles placed on the axis; the
    /// multiplicities above and below the axis must also match, and the multiplicities altogether must equal the degree. Any failure is a refusal string.
    /// </summary>
    internal static string? ClassifyPoles(ComplexPoly den, List<Pole> poles, out PoleClassification? classification)
    {
        classification = null;
        var realCoefficients = HasRealCoefficients(den);
        var upper = new List<Pole>();
        var lower = new List<Pole>();
        var onAxis = new List<Pole>();
        foreach (var pole in poles)
        {
            if (pole.Exact is { } e)
            {
                if (e.Im.Numerator.Sign > 0) upper.Add(pole);
                else if (e.Im.Numerator.Sign < 0) lower.Add(pole);
                else onAxis.Add(pole);
                continue;
            }
            var near = Math.Abs(pole.Value.Imaginary) < RealAxisTolerance * (1 + Complex.Abs(pole.Value));
            if (near)
            {
                if (!realCoefficients)
                    return $"unverified:pole-location-undecided (a pole at {LaurentArguments.Format(pole.Value)} is within {RealAxisTolerance:G1} of the real axis and the polynomial has non-real coefficients, so its side cannot be decided exactly)";
                onAxis.Add(pole);
            }
            else if (pole.Value.Imaginary > 0) upper.Add(pole);
            else lower.Add(pole);
        }
        if (poles.Sum(p => p.Order) != den.Degree)
            return $"unverified:pole-location-undecided (the located poles have total multiplicity {poles.Sum(p => p.Order)}, not the degree {den.Degree})";
        if (realCoefficients)
        {
            var real = new RPoly(den.Coefficients.Select(c => c.Re));
            // Cauchy bound: every real zero lies in [-B, B] with B = 1 + max |c_k / c_n|; B is rounded up to an integer.
            var largest = Rational.Zero;
            for (var k = 0; k < real.Degree; k++)
            {
                var ratio = real[k] / real[real.Degree];
                var magnitude = ratio.Numerator.Sign < 0 ? new Rational(-ratio.Numerator, ratio.Denominator) : ratio;
                if (magnitude > largest) largest = magnitude;
            }
            var bound = Rational.One + largest;
            var rounded = new Rational((bound.Numerator + bound.Denominator - 1) / bound.Denominator, 1);
            var exactCount = SturmLiouvilleRealRoots.CountDistinctRoots(real, -rounded, rounded);
            if (exactCount != onAxis.Count)
                return $"unverified:pole-location-undecided (an exact Sturm count gives {exactCount} distinct real zero(s) but {onAxis.Count} were located on the real axis)";
            if (upper.Sum(p => p.Order) != lower.Sum(p => p.Order))
                return $"unverified:pole-location-undecided (the multiplicity above the real axis is {upper.Sum(p => p.Order)} and below it {lower.Sum(p => p.Order)}, which a real polynomial cannot have)";
        }
        classification = new PoleClassification(upper, lower, onAxis, realCoefficients);
        return null;
    }
}
