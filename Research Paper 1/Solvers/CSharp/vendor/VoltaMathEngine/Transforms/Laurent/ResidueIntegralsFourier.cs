using System.Numerics;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Transforms.Laurent;

public static partial class ResidueIntegrals
{
    // ---- Fourier-type integrals --------------------------------------------------------------------------------------------------------

    /// <summary>
    /// ∫ R(x) e^{iax} dx over the real line for a real rational R. Jordan's lemma lets the contour close in the upper half-plane for a &gt; 0 and the lower for
    /// a &lt; 0 when the degree of the denominator exceeds that of the numerator by at least one. A simple real pole is indented and the result is the
    /// principal value; a real pole of higher order is refused. a = 0 is the rational case. <paramref name="closure"/>, when given, must be the half-plane
    /// that matches the sign of a, or the call is refused as invalid:wrong-half-plane.
    /// </summary>
    public static ResidueIntegralResult FourierType(ExpressionNode integrand, string variable, double frequency, string? closure = null, ResidueIntegralChecker? checker = null)
    {
        const ResidueIntegralMethod method = ResidueIntegralMethod.FourierType;
        if (!double.IsFinite(frequency)) return ResidueIntegralResult.Refused(method, "invalid:frequency (the frequency must be a finite real number)");
        var side = ParseSide(closure, out var sideRefusal);
        if (sideRefusal is not null) return ResidueIntegralResult.Refused(method, sideRefusal);
        if (frequency == 0)
        {
            if (side != 0) return ResidueIntegralResult.Refused(method, "invalid:wrong-half-plane (the frequency is 0, so no exponential decay selects a half-plane; the rational integral closes in the upper half-plane by the degree condition alone)");
            return RealLineRational(integrand, variable, checker);
        }
        var required = frequency > 0 ? 1 : -1;
        if (side != 0 && side != required)
            return ResidueIntegralResult.Refused(method, $"invalid:wrong-half-plane (for a = {frequency:G6} Jordan's lemma allows closing only in the {(required > 0 ? "upper" : "lower")} half-plane, where e^(iaz) decays; the {(side > 0 ? "upper" : "lower")} half-plane was requested)");

        if (!TrigRationalParser.TryParseRational(integrand, variable, out var parsed, out var why))
            return ResidueIntegralResult.Refused(method, "unsupported:no-contour-method (" + why + ")");
        var r = parsed.Reduced();
        if (!HasRealCoefficients(r.Num) || !HasRealCoefficients(r.Den))
            return ResidueIntegralResult.Refused(method, "unsupported:no-contour-method (the rational factor has non-real coefficients; only real rational factors are handled)");
        var sampler = LaurentArguments.Sampler(integrand, variable);
        Complex Sample(double x) => sampler(new Complex(x, 0)) ?? Complex.NaN;
        if (r.Num.IsZero)
            return Finish(method, "integral", Complex.Zero, Rational.Zero, ApproximationStatus.Exact, [], required > 0 ? "upper half-plane" : "lower half-plane", ["the integrand is zero"],
                new ResidueIntegralProblem(method, Sample, frequency, 0, []), checker, []);

        var excess = r.Den.Degree - r.Num.Degree;
        if (excess < 1)
            return ResidueIntegralResult.Refused(method, $"invalid:degree-condition (the degree of the denominator exceeds that of the numerator by {excess}; Jordan's lemma needs R(z) to tend to 0, which needs an excess of at least 1)");

        var poles = PoleFinder.Find(r.Den);
        if (poles is null) return ResidueIntegralResult.Refused(method, "resource-limited:root-finding (the iteration for the poles did not converge)");
        var refusal = ClassifyPoles(r.Den, poles, out var classes);
        if (refusal is not null) return ResidueIntegralResult.Refused(method, refusal);
        var higher = classes!.Real.FirstOrDefault(p => p.Order > 1);
        if (higher is not null)
            return ResidueIntegralResult.Refused(method, $"divergent:higher-order-real-pole (the factor has a pole of order {higher.Order} at x = {DescribeReal(higher)} on the real axis, where it is not integrable and no principal value is claimed)");

        var inside = required > 0 ? classes.Upper : classes.Lower;
        var roleInside = required > 0 ? "upper half-plane" : "lower half-plane";
        var orientation = required > 0 ? 1.0 : -1.0;
        var used = new List<ResiduePole>();
        var sum = Complex.Zero;
        foreach (var pole in inside)
        {
            var residue = Residue(r, pole, frequency);
            if (!Complex.IsFinite(residue)) return ResidueIntegralResult.Refused(method, "unverified:residue-not-finite");
            sum += orientation * 2 * Math.PI * Complex.ImaginaryOne * residue;
            used.Add(new(pole.Value, pole.Order, residue, roleInside));
        }
        var realResidues = new List<(double, double)>();
        foreach (var pole in classes.Real)
        {
            var residue = Residue(r, pole, frequency);
            if (!Complex.IsFinite(residue)) return ResidueIntegralResult.Refused(method, "unverified:residue-not-finite");
            sum += orientation * Math.PI * Complex.ImaginaryOne * residue;
            used.Add(new(pole.Value, pole.Order, residue, "real axis, indented, half residue"));
            realResidues.Add((pole.Value.Real, PoleResidues.Residue(r.Num, r.Den, pole).Real));
        }
        var kind = classes.Real.Count > 0 ? "principal-value" : excess == 1 ? "improper-convergent" : "integral";
        var lemmas = new List<string>
        {
            $"degree of the denominator exceeds the degree of the numerator by {excess} (at least 1), so R(z) tends to 0 and Jordan's lemma applies: the arc in the {roleInside} contributes nothing because a is {(required > 0 ? "positive" : "negative")} and e^(iaz) decays there",
            $"{inside.Sum(p => p.Order)} pole(s) in the {roleInside} counted with multiplicity"
        };
        if (classes.Real.Count > 0)
            lemmas.Add($"{classes.Real.Count} simple pole(s) on the real axis, each bypassed by a small semicircle that contributes half its residue as the radius shrinks (indentation lemma)");
        var notes = new List<string> { "The residues contain the factor e^(i a p) at each pole p, so the value is not a rational multiple of π and is labelled numerical." };
        return Finish(method, kind, sum, null, ApproximationStatus.Numerical, used, roleInside, lemmas, new ResidueIntegralProblem(method, Sample, frequency, 0, realResidues), checker, notes);
    }

    /// <summary>The residue of R(z) e^{iaz} at the pole.</summary>
    private static Complex Residue(CRat r, Pole pole, double frequency)
        => PoleResidues.Residue(r.Num, r.Den, pole, PoleResidues.ExponentialSeries(frequency, pole.Value, pole.Order));

    /// <summary>+1 for an upper half-plane request, −1 for lower, 0 for none; a refusal string for any other text.</summary>
    private static int ParseSide(string? closure, out string? refusal)
    {
        refusal = null;
        if (string.IsNullOrWhiteSpace(closure)) return 0;
        var text = closure.Trim().ToLowerInvariant();
        if (text is "upper" or "upper half-plane" or "upper-half-plane" or "up") return 1;
        if (text is "lower" or "lower half-plane" or "lower-half-plane" or "down") return -1;
        refusal = $"invalid:closure (the closure \"{closure}\" is not \"upper\" or \"lower\")";
        return 0;
    }
}
