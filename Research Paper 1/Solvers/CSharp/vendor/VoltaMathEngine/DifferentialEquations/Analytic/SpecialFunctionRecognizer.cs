using System.Collections.Immutable;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.DifferentialEquations.Analytic;

internal enum SpecialFunctionFamily
{
    None,
    /// <summary>Three regular singular points: the Gauss hypergeometric equation after a Möbius map and a power-law gauge.</summary>
    GaussHypergeometric,
    /// <summary>One regular and one rank-one irregular singular point: Kummer's equation after an affine/inversion map, an exponential-power gauge and a scaling.</summary>
    ConfluentHypergeometric,
    /// <summary>The confluent case whose exponential factor degenerates: x·w″ + c·w′ + d·w = 0, solved by Bessel functions of 2√(d·x).</summary>
    ConfluentBesselType,
    /// <summary>No finite singular point, r linear: w″ = (q·x + p)·w, solved by Airy functions of κ·(x − x0) with κ³ = q.</summary>
    Airy,
    /// <summary>No finite singular point, r quadratic with a positive rational-square leading term: parabolic-cylinder (Weber) equation.</summary>
    ParabolicCylinder
}

internal sealed record SpecialFunctionRecognition(
    SpecialFunctionFamily Family,
    string? Reason,
    ImmutableArray<KeyValuePair<string, Rational>> Parameters,
    RFunc? Substitution,
    bool Verified,
    bool PolynomialSolution,
    AmpStatus Status)
{
    /// <summary>
    /// The logarithmic derivative, in the variable of the equation as given, of the factor G with y = G·u, where u solves the equation the family route
    /// saw (the input after any gauge cleaning, and for the families without a finite singular point after the removal of the first-derivative term).
    /// Zero when the input itself was matched.
    /// </summary>
    internal RFunc OuterGauge { get; init; } = RFunc.Zero;
}

/// <summary>
/// Recognizes second-order equations that are transformations of a classical special-function equation. A recognition is reported only after
/// the original operator has been mapped to the canonical operator with exact rational-function arithmetic and the two compared exactly;
/// anything that does not match, or needs a non-rational parameter, is reported as not recognized rather than approximated.
/// </summary>
internal static class SpecialFunctionRecognizer
{
    internal static SpecialFunctionRecognition Recognize(LinearOde ode)
    {
        if (ode.Order != 2) return None("Only second-order equations are recognized.");
        var direct = RecognizeStructure(ode);
        if (direct.Family != SpecialFunctionFamily.None) return direct;
        // Recognition is gauge-invariant, but the routes read the singular-point structure of the operator as given, and an allowed gauge can
        // disguise it: a power law whose exponents do not sum to zero leaves a point with exponents e and e + 1 and no logarithm (an ordinary point
        // of the canonical equation), and an exponential raises the apparent Poincare rank. Each gauge-cleaned form is exactly gauge-equivalent to
        // the input, and every route still ends in an exact operator comparison, so cleaning can only uncover a recognition, never invent one.
        foreach (var (cleaned, gauge) in GaugeCleanedForms(ode))
        {
            var viaCleaned = RecognizeStructure(cleaned);
            if (viaCleaned.Family != SpecialFunctionFamily.None)
                return viaCleaned with { Parameters = viaCleaned.Parameters.Add(new(GaugeCleanedParameter, Rational.One)), OuterGauge = gauge + viaCleaned.OuterGauge };
        }
        return direct;
    }

    /// <summary>
    /// Present (with value 1) when the recognition was made on a gauge-cleaned form of the input; the exponent and gauge parameters then describe that
    /// form, which differs from the input by a gauge with a rational logarithmic derivative.
    /// </summary>
    internal const string GaugeCleanedParameter = "recognizedOnGaugeCleanedForm";

    /// <summary>
    /// The normal form y = exp(-1/2 ∫ f)·u, which removes every gauge with a rational logarithmic derivative (a finite point with exponents e and
    /// e + 1 and no logarithm becomes ordinary there), and, when infinity still has exponents e and e + 1, that form gauged by (x − s)^(−e) at a
    /// finite singular point s so that infinity has exponents 0 and 1.
    /// </summary>
    private static IEnumerable<(LinearOde Form, RFunc Gauge)> GaugeCleanedForms(LinearOde ode)
    {
        var f = ode.Normalized().P(1);
        var first = f.IsZero ? RFunc.Zero : -(f * RFunc.FromRational(new Rational(1, 2)));
        var normal = f.IsZero ? ode : Gauge(ode, first);
        if (!f.IsZero) yield return (normal, first);
        if (Expand(SingularPointClassifier.AtInfinity(normal)) is not { } pair || Abs(pair[0] - pair[1]) != Rational.One) yield break;
        var finite = SingularPointClassifier.All(normal)
            .Where(p => p.Kind != SingularPointKind.Ordinary && !p.Location.AtInfinity && p.Location.Point is not null)
            .Select(p => p.Location.Point!.Value).ToList();
        if (finite.Count == 0) yield break;
        var low = pair[0] < pair[1] ? pair[0] : pair[1];
        var second = RFunc.FromRational(-low) * new RFunc(RPoly.One, new RPoly([-finite.Min(), Rational.One]));
        yield return (Gauge(normal, second), first + second);
    }

    private static SpecialFunctionRecognition RecognizeStructure(LinearOde ode)
    {
        var points = SingularPointClassifier.All(ode).Where(p => p.Kind != SingularPointKind.Ordinary).ToList();
        if (points.Any(p => p.Location.MinimalPolynomial is not null))
            return None("A singular point is not rational, which no supported canonical form allows.");
        if (points.Count == 3 && points.All(p => p.Kind == SingularPointKind.RegularSingular)) return Gauss(ode, points);
        if (points.Count == 2 && points.Count(p => p.Kind == SingularPointKind.IrregularSingular) == 1) return Confluent(ode, points);
        if (points.Count == 1 && points[0].Location.AtInfinity && points[0].Kind == SingularPointKind.IrregularSingular) return Entire(ode);
        return None("The singular-point structure matches none of the supported canonical equations.");
    }

    private static SpecialFunctionRecognition None(string reason) =>
        new(SpecialFunctionFamily.None, reason, [], null, false, false, AmpStatus.Formal);

    private static LinearOde Gauge(LinearOde ode, RFunc eta)
    {
        var n = ode.Normalized();
        var f = n.P(1);
        var g = n.P(2);
        return LinearOde.SecondOrder(f + RFunc.FromRational(new Rational(2, 1)) * eta, g + f * eta + eta.Derivative() + eta * eta);
    }

    private static RFunc Affine(Rational a, Rational b) => new(new RPoly([b, a]), RPoly.One);

    private static IEnumerable<Rational> RationalRoots(Rational a, Rational b, Rational c)
    {
        if (a == Rational.Zero)
        {
            if (b != Rational.Zero) yield return -c / b;
            yield break;
        }
        var discriminant = b * b - new Rational(4, 1) * a * c;
        if (discriminant == Rational.Zero) { yield return -b / (new Rational(2, 1) * a); yield break; }
        if (!QuadraticField.TryRationalSqrt(discriminant, out var root)) yield break;
        yield return (-b + root) / (new Rational(2, 1) * a);
        yield return (-b - root) / (new Rational(2, 1) * a);
    }

    // ----- Gauss -----

    private static SpecialFunctionRecognition Gauss(LinearOde ode, List<SingularPointClassification> points)
    {
        var s = points.Select(p => p.Location.AtInfinity ? (Rational?)null : p.Location.Point).ToList();
        // Order: finite points first, infinity last.
        s = s.OrderBy(p => p is null ? 1 : 0).ThenBy(p => p ?? Rational.Zero).ToList();
        var s1 = s[0];
        var s2 = s[1];
        var s3 = s[2];
        RFunc phi;
        if (s3 is null)
        {
            phi = Affine(s2!.Value - s1!.Value, s1.Value);
        }
        else
        {
            var c = (s2!.Value - s1!.Value) / (s3.Value - s2.Value);
            // (s3·c·t + s1) / (c·t + 1) sends 0, 1, ∞ to s1, s2, s3.
            phi = new RFunc(new RPoly([s1.Value, s3.Value * c]), new RPoly([Rational.One, c]));
        }
        var inT = ode.Compose(phi);
        var at0 = SingularPointClassifier.AtPoint(inT, Rational.Zero);
        var at1 = SingularPointClassifier.AtPoint(inT, Rational.One);
        var atInf = SingularPointClassifier.AtInfinity(inT);
        var r0 = Expand(at0);
        var r1 = Expand(at1);
        var rInf = Expand(atInf);
        if (r0 is null || r1 is null || rInf is null)
            return None("An exponent is not rational or the exponents coincide in a way that is not covered.");
        // Prefer the exponent 0 at the finite points, which gives the textbook parameters; any choice passes the exact comparison below.
        var e0 = r0.Contains(Rational.Zero) ? Rational.Zero : r0[0];
        var e1 = r1.Contains(Rational.Zero) ? Rational.Zero : r1[0];
        var other0 = r0[0] == e0 ? r0[1] : r0[0];
        var ordered = rInf.OrderBy(x => x).ToList();
        var a = ordered[0] + e0 + e1;
        var b = ordered[1] + e0 + e1;
        var cParameter = Rational.One - (other0 - e0);
        var eta = RFunc.FromRational(e0) * new RFunc(RPoly.One, RPoly.X) + RFunc.FromRational(e1) * new RFunc(RPoly.One, new RPoly([-Rational.One, Rational.One]));
        var reduced = Gauge(inT, eta);
        var canonical = LinearOde.FromPolynomials(
            RPoly.Const(-(a * b)),
            new RPoly([cParameter, -(a + b + Rational.One)]),
            new RPoly([Rational.Zero, Rational.One, -Rational.One]));
        var verified = reduced.SameEquationAs(canonical);
        if (!verified) return None("The transformed operator does not equal the hypergeometric operator.");
        return new(SpecialFunctionFamily.GaussHypergeometric, null,
            [new("a", a), new("b", b), new("c", cParameter), new("exponentAtZero", e0), new("exponentAtOne", e1)],
            phi, true, HasPolynomialType(r0, r1, rInf), AmpStatus.Exact);
    }

    // A solution (prefactor) * polynomial exists when, for some choice of exponent at each finite point,
    // the sum with an exponent at infinity is a non-positive integer.
    private static bool HasPolynomialType(List<Rational> r0, List<Rational> r1, List<Rational> rInf)
    {
        foreach (var e0 in r0)
            foreach (var e1 in r1)
                foreach (var rho in rInf)
                    if (IsNonPositiveInteger(rho + e0 + e1)) return true;
        return false;
    }

    private static List<Rational>? Expand(SingularPointClassification c)
    {
        if (c.Kind != SingularPointKind.RegularSingular || c.NonrationalExponentFactors.Length > 0) return null;
        var list = new List<Rational>();
        foreach (var e in c.Exponents)
            for (var i = 0; i < e.Multiplicity; i++) list.Add(e.Value);
        return list.Count == 2 ? list : null;
    }

    private static Rational Abs(Rational r) => r < Rational.Zero ? -r : r;

    private static bool IsNonPositiveInteger(Rational r) => r.Denominator.IsOne && r <= Rational.Zero;

    // ----- Confluent -----

    private static SpecialFunctionRecognition Confluent(LinearOde ode, List<SingularPointClassification> points)
    {
        var irregular = points.Single(p => p.Kind == SingularPointKind.IrregularSingular);
        var regular = points.Single(p => p.Kind == SingularPointKind.RegularSingular);
        // Rank one gives Kummer/Whittaker; rank one half gives the Bessel-type case (the exponent is a multiple of the square root of x).
        if (irregular.PoincareRank is not { } rank || (rank != Rational.One && rank != new Rational(1, 2)))
            return None("The irregular singular point does not have Poincaré rank one or one half.");
        RFunc phi;
        if (irregular.Location.AtInfinity)
            phi = Affine(Rational.One, regular.Location.Point!.Value);
        else
        {
            var q = irregular.Location.Point!.Value;
            var t0 = regular.Location.AtInfinity ? Rational.Zero : Rational.One / (regular.Location.Point!.Value - q);
            // x = q + 1/(u + t0)
            phi = new RFunc(new RPoly([q * t0 + Rational.One, q]), new RPoly([t0, Rational.One]));
        }
        var inU = ode.Compose(phi);
        var n = inU.Normalized();
        var f = n.P(1);
        var g = n.P(2);
        // Required shape: f = A/x + B, g = C/x² + D/x + E.
        var fx = f * RFunc.FromPoly(RPoly.X);
        var gx = g * RFunc.FromPoly(RPoly.X.Mul(RPoly.X));
        if (fx.Den.Degree != 0 || gx.Den.Degree != 0 || fx.Num.Degree > 1 || gx.Num.Degree > 2)
            return None("The coefficients do not have the shape of a confluent hypergeometric equation.");
        var aCoef = fx.Num[0];
        var bCoef = fx.Num[1];
        var cCoef = gx.Num[0];
        var dCoef = gx.Num[1];
        var eCoef = gx.Num[2];
        foreach (var mu in RationalRoots(Rational.One, bCoef, eCoef).OrderBy(Abs))
            foreach (var nu in RationalRoots(Rational.One, aCoef - Rational.One, cCoef).OrderBy(Abs))
            {
                var eta = RFunc.FromRational(mu) + RFunc.FromRational(nu) * new RFunc(RPoly.One, RPoly.X);
                var gauged = Gauge(inU, eta);
                var gn = gauged.Normalized();
                var f2 = gn.P(1);
                var g2 = gn.P(2);
                var fs = f2 * RFunc.FromPoly(RPoly.X);
                var gs = g2 * RFunc.FromPoly(RPoly.X);
                if (fs.Den.Degree != 0 || gs.Den.Degree != 0 || fs.Num.Degree > 1 || gs.Num.Degree > 0) continue;
                var c = fs.Num[0];
                var beta = fs.Num[1];
                var d = gs.Num[0];
                if (beta == Rational.Zero)
                {
                    var degenerate = LinearOde.FromPolynomials(RPoly.Const(d), RPoly.Const(c), RPoly.X);
                    if (!gauged.SameEquationAs(degenerate)) continue;
                    return new(SpecialFunctionFamily.ConfluentBesselType, null,
                        [new("c", c), new("d", d), new("order", c - Rational.One), new("gaugeExponentialRate", mu), new("gaugePower", nu)], phi, true, false, AmpStatus.Exact);
                }
                var kappa = -Rational.One / beta;
                var scaled = gauged.Compose(Affine(kappa, Rational.Zero));
                var a = d / beta;
                var kummer = LinearOde.FromPolynomials(RPoly.Const(-a), new RPoly([c, -Rational.One]), RPoly.X);
                if (!scaled.SameEquationAs(kummer)) continue;
                return new(SpecialFunctionFamily.ConfluentHypergeometric, null,
                    [new("a", a), new("c", c), new("scale", kappa), new("gaugeExponentialRate", mu), new("gaugePower", nu)],
                    phi, true, IsNonPositiveInteger(a), AmpStatus.Exact);
            }
        return None("No rational gauge reduces the equation to Kummer's equation.");
    }

    // ----- No finite singular point -----

    private static SpecialFunctionRecognition Entire(LinearOde ode)
    {
        var n = ode.Normalized();
        var f = n.P(1);
        var g = n.P(2);
        if (f.Den.Degree != 0 || g.Den.Degree != 0) return None("The coefficients are not polynomials.");
        var r = f * f * RFunc.FromRational(new Rational(1, 4)) + f.Derivative() * RFunc.FromRational(new Rational(1, 2)) - g;
        var reduced = Gauge(ode, -(f * RFunc.FromRational(new Rational(1, 2))));
        var check = reduced.SameEquationAs(LinearOde.SecondOrder(RFunc.Zero, -r));
        if (!check) return None("The reduction to normal form failed its exact check.");
        var poly = r.Num;
        if (poly.Degree == 1)
        {
            var q = poly[1];
            var p0 = poly[0];
            return new(SpecialFunctionFamily.Airy, null, [new("slope", q), new("shift", -p0 / q)], null, true, false, AmpStatus.Exact) { OuterGauge = -(f * RFunc.FromRational(new Rational(1, 2))) };
        }
        if (poly.Degree == 2)
        {
            var s = poly[2];
            var u = poly[1];
            var v = poly[0];
            if (s <= Rational.Zero) return None("A negative leading term needs a complex scaling, which is outside the rational field.");
            if (!QuadraticField.TryRationalSqrt(new Rational(4, 1) * s, out var m))
                return None("The scaling κ² = √(4s) is not rational.");
            var x0 = -u / (new Rational(2, 1) * s);
            var k = v - u * u / (new Rational(4, 1) * s);
            var nuParameter = -new Rational(1, 2) - k / m;
            return new(SpecialFunctionFamily.ParabolicCylinder, null,
                [new("order", nuParameter), new("kappaSquared", m), new("shift", x0)], null, true,
                nuParameter.Denominator.IsOne && nuParameter >= Rational.Zero, AmpStatus.Exact) { OuterGauge = -(f * RFunc.FromRational(new Rational(1, 2))) };
        }
        return None("The reduced equation w″ = r·w has a polynomial r of degree other than one or two.");
    }
}
