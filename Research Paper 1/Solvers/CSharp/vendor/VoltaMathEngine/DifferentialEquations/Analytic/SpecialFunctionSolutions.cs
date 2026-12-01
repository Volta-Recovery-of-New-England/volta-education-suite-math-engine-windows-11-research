using System.Collections.Immutable;
using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.Amp;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.SpecialFunctions.Hypergeometric;
using Named = VoltaMathEngine.SpecialFunctions.Named;
using Special = VoltaMathEngine.SpecialFunctions.RealSpecialFunctions;

namespace VoltaMathEngine.DifferentialEquations.Analytic;

/// <summary>A value of one solution at a point, or the coded reason it cannot be valued there.</summary>
internal sealed record SolutionValue(Complex Value, string? Refusal)
{
    internal bool Refused => Refusal is not null;

    internal static SolutionValue Ok(Complex value) => new(value, null);

    internal static SolutionValue Refuse(string reason) => new(new Complex(double.NaN, double.NaN), reason);

    internal static SolutionValue From(HypergeometricValue value) =>
        value.Refused ? Refuse(value.Refusal + ": " + value.Detail) : Ok(value.Value);
}

/// <summary>One solution of the recognized equation as a function of its own variable, with the formula it comes from.</summary>
internal sealed record FundamentalSolution(string Formula, string Source, Func<Complex, SolutionValue> At);

/// <summary>
/// The solutions of a recognized equation y'' + f y' + g y = 0: each is y(x) = G(x)·w(T(x)) for a canonical solution w, a change of variable T and a gauge
/// factor G. Two solutions are returned when the canonical pair is a fundamental system for the parameters; otherwise one, and <see cref="MissingSolution"/>
/// holds the coded reason the other is not given. <see cref="Wronskian"/> is the Wronskian of the pair in x, built from the Wronskian formula cited in
/// <see cref="WronskianSource"/> and the chain rule, so it can be compared with the Wronskian of the values.
/// </summary>
internal sealed record FundamentalSystem(
    ImmutableArray<FundamentalSolution> Solutions,
    string? MissingSolution,
    Func<Complex, SolutionValue>? Wronskian,
    string WronskianSource,
    ImmutableArray<string> Notes)
{
    internal bool IsFundamental => Solutions.Length == 2;
}

/// <summary>
/// Builds the fundamental system of a recognized special-function equation. Formulas: the Gauss pairs and Wronskians are DLMF 15.10.2 to 15.10.7, Kummer's
/// pairs are DLMF 13.2.26 and 13.2.40 with the Wronskians 13.2.33 and 13.2.34 and, for an integer c where U is a multiple of M, the pair 13.2.25 with the Wronskian 13.2.35, Bessel is DLMF 10.13.5 with 10.2.2, 10.2.3, 10.5.2 and for the modified
/// case 10.36, 10.25.2, 10.27.4 and 10.28.2, Airy is DLMF 9.2.2 with 9.2.7, and the parabolic-cylinder pair is DLMF 12.7.12 and 12.7.13.
/// </summary>
internal static class SpecialFunctionSolutions
{
    internal const string Unsupported = "unsupported:";

    internal static FundamentalSystem? Build(SpecialFunctionRecognition r)
    {
        if (r.Family == SpecialFunctionFamily.None || !r.Verified) return null;
        var outer = GaugeFactor.TryBuild(r.OuterGauge);
        if (outer is null)
            return new([], Unsupported + "gauge-factor: the factor that relates the equation to its canonical form is not a product of powers and the exponential of a rational function over Q.", null, "", []);
        return r.Family switch
        {
            SpecialFunctionFamily.GaussHypergeometric => Gauss(r, outer),
            SpecialFunctionFamily.ConfluentHypergeometric => Kummer(r, outer),
            SpecialFunctionFamily.ConfluentBesselType => BesselType(r, outer),
            SpecialFunctionFamily.Airy => Airy(r, outer),
            SpecialFunctionFamily.ParabolicCylinder => ParabolicCylinder(r, outer),
            _ => null,
        };
    }

    private static Rational P(SpecialFunctionRecognition r, string name) => r.Parameters.Single(p => p.Key == name).Value;

    private static Rational R(long n) => new(n, 1);

    internal static double D(Rational r) => r.ToDouble();

    /// <summary>The principal logarithm, with a negative real argument taken as the limit from above (a negative zero imaginary part would otherwise pick the other side).</summary>
    internal static Complex LogAbove(Complex x) => Complex.Log(x.Imaginary == 0 ? new Complex(x.Real, 0) : x);

    private static Complex Pow(Complex x, Rational exponent) => exponent == Rational.Zero ? Complex.One : Complex.Exp(D(exponent) * LogAbove(x));

    private static bool IsInteger(Rational r) => r.Denominator.IsOne;

    private static bool IsNonPositiveInteger(Rational r) => r.Denominator.IsOne && r <= Rational.Zero;

    private static Func<Complex, SolutionValue> Hyper(IReadOnlyList<Rational> upper, IReadOnlyList<Rational> lower, Func<Complex, Complex> argument, Func<Complex, Complex>? prefactor = null, CutSide onCut = CutSide.None)
    {
        var a = upper.Select(v => new Complex(D(v), 0)).ToArray();
        var b = lower.Select(v => new Complex(D(v), 0)).ToArray();
        return z =>
        {
            var u = argument(z);
            // On the cut [1, infinity) a side must be chosen. Where the Wronskian of the pair has a fractional power the side must match its logarithm; elsewhere z is approached from above.
            var value = Hypergeometric.Evaluate(a, b, u, side: u.Imaginary == 0 && u.Real >= 1 ? onCut : CutSide.None);
            if (value.Refused) return SolutionValue.From(value);
            return SolutionValue.Ok(prefactor is null ? value.Value : prefactor(z) * value.Value);
        };
    }

    /// <summary>The solution z -> G(x(z))-free canonical function composed with the variable map and gauge: y(x) = outer(x)·factor(t)·w(s).</summary>
    private static Func<Complex, SolutionValue> Compose(Func<Complex, Complex> outer, Func<Complex, Complex> factor, Mobius toVariable, Func<Complex, SolutionValue> canonical)
        => x =>
        {
            var s = toVariable.Apply(x);
            var w = canonical(s);
            return w.Refused ? w : SolutionValue.Ok(outer(x) * factor(s) * w.Value);
        };

    // ----- Gauss -----

    private static FundamentalSystem Gauss(SpecialFunctionRecognition r, Func<Complex, Complex> outer)
    {
        var a = P(r, "a"); var b = P(r, "b"); var c = P(r, "c"); var e0 = P(r, "exponentAtZero"); var e1 = P(r, "exponentAtOne");
        if (!Mobius.TryInverse(r.Substitution, out var toT)) return Unavailable("the change of variable is not a Mobius map");
        Complex Factor(Complex t) => Pow(t, e0) * Pow(Complex.One - t, e1);
        var one = Rational.One;
        var notes = new List<string>
        {
            $"Canonical equation: z(1 - z) w'' + [c - (a + b + 1) z] w' - a b w = 0 with a = {a}, b = {b}, c = {c} (DLMF 15.10.1), z = t(x) the Mobius image of x, and y = t^({e0}) (1 - t)^({e1}) w(t).",
        };
        Func<Complex, SolutionValue> f1, f2;
        Func<Complex, Complex> wronskian;
        string f1Name, f2Name, source, wSource;
        if (!IsInteger(c))
        {
            f1 = Hyper([a, b], [c], z => z, onCut: CutSide.Below);
            f2 = Hyper([a - c + one, b - c + one], [R(2) - c], z => z, z => Pow(z, one - c), CutSide.Below);
            notes.Add("For real z > 1 the functions F(...; z) are the limits from below, the side on which the Wronskian's log(1 - z) is principal.");
            f1Name = "F(a, b; c; z)"; f2Name = "z^(1 - c) F(a - c + 1, b - c + 1; 2 - c; z)";
            source = "DLMF 15.10.2"; wSource = "DLMF 15.10.3: W = (1 - c) z^(-c) (1 - z)^(c - a - b - 1)";
            wronskian = z => D(one - c) * Complex.Exp(-D(c) * LogAbove(z) + D(c - a - b - one) * LogAbove(Complex.One - z));
        }
        else if (!IsInteger(c - a - b))
        {
            var cab = c - a - b;
            f1 = Hyper([a, b], [a + b + one - c], z => Complex.One - z, onCut: CutSide.Below);
            f2 = Hyper([c - a, c - b], [cab + one], z => Complex.One - z, z => Pow(Complex.One - z, cab), CutSide.Below);
            notes.Add("For real z < 0 the functions F(...; 1 - z) are the limits with z approached from above (1 - z from below). Either side gives a fundamental pair here, since c is an integer and the Wronskian is single-valued; this side is the convention.");
            f1Name = "F(a, b; a + b + 1 - c; 1 - z)"; f2Name = "(1 - z)^(c - a - b) F(c - a, c - b; c - a - b + 1; 1 - z)";
            source = "DLMF 15.10.4"; wSource = "DLMF 15.10.5: W = (a + b - c) z^(-c) (1 - z)^(c - a - b - 1)";
            wronskian = z => D(a + b - c) * Complex.Exp(-D(c) * LogAbove(z) + D(cab - one) * LogAbove(Complex.One - z));
            notes.Add("c is an integer, so the pair at z = 0 is not independent; the pair at z = 1 is used instead.");
        }
        else if (!IsInteger(a - b))
        {
            f1 = Hyper([a, a - c + one], [a - b + one], z => Complex.One / z, z => Pow(z, -a), CutSide.Below);
            f2 = Hyper([b, b - c + one], [b - a + one], z => Complex.One / z, z => Pow(z, -b), CutSide.Below);
            notes.Add("For real 0 < z < 1 the functions F(...; 1/z) are the limits with z approached from above (1/z from below). Either side gives a fundamental pair here, since c - a - b is an integer and the Wronskian is single-valued; this side is the convention.");
            f1Name = "z^(-a) F(a, a - c + 1; a - b + 1; 1/z)"; f2Name = "z^(-b) F(b, b - c + 1; b - a + 1; 1/z)";
            source = "DLMF 15.10.6"; wSource = "DLMF 15.10.7: W = (a - b) z^(-c) (z - 1)^(c - a - b - 1)";
            wronskian = z => D(a - b) * Complex.Exp(-D(c) * LogAbove(z) + D(c - a - b - one) * LogAbove(z - Complex.One));
            notes.Add("c and c - a - b are integers, so the pair at z = infinity is used.");
        }
        else
        {
            // All three exponent differences are integers: one member of the pair at z = 0 is a solution, the other has a logarithm (DLMF 15.10.8 to 15.10.10).
            var first = !IsNonPositiveInteger(c)
                ? new FundamentalSolution("F(a, b; c; z)", "DLMF 15.10.2", Hyper([a, b], [c], z => z))
                : new FundamentalSolution("z^(1 - c) F(a - c + 1, b - c + 1; 2 - c; z)", "DLMF 15.10.2", Hyper([a - c + one, b - c + one], [R(2) - c], z => z, z => Pow(z, one - c)));
            var single = new FundamentalSolution(Describe(first.Formula), first.Source, Compose(outer, Factor, toT, first.At));
            return new([single],
                Unsupported + "logarithmic-second-solution: 1 - c, c - a - b and a - b are all integers, so the second solution has a logarithm (DLMF 15.10.8 to 15.10.10); only the first solution is given.",
                null, "", [.. notes]);
        }
        var s1 = new FundamentalSolution(Describe(f1Name), source, Compose(outer, Factor, toT, f1));
        var s2 = new FundamentalSolution(Describe(f2Name), source, Compose(outer, Factor, toT, f2));
        return Pair(s1, s2, outer, Factor, toT, wronskian, wSource, notes);
    }

    private static string Describe(string canonical) => $"G(x) t^e0 (1 - t)^e1 {canonical}";

    /// <summary>W{y1, y2}(x) = H(x)^2 · s'(x) · W_w(s(x)) with H = outer·factor.</summary>
    private static FundamentalSystem Pair(FundamentalSolution s1, FundamentalSolution s2, Func<Complex, Complex> outer, Func<Complex, Complex> factor, Mobius toVariable,
        Func<Complex, Complex> canonicalWronskian, string source, List<string> notes)
    {
        Func<Complex, SolutionValue> wronskian = x =>
        {
            var s = toVariable.Apply(x);
            var h = outer(x) * factor(s);
            return SolutionValue.Ok(h * h * toVariable.Derivative(x) * canonicalWronskian(s));
        };
        return new([s1, s2], null, wronskian, source, [.. notes]);
    }

    private static FundamentalSystem Unavailable(string detail) => new([], Unsupported + "change-of-variable: " + detail + ".", null, "", []);

    // ----- Kummer -----

    private static FundamentalSystem Kummer(SpecialFunctionRecognition r, Func<Complex, Complex> outer)
    {
        var a = P(r, "a"); var c = P(r, "c"); var kappa = P(r, "scale"); var mu = P(r, "gaugeExponentialRate"); var nu = P(r, "gaugePower");
        if (!Mobius.TryInverse(r.Substitution, out var toU)) return Unavailable("the change of variable is not a Mobius map");
        var toS = toU.Scale(Rational.One / kappa);
        // The exponential-power gauge is a function of u, and u = kappa s.
        Complex Factor(Complex s) { var u = D(kappa) * s; return Complex.Exp(D(mu) * u) * Pow(u, nu); }
        var one = Rational.One;
        var aPrime = a - c + one;
        var cPrime = R(2) - c;
        var m1 = Hyper([a], [c], z => z);
        var m2 = Hyper([aPrime], [cPrime], z => z, z => Pow(z, one - c));
        Func<Complex, SolutionValue> u1 = z =>
        {
            // On the negative real axis the value is the limit from above, which is the continuation of the principal branch along that line.
            var side = z.Imaginary == 0 && z.Real < 0 ? CutSide.Above : CutSide.None;
            var value = ConfluentFunctions.TricomiU(new Complex(D(a), 0), new Complex(D(c), 0), z, side);
            return SolutionValue.From(value);
        };
        var notes = new List<string>
        {
            $"Canonical equation: z w'' + (c - z) w' - a w = 0 with a = {a}, c = {c} (DLMF 13.2.1), z = s(x) = u(x)/({kappa}), and y = e^({mu} u) u^({nu}) w(s) with u the affine or inverse change of variable.",
            $"In Whittaker's form the same pair is e^(s/2) s^(-c/2) times the Whittaker functions with kappa = {c / (R(2)) - a} and mu = {(c - one) / (R(2))} (DLMF 13.14.2 and 13.14.3).",
            "U is on its principal branch, with the cut on negative real s; on the cut itself the value is the limit from above.",
        };
        var solutionM = new FundamentalSolution("e^(mu u) u^nu M(a, c, s)", "DLMF 13.2.26", m1);
        var solutionM2 = new FundamentalSolution("e^(mu u) u^nu s^(1 - c) M(a - c + 1, 2 - c, s)", "DLMF 13.2.26", m2);
        var solutionU = new FundamentalSolution("e^(mu u) u^nu U(a, c, s)", "DLMF 13.2.42", u1);

        FundamentalSolution Wrap(FundamentalSolution s) => s with { At = Compose(outer, Factor, toS, s.At) };
        Func<Complex, Complex> exp = s => Complex.Exp(s);
        if (!IsNonPositiveInteger(a) && !IsNonPositiveInteger(c))
        {
            // DLMF 13.2.34 with M = Gamma(c) bold-M: W{M, U} = -Gamma(c) s^(-c) e^s / Gamma(a).
            Complex W(Complex s) => -HypergeometricGamma.Gamma(D(c)) * Complex.Exp(-D(c) * LogAbove(s)) * exp(s) * HypergeometricGamma.ReciprocalGamma(D(a));
            return Pair(Wrap(solutionM), Wrap(solutionU), outer, Factor, toS, W, "DLMF 13.2.34: W{M, U} = -Gamma(c) s^(-c) e^s / Gamma(a)", notes);
        }
        if (!IsInteger(c))
        {
            // a is a non-positive integer: U is proportional to M (DLMF 13.2.7), so the other solution of DLMF 13.2.26 is used.
            // DLMF 13.2.33 with the bold M replaced by M: W{M, s^(1 - c) M(a - c + 1, 2 - c, s)} = (1 - c) s^(-c) e^s.
            Complex W(Complex s) => D(one - c) * Complex.Exp(-D(c) * LogAbove(s)) * exp(s);
            notes.Add("a is a non-positive integer, so M and U are proportional (DLMF 13.2.7); the pair of DLMF 13.2.26 is used.");
            return Pair(Wrap(solutionM), Wrap(solutionM2), outer, Factor, toS, W, "DLMF 13.2.33: W{M, s^(1 - c) M(a - c + 1, 2 - c, s)} = (1 - c) s^(-c) e^s", notes);
        }
        if (IsNonPositiveInteger(c) && !IsNonPositiveInteger(aPrime))
        {
            // c is a non-positive integer: M(a, c, s) is not defined. U(a, c, s) = s^(1 - c) U(a - c + 1, 2 - c, s) (DLMF 13.2.40), and with
            // a' = a - c + 1 and c' = 2 - c the Wronskian of DLMF 13.2.34 gives W{s^(1 - c) M(a', c', s), U(a, c, s)} = -Gamma(c') s^(-c) e^s / Gamma(a').
            Complex W(Complex s) => -HypergeometricGamma.Gamma(D(cPrime)) * Complex.Exp(-D(c) * LogAbove(s)) * exp(s) * HypergeometricGamma.ReciprocalGamma(D(aPrime));
            notes.Add("c is a non-positive integer, so M(a, c, s) is not defined; s^(1 - c) M(a - c + 1, 2 - c, s) is used with U (DLMF 13.2.40).");
            return Pair(Wrap(solutionM2), Wrap(solutionU), outer, Factor, toS, W, "DLMF 13.2.34 applied to a' = a - c + 1, c' = 2 - c through DLMF 13.2.40", notes);
        }
        // c is an integer and U(a, c, s) is a multiple of the first solution (a or a - c + 1 is a non-positive integer, DLMF 13.2.7 and 13.2.40). The second
        // solution is e^s U(c - a, c, e^(i pi) s) (DLMF 13.2.25); c - a and 1 - a are positive integers, so this U is not a polynomial.
        var firstSolution = IsNonPositiveInteger(c) ? solutionM2 : solutionM;
        var cMinusA = c - a;
        Func<Complex, SolutionValue> v2 = s => ReflectedU(D(cMinusA), D(c), s);
        var solutionV = new FundamentalSolution("e^(mu u) u^nu e^s U(c - a, c, e^(i pi) s)", "DLMF 13.2.25 and 13.2.12", v2);
        // DLMF 13.2.35: W{bold M(a, c, s), e^s U(c - a, c, e^(i pi) s)} = e^(-i pi c) s^(-c) e^s / Gamma(c - a), and e^(-i pi c) = (-1)^c for an integer c.
        // For c >= 1 the first solution is M = Gamma(c) bold M. For c = -n <= 0 it is s^(n + 1) M(a + n + 1, n + 2, s) = (n + 1)! / (a)_(n + 1) bold M(a, -n, s)
        // (DLMF 13.2.5), and (a)_(n + 1) is not zero because a < -n.
        Complex constant;
        if (IsNonPositiveInteger(c))
        {
            var n = (long)-D(c);
            constant = 1;
            for (long k = 0; k <= n; k++) constant *= (k + 1) / (D(a) + k);
        }
        else constant = HypergeometricGamma.Gamma(D(c));
        var parity = ((long)D(c) & 1) == 0 ? 1.0 : -1.0;
        Complex WV(Complex s) => constant * parity * Complex.Exp(-D(c) * LogAbove(s)) * exp(s) * HypergeometricGamma.ReciprocalGamma(D(cMinusA));
        notes.Add("c is an integer and U(a, c, s) is a multiple of the first solution (DLMF 13.2.7, 13.2.40), so the second solution is e^s U(c - a, c, e^(i pi) s) (DLMF 13.2.25), continued past arg s = 0 by DLMF 13.2.12 so that it is analytic off the negative real s axis.");
        return Pair(Wrap(firstSolution), Wrap(solutionV), outer, Factor, toS, WV,
            "DLMF 13.2.35: W{bold M(a, c, s), e^s U(c - a, c, e^(i pi) s)} = (-1)^c s^(-c) e^s / Gamma(c - a), times Gamma(c), or (n + 1)! / (a)_(n + 1) for c = -n", notes);
    }

    /// <summary>
    /// e^s U(A, b, e^(i pi) s) for an integer b, on the plane cut along negative real s with the cut approached from above. For -pi &lt; arg s &lt;= 0 the
    /// argument e^(i pi) s = -s is on the principal branch (positive s puts it on the negative axis from above). For 0 &lt; arg s &lt;= pi it is w e^(2 pi i)
    /// with w = -s principal, and DLMF 13.2.12 with m = 1 and integer b gives U(A, b, w e^(2 pi i)) = 2 pi i (-1)^b / Gamma(1 + A - b) bold M(A, b, w) + U(A, b, w).
    /// </summary>
    private static SolutionValue ReflectedU(double a, double b, Complex s)
    {
        var w = new Complex(-s.Real, s.Imaginary == 0 ? 0 : -s.Imaginary);
        var u = ConfluentFunctions.TricomiU(a, b, w, w.Imaginary == 0 && w.Real < 0 ? CutSide.Above : CutSide.None);
        if (u.Refused) return SolutionValue.From(u);
        var value = u.Value;
        if (s.Imaginary > 0 || (s.Imaginary == 0 && s.Real < 0))
        {
            var m = Hypergeometric.Evaluate([new Complex(a, 0)], [new Complex(b, 0)], w, regularized: true);
            if (m.Refused) return SolutionValue.From(m);
            var sign = ((long)b & 1) == 0 ? 1.0 : -1.0;
            value += 2 * Math.PI * Complex.ImaginaryOne * sign * HypergeometricGamma.ReciprocalGamma(1 + a - b) * m.Value;
        }
        return SolutionValue.Ok(Complex.Exp(s) * value);
    }

    // ----- Bessel type -----

    private static FundamentalSystem BesselType(SpecialFunctionRecognition r, Func<Complex, Complex> outer)
    {
        var c = P(r, "c"); var d = P(r, "d"); var mu = P(r, "gaugeExponentialRate"); var nu = P(r, "gaugePower");
        if (d == Rational.Zero) return Unavailable("d is zero, which is not a Bessel equation");
        if (!Mobius.TryInverse(r.Substitution, out var toU)) return Unavailable("the change of variable is not a Mobius map");
        Complex Factor(Complex u) => Complex.Exp(D(mu) * u) * Pow(u, nu);
        var one = Rational.One;
        var power = (one - c) / (R(2));
        var order = c - one < Rational.Zero ? -(c - one) : c - one;
        var modified = d < Rational.Zero;
        var scale = modified ? -d : d;
        Complex Zeta(Complex u) => 2 * Complex.Sqrt(D(scale) * u);
        var notes = new List<string>
        {
            modified
                ? $"Canonical equation: u w'' + c w' + d w = 0 with c = {c}, d = {d}; w = u^({power}) times a modified Bessel function of order {order} of 2 sqrt({-d} u) (DLMF 10.36, 10.13.5)."
                : $"Canonical equation: u w'' + c w' + d w = 0 with c = {c}, d = {d}; w = u^({power}) times a Bessel function of order {order} of 2 sqrt({d} u) (DLMF 10.13.5).",
            $"y = e^({mu} u) u^({nu}) w(u), u the affine or inverse change of variable.",
        };
        Func<Complex, SolutionValue> first = u => modified ? BesselI(order, Zeta(u), u, power) : BesselJ(order, Zeta(u), u, power);
        Func<Complex, SolutionValue> second = u => modified ? BesselK(order, Zeta(u), u, power) : BesselY(order, Zeta(u), u, power);
        var s1 = new FundamentalSolution(modified ? "e^(mu u) u^nu u^((1 - c)/2) I_v(2 sqrt(-d u))" : "e^(mu u) u^nu u^((1 - c)/2) J_v(2 sqrt(d u))",
            modified ? "DLMF 10.36 and 10.25.2" : "DLMF 10.13.5 and 10.2.2", Compose(outer, Factor, toU, first));
        var s2 = new FundamentalSolution(modified ? "e^(mu u) u^nu u^((1 - c)/2) K_v(2 sqrt(-d u))" : "e^(mu u) u^nu u^((1 - c)/2) Y_v(2 sqrt(d u))",
            modified ? "DLMF 10.36 and 10.27.4" : "DLMF 10.13.5 and 10.2.3", Compose(outer, Factor, toU, second));
        // W in u of u^p Z1(zeta), u^p Z2(zeta): u^(2p) zeta'(u) W_zeta, and zeta'/zeta = 1/(2u).
        // J, Y: W_zeta = 2/(pi zeta) (DLMF 10.5.2). I, K: W{I, K} = -W{K, I} = -1/zeta (DLMF 10.28.2).
        Complex W(Complex u) => modified
            ? -Complex.Exp(-D(c) * LogAbove(u)) / 2
            : Complex.Exp(-D(c) * LogAbove(u)) / Math.PI;
        var wSource = modified ? "DLMF 10.28.2: W{K_v, I_v}(z) = 1/z" : "DLMF 10.5.2: W{J_v, Y_v}(z) = 2/(pi z)";
        if (IsInteger(order))
            notes.Add("The order is an integer, so the second solution is the integer-order limit (DLMF 10.2.4 or 10.27.5); it is valued only for a positive real argument.");
        return Pair(s1, s2, outer, Factor, toU, W, wSource, notes);
    }

    private static Complex PowerOfU(Complex u, Rational p) => Complex.Exp(D(p) * LogAbove(u));

    /// <summary>J_v(z) by DLMF 10.2.2 summed as (z/2)^v / Gamma(v + 1) 0F1(; v + 1; -z^2/4) (DLMF 10.16.9).</summary>
    private static SolutionValue J(Rational v, Complex z, bool modified)
    {
        var order = new Complex(D(v), 0);
        var series = Hypergeometric.Evaluate([], [order + 1], (modified ? 1 : -1) * z * z / 4);
        if (series.Refused) return SolutionValue.From(series);
        return SolutionValue.Ok(Complex.Exp(order * LogAbove(z / 2)) * HypergeometricGamma.ReciprocalGamma(order + 1) * series.Value);
    }

    private static SolutionValue BesselJ(Rational order, Complex zeta, Complex u, Rational power)
    {
        var v = J(order, zeta, false);
        return v.Refused ? v : SolutionValue.Ok(PowerOfU(u, power) * v.Value);
    }

    private static SolutionValue BesselI(Rational order, Complex zeta, Complex u, Rational power)
    {
        var v = J(order, zeta, true);
        return v.Refused ? v : SolutionValue.Ok(PowerOfU(u, power) * v.Value);
    }

    private static bool IsPositiveReal(Complex z) => z.Imaginary == 0 && z.Real > 0;

    private static SolutionValue BesselY(Rational order, Complex zeta, Complex u, Rational power)
    {
        if (IsInteger(order))
        {
            if (!IsPositiveReal(zeta)) return SolutionValue.Refuse(Unsupported + "integer-order-y: Y of an integer order is valued only for a positive real argument 2 sqrt(d u).");
            var y = Special.BesselY((int)order.Numerator, zeta.Real);
            return double.IsFinite(y) ? SolutionValue.Ok(PowerOfU(u, power) * y) : SolutionValue.Refuse(Unsupported + "integer-order-y: the argument or order is outside the range of the real Bessel Y.");
        }
        // DLMF 10.2.3: Y_v = (J_v cos(v pi) - J_(-v)) / sin(v pi).
        var jp = J(order, zeta, false);
        var jm = J(-order, zeta, false);
        if (jp.Refused) return jp;
        if (jm.Refused) return jm;
        var vp = D(order) * Math.PI;
        return SolutionValue.Ok(PowerOfU(u, power) * (jp.Value * Math.Cos(vp) - jm.Value) / Math.Sin(vp));
    }

    private static SolutionValue BesselK(Rational order, Complex zeta, Complex u, Rational power)
    {
        if (IsInteger(order))
        {
            if (!IsPositiveReal(zeta)) return SolutionValue.Refuse(Unsupported + "integer-order-k: K of an integer order is valued only for a positive real argument 2 sqrt(-d u).");
            var k = Special.BesselK((double)order.Numerator, zeta.Real);
            return double.IsFinite(k) ? SolutionValue.Ok(PowerOfU(u, power) * k) : SolutionValue.Refuse(Unsupported + "integer-order-k: the argument or order is outside the range of the real Bessel K.");
        }
        // DLMF 10.27.4: K_v = (pi/2) (I_(-v) - I_v) / sin(v pi).
        var ip = J(order, zeta, true);
        var im = J(-order, zeta, true);
        if (ip.Refused) return ip;
        if (im.Refused) return im;
        return SolutionValue.Ok(PowerOfU(u, power) * (Math.PI / 2) * (im.Value - ip.Value) / Math.Sin(D(order) * Math.PI));
    }

    // ----- Airy -----

    private static FundamentalSystem Airy(SpecialFunctionRecognition r, Func<Complex, Complex> outer)
    {
        var q = P(r, "slope"); var shift = P(r, "shift");
        var kappa = Math.Cbrt(D(q));
        var notes = new List<string>
        {
            $"Canonical equation: w'' = z w (DLMF 9.2.1) with z = kappa (x - ({shift})), kappa = {kappa:R} the real cube root of {q}, so that kappa^3 = {q}; y = exp(-(1/2) integral of the y' coefficient) w(z).",
        };
        Func<Complex, Complex> toZ = x => kappa * (x - D(shift));
        Func<Complex, SolutionValue> ai = z => Value(Named.ComplexAiryFunctions.Ai(z));
        Func<Complex, SolutionValue> bi = z => Value(Named.ComplexAiryFunctions.Bi(z));
        FundamentalSolution Make(string formula, Func<Complex, SolutionValue> w) => new(formula, "DLMF 9.2.2", x =>
        {
            var v = w(toZ(x));
            return v.Refused ? v : SolutionValue.Ok(outer(x) * v.Value);
        });
        // DLMF 9.2.7: W{Ai, Bi} = 1/pi, and the chain rule gives kappa/pi in x.
        Func<Complex, SolutionValue> wronskian = x =>
        {
            var h = outer(x);
            return SolutionValue.Ok(h * h * kappa / Math.PI);
        };
        return new([Make("G(x) Ai(kappa (x - x0))", ai), Make("G(x) Bi(kappa (x - x0))", bi)], null, wronskian, "DLMF 9.2.7: W{Ai, Bi} = 1/pi", [.. notes]);
    }

    private static SolutionValue Value(Named.NamedValue v) => v.IsRefusal ? SolutionValue.Refuse(v.Refusal!) : SolutionValue.Ok(v.Value);

    // ----- Parabolic cylinder -----

    private static FundamentalSystem ParabolicCylinder(SpecialFunctionRecognition r, Func<Complex, Complex> outer)
    {
        var order = P(r, "order"); var m = P(r, "kappaSquared"); var shift = P(r, "shift");
        var one = Rational.One;
        var half = one / (R(2));
        var a = -(order + half);
        var kappa = Math.Sqrt(D(m));
        Func<Complex, Complex> toZ = x => kappa * (x - D(shift));
        // DLMF 12.7.12 and 12.7.13: u1 = e^(-z^2/4) M(a/2 + 1/4, 1/2, z^2/2), u2 = z e^(-z^2/4) M(a/2 + 3/4, 3/2, z^2/2).
        var even = Hyper([a / (R(2)) + one / (R(4))], [half], z => z * z / 2, z => Complex.Exp(-z * z / 4));
        var odd = Hyper([a / (R(2)) + R(3) / (R(4))], [R(3) / (R(2))], z => z * z / 2, z => z * Complex.Exp(-z * z / 4));
        FundamentalSolution Make(string formula, string source, Func<Complex, SolutionValue> w) => new(formula, source, x =>
        {
            var v = w(toZ(x));
            return v.Refused ? v : SolutionValue.Ok(outer(x) * v.Value);
        });
        // Both solutions are entire. u1 is even with u1(0) = 1 and u2 is odd with u2'(0) = 1 (DLMF 12.4.3 and 12.4.4), and the equation has no first-derivative
        // term, so the Wronskian is the constant u1(0) u2'(0) = 1 in z, and kappa in x.
        Func<Complex, SolutionValue> wronskian = x =>
        {
            var h = outer(x);
            return SolutionValue.Ok(h * h * kappa);
        };
        var notes = new List<string>
        {
            $"Canonical equation: w'' - (z^2/4 + a) w = 0 with a = {a} (DLMF 12.2.2), z = kappa (x - ({shift})), kappa^2 = {m}; y = exp(-(1/2) integral of the y' coefficient) w(z). The order is nu = -a - 1/2 = {order}.",
            "The solutions are the even and odd functions of DLMF 12.7.12 and 12.7.13, written with Kummer's M; they are entire and independent for every a.",
        };
        return new([Make("G(x) e^(-z^2/4) M(a/2 + 1/4, 1/2, z^2/2)", "DLMF 12.7.12", even), Make("G(x) z e^(-z^2/4) M(a/2 + 3/4, 3/2, z^2/2)", "DLMF 12.7.13", odd)],
            null, wronskian, "DLMF 12.4.3 and 12.4.4: W{u1, u2}(0) = 1, constant because the equation has no first-derivative term", [.. notes]);
    }
}

/// <summary>A Mobius map z = (a x + b) / (c x + d) with real coefficients.</summary>
internal readonly record struct Mobius(double A, double B, double C, double D)
{
    internal Complex Apply(Complex x) => (A * x + B) / (C * x + D);

    internal Complex Derivative(Complex x)
    {
        var denominator = C * x + D;
        return (A * D - B * C) / (denominator * denominator);
    }

    internal Mobius Scale(Rational factor) { var f = SpecialFunctionSolutions.D(factor); return new(A * f, B * f, C, D); }

    /// <summary>The inverse of x = phi(t) as a map t(x), when phi is a Mobius map with rational coefficients.</summary>
    internal static bool TryInverse(RFunc? phi, out Mobius inverse)
    {
        inverse = default;
        if (phi is not { } p || p.Num.Degree > 1 || p.Den.Degree > 1) return false;
        double N(RPoly poly, int i) => SpecialFunctionSolutions.D(poly[i]);
        var n1 = N(p.Num, 1); var n0 = N(p.Num, 0); var d1 = N(p.Den, 1); var d0 = N(p.Den, 0);
        if (n1 * d0 - n0 * d1 == 0) return false;
        // t = (d0 x - n0) / (n1 - d1 x)
        inverse = new(d0, -n0, -d1, n1);
        return true;
    }
}

/// <summary>exp of the integral of a rational function over Q: a product of powers (x - s)^A and the exponential of a rational function, from partial fractions.</summary>
internal static class GaugeFactor
{
    /// <summary>The function exp(integral of eta), or null when eta has a pole whose factor is not linear over Q.</summary>
    internal static Func<Complex, Complex>? TryBuild(RFunc eta)
    {
        if (eta.IsZero) return static _ => Complex.One;
        if (!PartialFractionDecomposition.TryDecompose(eta.Num, eta.Den, out var quotient, out var terms, out _)) return null;
        var logs = new List<(double Point, double Exponent)>();
        var rational = RFunc.FromPoly(quotient.Antiderivative());
        foreach (var term in terms)
        {
            if (term.Factor.Degree != 1) return null;
            var lead = term.Factor[1];
            var root = -term.Factor[0] / lead;
            var coefficient = term.Numerator[0];
            for (var k = 0; k < term.Power; k++) coefficient /= lead;
            if (term.Power == 1) logs.Add((SpecialFunctionSolutions.D(root), SpecialFunctionSolutions.D(coefficient)));
            else
            {
                var pole = new RPoly([-root, Rational.One]).Pow(term.Power - 1);
                rational += new RFunc(RPoly.Const(-coefficient / new Rational(term.Power - 1, 1)), pole);
            }
        }
        var num = rational.Num.Coefficients.Select(SpecialFunctionSolutions.D).ToArray();
        var den = rational.Den.Coefficients.Select(SpecialFunctionSolutions.D).ToArray();
        return x =>
        {
            var exponent = Horner(num, x) / Horner(den, x);
            foreach (var (point, power) in logs) exponent += power * SpecialFunctionSolutions.LogAbove(x - point);
            return Complex.Exp(exponent);
        };
    }

    private static Complex Horner(double[] coefficients, Complex x)
    {
        Complex result = Complex.Zero;
        for (var i = coefficients.Length - 1; i >= 0; i--) result = result * x + coefficients[i];
        return result;
    }
}
