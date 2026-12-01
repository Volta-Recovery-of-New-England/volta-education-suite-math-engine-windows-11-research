using System.Numerics;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Calculus.Amp;

internal enum SpecialFn { Ei, Li, Erf, Erfi, Si, Ci, Shi, Chi, FresnelS, FresnelC }

/// <summary>The integrand families the table covers. <c>A</c> is the rational parameter of each family.</summary>
internal enum IntegrandKind
{
    ExpOverX,        // exp(A x)/x
    InverseLog,      // 1/log x
    SinOverX,        // sin(A x)/x
    CosOverX,        // cos(A x)/x
    SinhOverX,       // sinh(A x)/x
    CoshOverX,       // cosh(A x)/x
    GaussianDecay,   // exp(-A^2 x^2)
    GaussianGrowth,  // exp(A^2 x^2)
    SinHalfPiSquare, // sin(pi (A x)^2 / 2)
    CosHalfPiSquare, // cos(pi (A x)^2 / 2)
}

internal readonly record struct SpecialIntegrand(IntegrandKind Kind, Rational A);

/// <summary>A real constant r·π^(PiHalf/2).</summary>
internal readonly record struct PiScaled(Rational R, int PiHalf)
{
    internal double ToDouble() => R.ToDouble() * Math.Pow(Math.PI, PiHalf / 2.0);
    internal PiScaled Times(PiScaled o) => new(R * o.R, PiHalf + o.PiHalf);
}

/// <summary>A domain component on which one constant of integration applies. Bounds are open; infinities are allowed.</summary>
internal readonly record struct DomainComponent(string Name, double Low, double High);

/// <summary>One table entry: k·∫ pattern = Coefficient·F(Scale·x) + C on each component.</summary>
internal sealed record SpecialRule(
    SpecialIntegrand Pattern,
    PiScaled Coefficient,
    SpecialFn Function,
    Rational Scale,
    IReadOnlyList<DomainComponent> Components,
    string Note);

internal enum SpecialOutcome { Antiderivative, Definite, Unsupported, Conditional, Blocked }

internal sealed record SpecialResult(
    SpecialOutcome Outcome,
    SpecialRule? Rule,
    Rational Multiplier,
    double? Value,
    double? QuadratureValue,
    string? Reason,
    AmpStatus Status);

internal static class SpecialFunctionIntegrals
{
    private static readonly DomainComponent All = new("(-inf,inf)", double.NegativeInfinity, double.PositiveInfinity);
    private static readonly DomainComponent Pos = new("x>0", 0, double.PositiveInfinity);
    private static readonly DomainComponent Neg = new("x<0", double.NegativeInfinity, 0);
    private static readonly DomainComponent UnitInterval = new("0<x<1", 0, 1);
    private static readonly DomainComponent AboveOne = new("x>1", 1, double.PositiveInfinity);

    internal const string MeijerDisabled = "meijer-route-disabled:validity-conditions-not-transcribed";

    /// <summary>Looks a pattern up in the table. Returns null when the family has no entry for this parameter.</summary>
    internal static SpecialRule? Lookup(SpecialIntegrand p)
    {
        var one = Rational.One;
        switch (p.Kind)
        {
            case IntegrandKind.ExpOverX when p.A != Rational.Zero:
                return new(p, new(one, 0), SpecialFn.Ei, p.A, [Pos, Neg], "Ei is the principal value for x>0 and -E1(-x) for x<0; each component carries its own constant.");
            case IntegrandKind.InverseLog:
                return new(p, new(one, 0), SpecialFn.Li, one, [UnitInterval, AboveOne], "li(x)=Ei(ln x); the 0<x<1 branch uses the registered extension, and the singularity at 1 separates the components.");
            case IntegrandKind.SinOverX when p.A != Rational.Zero:
                return new(p, new(one, 0), SpecialFn.Si, p.A, [All], "Si is entire and the integrand has a removable singularity at 0.");
            case IntegrandKind.CosOverX when p.A != Rational.Zero:
                return new(p, new(one, 0), SpecialFn.Ci, p.A, [Pos, Neg], "cos(a x)/x is odd, so Ci(|a x|) is the real antiderivative on each side of 0; the singularity at 0 separates the components.");
            case IntegrandKind.SinhOverX when p.A != Rational.Zero:
                return new(p, new(one, 0), SpecialFn.Shi, p.A, [All], "Shi is entire.");
            case IntegrandKind.CoshOverX when p.A != Rational.Zero:
                return new(p, new(one, 0), SpecialFn.Chi, p.A, [Pos, Neg], "cosh(a x)/x is odd, so Chi(|a x|) is the real antiderivative on each side of 0; the singularity at 0 separates the components.");
            case IntegrandKind.GaussianDecay when p.A != Rational.Zero:
                return new(p, new(one / p.A / new Rational(2, 1) * Rational.One, 1), SpecialFn.Erf, p.A, [All], "erf is entire; coefficient is sqrt(pi)/(2A).");
            case IntegrandKind.GaussianGrowth when p.A != Rational.Zero:
                return new(p, new(one / p.A / new Rational(2, 1), 1), SpecialFn.Erfi, p.A, [All], "erfi is entire; coefficient is sqrt(pi)/(2A).");
            case IntegrandKind.SinHalfPiSquare when p.A != Rational.Zero:
                return new(p, new(one / p.A, 0), SpecialFn.FresnelS, p.A, [All], "Fresnel S in the pi/2 convention.");
            case IntegrandKind.CosHalfPiSquare when p.A != Rational.Zero:
                return new(p, new(one / p.A, 0), SpecialFn.FresnelC, p.A, [All], "Fresnel C in the pi/2 convention.");
        }
        return null;
    }

    /// <summary>Matches an exp-log integrand to a table pattern; the Gaussian forms require a rational square so the argument scale is rational.</summary>
    internal static (Rational K, SpecialIntegrand Pattern)? Match(XL e, out string? unsupported)
    {
        unsupported = null;
        var (k, rest) = e is XMul { Factors: [XConst c, ..] } m ? (c.Value, m.Factors.Count == 2 ? m.Factors[1] : new XMul(m.Factors.Skip(1).ToList())) : (Rational.One, e);
        // exp(a x)/x
        if (rest is XMul { Factors: var f } && f.Count == 2)
        {
            var exp = f.OfType<XExp>().FirstOrDefault();
            var inv = f.OfType<XPow>().FirstOrDefault(p => p.Base is XVar && p.Exponent == -Rational.One);
            if (exp is not null && inv is not null && TryLinear(exp.Arg, out var a)) return (k, new(IntegrandKind.ExpOverX, a));
        }
        if (rest is XPow { Base: XLog { Arg: XVar }, Exponent: var ex } && ex == -Rational.One) return (k, new(IntegrandKind.InverseLog, Rational.One));
        if (rest is XExp g && TryQuadratic(g.Arg, out var q))
        {
            var neg = q < Rational.Zero;
            var mag = neg ? -q : q;
            if (!TryRationalSqrt(mag, out var root)) { unsupported = "unsupported:irrational-argument-scale"; return null; }
            return (k, new(neg ? IntegrandKind.GaussianDecay : IntegrandKind.GaussianGrowth, root));
        }
        return null;
    }

    private static bool TryLinear(XL arg, out Rational a)
    {
        a = Rational.Zero;
        if (arg is XVar) { a = Rational.One; return true; }
        if (arg is XMul { Factors: [XConst c, XVar] }) { a = c.Value; return true; }
        return false;
    }

    private static bool TryQuadratic(XL arg, out Rational q)
    {
        q = Rational.Zero;
        if (arg is XPow { Base: XVar, Exponent: var ex } && ex == new Rational(2, 1)) { q = Rational.One; return true; }
        if (arg is XMul { Factors: [XConst c, XPow { Base: XVar, Exponent: var e2 }] } && e2 == new Rational(2, 1)) { q = c.Value; return true; }
        return false;
    }

    private static bool TryRationalSqrt(Rational r, out Rational root)
    {
        root = Rational.Zero;
        var n = Isqrt(r.Numerator);
        var d = Isqrt(r.Denominator);
        if (n * n != r.Numerator || d * d != r.Denominator) return false;
        root = new Rational(n, d);
        return true;
    }

    private static BigInteger Isqrt(BigInteger v)
    {
        if (v < 2) return v;
        var x = (BigInteger)Math.Sqrt((double)v);
        while (x * x > v) x--;
        while ((x + 1) * (x + 1) <= v) x++;
        return x;
    }

    /// <summary>The exact derivative of Coefficient·F(Scale·x), as a multiple of a table pattern. Returns null if F has no registered derivative form for the scale.</summary>
    internal static (PiScaled Multiple, SpecialIntegrand Pattern)? Differentiate(SpecialRule r)
    {
        var s = r.Scale;
        var c = r.Coefficient;
        // Each case: d/dx F(s x) = s * F'(s x).
        return r.Function switch
        {
            SpecialFn.Ei => (c, new(IntegrandKind.ExpOverX, s)),
            SpecialFn.Li => (c, new(IntegrandKind.InverseLog, Rational.One)),
            SpecialFn.Si => (c, new(IntegrandKind.SinOverX, s)),
            SpecialFn.Ci => (c, new(IntegrandKind.CosOverX, s)),
            SpecialFn.Shi => (c, new(IntegrandKind.SinhOverX, s)),
            SpecialFn.Chi => (c, new(IntegrandKind.CoshOverX, s)),
            // erf'(z) = 2/sqrt(pi) e^{-z^2}; times s from the chain rule.
            SpecialFn.Erf => (c.Times(new(new Rational(2, 1) * s, -1)), new(IntegrandKind.GaussianDecay, s)),
            SpecialFn.Erfi => (c.Times(new(new Rational(2, 1) * s, -1)), new(IntegrandKind.GaussianGrowth, s)),
            SpecialFn.FresnelS => (c.Times(new(s, 0)), new(IntegrandKind.SinHalfPiSquare, s)),
            SpecialFn.FresnelC => (c.Times(new(s, 0)), new(IntegrandKind.CosHalfPiSquare, s)),
            _ => null,
        };
    }

    // ---- numerics (independent of the rule table) ----

    internal static double Integrand(SpecialIntegrand p, double x)
    {
        var a = p.A.ToDouble();
        return p.Kind switch
        {
            IntegrandKind.ExpOverX => Math.Exp(a * x) / x,
            IntegrandKind.InverseLog => 1.0 / Math.Log(x),
            IntegrandKind.SinOverX => x == 0 ? a : Math.Sin(a * x) / x,
            IntegrandKind.CosOverX => Math.Cos(a * x) / x,
            IntegrandKind.SinhOverX => x == 0 ? a : Math.Sinh(a * x) / x,
            IntegrandKind.CoshOverX => Math.Cosh(a * x) / x,
            IntegrandKind.GaussianDecay => Math.Exp(-a * a * x * x),
            IntegrandKind.GaussianGrowth => Math.Exp(a * a * x * x),
            IntegrandKind.SinHalfPiSquare => Math.Sin(Math.PI * a * a * x * x / 2),
            IntegrandKind.CosHalfPiSquare => Math.Cos(Math.PI * a * a * x * x / 2),
            _ => double.NaN,
        };
    }

    private const double EulerGamma = 0.57721566490153286061;

    /// <summary>Power-series evaluation of the registered functions on moderate arguments (|z| up to about 12).</summary>
    internal static double Evaluate(SpecialFn f, double z)
    {
        switch (f)
        {
            case SpecialFn.Ei:
            {
                var sum = 0.0; var term = 1.0;
                for (var k = 1; k < 200; k++) { term *= z / k; sum += term / k; }
                return EulerGamma + Math.Log(Math.Abs(z)) + sum;
            }
            case SpecialFn.Li: return Evaluate(SpecialFn.Ei, Math.Log(z));
            case SpecialFn.Erf:
            {
                // The Maclaurin series cancels badly beyond |z| of about 2 (terms near e^(z^2)); use the continued fraction for erfc there.
                if (Math.Abs(z) > 2) return Math.Sign(z) * (1 - ErfcContinuedFraction(Math.Abs(z)));
                var sum = 0.0; var term = z;
                for (var n = 0; n < 200; n++) { sum += term / (2 * n + 1); term *= -z * z / (n + 1); }
                return 2 / Math.Sqrt(Math.PI) * sum;
            }
            case SpecialFn.Erfi:
            {
                var sum = 0.0; var term = z;
                for (var n = 0; n < 200; n++) { sum += term / (2 * n + 1); term *= z * z / (n + 1); }
                return 2 / Math.Sqrt(Math.PI) * sum;
            }
            case SpecialFn.Si: return SiCiFixedPoint(true, z);
            case SpecialFn.Shi:
            {
                var sum = 0.0; var term = z;
                for (var k = 0; k < 100; k++) { sum += term / (2 * k + 1); term *= z * z / ((2 * k + 2) * (2 * k + 3)); }
                return sum;
            }
            case SpecialFn.Ci: return EulerGamma + Math.Log(Math.Abs(z)) + SiCiFixedPoint(false, z);
            case SpecialFn.Chi:
            {
                var sum = 0.0; var term = 1.0;
                for (var k = 1; k < 100; k++) { term *= z * z / ((2 * k - 1) * (2 * k)); sum += term / (2 * k); }
                return EulerGamma + Math.Log(Math.Abs(z)) + sum;
            }
            case SpecialFn.FresnelS: return FresnelFixedPoint(true, z);
            case SpecialFn.FresnelC: return FresnelFixedPoint(false, z);
        }
        return double.NaN;
    }

    /// <summary>
    /// The sine integral (sine true) or the series part of the cosine integral (Ci minus gamma minus ln|z|) from their Maclaurin series in 512-bit fixed point, so the alternating
    /// cancellation (terms near e^|z|) costs nothing up to |z| of 150. NaN beyond that, which the callers treat as a blocked evaluation rather than a wrong value.
    /// </summary>
    internal static double SiCiFixedPoint(bool sine, double z)
    {
        if (double.IsNaN(z) || Math.Abs(z) > 150) return double.NaN;
        if (z == 0) return 0;
        var negative = z < 0;
        var bits = BitConverter.DoubleToInt64Bits(Math.Abs(z));
        var exponent = (int)((bits >> 52) & 0x7FF);
        var mantissa = bits & 0xFFFFFFFFFFFFFL;
        if (exponent == 0) exponent++; else mantissa |= 1L << 52;
        var shift = FixedBits + exponent - 1075;
        var zf = shift >= 0 ? (BigInteger)mantissa << shift : (BigInteger)mantissa >> -shift;
        var z2 = zf * zf >> FixedBits;
        var term = sine ? zf : z2 / 2; // z^1/1!, or z^2/2!
        var sum = BigInteger.Zero;
        for (var k = sine ? 0 : 1; k < 4000 && !term.IsZero; k++)
        {
            var contribution = term / (sine ? 2 * k + 1 : 2 * k);
            sum += k % 2 == 0 ? contribution : -contribution;
            term = term * z2 >> FixedBits;
            term /= sine ? (BigInteger)((2 * k + 2) * (2 * k + 3)) : (BigInteger)((2 * k + 1) * (2 * k + 2));
        }
        var value = Math.ScaleB((double)sum, -FixedBits);
        return sine && negative ? -value : value;
    }

    /// <summary>erfc(z) for z > 2 from the Laplace continued fraction exp(-z^2)/sqrt(pi) / (z + (1/2)/(z + 1/(z + (3/2)/(z + ...)))), evaluated bottom-up.</summary>
    internal static double ErfcContinuedFraction(double z)
    {
        var tail = z;
        for (var k = 400; k >= 1; k--) tail = z + k / 2.0 / tail;
        return Math.Exp(-z * z) / Math.Sqrt(Math.PI) / tail;
    }

    private const int FixedBits = 512;
    private const string PiDigits = "31415926535897932384626433832795028841971693993751058209749445923078164062862089986280348253421170679";

    /// <summary>
    /// The Fresnel integrals in the pi/2 convention from their Maclaurin series in 512-bit fixed-point arithmetic, so the cancellation between very large terms (about e^(pi z^2/2))
    /// does not cost accuracy at the arguments the table accepts. Returns NaN beyond |z| = 12, where the term sizes exceed the working precision.
    /// </summary>
    internal static double FresnelFixedPoint(bool sine, double z)
    {
        if (double.IsNaN(z) || Math.Abs(z) > 12) return double.NaN;
        if (z == 0) return 0;
        var negative = z < 0;
        var bits = BitConverter.DoubleToInt64Bits(Math.Abs(z));
        var exponent = (int)((bits >> 52) & 0x7FF);
        var mantissa = bits & 0xFFFFFFFFFFFFFL;
        if (exponent == 0) exponent++; else mantissa |= 1L << 52;
        var shift = FixedBits + exponent - 1075;
        var zf = shift >= 0 ? (BigInteger)mantissa << shift : (BigInteger)mantissa >> -shift;
        var one = BigInteger.One << FixedBits;
        var piHalf = BigInteger.Parse(PiDigits) * one / BigInteger.Pow(10, PiDigits.Length - 1) / 2;
        var z2 = zf * zf >> FixedBits;
        var ratio = (piHalf * piHalf >> FixedBits) * (z2 * z2 >> FixedBits) >> FixedBits; // (pi/2)^2 z^4
        var term = sine ? (piHalf * (z2 * zf >> FixedBits)) >> FixedBits : zf;
        var sum = BigInteger.Zero;
        for (var n = 0; n < 2000 && !term.IsZero; n++)
        {
            var divisor = sine ? 4 * n + 3 : 4 * n + 1;
            var contribution = term / divisor;
            sum += n % 2 == 0 ? contribution : -contribution;
            term = term * ratio >> FixedBits;
            term /= sine ? (BigInteger)((2 * n + 2) * (2 * n + 3)) : (BigInteger)((2 * n + 1) * (2 * n + 2));
        }
        var value = Math.ScaleB((double)sum, -FixedBits);
        return negative ? -value : value;
    }

    internal static double Quadrature(Func<double, double> f, double a, double b)
    {
        // Composite Gauss–Legendre (5 points) on 400 panels: smooth integrands on a closed subinterval of a component.
        double[] nodes = [0.0, -0.5384693101056831, 0.5384693101056831, -0.906179845938664, 0.906179845938664];
        double[] weights = [0.5688888888888889, 0.47862867049936647, 0.47862867049936647, 0.23692688505618908, 0.23692688505618908];
        double Panel(double lo, double hi)
        {
            var mid = (lo + hi) / 2;
            var half = (hi - lo) / 2;
            var s = 0.0;
            for (var j = 0; j < 5; j++) s += weights[j] * f(mid + nodes[j] * half) * half;
            return s;
        }
        // Each panel is refined until its halves agree, so integrands that vary fast near an endpoint (1/log x near 1) are resolved.
        double Refine(double lo, double hi, double whole, int depth)
        {
            var mid = (lo + hi) / 2;
            var left = Panel(lo, mid);
            var right = Panel(mid, hi);
            if (depth >= 40 || Math.Abs(left + right - whole) <= 1e-14 * Math.Max(1.0, Math.Abs(whole))) return left + right;
            return Refine(lo, mid, left, depth + 1) + Refine(mid, hi, right, depth + 1);
        }
        const int panels = 400;
        var h = (b - a) / panels;
        var total = 0.0;
        for (var i = 0; i < panels; i++)
        {
            var lo = a + i * h;
            var hi = i == panels - 1 ? b : lo + h;
            total += Refine(lo, hi, Panel(lo, hi), 0);
        }
        return total;
    }

    internal static double EvaluateAntiderivative(SpecialRule r, double x) =>
        r.Coefficient.ToDouble() * Evaluate(r.Function, r.Scale.ToDouble() * x);

    private static DomainComponent? ComponentOf(SpecialRule r, double x) =>
        r.Components.Select(c => (DomainComponent?)c).FirstOrDefault(c => c!.Value.Low < x && x < c.Value.High);

    // ---- public operations ----

    /// <summary>The antiderivative of K·pattern, or an unsupported result. Each result names its domain components.</summary>
    internal static SpecialResult Antiderivative(Rational k, SpecialIntegrand pattern)
    {
        var rule = Lookup(pattern);
        if (rule is null) return new(SpecialOutcome.Unsupported, null, k, null, null, "unsupported:no-table-entry", AmpStatus.Formal);
        var check = SpecialRuleVerifier.Verify(rule);
        if (!check.Valid) return new(SpecialOutcome.Blocked, rule, k, null, null, "blocked:rule-failed-verification:" + check.Reason, AmpStatus.Formal);
        return new(SpecialOutcome.Antiderivative, rule, k, null, null, null, AmpStatus.Exact);
    }

    /// <summary>A definite integral over a finite [lower, upper]. Interval endpoints must lie in one domain component; the quadrature cross-check blocks disagreements.</summary>
    internal static SpecialResult Definite(Rational k, SpecialIntegrand pattern, double lower, double upper)
    {
        var rule = Lookup(pattern);
        if (rule is null) return new(SpecialOutcome.Unsupported, null, k, null, null, "unsupported:no-table-entry", AmpStatus.Formal);
        var (lo, hi) = lower <= upper ? (lower, upper) : (upper, lower);
        var cl = ComponentOf(rule, lo);
        var ch = ComponentOf(rule, hi);
        if (cl is null || ch is null || cl.Value.Name != ch.Value.Name)
            return new(SpecialOutcome.Unsupported, rule, k, null, null, "unsupported:crosses-branch-cut", AmpStatus.Formal);
        var kd = k.ToDouble();
        var symbolic = kd * (EvaluateAntiderivative(rule, upper) - EvaluateAntiderivative(rule, lower));
        var quad = kd * Quadrature(x => Integrand(pattern, x), lower, upper);
        var tolerance = 1e-7 * Math.Max(1, Math.Max(Math.Abs(symbolic), Math.Abs(quad)));
        if (double.IsNaN(symbolic) || double.IsNaN(quad) || Math.Abs(symbolic - quad) > tolerance)
            return new(SpecialOutcome.Blocked, rule, k, symbolic, quad, "blocked:quadrature-disagreement", AmpStatus.Numerical);
        return new(SpecialOutcome.Definite, rule, k, symbolic, quad, null, AmpStatus.Numerical);
    }

    /// <summary>The Meijer-G route stays disabled until its validity conditions are transcribed from an authenticated source.</summary>
    internal static SpecialResult MeijerRoute(Rational k) => new(SpecialOutcome.Unsupported, null, k, null, null, MeijerDisabled, AmpStatus.Formal);
}

internal sealed record RuleVerification(bool Valid, string Reason);

/// <summary>Verifies a table entry: the exact derivative must reproduce the pattern with multiplier 1, and the numeric antiderivative must match quadrature on every component.</summary>
internal static class SpecialRuleVerifier
{
    internal static RuleVerification Verify(SpecialRule rule)
    {
        var d = SpecialFunctionIntegrals.Differentiate(rule);
        if (d is null) return new(false, "no derivative form is registered");
        var (multiple, pattern) = d.Value;
        if (pattern != rule.Pattern) return new(false, "the derivative is a different integrand family or scale");
        if (multiple.PiHalf != 0 || multiple.R != Rational.One) return new(false, $"the derivative equals {multiple.R}*pi^({multiple.PiHalf}/2) times the integrand, not 1 times");
        foreach (var component in rule.Components)
        {
            foreach (var (l, u) in Samples(component))
            {
                var antiderivative = SpecialFunctionIntegrals.EvaluateAntiderivative(rule, u) - SpecialFunctionIntegrals.EvaluateAntiderivative(rule, l);
                var quadrature = SpecialFunctionIntegrals.Quadrature(x => SpecialFunctionIntegrals.Integrand(rule.Pattern, x), l, u);
                if (double.IsNaN(antiderivative) || Math.Abs(antiderivative - quadrature) > 1e-7 * Math.Max(1, Math.Abs(quadrature)))
                    return new(false, $"numeric disagreement on {component.Name} over [{l},{u}]: {antiderivative} versus {quadrature}");
            }
        }
        return new(true, "ok");
    }

    private static IEnumerable<(double, double)> Samples(DomainComponent c)
    {
        double[] positive = [0.3, 0.7, 1.4, 2.2, 3.1];
        if (double.IsNegativeInfinity(c.Low) && double.IsPositiveInfinity(c.High)) { yield return (-1.3, 0.4); yield return (0.2, 1.6); yield return (-2.1, -0.5); yield break; }
        if (double.IsPositiveInfinity(c.High) && c.Low >= 0)
        {
            var start = c.Low == 0 ? 0.0 : c.Low;
            for (var i = 0; i + 1 < positive.Length; i++) yield return (start + positive[i] * (c.Low == 0 ? 1 : 0.5), start + positive[i + 1] * (c.Low == 0 ? 1 : 0.5));
            yield break;
        }
        if (double.IsNegativeInfinity(c.Low) && c.High <= 0)
        {
            for (var i = 0; i + 1 < positive.Length; i++) yield return (-positive[i + 1], -positive[i]);
            yield break;
        }
        yield return (c.Low + (c.High - c.Low) * 0.2, c.Low + (c.High - c.Low) * 0.5);
        yield return (c.Low + (c.High - c.Low) * 0.5, c.Low + (c.High - c.Low) * 0.8);
    }
}
