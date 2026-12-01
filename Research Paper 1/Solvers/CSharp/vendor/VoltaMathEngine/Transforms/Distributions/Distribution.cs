using System.Collections.Immutable;
using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Transforms.Distributions;

/// <summary>A refusal with a stable machine code. The message always starts with the code.</summary>
internal sealed class DistributionRefusal(string code, string detail) : Exception($"{code}: {detail}")
{
    internal string Code { get; } = code;
}

/// <summary>Refusal codes of the distribution class.</summary>
internal static class DistributionCodes
{
    internal const string NotTempered = "not-tempered";
    internal const string ConvolutionUndefined = "convolution-undefined";
    internal const string InvalidTestFunction = "invalid-test-function";
    internal const string OutsideClass = "unsupported:outside-class";
    internal const string NonSimpleZero = "unsupported:non-simple-zero";
    internal const string IrrationalZero = "unsupported:irrational-zero";
    internal const string SingularProduct = "undefined:singular-product";
    internal const string TestFunctionForm = "unsupported:test-function-form";
    internal const string InputForm = "unsupported:input-form";
    internal const string ResourceLimited = "resource-limited";
    internal const string NotLocallyIntegrable = OutsideClass;
}

internal enum KernelKind
{
    /// <summary>δ^(m) at the center.</summary>
    Delta,
    /// <summary>The finite part Pf(1/(x − a)^k); k = 1 is the principal value.</summary>
    FinitePart,
    /// <summary>The Heaviside function H(x − a).</summary>
    Heaviside,
    /// <summary>sign(x − a).</summary>
    Sign,
    /// <summary>The constant function 1.</summary>
    One,
    /// <summary>|x − a|^λ for a non-integer λ &gt; −1.</summary>
    Abs,
    /// <summary>sign(x − a) |x − a|^μ for a non-integer μ &gt; −1.</summary>
    AbsSign,
}

internal readonly record struct Kernel(KernelKind Kind, int Order, Rational Exponent, Rational Center)
{
    internal static Kernel Delta(int order, Rational center) => new(KernelKind.Delta, order, Rational.Zero, center);
    internal static Kernel FinitePart(int order, Rational center) => new(KernelKind.FinitePart, order, Rational.Zero, center);
    internal static Kernel Heaviside(Rational center) => new(KernelKind.Heaviside, 0, Rational.Zero, center);
    internal static Kernel Sign(Rational center) => new(KernelKind.Sign, 0, Rational.Zero, center);
    internal static Kernel One { get; } = new(KernelKind.One, 0, Rational.Zero, Rational.Zero);
    internal static Kernel Abs(Rational exponent, Rational center) => new(KernelKind.Abs, 0, exponent, center);
    internal static Kernel AbsSign(Rational exponent, Rational center) => new(KernelKind.AbsSign, 0, exponent, center);
}

/// <summary>One summand of a distribution: e^Phase · π^PiPower · Poly(x) · e^(Exp·x) · Kernel.</summary>
internal sealed record Term(int PiPower, ComplexRational Phase, ComplexPolynomial Poly, ComplexRational Exp, Kernel Kernel);

/// <summary>
/// A tempered distribution on the real line in the closed class: a finite sum of smooth multipliers (polynomial times exponential) times the basis kernels
/// δ^(m), Pf(1/x^k), H, sign, 1 and |x|^λ, each at its own center. Terms are reduced to a normal form on construction, so δ with a smooth multiplier
/// becomes a combination of δ's, and a polynomial times Pf(1/x^k) lowers k. Every operation either returns a member of the class or refuses with a code.
/// </summary>
internal sealed class Distribution
{
    internal ImmutableArray<Term> Terms { get; }

    private Distribution(ImmutableArray<Term> terms) => Terms = terms;

    internal static Distribution Zero { get; } = new([]);

    internal static ComplexRational Real(long value) => ComplexRational.Real(new Rational(value, 1));
    internal static ComplexRational ImaginaryUnit { get; } = new(Rational.Zero, Rational.One);

    internal bool IsZero => Terms.Length == 0;

    internal static Distribution Of(IEnumerable<Term> terms)
    {
        var merged = new Dictionary<(int, ComplexRational, ComplexRational, Kernel), ComplexPolynomial>();
        foreach (var raw in terms)
            foreach (var t in Reduce(raw))
            {
                var key = (t.PiPower, t.Phase, t.Exp, t.Kernel);
                merged[key] = merged.TryGetValue(key, out var existing) ? existing.Add(t.Poly) : t.Poly;
            }
        var result = merged.Where(p => !p.Value.IsZeroPolynomial)
            .Select(p => new Term(p.Key.Item1, p.Key.Item2, p.Value, p.Key.Item3, p.Key.Item4))
            .OrderBy(t => (int)t.Kernel.Kind).ThenBy(t => t.Kernel.Center).ThenBy(t => t.Kernel.Order).ThenBy(t => t.Kernel.Exponent)
            .ThenBy(t => t.Exp.Re).ThenBy(t => t.Exp.Im).ThenBy(t => t.PiPower).ThenBy(t => t.Phase.Re).ThenBy(t => t.Phase.Im);
        return new([.. result]);
    }

    internal static Distribution FromKernel(Kernel kernel) => Of([new Term(0, ComplexRational.Zero, ComplexPolynomial.One, ComplexRational.Zero, kernel)]);

    /// <summary>The smooth function p(x) e^(b x) as a regular distribution.</summary>
    internal static Distribution Smooth(ComplexPolynomial polynomial, ComplexRational exponent)
        => Of([new Term(0, ComplexRational.Zero, polynomial, exponent, Kernel.One)]);

    private static ComplexPolynomial XMinus(Rational a) => new([ComplexRational.Real(-a), ComplexRational.Real(Rational.One)]);

    private static ComplexPolynomial PowerOf(ComplexPolynomial p, int n)
    {
        var r = ComplexPolynomial.One;
        for (var i = 0; i < n; i++) r = r.Mul(p);
        return r;
    }

    private static BigInteger Choose(int n, int k)
    {
        var r = BigInteger.One;
        for (var i = 1; i <= k; i++) r = r * (n - k + i) / i;
        return r;
    }

    private static IEnumerable<Term> Reduce(Term t)
    {
        if (t.Poly.IsZeroPolynomial) yield break;
        var k = t.Kernel;
        var a = k.Center;
        switch (k.Kind)
        {
            case KernelKind.Delta:
            {
                // g δ^(m)_a = sum_j (-1)^j C(m, j) g^(j)(a) δ^(m-j)_a, with g = P e^(E x) and (P e^(E x))' = (P' + E P) e^(E x).
                var g = t.Poly;
                var at = ComplexRational.Real(a);
                for (var j = 0; j <= k.Order; j++)
                {
                    var sign = j % 2 == 0 ? Rational.One : -Rational.One;
                    var coefficient = g.Evaluate(at) * ComplexRational.Real(sign * new Rational(Choose(k.Order, j), 1));
                    yield return new Term(t.PiPower, t.Phase + t.Exp * at, ComplexPolynomial.Const(coefficient), ComplexRational.Zero, Kernel.Delta(k.Order - j, a));
                    g = g.Derivative().Add(g.Scale(t.Exp));
                }
                break;
            }
            case KernelKind.FinitePart:
            {
                // (x - a)^j Pf(1/(x - a)^k) is Pf(1/(x - a)^(k-j)) for j < k and (x - a)^(j-k) for j >= k.
                var q = t.Poly.Shift(a);
                for (var j = 0; j <= q.Degree; j++)
                {
                    if (ComplexPolynomial.IsZero(q[j])) continue;
                    if (j < k.Order) yield return t with { Poly = ComplexPolynomial.Const(q[j]), Kernel = Kernel.FinitePart(k.Order - j, a) };
                    else yield return t with { Poly = PowerOf(XMinus(a), j - k.Order).Scale(q[j]), Kernel = Kernel.One };
                }
                break;
            }
            case KernelKind.Abs or KernelKind.AbsSign:
            {
                if (k.Exponent <= -Rational.One)
                    throw new DistributionRefusal(DistributionCodes.OutsideClass, $"|x|^λ with λ = {k.Exponent} is not locally integrable, so it is not in the class (λ must exceed -1).");
                if (!k.Exponent.Denominator.IsOne) { yield return t; break; }
                var n = (int)k.Exponent.Numerator;
                var power = PowerOf(XMinus(a), n);
                var signed = k.Kind == KernelKind.AbsSign ? n % 2 == 0 : n % 2 != 0;
                yield return t with { Poly = t.Poly.Mul(power), Kernel = signed ? Kernel.Sign(a) : Kernel.One };
                break;
            }
            default:
                yield return t;
                break;
        }
    }

    // ---- linear structure ------------------------------------------------------------------------------------------------------

    internal Distribution Add(Distribution other) => Of(Terms.Concat(other.Terms));

    internal Distribution Negate() => ScaleBy(Real(-1), 0, ComplexRational.Zero);

    internal Distribution Subtract(Distribution other) => Add(other.Negate());

    /// <summary>Multiplies by c · π^pi · e^phase.</summary>
    internal Distribution ScaleBy(ComplexRational c, int piPower = 0, ComplexRational? phase = null)
        => Of(Terms.Select(t => t with { Poly = t.Poly.Scale(c), PiPower = t.PiPower + piPower, Phase = t.Phase + (phase ?? ComplexRational.Zero) }));

    /// <summary>Multiplies by the smooth function p(x) e^(b x).</summary>
    internal Distribution MultiplySmooth(ComplexPolynomial polynomial, ComplexRational exponent, ComplexRational? phase = null)
        => Of(Terms.Select(t => t with { Poly = t.Poly.Mul(polynomial), Exp = t.Exp + exponent, Phase = t.Phase + (phase ?? ComplexRational.Zero) }));

    // ---- derivative, translation, dilation ---------------------------------------------------------------------------------------

    private static IEnumerable<(Rational Scale, Kernel Kernel)> KernelDerivative(Kernel k)
    {
        switch (k.Kind)
        {
            case KernelKind.Delta: yield return (Rational.One, Kernel.Delta(k.Order + 1, k.Center)); break;
            case KernelKind.FinitePart: yield return (new Rational(-k.Order, 1), Kernel.FinitePart(k.Order + 1, k.Center)); break;
            case KernelKind.Heaviside: yield return (Rational.One, Kernel.Delta(0, k.Center)); break;
            case KernelKind.Sign: yield return (new Rational(2, 1), Kernel.Delta(0, k.Center)); break;
            case KernelKind.One: break;
            case KernelKind.Abs when k.Exponent > Rational.Zero: yield return (k.Exponent, Kernel.AbsSign(k.Exponent - Rational.One, k.Center)); break;
            case KernelKind.AbsSign when k.Exponent > Rational.Zero: yield return (k.Exponent, Kernel.Abs(k.Exponent - Rational.One, k.Center)); break;
            default:
                throw new DistributionRefusal(DistributionCodes.OutsideClass,
                    $"The derivative of this kernel (exponent {k.Exponent} between -1 and 0) has an exponent below -1 and needs an analytic continuation, so it leaves the class.");
        }
    }

    /// <summary>The distributional derivative, ⟨T′, φ⟩ = −⟨T, φ′⟩, by the product rule on each term.</summary>
    internal Distribution Derivative()
    {
        var terms = new List<Term>();
        foreach (var t in Terms)
        {
            terms.Add(t with { Poly = t.Poly.Derivative().Add(t.Poly.Scale(t.Exp)) });
            foreach (var (scale, kernel) in KernelDerivative(t.Kernel))
                terms.Add(t with { Poly = t.Poly.Scale(ComplexRational.Real(scale)), Kernel = kernel });
        }
        return Of(terms);
    }

    internal Distribution Derivative(int order)
    {
        var d = this;
        for (var i = 0; i < order; i++) d = d.Derivative();
        return d;
    }

    /// <summary>T(x - shift).</summary>
    internal Distribution Translate(Rational shift)
        => Of(Terms.Select(t => t with
        {
            Poly = t.Poly.Shift(-shift),
            Phase = t.Phase - t.Exp * ComplexRational.Real(shift),
            Kernel = t.Kernel with { Center = t.Kernel.Center + shift },
        }));

    private static bool TryRationalPower(Rational value, Rational exponent, out Rational result)
    {
        result = Rational.One;
        if (value == Rational.One || exponent == Rational.Zero) return true;
        var q = exponent.Denominator;
        if (q > 64) return false;
        BigInteger Root(BigInteger n)
        {
            if (n.IsOne || n.IsZero) return n;
            var guess = (BigInteger)Math.Round(Math.Pow((double)n, 1.0 / (int)q));
            for (var d = -2; d <= 2; d++)
            {
                var c = guess + d;
                if (c > 0 && BigInteger.Pow(c, (int)q) == n) return c;
            }
            return BigInteger.MinusOne;
        }
        var rn = Root(value.Numerator);
        var rd = Root(value.Denominator);
        if (rn < 0 || rd < 0) return false;
        var baseRoot = new Rational(rn, rd);
        var p = (int)exponent.Numerator;
        result = p >= 0 ? Ex.IntegerPower(baseRoot, p) : Ex.IntegerPower(Rational.One / baseRoot, -p);
        return true;
    }

    /// <summary>T(factor · x) for a nonzero rational factor.</summary>
    internal Distribution Dilate(Rational factor)
    {
        if (factor == Rational.Zero) throw new DistributionRefusal(DistributionCodes.OutsideClass, "A dilation by 0 is not a distribution.");
        var negative = factor < Rational.Zero;
        var magnitude = negative ? -factor : factor;
        var terms = new List<Term>();
        foreach (var t in Terms)
        {
            var k = t.Kernel;
            var moved = t with { Poly = t.Poly.Dilate(factor), Exp = t.Exp * ComplexRational.Real(factor), Kernel = k with { Center = k.Center / factor } };
            ComplexRational scale;
            switch (k.Kind)
            {
                case KernelKind.Delta:
                    scale = ComplexRational.Real(Ex.IntegerPower(Rational.One / factor, k.Order) / magnitude);
                    terms.Add(moved with { Poly = moved.Poly.Scale(scale) });
                    break;
                case KernelKind.FinitePart:
                    terms.Add(moved with { Poly = moved.Poly.Scale(ComplexRational.Real(Ex.IntegerPower(Rational.One / factor, k.Order))) });
                    break;
                case KernelKind.Heaviside when !negative:
                case KernelKind.One:
                    terms.Add(moved);
                    break;
                case KernelKind.Heaviside:
                    // H(-u) = 1 - H(u) away from u = 0.
                    terms.Add(moved with { Kernel = Kernel.One });
                    terms.Add(moved with { Poly = moved.Poly.Scale(Real(-1)) });
                    break;
                case KernelKind.Sign:
                    terms.Add(negative ? moved with { Poly = moved.Poly.Scale(Real(-1)) } : moved);
                    break;
                case KernelKind.Abs or KernelKind.AbsSign:
                    if (!TryRationalPower(magnitude, k.Exponent, out var factorPower))
                        throw new DistributionRefusal(DistributionCodes.OutsideClass, $"|{magnitude}|^{k.Exponent} is not a rational number, so the coefficient leaves the exact field.");
                    var sign = k.Kind == KernelKind.AbsSign && negative ? -factorPower : factorPower;
                    terms.Add(moved with { Poly = moved.Poly.Scale(ComplexRational.Real(sign)) });
                    break;
            }
        }
        return Of(terms);
    }

    // ---- support and temperedness ------------------------------------------------------------------------------------------------

    /// <summary>True when every term is a point mass or a derivative of one, so the support is a finite set.</summary>
    internal bool HasCompactSupport => Terms.All(t => t.Kernel.Kind == KernelKind.Delta);

    /// <summary>True when every term is a smooth multiplier, with no singular kernel.</summary>
    internal bool IsSmoothFunction => Terms.All(t => t.Kernel.Kind == KernelKind.One);

    /// <summary>A regular distribution is tempered when its multiplier does not grow exponentially, which for this class means a purely imaginary exponent.</summary>
    internal bool IsTempered => Terms.All(t => t.Kernel.Kind == KernelKind.Delta || t.Exp.Re == Rational.Zero);

    // ---- products ----------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The product of two members of the class. A product with a smooth function is always defined. The product of two step-type functions (1, H, sign) is the
    /// pointwise product. Any other product involves two singular factors and is undefined, never given a value by convention.
    /// </summary>
    internal Distribution Multiply(Distribution other)
    {
        if (other.IsSmoothFunction) return MultiplyBySmoothTerms(other);
        if (IsSmoothFunction) return other.MultiplyBySmoothTerms(this);
        static bool Step(Distribution d) => d.Terms.All(t => t.Kernel.Kind is KernelKind.One or KernelKind.Heaviside or KernelKind.Sign);
        if (Step(this) && Step(other))
        {
            var a = ToHeavisideBasis();
            var b = other.ToHeavisideBasis();
            var terms = new List<Term>();
            foreach (var s in a.Terms)
                foreach (var t in b.Terms)
                {
                    var kind = s.Kernel.Kind == KernelKind.One ? t.Kernel : t.Kernel.Kind == KernelKind.One ? s.Kernel : Kernel.Heaviside(Rational.Zero);
                    if (s.Kernel.Kind == KernelKind.Heaviside && t.Kernel.Kind == KernelKind.Heaviside)
                        kind = Kernel.Heaviside(s.Kernel.Center > t.Kernel.Center ? s.Kernel.Center : t.Kernel.Center);
                    terms.Add(new Term(s.PiPower + t.PiPower, s.Phase + t.Phase, s.Poly.Mul(t.Poly), s.Exp + t.Exp, kind));
                }
            return Of(terms);
        }
        var singular = Terms.Concat(other.Terms).Any(t => t.Kernel.Kind is KernelKind.Delta or KernelKind.FinitePart);
        throw new DistributionRefusal(singular ? DistributionCodes.SingularProduct : DistributionCodes.OutsideClass,
            singular ? "The product of two distributions where neither is a smooth function is undefined in this theory, and no value is assigned by convention."
                     : "This product of two non-smooth functions is not in the class.");
    }

    private Distribution MultiplyBySmoothTerms(Distribution smooth)
        => Of(Terms.SelectMany(t => smooth.Terms.Select(s => new Term(t.PiPower + s.PiPower, t.Phase + s.Phase, t.Poly.Mul(s.Poly), t.Exp + s.Exp, t.Kernel))));

    /// <summary>Rewrites sign(x - a) as 2 H(x - a) - 1, so that equal distributions have equal terms.</summary>
    internal Distribution ToHeavisideBasis()
    {
        var terms = new List<Term>();
        foreach (var t in Terms)
        {
            if (t.Kernel.Kind != KernelKind.Sign) { terms.Add(t); continue; }
            terms.Add(t with { Poly = t.Poly.Scale(Real(2)), Kernel = Kernel.Heaviside(t.Kernel.Center) });
            terms.Add(t with { Poly = t.Poly.Scale(Real(-1)), Kernel = Kernel.One });
        }
        return Of(terms);
    }

    /// <summary>Equality as distributions: the difference is zero once sign is written through H.</summary>
    internal bool EqualsDistribution(Distribution other) => Subtract(other).ToHeavisideBasis().IsZero;

    // ---- convolution -------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The convolution when one factor is a finite combination of δ and its derivatives (the compactly supported case this release supports):
    /// T * δ^(m)_a = T^(m)(x - a). Otherwise convolution-undefined, since neither factor is shown to have compact support.
    /// </summary>
    internal Distribution Convolve(Distribution other)
    {
        var (spike, rest) = other.HasCompactSupport ? (other, this) : HasCompactSupport ? (this, other) : (null, null);
        if (spike is null || rest is null)
            throw new DistributionRefusal(DistributionCodes.ConvolutionUndefined,
                "Neither factor is a finite combination of point masses and their derivatives, so no factor is shown to have compact support and no other sufficient condition applies.");
        var terms = new List<Distribution>();
        foreach (var t in spike.Terms)
        {
            var scalar = t.Poly[0];
            terms.Add(rest.Derivative(t.Kernel.Order).Translate(t.Kernel.Center).ScaleBy(scalar, t.PiPower, t.Phase));
        }
        return terms.Aggregate(Zero, (sum, d) => sum.Add(d));
    }

    // ---- Fourier transform -------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The Fourier transform with F(ω) = ∫ f(t) e^(−iωt) dt, defined by ⟨FT, φ⟩ = ⟨T, Fφ⟩. Refused with not-tempered for a term with exponential growth, and with
    /// unsupported:outside-class when a kernel's transform needs a coefficient outside the exact field (non-integer powers).
    /// </summary>
    internal Distribution Fourier()
    {
        var total = Zero;
        foreach (var t in Terms)
        {
            if (t.Kernel.Kind != KernelKind.Delta && t.Exp.Re != Rational.Zero)
                throw new DistributionRefusal(DistributionCodes.NotTempered, "A term has exponential growth e^(c x) with c not purely imaginary, so it is not a tempered distribution and has no Fourier transform in this class.");
            var beta = t.Exp.Im;
            var center = t.Kernel.Center;
            // F[p(x) e^(iβx) K(x − a)](ω) = p(iD) [ e^(iaβ) e^(−iaω) F[K](ω − β) ].
            var inner = KernelTransform(t.Kernel).Translate(beta)
                .MultiplySmooth(ComplexPolynomial.One, new ComplexRational(Rational.Zero, -center), new ComplexRational(Rational.Zero, center * beta));
            var sum = Zero;
            var derived = inner;
            for (var j = 0; j <= t.Poly.Degree; j++)
            {
                if (!ComplexPolynomial.IsZero(t.Poly[j])) sum = sum.Add(derived.ScaleBy(t.Poly[j]));
                derived = derived.Derivative().ScaleBy(ImaginaryUnit);
            }
            total = total.Add(sum.ScaleBy(ComplexRational.Real(Rational.One), t.PiPower, t.Phase));
        }
        return total;
    }

    /// <summary>The inverse transform, T ↦ (1/2π) F[T](−x), the inverse under the convention above.</summary>
    internal Distribution InverseFourier() => Fourier().Dilate(-Rational.One).ScaleBy(ComplexRational.Real(new Rational(1, 2)), -1);

    private static Distribution KernelTransform(Kernel k)
    {
        var zero = Rational.Zero;
        switch (k.Kind)
        {
            case KernelKind.Delta:
                return Smooth(new ComplexPolynomial([.. Enumerable.Repeat(ComplexRational.Zero, k.Order), PowerOfI(k.Order)]), ComplexRational.Zero);
            case KernelKind.One:
                return FromKernel(Kernel.Delta(0, zero)).ScaleBy(Real(2), 1);
            case KernelKind.FinitePart:
            {
                // Pf(1/x^k) = ((-1)^(k-1)/(k-1)!) D^(k-1) PV(1/x), F[PV(1/x)] = -iπ sign(ω), and F[D^m T] = (iω)^m F[T].
                var m = k.Order - 1;
                var factorial = BigInteger.One;
                for (var i = 2; i <= m; i++) factorial *= i;
                var c = new Rational(m % 2 == 0 ? 1 : -1, 1) / new Rational(factorial, 1);
                var coefficient = ComplexRational.Real(c) * PowerOfI(m) * new ComplexRational(Rational.Zero, -Rational.One);
                return Of([new Term(1, ComplexRational.Zero, new ComplexPolynomial([.. Enumerable.Repeat(ComplexRational.Zero, m), coefficient]), ComplexRational.Zero, Kernel.Sign(zero))]);
            }
            case KernelKind.Heaviside:
                // F[H] = π δ + PV(1/(iω)) = π δ − i PV(1/ω).
                return FromKernel(Kernel.Delta(0, zero)).ScaleBy(Real(1), 1)
                    .Add(FromKernel(Kernel.FinitePart(1, zero)).ScaleBy(new ComplexRational(Rational.Zero, -Rational.One)));
            case KernelKind.Sign:
                return FromKernel(Kernel.FinitePart(1, zero)).ScaleBy(new ComplexRational(Rational.Zero, new Rational(-2, 1)));
            default:
                throw new DistributionRefusal(DistributionCodes.OutsideClass,
                    $"The transform of |x|^λ with λ = {k.Exponent} needs the coefficient −2 sin(πλ/2) Γ(λ + 1) and, for λ > 0, a finite-part continuation of |ω|^(−λ−1), so it is outside the exact class.");
        }
    }

    private static ComplexRational PowerOfI(int n) => (n % 4) switch
    {
        0 => Real(1),
        1 => ImaginaryUnit,
        2 => Real(-1),
        _ => new ComplexRational(Rational.Zero, -Rational.One),
    };

    // ---- composition with a function ---------------------------------------------------------------------------------------------

    /// <summary>
    /// δ∘g for a polynomial g with real rational coefficients: the sum of δ_(x_i) / |g′(x_i)| over the real zeros, all of which must be simple and rational.
    /// A repeated real zero is unsupported:non-simple-zero. A simple real zero that is irrational is unsupported:irrational-zero, since centers are exact rationals.
    /// </summary>
    internal static Distribution DeltaOfPolynomial(RPoly g)
    {
        if (g.IsZero) throw new DistributionRefusal(DistributionCodes.OutsideClass, "δ of the zero function is not defined.");
        if (g.Degree == 0) return Zero;
        var work = g;
        var roots = new List<Rational>();
        foreach (var root in RationalRoots(g))
        {
            var multiplicity = 0;
            while (work.Evaluate(root) == Rational.Zero)
            {
                work = work.DivRem(new RPoly([-root, Rational.One])).Quotient;
                multiplicity++;
            }
            if (multiplicity > 1) throw new DistributionRefusal(DistributionCodes.NonSimpleZero, $"g has a repeated real zero at {root} (g′ vanishes there), so δ∘g is undefined.");
            roots.Add(root);
        }
        if (work.Degree >= 1)
        {
            var squareFreePart = RPoly.Gcd(work, work.Derivative());
            if (squareFreePart.Degree >= 1 && SturmRealRootCount(squareFreePart.Monic()) > 0)
                throw new DistributionRefusal(DistributionCodes.NonSimpleZero, "g has a repeated real zero that is not rational, so δ∘g is undefined.");
            if (SturmRealRootCount(work.Monic()) > 0)
                throw new DistributionRefusal(DistributionCodes.IrrationalZero, "g has a simple real zero that is not rational; the centers of this class are exact rationals.");
        }
        var derivative = g.Derivative();
        var terms = roots.Select(r =>
        {
            var slope = derivative.Evaluate(r);
            var magnitude = slope < Rational.Zero ? -slope : slope;
            return new Term(0, ComplexRational.Zero, ComplexPolynomial.Const(ComplexRational.Real(Rational.One / magnitude)), ComplexRational.Zero, Kernel.Delta(0, r));
        });
        return Of(terms);
    }

    /// <summary>The rational roots of a rational polynomial, by the rational root theorem on the integer-scaled polynomial (divisors up to a fixed limit).</summary>
    internal static IEnumerable<Rational> RationalRoots(RPoly p)
    {
        var c = p.Coefficients.ToList();
        var denominator = c.Aggregate(BigInteger.One, (l, q) => l / BigInteger.GreatestCommonDivisor(l, q.Denominator) * q.Denominator);
        var integers = c.Select(q => q.Numerator * (denominator / q.Denominator)).ToList();
        var found = new List<Rational>();
        var trailing = 0;
        while (trailing < integers.Count && integers[trailing].IsZero) trailing++;
        if (trailing > 0) found.Add(Rational.Zero);
        var constant = BigInteger.Abs(integers[trailing]);
        var lead = BigInteger.Abs(integers[^1]);
        var limit = new BigInteger(2_000_000);
        if (constant > limit * limit || lead > limit * limit)
            throw new DistributionRefusal(DistributionCodes.ResourceLimited, "The coefficients are too large for the exact search of rational zeros.");
        foreach (var n in Divisors(constant))
            foreach (var d in Divisors(lead))
                foreach (var sign in new[] { 1, -1 })
                {
                    var candidate = new Rational(sign * n, d);
                    if (p.Evaluate(candidate) == Rational.Zero && !found.Contains(candidate)) found.Add(candidate);
                }
        return found.OrderBy(r => r);
    }

    private static IEnumerable<BigInteger> Divisors(BigInteger n)
    {
        var small = new List<BigInteger>();
        var large = new List<BigInteger>();
        for (BigInteger i = 1; i * i <= n; i++)
        {
            if (n % i != 0) continue;
            small.Add(i);
            if (i * i != n) large.Add(n / i);
        }
        return small.Concat(Enumerable.Reverse(large));
    }

    /// <summary>The number of distinct real roots of a square-free rational polynomial, by Sturm's theorem in exact arithmetic.</summary>
    internal static int SturmRealRootCount(RPoly p)
    {
        var sequence = new List<RPoly> { p, p.Derivative() };
        while (!sequence[^1].IsZero)
        {
            var remainder = sequence[^2].DivRem(sequence[^1]).Remainder.Neg();
            if (remainder.IsZero) break;
            sequence.Add(remainder);
        }
        static int Changes(IEnumerable<int> signs)
        {
            var list = signs.Where(s => s != 0).ToList();
            return list.Zip(list.Skip(1)).Count(pair => pair.First != pair.Second);
        }
        int AtInfinity(bool positive) => Changes(sequence.Select(q => positive || q.Degree % 2 == 0 ? q.Lead.Numerator.Sign : -q.Lead.Numerator.Sign));
        return AtInfinity(false) - AtInfinity(true);
    }
}
