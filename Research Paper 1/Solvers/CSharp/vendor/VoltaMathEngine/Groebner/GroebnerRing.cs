using System.Numerics;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.PolynomialOptimization;

namespace VoltaMathEngine.Groebner;

/// <summary>
/// The coefficient field: the rationals, or the integers modulo a prime p. An element of GF(p) is stored as the rational k/1 with 0 ≤ k &lt; p. A
/// composite modulus is not a field (S-polynomials need leading coefficients to be invertible) and is refused.
/// </summary>
public sealed class CoefficientField
{
    private CoefficientField(BigInteger? modulus) => Modulus = modulus;

    public static CoefficientField Rationals { get; } = new(null);

    public BigInteger? Modulus { get; }

    public bool IsRational => Modulus is null;

    public string Name => Modulus is { } p ? $"GF({p})" : "Q";

    public static CoefficientField Prime(BigInteger p)
    {
        if (p < 2)
            throw new GroebnerRefusal(GroebnerCodes.InvalidArgument, "the modulus must be a prime p ≥ 2");
        if (!IsPrime(p))
            throw new GroebnerRefusal(GroebnerCodes.NonFieldCoefficients, $"{p} is not prime, so the integers modulo {p} are not a field and leading coefficients need not be invertible");
        return new CoefficientField(p);
    }

    /// <summary>Deterministic primality: trial division below 2^20, then Miller–Rabin with the first 20 prime bases, which is exact below 3.3·10^24.</summary>
    private static bool IsPrime(BigInteger n)
    {
        if (n < 2) return false;
        foreach (int q in new[] { 2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71 })
        {
            if (n == q) return true;
            if (n % q == 0) return false;
        }
        if (n > BigInteger.Parse("3317044064679887385961981", System.Globalization.CultureInfo.InvariantCulture))
            throw new GroebnerRefusal(GroebnerCodes.SizeCap, "the modulus is above 3.3·10^24, where primality is not decided exactly here");
        var d = n - 1;
        var s = 0;
        while (d.IsEven) { d >>= 1; s++; }
        foreach (int a in new[] { 2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41 })
        {
            var x = BigInteger.ModPow(a, d, n);
            if (x == 1 || x == n - 1) continue;
            var composite = true;
            for (var r = 1; r < s && composite; r++)
            {
                x = BigInteger.ModPow(x, 2, n);
                if (x == n - 1) composite = false;
            }
            if (composite) return false;
        }
        return true;
    }

    /// <summary>The image of a rational number in the field. Over GF(p) a denominator divisible by p has no image and is refused.</summary>
    public Rational Map(Rational value)
    {
        if (Modulus is not { } p) return value;
        if (value.Denominator % p == 0)
            throw new GroebnerRefusal(GroebnerCodes.InvalidArgument, $"the coefficient {value} has a denominator divisible by {p}, so it has no value modulo {p}");
        var k = Mod(value.Numerator * BigInteger.ModPow(Mod(value.Denominator, p), p - 2, p), p);
        return new Rational(k, 1);
    }

    private static BigInteger Mod(BigInteger a, BigInteger p) { var r = a % p; return r.Sign < 0 ? r + p : r; }

    public Rational Add(Rational a, Rational b) => Modulus is { } p ? new Rational(Mod(a.Numerator + b.Numerator, p), 1) : a + b;
    public Rational Sub(Rational a, Rational b) => Modulus is { } p ? new Rational(Mod(a.Numerator - b.Numerator, p), 1) : a - b;
    public Rational Mul(Rational a, Rational b) => Modulus is { } p ? new Rational(Mod(a.Numerator * b.Numerator, p), 1) : a * b;
    public Rational Neg(Rational a) => Modulus is { } p ? new Rational(Mod(-a.Numerator, p), 1) : -a;

    public Rational Div(Rational a, Rational b)
    {
        if (b == Rational.Zero) throw new DivideByZeroException("division by zero in the coefficient field");
        return Modulus is { } p ? new Rational(Mod(a.Numerator * BigInteger.ModPow(b.Numerator, p - 2, p), p), 1) : a / b;
    }
}

/// <summary>A polynomial whose terms are sorted by a monomial order, largest first; coefficients are nonzero elements of the ring's field.</summary>
public sealed class GbPolynomial
{
    internal GbPolynomial(Monomial[] monomials, Rational[] coefficients)
    {
        Monomials = monomials;
        Coefficients = coefficients;
    }

    internal Monomial[] Monomials { get; }
    internal Rational[] Coefficients { get; }

    public int Length => Monomials.Length;
    public bool IsZero => Monomials.Length == 0;
    public Monomial LeadingMonomial => IsZero ? throw new GroebnerRefusal(GroebnerCodes.ZeroPolynomial, "the zero polynomial has no leading term") : Monomials[0];
    public Rational LeadingCoefficient => IsZero ? throw new GroebnerRefusal(GroebnerCodes.ZeroPolynomial, "the zero polynomial has no leading term") : Coefficients[0];
    public int Degree => IsZero ? -1 : Monomials.Max(static m => m.Degree);
    public bool IsConstant => Monomials.Length == 1 && Monomials[0].Degree == 0;
}

/// <summary>
/// A polynomial ring K[x1, …, xn] with a monomial order. Every operation keeps terms sorted by the order and coefficients reduced in the field. The
/// division algorithm and S-polynomials live here so that all of them share one budget check.
/// </summary>
public sealed class GbRing
{
    public GbRing(int variables, MonomialOrder order, CoefficientField field)
    {
        if (order.Variables != variables) throw new ArgumentException("the order is for a different number of variables");
        Variables = variables;
        Order = order;
        Field = field;
    }

    public int Variables { get; }
    public MonomialOrder Order { get; }
    public CoefficientField Field { get; }

    public GbRing WithOrder(MonomialOrder order) => new(Variables, order, Field);

    public GbPolynomial Zero { get; } = new([], []);

    public GbPolynomial One => Constant(Rational.One);

    /// <summary>The monomial m with coefficient 1.</summary>
    public GbPolynomial Term(Monomial m) => new([m], [Rational.One]);

    public GbPolynomial Constant(Rational value)
    {
        var c = Field.Map(value);
        return c == Rational.Zero ? Zero : new([Monomial.One(Variables)], [c]);
    }

    public GbPolynomial FromExact(ExactPolynomial p)
    {
        var terms = p.Terms.Select(t => (t.Key, Field.Map(t.Value))).Where(static t => t.Item2 != Rational.Zero).ToList();
        terms.Sort((a, b) => Order.Compare(b.Key, a.Key));
        return new([.. terms.Select(static t => t.Key)], [.. terms.Select(static t => t.Item2)]);
    }

    public GbPolynomial Reorder(GbPolynomial p)
    {
        var index = Enumerable.Range(0, p.Length).ToArray();
        Array.Sort(index, (a, b) => Order.Compare(p.Monomials[b], p.Monomials[a]));
        return new([.. index.Select(i => p.Monomials[i])], [.. index.Select(i => p.Coefficients[i])]);
    }

    public ExactPolynomial ToExact(GbPolynomial p)
        => new(Variables, p.Monomials.Select((m, i) => new KeyValuePair<Monomial, Rational>(m, p.Coefficients[i])));

    public string Text(GbPolynomial p, IReadOnlyList<string> names) => p.IsZero ? "0" : ToExact(p).ToText(names);

    public GbPolynomial Monic(GbPolynomial p)
    {
        if (p.IsZero || p.Coefficients[0] == Rational.One) return p;
        var lc = p.Coefficients[0];
        return new(p.Monomials, [.. p.Coefficients.Select(c => Field.Div(c, lc))]);
    }

    public GbPolynomial Scale(GbPolynomial p, Rational c)
    {
        if (c == Rational.Zero) return Zero;
        return new(p.Monomials, [.. p.Coefficients.Select(a => Field.Mul(a, c))]);
    }

    /// <summary>c·m·g, sorted (multiplying by a monomial keeps the order of the terms).</summary>
    public GbPolynomial MulTerm(GbPolynomial g, Rational c, Monomial m)
    {
        if (c == Rational.Zero || g.IsZero) return Zero;
        return new([.. g.Monomials.Select(x => x.Multiply(m))], [.. g.Coefficients.Select(a => Field.Mul(a, c))]);
    }

    public GbPolynomial Add(GbPolynomial a, GbPolynomial b) => Combine(a, Rational.One, Monomial.One(Variables), b);

    public GbPolynomial Sub(GbPolynomial a, GbPolynomial b) => Combine(a, Field.Neg(Rational.One), Monomial.One(Variables), b);

    /// <summary>a + c·m·b by merging two sorted term lists.</summary>
    public GbPolynomial Combine(GbPolynomial a, Rational c, Monomial m, GbPolynomial b) => CombineFrom(a, 0, c, m, b);

    /// <summary>(the terms of a from index start on) + c·m·b.</summary>
    private GbPolynomial CombineFrom(GbPolynomial a, int start, Rational c, Monomial m, GbPolynomial b)
    {
        if ((c == Rational.Zero || b.IsZero) && start == 0) return a;
        var monomials = new List<Monomial>(a.Length - start + b.Length);
        var coefficients = new List<Rational>(a.Length - start + b.Length);
        int i = start, j = c == Rational.Zero ? b.Length : 0;
        var one = m.Degree == 0;
        while (i < a.Length || j < b.Length)
        {
            var bm = j < b.Length ? (one ? b.Monomials[j] : b.Monomials[j].Multiply(m)) : null;
            var cmp = i >= a.Length ? -1 : j >= b.Length ? 1 : Order.Compare(a.Monomials[i], bm);
            if (cmp > 0) { monomials.Add(a.Monomials[i]); coefficients.Add(a.Coefficients[i]); i++; }
            else if (cmp < 0) { monomials.Add(bm!); coefficients.Add(Field.Mul(c, b.Coefficients[j])); j++; }
            else
            {
                var v = Field.Add(a.Coefficients[i], Field.Mul(c, b.Coefficients[j]));
                if (v != Rational.Zero) { monomials.Add(a.Monomials[i]); coefficients.Add(v); }
                i++; j++;
            }
        }
        return new([.. monomials], [.. coefficients]);
    }

    public GbPolynomial Multiply(GbPolynomial a, GbPolynomial b)
    {
        var result = Zero;
        for (var i = 0; i < a.Length; i++) result = Combine(result, a.Coefficients[i], a.Monomials[i], b);
        return result;
    }

    public bool Equal(GbPolynomial a, GbPolynomial b)
    {
        if (a.Length != b.Length) return false;
        for (var i = 0; i < a.Length; i++)
            if (!a.Monomials[i].Equals(b.Monomials[i]) || a.Coefficients[i] != b.Coefficients[i]) return false;
        return true;
    }

    public static Monomial Lcm(Monomial a, Monomial b) => new(Enumerable.Range(0, a.Count).Select(i => Math.Max(a[i], b[i])));

    public static Monomial Quotient(Monomial a, Monomial b) => new(Enumerable.Range(0, a.Count).Select(i => a[i] - b[i]));

    public static bool Coprime(Monomial a, Monomial b) => Enumerable.Range(0, a.Count).All(i => a[i] == 0 || b[i] == 0);

    /// <summary>Whether p involves only the variables with index ≥ from.</summary>
    public static bool FreeOfFirst(GbPolynomial p, int from) => p.Monomials.All(m => Enumerable.Range(0, from).All(i => m[i] == 0));

    // ---- division ----------------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The division algorithm: while p ≠ 0, divide its leading term by the first fᵢ whose leading term divides it, else move it to the remainder.
    /// Zero divisors are skipped. Each subtraction is one step, counted against the budget; a breach throws, so no half-reduced polynomial escapes.
    /// </summary>
    public DivisionResult Divide(GbPolynomial f, IReadOnlyList<GbPolynomial> divisors, GroebnerBudget budget, int? maxSteps = null)
    {
        var quotients = divisors.Select(_ => new List<(Monomial, Rational)>()).ToArray();
        var remainderMonomials = new List<Monomial>();
        var remainderCoefficients = new List<Rational>();
        var p = f;
        var start = 0;
        var steps = 0;
        while (start < p.Length)
        {
            var lm = p.Monomials[start];
            var lc = p.Coefficients[start];
            var divided = false;
            for (var i = 0; i < divisors.Count; i++)
            {
                var g = divisors[i];
                if (g.IsZero || !g.Monomials[0].Divides(lm)) continue;
                steps++;
                if (maxSteps is { } cap && steps > cap)
                    throw new GroebnerRefusal(GroebnerCodes.LimitedSteps, $"the division reached its cap of {cap} steps; the partial quotients and remainder are withheld");
                budget.Step();
                var m = Quotient(lm, g.Monomials[0]);
                var c = Field.Div(lc, g.Coefficients[0]);
                quotients[i].Add((m, c));
                p = CombineFrom(p, start, Field.Neg(c), m, g);
                start = 0;
                divided = true;
                break;
            }
            if (divided) continue;
            remainderMonomials.Add(lm);
            remainderCoefficients.Add(lc);
            start++;
        }
        var qs = quotients.Select(q =>
        {
            var terms = q.ToList();
            terms.Sort((a, b) => Order.Compare(b.Item1, a.Item1));
            return new GbPolynomial([.. terms.Select(static t => t.Item1)], [.. terms.Select(static t => t.Item2)]);
        }).ToArray();
        return new DivisionResult(qs, new GbPolynomial([.. remainderMonomials], [.. remainderCoefficients]), steps);
    }

    /// <summary>The remainder of f on division by G, without recording quotients.</summary>
    public GbPolynomial Remainder(GbPolynomial f, IReadOnlyList<GbPolynomial> divisors, GroebnerBudget budget)
    {
        var remainderMonomials = new List<Monomial>();
        var remainderCoefficients = new List<Rational>();
        var p = f;
        var start = 0;
        while (start < p.Length)
        {
            var lm = p.Monomials[start];
            GbPolynomial? divisor = null;
            foreach (var g in divisors)
                if (!g.IsZero && g.Monomials[0].Divides(lm)) { divisor = g; break; }
            if (divisor is null)
            {
                remainderMonomials.Add(lm);
                remainderCoefficients.Add(p.Coefficients[start]);
                start++;
                continue;
            }
            budget.Step();
            p = CombineFrom(p, start, Field.Neg(Field.Div(p.Coefficients[start], divisor.Coefficients[0])), Quotient(lm, divisor.Monomials[0]), divisor);
            start = 0;
        }
        return new GbPolynomial([.. remainderMonomials], [.. remainderCoefficients]);
    }

    /// <summary>S(f, g) = (L/LT(f))·f − (L/LT(g))·g with L the lcm of the leading monomials. Leading terms carry their coefficients.</summary>
    public GbPolynomial SPolynomial(GbPolynomial f, GbPolynomial g)
    {
        if (f.IsZero || g.IsZero)
            throw new GroebnerRefusal(GroebnerCodes.ZeroInput, "an S-polynomial needs two nonzero polynomials");
        var l = Lcm(f.Monomials[0], g.Monomials[0]);
        var left = MulTerm(f, Field.Div(Rational.One, f.Coefficients[0]), Quotient(l, f.Monomials[0]));
        return Combine(left, Field.Neg(Field.Div(Rational.One, g.Coefficients[0])), Quotient(l, g.Monomials[0]), g);
    }
}

public sealed record DivisionResult(GbPolynomial[] Quotients, GbPolynomial Remainder, int Steps);
