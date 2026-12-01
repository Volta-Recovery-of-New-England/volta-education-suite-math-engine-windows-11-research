using System.Numerics;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Calculus.Amp;

/// <summary>
/// An exact constant of the form Σ r · m where r is rational and m is a monomial in a fixed symbol set: primes with fractional exponents (radicals),
/// π, e, Γ(f) for 0 &lt; f &lt; 1 non-half-integer, and a unit-modulus phase e^(iπρ). Products close; sums keep distinct monomials apart.
/// Nothing here is an approximation; <see cref="ToComplex"/> is the only numerical view and is labelled as such.
/// </summary>
internal sealed class AConst : IEquatable<AConst>
{
    private readonly Dictionary<AMono, Rational> _terms;

    private AConst(Dictionary<AMono, Rational> terms) { _terms = terms; }

    internal static AConst Zero { get; } = new(new Dictionary<AMono, Rational>());
    internal static AConst One { get; } = Of(Rational.One);
    internal static AConst Of(Rational r) => r == Rational.Zero ? Zero : new(new Dictionary<AMono, Rational> { [AMono.Unit] = r });
    internal static AConst Of(long n) => Of(new Rational(n, 1));
    internal static AConst Pi { get; } = FromMono(Rational.One, new Dictionary<string, Rational> { ["pi"] = Rational.One });
    internal static AConst SqrtPi { get; } = FromMono(Rational.One, new Dictionary<string, Rational> { ["pi"] = new Rational(1, 2) });
    internal static AConst I { get; } = Phase(new Rational(1, 2));

    /// <summary>e^(iπρ).</summary>
    internal static AConst Phase(Rational rho) => FromMono(Rational.One, new Dictionary<string, Rational> { ["ph"] = rho });

    /// <summary>e^c for a rational c.</summary>
    internal static AConst E(Rational c) => c == Rational.Zero ? One : FromMono(Rational.One, new Dictionary<string, Rational> { ["e"] = c });

    /// <summary>Γ(r) for rational r &gt; 0, reduced to Γ(f) with 0 &lt; f &lt; 1 and a rational factor; integers and half-integers are exact.</summary>
    internal static AConst? Gamma(Rational r)
    {
        if (r <= Rational.Zero) return null;
        var whole = Floor(r);
        var f = r - new Rational(whole, BigInteger.One);
        var k = whole;
        if (f == Rational.Zero) { f = Rational.One; k -= 1; }
        var scalar = Rational.One;
        for (var j = 0; j < (int)k; j++) scalar *= f + new Rational(j, 1);
        if (f == Rational.One) return Of(scalar);
        if (f == new Rational(1, 2)) return FromMono(scalar, new Dictionary<string, Rational> { ["pi"] = new Rational(1, 2) });
        return FromMono(scalar, new Dictionary<string, Rational> { ["G" + f.Numerator + "/" + f.Denominator] = Rational.One });
    }

    internal bool IsZero => _terms.Count == 0;

    /// <summary>Each monomial as its rational coefficient and symbol powers, in a fixed order, for writing the constant out as an expression.</summary>
    internal IEnumerable<(Rational Coefficient, IReadOnlyDictionary<string, Rational> Powers)> Monomials => _terms.OrderBy(kv => kv.Key.Key, StringComparer.Ordinal).Select(kv => (kv.Value, kv.Key.Powers));
    internal int TermCount => _terms.Count;
    internal bool IsRational => _terms.Count == 0 || (_terms.Count == 1 && _terms.ContainsKey(AMono.Unit));
    internal Rational RationalValue => _terms.TryGetValue(AMono.Unit, out var v) ? v : Rational.Zero;
    internal bool IsSingleMonomial => _terms.Count == 1;

    internal AConst Add(AConst other)
    {
        var r = new Dictionary<AMono, Rational>(_terms);
        foreach (var (m, c) in other._terms)
        {
            var sum = (r.TryGetValue(m, out var x) ? x : Rational.Zero) + c;
            if (sum == Rational.Zero) r.Remove(m); else r[m] = sum;
        }
        return new(r);
    }

    internal AConst Negate() => new(_terms.ToDictionary(kv => kv.Key, kv => -kv.Value));
    internal AConst Subtract(AConst other) => Add(other.Negate());
    internal AConst Scale(Rational r) => r == Rational.Zero ? Zero : new(_terms.ToDictionary(kv => kv.Key, kv => kv.Value * r));

    internal AConst Multiply(AConst other)
    {
        var result = Zero;
        foreach (var (m1, c1) in _terms)
            foreach (var (m2, c2) in other._terms)
            {
                var powers = new Dictionary<string, Rational>(m1.Powers);
                foreach (var (k, e) in m2.Powers) powers[k] = (powers.TryGetValue(k, out var x) ? x : Rational.Zero) + e;
                result = result.Add(FromMono(c1 * c2, powers));
            }
        return result;
    }

    /// <summary>The reciprocal of a single-monomial constant, or null for a sum (a sum can vanish or cannot be inverted exactly in this symbol set).</summary>
    internal AConst? Reciprocal()
    {
        if (_terms.Count != 1) return null;
        var (m, c) = _terms.First();
        return FromMono(Rational.One / c, m.Powers.ToDictionary(kv => kv.Key, kv => -kv.Value));
    }

    /// <summary>this^q for a single-monomial constant. A negative rational base with a non-integer exponent is refused (the real power is undefined).</summary>
    internal AConst? Power(Rational q)
    {
        if (q == Rational.Zero) return One;
        if (_terms.Count != 1) return null;
        var (m, c) = _terms.First();
        var powers = new Dictionary<string, Rational>();
        foreach (var (k, e) in m.Powers) powers[k] = e * q;
        var scalar = c;
        var integerExponent = q.Denominator == BigInteger.One;
        if (scalar < Rational.Zero)
        {
            if (!integerExponent) return null;
            var sign = q.Numerator.IsEven ? Rational.One : -Rational.One;
            scalar = -scalar;
            var p = IntegerPower(scalar, q);
            return p is null ? null : FromMono(sign * p.Value, powers);
        }
        if (integerExponent)
        {
            var p = IntegerPower(scalar, q);
            return p is null ? null : FromMono(p.Value, powers);
        }
        // Rational exponent: factor numerator and denominator into primes and move them into radical symbols.
        foreach (var (prime, e) in Factor(scalar.Numerator) ?? throw new InvalidOperationException()) powers["p" + prime] = (powers.TryGetValue("p" + prime, out var x) ? x : Rational.Zero) + new Rational(e, 1) * q;
        foreach (var (prime, e) in Factor(scalar.Denominator) ?? throw new InvalidOperationException()) powers["p" + prime] = (powers.TryGetValue("p" + prime, out var x) ? x : Rational.Zero) - new Rational(e, 1) * q;
        return FromMono(Rational.One, powers);
    }

    private static Rational? IntegerPower(Rational r, Rational q)
    {
        var n = (int)q.Numerator;
        if (Math.Abs(n) > 4096) return null;
        var p = n >= 0 ? BigInteger.Pow(r.Numerator, n) : BigInteger.Pow(r.Denominator, -n);
        var d = n >= 0 ? BigInteger.Pow(r.Denominator, n) : BigInteger.Pow(r.Numerator, -n);
        return new Rational(p, d);
    }

    private static Dictionary<BigInteger, int>? Factor(BigInteger n)
    {
        var result = new Dictionary<BigInteger, int>();
        n = BigInteger.Abs(n);
        for (BigInteger p = 2; p * p <= n && p < 1_000_000; p += p == 2 ? 1 : 2)
            while (n % p == 0) { result[p] = (result.TryGetValue(p, out var c) ? c : 0) + 1; n /= p; }
        if (n > 1) result[n] = (result.TryGetValue(n, out var c2) ? c2 : 0) + 1;
        return result;
    }

    internal static BigInteger Floor(Rational r)
    {
        var q = BigInteger.DivRem(r.Numerator, r.Denominator, out var rem);
        return rem.Sign < 0 ? q - 1 : q;
    }

    private static AConst FromMono(Rational scalar, Dictionary<string, Rational> powers)
    {
        if (scalar == Rational.Zero) return Zero;
        var kept = new Dictionary<string, Rational>();
        foreach (var (key, e) in powers)
        {
            if (e == Rational.Zero) continue;
            if (key.StartsWith('p') && key != "pi" && key != "ph")
            {
                var prime = BigInteger.Parse(key[1..]);
                var whole = Floor(e);
                var frac = e - new Rational(whole, BigInteger.One);
                var w = (int)whole;
                scalar *= w >= 0 ? new Rational(BigInteger.Pow(prime, w), BigInteger.One) : new Rational(BigInteger.One, BigInteger.Pow(prime, -w));
                if (frac != Rational.Zero) kept[key] = frac;
            }
            else if (key == "ph")
            {
                // Reduce the phase to (-1, 1]; a phase of exactly 1 is -1.
                var two = new Rational(2, 1);
                var reduced = e - two * new Rational(Floor(e / two), BigInteger.One);
                if (reduced > Rational.One) reduced -= two;
                if (reduced == -Rational.One) reduced = Rational.One;
                if (reduced == Rational.One) { scalar = -scalar; continue; }
                if (reduced != Rational.Zero) kept[key] = reduced;
            }
            else kept[key] = e;
        }
        return new(new Dictionary<AMono, Rational> { [new AMono(kept)] = scalar });
    }

    /// <summary>A floating-point view for numerical comparison only; it never feeds a status above Numerical.</summary>
    internal Complex ToComplex()
    {
        Complex total = Complex.Zero;
        foreach (var (m, c) in _terms)
        {
            var value = new Complex(c.ToDouble(), 0);
            foreach (var (key, e) in m.Powers)
            {
                var ex = e.ToDouble();
                value *= key switch
                {
                    "pi" => Complex.Pow(Math.PI, ex),
                    "e" => Math.Exp(ex),
                    "ph" => Complex.Exp(new Complex(0, Math.PI * ex)),
                    _ when key[0] == 'p' => Complex.Pow(double.Parse(key[1..]), ex),
                    _ => Complex.Pow(GammaOfSymbol(key), ex),
                };
            }
            total += value;
        }
        return total;
    }

    private static double GammaOfSymbol(string key)
    {
        var parts = key[1..].Split('/');
        return GammaDouble(double.Parse(parts[0]) / double.Parse(parts[1]));
    }

    /// <summary>Lanczos approximation (g = 7, n = 9); about 15 digits, used for numerical views only.</summary>
    internal static double GammaDouble(double z)
    {
        if (z < 0.5) return Math.PI / (Math.Sin(Math.PI * z) * GammaDouble(1 - z));
        z -= 1;
        double[] g = [0.99999999999980993, 676.5203681218851, -1259.1392167224028, 771.32342877765313, -176.61502916214059, 12.507343278686905, -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7];
        var x = g[0];
        for (var i = 1; i < 9; i++) x += g[i] / (z + i);
        var t = z + 7.5;
        return Math.Sqrt(2 * Math.PI) * Math.Pow(t, z + 0.5) * Math.Exp(-t) * x;
    }

    public bool Equals(AConst? other)
    {
        if (other is null || other._terms.Count != _terms.Count) return false;
        foreach (var (m, c) in _terms) if (!other._terms.TryGetValue(m, out var d) || d != c) return false;
        return true;
    }

    public override bool Equals(object? obj) => Equals(obj as AConst);
    public override int GetHashCode() => _terms.Count;

    public override string ToString()
    {
        if (_terms.Count == 0) return "0";
        return string.Join(" + ", _terms.OrderBy(kv => kv.Key.Key, StringComparer.Ordinal).Select(kv => kv.Key.Powers.Count == 0 ? kv.Value.ToString() : (kv.Value == Rational.One ? "" : kv.Value + "*") + kv.Key.Key));
    }
}

/// <summary>A monomial in the symbol set; equal powers compare equal.</summary>
internal sealed class AMono : IEquatable<AMono>
{
    internal static AMono Unit { get; } = new(new Dictionary<string, Rational>());
    internal IReadOnlyDictionary<string, Rational> Powers { get; }
    internal string Key { get; }

    internal AMono(Dictionary<string, Rational> powers)
    {
        Powers = powers;
        Key = string.Join("*", powers.OrderBy(kv => kv.Key, StringComparer.Ordinal).Select(kv => kv.Value == Rational.One ? SymbolName(kv.Key) : SymbolName(kv.Key) + "^(" + kv.Value + ")"));
    }

    private static string SymbolName(string key) => key switch
    {
        "pi" => "π",
        "e" => "e",
        "ph" => "exp(iπ·)",
        _ when key[0] == 'p' => "√" + key[1..] + "·",
        _ => "Γ(" + key[1..] + ")",
    };

    public bool Equals(AMono? other) => other is not null && other.Key == Key;
    public override bool Equals(object? obj) => Equals(obj as AMono);
    public override int GetHashCode() => Key.GetHashCode();
}
