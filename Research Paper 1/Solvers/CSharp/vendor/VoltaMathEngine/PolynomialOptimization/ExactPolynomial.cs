using System.Collections.Immutable;
using System.Numerics;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Symbolics;

using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.PolynomialOptimization;

/// <summary>An exponent vector over a fixed, ordered list of variables. Equality and hashing are by value.</summary>
public sealed class Monomial : IEquatable<Monomial>, IComparable<Monomial>
{
    private readonly int[] _exponents;
    private readonly int _hash;

    public Monomial(IEnumerable<int> exponents)
    {
        _exponents = [.. exponents];
        if (_exponents.Any(static e => e < 0)) throw new ArgumentException("an exponent is negative");
        var hash = new HashCode();
        foreach (var e in _exponents) hash.Add(e);
        _hash = hash.ToHashCode();
        Degree = _exponents.Sum();
    }

    public static Monomial One(int variables) => new(new int[variables]);

    public static Monomial Unit(int variables, int index)
    {
        var e = new int[variables];
        e[index] = 1;
        return new(e);
    }

    public int Count => _exponents.Length;
    public int Degree { get; }
    public int this[int index] => _exponents[index];
    public IReadOnlyList<int> Exponents => _exponents;

    public Monomial Multiply(Monomial other)
    {
        var e = new int[_exponents.Length];
        for (var i = 0; i < e.Length; i++) e[i] = _exponents[i] + other._exponents[i];
        return new(e);
    }

    public bool Divides(Monomial other)
    {
        for (var i = 0; i < _exponents.Length; i++) if (_exponents[i] > other._exponents[i]) return false;
        return true;
    }

    public bool IsEven => _exponents.All(static e => e % 2 == 0);

    public bool Equals(Monomial? other) => other is not null && other._hash == _hash && _exponents.AsSpan().SequenceEqual(other._exponents);
    public override bool Equals(object? obj) => Equals(obj as Monomial);
    public override int GetHashCode() => _hash;

    /// <summary>Graded order: lower total degree first, then reverse lexicographic within a degree so that x comes before y, and x² before xy before y².</summary>
    public int CompareTo(Monomial? other)
    {
        if (other is null) return 1;
        if (Degree != other.Degree) return Degree.CompareTo(other.Degree);
        for (var i = 0; i < _exponents.Length; i++)
            if (_exponents[i] != other._exponents[i]) return other._exponents[i].CompareTo(_exponents[i]);
        return 0;
    }

    public override string ToString() => "(" + string.Join(",", _exponents) + ")";

    /// <summary>Every monomial of total degree at most <paramref name="degree"/> in graded order; there are C(n + d, n) of them.</summary>
    public static ImmutableArray<Monomial> UpTo(int variables, int degree)
    {
        var result = new List<Monomial>();
        for (var d = 0; d <= degree; d++) result.AddRange(OfDegree(variables, d));
        return [.. result];
    }

    /// <summary>Every monomial of total degree exactly <paramref name="degree"/>, in graded order.</summary>
    public static IEnumerable<Monomial> OfDegree(int variables, int degree)
    {
        if (variables == 0)
        {
            if (degree == 0) yield return new(Array.Empty<int>());
            yield break;
        }
        var e = new int[variables];
        foreach (var m in Fill(e, 0, degree)) yield return m;
    }

    private static IEnumerable<Monomial> Fill(int[] e, int position, int remaining)
    {
        if (position == e.Length - 1)
        {
            e[position] = remaining;
            yield return new(e);
            yield break;
        }
        for (var k = remaining; k >= 0; k--)
        {
            e[position] = k;
            foreach (var m in Fill(e, position + 1, remaining - k)) yield return m;
        }
        e[position] = 0;
    }

    /// <summary>C(n + d, n), the number of monomials of degree at most d in n variables, saturating at <see cref="long.MaxValue"/>.</summary>
    public static long CountUpTo(int variables, int degree)
    {
        BigInteger c = 1;
        for (var i = 1; i <= variables; i++) c = c * (degree + i) / i;
        return c > long.MaxValue ? long.MaxValue : (long)c;
    }
}

/// <summary>
/// A polynomial with exact rational coefficients over an ordered list of variables, stored as a map from exponent vector to coefficient. The zero
/// polynomial is the empty map. All arithmetic is exact.
/// </summary>
public sealed class ExactPolynomial
{
    private readonly Dictionary<Monomial, Rational> _terms;

    public ExactPolynomial(int variables, IEnumerable<KeyValuePair<Monomial, Rational>> terms)
    {
        Variables = variables;
        _terms = [];
        foreach (var (m, c) in terms)
        {
            if (m.Count != variables) throw new ArgumentException("a monomial has the wrong number of variables");
            if (c == Rational.Zero) continue;
            if (_terms.TryGetValue(m, out var old))
            {
                var sum = old + c;
                if (sum == Rational.Zero) _terms.Remove(m); else _terms[m] = sum;
            }
            else _terms[m] = c;
        }
    }

    public int Variables { get; }
    public IReadOnlyDictionary<Monomial, Rational> Terms => _terms;
    public bool IsZero => _terms.Count == 0;
    public int Degree => _terms.Count == 0 ? -1 : _terms.Keys.Max(static m => m.Degree);

    public Rational this[Monomial m] => _terms.TryGetValue(m, out var c) ? c : Rational.Zero;

    public Rational ConstantTerm => this[Monomial.One(Variables)];

    public static ExactPolynomial Zero(int variables) => new(variables, []);
    public static ExactPolynomial Constant(int variables, Rational value) => new(variables, [new(Monomial.One(variables), value)]);
    public static ExactPolynomial Variable(int variables, int index) => new(variables, [new(Monomial.Unit(variables, index), Rational.One)]);
    public static ExactPolynomial Term(Monomial m, Rational c) => new(m.Count, [new(m, c)]);

    public ExactPolynomial Add(ExactPolynomial other) => new(Variables, _terms.Concat(other._terms));
    public ExactPolynomial Subtract(ExactPolynomial other) => new(Variables, _terms.Concat(other._terms.Select(static p => new KeyValuePair<Monomial, Rational>(p.Key, -p.Value))));
    public ExactPolynomial Scale(Rational factor) => new(Variables, _terms.Select(p => new KeyValuePair<Monomial, Rational>(p.Key, p.Value * factor)));
    public ExactPolynomial Negate() => Scale(-Rational.One);

    public ExactPolynomial Multiply(ExactPolynomial other)
    {
        var result = new Dictionary<Monomial, Rational>();
        foreach (var (a, ca) in _terms)
            foreach (var (b, cb) in other._terms)
            {
                var m = a.Multiply(b);
                result[m] = result.TryGetValue(m, out var old) ? old + ca * cb : ca * cb;
            }
        return new(Variables, result);
    }

    public ExactPolynomial Power(int exponent)
    {
        if (exponent < 0) throw new ArgumentException("a negative power of a polynomial is not a polynomial");
        var result = Constant(Variables, Rational.One);
        var b = this;
        while (exponent > 0)
        {
            if ((exponent & 1) == 1) result = result.Multiply(b);
            exponent >>= 1;
            if (exponent > 0) b = b.Multiply(b);
        }
        return result;
    }

    public ExactPolynomial Derivative(int index)
    {
        var terms = new List<KeyValuePair<Monomial, Rational>>();
        foreach (var (m, c) in _terms)
        {
            if (m[index] == 0) continue;
            var e = m.Exponents.ToArray();
            var k = e[index];
            e[index]--;
            terms.Add(new(new Monomial(e), c * new Rational(k, 1)));
        }
        return new(Variables, terms);
    }

    public Rational Evaluate(IReadOnlyList<Rational> point)
    {
        var sum = Rational.Zero;
        foreach (var (m, c) in _terms)
        {
            var term = c;
            for (var i = 0; i < Variables; i++) if (m[i] > 0) term *= Pow(point[i], m[i]);
            sum += term;
        }
        return sum;
    }

    public double Evaluate(IReadOnlyList<double> point)
    {
        var sum = 0.0;
        foreach (var (m, c) in _terms)
        {
            var term = c.ToDouble();
            for (var i = 0; i < Variables; i++) if (m[i] > 0) term *= Math.Pow(point[i], m[i]);
            sum += term;
        }
        return sum;
    }

    /// <summary>The part of total degree exactly <paramref name="degree"/>.</summary>
    public ExactPolynomial Homogeneous(int degree) => new(Variables, _terms.Where(p => p.Key.Degree == degree));

    /// <summary>The smallest total degree of a term, or −1 for the zero polynomial.</summary>
    public int LowestDegree => _terms.Count == 0 ? -1 : _terms.Keys.Min(static m => m.Degree);

    public bool IsHomogeneous => _terms.Count > 0 && _terms.Keys.Select(static m => m.Degree).Distinct().Count() == 1;

    public bool UsesOnly(IReadOnlySet<int> indices) => _terms.Keys.All(m => Enumerable.Range(0, Variables).All(i => m[i] == 0 || indices.Contains(i)));

    public bool Equals(ExactPolynomial other) => Subtract(other).IsZero;

    private static Rational Pow(Rational b, int e)
    {
        var r = Rational.One;
        for (var i = 0; i < e; i++) r *= b;
        return r;
    }

    /// <summary>
    /// Canonical generator form: clear denominators, divide by the gcd of the integer coefficients, sort monomials. Scaling by a positive rational gives
    /// the same form; a negative scale is a different constraint and is kept.
    /// </summary>
    public ExactPolynomial Canonical()
    {
        if (IsZero) return this;
        BigInteger lcm = 1;
        foreach (var c in _terms.Values) lcm = lcm / BigInteger.GreatestCommonDivisor(lcm, c.Denominator) * c.Denominator;
        BigInteger gcd = 0;
        foreach (var c in _terms.Values) gcd = BigInteger.GreatestCommonDivisor(gcd, BigInteger.Abs(c.Numerator * (lcm / c.Denominator)));
        return Scale(new Rational(lcm, gcd));
    }

    // ---- conversion to and from expressions

    public ExpressionNode ToExpression(IReadOnlyList<string> names)
    {
        var sparse = SparsePolynomial.Zero;
        foreach (var (m, c) in _terms)
        {
            var exps = new Dictionary<string, int>();
            for (var i = 0; i < Variables; i++) if (m[i] > 0) exps[names[i]] = m[i];
            sparse = sparse.Add(SparsePolynomial.FromTerm(new PolynomialMonomial(exps), c));
        }
        return sparse.ToDisplayExpression();
    }

    /// <summary>The polynomial in the variables x1, …, xn; calculator calls rename them to the variables the user gave.</summary>
    public override string ToString() => ToText([.. Enumerable.Range(1, Variables).Select(static i => $"x{i}")]);

    public string ToText(IReadOnlyList<string> names)
    {
        if (IsZero) return "0";
        var parts = new List<string>();
        foreach (var (m, c) in _terms.OrderByDescending(static p => p.Key))
        {
            var mono = string.Join("·", Enumerable.Range(0, Variables).Where(i => m[i] > 0).Select(i => m[i] == 1 ? names[i] : $"{names[i]}^{m[i]}"));
            var abs = c < Rational.Zero ? -c : c;
            var coef = mono.Length == 0 ? abs.ToString() : abs == Rational.One ? "" : abs.ToString() + "·";
            var sign = c < Rational.Zero ? "−" : "+";
            parts.Add((parts.Count == 0 ? (c < Rational.Zero ? "−" : "") : $" {sign} ") + coef + mono);
        }
        return string.Concat(parts);
    }

    /// <summary>
    /// Reads a polynomial in the given variables. A typed decimal such as 0.6 is the exact decimal 3/5; a value carried over from a floating-point
    /// computation is refused, because its binary rounding would silently change the set.
    /// </summary>
    public static ExactPolynomial FromExpression(ExpressionNode expression, IReadOnlyList<string> names)
    {
        if (ContainsInexact(expression))
            throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.InexactCoefficient,
                "a coefficient is a floating-point value; write it as a fraction or a typed decimal so the polynomial is defined exactly");
        if (!SparsePolynomial.TryFromExpression(ExactDecimals(expression), out var sparse))
            throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.NonPolynomial, "an argument is not a polynomial with rational coefficients");
        var terms = new List<KeyValuePair<Monomial, Rational>>();
        foreach (var (m, c) in sparse.Terms)
        {
            var e = new int[names.Count];
            foreach (var (name, power) in m.Exponents)
            {
                var index = IndexOf(names, name);
                if (index < 0)
                    throw new PolynomialOptimizationRefusal(PolynomialOptimizationCodes.NonPolynomial, $"the variable {name} is not among the declared variables");
                e[index] += power;
            }
            terms.Add(new(new Monomial(e), c));
        }
        return new(names.Count, terms);
    }

    /// <summary>The exact rational value of a typed decimal literal.</summary>
    internal static Rational DecimalValue(string text)
    {
        var negative = text.StartsWith('-');
        if (negative) text = text[1..];
        var exponent = 0;
        var e = text.IndexOfAny(['e', 'E']);
        if (e >= 0) { exponent = int.Parse(text[(e + 1)..], System.Globalization.CultureInfo.InvariantCulture); text = text[..e]; }
        var dot = text.IndexOf('.');
        var digits = dot < 0 ? text : text.Remove(dot, 1);
        var scale = (dot < 0 ? 0 : text.Length - dot - 1) - exponent;
        var n = BigInteger.Parse(digits, System.Globalization.CultureInfo.InvariantCulture);
        var r = scale >= 0 ? new Rational(n, BigInteger.Pow(10, scale)) : new Rational(n * BigInteger.Pow(10, -scale), BigInteger.One);
        return negative ? -r : r;
    }

    private static ExpressionNode ExactDecimals(ExpressionNode node) => node switch
    {
        LiteralExpression { LiteralKind: LiteralKind.Decimal, Value: var v } => new NumericValueExpression(NumericValue.Rational(DecimalValue(v))),
        UnaryExpression u => new UnaryExpression(u.Operator, ExactDecimals(u.Operand)),
        BinaryExpression b => new BinaryExpression(b.Operator, ExactDecimals(b.Left), ExactDecimals(b.Right)),
        _ => node,
    };

    private static int IndexOf(IReadOnlyList<string> names, string name)
    {
        for (var i = 0; i < names.Count; i++) if (string.Equals(names[i], name, StringComparison.OrdinalIgnoreCase)) return i;
        return -1;
    }

    private static bool ContainsInexact(ExpressionNode node)
        => node is NumericValueExpression { Value.Exactness: not Exactness.Exact } || node.Children.Any(ContainsInexact);
}
