using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.LinearAlgebra;

/// <summary>
/// One entry of a symbolic matrix: the fraction Num / Den of two polynomials. The polynomials live in Q[symbols, pi, e][sqrt(p) for each prime p, i] with
/// sqrt(p)^2 = p and i^2 = -1 applied after every product, so a ring element has exactly one reduced form and "is it zero" is decided by comparing
/// terms. The denominator never holds a radical or the imaginary unit: a reciprocal is rationalized with the conjugates first.
/// </summary>
internal readonly record struct RingFraction(SparsePolynomial Num, SparsePolynomial Den);

/// <summary>
/// The arithmetic behind symbolic matrices: conversion from expressions, the ring reduction, exact fractions, and writing results back. It exists so that
/// matrices with entries such as sqrt(2), sqrt(3) + 1, a, b + 2i or pi are computed exactly and reported in one canonical form instead of being refused or
/// rounded.
/// </summary>
internal sealed class MatrixRing
{
    private const string ImaginaryKey = "u";
    private readonly Dictionary<string, string> _keys = new(StringComparer.Ordinal);
    private readonly Dictionary<string, ExpressionNode> _nodes = new(StringComparer.Ordinal);
    private readonly List<string> _order = [];
    private readonly HashSet<string> _conditionKeys = [];

    public List<ExpressionNode> Conditions { get; } = [];
    public string? Failure { get; private set; }
    public bool UsedRadicalOrImaginary { get; private set; }
    public bool HasFreeSymbols => _order.Count > 0;

    // ---- polynomials ------------------------------------------------------------------------------------------------------------

    public static SparsePolynomial Constant(Rational value) => SparsePolynomial.FromTerm(new PolynomialMonomial(), value);
    public static SparsePolynomial Zero => SparsePolynomial.Zero;
    public static SparsePolynomial One { get; } = Constant(Rational.One);
    public static RingFraction FractionOf(Rational value) => new(Constant(value), One);
    public static RingFraction FractionOf(SparsePolynomial value) => new(value, One);
    private static SparsePolynomial Variable(string key) => SparsePolynomial.FromTerm(new PolynomialMonomial(new Dictionary<string, int> { [key] = 1 }), Rational.One);
    private static bool IsSurd(string key) => key.Length > 1 && key[0] == 's' && char.IsDigit(key[1]);
    private static bool IsAtom(string key) => key == ImaginaryKey || IsSurd(key);

    public string RegisterSymbol(string name, ExpressionNode node)
    {
        if (_keys.TryGetValue(name, out var existing)) return existing;
        var key = "v" + _order.Count.ToString("D3");
        _keys[name] = key;
        _nodes[key] = node;
        _order.Add(key);
        return key;
    }

    public bool IsRegistered(string name) => _keys.ContainsKey(name);
    public SparsePolynomial SymbolPolynomial(string name) => Variable(_keys[name]);
    public string KeyOf(string name) => _keys[name];

    public bool IsConstant(SparsePolynomial p, out Rational value)
    {
        value = Rational.Zero;
        if (p.IsZero) return true;
        if (p.Terms.Count != 1) return false;
        var term = p.Terms.First();
        if (term.Key.Exponents.Count != 0) return false;
        value = term.Value;
        return true;
    }

    public static bool HasAtoms(SparsePolynomial p) => p.Terms.Keys.Any(static m => m.Exponents.Keys.Any(IsAtom));
    public static bool HasFreeVariables(SparsePolynomial p) => p.Terms.Keys.Any(static m => m.Exponents.Keys.Any(static k => !IsAtom(k)));

    public SparsePolynomial Reduce(SparsePolynomial p)
    {
        var result = SparsePolynomial.Zero;
        foreach (var (monomial, coefficient) in p.Terms)
        {
            var exponents = new Dictionary<string, int>();
            var c = coefficient;
            foreach (var (key, e) in monomial.Exponents)
            {
                if (key == ImaginaryKey)
                {
                    var r = e % 4;
                    if (r >= 2) c = -c;
                    if (r is 1 or 3) exponents[key] = 1;
                }
                else if (IsSurd(key))
                {
                    var prime = new Rational(long.Parse(key[1..], System.Globalization.CultureInfo.InvariantCulture), 1);
                    for (var k = 0; k < e / 2; k++) c *= prime;
                    if (e % 2 == 1) exponents[key] = 1;
                }
                else exponents[key] = e;
            }
            result = result.Add(SparsePolynomial.FromTerm(new PolynomialMonomial(exponents), c));
        }
        return result;
    }

    private static SparsePolynomial Conjugate(SparsePolynomial p, string atom)
    {
        var result = SparsePolynomial.Zero;
        foreach (var (monomial, coefficient) in p.Terms)
            result = result.Add(SparsePolynomial.FromTerm(monomial, monomial.Exponents.GetValueOrDefault(atom) % 2 == 1 ? -coefficient : coefficient));
        return result;
    }

    public SparsePolynomial Multiply(SparsePolynomial a, SparsePolynomial b) => Reduce(a.Multiply(b));
    public SparsePolynomial Subtract(SparsePolynomial a, SparsePolynomial b) => a.Subtract(b);

    private static int CompareMonomials(PolynomialMonomial a, PolynomialMonomial b)
    {
        var degree = a.Exponents.Values.Sum().CompareTo(b.Exponents.Values.Sum());
        if (degree != 0) return degree;
        foreach (var key in a.Exponents.Keys.Union(b.Exponents.Keys).OrderBy(static k => k, StringComparer.Ordinal))
        {
            var difference = a.Exponents.GetValueOrDefault(key).CompareTo(b.Exponents.GetValueOrDefault(key));
            if (difference != 0) return difference;
        }
        return 0;
    }

    private static KeyValuePair<PolynomialMonomial, Rational> Lead(SparsePolynomial p)
    {
        KeyValuePair<PolynomialMonomial, Rational>? best = null;
        foreach (var term in p.Terms)
            if (best is null || CompareMonomials(term.Key, best.Value.Key) > 0) best = term;
        return best!.Value;
    }

    /// <summary>Exact division of one polynomial by another (graded lexicographic order). False when the divisor does not divide the dividend.</summary>
    public bool TryDivide(SparsePolynomial dividend, SparsePolynomial divisor, out SparsePolynomial quotient)
    {
        quotient = SparsePolynomial.Zero;
        if (divisor.IsZero) return false;
        var leadDivisor = Lead(divisor);
        var remainder = dividend;
        for (var guard = 0; !remainder.IsZero; guard++)
        {
            if (guard > 5000) return false;
            var lead = Lead(remainder);
            var exponents = new Dictionary<string, int>();
            foreach (var (key, e) in leadDivisor.Key.Exponents) if (lead.Key.Exponents.GetValueOrDefault(key) < e) return false;
            foreach (var (key, e) in lead.Key.Exponents)
            {
                var d = e - leadDivisor.Key.Exponents.GetValueOrDefault(key);
                if (d > 0) exponents[key] = d;
            }
            var step = SparsePolynomial.FromTerm(new PolynomialMonomial(exponents), lead.Value / leadDivisor.Value);
            quotient = quotient.Add(step);
            remainder = remainder.Subtract(Reduce(step.Multiply(divisor)));
        }
        return true;
    }

    /// <summary>The polynomial whose square is the argument, when there is one; only for polynomials without radicals or the imaginary unit.</summary>
    public bool TrySquareRoot(SparsePolynomial value, out SparsePolynomial root)
    {
        root = SparsePolynomial.Zero;
        if (value.IsZero) return true;
        if (HasAtoms(value)) return false;
        var lead = Lead(value);
        if (!TrySquareRoot(lead.Value, out var leadRoot) || lead.Key.Exponents.Values.Any(static e => e % 2 != 0)) return false;
        var halved = new PolynomialMonomial(lead.Key.Exponents.ToDictionary(static p => p.Key, static p => p.Value / 2));
        var candidate = SparsePolynomial.FromTerm(halved, leadRoot);
        for (var guard = 0; guard < 200; guard++)
        {
            var remainder = value.Subtract(candidate.Multiply(candidate));
            if (remainder.IsZero) { root = candidate; return true; }
            var lr = Lead(remainder);
            var lc = Lead(candidate);
            var exponents = new Dictionary<string, int>();
            foreach (var (key, e) in lc.Key.Exponents) if (lr.Key.Exponents.GetValueOrDefault(key) < e) return false;
            foreach (var (key, e) in lr.Key.Exponents)
            {
                var d = e - lc.Key.Exponents.GetValueOrDefault(key);
                if (d > 0) exponents[key] = d;
            }
            candidate = candidate.Add(SparsePolynomial.FromTerm(new PolynomialMonomial(exponents), lr.Value / (new Rational(2, 1) * lc.Value)));
        }
        return false;
    }

    private static bool TrySquareRoot(Rational value, out Rational root)
    {
        root = Rational.Zero;
        if (value < Rational.Zero) return false;
        if (!TryIntegerRoot(value.Numerator, out var n) || !TryIntegerRoot(value.Denominator, out var d)) return false;
        root = new Rational(n, d);
        return true;
    }

    private static bool TryIntegerRoot(BigInteger value, out BigInteger root)
    {
        root = BigInteger.Zero;
        if (value.Sign < 0) return false;
        if (value.IsZero) return true;
        var guess = (BigInteger)Math.Sqrt((double)value);
        for (var candidate = BigInteger.Max(BigInteger.Zero, guess - 2); candidate <= guess + 2; candidate++)
            if (candidate * candidate == value) { root = candidate; return true; }
        return false;
    }

    // ---- greatest common divisor ------------------------------------------------------------------------------------------------

    private static List<string> VariablesOf(params SparsePolynomial[] ps)
        => [.. ps.SelectMany(static p => p.Terms.Keys).SelectMany(static m => m.Exponents.Keys).Distinct().OrderBy(static k => k, StringComparer.Ordinal)];

    private static SparsePolynomial Times(SparsePolynomial p, string variable, int power)
        => power == 0 ? p : p.Multiply(SparsePolynomial.FromTerm(new PolynomialMonomial(new Dictionary<string, int> { [variable] = power }), Rational.One));

    private SparsePolynomial Content(SparsePolynomial p, string variable)
    {
        var content = SparsePolynomial.Zero;
        for (var k = 0; k <= p.DegreeIn(variable); k++)
        {
            var c = p.CoefficientOf(variable, k);
            if (!c.IsZero) content = GcdCore(content, c);
        }
        return content;
    }

    private SparsePolynomial Quiet(SparsePolynomial p, SparsePolynomial by) => TryDivide(p, by, out var q) ? q : p;

    /// <summary>Pseudo-remainder of a by b in the variable: leading coefficients are multiplied through so no fraction of polynomials appears.</summary>
    private SparsePolynomial PseudoRemainder(SparsePolynomial a, SparsePolynomial b, string variable)
    {
        var degreeB = b.DegreeIn(variable);
        var leadB = b.CoefficientOf(variable, degreeB);
        var remainder = a;
        for (var guard = 0; guard < 400; guard++)
        {
            var degreeR = remainder.DegreeIn(variable);
            if (remainder.IsZero || degreeR < degreeB) break;
            var leadR = remainder.CoefficientOf(variable, degreeR);
            remainder = Reduce(leadB.Multiply(remainder)).Subtract(Reduce(Times(leadR.Multiply(b), variable, degreeR - degreeB)));
        }
        return remainder;
    }

    private SparsePolynomial Standard(SparsePolynomial p)
        => p.IsZero ? p : p.Scale(Rational.One / Lead(p).Value);

    /// <summary>The greatest common divisor over the rationals (scaled to a leading coefficient of 1), for polynomials without radicals or the imaginary unit.</summary>
    public SparsePolynomial Gcd(SparsePolynomial a, SparsePolynomial b) => GcdCore(a, b);

    private SparsePolynomial GcdCore(SparsePolynomial a, SparsePolynomial b)
    {
        if (a.IsZero) return Standard(b);
        if (b.IsZero) return Standard(a);
        var variables = VariablesOf(a, b);
        if (variables.Count == 0) return One;
        var v = variables[0];
        var contentA = Content(a, v);
        var contentB = Content(b, v);
        var content = GcdCore(contentA, contentB);
        var x = Quiet(a, contentA);
        var y = Quiet(b, contentB);
        if (x.DegreeIn(v) < y.DegreeIn(v)) (x, y) = (y, x);
        if (y.DegreeIn(v) <= 0) return Standard(content);
        for (var guard = 0; guard < 200; guard++)
        {
            var r = PseudoRemainder(x, y, v);
            if (r.IsZero) break;
            if (r.DegreeIn(v) <= 0) return Standard(content);
            x = y;
            y = Quiet(r, Content(r, v));
        }
        return Standard(Reduce(content.Multiply(Quiet(y, Content(y, v)))));
    }

    // ---- fractions --------------------------------------------------------------------------------------------------------------

    private const int GcdTermLimit = 70;
    private const int TermBudget = 20000;

    public RingFraction Normalize(RingFraction f)
    {
        var n = Reduce(f.Num);
        var d = Reduce(f.Den);
        if (n.Terms.Count > TermBudget || d.Terms.Count > TermBudget) throw new InvalidOperationException("The exact result is larger than the symbolic limits allow.");
        if (n.IsZero) return new(Zero, One);
        if (IsConstant(d, out var c)) return new(n.Scale(Rational.One / c), One);
        if (!HasAtoms(d) && TryDivide(n, d, out var q)) return new(q, One);
        // a numerator that divides the denominator exactly cancels (det(A^-1) = det(A) / det(A)^2 is 1 / det(A))
        if (!HasAtoms(d) && !HasAtoms(n) && !IsConstant(n, out _) && TryDivide(d, n, out var r)) return Normalize(new(One, r));
        if (!HasAtoms(d) && !HasAtoms(n) && n.Terms.Count <= GcdTermLimit && d.Terms.Count <= GcdTermLimit)
        {
            var common = GcdCore(n, d);
            if (!IsConstant(common, out _) && TryDivide(n, common, out var cn) && TryDivide(d, common, out var cd)) return Normalize(new(cn, cd));
        }
        if (Lead(d).Value < Rational.Zero) { n = n.Scale(new Rational(-1, 1)); d = d.Scale(new Rational(-1, 1)); }
        return new(n, d);
    }

    public bool IsZero(RingFraction f) => Reduce(f.Num).IsZero;

    public RingFraction Negate(RingFraction a) => new(a.Num.Scale(new Rational(-1, 1)), a.Den);

    public RingFraction Add(RingFraction a, RingFraction b)
        => a.Den.Subtract(b.Den).IsZero
            ? Normalize(new(a.Num.Add(b.Num), a.Den))
            : Normalize(new(Reduce(a.Num.Multiply(b.Den)).Add(Reduce(b.Num.Multiply(a.Den))), Reduce(a.Den.Multiply(b.Den))));

    public RingFraction Subtract(RingFraction a, RingFraction b) => Add(a, Negate(b));
    public RingFraction Multiply(RingFraction a, RingFraction b) => Normalize(new(Reduce(a.Num.Multiply(b.Num)), Reduce(a.Den.Multiply(b.Den))));

    /// <summary>The reciprocal with a denominator free of radicals and the imaginary unit. A nonconstant denominator is recorded as a condition that it is not zero.</summary>
    public RingFraction Invert(RingFraction a)
    {
        var n = Reduce(a.Num);
        if (n.IsZero) throw new ArgumentException("Division by zero.");
        var numerator = Reduce(a.Den);
        var norm = n;
        while (true)
        {
            var atom = norm.Terms.Keys.SelectMany(static m => m.Exponents.Keys).Where(IsAtom).OrderBy(static k => k, StringComparer.Ordinal).FirstOrDefault();
            if (atom is null) break;
            var conjugate = Conjugate(norm, atom);
            numerator = Reduce(numerator.Multiply(conjugate));
            norm = Reduce(norm.Multiply(conjugate));
        }
        if (norm.IsZero) throw new ArgumentException("Division by zero.");
        var result = Normalize(new(numerator, norm));
        if (HasFreeVariables(norm)) RequireNonzero(norm);
        return result;
    }

    public RingFraction Divide(RingFraction a, RingFraction b) => Multiply(a, Invert(b));

    public RingFraction Power(RingFraction a, int exponent)
    {
        var baseValue = exponent < 0 ? Invert(a) : a;
        var result = FractionOf(Rational.One);
        for (var remaining = Math.Abs(exponent); remaining > 0; remaining >>= 1)
        {
            if ((remaining & 1) != 0) result = Multiply(result, baseValue);
            if (remaining > 1) baseValue = Multiply(baseValue, baseValue);
        }
        return result;
    }

    /// <summary>False while computing a quantity (a determinant) whose value is a polynomial identity, so an intermediate pivot is not reported as a condition.</summary>
    public bool RecordConditions { get; set; } = true;

    public void RequireNonzero(SparsePolynomial p)
    {
        if (!RecordConditions) return;
        var node = RenderPolynomial(p);
        if (!_conditionKeys.Add(node.CanonicalForm)) return;
        Conditions.Add(new BinaryExpression("!=", node, LiteralExpression.Integer(0)));
    }

    // ---- converting expressions -------------------------------------------------------------------------------------------------

    public bool TryConvert(ExpressionNode node, out RingFraction value)
    {
        value = default;
        try { return Convert(node, out value); }
        catch (InvalidOperationException exception) { Failure = exception.Message; return false; }
        catch (ArgumentException exception) { Failure = exception.Message; return false; }
    }

    private bool Convert(ExpressionNode node, out RingFraction value)
    {
        value = default;
        if (Ex.TryRational(node, out var rational)) { value = FractionOf(rational); return true; }
        switch (node)
        {
            case NamedConstantExpression { Name: "pi" or "e" } named:
                value = FractionOf(Variable(RegisterSymbol(named.Name, named.Name == "pi" ? Ex.Pi : Ex.E)));
                return true;
            case SymbolExpression { Name: "i" }:
                UsedRadicalOrImaginary = true;
                value = FractionOf(Variable(ImaginaryKey));
                return true;
            case SymbolExpression { Name: "pi" }:
                value = FractionOf(Variable(RegisterSymbol("pi", Ex.Pi)));
                return true;
            case SymbolExpression { Name: "e" }:
                value = FractionOf(Variable(RegisterSymbol("e", Ex.E)));
                return true;
            case SymbolExpression symbol:
                value = FractionOf(Variable(RegisterSymbol(symbol.Name, symbol)));
                return true;
            case UnaryExpression { Operator: "-", Operand: var operand }:
                if (!Convert(operand, out var inner)) return false;
                value = Negate(inner);
                return true;
            case UnaryExpression { Operator: "+", Operand: var operand }:
                return Convert(operand, out value);
            case BinaryExpression { Operator: "+" or "-" or "*" or "/" } binary:
            {
                if (!Convert(binary.Left, out var left) || !Convert(binary.Right, out var right)) return false;
                value = binary.Operator switch
                {
                    "+" => Add(left, right),
                    "-" => Subtract(left, right),
                    "*" => Multiply(left, right),
                    _ => Divide(left, right)
                };
                return true;
            }
            case BinaryExpression { Operator: "^" } power:
            {
                if (!Convert(power.Left, out var left)) return false;
                if (!Ex.TryRational(power.Right, out var exponent) || exponent.Denominator != BigInteger.One || BigInteger.Abs(exponent.Numerator) > 64)
                {
                    Failure = "A power needs a whole-number exponent with magnitude at most 64.";
                    return false;
                }
                value = Power(left, (int)exponent.Numerator);
                return true;
            }
            case FunctionExpression { Name: "sqrt", Arguments.Length: 1 } root:
            {
                if (!Convert(root.Arguments[0], out var radicand)) return false;
                radicand = Normalize(radicand);
                if (IsConstant(radicand.Num, out var top) && IsConstant(radicand.Den, out var bottom) && TrySquareRootOfRational(top / bottom, out value)) return true;
                if (TryDenest(radicand, out value)) return true;
                Failure ??= "A square root is exact here when its argument is a rational number; the square root of an expression with symbols or radicals is not.";
                return false;
            }
            default:
                Failure = "Every entry must be built from rational numbers, symbols, pi, e, i and square roots of rational numbers.";
                return false;
        }
    }

    /// <summary>
    /// The principal square root of a radicand built from rationals and square roots of primes, when it lies in the same kind of field (or needs only the
    /// square root of a rational at the end), by recursive denesting: with radicand u + v sqrt(P) for the largest prime P, N = u^2 - P v^2 must be a square s^2 in
    /// the field without P, and then sqrt(radicand) = sqrt((u + s) / 2) + sign(v) sqrt((u - s) / 2). Every answer is checked by squaring it.
    /// </summary>
    private bool TryDenest(RingFraction radicand, out RingFraction value)
    {
        value = default;
        if (!IsConstant(radicand.Den, out var denominator)) return false;
        var alpha = radicand.Num.Scale(Rational.One / denominator);
        if (!alpha.Terms.Keys.Any(static m => m.Exponents.Keys.Any(IsSurd)) || alpha.Terms.Keys.Any(static m => m.Exponents.Keys.Any(static k => !IsSurd(k)))) return false;
        if (SurdValue(alpha) < 0 || !TrySquareRootInSurdField(alpha, long.MaxValue, out var root)) return false;
        if (SurdValue(root) < 0) root = root.Scale(new Rational(-1, 1));
        if (!Reduce(root.Multiply(root)).Subtract(alpha).IsZero) return false;
        value = FractionOf(root);
        return true;
    }

    /// <summary>A real value of a polynomial in square roots of primes, for the sign decisions of denesting.</summary>
    private static double SurdValue(SparsePolynomial p)
    {
        var total = 0.0;
        foreach (var (monomial, coefficient) in p.Terms)
        {
            var term = coefficient.ToDouble();
            foreach (var (key, exponent) in monomial.Exponents) term *= Math.Pow(Math.Sqrt(double.Parse(key[1..], System.Globalization.CultureInfo.InvariantCulture)), exponent);
            total += term;
        }
        return total;
    }

    /// <summary>limit: a square root of a rational may bring in only primes below it, so a norm's root stays in the field without the current prime.</summary>
    private bool TrySquareRootInSurdField(SparsePolynomial alpha, long limit, out SparsePolynomial root)
    {
        root = SparsePolynomial.Zero;
        if (alpha.IsZero) return true;
        var primes = alpha.Terms.Keys.SelectMany(static m => m.Exponents.Keys).Where(IsSurd).Distinct().OrderByDescending(static k => long.Parse(k[1..], System.Globalization.CultureInfo.InvariantCulture)).ToArray();
        if (primes.Length == 0)
        {
            if (!IsConstant(alpha, out var rational) || rational < Rational.Zero) return false;
            if (TrySquareRoot(rational, out var exact)) { root = Constant(exact); return true; }
            if (!TrySquareRootOfRational(rational, out var surd) || !IsConstant(surd.Den, out var den)) return false;
            root = surd.Num.Scale(Rational.One / den);
            return !root.Terms.Keys.SelectMany(static m => m.Exponents.Keys).Where(IsSurd).Any(k => long.Parse(k[1..], System.Globalization.CultureInfo.InvariantCulture) >= limit);
        }
        var prime = primes[0];
        var u = SparsePolynomial.Zero;
        var v = SparsePolynomial.Zero;
        foreach (var (monomial, coefficient) in alpha.Terms)
        {
            if (monomial.Exponents.ContainsKey(prime))
                v = v.Add(SparsePolynomial.FromTerm(new PolynomialMonomial(monomial.Exponents.Where(e => e.Key != prime).ToDictionary(static e => e.Key, static e => e.Value)), coefficient));
            else u = u.Add(SparsePolynomial.FromTerm(monomial, coefficient));
        }
        var p = new Rational(BigInteger.Parse(prime[1..], System.Globalization.CultureInfo.InvariantCulture), BigInteger.One);
        var norm = Reduce(u.Multiply(u)).Subtract(Reduce(v.Multiply(v)).Scale(p));
        if (!TrySquareRootInSurdField(norm, (long)p.Numerator, out var s)) return false;
        var half = new Rational(1, 2);
        var first = u.Add(s).Scale(half);
        var second = u.Subtract(s).Scale(half);
        if (SurdValue(first) < 0 || SurdValue(second) < 0) return false;
        if (!TrySquareRootInSurdField(first, limit, out var a) || !TrySquareRootInSurdField(second, limit, out var b)) return false;
        var candidate = SurdValue(v) < 0 ? Reduce(a.Subtract(b)) : Reduce(a.Add(b));
        if (!Reduce(candidate.Multiply(candidate)).Subtract(alpha).IsZero) return false;
        root = candidate;
        return true;
    }

    /// <summary>sqrt(n / d) = k sqrt(m) / d with sqrt(m) split into one atom per prime, so products of radicals combine; a negative argument brings in the imaginary unit.</summary>
    private bool TrySquareRootOfRational(Rational q, out RingFraction value)
    {
        value = default;
        var negative = q < Rational.Zero;
        var magnitude = negative ? -q : q;
        var m = BigInteger.Abs(magnitude.Numerator) * magnitude.Denominator;
        if (m.IsZero) { value = FractionOf(Rational.Zero); return true; }
        if (m > 10_000_000_000_000) { Failure = "The number under the square root is too large to factor."; return false; }
        var remaining = (long)m;
        long outside = 1;
        var primes = new List<long>();
        for (long p = 2; p * p <= remaining; p++)
        {
            var count = 0;
            while (remaining % p == 0) { remaining /= p; count++; }
            for (var k = 0; k < count / 2; k++) outside *= p;
            if (count % 2 == 1) primes.Add(p);
        }
        if (remaining > 1) primes.Add(remaining);
        var exponents = new Dictionary<string, int>();
        foreach (var p in primes) exponents["s" + p.ToString(System.Globalization.CultureInfo.InvariantCulture)] = 1;
        if (negative) exponents[ImaginaryKey] = 1;
        if (exponents.Count > 0) UsedRadicalOrImaginary = true;
        value = Normalize(new(SparsePolynomial.FromTerm(new PolynomialMonomial(exponents), new Rational(outside, 1)), Constant(new Rational(magnitude.Denominator, BigInteger.One))));
        return true;
    }

    // ---- writing results --------------------------------------------------------------------------------------------------------

    public ExpressionNode RenderFraction(RingFraction f)
    {
        var n = Reduce(f.Num);
        var d = Reduce(f.Den);
        if (IsConstant(d, out var c) && c == Rational.One) return RenderPolynomial(n);
        return new BinaryExpression("/", RenderPolynomial(n), RenderPolynomial(d));
    }

    /// <summary>The polynomial as a sum, highest power of <paramref name="mainKey"/> first, then higher degree before lower, radicals after rational parts, a negative term as a subtraction.</summary>
    public ExpressionNode RenderPolynomial(SparsePolynomial polynomial, string? mainKey = null)
    {
        var p = Reduce(polynomial);
        if (p.IsZero) return LiteralExpression.Integer(0);
        var ordered = p.Terms.OrderByDescending(t => mainKey is null ? 0 : t.Key.Exponents.GetValueOrDefault(mainKey))
            .ThenByDescending(static t => t.Key.Exponents.Where(static e => !IsAtom(e.Key)).Sum(static e => e.Value))
            .ThenByDescending(static t => t.Key.Exponents.Keys.Where(IsSurd).Select(static k => long.Parse(k[1..], System.Globalization.CultureInfo.InvariantCulture)).Aggregate(1L, static (a, b) => a * b))
            .ThenBy(static t => t.Key.Exponents.ContainsKey(ImaginaryKey) ? 1 : 0)
            .ThenByDescending(t => string.Join(",", _order.Select(k => t.Key.Exponents.GetValueOrDefault(k).ToString("D3"))), StringComparer.Ordinal)
            .ToArray();
        ExpressionNode? result = null;
        foreach (var (monomial, coefficient) in ordered)
        {
            var negative = coefficient < Rational.Zero;
            var term = RenderTerm(monomial, negative ? -coefficient : coefficient, mainKey);
            result = result is null ? (negative ? new UnaryExpression("-", term) : term) : new BinaryExpression(negative ? "-" : "+", result, term);
        }
        return result!;
    }

    private ExpressionNode RenderTerm(PolynomialMonomial monomial, Rational magnitude, string? mainKey)
    {
        var factors = new List<ExpressionNode>();
        var free = _order.Where(k => monomial.Exponents.GetValueOrDefault(k) > 0).ToList();
        if (mainKey is not null && monomial.Exponents.ContainsKey(mainKey) && !free.Contains(mainKey)) free.Add(mainKey);
        if (mainKey is not null && free.Remove(mainKey)) free.Add(mainKey);
        var surds = monomial.Exponents.Keys.Where(IsSurd).Select(static k => long.Parse(k[1..], System.Globalization.CultureInfo.InvariantCulture)).OrderBy(static p => p).ToArray();
        var hasImaginary = monomial.Exponents.ContainsKey(ImaginaryKey);
        var plain = free.Count == 0 && surds.Length == 0 && !hasImaginary;
        if (plain || magnitude != Rational.One) factors.Add(Ex.Rat(magnitude));
        foreach (var key in free)
        {
            var power = monomial.Exponents[key];
            var symbol = _nodes[key];
            factors.Add(power == 1 ? symbol : new BinaryExpression("^", symbol, LiteralExpression.Integer(power)));
        }
        if (surds.Length > 0) factors.Add(Ex.Fn("sqrt", Ex.Int(surds.Aggregate(1L, static (a, b) => a * b))));
        if (hasImaginary) factors.Add(Ex.Sym("i"));
        return factors.Skip(1).Aggregate(factors[0], static (current, factor) => new BinaryExpression("*", current, factor));
    }
}
