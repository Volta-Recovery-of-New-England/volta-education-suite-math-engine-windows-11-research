using System.Numerics;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Calculus.Variations;

/// <summary>
/// A rational function kept as a polynomial numerator over a product of powers of polynomial factors, N / (b1^e1 ... bm^em). Differentiating it only raises
/// the exponents of the factors that depend on the variable by one, so repeated derivatives stay a polynomial over powers of the same factors instead of
/// squaring the denominator at every step. Every operation is exact; an expression outside the rational functions is not represented.
/// </summary>
internal sealed class RationalForm
{
    private readonly SparsePolynomial _numerator;
    private readonly SortedDictionary<string, (SparsePolynomial Base, int Exponent)> _factors;

    private RationalForm(SparsePolynomial numerator, SortedDictionary<string, (SparsePolynomial, int)> factors)
    {
        _numerator = numerator;
        _factors = factors;
    }

    /// <summary>The polynomial numerator. The factors of the denominator are nonzero polynomials, so the form is identically zero exactly when this is.</summary>
    internal SparsePolynomial Numerator => _numerator;

    /// <summary>The denominator multiplied out: the product of every factor to its power.</summary>
    internal SparsePolynomial DenominatorProduct =>
        _factors.Values.Aggregate(SparsePolynomial.FromTerm(new PolynomialMonomial(), Rational.One), static (p, f) => p.Multiply(f.Base.Power(f.Exponent)));

    private static RationalForm Polynomial(SparsePolynomial p) => new(p, new(StringComparer.Ordinal));

    private static RationalForm Constant(Rational r) => Polynomial(SparsePolynomial.FromTerm(new PolynomialMonomial(), r));

    private static string Key(SparsePolynomial p) => p.ToExpression().CanonicalForm;

    private static bool IsConstant(SparsePolynomial p, out Rational value)
    {
        value = Rational.Zero;
        if (p.IsZero) return true;
        if (p.Terms.Count != 1 || p.Terms.Keys.Single().Exponents.Count != 0) return false;
        value = p.Terms.Values.Single();
        return true;
    }

    /// <summary>The rational form of an expression built from symbols and rational numbers by +, −, ×, ÷ and integer powers, or null.</summary>
    internal static RationalForm? TryFrom(ExpressionNode expression)
    {
        try { return Build(expression); }
        catch (Exception ex) when (ex is InvalidOperationException or ArgumentException or DivideByZeroException) { return null; }
    }

    private static RationalForm Build(ExpressionNode node)
    {
        // A divisor is read as a product of powers of polynomial factors, so a form written back out as N / (b^e ...) is read back with the same factors.
        if (node is BinaryExpression { Operator: "/", Left: var dividend, Right: var divisor }) return Build(dividend).Multiply(Denominator(divisor));
        if (SparsePolynomial.TryFromExpression(node, out var polynomial)) return Polynomial(polynomial);
        if (Ex.TryRational(node, out var rational)) return Constant(rational);
        return node switch
        {
            UnaryExpression { Operator: "-", Operand: var operand } => Build(operand).Scale(-Rational.One),
            BinaryExpression { Operator: "+", Left: var l, Right: var r } => Build(l).Add(Build(r)),
            BinaryExpression { Operator: "-", Left: var l, Right: var r } => Build(l).Add(Build(r).Scale(-Rational.One)),
            BinaryExpression { Operator: "*", Left: var l, Right: var r } => Build(l).Multiply(Build(r)),
            BinaryExpression { Operator: "^", Left: var b, Right: var e } when Ex.TryRational(e, out var m) && m.Denominator == BigInteger.One && m.Numerator < 0 && m.Numerator >= -64 =>
                Denominator(Ex.Pow(b, (int)-m.Numerator)),
            BinaryExpression { Operator: "^", Left: var b, Right: var e } when Ex.TryRational(e, out var n) && n.Denominator == BigInteger.One && BigInteger.Abs(n.Numerator) <= 64 =>
                Build(b).Power((int)n.Numerator),
            _ => throw new InvalidOperationException("not a rational function"),
        };
    }

    /// <summary>The reciprocal of a divisor, keeping each polynomial factor and its power.</summary>
    private static RationalForm Denominator(ExpressionNode divisor)
    {
        switch (divisor)
        {
            case BinaryExpression { Operator: "*", Left: var l, Right: var r }:
                return Denominator(l).Multiply(Denominator(r));
            case BinaryExpression { Operator: "^", Left: var b, Right: var e }
                when Ex.TryRational(e, out var n) && n.Denominator == BigInteger.One && n.Numerator > 0 && n.Numerator <= 64
                     && SparsePolynomial.TryFromExpression(b, out var basePolynomial) && !IsConstant(basePolynomial, out _):
                return new(SparsePolynomial.FromTerm(new PolynomialMonomial(), Rational.One), new(StringComparer.Ordinal) { [Key(basePolynomial)] = (basePolynomial, (int)n.Numerator) });
            default:
                return Build(divisor).Reciprocal();
        }
    }

    private RationalForm Scale(Rational factor) => new(_numerator.Scale(factor), new(_factors, StringComparer.Ordinal));

    private RationalForm Multiply(RationalForm other)
    {
        var factors = new SortedDictionary<string, (SparsePolynomial, int)>(_factors, StringComparer.Ordinal);
        foreach (var (key, (b, e)) in other._factors)
            factors[key] = factors.TryGetValue(key, out var existing) ? (b, existing.Item2 + e) : (b, e);
        return new(_numerator.Multiply(other._numerator), factors);
    }

    private RationalForm Add(RationalForm other)
    {
        // Over the common denominator, each factor to the larger of its two exponents.
        var factors = new SortedDictionary<string, (SparsePolynomial, int)>(_factors, StringComparer.Ordinal);
        foreach (var (key, (b, e)) in other._factors)
            factors[key] = factors.TryGetValue(key, out var existing) ? (b, Math.Max(existing.Item2, e)) : (b, e);
        return new(Lift(this, factors).Add(Lift(other, factors)), factors);

        static SparsePolynomial Lift(RationalForm form, SortedDictionary<string, (SparsePolynomial Base, int Exponent)> common)
        {
            var n = form._numerator;
            foreach (var (key, (b, e)) in common)
            {
                var own = form._factors.TryGetValue(key, out var f) ? f.Exponent : 0;
                if (e > own) n = n.Multiply(b.Power(e - own));
            }
            return n;
        }
    }

    private RationalForm Reciprocal()
    {
        if (IsConstant(_numerator, out var c))
        {
            if (c == Rational.Zero) throw new DivideByZeroException("division by zero");
            var expanded = _factors.Values.Aggregate(SparsePolynomial.FromTerm(new PolynomialMonomial(), Rational.One / c), static (p, f) => p.Multiply(f.Base.Power(f.Exponent)));
            return Polynomial(expanded);
        }
        var numerator = _factors.Values.Aggregate(SparsePolynomial.FromTerm(new PolynomialMonomial(), Rational.One), static (p, f) => p.Multiply(f.Base.Power(f.Exponent)));
        // A numerator that is a pure power of one factor already known keeps that factor; otherwise it becomes a new factor.
        return new(numerator, new(StringComparer.Ordinal) { [Key(_numerator)] = (_numerator, 1) });
    }

    private RationalForm Power(int n)
    {
        if (n < 0) return Reciprocal().Power(-n);
        if (n == 0) return Constant(Rational.One);
        var factors = new SortedDictionary<string, (SparsePolynomial, int)>(StringComparer.Ordinal);
        foreach (var (key, (b, e)) in _factors) factors[key] = (b, e * n);
        return new(_numerator.Power(n), factors);
    }

    /// <summary>d/dv (N / Π b^e) = (N′ Π b − N Σ e_j b_j′ Π_(i≠j) b_i) / Π b^(e+1), over only the factors that depend on v.</summary>
    internal RationalForm Derivative(string variable)
    {
        var moving = _factors.Where(p => !p.Value.Base.Derivative(variable).IsZero).Select(static p => p.Key).ToList();
        var productOfMoving = moving.Aggregate(SparsePolynomial.FromTerm(new PolynomialMonomial(), Rational.One), (p, k) => p.Multiply(_factors[k].Base));
        var numerator = _numerator.Derivative(variable).Multiply(productOfMoving);
        foreach (var j in moving)
        {
            var (b, e) = _factors[j];
            var others = moving.Where(k => k != j).Aggregate(SparsePolynomial.FromTerm(new PolynomialMonomial(), Rational.One), (p, k) => p.Multiply(_factors[k].Base));
            numerator = numerator.Subtract(_numerator.Multiply(b.Derivative(variable)).Multiply(others).Scale(new Rational(e, 1)));
        }
        var factors = new SortedDictionary<string, (SparsePolynomial, int)>(_factors, StringComparer.Ordinal);
        foreach (var k in moving) factors[k] = (_factors[k].Base, _factors[k].Exponent + 1);
        return new(numerator, factors);
    }

    /// <summary>
    /// The form with every denominator factor that is a single symbol v cancelled against the numerator as far as v divides every numerator term, so
    /// (p² v/2) / v² becomes (p²/2) / v. The value is unchanged wherever the original is defined.
    /// </summary>
    internal RationalForm CancelSymbolFactors()
    {
        var numerator = _numerator;
        var factors = new SortedDictionary<string, (SparsePolynomial, int)>(_factors, StringComparer.Ordinal);
        foreach (var (key, (b, e)) in _factors)
        {
            if (numerator.IsZero || b.Terms.Count != 1) continue;
            var (monomial, coefficient) = b.Terms.Single();
            if (coefficient != Rational.One || monomial.Exponents.Count != 1 || monomial.Exponents.Values.Single() != 1) continue;
            var v = monomial.Exponents.Keys.Single();
            var lowest = numerator.Terms.Keys.Min(m => m.Exponents.TryGetValue(v, out var k) ? k : 0);
            var cancel = Math.Min(lowest, e);
            if (cancel == 0) continue;
            var reduced = SparsePolynomial.FromTerm(new PolynomialMonomial(), Rational.Zero);
            foreach (var (m, c) in numerator.Terms)
            {
                var exponents = new Dictionary<string, int>(m.Exponents, StringComparer.Ordinal);
                if (exponents[v] == cancel) exponents.Remove(v); else exponents[v] -= cancel;
                reduced = reduced.Add(SparsePolynomial.FromTerm(new PolynomialMonomial(exponents), c));
            }
            numerator = reduced;
            if (e == cancel) factors.Remove(key); else factors[key] = (b, e - cancel);
        }
        return new(numerator, factors);
    }

    /// <summary>The form as an expression: the expanded numerator over the product of the factor powers.</summary>
    internal ExpressionNode ToExpression()
    {
        var numerator = _numerator.ToDisplayExpression();
        if (_numerator.IsZero || _factors.Count == 0) return numerator;
        ExpressionNode? denominator = null;
        foreach (var (b, e) in _factors.Values)
        {
            var piece = e == 1 ? b.ToDisplayExpression() : Ex.Pow(b.ToDisplayExpression(), e);
            denominator = denominator is null ? piece : Ex.Mul(denominator, piece);
        }
        return Ex.Div(numerator, denominator!);
    }
}
