using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Multivariable;

/// <summary>
/// An exact test for whether an expression built from numbers, symbols, the four operations and integer powers is identically zero. The
/// expression is written as one polynomial over another with no cancellation, and it is zero exactly when the numerator polynomial is the
/// zero polynomial. Anything outside that class is reported as not applicable, never guessed.
/// </summary>
internal static class RationalFunctionIdentity
{
    private const int MaximumTerms = 6000;
    private const int MaximumExponent = 16;

    /// <summary>True or false when the expression is a rational function and the answer is exact; null when it is not or the size limit was reached.</summary>
    public static bool? IsIdenticallyZero(ExpressionNode expression)
    {
        try
        {
            _radicals = new();
            try
            {
                if (!TryBuild(expression, out var function)) return null;
                return _radicals.Count == 0 ? function.Numerator.IsZero : ZeroModuloRadical(function);
            }
            finally
            {
                _radicals = null;
            }
        }
        catch (InvalidOperationException)
        {
            return null;
        }
    }

    /// <summary>True when the expression is exactly a polynomial: a rational function whose denominator is a nonzero constant.</summary>
    public static bool IsPolynomial(ExpressionNode expression)
    {
        try
        {
            return TryBuild(expression, out var function) && function.Denominator.IsConstant;
        }
        catch (InvalidOperationException)
        {
            return false;
        }
    }

    // The square roots met while building one zero test, each as an atom S with the relation S^2 = u for a polynomial u. Only the zero test allows them.
    [ThreadStatic] private static Dictionary<string, Polynomial>? _radicals;

    /// <summary>Zero modulo one radical: the fraction is multiplied by the conjugate of its denominator and reduced with S^2 = u. A zero result proves the identity; any other result proves nothing, since u might be a perfect square.</summary>
    private static bool? ZeroModuloRadical(Fraction fraction)
    {
        if (_radicals!.Count != 1) return null;
        var (atom, u) = _radicals.First();
        var (n0, n1) = fraction.Numerator.Reduce(atom, u).Split(atom);
        var (d0, d1) = fraction.Denominator.Reduce(atom, u).Split(atom);
        if (d0.IsZero && d1.IsZero) return null;
        var even = n0.Times(d0).Plus(n1.Times(d1).Times(u).Negated());
        var odd = n1.Times(d0).Plus(n0.Times(d1).Negated());
        return even.IsZero && odd.IsZero ? true : null;
    }

    private sealed class Monomial(IReadOnlyList<(string Name, int Power)> parts) : IEquatable<Monomial>
    {
        public IReadOnlyList<(string Name, int Power)> Parts { get; } = parts;
        public string Key { get; } = string.Join("*", parts.Select(static p => p.Name + "^" + p.Power));
        public bool Equals(Monomial? other) => other is not null && Key == other.Key;
        public override bool Equals(object? obj) => Equals(obj as Monomial);
        public override int GetHashCode() => Key.GetHashCode(StringComparison.Ordinal);

        public static Monomial One { get; } = new([]);

        public int PowerOf(string name) => Parts.FirstOrDefault(p => p.Name == name).Power;
        public Monomial Without(string name) => new([.. Parts.Where(p => p.Name != name)]);

        public Monomial Times(Monomial other)
        {
            var merged = new SortedDictionary<string, int>(StringComparer.Ordinal);
            foreach (var (name, power) in Parts) merged[name] = power;
            foreach (var (name, power) in other.Parts) merged[name] = merged.TryGetValue(name, out var existing) ? existing + power : power;
            return new([.. merged.Select(static pair => (pair.Key, pair.Value))]);
        }
    }

    private sealed class Polynomial
    {
        private readonly Dictionary<Monomial, Rational> _terms = [];
        public bool IsZero => _terms.Count == 0;
        public bool IsConstant => _terms.Count == 1 && _terms.Keys.First().Parts.Count == 0;
        public int TermCount => _terms.Count;

        public static Polynomial Constant(Rational value)
        {
            var p = new Polynomial();
            p.Add(Monomial.One, value);
            return p;
        }

        public static Polynomial Variable(string name)
        {
            var p = new Polynomial();
            p.Add(new([(name, 1)]), Rational.One);
            return p;
        }

        private void Add(Monomial monomial, Rational coefficient)
        {
            if (coefficient == Rational.Zero) return;
            var sum = _terms.TryGetValue(monomial, out var existing) ? existing + coefficient : coefficient;
            if (sum == Rational.Zero) _terms.Remove(monomial); else _terms[monomial] = sum;
            if (_terms.Count > MaximumTerms) throw new InvalidOperationException("The polynomial grew past the size limit.");
        }

        public Polynomial Plus(Polynomial other)
        {
            var result = new Polynomial();
            foreach (var (m, c) in _terms) result.Add(m, c);
            foreach (var (m, c) in other._terms) result.Add(m, c);
            return result;
        }

        public Polynomial Negated()
        {
            var result = new Polynomial();
            foreach (var (m, c) in _terms) result.Add(m, -c);
            return result;
        }

        public bool IsOne => IsConstant && _terms.Values.First() == Rational.One;

        /// <summary>Rewrites every power of the atom with S^2 = u, leaving the atom to the power 0 or 1.</summary>
        public Polynomial Reduce(string atom, Polynomial u)
        {
            var powersOfU = new Dictionary<int, Polynomial> { [0] = Constant(Rational.One) };
            Polynomial UPower(int k)
            {
                if (!powersOfU.TryGetValue(k, out var value)) powersOfU[k] = value = UPower(k - 1).Times(u);
                return value;
            }
            var result = new Polynomial();
            foreach (var (m, c) in _terms)
            {
                var k = m.PowerOf(atom);
                var rest = new Polynomial();
                rest.Add(k % 2 == 1 ? m.Without(atom).Times(new([(atom, 1)])) : m.Without(atom), c);
                result = result.Plus(k < 2 ? rest : rest.Times(UPower(k / 2)));
            }
            return result;
        }

        /// <summary>The part free of the atom and the coefficient of the atom to the first power.</summary>
        public (Polynomial Even, Polynomial Odd) Split(string atom)
        {
            var even = new Polynomial();
            var odd = new Polynomial();
            foreach (var (m, c) in _terms)
                if (m.PowerOf(atom) == 0) even.Add(m, c); else odd.Add(m.Without(atom), c);
            return (even, odd);
        }

        public Polynomial Times(Polynomial other)
        {
            var result = new Polynomial();
            foreach (var (m1, c1) in _terms)
                foreach (var (m2, c2) in other._terms)
                    result.Add(m1.Times(m2), c1 * c2);
            return result;
        }
    }

    private sealed record Fraction(Polynomial Numerator, Polynomial Denominator)
    {
        public Fraction Plus(Fraction other) => new(Numerator.Times(other.Denominator).Plus(other.Numerator.Times(Denominator)), Denominator.Times(other.Denominator));
        public Fraction Negated() => new(Numerator.Negated(), Denominator);
        public Fraction Times(Fraction other) => new(Numerator.Times(other.Numerator), Denominator.Times(other.Denominator));

        public Fraction Reciprocal()
        {
            if (Numerator.IsZero) throw new InvalidOperationException("Division by an expression that is identically zero.");
            return new(Denominator, Numerator);
        }
    }

    private static bool TryBuild(ExpressionNode node, out Fraction fraction)
    {
        fraction = null!;
        if (Ex.TryRational(node, out var number))
        {
            fraction = new(Polynomial.Constant(number), Polynomial.Constant(Rational.One));
            return true;
        }
        switch (node)
        {
            case SymbolExpression symbol when symbol.Name is not ("pi" or "e" or "i"):
                fraction = new(Polynomial.Variable(symbol.Name), Polynomial.Constant(Rational.One));
                return true;
            case FunctionExpression { Name: "sqrt", Arguments.Length: 1 } root when _radicals is not null && TryBuild(root.Arguments[0], out var radicand) && radicand.Denominator.IsOne && !radicand.Numerator.IsConstant:
                var atom = "√" + root.Arguments[0].CanonicalForm;
                _radicals[atom] = radicand.Numerator;
                fraction = new(Polynomial.Variable(atom), Polynomial.Constant(Rational.One));
                return true;
            case UnaryExpression { Operator: "-" } negation when TryBuild(negation.Operand, out var inner):
                fraction = inner.Negated();
                return true;
            case UnaryExpression { Operator: "+" } plus when TryBuild(plus.Operand, out var kept):
                fraction = kept;
                return true;
            case BinaryExpression { Operator: "+" or "-" or "*" or "/" } binary:
                if (!TryBuild(binary.Left, out var left) || !TryBuild(binary.Right, out var right)) return false;
                fraction = binary.Operator switch
                {
                    "+" => left.Plus(right),
                    "-" => left.Plus(right.Negated()),
                    "*" => left.Times(right),
                    _ => left.Times(right.Reciprocal())
                };
                return true;
            case BinaryExpression { Operator: "^" } power:
                if (!Ex.TryRational(power.Right, out var exponent) || exponent.Denominator != BigInteger.One || BigInteger.Abs(exponent.Numerator) > MaximumExponent) return false;
                if (!TryBuild(power.Left, out var baseFraction)) return false;
                var count = (int)BigInteger.Abs(exponent.Numerator);
                var result = new Fraction(Polynomial.Constant(Rational.One), Polynomial.Constant(Rational.One));
                for (var i = 0; i < count; i++) result = result.Times(baseFraction);
                fraction = exponent.Numerator.Sign < 0 ? result.Reciprocal() : result;
                return true;
            default:
                return false;
        }
    }
}
