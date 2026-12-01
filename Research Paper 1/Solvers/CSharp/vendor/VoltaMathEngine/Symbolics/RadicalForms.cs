using System.Globalization;
using System.Numerics;
using System.Text;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Symbolics;

/// <summary>
/// Exact values of the form a + b√r + c√s + ... with rational coefficients and square-free radicands,
/// so that sqrt(12) reads 2√3 and 1/sqrt(2) reads √2/2.
/// </summary>
public sealed class RadicalSum
{
    private const int MaximumPower = 16;
    private const long MaximumRadicand = 1_000_000_000_000;

    // Square-free radicand to rational coefficient; radicand 1 holds the rational part.
    private readonly SortedDictionary<BigInteger, Rational> _terms = new();

    private RadicalSum() { }

    public static RadicalSum FromRational(Rational value)
    {
        var sum = new RadicalSum();
        sum.Add(BigInteger.One, value);
        return sum;
    }

    public bool HasRadical => _terms.Keys.Any(radicand => radicand != BigInteger.One);
    public bool IsRational => !HasRadical;
    public Rational RationalPart => Coefficient(BigInteger.One);

    /// <summary>Evaluates the expression exactly, or returns null when it is not built from rationals and square roots of rationals.</summary>
    public static RadicalSum? TryFrom(ExpressionNode expression)
    {
        try { return Build(expression); }
        catch (Exception exception) when (exception is DivideByZeroException or OverflowException) { return null; }
    }

    /// <summary>The exact form as text, or null when it adds nothing over the decimal (an integer, or not exact).</summary>
    public static string? ExactText(ExpressionNode expression)
    {
        var sum = TryFrom(expression);
        if (sum is null) return null;
        if (sum.IsRational && sum.RationalPart.Denominator == BigInteger.One) return null;
        return sum.ToString();
    }

    /// <summary>The exact form as text whenever one can be derived, including a whole number such as -1, or null when it cannot.</summary>
    public static string? ExactForm(ExpressionNode expression) => TryFrom(expression)?.ToString();

    /// <summary>The exact value as an expression: the rational part first, then each radical with its coefficient, joined by plus and minus.</summary>
    public ExpressionNode ToExpression()
    {
        ExpressionNode? result = null;
        foreach (var (radicand, coefficient) in _terms.OrderBy(pair => pair.Key == BigInteger.One ? 0 : 1).ThenBy(pair => pair.Key))
        {
            var negative = coefficient.Numerator.Sign < 0;
            var magnitude = negative ? -coefficient : coefficient;
            ExpressionNode body = radicand == BigInteger.One
                ? Solving.RationalExpression.From(magnitude)
                : magnitude == Rational.One
                    ? new FunctionExpression("sqrt", [LiteralExpression.Integer(radicand)])
                    : new BinaryExpression("*", Solving.RationalExpression.From(magnitude), new FunctionExpression("sqrt", [LiteralExpression.Integer(radicand)]));
            result = result is null ? (negative ? new UnaryExpression("-", body) : body) : new BinaryExpression(negative ? "-" : "+", result, body);
        }
        return result ?? LiteralExpression.Integer(0);
    }

    public override string ToString()
    {
        if (_terms.Count == 0) return "0";
        var text = new StringBuilder();
        var first = true;
        foreach (var (radicand, coefficient) in _terms.OrderBy(pair => pair.Key == BigInteger.One ? 0 : 1).ThenBy(pair => pair.Key))
        {
            var negative = coefficient.Numerator.Sign < 0;
            var magnitude = negative ? -coefficient : coefficient;
            if (first) { if (negative) text.Append('−'); }
            else text.Append(negative ? " − " : " + ");
            text.Append(Term(radicand, magnitude));
            first = false;
        }
        return text.ToString();
    }

    private static string Term(BigInteger radicand, Rational magnitude)
    {
        if (radicand == BigInteger.One)
            return magnitude.Denominator == BigInteger.One ? magnitude.Numerator.ToString(CultureInfo.InvariantCulture) : $"{magnitude.Numerator}/{magnitude.Denominator}";
        var lead = magnitude.Numerator == BigInteger.One ? "" : magnitude.Numerator.ToString(CultureInfo.InvariantCulture);
        var root = $"{lead}√{radicand}";
        return magnitude.Denominator == BigInteger.One ? root : $"{root}/{magnitude.Denominator}";
    }

    private Rational Coefficient(BigInteger radicand) => _terms.TryGetValue(radicand, out var value) ? value : new Rational(BigInteger.Zero, BigInteger.One);

    private void Add(BigInteger radicand, Rational coefficient)
    {
        if (coefficient.Numerator.IsZero) return;
        var next = Coefficient(radicand) + coefficient;
        if (next.Numerator.IsZero) _terms.Remove(radicand); else _terms[radicand] = next;
    }

    private RadicalSum Plus(RadicalSum other, bool subtract)
    {
        var result = Copy();
        foreach (var (radicand, coefficient) in other._terms) result.Add(radicand, subtract ? -coefficient : coefficient);
        return result;
    }

    private RadicalSum Times(RadicalSum other)
    {
        var result = new RadicalSum();
        foreach (var (left, a) in _terms)
            foreach (var (right, b) in other._terms)
            {
                var (outside, inside) = SquareFree(left * right);
                if (inside is null) throw new OverflowException();
                result.Add(inside.Value, a * b * new Rational(outside, BigInteger.One));
            }
        return result;
    }

    private RadicalSum? DividedBy(RadicalSum divisor)
    {
        if (divisor._terms.Count == 0) throw new DivideByZeroException();
        if (divisor.IsRational) return Scaled(Rational.One / divisor.RationalPart);
        var radicands = divisor._terms.Keys.Where(radicand => radicand != BigInteger.One).ToArray();
        if (divisor._terms.Count == 1)
        {
            // c√r in the denominator: multiply through by √r/(c r).
            var radicand = radicands[0];
            var conjugate = new RadicalSum();
            conjugate.Add(radicand, Rational.One / (divisor._terms[radicand] * new Rational(radicand, BigInteger.One)));
            return Times(conjugate);
        }
        if (radicands.Length == 1 && divisor._terms.ContainsKey(BigInteger.One))
        {
            // a + b√r: multiply by a - b√r over a^2 - b^2 r.
            var radicand = radicands[0];
            var a = divisor._terms[BigInteger.One];
            var b = divisor._terms[radicand];
            var norm = a * a - b * b * new Rational(radicand, BigInteger.One);
            if (norm.Numerator.IsZero) throw new DivideByZeroException();
            var conjugate = new RadicalSum();
            conjugate.Add(BigInteger.One, a);
            conjugate.Add(radicand, -b);
            return Times(conjugate).Scaled(Rational.One / norm);
        }
        return null;
    }

    private RadicalSum Scaled(Rational factor)
    {
        var result = new RadicalSum();
        foreach (var (radicand, coefficient) in _terms) result.Add(radicand, coefficient * factor);
        return result;
    }

    private RadicalSum Copy() => Scaled(Rational.One);

    private static RadicalSum? Build(ExpressionNode expression)
    {
        switch (expression)
        {
            case LiteralExpression { LiteralKind: LiteralKind.Integer } integer:
                return FromRational(new Rational(BigInteger.Parse(integer.Value, CultureInfo.InvariantCulture), BigInteger.One));
            case LiteralExpression { LiteralKind: LiteralKind.Decimal } number:
                return DecimalRational(number.Value) is { } value ? FromRational(value) : null;
            case NumericValueExpression { Value.Kind: NumericKind.Integer } integerValue:
                return FromRational(new Rational(integerValue.Value.IntegerValue, BigInteger.One));
            case NumericValueExpression { Value.Kind: NumericKind.Rational } rationalValue:
                return FromRational(rationalValue.Value.RationalValue);
            case UnaryExpression { Operator: "-" } negation:
                return Build(negation.Children[0])?.Scaled(-Rational.One);
            case UnaryExpression { Operator: "+" } identity:
                return Build(identity.Children[0]);
            case BinaryExpression { Operator: "+" or "-" or "*" or "/" } binary:
            {
                var left = Build(binary.Left);
                var right = Build(binary.Right);
                if (left is null || right is null) return null;
                return binary.Operator switch
                {
                    "+" => left.Plus(right, false),
                    "-" => left.Plus(right, true),
                    "*" => left.Times(right),
                    _ => left.DividedBy(right)
                };
            }
            case BinaryExpression { Operator: "^", Right: LiteralExpression { LiteralKind: LiteralKind.Integer } exponentLiteral } power:
            {
                var baseValue = Build(power.Left);
                if (baseValue is null || !BigInteger.TryParse(exponentLiteral.Value, out var exponent) || BigInteger.Abs(exponent) > MaximumPower) return null;
                var result = FromRational(Rational.One);
                for (var index = 0; index < (int)BigInteger.Abs(exponent); index++) result = result.Times(baseValue);
                return exponent.Sign < 0 ? FromRational(Rational.One).DividedBy(result) : result;
            }
            case FunctionExpression { Arguments.Length: 1 } function when function.Name.Equals("sqrt", StringComparison.OrdinalIgnoreCase):
            {
                var inner = Build(function.Arguments[0]);
                if (inner is null || !inner.IsRational) return null;
                var radicandValue = inner.RationalPart;
                if (radicandValue.Numerator.Sign < 0) return null;
                // sqrt(p/q) = sqrt(p q) / q
                var (outside, inside) = SquareFree(radicandValue.Numerator * radicandValue.Denominator);
                if (inside is null) return null;
                var result = new RadicalSum();
                result.Add(inside.Value, new Rational(outside, radicandValue.Denominator));
                return result;
            }
            default:
                return null;
        }
    }

    private static Rational? DecimalRational(string text)
    {
        if (!decimal.TryParse(text, NumberStyles.Float, CultureInfo.InvariantCulture, out var value)) return null;
        var digits = text.Contains('.') ? text.Length - text.IndexOf('.') - 1 : 0;
        if (digits > 18 || text.Contains('e') || text.Contains('E')) return null;
        var scale = BigInteger.Pow(10, digits);
        return new Rational(new BigInteger(value * (decimal)Math.Pow(10, digits)), scale);
    }

    /// <summary>Splits n into outside² · inside with inside square-free; inside is null when n is too large to factor.</summary>
    private static (BigInteger Outside, BigInteger? Inside) SquareFree(BigInteger n)
    {
        if (n.IsZero) return (BigInteger.Zero, BigInteger.One);
        if (n > MaximumRadicand) return (BigInteger.One, null);
        var outside = BigInteger.One;
        var remaining = n;
        for (BigInteger factor = 2; factor * factor <= remaining; factor++)
        {
            var square = factor * factor;
            while (remaining % square == 0) { remaining /= square; outside *= factor; }
        }
        return (outside, remaining);
    }
}
