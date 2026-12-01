using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Calculus;

/// <summary>
/// A product written as a rational coefficient, constant factors, and factors that mention the variable, each a base with a rational exponent.
/// Equal bases merge and cancel structurally, which the shared simplifier does not always do, so the antiderivative strategies reason with this form.
/// </summary>
internal sealed class FactorForm
{
    private readonly List<(ExpressionNode Base, Rational Exponent)> _constants = [];
    private readonly List<(ExpressionNode Base, Rational Exponent)> _factors = [];

    internal Rational Coefficient { get; private set; } = Rational.One;
    internal IReadOnlyList<(ExpressionNode Base, Rational Exponent)> Constants => _constants;
    internal IReadOnlyList<(ExpressionNode Base, Rational Exponent)> Factors => _factors;
    internal string Variable { get; }

    private FactorForm(string variable) => Variable = variable;

    internal static FactorForm Parse(ExpressionNode expression, string variable)
    {
        var form = new FactorForm(variable);
        form.Absorb(expression, Rational.One);
        form.MergeExponentials();
        return form;
    }

    internal static FactorForm One(string variable) => new(variable);

    internal FactorForm Clone()
    {
        var copy = new FactorForm(Variable) { Coefficient = Coefficient };
        copy._constants.AddRange(_constants);
        copy._factors.AddRange(_factors);
        return copy;
    }

    internal bool IsConstantOnly => _factors.Count == 0;

    /// <summary>Multiplies by another form raised to an integer power (use -1 to divide).</summary>
    internal FactorForm Times(FactorForm other, int power = 1)
    {
        var result = Clone();
        result.Coefficient *= power >= 0 ? Ex.IntegerPower(other.Coefficient, power) : Ex.IntegerPower(Rational.One / other.Coefficient, -power);
        foreach (var (b, e) in other._constants) result.Add(result._constants, b, e * new Rational(power, 1));
        foreach (var (b, e) in other._factors) result.Add(result._factors, b, e * new Rational(power, 1));
        result.MergeExponentials();
        return result;
    }

    /// <summary>
    /// Divides by another form, cancelling factors that are the same polynomial up to a rational scale as well as factors that are identical.
    /// The surviving factors keep the original nodes.
    /// </summary>
    internal FactorForm? DividedBy(FactorForm other)
    {
        if (other.Coefficient == Rational.Zero) return null;
        var result = Clone();
        result.Coefficient /= other.Coefficient;
        foreach (var (b, e) in other._constants) result.Add(result._constants, b, -e);
        foreach (var (b2, e2) in other._factors)
        {
            var index = -1;
            var scale = Rational.One;
            for (var i = 0; i < result._factors.Count && index < 0; i++)
                if (TrySameUpToScale(result._factors[i].Base, b2, out scale) && (scale == Rational.One || (e2.Denominator.IsOne && System.Numerics.BigInteger.Abs(e2.Numerator) <= 64))) index = i;
            if (index < 0) { result.Add(result._factors, b2, -e2); continue; }
            var (b1, e1) = result._factors[index];
            if (scale != Rational.One) result.Coefficient *= Ex.IntegerPower(scale, (int)e2.Numerator);
            var remaining = e1 - e2;
            if (remaining == Rational.Zero) result._factors.RemoveAt(index);
            else result._factors[index] = (b1, remaining);
        }
        result.MergeExponentials();
        return result;
    }

    private bool TrySameUpToScale(ExpressionNode first, ExpressionNode second, out Rational scale)
    {
        scale = Rational.One;
        if (first.CanonicalForm == second.CanonicalForm) return true;
        if (!RPoly.TryParse(first, Variable, out var p1) || !RPoly.TryParse(second, Variable, out var p2) || p1.Degree < 1 || p1.Degree != p2.Degree) return false;
        if (!p1.Monic().SameAs(p2.Monic())) return false;
        scale = p1.Lead / p2.Lead;
        return true;
    }

    internal FactorForm WithoutConstants()
    {
        var copy = new FactorForm(Variable);
        copy._factors.AddRange(_factors);
        return copy;
    }

    internal FactorForm WithFactors(IEnumerable<(ExpressionNode Base, Rational Exponent)> factors)
    {
        var copy = new FactorForm(Variable) { Coefficient = Coefficient };
        copy._constants.AddRange(_constants);
        foreach (var (b, e) in factors) copy.Add(copy._factors, b, e);
        return copy;
    }

    internal FactorForm Without(Func<(ExpressionNode Base, Rational Exponent), bool> predicate)
        => WithFactors(_factors.Where(f => !predicate(f)));

    /// <summary>The constant part, as an expression.</summary>
    internal ExpressionNode ConstantPart()
    {
        ExpressionNode result = Ex.Rat(Coefficient);
        foreach (var (b, e) in _constants) result = Ex.Mul(result, Power(b, e));
        return result;
    }

    internal bool HasUnitConstant => Coefficient == Rational.One && _constants.Count == 0;

    internal ExpressionNode VariablePart()
    {
        ExpressionNode? numerator = null;
        ExpressionNode? denominator = null;
        foreach (var (b, e) in _factors)
        {
            if (e > Rational.Zero) numerator = numerator is null ? Power(b, e) : Ex.Mul(numerator, Power(b, e));
            else denominator = denominator is null ? Power(b, -e) : Ex.Mul(denominator, Power(b, -e));
        }
        numerator ??= Ex.Int(1);
        return denominator is null ? numerator : Ex.Div(numerator, denominator);
    }

    internal ExpressionNode ToExpression()
    {
        var constant = ConstantPart();
        var variable = VariablePart();
        if (Ex.IsOne(constant)) return variable;
        if (Ex.IsOne(variable)) return constant;
        if (Ex.TryRational(constant, out var c) && c < Rational.Zero && c != -Rational.One) return Ex.Neg(Ex.Mul(Ex.Rat(-c), variable));
        return variable is BinaryExpression { Operator: "/" } fraction && Ex.TryRational(constant, out _) ? Ex.Div(Ex.Mul(constant, fraction.Left), fraction.Right) : Ex.Mul(constant, variable);
    }

    internal static ExpressionNode Power(ExpressionNode b, Rational e)
    {
        if (e == Rational.One) return b;
        if (e == new Rational(1, 2)) return Ex.Fn("sqrt", b);
        return Ex.Pow(b, Ex.Rat(e));
    }

    private void Absorb(ExpressionNode node, Rational power)
    {
        if (!Ex.Mentions(node, Variable) && !node.TraversePreOrder().Any(n => n is BoundExpression b && b.BinderName == Variable))
        {
            if (Ex.TryRational(node, out var value))
            {
                if (value == Rational.Zero) { if (power > Rational.Zero) { Coefficient = Rational.Zero; return; } }
                else if (power.Denominator.IsOne && power.Numerator >= -64 && power.Numerator <= 64) { Coefficient *= Ex.IntegerPower(value, (int)power.Numerator); return; }
            }
            Add(_constants, node, power);
            return;
        }
        switch (node)
        {
            case UnaryExpression { Operator: "-", Operand: var operand }:
                if (power.Denominator.IsOne) { if (power.Numerator.IsEven == false) Coefficient = -Coefficient; Absorb(operand, power); }
                else Add(_factors, node, power);
                return;
            case BinaryExpression { Operator: "*" } product:
                Absorb(product.Left, power); Absorb(product.Right, power); return;
            case BinaryExpression { Operator: "/" } quotient:
                Absorb(quotient.Left, power); Absorb(quotient.Right, -power); return;
            case BinaryExpression { Operator: "^" } exponentiation when Ex.TryRational(exponentiation.Right, out var exponent):
                if (exponent.Denominator.IsOne) Absorb(exponentiation.Left, power * exponent);
                else Add(_factors, exponentiation.Left, power * exponent);
                return;
            case FunctionExpression { Name: "sqrt", Arguments.Length: 1 } root:
                Add(_factors, root.Arguments[0], power * new Rational(1, 2)); return;
            default:
                Add(_factors, node, power); return;
        }
    }

    private void Add(List<(ExpressionNode Base, Rational Exponent)> list, ExpressionNode node, Rational exponent)
    {
        if (exponent == Rational.Zero) return;
        var key = node.CanonicalForm;
        var index = list.FindIndex(item => item.Base.CanonicalForm == key);
        if (index < 0) { list.Add((node, exponent)); return; }
        var combined = list[index].Exponent + exponent;
        if (combined == Rational.Zero) list.RemoveAt(index);
        else list[index] = (list[index].Base, combined);
    }

    /// <summary>Combines factors of the form e^v (v mentioning the variable) into a single e^(sum), so e^x * e^(2x) is recognized as one exponential.</summary>
    private void MergeExponentials()
    {
        var exponentials = _factors.Where(f => IsEulerPower(f.Base)).ToList();
        if (exponentials.Count < 2) return;
        ExpressionNode? sum = null;
        foreach (var (b, e) in exponentials)
        {
            var exponent = ((BinaryExpression)b).Right;
            var scaled = e == Rational.One ? exponent : Ex.Mul(Ex.Rat(e), exponent);
            sum = sum is null ? scaled : Ex.Add(sum, scaled);
        }
        _factors.RemoveAll(f => IsEulerPower(f.Base));
        var merged = Ex.RawSimplify(sum!);
        Add(_factors, Ex.Pow(Ex.E, merged), Rational.One);
    }

    internal static bool IsEulerPower(ExpressionNode node)
        => node is BinaryExpression { Operator: "^", Left: NamedConstantExpression { Name: "e" } };
}
