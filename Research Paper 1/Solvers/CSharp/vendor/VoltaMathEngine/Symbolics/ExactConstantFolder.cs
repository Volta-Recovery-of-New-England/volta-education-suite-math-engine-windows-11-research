using System.Numerics;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Symbolics;

public static class ExactConstantFolder
{
    private const long MaximumPowerOperandBits = 4096;

    public static ExpressionNode? TryFold(ExpressionNode expression)
    {
        if (expression is FunctionExpression { Name: var name, Arguments.Length: 1 } function && name.Equals("abs", StringComparison.OrdinalIgnoreCase) && TryGetRational(function.Arguments[0], out var magnitude))
        {
            var absolute = magnitude < Rational.Zero ? -magnitude : magnitude;
            return absolute.Denominator == BigInteger.One ? LiteralExpression.Integer(absolute.Numerator) : new NumericValueExpression(NumericValue.Rational(absolute));
        }
        if (expression is not BinaryExpression binary) return null;
        if (!TryGetRational(binary.Left, out var left) || !TryGetRational(binary.Right, out var right)) return null;
        Rational result;
        try
        {
            result = binary.Operator switch
            {
                "+" => left + right,
                "-" => left - right,
                "*" => left * right,
                "/" when right.Numerator != 0 => left / right,
                "^" when right.Denominator == BigInteger.One && right.Numerator >= 0 && right.Numerator <= int.MaxValue => Power(left, (int)right.Numerator),
                "^" when right.Denominator == BigInteger.One && right.Numerator < 0 && left.Numerator != 0 => Rational.One / Power(left, checked((int)-right.Numerator)),
                _ => throw new InvalidOperationException()
            };
        }
        catch (Exception error) when (error is DivideByZeroException or InvalidOperationException or OverflowException) { return null; }
        return result.Denominator == BigInteger.One
            ? LiteralExpression.Integer(result.Numerator)
            : new NumericValueExpression(NumericValue.Rational(result));
    }

    private static bool TryGetRational(ExpressionNode expression, out Rational value)
    {
        if (expression is UnaryExpression { Operator: "-", Operand: var operand } && TryGetRational(operand, out var positive))
        {
            value = -positive;
            return true;
        }
        switch (expression)
        {
            case LiteralExpression { LiteralKind: LiteralKind.Integer, Value: var integer }:
                value = new Rational(BigInteger.Parse(integer), BigInteger.One);
                return true;
            case NumericValueExpression { Value: { Exactness: Exactness.Exact, Kind: NumericKind.Integer, IntegerValue: var integer } }:
                value = new Rational(integer, BigInteger.One);
                return true;
            case NumericValueExpression { Value: { Exactness: Exactness.Exact, Kind: NumericKind.Rational, RationalValue: var rational } }:
                value = rational;
                return true;
            default:
                value = default;
                return false;
        }
    }

    private static Rational Power(Rational value, int exponent)
    {
        var result = Rational.One;
        var factor = value;
        var remaining = exponent;
        while (remaining > 0)
        {
            if ((remaining & 1) != 0) result = MultiplyWithinBudget(result, factor);
            remaining >>= 1;
            if (remaining > 0) factor = MultiplyWithinBudget(factor, factor);
        }
        return result;
    }

    private static Rational MultiplyWithinBudget(Rational left, Rational right)
    {
        if (left.Numerator.GetBitLength() + right.Numerator.GetBitLength() > MaximumPowerOperandBits + 1
            || left.Denominator.GetBitLength() + right.Denominator.GetBitLength() > MaximumPowerOperandBits + 1)
            throw new InvalidOperationException("Exact power exceeds the configured arithmetic budget.");
        var result = left * right;
        if (result.Numerator.GetBitLength() > MaximumPowerOperandBits || result.Denominator.GetBitLength() > MaximumPowerOperandBits)
            throw new InvalidOperationException("Exact power exceeds the configured arithmetic budget.");
        return result;
    }
}
