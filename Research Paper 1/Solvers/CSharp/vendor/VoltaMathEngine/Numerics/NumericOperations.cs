using System.Numerics;

namespace VoltaMathEngine.Numerics;

public static class NumericOperations
{
    public static NumericValue Add(NumericValue left, NumericValue right) => Combine(left, right, (a, b) => a + b, (a, b) => a + b, (a, b) => a + b);
    public static NumericValue Subtract(NumericValue left, NumericValue right) => Combine(left, right, (a, b) => a - b, (a, b) => a - b, (a, b) => a - b);
    public static NumericValue Multiply(NumericValue left, NumericValue right) => Combine(left, right, (a, b) => a * b, (a, b) => a * b, (a, b) => a * b);
    public static NumericValue Divide(NumericValue left, NumericValue right)
    {
        if (IsZero(right)) throw new DivideByZeroException("A value cannot be divided by zero.");
        return Combine(left, right, (a, b) => a / b, (a, b) => a / b, (a, b) => a / b);
    }
    private static NumericValue Combine(NumericValue left, NumericValue right, Func<Rational, Rational, Rational> exactOperation, Func<double, double, double> approximateOperation, Func<Complex, Complex, Complex> complexOperation)
    {
        if (left.Kind == NumericKind.Complex || right.Kind == NumericKind.Complex)
            return NumericValue.Complex(complexOperation(ToComplex(left), ToComplex(right)), left.Exactness == Exactness.Exact && right.Exactness == Exactness.Exact ? Exactness.Exact : Exactness.Approximate);
        if (left.Kind == NumericKind.Approximate || right.Kind == NumericKind.Approximate) return NumericValue.Approximate(approximateOperation(left.ToDouble(), right.ToDouble()));
        var l = left.Kind == NumericKind.Integer ? new Rational(left.IntegerValue, 1) : left.RationalValue;
        var r = right.Kind == NumericKind.Integer ? new Rational(right.IntegerValue, 1) : right.RationalValue;
        return NumericValue.Rational(exactOperation(l, r));
    }
    private static Complex ToComplex(NumericValue value) => value.Kind == NumericKind.Complex ? value.ComplexValue : new(value.ToDouble(), 0);
    private static bool IsZero(NumericValue value) => value.Kind switch
    {
        NumericKind.Integer => value.IntegerValue.IsZero,
        NumericKind.Rational => value.RationalValue.Numerator.IsZero,
        NumericKind.Approximate => value.ApproximateValue == 0,
        NumericKind.Complex => value.ComplexValue == Complex.Zero,
        _ => false
    };
}
