using System.Globalization;
using System.Numerics;

namespace VoltaMathEngine.Numerics;

public enum NumericKind { Integer, Rational, Approximate, Complex }
public enum Exactness { Exact, Approximate }
public enum EvaluationIntent { Exact, Approximate }
public enum RoundingPolicy { ToEven, AwayFromZero, TowardZero }
public enum AngleUnit { Radians, Degrees, Gradians }
public enum ComplexBranchConvention { Principal }
public enum EvaluationDomainPreference { Inferred, RealOnly, ComplexCapable }
public sealed record PrecisionSettings(int Digits = 15)
{
    public PrecisionSettings Validate() => Digits is < 1 or > 1000 ? throw new ArgumentOutOfRangeException(nameof(Digits), "Precision must be between 1 and 1000 digits.") : this;
}

public sealed record EvaluationContext(
    EvaluationIntent Intent = EvaluationIntent.Exact,
    int RequestedPrecision = 15,
    int GuardDigits = 2,
    RoundingPolicy Rounding = RoundingPolicy.ToEven,
    int? DisplayPrecision = null,
    AngleUnit AngleUnit = AngleUnit.Radians,
    ComplexBranchConvention BranchConvention = ComplexBranchConvention.Principal,
    EvaluationDomainPreference DomainPreference = EvaluationDomainPreference.Inferred,
    bool CommonLogarithm = false,
    bool PercentIsRemainder = false)
{
    public EvaluationContext Validate()
    {
        if (RequestedPrecision is < 1 or > 1000) throw new ArgumentOutOfRangeException(nameof(RequestedPrecision));
        if (GuardDigits is < 0 or > 1000 || RequestedPrecision + GuardDigits > 1000) throw new ArgumentOutOfRangeException(nameof(GuardDigits));
        if (DisplayPrecision is < 1 or > 1000) throw new ArgumentOutOfRangeException(nameof(DisplayPrecision));
        if (!Enum.IsDefined(Intent)) throw new ArgumentOutOfRangeException(nameof(Intent));
        if (!Enum.IsDefined(Rounding)) throw new ArgumentOutOfRangeException(nameof(Rounding));
        if (!Enum.IsDefined(AngleUnit)) throw new ArgumentOutOfRangeException(nameof(AngleUnit));
        if (!Enum.IsDefined(BranchConvention)) throw new ArgumentOutOfRangeException(nameof(BranchConvention));
        if (!Enum.IsDefined(DomainPreference)) throw new ArgumentOutOfRangeException(nameof(DomainPreference));
        return this;
    }

    public PrecisionSettings NumericalPrecision => new PrecisionSettings(RequestedPrecision + GuardDigits).Validate();
    public EvaluationTolerancePolicy Tolerances => new(RequestedPrecision, GuardDigits);
}

public sealed class NumericValue : IEquatable<NumericValue>, IComparable<NumericValue>
{
    private NumericValue(NumericKind kind, BigInteger integer, Rational rational, double approximate, Complex complex, Exactness exactness)
        => (Kind, IntegerValue, RationalValue, ApproximateValue, ComplexValue, Exactness) = (kind, integer, rational, approximate, complex, exactness);
    public NumericKind Kind { get; }
    public BigInteger IntegerValue { get; }
    public Rational RationalValue { get; }
    public double ApproximateValue { get; }
    public Complex ComplexValue { get; }
    public Exactness Exactness { get; }
    public static NumericValue Integer(BigInteger value) => new(NumericKind.Integer, value, default, 0, default, Exactness.Exact);
    public static NumericValue Rational(Rational value) => value.Denominator == BigInteger.One ? Integer(value.Numerator) : new(NumericKind.Rational, default, value, 0, default, Exactness.Exact);
    public static NumericValue Approximate(double value) => new(NumericKind.Approximate, default, default, value, default, Exactness.Approximate);
    public static NumericValue Complex(Complex value, Exactness exactness = Exactness.Approximate) => new(NumericKind.Complex, default, default, 0, value, exactness);
    public double ToDouble() => Kind switch { NumericKind.Integer => (double)IntegerValue, NumericKind.Rational => RationalValue.ToDouble(), NumericKind.Approximate => ApproximateValue, NumericKind.Complex when ComplexValue.Imaginary == 0 => ComplexValue.Real, _ => throw new InvalidOperationException("A non-real complex value cannot convert to a real number.") };
    public bool IsApproximatelyZero(EvaluationTolerancePolicy policy)
    {
        return IsWithinTolerance(policy, ToleranceOperation.ApproximateZero);
    }
    public bool IsWithinTolerance(EvaluationTolerancePolicy policy, ToleranceOperation operation)
    {
        ArgumentNullException.ThrowIfNull(policy);
        if (Exactness == Exactness.Exact) return Kind == NumericKind.Integer ? IntegerValue.IsZero : Kind == NumericKind.Rational && RationalValue.Numerator.IsZero;
        var magnitude = Kind == NumericKind.Complex ? System.Numerics.Complex.Abs(ComplexValue) : Math.Abs(ApproximateValue);
        return magnitude <= Threshold(policy, operation);
    }
    public bool IsApproximatelyEqual(NumericValue other, EvaluationTolerancePolicy policy)
    {
        ArgumentNullException.ThrowIfNull(other);
        ArgumentNullException.ThrowIfNull(policy);
        if (Exactness == Exactness.Exact && other.Exactness == Exactness.Exact) return Equals(other);
        if (Kind == NumericKind.Complex || other.Kind == NumericKind.Complex)
            return Kind == NumericKind.Complex && other.Kind == NumericKind.Complex && System.Numerics.Complex.Abs(ComplexValue - other.ComplexValue) <= Threshold(policy, ToleranceOperation.ApproximateEquality);
        return Math.Abs(ToDouble() - other.ToDouble()) <= Threshold(policy, ToleranceOperation.ApproximateEquality);
    }
    public int CompareTo(NumericValue? other)
    {
        if (other is null) return 1;
        if (Exactness == Exactness.Exact && other.Exactness == Exactness.Exact && Kind != NumericKind.Complex && other.Kind != NumericKind.Complex)
        {
            var left = Kind == NumericKind.Integer ? new Rational(IntegerValue, 1) : RationalValue;
            var right = other.Kind == NumericKind.Integer ? new Rational(other.IntegerValue, 1) : other.RationalValue;
            return left.CompareTo(right);
        }
        var leftValue = ToDouble();
        var rightValue = other.ToDouble();
        if (double.IsNaN(leftValue) || double.IsNaN(rightValue)) throw new InvalidOperationException("Undefined NaN values cannot participate in numeric ordering.");
        return leftValue.CompareTo(rightValue);
    }
    private static double Threshold(EvaluationTolerancePolicy policy, ToleranceOperation operation)
    {
        var threshold = policy.For(operation);
        return threshold.ToDouble();
    }
    public override string ToString() => Kind switch { NumericKind.Integer => IntegerValue.ToString(CultureInfo.InvariantCulture), NumericKind.Rational => RationalValue.ToString(), NumericKind.Approximate => ApproximateValue.ToString("G17", CultureInfo.InvariantCulture), NumericKind.Complex => $"{ComplexValue.Real.ToString("G17", CultureInfo.InvariantCulture)} + {ComplexValue.Imaginary.ToString("G17", CultureInfo.InvariantCulture)}i", _ => "" };
    public bool Equals(NumericValue? other) => other is not null && Kind == other.Kind && ToString() == other.ToString() && Exactness == other.Exactness;
    public override bool Equals(object? obj) => obj is NumericValue other && Equals(other);
    public override int GetHashCode() => HashCode.Combine(Kind, ToString(), Exactness);
}
