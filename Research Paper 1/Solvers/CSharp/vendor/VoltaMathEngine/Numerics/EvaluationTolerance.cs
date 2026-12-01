using System.Numerics;

namespace VoltaMathEngine.Numerics;

public enum ToleranceOperation { ApproximateZero, ApproximateEquality, Residual }

public sealed record EvaluationTolerancePolicy(int RequestedPrecision, int GuardDigits)
{
    public EvaluationTolerancePolicy Validate()
    {
        if (RequestedPrecision is < 1 or > 1000) throw new ArgumentOutOfRangeException(nameof(RequestedPrecision));
        if (GuardDigits is < 0 or > 1000 || RequestedPrecision + GuardDigits > 1000) throw new ArgumentOutOfRangeException(nameof(GuardDigits));
        return this;
    }

    public Rational For(ToleranceOperation operation)
    {
        Validate();
        return operation switch
        {
        ToleranceOperation.ApproximateZero => UnitFraction(RequestedPrecision + GuardDigits),
        ToleranceOperation.ApproximateEquality => UnitFraction(RequestedPrecision),
        ToleranceOperation.Residual => UnitFraction(RequestedPrecision + Math.Max(1, GuardDigits)),
        _ => throw new ArgumentOutOfRangeException(nameof(operation))
        };
    }

    private static Rational UnitFraction(int digits) => new(BigInteger.One, BigInteger.Pow(10, digits));
}
