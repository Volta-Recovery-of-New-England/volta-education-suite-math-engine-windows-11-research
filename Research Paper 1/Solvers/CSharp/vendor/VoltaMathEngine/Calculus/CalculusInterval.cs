using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Calculus;

/// <summary>
/// An interval of the real line whose endpoints are exact constant expressions (or unbounded). The double approximations are for ordering and
/// sampling only; every exact decision uses the expressions.
/// </summary>
public sealed record CalculusInterval
{
    public CalculusInterval(ExpressionNode? lower, ExpressionNode? upper, bool lowerClosed = true, bool upperClosed = true)
    {
        Lower = lower;
        Upper = upper;
        LowerClosed = lower is not null && lowerClosed;
        UpperClosed = upper is not null && upperClosed;
        LowerValue = lower is null ? double.NegativeInfinity : Evaluate(lower);
        UpperValue = upper is null ? double.PositiveInfinity : Evaluate(upper);
        if (double.IsNaN(LowerValue) || double.IsNaN(UpperValue)) throw new ArgumentException("Interval endpoints must be real constants.");
        if (LowerValue > UpperValue) throw new ArgumentException("The lower endpoint must not exceed the upper endpoint.");
    }

    public ExpressionNode? Lower { get; }
    public ExpressionNode? Upper { get; }
    public bool LowerClosed { get; }
    public bool UpperClosed { get; }
    public double LowerValue { get; }
    public double UpperValue { get; }
    public bool IsBounded => Lower is not null && Upper is not null;
    public double Width => UpperValue - LowerValue;

    public static CalculusInterval Closed(ExpressionNode lower, ExpressionNode upper) => new(lower, upper, true, true);
    public static CalculusInterval Closed(double lower, double upper) => new(Ex.Literal(lower), Ex.Literal(upper), true, true);
    public static CalculusInterval Open(ExpressionNode lower, ExpressionNode upper) => new(lower, upper, false, false);
    public static CalculusInterval All { get; } = new(null, null, false, false);

    public bool ContainsApproximately(double value)
        => (LowerValue < value || (LowerClosed && LowerValue == value)) && (value < UpperValue || (UpperClosed && value == UpperValue));

    /// <summary>A point strictly inside the interval, used for sampling.</summary>
    public double Interior()
    {
        if (IsBounded) return (LowerValue + UpperValue) / 2;
        if (Lower is not null) return LowerValue + 1;
        if (Upper is not null) return UpperValue - 1;
        return 0;
    }

    public override string ToString()
        => $"{(LowerClosed ? "[" : "(")}{(Lower is null ? "-inf" : Lower.CanonicalForm)},{(Upper is null ? "inf" : Upper.CanonicalForm)}{(UpperClosed ? "]" : ")")}";

    private static double Evaluate(ExpressionNode node)
    {
        if (DoubleFunction.TryCompile(node, "\u0001", out var function, out _)) return function(0);
        return double.NaN;
    }
}
