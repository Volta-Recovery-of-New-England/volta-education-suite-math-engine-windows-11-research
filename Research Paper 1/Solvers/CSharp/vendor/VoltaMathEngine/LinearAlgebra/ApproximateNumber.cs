using System.Globalization;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.LinearAlgebra;

/// <summary>
/// A computed double written as a decimal literal with its 15 significant digits. <c>Ex.Literal</c> would turn the double into the exact fraction of its
/// binary expansion (a numerator and a denominator of sixteen digits), which presents a rounded value as if it were exact.
/// </summary>
internal static class ApproximateNumber
{
    public static ExpressionNode Write(double value)
    {
        if (!double.IsFinite(value)) throw new ArgumentOutOfRangeException(nameof(value), "A result entry must be finite.");
        if (Math.Abs(value) < 1e-12) return Ex.Int(0);
        if (value == Math.Floor(value) && Math.Abs(value) < 1e15) return Ex.Int((long)value);
        if (decimal.TryParse(value.ToString("G15", CultureInfo.InvariantCulture), NumberStyles.Float, CultureInfo.InvariantCulture, out var d) && d != 0)
            return d < 0 ? new UnaryExpression("-", LiteralExpression.Decimal(-d)) : LiteralExpression.Decimal(d);
        return Ex.Literal(value);
    }
}
