using System.Globalization;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Expressions;

/// <summary>Serializes supported expression nodes into parser-compatible source.</summary>
public static class ExpressionSourceSerializer
{
    public static string Serialize(ExpressionNode expression)
    {
        ArgumentNullException.ThrowIfNull(expression);
        return expression switch
        {
            NumericValueExpression value => SerializeValue(value.Value),
            LiteralExpression literal when literal.LiteralKind is LiteralKind.Integer or LiteralKind.Decimal or LiteralKind.Boolean => literal.Value,
            LiteralExpression literal when literal.LiteralKind == LiteralKind.Text => throw new NotSupportedException("Text expressions are not mathematical source."),
            NamedConstantExpression constant => constant.Name,
            SymbolExpression symbol => symbol.Name,
            UnaryExpression unary => $"({unary.Operator}{SerializeOperand(unary.Operand)})",
            BinaryExpression binary => $"({SerializePowerBase(binary)}{binary.Operator}{SerializeOperand(binary.Right)})",
            FunctionExpression function => $"{function.Name}({string.Join(",", function.Arguments.Select(Serialize))})",
            CompositeExpression composite => string.Join(",", composite.Members.Select(Serialize)),
            BoundExpression { BinderKind: "summation" or "product" or "integral" } bound => bound.Lower is null
                ? $"{bound.BinderKind}({Serialize(bound.Body)},{bound.BinderName})"
                : $"{bound.BinderKind}({Serialize(bound.Body)},{bound.BinderName},{Serialize(bound.Lower)},{Serialize(bound.Upper!)})",
            BoundExpression bound => throw new NotSupportedException($"Bound expression '{bound.BinderKind}' requires a scoped source form."),
            MatrixExpression matrix => $"matrix({string.Join(",", Enumerable.Range(0, matrix.Rows).Select(row => $"row({string.Join(",", Enumerable.Range(0, matrix.Columns).Select(column => Serialize(matrix[row, column])))})"))})",
            PiecewiseExpression piecewise => $"piecewise({string.Join(",", piecewise.Branches.SelectMany(branch => new[] { Serialize(branch.Condition), Serialize(branch.Value) }))}{(piecewise.Otherwise is null ? "" : $",{Serialize(piecewise.Otherwise)}")})",
            VoltaMathEngine.Substrate.ExtensionExpression extension => $"extension({Quote(extension.FamilyId)},{extension.SchemaVersion.ToString(CultureInfo.InvariantCulture)},{Quote(extension.Payload)}{string.Concat(extension.Children.Select(child => "," + Serialize(child)))})",
            _ => throw new NotSupportedException($"Expression node '{expression.GetType().Name}' cannot be serialized.")
        };
    }

    private static string Quote(string text) => "\"" + text.Replace("\\", "\\\\").Replace("\"", "\\\"") + "\"";

    private static string SerializePowerBase(BinaryExpression binary) => SerializeOperand(binary.Left);

    /// <summary>
    /// Operands that carry their own operator (a rational quotient, a negative number) are bracketed so the
    /// surrounding operator cannot rebind them: (13/3)^2 must not read back as 13/(3^2).
    /// </summary>
    private static string SerializeOperand(ExpressionNode operand)
    {
        var serialized = Serialize(operand);
        return operand is NumericValueExpression { Value.Kind: NumericKind.Rational } || IsNegativeNumeric(operand)
            ? $"({serialized})"
            : serialized;
    }

    private static bool IsNegativeNumeric(ExpressionNode expression) => expression switch
    {
        LiteralExpression { LiteralKind: LiteralKind.Integer or LiteralKind.Decimal, Value: var value } => value.StartsWith("-", StringComparison.Ordinal),
        NumericValueExpression { Value.Kind: NumericKind.Integer, Value.IntegerValue: var value } => value.Sign < 0,
        NumericValueExpression { Value.Kind: NumericKind.Rational, Value.RationalValue.Numerator: var numerator } => numerator.Sign < 0,
        NumericValueExpression { Value.Kind: NumericKind.Approximate, Value.ApproximateValue: var value } => value < 0,
        _ => false
    };

    private static string SerializeValue(NumericValue value) => value.Kind switch
    {
        NumericKind.Integer => value.IntegerValue.ToString(CultureInfo.InvariantCulture),
        NumericKind.Rational => $"{value.RationalValue.Numerator.ToString(CultureInfo.InvariantCulture)}/{value.RationalValue.Denominator.ToString(CultureInfo.InvariantCulture)}",
        NumericKind.Approximate => value.ApproximateValue.ToString("G17", CultureInfo.InvariantCulture),
        NumericKind.Complex => throw new NotSupportedException("Complex values require a source-compatible expression form."),
        _ => throw new ArgumentOutOfRangeException(nameof(value))
    };
}
