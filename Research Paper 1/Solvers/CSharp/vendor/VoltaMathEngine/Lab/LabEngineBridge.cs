using System.Globalization;
using System.Numerics;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Parsing;
using VoltaMathEngine.Ui;

namespace VoltaMathEngine.Lab;

/// <summary>
/// The only way the lab's analysis, experiment and exercise features get a number or a rewritten expression.
/// Every value comes from the engine's evaluator, and nothing here computes mathematics itself.
/// </summary>
public static class LabEngineBridge
{
    private static readonly NumericalEvaluator Evaluator = new();

    public static ExpressionNode? Parse(string? text)
    {
        if (string.IsNullOrWhiteSpace(text)) return null;
        var normalized = MathInputNormalization.Normalize(text).NormalizedText;
        var parse = new MathExpressionParser().Parse(normalized);
        return parse.IsSuccess ? parse.Expression : null;
    }

    /// <summary>The variables an expression needs a value for, in order of first appearance. Named constants are not variables.</summary>
    public static IReadOnlyList<string> FreeVariables(ExpressionNode expression)
    {
        ArgumentNullException.ThrowIfNull(expression);
        var names = new List<string>();
        foreach (var node in expression.TraversePreOrder())
        {
            if (node is SymbolExpression symbol && !IsKnownConstant(symbol.Name) && !names.Contains(symbol.Name, StringComparer.Ordinal)) names.Add(symbol.Name);
        }

        return names;
    }

    public static bool IsKnownConstant(string name) => name.Equals("pi", StringComparison.OrdinalIgnoreCase) || name.Equals("e", StringComparison.Ordinal) || name.Equals("i", StringComparison.Ordinal) || IsInfinity(name);

    /// <summary>The names the engine reads as infinity. They are not variables and they are not ordinary numbers.</summary>
    public static bool IsInfinity(string name) => name.ToLowerInvariant() is "inf" or "infinity" or "oo" or "∞";

    /// <summary>Replaces symbols by the given values. Returns null if the expression holds a node kind this cannot rebuild.</summary>
    public static ExpressionNode? Substitute(ExpressionNode expression, IReadOnlyDictionary<string, double> values)
    {
        ArgumentNullException.ThrowIfNull(expression);
        ArgumentNullException.ThrowIfNull(values);
        return expression switch
        {
            SymbolExpression symbol when values.TryGetValue(symbol.Name, out var value) => Number(value),
            SymbolExpression or LiteralExpression or NumericValueExpression or NamedConstantExpression => expression,
            UnaryExpression unary => Substitute(unary.Operand, values) is { } operand ? new UnaryExpression(unary.Operator, operand) : null,
            BinaryExpression binary => Substitute(binary.Left, values) is { } left && Substitute(binary.Right, values) is { } right ? new BinaryExpression(binary.Operator, left, right) : null,
            FunctionExpression function => SubstituteAll(function.Arguments, values) is { } arguments ? new FunctionExpression(function.Name, arguments) : null,
            _ => FreeVariables(expression).Count == 0 ? expression : null
        };
    }

    private static List<ExpressionNode>? SubstituteAll(IEnumerable<ExpressionNode> nodes, IReadOnlyDictionary<string, double> values)
    {
        var result = new List<ExpressionNode>();
        foreach (var node in nodes)
        {
            if (Substitute(node, values) is not { } replaced) return null;
            result.Add(replaced);
        }

        return result;
    }

    private static ExpressionNode Number(double value)
    {
        if (value == Math.Floor(value) && Math.Abs(value) < 1e15)
        {
            var integer = LiteralExpression.Integer(new BigInteger(value));
            return value < 0 ? new UnaryExpression("-", LiteralExpression.Integer(new BigInteger(-value))) : integer;
        }

        var text = Math.Abs(value).ToString("R", CultureInfo.InvariantCulture);
        var literal = decimal.TryParse(text, NumberStyles.Float, CultureInfo.InvariantCulture, out var exact) ? LiteralExpression.Decimal(exact) : LiteralExpression.Decimal(0m);
        return value < 0 ? new UnaryExpression("-", literal) : literal;
    }

    /// <summary>The engine's numeric value for an expression with no free variables, or null when it has none.</summary>
    public static double? Evaluate(ExpressionNode expression)
    {
        ArgumentNullException.ThrowIfNull(expression);
        if (expression is NumericValueExpression held) return double.IsFinite(held.Value.ToDouble()) ? held.Value.ToDouble() : null;
        try
        {
            var result = Evaluator.Evaluate(expression);
            if (!result.IsSuccess || result.Value is not { } value) return null;
            var number = value.ToDouble();
            return double.IsFinite(number) ? number : null;
        }
        catch (Exception exception) when (exception is ArgumentException or InvalidOperationException or NotSupportedException or OverflowException or DivideByZeroException)
        {
            return null;
        }
    }

    public static double? Evaluate(ExpressionNode expression, IReadOnlyDictionary<string, double> values)
        => Substitute(expression, values) is { } bound ? Evaluate(bound) : null;

    /// <summary>Renames symbols everywhere they appear. Returns null if the expression holds a node kind this cannot rebuild.</summary>
    public static ExpressionNode? Rename(ExpressionNode expression, IReadOnlyDictionary<string, string> names)
    {
        ArgumentNullException.ThrowIfNull(expression);
        ArgumentNullException.ThrowIfNull(names);
        return expression switch
        {
            SymbolExpression symbol when names.TryGetValue(symbol.Name, out var renamed) => new SymbolExpression(renamed),
            SymbolExpression or LiteralExpression or NumericValueExpression or NamedConstantExpression => expression,
            UnaryExpression unary => Rename(unary.Operand, names) is { } operand ? new UnaryExpression(unary.Operator, operand) : null,
            BinaryExpression binary => Rename(binary.Left, names) is { } left && Rename(binary.Right, names) is { } right ? new BinaryExpression(binary.Operator, left, right) : null,
            FunctionExpression function => RenameAll(function.Arguments, names) is { } arguments ? new FunctionExpression(function.Name, arguments) : null,
            _ => FreeVariables(expression).Count == 0 ? expression : null
        };
    }

    private static List<ExpressionNode>? RenameAll(IEnumerable<ExpressionNode> nodes, IReadOnlyDictionary<string, string> names)
    {
        var result = new List<ExpressionNode>();
        foreach (var node in nodes)
        {
            if (Rename(node, names) is not { } replaced) return null;
            result.Add(replaced);
        }

        return result;
    }
}
