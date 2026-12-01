using System.Numerics;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Symbolics;

public enum ConditionTruthValue { True, False, Unknown }

public sealed record ConditionSimplification(ExpressionNode Expression, ConditionTruthValue Truth, bool IsContradiction)
{
    public bool IsKnown => Truth != ConditionTruthValue.Unknown;
}

/// <summary>Small deterministic condition engine for assumptions and piecewise branches.</summary>
public static class BooleanConditionService
{
    public static ConditionSimplification Simplify(ExpressionNode expression, AssumptionContext? assumptions = null)
    {
        ArgumentNullException.ThrowIfNull(expression);
        assumptions ??= AssumptionContext.Empty;
        var simplified = SimplifyNode(expression, assumptions);
        var truth = Truth(simplified, assumptions);
        return new(simplified, truth, truth == ConditionTruthValue.False);
    }

    public static bool IsContradictory(IEnumerable<ExpressionNode> conditions, AssumptionContext? assumptions = null)
    {
        ArgumentNullException.ThrowIfNull(conditions);
        assumptions ??= AssumptionContext.Empty;
        var seen = new Dictionary<string, bool>(StringComparer.Ordinal);
        var bounds = new List<(string Symbol, string Operator, Rational Value)>();
        foreach (var condition in conditions)
        {
            var result = Simplify(condition, assumptions);
            if (result.IsContradiction) return true;
            if (TryBound(result.Expression, out var bound))
            {
                if (bounds.Any(existing => Contradict(existing, bound))) return true;
                bounds.Add(bound);
            }
            if (result.Truth == ConditionTruthValue.Unknown && TryAtomic(result.Expression, out var key, out var positive))
            {
                if (seen.TryGetValue(key, out var prior) && prior != positive) return true;
                seen[key] = positive;
            }
        }
        return false;
    }

    public static ConditionTruthValue Truth(ExpressionNode expression, AssumptionContext? assumptions = null)
    {
        assumptions ??= AssumptionContext.Empty;
        if (expression is LiteralExpression { LiteralKind: LiteralKind.Boolean, Value: var value }) return bool.Parse(value) ? ConditionTruthValue.True : ConditionTruthValue.False;
        if (expression is UnaryExpression { Operator: "!" or "not", Operand: var operand }) return Negate(Truth(operand, assumptions));
        if (expression is BinaryExpression logicalAnd && logicalAnd.Operator is ("and" or "&&")) return And(Truth(logicalAnd.Left, assumptions), Truth(logicalAnd.Right, assumptions));
        if (expression is BinaryExpression logicalOr && logicalOr.Operator is ("or" or "||")) return Or(Truth(logicalOr.Left, assumptions), Truth(logicalOr.Right, assumptions));
        if (expression is BinaryExpression { Operator: "==" or "!=" or "<" or "<=" or ">" or ">=", Left: var left, Right: var right } comparison)
        {
            if (TryRational(left, out var a) && TryRational(right, out var b))
            {
                var result = comparison.Operator switch { "==" => a == b, "!=" => a != b, "<" => a < b, "<=" => a <= b, ">" => a > b, ">=" => a >= b, _ => false };
                return result ? ConditionTruthValue.True : ConditionTruthValue.False;
            }
            if (left.Equals(right)) return comparison.Operator is "==" or "<=" or ">=" ? ConditionTruthValue.True : ConditionTruthValue.False;
            if (left is SymbolExpression symbol && TryRational(right, out var number))
            {
                if (number == Rational.Zero && assumptions.Has(symbol.Name, AssumptionPredicateKind.Positive)) return comparison.Operator switch { ">" or ">=" or "!=" => ConditionTruthValue.True, "<" or "==" => ConditionTruthValue.False, _ => ConditionTruthValue.Unknown };
                if (number == Rational.Zero && assumptions.Has(symbol.Name, AssumptionPredicateKind.Negative)) return comparison.Operator switch { "<" or "<=" or "!=" => ConditionTruthValue.True, ">" or "==" => ConditionTruthValue.False, _ => ConditionTruthValue.Unknown };
            }
        }
        return ConditionTruthValue.Unknown;
    }

    private static ExpressionNode SimplifyNode(ExpressionNode expression, AssumptionContext assumptions)
    {
        if (expression is UnaryExpression { Operator: "!" or "not", Operand: var operand })
        {
            var child = SimplifyNode(operand, assumptions); return Truth(child, assumptions) switch { ConditionTruthValue.True => LiteralExpression.Boolean(false), ConditionTruthValue.False => LiteralExpression.Boolean(true), _ => new UnaryExpression("!", child) };
        }
        if (expression is BinaryExpression binary && binary.Operator is "and" or "&&" or "or" or "||")
        {
            var left = SimplifyNode(binary.Left, assumptions); var right = SimplifyNode(binary.Right, assumptions);
            if (left.Equals(right) && binary.Operator is "and" or "&&") return left;
            var leftTruth = Truth(left, assumptions); var rightTruth = Truth(right, assumptions);
            if (binary.Operator is "and" or "&&") return leftTruth == ConditionTruthValue.False || rightTruth == ConditionTruthValue.False ? LiteralExpression.Boolean(false) : leftTruth == ConditionTruthValue.True ? right : rightTruth == ConditionTruthValue.True ? left : CanonicalLogical(binary.Operator, left, right);
            return leftTruth == ConditionTruthValue.True || rightTruth == ConditionTruthValue.True ? LiteralExpression.Boolean(true) : leftTruth == ConditionTruthValue.False ? right : rightTruth == ConditionTruthValue.False ? left : CanonicalLogical(binary.Operator, left, right);
        }
        if (expression is BinaryExpression comparison && comparison.Operator is "==" or "!=" or "<" or "<=" or ">" or ">=")
        {
            var normalized = comparison.Operator is "==" or "!=" && string.CompareOrdinal(comparison.Left.CanonicalForm, comparison.Right.CanonicalForm) > 0
                ? new BinaryExpression(comparison.Operator, comparison.Right, comparison.Left)
                : comparison;
            var result = Truth(normalized, assumptions); return result == ConditionTruthValue.Unknown ? normalized : LiteralExpression.Boolean(result == ConditionTruthValue.True);
        }
        return expression;
    }

    private static ExpressionNode CanonicalLogical(string op, ExpressionNode left, ExpressionNode right) => string.CompareOrdinal(left.CanonicalForm, right.CanonicalForm) <= 0 ? new BinaryExpression(op, left, right) : new BinaryExpression(op, right, left);
    private static ConditionTruthValue Negate(ConditionTruthValue value) => value switch { ConditionTruthValue.True => ConditionTruthValue.False, ConditionTruthValue.False => ConditionTruthValue.True, _ => ConditionTruthValue.Unknown };
    private static ConditionTruthValue And(ConditionTruthValue a, ConditionTruthValue b) => a == ConditionTruthValue.False || b == ConditionTruthValue.False ? ConditionTruthValue.False : a == ConditionTruthValue.True && b == ConditionTruthValue.True ? ConditionTruthValue.True : ConditionTruthValue.Unknown;
    private static ConditionTruthValue Or(ConditionTruthValue a, ConditionTruthValue b) => a == ConditionTruthValue.True || b == ConditionTruthValue.True ? ConditionTruthValue.True : a == ConditionTruthValue.False && b == ConditionTruthValue.False ? ConditionTruthValue.False : ConditionTruthValue.Unknown;
    private static bool TryAtomic(ExpressionNode expression, out string key, out bool positive)
    {
        if (expression is UnaryExpression { Operator: "!" or "not", Operand: var operand } && TryAtomic(operand, out key, out var child)) { positive = !child; return true; }
        if (expression is BinaryExpression atomic && atomic.Operator is ("==" or "!=")) { key = $"{atomic.Left.CanonicalForm}={atomic.Right.CanonicalForm}"; positive = atomic.Operator == "=="; return true; }
        key = ""; positive = false; return false;
    }
    private static bool TryBound(ExpressionNode expression, out (string Symbol, string Operator, Rational Value) bound)
    {
        if (expression is BinaryExpression comparison && comparison.Operator is ("==" or "!=" or "<" or "<=" or ">" or ">=") && comparison.Left is SymbolExpression leftSymbol && TryRational(comparison.Right, out var rightValue))
        { bound = (leftSymbol.Name, comparison.Operator, rightValue); return true; }
        if (expression is BinaryExpression reversed && reversed.Operator is ("==" or "!=" or "<" or "<=" or ">" or ">=") && reversed.Right is SymbolExpression rightSymbol && TryRational(reversed.Left, out var leftValue))
        { bound = (rightSymbol.Name, Reverse(reversed.Operator), leftValue); return true; }
        bound = default; return false;
    }
    private static string Reverse(string op) => op switch { "<" => ">", "<=" => ">=", ">" => "<", ">=" => "<=", _ => op };
    private static bool Contradict((string Symbol, string Operator, Rational Value) left, (string Symbol, string Operator, Rational Value) right)
    {
        if (!left.Symbol.Equals(right.Symbol, StringComparison.OrdinalIgnoreCase)) return false;
        if (left.Operator == "==") return right.Operator switch { "==" => left.Value != right.Value, "!=" => left.Value == right.Value, "<" => !(left.Value < right.Value), "<=" => !(left.Value <= right.Value), ">" => !(left.Value > right.Value), ">=" => !(left.Value >= right.Value), _ => false };
        if (right.Operator == "==") return Contradict(right, left);
        if (left.Operator == "!=" && right.Operator == "!=") return false;
        if (left.Operator == "!=" || right.Operator == "!=") return false;
        return (left.Operator, right.Operator) switch
        {
            ("<", ">=") or (">=", "<") => left.Operator == "<" ? right.Value >= left.Value : left.Value >= right.Value,
            ("<=", ">") or (">", "<=") => left.Operator == "<=" ? right.Value >= left.Value : left.Value >= right.Value,
            ("<", ">") or (">", "<") => left.Operator == "<" ? right.Value >= left.Value : left.Value >= right.Value,
            ("<=", ">=") or (">=", "<=") => left.Operator == "<=" ? right.Value > left.Value : left.Value > right.Value,
            _ => false
        };
    }
    private static bool TryRational(ExpressionNode expression, out Rational value)
    {
        if (expression is LiteralExpression { LiteralKind: LiteralKind.Integer, Value: var text } && BigInteger.TryParse(text, out var parsedInteger)) { value = new Rational(parsedInteger, BigInteger.One); return true; }
        if (expression is NumericValueExpression { Value: { Kind: NumericKind.Integer, IntegerValue: var numericInteger } }) { value = new Rational(numericInteger, BigInteger.One); return true; }
        if (expression is NumericValueExpression { Value: { Kind: NumericKind.Rational, RationalValue: var rationalValue } }) { value = rationalValue; return true; }
        value = default; return false;
    }
}
