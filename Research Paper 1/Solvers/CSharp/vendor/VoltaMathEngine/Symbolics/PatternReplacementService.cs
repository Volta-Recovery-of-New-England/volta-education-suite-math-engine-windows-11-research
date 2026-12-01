using System.Collections.Immutable;
using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Symbolics;

public abstract record ExpressionPattern
{
    public static WildcardPattern Wildcard(string name, ExpressionNodeKind? kind = null, Func<ExpressionNode, bool>? predicate = null) => new(name, kind, predicate);
    public static ExactPattern Exact(ExpressionNode node) => new(node);
    public static BinaryPattern Binary(string operatorToken, ExpressionPattern left, ExpressionPattern right) => new(operatorToken, left, right);
    public static UnaryPattern Unary(string operatorToken, ExpressionPattern operand) => new(operatorToken, operand);
    public static FunctionPattern Function(string name, params ExpressionPattern[] arguments) => new(name, arguments);
}

public sealed record WildcardPattern(string Name, ExpressionNodeKind? Kind = null, Func<ExpressionNode, bool>? Predicate = null) : ExpressionPattern;
public sealed record ExactPattern(ExpressionNode Node) : ExpressionPattern;
public sealed record BinaryPattern(string Operator, ExpressionPattern Left, ExpressionPattern Right) : ExpressionPattern;
public sealed record UnaryPattern(string Operator, ExpressionPattern Operand) : ExpressionPattern;
public sealed record FunctionPattern(string Name, IReadOnlyList<ExpressionPattern> Arguments) : ExpressionPattern;
public sealed record PatternReplacementResult(ExpressionNode Expression, int Replacements, bool BudgetExhausted, string? Diagnostic = null);

public static class PatternReplacementService
{
    public static bool TryMatch(ExpressionNode expression, ExpressionPattern pattern, out IReadOnlyDictionary<string, ExpressionNode> bindings)
    {
        var mutable = new Dictionary<string, ExpressionNode>(StringComparer.OrdinalIgnoreCase);
        var matched = Match(expression, pattern, mutable);
        bindings = mutable;
        return matched;
    }

    public static PatternReplacementResult Replace(ExpressionNode expression, ExpressionPattern pattern, Func<IReadOnlyDictionary<string, ExpressionNode>, ExpressionNode> replacement, int budget = 100)
    {
        ArgumentNullException.ThrowIfNull(expression);
        ArgumentNullException.ThrowIfNull(pattern);
        ArgumentNullException.ThrowIfNull(replacement);
        if (budget < 0) throw new ArgumentOutOfRangeException(nameof(budget));
        var remaining = budget;
        var replacements = 0;
        var result = ReplaceNode(expression);
        return new(result, replacements, remaining == 0 && replacements > 0);

        ExpressionNode ReplaceNode(ExpressionNode node)
        {
            if (TryMatch(node, pattern, out var bindings))
            {
                if (remaining == 0) return node;
                remaining--;
                replacements++;
                return replacement(bindings);
            }
            if (node.Children.IsDefaultOrEmpty) return node;
            return SymbolicTraversal.Rebuild(node, node.Children.Select(ReplaceNode).ToImmutableArray());
        }
    }

    private static bool Match(ExpressionNode expression, ExpressionPattern pattern, Dictionary<string, ExpressionNode> bindings)
    {
        switch (pattern)
        {
            case WildcardPattern wildcard:
                if ((wildcard.Kind is not null && expression.Kind != wildcard.Kind) || (wildcard.Predicate is not null && !wildcard.Predicate(expression))) return false;
                if (bindings.TryGetValue(wildcard.Name, out var existing)) return existing.Equals(expression);
                bindings[wildcard.Name] = expression;
                return true;
            case ExactPattern exact: return exact.Node.Equals(expression);
            case BinaryPattern binary:
                return expression is BinaryExpression candidateBinary && candidateBinary.Operator == binary.Operator && Match(candidateBinary.Left, binary.Left, bindings) && Match(candidateBinary.Right, binary.Right, bindings);
            case UnaryPattern unary:
                return expression is UnaryExpression candidateUnary && candidateUnary.Operator == unary.Operator && Match(candidateUnary.Operand, unary.Operand, bindings);
            case FunctionPattern function:
                return expression is FunctionExpression candidateFunction && candidateFunction.Name.Equals(function.Name, StringComparison.OrdinalIgnoreCase) && candidateFunction.Arguments.Length == function.Arguments.Count && candidateFunction.Arguments.Zip(function.Arguments).All(pair => Match(pair.First, pair.Second, bindings));
            default: return false;
        }
    }
}
