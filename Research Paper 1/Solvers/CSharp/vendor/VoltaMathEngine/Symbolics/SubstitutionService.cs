using System.Collections.Immutable;
using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Symbolics;

public enum SubstitutionMode { Simultaneous, Sequential }
public sealed record SubstitutionResult(ExpressionNode? Expression, string? Diagnostic = null)
{
    public bool IsSuccess => Diagnostic is null;
}

public static class SubstitutionService
{
    public static SubstitutionResult Apply(ExpressionNode expression, IEnumerable<KeyValuePair<string, ExpressionNode>> mappings, SubstitutionMode mode = SubstitutionMode.Simultaneous)
    {
        ArgumentNullException.ThrowIfNull(expression);
        ArgumentNullException.ThrowIfNull(mappings);
        var entries = mappings.ToArray();
        try
        {
            var validated = Validate(entries);
            return mode == SubstitutionMode.Simultaneous
                ? new(SubstituteBound(expression, validated, new HashSet<string>(StringComparer.OrdinalIgnoreCase)))
                : ApplySequential(expression, validated);
        }
        catch (ArgumentException error) { return new(null, error.Message); }
    }

    private static SubstitutionResult ApplySequential(ExpressionNode expression, IReadOnlyList<KeyValuePair<string, ExpressionNode>> mappings)
    {
        var current = expression;
        foreach (var mapping in mappings) current = SubstituteBound(current, new[] { mapping }, new HashSet<string>(StringComparer.OrdinalIgnoreCase));
        return new(current);
    }

    private static IReadOnlyList<KeyValuePair<string, ExpressionNode>> Validate(IReadOnlyList<KeyValuePair<string, ExpressionNode>> mappings)
    {
        var seen = new HashSet<string>(StringComparer.OrdinalIgnoreCase);
        foreach (var (name, replacement) in mappings)
        {
            _ = new SymbolExpression(name);
            if (!seen.Add(name)) throw new ArgumentException($"Duplicate substitution target '{name}'.");
            ArgumentNullException.ThrowIfNull(replacement);
            if (replacement is SymbolExpression symbol && symbol.Name.Equals(name, StringComparison.OrdinalIgnoreCase)) throw new ArgumentException($"Self-substitution for '{name}' is ambiguous.");
        }
        return mappings;
    }

    private static ExpressionNode SubstituteBound(ExpressionNode node, IReadOnlyList<KeyValuePair<string, ExpressionNode>> mappings, HashSet<string> bound)
    {
        if (node is SymbolExpression symbol)
        {
            if (bound.Contains(symbol.Name)) return symbol;
            return mappings.FirstOrDefault(mapping => mapping.Key.Equals(symbol.Name, StringComparison.OrdinalIgnoreCase)).Value ?? symbol;
        }
        if (node is BoundExpression binder)
        {
            var binderName = binder.BinderName;
            var body = binder.Body;
            if (mappings.Any(mapping => FreeSymbols(mapping.Value).Contains(binderName)))
            {
                binderName = FreshName(body, binderName, mappings, bound);
                body = SymbolicTraversal.RenameFree(body, binder.BinderName, binderName);
            }
            var nestedBound = new HashSet<string>(bound, StringComparer.OrdinalIgnoreCase) { binderName };
            return new BoundExpression(binder.BinderKind, binderName, SubstituteBound(body, mappings, nestedBound),
                binder.Lower is null ? null : SubstituteBound(binder.Lower, mappings, bound),
                binder.Upper is null ? null : SubstituteBound(binder.Upper, mappings, bound));
        }
        if (node is FunctionExpression { Arguments.Length: >= 2 } call && call.Name.ToLowerInvariant() is "diff" or "partial" or "limit"
            && call.Arguments[1] is SymbolExpression variable && !bound.Contains(variable.Name)
            && mappings.Any(mapping => mapping.Key.Equals(variable.Name, StringComparison.OrdinalIgnoreCase)))
            throw new ArgumentException($"The variable '{variable.Name}' of {call.Name} cannot be substituted; evaluate the {call.Name} at a point instead.");
        if (node.Children.IsDefaultOrEmpty) return node;
        return SymbolicTraversal.Rebuild(node, node.Children.Select(child => SubstituteBound(child, mappings, bound)).ToImmutableArray());
    }

    private static HashSet<string> FreeSymbols(ExpressionNode expression)
    {
        var symbols = new HashSet<string>(StringComparer.OrdinalIgnoreCase);
        void Walk(ExpressionNode node, HashSet<string> bound)
        {
            if (node is SymbolExpression symbol && !bound.Contains(symbol.Name)) symbols.Add(symbol.Name);
            else if (node is BoundExpression binder) { var nested = new HashSet<string>(bound, StringComparer.OrdinalIgnoreCase) { binder.BinderName }; Walk(binder.Body, nested); if (binder.Lower is not null) { Walk(binder.Lower, bound); Walk(binder.Upper!, bound); } }
            else foreach (var child in node.Children) Walk(child, bound);
        }
        Walk(expression, new(StringComparer.OrdinalIgnoreCase));
        return symbols;
    }

    private static string FreshName(ExpressionNode body, string name, IReadOnlyList<KeyValuePair<string, ExpressionNode>> mappings, IReadOnlySet<string> enclosingBinders)
    {
        var used = new HashSet<string>(enclosingBinders, StringComparer.OrdinalIgnoreCase);
        foreach (var node in body.TraversePreOrder())
        {
            if (node is SymbolExpression symbol) used.Add(symbol.Name);
            if (node is BoundExpression binder) used.Add(binder.BinderName);
        }
        foreach (var (target, replacement) in mappings)
        {
            used.Add(target);
            used.UnionWith(FreeSymbols(replacement));
        }
        var index = 1;
        var candidate = $"{name}_{index}";
        while (used.Contains(candidate)) candidate = $"{name}_{++index}";
        return candidate;
    }
}
