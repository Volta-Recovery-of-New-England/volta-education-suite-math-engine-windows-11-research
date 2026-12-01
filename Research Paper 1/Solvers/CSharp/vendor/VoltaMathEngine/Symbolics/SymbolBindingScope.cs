using System.Collections.Immutable;
using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Symbolics;

/// <summary>Immutable lexical bindings for temporary mathematical evaluation scopes.</summary>
public sealed class SymbolBindingScope
{
    private readonly ImmutableDictionary<string, ExpressionNode> _bindings;

    private SymbolBindingScope(SymbolBindingScope? parent, ImmutableDictionary<string, ExpressionNode> bindings)
        => (Parent, _bindings) = (parent, bindings);

    public static SymbolBindingScope Empty { get; } = new(null, ImmutableDictionary.Create<string, ExpressionNode>(StringComparer.OrdinalIgnoreCase));
    public SymbolBindingScope? Parent { get; }
    public IReadOnlyDictionary<string, ExpressionNode> Bindings => _bindings;

    public SymbolBindingScope CreateChild(IEnumerable<KeyValuePair<string, ExpressionNode>> bindings)
    {
        ArgumentNullException.ThrowIfNull(bindings);
        var child = ImmutableDictionary.CreateBuilder<string, ExpressionNode>(StringComparer.OrdinalIgnoreCase);
        foreach (var (name, expression) in bindings)
        {
            _ = new SymbolExpression(name);
            child[name] = expression ?? throw new ArgumentNullException(nameof(bindings));
        }
        return new(this, child.ToImmutable());
    }

    public bool TryResolve(string name, out ExpressionNode? expression)
    {
        _ = new SymbolExpression(name);
        if (_bindings.TryGetValue(name, out expression)) return true;
        return Parent is not null && Parent.TryResolve(name, out expression);
    }
}
