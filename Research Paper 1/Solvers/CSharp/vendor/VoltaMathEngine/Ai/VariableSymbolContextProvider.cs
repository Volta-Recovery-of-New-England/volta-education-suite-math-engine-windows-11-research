using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Ai;

public sealed record SymbolBinding(
    string Name,
    string Scope,
    string Identity,
    string? Value,
    IReadOnlyDictionary<string, string> Assumptions)
{
    public SymbolBinding Validate()
    {
        if (string.IsNullOrWhiteSpace(Name) || string.IsNullOrWhiteSpace(Scope) || string.IsNullOrWhiteSpace(Identity))
        {
            throw new ArgumentException("A symbol binding requires a name, scope, and identity.");
        }

        return this;
    }
}

public sealed record VariableSymbolContextRequest(
    ExpressionNode Expression,
    IReadOnlyList<SymbolBinding> Bindings,
    IReadOnlyDictionary<string, string> Assumptions,
    string ActiveScope = "local",
    int MaxSymbols = 64,
    int MaxTokenCost = 2048)
{
    public VariableSymbolContextRequest Validate()
    {
        if (Expression is null || string.IsNullOrWhiteSpace(ActiveScope) || MaxSymbols <= 0 || MaxTokenCost <= 0)
        {
            throw new ArgumentException("Variable and symbol context request is invalid.");
        }

        foreach (var binding in Bindings) binding.Validate();
        return this;
    }
}

public sealed class VariableSymbolContextProvider
{
    public IReadOnlyList<ContextItem> Build(VariableSymbolContextRequest request)
    {
        request.Validate();
        var names = request.Expression.TraversePreOrder()
            .OfType<SymbolExpression>()
            .Select(symbol => symbol.Name)
            .Distinct(StringComparer.Ordinal)
            .OrderBy(name => name, StringComparer.Ordinal)
            .Take(request.MaxSymbols);
        var bindings = request.Bindings.GroupBy(binding => binding.Name, StringComparer.Ordinal)
            .ToDictionary(group => group.Key, group => group.ToArray(), StringComparer.Ordinal);
        var result = new List<ContextItem>();
        var totalCost = 0;
        foreach (var name in names)
        {
            var binding = Resolve(bindings.GetValueOrDefault(name) ?? [], request.ActiveScope);
            var item = CreateItem(name, binding, request.Assumptions);
            if (totalCost + item.TokenCost > request.MaxTokenCost) break;
            result.Add(item);
            totalCost += item.TokenCost;
        }

        return result;
    }

    private static SymbolBinding? Resolve(IReadOnlyList<SymbolBinding> candidates, string activeScope) =>
        candidates.FirstOrDefault(binding => binding.Scope.Equals(activeScope, StringComparison.Ordinal))
        ?? candidates.FirstOrDefault(binding => binding.Scope.Equals("global", StringComparison.Ordinal));

    private static ContextItem CreateItem(string name, SymbolBinding? binding, IReadOnlyDictionary<string, string> requestAssumptions)
    {
        var mergedAssumptions = new SortedDictionary<string, string>(StringComparer.Ordinal);
        foreach (var assumption in requestAssumptions) mergedAssumptions[assumption.Key] = assumption.Value;
        if (binding is not null)
        {
            foreach (var assumption in binding.Assumptions) mergedAssumptions[assumption.Key] = assumption.Value;
        }

        var state = binding?.Value is null ? "unresolved" : "bound";
        var scope = binding?.Scope ?? "unknown";
        var identity = binding?.Identity ?? "unknown";
        var value = binding?.Value ?? "unknown";
        var assumptions = mergedAssumptions.Count == 0 ? "none" : string.Join(", ", mergedAssumptions.Select(pair => $"{pair.Key}={pair.Value}"));
        var content = $"symbol={name}; state={state}; value={value}; scope={scope}; identity={identity}; assumptions={assumptions}";
        var verification = binding?.Value is null ? ContextVerification.Unknown : ContextVerification.Verified;
        return new ContextItem(ContextItemType.Expression, content, "math-engine:symbol-context", 70, 1, verification, Math.Max(1, (content.Length + 3) / 4));
    }
}
