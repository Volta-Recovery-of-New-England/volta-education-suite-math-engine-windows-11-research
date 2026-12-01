using System.Collections.Immutable;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Symbolics;

public enum SymbolEntryKind { Variable, Constant, Function, MathematicalObject }

public sealed record SymbolEntry(
    string Name,
    SymbolEntryKind Kind,
    ExpressionNode? Definition,
    NumericValue? Value,
    string Provenance,
    IReadOnlySet<string> Dependencies,
    IReadOnlyList<string>? Parameters = null)
{
    public SymbolEntry Validate()
    {
        _ = new SymbolExpression(Name);
        if (!Enum.IsDefined(Kind)) throw new ArgumentOutOfRangeException(nameof(Kind));
        if (Definition is null == (Value is null)) throw new ArgumentException("A symbol entry requires exactly one definition or value.");
        if (string.IsNullOrWhiteSpace(Provenance)) throw new ArgumentException("Symbol provenance is required.", nameof(Provenance));
        ArgumentNullException.ThrowIfNull(Dependencies);
        var dependencies = Dependencies.Select(dependency => new SymbolExpression(dependency).Name).ToImmutableHashSet(StringComparer.OrdinalIgnoreCase);
        if (dependencies.Contains(Name, StringComparer.OrdinalIgnoreCase))
            throw new ArgumentException("A symbol cannot depend on itself.", nameof(Dependencies));
        var parameters = (Parameters ?? []).Select(parameter => new SymbolExpression(parameter).Name).ToArray();
        if (Kind == SymbolEntryKind.Function && parameters.Length > 0 && parameters.Distinct(StringComparer.OrdinalIgnoreCase).Count() != parameters.Length)
            throw new ArgumentException("Function parameters must be unique.", nameof(Parameters));
        if (Kind != SymbolEntryKind.Function && parameters.Length > 0)
            throw new ArgumentException("Only function entries can declare parameters.", nameof(Parameters));
        var parameterSet = parameters.ToHashSet(StringComparer.OrdinalIgnoreCase);
        if (parameterSet.Any(dependencies.Contains))
            throw new ArgumentException("A function parameter cannot be listed as an external dependency.", nameof(Dependencies));
        return this with { Dependencies = dependencies, Parameters = parameters };
    }
}

public sealed class SymbolTable
{
    private static readonly ImmutableHashSet<string> ProtectedNames = ImmutableHashSet.Create(StringComparer.OrdinalIgnoreCase,
        "pi", "e", "sin", "cos", "tan", "asin", "acos", "atan", "log", "sqrt",
        "ln", "exp", "abs", "log2", "log10", "floor", "ceil", "round", "sign", "min", "max", "expand", "factor", "simplify",
        "summation", "product", "integral", "limit", "diff", "partial", "matrix", "row", "vector", "determinant", "piecewise");
    private readonly Dictionary<string, SymbolEntry> _entries = new(StringComparer.OrdinalIgnoreCase);
    private readonly object _gate = new();

    public IReadOnlyList<SymbolEntry> Entries
    {
        get
        {
            lock (_gate) return _entries.Values.OrderBy(entry => entry.Name, StringComparer.OrdinalIgnoreCase).ToArray();
        }
    }

    public static IReadOnlySet<string> BuiltInNames => ProtectedNames;

    public void Define(SymbolEntry entry, bool allowReassignment = false)
    {
        ArgumentNullException.ThrowIfNull(entry);
        var validated = entry.Validate();
        lock (_gate)
        {
            if (ProtectedNames.Contains(validated.Name)) throw new InvalidOperationException($"The symbol '{validated.Name}' is protected.");
            if (_entries.TryGetValue(validated.Name, out var existing))
            {
                if (!allowReassignment) throw new InvalidOperationException($"The symbol '{validated.Name}' is already defined.");
                if (existing.Kind != validated.Kind) throw new InvalidOperationException("A symbol cannot be reassigned to a different entry kind.");
            }
            _entries[validated.Name] = validated;
        }
    }

    public bool TryResolve(string name, out SymbolEntry? entry)
    {
        ValidateLookupName(name);
        lock (_gate) return _entries.TryGetValue(name, out entry);
    }

    public SymbolEntry Resolve(string name)
    {
        if (!TryResolve(name, out var entry)) throw new KeyNotFoundException($"The symbol '{name}' is not defined.");
        return entry!;
    }

    public bool IsProtected(string name)
    {
        ValidateLookupName(name);
        return ProtectedNames.Contains(name);
    }

    public void Clear()
    {
        lock (_gate) _entries.Clear();
    }

    private static void ValidateLookupName(string name) => _ = new SymbolExpression(name);
}
