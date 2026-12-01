using System.Collections.Immutable;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Substrate;

public enum CallablePurity { Pure, Impure }

/// <summary>One parameter. Variadic collects every remaining argument and must be last.</summary>
public sealed record CallableParameter(string Name, string DomainId, bool IsVariadic = false);

public sealed record CallableSignature(string CallableId, ImmutableArray<CallableParameter> Parameters, string ReturnDomainId, CallablePurity Purity,
    int MinimumVariadicArguments = 0, int? MaximumVariadicArguments = null, ImmutableArray<string> BoundParameters = default)
{
    public bool HasVariadic => !Parameters.IsDefaultOrEmpty && Parameters[^1].IsVariadic;
    public int FixedCount => HasVariadic ? Parameters.Length - 1 : Parameters.Length;

    /// <summary>Whether a parameter names a variable the callable binds (a summation index, an integration variable) rather than a value it consumes.</summary>
    public bool Binds(string parameterName) => !BoundParameters.IsDefaultOrEmpty && BoundParameters.Contains(parameterName, StringComparer.OrdinalIgnoreCase);

    public SubstrateDiagnostic Validate()
    {
        if (string.IsNullOrWhiteSpace(CallableId) || string.IsNullOrWhiteSpace(ReturnDomainId) || Parameters.IsDefault)
            return new(SubstrateRefusalKind.InvalidDescriptor, CallableId ?? "", "A callable needs an id, parameters and a return domain.");
        if (Parameters.Any(parameter => string.IsNullOrWhiteSpace(parameter.Name) || string.IsNullOrWhiteSpace(parameter.DomainId)))
            return new(SubstrateRefusalKind.InvalidDescriptor, CallableId, "Every parameter needs a name and a domain.");
        if (Parameters.Select(parameter => parameter.Name).Distinct(StringComparer.OrdinalIgnoreCase).Count() != Parameters.Length)
            return new(SubstrateRefusalKind.InvalidDescriptor, CallableId, "Parameter names must be distinct.");
        if (Parameters.Count(parameter => parameter.IsVariadic) > 1 || (Parameters.Any(parameter => parameter.IsVariadic) && !HasVariadic))
            return new(SubstrateRefusalKind.InvalidDescriptor, CallableId, "Only the last parameter may be variadic.");
        if (MinimumVariadicArguments < 0 || (MaximumVariadicArguments is { } max && max < MinimumVariadicArguments) || (!HasVariadic && (MinimumVariadicArguments != 0 || MaximumVariadicArguments is not null)))
            return new(SubstrateRefusalKind.InvalidDescriptor, CallableId, "The variadic bounds are inconsistent.");
        if (!BoundParameters.IsDefaultOrEmpty && BoundParameters.Any(name => Parameters.All(parameter => !parameter.Name.Equals(name, StringComparison.OrdinalIgnoreCase))))
            return new(SubstrateRefusalKind.InvalidDescriptor, CallableId, "A bound-variable position must name a parameter.");
        return SubstrateDiagnostic.None;
    }
}

/// <summary>Arguments matched to parameters; a variadic parameter receives the remaining arguments in order.</summary>
public sealed record CallableBinding(IReadOnlyList<(CallableParameter Parameter, IReadOnlyList<ExpressionNode> Arguments)> Bindings);

public sealed class CallableSignatureRegistry
{
    private readonly Dictionary<string, CallableSignature> signatures = new(StringComparer.Ordinal);

    public SubstrateDiagnostic Register(CallableSignature signature)
    {
        var validity = signature.Validate();
        if (validity.IsRefusal) return validity;
        return signatures.TryAdd(signature.CallableId, signature)
            ? SubstrateDiagnostic.None
            : new(SubstrateRefusalKind.DuplicateIdentifier, signature.CallableId, "A callable id can be registered once.");
    }

    public bool TryGet(string callableId, out CallableSignature signature) => signatures.TryGetValue(callableId, out signature!);
    public IReadOnlyList<CallableSignature> List() => [.. signatures.Values.OrderBy(static s => s.CallableId, StringComparer.Ordinal)];

    /// <summary>Matches arguments to parameters, refusing wrong arity with a diagnostic that states the accepted range.</summary>
    public (CallableBinding? Binding, SubstrateDiagnostic Diagnostic) Bind(string callableId, IReadOnlyList<ExpressionNode> arguments)
    {
        if (!signatures.TryGetValue(callableId, out var signature))
            return (null, new(SubstrateRefusalKind.UnknownIdentifier, callableId, "No callable is registered under this id."));
        var rest = arguments.Count - signature.FixedCount;
        var minimum = signature.FixedCount + (signature.HasVariadic ? signature.MinimumVariadicArguments : 0);
        var maximum = signature.HasVariadic ? signature.MaximumVariadicArguments is { } max ? signature.FixedCount + max : (int?)null : signature.FixedCount;
        if (arguments.Count < minimum || (maximum is { } upper && arguments.Count > upper))
            return (null, new(SubstrateRefusalKind.InvalidDescriptor, callableId, $"Expected {(maximum == minimum ? minimum.ToString() : $"{minimum} to {(maximum is { } m ? m.ToString() : "any number of")}")} arguments but received {arguments.Count}."));
        var bindings = new List<(CallableParameter, IReadOnlyList<ExpressionNode>)>();
        for (var index = 0; index < signature.FixedCount; index++) bindings.Add((signature.Parameters[index], [arguments[index]]));
        if (signature.HasVariadic) bindings.Add((signature.Parameters[^1], [.. arguments.Skip(signature.FixedCount).Take(rest)]));
        return (new CallableBinding(bindings), SubstrateDiagnostic.None);
    }
}

/// <summary>Flattens nested applications of an associative operator into one n-ary argument list.</summary>
public static class NaryFlattening
{
    public static IReadOnlyList<ExpressionNode> Flatten(ExpressionNode node, string associativeOperator)
    {
        var members = new List<ExpressionNode>();
        void Walk(ExpressionNode current)
        {
            if (current is BinaryExpression binary && binary.Operator == associativeOperator) { Walk(binary.Left); Walk(binary.Right); }
            else members.Add(current);
        }
        Walk(node);
        return members;
    }
}

/// <summary>Renaming and normalization of bound variables so alpha-equivalent expressions compare equal.</summary>
public static class AlphaEquivalence
{
    /// <summary>Renames a binder's variable. Refused when the new name already appears free in the body or limits, since that would capture it.</summary>
    public static (BoundExpression? Result, SubstrateDiagnostic Diagnostic) RenameBound(BoundExpression bound, string newName)
    {
        _ = new SymbolExpression(newName);
        if (newName.Equals(bound.BinderName, StringComparison.OrdinalIgnoreCase)) return (bound, SubstrateDiagnostic.None);
        if (FreeSymbols(bound.Body).Contains(newName))
            return (null, new(SubstrateRefusalKind.InvalidDescriptor, newName, "The new name would capture a free variable of the body."));
        return (new BoundExpression(bound.BinderKind, newName, SymbolicTraversal.RenameFree(bound.Body, bound.BinderName, newName), bound.Lower, bound.Upper), SubstrateDiagnostic.None);
    }

    /// <summary>Gives every binder a name determined only by its nesting depth, so equivalent expressions share one form.</summary>
    public static ExpressionNode Normalize(ExpressionNode node)
    {
        // Only free names can collide with a generated binder name; binder names are overwritten, so they must not influence the prefix.
        var used = FreeSymbols(node);
        var prefix = "bound";
        while (used.Any(name => name.StartsWith(prefix + "_", StringComparison.OrdinalIgnoreCase))) prefix += "x";
        return Walk(node, 0, prefix);
    }

    public static bool AreEquivalent(ExpressionNode left, ExpressionNode right) => Normalize(left).Equals(Normalize(right));

    private static ExpressionNode Walk(ExpressionNode node, int depth, string prefix)
    {
        if (node is BoundExpression bound)
        {
            var name = $"{prefix}_{depth}";
            var body = Walk(SymbolicTraversal.RenameFree(bound.Body, bound.BinderName, name), depth + 1, prefix);
            return new BoundExpression(bound.BinderKind, name, body,
                bound.Lower is null ? null : Walk(bound.Lower, depth, prefix), bound.Upper is null ? null : Walk(bound.Upper, depth, prefix));
        }
        return node.Children.IsDefaultOrEmpty ? node : SymbolicTraversal.Rebuild(node, [.. node.Children.Select(child => Walk(child, depth, prefix))]);
    }

    public static ISet<string> FreeSymbols(ExpressionNode expression)
    {
        var symbols = new HashSet<string>(StringComparer.OrdinalIgnoreCase);
        void Visit(ExpressionNode node, ImmutableHashSet<string> bound)
        {
            switch (node)
            {
                case SymbolExpression symbol when !bound.Contains(symbol.Name): symbols.Add(symbol.Name); break;
                case BoundExpression binder:
                    Visit(binder.Body, bound.Add(binder.BinderName));
                    if (binder.Lower is not null) { Visit(binder.Lower, bound); Visit(binder.Upper!, bound); }
                    break;
                default: foreach (var child in node.Children) Visit(child, bound); break;
            }
        }
        Visit(expression, ImmutableHashSet.Create<string>(StringComparer.OrdinalIgnoreCase));
        return symbols;
    }
}

/// <summary>What a callable's definition needs in order to be evaluated.</summary>
public sealed record CallableDependencies(IReadOnlySet<string> FreeSymbols, IReadOnlySet<string> CalledFunctions, string? RequiredProvider);

public static class CallableDependencyAnalysis
{
    public static CallableDependencies Analyze(IEnumerable<string> parameters, ExpressionNode definition)
    {
        var parameterSet = parameters.ToHashSet(StringComparer.OrdinalIgnoreCase);
        var free = AlphaEquivalence.FreeSymbols(definition).Where(name => !parameterSet.Contains(name)).ToHashSet(StringComparer.OrdinalIgnoreCase);
        var called = definition.TraversePreOrder().OfType<FunctionExpression>().Select(static f => f.Name).ToHashSet(StringComparer.OrdinalIgnoreCase);
        return new(free, called, StructuralProviders.FirstRequired(definition));
    }

    /// <summary>Names that take part in a call cycle among the given definitions, found with a depth-first search.</summary>
    public static IReadOnlySet<string> FindCycles(IReadOnlyDictionary<string, CallableDependencies> definitions)
    {
        var inCycle = new HashSet<string>(StringComparer.OrdinalIgnoreCase);
        foreach (var start in definitions.Keys)
        {
            var seen = new HashSet<string>(StringComparer.OrdinalIgnoreCase);
            var stack = new Stack<string>(definitions[start].CalledFunctions.Where(definitions.ContainsKey));
            while (stack.Count > 0)
            {
                var current = stack.Pop();
                if (current.Equals(start, StringComparison.OrdinalIgnoreCase)) { inCycle.Add(start); break; }
                if (!seen.Add(current)) continue;
                foreach (var next in definitions[current].CalledFunctions.Where(definitions.ContainsKey)) stack.Push(next);
            }
        }
        return inCycle;
    }
}
