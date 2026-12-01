using System.Text.RegularExpressions;
using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Symbolics;

/// <summary>
/// Sends a typed call such as grad(...), rank(...), nroot(...), odelinear(...) or laplace(...) to the operation that owns it, for every
/// group whose provider is registered. The owning operation is found by asking the registered operations, not from a second list of call
/// names: each one names the call it owns when it refuses one that is not its own.
/// A new provider operation is therefore reachable from typed input as soon as it is registered.
/// </summary>
public static partial class ProviderCalls
{
    private static readonly Lazy<SymbolicEngine> Engine = new(static () => new SymbolicEngine());
    private static readonly Lazy<IReadOnlyDictionary<string, string>> Owners = new(static () => BuildOwners(Engine.Value.Registry));

    [GeneratedRegex(@"(?:operation expects|Use) (?<name>[A-Za-z][A-Za-z0-9_]*)", RegexOptions.CultureInvariant)]
    private static partial Regex Refusal();

    /// <summary>The call each provider operation owns, read from what it says when handed a call that is not its own.</summary>
    public static IReadOnlyDictionary<string, string> CallOwners => Owners.Value;

    public static string? CallNameOf(SymbolicOperation operation)
        => Refusal().Match(operation.Handler(new FunctionExpression("zzprobe", [LiteralExpression.Integer(1)]), new SymbolicContext(AssumptionContext.Empty)).Diagnostic ?? string.Empty) is { Success: true } match
            ? match.Groups["name"].Value : null;

    // A refusal such as "expects an integral2 or integral3 object" names an article, not a call.
    private static readonly HashSet<string> Articles = new(StringComparer.OrdinalIgnoreCase) { "a", "an", "the" };

    /// <summary>Provider operations that take an integral2 or integral3 object rather than a named call, so they have no call name of their own.</summary>
    public static readonly IReadOnlySet<string> ObjectFormOperations = new HashSet<string>(StringComparer.Ordinal) { "multiple-integral" };

    private static IReadOnlyDictionary<string, string> BuildOwners(SymbolicOperationRegistry registry)
    {
        var owners = new Dictionary<string, string>(StringComparer.Ordinal);
        foreach (var operation in registry.List())
            if (registry.OwnsProviderForms(operation.Name) && CallNameOf(operation) is { } call && !Articles.Contains(call)) owners.TryAdd(call, operation.Name);
        foreach (var call in VoltaMathEngine.SpecialFunctions.SpecialFunctionOperations.CallNames) owners.TryAdd(call, VoltaMathEngine.SpecialFunctions.SpecialFunctionOperations.Evaluate);
        return owners;
    }

    /// <summary>True when the operation belongs to a group provider (multivariable, linear algebra, numerical, differential equations, special functions, transforms).</summary>
    public static bool IsProviderOperation(string? operation) => operation is not null && Engine.Value.Registry.OwnsProviderForms(operation);

    public static bool Owns(string callName) => Owners.Value.ContainsKey(callName);

    private static readonly Lazy<HashSet<string>> MatrixOperationNames = new(() => [.. LinearAlgebra.LinearAlgebraOperations.All.Select(static o => o.Name)]);

    public static SymbolicResult? TryEvaluate(FunctionExpression call, SymbolicContext context)
    {
        ArgumentNullException.ThrowIfNull(call);
        if (!Owners.Value.TryGetValue(call.Name, out var operation)) return null;
        var handler = Engine.Value.Registry.Resolve(operation).Handler;
        var direct = handler(call, context);
        if (direct.Status == SymbolicResultStatus.Evaluated) return direct;
        if (!MatrixOperationNames.Value.Contains(operation)) return direct;
        // An argument that is itself an operation call (pinv(transpose(M)), rank(matmul(A,B))) or matrix arithmetic (cholesky(A*B + C)) is worked out first and put in its place, then the call is tried again. Only matrix operations retry: another group may refuse such a call for a reason that a substituted answer would hide.
        var substituted = NestedOperations.SubstituteArguments(call, context) ?? call;
        var numerical = LinearAlgebra.DecompositionOperations.IsNumericalOperation(operation);
        var reducedNumerically = false;
        var arguments = substituted.Arguments.Select(argument =>
        {
            if (argument is not (BinaryExpression or UnaryExpression or FunctionExpression)) return argument;
            if (LinearAlgebra.LinearAlgebraArithmetic.TryEvaluate(argument) is { Status: SymbolicResultStatus.Evaluated, Expression: { } value }) return value;
            if (numerical && LinearAlgebra.DecompositionOperations.NumericalMatrix(argument) is { } reduced) { reducedNumerically = true; return reduced; }
            return argument;
        }).ToArray();
        if (!arguments.SequenceEqual(call.Arguments))
        {
            SymbolicResult retry;
            LinearAlgebra.LinearAlgebraOperations.NumericalArgument = reducedNumerically;
            try { retry = handler(new FunctionExpression(call.Name, arguments), context); }
            finally { LinearAlgebra.LinearAlgebraOperations.NumericalArgument = false; }
            if (retry.Status == SymbolicResultStatus.Evaluated) return retry;
        }
        return direct;
    }
}
