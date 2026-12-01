using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Symbolics;

public enum FunctionDefinitionStatus { NotDefinition, Defined, Rejected }

public sealed record FunctionDefinitionResult(
    FunctionDefinitionStatus Status,
    SymbolEntry? Entry = null,
    string? Diagnostic = null)
{
    public bool IsDefinition => Status != FunctionDefinitionStatus.NotDefinition;
    public bool IsSuccess => Status == FunctionDefinitionStatus.Defined;
    public static FunctionDefinitionResult NotADefinition() => new(FunctionDefinitionStatus.NotDefinition);
    public static FunctionDefinitionResult DefinedEntry(SymbolEntry entry) => new(FunctionDefinitionStatus.Defined, entry);
    public static FunctionDefinitionResult Rejected(string diagnostic) => new(FunctionDefinitionStatus.Rejected, Diagnostic: diagnostic);
}

public sealed record FunctionExpansionResult(ExpressionNode? Expression, bool IsInvocation, string? Diagnostic = null)
{
    public bool IsSuccess => Diagnostic is null;
}

/// <summary>Stores typed function definitions and expands calls into ordinary expression trees.</summary>
public sealed class UserDefinedFunctionService
{
    public const int DefaultMaximumInvocationDepth = 32;

    public FunctionDefinitionResult Define(ExpressionNode expression, SymbolTable symbols, bool allowRedefinition = true)
    {
        ArgumentNullException.ThrowIfNull(expression);
        ArgumentNullException.ThrowIfNull(symbols);
        if (expression is not BinaryExpression { Operator: "=", Left: FunctionExpression signature, Right: var body })
            return FunctionDefinitionResult.NotADefinition();
        // A built-in on the left (|x|=5, ln(x)=1, sin(x)=0.5) is an equation to solve, never a redefinition.
        if (SymbolTable.BuiltInNames.Contains(signature.Name))
            return FunctionDefinitionResult.NotADefinition();
        if (!signature.Arguments.All(argument => argument is SymbolExpression))
            return FunctionDefinitionResult.Rejected("Function parameters must be symbols.");

        var parameters = signature.Arguments.Cast<SymbolExpression>().Select(parameter => parameter.Name).ToArray();
        if (parameters.Distinct(StringComparer.OrdinalIgnoreCase).Count() != parameters.Length)
            return FunctionDefinitionResult.Rejected("Function parameters must be unique.");
        if (symbols.IsProtected(signature.Name))
            return FunctionDefinitionResult.Rejected($"The function '{signature.Name}' is protected.");

        var dependencies = body
            .TraversePreOrder()
            .OfType<SymbolExpression>()
            .Select(symbol => symbol.Name)
            .Where(name => !parameters.Contains(name, StringComparer.OrdinalIgnoreCase))
            .Where(name => !SymbolTable.BuiltInNames.Contains(name))
            .Concat(body.TraversePreOrder().OfType<FunctionExpression>().Select(function => function.Name))
            .Where(name => !name.Equals(signature.Name, StringComparison.OrdinalIgnoreCase))
            .Where(name => !SymbolTable.BuiltInNames.Contains(name))
            .ToHashSet(StringComparer.OrdinalIgnoreCase);
        var entry = new SymbolEntry(signature.Name, SymbolEntryKind.Function, body, null, $"function-definition:{expression.CanonicalForm}", dependencies, parameters);
        try
        {
            symbols.Define(entry, allowRedefinition);
            return FunctionDefinitionResult.DefinedEntry(entry);
        }
        catch (ArgumentException error) { return FunctionDefinitionResult.Rejected(error.Message); }
        catch (InvalidOperationException error) { return FunctionDefinitionResult.Rejected(error.Message); }
    }

    public FunctionExpansionResult Expand(ExpressionNode expression, SymbolTable symbols, int maximumInvocationDepth = DefaultMaximumInvocationDepth, SymbolBindingScope? scope = null)
    {
        ArgumentNullException.ThrowIfNull(expression);
        ArgumentNullException.ThrowIfNull(symbols);
        if (maximumInvocationDepth < 0) throw new ArgumentOutOfRangeException(nameof(maximumInvocationDepth));
        try
        {
            var expanded = ExpandNode(expression, symbols, maximumInvocationDepth, 0, new HashSet<string>(StringComparer.OrdinalIgnoreCase), scope ?? SymbolBindingScope.Empty, out var invoked);
            return new(expanded, invoked);
        }
        catch (InvalidOperationException error) { return new(null, true, error.Message); }
        catch (ArgumentException error) { return new(null, true, error.Message); }
    }

    private static ExpressionNode ExpandNode(ExpressionNode node, SymbolTable symbols, int maximumDepth, int depth, HashSet<string> activeFunctions, SymbolBindingScope scope, out bool invoked)
    {
        invoked = false;
        switch (node)
        {
            case BinaryExpression binary:
                return new BinaryExpression(binary.Operator, ExpandChild(binary.Left, symbols, maximumDepth, depth, activeFunctions, scope, ref invoked), ExpandChild(binary.Right, symbols, maximumDepth, depth, activeFunctions, scope, ref invoked));
            case UnaryExpression unary:
                return new UnaryExpression(unary.Operator, ExpandChild(unary.Operand, symbols, maximumDepth, depth, activeFunctions, scope, ref invoked));
            case CompositeExpression composite:
                var members = new List<ExpressionNode>(composite.Members.Length);
                foreach (var member in composite.Members) members.Add(ExpandChild(member, symbols, maximumDepth, depth, activeFunctions, scope, ref invoked));
                return new CompositeExpression(members);
            case BoundExpression bound:
                var binderName = bound.BinderName;
                var body = bound.Body;
                if (ScopeContainsFreeSymbol(scope, binderName))
                {
                    binderName = FreshBinderName(body, binderName);
                    body = SymbolicTraversal.RenameFree(body, bound.BinderName, binderName);
                }
                var boundScope = scope.CreateChild([new KeyValuePair<string, ExpressionNode>(binderName, new SymbolExpression(binderName))]);
                var expandedBody = ExpandNode(body, symbols, maximumDepth, depth, activeFunctions, boundScope, out var boundInvoked);
                invoked |= boundInvoked;
                var lower = bound.Lower is null ? null : ExpandChild(bound.Lower, symbols, maximumDepth, depth, activeFunctions, scope, ref invoked);
                var upper = bound.Upper is null ? null : ExpandChild(bound.Upper, symbols, maximumDepth, depth, activeFunctions, scope, ref invoked);
                return new BoundExpression(bound.BinderKind, binderName, expandedBody, lower, upper);
            case FunctionExpression { Name: var operatorName, Arguments: { Length: >= 2 } operatorArguments } when
                operatorArguments[1] is SymbolExpression operatorVariable && operatorVariable.Name is var variableName &&
                (operatorName.Equals("diff", StringComparison.OrdinalIgnoreCase) || operatorName.Equals("partial", StringComparison.OrdinalIgnoreCase) || operatorName.Equals("limit", StringComparison.OrdinalIgnoreCase)) &&
                scope.TryResolve(variableName, out var bound) && bound is not SymbolExpression:
                throw new InvalidOperationException($"The variable '{variableName}' of {operatorName} cannot be substituted; evaluate the {operatorName} at a point instead.");
            case FunctionExpression function:
                return ExpandFunction(function, symbols, maximumDepth, depth, activeFunctions, scope, ref invoked);
            case SymbolExpression symbol when scope.TryResolve(symbol.Name, out var replacement):
                return replacement!;
            default:
                return node;
        }
    }

    private static ExpressionNode ExpandChild(ExpressionNode child, SymbolTable symbols, int maximumDepth, int depth, HashSet<string> activeFunctions, SymbolBindingScope scope, ref bool invoked)
    {
        var expanded = ExpandNode(child, symbols, maximumDepth, depth, activeFunctions, scope, out var childInvoked);
        invoked |= childInvoked;
        return expanded;
    }

    private static ExpressionNode ExpandFunction(FunctionExpression function, SymbolTable symbols, int maximumDepth, int depth, HashSet<string> activeFunctions, SymbolBindingScope scope, ref bool invoked)
    {
        if (!symbols.TryResolve(function.Name, out var entry) || entry!.Kind != SymbolEntryKind.Function || entry.Definition is null || entry.Parameters is null || entry.Parameters.Count == 0)
        {
            var arguments = new List<ExpressionNode>(function.Arguments.Length);
            foreach (var argument in function.Arguments) arguments.Add(ExpandChild(argument, symbols, maximumDepth, depth, activeFunctions, scope, ref invoked));
            return new FunctionExpression(function.Name, arguments);
        }
        if (function.Arguments.Length != entry.Parameters.Count)
            throw new ArgumentException($"Function '{function.Name}' expects {entry.Parameters.Count} argument(s), but received {function.Arguments.Length}.");
        if (depth >= maximumDepth)
            throw new InvalidOperationException("User-defined function invocation depth exceeded the configured limit.");
        var expandedArguments = new List<ExpressionNode>(function.Arguments.Length);
        foreach (var argument in function.Arguments) expandedArguments.Add(ExpandChild(argument, symbols, maximumDepth, depth, activeFunctions, scope, ref invoked));
        if (!activeFunctions.Add(entry.Name))
            throw new InvalidOperationException($"Recursive invocation of function '{entry.Name}' is not permitted.");
        try
        {
            var bindings = entry.Parameters.Zip(expandedArguments).Select(pair => new KeyValuePair<string, ExpressionNode>(pair.First, pair.Second));
            var childScope = scope.CreateChild(bindings);
            invoked = true;
            var expanded = ExpandNode(entry.Definition, symbols, maximumDepth, depth + 1, activeFunctions, childScope, out var nestedInvoked);
            invoked |= nestedInvoked;
            return expanded;
        }
        finally { activeFunctions.Remove(entry.Name); }
    }

    private static bool ScopeContainsFreeSymbol(SymbolBindingScope scope, string name)
    {
        for (var current = scope; current is not null; current = current.Parent)
            if (current.Bindings.Values.Any(value => value.TraversePreOrder().OfType<SymbolExpression>().Any(symbol => symbol.Name.Equals(name, StringComparison.OrdinalIgnoreCase)))) return true;
        return false;
    }

    private static string FreshBinderName(ExpressionNode body, string binderName)
    {
        var used = body.TraversePreOrder().OfType<SymbolExpression>().Select(symbol => symbol.Name).ToHashSet(StringComparer.OrdinalIgnoreCase);
        var index = 1;
        var candidate = $"{binderName}_{index}";
        while (used.Contains(candidate)) candidate = $"{binderName}_{++index}";
        return candidate;
    }
}
