using VoltaMathEngine.Numerics;
using VoltaMathEngine.Parsing;
using VoltaMathEngine.Reliability;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Application;

public sealed class ServiceRegistry
{
    private readonly Dictionary<Type, object> _services = [];
    public void Register<T>(T service) where T : notnull { if (!_services.TryAdd(typeof(T), service)) throw new InvalidOperationException($"Service '{typeof(T).Name}' is already registered."); }
    public T Get<T>() where T : notnull => _services.TryGetValue(typeof(T), out var service) ? (T)service : throw new InvalidOperationException($"Service '{typeof(T).Name}' is not registered.");
}

public sealed record ApplicationEvaluation(ParseResult Parse, EvaluationResult? Evaluation, SymbolicResult? Symbolic = null, SymbolAssignmentResult? Assignment = null, FunctionDefinitionResult? FunctionDefinition = null);
public interface IMathApplicationService
{
    ApplicationEvaluation Evaluate(string input, PrecisionSettings? precision = null);
    ApplicationEvaluation Evaluate(string input, EvaluationContext context) => Evaluate(input, (context ?? throw new ArgumentNullException(nameof(context))).NumericalPrecision);
    ApplicationEvaluation Evaluate(string input, EvaluationContext context, SymbolTable? symbols) => Evaluate(input, context);
    ApplicationEvaluation Evaluate(string input, EvaluationContext context, SymbolTable? symbols, SymbolBindingScope? bindings) => Evaluate(input, context, symbols);
    /// <summary>Applies a named symbolic operation to parsed input. Implementations without a symbolic engine report the operation as unsupported.</summary>
    SymbolicResult Invoke(string operation, string input, SymbolicContext? context = null) => SymbolicResult.Failed("Operations are not available from this service.", operation);
    /// <summary>Reports whether an operation can run on the input, without running it.</summary>
    VoltaMathEngine.Substrate.CapabilityIntrospection Introspect(string operation, string? input = null) => new(operation, VoltaMathEngine.Substrate.CapabilitySupport.Unsupported, null, "Operations are not available from this service.");
}
public interface IWorkspaceApplicationService { WorkspaceState Open(string workspaceId); WorkspaceState Close(); }

public sealed class MathApplicationService : IMathApplicationService
{
    private readonly MathExpressionParser _parser = new();
    private readonly NumericalEvaluator _evaluator = new();
    private readonly SymbolicEngine _symbolic = new();
    private readonly SymbolAssignmentService _assignments = new();
    private readonly UserDefinedFunctionService _functions = new();
    public MathApplicationService(DependencyHealthRegistry? health = null)
    {
        Health = health ?? ApplicationHealth.CreateDefault();
        ApplicationHealth.EnsureMathCore(Health);
    }
    public DependencyHealthRegistry Health { get; }

    private ApplicationEvaluation? BlockedByHealth(ParseResult parse, PrecisionSettings precision, EvaluationContext? context)
    {
        var reason = Health.CoreBlockedReason();
        return reason is null ? null : new(parse, EvaluationResult.Failure(NumericFailureKind.Unsupported, $"Calculation is unavailable: {reason}.", precision, context));
    }

    public SymbolicResult Invoke(string operation, string input, SymbolicContext? context = null)
    {
        var parse = _parser.Parse(input);
        if (parse.Expression is null) return SymbolicResult.Failed("The input could not be parsed.", operation);
        var result = VoltaMathEngine.Substrate.MathCallable.Invoke(_symbolic, operation, parse.Expression, context);
        // The exact providers refuse complex entries; the exact complex matrix arithmetic the calculator already uses answers them.
        return !result.IsSuccess && result.Diagnostic is { } reason && reason.Contains("needs every matrix entry", StringComparison.Ordinal)
            && VoltaMathEngine.LinearAlgebra.ComplexMatrixArithmetic.TryEvaluate(parse.Expression) is { } complex ? complex : result;
    }

    public VoltaMathEngine.Substrate.CapabilityIntrospection Introspect(string operation, string? input = null)
        => VoltaMathEngine.Substrate.CapabilityIntrospector.Introspect(_symbolic.Registry, operation, input is null ? null : _parser.Parse(input).Expression);

    public ApplicationEvaluation Evaluate(string input, PrecisionSettings? precision = null)
    {
        var parse = _parser.Parse(input);
        if (parse.Expression is null) return new(parse, null);
        if (BlockedByHealth(parse, precision ?? new PrecisionSettings(), null) is { } blocked) return blocked;
        if (TryAlgebraCommand(parse, new EvaluationContext()) is { } command) return command;
        var evaluation = _evaluator.Evaluate(parse.Expression, precision);
        return new(parse, evaluation, CreateSymbolicFallback(parse.Expression, evaluation, new EvaluationContext()));
    }

    public ApplicationEvaluation Evaluate(string input, EvaluationContext context)
    {
        ArgumentNullException.ThrowIfNull(context);
        var parse = _parser.Parse(input);
        if (parse.Expression is null) return new(parse, null);
        if (BlockedByHealth(parse, context.NumericalPrecision, context) is { } blocked) return blocked;
        if (TryAlgebraCommand(parse, context) is { } command) return command;
        var evaluation = _evaluator.Evaluate(parse.Expression, context);
        return new(parse, evaluation, CreateSymbolicFallback(parse.Expression, evaluation, context));
    }

    public ApplicationEvaluation Evaluate(string input, EvaluationContext context, SymbolTable? symbols) => Evaluate(input, context, symbols, null);

    public ApplicationEvaluation Evaluate(string input, EvaluationContext context, SymbolTable? symbols, SymbolBindingScope? bindings)
    {
        ArgumentNullException.ThrowIfNull(context);
        var parse = _parser.Parse(input);
        if (parse.Expression is null) return new(parse, null);
        if (BlockedByHealth(parse, context.NumericalPrecision, context) is { } blocked) return blocked;
        if (TryAlgebraCommand(parse, context) is { } command) return command;
        var functionDefinition = symbols is null ? null : _functions.Define(parse.Expression, symbols);
        var assignment = symbols is null || functionDefinition?.IsDefinition == true ? null : _assignments.Assign(parse.Expression, symbols, context);
        var expression = parse.Expression;
        if (symbols is not null && functionDefinition?.IsDefinition != true)
        {
            var expansion = _functions.Expand(parse.Expression, symbols, scope: bindings);
            if (!expansion.IsSuccess)
            {
                var failure = EvaluationResult.Failure(NumericFailureKind.InvalidInput, expansion.Diagnostic ?? "Function invocation is invalid.", context.NumericalPrecision, context);
                return new(parse, failure, null, assignment, functionDefinition);
            }
            expression = expansion.Expression!;
            if (assignment?.IsAssignment != true)
                expression = ResolveSessionSymbols(expression, symbols);
        }
        var evaluation = _evaluator.Evaluate(expression, context);
        return new(parse, evaluation, CreateSymbolicFallback(expression, evaluation, context), assignment, functionDefinition);
    }

    private static ApplicationEvaluation? TryAlgebraCommand(ParseResult parse, EvaluationContext context)
    {
        if (parse.Expression is VoltaMathEngine.Expressions.ExpressionNode calculus && VoltaMathEngine.Calculus.CalculusCommands.IsCalculusObject(calculus))
        {
            var answer = VoltaMathEngine.Calculus.CalculusCommands.TryEvaluate(calculus, new SymbolicContext(AssumptionContext.Empty, BranchConvention: context.BranchConvention, DomainPreference: context.DomainPreference));
            if (answer is not null)
                return new(parse, EvaluationResult.Failure(NumericFailureKind.Unsupported, answer.Diagnostic ?? "Handled by the calculus engine.", context.NumericalPrecision, context), ResultTidy.Apply(answer));
        }
        if (parse.Expression is not VoltaMathEngine.Expressions.FunctionExpression { Arguments.Length: 1 } call) return null;
        var argument = call.Arguments[0];
        SymbolicResult? result = call.Name switch
        {
            "expand" => PolynomialAlgebra.Expand(argument),
            "factor" => PolynomialAlgebra.Factor(argument),
            "simplify" => PolynomialAlgebra.Simplify(argument),
            _ => null
        };
        if (result is null) return null;
        var marker = EvaluationResult.Failure(NumericFailureKind.Unsupported, "Handled by the algebra command.", context.NumericalPrecision, context);
        return new(parse, marker, result);
    }

    private SymbolicResult? CreateSymbolicFallback(VoltaMathEngine.Expressions.ExpressionNode expression, EvaluationResult evaluation, EvaluationContext context)
        => ResultTidy.Apply(CreateSymbolicFallbackCore(expression, evaluation, context));

    private SymbolicResult? CreateSymbolicFallbackCore(VoltaMathEngine.Expressions.ExpressionNode expression, EvaluationResult evaluation, EvaluationContext context)
    {
        if (evaluation.IsSuccess) return null;
        // A matrix or vector written on its own is a value; naming it needs no matrix operation.
        if (expression is VoltaMathEngine.Expressions.MatrixExpression or VoltaMathEngine.Expressions.FunctionExpression { Name: "vector" }) return SymbolicResult.Unchanged(expression, "matrix");
        var symbolic = new SymbolicContext(AssumptionContext.Empty, BranchConvention: context.BranchConvention, DomainPreference: context.DomainPreference);
        if (VoltaMathEngine.LinearAlgebra.ComplexMatrixArithmetic.TryEvaluate(expression) is { } complexMatrix) return complexMatrix;
        if (VoltaMathEngine.LinearAlgebra.LinearAlgebraArithmetic.TrySymbolic(expression) is { } exactNested) return exactNested;
        if (expression is VoltaMathEngine.Expressions.FunctionExpression call && ProviderCalls.TryEvaluate(call, symbolic) is { } provided)
            return !provided.IsSuccess && call.Name.Equals("eigenvalues", StringComparison.OrdinalIgnoreCase) && VoltaMathEngine.LinearAlgebra.ComplexMatrixArithmetic.TryEvaluate(call, allowRealEntries: true) is { IsSuccess: true } numerical ? numerical : provided;
        if (NestedOperations.Evaluate(expression, symbolic, _symbolic.Pipeline) is { } nested) return nested;
        if (VoltaMathEngine.LinearAlgebra.LinearAlgebraArithmetic.TryEvaluate(expression) is { } arithmetic) return arithmetic;
        return evaluation.FailureKind == NumericFailureKind.Unsupported ? _symbolic.Pipeline.Evaluate("simplify", expression, symbolic) : null;
    }

    private static VoltaMathEngine.Expressions.ExpressionNode ResolveSessionSymbols(VoltaMathEngine.Expressions.ExpressionNode expression, SymbolTable symbols)
    {
        var mappings = symbols.Entries.Select(entry => new KeyValuePair<string, VoltaMathEngine.Expressions.ExpressionNode>(
            entry.Name,
            entry.Value is not null
                ? new VoltaMathEngine.Expressions.NumericValueExpression(entry.Value)
                : entry.Definition!)).ToArray();
        var current = expression;
        for (var index = 0; index < mappings.Length && mappings.Length > 0; index++)
        {
            var next = SubstitutionService.Apply(current, mappings, SubstitutionMode.Simultaneous);
            if (!next.IsSuccess || next.Expression is null || next.Expression.CanonicalForm == current.CanonicalForm) break;
            current = next.Expression;
        }
        return current;
    }
}

public sealed record WorkspaceDocumentState(string Id, bool IsDirty);
public sealed record WorkspaceState(string? WorkspaceId, IReadOnlyList<WorkspaceDocumentState> Documents, string? SelectedDocument)
{
    public static WorkspaceState Empty => new(null, [], null);
}
public sealed record ApplicationState(WorkspaceState Workspace, bool IsInitialized, bool IsAiAvailable, string? Overlay);

public interface IWorkspaceStateStore
{
    WorkspaceState Load();
    void Save(WorkspaceState state);
}

public sealed class InMemoryWorkspaceStateStore : IWorkspaceStateStore
{
    private WorkspaceState _state = WorkspaceState.Empty;
    public WorkspaceState Load() => _state;
    public void Save(WorkspaceState state) => _state = state ?? throw new ArgumentNullException(nameof(state));
}

public sealed class ApplicationStateStore
{
    public ApplicationState State { get; private set; } = new(WorkspaceState.Empty, false, false, null);
    public void SetInitialization(bool initialized) => State = State with { IsInitialized = initialized };
    public void SetAiAvailability(bool available) => State = State with { IsAiAvailable = available };
    public void SetOverlay(string? overlay) => State = State with { Overlay = overlay };
    public void SetWorkspace(WorkspaceState workspace) => State = State with { Workspace = workspace ?? throw new ArgumentNullException(nameof(workspace)) };
}

public sealed class WorkspaceApplicationService : IWorkspaceApplicationService
{
    public WorkspaceState State { get; private set; } = WorkspaceState.Empty;
    public WorkspaceState Open(string workspaceId)
    {
        if (string.IsNullOrWhiteSpace(workspaceId)) throw new ArgumentException("Workspace identity is required.", nameof(workspaceId));
        return State = new(workspaceId, [], null);
    }
    public WorkspaceState Close() => State = WorkspaceState.Empty;
    public void AddDocument(string documentId) { if (string.IsNullOrWhiteSpace(documentId)) throw new ArgumentException("Document identity is required.", nameof(documentId)); State = State with { Documents = State.Documents.Append(new(documentId, false)).ToArray(), SelectedDocument = documentId }; }
    public void MarkDirty(string documentId, bool dirty = true) => State = State with { Documents = State.Documents.Select(document => document.Id.Equals(documentId, StringComparison.Ordinal) ? document with { IsDirty = dirty } : document).ToArray() };
    public bool HasDocument(string documentId) => State.Documents.Any(document => document.Id.Equals(documentId, StringComparison.Ordinal));
    public WorkspaceState Switch(string workspaceId) => Open(workspaceId);
}

public static class DayOnePlatformTarget
{
    public const string OperatingSystem = "Windows 11";
    public const string Architecture = "x64";
    public const string Framework = "net10.0-windows";
    public static bool IsSupported() => System.OperatingSystem.IsWindowsVersionAtLeast(10, 0, 22000);
}
