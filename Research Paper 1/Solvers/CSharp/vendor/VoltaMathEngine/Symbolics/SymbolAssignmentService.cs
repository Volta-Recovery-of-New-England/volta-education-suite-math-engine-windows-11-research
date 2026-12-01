using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Symbolics;

public enum SymbolAssignmentStatus { NotAssignment, Assigned, Rejected }

public sealed record SymbolAssignmentResult(
    SymbolAssignmentStatus Status,
    SymbolEntry? Entry = null,
    NumericFailureKind? FailureKind = null,
    string? Diagnostic = null)
{
    public bool IsAssignment => Status != SymbolAssignmentStatus.NotAssignment;
    public bool IsSuccess => Status == SymbolAssignmentStatus.Assigned;
    public static SymbolAssignmentResult NotAnAssignment() => new(SymbolAssignmentStatus.NotAssignment);
    public static SymbolAssignmentResult AssignedEntry(SymbolEntry entry) => new(SymbolAssignmentStatus.Assigned, entry);
    public static SymbolAssignmentResult Rejected(string diagnostic, NumericFailureKind? failureKind = null) => new(SymbolAssignmentStatus.Rejected, FailureKind: failureKind, Diagnostic: diagnostic);
}

/// <summary>Validates and commits one explicit variable assignment as an atomic symbol-table operation.</summary>
public sealed class SymbolAssignmentService
{
    private readonly NumericalEvaluator _evaluator;
    private readonly SymbolicEngine _symbolic;

    public SymbolAssignmentService(NumericalEvaluator? evaluator = null, SymbolicEngine? symbolic = null)
    {
        _evaluator = evaluator ?? new NumericalEvaluator();
        _symbolic = symbolic ?? new SymbolicEngine();
    }

    public SymbolAssignmentResult Assign(ExpressionNode expression, SymbolTable symbols, EvaluationContext context, bool allowReassignment = true)
    {
        ArgumentNullException.ThrowIfNull(expression);
        ArgumentNullException.ThrowIfNull(symbols);
        ArgumentNullException.ThrowIfNull(context);

        if (expression is not BinaryExpression { Operator: "=", Left: var targetExpression, Right: var right })
            return SymbolAssignmentResult.NotAnAssignment();

        var targetName = targetExpression switch
        {
            SymbolExpression symbol => symbol.Name,
            NamedConstantExpression constant => constant.Name,
            _ => null
        };
        if (targetName is null)
            return SymbolAssignmentResult.NotAnAssignment();

        if (symbols.IsProtected(targetName))
            return SymbolAssignmentResult.Rejected($"The symbol '{targetName}' is protected.");

        var dependencies = CollectDependencies(right);
        if (dependencies.Contains(targetName, StringComparer.OrdinalIgnoreCase))
            return SymbolAssignmentResult.Rejected("A symbol cannot depend on itself.");

        var validatedContext = context.Validate();
        var isArrayValue = right is MatrixExpression or FunctionExpression { Name: "vector" };
        var numerical = isArrayValue ? null! : _evaluator.Evaluate(right, validatedContext);
        SymbolEntry entry;
        if (isArrayValue)
        {
            // A matrix or vector has no single number to store, so the name keeps the written form and later operations read it back.
            entry = new SymbolEntry(targetName, SymbolEntryKind.Variable, right, null, Provenance(expression), dependencies);
        }
        else if (numerical.IsSuccess)
        {
            entry = new SymbolEntry(targetName, SymbolEntryKind.Variable, null, numerical.Value, Provenance(expression), dependencies);
        }
        else if (numerical.FailureKind == NumericFailureKind.Unsupported)
        {
            var symbolic = _symbolic.Pipeline.Evaluate(
                "simplify",
                right,
                new SymbolicContext(AssumptionContext.Empty, BranchConvention: validatedContext.BranchConvention, DomainPreference: validatedContext.DomainPreference));
            if (!symbolic.IsSuccess || symbolic.Expression is null)
                return SymbolAssignmentResult.Rejected(symbolic.Diagnostic ?? "The assignment definition could not be simplified.", numerical.FailureKind);

            entry = new SymbolEntry(targetName, SymbolEntryKind.Variable, symbolic.Expression, null, Provenance(expression), dependencies);
        }
        else
        {
            return SymbolAssignmentResult.Rejected(numerical.Diagnostic ?? "The assignment value could not be evaluated.", numerical.FailureKind);
        }

        try
        {
            symbols.Define(entry, allowReassignment);
            return SymbolAssignmentResult.AssignedEntry(entry);
        }
        catch (ArgumentException error) { return SymbolAssignmentResult.Rejected(error.Message); }
        catch (InvalidOperationException error) { return SymbolAssignmentResult.Rejected(error.Message); }
    }

    private static IReadOnlySet<string> CollectDependencies(ExpressionNode expression) => expression
        .TraversePreOrder()
        .OfType<SymbolExpression>()
        .Select(symbol => symbol.Name)
        .Where(name => !SymbolTable.BuiltInNames.Contains(name))
        .ToHashSet(StringComparer.OrdinalIgnoreCase);

    private static string Provenance(ExpressionNode expression) => $"assignment:{expression.CanonicalForm}";
}
