using VoltaMathEngine.Application;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Solving;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Lab;

/// <summary>
/// Looks for a worked display of the given input and the result the engine reached, using the same builders the
/// expression page uses. It only presents what those builders recorded and never derives anything itself.
/// </summary>
public static class LabWorkingBuilder
{
    public static SolveDisplay? Build(string source, ApplicationEvaluation evaluation, SymbolTable? symbols = null)
    {
        ArgumentNullException.ThrowIfNull(evaluation);
        if (evaluation.Parse.Expression is not { } expression) return null;
        var numeric = evaluation.Evaluation;
        var symbolic = evaluation.Symbolic;
        try
        {
            if (numeric?.IsSuccess != true && RelationSolveText.IsRelation(expression) && RelationSolveText.Solve(source).Display is { } solved) return solved;
            if (numeric?.IsSuccess == true || symbolic is null) return null;
            if (CalculusCommands.IsCalculusOperation(symbolic.Operation) && CalculusDisplay.Build(expression, symbolic) is { } calculus) return calculus;
            if (expression is Expressions.FunctionExpression { Arguments.Length: 1 } algebra && AlgebraWorking.Build(algebra.Name, algebra.Arguments[0], symbolic) is { } algebraic) return algebraic;
            if (symbolic.IsSuccess && ProviderCalls.IsProviderOperation(symbolic.Operation) && ProviderDisplay(expression, symbolic) is { } provided) return provided;
            if (symbols is not null && symbolic.IsSuccess && FunctionCallWorking.Compose(expression, symbols) is { } composed) return composed;
            if (symbolic.Operation == NestedOperations.Operation && NestedOperations.Display(expression, symbolic, new SymbolicContext(AssumptionContext.Empty)) is { } nested) return nested;
        }
        catch (Exception exception) when (exception is ArgumentException or InvalidOperationException or NotSupportedException)
        {
            return null;
        }

        return null;
    }

    /// <summary>The same presentation the expression page gives a provider call.</summary>
    private static SolveDisplay? ProviderDisplay(Expressions.ExpressionNode expression, SymbolicResult provided)
        => ProviderWorking.Build(expression, provided, null, null, expression);
}