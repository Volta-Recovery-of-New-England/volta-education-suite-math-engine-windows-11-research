using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Formulas;
using VoltaMathEngine.Solving;

namespace VoltaMathEngine.Symbolics;

/// <summary>
/// Operation calls that sit inside other arithmetic, such as partial(x^2*y, x)/y or 2*diff(x^3, x) + 1. Each inner call is evaluated by
/// the group that owns it, the answer is put in its place, and the result is simplified, so a derivative or a matrix operation used as
/// an operand is worked like any other operation instead of being mistaken for something to graph.
/// </summary>
public static class NestedOperations
{
    public sealed record Step(ExpressionNode Call, SymbolicResult Result);
    public sealed record Outcome(ExpressionNode Substituted, IReadOnlyList<Step> Steps, bool Complete);

    public const string Operation = "simplify-nested";

    private static bool IsOperationCall(ExpressionNode node)
        => node is FunctionExpression call && (CalculusCommands.IsCalculusObject(node) || ProviderCalls.Owns(call.Name))
           || node is BoundExpression { BinderKind: "integral" };

    /// <summary>True when an operation call sits somewhere below the top of the expression.</summary>
    public static bool Contains(ExpressionNode expression)
        => expression.Children.Any(child => child.TraversePreOrder().Any(IsOperationCall));

    public static Outcome? Substitute(ExpressionNode expression, SymbolicContext context)
    {
        ArgumentNullException.ThrowIfNull(expression);
        if (IsOperationCall(expression) || !Contains(expression)) return null;
        var steps = new List<Step>();
        var complete = true;
        var rebuilt = Rebuild(expression, context, steps, ref complete);
        return new(rebuilt, steps, complete);
    }

    /// <summary>The call with every argument that holds an operation call replaced by that operation's answer, or null when nothing was nested or an inner operation did not evaluate.</summary>
    public static FunctionExpression? SubstituteArguments(FunctionExpression call, SymbolicContext context)
    {
        ArgumentNullException.ThrowIfNull(call);
        if (!call.Arguments.Any(static argument => argument.TraversePreOrder().Any(IsOperationCall))) return null;
        var complete = true;
        var arguments = call.Arguments.Select(argument => Rebuild(argument, context, [], ref complete)).ToArray();
        return complete ? new FunctionExpression(call.Name, arguments) : null;
    }

    public static SymbolicResult? Evaluate(ExpressionNode expression, SymbolicContext context, SymbolicEvaluationPipeline pipeline)
    {
        if (Substitute(expression, context) is not { } outcome) return null;
        if (!outcome.Complete) return SymbolicResult.Failed("An operation inside this expression could not be evaluated.", Operation);
        var simplified = pipeline.Evaluate("simplify", outcome.Substituted, context);
        var final = simplified.Status == SymbolicResultStatus.Evaluated && simplified.Expression is not null ? simplified.Expression : outcome.Substituted;
        return SymbolicResult.Evaluated(final, Operation) with { Rules = simplified.Rules };
    }

    /// <summary>The worked display: each inner operation answered first, then the whole expression simplified.</summary>
    public static SolveDisplay? Display(ExpressionNode expression, SymbolicResult result, SymbolicContext context)
    {
        if (result.Operation != Operation || result.Expression is not { } answer || Substitute(expression, context) is not { Complete: true } outcome) return null;
        var lines = new List<SolveDisplayLine>();
        foreach (var step in outcome.Steps)
        {
            var shown = ProviderNotation.Present(step.Call);
            lines.Add(new($"Work out {(step.Call is FunctionExpression f ? f.Name : "the integral")} first.", new BinaryExpression("=", shown, ProviderNotation.Present(step.Result.Expression!))));
        }
        lines.Add(new("Put each answer in its place.", outcome.Substituted));
        if (!outcome.Substituted.Equals(answer)) lines.Add(new("Simplify.", answer));
        return new("Operations in an expression", expression, lines, [new BinaryExpression("=", expression, answer)], [], []);
    }

    private static ExpressionNode Rebuild(ExpressionNode node, SymbolicContext context, List<Step> steps, ref bool complete)
    {
        if (IsOperationCall(node))
        {
            var inner = node;
            if (node is FunctionExpression call)
            {
                var arguments = new List<ExpressionNode>();
                foreach (var argument in call.Arguments) arguments.Add(Rebuild(argument, context, steps, ref complete));
                inner = new FunctionExpression(call.Name, arguments);
            }
            var answer = inner is FunctionExpression fn && ProviderCalls.TryEvaluate(fn, context) is { } provided ? provided : CalculusCommands.TryEvaluate(inner, context);
            if (answer is { Status: SymbolicResultStatus.Evaluated, Expression: { } value })
            {
                steps.Add(new(inner, answer));
                return value;
            }
            complete = false;
            return inner;
        }
        switch (node)
        {
            case UnaryExpression u: return new UnaryExpression(u.Operator, Rebuild(u.Operand, context, steps, ref complete));
            case BinaryExpression b:
                var left = Rebuild(b.Left, context, steps, ref complete);
                return new BinaryExpression(b.Operator, left, Rebuild(b.Right, context, steps, ref complete));
            case FunctionExpression f:
                var args = new List<ExpressionNode>();
                foreach (var a in f.Arguments) args.Add(Rebuild(a, context, steps, ref complete));
                return new FunctionExpression(f.Name, args);
            default: return node;
        }
    }
}
