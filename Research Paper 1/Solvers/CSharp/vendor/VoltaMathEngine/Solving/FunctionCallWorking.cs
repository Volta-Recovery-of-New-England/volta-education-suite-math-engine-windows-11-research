using VoltaMathEngine.Expressions;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Solving;

/// <summary>
/// Works a call of a user-defined function: the call is first replaced by the function's definition with the arguments put in for the
/// variables, then the result is worked one operation at a time. The replacement is the expansion the application itself uses, so the
/// line shown is the expression that was evaluated.
/// </summary>
public static class FunctionCallWorking
{
    public static ArithmeticWorking.Result Work(ExpressionNode expression, SymbolTable symbols)
    {
        ArgumentNullException.ThrowIfNull(expression);
        ArgumentNullException.ThrowIfNull(symbols);
        var expansion = new UserDefinedFunctionService().Expand(expression, symbols);
        if (!expansion.IsSuccess || !expansion.IsInvocation || expansion.Expression is not { } expanded) return ArithmeticWorking.Work(expression);
        var rest = ArithmeticWorking.Work(expanded);
        var steps = new List<SolveDisplayLine> { new("Replace the call with the definition of the function, putting each argument in for its variable.", expanded) };
        steps.AddRange(rest.Steps);
        return new(steps, rest.Last, rest.Complete);
    }

    /// <summary>The worked display for a call that still has a free variable, such as f(g(x)): the definitions put in, then the result expanded and collected.</summary>
    public static SolveDisplay? Compose(ExpressionNode expression, SymbolTable symbols)
    {
        ArgumentNullException.ThrowIfNull(expression);
        ArgumentNullException.ThrowIfNull(symbols);
        var expansion = new UserDefinedFunctionService().Expand(expression, symbols);
        if (!expansion.IsSuccess || !expansion.IsInvocation || expansion.Expression is not { } expanded) return null;
        var lines = new List<SolveDisplayLine> { new("Replace each call with the definition of the function, putting each argument in for its variable.", expanded) };
        var answer = expanded;
        if (PolynomialAlgebra.Expand(expanded) is { Status: SymbolicResultStatus.Evaluated, Expression: { } collected } && !collected.Equals(expanded))
        {
            lines.Add(new("Multiply out and collect like terms.", collected));
            answer = collected;
        }
        string? source = null;
        try { source = ExpressionSourceSerializer.Serialize(answer); }
        catch (NotSupportedException) { }
        return new SolveDisplay("Composed", expression, lines, [new BinaryExpression("=", expression, answer)], [], source is null ? [] : [$"y = {source}"]);
    }
}
