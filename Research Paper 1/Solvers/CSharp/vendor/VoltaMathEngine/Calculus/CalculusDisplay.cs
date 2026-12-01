using VoltaMathEngine.Expressions;
using VoltaMathEngine.Solving;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Ui;

namespace VoltaMathEngine.Calculus;

/// <summary>
/// What a calculus answer looks like on screen: the object that was asked about, the rule applied at each step with the expression it
/// led to, the result as an equation the layout engine can paint, and the conditions under which the result holds.
/// The steps are the ones the engine recorded while deciding the result, so the explanation cannot disagree with the answer.
/// </summary>
public static class CalculusDisplay
{
    public static SolveDisplay? Build(ExpressionNode expression, SymbolicResult result)
    {
        ArgumentNullException.ThrowIfNull(expression);
        ArgumentNullException.ThrowIfNull(result);
        // A numerical value from quadrature is incomplete but still an answer; its notes say it is not exact.
        var numericalAnswer = result is { Status: SymbolicResultStatus.Incomplete, Expression: NumericValueExpression };
        if (result.Expression is null || !numericalAnswer && result.Status is not (SymbolicResultStatus.Evaluated or SymbolicResultStatus.Conditional)) return null;
        var lines = new List<SolveDisplayLine>();
        if (expression is FunctionExpression { Name: var diffName, Arguments: [var diffSource, SymbolExpression diffVariable, var diffOrder] }
            && diffName.Equals("diff", StringComparison.OrdinalIgnoreCase))
        {
            var higher = new HigherDerivatives().Nth(diffSource, diffVariable.Name, diffOrder);
            if (higher.Chain.Length > 0)
            {
                foreach (var order in DerivativeTrace.Orders(higher))
                {
                    lines.Add(new SolveDisplayLine("Derivative of order " + order.Order + ": differentiate once more", order.After));
                    foreach (var step in order.Compressed)
                        lines.Add(new SolveDisplayLine(RuleName(step.RuleId) + ": " + step.Note, step.Output is { } o && !o.Equals(order.Before) ? o : null, 1));
                }
                var higherNotes = result.ValidityConditions.Select(static condition => "Valid where " + ReadableMathFormatter.Format(condition) + ".").ToList();
                return new SolveDisplay(Heading(expression), expression, lines, [new BinaryExpression("=", expression, result.Expression)], higherNotes, []);
            }
        }
        var steps = RecordedSteps(expression, result);
        foreach (var step in steps)
        {
            var math = step.Output is { } output && !output.Equals(expression) ? output : null;
            var caption = RuleName(step.RuleId) + ": " + step.Note;
            if (lines.Any(line => line.Caption == caption && Equals(line.Math, math))) continue;
            lines.Add(new SolveDisplayLine(caption, math));
        }
        var notes = result.ValidityConditions.Select(static condition => "Valid where " + ReadableMathFormatter.Format(condition) + ".").ToList();
        notes.AddRange(result.Notes ?? []);
        return new SolveDisplay(Heading(expression), expression, lines, [new BinaryExpression("=", expression, result.Expression)], notes, []);
    }

    /// <summary>A rule identifier such as product-rule, written as a name a person would say: Product rule.</summary>
    private static string RuleName(string ruleId)
    {
        var words = ruleId.Replace('-', ' ').Trim();
        return words.Length == 0 ? "Step" : char.ToUpperInvariant(words[0]) + words[1..];
    }

    private static string Heading(ExpressionNode expression) => expression switch
    {
        BoundExpression { Lower: not null } => "Definite integral",
        BoundExpression => "Indefinite integral",
        FunctionExpression function when function.Name.Equals("diff", StringComparison.OrdinalIgnoreCase) => "Derivative",
        _ => "Limit"
    };

    private static IReadOnlyList<CalculusRuleStep> RecordedSteps(ExpressionNode expression, SymbolicResult result)
    {
        switch (expression)
        {
            case BoundExpression { BinderKind: "integral" } integral when integral.Lower is null:
                return SymbolicIntegrator.Integrate(integral.Body, integral.BinderName).Steps;
            case BoundExpression { BinderKind: "integral" } integral:
                if (DefiniteIntegralRequest.FromObject(integral) is not { } request) return [];
                var definite = DefiniteIntegrator.Integrate(request);
                return [.. (definite.Antiderivative?.Steps ?? []), .. definite.Steps];
            case FunctionExpression call when call.Name.Equals("diff", StringComparison.OrdinalIgnoreCase) && call.Arguments.Length is 2 or 3 && call.Arguments[1] is SymbolExpression variable:
                if (call.Arguments.Length == 2) return new CalculusDifferentiator().Differentiate(call.Arguments[0], variable.Name).Steps;
                return [.. new HigherDerivatives().Nth(call.Arguments[0], variable.Name, call.Arguments[2]).Chain.SelectMany(static link => link.Steps)];
            case FunctionExpression call when CalculusCommands.LimitRequestFor(call) is { } limit:
                return CalculusLimits.Evaluate(limit).Steps;
            default:
                return [];
        }
    }
}
