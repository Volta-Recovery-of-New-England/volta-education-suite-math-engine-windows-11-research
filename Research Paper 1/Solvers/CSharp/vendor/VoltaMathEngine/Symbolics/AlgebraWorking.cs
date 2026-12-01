using VoltaMathEngine.Expressions;
using VoltaMathEngine.Solving;
using VoltaMathEngine.Ui;

namespace VoltaMathEngine.Symbolics;

/// <summary>
/// The worked display for expand, factor and simplify. Each line says what was done and is backed by a computation: the
/// factored form is checked by multiplying it back out, and a cancelled fraction shows the factored numerator and denominator
/// the cancellation came from. A line whose check does not hold is not shown.
/// </summary>
public static class AlgebraWorking
{
    public static SolveDisplay? Build(string command, ExpressionNode operand, SymbolicResult result)
    {
        ArgumentNullException.ThrowIfNull(operand);
        ArgumentNullException.ThrowIfNull(result);
        if (result.Expression is null || result.Status is not (SymbolicResultStatus.Evaluated or SymbolicResultStatus.Conditional)) return null;
        var answer = result.Expression;
        var lines = new List<SolveDisplayLine>();
        switch (result.Operation)
        {
            case "expand":
                lines.Add(new("Multiply out every product and every power of a sum with the distributive law, then add the matching terms.", answer));
                break;
            case "factor":
                lines.Add(new("Take out the factor every term shares, then split what is left into factors that cannot be broken down further over the rationals.", answer));
                if (PolynomialAlgebra.Expand(answer) is { Status: SymbolicResultStatus.Evaluated, Expression: { } back } && back.Equals(PolynomialAlgebra.Expand(operand).Expression))
                    lines.Add(new("Check: multiplying the factors back out gives the original polynomial.", back));
                break;
            case "simplify-cancel":
                if (operand is BinaryExpression { Operator: "/", Left: var top, Right: var bottom }
                    && PolynomialAlgebra.Factor(top).Expression is { } factoredTop && PolynomialAlgebra.Factor(bottom).Expression is { } factoredBottom)
                    lines.Add(new("Factor the numerator and the denominator.", new BinaryExpression("/", factoredTop, factoredBottom)));
                lines.Add(new("Cancel the factor the numerator and denominator share.", answer));
                break;
            case "simplify-collect":
                lines.Add(new("Collect like terms.", answer));
                break;
            default:
                return null;
        }
        var notes = result.ValidityConditions.Select(static condition => "Valid where " + ReadableMathFormatter.Format(condition) + ".").ToList();
        var heading = command switch { "expand" => "Expanded", "factor" => "Factored", _ => "Simplified" };
        return new SolveDisplay(heading, operand, lines, [new BinaryExpression("=", operand, answer)], notes, []);
    }
}
