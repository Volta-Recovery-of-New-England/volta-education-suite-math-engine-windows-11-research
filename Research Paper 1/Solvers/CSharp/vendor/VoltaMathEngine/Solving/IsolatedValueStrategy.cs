using VoltaMathEngine.Expressions;
using VoltaMathEngine.Verification;
using static VoltaMathEngine.Solving.SolverSupport;

namespace VoltaMathEngine.Solving;

/// <summary>
/// An equation that already has the unknown alone on one side and a constant expression on the other, such as x = ln(5) or x = root(3, 2). It is solved
/// as it stands, so a printed answer can be pasted back in as an equation and give the same answer.
/// </summary>
internal sealed class IsolatedValueStrategy : ISolveStrategy
{
    public string Id => "isolated-value";

    public StrategyOutcome Attempt(SolverRequest request, ExpressionNode left, ExpressionNode right)
    {
        var variable = request.Variable;
        var (value, other) = left is SymbolExpression { Name: var name } && name == variable ? (right, left) : right is SymbolExpression { Name: var rightName } && rightName == variable ? (left, right) : (null, null);
        if (value is null || other is null) return new Declined("the unknown is not alone on one side");
        if (Mentions(value, variable) || Symbols(value).Any()) return new Declined("the other side is not a constant expression");
        var approximation = Number(value, new Dictionary<string, ExpressionNode>());
        if (approximation is { } number && !double.IsFinite(number)) return new Declined("the other side has no finite value");
        return new Produced(EquationSolver.Finite(request, Id, [], [new Candidate(value, 1, approximation)]));
    }
}
