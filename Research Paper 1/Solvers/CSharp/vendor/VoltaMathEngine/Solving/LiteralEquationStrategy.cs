using System.Collections.Immutable;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Verification;
using static VoltaMathEngine.Solving.SolverSupport;

namespace VoltaMathEngine.Solving;

/// <summary>
/// Literal equations: the unknown appears exactly once and every other letter is a parameter, as in A = pi*r^2 or z = (x - mu)/sigma.
/// The operations around the unknown are undone one at a time from the outside in. Division by a parameter and square roots of a
/// parameter expression become conditions on the answer, and the answer is re-checked at sample parameter values before it is returned.
/// </summary>
internal sealed class LiteralEquationStrategy : ISolveStrategy
{
    public string Id => "isolation";

    private const int MaximumBranches = 4;
    // Whole and small fractional values, so both products and exponentials stay in a range the evaluator resolves.
    private static readonly ExpressionNode[] SamplePool = [Int(3), Int(5), Int(7), Int(2), Int(11), Int(13), Int(4), Int(9), Int(6), Int(8), Int(12), Int(10),
        Div(Int(1), Int(2)), Div(Int(1), Int(3)), Div(Int(1), Int(4)), Div(Int(1), Int(5)), Div(Int(1), Int(10)), Div(Int(3), Int(2)), Div(Int(1), Int(20)), Div(Int(2), Int(3))];
    private const int RequiredSamples = 2;

    private enum ConditionKind { NonZero, NonNegative, Positive }

    /// <param name="Defined">True when failing the condition means the relation itself is undefined or has no real value there.</param>
    private sealed record Condition(ConditionKind Kind, ExpressionNode Expression, bool Defined);

    public StrategyOutcome Attempt(SolverRequest request, ExpressionNode left, ExpressionNode right)
    {
        var variable = request.Variable;
        var whole = Equation(left, right);
        var occurrences = whole.TraversePreOrder().OfType<SymbolExpression>().Count(s => s.Name == variable);
        if (occurrences != 1) return new Declined("the unknown does not appear exactly once");
        var parameters = Symbols(whole).Where(name => name != variable).ToList();
        var hasConstant = whole.TraversePreOrder().OfType<NamedConstantExpression>().Any();
        var hasRadicalPower = whole.TraversePreOrder().OfType<BinaryExpression>().Any(b => b.Operator == "^" && Mentions(b.Left, variable) && UnitFractionIndex(b.Right) is not null);
        if (parameters.Count == 0 && !hasConstant && !hasRadicalPower) return new Declined("no parameters or constants are present");

        var path = Mentions(left, variable) ? left : right;
        var others = new List<ExpressionNode> { ReferenceEquals(path, left) ? right : left };
        var conditions = new List<Condition>();
        // A divisor on the side that does not hold the unknown has to be nonzero for the equation to mean anything.
        foreach (var division in others[0].TraversePreOrder().OfType<BinaryExpression>().Where(static b => b.Operator == "/"))
            if (!RequireNonZero(division.Right, conditions, defined: true, out var denominatorReason)) return new Declined(denominatorReason);
        var steps = new List<SolveStep>();
        var current = path;

        while (current is not SymbolExpression)
        {
            var before = Equation(current, others[0]);
            switch (current)
            {
                case UnaryExpression { Operator: "-" } negation:
                    others = [.. others.Select(Neg)];
                    current = negation.Operand;
                    break;
                case BinaryExpression { Operator: "+" } sum:
                {
                    var inside = Mentions(sum.Left, variable);
                    var moved = inside ? sum.Right : sum.Left;
                    others = [.. others.Select(o => Sub(o, moved))];
                    current = inside ? sum.Left : sum.Right;
                    break;
                }
                case BinaryExpression { Operator: "-" } difference:
                    if (Mentions(difference.Left, variable))
                    {
                        others = [.. others.Select(o => Add(o, difference.Right))];
                        current = difference.Left;
                    }
                    else
                    {
                        others = [.. others.Select(o => Sub(difference.Left, o))];
                        current = difference.Right;
                    }
                    break;
                case BinaryExpression { Operator: "*" } product:
                {
                    var inside = Mentions(product.Left, variable);
                    var factor = inside ? product.Right : product.Left;
                    if (!RequireNonZero(factor, conditions, defined: false, out var reason)) return new Declined(reason);
                    others = [.. others.Select(o => Div(o, factor))];
                    current = inside ? product.Left : product.Right;
                    break;
                }
                case BinaryExpression { Operator: "/" } quotient when Mentions(quotient.Left, variable):
                    if (!RequireNonZero(quotient.Right, conditions, defined: true, out var divisorReason)) return new Declined(divisorReason);
                    others = [.. others.Select(o => Mul(o, quotient.Right))];
                    current = quotient.Left;
                    break;
                case BinaryExpression { Operator: "/" } quotient:
                    if (!RequireNonZero(quotient.Left, conditions, defined: false, out var numeratorReason)) return new Declined(numeratorReason);
                    foreach (var o in others)
                        if (!RequireNonZero(o, conditions, defined: false, out var valueReason)) return new Declined(valueReason);
                    others = [.. others.Select(o => Div(quotient.Left, o))];
                    current = quotient.Right;
                    break;
                case BinaryExpression { Operator: "^", Right: LiteralExpression { LiteralKind: LiteralKind.Integer, Value: var exponentText } } power
                    when Mentions(power.Left, variable):
                {
                    if (!int.TryParse(exponentText, out var n) || n < 2 || n % 2 != 0) return new Declined("only even whole-number powers of the unknown can be undone in the reals");
                    foreach (var o in others) conditions.Add(new(ConditionKind.NonNegative, o, Defined: true));
                    var roots = others.Select(o => n == 2 ? Fn("sqrt", o) : Fn("root", Int(n), o)).ToList();
                    others = [.. roots, .. roots.Select(Neg)];
                    if (others.Count > MaximumBranches) return new Declined("too many sign branches");
                    current = power.Left;
                    break;
                }
                case BinaryExpression { Operator: "^" } exponential when Mentions(exponential.Right, variable) && !Mentions(exponential.Left, variable):
                {
                    var isE = exponential.Left is NamedConstantExpression { Name: "e" };
                    if (!isE && !RequireUsableBase(exponential.Left, conditions, out var baseReason)) return new Declined(baseReason);
                    foreach (var o in others) conditions.Add(new(ConditionKind.Positive, o, Defined: true));
                    others = [.. others.Select(o => isE ? Fn("ln", o) : Div(Fn("ln", o), Fn("ln", exponential.Left)))];
                    current = exponential.Right;
                    break;
                }
                case BinaryExpression { Operator: "^" } unitRoot when Mentions(unitRoot.Left, variable) && UnitFractionIndex(unitRoot.Right) is { } index:
                    // x^(1/n) = v: undo with the nth power. An even root only takes values that are not negative; an odd root takes any.
                    if (index % 2 == 0) foreach (var o in others) conditions.Add(new(ConditionKind.NonNegative, o, Defined: true));
                    others = [.. others.Select(o => Pow(o, Int(index)))];
                    current = unitRoot.Left;
                    break;
                case BinaryExpression { Operator: "^" } rooted when Mentions(rooted.Left, variable) && !Mentions(rooted.Right, variable) && rooted.Right is not LiteralExpression:
                {
                    if (!RequireNonZero(rooted.Right, conditions, defined: false, out var exponentReason)) return new Declined(exponentReason);
                    foreach (var o in others) conditions.Add(new(ConditionKind.Positive, o, Defined: true));
                    others = [.. others.Select(o => Pow(o, Div(Int(1), rooted.Right)))];
                    current = rooted.Left;
                    break;
                }
                case FunctionExpression { Name: "exp", Arguments: [var exponent] } when Mentions(exponent, variable):
                    foreach (var o in others) conditions.Add(new(ConditionKind.Positive, o, Defined: true));
                    others = [.. others.Select(o => Fn("ln", o))];
                    current = exponent;
                    break;
                case FunctionExpression { Name: "ln", Arguments: [var argument] } when Mentions(argument, variable):
                    others = [.. others.Select(o => Fn("exp", o))];
                    current = argument;
                    break;                case FunctionExpression { Name: "sqrt", Arguments: [var radicand] } when Mentions(radicand, variable):
                    foreach (var o in others) conditions.Add(new(ConditionKind.NonNegative, o, Defined: true));
                    others = [.. others.Select(o => Pow(o, Int(2)))];
                    current = radicand;
                    break;
                default:
                    return new Declined("an operation around the unknown cannot be undone exactly");
            }
            steps.Add(EquationSolver.Step("undo-operation", SolverTransformationKind.EquivalencePreserving, before, Equation(current, others[0]),
                "Undid the outermost operation around " + variable + "."));
        }

        var values = others.Select(static o => Symbols(o).Any() ? o : VoltaMathEngine.Symbolics.AlgebraicNormalizer.Normalize(o).Expression)
            .DistinctBy(static o => o.CanonicalForm).ToList();
        // A condition with no symbols is already decided: drop it when it holds, and report no solution when it fails.
        foreach (var constant in conditions.Where(static c => !Symbols(c.Expression).Any()).ToList())
        {
            conditions.Remove(constant);
            if (Number(constant.Expression, new Dictionary<string, ExpressionNode>()) is not { } v) return new Declined("a constant condition could not be evaluated");
            var holds = constant.Kind switch { ConditionKind.NonZero => v != 0, ConditionKind.NonNegative => v >= 0, _ => v > 0 };
            if (!holds) return new Produced(EquationSolver.Decide(request, Id, new EmptySolutionSet(), steps, completeness: SolutionCompleteness.ProvenComplete,
                note: "The conditions on the answer fail, so no real value works."));
        }
        var check = SelfCheck(left, right, variable, parameters, values, conditions);
        if (check is { } failure) return new Declined(failure);

        var entries = values.Select(value => new SolutionEntry(value, 1, SolutionVerification.VerifiedByResidual)).ToImmutableArray();
        SolutionSet set = new FiniteSolutionSet(entries);
        var distinctConditions = conditions.DistinctBy(static c => c.Kind + c.Expression.CanonicalForm).ToList();
        var complete = distinctConditions.All(static c => c.Defined);
        if (distinctConditions.Count > 0)
        {
            var holds = distinctConditions.Select(Predicate).Aggregate(static (a, b) => new BinaryExpression("and", a, b));
            SolutionSet otherwise = complete
                ? new EmptySolutionSet()
                : new UnresolvedSolutionSet("The conditions on the parameters fail, so the equation degenerates and needs a separate analysis.");
            set = new ConditionalSolutionSet([new(holds, set), new(Negate(holds), otherwise)]);
        }
        return new Produced(EquationSolver.Decide(request, Id, set, steps, completeness: complete ? SolutionCompleteness.ProvenComplete : SolutionCompleteness.SearchLimited,
            note: "Solved by undoing each operation around the unknown; the answer was re-checked at sample parameter values."));
    }

    /// <summary>
    /// n when the exponent is exactly the constant 1/n for a whole n from 2 to 12, else null. The test is exact: an exponent that is
    /// merely close to 1/n is a different power, and raising both sides to n would produce a value that does not solve the equation.
    /// </summary>
    private static int? UnitFractionIndex(ExpressionNode exponent)
    {
        // A typed decimal such as 0.25 is read as its exact fraction, so 0.25 is 1/4 while 0.3333333334 is not 1/3.
        if (EquationSolver.ConstantValue(RelationSolveText.ExactDecimals(exponent)) is not { } value) return null;
        return value.Numerator.IsOne && value.Denominator >= 2 && value.Denominator <= 12 ? (int)value.Denominator : null;
    }

    private static bool RequireNonZero(ExpressionNode expression, List<Condition> conditions, bool defined, out string reason)
    {
        reason = "";
        if (!Symbols(expression).Any())
        {
            var value = Number(expression, new Dictionary<string, ExpressionNode>());
            if (value is null) { reason = "a constant factor could not be evaluated"; return false; }
            if (value == 0) { reason = "the equation divides by zero"; return false; }
            return true;
        }
        conditions.Add(new(ConditionKind.NonZero, expression, defined));
        return true;
    }

    /// <summary>A base that is a constant must be positive and not one; a parametric base adds those as conditions.</summary>
    private static bool RequireUsableBase(ExpressionNode expression, List<Condition> conditions, out string reason)
    {
        reason = "";
        if (!Symbols(expression).Any())
        {
            var value = Number(expression, new Dictionary<string, ExpressionNode>());
            if (value is null || value <= 0 || value == 1) { reason = "the base of the power is not a usable positive constant"; return false; }
            return true;
        }
        conditions.Add(new(ConditionKind.Positive, expression, Defined: true));
        conditions.Add(new(ConditionKind.NonZero, Sub(expression, Int(1)), Defined: false));
        return true;
    }

    private static ExpressionNode Predicate(Condition condition)
        => condition.Kind switch
        {
            ConditionKind.NonZero => new BinaryExpression("!=", condition.Expression, Int(0)),
            ConditionKind.NonNegative => new BinaryExpression(">=", condition.Expression, Int(0)),
            _ => new BinaryExpression(">", condition.Expression, Int(0))
        };

    internal static ExpressionNode Negate(ExpressionNode holds)
        => holds is BinaryExpression { Operator: "and" } conjunction
            ? new BinaryExpression("or", Negate(conjunction.Left), Negate(conjunction.Right))
            : holds is BinaryExpression { Operator: "!=" } nonzero ? new BinaryExpression("==", nonzero.Left, nonzero.Right)
            : holds is BinaryExpression { Operator: ">=" } nonnegative ? new BinaryExpression("<", nonnegative.Left, nonnegative.Right)
            : holds is BinaryExpression { Operator: ">" } positive ? new BinaryExpression("<=", positive.Left, positive.Right)
            : new UnaryExpression("not", holds);

    /// <summary>
    /// Substitutes sample parameter values. At least one sample must satisfy every condition, and every answer must satisfy the original
    /// equation there. Returns the reason for refusing, or null.
    /// </summary>
    private static string? SelfCheck(ExpressionNode left, ExpressionNode right, string variable, IReadOnlyList<string> parameters,
        IReadOnlyList<ExpressionNode> values, IReadOnlyList<Condition> conditions)
    {
        var verified = 0;
        for (var sample = 0; sample < SamplePool.Length; sample++)
        {
            var assignment = new Dictionary<string, ExpressionNode>();
            for (var i = 0; i < parameters.Count; i++) assignment[parameters[i]] = SamplePool[(i * 5 + sample) % SamplePool.Length];
            if (!conditions.All(condition => Number(condition.Expression, assignment) is { } v && (condition.Kind switch { ConditionKind.NonZero => v != 0, ConditionKind.NonNegative => v >= 0, _ => v > 0 }))) continue;
            var wellConditioned = true;
            foreach (var value in values)
            {
                var x = Number(value, assignment);
                if (x is null) return "an answer could not be evaluated at sample parameter values";
                if (Math.Abs(x.Value) is < 1e-4 or > 1e8) { wellConditioned = false; break; }
                var trial = new Dictionary<string, ExpressionNode>(assignment) { [variable] = new NumericValueExpression(NumericValue.Approximate(x.Value)) };
                var l = Number(left, trial);
                var r = Number(right, trial);
                if (l is null || r is null) { wellConditioned = false; break; }
                if (Math.Max(Math.Abs(l.Value), Math.Abs(r.Value)) is < 1e-4 or > 1e8) { wellConditioned = false; break; }
                if (IsSensitive(left, right, variable, trial, x.Value, l.Value, r.Value)) { wellConditioned = false; break; }
                if (Math.Abs(l.Value - r.Value) > 1e-8 * (1 + Math.Abs(l.Value) + Math.Abs(r.Value))) return "an answer failed the check against the original equation";
            }
            if (wellConditioned) verified++;
        }
        return verified < RequiredSamples ? "too few well-conditioned sample parameter values satisfy the conditions of the answer" : null;
    }

    /// <summary>
    /// True when a tiny change of the unknown moves the residual far more than the values themselves, so rounding in the evaluator
    /// would decide the comparison rather than the answer. Such samples say nothing for or against the answer.
    /// </summary>
    private static bool IsSensitive(ExpressionNode left, ExpressionNode right, string variable, IReadOnlyDictionary<string, ExpressionNode> trial,
        double x, double l, double r)
    {
        var step = 1e-6 * (1 + Math.Abs(x));
        var shifted = new Dictionary<string, ExpressionNode>(trial) { [variable] = new NumericValueExpression(NumericValue.Approximate(x + step)) };
        var l2 = Number(left, shifted);
        var r2 = Number(right, shifted);
        if (l2 is null || r2 is null) return true;
        var slope = Math.Abs((l2.Value - r2.Value) - (l - r)) / step;
        return slope * (1 + Math.Abs(x)) > 1e3 * (1 + Math.Abs(l) + Math.Abs(r));
    }
}