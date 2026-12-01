using System.Collections.Immutable;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Verification;
using static VoltaMathEngine.Solving.SolverSupport;

namespace VoltaMathEngine.Solving;

/// <summary>
/// Equations that are polynomial of degree two or more in one elementary expression of the unknown, such as cos(x)^2 = 1/4 or
/// 4^x - 3*2^x + 2 = 0. The expression is replaced by a fresh symbol, the polynomial is solved exactly, and each rational root is
/// handed back to the dispatcher as an equation for the original expression.
/// </summary>
internal sealed class SubstitutionStrategy : ISolveStrategy
{
    public string Id => "substitution";

    private static readonly string[] Elementary = ["sin", "cos", "tan", "exp", "ln", "log", "sqrt", "abs", "sinh", "cosh", "tanh"];

    public StrategyOutcome Attempt(SolverRequest request, ExpressionNode left, ExpressionNode right)
    {
        var variable = request.Variable;
        var f = Sub(left, right);
        var atoms = f.TraversePreOrder().Where(node => IsAtom(node, variable)).GroupBy(static node => node.CanonicalForm).ToList();
        if (atoms.Count != 1) return new Declined("not a polynomial in a single elementary expression of the unknown");
        var atom = atoms[0].First();

        var symbol = EquationSolver.FreshParameter(Symbols(f).Append(variable));
        var replaced = Replace(f, atom, new SymbolExpression(symbol));
        if (Mentions(replaced, variable)) return new Declined("the unknown appears outside the repeated expression");
        if (!TryPolynomial(replaced, out var polynomial) || Symbols(replaced).Any(name => name != symbol)) return new Declined("not a polynomial with rational coefficients in the repeated expression");
        if (polynomial.DegreeIn(symbol) < 2) return new Declined("the polynomial in the repeated expression is not of degree two or more");

        var roots = PolynomialSolutions.Candidates(polynomial, symbol, request, Equation(left, right));
        if (roots.MissingProvider is { } provider) return new Produced(SolveResult.ProviderMissing(request, Id, provider));
        if (roots.Candidates.Any(static c => c.RationalValue is null)) return new Declined("a root of the polynomial in the repeated expression is not rational");

        var steps = new List<SolveStep>
        {
            EquationSolver.Step("substitute-expression", SolverTransformationKind.EquivalencePreserving, Equation(left, right), Equation(polynomial.ToExpression(), Int(0)),
                $"Replaced {atom.CanonicalForm} by {symbol} and solved the polynomial in {symbol}.")
        };
        var entries = new List<SolutionEntry>();
        var families = new List<SolutionFamily>();
        var rejected = new List<RejectedCandidate>();
        var complete = true;
        foreach (var root in roots.Candidates)
        {
            var value = root.RationalValue!.Value;
            var branch = new SolverRequest(Equation(atom, Num(value)), request.Targets, request.Domain, request.Assumptions, request.SearchScope, request.Preference, request.Profile, request.NumericalRoots);
            var sub = EquationSolver.Solve(branch);
            steps.Add(EquationSolver.Step("solve-for-expression", SolverTransformationKind.EquivalencePreserving, Equation(atom, Num(value)), Equation(Sym(variable), Sym(variable)),
                sub.Status == SolveStatus.Solved ? $"Solved {atom.CanonicalForm} = {value} with the {sub.Strategy} strategy." : $"Could not solve {atom.CanonicalForm} = {value}."));
            if (sub.Status != SolveStatus.Solved) return new Declined($"the equation {atom.CanonicalForm} = {value} could not be solved exactly");
            complete &= sub.Completeness == SolutionCompleteness.ProvenComplete;
            rejected.AddRange(sub.Rejected);
            switch (sub.Solutions)
            {
                case EmptySolutionSet: break;
                case FiniteSolutionSet finite: entries.AddRange(finite.Entries.Select(e => e with { Multiplicity = e.Multiplicity * root.Multiplicity })); break;
                case FamilySolutionSet family: families.AddRange(family.Families); break;
                default: return new Declined("a branch of the substitution is not a list of points or families");
            }
        }
        if (entries.Count > 0 && families.Count > 0) return new Declined("the branches mix single points with periodic families");

        SolutionSet set = families.Count > 0 ? new FamilySolutionSet([.. families])
            : entries.Count > 0 ? SolutionSetOperations.MergeMultiplicities(new FiniteSolutionSet([.. entries]))
            : new EmptySolutionSet();
        return new Produced(EquationSolver.Decide(request, Id, set, steps, rejected, complete ? SolutionCompleteness.ProvenComplete : SolutionCompleteness.SearchLimited,
            "Each root of the polynomial in the repeated expression was solved separately, and the answers were combined."));
    }

    private static bool IsAtom(ExpressionNode node, string variable)
        => node switch
        {
            FunctionExpression { Arguments.Length: 1 } function => Elementary.Contains(function.Name) && Mentions(function, variable),
            BinaryExpression { Operator: "^" } power => !Mentions(power.Left, variable) && Mentions(power.Right, variable),
            _ => false
        };

    private static ExpressionNode Replace(ExpressionNode node, ExpressionNode atom, ExpressionNode with)
    {
        if (node.CanonicalForm == atom.CanonicalForm) return with;
        return node switch
        {
            BinaryExpression binary => new BinaryExpression(binary.Operator, Replace(binary.Left, atom, with), Replace(binary.Right, atom, with)),
            UnaryExpression unary => new UnaryExpression(unary.Operator, Replace(unary.Operand, atom, with)),
            FunctionExpression function => new FunctionExpression(function.Name, function.Arguments.Select(argument => Replace(argument, atom, with)).ToArray()),
            _ => node
        };
    }
}
