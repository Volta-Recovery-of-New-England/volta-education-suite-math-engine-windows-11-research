using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Symbolics;

/// <summary>
/// How a provider's answer is written as the Solution of its working. A solver hands back vectors, bare class names and implicit relations in the shape that is easiest to compute with;
/// the person reading the working is shown what they would write on paper: y = 0 and y = 1 for the equilibria, F(x, y) = C for an exact equation, mu = y for an integrating factor,
/// the left side equal to the right side for an implicit relation. A result with no better form here is shown as the call equal to its value.
/// </summary>
internal static class ProviderAnswerForm
{
    /// <summary>The relations to show, and extra plain lines about them; null when the answer has no special form.</summary>
    internal static (IReadOnlyList<ExpressionNode> Answers, IReadOnlyList<string> Notes)? For(ExpressionNode call, SymbolicResult result)
    {
        if (result.Expression is not { } value || call is not FunctionExpression function) return null;
        var vector = value as FunctionExpression is { Name: "vector" } v ? v : null;
        switch (result.Operation)
        {
            case "ode-homogeneous" or "ode-separable-solve" when vector is { Arguments.Length: 2 }:
                return ([Eq(vector.Arguments[0], vector.Arguments[1])], []);
            case "ode-exact" when vector is { Arguments.Length: 2 }:
                return ([Eq(vector.Arguments[0], vector.Arguments[1])], []);
            case "ode-matrix-exponential" when function.Arguments.Length == 2:
                return ([Eq(new BinaryExpression("^", Calculus.Ex.E, new BinaryExpression("*", Sym("A"), function.Arguments[1])), value)], []);
            case "ode-integrating-factor":
            {
                // the factor makes the equation exact, so the potential it leads to is part of the answer
                if (function.Arguments.Length == 4 && !(Calculus.Ex.TryRational(value, out var one) && one == Numerics.Rational.One)
                    && ProviderCalls.TryEvaluate((FunctionExpression)Calculus.Ex.Fn("odeexact", DifferentialEquations.OdeOperations.Simplify(Calculus.Ex.Mul(value, function.Arguments[0])), DifferentialEquations.OdeOperations.Simplify(Calculus.Ex.Mul(value, function.Arguments[1])), function.Arguments[2], function.Arguments[3]), new SymbolicContext(AssumptionContext.Empty)) is { IsSuccess: true, Expression: FunctionExpression { Name: "vector", Arguments.Length: 2 } exact })
                    return ([Eq(Sym("mu"), value), Eq(exact.Arguments[0], exact.Arguments[1])], []);
                return ([Eq(Sym("mu"), value)], []);
            }
            case "ode-equilibria" when vector is { Arguments.Length: > 0 } && function.Arguments.Length > 1:
                return ([.. vector.Arguments.Select(root => Eq(function.Arguments[1], root))], []);
            case "ode-characteristic-roots" when vector is { Arguments.Length: > 0 }:
                return ([.. vector.Arguments.Distinct().Select(root => Eq(Sym("r"), root))], []);
            case "ode-phase-line" when vector is { Arguments.Length: > 0 } && function.Arguments.Length > 1 && vector.Arguments.All(static a => a is FunctionExpression { Name: "vector", Arguments.Length: 2 }):
            {
                var rows = vector.Arguments.Cast<FunctionExpression>().ToList();
                var notes = rows.Select(row => Readable.Format(function.Arguments[1]) + " = " + Readable.Format(row.Arguments[0]) + " is " + Words(row.Arguments[1]) + ".").ToList();
                return ([.. rows.Select(row => Eq(function.Arguments[1], row.Arguments[0]))], notes);
            }
            case "ode-classify" when vector is { Arguments.Length: 4 }:
            {
                var names = new[] { "autonomy", "linearity", "homogeneity", "separability" };
                var classes = vector.Arguments.Select(Words).ToList();
                var known = classes.Where(static c => c != "unknown").ToList();
                var notes = new List<string>();
                if (known.Count > 0)
                    notes.Add("The equation is " + (known.Count == 1 ? known[0] : string.Join(", ", known.Take(known.Count - 1)) + " and " + known[^1]) + ".");
                notes.AddRange(classes.Select((c, i) => (c, i)).Where(static p => p.c == "unknown").Select(p => "Its " + names[p.i] + " was not decided."));
                return ([.. vector.Arguments.Select((part, i) => Eq(Sym(names[i]), Sym(Token(part))))], notes);
            }
            case "ode-stability-1d" when value is SymbolExpression label && function.Arguments.Length == 3:
            {
                var notes = new List<string> { Readable.Format(function.Arguments[1]) + " = " + Readable.Format(function.Arguments[2]) + " is " + Words(label) + "." };
                if (DifferentialEquations.OdeOperations.Diff(function.Arguments[0], ((SymbolExpression)function.Arguments[1]).Name) is { } slope
                    && DifferentialEquations.OdeOperations.TryNumber(DifferentialEquations.OdeOperations.Simplify(Calculus.Ex.Substitute(slope, ((SymbolExpression)function.Arguments[1]).Name, function.Arguments[2])), out var rate))
                    notes.Add("The slope of f there is " + Readable.Format(Calculus.Ex.Literal(rate)) + ".");
                return ([Eq(Sym("stability"), Sym(Token(label)))], notes);
            }
            case "ode-linear-stability" when value is SymbolExpression kind:
                return ([Eq(Sym("type"), Sym(Token(kind)))], ["The origin is a " + Words(kind) + "."]);
            case "numerical-integral" or "numerical-root" or "numerical-derivative" or "numerical-minimum"
                when NumericalMethods.NumericalOperations.TryConstant(value, out var measured) && NumericalMethods.NumericalWorking.ClosedForm(measured) is { } closed:
                return ([Eq(call, value), Eq(call, closed.Form)], [$"The decimal agrees with this closed form to {closed.Digits} digits. It is recognised from the digits, not proved."]);
            default:
                return null;
        }
    }

    private static ExpressionNode Eq(ExpressionNode left, ExpressionNode right) => new BinaryExpression("=", left, right);

    /// <summary>A symbol cannot hold a space, so a class name stays one underscored word on the relation and is written out in words in the note beside it.</summary>
    private static string Token(ExpressionNode node) => Words(node).Replace(' ', '_');

    private static ExpressionNode Sym(string name) => new SymbolExpression(name);

    /// <summary>A solver's class name as words: unstablespiral and stable_node read as "unstable spiral" and "stable node", notseparable as "not separable".</summary>
    private static string Words(ExpressionNode node)
    {
        var text = node is SymbolExpression symbol ? symbol.Name.Replace('_', ' ').Replace('-', ' ') : Readable.Format(node);
        foreach (var prefix in new[] { "unstable", "stable", "not", "non" })
            if (text.StartsWith(prefix, StringComparison.Ordinal) && text.Length > prefix.Length && text[prefix.Length] != ' ' && prefix is not "non")
                return prefix + " " + text[prefix.Length..];
        return text;
    }

    private static class Readable
    {
        internal static string Format(ExpressionNode node) => Ui.ReadableMathFormatter.Format(node);
    }
}
