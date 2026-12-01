using System.Globalization;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Parsing;
using VoltaMathEngine.Ui;

namespace VoltaMathEngine.Solving;

/// <summary>The outcome of solving typed text: the solver result when the text was read, and the lines to show.</summary>
public sealed record RelationSolveOutcome(SolveResult? Result, IReadOnlyList<string> Lines, bool Understood, SolveDisplay? Display = null);

/// <summary>
/// Reads typed text as an equation, inequality or system, runs it through the shared solver and describes the answer.
/// A single relation with several symbols is solved for x when x is present, otherwise for the first symbol alphabetically.
/// Systems are solved for every symbol.
/// </summary>
public static class RelationSolveText
{
    /// <summary>A typed decimal such as 1.25 is the exact fraction 5/4 for solving, so decimal equations are solved exactly.</summary>
    internal static ExpressionNode ExactDecimals(ExpressionNode node)
    {
        if (node is LiteralExpression { LiteralKind: LiteralKind.Decimal, Value: var text } && decimal.TryParse(text, NumberStyles.Float, CultureInfo.InvariantCulture, out var number))
        {
            var scale = (decimal.GetBits(number)[3] >> 16) & 0xFF;
            var denominator = System.Numerics.BigInteger.Pow(10, scale);
            var numerator = new System.Numerics.BigInteger(number * (decimal)Math.Pow(10, scale));
            var exact = new Numerics.Rational(numerator, denominator);
            return exact.Denominator.IsOne ? LiteralExpression.Integer(exact.Numerator) : new NumericValueExpression(Numerics.NumericValue.Rational(exact));
        }
        if (node.Children.IsDefaultOrEmpty) return node;
        var children = node.Children.Select(ExactDecimals).ToArray();
        return Symbolics.SymbolicTraversal.Rebuild(node, System.Collections.Immutable.ImmutableArray.Create(children));
    }

    public static RelationSolveOutcome Solve(string text, SolveDomain domain = SolveDomain.Real)
    {
        if (string.IsNullOrWhiteSpace(text)) return new(null, ["Type an equation, an inequality or a system such as x^2 - 4 = 0."], false);
        var parsed = new MathExpressionParser().Parse(text);
        if (parsed.Expression is null) return new(null, ["That could not be read as an equation. Check the brackets and operators."], false);
        // solve(relation, v) for a variable the solver would not pick on its own keeps the call, and v is the unknown.
        string? requested = null;
        if (parsed.Expression is FunctionExpression { Name: var callName, Arguments: [var relationArgument, SymbolExpression requestedSymbol] } && callName.Equals("solve", StringComparison.OrdinalIgnoreCase) && IsRelation(relationArgument))
        {
            parsed = parsed with { Expression = relationArgument };
            requested = requestedSymbol.Name;
        }
        parsed = parsed with { Expression = ExactDecimals(parsed.Expression) };
        if (InfinityArithmetic.Compare(parsed.Expression) is { } comparison) return new(null, comparison.Split("\n\n"), true);
        if (InfinityArithmetic.MentionsInfinity(parsed.Expression))
        {
            var (resolved, constant) = ResolveInfinityBounds(parsed.Expression);
            const string bound = "Infinity is not a real number, so a real x is always below ∞ and above −∞.";
            if (constant == true) return new(null, ["True for every real number", bound], true);
            if (constant == false) return new(null, ["No real solution", bound], true);
            if (resolved is not null && !ReferenceEquals(resolved, parsed.Expression)) return Solve(ExpressionSourceSerializer.Serialize(resolved), domain);
        }
        if (BareOperand(parsed.Expression) is { } bare)
            return new(null, [$"{ReadableMathFormatter.Format(bare)} is an expression, not an equation or an inequality, so it cannot be joined with and or or.", "Give it a right-hand side, such as {0} = 0, or substitute the value into it.".Replace("{0}", ReadableMathFormatter.Format(bare))], false);
        var symbols = SolverSupport.Symbols(parsed.Expression).OrderBy(static s => s, StringComparer.Ordinal).ToList();
        if (symbols.Count == 0)
        {
            return Truth(parsed.Expression) is { } truth
                ? new(null, [truth ? "True" : "False"], true)
                : new(null, ["There is no variable to solve for, and this is not a comparison of numbers."], false);
        }
        var isSystem = SystemSolver.Equations(parsed.Expression).Count > 1;
        if (requested is not null && !symbols.Contains(requested))
            return new(null, [$"The equation does not contain {requested}, so there is nothing to solve for."], false);
        var targets = isSystem ? symbols : [requested ?? (symbols.Contains("x") ? "x" : symbols[0])];
        var result = RelationSolver.Solve(new SolverRequest(parsed.Expression, targets, domain));
        var lines = new List<string>();
        var forText = string.Join(", ", targets);
        var onlyComplex = false;
        if (domain == SolveDomain.Real && result.Status == SolveStatus.Solved && result.Solutions is EmptySolutionSet && !isSystem
            && RelationSolver.Solve(new SolverRequest(parsed.Expression, targets, SolveDomain.Complex)) is { Status: SolveStatus.Solved, Solutions: FiniteSolutionSet { Entries.Length: > 0 } } complex)
        {
            result = complex;
            onlyComplex = true;
        }
        lines.Add(result.Status switch
        {
            SolveStatus.Solved when onlyComplex => $"No real solution. Solved for {forText} over the complex numbers",
            SolveStatus.Solved => $"Solved for {forText}",
            SolveStatus.Partial => $"Partly solved for {forText}. These answers are valid but may not be all of them.",
            SolveStatus.ProviderUnavailable => $"Cannot solve for {forText} yet. It needs a solver that is not installed.",
            _ => $"Cannot solve for {forText} with the methods available."
        });
        if (result.Status is SolveStatus.Solved or SolveStatus.Partial) lines.AddRange(Describe(result.Solutions));
        else if (result.FallbackReason is { Length: > 0 } reason) lines.Add(reason);
        if (symbols.Count > 1 && !isSystem) lines.Add($"Other symbols ({string.Join(", ", symbols.Where(s => !targets.Contains(s)))}) were treated as constants.");
        return new(result, lines, true, SolveDisplayBuilder.Build(result, lines[0]));
    }

    /// <summary>Settles comparisons of a real number against infinity (x &lt; inf is always true) and drops them from "and" and "or" chains.</summary>
    private static (ExpressionNode? Node, bool? Value) ResolveInfinityBounds(ExpressionNode expression)
    {
        if (expression is BinaryExpression { Operator: "and" or "&&" or "or" or "||" } joined)
        {
            var isAnd = joined.Operator is "and" or "&&";
            var (leftNode, leftValue) = ResolveInfinityBounds(joined.Left);
            var (rightNode, rightValue) = ResolveInfinityBounds(joined.Right);
            if (leftValue == !isAnd || rightValue == !isAnd) return (null, !isAnd);
            if (leftValue == isAnd) return (rightNode, rightValue);
            if (rightValue == isAnd) return (leftNode, leftValue);
            return ReferenceEquals(leftNode, joined.Left) && ReferenceEquals(rightNode, joined.Right) ? (expression, null) : (new BinaryExpression(joined.Operator, leftNode!, rightNode!), null);
        }
        if (expression is BinaryExpression { Operator: "<" or "<=" or ">" or ">=" or "=" or "==" or "!=" } comparison)
        {
            var infinityOnRight = InfinityNote.IsInfinity(comparison.Right) && !InfinityArithmetic.MentionsInfinity(comparison.Left);
            var infinityOnLeft = InfinityNote.IsInfinity(comparison.Left) && !InfinityArithmetic.MentionsInfinity(comparison.Right);
            if (infinityOnRight || infinityOnLeft)
            {
                var infinity = infinityOnRight ? comparison.Right : comparison.Left;
                var positive = infinity is not UnaryExpression { Operator: "-" };
                var op = comparison.Operator;
                if (!infinityOnRight) op = op switch { "<" => ">", "<=" => ">=", ">" => "<", ">=" => "<=", _ => op };
                return (null, op switch
                {
                    "<" or "<=" => positive,
                    ">" or ">=" => !positive,
                    "!=" => true,
                    _ => false
                });
            }
        }
        return (expression, null);
    }

    /// <summary>True for an equation, inequality, system or logical combination of them.</summary>
    /// <summary>The first operand of an and/or chain that is a bare expression rather than a relation, or null when every operand is one.</summary>
    private static ExpressionNode? BareOperand(ExpressionNode expression)
    {
        if (expression is not BinaryExpression { Operator: "and" or "&&" or "or" or "||" } joined) return null;
        foreach (var side in new[] { joined.Left, joined.Right })
        {
            if (side is BinaryExpression { Operator: "and" or "&&" or "or" or "||" }) { if (BareOperand(side) is { } inner) return inner; }
            else if (!IsRelation(side) && side is not LiteralExpression { LiteralKind: LiteralKind.Boolean }) return side;
        }
        return null;
    }

    public static bool IsRelation(ExpressionNode expression) => expression is FunctionExpression { Name: var call, Arguments: [var relation, SymbolExpression] } && call.Equals("solve", StringComparison.OrdinalIgnoreCase) && IsRelation(relation) || expression is BinaryExpression { Operator: "=" or "==" or "!=" or "<" or "<=" or ">" or ">=" or "and" or "&&" or "or" or "||" } or UnaryExpression { Operator: "!" or "not" };

    /// <summary>True when a single relation mentions y or z, which marks it as a curve to graph. Systems joined by "and" are always solved.</summary>
    public static bool MentionsGraphAxis(ExpressionNode expression) => expression is not BinaryExpression { Operator: "and" or "&&" or "or" or "||" } && SolverSupport.Symbols(expression).Any(static s => s is "y" or "z");

    public static IReadOnlyList<string> Describe(SolutionSet set) => set switch
    {
        FiniteSolutionSet finite => [.. finite.Entries.Select(Entry)],
        IntervalSolutionSet intervals => [string.Join(" or ", intervals.Intervals.Select(Interval))],
        EmptySolutionSet => ["No solution."],
        UniversalSolutionSet => ["Every value works."],
        FamilySolutionSet family => [.. family.Families.Select(Family)],
        ConditionalSolutionSet conditional => [.. conditional.Branches.SelectMany(b => Describe(b.Solutions).Select((line, i) => i == 0 ? $"If {ReadableMathFormatter.Format(b.Condition)}: {line}" : $"    {line}"))],
        TupleSolutionSet tuples => [.. tuples.Tuples.Select(t => string.Join(", ", tuples.Unknowns.Zip(t.Values, (name, value) => $"{name} = {Entry(value)}")))],
        ParametricTupleSolutionSet parametric => [.. parametric.Unknowns.Zip(parametric.Components, (name, value) => $"{name} = {ReadableMathFormatter.Format(value)}"), $"for any {string.Join(", ", parametric.Parameters.Select(p => p.Name))}"],
        ParametricIntervalSolutionSet parametricIntervals => [string.Join(" or ", parametricIntervals.Intervals.Select(i => $"{(i.LowerClosed ? "[" : "(")}{(i.Lower is null ? "−∞" : ReadableMathFormatter.Format(i.Lower))}, {(i.Upper is null ? "∞" : ReadableMathFormatter.Format(i.Upper))}{(i.UpperClosed ? "]" : ")")}"))],
        RegionSolutionSet region => [$"Region where {ReadableMathFormatter.Format(region.Defining)}"],
        UnresolvedSolutionSet unresolved => [unresolved.Reason],
        _ => ["The answer has a form this view cannot show yet."]
    };

    private static string Entry(SolutionEntry entry)
    {
        var text = ReadableMathFormatter.Format(entry.Value);
        if (entry.Approximation is { } approximate && double.IsFinite(approximate) && !IsPlainNumber(text))
            text += $" (about {Approx(approximate)})";
        return entry.Multiplicity > 1 ? $"{text} (repeated {entry.Multiplicity} times)" : text;
    }

    private static string Approx(double value) => value.ToString("G6", CultureInfo.InvariantCulture).Replace("-", "−", StringComparison.Ordinal);

    private static bool IsPlainNumber(string text)
    {
        var plain = text.Replace("−", "-", StringComparison.Ordinal);
        return double.TryParse(plain, NumberStyles.Float, CultureInfo.InvariantCulture, out _) || plain.Contains('/') && plain.Replace("/", "", StringComparison.Ordinal).Replace("-", "", StringComparison.Ordinal).All(char.IsDigit);
    }

    private static string Bound(SolutionBound bound)
    {
        var text = ReadableMathFormatter.Format(bound.ToExpression());
        return bound.IsExact && bound.Rational is not null ? text : $"{text} (about {Approx(bound.Approximate())})";
    }

    private static string Interval(SolutionInterval interval)
    {
        if (interval.Lower is not null && interval.Upper is not null && interval.LowerClosed && interval.UpperClosed && interval.Lower.Equals(interval.Upper))
            return $"{{{Bound(interval.Lower)}}}";
        return $"{(interval.LowerClosed && interval.Lower is not null ? "[" : "(")}{(interval.Lower is null ? "−∞" : Bound(interval.Lower))}, {(interval.Upper is null ? "∞" : Bound(interval.Upper))}{(interval.UpperClosed && interval.Upper is not null ? "]" : ")")}";
    }

    private static string Family(SolutionFamily family)
    {
        var text = ReadableMathFormatter.Format(family.Template);
        var parameters = string.Join(", ", family.Parameters.Select(p => $"{p.Name} any {(p.Role == ParameterRole.Integer ? "integer" : "real number")}"));
        return family.Condition is null ? $"{text}, {parameters}" : $"{text}, {parameters}, when {ReadableMathFormatter.Format(family.Condition)}";
    }

    /// <summary>Decides a relation with no variables. Null when it is not a comparison or a side cannot be evaluated.</summary>
    private static bool? Truth(ExpressionNode node)
    {
        switch (node)
        {
            case BinaryExpression { Operator: "and" or "&&" } and:
                return Truth(and.Left) is { } a && Truth(and.Right) is { } b ? a && b : null;
            case BinaryExpression { Operator: "or" or "||" } or:
                return Truth(or.Left) is { } c && Truth(or.Right) is { } d ? c || d : null;
            case UnaryExpression { Operator: "!" or "not" } not:
                return Truth(not.Operand) is { } e ? !e : null;
            case BinaryExpression { Operator: "=" or "==" or "!=" or "<" or "<=" or ">" or ">=" } comparison:
                var evaluator = new Numerics.NumericalEvaluator();
                var left = evaluator.Evaluate(comparison.Left);
                var right = evaluator.Evaluate(comparison.Right);
                if (!left.IsSuccess || !right.IsSuccess || left.Value is null || right.Value is null
                    || left.Value.Kind == Numerics.NumericKind.Complex || right.Value.Kind == Numerics.NumericKind.Complex) return null;
                var x = left.Value.ToDouble();
                var y = right.Value.ToDouble();
                var same = Math.Abs(x - y) <= 1e-12 * Math.Max(1, Math.Max(Math.Abs(x), Math.Abs(y)));
                return comparison.Operator switch
                {
                    "=" or "==" => same,
                    "!=" => !same,
                    "<" => x < y && !same,
                    "<=" => x < y || same,
                    ">" => x > y && !same,
                    _ => x > y || same
                };
            default:
                return null;
        }
    }
}
