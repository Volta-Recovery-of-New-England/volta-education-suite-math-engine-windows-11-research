using System.Globalization;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Ui;

namespace VoltaMathEngine.Solving;

/// <summary>One line of worked solution: a sentence and, when there is one, the relation it leads to, ready to paint as MathPrint.</summary>
public sealed record SolveDisplayLine(string Caption, ExpressionNode? Math, int Depth = 0);

/// <summary>
/// What a solve result looks like on screen: the given relation, the derivation, the answer as relations the layout engine can paint
/// (x = 3, or x &lt; 2 or x &gt; 3), plain notes for anything that is not a relation, and the curves to send to the graph page.
/// </summary>
public sealed record SolveDisplay(
    string Heading,
    ExpressionNode Given,
    IReadOnlyList<SolveDisplayLine> Steps,
    IReadOnlyList<ExpressionNode> Answers,
    IReadOnlyList<string> Notes,
    IReadOnlyList<string> GraphSources);

public static class SolveDisplayBuilder
{
    public static SolveDisplay Build(SolveResult result, string heading)
    {
        ArgumentNullException.ThrowIfNull(result);
        var given = result.Problem.Relation;
        var steps = result.Steps.Select(step => new SolveDisplayLine(step.Note, step.After)).ToList();
        var answers = new List<ExpressionNode>();
        var notes = new List<string>();
        if (result.Status is SolveStatus.Solved or SolveStatus.Partial)
            AddAnswers(result.Solutions, result.Problem.Targets, answers, notes);
        return new(heading, given, steps, answers, notes, GraphSources(given));
    }

    private static void AddAnswers(SolutionSet set, IReadOnlyList<string> targets, List<ExpressionNode> answers, List<string> notes)
    {
        var first = new SymbolExpression(targets[0]);
        switch (set)
        {
            case FiniteSolutionSet finite:
                foreach (var entry in finite.Entries)
                {
                    answers.Add(new BinaryExpression("=", first, entry.Value));
                    if (entry.Approximation is { } approximate && double.IsFinite(approximate) && entry.Value is not LiteralExpression)
                        notes.Add($"{targets[0]} ≈ {approximate.ToString("G6", CultureInfo.InvariantCulture)}");
                    if (entry.Multiplicity > 1) notes.Add($"{ReadableMathFormatter.Format(entry.Value)} is a repeated root (multiplicity {entry.Multiplicity}).");
                }
                break;
            case IntervalSolutionSet intervals:
                answers.Add(intervals.Intervals.Select(i => IntervalRelation(first, i)).Aggregate(static (a, b) => new BinaryExpression("or", a, b)));
                break;
            case TupleSolutionSet tuples:
                foreach (var tuple in tuples.Tuples)
                    answers.Add(tuples.Unknowns.Zip(tuple.Values, (name, entry) => (ExpressionNode)new BinaryExpression("=", new SymbolExpression(name), entry.Value))
                        .Aggregate(static (a, b) => new BinaryExpression("and", a, b)));
                break;
            default:
                notes.AddRange(RelationSolveText.Describe(set));
                break;
        }
    }

    private static ExpressionNode IntervalRelation(SymbolExpression variable, SolutionInterval interval)
    {
        if (interval.Lower is not null && interval.Upper is not null && interval.LowerClosed && interval.UpperClosed && interval.Lower.Equals(interval.Upper))
            return new BinaryExpression("=", variable, interval.Lower.ToExpression());
        // A ray reads with the unknown first: x > 4, not 4 < x.
        if (interval.Lower is not null && interval.Upper is null)
            return new BinaryExpression(interval.LowerClosed ? ">=" : ">", variable, interval.Lower.ToExpression());
        ExpressionNode? low = interval.Lower is null ? null : new BinaryExpression(interval.LowerClosed ? "<=" : "<", interval.Lower.ToExpression(), variable);
        ExpressionNode? high = interval.Upper is null ? null : new BinaryExpression(interval.UpperClosed ? "<=" : "<", variable, interval.Upper.ToExpression());
        return low is not null && high is not null ? new BinaryExpression("and", low, high) : low ?? high ?? new BinaryExpression("=", variable, variable);
    }

    /// <summary>
    /// The curves that picture a relation. A relation in x alone is drawn as its two sides, y = left and y = right, so the solutions
    /// are where they meet or cross. A relation that already mentions y is drawn as written, one entry per member of a system.
    /// </summary>
    public static IReadOnlyList<string> GraphSources(ExpressionNode relation)
    {
        var members = SystemSolver.Equations(relation);
        if (members.Count > 1) return [.. members.Select(Source).Where(static s => s is not null).Select(static s => s!)];
        if (relation is not BinaryExpression { Operator: "=" or "==" or "<" or "<=" or ">" or ">=" or "!=" } binary) return [];
        var symbols = SolverSupport.Symbols(relation);
        if (symbols.Contains("y") || symbols.Contains("z")) return Source(relation) is { } whole ? [whole] : [];
        var left = Serialize(binary.Left);
        var right = Serialize(binary.Right);
        return left is null || right is null ? [] : [$"y = {left}", $"y = {right}"];
    }

    private static string? Source(ExpressionNode node) => Serialize(node);

    private static string? Serialize(ExpressionNode node)
    {
        try { return ExpressionSourceSerializer.Serialize(node); }
        catch (NotSupportedException) { return null; }
    }
}
