using System.Collections.Immutable;
using System.Globalization;
using VoltaMathEngine.Ai;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Solving;
using VoltaMathEngine.Ui;
using VoltaMathEngine.Verification;

namespace VoltaMathEngine.Lab;

// ---------------------------------------------------------------- structure tree

/// <summary>One node of the expression tree as the parser built it. Grouping is the grouping the engine evaluates.</summary>
public sealed record LabTreeNode(string Id, string Kind, string Label, string Source, double? Value, IReadOnlyList<LabTreeNode> Children);

public static class LabStructureTree
{
    public static LabTreeNode Build(ExpressionNode root)
    {
        ArgumentNullException.ThrowIfNull(root);
        var counter = 0;
        return Walk(root, ref counter);
    }

    private static LabTreeNode Walk(ExpressionNode node, ref int counter)
    {
        var id = "n" + counter++.ToString(CultureInfo.InvariantCulture);
        var children = new List<LabTreeNode>();
        foreach (var child in node.Children) children.Add(Walk(child, ref counter));
        var (kind, label) = node switch
        {
            BinaryExpression binary => ("operator", binary.Operator),
            UnaryExpression unary => ("operator", unary.Operator),
            FunctionExpression function => ("function", function.Name),
            NamedConstantExpression constant => ("constant", constant.Name),
            SymbolExpression symbol => (LabEngineBridge.IsKnownConstant(symbol.Name) ? "constant" : "variable", symbol.Name),
            _ => ("number", ReadableMathFormatter.Format(node))
        };
        var value = LabEngineBridge.FreeVariables(node).Count == 0 ? LabEngineBridge.Evaluate(node) : null;
        return new(id, kind, label, ReadableMathFormatter.Format(node), value, children);
    }

    public static int Count(LabTreeNode node) => 1 + node.Children.Sum(Count);
}

// ---------------------------------------------------------------- terms

public sealed record LabTerm(int Sign, string Text, string Coefficient, IReadOnlyList<string> Variables, double? Value, int Side = 0);

public sealed record LabTermBreakdown(IReadOnlyList<LabTerm> Terms, bool AddsBack, string Strategy);

/// <summary>Splits an expression at its top-level additions and subtractions. Nothing inside a term is rearranged.</summary>
public static class LabTermBreakdownBuilder
{
    public static LabTermBreakdown Build(ExpressionNode expression)
    {
        ArgumentNullException.ThrowIfNull(expression);
        // A relation such as 3 + 2 = 6 has terms on each side of the sign, so each side is taken apart on its own.
        if (expression is BinaryExpression binary && LabPrecedenceMap.IsRelation(binary.Operator))
        {
            var left = Side(binary.Left, 1);
            var right = Side(binary.Right, 2);
            return new(left.Terms.Concat(right.Terms).ToList(), left.AddsBack && right.AddsBack, left.Strategy);
        }

        return Side(expression, 0);
    }

    private static LabTermBreakdown Side(ExpressionNode expression, int side)
    {
        var parts = new List<(int Sign, ExpressionNode Node)>();
        Split(expression, 1, parts);
        var terms = parts.Select(part => ToTerm(part.Sign, part.Node, side)).ToList();
        var rebuilt = Rebuild(parts);
        var outcome = new ExpressionEquivalenceVerifier().VerifyExact(expression, rebuilt, AssumptionSet.Empty);
        var addsBack = outcome.Status is ExpressionEquivalenceStatus.ProvenEquivalent;
        return new(terms, addsBack, outcome.Strategy);
    }

    private static void Split(ExpressionNode node, int sign, List<(int, ExpressionNode)> parts)
    {
        switch (node)
        {
            case BinaryExpression { Operator: "+" } plus:
                Split(plus.Left, sign, parts);
                Split(plus.Right, sign, parts);
                break;
            case BinaryExpression { Operator: "-" } minus:
                Split(minus.Left, sign, parts);
                parts.Add((-sign, minus.Right));
                break;
            case UnaryExpression { Operator: "-" } negation:
                Split(negation.Operand, -sign, parts);
                break;
            default:
                parts.Add((sign, node));
                break;
        }
    }

    private static ExpressionNode Rebuild(List<(int Sign, ExpressionNode Node)> parts)
    {
        var result = parts[0].Sign < 0 ? new UnaryExpression("-", parts[0].Node) : parts[0].Node;
        foreach (var (sign, node) in parts.Skip(1)) result = new BinaryExpression(sign < 0 ? "-" : "+", result, node);
        return result;
    }

    private static LabTerm ToTerm(int sign, ExpressionNode node, int side)
    {
        var coefficient = node switch
        {
            BinaryExpression { Operator: "*", Left: LiteralExpression left } => ReadableMathFormatter.Format(left),
            LiteralExpression literal => ReadableMathFormatter.Format(literal),
            _ => "1"
        };
        var variables = LabEngineBridge.FreeVariables(node);
        var value = variables.Count == 0 ? LabEngineBridge.Evaluate(node) : null;
        return new(sign, ReadableMathFormatter.Format(node), coefficient, variables, value is { } v ? v * sign : null, side);
    }
}

// ---------------------------------------------------------------- precedence

public sealed record LabPrecedenceStep(int Order, string Token, string Source, double? Value);

/// <summary>The operators and functions in the order the engine applies them: innermost and leftmost first.</summary>
public static class LabPrecedenceMap
{
    /// <summary>A sign that compares two sides instead of combining them.</summary>
    public static bool IsRelation(string token) => token is "=" or "<" or ">" or "<=" or ">=" or "!=" or "≠" or "≤" or "≥";

    public static IReadOnlyList<LabPrecedenceStep> Build(ExpressionNode root)
    {
        ArgumentNullException.ThrowIfNull(root);
        var steps = new List<LabPrecedenceStep>();
        Visit(root, steps);
        return steps;
    }

    private static void Visit(ExpressionNode node, List<LabPrecedenceStep> steps)
    {
        foreach (var child in node.Children) Visit(child, steps);
        var token = node switch
        {
            BinaryExpression binary => binary.Operator,
            UnaryExpression unary => unary.Operator,
            FunctionExpression function => function.Name,
            _ => null
        };
        if (token is null) return;
        var value = LabEngineBridge.FreeVariables(node).Count == 0 ? LabEngineBridge.Evaluate(node) : null;
        steps.Add(new(steps.Count + 1, token, ReadableMathFormatter.Format(node), value));
    }
}

// ---------------------------------------------------------------- names

public sealed record LabNameUse(string Name, int Count, bool IsConstant, bool NeedsValue, bool AppearsOnce, bool IsInfinity = false);

public static class LabNameFinder
{
    public static IReadOnlyList<LabNameUse> Find(ExpressionNode root)
    {
        ArgumentNullException.ThrowIfNull(root);
        var counts = new Dictionary<string, (int Count, bool Constant)>(StringComparer.Ordinal);
        var order = new List<string>();
        foreach (var node in root.TraversePreOrder())
        {
            var (name, constant) = node switch
            {
                NamedConstantExpression named => (named.Name, true),
                SymbolExpression symbol => (symbol.Name, LabEngineBridge.IsKnownConstant(symbol.Name)),
                _ => (null, false)
            };
            if (name is null) continue;
            if (!counts.TryGetValue(name, out var existing)) { order.Add(name); existing = (0, constant); }
            counts[name] = (existing.Count + 1, existing.Constant);
        }

        var anyRepeat = counts.Values.Any(entry => entry.Count > 1);
        return order.Select(name => new LabNameUse(name, counts[name].Count, counts[name].Constant, !counts[name].Constant, !counts[name].Constant && counts[name].Count == 1 && anyRepeat, LabEngineBridge.IsInfinity(name))).ToList();
    }
}

// ---------------------------------------------------------------- domain

public enum LabRestrictionConfirmation { Confirmed, NotConfirmed }

public sealed record LabRestriction(string Condition, string Subject, string Witness, LabRestrictionConfirmation Confirmation);

/// <summary>
/// Finds values where an expression is not defined. A restriction is only called confirmed when the engine itself fails
/// or leaves its real domain at a value the search finds; otherwise it is reported as not confirmed.
/// </summary>
public static class LabDomainDetector
{
    private static readonly double[] Grid = BuildGrid();

    private static double[] BuildGrid()
    {
        var values = new List<double>();
        for (var i = -40; i <= 40; i++) values.Add(i / 2.0);
        values.AddRange([0.1, -0.1, 0.25, -0.25, 1.5, -1.5]);
        return values.ToArray();
    }

    public static IReadOnlyList<LabRestriction> Detect(ExpressionNode root)
    {
        ArgumentNullException.ThrowIfNull(root);
        var found = new List<LabRestriction>();
        var seen = new HashSet<string>(StringComparer.Ordinal);
        foreach (var node in root.TraversePreOrder())
        {
            var (subject, kind, text) = node switch
            {
                BinaryExpression { Operator: "/" } division => (division.Right, Violation.Zero, " ≠ 0"),
                FunctionExpression { Name: "sqrt", Arguments.Length: 1 } root1 => (root1.Arguments[0], Violation.Negative, " ≥ 0"),
                FunctionExpression { Name: "ln" or "log" or "log2" or "log10", Arguments.Length: 1 } log => (log.Arguments[0], Violation.NotPositive, " > 0"),
                FunctionExpression { Name: "asin" or "acos", Arguments.Length: 1 } arc => (arc.Arguments[0], Violation.OutsideUnit, " between -1 and 1"),
                _ => (null, default, string.Empty)
            };
            if (node is BinaryExpression { Operator: "-" or "/" } mixed && IsInfinite(mixed.Left) && IsInfinite(mixed.Right))
            {
                var undefined = ReadableMathFormatter.Format(mixed);
                if (seen.Add(undefined)) found.Add(new(undefined + " has no single value", undefined, "always", LabRestrictionConfirmation.Confirmed));
                continue;
            }

            if (subject is null) continue;
            var subjectText = ReadableMathFormatter.Format(subject);
            var condition = subjectText + text;
            if (!seen.Add(condition)) continue;
            var variables = LabEngineBridge.FreeVariables(subject);
            if (variables.Count == 0)
            {
                // A fixed denominator or argument either breaks at once or never does.
                var value = LabEngineBridge.Evaluate(subject);
                if (value is null || Breaks(kind, value.Value)) found.Add(new(condition, subjectText, "always", LabRestrictionConfirmation.Confirmed));
                continue;
            }

            found.Add(Search(subject, variables, kind, condition, subjectText));
        }

        return found;
    }

    private static bool IsInfinite(ExpressionNode node) => node is SymbolExpression symbol && LabEngineBridge.IsInfinity(symbol.Name);

    private enum Violation { Zero, Negative, NotPositive, OutsideUnit }

    private static bool Breaks(Violation kind, double value) => kind switch
    {
        Violation.Zero => Math.Abs(value) < 1e-12,
        Violation.Negative => value < 0,
        Violation.NotPositive => value <= 0,
        _ => Math.Abs(value) > 1
    };

    private static LabRestriction Search(ExpressionNode subject, IReadOnlyList<string> variables, Violation kind, string condition, string subjectText)
    {
        if (variables.Count <= 2)
        {
            foreach (var first in Grid)
            {
                if (variables.Count == 1)
                {
                    if (Test(subject, kind, new Dictionary<string, double> { [variables[0]] = first }) is { } hit) return Confirmed(condition, subjectText, hit);
                    continue;
                }

                foreach (var second in Grid.Where(value => Math.Abs(value) <= 5))
                {
                    if (Math.Abs(first) > 5) break;
                    if (Test(subject, kind, new Dictionary<string, double> { [variables[0]] = first, [variables[1]] = second }) is { } hit) return Confirmed(condition, subjectText, hit);
                }
            }
        }

        return new(condition, subjectText, string.Empty, LabRestrictionConfirmation.NotConfirmed);
    }

    private static string? Test(ExpressionNode subject, Violation kind, Dictionary<string, double> bindings)
    {
        var value = LabEngineBridge.Evaluate(subject, bindings);
        if (value is null || !Breaks(kind, value.Value)) return null;
        return string.Join(", ", bindings.Select(pair => $"{pair.Key} = {pair.Value.ToString("G6", CultureInfo.InvariantCulture)}"));
    }

    private static LabRestriction Confirmed(string condition, string subject, string witness) => new(condition, subject, witness, LabRestrictionConfirmation.Confirmed);
}

// ---------------------------------------------------------------- complexity

public sealed record LabComplexity(int Operations, int Variables, int Constants, int Numbers, int Depth, int Nodes);

public static class LabComplexitySummary
{
    public static LabComplexity Measure(ExpressionNode root)
    {
        ArgumentNullException.ThrowIfNull(root);
        var all = root.TraversePreOrder().ToList();
        var operations = all.Count(node => node is BinaryExpression or UnaryExpression or FunctionExpression);
        var names = LabNameFinder.Find(root);
        var numbers = all.Count(node => node is LiteralExpression or NumericValueExpression);
        return new(operations, names.Count(n => !n.IsConstant), names.Count(n => n.IsConstant), numbers, Depth(root), all.Count);
    }

    private static int Depth(ExpressionNode node) => 1 + (node.Children.Length == 0 ? 0 : node.Children.Max(Depth));
}

// ---------------------------------------------------------------- equivalence

public enum LabEquivalenceVerdict { Equivalent, EquivalentWithConditions, NotEquivalent, Inconclusive }

public sealed record LabEquivalenceReport(LabEquivalenceVerdict Verdict, IReadOnlyList<string> Conditions, string? Witness, string Strategy)
{
    /// <summary>Only a proven result counts as verified. Conditional and inconclusive results are never a pass.</summary>
    public bool IsVerified => Verdict == LabEquivalenceVerdict.Equivalent;
}

public static class LabEquivalenceChecker
{
    public static LabEquivalenceReport? Check(string? left, string? right)
    {
        if (LabEngineBridge.Parse(left) is not { } a || LabEngineBridge.Parse(right) is not { } b) return null;
        return Check(a, b);
    }

    public static LabEquivalenceReport Check(ExpressionNode left, ExpressionNode right)
    {
        var outcome = new ExpressionEquivalenceVerifier().VerifyWithNumericalCounterexampleSearch(left, right, AssumptionSet.Empty, 1);
        var verdict = outcome.Status switch
        {
            ExpressionEquivalenceStatus.ProvenEquivalent => LabEquivalenceVerdict.Equivalent,
            ExpressionEquivalenceStatus.EquivalentSubjectToConditions => LabEquivalenceVerdict.EquivalentWithConditions,
            ExpressionEquivalenceStatus.ProvenNonEquivalent => LabEquivalenceVerdict.NotEquivalent,
            _ => LabEquivalenceVerdict.Inconclusive
        };
        var witness = outcome.LeftWitness is null && outcome.RightWitness is null ? null : $"{outcome.LeftWitness} / {outcome.RightWitness}";
        return new(verdict, outcome.Conditions.Select(condition => condition.Predicate).ToList(), witness, outcome.Strategy);
    }
}

// ---------------------------------------------------------------- provenance

public sealed record LabProvenanceEntry(int Index, string Caption, string? Math, int? DependsOn, string Source);

/// <summary>Shows where each recorded step came from. It reads the working the engine produced and adds nothing to it.</summary>
public static class LabProvenanceViewer
{
    public static IReadOnlyList<LabProvenanceEntry> Build(SolveDisplay? working)
    {
        if (working is null) return [];
        var entries = new List<LabProvenanceEntry> { new(0, working.Heading, ReadableMathFormatter.Format(working.Given), null, "Input") };
        foreach (var line in working.Steps)
        {
            var index = entries.Count;
            entries.Add(new(index, line.Caption, line.Math is null ? null : ReadableMathFormatter.Format(line.Math), index - 1, "Solver"));
        }

        return entries;
    }

    /// <summary>The chain of step indexes from an entry back to the original input.</summary>
    public static IReadOnlyList<int> Chain(IReadOnlyList<LabProvenanceEntry> entries, int index)
    {
        var chain = new List<int>();
        int? current = index;
        while (current is { } at && at >= 0 && at < entries.Count)
        {
            chain.Add(at);
            current = entries[at].DependsOn;
        }

        return chain;
    }
}

// ---------------------------------------------------------------- explanations

public enum LabExplanationSource { Template, Model, TraceOnly }

public sealed record LabStepFact(string Rule, SolverTransformationKind Kind, string Before, string After);

public sealed record LabStepExplanation(int Index, string Text, LabExplanationSource Source, bool GateRejected);

/// <summary>Fixed wording per kind of step. A step with no template is reported as such and the trace is shown instead.</summary>
public static class LabTemplateExplainer
{
    public static string? Explain(LabStepFact step)
    {
        ArgumentNullException.ThrowIfNull(step);
        return step.Kind switch
        {
            SolverTransformationKind.EquivalencePreserving => $"{step.Rule}: {step.Before} becomes {step.After}. Both have the same solutions.",
            SolverTransformationKind.SquaringBothSides => $"Both sides are squared, so {step.Before} becomes {step.After}. Squaring can add solutions that do not belong, so each answer is checked in the original.",
            SolverTransformationKind.MultiplyingByPotentiallyZeroExpression => $"Both sides are multiplied by an expression that could be zero, so {step.Before} becomes {step.After}. Any answer that makes that expression zero must be checked.",
            SolverTransformationKind.AbsoluteValueBranchSplit => $"The absolute value is split into two cases, turning {step.Before} into {step.After}.",
            SolverTransformationKind.PiecewiseBranchSplit => $"The problem is split by the pieces of the definition, turning {step.Before} into {step.After}.",
            SolverTransformationKind.LogarithmicOrExponentialTransform => $"A logarithm or exponential is applied to both sides, turning {step.Before} into {step.After}.",
            SolverTransformationKind.Elimination => $"One variable is eliminated, turning {step.Before} into {step.After}.",
            SolverTransformationKind.NumericalSolving => $"The value is found numerically, so {step.After} is an approximation.",
            _ => null
        };
    }
}

public sealed record LabGateDecision(bool Passed, string Text, int RemovedStatements);

/// <summary>
/// The single point that decides whether written explanation reaches the user. A sentence stating an equality the
/// verification layer cannot prove fails the whole explanation, and the trace is shown instead.
/// </summary>
public sealed class LabExplanationGate
{
    private readonly LabProseExpressionChecker _checker = new();

    public LabGateDecision Evaluate(string? prose)
    {
        if (string.IsNullOrWhiteSpace(prose)) return new(false, string.Empty, 0);
        var check = _checker.Check(prose);
        return new(check.RemovedStatements == 0 && check.Text.Length > 0, check.Text, check.RemovedStatements);
    }
}

/// <summary>
/// Asks the existing local runtime to put one recorded step into words. The model sees only that step, its output goes
/// through the gate, and any failure falls back to the template and then to the bare trace.
/// </summary>
public sealed class LabStepExplanationWriter
{
    private readonly LocalRuntime _runtime;
    private readonly LabExplanationGate _gate = new();

    public LabStepExplanationWriter(LocalRuntime runtime) => _runtime = runtime ?? throw new ArgumentNullException(nameof(runtime));

    public async Task<IReadOnlyList<LabStepExplanation>> ExplainAsync(IReadOnlyList<LabStepFact> steps, LabAiConnection connection, TimeSpan timeout, CancellationToken cancellationToken = default)
    {
        ArgumentNullException.ThrowIfNull(steps);
        ArgumentNullException.ThrowIfNull(connection);
        var results = new List<LabStepExplanation>();
        for (var index = 0; index < steps.Count; index++)
        {
            var step = steps[index];
            var template = LabTemplateExplainer.Explain(step);
            var fallbackText = template ?? $"{step.Before}  ->  {step.After}";
            var fallbackSource = template is null ? LabExplanationSource.TraceOnly : LabExplanationSource.Template;
            if (!connection.IsReady || connection.ProviderId is null || connection.ModelId is null)
            {
                results.Add(new(index, fallbackText, fallbackSource, false));
                continue;
            }

            var request = new InferenceRequest(connection.ModelId,
            [
                "You explain one step of a worked math solution in one or two plain sentences. Do not add steps, do not change any expression, and do not state any result that is not given.",
                $"Rule: {step.Rule}. Before: {step.Before}. After: {step.After}."
            ], 0, 120, Guid.NewGuid().ToString("N"));
            var run = await BoundedAiOperation.RunAsync(timeout, token => _runtime.InferAsync(connection.ProviderId, request, token), cancellationToken).ConfigureAwait(false);
            var text = run.State == BoundedOperationState.Completed && run.Value is { IsSuccess: true, Value: { } response } ? response.Text : null;
            var decision = _gate.Evaluate(text);
            results.Add(decision.Passed
                ? new(index, decision.Text, LabExplanationSource.Model, false)
                : new(index, fallbackText, fallbackSource, text is not null));
        }

        return results;
    }

    public static IReadOnlyList<LabStepFact> FactsFrom(IEnumerable<SolveStep> steps)
        => steps.Select(step => new LabStepFact(step.Rule, step.Kind, ReadableMathFormatter.Format(step.Before), ReadableMathFormatter.Format(step.After))).ToList();
}

/// <summary>Everything the X-Ray view shows for one expression, built from the parser output and the engine only.</summary>
public sealed record LabXRayReport(
    LabTreeNode Tree,
    LabTermBreakdown Terms,
    IReadOnlyList<LabPrecedenceStep> Precedence,
    IReadOnlyList<LabNameUse> Names,
    IReadOnlyList<LabRestriction> Restrictions,
    LabComplexity Complexity);

public static class LabXRay
{
    public static LabXRayReport? Analyze(string? source)
    {
        if (LabEngineBridge.Parse(source) is not { } expression) return null;
        return Analyze(expression);
    }

    public static LabXRayReport Analyze(ExpressionNode expression)
    {
        ArgumentNullException.ThrowIfNull(expression);
        return new(LabStructureTree.Build(expression), LabTermBreakdownBuilder.Build(expression), LabPrecedenceMap.Build(expression),
            LabNameFinder.Find(expression), LabDomainDetector.Detect(expression), LabComplexitySummary.Measure(expression));
    }
}
