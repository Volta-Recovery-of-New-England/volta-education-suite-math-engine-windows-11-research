using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Solving;

/// <summary>What kind of problem a relation poses, decided before any solving starts.</summary>
public enum RelationKind { Equation, Inequality, System, Unsupported }

/// <summary>
/// The single entry point for solving a relation. It classifies the problem, picks the equation, inequality or system solver, and
/// records the class in the strategy so a caller can see why a particular engine answered.
/// </summary>
public static class RelationSolver
{
    public static RelationKind Classify(SolverRequest request)
    {
        ArgumentNullException.ThrowIfNull(request);
        var relation = request.Relation;
        if (relation is BinaryExpression { Operator: "<" or "<=" or ">" or ">=" or "!=" }) return RelationKind.Inequality;
        if (relation is UnaryExpression { Operator: "!" or "not" }) return RelationKind.Inequality;
        if (relation is BinaryExpression { Operator: "=" or "==" }) return request.Targets.Length == 1 ? RelationKind.Equation : RelationKind.Unsupported;
        if (relation is BinaryExpression { Operator: "and" or "&&" or "or" or "||" })
        {
            var members = Flatten(relation).ToList();
            var allEquations = members.All(static m => m is BinaryExpression { Operator: "=" or "==" });
            var onlyAnd = relation is BinaryExpression { Operator: "and" or "&&" } && !ContainsOr(relation);
            if (allEquations && onlyAnd && request.Targets.Length >= 2) return RelationKind.System;
            return RelationKind.Inequality;
        }
        return RelationKind.Unsupported;
    }

    public static SolveResult Solve(SolverRequest request)
    {
        ArgumentNullException.ThrowIfNull(request);
        if (SolverBudget.Check(request) is { } limit)
            return new(request, SolveStatus.Unsupported, new UnresolvedSolutionSet(limit), SolutionCompleteness.Unknown, "budget", limit,
                diagnostics: [new(Application.CasDiagnosticCode.ResourceExhaustion, limit)]);
        if (RootList(request) is { } roots) return roots;
        var result = Classify(request) switch
        {
            RelationKind.Equation => EquationSolver.Solve(request),
            RelationKind.Inequality => InequalitySolver.Solve(request),
            RelationKind.System => SystemSolver.Solve(request),
            _ => SolveResult.Unsupported(request, "relation-dispatch", "The relation is not an equation, an inequality, or a system of equations.")
        };
        var extra = SolverDiagnostics.Classify(result).Where(note => result.Diagnostics.All(existing => existing.Code != note.Code)).ToList();
        if (extra.Count == 0) return result;
        return new(result.Problem, result.Status, result.Solutions, result.Completeness, result.Strategy, result.FallbackReason, result.Steps, result.Rejected,
            [.. result.Diagnostics, .. extra], result.Domain, result.ProviderId, result.CompletenessNote);
    }

    /// <summary>x = 2 or x = 3, the printed form of a list of roots: each is solved as the equation it is, and the answer is the union.</summary>
    private static SolveResult? RootList(SolverRequest request)
    {
        if (request.Targets.Length != 1 || request.Relation is not BinaryExpression { Operator: "or" or "||" }) return null;
        var members = Flatten(request.Relation).ToList();
        if (members.Any(static member => member is not BinaryExpression { Operator: "=" or "==" })) return null;
        var entries = new List<SolutionEntry>();
        var rejected = new List<RejectedCandidate>();
        foreach (var member in members)
        {
            // Each member carries the whole request, so a search interval restricts every listed root, not just the union.
            var single = EquationSolver.Solve(new SolverRequest(member, request.Targets, request.Domain, request.Assumptions, request.SearchScope,
                request.Preference, request.Profile, request.NumericalRoots));
            rejected.AddRange(single.Rejected);
            if (request.SearchScope is not null && single is { Status: SolveStatus.Solved, Solutions: EmptySolutionSet, Completeness: SolutionCompleteness.ProvenComplete }) continue;
            if (single is not { Status: SolveStatus.Solved, Solutions: FiniteSolutionSet { Entries.Length: > 0 } finite }) return null;
            foreach (var entry in finite.Entries)
                if (entries.All(existing => existing.Value.CanonicalForm != entry.Value.CanonicalForm)) entries.Add(entry);
        }
        SolutionSet solutions = entries.Count == 0 ? new EmptySolutionSet() : new FiniteSolutionSet([.. entries]);
        return new(request, SolveStatus.Solved, solutions, SolutionCompleteness.ProvenComplete, "root-list", rejected: rejected);
    }

    private static IEnumerable<ExpressionNode> Flatten(ExpressionNode node)
    {
        if (node is BinaryExpression { Operator: "and" or "&&" or "or" or "||" } logic)
        {
            foreach (var part in Flatten(logic.Left)) yield return part;
            foreach (var part in Flatten(logic.Right)) yield return part;
        }
        else yield return node;
    }

    private static bool ContainsOr(ExpressionNode node)
        => node.TraversePreOrder().OfType<BinaryExpression>().Any(static b => b.Operator is "or" or "||");
}
