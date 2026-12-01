using System.Collections.Immutable;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using static VoltaMathEngine.Solving.SolverSupport;

namespace VoltaMathEngine.Solving;

/// <summary>One check of a returned solution against the original relation.</summary>
public sealed record SolutionAudit(string Subject, bool Passed, string Detail);

/// <summary>
/// Re-checks a result against the original relation without trusting the strategy that produced it. A result whose audit fails
/// is a defect in the solver, so the families are audited before they are returned.
/// </summary>
public static class SolutionVerifier
{
    private const int FamilySamples = 3;

    public static IReadOnlyList<SolutionAudit> Audit(SolveResult result)
    {
        ArgumentNullException.ThrowIfNull(result);
        var audits = new List<SolutionAudit>();
        if (result.Status is SolveStatus.Unsupported or SolveStatus.ProviderUnavailable) return audits;
        var relation = result.Problem.Relation;
        if (!TryEquation(relation, out var left, out var right)) return audits;
        var variable = result.Problem.Variable;
        var hasParameters = result.Problem.FreeParameters.Count > 0;
        AuditSet(result.Solutions, left, right, variable, hasParameters, audits);
        return audits;
    }

    private static void AuditSet(SolutionSet set, ExpressionNode left, ExpressionNode right, string variable, bool hasParameters, List<SolutionAudit> audits)
    {
        switch (set)
        {
            case FiniteSolutionSet finite when !hasParameters:
                foreach (var entry in finite.Entries)
                {
                    var check = CheckCandidate(left, right, variable, entry.Value, entry.Approximation, entry.Value is FunctionExpression { Name: "polyroot" });
                    audits.Add(new(entry.Value.CanonicalForm, check.Rejection is null && check.Verification != SolutionVerification.Indeterminate, check.Detail));
                }
                break;
            case FamilySolutionSet families when !hasParameters:
                foreach (var family in families.Families)
                    foreach (var instance in Instances(family))
                    {
                        var l = Number(left, new Dictionary<string, ExpressionNode> { [variable] = instance.Value });
                        var r = Number(right, new Dictionary<string, ExpressionNode> { [variable] = instance.Value });
                        var passed = l is not null && r is not null && Math.Abs(l.Value - r.Value) <= 1e-8 * (1 + Math.Abs(l.Value) + Math.Abs(r.Value));
                        audits.Add(new(instance.Label, passed, passed ? "The family member satisfies the original relation." : "The family member does not satisfy the original relation."));
                    }
                break;
            case UniversalSolutionSet when !hasParameters:
                foreach (var point in new[] { -3, -1, 0, 2, 5 })
                {
                    var assignment = new Dictionary<string, ExpressionNode> { [variable] = Int(point) };
                    var l = Number(left, assignment);
                    var r = Number(right, assignment);
                    if (l is null || r is null) continue;
                    audits.Add(new($"{variable} = {point}", Math.Abs(l.Value - r.Value) <= 1e-8 * (1 + Math.Abs(l.Value) + Math.Abs(r.Value)), "Sampled the claim that every value works."));
                }
                break;
            case ConditionalSolutionSet conditional:
                foreach (var branch in conditional.Branches) AuditSet(branch.Solutions, left, right, variable, hasParameters: true, audits);
                break;
        }
    }

    private static IEnumerable<(string Label, ExpressionNode Value)> Instances(SolutionFamily family)
    {
        if (family.Parameters.Length != 1) yield break;
        var name = family.Parameters[0].Name;
        for (var k = -FamilySamples; k <= FamilySamples; k++)
        {
            var template = SymbolicSubstitute(family.Template, name, Int(k));
            yield return ($"{name} = {k}", template);
        }
    }

    private static ExpressionNode SymbolicSubstitute(ExpressionNode expression, string name, ExpressionNode value)
        => VoltaMathEngine.Symbolics.SymbolicEngine.Substitute(expression, new Dictionary<string, ExpressionNode> { [name] = value });

    /// <summary>
    /// Returns the result unchanged when every sampled member passes its audit. A failing family means the strategy is wrong, so the
    /// result is replaced by an unsupported one that keeps the problem, rather than reporting solutions that do not hold.
    /// </summary>
    internal static SolveResult AuditFamilies(SolveResult result)
    {
        if (Audit(result).All(static audit => audit.Passed)) return result;
        return SolveResult.Unsupported(result.Problem, result.Strategy, "The proposed solution family did not satisfy the original relation.");
    }
}
