using System.Collections.Immutable;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Substrate;
using static VoltaMathEngine.Solving.SolverSupport;

namespace VoltaMathEngine.Solving;

/// <summary>
/// Combining, restricting and ordering solution sets. Finite points and intervals combine exactly through the interval layer; sets
/// that cannot be written as real intervals (families, conditionals, tuples) are left alone and never silently merged.
/// </summary>
public static class SolutionSetOperations
{
    internal static SolutionBound BoundOf(SolutionEntry entry)
    {
        if (entry.Algebraic is { } algebraic) return new SolutionBound(null, algebraic);
        if (EquationSolver.ConstantValue(entry.Value) is { } rational) return SolutionBound.Of(rational);
        return SolutionBound.OfClosedForm(entry.Value, entry.Approximation ?? throw new InvalidOperationException("A closed-form point needs an approximation."));
    }

    /// <summary>The real intervals a set stands for, or null when it is not a set of real numbers.</summary>
    public static ImmutableArray<SolutionInterval>? ToIntervals(SolutionSet set) => set switch
    {
        EmptySolutionSet => ExactIntervals.None,
        UniversalSolutionSet => ExactIntervals.All,
        IntervalSolutionSet intervals => intervals.Intervals,
        FiniteSolutionSet finite => ExactIntervals.Normalize(finite.Entries.Select(entry => SolutionInterval.Point(BoundOf(entry)))),
        _ => null
    };

    public static SolutionSet FromIntervals(ImmutableArray<SolutionInterval> intervals)
        => intervals.IsEmpty ? new EmptySolutionSet()
            : intervals is [{ Lower: null, Upper: null }] ? new UniversalSolutionSet()
            : new IntervalSolutionSet(intervals);

    public static SolutionSet? Union(SolutionSet a, SolutionSet b)
        => ToIntervals(a) is { } left && ToIntervals(b) is { } right ? FromIntervals(ExactIntervals.Union(left, right)) : null;

    public static SolutionSet? Intersect(SolutionSet a, SolutionSet b)
        => ToIntervals(a) is { } left && ToIntervals(b) is { } right ? FromIntervals(ExactIntervals.Intersect(left, right)) : null;

    public static SolutionSet? Difference(SolutionSet a, SolutionSet b)
        => ToIntervals(a) is { } left && ToIntervals(b) is { } right ? FromIntervals(ExactIntervals.Intersect(left, ExactIntervals.Complement(right))) : null;

    /// <summary>Merges entries that are the same value, adding their multiplicities, and orders them by size.</summary>
    public static FiniteSolutionSet MergeMultiplicities(FiniteSolutionSet set)
    {
        var merged = new List<SolutionEntry>();
        foreach (var entry in set.Entries.OrderBy(static e => e.Approximation ?? double.PositiveInfinity).ThenBy(static e => e.Value.CanonicalForm, StringComparer.Ordinal))
        {
            var index = merged.FindIndex(existing => SameValue(existing, entry));
            if (index < 0) merged.Add(entry);
            else merged[index] = merged[index] with { Multiplicity = merged[index].Multiplicity + entry.Multiplicity };
        }
        return new([.. merged]);
    }

    private static bool SameValue(SolutionEntry a, SolutionEntry b)
    {
        if (a.Value.CanonicalForm == b.Value.CanonicalForm) return true;
        if (a.Algebraic is not null && b.Algebraic is not null) return SolutionBound.Compare(BoundOf(a), BoundOf(b)) == 0;
        if (EquationSolver.ConstantValue(a.Value) is { } x && EquationSolver.ConstantValue(b.Value) is { } y) return x == y;
        return false;
    }

    /// <summary>Applies the restriction the original relation places on the unknown, recording what was removed and why.</summary>
    public static SolveResult RestrictToDomain(SolveResult result, DomainSet domain)
    {
        ArgumentNullException.ThrowIfNull(result);
        ArgumentNullException.ThrowIfNull(domain);
        var scope = IntervalSolutionSet.From(domain.Values).Intervals;
        var rejected = new List<RejectedCandidate>(result.Rejected);
        SolutionSet restricted = result.Solutions;
        switch (result.Solutions)
        {
            case FiniteSolutionSet finite:
            {
                var kept = new List<SolutionEntry>();
                foreach (var entry in finite.Entries)
                {
                    if (ExactIntervals.Contains(scope, BoundOf(entry))) kept.Add(entry);
                    else rejected.Add(new(entry.Value, RejectionReason.OutsideDomain, "The value lies outside the restriction on the unknown."));
                }
                restricted = kept.Count == 0 ? new EmptySolutionSet() : new FiniteSolutionSet([.. kept]);
                break;
            }
            case IntervalSolutionSet intervals:
                restricted = FromIntervals(ExactIntervals.Intersect(intervals.Intervals, scope));
                break;
            case UniversalSolutionSet:
                restricted = FromIntervals(scope);
                break;
        }
        var diagnostics = result.Diagnostics.ToList();
        if (restricted is EmptySolutionSet && result.Solutions is not EmptySolutionSet)
            diagnostics.Add(new(Application.CasDiagnosticCode.DomainContradiction, "The restriction on the unknown removes every solution."));
        return new(result.Problem, result.Status, restricted, result.Completeness, result.Strategy, result.FallbackReason, result.Steps, rejected,
            diagnostics, domain, result.ProviderId, result.CompletenessNote);
    }

    /// <summary>The order a solution set is shown in: numbers ascending, families by form, branches as declared.</summary>
    public static SolutionSet Ordered(SolutionSet set) => set switch
    {
        FiniteSolutionSet finite => new FiniteSolutionSet([.. finite.Entries.OrderBy(static e => e.Approximation ?? double.PositiveInfinity).ThenBy(static e => e.Value.CanonicalForm, StringComparer.Ordinal)]),
        FamilySolutionSet families => new FamilySolutionSet([.. families.Families.OrderBy(static f => f.Template.CanonicalForm, StringComparer.Ordinal)]),
        TupleSolutionSet tuples => new TupleSolutionSet(tuples.Unknowns, [.. tuples.Tuples.OrderBy(static t => t.Values.Select(static v => v.Approximation ?? double.PositiveInfinity).ToArray(), TupleComparer.Instance)]),
        ConditionalSolutionSet conditional => new ConditionalSolutionSet([.. conditional.Branches.Select(static b => b with { Solutions = Ordered(b.Solutions) })]),
        _ => set
    };

    private sealed class TupleComparer : IComparer<double[]>
    {
        public static TupleComparer Instance { get; } = new();

        public int Compare(double[]? x, double[]? y)
        {
            for (var i = 0; i < Math.Min(x!.Length, y!.Length); i++)
            {
                var c = x[i].CompareTo(y[i]);
                if (c != 0) return c;
            }
            return x.Length.CompareTo(y.Length);
        }
    }

    /// <summary>Chooses the branch of a conditional set that applies to the given parameter values.</summary>
    public static SolutionSet? SelectBranch(ConditionalSolutionSet conditional, IReadOnlyDictionary<string, ExpressionNode> parameters)
    {
        ArgumentNullException.ThrowIfNull(conditional);
        ArgumentNullException.ThrowIfNull(parameters);
        SolutionSet? chosen = null;
        foreach (var branch in conditional.Branches)
        {
            if (RelationTruth.Evaluate(branch.Condition, parameters) is not { } holds) return null;
            if (!holds) continue;
            if (chosen is not null) return null;
            chosen = branch.Solutions;
        }
        return chosen;
    }

    /// <summary>
    /// The members of a family that fall in a window, for periodic solutions. Only integer-parameter families are enumerated, and the
    /// window must be bounded so the list is finite.
    /// </summary>
    public static IReadOnlyList<FamilyMember> MembersWithin(FamilySolutionSet families, double lower, double upper, int limit = 1000)
    {
        ArgumentNullException.ThrowIfNull(families);
        if (!double.IsFinite(lower) || !double.IsFinite(upper) || lower > upper) throw new ArgumentException("The window must be a bounded interval.");
        var members = new List<FamilyMember>();
        foreach (var family in families.Families)
        {
            if (family.Parameters is not [{ Role: ParameterRole.Integer } parameter]) continue;
            var at = (double k) => Number(SymbolicSubstituteInteger(family.Template, parameter.Name, k), new Dictionary<string, ExpressionNode>());
            var slope = (at(1) is { } one && at(0) is { } zero) ? one - zero : double.NaN;
            if (!double.IsFinite(slope) || slope == 0) continue;
            var first = (lower - at(0)!.Value) / slope;
            var last = (upper - at(0)!.Value) / slope;
            var from = (long)Math.Ceiling(Math.Min(first, last)) - 1;
            var to = (long)Math.Floor(Math.Max(first, last)) + 1;
            if (to - from > limit) throw new InvalidOperationException("The window holds more members than the limit.");
            for (var k = from; k <= to; k++)
            {
                if (at(k) is not { } value || value < lower - 1e-12 || value > upper + 1e-12) continue;
                members.Add(new(SymbolicSubstituteInteger(family.Template, parameter.Name, k), value, parameter.Name, k));
            }
        }
        return [.. members.OrderBy(static m => m.Approximation).ThenBy(static m => m.ParameterValue)];
    }

    private static ExpressionNode SymbolicSubstituteInteger(ExpressionNode template, string name, double k)
        => Symbolics.SymbolicEngine.Substitute(template, new Dictionary<string, ExpressionNode> { [name] = Int((long)k) });
}

/// <summary>One member of a periodic family: the value, and the parameter value that produced it.</summary>
public sealed record FamilyMember(ExpressionNode Value, double Approximation, string Parameter, long ParameterValue);
