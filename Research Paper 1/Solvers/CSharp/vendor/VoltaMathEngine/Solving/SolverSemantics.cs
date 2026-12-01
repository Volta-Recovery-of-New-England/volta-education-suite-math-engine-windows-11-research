using System.Collections.Immutable;
using VoltaMathEngine.Application;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;
using static VoltaMathEngine.Solving.SolverSupport;

namespace VoltaMathEngine.Solving;

/// <summary>Whether a relation holds for given values, with comparisons judged to double precision.</summary>
public static class RelationTruth
{
    private const double Tolerance = 1e-9;

    /// <summary>True or false for a relation, false where a side is undefined, and null when the node is not a relation.</summary>
    public static bool? Evaluate(ExpressionNode relation, IReadOnlyDictionary<string, ExpressionNode> assignment)
    {
        switch (relation)
        {
            case LiteralExpression { LiteralKind: LiteralKind.Boolean, Value: var text }: return bool.Parse(text);
            case UnaryExpression { Operator: "!" or "not", Operand: var operand }: return !Evaluate(operand, assignment);
            case BinaryExpression { Operator: "and" or "&&" } and:
                return Evaluate(and.Left, assignment) is { } l1 && Evaluate(and.Right, assignment) is { } r1 ? l1 && r1 : null;
            case BinaryExpression { Operator: "or" or "||" } or:
                return Evaluate(or.Left, assignment) is { } l2 && Evaluate(or.Right, assignment) is { } r2 ? l2 || r2 : null;
            case BinaryExpression { Operator: "=" or "==" or "!=" or "<" or "<=" or ">" or ">=" } comparison:
            {
                var left = Number(comparison.Left, assignment);
                var right = Number(comparison.Right, assignment);
                if (left is null || right is null) return false;
                var equal = Math.Abs(left.Value - right.Value) <= Tolerance * (1 + Math.Abs(left.Value) + Math.Abs(right.Value));
                return comparison.Operator switch
                {
                    "=" or "==" => equal,
                    "!=" => !equal,
                    "<" => !equal && left.Value < right.Value,
                    "<=" => equal || left.Value < right.Value,
                    ">" => !equal && left.Value > right.Value,
                    _ => equal || left.Value > right.Value
                };
            }
            default: return null;
        }
    }
}

/// <summary>Re-checks any result against the original relation: equations, inequalities, systems and regions.</summary>
public static class OriginalRelationVerifier
{
    public static IReadOnlyList<SolutionAudit> Verify(SolveResult result)
    {
        ArgumentNullException.ThrowIfNull(result);
        if (result.Status is SolveStatus.Unsupported or SolveStatus.ProviderUnavailable) return [];
        return RelationSolver.Classify(result.Problem) switch
        {
            RelationKind.Equation => result.Solutions is IntervalSolutionSet or UniversalSolutionSet ? AuditOneUnknown(result) : SolutionVerifier.Audit(result),
            RelationKind.Inequality => result.Problem.Targets.Length == 1 ? AuditOneUnknown(result) : AuditRegion(result),
            RelationKind.System => AuditSystem(result),
            _ => []
        };
    }

    private static IReadOnlyList<SolutionAudit> AuditOneUnknown(SolveResult result)
    {
        var audits = new List<SolutionAudit>();
        var variable = result.Problem.Variable;
        if (SolutionSetOperations.ToIntervals(result.Solutions) is not { } intervals) return audits;
        var outside = ExactIntervals.Complement(intervals);

        void Probe(string label, double value, bool expected)
        {
            var truth = RelationTruth.Evaluate(result.Problem.Relation, new Dictionary<string, ExpressionNode> { [variable] = new NumericValueExpression(NumericValue.Approximate(value)) });
            audits.Add(new(label, truth == expected, truth == expected
                ? (expected ? "The sampled value satisfies the original relation." : "The sampled value correctly fails the original relation.")
                : (expected ? "A value inside the reported set does not satisfy the original relation." : "A value outside the reported set satisfies the original relation.")));
        }

        void Sweep(ImmutableArray<SolutionInterval> set, bool expected)
        {
            foreach (var interval in set)
            {
                if (interval.Lower is not null && interval.Upper is not null && SolutionBound.Compare(interval.Lower, interval.Upper) == 0)
                {
                    if (interval.Lower.Rational is not null) Probe($"{variable} = {interval.Lower.Approximate():0.######}", interval.Lower.Approximate(), expected);
                    continue;
                }
                var sample = ExactIntervals.SampleBetween(interval.Lower, interval.Upper);
                Probe($"{variable} = {sample.ToDouble():0.######}", sample.ToDouble(), expected);
                foreach (var (bound, closed) in new[] { (interval.Lower, interval.LowerClosed), (interval.Upper, interval.UpperClosed) })
                    if (bound?.Rational is not null && (expected || closed)) Probe($"{variable} = {bound.Approximate():0.######}", bound.Approximate(), expected ? closed : false);
            }
        }
        Sweep(intervals, true);
        Sweep(outside, false);
        return audits;
    }

    private static IReadOnlyList<SolutionAudit> AuditSystem(SolveResult result)
    {
        var audits = new List<SolutionAudit>();
        var equations = SystemSolver.Equations(result.Problem.Relation);
        switch (result.Solutions)
        {
            case TupleSolutionSet tuples:
                foreach (var tuple in tuples.Tuples)
                {
                    var assignment = tuples.Unknowns.Select((name, i) => (name, node: (ExpressionNode)new NumericValueExpression(NumericValue.Approximate(tuple.Values[i].Approximation ?? double.NaN))))
                        .ToDictionary(static p => p.name, static p => p.node);
                    var holds = equations.All(equation => RelationTruth.Evaluate(equation, assignment) == true);
                    audits.Add(new("(" + string.Join(", ", tuple.Values.Select(static v => (v.Approximation ?? double.NaN).ToString("0.######", System.Globalization.CultureInfo.InvariantCulture))) + ")",
                        holds, holds ? "The tuple satisfies every original equation." : "The tuple fails an original equation."));
                }
                break;
            case ParametricTupleSolutionSet family:
                foreach (var t in new[] { -2.0, 0.0, 1.5, 3.0 })
                {
                    var parameterValues = family.Parameters.ToDictionary(static p => p.Name, _ => (ExpressionNode)new NumericValueExpression(NumericValue.Approximate(t)));
                    var assignment = new Dictionary<string, ExpressionNode>();
                    for (var i = 0; i < family.Unknowns.Length; i++)
                    {
                        var value = Number(family.Components[i], parameterValues);
                        if (value is null) continue;
                        assignment[family.Unknowns[i]] = new NumericValueExpression(NumericValue.Approximate(value.Value));
                    }
                    var holds = equations.All(equation => RelationTruth.Evaluate(equation, assignment) == true);
                    audits.Add(new($"parameter = {t}", holds, holds ? "The family member satisfies every original equation." : "The family member fails an original equation."));
                }
                break;
        }
        return audits;
    }

    private static IReadOnlyList<SolutionAudit> AuditRegion(SolveResult result)
    {
        var audits = new List<SolutionAudit>();
        if (result.Solutions is not RegionSolutionSet region) return audits;
        var axes = region.Axes;
        foreach (var x in new[] { -3.0, -1.0, 0.0, 0.5, 2.0 })
        foreach (var y in new[] { -2.0, 0.0, 1.0, 3.0 })
        {
            var assignment = new Dictionary<string, ExpressionNode>
            {
                [axes[0]] = new NumericValueExpression(NumericValue.Approximate(x)),
                [axes[1]] = new NumericValueExpression(NumericValue.Approximate(y))
            };
            var viaDefining = RelationTruth.Evaluate(region.Defining, assignment);
            var viaOriginal = RelationTruth.Evaluate(result.Problem.Relation, assignment);
            audits.Add(new($"({x}, {y})", viaDefining == viaOriginal, viaDefining == viaOriginal ? "The region agrees with the original relation at this point." : "The region disagrees with the original relation at this point."));
        }
        return audits;
    }
}

public enum Equivalence { Equivalent, Different, Undetermined }

/// <summary>Whether two solution sets describe the same solutions. Combinations it cannot judge are reported as undetermined, never as equal.</summary>
public static class SolutionEquivalence
{
    public static Equivalence Compare(SolutionSet a, SolutionSet b)
    {
        ArgumentNullException.ThrowIfNull(a);
        ArgumentNullException.ThrowIfNull(b);
        if (SolutionSetOperations.ToIntervals(a) is { } left && SolutionSetOperations.ToIntervals(b) is { } right)
            return SameIntervals(ExactIntervals.Normalize(left), ExactIntervals.Normalize(right)) ? Equivalence.Equivalent : Equivalence.Different;

        switch (a, b)
        {
            case (TupleSolutionSet x, TupleSolutionSet y):
                if (!x.Unknowns.SequenceEqual(y.Unknowns) || x.Tuples.Length != y.Tuples.Length) return Equivalence.Different;
                for (var i = 0; i < x.Tuples.Length; i++)
                    for (var j = 0; j < x.Unknowns.Length; j++)
                        if (!Close(x.Tuples[i].Values[j].Approximation, y.Tuples[i].Values[j].Approximation)) return Equivalence.Different;
                return Equivalence.Equivalent;
            case (FamilySolutionSet x, FamilySolutionSet y):
            {
                var xs = SolutionSetOperations.MembersWithin(x, -25, 25);
                var ys = SolutionSetOperations.MembersWithin(y, -25, 25);
                if (xs.Count != ys.Count) return Equivalence.Different;
                return xs.Zip(ys).All(pair => Close(pair.First.Approximation, pair.Second.Approximation)) ? Equivalence.Equivalent : Equivalence.Different;
            }
            case (ConditionalSolutionSet x, ConditionalSolutionSet y):
            {
                if (x.Branches.Length != y.Branches.Length) return Equivalence.Different;
                var verdict = Equivalence.Equivalent;
                for (var i = 0; i < x.Branches.Length; i++)
                {
                    if (x.Branches[i].Condition.CanonicalForm != y.Branches[i].Condition.CanonicalForm) return Equivalence.Undetermined;
                    var inner = Compare(x.Branches[i].Solutions, y.Branches[i].Solutions);
                    if (inner == Equivalence.Different) return Equivalence.Different;
                    if (inner == Equivalence.Undetermined) verdict = Equivalence.Undetermined;
                }
                return verdict;
            }
            default:
                return a.GetType() == b.GetType() ? Equivalence.Undetermined : Equivalence.Different;
        }
    }

    private static bool Close(double? x, double? y) => x is { } a && y is { } b && Math.Abs(a - b) <= 1e-9 * (1 + Math.Abs(a) + Math.Abs(b));

    private static bool SameIntervals(ImmutableArray<SolutionInterval> a, ImmutableArray<SolutionInterval> b)
    {
        if (a.Length != b.Length) return false;
        for (var i = 0; i < a.Length; i++)
        {
            if (a[i].LowerClosed != b[i].LowerClosed || a[i].UpperClosed != b[i].UpperClosed) return false;
            if (!SameBound(a[i].Lower, b[i].Lower) || !SameBound(a[i].Upper, b[i].Upper)) return false;
        }
        return true;
    }

    private static bool SameBound(SolutionBound? x, SolutionBound? y)
        => x is null || y is null ? x is null && y is null : SolutionBound.Compare(x, y) == 0;
}

public enum SymbolRole { Unknown, FreeParameter, Constant }

/// <summary>Sorts the symbols of a relation into unknowns, free parameters and named constants.</summary>
public static class ParameterClassifier
{
    public static IReadOnlyDictionary<string, SymbolRole> Classify(ExpressionNode relation, IEnumerable<string> unknowns)
    {
        ArgumentNullException.ThrowIfNull(relation);
        var unknownSet = new HashSet<string>(unknowns, StringComparer.Ordinal);
        var roles = new SortedDictionary<string, SymbolRole>(StringComparer.Ordinal);
        foreach (var name in unknownSet) roles[name] = SymbolRole.Unknown;
        foreach (var symbol in relation.TraversePreOrder().OfType<SymbolExpression>().Select(static s => s.Name))
        {
            if (unknownSet.Contains(symbol)) continue;
            roles[symbol] = SolverRequest.IsConstantName(symbol) ? SymbolRole.Constant : SymbolRole.FreeParameter;
        }
        return roles;
    }
}

/// <summary>Generated parameter names. They never reuse a symbol already in the problem, so a family cannot capture a user's variable.</summary>
public static class ParameterNamespace
{
    public static string Allocate(IEnumerable<string> taken) => EquationSolver.FreshParameter(taken);

    /// <summary>Bound parameters of a result that clash with a symbol of the original problem or with each other.</summary>
    public static IReadOnlyList<string> Collisions(SolveResult result)
    {
        ArgumentNullException.ThrowIfNull(result);
        var original = Symbols(result.Problem.Relation).Concat(result.Problem.Targets).ToHashSet(StringComparer.Ordinal);
        var bound = new List<string>();
        switch (result.Solutions)
        {
            case FamilySolutionSet families: foreach (var f in families.Families) bound.AddRange(f.Parameters.Select(static p => p.Name)); break;
            case ParametricTupleSolutionSet tuples: bound.AddRange(tuples.Parameters.Select(static p => p.Name)); break;
        }
        var clashes = bound.Where(original.Contains).ToList();
        return [.. clashes.Distinct(StringComparer.Ordinal)];
    }
}

/// <summary>Reports effort limits before work starts, so an oversized problem stops with a structured reason instead of running unbounded.</summary>
public static class SolverBudget
{
    public static string? Check(SolverRequest request)
    {
        ArgumentNullException.ThrowIfNull(request);
        var profile = request.Profile;
        var nodes = request.Relation.TraversePreOrder().Count();
        if (nodes > profile.MaxTermGrowth) return $"The relation has {nodes} parts, more than the {profile.MaxTermGrowth} this effort level allows.";
        foreach (var equation in SystemSolver.Equations(request.Relation))
        {
            if (equation is not BinaryExpression comparison) continue;
            if (TryPolynomial(Sub(comparison.Left, comparison.Right), out var polynomial) && polynomial.TotalDegree > profile.MaxIterations)
                return $"The polynomial has degree {polynomial.TotalDegree}, more than the {profile.MaxIterations} this effort level allows.";
        }
        return null;
    }
}

/// <summary>Turns a result into the stable diagnostics that describe how it was reached.</summary>
public static class SolverDiagnostics
{
    public static ImmutableArray<SolverDiagnosticNote> Classify(SolveResult result)
    {
        ArgumentNullException.ThrowIfNull(result);
        var notes = new List<SolverDiagnosticNote>();
        if (result.Status == SolveStatus.Solved && result.Solutions is EmptySolutionSet && (result.Domain?.IsEmpty == true
            || (result.Rejected.Length > 0 && result.Rejected.All(static r => r.Reason is RejectionReason.OutsideDomain or RejectionReason.ViolatesBranchCondition))))
            notes.Add(new(CasDiagnosticCode.DomainContradiction, "Every candidate lay outside the domain of the original relation."));
        if (result.UsedImplicationOnlySteps)
            notes.Add(new(CasDiagnosticCode.TransformationNotEquivalent, "At least one step only implied the next relation, so every answer was checked in the original."));
        if (result.Completeness is SolutionCompleteness.SearchLimited or SolutionCompleteness.LocalOnly && result.Status != SolveStatus.Unsupported)
            notes.Add(new(CasDiagnosticCode.IncompleteSearch, result.CompletenessNote ?? "Only part of the possible values was searched."));
        if (result.Solutions is FiniteSolutionSet finite && finite.Entries.Any(static e => e.Multiplicity > 1 && e.Verification == SolutionVerification.VerifiedByResidual))
            notes.Add(new(CasDiagnosticCode.MultipleRootSuspected, "A repeated root was only checked by its residual."));
        return [.. notes];
    }

    /// <summary>The diagnostic a numerical provider's failure maps to, so provider reports and solver reports share one taxonomy.</summary>
    public static CasDiagnosticCode ForNumericalFailure(NumericalFailure failure) => failure switch
    {
        NumericalFailure.NoSignChange => CasDiagnosticCode.NoBracket,
        NumericalFailure.SingularJacobian => CasDiagnosticCode.SingularJacobian,
        NumericalFailure.DidNotConverge => CasDiagnosticCode.NonConvergence,
        NumericalFailure.RepeatedRootSuspected => CasDiagnosticCode.MultipleRootSuspected,
        NumericalFailure.EffortLimit => CasDiagnosticCode.ResourceExhaustion,
        _ => throw new ArgumentOutOfRangeException(nameof(failure))
    };
}

public enum NumericalFailure { NoSignChange, SingularJacobian, DidNotConverge, RepeatedRootSuspected, EffortLimit }
