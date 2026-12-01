using System.Collections.Immutable;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Solving;
using VoltaMathEngine.Substrate;

namespace VoltaMathEngine.Calculus;

public enum SingularityOrigin { ZeroDenominator, DomainBoundary, TrigonometricPole, PiecewiseBoundary }

/// <summary>A point where an expression may fail to be defined or continuous, with the condition that puts it there.</summary>
public sealed record Singularity(ExpressionNode Point, double Approximation, SingularityOrigin Origin, ExpressionNode Subject, string Reason);

/// <summary>
/// The candidate singularities of an expression on a scope. <see cref="IsComplete"/> is true only when every condition that could introduce
/// one was solved with a result that proves the root list complete; otherwise <see cref="Notes"/> says what was not searched.
/// </summary>
public sealed record SingularityReport(ImmutableArray<Singularity> Points, bool IsComplete, ImmutableArray<string> Notes);

/// <summary>Finds the points where denominators vanish, roots and logarithms reach the edge of their domain, trigonometric poles sit, and piecewise branches meet.</summary>
public static class SingularityAnalyzer
{
    public static SingularityReport Find(ExpressionNode expression, string variable, CalculusInterval? scope = null)
    {
        ArgumentNullException.ThrowIfNull(expression);
        var points = new List<Singularity>();
        var notes = new List<string>();
        var complete = true;
        var seen = new HashSet<string>(StringComparer.Ordinal);

        foreach (var requirement in LimitFunctionValue.Requirements(expression).Where(r => Ex.Mentions(r.Subject, variable)))
        {
            var key = requirement.Subject.CanonicalForm + "|" + requirement.Relation;
            if (!seen.Add(key)) continue;
            var origin = requirement.Reason.Contains("pole", StringComparison.Ordinal) ? SingularityOrigin.TrigonometricPole
                : requirement.Relation == DomainRelation.NonZero ? SingularityOrigin.ZeroDenominator : SingularityOrigin.DomainBoundary;
            var subject = origin == SingularityOrigin.TrigonometricPole && requirement.Subject is FunctionExpression { Arguments.Length: 1 } trig ? trig : requirement.Subject;
            var noted = notes.Count;
            if (SolveRoots(subject, variable, scope, requirement.Reason, origin, points, notes)) continue;
            // A condition whose roots were not solved still leaves no singular point when its subject is proven to keep one strict sign on the
            // scope: nonzero for a denominator, positive for the argument of a logarithm or a root.
            if (scope is { LowerClosed: false, UpperClosed: false } && origin != SingularityOrigin.TrigonometricPole && requirement.Relation is DomainRelation.NonZero or DomainRelation.Positive or DomainRelation.NonNegative
                && IntervalSign.Proves(subject, variable, scope.Lower, scope.Upper, positiveOnly: requirement.Relation != DomainRelation.NonZero))
            {
                notes.RemoveRange(noted, notes.Count - noted);
                continue;
            }
            complete = false;
        }

        foreach (var piecewise in expression.TraversePreOrder().OfType<PiecewiseExpression>())
        {
            foreach (var branch in piecewise.Branches)
            {
                var set = DoubleFunction.ConditionSet(branch.Condition, variable);
                if (set is null) { complete = false; notes.Add("A piecewise condition could not be turned into intervals: " + branch.Condition.CanonicalForm); continue; }
                foreach (var interval in set.Intervals)
                {
                    foreach (var edge in new[] { interval.Lower, interval.Upper })
                    {
                        if (edge is not { } rational) continue;
                        var node = Ex.Rat(rational);
                        AddPoint(points, scope, new Singularity(node, rational.ToDouble(), SingularityOrigin.PiecewiseBoundary, branch.Condition, "A piecewise branch boundary."));
                    }
                }
            }
        }

        var ordered = points.GroupBy(static p => p.Point.CanonicalForm, StringComparer.Ordinal).Select(static g => g.First()).OrderBy(static p => p.Approximation).ToImmutableArray();
        return new(ordered, complete, [.. notes]);
    }

    /// <summary>The real roots of an expression on a scope, solved exactly where the solver can. The flag is true only when the solver proved the list complete.</summary>
    internal static (ImmutableArray<Singularity> Roots, bool Complete, ImmutableArray<string> Notes) RootsOf(ExpressionNode expression, string variable, CalculusInterval scope)
    {
        var points = new List<Singularity>();
        var notes = new List<string>();
        var complete = SolveRoots(expression, variable, scope, "A root of the expression.", SingularityOrigin.ZeroDenominator, points, notes);
        // An expression proven to keep one strict sign on an open interval has no root there, whatever the solver could not do; a closed end is
        // left to the solver, since the proof does not reach it. Points already found stay, as cuts where a factor is not defined.
        if (!complete && !scope.LowerClosed && !scope.UpperClosed && IntervalSign.Proves(expression, variable, scope.Lower, scope.Upper, positiveOnly: false))
        {
            notes.Clear();
            complete = true;
        }
        return ([.. points.GroupBy(static p => p.Point.CanonicalForm, StringComparer.Ordinal).Select(static g => g.First()).OrderBy(static p => p.Approximation)], complete, [.. notes]);
    }

    private static bool SolveRoots(ExpressionNode subject, string variable, CalculusInterval? scope, string reason, SingularityOrigin origin, List<Singularity> points, List<string> notes)
    {
        // b^p is zero exactly where b is zero when p is a positive rational constant.
        if (subject is BinaryExpression { Operator: "^" } power && !Ex.Mentions(power.Right, variable) && Ex.TryRational(power.Right, out var exponent) && exponent > Rational.Zero)
            return SolveRoots(power.Left, variable, scope, reason, origin, points, notes);
        // √u is zero exactly where u is.
        if (subject is FunctionExpression { Name: "sqrt", Arguments.Length: 1 } root)
            return SolveRoots(root.Arguments[0], variable, scope, reason, origin, points, notes);
        // c·u, for a constant c proven nonzero by a certified enclosure, is zero exactly where u is.
        if (subject is BinaryExpression { Operator: "*" } scaled && (NonZeroConstant(scaled.Left, variable) ? scaled.Right : NonZeroConstant(scaled.Right, variable) ? scaled.Left : null) is { } scaledPart)
            return SolveRoots(scaledPart, variable, scope, reason, origin, points, notes);
        // A product is zero exactly where one of its factors is, so each factor is solved on its own and the search is complete only when both
        // searches are; a point where one factor is not defined only adds a cut.
        if (subject is BinaryExpression { Operator: "*" } product && Ex.Mentions(product.Left, variable) && Ex.Mentions(product.Right, variable))
            return SolveRoots(product.Left, variable, scope, reason, origin, points, notes)
                & SolveRoots(product.Right, variable, scope, reason, origin, points, notes);
        // |u| is zero exactly where u is, and the real logarithm log u is zero exactly where u = 1, which is inside its domain u > 0.
        if (subject is FunctionExpression { Name: "abs", Arguments.Length: 1 } magnitude)
            return SolveRoots(magnitude.Arguments[0], variable, scope, reason, origin, points, notes);
        // log |v| is zero exactly where v = 1 or v = -1, so both are solved and the search is complete only when both searches are.
        if (subject is FunctionExpression { Name: "log" or "ln", Arguments: [FunctionExpression { Name: "abs", Arguments.Length: 1 } inner] } && Ex.Mentions(inner, variable))
            return SolveRoots(Ex.Sub(inner.Arguments[0], Ex.Int(1)), variable, scope, reason, origin, points, notes)
                & SolveRoots(Ex.Add(inner.Arguments[0], Ex.Int(1)), variable, scope, reason, origin, points, notes);
        if (subject is FunctionExpression { Name: "log" or "ln", Arguments.Length: 1 } logarithm && Ex.Mentions(logarithm.Arguments[0], variable))
            return SolveRoots(Ex.Sub(logarithm.Arguments[0], Ex.Int(1)), variable, scope, reason, origin, points, notes);
        // log u − c is zero exactly where u = e^c, for a constant c. When u is the variable itself that is the root; when u is a further
        // logarithm, log v − e^c is solved the same way, so the roots of iterated logarithms such as log log x − 1 come one level at a time.
        if (LogarithmMinusConstant(subject, variable) is var (argument, constant)
            && (argument is SymbolExpression { Name: var name } && name == variable || LogarithmOf(argument, variable) || argument is FunctionExpression { Name: "abs", Arguments.Length: 1 }))
        {
            var level = Ex.Pow(Ex.E, constant);
            // log |v| − c is zero exactly where v = e^c or v = −e^c.
            if (argument is FunctionExpression { Name: "abs", Arguments: [var inside] })
                return SolveRoots(Ex.Sub(inside, level), variable, scope, reason, origin, points, notes)
                    & SolveRoots(Ex.Add(inside, level), variable, scope, reason, origin, points, notes);
            if (argument is not SymbolExpression)
                return SolveRoots(Ex.Sub(argument, level), variable, scope, reason, origin, points, notes);
            var approximation = Math.Exp(ApproximateOf(constant));
            if (!double.IsFinite(approximation)) return Note(notes, "The root e^c of " + subject.CanonicalForm + " has no real approximation.");
            AddPoint(points, scope, new Singularity(level, approximation, origin, subject, reason));
            return true;
        }
        SolveResult result;
        try
        {
            var relation = new BinaryExpression("==", subject, Ex.Int(0));
            result = RelationSolver.Solve(new SolverRequest(relation, [variable], SolveDomain.Real));
        }
        catch (Exception exception) when (exception is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            notes.Add("The condition " + subject.CanonicalForm + " could not be solved: " + exception.Message);
            return false;
        }
        switch (result.Solutions)
        {
            case FiniteSolutionSet finite:
                foreach (var entry in finite.Entries)
                {
                    var approximation = entry.Approximation ?? ApproximateOf(entry.Value);
                    if (double.IsNaN(approximation)) { notes.Add("A root of " + subject.CanonicalForm + " has no real approximation."); continue; }
                    AddPoint(points, scope, new Singularity(entry.Value, approximation, origin, subject, reason));
                }
                if (result.Completeness is SolutionCompleteness.ProvenComplete or SolutionCompleteness.CompleteWithinDeclaredFiniteDomain) return true;
                notes.Add("The roots of " + subject.CanonicalForm + " are not proven complete.");
                return false;
            case EmptySolutionSet:
                return result.Completeness is SolutionCompleteness.ProvenComplete or SolutionCompleteness.CompleteWithinDeclaredFiniteDomain
                    || Note(notes, "The condition " + subject.CanonicalForm + " = 0 was reported empty without proof of completeness.");
            case FamilySolutionSet family:
                return ExpandFamilies(family, subject, variable, scope, reason, origin, points, notes);
            case UniversalSolutionSet:
                notes.Add("The condition " + subject.CanonicalForm + " = 0 holds everywhere, so the expression is undefined everywhere.");
                return false;
            default:
                notes.Add("The condition " + subject.CanonicalForm + " = 0 was not solved to a point list.");
                return false;
        }
    }

    /// <summary>True for a constant whose certified rational enclosure excludes 0.</summary>
    private static bool NonZeroConstant(ExpressionNode node, string variable)
        => !Ex.Mentions(node, variable) && BoxEnclosure.Of(node, new RationalBox(new Dictionary<string, CertifiedEnclosure>(StringComparer.Ordinal))) is { } enclosure
            && !enclosure.Contains(Rational.Zero);

    private static bool LogarithmOf(ExpressionNode node, string variable)
        => node is FunctionExpression { Name: "log" or "ln", Arguments.Length: 1 } logarithm && Ex.Mentions(logarithm.Arguments[0], variable);

    /// <summary>The argument u and the constant c when the expression is log u − c, c − log u, log u + c or c + log u, with c free of the variable.</summary>
    private static (ExpressionNode Argument, ExpressionNode Constant)? LogarithmMinusConstant(ExpressionNode subject, string variable)
    {
        static ExpressionNode? Argument(ExpressionNode node, string variable)
            => node is FunctionExpression { Name: "log" or "ln", Arguments.Length: 1 } logarithm && Ex.Mentions(logarithm.Arguments[0], variable) ? logarithm.Arguments[0] : null;
        if (subject is not BinaryExpression { Operator: "+" or "-" } sum) return null;
        if (Argument(sum.Left, variable) is { } left && !Ex.Mentions(sum.Right, variable))
            return (left, sum.Operator == "-" ? sum.Right : Ex.Neg(sum.Right));
        if (Argument(sum.Right, variable) is { } right && !Ex.Mentions(sum.Left, variable))
            return (right, sum.Operator == "-" ? sum.Left : Ex.Neg(sum.Left));
        return null;
    }

    private static bool Note(List<string> notes, string text)
    {
        notes.Add(text);
        return false;
    }

    /// <summary>Periodic root families are enumerated only on a bounded scope; unbounded scopes are reported as incomplete.</summary>
    private static bool ExpandFamilies(FamilySolutionSet family, ExpressionNode subject, string variable, CalculusInterval? scope, string reason, SingularityOrigin origin, List<Singularity> points, List<string> notes)
    {
        if (scope is null || !scope.IsBounded)
        {
            notes.Add("The roots of " + subject.CanonicalForm + " form an infinite family and no bounded scope was given to enumerate them.");
            return false;
        }
        foreach (var entry in family.Families)
        {
            if (entry.Parameters.Length != 1 || entry.Parameters[0].Role != ParameterRole.Integer) { notes.Add("A root family with several parameters was not enumerated."); return false; }
            var name = entry.Parameters[0].Name;
            var template = DoubleFunction.TryCompile(entry.Template, name, out var f, out _) ? f : null;
            if (template is null) { notes.Add("A root family could not be evaluated."); return false; }
            var lowGuess = template(0);
            var step = template(1) - lowGuess;
            if (!double.IsFinite(step) || Math.Abs(step) < 1e-12) { notes.Add("A root family has no usable spacing."); return false; }
            var first = (int)Math.Floor((scope.LowerValue - lowGuess) / step) - 1;
            var last = (int)Math.Ceiling((scope.UpperValue - lowGuess) / step) + 1;
            if (first > last) (first, last) = (last, first);
            if (last - first > 10_000) { notes.Add("A root family has too many members on the scope."); return false; }
            for (var k = first; k <= last; k++)
            {
                var value = Ex.Substitute(entry.Template, name, Ex.Int(k));
                var simplified = Ex.SimplifyKeeping(value, []);
                AddPoint(points, scope, new Singularity(simplified, template(k), origin, subject, reason));
            }
        }
        return true;
    }

    private static void AddPoint(List<Singularity> points, CalculusInterval? scope, Singularity point)
    {
        const double tolerance = 1e-12;
        if (scope is not null && (point.Approximation < scope.LowerValue - tolerance || point.Approximation > scope.UpperValue + tolerance)) return;
        points.Add(point);
    }

    private static double ApproximateOf(ExpressionNode node)
        => DoubleFunction.TryCompile(node, "\u0001", out var function, out _) ? function(0) : double.NaN;
}
