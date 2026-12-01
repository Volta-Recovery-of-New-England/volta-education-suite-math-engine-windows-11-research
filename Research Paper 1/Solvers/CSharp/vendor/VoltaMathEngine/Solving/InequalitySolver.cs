using System.Collections.Immutable;
using System.Numerics;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Substrate;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Ui;
using VoltaMathEngine.Verification;
using static VoltaMathEngine.Solving.SolverSupport;

namespace VoltaMathEngine.Solving;

/// <summary>An interval whose endpoints are expressions in free parameters, for parametric linear inequalities.</summary>
public sealed record ParametricInterval(ExpressionNode? Lower, bool LowerClosed, ExpressionNode? Upper, bool UpperClosed);

public sealed record ParametricIntervalSolutionSet(ImmutableArray<ParametricInterval> Intervals) : SolutionSet;

/// <summary>A region of the plane described by its defining relation and the curves that bound it.</summary>
public sealed record RegionSolutionSet(ExpressionNode Defining, ImmutableArray<ExpressionNode> Boundaries, bool BoundaryIncluded, ImmutableArray<string> Axes) : SolutionSet;

/// <summary>
/// Inequalities in one unknown: sign analysis for polynomial and rational forms, rewriting for absolute value and square roots,
/// monotone inversion for a single power or logarithm, and boolean combinations of those. Answers are exact interval unions.
/// </summary>
public static class InequalitySolver
{
    private static readonly string[] ComparisonOperators = ["<", "<=", ">", ">=", "!="];

    public static bool IsInequality(ExpressionNode relation) => relation switch
    {
        BinaryExpression { Operator: "<" or "<=" or ">" or ">=" or "!=" } => true,
        BinaryExpression { Operator: "and" or "&&" or "or" or "||" } logic => IsInequalityOrEquality(logic.Left) && IsInequalityOrEquality(logic.Right) && (IsInequality(logic.Left) || IsInequality(logic.Right)),
        UnaryExpression { Operator: "!" or "not", Operand: var operand } => IsInequality(operand),
        _ => false
    };

    private static bool IsInequalityOrEquality(ExpressionNode node) => IsInequality(node) || node is BinaryExpression { Operator: "=" or "==" };

    public static SolveResult Solve(SolverRequest request)
    {
        ArgumentNullException.ThrowIfNull(request);
        if (request.Domain != SolveDomain.Real) return SolveResult.Unsupported(request, "inequality-dispatch", "Ordering is only defined for real values, so inequalities are solved in the real domain.");
        if (StructuralProviders.FirstRequired(request.Relation) is { } provider) return SolveResult.ProviderMissing(request, "structural-form", provider);
        if (request.Targets.Length == 2) return SolveRegion(request);
        if (request.Targets.Length != 1) return SolveResult.Unsupported(request, "inequality-dispatch", "An inequality solver call takes one or two unknowns.");
        try
        {
            var node = request.Relation;
            if (node is BinaryExpression { Operator: "<" or "<=" or ">" or ">=" } leaf && ParametricLinear(request, leaf) is { } parametric) return parametric;
            var outcome = SolveNode(request, node);
            if (outcome.Missing is { } missing) return SolveResult.ProviderMissing(request, outcome.Strategy, missing);
            if (outcome.Declined is { } reason) return SolveResult.Unsupported(request, outcome.Strategy, reason);
            var intervals = outcome.Intervals!.Value;
            if (request.SearchScope is { } scope) intervals = ExactIntervals.Intersect(intervals, IntervalSolutionSet.From(scope).Intervals);
            return Decide(request, outcome, intervals);
        }
        catch (InvalidOperationException exception) when (exception.Message.Contains("order by approximation", StringComparison.Ordinal))
        {
            return SolveResult.Unsupported(request, "inequality-dispatch", "Two endpoints could not be ordered reliably.");
        }
    }

    /// <summary>Finishes an equation whose branch holds across a range by solving the equivalent condition as a compound relation.</summary>
    internal static SolveResult Reroute(SolverRequest request, string strategy, IEnumerable<SolveStep> steps, ExpressionNode condition)
    {
        var outcome = SolveNode(request, condition);
        if (outcome.Missing is { } missing) return SolveResult.ProviderMissing(request, strategy, missing);
        if (outcome.Declined is { } reason) return SolveResult.Unsupported(request, strategy, reason);
        var intervals = outcome.Intervals!.Value;
        if (request.SearchScope is { } scope) intervals = ExactIntervals.Intersect(intervals, IntervalSolutionSet.From(scope).Intervals);
        SolutionSet set = intervals.IsEmpty ? new EmptySolutionSet() : intervals is [{ Lower: null, Upper: null }] ? new UniversalSolutionSet() : new IntervalSolutionSet(intervals);
        return new(request, SolveStatus.Solved, set, SolutionCompleteness.ProvenComplete, strategy, steps: [.. steps, .. outcome.Steps],
            completenessNote: "The equation holds on the listed intervals and points, found by solving the condition under which each branch applies.");
    }

    private static SolveResult Decide(SolverRequest request, Outcome outcome, ImmutableArray<SolutionInterval> intervals)
    {
        SolutionSet set = intervals.IsEmpty ? new EmptySolutionSet()
            : intervals is [{ Lower: null, Upper: null }] ? new UniversalSolutionSet()
            : new IntervalSolutionSet(intervals);
        return new(request, SolveStatus.Solved, set, SolutionCompleteness.ProvenComplete, outcome.Strategy, steps: outcome.Steps,
            completenessNote: "The solution set is the exact union of the listed intervals.");
    }

    // ---- single-unknown dispatch ----

    private sealed record Outcome(string Strategy, ImmutableArray<SolutionInterval>? Intervals, List<SolveStep> Steps, string? Declined = null, string? Missing = null)
    {
        public static Outcome Decline(string strategy, string reason) => new(strategy, null, [], reason);
    }

    private static Outcome SolveNode(SolverRequest request, ExpressionNode node)
    {
        switch (node)
        {
            case BinaryExpression { Operator: "and" or "&&" } and:
            {
                var l = SolveNode(request, and.Left);
                if (l.Intervals is null) return l;
                var r = SolveNode(request, and.Right);
                if (r.Intervals is null) return r;
                return new("compound-logic", ExactIntervals.Intersect(l.Intervals.Value, r.Intervals.Value), [.. l.Steps, .. r.Steps]);
            }
            case BinaryExpression { Operator: "or" or "||" } or:
            {
                var l = SolveNode(request, or.Left);
                if (l.Intervals is null) return l;
                var r = SolveNode(request, or.Right);
                if (r.Intervals is null) return r;
                return new("compound-logic", ExactIntervals.Union(l.Intervals.Value, r.Intervals.Value), [.. l.Steps, .. r.Steps]);
            }
            case UnaryExpression { Operator: "!" or "not", Operand: var operand }:
                return SolveNode(request, Negate(operand));
            case BinaryExpression { Operator: "!=" } notEqual:
            {
                var below = SolveLeaf(request, new BinaryExpression("<", notEqual.Left, notEqual.Right));
                var above = SolveLeaf(request, new BinaryExpression(">", notEqual.Left, notEqual.Right));
                if (below.Intervals is null) return below;
                if (above.Intervals is null) return above;
                return new(below.Strategy, ExactIntervals.Union(below.Intervals.Value, above.Intervals.Value), [.. below.Steps, .. above.Steps]);
            }
            case BinaryExpression { Operator: "=" or "==" } equality:
            {
                var solved = EquationSolver.Solve(new SolverRequest(equality, request.Targets, request.Domain, request.Assumptions, null, request.Preference, request.Profile));
                if (solved.Status == SolveStatus.ProviderUnavailable) return new(solved.Strategy, null, [], Missing: solved.ProviderId);
                return solved.Solutions switch
                {
                    FiniteSolutionSet finite when solved.Status == SolveStatus.Solved => new(solved.Strategy, ExactIntervals.Normalize(finite.Entries.Select(PointOf)), [.. solved.Steps]),
                    EmptySolutionSet => new(solved.Strategy, ExactIntervals.None, [.. solved.Steps]),
                    UniversalSolutionSet => new(solved.Strategy, ExactIntervals.All, [.. solved.Steps]),
                    _ => Outcome.Decline(solved.Strategy, "an equality inside the combination does not reduce to a finite set")
                };
            }
            case BinaryExpression { Operator: "<" or "<=" or ">" or ">=" } leaf:
                return SolveLeaf(request, leaf);
            case LiteralExpression { LiteralKind: LiteralKind.Boolean, Value: var text }:
                return new("compound-logic", bool.Parse(text) ? ExactIntervals.All : ExactIntervals.None, []);
            default:
                return Outcome.Decline("inequality-dispatch", "the relation is not a comparison or a combination of comparisons");
        }
    }

    private static SolutionInterval PointOf(SolutionEntry entry) => SolutionInterval.Point(SolutionSetOperations.BoundOf(entry));

    /// <summary>The logical negation, pushed to the comparisons so values outside a relation's domain stay excluded.</summary>
    private static ExpressionNode Negate(ExpressionNode node) => node switch
    {
        BinaryExpression { Operator: "<" } c => new BinaryExpression(">=", c.Left, c.Right),
        BinaryExpression { Operator: "<=" } c => new BinaryExpression(">", c.Left, c.Right),
        BinaryExpression { Operator: ">" } c => new BinaryExpression("<=", c.Left, c.Right),
        BinaryExpression { Operator: ">=" } c => new BinaryExpression("<", c.Left, c.Right),
        BinaryExpression { Operator: "=" or "==" } c => new BinaryExpression("!=", c.Left, c.Right),
        BinaryExpression { Operator: "!=" } c => new BinaryExpression("==", c.Left, c.Right),
        BinaryExpression { Operator: "and" or "&&" } c => new BinaryExpression("or", Negate(c.Left), Negate(c.Right)),
        BinaryExpression { Operator: "or" or "||" } c => new BinaryExpression("and", Negate(c.Left), Negate(c.Right)),
        UnaryExpression { Operator: "!" or "not", Operand: var inner } => inner,
        _ => throw new InvalidOperationException("Only comparisons and their combinations can be negated.")
    };

    private static string Flip(string op) => op switch { "<" => ">", "<=" => ">=", ">" => "<", ">=" => "<=", _ => op };

    private static Outcome SolveLeaf(SolverRequest request, BinaryExpression leaf)
    {
        var variable = request.Variable;
        var f = Sub(leaf.Left, leaf.Right);
        var attempts = new Func<Outcome?>[]
        {
            () => SignChart(request, leaf, f),
            () => AbsoluteValue(request, leaf, f),
            () => SquareRoot(request, leaf, f),
            () => Monotone(request, leaf, f),
        };
        var reasons = new List<string>();
        foreach (var attempt in attempts)
        {
            var outcome = attempt();
            if (outcome is null) continue;
            if (outcome.Declined is { } declined) { reasons.Add(outcome.Strategy + ": " + declined); continue; }
            return outcome;
        }
        return Outcome.Decline("inequality-dispatch", "No exact inequality strategy handles this relation. " + string.Join("; ", reasons));
    }

    // ---- sign analysis ----

    private static Outcome? SignChart(SolverRequest request, BinaryExpression leaf, ExpressionNode f)
    {
        const string Id = "sign-chart";
        var variable = request.Variable;
        if (Symbols(f).Any(name => name != variable)) return Outcome.Decline(Id, "other symbols are present");
        if (!TryRationalFunction(f, out var numerator, out var denominator)) return Outcome.Decline(Id, "not a ratio of polynomials");
        var one = SparsePolynomial.FromTerm(new PolynomialMonomial(), Rational.One);
        var common = numerator.IsZero || denominator.DegreeIn(variable) < 1 ? one : numerator.Gcd(denominator, variable);
        if (common.DegreeIn(variable) < 1) common = one;
        var reducedNumerator = common.DegreeIn(variable) < 1 || numerator.IsZero ? numerator : numerator.DivideBy(common, variable).Quotient;
        var reducedDenominator = common.DegreeIn(variable) < 1 ? denominator : denominator.DivideBy(common, variable).Quotient;

        var points = new List<(SolutionBound Bound, bool Excluded)>();
        void AddRoots(SparsePolynomial p, bool excluded)
        {
            if (p.IsZero || p.DegreeIn(variable) < 1) return;
            foreach (var root in PolynomialRealRoots.Analyze(p, variable, request.Profile).Roots) points.Add((SolutionBound.Of(root), excluded));
        }
        AddRoots(reducedNumerator, false);
        AddRoots(reducedDenominator, true);
        AddRoots(common, true);
        points.Sort((a, b) => SolutionBound.Compare(a.Bound, b.Bound));
        var distinct = new List<(SolutionBound Bound, bool Excluded)>();
        foreach (var point in points)
        {
            if (distinct.Count > 0 && SolutionBound.Compare(distinct[^1].Bound, point.Bound) == 0)
                distinct[^1] = (distinct[^1].Bound, distinct[^1].Excluded || point.Excluded);
            else distinct.Add(point);
        }

        var nonStrict = leaf.Operator is "<=" or ">=";
        var wantPositive = leaf.Operator is ">" or ">=";
        bool Satisfies(int sign) => sign == 0 ? nonStrict : (sign > 0) == wantPositive;
        var intervals = new List<SolutionInterval>();
        var zeroForm = new BinaryExpression(leaf.Operator, f, Int(0));
        var steps = new List<SolveStep>
        {
            EquationSolver.Step("sign-analysis", SolverTransformationKind.EquivalencePreserving, leaf, zeroForm,
                "Move every term to one side so the inequality compares one expression with zero.")
        };
        if (distinct.Count > 0)
        {
            var marks = distinct.Select(point => (ExpressionNode)new BinaryExpression("=", Sym(variable), point.Bound.ToExpression())).Aggregate(static (a, b) => new BinaryExpression("or", a, b));
            var excludedPoints = distinct.Where(static point => point.Excluded).ToList();
            var caption = "The expression can only change sign where the numerator is zero or the denominator is zero, so these are the points to test around."
                + (excludedPoints.Count > 0 ? " A point where the denominator is zero is never part of the answer." : "")
                + (distinct.Any(static point => !point.Excluded) ? (nonStrict ? " A point where the numerator is zero is included because the inequality allows equality." : " A point where the numerator is zero is left out because the inequality does not allow equality.") : "");
            steps.Add(EquationSolver.Step("sign-analysis", SolverTransformationKind.EquivalencePreserving, zeroForm, marks, caption));
        }
        for (var i = 0; i <= distinct.Count; i++)
        {
            var lower = i == 0 ? null : distinct[i - 1].Bound;
            var upper = i == distinct.Count ? null : distinct[i].Bound;
            var q = ExactIntervals.SampleBetween(lower, upper);
            var sign = reducedNumerator.IsZero ? 0 : SignAt(reducedNumerator, variable, q) * SignAt(reducedDenominator, variable, q);
            var holds = Satisfies(sign);
            if (holds) intervals.Add(new(lower, false, upper, false));
            if (distinct.Count == 0) continue;
            ExpressionNode? low = lower is null ? null : new BinaryExpression("<", lower.ToExpression(), Sym(variable));
            ExpressionNode? high = upper is null ? null : new BinaryExpression("<", Sym(variable), upper.ToExpression());
            var stretch = low is not null && high is not null ? new BinaryExpression("and", low, high) : low ?? high!;
            var word = sign > 0 ? "positive" : sign < 0 ? "negative" : "zero";
            steps.Add(EquationSolver.Step("sign-analysis", SolverTransformationKind.EquivalencePreserving, zeroForm, stretch,
                $"On this stretch the expression is {word} (tested at {ReadableMathFormatter.Format(Num(q))}), so it {(holds ? "satisfies" : "does not satisfy")} the inequality."));
        }
        foreach (var (bound, excluded) in distinct)
            if (!excluded && nonStrict) intervals.Add(SolutionInterval.Point(bound));
        return new(Id, ExactIntervals.Normalize(intervals), steps);
    }

    private static int SignAt(SparsePolynomial polynomial, string variable, Rational at) => PolynomialRealRoots.Evaluate(polynomial, variable, at).Numerator.Sign;

    // ---- parametric linear ----

    private static SolveResult? ParametricLinear(SolverRequest request, BinaryExpression leaf)
    {
        const string Id = "parametric-linear-inequality";
        var variable = request.Variable;
        var f = Sub(leaf.Left, leaf.Right);
        if (!TryPolynomial(f, out var polynomial)) return null;
        if (!polynomial.Terms.Keys.Any(m => m.Exponents.Keys.Any(name => name != variable)) || polynomial.DegreeIn(variable) != 1) return null;
        var a = polynomial.CoefficientOf(variable, 1);
        var b = polynomial.CoefficientOf(variable, 0);
        var bound = b.IsZero ? Int(0) : Div(Neg(b.ToExpression()), a.ToExpression());
        var op = leaf.Operator;
        var closed = op is "<=" or ">=";
        ParametricInterval Ray(bool aPositive)
        {
            var wantsBelow = (op is "<" or "<=") == aPositive;
            return wantsBelow ? new(null, false, bound, closed) : new(bound, closed, null, false);
        }

        var steps = new List<SolveStep>
        {
            EquationSolver.Step("collect-linear-terms", SolverTransformationKind.EquivalencePreserving, leaf,
                new BinaryExpression(op, Add(Mul(a.ToExpression(), Sym(variable)), b.ToExpression()), Int(0)), "Dividing by the coefficient of the unknown reverses the inequality when that coefficient is negative.")
        };
        var branches = new List<ConditionalBranch>();
        var aIsConstant = Isolation.IsConstant(a);
        if (aIsConstant)
        {
            var aValue = Isolation.ConstantOf(a);
            if (aValue == Rational.Zero) return null;
            return Finish([(null, new ParametricIntervalSolutionSet([Ray(aValue > Rational.Zero)]))]);
        }
        branches.Add(new(new BinaryExpression(">", a.ToExpression(), Int(0)), new ParametricIntervalSolutionSet([Ray(true)])));
        branches.Add(new(new BinaryExpression("<", a.ToExpression(), Int(0)), new ParametricIntervalSolutionSet([Ray(false)])));
        var holds = new BinaryExpression(op, b.ToExpression(), Int(0));
        var zero = new BinaryExpression("==", a.ToExpression(), Int(0));
        if (Isolation.IsConstant(b))
        {
            var value = Isolation.ConstantOf(b);
            var truth = op switch { "<" => value < Rational.Zero, "<=" => value <= Rational.Zero, ">" => value > Rational.Zero, _ => value >= Rational.Zero };
            branches.Add(new(zero, truth ? new UniversalSolutionSet() : new EmptySolutionSet()));
        }
        else
        {
            branches.Add(new(new BinaryExpression("and", zero, holds), new UniversalSolutionSet()));
            branches.Add(new(new BinaryExpression("and", zero, Negate(holds)), new EmptySolutionSet()));
        }
        return Finish([.. branches.Select(static branch => ((ExpressionNode?)branch.Condition, branch.Solutions))]);

        SolveResult Finish(List<(ExpressionNode? Condition, SolutionSet Solutions)> raw)
        {
            if (request.SearchScope is { } scope)
            {
                var within = IntervalSolutionSet.From(scope).Intervals;
                raw = [.. raw.SelectMany(branch => WithinScope(branch.Condition, branch.Solutions, within))];
            }
            SolutionSet set = raw is [(null, var only)] ? only : new ConditionalSolutionSet([.. raw.Select(static branch => new ConditionalBranch(branch.Condition!, branch.Solutions))]);
            return new(request, SolveStatus.Solved, set, SolutionCompleteness.ProvenComplete, Id, steps: steps);
        }
    }

    /// <summary>
    /// Restricts one branch of a parametric linear answer to the search interval. A ray x > beta (or x < beta) meets each scope interval
    /// in nothing, the whole interval, or a piece cut at beta, and which of the three happens changes only where beta crosses a scope
    /// endpoint. So beta's line is split at the scope endpoints, each piece is classified exactly at a rational sample, adjacent pieces
    /// with the same outcome are merged, and each merged piece becomes a condition on beta with its own solution set.
    /// </summary>
    private static IEnumerable<(ExpressionNode? Condition, SolutionSet Solutions)> WithinScope(ExpressionNode? condition, SolutionSet raw, ImmutableArray<SolutionInterval> scope)
    {
        if (raw is EmptySolutionSet) { yield return (condition, raw); yield break; }
        if (raw is UniversalSolutionSet) { yield return (condition, Concrete(scope)); yield break; }

        var ray = ((ParametricIntervalSolutionSet)raw).Intervals.Single();
        var below = ray.Upper is not null;
        var beta = below ? ray.Upper! : ray.Lower!;
        var rayClosed = below ? ray.UpperClosed : ray.LowerClosed;
        SolutionInterval RayAt(Rational value) => below
            ? new(null, false, SolutionBound.Of(value), rayClosed)
            : new(SolutionBound.Of(value), rayClosed, null, false);

        if (EquationSolver.ConstantValue(beta) is { } fixedBeta)
        {
            yield return (condition, Concrete(ExactIntervals.Intersect([RayAt(fixedBeta)], scope)));
            yield break;
        }

        var points = scope.SelectMany(static i => new[] { i.Lower?.Rational, i.Upper?.Rational }).OfType<Rational>().Distinct().Order().ToList();
        var regions = new List<(Rational? Low, Rational? High, bool IsPoint)>();
        if (points.Count == 0) regions.Add((null, null, false));
        else
        {
            regions.Add((null, points[0], false));
            for (var i = 0; i < points.Count; i++)
            {
                regions.Add((points[i], points[i], true));
                regions.Add((points[i], i + 1 < points.Count ? points[i + 1] : null, false));
            }
        }

        // 0: the ray misses the interval; 1: it covers the whole interval; 2: it cuts the interval at beta.
        int Classify(SolutionInterval interval, Rational at)
        {
            var piece = ExactIntervals.Intersect([RayAt(at)], [interval]);
            if (piece.IsEmpty) return 0;
            return piece is [var only] && SameBound(only.Lower, interval.Lower) && SameBound(only.Upper, interval.Upper)
                && (only.Lower is null || only.LowerClosed == interval.LowerClosed) && (only.Upper is null || only.UpperClosed == interval.UpperClosed) ? 1 : 2;
        }
        static Rational Sample((Rational? Low, Rational? High, bool IsPoint) region) => region switch
        {
            { IsPoint: true } => region.Low!.Value,
            { Low: null, High: null } => Rational.Zero,
            { Low: null } => region.High!.Value - Rational.One,
            { High: null } => region.Low!.Value + Rational.One,
            _ => (region.Low!.Value + region.High!.Value) / new Rational(2, 1)
        };

        var signatures = regions.Select(region => scope.Select(interval => Classify(interval, Sample(region))).ToArray()).ToList();
        var start = 0;
        while (start < regions.Count)
        {
            var end = start;
            while (end + 1 < regions.Count && signatures[end + 1].SequenceEqual(signatures[start])) end++;
            var first = regions[start];
            var last = regions[end];
            var signature = signatures[start];
            var single = start == end;
            start = end + 1;

            SolutionSet set;
            ExpressionNode? piece;
            if (single && first.IsPoint)
            {
                var at = first.Low!.Value;
                set = Concrete(ExactIntervals.Intersect([RayAt(at)], scope));
                piece = new BinaryExpression("==", beta, Num(at));
            }
            else
            {
                var parts = new List<ParametricInterval>();
                var cut = false;
                for (var j = 0; j < scope.Length; j++)
                {
                    var interval = scope[j];
                    var lower = interval.Lower?.ToExpression();
                    var upper = interval.Upper?.ToExpression();
                    if (signature[j] == 1) parts.Add(new(lower, interval.LowerClosed, upper, interval.UpperClosed));
                    else if (signature[j] == 2)
                    {
                        cut = true;
                        parts.Add(below ? new(lower, interval.LowerClosed, beta, rayClosed) : new(beta, rayClosed, upper, interval.UpperClosed));
                    }
                }
                set = cut ? new ParametricIntervalSolutionSet([.. parts])
                    : Concrete(scope.Where((_, j) => signature[j] == 1));
                ExpressionNode? from = first.IsPoint ? new BinaryExpression(">=", beta, Num(first.Low!.Value))
                    : first.Low is { } low ? new BinaryExpression(">", beta, Num(low)) : null;
                ExpressionNode? to = last.IsPoint ? new BinaryExpression("<=", beta, Num(last.High!.Value))
                    : last.High is { } high ? new BinaryExpression("<", beta, Num(high)) : null;
                piece = from is null ? to : to is null ? from : new BinaryExpression("and", from, to);
            }
            yield return (piece is null ? condition : condition is null ? piece : new BinaryExpression("and", condition, piece), set);
        }

        static bool SameBound(SolutionBound? a, SolutionBound? b) => a is null ? b is null : b is not null && SolutionBound.Compare(a, b) == 0;
    }

    private static SolutionSet Concrete(IEnumerable<SolutionInterval> intervals)
    {
        var normalized = ExactIntervals.Normalize(intervals);
        return normalized.IsEmpty ? new EmptySolutionSet()
            : normalized is [{ Lower: null, Upper: null }] ? new UniversalSolutionSet()
            : new IntervalSolutionSet(normalized);
    }

    // ---- absolute value ----

    private static Outcome? AbsoluteValue(SolverRequest request, BinaryExpression leaf, ExpressionNode f)
    {
        const string Id = "absolute-value-inequality";
        var variable = request.Variable;
        var split = Isolation.One(f, static n => n is FunctionExpression { Name: "abs", Arguments.Length: 1 });
        if (split is null) return null;
        var argument = ((FunctionExpression)split.Body).Arguments[0];
        if (!TryPolynomial(argument, out var a) || !Isolation.OnlyUnknown(a, variable) || !Isolation.OnlyUnknown(split.Rest, variable))
            return Outcome.Decline(Id, "the argument or the rest is not a polynomial in the unknown");
        var op = split.Coefficient < Rational.Zero ? Flip(leaf.Operator) : leaf.Operator;
        var b = split.Rest.Scale(-Rational.One / split.Coefficient);
        var minus = a.Subtract(b).ToExpression();
        var plus = a.Add(b).ToExpression();
        ExpressionNode rewritten = op switch
        {
            "<" => new BinaryExpression("and", new BinaryExpression("<", minus, Int(0)), new BinaryExpression(">", plus, Int(0))),
            "<=" => new BinaryExpression("and", new BinaryExpression("<=", minus, Int(0)), new BinaryExpression(">=", plus, Int(0))),
            ">" => new BinaryExpression("or", new BinaryExpression(">", minus, Int(0)), new BinaryExpression("<", plus, Int(0))),
            _ => new BinaryExpression("or", new BinaryExpression(">=", minus, Int(0)), new BinaryExpression("<=", plus, Int(0)))
        };
        var inner = SolveNode(request, rewritten);
        if (inner.Intervals is null) return inner;
        var step = EquationSolver.Step("split-absolute-value", SolverTransformationKind.EquivalencePreserving, leaf, rewritten,
            "An absolute value is below a bound exactly when both signed forms are, and above it exactly when either is.");
        return new(Id, inner.Intervals, [step, .. inner.Steps]);
    }

    // ---- square roots ----

    private static Outcome? SquareRoot(SolverRequest request, BinaryExpression leaf, ExpressionNode f)
    {
        const string Id = "radical-inequality";
        var variable = request.Variable;
        var split = Isolation.One(f, static n => n is FunctionExpression { Name: "sqrt", Arguments.Length: 1 });
        if (split is null) return null;
        var argument = ((FunctionExpression)split.Body).Arguments[0];
        if (!TryPolynomial(argument, out var a) || !Isolation.OnlyUnknown(a, variable) || !Isolation.OnlyUnknown(split.Rest, variable))
            return Outcome.Decline(Id, "the radicand or the rest is not a polynomial in the unknown");
        var op = split.Coefficient < Rational.Zero ? Flip(leaf.Operator) : leaf.Operator;
        var b = split.Rest.Scale(-Rational.One / split.Coefficient);
        var domain = new BinaryExpression(">=", a.ToExpression(), Int(0));
        var squared = a.Subtract(b.Multiply(b)).ToExpression();
        ExpressionNode rewritten = op switch
        {
            "<" => And(domain, new BinaryExpression(">", b.ToExpression(), Int(0)), new BinaryExpression("<", squared, Int(0))),
            "<=" => And(domain, new BinaryExpression(">=", b.ToExpression(), Int(0)), new BinaryExpression("<=", squared, Int(0))),
            ">" => new BinaryExpression("and", domain, new BinaryExpression("or", new BinaryExpression("<", b.ToExpression(), Int(0)), new BinaryExpression(">", squared, Int(0)))),
            _ => new BinaryExpression("and", domain, new BinaryExpression("or", new BinaryExpression("<", b.ToExpression(), Int(0)), new BinaryExpression(">=", squared, Int(0))))
        };
        var inner = SolveNode(request, rewritten);
        if (inner.Intervals is null) return inner;
        var step = EquationSolver.Step("square-with-conditions", SolverTransformationKind.EquivalencePreserving, leaf, rewritten,
            "Squaring is only valid where the radicand is not negative and the bound has the right sign, so those conditions travel with it.");
        return new(Id, inner.Intervals, [step, .. inner.Steps]);
    }

    private static ExpressionNode And(params ExpressionNode[] parts) => parts.Aggregate(static (a, b) => new BinaryExpression("and", a, b));

    // ---- one power or one logarithm ----

    private static Outcome? Monotone(SolverRequest request, BinaryExpression leaf, ExpressionNode f)
    {
        const string Id = "monotone-inequality";
        var variable = request.Variable;
        var power = Isolation.One(f, body => body is FunctionExpression { Name: "exp", Arguments.Length: 1 } fn && Mentions(fn.Arguments[0], variable)
            || body is BinaryExpression { Operator: "^" } p && Mentions(p.Right, variable) && !Mentions(p.Left, variable));
        if (power is not null) return Exponential(request, leaf, power, Id);
        var logarithm = Isolation.One(f, body => body is FunctionExpression { Name: "log" or "ln" or "log2" or "log10", Arguments.Length: 1 } or FunctionExpression { Name: "log", Arguments.Length: 2 });
        if (logarithm is not null) return Logarithm(request, leaf, logarithm, Id);
        return null;
    }

    private static Outcome Exponential(SolverRequest request, BinaryExpression leaf, Isolation.Single power, string id)
    {
        var variable = request.Variable;
        if (!Isolation.IsConstant(power.Rest)) return Outcome.Decline(id, "the terms outside the power depend on the unknown");
        Rational? baseValue = null;
        ExpressionNode exponent;
        switch (power.Body)
        {
            case FunctionExpression { Name: "exp", Arguments: [var argument] }: exponent = argument; break;
            case BinaryExpression { Operator: "^", Left: SymbolExpression { Name: "e" }, Right: var p }: exponent = p; break;
            case BinaryExpression { Operator: "^", Left: var b, Right: var p } when EquationSolver.ConstantValue(b) is { } value && value > Rational.Zero && value != Rational.One:
                baseValue = value; exponent = p; break;
            default: return Outcome.Decline(id, "the base is not a positive constant other than one");
        }
        if (!TryPolynomial(exponent, out var g) || !Isolation.OnlyUnknown(g, variable) || g.DegreeIn(variable) != 1) return Outcome.Decline(id, "the exponent is not linear in the unknown");

        var op = power.Coefficient < Rational.Zero ? Flip(leaf.Operator) : leaf.Operator;
        var target = -Isolation.ConstantOf(power.Rest) / power.Coefficient;
        var steps = new List<SolveStep>
        {
            EquationSolver.Step("isolate-power", SolverTransformationKind.EquivalencePreserving, leaf, new BinaryExpression(op, power.Body, Num(target)), "Moved everything except the power to the other side.")
        };
        if (target <= Rational.Zero)
        {
            var always = op is ">" or ">=";
            return new(id, always ? ExactIntervals.All : ExactIntervals.None, steps);
        }
        // b^g op target  <=>  g op' log_b(target), where the direction reverses for a base below one.
        var increasing = baseValue is null || baseValue.Value > Rational.One;
        var logOp = increasing ? op : Flip(op);
        var slope = Isolation.ConstantOf(g.CoefficientOf(variable, 1));
        var intercept = Isolation.ConstantOf(g.CoefficientOf(variable, 0));
        var unknownOp = slope < Rational.Zero ? Flip(logOp) : logOp;

        SolutionBound bound;
        var exact = baseValue is null ? (target == Rational.One ? 0 : (int?)null) : Isolation.ExactLogarithm(baseValue.Value, target);
        if (exact is { } m) bound = SolutionBound.Of((new Rational(m, 1) - intercept) / slope);
        else
        {
            ExpressionNode logarithm = baseValue is null ? Fn("log", Num(target)) : Div(Fn("log", Num(target)), Fn("log", Num(baseValue.Value)));
            var value = Div(Sub(logarithm, Num(intercept)), Num(slope));
            var approximation = Number(value, new Dictionary<string, ExpressionNode>());
            if (approximation is null) return Outcome.Decline(id, "the endpoint could not be evaluated");
            bound = SolutionBound.OfClosedForm(value, approximation.Value);
        }
        return new(id, Ray(bound, unknownOp), steps);
    }

    private static Outcome Logarithm(SolverRequest request, BinaryExpression leaf, Isolation.Single logarithm, string id)
    {
        var variable = request.Variable;
        if (!Isolation.IsConstant(logarithm.Rest)) return Outcome.Decline(id, "the terms outside the logarithm depend on the unknown");
        var function = (FunctionExpression)logarithm.Body;
        Rational? baseValue = null;
        var (functionBase, functionArgument) = SolverSupport.LogarithmParts(function, variable);
        if (functionBase is not null)
        {
            if (EquationSolver.ConstantValue(functionBase) is not { } b || b <= Rational.Zero || b == Rational.One) return Outcome.Decline(id, "the base is not a positive rational other than one");
            baseValue = b;
        }
        if (!TryPolynomial(functionArgument, out var g) || !Isolation.OnlyUnknown(g, variable) || g.DegreeIn(variable) != 1) return Outcome.Decline(id, "the argument is not linear in the unknown");

        var op = logarithm.Coefficient < Rational.Zero ? Flip(leaf.Operator) : leaf.Operator;
        var target = -Isolation.ConstantOf(logarithm.Rest) / logarithm.Coefficient;
        var increasing = baseValue is null || baseValue.Value > Rational.One;
        var argumentOp = increasing ? op : Flip(op);
        var slope = Isolation.ConstantOf(g.CoefficientOf(variable, 1));
        var intercept = Isolation.ConstantOf(g.CoefficientOf(variable, 0));
        var unknownOp = slope < Rational.Zero ? Flip(argumentOp) : argumentOp;

        SolutionBound bound;
        Rational? image = baseValue is null ? (target == Rational.Zero ? Rational.One : null) : (Isolation.TryInteger(target, out var integer) ? Isolation.Power(baseValue.Value, integer) : null);
        if (image is { } rationalImage) bound = SolutionBound.Of((rationalImage - intercept) / slope);
        else
        {
            ExpressionNode power = baseValue is null ? Fn("exp", Num(target)) : Pow(Num(baseValue.Value), Num(target));
            var value = Div(Sub(power, Num(intercept)), Num(slope));
            var approximation = Number(value, new Dictionary<string, ExpressionNode>());
            if (approximation is null) return Outcome.Decline(id, "the endpoint could not be evaluated");
            bound = SolutionBound.OfClosedForm(value, approximation.Value);
        }
        // The argument must also be positive: slope * x + intercept > 0.
        var edge = SolutionBound.Of(-intercept / slope);
        var domain = Ray(edge, slope > Rational.Zero ? ">" : "<");
        var steps = new List<SolveStep>
        {
            EquationSolver.Step("invert-logarithm", SolverTransformationKind.LogarithmicOrExponentialTransform, leaf, new BinaryExpression(unknownOp, Sym(variable), bound.ToExpression()),
                "A logarithm is only defined for a positive argument, so that condition is kept alongside the inverted inequality.")
        };
        return new(id, ExactIntervals.Intersect(Ray(bound, unknownOp), domain), steps);
    }

    private static ImmutableArray<SolutionInterval> Ray(SolutionBound bound, string op) => op switch
    {
        "<" => [new(null, false, bound, false)],
        "<=" => [new(null, false, bound, true)],
        ">" => [new(bound, false, null, false)],
        ">=" => [new(bound, true, null, false)],
        _ => throw new ArgumentOutOfRangeException(nameof(op))
    };

    // ---- two unknowns ----

    private static SolveResult SolveRegion(SolverRequest request)
    {
        const string Id = "region";
        var relation = request.Relation;
        var boundaries = new List<ExpressionNode>();
        var inclusive = true;
        var supported = true;
        Collect(relation);
        if (!supported) return SolveResult.Unsupported(request, Id, "A region is described only for comparisons of two unknowns and their combinations.");
        var axes = request.Targets;
        var free = request.FreeParameters;
        if (free.Count > 0) return SolveResult.Unsupported(request, Id, "A region with free parameters is not described.");
        var set = new RegionSolutionSet(relation, [.. boundaries.DistinctBy(static b => b.CanonicalForm)], inclusive, axes);
        return new(request, SolveStatus.Solved, set, SolutionCompleteness.ProvenComplete, Id,
            completenessNote: "The region is exactly the set of points satisfying the defining relation.");

        void Collect(ExpressionNode node)
        {
            switch (node)
            {
                case BinaryExpression { Operator: "and" or "&&" or "or" or "||" } logic: Collect(logic.Left); Collect(logic.Right); break;
                case UnaryExpression { Operator: "!" or "not", Operand: var inner }: Collect(inner); break;
                case BinaryExpression { Operator: "<" or "<=" or ">" or ">=" or "!=" or "=" or "==" } comparison:
                    boundaries.Add(Equation(Sub(comparison.Left, comparison.Right), Int(0)));
                    if (comparison.Operator is "<" or ">" or "!=") inclusive = false;
                    break;
                default: supported = false; break;
            }
        }
    }
}
