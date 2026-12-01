using System.Collections.Immutable;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Solving;

namespace VoltaMathEngine.Multivariable;

/// <summary>One differentiation in an ordered partial operator: the variable and how many times it is applied.</summary>
public sealed record PartialStep(string Variable, int Order = 1);

/// <summary>
/// A partial derivative with the ordered operator that produced it. The operator is applied in the listed order (first element first), so
/// the order of a mixed partial is part of the result and is never sorted away.
/// </summary>
public sealed record PartialResult(
    CalculusStatus Status,
    MultivariableFunction Source,
    ImmutableArray<PartialStep> Operator,
    ExpressionNode? Expression,
    ImmutableArray<DomainCondition> Conditions,
    ImmutableArray<CalculusRuleStep> Steps,
    string? Diagnostic = null)
{
    public bool IsExact => Status == CalculusStatus.Exact && Expression is not null;
    public int TotalOrder => Operator.Sum(static s => s.Order);

    /// <summary>The operator in the order it was applied, for example ∂x∂y².</summary>
    public string OperatorText => string.Join("", Operator.Select(static s => "∂" + s.Variable + (s.Order > 1 ? "^" + s.Order : "")));

    public MultivariableFunction? ToFunction() => IsExact ? Source.WithBody(Expression!) : null;
}

/// <summary>The differentiation service for functions of several variables. It reuses the single-variable engine and holds every other variable constant.</summary>
public sealed class PartialDerivatives(MultivariableOptions? options = null)
{
    public const int MaxOrder = int.MaxValue;
    private readonly MultivariableOptions _options = options ?? MultivariableOptions.Default;
    private readonly HigherDerivatives _higher = new(options: options?.Derivative);

    public PartialResult First(MultivariableFunction function, string variable) => Apply(function, [new(variable, 1)]);

    public PartialResult Nth(MultivariableFunction function, string variable, int order) => Apply(function, [new(variable, order)]);

    /// <summary>An ordered mixed partial. <c>Mixed(f, x, y, y)</c> differentiates by x, then twice by y.</summary>
    public PartialResult Mixed(MultivariableFunction function, params string[] orderOfApplication)
        => Apply(function, [.. orderOfApplication.Select(static v => new PartialStep(v, 1))]);

    public PartialResult Apply(MultivariableFunction function, ImmutableArray<PartialStep> steps)
    {
        ArgumentNullException.ThrowIfNull(function);
        foreach (var step in steps)
        {
            if (!function.Variables.Contains(step.Variable, StringComparer.Ordinal))
                return Refuse(CalculusStatus.Unsupported, function, steps, "'" + step.Variable + "' is not a variable of the function.");
            if (step.Order < 0 || step.Order > MaxOrder)
                return Refuse(CalculusStatus.Unsupported, function, steps, "The order must be between 0 and " + MaxOrder + ".");
        }
        var current = function.Body;
        var conditions = new List<DomainCondition>();
        var ruleSteps = new List<CalculusRuleStep>();
        foreach (var step in steps)
        {
            if (step.Order == 0) continue;
            var result = _higher.Nth(current, step.Variable, step.Order);
            if (!result.IsExact || result.Expression is null)
                return new(result.Status == CalculusStatus.Exact ? CalculusStatus.Unevaluated : result.Status, function, steps, null, [.. conditions], [.. ruleSteps], result.Diagnostic);
            current = result.Expression;
            foreach (var condition in result.Conditions)
                if (!conditions.Any(c => c.Relation == condition.Relation && c.Subject.Equals(condition.Subject))) conditions.Add(condition);
            ruleSteps.AddRange(result.Chain.SelectMany(static c => c.Steps));
        }
        return new(CalculusStatus.Exact, function, steps, current, [.. conditions], [.. ruleSteps]);
    }

    private static PartialResult Refuse(CalculusStatus status, MultivariableFunction function, ImmutableArray<PartialStep> steps, string diagnostic)
        => new(status, function, steps, null, [], [], diagnostic);

    // ---- at a point ----

    /// <summary>
    /// The partial at a point. The derivative formula is evaluated there only when its validity conditions hold; otherwise the answer says the
    /// formula is invalid at the point rather than reporting a value, and a definition-based estimate is offered separately.
    /// </summary>
    public PartialPointResult AtPoint(MultivariableFunction function, ImmutableArray<PartialStep> steps, IReadOnlyList<ExpressionNode> point)
    {
        if (point.Count != function.Arity)
            return new(PartialPointStatus.Undetermined, function, steps, [.. point], null, null, "The point has the wrong number of coordinates.");
        var partial = Apply(function, steps);
        if (!partial.IsExact)
            return new(PartialPointStatus.Undetermined, function, steps, [.. point], null, null, partial.Diagnostic);
        var evaluation = partial.ToFunction()!.EvaluateExact(point);
        var failed = partial.Conditions.Any(c => ConditionFails(function, c, point));
        if (evaluation.IsDefined && !failed)
            return new(PartialPointStatus.Exists, function, steps, [.. point], evaluation.Exact, evaluation.Approximate, null);
        var byDefinition = ByDefinition(function, steps, point);
        return new(failed || !evaluation.IsDefined ? PartialPointStatus.FormulaInvalidAtPoint : PartialPointStatus.Undetermined, function, steps, [.. point], null, byDefinition,
            "The derivative formula is not valid at this point. A value from the limit definition is given separately when it could be estimated.");
    }

    private static bool ConditionFails(MultivariableFunction function, DomainCondition condition, IReadOnlyList<ExpressionNode> point)
    {
        if (!DoubleFunction.TryCompileN(condition.Subject, function.Variables, out var f)) return false;
        var values = new double[point.Count];
        for (var i = 0; i < point.Count; i++)
        {
            if (!DoubleFunction.TryCompile(point[i], "\u0000", out var p, out _)) return false;
            values[i] = p(0);
        }
        var v = f(values);
        if (double.IsNaN(v)) return true;
        return condition.Relation switch
        {
            DomainRelation.NonZero => v == 0,
            DomainRelation.Positive => v <= 0,
            DomainRelation.NonNegative => v < 0,
            _ => false
        };
    }

    /// <summary>
    /// Estimates the iterated partial from the limit definition, with nested central differences whose step shrinks with each level. Two step
    /// sizes are tried and the estimate is reported only when they agree, so it can fail.
    /// </summary>
    public double? ByDefinition(MultivariableFunction function, ImmutableArray<PartialStep> steps, IReadOnlyList<ExpressionNode> point)
    {
        if (!function.TryCompile(out var compiled)) return null;
        var origin = new double[point.Count];
        for (var i = 0; i < point.Count; i++)
        {
            if (!DoubleFunction.TryCompile(point[i], "\u0000", out var p, out _)) return null;
            origin[i] = p(0);
        }
        var flat = steps.SelectMany(static s => Enumerable.Repeat(s.Variable, s.Order)).Select(v => function.Variables.IndexOf(v)).ToArray();
        if (flat.Any(static i => i < 0)) return null;
        var first = Nested(compiled, origin, flat, 1e-2, 1e-1);
        var second = Nested(compiled, origin, flat, 5e-3, 1e-1);
        if (first is null || second is null) return null;
        return Math.Abs(first.Value - second.Value) <= 1e-3 * Math.Max(1.0, Math.Abs(first.Value)) ? second : null;
    }

    private static double? Nested(Func<double[], double> f, double[] origin, int[] sequence, double outerStep, double shrink)
    {
        // The first-applied operator is innermost and takes the smallest step.
        double Level(double[] at, int depth)
        {
            if (depth < 0) return f(at);
            var h = outerStep * Math.Pow(shrink, sequence.Length - 1 - depth);
            var index = sequence[depth];
            var plus = (double[])at.Clone();
            var minus = (double[])at.Clone();
            plus[index] += h;
            minus[index] -= h;
            return (Level(plus, depth - 1) - Level(minus, depth - 1)) / (2 * h);
        }
        var value = Level(origin, sequence.Length - 1);
        return double.IsFinite(value) ? value : null;
    }

    // ---- table ----

    public PartialTable Table(MultivariableFunction function, int maxOrder = 1)
    {
        var rows = ImmutableArray.CreateBuilder<PartialTableRow>();
        if (maxOrder < 1 || maxOrder > MaxOrder) return new(function, [], "The table order must be between 1 and " + MaxOrder + ".");
        foreach (var order in Enumerable.Range(1, maxOrder))
            foreach (var combination in Sequences(function.Variables, order))
            {
                var steps = combination.Select(static v => new PartialStep(v)).ToImmutableArray();
                var result = Apply(function, steps);
                rows.Add(new(steps, result.OperatorText, result.Expression, result.Status, result.Conditions));
            }
        return new(function, rows.ToImmutable());
    }

    private static IEnumerable<string[]> Sequences(ImmutableArray<string> variables, int length)
    {
        if (length == 0) { yield return []; yield break; }
        foreach (var rest in Sequences(variables, length - 1))
            foreach (var variable in variables)
                yield return [.. rest, variable];
    }

    // ---- mixed-partial equality ----

    /// <summary>
    /// Compares two orderings of the same mixed partial. Equal only when the difference simplifies to zero, NotEqual only with a numeric
    /// witness at a point of the domain where both are defined, and Unknown otherwise.
    /// </summary>
    public MixedPartialComparison CompareOrders(MultivariableFunction function, IReadOnlyList<string> first, IReadOnlyList<string> second,
        IReadOnlyList<IReadOnlyList<double>>? samplePoints = null)
    {
        var a = Apply(function, [.. first.Select(static v => new PartialStep(v))]);
        var b = Apply(function, [.. second.Select(static v => new PartialStep(v))]);
        var smooth = SmoothnessPrerequisites(function);
        if (!a.IsExact || !b.IsExact)
            return new(MixedPartialEquality.Unknown, a, b, smooth, null, "A partial could not be computed exactly.");
        var difference = Ex.SimplifyKeeping(Ex.Sub(a.Expression!, b.Expression!), []);
        if (Ex.IsZero(difference))
            return new(MixedPartialEquality.Equal, a, b, smooth, null, null);
        var witness = FindWitness(function, a.Expression!, b.Expression!, samplePoints);
        return witness is not null
            ? new(MixedPartialEquality.NotEqual, a, b, smooth, witness, null)
            : new(MixedPartialEquality.Unknown, a, b, smooth, null, "The difference did not simplify to zero and no witness point was found.");
    }

    private static TheoremApplication SmoothnessPrerequisites(MultivariableFunction function)
    {
        var elementary = function.Body.TraversePreOrder().All(static n => n is not PiecewiseExpression and not BoundExpression);
        var resolved = function.Domain.IsFullyResolved;
        return new("Clairaut's theorem",
        [
            new("The function is an elementary composition", elementary ? PrerequisiteStatus.Verified : PrerequisiteStatus.Unknown, elementary ? "No piecewise or bound forms." : "Branches or bound forms are present."),
            new("The domain is described completely", resolved ? PrerequisiteStatus.Verified : PrerequisiteStatus.Unknown, resolved ? "Every constraint is a predicate." : "Unresolved conditions remain.")
        ]);
    }

    private static PointWitness? FindWitness(MultivariableFunction function, ExpressionNode left, ExpressionNode right, IReadOnlyList<IReadOnlyList<double>>? samples)
    {
        if (!DoubleFunction.TryCompileN(left, function.Variables, out var l) || !DoubleFunction.TryCompileN(right, function.Variables, out var r)) return null;
        var points = samples ?? DefaultSamples(function.Arity);
        foreach (var point in points)
        {
            if (function.Domain.Contains(point) != DomainMembership.Inside) continue;
            var (x, y) = (l([.. point]), r([.. point]));
            if (double.IsFinite(x) && double.IsFinite(y) && Math.Abs(x - y) > 1e-9 * Math.Max(1.0, Math.Max(Math.Abs(x), Math.Abs(y))))
                return new([.. point], x, y);
        }
        return null;
    }

    private static IReadOnlyList<IReadOnlyList<double>> DefaultSamples(int arity)
    {
        var values = new[] { 0.7, -1.3, 1.9, 0.35, -0.6 };
        return [.. Enumerable.Range(0, 12).Select(k => (IReadOnlyList<double>)[.. Enumerable.Range(0, arity).Select(i => values[(k + 2 * i) % values.Length] + 0.05 * k)])];
    }

    /// <summary>
    /// Compares two orderings at a single point through the limit definition. Used where the formula is invalid at the point, which is where
    /// the symmetry of mixed partials can fail. The verdict is NotEqual with both values, or Unknown; numerical agreement is never promoted to Equal.
    /// </summary>
    public MixedPartialPointComparison CompareOrdersAtPoint(MultivariableFunction function, IReadOnlyList<string> first, IReadOnlyList<string> second, IReadOnlyList<ExpressionNode> point)
    {
        var a = ByDefinition(function, [.. first.Select(static v => new PartialStep(v))], point);
        var b = ByDefinition(function, [.. second.Select(static v => new PartialStep(v))], point);
        if (a is null || b is null) return new(MixedPartialEquality.Unknown, a, b);
        return Math.Abs(a.Value - b.Value) > 1e-3 * Math.Max(1.0, Math.Max(Math.Abs(a.Value), Math.Abs(b.Value)))
            ? new(MixedPartialEquality.NotEqual, a, b)
            : new(MixedPartialEquality.Unknown, a, b);
    }

    // ---- verification ----

    /// <summary>Verifies a claimed partial. Symbolic equivalence is primary evidence; finite differences along the coordinate direction are secondary and cannot upgrade a failure.</summary>
    public PartialVerification Verify(MultivariableFunction function, string variable, ExpressionNode claimed, IReadOnlyList<IReadOnlyList<double>>? samplePoints = null)
    {
        var computed = First(function, variable);
        if (!computed.IsExact) return new(false, false, null, computed.Diagnostic ?? "The partial could not be computed.");
        var symbolic = Ex.IsZero(Ex.SimplifyKeeping(Ex.Sub(computed.Expression!, claimed), []));
        var index = function.Variables.IndexOf(variable);
        if (!function.TryCompile(out var f) || !DoubleFunction.TryCompileN(claimed, function.Variables, out var c))
            return new(symbolic, false, null, symbolic ? null : "The claim does not match the computed partial and cannot be checked numerically.");
        var samples = samplePoints ?? DefaultSamples(function.Arity);
        var used = 0;
        var worst = 0.0;
        foreach (var point in samples)
        {
            if (function.Domain.Contains(point) != DomainMembership.Inside) continue;
            var reference = Richardson(f, [.. point], index);
            var claim = c([.. point]);
            if (!double.IsFinite(reference) || !double.IsFinite(claim)) continue;
            used++;
            worst = Math.Max(worst, Math.Abs(claim - reference) / Math.Max(1.0, Math.Max(Math.Abs(claim), Math.Abs(reference))));
        }
        var numeric = used >= 3 && worst <= 1e-5;
        return new(symbolic, numeric, worst, symbolic && !numeric ? "The claim is symbolically equal but too few points were usable for the finite-difference check." : symbolic ? null : "The claim differs from the computed partial.");
    }

    private static double Richardson(Func<double[], double> f, double[] point, int index)
    {
        double Central(double step)
        {
            var plus = (double[])point.Clone();
            var minus = (double[])point.Clone();
            plus[index] += step;
            minus[index] -= step;
            return (f(plus) - f(minus)) / (2 * step);
        }
        var h = 1e-3 * Math.Max(1.0, Math.Abs(point[index]));
        var (a, b) = (Central(h), Central(h / 2));
        return b + (b - a) / 3;
    }

    // ---- implicit ----

    /// <summary>
    /// Partials of dependent variables defined implicitly by relations F_k(x, y) = 0, solved for through the equation solver. The nondegeneracy
    /// condition (the dependent block of the Jacobian is invertible) is kept with the result.
    /// </summary>
    public ImplicitPartialResult Implicit(IReadOnlyList<ExpressionNode> relations, IReadOnlyList<string> independent, IReadOnlyList<string> dependent, string withRespectTo)
    {
        if (relations.Count != dependent.Count || relations.Count == 0)
            return ImplicitPartialResult.Refused(withRespectTo, "The number of relations must equal the number of dependent variables.");
        if (!independent.Contains(withRespectTo, StringComparer.Ordinal))
            return ImplicitPartialResult.Refused(withRespectTo, "'" + withRespectTo + "' is not an independent variable.");
        var all = independent.Concat(dependent).ToImmutableArray();
        var differentiator = new CalculusDifferentiator();
        var functions = new List<ExpressionNode>();
        foreach (var relation in relations)
        {
            var body = relation is BinaryExpression { Operator: "==" or "=" } eq ? Ex.Sub(eq.Left, eq.Right) : relation;
            functions.Add(body);
        }

        // d F_k / d x + sum_j (d F_k / d y_j) * D_j = 0, linear in the unknown partials D_j.
        var unknownNames = dependent.Select(y => "d" + y + "_d" + withRespectTo).ToArray();
        var equations = new List<ExpressionNode>();
        var blockRows = new List<List<ExpressionNode>>();
        foreach (var body in functions)
        {
            var px = differentiator.Differentiate(body, withRespectTo);
            if (px.Expression is null) return ImplicitPartialResult.Refused(withRespectTo, px.Diagnostic ?? "The relation could not be differentiated.");
            ExpressionNode sum = px.Expression;
            var row = new List<ExpressionNode>();
            for (var j = 0; j < dependent.Count; j++)
            {
                var py = differentiator.Differentiate(body, dependent[j]);
                if (py.Expression is null) return ImplicitPartialResult.Refused(withRespectTo, py.Diagnostic ?? "The relation could not be differentiated.");
                row.Add(py.Expression);
                sum = Ex.Add(sum, Ex.Mul(py.Expression, Ex.Sym(unknownNames[j])));
            }
            blockRows.Add(row);
            equations.Add(new BinaryExpression("==", Ex.SimplifyKeeping(sum, []), Ex.Int(0)));
        }

        var conditions = new List<DomainCondition>();
        ExpressionNode? determinant = null;
        if (dependent.Count == 1)
        {
            determinant = blockRows[0][0];
            conditions.Add(new(determinant, DomainRelation.NonZero, "The implicit partial needs the derivative of the relation with respect to the dependent variable to be nonzero."));
            var value = Ex.SimplifyKeeping(Ex.Neg(Ex.Div(DifferentiateBy(functions[0], withRespectTo), determinant)), []);
            return new(withRespectTo, [new(dependent[0], value)], [.. conditions], NondegeneracyEstablished: false,
                "The dependent derivative is nonzero only where the condition holds.", CalculusStatus.Exact);
        }

        var request = new SolverRequest(Combine(equations), unknownNames);
        var solved = SystemSolver.Solve(request);
        var entries = new List<ImplicitPartial>();
        if (solved.Solutions is TupleSolutionSet { Tuples.Length: 1 } tuples)
        {
            for (var j = 0; j < dependent.Count; j++)
                entries.Add(new(dependent[j], tuples.Tuples[0].Values[j].Value));
            return new(withRespectTo, [.. entries], [], NondegeneracyEstablished: false,
                "The dependent block of the Jacobian must be invertible; its determinant is a matrix-provider question and is not decided here.", CalculusStatus.Exact);
        }
        return ImplicitPartialResult.Refused(withRespectTo, "The linear system for the dependent partials was not uniquely solved.", CalculusStatus.Unevaluated);
    }

    private static ExpressionNode DifferentiateBy(ExpressionNode body, string variable)
        => new CalculusDifferentiator().Differentiate(body, variable).Expression ?? Ex.Int(0);

    private static ExpressionNode Combine(IReadOnlyList<ExpressionNode> equations)
    {
        var node = equations[0];
        for (var i = 1; i < equations.Count; i++) node = new BinaryExpression("and", node, equations[i]);
        return node;
    }
}

public enum PartialPointStatus { Exists, FormulaInvalidAtPoint, Undetermined }

public sealed record PartialPointResult(PartialPointStatus Status, MultivariableFunction Source, ImmutableArray<PartialStep> Operator, ImmutableArray<ExpressionNode> Point,
    ExpressionNode? Exact, double? Approximate, string? Diagnostic);

public sealed record PartialTableRow(ImmutableArray<PartialStep> Operator, string OperatorText, ExpressionNode? Expression, CalculusStatus Status, ImmutableArray<DomainCondition> Conditions);

public sealed record PartialTable(MultivariableFunction Source, ImmutableArray<PartialTableRow> Rows, string? Diagnostic = null);

public enum MixedPartialEquality { Equal, NotEqual, Unknown }

public sealed record PointWitness(ImmutableArray<double> Point, double First, double Second);

public sealed record MixedPartialComparison(MixedPartialEquality Verdict, PartialResult First, PartialResult Second, TheoremApplication Smoothness, PointWitness? Witness, string? Diagnostic);

public sealed record MixedPartialPointComparison(MixedPartialEquality Verdict, double? First, double? Second);

public sealed record PartialVerification(bool SymbolicallyEquivalent, bool FiniteDifferenceAgrees, double? WorstRelativeError, string? Diagnostic)
{
    /// <summary>Passed only on symbolic equivalence; the numeric check is supporting evidence and never rescues a mismatch.</summary>
    public bool Passed => SymbolicallyEquivalent && FiniteDifferenceAgrees;
}

public sealed record ImplicitPartial(string Dependent, ExpressionNode Value);

public sealed record ImplicitPartialResult(string WithRespectTo, ImmutableArray<ImplicitPartial> Partials, ImmutableArray<DomainCondition> Conditions, bool NondegeneracyEstablished,
    string? Note, CalculusStatus Status, string? Diagnostic = null)
{
    internal static ImplicitPartialResult Refused(string variable, string diagnostic, CalculusStatus status = CalculusStatus.Unsupported)
        => new(variable, [], [], false, null, status, diagnostic);
}
