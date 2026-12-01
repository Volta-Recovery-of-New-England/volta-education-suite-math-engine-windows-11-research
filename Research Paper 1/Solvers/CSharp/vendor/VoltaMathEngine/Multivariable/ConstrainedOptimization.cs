using System.Collections.Immutable;
using System.Globalization;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Solving;

namespace VoltaMathEngine.Multivariable;

public enum CriticalPointKind { LocalMinimum, LocalMaximum, Saddle, Inconclusive, NotCritical, Undetermined, ProviderUnavailable }

/// <summary>The second-order verdict at a point, the test that produced it, and the eigenvalues or minors it rested on.</summary>
public sealed record HessianClassification(CriticalPointKind Kind, string Basis, ImmutableArray<double> Eigenvalues, ImmutableArray<ExpressionNode> Minors, GradientAtPoint Gradient,
    HessianAtPoint? Hessian, string? Diagnostic = null);

/// <summary>Classifies a critical point of an unconstrained function by its Hessian. A degenerate Hessian is reported as inconclusive, never guessed.</summary>
public sealed class CriticalPointClassifier(MultivariableOptions? options = null)
{
    private readonly MultivariableOptions _options = options ?? MultivariableOptions.Default;
    private readonly GradientOperator _gradients = new(options);
    private readonly JacobianOperator _jacobians = new(options);

    private static double Scale(double[][] m) => Math.Max(1.0, m.SelectMany(static r => r).Max(static v => Math.Abs(v)));

    public HessianClassification Classify(MultivariableFunction function, IReadOnlyList<ExpressionNode> point)
    {
        ArgumentNullException.ThrowIfNull(function);
        var gradient = _gradients.AtPoint(function, point);
        if (gradient.Approximate is not { } g) return new(CriticalPointKind.Undetermined, "none", [], [], gradient, null, gradient.Diagnostic ?? "The gradient is not defined at the point.");
        if (g.Any(static v => Math.Abs(v) > 1e-7)) return new(CriticalPointKind.NotCritical, "gradient", [], [], gradient, null, "The gradient is nonzero, so the point is not critical.");

        var hessian = _jacobians.HessianAt(function, point);
        if (hessian.Approximate is not { } h) return new(CriticalPointKind.Undetermined, "none", [], [], gradient, hessian, hessian.Diagnostic ?? "The Hessian is not defined at the point.");
        if (!hessian.SymmetricAtPoint) return new(CriticalPointKind.Undetermined, "none", [], [], gradient, hessian, "The Hessian is not symmetric at the point, so the second partials are not continuous there.");
        var tolerance = 1e-9 * Scale(h);
        var n = function.Arity;

        if (n == 1)
        {
            var value = h[0][0];
            var kind = Math.Abs(value) <= tolerance ? CriticalPointKind.Inconclusive : value > 0 ? CriticalPointKind.LocalMinimum : CriticalPointKind.LocalMaximum;
            return new(kind, "second-derivative-test", [value], [], gradient, hessian, kind == CriticalPointKind.Inconclusive ? "The second derivative is zero." : null);
        }

        ImmutableArray<double> eigenvalues = [];
        string? providerNote = null;
        var providerResult = _options.Matrix.SymmetricEigenvalues(h);
        if (providerResult is { Available: true, Value: { } values }) eigenvalues = [.. values];
        else providerNote = providerResult.Diagnostic;

        if (n == 2)
        {
            var discriminant = h[0][0] * h[1][1] - h[0][1] * h[1][0];
            var kind = Math.Abs(discriminant) <= tolerance * Math.Max(1.0, Scale(h)) ? CriticalPointKind.Inconclusive
                : discriminant < 0 ? CriticalPointKind.Saddle
                : h[0][0] > 0 ? CriticalPointKind.LocalMinimum : CriticalPointKind.LocalMaximum;
            return new(kind, "second-derivative-test-2d", eigenvalues, [], gradient, hessian, kind == CriticalPointKind.Inconclusive ? "The discriminant of the Hessian is zero." : null);
        }

        if (eigenvalues.IsDefaultOrEmpty)
            return new(CriticalPointKind.ProviderUnavailable, "eigenvalues", [], [], gradient, hessian, providerNote ?? "The eigenvalues of the Hessian need the matrix provider.");
        var kindFromEigenvalues = eigenvalues.Any(v => Math.Abs(v) <= tolerance) ? CriticalPointKind.Inconclusive
            : eigenvalues.All(static v => v > 0) ? CriticalPointKind.LocalMinimum
            : eigenvalues.All(static v => v < 0) ? CriticalPointKind.LocalMaximum
            : CriticalPointKind.Saddle;
        return new(kindFromEigenvalues, "eigenvalues", eigenvalues, [], gradient, hessian, kindFromEigenvalues == CriticalPointKind.Inconclusive ? "The Hessian has a zero eigenvalue." : null);
    }
}

public sealed record ConstraintEquation(MultivariableFunction Function, ExpressionNode Level)
{
    public static ConstraintEquation Parse(string function, string level, params string[] variables) => new(MultivariableFunction.Parse(function, variables), SimultaneousSubstitution.Parse(level));
}

/// <summary>The Lagrange conditions: each partial of the objective equals the weighted sum of the constraint partials, and every constraint holds.</summary>
public sealed record LagrangeSystem(MultivariableFunction Objective, ImmutableArray<ConstraintEquation> Constraints, ImmutableArray<string> Multipliers,
    ImmutableArray<(ExpressionNode Left, ExpressionNode Right)> Equations, ImmutableArray<string> Unknowns, string? Diagnostic = null)
{
    public bool IsFormed => !Equations.IsDefaultOrEmpty;

    public string CanonicalText => IsFormed
        ? string.Join(" and ", Equations.Select(static e => e.Left.CanonicalForm + " = " + e.Right.CanonicalForm)) + " in " + string.Join(",", Unknowns)
        : "Lagrange system not formed";
}

public enum ConstraintQualification { Holds, Fails, NotChecked }

public sealed record ConstrainedCandidate(ImmutableArray<ExpressionNode> Point, ImmutableArray<double> PointApproximate, ImmutableArray<ExpressionNode> Multipliers, ExpressionNode? Value, double? ValueApproximate,
    SolutionVerification Verification, ConstraintQualification Qualification, CriticalPointKind SecondOrder, string SecondOrderBasis, string? Note = null);

public enum ConstrainedStatus { Solved, Partial, Unevaluated, ProviderUnavailable, Unsupported }

public sealed record ConstrainedExtremaResult(ConstrainedStatus Status, LagrangeSystem System, ImmutableArray<ConstrainedCandidate> Candidates, bool CandidatesComplete,
    TheoremApplication ExtremeValue, ConstrainedCandidate? GlobalMaximum, ConstrainedCandidate? GlobalMinimum, string? Diagnostic = null);

/// <summary>Builds and solves the Lagrange conditions for equality constraints. Solving composes the system solver; second-order tests compose the matrix provider.</summary>
public sealed class ConstrainedOptimizer(MultivariableOptions? options = null)
{
    private readonly MultivariableOptions _options = options ?? MultivariableOptions.Default;
    private readonly GradientOperator _gradients = new(options);
    private readonly JacobianOperator _jacobians = new(options);

    private static ExpressionNode Combine(IReadOnlyList<ExpressionNode> equations)
    {
        var node = equations[0];
        for (var i = 1; i < equations.Count; i++) node = new BinaryExpression("and", node, equations[i]);
        return node;
    }

    private static string FreshName(string preferred, IEnumerable<string> taken)
    {
        var used = taken.ToHashSet(StringComparer.Ordinal);
        var name = preferred;
        while (used.Contains(name)) name = "zz_" + name;
        return name;
    }

    public LagrangeSystem Build(MultivariableFunction objective, IReadOnlyList<ConstraintEquation> constraints)
    {
        ArgumentNullException.ThrowIfNull(objective);
        ArgumentNullException.ThrowIfNull(constraints);
        LagrangeSystem Refused(string reason) => new(objective, [.. constraints], [], [], [], reason);
        if (constraints.Count == 0) return Refused("At least one constraint is needed; without one this is an unconstrained problem.");
        if (constraints.Count >= objective.Arity) return Refused("There must be fewer constraints than variables.");
        foreach (var c in constraints)
            if (!c.Function.Variables.SequenceEqual(objective.Variables)) return Refused("Every constraint must use the objective's variables in the same order.");

        var objectiveGradient = _gradients.Gradient(objective);
        if (!objectiveGradient.IsExact) return Refused("The objective gradient was not formed: " + objectiveGradient.Diagnostic);
        var constraintGradients = new List<ExpressionVector>();
        foreach (var c in constraints)
        {
            var gradient = _gradients.Gradient(c.Function);
            if (!gradient.IsExact) return Refused("A constraint gradient was not formed: " + gradient.Diagnostic);
            constraintGradients.Add(gradient.Vector!);
        }

        var taken = objective.Variables.Concat(objective.Parameters).Concat(constraints.SelectMany(static c => c.Function.Parameters)).ToList();
        var multipliers = new List<string>();
        for (var i = 0; i < constraints.Count; i++)
        {
            var name = FreshName(constraints.Count == 1 ? "lambda" : "lambda" + (i + 1), taken.Concat(multipliers));
            multipliers.Add(name);
        }

        var equations = new List<(ExpressionNode, ExpressionNode)>();
        for (var j = 0; j < objective.Arity; j++)
        {
            ExpressionNode weighted = Ex.Int(0);
            for (var i = 0; i < constraints.Count; i++) weighted = Ex.Add(weighted, Ex.Mul(Ex.Sym(multipliers[i]), constraintGradients[i].Components[j]));
            equations.Add((objectiveGradient.Vector!.Components[j], Ex.SimplifyKeeping(weighted, [])));
        }
        foreach (var c in constraints) equations.Add((c.Function.Body, c.Level));
        return new(objective, [.. constraints], [.. multipliers], [.. equations], [.. objective.Variables, .. multipliers]);
    }

    private static ExpressionNode ApproximateNode(double value)
    {
        const long Scale = 1_000_000_000_000;
        return Ex.Rat(new Rational(new System.Numerics.BigInteger(Math.Round(value * Scale)), Scale));
    }

    private static ConstraintQualification Qualification(IReadOnlyList<double[]> gradients)
    {
        if (gradients.Count == 1) return gradients[0].Sum(static v => v * v) > 1e-18 ? ConstraintQualification.Holds : ConstraintQualification.Fails;
        if (gradients.Count == 2)
        {
            double Dot(double[] a, double[] b) => a.Zip(b, static (p, q) => p * q).Sum();
            var gram = Dot(gradients[0], gradients[0]) * Dot(gradients[1], gradients[1]) - Math.Pow(Dot(gradients[0], gradients[1]), 2);
            return gram > 1e-14 ? ConstraintQualification.Holds : ConstraintQualification.Fails;
        }
        return ConstraintQualification.NotChecked;
    }

    private static bool? ProvenCompact(IReadOnlyList<ConstraintEquation> constraints, out string evidence)
    {
        evidence = "The constraint set was not shown to be bounded.";
        if (constraints.Count != 1) return null;
        if (Ellipsoid.TryRecognize(constraints[0].Function, constraints[0].Level, out _, out _))
        {
            evidence = "The constraint is a positive-definite diagonal quadratic equal to a positive level, which is an ellipsoid: closed and bounded.";
            return true;
        }
        return null;
    }

    /// <summary>Solves the Lagrange conditions, verifies each candidate, checks constraint qualification, and classifies each by the bordered Hessian when the matrix provider is registered.</summary>
    public ConstrainedExtremaResult Solve(MultivariableFunction objective, IReadOnlyList<ConstraintEquation> constraints)
    {
        var system = Build(objective, constraints);
        var empty = new TheoremApplication("Extreme value theorem", []);
        if (!system.IsFormed) return new(ConstrainedStatus.Unsupported, system, [], false, empty, null, null, system.Diagnostic);

        var request = new SolverRequest(Combine([.. system.Equations.Select(static e => new BinaryExpression("==", e.Left, e.Right))]), system.Unknowns);
        var solved = RelationSolver.Solve(request);
        var eliminated = false;
        if (solved.Status is SolveStatus.ProviderUnavailable or SolveStatus.Unsupported && constraints.Count == 1)
        {
            var fallback = RelationSolver.Solve(new SolverRequest(Combine(ParallelGradientEquations(system)), objective.Variables));
            if (fallback.Status is not (SolveStatus.ProviderUnavailable or SolveStatus.Unsupported)) { solved = fallback; eliminated = true; }
        }
        if (solved.Status == SolveStatus.ProviderUnavailable)
            return new(ConstrainedStatus.ProviderUnavailable, system, [], false, empty, null, null, "The system needs a provider that is not registered: " + solved.ProviderId);
        if (solved.Status == SolveStatus.Unsupported)
            return new(ConstrainedStatus.Unsupported, system, [], false, empty, null, null, "The Lagrange system is outside the forms the system solver handles.");

        var tuples = new List<(ImmutableArray<SolutionEntry> Values, SolutionVerification Verification)>();
        switch (solved.Solutions)
        {
            case TupleSolutionSet set: tuples.AddRange(set.Tuples.Select(static t => (t.Values, t.Verification))); break;
            case EmptySolutionSet: break;
            default:
                return new(ConstrainedStatus.Unevaluated, system, [], false, empty, null, null, "The Lagrange system has an infinite family of solutions, so no finite candidate list was formed.");
        }

        var n = objective.Arity;
        var candidates = new List<ConstrainedCandidate>();
        foreach (var (values, verification) in tuples)
        {
            var entries = values.Take(n).ToArray();
            var approximations = entries.Select(static e => e.Approximation ?? SimultaneousSubstitution.Number(e.Value)).ToArray();
            if (approximations.Any(static v => v is null)) continue;
            var exactPoint = entries.Select(static e => e.Value).ToImmutableArray();
            var rationalPoint = exactPoint.All(static p => Ex.TryRational(p, out _));
            // An algebraic coordinate is kept exactly for display; the numeric tests run at its binary approximation.
            var point = rationalPoint ? exactPoint : [.. approximations.Select(static v => ApproximateNode(v!.Value))];
            var lambdas = eliminated ? RecoverMultiplier(system, point) : values.Skip(n).Select(static v => v.Value).ToImmutableArray();
            var value = rationalPoint
                ? Ex.SimplifyKeeping(SimultaneousSubstitution.Apply(objective.Body, objective.Variables, exactPoint), [])
                : SimultaneousSubstitution.Apply(objective.Body, objective.Variables, exactPoint);
            var valueApproximate = SimultaneousSubstitution.Number(SimultaneousSubstitution.Apply(objective.Body, objective.Variables, point));
            var gradients = new List<double[]>();
            foreach (var c in constraints)
            {
                var atPoint = _gradients.AtPoint(c.Function, point);
                if (atPoint.Approximate is { } a) gradients.Add(a);
            }
            var qualification = gradients.Count == constraints.Count ? Qualification(gradients) : ConstraintQualification.NotChecked;
            var (kind, basis, note) = BorderedClassification(objective, constraints, point, lambdas, qualification);
            if (!rationalPoint && note is null) note = "The second-order test used the binary approximation of an algebraic coordinate.";
            candidates.Add(new(exactPoint, [.. approximations.Select(static v => v!.Value)], lambdas, value, valueApproximate, verification, qualification, kind, basis, note));
        }

        var complete = solved.ClaimsAllSolutions && candidates.Count == tuples.Count;
        var compact = ProvenCompact(constraints, out var compactEvidence);
        var continuous = objective.Restrictions.IsDefaultOrEmpty && objective.Domain.IsEntireSpace && RationalFunctionIdentity.IsPolynomial(objective.Body);
        var regular = candidates.Count == 0 || candidates.All(static c => c.Qualification == ConstraintQualification.Holds);
        var application = new TheoremApplication("Extreme value theorem",
        [
            new("The objective is continuous on the constraint set", continuous ? PrerequisiteStatus.Verified : PrerequisiteStatus.Unknown,
                continuous ? "The objective is a polynomial." : "Continuity of the objective on the constraint set was not established."),
            new("The constraint set is closed", PrerequisiteStatus.Verified, "It is the level set of continuous functions."),
            new("The constraint set is bounded", compact is true ? PrerequisiteStatus.Verified : PrerequisiteStatus.Unknown, compactEvidence),
            new("The constraint set is nonempty", candidates.Count > 0 ? PrerequisiteStatus.Verified : PrerequisiteStatus.Unknown,
                candidates.Count > 0 ? "A point satisfying every condition was found." : "No point satisfying the conditions was found."),
            new("The constraint gradients are independent at every point of the set", eliminated && complete && regular ? PrerequisiteStatus.Verified : PrerequisiteStatus.Unknown,
                !regular ? "Independence fails at a candidate."
                : eliminated ? "Points where the constraint gradient vanishes were enumerated with the candidates, and independence holds at every one."
                : "The Lagrange conditions miss points where the constraint gradients are dependent, and those were not enumerated.")
        ]);

        ConstrainedCandidate? maximum = null, minimum = null;
        if (application.IsApplicable && complete)
        {
            var valued = candidates.Where(static c => c.ValueApproximate is not null).ToList();
            maximum = valued.MaxBy(static c => c.ValueApproximate);
            minimum = valued.MinBy(static c => c.ValueApproximate);
        }
        var status = complete ? ConstrainedStatus.Solved : ConstrainedStatus.Partial;
        return new(status, system, [.. candidates], complete, application, maximum, minimum,
            complete ? null : "The candidate list is not claimed complete, so no global extremum is named.");
    }

    /// <summary>
    /// With one constraint the multiplier can be eliminated: the objective gradient is parallel to the constraint gradient exactly when every 2x2 minor vanishes.
    /// This also keeps the points where the constraint gradient vanishes, which the qualification check then reports.
    /// </summary>
    private ImmutableArray<ExpressionNode> ParallelGradientEquations(LagrangeSystem system)
    {
        var f = _gradients.Gradient(system.Objective).Vector!.Components;
        var g = _gradients.Gradient(system.Constraints[0].Function).Vector!.Components;
        var equations = new List<ExpressionNode>();
        for (var i = 0; i < f.Length; i++)
            for (var j = i + 1; j < f.Length; j++)
                equations.Add(new BinaryExpression("==", Ex.SimplifyKeeping(Ex.Sub(Ex.Mul(f[i], g[j]), Ex.Mul(f[j], g[i])), []), Ex.Int(0)));
        equations.Add(new BinaryExpression("==", system.Constraints[0].Function.Body, system.Constraints[0].Level));
        return [.. equations];
    }

    private ImmutableArray<ExpressionNode> RecoverMultiplier(LagrangeSystem system, ImmutableArray<ExpressionNode> point)
    {
        var objective = system.Objective;
        var f = _gradients.Gradient(objective).Vector!.Components;
        var g = _gradients.Gradient(system.Constraints[0].Function).Vector!.Components;
        for (var i = 0; i < g.Length; i++)
        {
            var denominator = Ex.SimplifyKeeping(SimultaneousSubstitution.Apply(g[i], objective.Variables, point), []);
            var magnitude = SimultaneousSubstitution.Number(denominator);
            if (magnitude is null || Math.Abs(magnitude.Value) < 1e-12) continue;
            var numerator = Ex.SimplifyKeeping(SimultaneousSubstitution.Apply(f[i], objective.Variables, point), []);
            return [Ex.SimplifyKeeping(Ex.Div(numerator, denominator), [])];
        }
        return [];
    }

    private (CriticalPointKind Kind, string Basis, string? Note) BorderedClassification(MultivariableFunction objective, IReadOnlyList<ConstraintEquation> constraints,
        ImmutableArray<ExpressionNode> point, ImmutableArray<ExpressionNode> lambdas, ConstraintQualification qualification)
    {
        if (qualification != ConstraintQualification.Holds) return (CriticalPointKind.Undetermined, "bordered-hessian", "The constraint gradients are not independent here, so the second-order test does not apply.");
        var n = objective.Arity;
        var m = constraints.Count;
        var hessianF = _jacobians.HessianAt(objective, point);
        if (hessianF.Exact is null) return (CriticalPointKind.Undetermined, "bordered-hessian", hessianF.Diagnostic);
        var lagrangian = hessianF.Exact;
        var border = new List<ImmutableArray<ExpressionNode>>();
        for (var i = 0; i < m; i++)
        {
            var hessianG = _jacobians.HessianAt(constraints[i].Function, point);
            var gradient = _gradients.AtPoint(constraints[i].Function, point);
            if (hessianG.Exact is null || gradient.Exact is null) return (CriticalPointKind.Undetermined, "bordered-hessian", "A constraint derivative is not defined at the point.");
            lagrangian = new(MatrixRows(lagrangian, hessianG.Exact, lambdas[i]));
            border.Add(gradient.Exact.Components);
        }

        var rows = new List<ImmutableArray<ExpressionNode>>();
        for (var i = 0; i < m; i++) rows.Add([.. Enumerable.Repeat((ExpressionNode)Ex.Int(0), m), .. border[i]]);
        for (var r = 0; r < n; r++) rows.Add([.. border.Select(b => b[r]), .. Enumerable.Range(0, n).Select(c => lagrangian[r, c])]);

        var signs = new List<double>();
        for (var k = m + 1; k <= n; k++)
        {
            var size = m + k;
            var leading = new ExpressionMatrix([.. rows.Take(size).Select(row => ImmutableArray.CreateRange(row.Take(size)))]);
            var determinant = _options.Matrix.Determinant(leading);
            if (!determinant.Available) return (CriticalPointKind.ProviderUnavailable, "bordered-hessian", determinant.Diagnostic);
            if (determinant.Value is null) return (CriticalPointKind.Undetermined, "bordered-hessian", determinant.Diagnostic);
            var value = SimultaneousSubstitution.Number(determinant.Value);
            if (value is null) return (CriticalPointKind.Undetermined, "bordered-hessian", "A bordered minor is not a number.");
            signs.Add(value.Value);
        }
        if (signs.Any(static s => Math.Abs(s) < 1e-9)) return (CriticalPointKind.Inconclusive, "bordered-hessian", "A bordered minor is zero, so the test cannot decide.");
        var minimum = signs.All(s => Math.Pow(-1, m) * s > 0);
        var maximum = signs.Select((s, index) => Math.Pow(-1, m + index + 1) * s > 0).All(static ok => ok);
        return minimum ? (CriticalPointKind.LocalMinimum, "bordered-hessian", null) : maximum ? (CriticalPointKind.LocalMaximum, "bordered-hessian", null) : (CriticalPointKind.Saddle, "bordered-hessian", null);
    }

    private static ImmutableArray<ImmutableArray<ExpressionNode>> MatrixRows(ExpressionMatrix baseMatrix, ExpressionMatrix constraintHessian, ExpressionNode multiplier)
    {
        var rows = ImmutableArray.CreateBuilder<ImmutableArray<ExpressionNode>>();
        for (var r = 0; r < baseMatrix.RowCount; r++)
        {
            var row = ImmutableArray.CreateBuilder<ExpressionNode>();
            for (var c = 0; c < baseMatrix.ColumnCount; c++)
                row.Add(Ex.SimplifyKeeping(Ex.Sub(baseMatrix[r, c], Ex.Mul(multiplier, constraintHessian[r, c])), []));
            rows.Add(row.ToImmutable());
        }
        return rows.ToImmutable();
    }
}

/// <summary>Recognises a centered ellipsoid a1 x1^2 + ... + an xn^2 = r with every a positive and r positive.</summary>
internal static class Ellipsoid
{
    public static bool TryRecognize(MultivariableFunction g, ExpressionNode level, out Rational[] coefficients, out Rational radius)
    {
        coefficients = [];
        radius = Rational.Zero;
        if (!Ex.TryRational(level, out var c)) return false;
        var zero = g.Variables.Select(static _ => (ExpressionNode)Ex.Int(0)).ToArray();
        if (!Ex.TryRational(Ex.SimplifyKeeping(SimultaneousSubstitution.Apply(g.Body, g.Variables, zero), []), out var offset)) return false;
        var found = new List<Rational>();
        ExpressionNode model = Ex.Rat(offset);
        for (var i = 0; i < g.Variables.Length; i++)
        {
            var probe = g.Variables.Select((_, j) => (ExpressionNode)(j == i ? Ex.Int(1) : Ex.Int(0))).ToArray();
            if (!Ex.TryRational(Ex.SimplifyKeeping(SimultaneousSubstitution.Apply(g.Body, g.Variables, probe), []), out var atOne)) return false;
            var a = atOne - offset;
            if (a <= Rational.Zero) return false;
            found.Add(a);
            model = Ex.Add(model, Ex.Mul(Ex.Rat(a), Ex.Mul(Ex.Sym(g.Variables[i]), Ex.Sym(g.Variables[i]))));
        }
        if (RationalFunctionIdentity.IsIdenticallyZero(Ex.Sub(g.Body, model)) is not true) return false;
        if (c - offset <= Rational.Zero) return false;
        coefficients = [.. found];
        radius = c - offset;
        return true;
    }
}

// ---- global extrema ----

public sealed record BoxBound(string Variable, ExpressionNode Lower, ExpressionNode Upper);

/// <summary>A closed bounded region on which a continuous function attains its extrema: a box, or a centered ellipsoid with its interior.</summary>
public abstract record CompactRegion(ImmutableArray<string> Variables)
{
    public abstract string Description { get; }
}

public sealed record BoxRegion(ImmutableArray<BoxBound> Bounds) : CompactRegion([.. Bounds.Select(static b => b.Variable)])
{
    public override string Description => "box " + string.Join(" x ", Bounds.Select(static b => b.Variable + " in [" + b.Lower.CanonicalForm + ", " + b.Upper.CanonicalForm + "]"));
}

public sealed record EllipsoidRegion(MultivariableFunction Form, ExpressionNode Level) : CompactRegion(Form.Variables)
{
    public override string Description => "region " + Form.Body.CanonicalForm + " <= " + Level.CanonicalForm;
}

public sealed record GlobalCandidate(string Location, ImmutableArray<ExpressionNode> Point, ImmutableArray<double> PointApproximate, ExpressionNode Value, double ValueApproximate);

public sealed record GlobalExtremaResult(ConstrainedStatus Status, CompactRegion Region, ImmutableArray<GlobalCandidate> Candidates, bool CandidatesComplete, TheoremApplication ExtremeValue,
    GlobalCandidate? Maximum, GlobalCandidate? Minimum, string? Diagnostic = null)
{
    public bool IsDetermined => Maximum is not null && Minimum is not null;
}

/// <summary>
/// Finds the global extrema of a continuous function on a compact region by enumerating interior critical points, critical points on every face
/// or the boundary, and the vertices, then comparing values. A global claim is made only when the extreme value theorem is applicable and the
/// candidate list is proven complete.
/// </summary>
public sealed class GlobalExtremaFinder(MultivariableOptions? options = null)
{
    private readonly MultivariableOptions _options = options ?? MultivariableOptions.Default;
    private readonly GradientOperator _gradients = new(options);
    private readonly ConstrainedOptimizer _constrained = new(options);

    private sealed class Collector
    {
        public List<GlobalCandidate> Items { get; } = [];
        public bool Complete { get; set; } = true;
        public List<string> Notes { get; } = [];

        public void Add(string location, ImmutableArray<ExpressionNode> point, ExpressionNode value, IReadOnlyList<double>? pointApproximate = null, double? valueApproximate = null)
        {
            var approximate = valueApproximate ?? SimultaneousSubstitution.Number(value);
            if (approximate is null) { Complete = false; Notes.Add("The value at a candidate in " + location + " is not a number."); return; }
            var numeric = pointApproximate?.ToArray() ?? point.Select(static p => SimultaneousSubstitution.Number(p) ?? double.NaN).ToArray();
            if (numeric.Any(static v => double.IsNaN(v))) { Complete = false; return; }
            foreach (var existing in Items)
                if (existing.PointApproximate.Length == numeric.Length && existing.PointApproximate.Zip(numeric, static (a, b) => Math.Abs(a - b)).All(static d => d < 1e-9)) return;
            Items.Add(new(location, point, [.. numeric], value, approximate.Value));
        }
    }

    private (ExpressionNode? Value, string? Failure) ValueAt(MultivariableFunction f, ImmutableArray<ExpressionNode> point)
    {
        var value = Ex.SimplifyKeeping(SimultaneousSubstitution.Apply(f.Body, f.Variables, point), []);
        return SimultaneousSubstitution.Number(value) is null ? (null, "The function is not defined at a candidate.") : (value, null);
    }

    public GlobalExtremaResult Find(MultivariableFunction f, CompactRegion region)
    {
        ArgumentNullException.ThrowIfNull(f);
        ArgumentNullException.ThrowIfNull(region);
        var empty = new TheoremApplication("Extreme value theorem", []);
        if (!region.Variables.SequenceEqual(f.Variables)) return new(ConstrainedStatus.Unsupported, region, [], false, empty, null, null, "The region variables must be the function variables in order.");
        return region switch
        {
            BoxRegion box => FindOnBox(f, box),
            EllipsoidRegion ellipsoid => FindOnEllipsoid(f, ellipsoid),
            _ => new(ConstrainedStatus.Unsupported, region, [], false, empty, null, null, "This region type is not supported.")
        };
    }

    private TheoremApplication Theorem(MultivariableFunction f, bool boundedClosed, string regionEvidence, bool nonempty)
    {
        var continuous = f.Restrictions.IsDefaultOrEmpty && f.Domain.IsEntireSpace && RationalFunctionIdentity.IsPolynomial(f.Body);
        return new("Extreme value theorem",
        [
            new("The function is continuous on the region", continuous ? PrerequisiteStatus.Verified : PrerequisiteStatus.Unknown,
                continuous ? "The function is a polynomial." : "Continuity on the region was not established."),
            new("The region is closed and bounded", boundedClosed ? PrerequisiteStatus.Verified : PrerequisiteStatus.Unknown, regionEvidence),
            new("The region is nonempty", nonempty ? PrerequisiteStatus.Verified : PrerequisiteStatus.Disproven, nonempty ? "The region contains points." : "The region is empty.")
        ]);
    }

    private GlobalExtremaResult Conclude(MultivariableFunction f, CompactRegion region, Collector collector, TheoremApplication application, bool complete)
    {
        var candidates = collector.Items.ToImmutableArray();
        GlobalCandidate? maximum = null, minimum = null;
        if (application.IsApplicable && complete && candidates.Length > 0)
        {
            maximum = candidates.MaxBy(static c => c.ValueApproximate);
            minimum = candidates.MinBy(static c => c.ValueApproximate);
        }
        return new(complete ? ConstrainedStatus.Solved : ConstrainedStatus.Partial, region, candidates, complete, application, maximum, minimum,
            complete ? null : string.Join(" ", collector.Notes.DefaultIfEmpty("The candidate list is not claimed complete, so no global extremum is named.")));
    }

    // ---- box ----

    private void SolveFree(MultivariableFunction f, BoxRegion box, int[] state, Collector collector)
    {
        var n = f.Arity;
        var fixedValues = new Dictionary<string, ExpressionNode>(StringComparer.Ordinal);
        for (var i = 0; i < n; i++)
            if (state[i] != 0) fixedValues[f.Variables[i]] = state[i] == 1 ? box.Bounds[i].Lower : box.Bounds[i].Upper;
        var free = Enumerable.Range(0, n).Where(i => state[i] == 0).ToArray();
        var label = n - free.Length == 0 ? "interior" : string.Join(", ", Enumerable.Range(0, n).Where(i => state[i] != 0).Select(i => f.Variables[i] + (state[i] == 1 ? " at its lower bound" : " at its upper bound")));

        ImmutableArray<ExpressionNode> Assemble(IReadOnlyList<ExpressionNode> freeValues)
        {
            var point = new ExpressionNode[n];
            var k = 0;
            for (var i = 0; i < n; i++) point[i] = state[i] == 0 ? freeValues[k++] : fixedValues[f.Variables[i]];
            return [.. point];
        }

        if (free.Length == 0)
        {
            var point = Assemble([]);
            var (value, failure) = ValueAt(f, point);
            if (value is null) { collector.Complete = false; collector.Notes.Add(failure!); return; }
            collector.Add("vertex", point, value);
            return;
        }

        var gradient = _gradients.Gradient(f);
        if (!gradient.IsExact) { collector.Complete = false; collector.Notes.Add("The gradient was not formed: " + gradient.Diagnostic); return; }
        var equations = new List<ExpressionNode>();
        var restricted = fixedValues.Keys.ToArray();
        foreach (var i in free)
        {
            var partial = SimultaneousSubstitution.Apply(gradient.Vector!.Components[i], restricted, [.. restricted.Select(name => fixedValues[name])]);
            equations.Add(new BinaryExpression("==", Ex.SimplifyKeeping(partial, []), Ex.Int(0)));
        }
        var result = RelationSolver.Solve(new SolverRequest(Combine(equations), free.Select(i => f.Variables[i])));
        if (result.Status is SolveStatus.ProviderUnavailable or SolveStatus.Unsupported)
        {
            collector.Complete = false;
            collector.Notes.Add("The critical-point equations on " + label + " could not be solved" + (result.ProviderId is null ? "." : ": " + result.ProviderId + " is not registered."));
            return;
        }
        if (!result.ClaimsAllSolutions) { collector.Complete = false; collector.Notes.Add("The critical points on " + label + " are not proven complete."); }

        var found = new List<ImmutableArray<ExpressionNode>>();
        switch (result.Solutions)
        {
            case FiniteSolutionSet finite: found.AddRange(finite.Entries.Select(static e => ImmutableArray.Create(e.Value))); break;
            case TupleSolutionSet tuples: found.AddRange(tuples.Tuples.Select(static t => t.Values.Select(static v => v.Value).ToImmutableArray())); break;
            case EmptySolutionSet: break;
            case UniversalSolutionSet:
            {
                var center = free.Select(i => Ex.SimplifyKeeping(Ex.Div(Ex.Add(box.Bounds[i].Lower, box.Bounds[i].Upper), Ex.Int(2)), [])).ToList();
                found.Add([.. center]);
                collector.Notes.Add("The function is constant on " + label + ".");
                break;
            }
            default:
                collector.Complete = false;
                collector.Notes.Add("The critical points on " + label + " form an infinite family.");
                return;
        }
        foreach (var freeValues in found)
        {
            var numeric = freeValues.Select(static v => SimultaneousSubstitution.Number(v)).ToArray();
            if (numeric.Any(static v => v is null)) { collector.Complete = false; continue; }
            var inside = true;
            for (var k = 0; k < free.Length; k++)
            {
                var lo = SimultaneousSubstitution.Number(box.Bounds[free[k]].Lower);
                var hi = SimultaneousSubstitution.Number(box.Bounds[free[k]].Upper);
                if (lo is null || hi is null || !(numeric[k]!.Value > lo + 1e-12 && numeric[k]!.Value < hi - 1e-12)) { inside = false; break; }
            }
            if (!inside) continue;
            var point = Assemble(freeValues);
            var (value, failure) = ValueAt(f, point);
            if (value is null) { collector.Complete = false; collector.Notes.Add(failure!); continue; }
            collector.Add(label, point, value);
        }
    }

    private static ExpressionNode Combine(IReadOnlyList<ExpressionNode> equations)
    {
        var node = equations[0];
        for (var i = 1; i < equations.Count; i++) node = new BinaryExpression("and", node, equations[i]);
        return node;
    }

    private GlobalExtremaResult FindOnBox(MultivariableFunction f, BoxRegion box)
    {
        var rational = box.Bounds.All(static b => Ex.TryRational(b.Lower, out _) && Ex.TryRational(b.Upper, out _));
        var ordered = rational && box.Bounds.All(static b => { Ex.TryRational(b.Lower, out var lo); Ex.TryRational(b.Upper, out var hi); return lo <= hi; });
        var application = Theorem(f, rational && ordered, rational ? "Every side of the box is a rational interval with its lower end not above its upper end." : "The box sides are not all rational numbers.", ordered);
        var collector = new Collector();
        if (!application.IsApplicable && application.Status == PrerequisiteStatus.Disproven)
            return new(ConstrainedStatus.Unsupported, box, [], false, application, null, null, "The region is empty or its bounds are reversed.");
        var n = f.Arity;
        var states = new int[n];
        var total = (int)Math.Pow(3, n);
        for (var code = 0; code < total; code++)
        {
            var c = code;
            for (var i = 0; i < n; i++) { states[i] = c % 3; c /= 3; }
            SolveFree(f, box, (int[])states.Clone(), collector);
        }
        return Conclude(f, box, collector, application, collector.Complete);
    }

    // ---- ellipsoid ----

    private GlobalExtremaResult FindOnEllipsoid(MultivariableFunction f, EllipsoidRegion region)
    {
        var recognized = Ellipsoid.TryRecognize(region.Form, region.Level, out _, out _);
        var application = Theorem(f, recognized, recognized ? "The region is a positive-definite diagonal quadratic at most a positive level." : "The region was not recognised as a bounded ellipsoid.", recognized);
        var collector = new Collector();
        if (!recognized) return new(ConstrainedStatus.Unsupported, region, [], false, application, null, null, "Only a centered ellipsoid with positive coefficients is recognised as compact.");

        var gradient = _gradients.Gradient(f);
        if (!gradient.IsExact) return new(ConstrainedStatus.Unevaluated, region, [], false, application, null, null, "The gradient was not formed: " + gradient.Diagnostic);
        var interior = RelationSolver.Solve(new SolverRequest(Combine([.. gradient.Vector!.Components.Select(c => (ExpressionNode)new BinaryExpression("==", c, Ex.Int(0)))]), f.Variables));
        var complete = interior.ClaimsAllSolutions;
        var interiorPoints = new List<ImmutableArray<ExpressionNode>>();
        switch (interior.Solutions)
        {
            case TupleSolutionSet tuples: interiorPoints.AddRange(tuples.Tuples.Select(static t => t.Values.Select(static v => v.Value).ToImmutableArray())); break;
            case FiniteSolutionSet finite: interiorPoints.AddRange(finite.Entries.Select(static e => ImmutableArray.Create(e.Value))); break;
            case EmptySolutionSet: break;
            default: complete = false; collector.Notes.Add("The interior critical points could not be listed."); break;
        }
        foreach (var point in interiorPoints)
        {
            var inside = SimultaneousSubstitution.Number(SimultaneousSubstitution.Apply(region.Form.Body, region.Form.Variables, point));
            var level = SimultaneousSubstitution.Number(region.Level);
            if (inside is null || level is null) { complete = false; continue; }
            if (inside > level + 1e-12) continue;
            var (value, failure) = ValueAt(f, point);
            if (value is null) { complete = false; collector.Notes.Add(failure!); continue; }
            collector.Add(inside >= level - 1e-12 ? "boundary" : "interior", point, value);
        }

        var boundary = _constrained.Solve(f, [new ConstraintEquation(region.Form, region.Level)]);
        complete &= boundary.CandidatesComplete;
        if (!boundary.CandidatesComplete) collector.Notes.Add("The boundary critical points are not proven complete.");
        foreach (var candidate in boundary.Candidates)
            if (candidate.Value is not null) collector.Add("boundary", candidate.Point, candidate.Value, candidate.PointApproximate, candidate.ValueApproximate);
        return Conclude(f, region, collector, application, complete && collector.Complete);
    }
}
