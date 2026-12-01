using System.Collections.Immutable;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Graphing;

namespace VoltaMathEngine.Multivariable;

/// <summary>Whether a function is known to be differentiable at a point.</summary>
public enum DifferentiabilityStatus
{
    /// <summary>Every first partial exists and is continuous around the point, so the function is differentiable there.</summary>
    ContinuouslyDifferentiable,
    /// <summary>The point is on the boundary of the domain or a partial is not defined there.</summary>
    NotEstablished,
    OutsideDomain
}

/// <summary>∇f as a vector in the declared variable order.</summary>
public sealed record GradientResult(CalculusStatus Status, MultivariableFunction Source, ExpressionVector? Vector, ImmutableArray<DomainCondition> Conditions, string? Diagnostic = null)
{
    public bool IsExact => Status == CalculusStatus.Exact && Vector is not null;
}

public sealed record GradientAtPoint(DifferentiabilityStatus Differentiability, GradientResult Gradient, ImmutableArray<ExpressionNode> Point,
    ExpressionVector? Exact, double[]? Approximate, string? Diagnostic = null)
{
    public bool IsZero => Approximate is { } values && values.All(static v => Math.Abs(v) < 1e-12);
}

/// <summary>A direction kept in both forms: as supplied and as a unit vector.</summary>
public sealed record NormalizedDirection(ExpressionVector Original, ExpressionVector? Unit, ExpressionNode? Length, string? Diagnostic = null)
{
    public bool Succeeded => Unit is not null;
}

public sealed record DirectionalDerivative(ExpressionNode? Value, double? Approximate, NormalizedDirection Direction, bool Normalized, GradientAtPoint Gradient, string? Diagnostic = null);

public enum MaximumDirectionKind { Unique, ZeroGradientNoUniqueDirection }

public sealed record MaximumDirectionalDerivative(MaximumDirectionKind Kind, ExpressionNode? Magnitude, ExpressionVector? Direction, GradientAtPoint Gradient, string? Diagnostic = null);

public enum TangentPlaneStatus { Regular, SingularNoUniquePlane, Unsupported }

/// <summary>A tangent plane n·(X − P) = 0 with the regularity condition it depends on.</summary>
public sealed record TangentPlane(TangentPlaneStatus Status, ImmutableArray<ExpressionNode> Point, ExpressionVector? Normal, ExpressionNode? Equation,
    ExpressionNode? ExplicitHeight, ImmutableArray<string> Variables, string? Diagnostic = null)
{
    public bool IsRegular => Status == TangentPlaneStatus.Regular;
}

/// <summary>
/// The first-order linear approximation. It is an approximation, not an equality: <see cref="ErrorAt"/> reports the actual gap at a nearby point.
/// </summary>
public sealed record Linearization(MultivariableFunction Source, ImmutableArray<ExpressionNode> Point, ExpressionNode? Approximation, GradientAtPoint Gradient, string? Diagnostic = null)
{
    public double? ValueAt(IReadOnlyList<double> point)
    {
        if (Approximation is null || !DoubleFunction.TryCompileN(Approximation, Source.Variables, out var f)) return null;
        var value = f([.. point]);
        return double.IsFinite(value) ? value : null;
    }

    /// <summary>The signed gap f − L at a point near the expansion point.</summary>
    public double? ErrorAt(IReadOnlyList<double> point)
    {
        var approximate = ValueAt(point);
        var actual = Source.EvaluateApproximate(point);
        return approximate is null || !actual.IsDefined ? null : (actual.Approximate ?? double.NaN) - approximate;
    }
}

public sealed class GradientOperator(MultivariableOptions? options = null)
{
    private readonly PartialDerivatives _partials = new(options);

    public GradientResult Gradient(MultivariableFunction function)
    {
        var components = ImmutableArray.CreateBuilder<ExpressionNode>();
        var conditions = new List<DomainCondition>();
        foreach (var variable in function.Variables)
        {
            var partial = _partials.First(function, variable);
            if (!partial.IsExact) return new(partial.Status, function, null, [.. conditions], partial.Diagnostic);
            components.Add(partial.Expression!);
            foreach (var c in partial.Conditions)
                if (!conditions.Any(x => x.Relation == c.Relation && x.Subject.Equals(c.Subject))) conditions.Add(c);
        }
        return new(CalculusStatus.Exact, function, new(components.ToImmutable(), function.Variables), [.. conditions]);
    }

    public GradientAtPoint AtPoint(MultivariableFunction function, IReadOnlyList<ExpressionNode> point)
    {
        var gradient = Gradient(function);
        if (point.Count != function.Arity)
            return new(DifferentiabilityStatus.NotEstablished, gradient, [.. point], null, null, "The point has the wrong number of coordinates.");
        var numeric = new double[point.Count];
        for (var i = 0; i < point.Count; i++)
        {
            if (!DoubleFunction.TryCompile(point[i], "\u0000", out var p, out _))
                return new(DifferentiabilityStatus.NotEstablished, gradient, [.. point], null, null, "The point is not a numeric constant.");
            numeric[i] = p(0);
        }
        var domain = function.Domain;
        if (domain.Contains(numeric) == DomainMembership.Outside)
            return new(DifferentiabilityStatus.OutsideDomain, gradient, [.. point], null, null, "The point lies outside the domain.");
        if (!gradient.IsExact)
            return new(DifferentiabilityStatus.NotEstablished, gradient, [.. point], null, null, gradient.Diagnostic);
        foreach (var component in gradient.Vector!.Components)
            if (!DoubleFunction.TryCompileN(component, function.Variables, out var formula) || !double.IsFinite(formula(numeric)))
                return new(DifferentiabilityStatus.NotEstablished, gradient, [.. point], null, null, "A partial derivative is not defined at this point.");
        var exact = gradient.Vector!.Substitute(function.Variables, point);
        var approximate = exact.ToDoubles();
        var interior = domain.IsFullyResolved && domain.Contains(numeric) == DomainMembership.Inside && StrictlyInterior(domain, numeric);
        if (approximate is null)
            return new(DifferentiabilityStatus.NotEstablished, gradient, [.. point], null, null, "A partial derivative is not defined at this point.");
        return new(interior ? DifferentiabilityStatus.ContinuouslyDifferentiable : DifferentiabilityStatus.NotEstablished, gradient, [.. point], exact, approximate,
            interior ? null : "The point is on the boundary of the domain or the domain is not fully described, so differentiability is not established.");
    }

    private static bool StrictlyInterior(MultivariableDomain domain, double[] point)
    {
        const double step = 1e-6;
        for (var i = 0; i < point.Length; i++)
            foreach (var sign in new[] { -1.0, 1.0 })
            {
                var moved = (double[])point.Clone();
                moved[i] += sign * step * Math.Max(1.0, Math.Abs(point[i]));
                if (domain.Contains(moved) != DomainMembership.Inside) return false;
            }
        return true;
    }

    // ---- directions ----

    public static NormalizedDirection Normalize(ExpressionVector direction)
    {
        var squared = Ex.SimplifyKeeping(direction.LengthSquared(), []);
        if (Ex.IsZero(squared)) return new(direction, null, null, "The direction vector is zero and cannot be normalized.");
        var length = Ex.SimplifyKeeping(Ex.Fn("sqrt", squared), []);
        if (DoubleFunction.TryCompile(squared, "\u0000", out var f, out _) && f(0) <= 0)
            return new(direction, null, null, "The direction vector is zero and cannot be normalized.");
        var unit = new ExpressionVector([.. direction.Components.Select(c => Ex.SimplifyKeeping(Ex.Div(c, length), []))], direction.Variables, direction.CoordinateSystem);
        return new(direction, unit, length);
    }

    /// <summary>D_u f at a point. When <paramref name="normalize"/> is false the direction must already be a unit vector, which is checked.</summary>
    public DirectionalDerivative Directional(MultivariableFunction function, IReadOnlyList<ExpressionNode> point, ExpressionVector direction, bool normalize = true)
    {
        var gradient = AtPoint(function, point);
        if (direction.Dimension != function.Arity)
            return new(null, null, new(direction, null, null, "The direction has the wrong dimension."), normalize, gradient, "The direction has the wrong dimension.");
        var normalized = normalize ? Normalize(direction) : new NormalizedDirection(direction, direction, Ex.Int(1));
        if (!normalize && !Ex.IsOne(Ex.SimplifyKeeping(direction.LengthSquared(), [])))
            return new(null, null, normalized with { Unit = null, Diagnostic = "The direction is not a unit vector." }, normalize, gradient, "The direction is not a unit vector.");
        if (!normalized.Succeeded) return new(null, null, normalized, normalize, gradient, normalized.Diagnostic);
        if (gradient.Exact is null) return new(null, null, normalized, normalize, gradient, gradient.Diagnostic);
        if (gradient.Differentiability != DifferentiabilityStatus.ContinuouslyDifferentiable)
            return new(null, null, normalized, normalize, gradient, "The function is not established as differentiable at the point, so the gradient formula is not used.");
        var value = gradient.Exact.Dot(normalized.Unit!);
        return new(value, normalized.Unit!.Dot(gradient.Exact) is var _ && DoubleFunction.TryCompile(value, "\u0000", out var f, out _) ? f(0) : null, normalized, normalize, gradient);
    }

    /// <summary>The greatest rate of increase and the direction that gives it. At a zero gradient there is no unique direction and none is invented.</summary>
    public MaximumDirectionalDerivative Maximum(MultivariableFunction function, IReadOnlyList<ExpressionNode> point)
    {
        var gradient = AtPoint(function, point);
        if (gradient.Exact is null || gradient.Differentiability != DifferentiabilityStatus.ContinuouslyDifferentiable)
            return new(MaximumDirectionKind.Unique, null, null, gradient, gradient.Diagnostic ?? "Differentiability is not established at the point.");
        if (gradient.IsZero)
            return new(MaximumDirectionKind.ZeroGradientNoUniqueDirection, Ex.Int(0), null, gradient, "The gradient is zero, so every direction gives the same rate and no unique direction exists.");
        var unit = Normalize(gradient.Exact);
        return new(MaximumDirectionKind.Unique, gradient.Exact.Length(), unit.Unit, gradient);
    }

    // ---- tangent plane and linearization ----

    /// <summary>The tangent plane to the graph z = f(x, y) at (a, b). Requires a function of two variables.</summary>
    public TangentPlane TangentToGraph(MultivariableFunction function, IReadOnlyList<ExpressionNode> point)
    {
        if (function.Arity != 2) return new(TangentPlaneStatus.Unsupported, [.. point], null, null, null, function.Variables, "The graph of z = f needs exactly two variables.");
        var gradient = AtPoint(function, point);
        if (gradient.Exact is null || gradient.Differentiability != DifferentiabilityStatus.ContinuouslyDifferentiable)
            return new(TangentPlaneStatus.SingularNoUniquePlane, [.. point], null, null, null, function.Variables, gradient.Diagnostic ?? "The function is not established as differentiable at the point.");
        var value = function.EvaluateExact(point);
        if (!value.IsDefined) return new(TangentPlaneStatus.Unsupported, [.. point], null, null, null, function.Variables, "The function is not defined at the point.");
        var height = value.Exact ?? Ex.Literal(value.Approximate!.Value);
        var z = Ex.Sym("z");
        var offset = Ex.Add(Ex.Mul(gradient.Exact.Components[0], Ex.Sub(Ex.Sym(function.Variables[0]), point[0])), Ex.Mul(gradient.Exact.Components[1], Ex.Sub(Ex.Sym(function.Variables[1]), point[1])));
        var explicitHeight = Ex.SimplifyKeeping(Ex.Add(height, offset), []);
        var equation = new BinaryExpression("==", z, explicitHeight);
        var normal = ExpressionVector.Of(Ex.Neg(gradient.Exact.Components[0]), Ex.Neg(gradient.Exact.Components[1]), Ex.Int(1)).Simplify();
        return new(TangentPlaneStatus.Regular, [.. point], normal, equation, explicitHeight, function.Variables);
    }

    /// <summary>The tangent plane to the level surface F = c through a point on it. A zero gradient is a singular point with no unique plane.</summary>
    public TangentPlane TangentToLevelSurface(LevelSet level, IReadOnlyList<ExpressionNode> point)
    {
        var function = level.Source;
        var onSurface = Ex.SimplifyKeeping(Ex.Sub(function.EvaluateExact(point).Exact ?? Ex.Sym("\u0002"), level.Level), []);
        if (!function.EvaluateExact(point).IsDefined || !level.Contains(ToDoubles(point), 1e-9))
            return new(TangentPlaneStatus.Unsupported, [.. point], null, null, null, function.Variables, "The point is not on the level set.");
        _ = onSurface;
        var gradient = AtPoint(function, point);
        if (gradient.Exact is null || gradient.Differentiability != DifferentiabilityStatus.ContinuouslyDifferentiable)
            return new(TangentPlaneStatus.SingularNoUniquePlane, [.. point], null, null, null, function.Variables, gradient.Diagnostic ?? "Differentiability is not established at the point.");
        if (gradient.IsZero)
            return new(TangentPlaneStatus.SingularNoUniquePlane, [.. point], null, null, null, function.Variables, "The gradient is zero at the point, so the level set has no unique tangent plane there.");
        ExpressionNode sum = Ex.Int(0);
        for (var i = 0; i < function.Arity; i++)
            sum = Ex.Add(sum, Ex.Mul(gradient.Exact.Components[i], Ex.Sub(Ex.Sym(function.Variables[i]), point[i])));
        var equation = new BinaryExpression("==", Ex.SimplifyKeeping(sum, []), Ex.Int(0));
        return new(TangentPlaneStatus.Regular, [.. point], gradient.Exact, equation, null, function.Variables);
    }

    public Linearization Linearize(MultivariableFunction function, IReadOnlyList<ExpressionNode> point)
    {
        var gradient = AtPoint(function, point);
        var value = function.EvaluateExact(point);
        if (gradient.Exact is null || gradient.Differentiability != DifferentiabilityStatus.ContinuouslyDifferentiable || !value.IsDefined)
            return new(function, [.. point], null, gradient, gradient.Diagnostic ?? "The function is not established as differentiable at the point.");
        ExpressionNode sum = value.Exact ?? Ex.Literal(value.Approximate!.Value);
        for (var i = 0; i < function.Arity; i++)
            sum = Ex.Add(sum, Ex.Mul(gradient.Exact.Components[i], Ex.Sub(Ex.Sym(function.Variables[i]), point[i])));
        return new(function, [.. point], Ex.SimplifyKeeping(sum, []), gradient);
    }

    private static double[] ToDoubles(IReadOnlyList<ExpressionNode> point)
        => [.. point.Select(static p => DoubleFunction.TryCompile(p, "\u0000", out var f, out _) ? f(0) : double.NaN)];
}

/// <summary>
/// Handoff of gradient fields, directional vectors, tangent planes and linearizations to the 3D scene. The scene objects carry the source identity and
/// a revision, so an edit to the source or the point changes the revision and invalidates them; no calculus is recomputed in a renderer.
/// </summary>
public static class GradientSceneBridge
{
    public sealed record SceneHandoff<T>(bool IsSupported, T? Object, string SourceIdentity, long Revision, string? Diagnostic = null) where T : class;

    public static SceneHandoff<Graph3DVectorField> GradientField(MultivariableFunction function, double halfWidth = 5, long revision = 0, string? id = null)
    {
        if (function.Arity != 3)
            return new(false, null, function.CanonicalText, revision, "A 3D gradient field needs a function of exactly three variables.");
        var gradient = new GradientOperator().Gradient(function);
        if (!gradient.IsExact) return new(false, null, function.CanonicalText, revision, gradient.Diagnostic);
        var parts = gradient.Vector!.Components.Select(c => ExpressionSourceSerializer.Serialize(LevelSetBridge.Rename(c, function.Variables, 3, out _))).ToArray();
        var interval = Graph3DDomainInterval.FromDoubles(-halfWidth, halfWidth);
        var field = new Graph3DVectorField(id ?? "gradient:" + function.CanonicalText, parts[0], parts[1], parts[2], new(interval, interval, interval),
            Dependencies: new HashSet<string> { function.CanonicalText }, Revision: revision);
        return new(true, field.Validate(), function.CanonicalText, revision);
    }

    public static SceneHandoff<Graph3DPlaneObject> Plane(TangentPlane plane, string sourceIdentity, long revision = 0, string? id = null)
    {
        if (!plane.IsRegular || plane.Normal is null || plane.Point.Length != 3)
            return new(false, null, sourceIdentity, revision, plane.Diagnostic ?? "Only a regular tangent plane in three dimensions can be shown.");
        var point = ToDoubles(plane.Point);
        var normal = plane.Normal.ToDoubles();
        if (point is null || normal is null) return new(false, null, sourceIdentity, revision, "The plane is not numeric.");
        var plane3 = new Graph3DPlane(new(point[0], point[1], point[2]), new(normal[0], normal[1], normal[2])).Validate();
        return new(true, new Graph3DPlaneObject(id ?? "tangent:" + sourceIdentity, plane3, new HashSet<string> { sourceIdentity }, revision), sourceIdentity, revision);
    }

    /// <summary>The tangent plane of the graph z = f(x, y) at (a, b), placed at the point (a, b, f(a, b)).</summary>
    public static SceneHandoff<Graph3DPlaneObject> GraphPlane(MultivariableFunction function, IReadOnlyList<ExpressionNode> point, long revision = 0)
    {
        var plane = new GradientOperator().TangentToGraph(function, point);
        if (!plane.IsRegular || plane.ExplicitHeight is null) return new(false, null, function.CanonicalText, revision, plane.Diagnostic);
        var height = Ex.Substitute(Ex.Substitute(plane.ExplicitHeight, function.Variables[0], point[0]), function.Variables[1], point[1]);
        var placed = plane with { Point = [point[0], point[1], Ex.SimplifyKeeping(height, [])] };
        return Plane(placed, function.CanonicalText, revision);
    }

    /// <summary>A directional vector drawn as a segment from the point along the unit direction.</summary>
    public static SceneHandoff<Graph3DParametricCurve> DirectionSegment(IReadOnlyList<ExpressionNode> point, ExpressionVector unit, string sourceIdentity, double length = 1, long revision = 0)
    {
        var p = ToDoubles(point);
        var u = unit.ToDoubles();
        if (p is null || u is null || p.Length != 3 || u.Length != 3) return new(false, null, sourceIdentity, revision, "A direction segment needs a numeric point and direction in three dimensions.");
        string Line(double origin, double direction) => origin.ToString("R", System.Globalization.CultureInfo.InvariantCulture) + "+(" + direction.ToString("R", System.Globalization.CultureInfo.InvariantCulture) + ")*t";
        var curve = new Graph3DParametricCurve("direction:" + sourceIdentity, Line(p[0], u[0]), Line(p[1], u[1]), Line(p[2], u[2]), "t",
            Graph3DDomainInterval.FromDoubles(0, length), Dependencies: new HashSet<string> { sourceIdentity }, Revision: revision);
        return new(true, curve.Validate(), sourceIdentity, revision);
    }

    private static double[]? ToDoubles(IReadOnlyList<ExpressionNode> point)
    {
        var values = new double[point.Count];
        for (var i = 0; i < point.Count; i++)
        {
            if (!DoubleFunction.TryCompile(point[i], "\u0000", out var f, out _)) return null;
            values[i] = f(0);
        }
        return values;
    }
}
