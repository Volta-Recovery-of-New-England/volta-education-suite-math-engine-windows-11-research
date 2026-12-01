using System.Collections.Immutable;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Multivariable;

/// <summary>What is established about a limit in several variables. Only <see cref="Exists"/> and <see cref="DoesNotExist"/> are proven statements.</summary>
public enum JointLimitStatus { Exists, DoesNotExist, Unknown }

/// <summary>Why a joint limit status holds.</summary>
public enum JointLimitBasis
{
    /// <summary>The function is an elementary composition defined on a neighbourhood of the point, so it is continuous there and the limit is its value.</summary>
    ContinuityOfElementaryComposition,
    /// <summary>Two approach paths gave different limits.</summary>
    PathDisagreement,
    /// <summary>Nothing proved the limit and nothing refuted it. Agreement along tested paths is recorded but never promoted.</summary>
    NotEstablished
}

/// <summary>A declared approach path: each coordinate is the point coordinate plus an expression in the parameter t, with t approaching 0 from the right.</summary>
public sealed record ApproachPath(string Id, ImmutableArray<ExpressionNode> Offsets)
{
    public const string Parameter = "t";

    /// <summary>The straight line through the point with the given direction.</summary>
    public static ApproachPath Line(string id, params long[] direction)
        => new(id, [.. direction.Select(d => Ex.Mul(Ex.Int(d), Ex.Sym(Parameter)))]);
}

/// <summary>The limit along one path, with the single-variable limit result it came from.</summary>
public sealed record PathProbe(string PathId, LimitResult Limit, ExpressionNode Substituted);

/// <summary>One step of an iterated limit, in the declared variable order.</summary>
public sealed record IteratedStep(string Variable, ExpressionNode Point, LimitResult Limit);

/// <summary>An iterated limit taken in a declared order. It is a different object from the joint limit and proves nothing about it by itself.</summary>
public sealed record IteratedLimitResult(ImmutableArray<string> Order, ImmutableArray<IteratedStep> Steps, LimitOutcome Outcome, ExpressionNode? Value, string? Diagnostic);

/// <summary>The outcome of a joint limit request together with the path probes and any iterated limits that were requested.</summary>
public sealed record MultivariableLimitResult(
    MultivariableFunction Function,
    ImmutableArray<ExpressionNode> Point,
    JointLimitStatus Status,
    JointLimitBasis Basis,
    ExpressionNode? Value,
    ImmutableArray<PathProbe> Paths,
    ImmutableArray<IteratedLimitResult> Iterated,
    string? Diagnostic = null)
{
    /// <summary>True when every tested path gave the same finite limit. This never implies <see cref="JointLimitStatus.Exists"/>.</summary>
    public bool PathsAgree
    {
        get
        {
            var values = Paths.Where(static p => p.Limit.Outcome == LimitOutcome.Finite && p.Limit.Value is not null).Select(static p => p.Limit.Value!).ToList();
            return values.Count == Paths.Length && values.Count > 0 && values.All(v => v.Equals(values[0]));
        }
    }
}

public static class MultivariableLimits
{
    public static MultivariableLimitResult Evaluate(MultivariableFunction function, IReadOnlyList<ExpressionNode> point,
        IReadOnlyList<ApproachPath>? paths = null, IReadOnlyList<IReadOnlyList<string>>? iteratedOrders = null)
    {
        ArgumentNullException.ThrowIfNull(function);
        if (point.Count != function.Arity)
            return new(function, [.. point], JointLimitStatus.Unknown, JointLimitBasis.NotEstablished, null, [], [], "The point has the wrong number of coordinates.");

        var probes = ImmutableArray.CreateBuilder<PathProbe>();
        foreach (var path in paths ?? [])
        {
            if (path.Offsets.Length != function.Arity) continue;
            var expression = function.Body;
            var temporaries = new string[function.Arity];
            for (var i = 0; i < function.Arity; i++)
            {
                temporaries[i] = "zz_tmp" + i;
                expression = Ex.Substitute(expression, function.Variables[i], Ex.Sym(temporaries[i]));
            }
            for (var i = 0; i < function.Arity; i++) expression = Ex.Substitute(expression, temporaries[i], Ex.Add(point[i], path.Offsets[i]));
            var limit = CalculusLimits.Evaluate(LimitRequest.At(expression, ApproachPath.Parameter, Ex.Int(0), LimitDirection.FromRight));
            probes.Add(new(path.Id, limit, expression));
        }

        var iterated = ImmutableArray.CreateBuilder<IteratedLimitResult>();
        foreach (var order in iteratedOrders ?? []) iterated.Add(Iterate(function, point, order));

        var disagreement = FindDisagreement(probes);
        if (disagreement is not null)
            return new(function, [.. point], JointLimitStatus.DoesNotExist, JointLimitBasis.PathDisagreement, null, probes.ToImmutable(), iterated.ToImmutable(), disagreement);

        if (TryContinuity(function, point) is { } value)
            return new(function, [.. point], JointLimitStatus.Exists, JointLimitBasis.ContinuityOfElementaryComposition, value, probes.ToImmutable(), iterated.ToImmutable());

        return new(function, [.. point], JointLimitStatus.Unknown, JointLimitBasis.NotEstablished, null, probes.ToImmutable(), iterated.ToImmutable(),
            "The joint limit is not established. Agreement along finitely many paths does not prove that it exists.");
    }

    /// <summary>Takes the limits one variable at a time in the declared order (first listed variable first), using the single-variable limit service.</summary>
    public static IteratedLimitResult Iterate(MultivariableFunction function, IReadOnlyList<ExpressionNode> point, IReadOnlyList<string> order)
    {
        var steps = ImmutableArray.CreateBuilder<IteratedStep>();
        if (order.Count != function.Arity || order.Distinct(StringComparer.Ordinal).Count() != order.Count || order.Any(name => !function.Variables.Contains(name)))
            return new([.. order], steps.ToImmutable(), LimitOutcome.Unknown, null, "The order must name every variable exactly once.");
        var current = function.Body;
        foreach (var name in order)
        {
            var index = function.Variables.IndexOf(name);
            var limit = CalculusLimits.Evaluate(LimitRequest.At(current, name, point[index]));
            steps.Add(new(name, point[index], limit));
            if (limit.Outcome != LimitOutcome.Finite || limit.Value is null)
                return new([.. order], steps.ToImmutable(), limit.Outcome, null, limit.Diagnostic ?? "A step did not give a finite limit.");
            current = limit.Value;
        }
        return new([.. order], steps.ToImmutable(), LimitOutcome.Finite, current, null);
    }

    private static string? FindDisagreement(IReadOnlyList<PathProbe> probes)
    {
        for (var i = 0; i < probes.Count; i++)
            for (var j = i + 1; j < probes.Count; j++)
            {
                var (a, b) = (probes[i].Limit, probes[j].Limit);
                if (a.Outcome == LimitOutcome.Finite && b.Outcome == LimitOutcome.Finite && a.Value is not null && b.Value is not null)
                {
                    var difference = Ex.SimplifyKeeping(Ex.Sub(a.Value, b.Value), []);
                    if (Ex.TryRational(difference, out var d) && d != Numerics.Rational.Zero)
                        return "The paths '" + probes[i].PathId + "' and '" + probes[j].PathId + "' approach different values.";
                }
                else if (a.Outcome == LimitOutcome.Finite && b.Outcome is LimitOutcome.PositiveInfinity or LimitOutcome.NegativeInfinity
                    || b.Outcome == LimitOutcome.Finite && a.Outcome is LimitOutcome.PositiveInfinity or LimitOutcome.NegativeInfinity)
                    return "The paths '" + probes[i].PathId + "' and '" + probes[j].PathId + "' do not approach the same value.";
            }
        return null;
    }

    /// <summary>The value, when the body is an elementary composition with no branches whose domain is resolved and contains a neighbourhood of the point.</summary>
    private static ExpressionNode? TryContinuity(MultivariableFunction function, IReadOnlyList<ExpressionNode> point)
    {
        if (function.Body.TraversePreOrder().Any(static n => n is PiecewiseExpression or BoundExpression)) return null;
        var domain = function.Domain;
        if (!domain.IsFullyResolved) return null;
        var numeric = new double[point.Count];
        for (var i = 0; i < point.Count; i++)
        {
            if (!DoubleFunction.TryCompile(point[i], "\u0000", out var f, out _)) return null;
            numeric[i] = f(0);
        }
        if (domain.Contains(numeric) != DomainMembership.Inside) return null;
        // A strict-inequality margin keeps the point off the boundary: every constraint must also hold a small step away in each coordinate direction.
        foreach (var constraint in domain.Constraints)
        {
            if (constraint.Relation == DomainRelation.NonNegative && !StrictlyInside(domain, numeric)) return null;
        }
        if (!StrictlyInside(domain, numeric)) return null;
        var evaluated = function.EvaluateExact(point);
        return evaluated.IsDefined ? evaluated.Exact ?? Ex.Literal(evaluated.Approximate!.Value) : null;
    }

    private static bool StrictlyInside(MultivariableDomain domain, double[] point)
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
}
