using System.Collections.Immutable;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Multivariable;

/// <summary>
/// An ordered vector of exact component expressions with the variables and coordinate system it is expressed in. The dot product, Euclidean length and
/// the three-dimensional cross product are the definitions the vector-calculus operators are written in; matrix-valued work goes through the matrix provider.
/// </summary>
public sealed record ExpressionVector
{
    public ExpressionVector(ImmutableArray<ExpressionNode> components, ImmutableArray<string> variables = default, string coordinateSystem = CoordinateSystems.Cartesian)
    {
        if (components.IsDefaultOrEmpty) throw new ArgumentException("A vector needs at least one component.", nameof(components));
        Components = components;
        Variables = variables.IsDefault ? [] : variables;
        CoordinateSystem = coordinateSystem;
    }

    public ImmutableArray<ExpressionNode> Components { get; }

    /// <summary>The variable order of the source the vector was computed in, kept so a gradient never loses which partial is which.</summary>
    public ImmutableArray<string> Variables { get; }
    public string CoordinateSystem { get; }
    public int Dimension => Components.Length;

    public static ExpressionVector Of(params ExpressionNode[] components) => new([.. components]);

    public ExpressionNode ToExpression() => new FunctionExpression("vector", Components);

    public ExpressionVector Map(Func<ExpressionNode, ExpressionNode> map) => new([.. Components.Select(map)], Variables, CoordinateSystem);

    public ExpressionVector Simplify() => Map(static c => Ex.SimplifyKeeping(c, []));

    public ExpressionNode Dot(ExpressionVector other)
    {
        if (other.Dimension != Dimension) throw new ArgumentException("The vectors have different dimensions.", nameof(other));
        ExpressionNode sum = Ex.Int(0);
        for (var i = 0; i < Dimension; i++) sum = Ex.Add(sum, Ex.Mul(Components[i], other.Components[i]));
        return Ex.SimplifyKeeping(sum, []);
    }

    /// <summary>The squared Euclidean length, which stays exact when the length itself is irrational.</summary>
    public ExpressionNode LengthSquared() => Dot(this);

    public ExpressionNode Length() => Ex.SimplifyKeeping(Ex.Fn("sqrt", LengthSquared()), []);

    public ExpressionVector Cross(ExpressionVector other)
    {
        if (Dimension != 3 || other.Dimension != 3) throw new ArgumentException("The cross product is defined for three-dimensional vectors.");
        var (a, b) = (Components, other.Components);
        return new([Ex.Sub(Ex.Mul(a[1], b[2]), Ex.Mul(a[2], b[1])), Ex.Sub(Ex.Mul(a[2], b[0]), Ex.Mul(a[0], b[2])), Ex.Sub(Ex.Mul(a[0], b[1]), Ex.Mul(a[1], b[0]))], Variables, CoordinateSystem);
    }

    public ExpressionVector Substitute(IReadOnlyList<string> names, IReadOnlyList<ExpressionNode> values)
        => Map(c =>
        {
            var current = c;
            for (var i = 0; i < names.Count; i++) current = Ex.Substitute(current, names[i], values[i]);
            return Ex.SimplifyKeeping(current, []);
        });

    public double[]? ToDoubles()
    {
        var values = new double[Dimension];
        for (var i = 0; i < Dimension; i++)
        {
            if (!DoubleFunction.TryCompile(Components[i], "\u0000", out var f, out _)) return null;
            values[i] = f(0);
            if (!double.IsFinite(values[i])) return null;
        }
        return values;
    }
}

public static class CoordinateSystems
{
    public const string Cartesian = "cartesian";
}
