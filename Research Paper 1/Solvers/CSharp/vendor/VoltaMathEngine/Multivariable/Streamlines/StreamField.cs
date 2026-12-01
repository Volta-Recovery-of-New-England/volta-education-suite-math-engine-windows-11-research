using System.Collections.Immutable;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Multivariable.Streamlines;

/// <summary>
/// A steady planar or spatial vector field ready for tracing: the field descriptor and a fast evaluator for its components. A component that names
/// the time t is an unsteady field, whose streamlines are not its pathlines, and is refused; any other free name is an unset parameter and is refused.
/// </summary>
public sealed class StreamField
{
    private static readonly string[] Names2 = ["x", "y"];
    private static readonly string[] Names3 = ["x", "y", "z"];

    private readonly Func<double[], double>[]? _compiled;
    private readonly NumericalEvaluator _evaluator = new();

    private StreamField(VectorField field, Func<double[], double>[]? compiled)
    {
        Field = field;
        _compiled = compiled;
    }

    public VectorField Field { get; }
    public int Dimension => Field.Dimension;

    /// <summary>The field's identity in handoff records: its canonical text.</summary>
    public string Identity => Field.CanonicalText;

    public sealed record Creation(StreamField? Field, string Status, string? Diagnostic);

    public static Creation Create(VectorField field)
    {
        if (field.Dimension is not (2 or 3))
            return new(null, StreamlineStatus.Dimension, $"{StreamlineStatus.Dimension}: streamlines are traced in fields of two or three components, not {field.Dimension}.");
        var free = field.Components.SelectMany(static c => Ex.FreeSymbols(c)).Where(n => !field.Variables.Contains(n)).Distinct(StringComparer.Ordinal).ToList();
        if (free.Contains("t"))
            return new(null, StreamlineStatus.UnsteadyField, $"{StreamlineStatus.UnsteadyField}: the field depends on t. Streamlines are drawn for steady fields only; for a field that changes in time they are not the paths of particles.");
        if (free.Count > 0)
            return new(null, StreamlineStatus.Parameters, $"{StreamlineStatus.Parameters}: the field has unset names {string.Join(", ", free)}; give them values first.");
        var compiled = new Func<double[], double>[field.Dimension];
        for (var i = 0; i < compiled.Length; i++)
            if (!DoubleFunction.TryCompileN(field.Components[i], field.Variables, out compiled[i])) return new(new StreamField(field, null), StreamlineStatus.Numerical, null);
        return new(new StreamField(field, compiled), StreamlineStatus.Numerical, null);
    }

    /// <summary>A field written vector(f1, f2) in x and y, or vector(f1, f2, f3) in x, y and z.</summary>
    public static Creation Parse(ExpressionNode node)
    {
        if (node is FunctionExpression { Name: "vector" } other && other.Arguments.Length is not (2 or 3))
            return new(null, StreamlineStatus.Dimension, $"{StreamlineStatus.Dimension}: streamlines are traced in fields of two or three components, not {other.Arguments.Length}.");
        if (node is not FunctionExpression { Name: "vector" } vector)
            return new(null, StreamlineStatus.Form, $"{StreamlineStatus.Form}: write the field as vector(f1, f2) in x and y, or vector(f1, f2, f3) in x, y and z.");
        var names = vector.Arguments.Length == 2 ? Names2 : Names3;
        return Create(new VectorField([.. names], [.. vector.Arguments]));
    }

    /// <summary>The field at a point, or null where any component is not finite and real.</summary>
    public double[]? Evaluate(IReadOnlyList<double> point)
    {
        var result = new double[Dimension];
        if (_compiled is not null)
        {
            var input = point as double[] ?? [.. point];
            for (var i = 0; i < result.Length; i++)
            {
                result[i] = _compiled[i](input);
                if (!double.IsFinite(result[i])) return null;
            }
            return result;
        }
        var map = new List<KeyValuePair<string, ExpressionNode>>();
        for (var i = 0; i < Dimension; i++) map.Add(new(Field.Variables[i], new NumericValueExpression(NumericValue.Approximate(point[i]))));
        for (var i = 0; i < result.Length; i++)
        {
            var substituted = SubstitutionService.Apply(Field.Components[i], map);
            if (substituted.Expression is null) return null;
            var value = _evaluator.Evaluate(substituted.Expression);
            if (!value.IsSuccess || value.Value!.Kind == NumericKind.Complex) return null;
            result[i] = value.Value.ToDouble();
            if (!double.IsFinite(result[i])) return null;
        }
        return result;
    }

    public double Speed(IReadOnlyList<double> point)
    {
        var v = Evaluate(point);
        return v is null ? double.NaN : Norm(v);
    }

    internal static double Norm(double[] v)
    {
        var sum = 0.0;
        foreach (var c in v) sum += c * c;
        return Math.Sqrt(sum);
    }

    internal static ImmutableArray<string> VariableNames(int dimension) => dimension == 2 ? [.. Names2] : [.. Names3];
}
