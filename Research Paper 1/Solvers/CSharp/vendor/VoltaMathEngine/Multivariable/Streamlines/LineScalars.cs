using System.Collections.Immutable;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Multivariable.Streamlines;

public enum LineScalarKind { Magnitude, Divergence, Curl }

/// <summary>
/// A scalar at every point of a line with its range. For the curl of a planar field the value is the scalar curl ∂v/∂x − ∂u/∂y (the z component); in
/// space it is the magnitude of the curl vector, and the vectors are kept. The normalized values map the range to [0, 1]; a constant scalar has a
/// zero range and is normalized to 0 everywhere instead of dividing by zero. Choosing colours is the plotting layer's work.
/// </summary>
public sealed record LineScalarResult(
    LineScalarKind Kind,
    ImmutableArray<double> Values,
    double Minimum,
    double Maximum,
    ImmutableArray<double> Normalized,
    ImmutableArray<double[]> CurlVectors,
    string Status,
    string Method,
    double? DifferenceStep,
    string? Note);

/// <summary>
/// Scalars along a line, evaluated from the field and never from differences of the plotted polyline. Divergence and curl come from the symbolic
/// derivatives of the field (status exact: exact derivatives, evaluated in floating point); where the field cannot be differentiated symbolically,
/// central differences of the field with a stated step are used instead (status numerical).
/// </summary>
public static class LineScalars
{
    public static LineScalarResult Evaluate(StreamField field, FieldLine line, LineScalarKind kind)
    {
        var points = line.Points;
        var values = new double[points.Length];
        var vectors = ImmutableArray<double[]>.Empty;
        var status = StreamlineStatus.Exact;
        var method = "the field's components";
        double? step = null;
        switch (kind)
        {
            case LineScalarKind.Magnitude:
                for (var i = 0; i < values.Length; i++) values[i] = field.Speed(points[i]);
                method = "|v| from the field's components";
                break;
            case LineScalarKind.Divergence:
            {
                var symbolic = Derivatives.Divergence(field);
                if (symbolic is not null)
                {
                    for (var i = 0; i < values.Length; i++) values[i] = symbolic(points[i]);
                    method = "the symbolic divergence of the field";
                }
                else
                {
                    status = StreamlineStatus.Numerical;
                    step = Derivatives.Step;
                    for (var i = 0; i < values.Length; i++) values[i] = Derivatives.NumericalDivergence(field, points[i]);
                    method = "central differences of the field";
                }
                break;
            }
            default:
            {
                var symbolic = Derivatives.Curl(field);
                var builder = ImmutableArray.CreateBuilder<double[]>();
                for (var i = 0; i < values.Length; i++)
                {
                    double[] c;
                    if (symbolic is not null) c = [.. symbolic.Select(f => f(points[i]))];
                    else { c = Derivatives.NumericalCurl(field, points[i]); status = StreamlineStatus.Numerical; step = Derivatives.Step; }
                    values[i] = c.Length == 1 ? c[0] : StreamField.Norm(c);
                    builder.Add(c);
                }
                vectors = field.Dimension == 3 ? builder.ToImmutable() : [];
                method = symbolic is not null
                    ? field.Dimension == 2 ? "the symbolic scalar curl ∂v/∂x − ∂u/∂y" : "the magnitude of the symbolic curl"
                    : field.Dimension == 2 ? "central differences for ∂v/∂x − ∂u/∂y" : "central differences for the curl";
                break;
            }
        }
        var finite = values.Where(double.IsFinite).ToArray();
        if (finite.Length == 0)
            return new(kind, [.. values], double.NaN, double.NaN, [.. values.Select(static _ => double.NaN)], vectors, StreamlineStatus.Unverified, method, step, "The scalar is not finite anywhere on the line.");
        var min = finite.Min();
        var max = finite.Max();
        var range = max - min;
        var flat = !(range > 1e-14 * Math.Max(1, Math.Max(Math.Abs(min), Math.Abs(max))));
        var normalized = values.Select(v => !double.IsFinite(v) ? double.NaN : flat ? 0 : (v - min) / range).ToArray();
        var note = flat ? "The scalar is constant on the line; its range is zero, so every normalized value is 0." : null;
        if (kind == LineScalarKind.Magnitude && min < line.Rules.SpeedThreshold) note = (note is null ? "" : note + " ") + "The speed reaches the stop threshold, where the line meets an equilibrium.";
        return new(kind, [.. values], min, max, [.. normalized], vectors, status, method, step, note);
    }

    /// <summary>Compiled symbolic divergence and curl of a field, and the finite-difference fallback.</summary>
    internal static class Derivatives
    {
        internal const double Step = 1e-5;

        internal static Func<double[], double>? Divergence(StreamField field)
        {
            var result = new VectorFieldOperator().Divergence(field.Field);
            return result.Expression is { } e && DoubleFunction.TryCompileN(e, field.Field.Variables, out var f) ? f : null;
        }

        /// <summary>One function for a planar field (the scalar curl), three for a spatial field.</summary>
        internal static Func<double[], double>[]? Curl(StreamField field)
        {
            var result = new VectorFieldOperator().Curl(field.Field);
            IReadOnlyList<ExpressionNode>? parts = result.Kind switch
            {
                CurlKind.Scalar2D when result.Scalar is { } s => [s],
                CurlKind.Vector3 when result.Vector is { } v => [.. v.Components],
                _ => null,
            };
            if (parts is null || result.Status != CalculusStatus.Exact) return null;
            var compiled = new Func<double[], double>[parts.Count];
            for (var i = 0; i < compiled.Length; i++) if (!DoubleFunction.TryCompileN(parts[i], field.Field.Variables, out compiled[i])) return null;
            return compiled;
        }

        private static double Partial(StreamField field, double[] p, int component, int variable)
        {
            var h = Step * Math.Max(1, Math.Abs(p[variable]));
            var plus = (double[])p.Clone(); plus[variable] += h;
            var minus = (double[])p.Clone(); minus[variable] -= h;
            var a = field.Evaluate(plus);
            var b = field.Evaluate(minus);
            return a is null || b is null ? double.NaN : (a[component] - b[component]) / (2 * h);
        }

        internal static double NumericalDivergence(StreamField field, double[] p)
        {
            var sum = 0.0;
            for (var i = 0; i < field.Dimension; i++) sum += Partial(field, p, i, i);
            return sum;
        }

        internal static double[] NumericalCurl(StreamField field, double[] p)
            => field.Dimension == 2
                ? [Partial(field, p, 1, 0) - Partial(field, p, 0, 1)]
                : [Partial(field, p, 2, 1) - Partial(field, p, 1, 2), Partial(field, p, 0, 2) - Partial(field, p, 2, 0), Partial(field, p, 1, 0) - Partial(field, p, 0, 1)];
    }
}
