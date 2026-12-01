using System.Numerics;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Graphing;

/// <summary>
/// Two pictures made of many separate curves. <c>conformal(f(z), xmin, xmax, ymin, ymax, n)</c> shows where a complex function sends the lines of a grid in
/// the z plane: n vertical and n horizontal lines are mapped to curves of w = f(z). <c>phaseportrait(vector(f1, f2), xmin, xmax, ymin, ymax, n, T)</c>
/// follows the planar system x' = f1, y' = f2 for time T, forward and backward, from every point of an n by n grid of starting points.
/// </summary>
public static class PortraitVisual2D
{
    public const int MaximumLines = 41;
    public const int MaximumSeeds = 12;
    private const int StepsPerLine = 160;
    private const int StepsPerOrbit = 90;
    private const double Reach = 1e6;
    public const string Shape = "Write it as conformal(f(z), xmin, xmax, ymin, ymax, n) or phaseportrait(vector(f1, f2), xmin, xmax, ymin, ymax, n, T), for example conformal(z^2, -2, 2, -2, 2, 11) or phaseportrait(vector(y, -x), -3, 3, -3, 3, 5, 6).";

    public static bool IsPortrait(string? text)
    {
        var start = text?.TrimStart();
        return start is not null && (start.StartsWith("conformal(", StringComparison.OrdinalIgnoreCase) || start.StartsWith("phaseportrait(", StringComparison.OrdinalIgnoreCase));
    }

    public static OdeCurveResult TryBuild(string text)
    {
        var parsed = new Parsing.MathExpressionParser().Parse(text);
        if (!parsed.IsSuccess || parsed.Expression is not FunctionExpression call) return new(null, Shape, null);
        var phase = call.Name.Equals("phaseportrait", StringComparison.OrdinalIgnoreCase);
        if (call.Arguments.Length != (phase ? 7 : 6)) return new(null, Shape, null);
        var evaluator = new NumericalEvaluator();
        var numbers = new List<double>();
        foreach (var argument in call.Arguments.Skip(1))
        {
            var result = evaluator.Evaluate(argument);
            var value = result.IsSuccess && result.Value!.Kind != NumericKind.Complex ? result.Value.ToDouble() : double.NaN;
            if (!double.IsFinite(value)) return new(null, "The window, the count and the time must be real numbers. " + Shape, null);
            numbers.Add(value);
        }
        var (x0, x1, y0, y1, count) = (numbers[0], numbers[1], numbers[2], numbers[3], numbers[4]);
        if (x1 <= x0 || y1 <= y0) return new(null, "The window needs xmin below xmax and ymin below ymax.", null);
        var limit = phase ? MaximumSeeds : MaximumLines;
        if (count < 2 || count != Math.Floor(count) || count > limit) return new(null, $"The count must be a whole number from 2 to {limit}. " + Shape, null);
        return phase ? Phase(call, x0, x1, y0, y1, (int)count, numbers[5]) : Conformal(call.Arguments[0], x0, x1, y0, y1, (int)count);
    }

    private static OdeCurveResult Conformal(ExpressionNode body, double x0, double x1, double y0, double y1, int n)
    {
        if (!body.TraversePreOrder().OfType<SymbolExpression>().Any(symbol => symbol.Name == "z")) return new(null, "Write the function in terms of z, for example conformal(z^2, -2, 2, -2, 2, 11).", null);
        var evaluator = new NumericalEvaluator();
        var context = new EvaluationContext(EvaluationIntent.Approximate, 15, 2, DomainPreference: EvaluationDomainPreference.ComplexCapable);
        Complex? Map(double x, double y)
        {
            var point = new NumericValueExpression(NumericValue.Complex(new Complex(x, y), Exactness.Approximate));
            var substituted = SubstitutionService.Apply(body, [new("z", point)]);
            if (substituted.Expression is null) return null;
            var result = evaluator.Evaluate(substituted.Expression, context);
            if (!result.IsSuccess) return null;
            var value = result.Value!.Kind == NumericKind.Complex ? result.Value.ComplexValue : new Complex(result.Value.ToDouble(), 0);
            return double.IsFinite(value.Real) && double.IsFinite(value.Imaginary) && value.Magnitude < Reach ? value : null;
        }

        var points = new List<GraphPathSample>();
        var drawn = 0;
        void Line(Func<double, (double X, double Y)> at)
        {
            var broken = true;
            for (var s = 0; s <= StepsPerLine; s++)
            {
                var (x, y) = at((double)s / StepsPerLine);
                if (Map(x, y) is not { } w) { broken = true; continue; }
                points.Add(new(points.Count, new GraphCoordinate(w.Real, w.Imaginary), IsSegmentBreak: broken));
                broken = false;
                drawn++;
            }
        }
        for (var i = 0; i < n; i++)
        {
            var x = x0 + (x1 - x0) * i / (n - 1);
            var y = y0 + (y1 - y0) * i / (n - 1);
            Line(t => (x, y0 + (y1 - y0) * t));
            Line(t => (x0 + (x1 - x0) * t, y));
        }
        return drawn < 2 ? new(null, "The function is undefined across that whole grid.", null)
            : new(points, null, $"Image of {n} vertical and {n} horizontal grid lines under w = f(z). Where the function is undefined or too large, the curve is broken.");
    }

    private static OdeCurveResult Phase(FunctionExpression call, double x0, double x1, double y0, double y1, int n, double time)
    {
        if (call.Arguments[0] is not FunctionExpression { Name: "vector", Arguments.Length: 2 } rates) return new(null, "A phase portrait is for two equations: phaseportrait(vector(f1, f2), ...). " + Shape, null);
        if (time <= 0) return new(null, "The time T must be positive.", null);
        var points = new List<GraphPathSample>();
        var orbits = 0;
        ExpressionNode[] equations = [.. rates.Arguments];
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
            {
                var seed = new[] { x0 + (x1 - x0) * i / (n - 1), y0 + (y1 - y0) * j / (n - 1) };
                foreach (var direction in new[] { 1d, -1d })
                {
                    var solved = OdeTrajectory.BuildFrom(equations, seed, time, StepsPerOrbit, direction);
                    if (solved.Curve is not { } curve || curve.Vertices.Count < 2) continue;
                    var first = true;
                    foreach (var vertex in curve.Vertices)
                    {
                        var (x, y) = (vertex.Position.X, vertex.Position.Y);
                        if (!double.IsFinite(x) || !double.IsFinite(y) || Math.Abs(x) > Reach || Math.Abs(y) > Reach) { first = true; continue; }
                        points.Add(new(points.Count, new GraphCoordinate(x, y), IsSegmentBreak: first));
                        first = false;
                    }
                    orbits++;
                }
            }
        return orbits == 0 ? new(null, "No orbit could be followed from those starting points.", null)
            : new(points, null, $"Phase portrait: {orbits} orbit{(orbits == 1 ? string.Empty : "s")} from a {n} by {n} grid of starting points, followed forward and backward for time {time:0.######}.");
    }
}
