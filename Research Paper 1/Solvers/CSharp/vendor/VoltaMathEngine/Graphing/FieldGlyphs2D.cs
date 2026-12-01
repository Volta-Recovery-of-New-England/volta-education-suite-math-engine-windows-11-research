using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Graphing;

/// <summary>
/// Direction fields drawn as short separate strokes on a grid. <c>slopefield(f(x, y), xmin, xmax, ymin, ymax, n)</c> shows the slope of y' = f(x, y) at
/// each grid point. <c>vectorfield(P(x, y), Q(x, y), xmin, xmax, ymin, ymax, n)</c> shows an arrow for the vector (P, Q) at each grid point, its length
/// in proportion to the strength of the field. Each stroke starts a new segment, so none is joined to its neighbour.
/// </summary>
public static class FieldGlyphs2D
{
    public const int MaximumGrid = 60;
    public const string Shape = "Write it as slopefield(f(x, y), xmin, xmax, ymin, ymax, n) or vectorfield(P(x, y), Q(x, y), xmin, xmax, ymin, ymax, n), for example slopefield(x - y, -5, 5, -5, 5, 20).";

    public static bool IsField(string? text)
    {
        var start = text?.TrimStart();
        return start is not null && (start.StartsWith("slopefield(", StringComparison.OrdinalIgnoreCase) || start.StartsWith("vectorfield(", StringComparison.OrdinalIgnoreCase));
    }

    public static OdeCurveResult TryBuild(string text)
    {
        var parsed = new Parsing.MathExpressionParser().Parse(text);
        if (!parsed.IsSuccess || parsed.Expression is not FunctionExpression call) return new(null, Shape, null);
        var vector = call.Name.Equals("vectorfield", StringComparison.OrdinalIgnoreCase);
        var components = vector ? 2 : 1;
        if (call.Arguments.Length != components + 5) return new(null, Shape, null);
        var evaluator = new NumericalEvaluator();
        var numbers = new List<double>();
        foreach (var argument in call.Arguments.Skip(components))
        {
            var result = evaluator.Evaluate(argument);
            var value = result.IsSuccess && result.Value!.Kind != NumericKind.Complex ? result.Value.ToDouble() : double.NaN;
            if (!double.IsFinite(value)) return new(null, "The window and the grid size must be real numbers. " + Shape, null);
            numbers.Add(value);
        }
        var (x0, x1, y0, y1, count) = (numbers[0], numbers[1], numbers[2], numbers[3], numbers[4]);
        if (x1 <= x0 || y1 <= y0) return new(null, "The window needs xmin below xmax and ymin below ymax.", null);
        if (count < 2 || count != Math.Floor(count) || count > MaximumGrid) return new(null, $"The grid size must be a whole number from 2 to {MaximumGrid}. " + Shape, null);

        var n = (int)count;
        var fields = call.Arguments.Take(components).Select(argument => Field(argument, evaluator)).ToArray();
        var (dx, dy) = ((x1 - x0) / (n - 1), (y1 - y0) / (n - 1));
        var cells = new List<(double X, double Y, double A, double B)>();
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
            {
                var (x, y) = (x0 + i * dx, y0 + j * dy);
                var a = fields[0](x, y);
                var b = vector ? fields[1](x, y) : 0;
                if (double.IsFinite(a) && double.IsFinite(b)) cells.Add((x, y, a, b));
            }
        if (cells.Count == 0) return new(null, "The field is undefined everywhere on that grid.", null);

        var points = new List<GraphPathSample>();
        void Stroke(double ax, double ay, double bx, double by)
        {
            points.Add(new(points.Count, new GraphCoordinate(ax, ay), IsSegmentBreak: true));
            points.Add(new(points.Count, new GraphCoordinate(bx, by)));
        }
        if (!vector)
        {
            foreach (var (x, y, slope, _) in cells)
            {
                // Strokes have the same length in cell units whatever the slope.
                var length = Math.Sqrt(1 + slope * slope);
                var (ux, uy) = (.4 * dx / length, .4 * dy * slope / length);
                Stroke(x - ux, y - uy, x + ux, y + uy);
            }
            return new(points, null, $"Slope field of y' = f(x, y) on a {n} by {n} grid ({cells.Count} stroke{(cells.Count == 1 ? string.Empty : "s")}).");
        }

        var strongest = cells.Max(cell => Math.Sqrt(cell.A * cell.A + cell.B * cell.B));
        if (strongest == 0) return new(null, "The field is zero everywhere on that grid.", null);
        var reach = .9 * Math.Min(dx, dy);
        foreach (var (x, y, p, q) in cells)
        {
            if (p == 0 && q == 0) continue;
            var scale = reach / strongest;
            var (tx, ty) = (x + p * scale, y + q * scale);
            Stroke(x, y, tx, ty);
            var barb = .3 * Math.Sqrt(Math.Pow(tx - x, 2) + Math.Pow(ty - y, 2));
            var angle = Math.Atan2(ty - y, tx - x);
            foreach (var turn in new[] { Math.PI * 5 / 6, -Math.PI * 5 / 6 })
                Stroke(tx, ty, tx + barb * Math.Cos(angle + turn), ty + barb * Math.Sin(angle + turn));
        }
        return new(points, null, $"Vector field (P, Q) on a {n} by {n} grid; the longest arrow stands for a strength of {strongest:0.######}.");
    }

    private static Func<double, double, double> Field(ExpressionNode body, NumericalEvaluator evaluator)
    {
        var compiled = Graph3DFastEvaluator.Compile(body, "x", "y");
        return (x, y) =>
        {
            if (compiled is not null && compiled([x, y]) is var fast && double.IsFinite(fast)) return fast;
            var substituted = SubstitutionService.Apply(body, [new("x", OdeTrajectory.Number(x)), new("y", OdeTrajectory.Number(y))]);
            if (substituted.Expression is null) return double.NaN;
            var value = evaluator.Evaluate(substituted.Expression);
            return value.IsSuccess && value.Value!.Kind != NumericKind.Complex ? value.Value.ToDouble() : double.NaN;
        };
    }
}
