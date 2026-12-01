using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Graphing;

/// <summary>
/// A real function of two variables painted over the plane as a colour map. <c>heatmap(g(x, y))</c> or <c>heatmap(g(x, y), xmin, xmax, ymin, ymax)</c>, where g is an
/// ordinary expression, a derived surface such as gradlength(f(x, y)), eigensurface([[2, 1], [1, 3]]) or laplacemag(exp(-t)*sin(2*t)), or a matrix product that
/// reads as a quadratic form. Dark is low and bright is high, with the range taken from the values in view.
/// </summary>
public static class HeatMap2D
{
    public const string Shape = "Write it as heatmap(g(x, y)) or heatmap(g(x, y), xmin, xmax, ymin, ymax), for example heatmap(sin(x)*cos(y)) or heatmap(gradlength(x^2+y^2)).";
    private const int FallbackGrid = 80;
    private static readonly DomainColoring2D.GraphWindow DefaultWindow = new(-3, 3, -3, 3);

    public static bool IsHeatMap(string? text) => text is not null && text.TrimStart().StartsWith("heatmap(", StringComparison.OrdinalIgnoreCase);

    /// <summary>The expression in x and y to paint and the window, or an error.</summary>
    public static (ExpressionNode? Body, DomainColoring2D.GraphWindow Window, string? Error) Parse(string text)
    {
        var parsed = new Parsing.MathExpressionParser().Parse(text);
        if (!parsed.IsSuccess || parsed.Expression is not FunctionExpression { Arguments.Length: 1 or 5 } call) return (null, default, Shape);
        var window = DefaultWindow;
        if (call.Arguments.Length == 5)
        {
            var evaluator = new NumericalEvaluator();
            var numbers = new double[4];
            for (var i = 0; i < 4; i++)
            {
                var result = evaluator.Evaluate(call.Arguments[i + 1]);
                numbers[i] = result.IsSuccess && result.Value!.Kind != NumericKind.Complex ? result.Value.ToDouble() : double.NaN;
                if (!double.IsFinite(numbers[i])) return (null, default, "The window must be four real numbers. " + Shape);
            }
            if (numbers[1] <= numbers[0] || numbers[3] <= numbers[2]) return (null, default, "The window needs xmin below xmax and ymin below ymax.");
            window = new(numbers[0], numbers[1], numbers[2], numbers[3]);
        }

        var inner = call.Arguments[0];
        if (inner is FunctionExpression { Name: var name } && DerivedSurface.IsDerived(name + "("))
        {
            var derived = DerivedSurface.TryBuild(ExpressionSourceSerializer.Serialize(inner));
            if (derived.Source is null) return (null, default, derived.Error ?? Shape);
            var reparsed = new Parsing.MathExpressionParser().Parse(derived.Source);
            return reparsed.IsSuccess && reparsed.Expression is not null ? (reparsed.Expression, call.Arguments.Length == 5 ? window : FromDomain(derived.Domain, window), null) : (null, default, Shape);
        }
        if (MatrixSurface.TryRewrite(inner) is { } quadratic)
        {
            var reparsed = new Parsing.MathExpressionParser().Parse(quadratic);
            if (reparsed.IsSuccess && reparsed.Expression is not null) return (reparsed.Expression, window, null);
        }
        var symbols = inner.TraversePreOrder().OfType<SymbolExpression>().Select(symbol => symbol.Name).ToHashSet();
        return symbols.Contains("x") || symbols.Contains("y")
            ? (inner, window, null)
            : (null, default, "Write the function in terms of x and y. " + Shape);
    }

    private static DomainColoring2D.GraphWindow FromDomain(double[]? domain, DomainColoring2D.GraphWindow fallback)
        => domain is { Length: 4 } ? new(domain[0], domain[1], domain[2], domain[3]) : fallback;

    public static OdeCurveResult TryBuild(string text)
    {
        var (body, window, error) = Parse(text);
        if (body is null) return new(null, error, null);
        GraphCoordinate[] corners = [new(window.XMin, window.YMin), new(window.XMax, window.YMin), new(window.XMax, window.YMax), new(window.XMin, window.YMax), new(window.XMin, window.YMin)];
        var frame = corners.Select((corner, index) => new GraphPathSample(index, corner, IsSegmentBreak: index == 0)).ToArray();
        return new(frame, null, "Colour map: dark is low and bright is high, scaled to the values in view.");
    }

    /// <summary>BGRA pixels (alpha 255) over the viewport, row by row from the top; null when the source cannot be painted.</summary>
    public static byte[]? Render(string text, GraphViewport viewport, int width, int height)
    {
        if (width < 1 || height < 1) return null;
        var (body, _, error) = Parse(text);
        if (body is null || error is not null) return null;
        var compiled = Graph3DFastEvaluator.Compile(body, "x", "y");
        var evaluator = new NumericalEvaluator();
        double ValueAt(double x, double y)
        {
            if (compiled is not null && compiled([x, y]) is var fast && double.IsFinite(fast)) return fast;
            var substituted = SubstitutionService.Apply(body, [new("x", OdeTrajectory.Number(x)), new("y", OdeTrajectory.Number(y))]);
            if (substituted.Expression is null) return double.NaN;
            var result = evaluator.Evaluate(substituted.Expression);
            return result.IsSuccess ? (result.Value!.Kind == NumericKind.Complex ? result.Value.ComplexValue.Magnitude : result.Value.ToDouble()) : double.NaN;
        }

        var coarse = compiled is null;
        var stepX = coarse ? Math.Max(1, (int)Math.Ceiling(width / (double)FallbackGrid)) : 1;
        var stepY = coarse ? Math.Max(1, (int)Math.Ceiling(height / (double)FallbackGrid)) : 1;
        var columns = (width + stepX - 1) / stepX;
        var rows = (height + stepY - 1) / stepY;
        var values = new double[rows * columns];
        var finite = new List<double>(values.Length);
        for (var r = 0; r < rows; r++)
            for (var c = 0; c < columns; c++)
            {
                var x = viewport.MinimumX + (c * stepX + .5) / width * (viewport.MaximumX - viewport.MinimumX);
                var y = viewport.MaximumY - (r * stepY + .5) / height * (viewport.MaximumY - viewport.MinimumY);
                var value = ValueAt(x, y);
                values[r * columns + c] = value;
                if (double.IsFinite(value)) finite.Add(value);
            }
        if (finite.Count == 0) return null;
        // The range ignores the extreme 1% at each end, so one spike does not wash out the rest of the picture.
        finite.Sort();
        var low = finite[(int)(finite.Count * .01)];
        var high = finite[Math.Min(finite.Count - 1, (int)(finite.Count * .99))];
        if (high - low < 1e-12) high = low + 1;

        var pixels = new byte[width * height * 4];
        for (var row = 0; row < height; row++)
            for (var column = 0; column < width; column++)
            {
                var value = values[Math.Min(rows - 1, row / stepY) * columns + Math.Min(columns - 1, column / stepX)];
                var (b, g, rd) = Colour(value, low, high);
                var offset = (row * width + column) * 4;
                pixels[offset] = b; pixels[offset + 1] = g; pixels[offset + 2] = rd; pixels[offset + 3] = 255;
            }
        return pixels;
    }

    /// <summary>A dark blue to magenta to yellow ramp; undefined values are grey.</summary>
    public static (byte B, byte G, byte R) Colour(double value, double low, double high)
    {
        if (!double.IsFinite(value)) return (64, 64, 64);
        var t = Math.Clamp((value - low) / (high - low), 0, 1);
        (double R, double G, double B)[] stops = [(.05, .03, .30), (.45, .05, .55), (.90, .25, .35), (1, .85, .25)];
        var scaled = t * (stops.Length - 1);
        var index = Math.Min(stops.Length - 2, (int)Math.Floor(scaled));
        var f = scaled - index;
        byte Mix(double a, double b) => (byte)Math.Round((a + (b - a) * f) * 255);
        return (Mix(stops[index].B, stops[index + 1].B), Mix(stops[index].G, stops[index + 1].G), Mix(stops[index].R, stops[index + 1].R));
    }
}
