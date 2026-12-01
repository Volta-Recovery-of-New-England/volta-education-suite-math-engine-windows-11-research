using System.Numerics;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Graphing;

/// <summary>
/// A complex function painted over the plane. <c>domaincolor(f(z))</c> or <c>domaincolor(f(z), xmin, xmax, ymin, ymax)</c> colours every point z = x + i y by
/// the value w = f(z): the hue is the argument of w, and the brightness cycles with each doubling of the modulus, so zeros show as dark points where every hue
/// meets and poles as bright points. The picture is a raster the graph surface paints under the curves; this class works out the pixels.
/// </summary>
public static class DomainColoring2D
{
    public const string Shape = "Write it as domaincolor(f(z)) or domaincolor(f(z), xmin, xmax, ymin, ymax), for example domaincolor((z^2-1)/(z^2+1)).";
    private const int FallbackGrid = 80;
    private static readonly GraphWindow DefaultWindow = new(-3, 3, -3, 3);

    public readonly record struct GraphWindow(double XMin, double XMax, double YMin, double YMax);

    public static bool IsDomainColor(string? text) => text is not null && text.TrimStart().StartsWith("domaincolor(", StringComparison.OrdinalIgnoreCase);

    /// <summary>The body and window of a domaincolor call, or an error message.</summary>
    public static (ExpressionNode? Body, GraphWindow Window, string? Error) Parse(string text)
    {
        var parsed = new Parsing.MathExpressionParser().Parse(text);
        if (!parsed.IsSuccess || parsed.Expression is not FunctionExpression { Arguments.Length: 1 or 5 } call) return (null, default, Shape);
        if (!call.Arguments[0].TraversePreOrder().OfType<SymbolExpression>().Any(symbol => symbol.Name == "z")) return (null, default, "Write the function in terms of z. " + Shape);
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
        return (call.Arguments[0], window, null);
    }

    /// <summary>The frame of the window as a path, so the graph can fit its view to the picture; the colours themselves come from <see cref="Render"/>.</summary>
    public static OdeCurveResult TryBuild(string text)
    {
        var (body, window, error) = Parse(text);
        if (body is null) return new(null, error, null);
        GraphCoordinate[] corners = [new(window.XMin, window.YMin), new(window.XMax, window.YMin), new(window.XMax, window.YMax), new(window.XMin, window.YMax), new(window.XMin, window.YMin)];
        var frame = corners.Select((corner, index) => new GraphPathSample(index, corner, IsSegmentBreak: index == 0)).ToArray();
        return new(frame, null, "Domain colouring: the hue is the argument of f(z) and the brightness cycles with its size. Zeros are dark points where every hue meets; poles are bright points.");
    }

    /// <summary>BGRA pixels (alpha 255) of the picture over the viewport, row by row from the top; null when the source cannot be coloured.</summary>
    public static byte[]? Render(string text, GraphViewport viewport, int width, int height)
    {
        if (width < 1 || height < 1) return null;
        var (body, _, error) = Parse(text);
        if (body is null || error is not null) return null;
        var point = new BinaryExpression("+", new SymbolExpression("x"), new BinaryExpression("*", new SymbolExpression("i"), new SymbolExpression("y")));
        var rewritten = SubstitutionService.Apply(body, [new("z", point)]).Expression;
        var compiled = rewritten is null ? null : Graph3DFastEvaluator.CompileComplex(rewritten, "x", "y");
        Func<double, double, Complex?> valueAt;
        if (compiled is not null)
            valueAt = (x, y) =>
            {
                var value = compiled([x, y]);
                return double.IsNaN(value.Real) || double.IsNaN(value.Imaginary) ? null : value;
            };
        else valueAt = Slow(body);

        var pixels = new byte[width * height * 4];
        var coarse = compiled is null;
        var stepX = coarse ? Math.Max(1, (int)Math.Ceiling(width / (double)FallbackGrid)) : 1;
        var stepY = coarse ? Math.Max(1, (int)Math.Ceiling(height / (double)FallbackGrid)) : 1;
        for (var row = 0; row < height; row += stepY)
            for (var column = 0; column < width; column += stepX)
            {
                var x = viewport.MinimumX + (column + .5) / width * (viewport.MaximumX - viewport.MinimumX);
                var y = viewport.MaximumY - (row + .5) / height * (viewport.MaximumY - viewport.MinimumY);
                var (b, g, r) = Colour(valueAt(x, y));
                for (var dy = 0; dy < stepY && row + dy < height; dy++)
                    for (var dx = 0; dx < stepX && column + dx < width; dx++)
                    {
                        var offset = ((row + dy) * width + column + dx) * 4;
                        pixels[offset] = b; pixels[offset + 1] = g; pixels[offset + 2] = r; pixels[offset + 3] = 255;
                    }
            }
        return pixels;
    }

    private static Func<double, double, Complex?> Slow(ExpressionNode body)
    {
        var evaluator = new NumericalEvaluator();
        var context = new EvaluationContext(EvaluationIntent.Approximate, 15, 2, DomainPreference: EvaluationDomainPreference.ComplexCapable);
        return (x, y) =>
        {
            var point = new NumericValueExpression(NumericValue.Complex(new Complex(x, y), Exactness.Approximate));
            var substituted = SubstitutionService.Apply(body, [new("z", point)]);
            if (substituted.Expression is null) return null;
            var result = evaluator.Evaluate(substituted.Expression, context);
            if (!result.IsSuccess) return null;
            var value = result.Value!.Kind == NumericKind.Complex ? result.Value.ComplexValue : new Complex(result.Value.ToDouble(), 0);
            return double.IsFinite(value.Real) && double.IsFinite(value.Imaginary) ? value : null;
        };
    }

    /// <summary>The colour of one value: undefined points are a neutral grey, poles white, zeros black.</summary>
    public static (byte B, byte G, byte R) Colour(Complex? value)
    {
        if (value is not { } w) return (64, 64, 64);
        var modulus = w.Magnitude;
        if (double.IsInfinity(modulus)) return (255, 255, 255);
        if (modulus == 0) return (0, 0, 0);
        var hue = (Math.Atan2(w.Imaginary, w.Real) / (2 * Math.PI) + 1) % 1;
        var cycle = Math.Log2(modulus);
        var shade = cycle - Math.Floor(cycle);
        var brightness = .45 + .55 * shade;
        var saturation = .55 + .45 * (1 - shade);
        return FromHsv(hue, saturation, brightness);
    }

    private static (byte B, byte G, byte R) FromHsv(double hue, double saturation, double value)
    {
        var sector = hue * 6;
        var index = (int)Math.Floor(sector) % 6;
        var fraction = sector - Math.Floor(sector);
        double p = value * (1 - saturation), q = value * (1 - fraction * saturation), t = value * (1 - (1 - fraction) * saturation);
        var (r, g, b) = index switch { 0 => (value, t, p), 1 => (q, value, p), 2 => (p, value, t), 3 => (p, q, value), 4 => (t, p, value), _ => (value, p, q) };
        return ((byte)Math.Round(b * 255), (byte)Math.Round(g * 255), (byte)Math.Round(r * 255));
    }
}
