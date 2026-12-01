using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Graphing;

/// <summary>
/// Draws a shape and reports how much it encloses, the same way riemann and trapezoid report an area. The shape is named inside area():
/// <c>circle(cx, cy, r)</c>, <c>ellipse(cx, cy, a, b)</c>, <c>rectangle(x, y, w, h)</c>, <c>triangle(x1, y1, x2, y2, x3, y3)</c>,
/// <c>polygon(x1, y1, x2, y2, ...)</c>, <c>regularpolygon(cx, cy, r, sides)</c>, or <c>between(f(x), g(x), a, b)</c> for the region
/// enclosed by two curves. The note gives the area and, where it has a length, the perimeter.
/// </summary>
public static class ShapeVisual2D
{
    public const int CircleSegments = 360;
    public const int CurveSegments = 400;
    public const string Shape = "Write it as area(circle(cx, cy, r)), area(ellipse(cx, cy, a, b)), area(rectangle(x, y, w, h)), area(triangle(x1, y1, x2, y2, x3, y3)), area(polygon(x1, y1, x2, y2, ...)), area(regularpolygon(cx, cy, r, sides)) or area(between(f(x), g(x), a, b)).";

    public static bool IsShape(string? text) => text?.TrimStart().StartsWith("area(", StringComparison.OrdinalIgnoreCase) == true;

    public static OdeCurveResult TryBuild(string text)
    {
        var parsed = new Parsing.MathExpressionParser().Parse(text);
        if (!parsed.IsSuccess || parsed.Expression is not FunctionExpression { Name: var outer, Arguments.Length: 1 } wrapper || !outer.Equals("area", StringComparison.OrdinalIgnoreCase)
            || wrapper.Arguments[0] is not FunctionExpression shape) return new(null, Shape, null);
        var name = shape.Name.ToLowerInvariant();
        if (name == "between") return Between(shape);

        var evaluator = new NumericalEvaluator();
        var v = new List<double>();
        foreach (var argument in shape.Arguments)
        {
            var result = evaluator.Evaluate(argument);
            var value = result.IsSuccess && result.Value!.Kind != NumericKind.Complex ? result.Value.ToDouble() : double.NaN;
            if (!double.IsFinite(value)) return new(null, "Every number in a shape must be a real number. " + Shape, null);
            v.Add(value);
        }

        switch (name)
        {
            case "circle" when v.Count == 3:
                return v[2] > 0 ? Round(v[0], v[1], v[2], v[2], Math.PI * v[2] * v[2], 2 * Math.PI * v[2], "circle") : new(null, "A circle needs a positive radius.", null);
            case "ellipse" when v.Count == 4:
                return v[2] > 0 && v[3] > 0 ? Round(v[0], v[1], v[2], v[3], Math.PI * v[2] * v[3], EllipsePerimeter(v[2], v[3]), "ellipse") : new(null, "An ellipse needs two positive semi-axes.", null);
            case "rectangle" when v.Count == 4:
                return v[2] != 0 && v[3] != 0 ? Polygon([(v[0], v[1]), (v[0] + v[2], v[1]), (v[0] + v[2], v[1] + v[3]), (v[0], v[1] + v[3])], "rectangle") : new(null, "A rectangle needs a width and height that are not zero.", null);
            case "triangle" when v.Count == 6:
                return Polygon([(v[0], v[1]), (v[2], v[3]), (v[4], v[5])], "triangle");
            case "polygon" when v.Count >= 6 && v.Count % 2 == 0:
                return Polygon(Enumerable.Range(0, v.Count / 2).Select(i => (v[2 * i], v[2 * i + 1])).ToArray(), "polygon");
            case "regularpolygon" when v.Count == 4:
                if (v[2] <= 0 || v[3] < 3 || v[3] != Math.Floor(v[3]) || v[3] > 1000) return new(null, "A regular polygon needs a positive radius and a whole number of sides from 3 to 1000.", null);
                var sides = (int)v[3];
                return Polygon(Enumerable.Range(0, sides).Select(i => (v[0] + v[2] * Math.Cos(2 * Math.PI * i / sides + Math.PI / 2), v[1] + v[2] * Math.Sin(2 * Math.PI * i / sides + Math.PI / 2))).ToArray(), $"regular {sides}-gon");
            default:
                return new(null, Shape, null);
        }
    }

    private static OdeCurveResult Round(double cx, double cy, double a, double b, double area, double perimeter, string label)
    {
        var points = Enumerable.Range(0, CircleSegments + 1).Select(i =>
        {
            var angle = 2 * Math.PI * (i % CircleSegments) / CircleSegments;
            return new GraphPathSample(i, new GraphCoordinate(cx + a * Math.Cos(angle), cy + b * Math.Sin(angle)));
        }).ToArray();
        return new(points, null, $"The {label} encloses an area of {area:0.########} and has a {(label == "circle" ? "circumference" : "perimeter")} of {perimeter:0.########}.");
    }

    /// <summary>Ramanujan's second approximation, accurate far beyond display precision for any ellipse.</summary>
    private static double EllipsePerimeter(double a, double b)
    {
        var h = Math.Pow(a - b, 2) / Math.Pow(a + b, 2);
        return Math.PI * (a + b) * (1 + 3 * h / (10 + Math.Sqrt(4 - 3 * h)));
    }

    private static OdeCurveResult Polygon((double X, double Y)[] corners, string label)
    {
        var count = corners.Length;
        double twice = 0, perimeter = 0;
        for (var i = 0; i < count; i++)
        {
            var (x1, y1) = corners[i];
            var (x2, y2) = corners[(i + 1) % count];
            twice += x1 * y2 - x2 * y1;
            perimeter += Math.Sqrt((x2 - x1) * (x2 - x1) + (y2 - y1) * (y2 - y1));
        }
        if (Math.Abs(twice) < 1e-12 * Math.Max(1, perimeter * perimeter)) return new(null, $"Those corners lie on one line, so the {label} encloses no area.", null);
        for (var i = 0; i < count; i++)
            for (var j = i + 2; j < count; j++)
                if (!(i == 0 && j == count - 1) && Crosses(corners[i], corners[i + 1], corners[j], corners[(j + 1) % count]))
                    return new(null, $"Two sides of that {label} cross each other, so it has no single area. List the corners in order around the outline.", null);
        var points = Enumerable.Range(0, count + 1).Select(i => new GraphPathSample(i, new GraphCoordinate(corners[i % count].X, corners[i % count].Y))).ToArray();
        return new(points, null, $"The {label} encloses an area of {Math.Abs(twice) / 2:0.########} and has a perimeter of {perimeter:0.########}.");
    }

    private static bool Crosses((double X, double Y) p1, (double X, double Y) p2, (double X, double Y) p3, (double X, double Y) p4)
    {
        static double Side((double X, double Y) a, (double X, double Y) b, (double X, double Y) c) => (b.X - a.X) * (c.Y - a.Y) - (b.Y - a.Y) * (c.X - a.X);
        return Side(p1, p2, p3) * Side(p1, p2, p4) < 0 && Side(p3, p4, p1) * Side(p3, p4, p2) < 0;
    }

    private static OdeCurveResult Between(FunctionExpression shape)
    {
        if (shape.Arguments.Length != 4) return new(null, Shape, null);
        var evaluator = new NumericalEvaluator();
        var limits = new List<double>();
        foreach (var argument in shape.Arguments.Skip(2))
        {
            var result = evaluator.Evaluate(argument);
            var value = result.IsSuccess && result.Value!.Kind != NumericKind.Complex ? result.Value.ToDouble() : double.NaN;
            if (!double.IsFinite(value)) return new(null, "The limits must be real numbers. " + Shape, null);
            limits.Add(value);
        }
        var (a, b) = (limits[0], limits[1]);
        if (a == b) return new(null, "The two limits must differ.", null);
        var f = Curve(shape.Arguments[0], evaluator);
        var g = Curve(shape.Arguments[1], evaluator);
        var upper = new List<GraphCoordinate>();
        var lower = new List<GraphCoordinate>();
        for (var i = 0; i <= CurveSegments; i++)
        {
            var x = a + (b - a) * i / CurveSegments;
            var (fy, gy) = (f(x), g(x));
            if (!double.IsFinite(fy) || !double.IsFinite(gy)) return new(null, $"The curves are not defined at x = {x:0.######}.", null);
            upper.Add(new(x, fy));
            lower.Add(new(x, gy));
        }
        double area = 0;
        const int Panels = 2000;
        for (var i = 0; i < Panels; i++)
        {
            var left = a + (b - a) * i / Panels;
            var right = a + (b - a) * (i + 1) / Panels;
            var middle = (left + right) / 2;
            double Gap(double x) => Math.Abs(f(x) - g(x));
            area += (right - left) / 6 * (Gap(left) + 4 * Gap(middle) + Gap(right));
        }
        if (!double.IsFinite(area)) return new(null, "The area between the curves could not be found.", null);
        var outline = upper.Concat(Enumerable.Reverse(lower)).Append(upper[0]).Select((point, i) => new GraphPathSample(i, point)).ToArray();
        return new(outline, null, $"The region between the curves from x = {Math.Min(a, b):0.######} to {Math.Max(a, b):0.######} has an area of {Math.Abs(area):0.########}.");
    }

    private static Func<double, double> Curve(ExpressionNode body, NumericalEvaluator evaluator)
    {
        var compiled = Graph3DFastEvaluator.Compile(body, "x");
        return x =>
        {
            if (compiled is not null && compiled([x]) is var fast && double.IsFinite(fast)) return fast;
            var substituted = SubstitutionService.Apply(body, [new("x", OdeTrajectory.Number(x))]);
            if (substituted.Expression is null) return double.NaN;
            var value = evaluator.Evaluate(substituted.Expression);
            return value.IsSuccess && value.Value!.Kind != NumericKind.Complex ? value.Value.ToDouble() : double.NaN;
        };
    }
}
