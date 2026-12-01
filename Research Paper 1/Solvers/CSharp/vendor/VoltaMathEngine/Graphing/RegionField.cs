using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Parsing;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Graphing;

/// <summary>
/// A region condition compiled once into a margin function over (x, y): positive inside, negative outside, zero on the boundary.
/// A comparison contributes the signed gap between its sides, "and" the smaller margin, "or" the larger, "not" the negation.
/// Compilation fails (returns null) for anything it cannot evaluate faithfully, and the caller then keeps the slow path.
/// </summary>
internal sealed class RegionField
{
    private readonly Func<double, double, double> _margin;

    private RegionField(Func<double, double, double> margin, bool strict) { _margin = margin; IsStrict = strict; }

    /// <summary>True when every comparison is strict, so the boundary itself is excluded and is drawn dashed.</summary>
    public bool IsStrict { get; }

    public double Margin(double x, double y) => _margin(x, y);

    public static RegionField? TryCreate(GraphRegion region)
    {
        if (region.Context is { AngleUnit: not AngleUnit.Radians }) return null;
        var parsed = new MathExpressionParser().Parse(region.Condition);
        if (parsed.Expression is not { } expression) return null;
        var strict = true;
        var margin = CompileRelation(expression, region.Symbols, ref strict);
        return margin is null ? null : new RegionField(margin, strict);
    }

    private static Func<double, double, double>? CompileRelation(ExpressionNode node, SymbolTable? symbols, ref bool strict)
    {
        switch (node)
        {
            case BinaryExpression { Operator: "<" or "<=" or ">" or ">=" } comparison:
            {
                var left = CompileValue(comparison.Left, symbols);
                var right = CompileValue(comparison.Right, symbols);
                if (left is null || right is null) return null;
                if (comparison.Operator is "<=" or ">=") strict = false;
                return comparison.Operator is "<" or "<="
                    ? (x, y) => right(x, y) - left(x, y)
                    : (x, y) => left(x, y) - right(x, y);
            }
            case BinaryExpression { Operator: "and" or "&&" or "or" or "||" } logical:
            {
                var left = CompileRelation(logical.Left, symbols, ref strict);
                var right = CompileRelation(logical.Right, symbols, ref strict);
                if (left is null || right is null) return null;
                return logical.Operator is "and" or "&&"
                    ? (x, y) => Math.Min(left(x, y), right(x, y))
                    : (x, y) => Math.Max(left(x, y), right(x, y));
            }
            case UnaryExpression { Operator: "!" or "not" } negation:
            {
                var inner = CompileRelation(negation.Operand, symbols, ref strict);
                return inner is null ? null : (x, y) => -inner(x, y);
            }
            default:
                return null;
        }
    }

    private static Func<double, double, double>? CompileValue(ExpressionNode node, SymbolTable? symbols)
    {
        switch (node)
        {
            case LiteralExpression { LiteralKind: LiteralKind.Integer or LiteralKind.Decimal } literal
                when double.TryParse(literal.Value, System.Globalization.NumberStyles.Float, System.Globalization.CultureInfo.InvariantCulture, out var number):
                return (_, _) => number;
            case NumericValueExpression { Value.Kind: not NumericKind.Complex } numeric:
            {
                var value = numeric.Value.ToDouble();
                return (_, _) => value;
            }
            case SymbolExpression { Name: "x" }: return (x, _) => x;
            case SymbolExpression { Name: "y" }: return (_, y) => y;
            case NamedConstantExpression { ConstantName: var constant } when constant.Equals("pi", StringComparison.OrdinalIgnoreCase): return (_, _) => Math.PI;
            case NamedConstantExpression { ConstantName: var constant } when constant.Equals("e", StringComparison.OrdinalIgnoreCase): return (_, _) => Math.E;
            case SymbolExpression { Name: "pi" }: return (_, _) => Math.PI;
            case SymbolExpression { Name: "e" } when symbols?.TryResolve("e", out _) != true: return (_, _) => Math.E;
            case SymbolExpression symbol when symbols is not null && symbols.TryResolve(symbol.Name, out var entry) && entry?.Value is { Kind: not NumericKind.Complex } stored:
            {
                var value = stored.ToDouble();
                return (_, _) => value;
            }
            case UnaryExpression { Operator: "-" } negation:
            {
                var inner = CompileValue(negation.Operand, symbols);
                return inner is null ? null : (x, y) => -inner(x, y);
            }
            case BinaryExpression { Operator: "+" or "-" or "*" or "/" or "^" } binary:
            {
                var left = CompileValue(binary.Left, symbols);
                var right = CompileValue(binary.Right, symbols);
                if (left is null || right is null) return null;
                return binary.Operator switch
                {
                    "+" => (x, y) => left(x, y) + right(x, y),
                    "-" => (x, y) => left(x, y) - right(x, y),
                    "*" => (x, y) => left(x, y) * right(x, y),
                    "/" => (x, y) => left(x, y) / right(x, y),
                    _ => (x, y) => Math.Pow(left(x, y), right(x, y))
                };
            }
            case FunctionExpression { Arguments.Length: 1 } function:
            {
                var argument = CompileValue(function.Arguments[0], symbols);
                if (argument is null) return null;
                Func<double, double>? apply = function.Name.ToLowerInvariant() switch
                {
                    "abs" => Math.Abs,
                    "sqrt" => Math.Sqrt,
                    "sin" => Math.Sin,
                    "cos" => Math.Cos,
                    "tan" => Math.Tan,
                    "exp" => Math.Exp,
                    "ln" => Math.Log,
                    "log" => Math.Log10,
                    _ => null
                };
                return apply is null ? null : (x, y) => apply(argument(x, y));
            }
            default:
                return null;
        }
    }

    /// <summary>The margin at every grid corner; the grid has <paramref name="resolution"/> points along each axis.</summary>
    public double[,] Sample(GraphRegion region, int resolution, CancellationToken cancellationToken)
    {
        var values = new double[resolution, resolution];
        for (var ix = 0; ix < resolution; ix++)
        {
            cancellationToken.ThrowIfCancellationRequested();
            var x = At(region.XDomain, ix, resolution);
            for (var iy = 0; iy < resolution; iy++) values[ix, iy] = _margin(x, At(region.YDomain, iy, resolution));
        }
        return values;
    }

    /// <summary>
    /// The inside of the region as polygons whose edges follow the boundary exactly where it crosses a cell, with whole cells
    /// along a row merged into one rectangle, and the boundary as line segments.
    /// </summary>
    public (IReadOnlyList<IReadOnlyList<GraphCoordinate>> Polygons, IReadOnlyList<GraphSegment> Boundary) Trace(GraphRegion region, int resolution, CancellationToken cancellationToken)
    {
        var values = Sample(region, resolution, cancellationToken);
        var polygons = new List<IReadOnlyList<GraphCoordinate>>();
        var boundary = new List<GraphSegment>();
        for (var iy = 0; iy < resolution - 1; iy++)
        {
            cancellationToken.ThrowIfCancellationRequested();
            var runStart = -1;
            for (var ix = 0; ix <= resolution - 1; ix++)
            {
                var whole = ix < resolution - 1 && Inside(values[ix, iy]) && Inside(values[ix + 1, iy]) && Inside(values[ix + 1, iy + 1]) && Inside(values[ix, iy + 1]);
                if (whole && runStart < 0) runStart = ix;
                if (!whole && runStart >= 0)
                {
                    polygons.Add(Rectangle(region, runStart, ix, iy, resolution));
                    runStart = -1;
                }
                if (whole || ix >= resolution - 1) continue;
                ClipCell(region, values, ix, iy, resolution, polygons, boundary);
            }
        }
        return (polygons, boundary);
    }

    private static bool Inside(double margin) => margin > 0;

    private static IReadOnlyList<GraphCoordinate> Rectangle(GraphRegion region, int fromX, int toX, int iy, int resolution)
    {
        var x0 = At(region.XDomain, fromX, resolution);
        var x1 = At(region.XDomain, toX, resolution);
        var y0 = At(region.YDomain, iy, resolution);
        var y1 = At(region.YDomain, iy + 1, resolution);
        return [new(x0, y0), new(x1, y0), new(x1, y1), new(x0, y1)];
    }

    private static void ClipCell(GraphRegion region, double[,] values, int ix, int iy, int resolution, List<IReadOnlyList<GraphCoordinate>> polygons, List<GraphSegment> boundary)
    {
        GraphCoordinate[] corners =
        [
            new(At(region.XDomain, ix, resolution), At(region.YDomain, iy, resolution)),
            new(At(region.XDomain, ix + 1, resolution), At(region.YDomain, iy, resolution)),
            new(At(region.XDomain, ix + 1, resolution), At(region.YDomain, iy + 1, resolution)),
            new(At(region.XDomain, ix, resolution), At(region.YDomain, iy + 1, resolution))
        ];
        double[] margins = [values[ix, iy], values[ix + 1, iy], values[ix + 1, iy + 1], values[ix, iy + 1]];
        if (margins.Any(static m => !double.IsFinite(m))) return;
        var polygon = new List<GraphCoordinate>();
        var crossings = new List<GraphCoordinate>();
        for (var i = 0; i < 4; i++)
        {
            var j = (i + 1) % 4;
            if (Inside(margins[i])) polygon.Add(corners[i]);
            if (Inside(margins[i]) == Inside(margins[j])) continue;
            var t = margins[i] / (margins[i] - margins[j]);
            var point = new GraphCoordinate(corners[i].X + t * (corners[j].X - corners[i].X), corners[i].Y + t * (corners[j].Y - corners[i].Y));
            polygon.Add(point);
            crossings.Add(point);
        }
        if (polygon.Count >= 3) polygons.Add(polygon);
        if (crossings.Count == 2) boundary.Add(new(crossings[0], crossings[1]));
        else if (crossings.Count == 4)
        {
            boundary.Add(new(crossings[0], crossings[1]));
            boundary.Add(new(crossings[2], crossings[3]));
        }
    }

    private static double At(GraphDomainInterval domain, int index, int count) => domain.Minimum + (domain.Maximum - domain.Minimum) * index / (count - 1);
}
