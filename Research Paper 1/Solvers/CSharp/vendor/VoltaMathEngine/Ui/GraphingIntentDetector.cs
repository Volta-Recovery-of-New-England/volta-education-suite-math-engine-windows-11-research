using VoltaMathEngine.Application;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Graphing;
using VoltaMathEngine.Parsing;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Ui;

public enum GraphingIntent
{
    None,
    TwoDimensional,
    ThreeDimensional
}

public static class GraphingIntentDetector
{
    public static GraphingIntent Detect(ParseResult parse, SymbolTable? symbols = null)
    {
        ArgumentNullException.ThrowIfNull(parse);
        if (!parse.IsSuccess || parse.Expression is null) return GraphingIntent.None;

        var coordinates = parse.Expression.TraversePreOrder()
            .OfType<SymbolExpression>()
            .Where(symbol => symbol.Name is "x" or "y" or "z")
            .Where(symbol => !IsBoundNumericSymbol(symbol.Name, symbols))
            .Select(symbol => symbol.Name.ToLowerInvariant())
            .ToHashSet(StringComparer.Ordinal);

        if (coordinates.Contains("z")) return GraphingIntent.ThreeDimensional;
        if (coordinates.Count == 0) return GraphingIntent.None;
        if (coordinates.Count == 1) return GraphingIntent.TwoDimensional;

        return HasRelation(parse.Expression)
            ? GraphingIntent.TwoDimensional
            : GraphingIntent.ThreeDimensional;
    }

    /// <summary>
    /// The graph that draws a call only a graph can draw, chosen by the call rather than by the letters in it: slopefield(x - y) names two
    /// coordinates but is a 2D picture. A trajectory, manifold or periodic orbit goes to the graph that matches its number of equations, the
    /// other solved curves, fields, rasters and numerical pictures to the 2D graph, and a derived surface to the 3D graph. None for any other input.
    /// </summary>
    public static GraphingIntent ForGraphCall(string? text)
    {
        if (string.IsNullOrWhiteSpace(text)) return GraphingIntent.None;
        if (DynamicsVisual.IsDynamics(text) || OdeTrajectory.IsTrajectory(text))
            return new MathExpressionParser().Parse(text) is { IsSuccess: true, Expression: FunctionExpression { Arguments: [FunctionExpression { Name: "vector", Arguments.Length: 3 }, ..] } }
                ? GraphingIntent.ThreeDimensional
                : GraphingIntent.TwoDimensional;
        if (OdeCurve2D.IsOdeCurve(text)) return GraphingIntent.TwoDimensional;
        if (DerivedSurface.IsDerived(text)) return GraphingIntent.ThreeDimensional;
        return GraphingIntent.None;
    }

    /// <summary>
    /// Where the Expression page sends a graph call it has nothing to show for; None when the input is not a graph call or the page has an answer.
    /// A vector argument makes the page try matrix arithmetic, which fails, so a failed or unchanged symbolic result is not an answer.
    /// </summary>
    public static GraphingIntent RedirectForGraphCall(string? text, ApplicationEvaluation evaluation)
    {
        ArgumentNullException.ThrowIfNull(evaluation);
        var target = ForGraphCall(text);
        if (target == GraphingIntent.None || evaluation.Evaluation?.IsSuccess == true
            || evaluation.Symbolic?.Status is SymbolicResultStatus.Evaluated or SymbolicResultStatus.Conditional or SymbolicResultStatus.Incomplete)
            return GraphingIntent.None;
        return target;
    }

    private static bool IsBoundNumericSymbol(string name, SymbolTable? symbols) =>
        symbols?.TryResolve(name, out var entry) == true && entry?.Value is not null;

    private static bool HasRelation(ExpressionNode expression) =>
        expression.TraversePreOrder()
            .OfType<BinaryExpression>()
            .Any(binary => binary.Operator is "=" or "==" or "<" or "<=" or ">" or ">=" or "!=");
}
