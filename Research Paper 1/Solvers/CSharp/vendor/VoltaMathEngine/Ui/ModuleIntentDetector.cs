using VoltaMathEngine.Expressions;
using VoltaMathEngine.Parsing;

namespace VoltaMathEngine.Ui;

public enum ModuleIntent
{
    None,
    Statistics,
    Geometry,
    Finance
}

/// <summary>Recognises expressions typed on the expression page that belong on the statistics, geometry or finance page, as <see cref="GraphingIntentDetector"/> does for graphs.</summary>
public static class ModuleIntentDetector
{
    private static readonly HashSet<string> StatisticsNames = new(StringComparer.OrdinalIgnoreCase)
    {
        "mean", "average", "median", "stdev", "stddev", "variance", "quartile", "percentile", "correlation", "covariance",
        "regression", "linreg", "zscore", "expectation", "distribution", "xbar", "iqr"
    };

    // The construction names the geometry page itself reads, so an expression it can build is one it owns.
    private static readonly HashSet<string> GeometryNames = new(StringComparer.OrdinalIgnoreCase)
    {
        "altitude", "angle", "arc", "area", "circle", "circumcircle", "distance", "ellipse", "hyperbola", "incircle",
        "midpoint", "parabola", "perimeter", "ray", "segment", "triangle", "polygon", "tangent", "perpendicular", "parallel"
    };

    private static readonly HashSet<string> FinanceNames = new(StringComparer.OrdinalIgnoreCase)
    {
        "pv", "fv", "pmt", "npv", "irr", "nper", "apr", "amortization", "annuity"
    };

    public static ModuleIntent Detect(ParseResult parse)
    {
        ArgumentNullException.ThrowIfNull(parse);
        if (!parse.IsSuccess || parse.Expression is null) return ModuleIntent.None;
        foreach (var node in parse.Expression.TraversePreOrder())
        {
            var name = node switch
            {
                FunctionExpression function => function.Name,
                SymbolExpression symbol => symbol.Name,
                _ => null
            };
            if (name is null) continue;
            // Geometry is checked first. Median is left to statistics, because the expression page is where a list of numbers gets typed.
            if (node is FunctionExpression && GeometryNames.Contains(name)) return ModuleIntent.Geometry;
            if (StatisticsNames.Contains(name)) return ModuleIntent.Statistics;
            if (node is FunctionExpression && FinanceNames.Contains(name)) return ModuleIntent.Finance;
        }
        return ModuleIntent.None;
    }
}
