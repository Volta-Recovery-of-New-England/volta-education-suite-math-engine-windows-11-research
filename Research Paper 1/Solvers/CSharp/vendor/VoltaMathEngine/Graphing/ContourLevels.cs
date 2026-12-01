using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Graphing;

public sealed record ContourLevelsResult(string? Relation, IReadOnlyList<double> Levels, string? Error);

/// <summary>
/// Several level curves of one surface on the 2D graph. <c>contours(f(x, y), c1, c2, ...)</c> draws f = c for each listed c, and
/// <c>levels(f(x, y), low, high, count)</c> spaces count levels evenly from low to high.
/// The curves are drawn as one relation, the product of (f - c) over every level, whose zero set is exactly the union of the level sets.
/// </summary>
public static class ContourLevels
{
    public const int MaximumLevels = 40;
    public const string Shape = "Write it as contours(f(x, y), c1, c2, ...) or levels(f(x, y), low, high, count), for example levels(x^2 + y^2, 1, 9, 5).";

    public static bool IsContourRequest(string? text) => text is not null && (text.TrimStart().StartsWith("contours(", StringComparison.OrdinalIgnoreCase) || text.TrimStart().StartsWith("levels(", StringComparison.OrdinalIgnoreCase));

    public static ContourLevelsResult TryRewrite(string text)
    {
        var parsed = new Parsing.MathExpressionParser().Parse(text);
        if (!parsed.IsSuccess || parsed.Expression is not FunctionExpression { Name: "contours" or "levels" } call || call.Arguments.Length < 2) return new(null, [], Shape);
        var evaluator = new Numerics.NumericalEvaluator();
        var values = new List<double>();
        foreach (var argument in call.Arguments.Skip(1))
        {
            var result = evaluator.Evaluate(argument);
            var value = result.IsSuccess && result.Value!.Kind != Numerics.NumericKind.Complex ? result.Value.ToDouble() : double.NaN;
            if (!double.IsFinite(value)) return new(null, [], "Each level must be a real number. " + Shape);
            values.Add(value);
        }
        List<double> levels;
        if (call.Name == "levels")
        {
            if (values.Count != 3 || values[2] < 1 || values[2] != Math.Floor(values[2])) return new(null, [], Shape);
            var count = (int)values[2];
            if (count > MaximumLevels) return new(null, [], $"At most {MaximumLevels} levels can be drawn at once.");
            levels = [.. Enumerable.Range(0, count).Select(i => count == 1 ? values[0] : values[0] + (values[1] - values[0]) * i / (count - 1))];
        }
        else
        {
            if (values.Count > MaximumLevels) return new(null, [], $"At most {MaximumLevels} levels can be drawn at once.");
            levels = [.. values.Distinct()];
        }
        var surface = ExpressionSourceSerializer.Serialize(call.Arguments[0]);
        var product = string.Join("*", levels.Select(level => $"(({surface})-({level.ToString("R", System.Globalization.CultureInfo.InvariantCulture)}))"));
        return new($"{product}=0", levels, null);
    }
}
