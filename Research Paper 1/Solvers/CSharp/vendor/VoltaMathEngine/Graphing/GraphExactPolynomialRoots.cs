using System.Globalization;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Parsing;

namespace VoltaMathEngine.Graphing;

public sealed class GraphExactPolynomialRootService
{
    private readonly MathExpressionParser _parser = new();

    public bool TryFindRoots(string source, string variable, GraphDomainInterval interval, out IReadOnlyList<GraphRootResult> roots)
    {
        roots = [];
        if (string.IsNullOrWhiteSpace(source) || string.IsNullOrWhiteSpace(variable)) return false;
        interval.Validate();
        var parsed = _parser.Parse(source);
        if (!parsed.IsSuccess || parsed.Expression is null) return false;

        var expression = parsed.Expression;
        if (expression is BinaryExpression { Operator: "=" or "==" } equation)
            expression = new BinaryExpression("-", equation.Left, equation.Right);
        if (!TryPolynomial(expression, variable, out var coefficients)) return false;

        coefficients = coefficients.Where(item => item.Value != 0).ToDictionary(item => item.Key, item => item.Value);
        if (coefficients.Count == 0) return false;
        var coefficientScale = coefficients.Values.Max(Math.Abs);
        if (!double.IsFinite(coefficientScale) || coefficientScale == 0) return false;
        coefficients = coefficients.ToDictionary(item => item.Key, item => item.Value / coefficientScale);
        var degree = coefficients.Keys.Max();
        var candidates = degree switch
        {
            1 => Linear(coefficients),
            2 => Quadratic(coefficients),
            _ => []
        };
        roots = candidates
            .Where(root => interval.Contains(root.X))
            .GroupBy(root => Math.Round(root.X, 12))
            .Select(group => group.OrderByDescending(root => root.Multiplicity).First())
            .OrderBy(root => root.X)
            .ToArray();
        return degree is 1 or 2;
    }

    private static IReadOnlyList<GraphRootResult> Linear(IReadOnlyDictionary<int, double> coefficients)
    {
        var a = coefficients.GetValueOrDefault(1);
        var b = coefficients.GetValueOrDefault(0);
        if (a == 0) return [];
        var root = -b / a;
        return double.IsFinite(root) ? [new(root, 1, true, $"root:exact-polynomial:linear:{root.ToString("G17", CultureInfo.InvariantCulture)}")] : [];
    }

    private static IReadOnlyList<GraphRootResult> Quadratic(IReadOnlyDictionary<int, double> coefficients)
    {
        var a = coefficients.GetValueOrDefault(2);
        var b = coefficients.GetValueOrDefault(1);
        var c = coefficients.GetValueOrDefault(0);
        if (a == 0) return Linear(coefficients);
        var discriminant = b * b - 4 * a * c;
        var roundoff = 16 * 2.2204460492503131e-16 * (Math.Abs(b * b) + Math.Abs(4 * a * c));
        if (discriminant < -roundoff) return [];
        if (Math.Abs(discriminant) <= roundoff)
        {
            var root = -b / (2 * a);
            return double.IsFinite(root) ? [new(root, 2, true, $"root:exact-polynomial:quadratic-double:{root.ToString("G17", CultureInfo.InvariantCulture)}")] : [];
        }
        var squareRoot = Math.Sqrt(discriminant);
        var first = (-b - squareRoot) / (2 * a);
        var second = (-b + squareRoot) / (2 * a);
        return new[] { first, second }.Where(double.IsFinite).Select(root => new GraphRootResult(root, 1, true, $"root:exact-polynomial:quadratic:{root.ToString("G17", CultureInfo.InvariantCulture)}")).ToArray();
    }

    private static bool TryPolynomial(ExpressionNode node, string variable, out Dictionary<int, double> coefficients)
    {
        coefficients = [];
        if (node is LiteralExpression literal && double.TryParse(literal.Value, NumberStyles.Float, CultureInfo.InvariantCulture, out var number))
        {
            coefficients[0] = number;
            return true;
        }
        if (node is NamedConstantExpression constant && double.TryParse(constant.CanonicalValue, NumberStyles.Float, CultureInfo.InvariantCulture, out number))
        {
            coefficients[0] = number;
            return true;
        }
        if (node is SymbolExpression symbol)
        {
            if (symbol.Name.Equals(variable, StringComparison.OrdinalIgnoreCase)) coefficients[1] = 1;
            else return false;
            return true;
        }
        if (node is UnaryExpression unary && unary.Operator == "-" && TryPolynomial(unary.Operand, variable, out var negated))
        {
            coefficients = negated.ToDictionary(item => item.Key, item => -item.Value);
            return true;
        }
        if (node is not BinaryExpression binary || !TryPolynomial(binary.Left, variable, out var left) || !TryPolynomial(binary.Right, variable, out var right)) return false;
        switch (binary.Operator)
        {
            case "+": coefficients = Add(left, right, 1); return true;
            case "-": coefficients = Add(left, right, -1); return true;
            case "*":
                foreach (var l in left) foreach (var r in right)
                {
                    var degree = l.Key + r.Key;
                    if (degree > 2) return false;
                    coefficients[degree] = coefficients.GetValueOrDefault(degree) + l.Value * r.Value;
                }
                return true;
            case "^" when right.Count == 1 && right.TryGetValue(0, out var exponent) && exponent is >= 0 and <= 2 && Math.Abs(exponent - Math.Round(exponent)) <= 1e-12:
                coefficients[0] = 1;
                for (var index = 0; index < (int)Math.Round(exponent); index++)
                {
                    var product = new Dictionary<int, double>();
                    foreach (var l in coefficients) foreach (var r in left)
                    {
                        var degree = l.Key + r.Key;
                        if (degree > 2) return false;
                        product[degree] = product.GetValueOrDefault(degree) + l.Value * r.Value;
                    }
                    coefficients = product;
                }
                return true;
            default: return false;
        }
    }

    private static Dictionary<int, double> Add(IReadOnlyDictionary<int, double> left, IReadOnlyDictionary<int, double> right, double sign)
    {
        var result = left.ToDictionary(item => item.Key, item => item.Value);
        foreach (var item in right) result[item.Key] = result.GetValueOrDefault(item.Key) + sign * item.Value;
        return result;
    }
}
