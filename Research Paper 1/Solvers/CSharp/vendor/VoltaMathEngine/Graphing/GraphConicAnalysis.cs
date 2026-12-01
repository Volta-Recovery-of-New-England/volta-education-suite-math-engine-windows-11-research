using System;
using System.Linq;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Graphing;

namespace VoltaMathEngine.Graphing;

public sealed class ConicAnalyzer
{
    private readonly VoltaMathEngine.Parsing.MathExpressionParser _parser = new();
    public ConicRecognitionResult Recognize(string source)
    {
        var parsed = _parser.Parse(source);
        if (!parsed.IsSuccess || parsed.Expression is not BinaryExpression equation || equation.Operator != "=") return new(ConicKind.Unknown, false, new Dictionary<string, double>(), "conic:unrecognized-equation");
        try
        {
            var left = Polynomial(equation.Left); var right = Polynomial(equation.Right);
            if (left is null || right is null) return new(ConicKind.Unknown, false, new Dictionary<string, double>(), "conic:non-polynomial");
            foreach (var (term, value) in right) left[term] = left.GetValueOrDefault(term) - value;
            var a = left.GetValueOrDefault((2, 0)); var b = left.GetValueOrDefault((1, 1)); var c = left.GetValueOrDefault((0, 2)); var discriminant = b * b - 4 * a * c;
            if (a + c < 0)
            {
                foreach (var term in left.Keys.ToArray()) left[term] = -left[term];
                a = -a; b = -b; c = -c;
            }
            var kind = Math.Abs(discriminant) < 1e-10 ? ConicKind.Parabola : discriminant < 0 ? (Math.Abs(a - c) < 1e-10 && Math.Abs(b) < 1e-10 ? ConicKind.Circle : ConicKind.Ellipse) : ConicKind.Hyperbola;
            var coefficients = left.ToDictionary(item => $"x{item.Key.Item1}y{item.Key.Item2}", item => item.Value);
            var d = left.GetValueOrDefault((1, 0)); var e = left.GetValueOrDefault((0, 1)); var f = left.GetValueOrDefault((0, 0)); var quadraticDeterminant = 4 * a * c - b * b; GraphCoordinate? center = null;
            if (Math.Abs(quadraticDeterminant) > 1e-12) center = new((b * e - 2 * c * d) / quadraticDeterminant, (b * d - 2 * a * e) / quadraticDeterminant);
            var axes = Array.Empty<GraphSegment>();
            var centeredConstant = center is { } centeredPoint ? a * centeredPoint.X * centeredPoint.X + b * centeredPoint.X * centeredPoint.Y + c * centeredPoint.Y * centeredPoint.Y + d * centeredPoint.X + e * centeredPoint.Y + f : double.NaN;
            var halfB = b / 2; var halfD = d / 2; var halfE = e / 2; var determinant = a * (c * f - halfE * halfE) - halfB * (halfB * f - halfD * halfE) + halfD * (halfB * halfE - c * halfD);
            if (Math.Abs(determinant) <= 1e-10 && discriminant > 1e-10) kind = ConicKind.LinePair;
            else if (center is not null && Math.Abs(centeredConstant) <= 1e-10 && discriminant < -1e-10) kind = ConicKind.Point;
            else if (center is not null && centeredConstant > 1e-10 && discriminant < -1e-10) kind = ConicKind.Empty;
            if (center is { } point && kind is not (ConicKind.Empty or ConicKind.Point or ConicKind.LinePair))
            {
                var halfDifference = (a - c) / 2;
                var offDiagonal = b / 2;
                var eigenDelta = Math.Sqrt(halfDifference * halfDifference + offDiagonal * offDiagonal);
                var eigenOne = (a + c) / 2 + eigenDelta;
                var eigenTwo = (a + c) / 2 - eigenDelta;
                var axisAligned = Math.Abs(offDiagonal) <= 1e-12;
                var angle = axisAligned ? 0 : Math.Atan2(eigenOne - a, offDiagonal);
                var vectorOne = axisAligned ? (a <= c ? new GraphCoordinate(0, 1) : new GraphCoordinate(1, 0)) : new GraphCoordinate(Math.Cos(angle), Math.Sin(angle));
                var vectorTwo = axisAligned ? (a <= c ? new GraphCoordinate(1, 0) : new GraphCoordinate(0, 1)) : new GraphCoordinate(-Math.Sin(angle), Math.Cos(angle));
                var radiusOne = Math.Abs(eigenOne) <= 1e-12 ? 1 : Math.Sqrt(Math.Abs(-centeredConstant / eigenOne));
                var radiusTwo = Math.Abs(eigenTwo) <= 1e-12 ? 1 : Math.Sqrt(Math.Abs(-centeredConstant / eigenTwo));
                if (!double.IsFinite(radiusOne) || radiusOne == 0) radiusOne = 1;
                if (!double.IsFinite(radiusTwo) || radiusTwo == 0) radiusTwo = 1;
                axes = [new GraphSegment(new(point.X - vectorOne.X * radiusOne, point.Y - vectorOne.Y * radiusOne), new(point.X + vectorOne.X * radiusOne, point.Y + vectorOne.Y * radiusOne)), new GraphSegment(new(point.X - vectorTwo.X * radiusTwo, point.Y - vectorTwo.Y * radiusTwo), new(point.X + vectorTwo.X * radiusTwo, point.Y + vectorTwo.Y * radiusTwo))];
            }
            return new(kind, Math.Abs(determinant) < 1e-10, coefficients, $"conic:coefficients:{source}", center, axes);
        }
        catch (InvalidOperationException) { return new(ConicKind.Unknown, false, new Dictionary<string, double>(), "conic:degree-exceeds-two"); }
    }
    private static Dictionary<(int X, int Y), double>? Polynomial(ExpressionNode node)
    {
        if (node is LiteralExpression literal && double.TryParse(literal.Value, System.Globalization.NumberStyles.Float, System.Globalization.CultureInfo.InvariantCulture, out var number)) return new() { [(0, 0)] = number };
        if (node is NamedConstantExpression constant && double.TryParse(constant.CanonicalValue, System.Globalization.NumberStyles.Float, System.Globalization.CultureInfo.InvariantCulture, out number)) return new() { [(0, 0)] = number };
        if (node is SymbolExpression symbol) return symbol.Name switch { "x" => new() { [(1, 0)] = 1 }, "y" => new() { [(0, 1)] = 1 }, _ => null };
        if (node is UnaryExpression unary && unary.Operator == "-") return Scale(Polynomial(unary.Operand), -1);
        if (node is not BinaryExpression binary) return null;
        var left = Polynomial(binary.Left); var right = Polynomial(binary.Right); if (left is null || right is null) return null;
        return binary.Operator switch { "+" => Add(left, right, 1), "-" => Add(left, right, -1), "*" => Multiply(left, right), "^" when right.Count == 1 && right.ContainsKey((0, 0)) && right[(0, 0)] is >= 0 and <= 4 && Math.Abs(right[(0, 0)] - Math.Round(right[(0, 0)])) < 1e-10 => Power(left, (int)Math.Round(right[(0, 0)])), _ => null };
    }
    private static Dictionary<(int, int), double>? Scale(Dictionary<(int, int), double>? value, double factor) => value?.ToDictionary(item => item.Key, item => item.Value * factor);
    private static Dictionary<(int, int), double> Add(Dictionary<(int, int), double> left, Dictionary<(int, int), double> right, double sign) { var result = new Dictionary<(int, int), double>(left); foreach (var item in right) result[item.Key] = result.GetValueOrDefault(item.Key) + sign * item.Value; return result; }
    private static Dictionary<(int, int), double> Multiply(Dictionary<(int, int), double> left, Dictionary<(int, int), double> right) { var result = new Dictionary<(int, int), double>(); foreach (var a in left) foreach (var b in right) { var key = (a.Key.Item1 + b.Key.Item1, a.Key.Item2 + b.Key.Item2); if (key.Item1 + key.Item2 > 2) throw new InvalidOperationException(); result[key] = result.GetValueOrDefault(key) + a.Value * b.Value; } return result; }
    private static Dictionary<(int, int), double> Power(Dictionary<(int, int), double> value, int exponent) { var result = new Dictionary<(int, int), double> { [(0, 0)] = 1 }; for (var i = 0; i < exponent; i++) result = Multiply(result, value); return result; }
}
