using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Graphing;

public sealed record OptimizationPathResult(string? SurfaceSource, Graph3DPolyline? Path, string? Error, string? Note, double[]? Domain = null);

/// <summary>
/// The iterates of a minimiser of f(x, y) from a starting point, drawn over the surface of f. Written descent(f, vector(x0, y0), steps) for gradient
/// descent with backtracking, or newton(f, vector(x0, y0), steps) for the Newton method (falling back to a gradient step where the Hessian is not positive definite).
/// The gradient and Hessian are exact symbolic derivatives; the path is numerical.
/// </summary>
public static class OptimizationPath
{
    private const int MaxSteps = 20_000;
    private const int DefaultMaxPoints = 2_000;

    public static bool IsOptimization(string? text)
        => text is not null && (text.TrimStart().StartsWith("descent(", StringComparison.OrdinalIgnoreCase) || text.TrimStart().StartsWith("newton(", StringComparison.OrdinalIgnoreCase));

    /// <summary>At most <paramref name="maxPoints"/> iterates are drawn, which the 3D detail level sets; without one it uses a default.</summary>
    public static OptimizationPathResult TryBuild(string text, int? maxPoints = null)
    {
        var pointLimit = Math.Max(2, maxPoints ?? DefaultMaxPoints);
        const string Shape = "Write it as descent(f(x, y), vector(x0, y0), steps) or newton(f(x, y), vector(x0, y0), steps), for example descent((1-x)^2+100*(y-x^2)^2, vector(-1, 1), 5000).";
        var parsed = new Parsing.MathExpressionParser().Parse(text);
        if (!parsed.IsSuccess || parsed.Expression is not FunctionExpression { Arguments.Length: 3 } call || call.Arguments[1] is not FunctionExpression { Name: "vector", Arguments.Length: 2 } start)
            return new(null, null, Shape, null);
        var newton = call.Name.Equals("newton", StringComparison.OrdinalIgnoreCase);
        var evaluator = new NumericalEvaluator();
        if (!Real(evaluator, start.Arguments[0], out var x) || !Real(evaluator, start.Arguments[1], out var y)) return new(null, null, "The starting point must be two numbers.", null);
        if (!Real(evaluator, call.Arguments[2], out var requested) || requested < 1) return new(null, null, "The number of steps must be a positive number.", null);
        var steps = (int)Math.Min(requested, MaxSteps);

        var f = call.Arguments[0];
        var differentiator = new SymbolicDifferentiator();
        var fx = differentiator.Differentiate(f, "x"); var fy = differentiator.Differentiate(f, "y");
        if (!fx.IsSuccess || !fy.IsSuccess) return new(null, null, "The derivatives of f could not be found, so there is no direction to step in.", null);
        ExpressionNode? fxx = null, fxy = null, fyy = null;
        if (newton)
        {
            var a = differentiator.Differentiate(fx.Expression!, "x"); var b = differentiator.Differentiate(fx.Expression!, "y"); var c = differentiator.Differentiate(fy.Expression!, "y");
            if (!a.IsSuccess || !b.IsSuccess || !c.IsSuccess) return new(null, null, "The second derivatives of f could not be found, which the Newton method needs.", null);
            (fxx, fxy, fyy) = (a.Expression, b.Expression, c.Expression);
        }

        var compiledByNode = new Dictionary<ExpressionNode, Func<double[], double>?>(ReferenceEqualityComparer.Instance);
        double At(ExpressionNode node, double px, double py)
        {
            if (!compiledByNode.TryGetValue(node, out var compiled)) compiledByNode[node] = compiled = Graph3DFastEvaluator.Compile(node, "x", "y");
            if (compiled is not null) { var quick = compiled([px, py]); if (double.IsFinite(quick)) return quick; }
            var substituted = SubstitutionService.Apply(node, [new("x", Number(px)), new("y", Number(py))]);
            if (substituted.Expression is null) return double.NaN;
            var value = evaluator.Evaluate(substituted.Expression);
            return value.IsSuccess && value.Value!.Kind != NumericKind.Complex ? value.Value.ToDouble() : double.NaN;
        }

        var value0 = At(f, x, y);
        if (!double.IsFinite(value0)) return new(null, null, "f is not defined at the starting point.", null);
        var points = new List<(double X, double Y, double Z)> { (x, y, value0) };
        var current = value0;
        var gradientNorm = double.NaN;
        var taken = 0;
        for (; taken < steps; taken++)
        {
            var gx = At(fx.Expression!, x, y); var gy = At(fy.Expression!, x, y);
            if (!double.IsFinite(gx) || !double.IsFinite(gy)) break;
            gradientNorm = Math.Sqrt(gx * gx + gy * gy);
            if (gradientNorm < 1e-9) break;
            var (dx, dy) = (-gx, -gy);
            if (newton)
            {
                var hxx = At(fxx!, x, y); var hxy = At(fxy!, x, y); var hyy = At(fyy!, x, y);
                var determinant = hxx * hyy - hxy * hxy;
                if (hxx > 0 && determinant > 1e-12 && double.IsFinite(determinant))
                    (dx, dy) = (-(hyy * gx - hxy * gy) / determinant, -(-hxy * gx + hxx * gy) / determinant);
            }
            // Backtracking: halve the step until the value drops enough (Armijo), so a path never climbs.
            var slope = gx * dx + gy * dy;
            var alpha = 1.0;
            double nextX = x, nextY = y, next = current;
            var accepted = false;
            for (var trial = 0; trial < 60; trial++, alpha /= 2)
            {
                nextX = x + alpha * dx; nextY = y + alpha * dy; next = At(f, nextX, nextY);
                if (double.IsFinite(next) && next <= current + 1e-4 * alpha * slope) { accepted = true; break; }
            }
            if (!accepted) break;
            (x, y, current) = (nextX, nextY, next);
            points.Add((x, y, current));
        }

        var stride = Math.Max(1, points.Count / pointLimit);
        var vertices = points.Where((_, index) => index % stride == 0 || index == points.Count - 1)
            .Select((p, index) => new Graph3DMeshVertex(new Graph3DPoint(p.X, p.Y, p.Z), Parameter: index, SourceId: "demo-optimization-path")).ToList();
        var converged = gradientNorm < 1e-9;
        var note = $"{(newton ? "Newton" : "Gradient descent")} ended at ({x:0.######}, {y:0.######}) with f = {current:0.######} after {taken} step{(taken == 1 ? "" : "s")}"
            + (converged ? ", where the gradient is zero." : $", with gradient length {gradientNorm:0.###e+0}; it had not converged within the steps given.");
        if (vertices.Count < 2) return new(ExpressionSourceSerializer.Serialize(f), null, "The start is already a stationary point, so there is no path to draw.", null);
        // The surface is framed on the path rather than on the default window, and its walls are cut off a little above the start, so the valley the path
        // runs along stays readable instead of being dwarfed by heights thousands of times larger than the path is wide.
        var (minX, maxX) = (vertices.Min(v => v.Position.X), vertices.Max(v => v.Position.X));
        var (minY, maxY) = (vertices.Min(v => v.Position.Y), vertices.Max(v => v.Position.Y));
        var half = Math.Max(1.0, Math.Max(maxX - minX, maxY - minY) * 0.75);
        var (centreX, centreY) = ((minX + maxX) / 2, (minY + maxY) / 2);
        var startHeight = value0;
        var cap = startHeight + 0.5 * Math.Max(Math.Abs(startHeight), 1.0);
        var body = ExpressionSourceSerializer.Serialize(f);
        var capped = FormattableString.Invariant($"(({body})+{cap:R}-abs(({body})-{cap:R}))/2");
        var domain = new[] { centreX - half, centreX + half, centreY - half, centreY + half };
        return new(capped, new Graph3DPolyline(vertices, [], 0), null, note + " Heights above " + FormattableString.Invariant($"{cap:0.###}") + " are cut off so the valley is visible.", domain);
    }

    private static ExpressionNode Number(double value) => new NumericValueExpression(NumericValue.Approximate(value));

    private static bool Real(NumericalEvaluator evaluator, ExpressionNode node, out double value)
    {
        var result = evaluator.Evaluate(node);
        value = result.IsSuccess && result.Value!.Kind != NumericKind.Complex ? result.Value.ToDouble() : double.NaN;
        return double.IsFinite(value);
    }
}
