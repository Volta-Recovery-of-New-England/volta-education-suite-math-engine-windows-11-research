using System.Globalization;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Transforms;

namespace VoltaMathEngine.Graphing;

public sealed record DerivedSurfaceResult(string? Source, string? Note, string? Error, double[]? Domain = null);

/// <summary>
/// Surfaces computed from what was typed rather than typed directly, each written as a call and drawn as an ordinary z = g(x, y):
/// gradlength(f(x, y)) is the length of the gradient of f, eigensurface(A) is |det(A - zI)| over the complex plane z = x + iy so the eigenvalues of
/// the square matrix A show up as its zeros, and laplacemag(f(t)) is |F(s)| over s = x + iy for the Laplace transform F of f, whose poles show up as peaks.
/// </summary>
public static class DerivedSurface
{
    private const int MaxMatrix = 4;

    public static bool IsDerived(string? text)
    {
        var trimmed = text?.TrimStart();
        return trimmed is not null && (trimmed.StartsWith("gradlength(", StringComparison.OrdinalIgnoreCase) || trimmed.StartsWith("eigensurface(", StringComparison.OrdinalIgnoreCase) || trimmed.StartsWith("laplacemag(", StringComparison.OrdinalIgnoreCase));
    }

    public static DerivedSurfaceResult TryBuild(string text)
    {
        var parsed = new Parsing.MathExpressionParser().Parse(text);
        if (!parsed.IsSuccess || parsed.Expression is not FunctionExpression { Arguments.Length: 1 or 2 } call)
            return new(null, null, "Write it as gradlength(f(x, y)), eigensurface([[2, 1], [1, 3]]) or laplacemag(exp(-t)*sin(2*t)).");
        double? half = null;
        if (call.Arguments.Length == 2)
        {
            var width = new NumericalEvaluator().Evaluate(call.Arguments[1]);
            if (!width.IsSuccess || width.Value!.Kind == NumericKind.Complex || !(width.Value.ToDouble() is > 0 and <= 1000)) return new(null, null, "The second argument is the half-width of the window, a positive number such as 5.");
            half = width.Value.ToDouble();
        }
        var built = call.Name.ToLowerInvariant() switch
        {
            "gradlength" => GradientLength(call.Arguments[0], half ?? 3),
            "eigensurface" => EigenSurface(call.Arguments[0], half),
            "laplacemag" => LaplaceMagnitude(call.Arguments[0], half ?? 6),
            _ => new(null, null, "That is not one of gradlength, eigensurface or laplacemag.")
        };
        return built.Source is null || built.Domain is null ? built : Frame(built);
    }

    private static DerivedSurfaceResult Frame(DerivedSurfaceResult result)
    {
        var (source, note) = SurfaceFraming.Frame(result.Source!, result.Domain!);
        return note is null ? result : result with { Source = source, Note = result.Note + " " + note };
    }

    private static DerivedSurfaceResult GradientLength(ExpressionNode f, double half)
    {
        var differentiator = new SymbolicDifferentiator();
        var fx = differentiator.Differentiate(f, "x"); var fy = differentiator.Differentiate(f, "y");
        if (!fx.IsSuccess || !fy.IsSuccess) return new(null, null, "The derivatives of f could not be found, so there is no gradient to measure.");
        var source = $"sqrt(({ExpressionSourceSerializer.Serialize(fx.Expression!)})^2+({ExpressionSourceSerializer.Serialize(fy.Expression!)})^2)";
        return new(source, "Drawn as the length of the gradient of f; it is zero at the critical points of f and large where f is steep.", null, [-half, half, -half, half]);
    }

    private static DerivedSurfaceResult EigenSurface(ExpressionNode argument, double? half)
    {
        if (argument is not MatrixExpression matrix || matrix.Columns != matrix.Rows || matrix.Rows < 1 || matrix.Rows > MaxMatrix)
            return new(null, null, $"eigensurface needs a square matrix of size 1 to {MaxMatrix}, such as eigensurface([[2, 1], [1, 3]]).");
        var n = matrix.Rows;
        if (argument.TraversePreOrder().OfType<SymbolExpression>().Any(static s => !s.Name.Equals("i", StringComparison.OrdinalIgnoreCase) && !s.Name.Equals("pi", StringComparison.OrdinalIgnoreCase) && !s.Name.Equals("e", StringComparison.OrdinalIgnoreCase)))
            return new(null, null, "The matrix entries must be numbers.");
        var z = new SymbolExpression("z");
        var shifted = new ExpressionNode[n, n];
        for (var r = 0; r < n; r++) for (var c = 0; c < n; c++) shifted[r, c] = r == c ? new BinaryExpression("-", matrix[r, c], z) : matrix[r, c];
        var source = ComplexSurface.TryRewrite(Determinant(shifted, n));
        // Every eigenvalue lies within the largest absolute row sum of the matrix (Gershgorin), so that bounds the window.
        var bound = 1.0;
        var numeric = new NumericalEvaluator();
        for (var r = 0; r < n; r++)
        {
            var sum = 0.0;
            for (var c = 0; c < n; c++) { var v = numeric.Evaluate(matrix[r, c]); sum += v.IsSuccess ? System.Numerics.Complex.Abs(v.Value!.Kind == NumericKind.Complex ? v.Value.ComplexValue : v.Value.ToDouble()) : 0; }
            bound = Math.Max(bound, sum);
        }
        var w = half ?? Math.Ceiling(bound * 1.3);
        return source is null ? new(null, null, "The characteristic polynomial could not be drawn.")
            : new(source, "Drawn as |det(A - zI)| over the complex plane z = x + iy; the surface touches zero at each eigenvalue of A.", null, [-w, w, -w, w]);
    }

    private static ExpressionNode Determinant(ExpressionNode[,] a, int n)
    {
        if (n == 1) return a[0, 0];
        ExpressionNode? total = null;
        for (var column = 0; column < n; column++)
        {
            var minor = new ExpressionNode[n - 1, n - 1];
            for (var r = 1; r < n; r++) for (int c = 0, k = 0; c < n; c++) if (c != column) minor[r - 1, k++] = a[r, c];
            var term = new BinaryExpression("*", a[0, column], Determinant(minor, n - 1));
            total = total is null ? term : new BinaryExpression(column % 2 == 0 ? "+" : "-", total, term);
        }
        return total!;
    }

    private static DerivedSurfaceResult LaplaceMagnitude(ExpressionNode f, double half)
    {
        var call = new FunctionExpression("laplace", [f, new SymbolExpression("t"), new SymbolExpression("z")]);
        var handler = TransformOperations.All.First(static op => op.Name == TransformOperations.Laplace).Handler;
        var result = handler(call, new SymbolicContext(AssumptionContext.Empty));
        if (result.Expression is null || result.Status == SymbolicResultStatus.Failed) return new(null, null, result.Diagnostic ?? "The Laplace transform of f could not be found.");
        var source = ComplexSurface.TryRewrite(result.Expression);
        return source is null ? new(null, null, "The transform could not be drawn.")
            : new(source, "Drawn as |F(s)| over the complex plane s = x + iy; the peaks are the poles of the Laplace transform of f(t).", null, [-half, half, -half, half]);
    }
}
