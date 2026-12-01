using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Graphing;

/// <summary>
/// A scalar written as a product of matrices, such as the quadratic form [[x, y]]*A*[[x], [y]], multiplied out into an ordinary expression in x and y
/// so it can be drawn as a surface. Named matrices are read through <c>lookup</c>.
/// </summary>
public static class MatrixSurface
{
    private const int MaxDimension = 8;

    /// <summary>The multiplied-out expression when the input is a matrix product (or a transpose of one) that comes to a single entry; null otherwise.</summary>
    public static string? TryRewrite(ExpressionNode expression, Func<string, MatrixExpression?>? lookup = null)
    {
        ArgumentNullException.ThrowIfNull(expression);
        if (!expression.TraversePreOrder().Any(static node => node is MatrixExpression)) return null;
        var grid = Evaluate(expression, lookup ?? (static _ => null));
        if (grid is null || grid.GetLength(0) != 1 || grid.GetLength(1) != 1) return null;
        return ExpressionSourceSerializer.Serialize(grid[0, 0]);
    }

    private static ExpressionNode[,]? Evaluate(ExpressionNode node, Func<string, MatrixExpression?> lookup)
    {
        switch (node)
        {
            case MatrixExpression matrix: return Copy(matrix);
            case SymbolExpression symbol when lookup(symbol.Name) is { } named: return Copy(named);
            case FunctionExpression { Name: "transpose", Arguments: [var inner] }:
            {
                var grid = Evaluate(inner, lookup);
                if (grid is null) return null;
                var result = new ExpressionNode[grid.GetLength(1), grid.GetLength(0)];
                for (var r = 0; r < grid.GetLength(0); r++) for (var c = 0; c < grid.GetLength(1); c++) result[c, r] = grid[r, c];
                return result;
            }
            case BinaryExpression { Operator: "*" } product:
            {
                var left = Evaluate(product.Left, lookup);
                var right = Evaluate(product.Right, lookup);
                if (left is null || right is null || left.GetLength(1) != right.GetLength(0)) return null;
                var rows = left.GetLength(0); var inner = left.GetLength(1); var columns = right.GetLength(1);
                var result = new ExpressionNode[rows, columns];
                for (var r = 0; r < rows; r++)
                    for (var c = 0; c < columns; c++)
                    {
                        ExpressionNode? sum = null;
                        for (var k = 0; k < inner; k++)
                        {
                            var term = new BinaryExpression("*", left[r, k], right[k, c]);
                            sum = sum is null ? term : new BinaryExpression("+", sum, term);
                        }
                        result[r, c] = sum!;
                    }
                return result;
            }
            default: return null;
        }
    }

    private static ExpressionNode[,]? Copy(MatrixExpression matrix)
    {
        if (matrix.Rows > MaxDimension || matrix.Columns > MaxDimension) return null;
        var result = new ExpressionNode[matrix.Rows, matrix.Columns];
        for (var r = 0; r < matrix.Rows; r++) for (var c = 0; c < matrix.Columns; c++) result[r, c] = matrix[r, c];
        return result;
    }
}
