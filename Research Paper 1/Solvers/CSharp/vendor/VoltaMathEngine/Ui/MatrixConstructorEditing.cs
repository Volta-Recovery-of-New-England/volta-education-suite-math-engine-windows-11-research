using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Ui;

public sealed record MatrixResizeResult(MatrixExpression? Matrix, string? Diagnostic)
{
    public bool IsSuccess => Matrix is not null;
}

/// <summary>Resizes a matrix constructor, keeping existing entries in place and padding new cells with zero.</summary>
public static class MatrixConstructorEditing
{
    public static MatrixResizeResult Resize(MatrixExpression matrix, int rows, int columns)
    {
        ArgumentNullException.ThrowIfNull(matrix);
        if (rows < 1 || columns < 1 || rows > MatrixExpression.MaxDimension || columns > MatrixExpression.MaxDimension)
            return new(null, $"A matrix can have between 1 and {MatrixExpression.MaxDimension} rows and columns.");
        var entries = new List<ExpressionNode>(rows * columns);
        for (var row = 0; row < rows; row++)
            for (var column = 0; column < columns; column++)
                entries.Add(row < matrix.Rows && column < matrix.Columns ? matrix[row, column] : LiteralExpression.Integer(0));
        return new(new MatrixExpression(rows, columns, entries), null);
    }
}
