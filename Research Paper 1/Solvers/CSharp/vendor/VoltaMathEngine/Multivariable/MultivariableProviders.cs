using System.Collections.Immutable;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Multivariable;

/// <summary>A rectangular matrix of exact expressions, kept row by row so the variable order of a Jacobian survives.</summary>
public sealed record ExpressionMatrix
{
    public ExpressionMatrix(ImmutableArray<ImmutableArray<ExpressionNode>> rows)
    {
        if (rows.IsDefaultOrEmpty) throw new ArgumentException("A matrix needs at least one row.", nameof(rows));
        var width = rows[0].Length;
        if (width == 0 || rows.Any(row => row.Length != width)) throw new ArgumentException("A matrix must be rectangular and nonempty.", nameof(rows));
        Rows = rows;
    }

    public ImmutableArray<ImmutableArray<ExpressionNode>> Rows { get; }
    public int RowCount => Rows.Length;
    public int ColumnCount => Rows[0].Length;
    public ExpressionNode this[int row, int column] => Rows[row][column];
    public bool IsSquare => RowCount == ColumnCount;

    public static ExpressionMatrix FromRows(IEnumerable<IEnumerable<ExpressionNode>> rows) => new([.. rows.Select(static row => row.ToImmutableArray())]);

    public ExpressionMatrix Map(Func<ExpressionNode, ExpressionNode> map) => FromRows(Rows.Select(row => row.Select(map)));

    public ExpressionNode ToExpression() => new MatrixExpression(RowCount, ColumnCount, Rows.SelectMany(static r => r));
}

/// <summary>The result of a matrix request answered by a provider. <see cref="Available"/> is false when no provider is registered.</summary>
public sealed record MatrixOutcome<T>(bool Available, T? Value, string? Diagnostic = null) where T : class
{
    public static MatrixOutcome<T> Unavailable(string providerId) => new(false, null, "provider-unavailable:" + providerId);
    public static MatrixOutcome<T> Of(T value) => new(true, value);
    public static MatrixOutcome<T> Failed(string diagnostic) => new(true, null, diagnostic);
}

/// <summary>
/// The seam the linear algebra group fills. Multivariable calculus builds Jacobians and Hessians itself but never multiplies, takes
/// determinants or finds eigenvalues on its own; those requests go through this interface and are refused while no provider is registered.
/// </summary>
public interface IMatrixProvider
{
    string ProviderId { get; }
    MatrixOutcome<ExpressionNode> Determinant(ExpressionMatrix matrix);
    MatrixOutcome<ExpressionMatrix> Multiply(ExpressionMatrix left, ExpressionMatrix right);

    /// <summary>The real eigenvalues of a symmetric matrix of numbers, in ascending order.</summary>
    MatrixOutcome<double[]> SymmetricEigenvalues(double[][] matrix);
}

/// <summary>The default matrix provider: contract-complete and explicitly unavailable.</summary>
public sealed class UnavailableMatrixProvider : IMatrixProvider
{
    public static UnavailableMatrixProvider Instance { get; } = new();
    public string ProviderId => StructuralProviders.MatrixOperations;
    public MatrixOutcome<ExpressionNode> Determinant(ExpressionMatrix matrix) => MatrixOutcome<ExpressionNode>.Unavailable(ProviderId);
    public MatrixOutcome<ExpressionMatrix> Multiply(ExpressionMatrix left, ExpressionMatrix right) => MatrixOutcome<ExpressionMatrix>.Unavailable(ProviderId);
    public MatrixOutcome<double[]> SymmetricEigenvalues(double[][] matrix) => MatrixOutcome<double[]>.Unavailable(ProviderId);
}

/// <summary>The providers a multivariable operation may call. Every member defaults to unavailable.</summary>
public sealed record MultivariableOptions(IMatrixProvider Matrix, IQuadratureProvider Quadrature, DerivativeOptions? Derivative = null)
{
    public static MultivariableOptions Default { get; } = new(UnavailableMatrixProvider.Instance, UnavailableQuadratureProvider.Instance);
}
