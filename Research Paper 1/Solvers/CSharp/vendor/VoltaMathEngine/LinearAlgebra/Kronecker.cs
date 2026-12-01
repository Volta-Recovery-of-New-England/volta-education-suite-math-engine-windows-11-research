namespace VoltaMathEngine.LinearAlgebra;

/// <summary>
/// Kronecker products and sums, and the vec operator. vec stacks the columns of a matrix (column-major), so vec(A X B) = (Bᵀ ⊗ A) vec(X). A product
/// that would be too large to store is not formed: <see cref="ApplyProduct"/> applies P ⊗ Q to a vector through that identity instead.
/// </summary>
public static class Kronecker
{
    /// <summary>The largest number of entries a formed Kronecker product or sum may have.</summary>
    public const long MaximumDenseEntries = 4_000_000;

    /// <summary>A ⊗ B, the block matrix whose (i, j) block is a_ij B.</summary>
    public static LinearOutcome<DenseMatrix> Product(DenseMatrix a, DenseMatrix b)
    {
        ArgumentNullException.ThrowIfNull(a);
        ArgumentNullException.ThrowIfNull(b);
        long rows = (long)a.Rows * b.Rows, columns = (long)a.Columns * b.Columns;
        var bound = LinearResourceProfile.Standard.MaximumDimension;
        if (rows * columns > MaximumDenseEntries || rows > bound || columns > bound)
            return LinearOutcome<DenseMatrix>.Fail(LinearStatus.ResourceLimit, "kronecker-product",
                $"A ⊗ B would be {rows} by {columns} ({rows * columns} entries), above the limit of {MaximumDenseEntries} entries or {bound} rows or columns; it can still be applied to a vector without being formed.");
        var data = new double[rows * columns];
        for (var i = 0; i < a.Rows; i++)
            for (var j = 0; j < a.Columns; j++)
            {
                var aij = a[i, j];
                if (aij == 0) continue;
                for (var k = 0; k < b.Rows; k++)
                    for (var l = 0; l < b.Columns; l++)
                        data[(i * b.Rows + k) * columns + j * b.Columns + l] = aij * b[k, l];
            }
        return LinearOutcome<DenseMatrix>.Ok(new DenseMatrix((int)rows, (int)columns, data), "kronecker-product", LinearExactness.Numerical);
    }

    /// <summary>The Kronecker sum A ⊕ B = A ⊗ I_m + I_n ⊗ B of a square n × n matrix A and a square m × m matrix B; its eigenvalues are λ_i(A) + μ_j(B).</summary>
    public static LinearOutcome<DenseMatrix> Sum(DenseMatrix a, DenseMatrix b)
    {
        ArgumentNullException.ThrowIfNull(a);
        ArgumentNullException.ThrowIfNull(b);
        if (!a.IsSquare || !b.IsSquare) return LinearOutcome<DenseMatrix>.Fail(LinearStatus.NotSquare, "kronecker-sum", "The Kronecker sum needs two square matrices.");
        var left = Product(a, DenseMatrix.Identity(b.Rows));
        if (!left.IsOk) return LinearOutcome<DenseMatrix>.Fail(left.Status, "kronecker-sum", left.Diagnostic!.Replace("A ⊗ B", "A ⊕ B", StringComparison.Ordinal));
        var right = Product(DenseMatrix.Identity(a.Rows), b);
        return LinearOutcome<DenseMatrix>.Ok(left.Value! + right.Value!, "kronecker-sum", LinearExactness.Numerical);
    }

    /// <summary>vec(X): the columns of X stacked into one vector.</summary>
    public static double[] Vec(DenseMatrix x)
    {
        ArgumentNullException.ThrowIfNull(x);
        var v = new double[x.Rows * x.Columns];
        for (var j = 0; j < x.Columns; j++)
            for (var i = 0; i < x.Rows; i++)
                v[j * x.Rows + i] = x[i, j];
        return v;
    }

    /// <summary>The inverse of <see cref="Vec"/>: a vector of length rows × columns read column by column into a matrix.</summary>
    public static DenseMatrix Unvec(IReadOnlyList<double> v, int rows, int columns)
    {
        ArgumentNullException.ThrowIfNull(v);
        if (rows <= 0 || columns <= 0 || (long)rows * columns != v.Count)
            throw new ArgumentException($"A vector of length {v.Count} cannot be read into a {rows} by {columns} matrix.");
        var data = new double[rows * columns];
        for (var j = 0; j < columns; j++)
            for (var i = 0; i < rows; i++)
                data[i * columns + j] = v[j * rows + i];
        return new DenseMatrix(rows, columns, data);
    }

    /// <summary>(P ⊗ Q) v without forming P ⊗ Q: with V = unvec(v) of size cols(Q) × cols(P), the product is vec(Q V Pᵀ).</summary>
    public static double[] ApplyProduct(DenseMatrix p, DenseMatrix q, IReadOnlyList<double> v)
    {
        ArgumentNullException.ThrowIfNull(p);
        ArgumentNullException.ThrowIfNull(q);
        ArgumentNullException.ThrowIfNull(v);
        if ((long)p.Columns * q.Columns != v.Count)
            throw new ArgumentException($"P ⊗ Q has {(long)p.Columns * q.Columns} columns but the vector has {v.Count} entries.");
        var x = Unvec(v, q.Columns, p.Columns);
        return Vec(q * x * p.Transpose());
    }
}
