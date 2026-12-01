using System.Globalization;

namespace VoltaMathEngine.LinearAlgebra.Sparse;

/// <summary>
/// The code given when an operation would have to form the dense matrix and the dense size is above the limit, or when the operation has no sparse form
/// and the caller did not allow densification.
/// </summary>
public static class SparseCodes
{
    public const string RequiresDense = "unsupported:sparse-op-requires-dense";
    public const string ResourceLimited = "resource-limited";
}

/// <summary>A sparse operation that cannot go ahead; the message starts with its code.</summary>
public sealed class SparseException(string message) : Exception(message);

/// <summary>
/// What forming the dense matrix would cost, worked out before anything is allocated. An operation that has no sparse form calls this first and refuses
/// when <see cref="Allowed"/> is false.
/// </summary>
public sealed record DensificationPreflight(int Rows, int Columns, long Entries, long Bytes, long Limit)
{
    public bool Allowed => Entries <= Limit;

    public string Describe() => string.Create(CultureInfo.InvariantCulture,
        $"the dense form is {Rows} × {Columns} = {Entries} entries ({Bytes / 1048576.0:G3} MiB of doubles); the limit is {Limit} entries");
}

/// <summary>
/// Structural facts about a stored matrix. A structural zero is a position with no stored entry; a stored zero is an entry kept in the structure whose
/// value happens to be 0. The two are counted apart, and no operation drops a stored zero unless it says so.
/// </summary>
public sealed record SparseStructure(
    int Rows,
    int Columns,
    int Stored,
    int StoredZeros,
    int LowerBandwidth,
    int UpperBandwidth,
    bool StructurallySymmetric,
    bool DiagonalStored)
{
    public double Density => Rows == 0 || Columns == 0 ? 0 : Stored / ((double)Rows * Columns);
}

/// <summary>
/// Coordinate storage: a list of (row, column, value) triples with 0-based indices. Duplicates are allowed here and are summed when the matrix is converted
/// to compressed form; the conversion reports how many were summed. An explicit 0 is kept as a stored zero.
/// </summary>
public sealed class CooMatrix
{
    private readonly List<int> _rows = [];
    private readonly List<int> _columns = [];
    private readonly List<double> _values = [];

    public CooMatrix(int rows, int columns)
    {
        if (rows < 0 || columns < 0) throw new ArgumentOutOfRangeException(nameof(rows), "The dimensions must not be negative.");
        Rows = rows;
        Columns = columns;
    }

    public int Rows { get; }

    public int Columns { get; }

    /// <summary>The number of triples, duplicates included.</summary>
    public int EntryCount => _values.Count;

    public void Add(int row, int column, double value)
    {
        if ((uint)row >= (uint)Rows || (uint)column >= (uint)Columns)
            throw new ArgumentOutOfRangeException(nameof(row), string.Create(CultureInfo.InvariantCulture, $"The entry ({row}, {column}) is outside a {Rows} × {Columns} matrix; indices start at 0."));
        if (!double.IsFinite(value)) throw new ArgumentException("A stored value must be finite.", nameof(value));
        _rows.Add(row);
        _columns.Add(column);
        _values.Add(value);
    }

    public IEnumerable<(int Row, int Column, double Value)> Entries()
    {
        for (var k = 0; k < _values.Count; k++) yield return (_rows[k], _columns[k], _values[k]);
    }

    /// <summary>Compressed sparse row form. Entries at the same position are summed, and the count of summed duplicates is kept on the result.</summary>
    public CsrMatrix ToCsr()
    {
        var count = new int[Rows + 1];
        foreach (var r in _rows) count[r + 1]++;
        for (var i = 0; i < Rows; i++) count[i + 1] += count[i];
        var next = (int[])count.Clone();
        var columns = new int[_values.Count];
        var values = new double[_values.Count];
        for (var k = 0; k < _values.Count; k++)
        {
            var p = next[_rows[k]]++;
            columns[p] = _columns[k];
            values[p] = _values[k];
        }
        // Sort each row by column and sum duplicates in place.
        var pointers = new int[Rows + 1];
        var write = 0;
        var duplicates = 0;
        for (var i = 0; i < Rows; i++)
        {
            var start = count[i];
            var end = count[i + 1];
            Array.Sort(columns, values, start, end - start);
            pointers[i] = write;
            for (var p = start; p < end; p++)
            {
                if (write > pointers[i] && columns[write - 1] == columns[p]) { values[write - 1] += values[p]; duplicates++; continue; }
                columns[write] = columns[p];
                values[write] = values[p];
                write++;
            }
        }
        pointers[Rows] = write;
        return new CsrMatrix(Rows, Columns, pointers, columns[..write], values[..write], duplicates);
    }

    public CscMatrix ToCsc() => ToCsr().ToCsc();
}

/// <summary>
/// Compressed sparse row storage with 0-based indices. Within each row the column indices are strictly increasing, so there are no duplicates. Every
/// conversion to another format is an explicit call.
/// </summary>
public sealed class CsrMatrix
{
    /// <summary>The default limit on dense entries before an operation that needs the dense form refuses: 4·10⁶ entries, 32 MiB of doubles.</summary>
    public const long DefaultDenseLimit = 4_000_000;

    private readonly int[] _pointers;
    private readonly int[] _columns;
    private readonly double[] _values;

    internal CsrMatrix(int rows, int columns, int[] pointers, int[] columnIndices, double[] values, int duplicatesSummed = 0)
    {
        Rows = rows;
        Columns = columns;
        _pointers = pointers;
        _columns = columnIndices;
        _values = values;
        DuplicatesSummed = duplicatesSummed;
    }

    public int Rows { get; }

    public int Columns { get; }

    public bool IsSquare => Rows == Columns;

    /// <summary>How many stored entries there are, stored zeros included.</summary>
    public int StoredCount => _values.Length;

    /// <summary>How many duplicate coordinate entries were summed when this matrix was built.</summary>
    public int DuplicatesSummed { get; }

    public ReadOnlySpan<int> RowPointers => _pointers;

    public ReadOnlySpan<int> ColumnIndices => _columns;

    public ReadOnlySpan<double> Values => _values;

    internal int[] PointerArray => _pointers;

    internal int[] ColumnArray => _columns;

    internal double[] ValueArray => _values;

    /// <summary>The position of entry (i, j) in the value array, or −1 when (i, j) is a structural zero.</summary>
    public int Find(int row, int column)
    {
        var index = Array.BinarySearch(_columns, _pointers[row], _pointers[row + 1] - _pointers[row], column);
        return index >= 0 ? index : -1;
    }

    public bool IsStored(int row, int column) => Find(row, column) >= 0;

    /// <summary>The value at (i, j); 0 for a structural zero, so use <see cref="IsStored"/> to tell the two kinds of zero apart.</summary>
    public double this[int row, int column] => Find(row, column) is var p and >= 0 ? _values[p] : 0;

    public static CsrMatrix Identity(int n)
    {
        var pointers = new int[n + 1];
        var columns = new int[n];
        var values = new double[n];
        for (var i = 0; i < n; i++) { pointers[i + 1] = i + 1; columns[i] = i; values[i] = 1; }
        return new(n, n, pointers, columns, values);
    }

    /// <summary>The sparse form of a dense matrix: only entries with |a_ij| above <paramref name="dropTolerance"/> are stored (exact zeros are not stored at the default 0).</summary>
    public static CsrMatrix FromDense(DenseMatrix a, double dropTolerance = 0)
    {
        var coo = new CooMatrix(a.Rows, a.Columns);
        for (var i = 0; i < a.Rows; i++)
            for (var j = 0; j < a.Columns; j++)
                if (Math.Abs(a[i, j]) > dropTolerance) coo.Add(i, j, a[i, j]);
        return coo.ToCsr();
    }

    public static CsrMatrix FromRows(params double[][] rows) => FromDense(DenseMatrix.FromRows(rows));

    public SparseStructure Structure()
    {
        var lower = 0;
        var upper = 0;
        var zeros = 0;
        var diagonal = IsSquare;
        for (var i = 0; i < Rows; i++)
        {
            var hasDiagonal = false;
            for (var p = _pointers[i]; p < _pointers[i + 1]; p++)
            {
                var j = _columns[p];
                if (_values[p] == 0) zeros++;
                if (j == i) hasDiagonal = true;
                lower = Math.Max(lower, i - j);
                upper = Math.Max(upper, j - i);
            }
            if (i < Columns && !hasDiagonal) diagonal = false;
        }
        var symmetric = IsSquare;
        if (symmetric)
            for (var i = 0; i < Rows && symmetric; i++)
                for (var p = _pointers[i]; p < _pointers[i + 1]; p++)
                    if (!IsStored(_columns[p], i)) { symmetric = false; break; }
        return new(Rows, Columns, StoredCount, zeros, lower, upper, symmetric, diagonal);
    }

    /// <summary>Whether A equals its transpose within an absolute tolerance, structural zeros counting as 0.</summary>
    public bool IsSymmetric(double tolerance = 0)
    {
        if (!IsSquare) return false;
        for (var i = 0; i < Rows; i++)
            for (var p = _pointers[i]; p < _pointers[i + 1]; p++)
                if (Math.Abs(_values[p] - this[_columns[p], i]) > tolerance) return false;
        return true;
    }

    public double[] Multiply(IReadOnlyList<double> x)
    {
        if (x.Count != Columns) throw new ArgumentException($"The vector needs {Columns} entries.", nameof(x));
        var y = new double[Rows];
        for (var i = 0; i < Rows; i++)
        {
            var s = 0.0;
            for (var p = _pointers[i]; p < _pointers[i + 1]; p++) s += _values[p] * x[_columns[p]];
            y[i] = s;
        }
        return y;
    }

    public double[] MultiplyTransposed(IReadOnlyList<double> x)
    {
        if (x.Count != Rows) throw new ArgumentException($"The vector needs {Rows} entries.", nameof(x));
        var y = new double[Columns];
        for (var i = 0; i < Rows; i++)
            for (var p = _pointers[i]; p < _pointers[i + 1]; p++) y[_columns[p]] += _values[p] * x[i];
        return y;
    }

    /// <summary>The diagonal entries; a missing diagonal is a structural zero and reads as 0.</summary>
    public double[] Diagonal()
    {
        var d = new double[Math.Min(Rows, Columns)];
        for (var i = 0; i < d.Length; i++) d[i] = this[i, i];
        return d;
    }

    public double MaxAbs() => _values.Length == 0 ? 0 : _values.Max(Math.Abs);

    public CscMatrix ToCsc()
    {
        var t = Transpose();
        return new CscMatrix(Rows, Columns, t._pointers, t._columns, t._values);
    }

    public CooMatrix ToCoo()
    {
        var coo = new CooMatrix(Rows, Columns);
        for (var i = 0; i < Rows; i++)
            for (var p = _pointers[i]; p < _pointers[i + 1]; p++) coo.Add(i, _columns[p], _values[p]);
        return coo;
    }

    public CsrMatrix Transpose()
    {
        var count = new int[Columns + 1];
        foreach (var j in _columns) count[j + 1]++;
        for (var j = 0; j < Columns; j++) count[j + 1] += count[j];
        var next = (int[])count.Clone();
        var rows = new int[_values.Length];
        var values = new double[_values.Length];
        for (var i = 0; i < Rows; i++)
            for (var p = _pointers[i]; p < _pointers[i + 1]; p++)
            {
                var q = next[_columns[p]]++;
                rows[q] = i;
                values[q] = _values[p];
            }
        return new(Columns, Rows, count, rows, values);
    }

    /// <summary>A + shift·I. Diagonal positions that were structural zeros become stored entries.</summary>
    public CsrMatrix AddDiagonal(double shift)
    {
        if (!IsSquare) throw new InvalidOperationException("Only a square matrix has a diagonal to shift.");
        var coo = ToCoo();
        for (var i = 0; i < Rows; i++) coo.Add(i, i, shift);
        var result = coo.ToCsr();
        return new(result.Rows, result.Columns, result._pointers, result._columns, result._values);
    }

    /// <summary>The cost of the dense form, worked out without allocating it.</summary>
    public DensificationPreflight Preflight(long limit = DefaultDenseLimit)
    {
        var entries = (long)Rows * Columns;
        return new(Rows, Columns, entries, entries * sizeof(double), limit);
    }

    /// <summary>The dense form. It refuses with <see cref="SparseCodes.RequiresDense"/> and the dense size when the preflight is over the limit.</summary>
    public DenseMatrix ToDense(long limit = DefaultDenseLimit)
    {
        var preflight = Preflight(limit);
        if (!preflight.Allowed) throw new SparseException($"{SparseCodes.RequiresDense}: {preflight.Describe()}.");
        var data = new double[(long)Rows * Columns];
        for (var i = 0; i < Rows; i++)
            for (var p = _pointers[i]; p < _pointers[i + 1]; p++) data[(long)i * Columns + _columns[p]] = _values[p];
        return new DenseMatrix(Rows, Columns, data);
    }

    /// <summary>The symmetric permutation P A Pᵀ, where <paramref name="order"/>[k] is the old index placed at position k.</summary>
    public CsrMatrix Permute(IReadOnlyList<int> order)
    {
        if (!IsSquare || order.Count != Rows) throw new ArgumentException("A symmetric permutation needs a square matrix and one index per row.", nameof(order));
        var inverse = Inverse(order);
        var coo = new CooMatrix(Rows, Columns);
        for (var i = 0; i < Rows; i++)
            for (var p = _pointers[i]; p < _pointers[i + 1]; p++) coo.Add(inverse[i], inverse[_columns[p]], _values[p]);
        return coo.ToCsr();
    }

    internal static int[] Inverse(IReadOnlyList<int> order)
    {
        var inverse = new int[order.Count];
        Array.Fill(inverse, -1);
        for (var k = 0; k < order.Count; k++)
        {
            if ((uint)order[k] >= (uint)order.Count || inverse[order[k]] >= 0) throw new ArgumentException("The ordering is not a permutation.", nameof(order));
            inverse[order[k]] = k;
        }
        return inverse;
    }
}

/// <summary>Compressed sparse column storage with 0-based indices and strictly increasing row indices within each column.</summary>
public sealed class CscMatrix
{
    private readonly int[] _pointers;
    private readonly int[] _rows;
    private readonly double[] _values;

    internal CscMatrix(int rows, int columns, int[] pointers, int[] rowIndices, double[] values)
    {
        Rows = rows;
        Columns = columns;
        _pointers = pointers;
        _rows = rowIndices;
        _values = values;
    }

    public int Rows { get; }

    public int Columns { get; }

    public int StoredCount => _values.Length;

    public ReadOnlySpan<int> ColumnPointers => _pointers;

    public ReadOnlySpan<int> RowIndices => _rows;

    public ReadOnlySpan<double> Values => _values;

    internal int[] PointerArray => _pointers;

    internal int[] RowArray => _rows;

    internal double[] ValueArray => _values;

    public double this[int row, int column] => Array.BinarySearch(_rows, _pointers[column], _pointers[column + 1] - _pointers[column], row) is var p and >= 0 ? _values[p] : 0;

    public double[] Multiply(IReadOnlyList<double> x)
    {
        if (x.Count != Columns) throw new ArgumentException($"The vector needs {Columns} entries.", nameof(x));
        var y = new double[Rows];
        for (var j = 0; j < Columns; j++)
            for (var p = _pointers[j]; p < _pointers[j + 1]; p++) y[_rows[p]] += _values[p] * x[j];
        return y;
    }

    public CsrMatrix ToCsr() => new CsrMatrix(Columns, Rows, _pointers, _rows, _values).Transpose();
}
