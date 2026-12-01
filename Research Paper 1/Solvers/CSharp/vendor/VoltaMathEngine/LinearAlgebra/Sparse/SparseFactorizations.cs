using System.Globalization;

namespace VoltaMathEngine.LinearAlgebra.Sparse;

public enum SparseFactorStatus { Factored, Singular, NotPositiveDefinite, NotSquare, NotSymmetric }

/// <summary>
/// What a sparse factorization cost and how its pivots looked. Fill is the number of factor entries beyond the entries of A they replace.
/// OffDiagonalPivots counts the steps where partial pivoting took a row other than the diagonal one; Growth is max|U| / max|A|.
/// </summary>
public sealed record SparseFactorStatistics(
    string Method,
    string Ordering,
    int Dimension,
    int MatrixEntries,
    int FactorEntries,
    int Fill,
    double MinimumPivot,
    double MaximumPivot,
    int OffDiagonalPivots,
    double Growth,
    double PivotThreshold)
{
    public string Describe() => FormattableString.Invariant(
        $"{Method}, {Ordering} ordering: {FactorEntries} factor entries for {MatrixEntries} in A (fill {Fill}); pivots |·| from {MinimumPivot:G6} to {MaximumPivot:G6}")
        + (Method.Contains("LU", StringComparison.Ordinal) ? FormattableString.Invariant($", {OffDiagonalPivots} off-diagonal pivots, growth {Growth:G4}") : "");
}

public sealed record SparseFactorResult<T>(SparseFactorStatus Status, T? Factor, SparseFactorStatistics? Statistics, int FailedStep, string Message) where T : class
{
    public bool IsOk => Status == SparseFactorStatus.Factored;

    internal static SparseFactorResult<T> Fail(SparseFactorStatus status, string message, int step = 0) => new(status, null, null, step, message);
}

/// <summary>
/// Sparse Cholesky P A Pᵀ = L Lᵀ by the up-looking method: the elimination tree gives the pattern of each row of L, so the symbolic count and the numeric
/// factorization touch only the entries of L. A non-positive pivot stops the factorization and names the step.
/// </summary>
public sealed class SparseCholesky
{
    private readonly int[] _order;
    private readonly int[] _lp;
    private readonly int[] _li;
    private readonly double[] _lx;

    private SparseCholesky(int[] order, int[] lp, int[] li, double[] lx)
    {
        _order = order;
        _lp = lp;
        _li = li;
        _lx = lx;
    }

    public int Dimension => _order.Length;

    public int FactorEntries => _lp[^1];

    public static SparseFactorResult<SparseCholesky> Factor(CsrMatrix a, SparseOrderingKind ordering = SparseOrderingKind.MinimumDegree)
    {
        if (!a.IsSquare) return SparseFactorResult<SparseCholesky>.Fail(SparseFactorStatus.NotSquare, "Cholesky needs a square matrix.");
        if (!a.IsSymmetric(1e-12 * Math.Max(a.MaxAbs(), 1e-300)))
            return SparseFactorResult<SparseCholesky>.Fail(SparseFactorStatus.NotSymmetric, "Cholesky needs a symmetric matrix; use sparse LU.");
        var ord = SparseOrderings.Compute(a, ordering);
        var c = ordering == SparseOrderingKind.Natural ? a : a.Permute(ord.Order);
        var n = c.Rows;
        var ptr = c.PointerArray;
        var col = c.ColumnArray;
        var val = c.ValueArray;
        var parent = EliminationTree(c);
        var stack = new int[n];
        var path = new int[n];
        var mark = new int[n];
        Array.Fill(mark, -1);
        var counts = new int[n];
        var lower = 0;
        for (var k = 0; k < n; k++)
        {
            var top = RowPattern(c, k, parent, stack, path, mark);
            for (var t = top; t < n; t++) counts[stack[t]]++;
            counts[k]++;
            for (var p = ptr[k]; p < ptr[k + 1]; p++) if (col[p] <= k) lower++;
        }
        var lp = new int[n + 1];
        for (var k = 0; k < n; k++) lp[k + 1] = lp[k] + counts[k];
        var li = new int[lp[n]];
        var lx = new double[lp[n]];
        var next = (int[])lp.Clone();
        var x = new double[n];
        Array.Fill(mark, -1);
        double minPivot = double.PositiveInfinity, maxPivot = 0;
        for (var k = 0; k < n; k++)
        {
            var top = RowPattern(c, k, parent, stack, path, mark);
            x[k] = 0;
            for (var p = ptr[k]; p < ptr[k + 1]; p++) if (col[p] <= k) x[col[p]] = val[p];
            var d = x[k];
            x[k] = 0;
            for (var t = top; t < n; t++)
            {
                var i = stack[t];
                var lki = x[i] / lx[lp[i]];
                x[i] = 0;
                for (var p = lp[i] + 1; p < next[i]; p++) x[li[p]] -= lx[p] * lki;
                d -= lki * lki;
                li[next[i]] = k;
                lx[next[i]++] = lki;
            }
            if (!(d > 0) || !double.IsFinite(d))
                return SparseFactorResult<SparseCholesky>.Fail(SparseFactorStatus.NotPositiveDefinite, string.Create(CultureInfo.InvariantCulture,
                    $"The matrix is not positive definite: the pivot at step {k + 1} (original index {ord.Order[k] + 1}) is {d:G6}."), k + 1);
            var pivot = Math.Sqrt(d);
            minPivot = Math.Min(minPivot, pivot);
            maxPivot = Math.Max(maxPivot, pivot);
            li[next[k]] = k;
            lx[next[k]++] = pivot;
        }
        var stats = new SparseFactorStatistics("sparse Cholesky (up-looking)", ord.Name, n, a.StoredCount, lp[n], lp[n] - lower, minPivot, maxPivot, 0, 1, 1);
        return new(SparseFactorStatus.Factored, new SparseCholesky(ord.Order, lp, li, lx), stats, 0, stats.Describe());
    }

    /// <summary>The number of entries of L for this ordering, from the elimination tree alone.</summary>
    public static int SymbolicFactorEntries(CsrMatrix a, IReadOnlyList<int> order)
    {
        var c = a.Permute(order);
        var n = c.Rows;
        var parent = EliminationTree(c);
        var stack = new int[n];
        var path = new int[n];
        var mark = new int[n];
        Array.Fill(mark, -1);
        var total = 0;
        for (var k = 0; k < n; k++) total += n - RowPattern(c, k, parent, stack, path, mark) + 1;
        return total;
    }

    public double[] Solve(IReadOnlyList<double> b)
    {
        var n = Dimension;
        if (b.Count != n) throw new ArgumentException($"The right-hand side needs {n} entries.", nameof(b));
        var y = new double[n];
        for (var k = 0; k < n; k++) y[k] = b[_order[k]];
        for (var j = 0; j < n; j++)
        {
            y[j] /= _lx[_lp[j]];
            for (var p = _lp[j] + 1; p < _lp[j + 1]; p++) y[_li[p]] -= _lx[p] * y[j];
        }
        for (var j = n - 1; j >= 0; j--)
        {
            for (var p = _lp[j] + 1; p < _lp[j + 1]; p++) y[j] -= _lx[p] * y[_li[p]];
            y[j] /= _lx[_lp[j]];
        }
        var x = new double[n];
        for (var k = 0; k < n; k++) x[_order[k]] = y[k];
        return x;
    }

    /// <summary>The elimination tree of a symmetric matrix from its lower triangle, by Liu's algorithm with path compression through ancestors.</summary>
    internal static int[] EliminationTree(CsrMatrix c)
    {
        var n = c.Rows;
        var ptr = c.PointerArray;
        var col = c.ColumnArray;
        var parent = new int[n];
        var ancestor = new int[n];
        for (var k = 0; k < n; k++)
        {
            parent[k] = -1;
            ancestor[k] = -1;
            for (var p = ptr[k]; p < ptr[k + 1]; p++)
            {
                var i = col[p];
                while (i != -1 && i < k)
                {
                    var inext = ancestor[i];
                    ancestor[i] = k;
                    if (inext == -1) parent[i] = k;
                    i = inext;
                }
            }
        }
        return parent;
    }

    /// <summary>The columns of row k of L below the diagonal, in topological order in stack[top..n−1], found by walking up the elimination tree.</summary>
    private static int RowPattern(CsrMatrix c, int k, int[] parent, int[] stack, int[] path, int[] mark)
    {
        var n = c.Rows;
        var ptr = c.PointerArray;
        var col = c.ColumnArray;
        var top = n;
        mark[k] = k;
        for (var p = ptr[k]; p < ptr[k + 1]; p++)
        {
            var i = col[p];
            if (i > k) continue;
            var len = 0;
            while (i != -1 && mark[i] != k)
            {
                path[len++] = i;
                mark[i] = k;
                i = parent[i];
            }
            while (len > 0) stack[--top] = path[--len];
        }
        return top;
    }
}

/// <summary>
/// Sparse LU P A Q = L U by the left-looking method of Gilbert and Peierls: each column of L and U comes from a sparse triangular solve whose pattern is
/// found by depth-first search, so the work is proportional to the arithmetic. Rows are chosen by threshold partial pivoting (threshold 1 is strict partial
/// pivoting; a smaller threshold keeps the diagonal when it is within that fraction of the largest candidate). Columns follow the chosen ordering.
/// </summary>
public sealed class SparseLu
{
    private readonly int[] _pinv;
    private readonly int[] _q;
    private readonly int[] _lp;
    private readonly int[] _li;
    private readonly double[] _lx;
    private readonly int[] _up;
    private readonly int[] _ui;
    private readonly double[] _ux;

    private SparseLu(int[] pinv, int[] q, int[] lp, int[] li, double[] lx, int[] up, int[] ui, double[] ux)
    {
        (_pinv, _q, _lp, _li, _lx, _up, _ui, _ux) = (pinv, q, lp, li, lx, up, ui, ux);
    }

    public int Dimension => _q.Length;

    /// <summary>The relative pivot size below which a step is reported as numerically singular.</summary>
    public const double SingularThreshold = 1e-14;

    public static SparseFactorResult<SparseLu> Factor(CsrMatrix a, SparseOrderingKind ordering = SparseOrderingKind.MinimumDegree, double pivotThreshold = 1.0)
    {
        if (!a.IsSquare) return SparseFactorResult<SparseLu>.Fail(SparseFactorStatus.NotSquare, "LU needs a square matrix.");
        if (!(pivotThreshold > 0 && pivotThreshold <= 1)) throw new ArgumentOutOfRangeException(nameof(pivotThreshold), "The pivot threshold lies in (0, 1].");
        var n = a.Rows;
        var ord = SparseOrderings.Compute(a, ordering);
        var q = ord.Order;
        var csc = a.ToCsc();
        var ap = csc.PointerArray;
        var ai = csc.RowArray;
        var ax = csc.ValueArray;
        var scale = Math.Max(a.MaxAbs(), 1e-300);
        var pinv = new int[n];
        Array.Fill(pinv, -1);
        var lp = new int[n + 1];
        var up = new int[n + 1];
        var li = new List<int>(4 * a.StoredCount + n);
        var lx = new List<double>(4 * a.StoredCount + n);
        var ui = new List<int>(4 * a.StoredCount + n);
        var ux = new List<double>(4 * a.StoredCount + n);
        var x = new double[n];
        var xi = new int[n];
        var stack = new int[n];
        var pstack = new int[n];
        var marked = new bool[n];
        double minPivot = double.PositiveInfinity, maxPivot = 0, maxU = 0;
        var offDiagonal = 0;
        for (var k = 0; k < n; k++)
        {
            lp[k] = li.Count;
            up[k] = ui.Count;
            var column = q[k];
            var top = n;
            for (var p = ap[column]; p < ap[column + 1]; p++)
                if (!marked[ai[p]]) top = Dfs(ai[p], top, lp, li, pinv, xi, stack, pstack, marked);
            for (var t = top; t < n; t++)
            {
                marked[xi[t]] = false;
                x[xi[t]] = 0;
            }
            for (var p = ap[column]; p < ap[column + 1]; p++) x[ai[p]] = ax[p];
            for (var t = top; t < n; t++)
            {
                var j = xi[t];
                var jj = pinv[j];
                if (jj < 0) continue;
                var xj = x[j];
                for (var p = lp[jj] + 1; p < lp[jj + 1]; p++) x[li[p]] -= lx[p] * xj;
            }
            var ipiv = -1;
            var largest = -1.0;
            for (var t = top; t < n; t++)
            {
                var i = xi[t];
                if (pinv[i] < 0)
                {
                    if (Math.Abs(x[i]) > largest)
                    {
                        largest = Math.Abs(x[i]);
                        ipiv = i;
                    }
                }
                else
                {
                    ui.Add(pinv[i]);
                    ux.Add(x[i]);
                    maxU = Math.Max(maxU, Math.Abs(x[i]));
                }
            }
            if (ipiv < 0 || largest <= SingularThreshold * scale)
                return SparseFactorResult<SparseLu>.Fail(SparseFactorStatus.Singular,
                    ipiv < 0
                        ? FormattableString.Invariant($"The matrix is structurally singular: column {column + 1} has no candidate pivot at step {k + 1}.")
                        : FormattableString.Invariant($"The matrix is numerically singular: the largest candidate pivot at step {k + 1} (column {column + 1}) is {largest:G6}, below {SingularThreshold:G2}·max|A|."),
                    k + 1);
            if (pinv[column] < 0 && Math.Abs(x[column]) >= pivotThreshold * largest) ipiv = column;
            if (ipiv != column) offDiagonal++;
            var pivot = x[ipiv];
            minPivot = Math.Min(minPivot, Math.Abs(pivot));
            maxPivot = Math.Max(maxPivot, Math.Abs(pivot));
            maxU = Math.Max(maxU, Math.Abs(pivot));
            ui.Add(k);
            ux.Add(pivot);
            pinv[ipiv] = k;
            li.Add(ipiv);
            lx.Add(1);
            for (var t = top; t < n; t++)
            {
                var i = xi[t];
                if (pinv[i] >= 0) continue;
                li.Add(i);
                lx.Add(x[i] / pivot);
                x[i] = 0;
            }
        }
        lp[n] = li.Count;
        up[n] = ui.Count;
        var liArray = li.ToArray();
        for (var p = 0; p < liArray.Length; p++) liArray[p] = pinv[liArray[p]];
        var entries = lp[n] + up[n] - n;
        var stats = new SparseFactorStatistics("sparse LU (left-looking, threshold partial pivoting)", ord.Name, n, a.StoredCount, entries, entries - a.StoredCount,
            minPivot, maxPivot, offDiagonal, maxU / scale, pivotThreshold);
        return new(SparseFactorStatus.Factored, new SparseLu(pinv, q, lp, liArray, [.. lx], up, [.. ui], [.. ux]), stats, 0, stats.Describe());
    }

    public double[] Solve(IReadOnlyList<double> b)
    {
        var n = Dimension;
        if (b.Count != n) throw new ArgumentException($"The right-hand side needs {n} entries.", nameof(b));
        var y = new double[n];
        for (var i = 0; i < n; i++) y[_pinv[i]] = b[i];
        for (var j = 0; j < n; j++)
            for (var p = _lp[j] + 1; p < _lp[j + 1]; p++) y[_li[p]] -= _lx[p] * y[j];
        for (var j = n - 1; j >= 0; j--)
        {
            y[j] /= _ux[_up[j + 1] - 1];
            for (var p = _up[j]; p < _up[j + 1] - 1; p++) y[_ui[p]] -= _ux[p] * y[j];
        }
        var x = new double[n];
        for (var k = 0; k < n; k++) x[_q[k]] = y[k];
        return x;
    }

    /// <summary>Depth-first search from row j through the columns of L finished so far; finished nodes go to xi[--top], giving a topological order.</summary>
    private static int Dfs(int j, int top, int[] lp, List<int> li, int[] pinv, int[] xi, int[] stack, int[] pstack, bool[] marked)
    {
        var head = 0;
        stack[0] = j;
        while (head >= 0)
        {
            j = stack[head];
            var jj = pinv[j];
            if (!marked[j])
            {
                marked[j] = true;
                pstack[head] = jj < 0 ? 0 : lp[jj];
            }
            var done = true;
            var end = jj < 0 ? 0 : lp[jj + 1];
            for (var p = pstack[head]; p < end; p++)
            {
                var i = li[p];
                if (marked[i]) continue;
                pstack[head] = p;
                stack[++head] = i;
                done = false;
                break;
            }
            if (done)
            {
                head--;
                xi[--top] = j;
            }
        }
        return top;
    }
}
