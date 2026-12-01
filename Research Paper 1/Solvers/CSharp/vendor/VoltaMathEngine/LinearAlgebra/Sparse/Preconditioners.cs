using System.Globalization;

namespace VoltaMathEngine.LinearAlgebra.Sparse;

public enum PreconditionerKind { Jacobi, Ssor, Ilu0, Ilut, Ic0 }

/// <summary>
/// Settings for building a preconditioner. Omega is the SSOR relaxation factor in (0, 2). DropTolerance and Fill are ILUT's τ and p: in each row an entry
/// is dropped when it is below τ times the row's 2-norm, and at most p entries are kept in each of the L and U parts. With AllowShift, a breakdown is
/// retried on A + α·s·I for α = 10⁻³, 10⁻², 10⁻¹ and 1 in turn, where s is the largest |aᵢᵢ| (or the largest |aᵢⱼ| when the diagonal is all zero), in the
/// manner of Manteuffel's shifted incomplete factorization; the shift that worked is reported.
/// </summary>
public sealed record PreconditionerOptions(double Omega = 1.0, double DropTolerance = 1e-3, int Fill = 10, bool AllowShift = true);

/// <summary>An approximation M of A applied as z = M⁻¹ r.</summary>
public interface IPreconditioner
{
    int Dimension { get; }

    /// <summary>Whether M is symmetric when A is, which conjugate gradients needs.</summary>
    bool PreservesSymmetry { get; }

    double[] Apply(IReadOnlyList<double> r);
}

/// <summary>
/// What was built. A breakdown names the 1-based elimination step and row where the pivot vanished. A nonzero Shift means the preconditioner approximates
/// A + Shift·I, not A, and the result that uses it is conditional on that.
/// </summary>
public sealed record PreconditionerReport(PreconditionerKind Kind, string Name, string Parameters, bool Built, double Shift, string? Breakdown, int Attempts, int FactorEntries)
{
    public bool Shifted => Shift != 0;

    public string Describe() => !Built
        ? $"{Name} ({Parameters}) could not be built: {Breakdown}"
        : Shifted
            ? string.Create(CultureInfo.InvariantCulture, $"{Name} ({Parameters}) broke down on A ({Breakdown}), so it was built for A + {Shift:G3}·I after {Attempts} attempts; it approximates the shifted matrix")
            : string.Create(CultureInfo.InvariantCulture, $"{Name} ({Parameters}), {FactorEntries} stored entries in its factors");
}

public sealed record PreconditionerBuild(IPreconditioner? Preconditioner, PreconditionerReport Report);

/// <summary>
/// Builds the classical preconditioners from a sparse matrix (Saad, Iterative Methods for Sparse Linear Systems, 2nd ed., §10.2 to §10.4). Each build either
/// succeeds on A, succeeds on a reported diagonal shift of A, or fails with the step where the pivot vanished. A zero diagonal breaks ILU(0) and IC(0)
/// at its row, since neither pivots.
/// </summary>
public static class Preconditioners
{
    private static readonly double[] ShiftFactors = [1e-3, 1e-2, 1e-1, 1];

    /// <summary>A pivot at or below this multiple of the reference scale counts as zero.</summary>
    private const double PivotFloor = 1e-14;

    public static string NameOf(PreconditionerKind kind) => kind switch
    {
        PreconditionerKind.Jacobi => "Jacobi",
        PreconditionerKind.Ssor => "SSOR",
        PreconditionerKind.Ilu0 => "ILU(0)",
        PreconditionerKind.Ilut => "ILUT",
        _ => "IC(0)",
    };

    public static PreconditionerBuild Build(CsrMatrix a, PreconditionerKind kind, PreconditionerOptions? options = null)
    {
        options ??= new PreconditionerOptions();
        if (!a.IsSquare) throw new ArgumentException("A preconditioner needs a square matrix.", nameof(a));
        var parameters = kind switch
        {
            PreconditionerKind.Ssor => string.Create(CultureInfo.InvariantCulture, $"ω = {options.Omega:G4}"),
            PreconditionerKind.Ilut => string.Create(CultureInfo.InvariantCulture, $"τ = {options.DropTolerance:G3}, p = {options.Fill}"),
            _ => "no parameters",
        };
        var name = NameOf(kind);
        if (kind == PreconditionerKind.Ssor && !(options.Omega > 0 && options.Omega < 2)) throw new ArgumentException("The SSOR factor ω must lie strictly between 0 and 2.", nameof(options));
        if (kind == PreconditionerKind.Ilut && (!(options.DropTolerance >= 0) || options.Fill < 0)) throw new ArgumentException("ILUT needs τ ≥ 0 and p ≥ 0.", nameof(options));
        if (kind == PreconditionerKind.Ic0 && !a.IsSymmetric(1e-12 * Math.Max(1, a.MaxAbs())))
            return new(null, new(kind, name, parameters, false, 0, "IC(0) needs a symmetric matrix, and this one is not symmetric", 0, 0));

        var diagonalScale = a.Diagonal().Select(Math.Abs).DefaultIfEmpty(0).Max();
        var scale = diagonalScale > 0 ? diagonalScale : a.MaxAbs();
        if (scale == 0) return new(null, new(kind, name, parameters, false, 0, "the matrix is zero", 0, 0));

        var first = Attempt(a, kind, options, scale, out var breakdown);
        if (first is not null) return new(first, new(kind, name, parameters, true, 0, null, 1, Entries(first)));
        if (!options.AllowShift) return new(null, new(kind, name, parameters, false, 0, breakdown, 1, 0));
        var attempts = 1;
        foreach (var factor in ShiftFactors)
        {
            attempts++;
            var shift = factor * scale;
            var shifted = Attempt(a.AddDiagonal(shift), kind, options, scale, out _);
            if (shifted is not null) return new(shifted, new(kind, name, parameters, true, shift, breakdown, attempts, Entries(shifted)));
        }
        return new(null, new(kind, name, parameters, false, 0, $"{breakdown}; the shifted retries up to A + {scale:G3}·I also broke down", attempts, 0));
    }

    private static int Entries(IPreconditioner p) => p switch
    {
        JacobiPreconditioner j => j.Dimension,
        SsorPreconditioner s => s.Dimension,
        LuPreconditioner lu => lu.StoredEntries,
        CholeskyPreconditioner c => c.StoredEntries,
        _ => 0,
    };

    private static IPreconditioner? Attempt(CsrMatrix a, PreconditionerKind kind, PreconditionerOptions options, double scale, out string? breakdown)
    {
        breakdown = null;
        var floor = PivotFloor * scale;
        switch (kind)
        {
            case PreconditionerKind.Jacobi:
            case PreconditionerKind.Ssor:
                {
                    var d = a.Diagonal();
                    for (var i = 0; i < d.Length; i++)
                        if (!(Math.Abs(d[i]) > floor)) { breakdown = Step(i, "the diagonal entry is zero"); return null; }
                    return kind == PreconditionerKind.Jacobi ? new JacobiPreconditioner(d) : new SsorPreconditioner(a, d, options.Omega);
                }
            case PreconditionerKind.Ilu0: return Ilu0(a, floor, out breakdown);
            case PreconditionerKind.Ilut: return Ilut(a, options.DropTolerance, options.Fill, floor, out breakdown);
            default: return Ic0(a, floor, out breakdown);
        }
    }

    private static string Step(int row, string what) => string.Create(CultureInfo.InvariantCulture, $"breakdown at step {row + 1} (row {row + 1}): {what}");

    // ---- ILU(0): Saad, Algorithm 10.4, on the pattern of A -------------------------------------------------------------------------------------

    private static LuPreconditioner? Ilu0(CsrMatrix a, double floor, out string? breakdown)
    {
        breakdown = null;
        var n = a.Rows;
        var ptr = a.PointerArray;
        var col = a.ColumnArray;
        var lu = (double[])a.ValueArray.Clone();
        var diag = new int[n];
        var marker = new int[n];
        Array.Fill(marker, -1);
        for (var i = 0; i < n; i++)
        {
            diag[i] = -1;
            for (var p = ptr[i]; p < ptr[i + 1]; p++)
            {
                marker[col[p]] = p;
                if (col[p] == i) diag[i] = p;
            }
            for (var p = ptr[i]; p < ptr[i + 1] && col[p] < i; p++)
            {
                var k = col[p];
                lu[p] /= lu[diag[k]];
                for (var q = diag[k] + 1; q < ptr[k + 1]; q++)
                    if (marker[col[q]] >= 0) lu[marker[col[q]]] -= lu[p] * lu[q];
            }
            if (diag[i] < 0) { breakdown = Step(i, "the diagonal entry is a structural zero, so ILU(0) has no pivot there"); return null; }
            if (!(Math.Abs(lu[diag[i]]) > floor)) { breakdown = Step(i, string.Create(CultureInfo.InvariantCulture, $"the pivot is {lu[diag[i]]:G3}")); return null; }
            for (var p = ptr[i]; p < ptr[i + 1]; p++) marker[col[p]] = -1;
        }
        return LuPreconditioner.FromCombined(n, ptr, col, lu, diag);
    }

    // ---- ILUT(τ, p): Saad, Algorithm 10.6 ------------------------------------------------------------------------------------------------------

    private static LuPreconditioner? Ilut(CsrMatrix a, double tau, int fill, double floor, out string? breakdown)
    {
        breakdown = null;
        var n = a.Rows;
        var ptr = a.PointerArray;
        var col = a.ColumnArray;
        var val = a.ValueArray;
        var lRows = new List<(int Column, double Value)>[n];
        var uRows = new List<(int Column, double Value)>[n];
        var uDiag = new double[n];
        var w = new double[n];
        var present = new bool[n];
        var nonzeros = new List<int>();
        var lower = new SortedSet<int>();
        for (var i = 0; i < n; i++)
        {
            var norm = 0.0;
            for (var p = ptr[i]; p < ptr[i + 1]; p++)
            {
                var j = col[p];
                w[j] = val[p];
                present[j] = true;
                nonzeros.Add(j);
                if (j < i) lower.Add(j);
                norm += val[p] * val[p];
            }
            var rowTau = tau * Math.Sqrt(norm);
            while (lower.Count > 0)
            {
                var k = lower.Min;
                lower.Remove(k);
                w[k] /= uDiag[k];
                if (Math.Abs(w[k]) < rowTau) { w[k] = 0; continue; }
                foreach (var (j, ukj) in uRows[k])
                {
                    if (!present[j])
                    {
                        present[j] = true;
                        w[j] = 0;
                        nonzeros.Add(j);
                        if (j < i) lower.Add(j);
                    }
                    w[j] -= w[k] * ukj;
                }
            }
            var l = new List<(int, double)>();
            var u = new List<(int, double)>();
            var diagonal = present[i] ? w[i] : 0;
            foreach (var j in nonzeros)
            {
                if (j == i) continue;
                if (w[j] == 0 || Math.Abs(w[j]) < rowTau) continue;
                (j < i ? l : u).Add((j, w[j]));
            }
            lRows[i] = Largest(l, fill);
            uRows[i] = Largest(u, fill);
            foreach (var j in nonzeros) { present[j] = false; w[j] = 0; }
            nonzeros.Clear();
            if (!(Math.Abs(diagonal) > floor)) { breakdown = Step(i, string.Create(CultureInfo.InvariantCulture, $"the pivot is {diagonal:G3}")); return null; }
            uDiag[i] = diagonal;
        }
        return LuPreconditioner.FromRows(n, lRows, uRows, uDiag);
    }

    private static List<(int Column, double Value)> Largest(List<(int Column, double Value)> entries, int keep)
    {
        if (entries.Count > keep) entries = [.. entries.OrderByDescending(static e => Math.Abs(e.Value)).ThenBy(static e => e.Column).Take(keep)];
        entries.Sort(static (x, y) => x.Column.CompareTo(y.Column));
        return entries;
    }

    // ---- IC(0) on the lower triangle of A ------------------------------------------------------------------------------------------------------

    private static CholeskyPreconditioner? Ic0(CsrMatrix a, double floor, out string? breakdown)
    {
        breakdown = null;
        var n = a.Rows;
        var ptr = a.PointerArray;
        var col = a.ColumnArray;
        var val = a.ValueArray;
        var rows = new List<(int Column, double Value)>[n];
        var diagonal = new double[n];
        var w = new double[n];
        var present = new bool[n];
        for (var i = 0; i < n; i++)
        {
            var pattern = new List<int>();
            var aii = 0.0;
            var hasDiagonal = false;
            for (var p = ptr[i]; p < ptr[i + 1]; p++)
            {
                var j = col[p];
                if (j < i) { w[j] = val[p]; present[j] = true; pattern.Add(j); }
                else if (j == i) { aii = val[p]; hasDiagonal = true; }
            }
            var row = new List<(int, double)>(pattern.Count);
            var sum = 0.0;
            foreach (var k in pattern)
            {
                // l_ik = (a_ik − Σ_{j<k} l_ij l_kj) / l_kk over the shared pattern; earlier entries of row i are already final.
                var s = w[k];
                foreach (var (j, lkj) in rows[k])
                    if (present[j] && j < k) s -= w[j] * lkj;
                w[k] = s / diagonal[k];
                row.Add((k, w[k]));
                sum += w[k] * w[k];
            }
            foreach (var k in pattern) { present[k] = false; w[k] = 0; }
            var pivot = aii - sum;
            if (!hasDiagonal) { breakdown = Step(i, "the diagonal entry is a structural zero, so IC(0) has no pivot there"); return null; }
            if (!(pivot > floor)) { breakdown = Step(i, string.Create(CultureInfo.InvariantCulture, $"the pivot a_ii − Σ l_ij² is {pivot:G3}, not positive")); return null; }
            diagonal[i] = Math.Sqrt(pivot);
            rows[i] = row;
        }
        return new CholeskyPreconditioner(n, rows, diagonal);
    }
}

internal sealed class JacobiPreconditioner(double[] diagonal) : IPreconditioner
{
    public int Dimension => diagonal.Length;

    public bool PreservesSymmetry => true;

    public double[] Apply(IReadOnlyList<double> r)
    {
        var z = new double[diagonal.Length];
        for (var i = 0; i < z.Length; i++) z[i] = r[i] / diagonal[i];
        return z;
    }
}

/// <summary>M⁻¹ r = ω(2 − ω) (D + ωU)⁻¹ D (D + ωL)⁻¹ r.</summary>
internal sealed class SsorPreconditioner(CsrMatrix a, double[] diagonal, double omega) : IPreconditioner
{
    public int Dimension => diagonal.Length;

    public bool PreservesSymmetry => true;

    public double[] Apply(IReadOnlyList<double> r)
    {
        var n = diagonal.Length;
        var ptr = a.PointerArray;
        var col = a.ColumnArray;
        var val = a.ValueArray;
        var y = new double[n];
        for (var i = 0; i < n; i++)
        {
            var s = r[i];
            for (var p = ptr[i]; p < ptr[i + 1] && col[p] < i; p++) s -= omega * val[p] * y[col[p]];
            y[i] = s / diagonal[i];
        }
        var z = new double[n];
        for (var i = n - 1; i >= 0; i--)
        {
            var s = diagonal[i] * y[i];
            for (var p = ptr[i + 1] - 1; p >= ptr[i] && col[p] > i; p--) s -= omega * val[p] * z[col[p]];
            z[i] = s / diagonal[i];
        }
        var factor = omega * (2 - omega);
        for (var i = 0; i < n; i++) z[i] *= factor;
        return z;
    }
}

/// <summary>Incomplete LU factors: L unit lower triangular and U upper triangular, applied by two triangular solves.</summary>
internal sealed class LuPreconditioner : IPreconditioner
{
    private readonly int[] _lPtr, _lCol, _uPtr, _uCol;
    private readonly double[] _lVal, _uVal, _uDiag;

    private LuPreconditioner(int n, int[] lPtr, int[] lCol, double[] lVal, int[] uPtr, int[] uCol, double[] uVal, double[] uDiag)
    {
        Dimension = n;
        (_lPtr, _lCol, _lVal, _uPtr, _uCol, _uVal, _uDiag) = (lPtr, lCol, lVal, uPtr, uCol, uVal, uDiag);
    }

    public int Dimension { get; }

    /// <summary>ILU(0) of a symmetric matrix is L D Lᵀ and so symmetric; ILUT drops by size row by row and is not.</summary>
    public bool PreservesSymmetry { get; private init; }

    public int StoredEntries => _lVal.Length + _uVal.Length + _uDiag.Length;

    internal static LuPreconditioner FromCombined(int n, int[] ptr, int[] col, double[] lu, int[] diag)
    {
        var l = new List<(int, double)>[n];
        var u = new List<(int, double)>[n];
        var d = new double[n];
        for (var i = 0; i < n; i++)
        {
            l[i] = [];
            u[i] = [];
            for (var p = ptr[i]; p < ptr[i + 1]; p++)
            {
                if (col[p] < i) l[i].Add((col[p], lu[p]));
                else if (col[p] > i) u[i].Add((col[p], lu[p]));
            }
            d[i] = lu[diag[i]];
        }
        return FromRows(n, l, u, d).Symmetric();
    }

    internal static LuPreconditioner FromRows(int n, List<(int Column, double Value)>[] l, List<(int Column, double Value)>[] u, double[] diagonal)
    {
        static (int[] Ptr, int[] Col, double[] Val) Pack(int n, List<(int Column, double Value)>[] rows)
        {
            var ptr = new int[n + 1];
            for (var i = 0; i < n; i++) ptr[i + 1] = ptr[i] + rows[i].Count;
            var col = new int[ptr[n]];
            var val = new double[ptr[n]];
            for (var i = 0; i < n; i++)
                for (var k = 0; k < rows[i].Count; k++) { col[ptr[i] + k] = rows[i][k].Column; val[ptr[i] + k] = rows[i][k].Value; }
            return (ptr, col, val);
        }
        var (lp, lc, lv) = Pack(n, l);
        var (up, uc, uv) = Pack(n, u);
        return new LuPreconditioner(n, lp, lc, lv, up, uc, uv, diagonal);
    }

    internal LuPreconditioner Symmetric() => new(Dimension, _lPtr, _lCol, _lVal, _uPtr, _uCol, _uVal, _uDiag) { PreservesSymmetry = true };

    public double[] Apply(IReadOnlyList<double> r)
    {
        var n = Dimension;
        var y = new double[n];
        for (var i = 0; i < n; i++)
        {
            var s = r[i];
            for (var p = _lPtr[i]; p < _lPtr[i + 1]; p++) s -= _lVal[p] * y[_lCol[p]];
            y[i] = s;
        }
        for (var i = n - 1; i >= 0; i--)
        {
            var s = y[i];
            for (var p = _uPtr[i]; p < _uPtr[i + 1]; p++) s -= _uVal[p] * y[_uCol[p]];
            y[i] = s / _uDiag[i];
        }
        return y;
    }
}

/// <summary>Incomplete Cholesky factor L, applied as (L Lᵀ)⁻¹ r.</summary>
internal sealed class CholeskyPreconditioner(int n, List<(int Column, double Value)>[] rows, double[] diagonal) : IPreconditioner
{
    public int Dimension => n;

    public bool PreservesSymmetry => true;

    public int StoredEntries => rows.Sum(static r => r.Count) + n;

    public double[] Apply(IReadOnlyList<double> r)
    {
        var y = new double[n];
        for (var i = 0; i < n; i++)
        {
            var s = r[i];
            foreach (var (j, lij) in rows[i]) s -= lij * y[j];
            y[i] = s / diagonal[i];
        }
        for (var i = n - 1; i >= 0; i--)
        {
            y[i] /= diagonal[i];
            foreach (var (j, lij) in rows[i]) y[j] -= lij * y[i];
        }
        return y;
    }
}
