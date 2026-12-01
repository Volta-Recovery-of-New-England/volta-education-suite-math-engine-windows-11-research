namespace VoltaMathEngine.Optimization.QuasiNewton;

internal enum PairAdmission { Admitted, Skipped }

/// <summary>
/// The last m accepted curvature pairs s = x_{k+1} − x_k, y = ∇f_{k+1} − ∇f_k, oldest first. A pair is admitted only when sᵀy &gt; ε‖s‖‖y‖, so every
/// stored pair has sᵀy &gt; 0 and the inverse-Hessian approximation built from them stays positive definite; a pair that fails is skipped and counted.
/// Storage is a ring buffer: the oldest slot is reused when m is exceeded, and history order is kept by relabeling the start, not by moving pairs.
/// Each update costs O(n).
/// </summary>
internal sealed class CurvatureHistory
{
    private readonly double[]?[] _s;
    private readonly double[]?[] _y;
    private readonly double[] _rho;
    private int _start;

    internal CurvatureHistory(int dimension, int memory, double epsilon)
    {
        if (dimension < 1) throw new ArgumentOutOfRangeException(nameof(dimension), "The dimension must be at least 1.");
        if (memory < 1) throw new ArgumentOutOfRangeException(nameof(memory), "The memory must be at least 1.");
        if (!(epsilon >= 0) || !double.IsFinite(epsilon)) throw new ArgumentOutOfRangeException(nameof(epsilon), "The curvature threshold must be finite and nonnegative.");
        Dimension = dimension;
        Memory = memory;
        Epsilon = epsilon;
        // Slots are allocated as they are first used, so a large m costs nothing until the pairs exist.
        var slots = (int)Math.Min(memory, 1L << 20);
        _s = new double[]?[slots];
        _y = new double[]?[slots];
        _rho = new double[slots];
    }

    internal int Dimension { get; }

    internal int Memory { get; }

    internal double Epsilon { get; }

    /// <summary>How many pairs are stored now (at most m).</summary>
    internal int Count { get; private set; }

    internal int Admitted { get; private set; }

    internal int Skipped { get; private set; }

    /// <summary>Tests the admission condition and, when it holds, appends the pair, dropping the oldest once m is exceeded.</summary>
    internal PairAdmission Update(double[] s, double[] y)
    {
        if (s.Length != Dimension || y.Length != Dimension) throw new ArgumentException("A curvature pair must have the dimension of the history.");
        double sy = 0, ss = 0, yy = 0;
        for (var i = 0; i < Dimension; i++) { sy += s[i] * y[i]; ss += s[i] * s[i]; yy += y[i] * y[i]; }
        if (!double.IsFinite(sy) || !double.IsFinite(ss) || !double.IsFinite(yy) || !(sy > Epsilon * Math.Sqrt(ss) * Math.Sqrt(yy)) || !(sy > 0))
        {
            Skipped++;
            return PairAdmission.Skipped;
        }
        int slot;
        if (Count < _s.Length) { slot = (_start + Count) % _s.Length; Count++; }
        else { slot = _start; _start = (_start + 1) % _s.Length; }
        var sCopy = _s[slot] ??= new double[Dimension];
        var yCopy = _y[slot] ??= new double[Dimension];
        Array.Copy(s, sCopy, Dimension);
        Array.Copy(y, yCopy, Dimension);
        _rho[slot] = 1 / sy;
        Admitted++;
        return PairAdmission.Admitted;
    }

    /// <summary>Pair i in history order: 0 is the oldest stored pair, Count − 1 the newest.</summary>
    internal (double[] S, double[] Y, double Rho) Pair(int i)
    {
        if (i < 0 || i >= Count) throw new ArgumentOutOfRangeException(nameof(i));
        var slot = (_start + i) % _s.Length;
        return (_s[slot]!, _y[slot]!, _rho[slot]);
    }

    /// <summary>The default base scaling γ = sᵀy / yᵀy of the newest pair, or 1 when the history is empty, so that H₀ = I and the direction is −∇f.</summary>
    internal double DefaultGamma
    {
        get
        {
            if (Count == 0) return 1;
            var (s, y, rho) = Pair(Count - 1);
            double yy = 0;
            for (var i = 0; i < Dimension; i++) yy += y[i] * y[i];
            return 1 / (rho * yy);
        }
    }

    /// <summary>Forgets every stored pair, as after a restart; the admitted and skipped counts are kept.</summary>
    internal void Clear()
    {
        Count = 0;
        _start = 0;
    }
}
