using System.Numerics;
using VoltaMathEngine.LinearAlgebra;
using static VoltaMathEngine.DynamicsControl.DynamicsSupport;

namespace VoltaMathEngine.DynamicsControl;

/// <summary>The infinite-horizon linear-quadratic regulator: its Riccati solution, gain, closed loop and optimal cost.</summary>
internal sealed record LqrResult(double[,] P, double[,] K, Complex[] ClosedLoopEigenvalues, double Residual, double? Cost, string Method);

/// <summary>
/// The linear-quadratic regulator for x′ = Ax + Bu with cost ∫ xᵀQx + uᵀRu dt. The weights are checked first (R symmetric positive definite, Q symmetric
/// positive semidefinite), then stabilizability of (A, B) and detectability of (A, Q) by the Popov–Belevitch–Hautus rank tests on every eigenvalue of A
/// in the closed right half-plane. Only then is the algebraic Riccati equation AᵀP + PA − PBR⁻¹BᵀP + Q = 0 solved, by the matrix-equation provider, and
/// the gain is K = R⁻¹BᵀP with the control u = −Kx.
/// </summary>
internal static class LinearQuadratic
{
    internal static LqrResult Solve(double[,] a, double[,] b, double[,] q, double[,] r, double[]? x0)
    {
        var n = a.GetLength(0);
        var m = b.GetLength(1);
        if (a.GetLength(1) != n) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "A must be square.");
        if (b.GetLength(0) != n) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "B must have as many rows as A.");
        if (q.GetLength(0) != n || q.GetLength(1) != n) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "Q must be square with the size of A.");
        if (r.GetLength(0) != m || r.GetLength(1) != m) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "R must be square with one row for each column of B.");
        if (x0 is not null && x0.Length != n) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "the initial state must have one entry for each row of A.");

        var scaleR = MaxAbs(r.Cast<double>());
        if (!IsSymmetric(r) || scaleR == 0) throw new DynamicsStop(DynamicsControlCodes.SingularControlWeight, "R must be symmetric positive definite.");
        var rEigen = DenseSpectral.SymmetricEigenSystem(Dense(r));
        if (!rEigen.IsOk || rEigen.Value!.Values.Min() <= 1e-12 * scaleR)
            throw new DynamicsStop(DynamicsControlCodes.SingularControlWeight, "R must be positive definite, and it is singular or indefinite, so the gain R⁻¹BᵀP does not exist.");
        if (!IsSymmetric(q)) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "Q must be symmetric.");
        var qEigen = DenseSpectral.SymmetricEigenSystem(Dense(q));
        var scaleQ = Math.Max(1, MaxAbs(q.Cast<double>()));
        if (!qEigen.IsOk || qEigen.Value!.Values.Min() < -1e-12 * scaleQ) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, "Q must be positive semidefinite.");

        var eigen = DenseSpectral.Eigenvalues(Dense(a));
        if (!eigen.IsOk) throw new DynamicsStop(DynamicsControlCodes.DidNotConverge, "the eigenvalues of A were not found.");
        var scaleA = Math.Max(1, MaxAbs(a.Cast<double>()));
        foreach (var lambda in eigen.Value!.Where(l => l.Real >= -1e-9 * scaleA))
        {
            if (ComplexRank(Shifted(a, lambda), ToComplex(b), stackRows: false) < n)
                throw new DynamicsStop(DynamicsControlCodes.NotStabilizable, $"the mode of A at {G(lambda)}, which is not stable, cannot be moved by B: rank [A − λI, B] < {n}, so no gain makes the closed loop stable.");
            if (ComplexRank(Shifted(a, lambda), ToComplex(q), stackRows: true) < n)
                throw new DynamicsStop(DynamicsControlCodes.NotDetectable, $"the mode of A at {G(lambda)}, which is not stable, is not seen by Q: rank [A − λI; Q] < {n}, so the cost does not penalize it and no stabilizing Riccati solution exists.");
        }

        var riccati = MatrixEquations.ContinuousRiccati(Dense(a), Dense(b), Dense(q), Dense(r));
        if (riccati.IsRefused || riccati.Solution is null)
            throw new DynamicsStop(DynamicsControlCodes.DidNotConverge, $"the Riccati equation was not solved: {riccati.Message}");
        var p = Array2(riccati.Solution);
        var rInverse = Array2(Dense(r).Inverse().Value!);
        var k = Multiply(Multiply(rInverse, Transpose(b)), p);
        var closed = Subtract(a, Multiply(b, k));
        var closedEigen = DenseSpectral.Eigenvalues(Dense(closed));
        var eigenvalues = closedEigen.IsOk ? closedEigen.Value!.OrderBy(z => z.Real).ThenBy(z => z.Imaginary).ToArray() : [];
        var residualMatrix = Add(Add(Multiply(Transpose(a), p), Multiply(p, a)), Subtract(q, Multiply(Multiply(Multiply(p, b), rInverse), Multiply(Transpose(b), p))));
        var residual = Math.Sqrt(residualMatrix.Cast<double>().Sum(v => v * v));
        double? cost = null;
        if (x0 is not null)
        {
            var c = 0.0;
            for (var i = 0; i < n; i++)
                for (var j = 0; j < n; j++)
                    c += x0[i] * p[i, j] * x0[j];
            cost = c;
        }
        return new(p, k, eigenvalues, residual, cost, riccati.Method);
    }

    private static bool IsSymmetric(double[,] m)
    {
        var n = m.GetLength(0);
        if (m.GetLength(1) != n) return false;
        var scale = Math.Max(1, MaxAbs(m.Cast<double>()));
        for (var i = 0; i < n; i++)
            for (var j = i + 1; j < n; j++)
                if (Math.Abs(m[i, j] - m[j, i]) > 1e-12 * scale) return false;
        return true;
    }

    private static Complex[,] Shifted(double[,] a, Complex lambda)
    {
        var n = a.GetLength(0);
        var result = new Complex[n, n];
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
                result[i, j] = a[i, j] - (i == j ? lambda : Complex.Zero);
        return result;
    }

    private static Complex[,] ToComplex(double[,] m)
    {
        var result = new Complex[m.GetLength(0), m.GetLength(1)];
        for (var i = 0; i < m.GetLength(0); i++)
            for (var j = 0; j < m.GetLength(1); j++)
                result[i, j] = m[i, j];
        return result;
    }

    /// <summary>
    /// The rank of [M, N] (side by side) or [M; N] (stacked), for complex blocks, from the real form [[X, −Y], [Y, X]] of X + iY, whose rank is twice
    /// the complex rank.
    /// </summary>
    private static int ComplexRank(Complex[,] first, Complex[,] second, bool stackRows)
    {
        int rows = stackRows ? first.GetLength(0) + second.GetLength(0) : first.GetLength(0);
        int columns = stackRows ? first.GetLength(1) : first.GetLength(1) + second.GetLength(1);
        var joined = new Complex[rows, columns];
        for (var i = 0; i < first.GetLength(0); i++)
            for (var j = 0; j < first.GetLength(1); j++)
                joined[i, j] = first[i, j];
        for (var i = 0; i < second.GetLength(0); i++)
            for (var j = 0; j < second.GetLength(1); j++)
                joined[stackRows ? first.GetLength(0) + i : i, stackRows ? j : first.GetLength(1) + j] = second[i, j];
        var real = new double[2 * rows, 2 * columns];
        for (var i = 0; i < rows; i++)
            for (var j = 0; j < columns; j++)
            {
                real[i, j] = joined[i, j].Real;
                real[i, columns + j] = -joined[i, j].Imaginary;
                real[rows + i, j] = joined[i, j].Imaginary;
                real[rows + i, columns + j] = joined[i, j].Real;
            }
        var svd = DenseSpectral.SingularValueDecomposition(Dense(real));
        if (!svd.IsOk) throw new DynamicsStop(DynamicsControlCodes.DidNotConverge, "the rank test did not finish.");
        var values = svd.Value!.SingularValues;
        var threshold = 1e-10 * Math.Max(1, values.Max());
        return values.Count(s => s > threshold) / 2;
    }

    internal static double[,] Multiply(double[,] a, double[,] b)
    {
        int n = a.GetLength(0), k = a.GetLength(1), m = b.GetLength(1);
        var result = new double[n, m];
        for (var i = 0; i < n; i++)
            for (var j = 0; j < m; j++)
            {
                var s = 0.0;
                for (var l = 0; l < k; l++) s += a[i, l] * b[l, j];
                result[i, j] = s;
            }
        return result;
    }

    internal static double[,] Transpose(double[,] a)
    {
        var result = new double[a.GetLength(1), a.GetLength(0)];
        for (var i = 0; i < a.GetLength(0); i++)
            for (var j = 0; j < a.GetLength(1); j++)
                result[j, i] = a[i, j];
        return result;
    }

    internal static double[,] Add(double[,] a, double[,] b)
    {
        var result = new double[a.GetLength(0), a.GetLength(1)];
        for (var i = 0; i < a.GetLength(0); i++)
            for (var j = 0; j < a.GetLength(1); j++)
                result[i, j] = a[i, j] + b[i, j];
        return result;
    }

    internal static double[,] Subtract(double[,] a, double[,] b)
    {
        var result = new double[a.GetLength(0), a.GetLength(1)];
        for (var i = 0; i < a.GetLength(0); i++)
            for (var j = 0; j < a.GetLength(1); j++)
                result[i, j] = a[i, j] - b[i, j];
        return result;
    }
}
