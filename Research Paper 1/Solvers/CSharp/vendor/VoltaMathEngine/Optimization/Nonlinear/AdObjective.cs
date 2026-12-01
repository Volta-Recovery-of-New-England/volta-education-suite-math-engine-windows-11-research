using System.Collections.Immutable;
using VoltaMathEngine.Calculus.AutoDiff;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.LinearAlgebra;

namespace VoltaMathEngine.Optimization.Nonlinear;

/// <summary>The value, gradient and non-differentiability flags of an objective at one point, all from one automatic-differentiation tape.</summary>
internal sealed record AdPoint(double[] X, double F, double[] Gradient, ImmutableArray<string> Flags);

/// <summary>
/// A scalar objective given as an expression in named variables, differentiated by automatic differentiation of the program as it runs: the gradient by
/// one reverse sweep and the Hessian column by column by forward-over-reverse sweeps. No finite difference is used. A point where the program has no
/// finite real value gives null, which the methods treat as a rejected step.
/// </summary>
internal sealed class AdObjective
{
    private readonly ExpressionNode[] _outputs;

    internal AdObjective(ExpressionNode expression, IReadOnlyList<string> variables)
    {
        Expression = expression;
        Variables = [.. variables];
        _outputs = [expression];
    }

    internal ExpressionNode Expression { get; }

    internal ImmutableArray<string> Variables { get; }

    internal int Dimension => Variables.Length;

    /// <summary>How many times the program was traced.</summary>
    internal int Evaluations { get; private set; }

    internal AdPoint? Evaluate(double[] x)
    {
        var tape = Trace(x);
        if (tape is null) return null;
        var gradient = ReverseMode.Gradient(tape);
        if (!double.IsFinite(tape.Output(0)) || gradient.Any(static g => !double.IsFinite(g))) return null;
        return new((double[])x.Clone(), tape.Output(0), gradient, [.. tape.Flags.Distinct()]);
    }

    /// <summary>The value alone, or null where the program is not defined.</summary>
    internal double? Value(double[] x)
    {
        var tape = Trace(x);
        return tape is null || !double.IsFinite(tape.Output(0)) ? null : tape.Output(0);
    }

    /// <summary>The automatic-differentiation Hessian, one Hessian-vector product per column, symmetrized; null where it is not finite.</summary>
    internal double[][]? Hessian(double[] x)
    {
        var tape = Trace(x);
        if (tape is null) return null;
        var n = Dimension;
        var columns = new double[n][];
        for (var j = 0; j < n; j++)
        {
            var unit = new double[n];
            unit[j] = 1;
            columns[j] = ReverseMode.HessianVector(tape, unit);
        }
        var h = Dense.Zero(n, n);
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
                h[i][j] = (columns[j][i] + columns[i][j]) / 2;
        return h.Any(static row => row.Any(static v => !double.IsFinite(v))) ? null : h;
    }

    private AdTape? Trace(double[] x)
    {
        Evaluations++;
        try { return AdTracer.Trace(_outputs, Variables, x); }
        catch (AdException) { return null; }
    }
}

/// <summary>Small dense helpers on jagged arrays, shared by the nonlinear methods.</summary>
internal static class Dense
{
    internal static double[][] Zero(int rows, int columns) => [.. Enumerable.Range(0, rows).Select(_ => new double[columns])];

    internal static double[][] Identity(int n)
    {
        var m = Zero(n, n);
        for (var i = 0; i < n; i++) m[i][i] = 1;
        return m;
    }

    internal static double Dot(IReadOnlyList<double> a, IReadOnlyList<double> b)
    {
        var s = 0.0;
        for (var i = 0; i < a.Count; i++) s += a[i] * b[i];
        return s;
    }

    internal static double Norm(IReadOnlyList<double> a) => Math.Sqrt(Dot(a, a));

    internal static double NormInf(IReadOnlyList<double> a) => a.Count == 0 ? 0 : a.Max(Math.Abs);

    internal static double[] Times(double[][] m, IReadOnlyList<double> v)
    {
        var r = new double[m.Length];
        for (var i = 0; i < m.Length; i++) r[i] = Dot(m[i], v);
        return r;
    }

    internal static double[] TransposeTimes(double[][] m, IReadOnlyList<double> v)
    {
        var columns = m.Length == 0 ? 0 : m[0].Length;
        var r = new double[columns];
        for (var i = 0; i < m.Length; i++)
            for (var j = 0; j < columns; j++)
                r[j] += m[i][j] * v[i];
        return r;
    }

    internal static double[] Add(IReadOnlyList<double> a, IReadOnlyList<double> b, double scale = 1)
    {
        var r = new double[a.Count];
        for (var i = 0; i < a.Count; i++) r[i] = a[i] + scale * b[i];
        return r;
    }

    internal static double[] Scale(IReadOnlyList<double> a, double s) => [.. a.Select(v => v * s)];

    internal static double Frobenius(double[][] m) => Math.Sqrt(m.Sum(static row => row.Sum(static v => v * v)));

    /// <summary>The lower Cholesky factor, or null when the matrix is not positive definite to working precision.</summary>
    internal static double[][]? Cholesky(double[][] a)
    {
        var n = a.Length;
        var l = Zero(n, n);
        for (var j = 0; j < n; j++)
        {
            var d = a[j][j];
            for (var k = 0; k < j; k++) d -= l[j][k] * l[j][k];
            if (!(d > 0) || !double.IsFinite(d)) return null;
            l[j][j] = Math.Sqrt(d);
            for (var i = j + 1; i < n; i++)
            {
                var s = a[i][j];
                for (var k = 0; k < j; k++) s -= l[i][k] * l[j][k];
                l[i][j] = s / l[j][j];
            }
        }
        return l;
    }

    /// <summary>Solves L Lᵀ x = b with a Cholesky factor.</summary>
    internal static double[] CholeskySolve(double[][] l, IReadOnlyList<double> b)
    {
        var n = l.Length;
        var y = new double[n];
        for (var i = 0; i < n; i++)
        {
            var s = b[i];
            for (var k = 0; k < i; k++) s -= l[i][k] * y[k];
            y[i] = s / l[i][i];
        }
        var x = new double[n];
        for (var i = n - 1; i >= 0; i--)
        {
            var s = y[i];
            for (var k = i + 1; k < n; k++) s -= l[k][i] * x[k];
            x[i] = s / l[i][i];
        }
        return x;
    }

    /// <summary>Eigenvalues in increasing order and the matching unit eigenvectors, as columns; null when the decomposition fails.</summary>
    internal static (double[] Values, double[][] Vectors)? SymmetricEigen(double[][] a)
    {
        var n = a.Length;
        var symmetric = Zero(n, n);
        for (var i = 0; i < n; i++) for (var j = 0; j < n; j++) symmetric[i][j] = (a[i][j] + a[j][i]) / 2;
        var outcome = DenseSpectral.SymmetricEigenSystem(DenseMatrix.FromRows(symmetric));
        if (!outcome.IsOk || outcome.Value is not { } eigen) return null;
        var vectors = Zero(n, n);
        for (var i = 0; i < n; i++) for (var j = 0; j < n; j++) vectors[i][j] = eigen.Vectors[i, j];
        return (eigen.Values, vectors);
    }

    internal static double[] Column(double[][] m, int j) => [.. m.Select(row => row[j])];
}
