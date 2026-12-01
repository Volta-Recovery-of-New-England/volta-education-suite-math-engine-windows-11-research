using System.Globalization;
using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.NumericalMethods;

namespace VoltaMathEngine.DynamicsControl;

/// <summary>A request the dynamics and control layer refuses, written as a code, a colon and a sentence.</summary>
internal sealed class DynamicsStop(string code, string sentence) : Exception($"{code}: {sentence}")
{
    internal string Code { get; } = code;
}

/// <summary>Argument reading, compilation and answer building shared by the dynamics and control calls.</summary>
internal static class DynamicsSupport
{
    internal static string G(double value) => value.ToString("G6", CultureInfo.InvariantCulture);

    internal static string G(Complex value)
        => Math.Abs(value.Imaginary) <= 1e-14 * Math.Max(1, Math.Abs(value.Real)) ? G(value.Real)
            : $"{G(value.Real)} {(value.Imaginary < 0 ? "−" : "+")} {G(Math.Abs(value.Imaginary))}i";

    internal static double Number(ExpressionNode node, string what)
        => NumericalOperations.TryConstant(node, out var value) && double.IsFinite(value) ? value
            : throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, $"the {what} must be a real number.");

    internal static int Count(ExpressionNode node, string what, int minimum = 1)
    {
        if (!NumericalOperations.TryConstant(node, out var value) || value != Math.Floor(value) || value < minimum)
            throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, $"the {what} must be a whole number of at least {minimum}.");
        return value > int.MaxValue ? int.MaxValue : (int)value;
    }

    internal static string Variable(ExpressionNode node, string what)
        => node is SymbolExpression { Name: var name } ? name : throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, $"the {what} must be a variable name.");

    internal static string Keyword(ExpressionNode node, string what, params string[] allowed)
    {
        if (node is SymbolExpression { Name: var name } && allowed.FirstOrDefault(a => a.Equals(name, StringComparison.OrdinalIgnoreCase)) is { } found) return found;
        throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, $"the {what} must be one of {string.Join(", ", allowed)}.");
    }

    internal static bool IsKeyword(ExpressionNode node, string keyword)
        => node is SymbolExpression { Name: var name } && name.Equals(keyword, StringComparison.OrdinalIgnoreCase);

    /// <summary>The entries of vector(a, b, ...), or the single node when it is not a vector.</summary>
    internal static ExpressionNode[] Items(ExpressionNode node)
        => node is FunctionExpression { Name: "vector" } v ? [.. v.Arguments] : [node];

    internal static string[] Variables(ExpressionNode node, string what)
    {
        var names = Items(node).Select(n => Variable(n, what)).ToArray();
        if (names.Distinct(StringComparer.Ordinal).Count() != names.Length) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, $"the {what} must be different names.");
        return names;
    }

    internal static double[] Numbers(ExpressionNode node, string what) => Items(node).Select(n => Number(n, what)).ToArray();

    /// <summary>A matrix argument with real constant entries; a number is a 1 by 1 matrix.</summary>
    internal static double[,] Matrix(ExpressionNode node, string what)
    {
        if (node is MatrixExpression m)
        {
            var result = new double[m.Rows, m.Columns];
            for (var i = 0; i < m.Rows; i++)
                for (var j = 0; j < m.Columns; j++)
                    result[i, j] = Number(m[i, j], $"entries of {what}");
            return result;
        }
        if (NumericalOperations.TryConstant(node, out var value) && double.IsFinite(value)) return new[,] { { value } };
        throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, $"{what} must be a matrix of real numbers.");
    }

    internal static Func<double[], double> Compile(ExpressionNode expression, IReadOnlyList<string> names, string what)
    {
        var free = Ex.FreeSymbols(expression).Where(s => !Solving.SolverRequest.IsConstantName(s)).Except(names, StringComparer.Ordinal).ToArray();
        if (free.Length > 0) throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, $"{what} mentions {string.Join(", ", free)}, which is not one of its variables.");
        return DoubleFunction.TryCompileN(expression, names, out var function) ? function
            : throw new DynamicsStop(DynamicsControlCodes.InvalidArgument, $"{what} could not be evaluated numerically.");
    }

    internal static ExpressionNode Num(double value) => NumericalOperations.Number(value);

    internal static ExpressionNode Num(Complex value)
        => Math.Abs(value.Imaginary) <= 1e-15 * Math.Max(1, Math.Abs(value.Real)) ? Num(value.Real)
            : new BinaryExpression("+", Num(value.Real), new BinaryExpression("*", Num(value.Imaginary), new SymbolExpression("i")));

    internal static ExpressionNode Vector(IEnumerable<ExpressionNode> items) => new FunctionExpression("vector", [.. items]);

    internal static ExpressionNode Vector(IEnumerable<double> items) => Vector(items.Select(Num));

    internal static ExpressionNode MatrixNode(double[,] values)
    {
        int rows = values.GetLength(0), columns = values.GetLength(1);
        var entries = new ExpressionNode[rows * columns];
        for (var i = 0; i < rows; i++)
            for (var j = 0; j < columns; j++)
                entries[i * columns + j] = Num(values[i, j]);
        return new MatrixExpression(rows, columns, entries);
    }

    internal static ExpressionNode Table(IReadOnlyList<double[]> rows)
    {
        var columns = rows[0].Length;
        var entries = new ExpressionNode[rows.Count * columns];
        for (var i = 0; i < rows.Count; i++)
            for (var j = 0; j < columns; j++)
                entries[i * columns + j] = Num(rows[i][j]);
        return new MatrixExpression(rows.Count, columns, entries);
    }

    internal static DenseMatrix Dense(double[,] values)
    {
        int rows = values.GetLength(0), columns = values.GetLength(1);
        return new DenseMatrix(rows, columns, Enumerable.Range(0, rows * columns).Select(k => values[k / columns, k % columns]));
    }

    internal static double[,] Array2(DenseMatrix matrix)
    {
        var result = new double[matrix.Rows, matrix.Columns];
        for (var i = 0; i < matrix.Rows; i++)
            for (var j = 0; j < matrix.Columns; j++)
                result[i, j] = matrix[i, j];
        return result;
    }

    /// <summary>Solves A x = b by Gaussian elimination with partial pivoting; null when a pivot is below the relative threshold.</summary>
    internal static double[]? Solve(double[,] a, double[] b, double relativePivot = 1e-13)
    {
        var n = b.Length;
        var m = (double[,])a.Clone();
        var x = (double[])b.Clone();
        var scale = 0.0;
        foreach (var v in m) scale = Math.Max(scale, Math.Abs(v));
        if (scale == 0 || !double.IsFinite(scale)) return null;
        for (var k = 0; k < n; k++)
        {
            var p = k;
            for (var i = k + 1; i < n; i++) if (Math.Abs(m[i, k]) > Math.Abs(m[p, k])) p = i;
            if (Math.Abs(m[p, k]) <= relativePivot * scale) return null;
            if (p != k)
            {
                for (var j = 0; j < n; j++) (m[k, j], m[p, j]) = (m[p, j], m[k, j]);
                (x[k], x[p]) = (x[p], x[k]);
            }
            for (var i = k + 1; i < n; i++)
            {
                var f = m[i, k] / m[k, k];
                if (f == 0) continue;
                for (var j = k; j < n; j++) m[i, j] -= f * m[k, j];
                x[i] -= f * x[k];
            }
        }
        for (var i = n - 1; i >= 0; i--)
        {
            var s = x[i];
            for (var j = i + 1; j < n; j++) s -= m[i, j] * x[j];
            x[i] = s / m[i, i];
        }
        return x.All(double.IsFinite) ? x : null;
    }

    /// <summary>The Jacobian of a vector function by central differences with a step scaled to each coordinate.</summary>
    internal static double[,] Jacobian(Func<double[], double[]> f, double[] x, double relativeStep = 1e-6)
    {
        var n = x.Length;
        var m = f(x).Length;
        var jacobian = new double[m, n];
        for (var j = 0; j < n; j++)
        {
            var h = relativeStep * Math.Max(1, Math.Abs(x[j]));
            var plus = (double[])x.Clone();
            var minus = (double[])x.Clone();
            plus[j] += h;
            minus[j] -= h;
            var fp = f(plus);
            var fm = f(minus);
            for (var i = 0; i < m; i++) jacobian[i, j] = (fp[i] - fm[i]) / (2 * h);
        }
        return jacobian;
    }

    internal static double MaxAbs(IEnumerable<double> values) => values.Aggregate(0.0, (a, v) => Math.Max(a, Math.Abs(v)));

    /// <summary>Whether a node mentions a call to the function named <paramref name="name"/>.</summary>
    internal static bool MentionsCall(ExpressionNode node, string name)
        => node.TraversePreOrder().OfType<FunctionExpression>().Any(f => f.Name == name);
}
