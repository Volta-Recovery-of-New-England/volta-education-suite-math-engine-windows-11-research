using System.Collections.Immutable;
using System.Globalization;
using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Calculus.AutoDiff;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.LinearAlgebra.Sparse;
using VoltaMathEngine.Transforms;
using Ex = VoltaMathEngine.Calculus.Ex;

namespace VoltaMathEngine.NumericalMethods;

/// <summary>
/// Builds a <see cref="NonlinearSystem"/> from equations by automatic differentiation. Each evaluation traces the equations into a tape; the sparsity
/// pattern of the Jacobian is read from that tape, the columns are grouped by greedy coloring so that no two columns in a group share a row, and one
/// forward sweep per group recovers every entry. The pattern is read again at every point, because a piecewise expression records only the branch it took.
/// Products J(x)v for the Jacobian-free method come from one forward sweep with the single direction v.
/// </summary>
internal static class AdSystems
{
    /// <summary>Systems up to this order with a dense enough pattern get a dense Jacobian; the rest get a sparse one.</summary>
    internal const int DenseUpTo = 64;

    /// <summary>The largest number of tangent entries one forward sweep may hold, nodes times directions; more directions are swept in chunks.</summary>
    private const long TangentBudget = 20_000_000;

    /// <summary>The largest total size of the per-node dependency sets; past it the pattern is taken as dense rather than built.</summary>
    private const long PatternBudget = 40_000_000;

    internal static IReadOnlyList<ExpressionNode> Residuals(IReadOnlyList<ExpressionNode> equations) =>
        [.. equations.Select(static e => e is BinaryExpression { Operator: "=" or "==" } eq ? Ex.Sub(eq.Left, eq.Right) : e)];

    internal static NonlinearSystem Build(IReadOnlyList<ExpressionNode> equations, IReadOnlyList<string> variables, IReadOnlyList<double> start)
    {
        var residuals = Residuals(equations);
        var n = variables.Count;
        if (residuals.Count != n)
            throw new AdException(string.Create(CultureInfo.InvariantCulture, $"A square system needs as many equations as unknowns; there are {residuals.Count} equations and {n} unknowns."));
        var cache = new TapeCache(residuals, variables);
        var first = cache.At([.. start]) ?? throw new AdException("The equations are not defined at the starting point.");
        var pattern = Pattern(first);
        var stored = pattern.Sum(static r => (long)r.Length);
        var sparse = n > NonlinearSystems.MaximumDimension || (n > DenseUpTo && stored <= (long)n * n / 4);
        var source = sparse
            ? "automatic differentiation, sparse, one forward sweep per color group of columns"
            : "automatic differentiation, dense, one forward sweep per color group of columns";
        double[]? Residual(double[] x) => cache.At(x) is { } tape ? [.. Enumerable.Range(0, n).Select(tape.Output)] : null;
        double[]? Product(double[] x, double[] v) => cache.At(x) is { } tape ? [.. ForwardMode.Jvp(tape, [.. v.Select(static d => new[] { d })]).Select(static row => row[0])] : null;
        double[]? Transpose(double[] x, double[] w) => cache.At(x) is { } tape ? [.. ReverseMode.Sweep(tape, w, null).Take(n).Select(static d => d.V)] : null;
        return sparse
            ? new NonlinearSystem(n, Residual, source, sparseJacobian: x => cache.At(x) is { } tape ? SparseJacobian(tape, n) : null, jacobianProduct: Product) { TransposeProduct = Transpose }
            : new NonlinearSystem(n, Residual, source, denseJacobian: x => cache.At(x) is { } tape ? Rows(SparseJacobian(tape, n)) : null, jacobianProduct: Product) { TransposeProduct = Transpose };
    }

    private static double[][] Rows(CsrMatrix a)
    {
        var rows = new double[a.Rows][];
        for (var i = 0; i < a.Rows; i++)
        {
            rows[i] = new double[a.Columns];
            for (var p = a.PointerArray[i]; p < a.PointerArray[i + 1]; p++) rows[i][a.ColumnArray[p]] = a.ValueArray[p];
        }
        return rows;
    }

    /// <summary>Remembers the last traced point, so the residual and the Jacobian at the same point share one trace.</summary>
    internal sealed class TapeCache(IReadOnlyList<ExpressionNode> residuals, IReadOnlyList<string> variables)
    {
        private double[]? _point;
        private AdTape? _tape;

        public int Traces { get; private set; }

        public AdTape? At(double[] x)
        {
            if (_point is not null && _point.AsSpan().SequenceEqual(x)) return _tape;
            Traces++;
            AdTape? tape;
            try { tape = AdTracer.Trace(residuals, variables, x); }
            catch (AdException ex) when (!ex.Message.StartsWith(AdCodes.ResourceLimited, StringComparison.Ordinal)) { tape = null; }
            (_point, _tape) = ((double[])x.Clone(), tape);
            return tape;
        }
    }

    /// <summary>
    /// The inputs each output depends on, propagated through the tape: an operation depends on the union of its operands, and an implicit root on the
    /// inputs its defining equation uses. Past the size budget every output is taken to depend on every input.
    /// </summary>
    internal static int[][] Pattern(AdTape tape)
    {
        var sets = NodeSets(tape);
        return [.. tape.Outputs.Select(o => sets is null ? Enumerable.Range(0, tape.InputCount).ToArray() : sets[o])];
    }

    private static int[][]? NodeSets(AdTape tape)
    {
        var count = tape.Nodes.Count;
        var sets = new int[count][];
        long total = 0;
        for (var i = 0; i < count; i++)
        {
            var node = tape.Nodes[i];
            sets[i] = node.Op switch
            {
                AdOp.Input => [node.A],
                AdOp.Constant => [],
                AdOp.Add or AdOp.Sub or AdOp.Mul or AdOp.Div or AdOp.Max or AdOp.Min => Union(sets[node.A], sets[node.B]),
                AdOp.Neg or AdOp.PowConst or AdOp.Unary => sets[node.A],
                AdOp.Implicit => ImplicitSet(node.Implicit!, tape.InputCount),
                _ => [.. Enumerable.Range(0, tape.InputCount)],
            };
            total += sets[i].Length;
            if (total > PatternBudget) return null;
        }
        return sets;
    }

    private static int[] ImplicitSet(AdImplicit data, int inputs)
    {
        var inner = NodeSets(data.Inner);
        return inner is null ? [.. Enumerable.Range(0, inputs)] : [.. inner[data.Inner.Outputs[0]].Where(j => j < inputs)];
    }

    private static int[] Union(int[] a, int[] b)
    {
        if (a.Length == 0) return b;
        if (b.Length == 0 || ReferenceEquals(a, b)) return a;
        var result = new int[a.Length + b.Length];
        int i = 0, j = 0, k = 0;
        while (i < a.Length && j < b.Length)
        {
            if (a[i] < b[j]) result[k++] = a[i++];
            else if (a[i] > b[j]) result[k++] = b[j++];
            else { result[k++] = a[i++]; j++; }
        }
        while (i < a.Length) result[k++] = a[i++];
        while (j < b.Length) result[k++] = b[j++];
        return k == result.Length ? result : result[..k];
    }

    /// <summary>
    /// Greedy coloring of the column intersection graph in natural order: each column takes the smallest color not used by a column sharing a row with it,
    /// so the columns of one color have disjoint row sets and one directional derivative gives all of them.
    /// </summary>
    internal static (int[] Colors, int Count) Color(int[][] rows, int columns)
    {
        var columnRows = new List<int>[columns];
        for (var j = 0; j < columns; j++) columnRows[j] = [];
        for (var i = 0; i < rows.Length; i++)
            foreach (var j in rows[i]) columnRows[j].Add(i);
        var colors = new int[columns];
        Array.Fill(colors, -1);
        var mark = new int[columns + 1];
        Array.Fill(mark, -1);
        var count = 0;
        for (var j = 0; j < columns; j++)
        {
            foreach (var i in columnRows[j])
                foreach (var k in rows[i])
                    if (colors[k] >= 0) mark[colors[k]] = j;
            var c = 0;
            while (mark[c] == j) c++;
            colors[j] = c;
            count = Math.Max(count, c + 1);
        }
        return (colors, count);
    }

    /// <summary>The Jacobian at the traced point from compressed forward sweeps, stored sparse.</summary>
    internal static CsrMatrix SparseJacobian(AdTape tape, int n)
    {
        var rows = Pattern(tape);
        var (colors, groups) = Color(rows, tape.InputCount);
        var values = new double[rows.Length][];
        for (var i = 0; i < rows.Length; i++) values[i] = new double[rows[i].Length];
        var chunk = (int)Math.Max(1, Math.Min(groups, TangentBudget / Math.Max(1, tape.Nodes.Count)));
        for (var c0 = 0; c0 < groups; c0 += chunk)
        {
            var width = Math.Min(chunk, groups - c0);
            var seeds = new double[tape.InputCount][];
            for (var j = 0; j < tape.InputCount; j++)
            {
                seeds[j] = new double[width];
                var local = colors[j] - c0;
                if (local >= 0 && local < width) seeds[j][local] = 1;
            }
            var jv = ForwardMode.Jvp(tape, seeds);
            for (var i = 0; i < rows.Length; i++)
                for (var p = 0; p < rows[i].Length; p++)
                {
                    var local = colors[rows[i][p]] - c0;
                    if (local >= 0 && local < width) values[i][p] = jv[i][local];
                }
        }
        var coo = new CooMatrix(rows.Length, n);
        for (var i = 0; i < rows.Length; i++)
            for (var p = 0; p < rows[i].Length; p++) coo.Add(i, rows[i][p], values[i][p]);
        return coo.ToCsr();
    }

    /// <summary>Functions that are not holomorphic, so a complex Newton step built from their derivative would be wrong.</summary>
    private static readonly HashSet<string> NonHolomorphic = new(StringComparer.OrdinalIgnoreCase) { "conj", "re", "im", "abs", "arg" };

    internal const string NonHolomorphicCode = "unsupported:nonholomorphic-complex";

    /// <summary>True when the equations or the starting point use the imaginary unit, so the system is solved over the complex numbers.</summary>
    internal static bool IsComplex(IEnumerable<ExpressionNode> nodes) => nodes.Any(static n => Mentions(n, "i"));

    private static bool Mentions(ExpressionNode node, string name) => node switch
    {
        SymbolExpression s => s.Name == name,
        UnaryExpression u => Mentions(u.Operand, name),
        BinaryExpression b => Mentions(b.Left, name) || Mentions(b.Right, name),
        FunctionExpression f => f.Arguments.Any(a => Mentions(a, name)),
        _ => false,
    };

    private static string? FirstNonHolomorphic(ExpressionNode node) => node switch
    {
        FunctionExpression f when NonHolomorphic.Contains(f.Name) => f.Name,
        FunctionExpression f => f.Arguments.Select(FirstNonHolomorphic).FirstOrDefault(static s => s is not null),
        UnaryExpression u => FirstNonHolomorphic(u.Operand),
        BinaryExpression b => FirstNonHolomorphic(b.Left) ?? FirstNonHolomorphic(b.Right),
        _ => null,
    };

    /// <summary>
    /// A complex system F(z) = 0 in n unknowns written as a real system in 2n unknowns (Re z, Im z). F must be holomorphic, so its complex Jacobian J
    /// gives the real Jacobian [[Re J, −Im J], [Im J, Re J]] by the Cauchy–Riemann equations; J comes from symbolic derivatives evaluated in complex
    /// arithmetic. conj, re, im, abs and arg are refused, since they are not holomorphic and the Newton step built this way would be wrong for them.
    /// </summary>
    internal static NonlinearSystem BuildComplex(IReadOnlyList<ExpressionNode> equations, IReadOnlyList<string> variables)
    {
        var residuals = Residuals(equations);
        var n = variables.Count;
        if (residuals.Count != n)
            throw new AdException(string.Create(CultureInfo.InvariantCulture, $"A square system needs as many equations as unknowns; there are {residuals.Count} equations and {n} unknowns."));
        if (variables.Contains("i", StringComparer.Ordinal)) throw new AdException("i is the imaginary unit and cannot be an unknown.");
        if (residuals.Select(FirstNonHolomorphic).FirstOrDefault(static s => s is not null) is { } bad)
            throw new NotSupportedException($"{NonHolomorphicCode}: {bad} is not holomorphic, so the complex Newton step is not defined for it; write the system in real and imaginary parts instead.");
        var differentiator = new CalculusDifferentiator();
        var derivatives = residuals.Select(r => variables.Select(v => differentiator.Differentiate(r, v).Expression
            ?? throw new NotSupportedException($"The derivative of {r} with respect to {v} could not be formed.")).ToArray()).ToArray();
        Dictionary<string, Complex> Env(double[] x)
        {
            var env = new Dictionary<string, Complex>(StringComparer.Ordinal);
            for (var k = 0; k < n; k++) env[variables[k]] = new Complex(x[k], x[n + k]);
            return env;
        }
        double[]? Residual(double[] x)
        {
            var env = Env(x);
            var f = new double[2 * n];
            for (var k = 0; k < n; k++)
            {
                if (ComplexAnalysisOperations.EvalAt(residuals[k], env) is not { } value) return null;
                (f[k], f[n + k]) = (value.Real, value.Imaginary);
            }
            return f;
        }
        double[][]? Jacobian(double[] x)
        {
            var env = Env(x);
            var j = new double[2 * n][];
            for (var r = 0; r < 2 * n; r++) j[r] = new double[2 * n];
            for (var a = 0; a < n; a++)
                for (var b = 0; b < n; b++)
                {
                    if (ComplexAnalysisOperations.EvalAt(derivatives[a][b], env) is not { } d) return null;
                    j[a][b] = d.Real;
                    j[a][n + b] = -d.Imaginary;
                    j[n + a][b] = d.Imaginary;
                    j[n + a][n + b] = d.Real;
                }
            return j;
        }
        return new NonlinearSystem(2 * n, Residual, "symbolic complex derivatives, holomorphic, written in real form", denseJacobian: Jacobian)
        {
            Notes = [string.Create(CultureInfo.InvariantCulture,
                $"The complex system in {n} unknowns is solved as a real system in {2 * n} (real and imaginary parts); its Jacobian [[Re J, −Im J], [Im J, Re J]] holds because the equations are holomorphic.")],
        };
    }

    /// <summary>A complex starting value given as a number such as 1 + 2i.</summary>
    internal static Complex ComplexNumber(ExpressionNode node, string what)
        => ComplexAnalysisOperations.EvalAt(node, new Dictionary<string, Complex>()) is { } value && double.IsFinite(value.Real) && double.IsFinite(value.Imaginary)
            ? value
            : throw new AdException($"Each entry of the {what} must be a number, real or complex.");
}
