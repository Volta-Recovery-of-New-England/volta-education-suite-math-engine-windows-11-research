using System.Collections.Immutable;
using System.Globalization;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Multivariable;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.LinearAlgebra;

/// <summary>
/// Calculator calls for compound matrices, the exterior algebra and tensor decompositions: <c>compound</c>, <c>wedge</c>, <c>hodge</c>, <c>mlrank</c>,
/// <c>hosvd</c>, <c>ttranks</c>, <c>cpals</c> and <c>tensorrank</c>. A three-way tensor X of shape I × J × K is entered as its K frontal slices, the I × J
/// matrices X(:, :, k), in order. Compound matrices, wedges and Hodge stars are exact for rational entries; the tensor decompositions are floating point.
/// A refusal starts with its code.
/// </summary>
internal static class TensorOperations
{
    internal const string CompoundOperation = "matrix-compound";
    internal const string WedgeOperation = "exterior-wedge";
    internal const string HodgeOperation = "exterior-hodge-star";
    internal const string MultilinearRankOperation = "tensor-multilinear-rank";
    internal const string HosvdOperation = "tensor-hosvd";
    internal const string TensorTrainOperation = "tensor-train-ranks";
    internal const string CpOperation = "tensor-cp-als";
    internal const string TensorRankOperation = "tensor-rank";

    internal static ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =>
    [
        (CompoundOperation, "k-th compound matrix C_k(A), every k×k minor in lexicographic subset order", (e, _) => LinearAlgebraOperations.Run(e, "compound", CompoundOperation, 2, args => Compound(args))),
        (WedgeOperation, "Wedge product of vectors in Rⁿ, as coordinates in the basis e_I of the k-th exterior power", (e, _) => AtLeast(e, "wedge", WedgeOperation, 1, Wedge)),
        (HodgeOperation, "Euclidean Hodge star of a k-form on Rⁿ given by its coordinates in the basis e_I", (e, _) => LinearAlgebraOperations.Run(e, "hodge", HodgeOperation, 3, args => Hodge(args))),
        (MultilinearRankOperation, "Multilinear rank of a three-way tensor given by its frontal slices, from the HOSVD", (e, _) => AtLeast(e, "mlrank", MultilinearRankOperation, 1, args => Hosvd(args, MultilinearRankOperation))),
        (HosvdOperation, "Core tensor of the full higher-order SVD of a three-way tensor, unfolded along mode 1", (e, _) => AtLeast(e, "hosvd", HosvdOperation, 1, args => Hosvd(args, HosvdOperation))),
        (TensorTrainOperation, "Tensor-train ranks of a three-way tensor at relative accuracy ε, by TT-SVD", (e, _) => AtLeast(e, "ttranks", TensorTrainOperation, 2, TensorTrain)),
        (CpOperation, "CP decomposition of a three-way tensor at a stated rank by alternating least squares, with its fit and degeneracy diagnostics", (e, _) => AtLeast(e, "cpals", CpOperation, 2, Cp)),
        (TensorRankOperation, "Tensor rank, which is refused because deciding it is NP-hard", (e, _) => AtLeast(e, "tensorrank", TensorRankOperation, 1, TensorRank)),
    ];

    private const string ConstantEntries = "Every entry must be a real constant; symbolic entries are not supported here.";

    /// <summary>Runs a call that takes at least <paramref name="minimum"/> arguments; the refusal names the call so that call ownership can be derived from it.</summary>
    private static SymbolicResult AtLeast(ExpressionNode expression, string name, string operation, int minimum, Func<ImmutableArray<ExpressionNode>, SymbolicResult> body)
        => expression is FunctionExpression call && call.Name == name && call.Arguments.Length >= minimum
            ? Guard(operation, () => body(call.Arguments))
            : SymbolicResult.Failed($"The {operation} operation expects {name} with at least {minimum} argument{(minimum == 1 ? "" : "s")}.", operation);

    private static SymbolicResult Guard(string operation, Func<SymbolicResult> body)
    {
        try
        {
            return body();
        }
        catch (Exception exception) when (exception is ArgumentException or InvalidOperationException or OverflowException or NotSupportedException or IndexOutOfRangeException)
        {
            return SymbolicResult.Failed(exception.Message, operation);
        }
    }

    private static SymbolicResult Refused(string? code, string message, string operation, IEnumerable<string>? notes = null)
    {
        var text = code is null || message.StartsWith(code, StringComparison.Ordinal) ? message : $"{code}: {message}";
        var failed = SymbolicResult.Failed(text, operation);
        var list = notes?.ToList();
        return list is { Count: > 0 } ? failed with { Notes = list } : failed;
    }

    private static string G(double value) => value.ToString("G6", CultureInfo.InvariantCulture);

    private static ExpressionNode Num(double value)
    {
        if (!double.IsFinite(value)) return Ex.Sym("undefined");
        if (value == 0) return Ex.Int(0);
        if (value == Math.Floor(value) && Math.Abs(value) < 1e15) return Ex.Int((long)value);
        if (Math.Abs(value) < 1e15 && Math.Abs(value) >= 1e-27
            && decimal.TryParse(value.ToString("G15", CultureInfo.InvariantCulture), NumberStyles.Float, CultureInfo.InvariantCulture, out var d) && d != 0)
            return d < 0 ? new UnaryExpression("-", LiteralExpression.Decimal(-d)) : LiteralExpression.Decimal(d);
        return Ex.Literal(value);
    }

    private static ExpressionNode MatrixNode(DenseMatrix m)
    {
        var entries = new ExpressionNode[m.Rows * m.Columns];
        for (var i = 0; i < m.Rows; i++)
            for (var j = 0; j < m.Columns; j++)
                entries[i * m.Columns + j] = Num(m[i, j]);
        return new MatrixExpression(m.Rows, m.Columns, entries);
    }

    private static ExpressionNode MatrixNode(ExactMatrix m) =>
        new MatrixExpression(m.Rows, m.Columns, [.. m.ToArrays().SelectMany(static r => r.Select(static v => Ex.Rat(v)))]);

    private static ExpressionNode VectorNode(IEnumerable<ExpressionNode> entries) => Ex.Fn("vector", entries.ToArray());

    private static string Basis(ImmutableArray<int> subset) => subset.Length == 0 ? "1" : string.Join("∧", subset.Select(static i => $"e{i + 1}"));

    private static ExpressionMatrix Source(MatrixExpression m) =>
        ExpressionMatrix.FromRows(Enumerable.Range(0, m.Rows).Select(r => Enumerable.Range(0, m.Columns).Select(c => m[r, c])));

    private static bool TryInteger(ExpressionNode node, out int value)
    {
        value = 0;
        if (!NumericalOperations.TryConstant(node, out var v) || !double.IsFinite(v) || v != Math.Floor(v) || Math.Abs(v) > 1_000_000) return false;
        value = (int)v;
        return true;
    }

    /// <summary>Reads vector(...) arguments as rows; the rows are exact when every entry is rational and floating point otherwise.</summary>
    private static string? ReadVectors(IReadOnlyList<ExpressionNode> args, out Rational[][]? exact, out double[][] dense)
    {
        exact = null;
        dense = [];
        var rows = new List<ExpressionNode[]>();
        foreach (var argument in args)
        {
            if (argument is not FunctionExpression { Name: "vector" } list || list.Arguments.Length == 0) return "Each argument must be a vector(...).";
            rows.Add([.. list.Arguments]);
        }
        if (rows.Any(r => r.Length != rows[0].Length)) return "All vectors must have the same length.";
        var source = ExpressionMatrix.FromRows(rows);
        if (!LinearAlgebraOperations.TryConstants(source, out var values)) return ConstantEntries;
        dense = values;
        if (!LinearAlgebraOperations.NumericalArgument && LinearAlgebraProvider.TryExact(source, out var rational)) exact = rational.ToArrays();
        return null;
    }

    /// <summary>Reads frontal slices X(:, :, k) into a tensor of shape I × J × K, stored with the last index varying fastest.</summary>
    private static string? ReadTensor(IReadOnlyList<ExpressionNode> slices, out Tensor? tensor)
    {
        tensor = null;
        var values = new List<double[][]>();
        foreach (var slice in slices)
        {
            if (slice is not MatrixExpression m) return "Each frontal slice must be a matrix object.";
            if (!LinearAlgebraOperations.TryConstants(Source(m), out var entries)) return ConstantEntries;
            values.Add(entries);
        }
        int rows = values[0].Length, columns = rows == 0 ? 0 : values[0][0].Length, depth = values.Count;
        if (values.Any(v => v.Length != rows || (rows > 0 && v[0].Length != columns))) return "All frontal slices must have the same size.";
        var data = new double[rows * columns * depth];
        for (var i = 0; i < rows; i++)
            for (var j = 0; j < columns; j++)
                for (var k = 0; k < depth; k++)
                    data[(i * columns + j) * depth + k] = values[k][i][j];
        tensor = new Tensor([rows, columns, depth], data);
        return null;
    }

    private static string Shape(Tensor x) => string.Join(" × ", x.Shape);

    // ---- compound matrices and the exterior algebra -------------------------------------------------------------------------------------------

    private static SymbolicResult Compound(ImmutableArray<ExpressionNode> args) => Guard(CompoundOperation, () =>
    {
        if (args[0] is not MatrixExpression m) return SymbolicResult.Failed("The first argument must be a matrix object.", CompoundOperation);
        if (!TryInteger(args[1], out var k)) return SymbolicResult.Failed("The order k must be a whole number.", CompoundOperation);
        var source = Source(m);
        CompoundMatrixResult result;
        if (!LinearAlgebraOperations.NumericalArgument && LinearAlgebraProvider.TryExact(source, out var exact)) result = ExteriorAlgebra.Compound(exact, k);
        else if (LinearAlgebraOperations.TryConstants(source, out var values)) result = ExteriorAlgebra.Compound(DenseMatrix.FromRows(values), k);
        else return SymbolicResult.Failed(ConstantEntries, CompoundOperation);
        if (result.IsRefused) return Refused(result.Refusal, result.Message, CompoundOperation);
        var notes = new List<string>
        {
            $"Method: {result.Method}.",
            $"Rows: {string.Join(", ", result.RowSubsets.Select(Rows))}.",
            $"Columns: {string.Join(", ", result.ColumnSubsets.Select(Rows))}.",
        };
        if (!string.IsNullOrWhiteSpace(result.Message)) notes.Add(result.Message);
        var node = result.ExactValue is { } e ? MatrixNode(e) : MatrixNode(result.Value!);
        return ApproximationOperations.Report(CompoundOperation, node, result.Status, notes);

        static string Rows(ImmutableArray<int> subset) => "{" + string.Join(",", subset.Select(static i => i + 1)) + "}";
    });

    private static SymbolicResult FormResult(ExteriorResult result, string operation)
    {
        if (result.IsRefused) return Refused(result.Refusal, result.Message, operation);
        var (dimension, degree) = result.ExactForm is { } ef ? (ef.Dimension, ef.Degree) : (result.Form!.Dimension, result.Form!.Degree);
        var subsets = ExteriorAlgebra.Subsets(dimension, degree);
        ExpressionNode node = result.ExactForm is { } exact
            ? VectorNode(exact.Coefficients.Select(static c => Ex.Rat(c)))
            : VectorNode(result.Form!.Coefficients.Select(Num));
        var notes = new List<string>
        {
            $"Method: {result.Method}.",
            $"A {degree}-form on R^{dimension}. The coordinates are for the basis {string.Join(", ", subsets.Select(Basis))}, in that order.",
        };
        if (!string.IsNullOrWhiteSpace(result.Message)) notes.Add(result.Message);
        return ApproximationOperations.Report(operation, node, result.Status, notes);
    }

    private static SymbolicResult Wedge(ImmutableArray<ExpressionNode> args)
    {
        if (ReadVectors(args, out var exact, out var dense) is { } problem) return SymbolicResult.Failed(problem, WedgeOperation);
        var result = exact is not null
            ? ExteriorAlgebra.WedgeOfVectors(exact.Select(static r => (IReadOnlyList<Rational>)r).ToList())
            : ExteriorAlgebra.WedgeOfVectors(dense.Select(static r => (IReadOnlyList<double>)r).ToList());
        return FormResult(result, WedgeOperation);
    }

    private static SymbolicResult Hodge(ImmutableArray<ExpressionNode> args) => Guard(HodgeOperation, () =>
    {
        if (!TryInteger(args[1], out var n) || !TryInteger(args[2], out var k) || n < 1 || k < 0 || k > n)
            return SymbolicResult.Failed("The dimension n and the degree k must be whole numbers with 0 ≤ k ≤ n and n ≥ 1.", HodgeOperation);
        if (ReadVectors([args[0]], out var exact, out var dense) is { } problem) return SymbolicResult.Failed(problem, HodgeOperation);
        var expected = ExteriorAlgebra.Binomial(n, k);
        if (dense[0].Length != expected)
            return SymbolicResult.Failed(string.Create(CultureInfo.InvariantCulture, $"A {k}-form on R^{n} has C({n}, {k}) = {expected} coordinates, but {dense[0].Length} were given."), HodgeOperation);
        var result = exact is not null
            ? ExteriorAlgebra.HodgeStar(new ExactExteriorForm(n, k, [.. exact[0]]))
            : ExteriorAlgebra.HodgeStar(new ExteriorForm(n, k, [.. dense[0]]));
        return FormResult(result, HodgeOperation);
    });

    // ---- tensor decompositions ----------------------------------------------------------------------------------------------------------------

    private static SymbolicResult Hosvd(ImmutableArray<ExpressionNode> slices, string operation)
    {
        if (ReadTensor(slices, out var x) is { } problem) return SymbolicResult.Failed(problem, operation);
        var result = TensorDecompositions.Hosvd(x!);
        var notes = new List<string> { $"Method: {result.Method}.", $"The tensor has shape {Shape(x!)}, read from {slices.Length} frontal slices." };
        if (result.IsRefused) return Refused(result.Refusal, result.Message, operation, notes);
        notes.Add($"Multilinear rank ({string.Join(", ", result.MultilinearRanks)}): the mode singular values above {G(result.RankThreshold)}.");
        for (var mode = 0; mode < result.ModeSingularValues.Length; mode++)
            notes.Add($"Mode {mode + 1} singular values: {string.Join(", ", result.ModeSingularValues[mode].Select(G))}.");
        notes.Add($"Reconstruction X = S ×₁ U₁ ×₂ U₂ ×₃ U₃: relative error {G(result.FullReconstructionError)}, recomputed from the factors.");
        notes.Add($"All-orthogonality of the core, relative to ‖X‖²: {G(result.AllOrthogonality)}. Slice norms {(result.OrderingHolds ? "are" : "are not")} in decreasing order. Loss of orthonormality in the factors: {G(result.FactorOrthonormality)}.");
        notes.AddRange(result.Caveats);
        if (!string.IsNullOrWhiteSpace(result.Message)) notes.Add(result.Message);
        ExpressionNode node = operation == MultilinearRankOperation
            ? VectorNode(result.MultilinearRanks.Select(static r => (ExpressionNode)Ex.Int(r)))
            : MatrixNode(TensorDecompositions.Unfold(result.Core!, 0).ToMatrix());
        if (operation == HosvdOperation) notes.Insert(1, "The value is the core tensor S unfolded along mode 1: row i holds S(i, j, k) at column j + J·k, with j and k counted from 0.");
        return ApproximationOperations.Report(operation, node, result.Status, notes);
    }

    private static SymbolicResult TensorTrain(ImmutableArray<ExpressionNode> args)
    {
        if (!NumericalOperations.TryConstant(args[0], out var epsilon) || !double.IsFinite(epsilon) || epsilon < 0)
            return SymbolicResult.Failed("The accuracy ε must be a nonnegative real constant.", TensorTrainOperation);
        if (ReadTensor(args[1..], out var x) is { } problem) return SymbolicResult.Failed(problem, TensorTrainOperation);
        var result = TensorDecompositions.TensorTrainSvd(x!, epsilon);
        var notes = new List<string> { $"Method: {result.Method}.", $"The tensor has shape {Shape(x!)}." };
        if (result.IsRefused) return Refused(result.Refusal, result.Message, TensorTrainOperation, notes);
        notes.Add($"Each step discards singular values whose root sum of squares is at most δ = {G(result.TruncationThreshold)}, so ‖X − X_TT‖ ≤ ε‖X‖ = {G(result.ErrorBound)}.");
        notes.Add($"Measured ‖X − X_TT‖ = {G(result.ActualError)} (relative {G(result.RelativeError)}), from the reconstructed train.");
        notes.Add($"The train stores {result.ParameterCount} numbers.");
        if (!string.IsNullOrWhiteSpace(result.Message)) notes.Add(result.Message);
        return ApproximationOperations.Report(TensorTrainOperation, VectorNode(result.Ranks.Select(static r => (ExpressionNode)Ex.Int(r))), result.Status, notes);
    }

    private static SymbolicResult Cp(ImmutableArray<ExpressionNode> args)
    {
        if (!TryInteger(args[0], out var rank) || rank < 1) return SymbolicResult.Failed("The rank must be a positive whole number.", CpOperation);
        if (ReadTensor(args[1..], out var x) is { } problem) return SymbolicResult.Failed(problem, CpOperation);
        var result = TensorDecompositions.CpAls(x!, rank);
        var notes = new List<string> { $"Method: {result.Method}.", $"The tensor has shape {Shape(x!)}." };
        if (result.IsRefused) return Refused(result.Refusal, result.Message, CpOperation, notes);
        notes.Add($"The value is the vector of component weights λ_r; each factor column has unit norm.");
        notes.Add($"Fit 1 − ‖X − X̂‖/‖X‖ = {G(result.Fit)} after {result.Iterations} sweeps; {(result.Converged ? "the fit settled" : "the iteration limit was reached")}.");
        if (result.ReseededColumns > 0) notes.Add($"{result.ReseededColumns} factor column{(result.ReseededColumns == 1 ? "" : "s")} collapsed and {(result.ReseededColumns == 1 ? "was" : "were")} restarted.");
        if (result.Diagnostics is { } diagnostics)
        {
            notes.Add($"Smallest congruence between two components: {G(diagnostics.MinimumCongruence)}. Growth of the largest weight over the second half of the run: {G(diagnostics.NormGrowth)}.");
            if (!string.IsNullOrWhiteSpace(diagnostics.Summary)) notes.Add(diagnostics.Summary);
        }
        notes.AddRange(result.Notes);
        if (!string.IsNullOrWhiteSpace(result.Message)) notes.Add(result.Message);
        return ApproximationOperations.Report(CpOperation, VectorNode(result.Weights.Select(Num)), result.Status, notes);
    }

    private static SymbolicResult TensorRank(ImmutableArray<ExpressionNode> slices)
    {
        if (ReadTensor(slices, out var x) is { } problem) return SymbolicResult.Failed(problem, TensorRankOperation);
        var result = TensorDecompositions.TensorRank(x!);
        return Refused(result.Refusal, result.Message, TensorRankOperation);
    }
}
