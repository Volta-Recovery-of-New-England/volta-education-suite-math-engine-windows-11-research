using System.Numerics;
using System.Collections.Immutable;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Multivariable;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Solving;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.LinearAlgebra;

/// <summary>
/// Calculator surfaces for the numerical factorizations, tensor contraction, Kronecker products and generalized eigenvalues: <c>lu</c>, <c>qr</c>,
/// <c>cholesky</c>, <c>svd</c>, <c>pinv</c>, <c>lstsq</c>, <c>einsum</c>, <c>kron</c>, <c>kronsum</c> and <c>qz</c>. A factorization that has several factors takes a second argument naming the one wanted, such as <c>lu(A,L)</c>, so every call returns one
/// matrix or vector. Entries must be real constants (rationals, radicals, pi, ...); results are numerical and the rule names say so. Nothing here treats a
/// matrix with a free symbol as numbers.
/// </summary>
internal static class DecompositionOperations
{
    public const string Lu = "matrix-lu";
    public const string Qr = "matrix-qr";
    public const string Cholesky = "matrix-cholesky";
    public const string Schur = "matrix-schur";
    public const string Svd = "matrix-svd";
    public const string PseudoInverse = "matrix-pinv";
    public const string LeastSquaresOperation = "linear-lstsq";
    public const string Einsum = "tensor-einsum";
    public const string KroneckerProduct = "matrix-kronecker-product";
    public const string KroneckerSum = "matrix-kronecker-sum";
    public const string GeneralizedEigenvalues = "matrix-generalized-eigenvalues";

    public static ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All { get; } =
    [
        (Lu, "LU factorization with partial pivoting of a real square matrix: lu(A,L), lu(A,U) or lu(A,P) with P A = L U", (e, _) => LinearAlgebraOperations.Run(e, "lu", Lu, 2, args => Factor(args, Lu, ["L", "U", "P"], LuFactor))),
        (Qr, "Householder QR factorization of a real matrix: qr(A,Q) or qr(A,R) with A = Q R", (e, _) => LinearAlgebraOperations.Run(e, "qr", Qr, 2, args => Factor(args, Qr, ["Q", "R"], QrFactor))),
        (Schur, "Real Schur form of a real square matrix: schur(A,Q) or schur(A,T) with A = Q T Qᵀ, Q orthogonal and T quasi upper triangular (2 by 2 blocks hold complex conjugate pairs)", (e, _) => LinearAlgebraOperations.Run(e, "schur", Schur, 2, args => Factor(args, Schur, ["Q", "T"], SchurFactor))),
        (Cholesky, "Cholesky factor L of a symmetric positive definite matrix with A = L Lᵀ", (e, _) => LinearAlgebraOperations.Run(e, "cholesky", Cholesky, 1, args => CholeskyOf(args[0]))),
        (Svd, "Singular value decomposition of a real matrix: svd(A,U), svd(A,S) for the singular values, or svd(A,V) with A = U diag(S) Vᵀ", (e, _) => LinearAlgebraOperations.Run(e, "svd", Svd, 2, args => Factor(args, Svd, ["U", "S", "V"], SvdFactor))),
        (PseudoInverse, "Moore-Penrose pseudoinverse of a real matrix", (e, _) => LinearAlgebraOperations.Run(e, "pinv", PseudoInverse, 1, args => Pinv(args[0]))),
        (LeastSquaresOperation, "Least squares solution of A x = b: the QR solution for independent columns, otherwise the minimum-norm SVD solution", (e, _) => LinearAlgebraOperations.Run(e, "lstsq", LeastSquaresOperation, 2, args => Lstsq(args[0], args[1]))),
        (Einsum, "Einstein summation of matrices, vectors and scalars with a quoted subscript string such as einsum(\"ij,jk->ik\",A,B)", (e, _) => EinsumOf(e)),
        (KroneckerProduct, "Kronecker product A ⊗ B of two real matrices: the block matrix whose (i, j) block is a_ij B", (e, _) => LinearAlgebraOperations.Run(e, "kron", KroneckerProduct, 2, args => Pair(args, KroneckerProduct, Kronecker.Product))),
        (KroneckerSum, "Kronecker sum A ⊕ B = A ⊗ I + I ⊗ B of two real square matrices", (e, _) => LinearAlgebraOperations.Run(e, "kronsum", KroneckerSum, 2, args => Pair(args, KroneckerSum, Kronecker.Sum))),
        (GeneralizedEigenvalues, "Eigenvalues of the pencil A − λB by the QZ algorithm, with infinite eigenvalues reported as infinite: qz(A,B)", (e, _) => LinearAlgebraOperations.Run(e, "qz", GeneralizedEigenvalues, 2, args => Pencil(args[0], args[1]))),
    ];

    private static string Rule(string operation) => operation + "-numerical-from-constant-entries";

    private static SymbolicResult Single(ExpressionNode node, string operation, Func<DenseMatrix, SymbolicResult> body)
        => LinearAlgebraOperations.MatrixArg(node, operation, m => LinearAlgebraOperations.TryConstants(m, out var values)
            ? Guard(operation, () => body(DenseMatrix.FromRows(values)))
            : SymbolicResult.Failed("This operation is numerical and needs every matrix entry to be a real constant; symbolic entries are not supported here.", operation));

    private static SymbolicResult CholeskyOf(ExpressionNode node)
    {
        if (!LinearAlgebraOperations.NumericalArgument
            && LinearAlgebraOperations.MatrixArg(node, Cholesky, source => LinearAlgebraProvider.TryExact(source, out var exact) && ExactDecompositions.Cholesky(exact) is { } factor
                ? SymbolicResult.Evaluated(factor, Cholesky) with { Rules = ["cholesky-exact-from-the-rational-ldl-factorization"] }
                : SymbolicResult.Failed("not exact", Cholesky)) is { Status: SymbolicResultStatus.Evaluated } exactResult)
            return exactResult;
        return Single(node, Cholesky, CholeskyFactor);
    }

    private static SymbolicResult Factor(ImmutableArray<ExpressionNode> args, string operation, string[] factors, Func<DenseMatrix, string, SymbolicResult> body)
    {
        var name = args[1] is SymbolExpression symbol ? symbol.Name : null;
        if (name is null || !factors.Contains(name, StringComparer.Ordinal))
            return SymbolicResult.Failed($"The second argument names the factor wanted: {string.Join(", ", factors)}.", operation);
        if (operation == Lu && !LinearAlgebraOperations.NumericalArgument
            && LinearAlgebraOperations.MatrixArg(args[0], operation, source => LinearAlgebraProvider.TryExact(source, out var exact) && ExactDecompositions.Lu(exact, name) is { } node
                ? SymbolicResult.Evaluated(node, operation) with { Rules = ["lu-exact-rational-partial-pivoting"] }
                : SymbolicResult.Failed("not exact", operation)) is { Status: SymbolicResultStatus.Evaluated } exactLu)
            return exactLu;
        if (operation == Svd && name == "S" && !LinearAlgebraOperations.NumericalArgument
            && LinearAlgebraOperations.MatrixArg(args[0], operation, source => LinearAlgebraProvider.TryExact(source, out var exact) && ExactSurdSpectrum.TrySingularValues(exact, out var values)
                ? SymbolicResult.Evaluated(Ex.Fn("vector", values), operation) with { Rules = ["svd-exact-singular-values-from-the-gram-matrix"] }
                : SymbolicResult.Failed("not exact", operation)) is { Status: SymbolicResultStatus.Evaluated } exactResult)
            return exactResult;
        return Single(args[0], operation, m => body(m, name));
    }

    /// <summary>Runs a body and turns the argument and range exceptions of the dense layer into a refusal that names the reason.</summary>
    private static SymbolicResult Guard(string operation, Func<SymbolicResult> body)
    {
        try
        {
            return body();
        }
        catch (Exception exception) when (exception is ArgumentException or InvalidOperationException or OverflowException or NotSupportedException)
        {
            return SymbolicResult.Failed(exception.Message, operation);
        }
    }

    private static SymbolicResult Numeric(DenseMatrix m, string operation)
    {
        var entries = new ExpressionNode[m.Rows * m.Columns];
        for (var i = 0; i < m.Rows; i++)
            for (var j = 0; j < m.Columns; j++)
            {
                var v = m[i, j];
                if (!double.IsFinite(v) || Math.Abs(v) >= 1e15 || v != 0 && Math.Abs(v) < 1e-27)
                    return SymbolicResult.Failed($"The result has an entry ({v:G6}) outside the range the calculator can display exactly as a decimal.", operation);
                entries[i * m.Columns + j] = Num(v);
            }
        return SymbolicResult.Evaluated(new MatrixExpression(m.Rows, m.Columns, entries), operation) with { Rules = [Rule(operation)] };
    }

    private static SymbolicResult Vector(IEnumerable<double> values, string operation, params string[] rules)
    {
        var list = values.ToArray();
        if (list.Any(static v => !double.IsFinite(v) || Math.Abs(v) >= 1e15 || v != 0 && Math.Abs(v) < 1e-27))
            return SymbolicResult.Failed("The result has an entry outside the range the calculator can display exactly as a decimal.", operation);
        return SymbolicResult.Evaluated(Ex.Fn("vector", list.Select(static v => Num(v)).ToArray()), operation) with { Rules = [.. rules] };
    }

    private static SymbolicResult Refuse<T>(string operation, LinearOutcome<T> outcome)
        => SymbolicResult.Failed(outcome.Diagnostic ?? "The factorization was not produced.", operation);

    /// <summary>Applies a dense operation of two constant matrices and shows the matrix it returns.</summary>
    private static SymbolicResult Pair(ImmutableArray<ExpressionNode> args, string operation, Func<DenseMatrix, DenseMatrix, LinearOutcome<DenseMatrix>> body)
        => Single(args[0], operation, a => Single(args[1], operation, b =>
        {
            var outcome = body(a, b);
            return outcome.IsOk ? Numeric(outcome.Value!, operation) : Refuse(operation, outcome);
        }));

    /// <summary>
    /// The eigenvalues of A − λB. When both matrices are rational the pencil is first tested for singularity in exact arithmetic, so a singular pencil is
    /// refused with its code rather than given meaningless pairs. The eigenvalues themselves come from floating point and are never reported as decided.
    /// </summary>
    private static SymbolicResult Pencil(ExpressionNode left, ExpressionNode right)
        => LinearAlgebraOperations.MatrixArg(left, GeneralizedEigenvalues, a => LinearAlgebraOperations.MatrixArg(right, GeneralizedEigenvalues, b =>
        {
            if (!LinearAlgebraOperations.TryConstants(a, out var av) || !LinearAlgebraOperations.TryConstants(b, out var bv))
                return SymbolicResult.Failed("This operation is numerical and needs every matrix entry to be a real constant; symbolic entries are not supported here.", GeneralizedEigenvalues);
            if (a.RowCount != a.ColumnCount || b.RowCount != b.ColumnCount || a.RowCount != b.RowCount)
                return SymbolicResult.Failed("The pencil needs two square matrices of the same size.", GeneralizedEigenvalues);
            ExactMatrix? exactA = null, exactB = null;
            if (!LinearAlgebraOperations.NumericalArgument && LinearAlgebraProvider.TryExact(a, out var ea) && LinearAlgebraProvider.TryExact(b, out var eb)) (exactA, exactB) = (ea, eb);
            return Guard(GeneralizedEigenvalues, () => PencilAnswer(GeneralizedEigen.Solve(DenseMatrix.FromRows(av), DenseMatrix.FromRows(bv), exactA, exactB)));
        }));

    private static SymbolicResult PencilAnswer(GeneralizedEigenResult result)
    {
        if (result.Refusal is { } code) return SymbolicResult.Failed($"{code}: {result.Message}", GeneralizedEigenvalues);
        var notes = new List<string> { $"Method: {result.Method}." };
        if (!string.IsNullOrWhiteSpace(result.Message)) notes.Add(result.Message);
        if (result.Pairs.IsEmpty) return ApproximationOperations.Report(GeneralizedEigenvalues, new SymbolExpression("none"), result.Status, notes);
        var values = result.Pairs.Select(pair => pair.Eigenvalue is { } z ? ComplexNum(z, 1e-12 * Math.Max(1, Complex.Abs(z))) : new SymbolExpression("infinity")).ToArray();
        if (result.Pairs.Any(static pair => pair.Infinite)) notes.Add("An eigenvalue shown as infinity has β = 0 in its pair (α, β): B is singular in that direction.");
        return ApproximationOperations.Report(GeneralizedEigenvalues, Ex.Fn("vector", values), result.Status, notes);
    }

    /// <summary>A complex number as a + b i, with a part smaller than <paramref name="tolerance"/> shown as zero.</summary>
    private static ExpressionNode ComplexNum(Complex z, double tolerance)
    {
        double Clean(double v) => Math.Abs(v) < tolerance ? 0 : v;
        var (re, im) = (Clean(z.Real), Clean(z.Imaginary));
        if (im == 0) return Num(re);
        ExpressionNode unit = Math.Abs(im) == 1 ? Ex.Sym("i") : new BinaryExpression("*", Num(Math.Abs(im)), Ex.Sym("i"));
        if (re == 0) return im < 0 ? new UnaryExpression("-", unit) : unit;
        return new BinaryExpression(im < 0 ? "-" : "+", Num(re), unit);
    }

    private static DenseMatrix Permutation(ImmutableArray<int> permutation)
    {
        var n = permutation.Length;
        var p = new double[n][];
        for (var i = 0; i < n; i++) { p[i] = new double[n]; p[i][permutation[i]] = 1; }
        return DenseMatrix.FromRows(p);
    }

    private static SymbolicResult LuFactor(DenseMatrix m, string factor)
    {
        if (!m.IsSquare) return SymbolicResult.Failed("LU needs a square matrix.", Lu);
        var lu = m.LuDecomposition();
        if (!lu.IsOk) return Refuse(Lu, lu);
        var value = lu.Value!;
        return Numeric(factor switch { "L" => value.L, "U" => value.U, _ => Permutation(value.Permutation) }, Lu);
    }

    private static SymbolicResult SchurFactor(DenseMatrix m, string factor)
    {
        if (!m.IsSquare) return SymbolicResult.Failed("The Schur form needs a square matrix.", Schur);
        var schur = DenseSpectral.RealSchur(m);
        if (!schur.IsOk) return Refuse(Schur, schur);
        return Numeric(factor == "Q" ? schur.Value!.Q : schur.Value!.T, Schur);
    }

    private static SymbolicResult QrFactor(DenseMatrix m, string factor)
    {
        var qr = m.QrDecomposition();
        if (!qr.IsOk) return Refuse(Qr, qr);
        return Numeric(factor == "Q" ? qr.Value!.Q : qr.Value!.R, Qr);
    }

    private static SymbolicResult CholeskyFactor(DenseMatrix m)
    {
        var l = m.Cholesky();
        return l.IsOk ? Numeric(l.Value!, Cholesky) : Refuse(Cholesky, l);
    }

    private static SymbolicResult SvdFactor(DenseMatrix m, string factor)
    {
        var svd = DenseSpectral.SingularValueDecomposition(m);
        if (!svd.IsOk) return Refuse(Svd, svd);
        return factor == "S" ? Vector(svd.Value!.SingularValues, Svd, Rule(Svd)) : Numeric(factor == "U" ? svd.Value!.U : svd.Value!.V, Svd);
    }

    /// <summary>For exact rational input the rank is known exactly, so a numerical cutoff that disagrees with it is refused instead of silently returning the pseudo-inverse of a different matrix.</summary>
    private static string? RankConflict(ExpressionMatrix source, DenseMatrix dense)
    {
        if (!LinearAlgebraProvider.TryExact(source, out var exact)) return null;
        var numerical = DenseSpectral.NumericalRank(dense);
        if (!numerical.IsOk || numerical.Value == exact.Rank()) return null;
        return $"The matrix has exact rank {exact.Rank()} but its singular values separate by more than double precision resolves (numerical rank {numerical.Value}), so a floating-point result would be the pseudo-inverse of a different matrix.";
    }

    private static SymbolicResult Pinv(ExpressionNode node)
        => LinearAlgebraOperations.MatrixArg(node, PseudoInverse, m =>
        {
            if (!LinearAlgebraOperations.NumericalArgument && LinearAlgebraProvider.TryExact(m, out var exactMatrix) && ExactDecompositions.PseudoInverse(exactMatrix) is { } exactPinv)
                return SymbolicResult.Evaluated(LinearAlgebraProvider.FromExact(exactPinv).ToExpression(), PseudoInverse) with { Rules = ["pinv-exact-from-the-full-rank-factorization"] };
            if (!LinearAlgebraOperations.TryConstants(m, out var values))
                return SymbolicResult.Failed("This operation is numerical and needs every matrix entry to be a real constant; symbolic entries are not supported here.", PseudoInverse);
            return Guard(PseudoInverse, () =>
            {
                var dense = DenseMatrix.FromRows(values);
                var conflict = RankConflict(m, dense);
                return conflict is null ? PinvOf(dense) : SymbolicResult.Failed(conflict, PseudoInverse);
            });
        });

    private static SymbolicResult PinvOf(DenseMatrix m)
    {
        var pinv = DenseSpectral.PseudoInverse(m);
        return pinv.IsOk ? Numeric(pinv.Value!, PseudoInverse) : Refuse(PseudoInverse, pinv);
    }

    private static bool TryVector(ExpressionNode node, out double[] values)
    {
        values = [];
        if (node is not FunctionExpression { Name: var name } call || !name.Equals("vector", StringComparison.OrdinalIgnoreCase)) return false;
        var list = new double[call.Arguments.Length];
        for (var i = 0; i < list.Length; i++)
        {
            var entry = call.Arguments[i];
            if (entry.TraversePreOrder().OfType<SymbolExpression>().Any(static s => !Solving.SolverRequest.IsConstantName(s.Name))) return false;
            if (!DoubleFunction.TryCompile(entry, "constant_probe", out var function, out _) || !double.IsFinite(list[i] = function(0))) return false;
        }
        values = list;
        return true;
    }

    private static SymbolicResult Lstsq(ExpressionNode matrix, ExpressionNode rhs)
        => LinearAlgebraOperations.MatrixArg(matrix, LeastSquaresOperation, m =>
        {
            if (!LinearAlgebraOperations.NumericalArgument && LinearAlgebraProvider.TryExact(m, out var exactA) && rhs is FunctionExpression { Name: "vector" } rhsCall
                && rhsCall.Arguments.Select(static x => Ex.TryRational(x, out var r) ? (VoltaMathEngine.Numerics.Rational?)r : null).ToArray() is var exactB && exactB.All(static r => r is not null)
                && ExactDecompositions.LeastSquares(exactA, [.. exactB.Select(static r => r!.Value)]) is { } exactX)
                return SymbolicResult.Evaluated(exactX, LeastSquaresOperation) with { Rules = ["least-squares-exact-minimum-norm-from-the-pseudo-inverse"] };
            if (!LinearAlgebraOperations.TryConstants(m, out var values) || !TryVector(rhs, out var b))
                return SymbolicResult.Failed("Least squares is numerical and needs a matrix of real constants and a right-hand side vector(...) of real constants.", LeastSquaresOperation);
            return Guard(LeastSquaresOperation, () =>
            {
                var a = DenseMatrix.FromRows(values);
                if (b.Length != a.Rows) return SymbolicResult.Failed($"The right-hand side has {b.Length} entries but the matrix has {a.Rows} rows.", LeastSquaresOperation);
                var conflict = RankConflict(m, a);
                if (conflict is not null) return SymbolicResult.Failed(conflict, LeastSquaresOperation);
                var qr = DenseSpectral.LeastSquaresQr(a, b);
                if (qr.IsOk) return Vector(qr.Value!.Estimate, LeastSquaresOperation, "least-squares-by-qr-numerical");
                var svd = DenseSpectral.LeastSquaresSvd(a, b);
                return svd.IsOk ? Vector(svd.Value!.Estimate, LeastSquaresOperation, "least-squares-minimum-norm-by-svd-numerical") : Refuse(LeastSquaresOperation, svd);
            });
        });

    private static SymbolicResult EinsumOf(ExpressionNode expression)
    {
        if (expression is not FunctionExpression { Name: "einsum" } call || call.Arguments.Length < 2)
            return SymbolicResult.Failed("The einsum operation expects einsum(\"subscripts\",operand,...) with at least one operand.", Einsum);
        if (call.Arguments[0] is not LiteralExpression { LiteralKind: LiteralKind.Text, Value: var subscripts })
            return SymbolicResult.Failed("The first argument must be a quoted subscript string such as \"ij,jk->ik\".", Einsum);
        var operands = new List<Tensor>();
        foreach (var argument in call.Arguments.Skip(1))
        {
            if (argument is MatrixExpression raw)
            {
                var matrix = ExpressionMatrix.FromRows(Enumerable.Range(0, raw.Rows).Select(i => Enumerable.Range(0, raw.Columns).Select(j => raw[i, j])));
                if (!LinearAlgebraOperations.TryConstants(matrix, out var values)) return SymbolicResult.Failed("Every einsum operand entry must be a real constant.", Einsum);
                operands.Add(raw.Rows == 0 || raw.Columns == 0 ? new Tensor([raw.Rows, raw.Columns], []) : Tensor.FromMatrix(DenseMatrix.FromRows(values)));
            }
            else if (TryVector(argument, out var vector)) operands.Add(Tensor.FromVector(vector));
            else if (argument is not FunctionExpression && !argument.TraversePreOrder().OfType<SymbolExpression>().Any(static s => !Solving.SolverRequest.IsConstantName(s.Name))
                     && DoubleFunction.TryCompile(argument, "constant_probe", out var scalar, out _) && double.IsFinite(scalar(0))) operands.Add(Tensor.Scalar(scalar(0)));
            else return SymbolicResult.Failed("Every einsum operand must be a matrix, a vector(...) or a real constant.", Einsum);
        }
        return Guard(Einsum, () =>
        {
            var result = Tensor.Einsum(subscripts, [.. operands]);
            return result.Rank switch
            {
                0 => Scalar(result.Data[0]),
                1 => Vector(result.Data, Einsum, Rule(Einsum)),
                2 => Numeric(result.ToMatrix(), Einsum),
                _ => SymbolicResult.Failed($"The contraction has rank {result.Rank}; the calculator shows only scalars, vectors and matrices.", Einsum)
            };
        });
    }

    /// <summary>A double as a short decimal literal (15 significant digits), so results read as 0.6 rather than a huge fraction.</summary>
    /// <summary>Operations whose answer is numerical for real-constant entries anyway, so an argument written with matrix arithmetic over irrational entries may be reduced numerically for them.</summary>
    internal static bool IsNumericalOperation(string operation)
        => operation is LinearAlgebraOperations.Eigenvalues or LinearAlgebraOperations.Rank || All.Any(o => o.Name == operation);

    /// <summary>Evaluates +, -, *, /, a whole-number power and negation over matrices and real constants in doubles; null when the argument is not such an expression or is not a matrix.</summary>
    internal static ExpressionNode? NumericalMatrix(ExpressionNode node)
    {
        try
        {
            return Evaluate(node) is DenseMatrix m ? Numeric(m, "matrix-arithmetic").Expression : null;
        }
        catch (Exception exception) when (exception is ArgumentException or InvalidOperationException or OverflowException or NotSupportedException)
        {
            return null;
        }
    }

    private static object? Evaluate(ExpressionNode node)
    {
        switch (node)
        {
            case MatrixExpression matrix:
                var rows = ExpressionMatrix.FromRows(Enumerable.Range(0, matrix.Rows).Select(i => Enumerable.Range(0, matrix.Columns).Select(j => matrix[i, j])));
                return LinearAlgebraOperations.TryConstants(rows, out var values) ? DenseMatrix.FromRows(values) : null;
            case UnaryExpression { Operator: "-" } negated:
                return Evaluate(negated.Operand) switch { DenseMatrix a => -1.0 * a, double d => -d, _ => null };
            case BinaryExpression binary:
                var left = Evaluate(binary.Left);
                var right = left is null ? null : Evaluate(binary.Right);
                if (left is null || right is null) return null;
                return (binary.Operator, left, right) switch
                {
                    ("+", DenseMatrix a, DenseMatrix b) => a + b,
                    ("-", DenseMatrix a, DenseMatrix b) => a - b,
                    ("+", double x, double y) => x + y,
                    ("-", double x, double y) => x - y,
                    ("*", double x, double y) => x * y,
                    ("*", double x, DenseMatrix b) => x * b,
                    ("*", DenseMatrix a, double y) => y * a,
                    ("*", DenseMatrix a, DenseMatrix b) when a.Columns == b.Rows => a * b,
                    ("/", DenseMatrix a, double y) when y != 0 => (1.0 / y) * a,
                    ("/", double x, double y) when y != 0 => x / y,
                    ("^", DenseMatrix a, double e) when a.Rows == a.Columns && e >= 0 && e <= 64 && e == Math.Floor(e) => Power(a, (int)e),
                    _ => null
                };
            default:
                return node.TraversePreOrder().OfType<SymbolExpression>().Any(static s => !Solving.SolverRequest.IsConstantName(s.Name))
                    || !DoubleFunction.TryCompile(node, "constant_probe", out var function, out _) || !double.IsFinite(function(0)) ? null : function(0);
        }
    }

    private static DenseMatrix Power(DenseMatrix a, int exponent)
    {
        var result = DenseMatrix.Identity(a.Rows);
        for (var i = 0; i < exponent; i++) result = result * a;
        return result;
    }

    private static ExpressionNode Num(double value)
    {
        if (!double.IsFinite(value)) throw new ArgumentOutOfRangeException(nameof(value), "A result entry must be finite.");
        if (value == 0) return Ex.Int(0);
        if (value == Math.Floor(value) && Math.Abs(value) < 1e15) return Ex.Int((long)value);
        if (decimal.TryParse(value.ToString("G15", System.Globalization.CultureInfo.InvariantCulture), System.Globalization.NumberStyles.Float, System.Globalization.CultureInfo.InvariantCulture, out var d) && d != 0)
            return d < 0 ? new UnaryExpression("-", LiteralExpression.Decimal(-d)) : LiteralExpression.Decimal(d);
        return Ex.Literal(value);
    }

    /// <summary>The worked lines of the real Schur form: both factors in the question's own terms and the eigenvalues read off the diagonal blocks. Empty when the entries are not real constants.</summary>
    internal static IReadOnlyList<SolveDisplayLine> SchurLines(FunctionExpression call)
    {
        if (call.Arguments.Length < 1 || call.Arguments[0] is not MatrixExpression { Rows: > 0 } source || source.Rows != source.Columns) return [];
        var expressionMatrix = ExpressionMatrix.FromRows(Enumerable.Range(0, source.Rows).Select(i => Enumerable.Range(0, source.Columns).Select(j => source[i, j])));
        if (!LinearAlgebraOperations.TryConstants(expressionMatrix, out var values)) return [];
        var outcome = DenseSpectral.RealSchur(DenseMatrix.FromRows(values));
        if (!outcome.IsOk) return [];
        try
        {
            ExpressionNode Show(DenseMatrix m) => new MatrixExpression(m.Rows, m.Columns, [.. Enumerable.Range(0, m.Rows * m.Columns).Select(k => Num(m[k / m.Columns, k % m.Columns]))]);
            var (q, t) = (Show(outcome.Value!.Q), Show(outcome.Value.T));
            var eigenvalues = Ex.Fn("vector", [.. outcome.Value.Eigenvalues().Select(z => ComplexNum(z, 1e-12))]);
            return
            [
                new("Reduce A to upper Hessenberg form with Householder reflections, then apply Francis double shift QR steps until the subdiagonal entries deflate to zero; the reflections multiply together into the orthogonal Q.", null),
                new("The result is A = Q T Qᵀ, with T quasi upper triangular: a 1 by 1 block is a real eigenvalue and a 2 by 2 block is a complex conjugate pair.", new BinaryExpression("=", call.Arguments[0], new BinaryExpression("*", new BinaryExpression("*", q, t), new BinaryExpression("^", q, new SymbolExpression("T"))))),
                new("Reading the diagonal blocks of T gives the eigenvalues.", eigenvalues),
            ];
        }
        catch (ArgumentOutOfRangeException)
        {
            return [];
        }
    }

    private static SymbolicResult Scalar(double value)
        => !double.IsFinite(value) || Math.Abs(value) >= 1e15 || value != 0 && Math.Abs(value) < 1e-27
            ? SymbolicResult.Failed("The result is outside the range the calculator can display exactly as a decimal.", Einsum)
            : SymbolicResult.Evaluated(Num(value), Einsum) with { Rules = [Rule(Einsum)] };
}
