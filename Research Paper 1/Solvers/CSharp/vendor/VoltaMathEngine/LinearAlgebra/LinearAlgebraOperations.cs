using System.Collections.Immutable;
using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Multivariable;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.LinearAlgebra;

/// <summary>
/// The matrix provider the multivariable group calls through <see cref="IMatrixProvider"/>. Matrices whose entries are all rational numbers go through exact
/// elimination; symbolic entries are supported for products and for determinants up to 4 x 4 by cofactor expansion (the named support profile).
/// </summary>
public sealed class LinearAlgebraProvider : IMatrixProvider
{
    public const int SymbolicDeterminantLimit = 4;

    public static LinearAlgebraProvider Instance { get; } = new();
    public string ProviderId => StructuralProviders.MatrixOperations;

    public static MultivariableOptions Options { get; } = new(Instance, UnavailableQuadratureProvider.Instance);

    public MatrixOutcome<ExpressionNode> Determinant(ExpressionMatrix matrix)
    {
        if (!matrix.IsSquare) return MatrixOutcome<ExpressionNode>.Failed("The determinant needs a square matrix.");
        if (TryExact(matrix, out var exact)) return MatrixOutcome<ExpressionNode>.Of(Ex.Rat(exact.Determinant().Value));
        if (matrix.RowCount > SymbolicDeterminantLimit)
        {
            var larger = SymbolicMatrixAlgebra.Determinant(matrix);
            return larger is { Expression: { } value, Status: not SymbolicResultStatus.Failed }
                ? MatrixOutcome<ExpressionNode>.Of(value)
                : MatrixOutcome<ExpressionNode>.Failed(larger?.Diagnostic ?? $"A symbolic determinant of this kind is supported up to {SymbolicDeterminantLimit} x {SymbolicDeterminantLimit}.");
        }
        if (SymbolicMatrixAlgebra.DeterminantWithRadicals(matrix) is { } canonical) return MatrixOutcome<ExpressionNode>.Of(canonical);
        return MatrixOutcome<ExpressionNode>.Of(Cofactor(matrix.Rows.Select(static r => r.ToArray()).ToArray()));
    }

    private static ExpressionNode Cofactor(ExpressionNode[][] m)
    {
        if (m.Length == 1) return m[0][0];
        ExpressionNode sum = Ex.Int(0);
        for (var c = 0; c < m.Length; c++)
        {
            var minor = m.Skip(1).Select(row => row.Where((_, j) => j != c).ToArray()).ToArray();
            var term = Ex.Mul(m[0][c], Cofactor(minor));
            sum = c % 2 == 0 ? Ex.Add(sum, term) : Ex.Sub(sum, term);
        }
        return Ex.SimplifyKeeping(sum, []);
    }

    public MatrixOutcome<ExpressionMatrix> Multiply(ExpressionMatrix left, ExpressionMatrix right)
    {
        if (left.ColumnCount != right.RowCount) return MatrixOutcome<ExpressionMatrix>.Failed($"Cannot multiply a {left.RowCount}x{left.ColumnCount} matrix by a {right.RowCount}x{right.ColumnCount} matrix.");
        if (TryExact(left, out var a) && TryExact(right, out var b)) return MatrixOutcome<ExpressionMatrix>.Of(FromExact(a * b));
        var rows = Enumerable.Range(0, left.RowCount).Select(i => Enumerable.Range(0, right.ColumnCount).Select(j =>
        {
            ExpressionNode sum = Ex.Int(0);
            for (var k = 0; k < left.ColumnCount; k++) sum = Ex.Add(sum, Ex.Mul(left[i, k], right[k, j]));
            return Ex.SimplifyKeeping(sum, []);
        }));
        return MatrixOutcome<ExpressionMatrix>.Of(ExpressionMatrix.FromRows(rows));
    }

    public MatrixOutcome<double[]> SymmetricEigenvalues(double[][] matrix)
    {
        try
        {
            var result = DenseSpectral.SymmetricEigenSystem(DenseMatrix.FromRows(matrix));
            return result.IsOk ? MatrixOutcome<double[]>.Of(result.Value!.Values) : MatrixOutcome<double[]>.Failed(result.Diagnostic ?? "The eigenproblem was not solved.");
        }
        catch (ArgumentException exception)
        {
            return MatrixOutcome<double[]>.Failed(exception.Message);
        }
    }

    internal static bool TryExact(ExpressionMatrix matrix, out ExactMatrix exact)
    {
        var rows = new Rational[matrix.RowCount][];
        for (var i = 0; i < matrix.RowCount; i++)
        {
            rows[i] = new Rational[matrix.ColumnCount];
            for (var j = 0; j < matrix.ColumnCount; j++)
                if (!Ex.TryRational(matrix[i, j], out rows[i][j])) { exact = null!; return false; }
        }
        exact = ExactMatrix.FromRows(rows);
        return true;
    }

    internal static ExpressionMatrix FromExact(ExactMatrix matrix)
        => ExpressionMatrix.FromRows(Enumerable.Range(0, matrix.Rows).Select(i => Enumerable.Range(0, matrix.Columns).Select(j => Ex.Rat(matrix[i, j]))));
}

/// <summary>
/// Symbolic operations on matrix objects, registered in the symbolic engine. Each takes a call such as <c>inverse(matrix(row(1,2),row(3,4)))</c>. Exact
/// rational matrices give exact answers; anything else is refused with a diagnostic rather than approximated silently.
/// </summary>
public static class LinearAlgebraOperations
{
    public const string Determinant = "matrix-determinant";
    public const string Inverse = "matrix-inverse";
    public const string ConjugateTranspose = "matrix-conjugate-transpose";
    public const string Transpose = "matrix-transpose";
    public const string Rank = "matrix-rank";
    public const string RowReduce = "matrix-rref";
    public const string Trace = "matrix-trace";
    public const string Eigenvalues = "matrix-eigenvalues";
    public const string Solve = "linear-solve";
    public const string Power = "matrix-power";
    public const string NullSpace = "matrix-nullspace";
    public const string CharacteristicPolynomial = "matrix-characteristic-polynomial";
    public const string Product = "matrix-product";

    public static ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All => [.. Core, .. DecompositionOperations.All, .. QuadraticFormOperations.All, .. MatrixAnalysisOperations.All, .. CanonicalFormOperations.All, .. TensorOperations.All];

    private static ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> Core { get; } =
    [
        (Determinant, "Exact determinant of a matrix object", (e, _) => Run(e, "determinant", Determinant, 1, args => MatrixArg(args[0], Determinant, m => LinearAlgebraProvider.Instance.Determinant(m) is { Available: true, Value: { } v } ? SymbolicResult.Evaluated(v, Determinant) : SymbolicResult.Failed("The determinant could not be computed.", Determinant)))),
        (Inverse, "Exact inverse of a nonsingular rational matrix", (e, _) => Run(e, "inverse", Inverse, 1, args => ExactArg(args[0], Inverse, m => { var r = m.Inverse(); return r.IsOk ? Matrix(r.Value!, Inverse) : SymbolicResult.Failed(r.Diagnostic ?? "The matrix has no inverse.", Inverse); }, SymbolicMatrixAlgebra.Inverse))),
        (Transpose, "Transpose of a matrix object", (e, _) => Run(e, "transpose", Transpose, 1, args => MatrixArg(args[0], Transpose, m => SymbolicResult.Evaluated(new MatrixExpression(m.ColumnCount, m.RowCount, Enumerable.Range(0, m.ColumnCount).SelectMany(j => Enumerable.Range(0, m.RowCount).Select(i => m[i, j]))), Transpose)))),
        (ConjugateTranspose, "Conjugate transpose of a matrix whose entries are polynomial or rational in the imaginary unit i, other symbols taken as real", (e, _) => Run(e, "ctranspose", ConjugateTranspose, 1, args => MatrixArg(args[0], ConjugateTranspose, ConjugateTransposeOf))),
        (Rank, "Exact rank of a rational matrix; numerical rank, with the tolerance recorded, when the entries are real constants such as radicals", (e, _) => Run(e, "rank", Rank, 1, args => ExactOrNumericArg(args[0], Rank, m => SymbolicResult.Evaluated(Ex.Int(m.Rank()), Rank), RankOfConstants, SymbolicMatrixAlgebra.Rank))),
        (RowReduce, "Exact reduced row echelon form of a rational matrix", (e, _) => Run(e, "rref", RowReduce, 1, args => ExactArg(args[0], RowReduce, m => Matrix(m.ReducedRowEchelon().Matrix, RowReduce), SymbolicMatrixAlgebra.RowReduce))),
        (Trace, "Trace of a square matrix object", (e, _) => Run(e, "trace", Trace, 1, args => MatrixArg(args[0], Trace, m => m.IsSquare ? SymbolicResult.Evaluated(Ex.SimplifyKeeping(Enumerable.Range(0, m.RowCount).Select(i => m[i, i]).Aggregate(Ex.Int(0), static (s, t) => Ex.Add(s, t)), []), Trace) : SymbolicResult.Failed("The trace is defined only for square matrices.", Trace)))),
        (Eigenvalues, "Eigenvalues of a rational matrix: exact rational roots, numerical values otherwise", (e, _) => Run(e, "eigenvalues", Eigenvalues, 1, args => ExactOrNumericArg(args[0], Eigenvalues, EigenvaluesOf, EigenvaluesOfConstants, SymbolicMatrixAlgebra.Eigenvalues))),
        (Solve, "Solution of Ax = b for a rational matrix and right-hand side", (e, _) => Run(e, "linsolve", Solve, 2, args => ExactArg(args[0], Solve, m => SolveSystem(m, args[1]), m => SymbolicMatrixAlgebra.Solve(m, args[1])))),
        (Power, "Integer power of a square rational matrix", (e, _) => Run(e, "mpow", Power, 2, args => ExactArg(args[0], Power, m => PowerOf(m, args[1]), m => SymbolicMatrixAlgebra.Power(m, args[1])))),
        (NullSpace, "Exact null space basis of a rational matrix as the columns of a matrix", (e, _) => Run(e, "nullspace", NullSpace, 1, args => ExactArg(args[0], NullSpace, NullSpaceOf, SymbolicMatrixAlgebra.NullSpace))),
        (CharacteristicPolynomial, "Characteristic polynomial of a square rational matrix in a named variable", (e, _) => Run(e, "charpoly", CharacteristicPolynomial, 2, args => ExactArg(args[0], CharacteristicPolynomial, m => CharpolyOf(m, args[1]), m => SymbolicMatrixAlgebra.CharacteristicPolynomial(m, args[1])))),
        (Product, "Product of two matrix objects", (e, _) => Run(e, "matmul", Product, 2, args => MatrixArg(args[0], Product, a => MatrixArg(args[1], Product, b =>
        {
            var product = LinearAlgebraProvider.Instance.Multiply(a, b);
            return product.Value is { } value ? SymbolicResult.Evaluated(value.ToExpression(), Product) : SymbolicResult.Failed(product.Diagnostic ?? "The matrices cannot be multiplied.", Product);
        }))))
    ];

    private static SymbolicResult ConjugateTransposeOf(ExpressionMatrix m)
    {
        // A function call that never mentions i (sqrt(2), cos(1), ...) is a real constant for conjugation, so it is replaced by a placeholder symbol
        // while the entry is split into real and imaginary parts and restored afterwards.
        ExpressionNode Abstract(ExpressionNode node, Dictionary<string, ExpressionNode> constants)
            => node switch
            {
                FunctionExpression call when !Ex.Mentions(call, "i") && !call.TraversePreOrder().OfType<SymbolExpression>().Any() => Placeholder(call, constants),
                FunctionExpression call => new FunctionExpression(call.Name, call.Arguments.Select(a => Abstract(a, constants))),
                BinaryExpression binary => new BinaryExpression(binary.Operator, Abstract(binary.Left, constants), Abstract(binary.Right, constants)),
                UnaryExpression unary => new UnaryExpression(unary.Operator, Abstract(unary.Operand, constants)),
                _ => node
            };
        // Splits an entry into its real and imaginary parts term by term, which keeps radicals and other real constants intact instead of
        // cancelling them against a substituted copy of themselves. Null when the entry is not built from + - * / and small integer powers.
        static (ExpressionNode Re, ExpressionNode Im)? Decompose(ExpressionNode node)
        {
            static bool IsZeroNode(ExpressionNode n) => Ex.IsZero(n);
            switch (node)
            {
                case SymbolExpression { Name: "i" }: return (Ex.Int(0), Ex.Int(1));
                case UnaryExpression { Operator: "-" } unary:
                    return Decompose(unary.Operand) is var (a, b) ? (Ex.Neg(a), Ex.Neg(b)) : null;
                case BinaryExpression { Operator: "+" or "-" } binary:
                    if (Decompose(binary.Left) is not var (a1, b1) || Decompose(binary.Right) is not var (a2, b2)) return null;
                    return binary.Operator == "+" ? (Ex.Add(a1, a2), Ex.Add(b1, b2)) : (Ex.Sub(a1, a2), Ex.Sub(b1, b2));
                case BinaryExpression { Operator: "*" } product:
                    if (Decompose(product.Left) is not var (a3, b3) || Decompose(product.Right) is not var (a4, b4)) return null;
                    return (Ex.Sub(Ex.Mul(a3, a4), Ex.Mul(b3, b4)), Ex.Add(Ex.Mul(a3, b4), Ex.Mul(b3, a4)));
                case BinaryExpression { Operator: "/" } quotient:
                    if (Decompose(quotient.Left) is not var (a5, b5) || Decompose(quotient.Right) is not var (a6, b6) || !IsZeroNode(b6)) return null;
                    return (Ex.Div(a5, a6), Ex.Div(b5, a6));
                case BinaryExpression { Operator: "^" } power:
                    if (Decompose(power.Left) is not var (a7, b7)) return null;
                    if (IsZeroNode(b7) && !Ex.Mentions(power.Right, "i")) return (node, Ex.Int(0));
                    if (!Ex.TryRational(power.Right, out var exponent) || exponent.Denominator != BigInteger.One || exponent.Numerator < 0 || exponent.Numerator > 8) return null;
                    (ExpressionNode Re, ExpressionNode Im) accumulated = (Ex.Int(1), Ex.Int(0));
                    for (var k = 0; k < (int)exponent.Numerator; k++)
                        accumulated = (Ex.Sub(Ex.Mul(accumulated.Re, a7), Ex.Mul(accumulated.Im, b7)), Ex.Add(Ex.Mul(accumulated.Re, b7), Ex.Mul(accumulated.Im, a7)));
                    return accumulated;
                default:
                    return Ex.Mentions(node, "i") ? null : (node, Ex.Int(0));
            }
        }
        static ExpressionNode Placeholder(ExpressionNode call, Dictionary<string, ExpressionNode> constants)
        {
            var name = "real_constant_" + constants.Count;
            constants[name] = call;
            return Ex.Sym(name);
        }
        ExpressionNode? Conjugate(ExpressionNode original)
        {
            if (Decompose(original) is var (realPart, imaginaryPart))
                return Ex.SimplifyKeeping(Ex.Sub(realPart, Ex.Mul(imaginaryPart, Ex.Sym("i"))), []);
            var constants = new Dictionary<string, ExpressionNode>(StringComparer.Ordinal);
            var entry = Abstract(original, constants);
            var result = ConjugateEntry(entry);
            if (result is null) return null;
            foreach (var (name, value) in constants) result = Ex.Substitute(result, name, value);
            return result;
        }
        ExpressionNode? ConjugateEntry(ExpressionNode entry)
        {
            var re = Ex.SimplifyKeeping(Ex.Substitute(entry, "i", Ex.Int(0)), []);
            var im = Ex.SimplifyKeeping(Ex.Sub(Ex.Substitute(entry, "i", Ex.Int(1)), re), []);
            var rebuilt = Ex.Add(re, Ex.Mul(im, Ex.Sym("i")));
            // the identity test treats i as a named constant, so both sides are tested with i renamed to an ordinary variable
            var probe = Ex.Sub(Ex.Substitute(entry, "i", Ex.Sym("imaginary_unit")), Ex.Substitute(rebuilt, "i", Ex.Sym("imaginary_unit")));
            if (RationalFunctionIdentity.IsIdenticallyZero(probe) != true) return null;
            return Ex.SimplifyKeeping(Ex.Sub(re, Ex.Mul(im, Ex.Sym("i"))), []);
        }
        var rows = new ExpressionNode[m.ColumnCount][];
        for (var j = 0; j < m.ColumnCount; j++)
        {
            rows[j] = new ExpressionNode[m.RowCount];
            for (var i = 0; i < m.RowCount; i++)
            {
                var conjugate = Conjugate(m[i, j]);
                if (conjugate is null) return SymbolicResult.Failed("Each entry must be a polynomial or rational expression that is linear in the imaginary unit i (other symbols are taken as real); this entry is outside that class.", ConjugateTranspose);
                rows[j][i] = conjugate;
            }
        }
        var free = m.Rows.SelectMany(static r => r).SelectMany(static x => Ex.FreeSymbols(x)).Where(static n => n != "i").Distinct().Any();
        var result = SymbolicResult.Evaluated(new MatrixExpression(m.ColumnCount, m.RowCount, rows.SelectMany(static r => r)), ConjugateTranspose);
        return result with { Rules = free ? ["conjugate-transpose-entrywise-conjugate-then-transpose", "symbols-other-than-i-are-treated-as-real"] : ["conjugate-transpose-entrywise-conjugate-then-transpose"] };
    }

    internal static SymbolicResult Run(ExpressionNode expression, string name, string operation, int arguments, Func<ImmutableArray<ExpressionNode>, SymbolicResult> body)
        => expression is FunctionExpression call && call.Name == name && call.Arguments.Length == arguments
            ? body(call.Arguments)
            : SymbolicResult.Failed($"The {operation} operation expects {name} with {arguments} argument{(arguments == 1 ? "" : "s")}.", operation);

    internal static SymbolicResult MatrixArg(ExpressionNode node, string operation, Func<ExpressionMatrix, SymbolicResult> body)
        => node is MatrixExpression m
            ? body(ExpressionMatrix.FromRows(Enumerable.Range(0, m.Rows).Select(i => Enumerable.Range(0, m.Columns).Select(j => m[i, j]))))
            : SymbolicResult.Failed("The argument must be a matrix object.", operation);

    private static SymbolicResult ExactArg(ExpressionNode node, string operation, Func<ExactMatrix, SymbolicResult> body, Func<ExpressionMatrix, SymbolicResult?>? symbolic = null)
        => MatrixArg(node, operation, m => LinearAlgebraProvider.TryExact(m, out var exact)
            ? body(exact)
            : !NumericalArgument && symbolic?.Invoke(m) is { } handled ? handled
            : SymbolicResult.Failed("This operation is exact and needs every matrix entry to be a rational number; symbolic entries are not supported here.", operation));

    /// <summary>
    /// Rational matrices take the exact path. A matrix of real constants that are not rational (sqrt(2), pi, ...) has no exact path here, so it is evaluated
    /// numerically and the result says so; a matrix with free symbols is still refused.
    /// </summary>
    /// <summary>Set while a call is retried with an argument that was reduced in doubles: its decimal entries stand for irrational numbers, so the exact path would answer about the rounded values.</summary>
    [ThreadStatic]
    internal static bool NumericalArgument;

    private static SymbolicResult ExactOrNumericArg(ExpressionNode node, string operation, Func<ExactMatrix, SymbolicResult> exact, Func<double[][], SymbolicResult> numeric, Func<ExpressionMatrix, SymbolicResult?>? symbolic = null)
        => MatrixArg(node, operation, m =>
        {
            if (!NumericalArgument && LinearAlgebraProvider.TryExact(m, out var rational)) return exact(rational);
            if (!NumericalArgument && symbolic?.Invoke(m) is { } handled) return handled;
            if (TryConstants(m, out var values)) return numeric(values);
            return SymbolicResult.Failed("This operation is exact and needs every matrix entry to be a rational number or a real constant; symbolic entries are not supported here.", operation);
        });

    internal static bool TryConstants(ExpressionMatrix m, out double[][] values)
    {
        values = new double[m.RowCount][];
        for (var i = 0; i < m.RowCount; i++)
        {
            values[i] = new double[m.ColumnCount];
            for (var j = 0; j < m.ColumnCount; j++)
            {
                var entry = m[i, j];
                if (entry.TraversePreOrder().OfType<SymbolExpression>().Any(static s => !VoltaMathEngine.Solving.SolverRequest.IsConstantName(s.Name))) return false;
                if (!DoubleFunction.TryCompile(entry, "constant_probe", out var function, out _)) return false;
                var value = function(0);
                if (!double.IsFinite(value)) return false;
                values[i][j] = value;
            }
        }
        return true;
    }

    private static SymbolicResult RankOfConstants(double[][] values)
    {
        var rank = DenseSpectral.NumericalRank(DenseMatrix.FromRows(values));
        return rank.IsOk
            ? SymbolicResult.Evaluated(Ex.Int(rank.Value), Rank) with { Rules = ["numerical-rank-of-constant-entries-not-exact"] }
            : SymbolicResult.Failed(rank.Diagnostic ?? "The rank was not computed.", Rank);
    }

    private static SymbolicResult EigenvaluesOfConstants(double[][] values)
    {
        if (values.Length == 0 || values.Length != values[0].Length) return SymbolicResult.Failed("Eigenvalues need a square matrix.", Eigenvalues);
        var result = NumericEigenvalues(values);
        return result.Status == SymbolicResultStatus.Evaluated ? result with { Rules = ["numerical-eigenvalues-of-constant-entries-not-exact"] } : result;
    }

    private static SymbolicResult Matrix(ExactMatrix matrix, string operation) => SymbolicResult.Evaluated(LinearAlgebraProvider.FromExact(matrix).ToExpression(), operation);

    private static SymbolicResult EigenvaluesOf(ExactMatrix m)
    {
        if (!m.IsSquare) return SymbolicResult.Failed("Eigenvalues need a square matrix.", Eigenvalues);
        var spectrum = m.RationalSpectrum().Value!;
        if (spectrum.RationalMultiplicity == m.Rows)
            return SymbolicResult.Evaluated(Ex.Fn("vector", spectrum.Pairs.SelectMany(p => Enumerable.Repeat(Ex.Rat(p.Value), p.AlgebraicMultiplicity)).ToArray()), Eigenvalues);
        if (TryExactComplexPair(m, spectrum, out var exactValues)) return SymbolicResult.Evaluated(Ex.Fn("vector", exactValues), Eigenvalues) with { Rules = ["exact-complex-conjugate-pair-from-the-quadratic-factor"] };
        if (ExactSurdSpectrum.TryRealRoots(m, out var surds))
            return SymbolicResult.Evaluated(Ex.Fn("vector", surds.OrderBy(static r => r.Approximation).Select(static r => r.Node).ToArray()), Eigenvalues) with { Rules = ["exact-real-roots-from-the-quadratic-factor"] };
        return NumericEigenvalues(m.ToDoubles());
    }

    private static SymbolicResult NumericEigenvalues(double[][] rows)
    {
        var numerical = DenseSpectral.Eigenvalues(DenseMatrix.FromRows(rows));
        if (!numerical.IsOk) return SymbolicResult.Failed(numerical.Diagnostic ?? "The eigenvalues were not found.", Eigenvalues);
        var eigenvalues = numerical.Value!;
        if (eigenvalues.Any(static v => Math.Abs(v.Imaginary) > 1e-9 * Math.Max(1, Complex.Abs(v))))
            return SymbolicResult.Failed("The matrix has complex eigenvalues: " + string.Join(", ", eigenvalues.Select(static v => $"{v.Real:G10}{(v.Imaginary < 0 ? "-" : "+")}{Math.Abs(v.Imaginary):G10}i")) + ". Complex values are not returned as expressions.", Eigenvalues);
        return SymbolicResult.Evaluated(Ex.Fn("vector", eigenvalues.Select(static v => ApproximateNumber.Write(v.Real)).ToArray()), Eigenvalues);
    }

    /// <summary>
    /// When every eigenvalue but one conjugate pair is rational, the pair is the root of the remaining quadratic factor and is returned exactly as re + im i.
    /// </summary>
    private static bool TryExactComplexPair(ExactMatrix m, ExactMatrix.ExactSpectrum spectrum, out ExpressionNode[] values)
    {
        values = [];
        if (spectrum.RationalMultiplicity != m.Rows - 2) return false;
        var polynomial = m.CharacteristicPolynomial().Value!.Reverse().ToArray();
        foreach (var pair in spectrum.Pairs)
            for (var k = 0; k < pair.AlgebraicMultiplicity; k++)
            {
                var quotient = new Rational[polynomial.Length - 1];
                quotient[0] = polynomial[0];
                for (var i = 1; i < quotient.Length; i++) quotient[i] = polynomial[i] + quotient[i - 1] * pair.Value;
                polynomial = quotient;
            }
        if (polynomial.Length != 3) return false;
        var (a, b, c) = (polynomial[0], polynomial[1], polynomial[2]);
        var discriminant = b * b - new Rational(4, 1) * a * c;
        if (discriminant >= Rational.Zero) return false;
        var twoA = new Rational(2, 1) * a;
        var real = -b / twoA;
        var magnitude = -discriminant;
        ExpressionNode root = TryExactSquareRoot(magnitude) is { } exact ? Ex.Rat(exact / twoA) : Ex.Div(Ex.Fn("sqrt", Ex.Rat(magnitude)), Ex.Rat(twoA));
        ExpressionNode Value(bool plus)
        {
            var imaginary = Ex.Mul(root, Ex.Sym("i"));
            return Ex.Add(Ex.Rat(real), plus ? imaginary : Ex.Neg(imaginary));
        }
        values = [.. spectrum.Pairs.SelectMany(p => Enumerable.Repeat(Ex.Rat(p.Value), p.AlgebraicMultiplicity)), Value(false), Value(true)];
        return true;
    }

    private static Rational? TryExactSquareRoot(Rational value)
    {
        static BigInteger? Root(BigInteger n)
        {
            if (n.Sign < 0) return null;
            if (n.IsZero) return BigInteger.Zero;
            var x = (BigInteger)Math.Sqrt((double)n);
            for (var step = -2; step <= 2; step++)
                if ((x + step) * (x + step) == n) return x + step;
            return null;
        }
        return Root(value.Numerator) is { } p && Root(value.Denominator) is { } q ? new Rational(p, q) : null;
    }

    private static SymbolicResult SolveSystem(ExactMatrix a, ExpressionNode b)
    {
        if (!TryVector(b, out var rhs) || rhs.Length != a.Rows) return SymbolicResult.Failed("The right-hand side must be vector(...) with one entry per row.", Solve);
        var solution = a.Solve(rhs);
        return solution.Kind switch
        {
            SolutionKind.Inconsistent => SymbolicResult.Failed($"The system is inconsistent: the reduced system contradicts itself at row {solution.ContradictionRow + 1}.", Solve),
            SolutionKind.Parameterized => ParametricSolution(solution),
            _ => SymbolicResult.Evaluated(Ex.Fn("vector", solution.Particular.Select(static v => Ex.Rat(v)).ToArray()), Solve)
        };
    }

    /// <summary>
    /// The full solution set of a consistent underdetermined system: a particular solution plus a free parameter (t, or t1, t2, ...) for each free variable
    /// times a null space direction. The parameters range over all real numbers.
    /// </summary>
    private static SymbolicResult ParametricSolution(LinearSolution solution)
    {
        var count = solution.FreeBasis.Length;
        var names = count == 1 ? new[] { "t" } : Enumerable.Range(1, count).Select(static k => "t" + k).ToArray();
        var entries = new ExpressionNode[solution.Particular.Length];
        for (var i = 0; i < entries.Length; i++)
        {
            ExpressionNode sum = Ex.Rat(solution.Particular[i]);
            for (var j = 0; j < count; j++)
                if (solution.FreeBasis[j][i] != Rational.Zero) sum = Ex.Add(sum, Ex.Mul(Ex.Rat(solution.FreeBasis[j][i]), Ex.Sym(names[j])));
            entries[i] = Ex.SimplifyKeeping(sum, []);
        }
        return SymbolicResult.Evaluated(Ex.Fn("vector", entries), Solve) with { Rules = ["parametric-solution-set", "parameters-" + string.Join("-", names) + "-range-over-the-reals"] };
    }

    private static string Format(IEnumerable<Rational> values) => "(" + string.Join(", ", values) + ")";

    private static bool TryVector(ExpressionNode node, out Rational[] values)
    {
        values = [];
        if (node is not FunctionExpression { Name: "vector" } vector) return false;
        var list = new List<Rational>();
        foreach (var argument in vector.Arguments)
        {
            if (!Ex.TryRational(argument, out var value)) return false;
            list.Add(value);
        }
        values = [.. list];
        return values.Length > 0;
    }

    private static SymbolicResult PowerOf(ExactMatrix m, ExpressionNode exponent)
    {
        if (!Ex.TryRational(exponent, out var n) || n.Denominator != BigInteger.One || BigInteger.Abs(n.Numerator) > 4096) return SymbolicResult.Failed("The exponent must be a whole number with magnitude at most 4096.", Power);
        var result = m.Power((int)n.Numerator);
        return result.IsOk ? Matrix(result.Value!, Power) : SymbolicResult.Failed(result.Diagnostic ?? "The power is undefined.", Power);
    }

    private static SymbolicResult NullSpaceOf(ExactMatrix m)
    {
        var basis = m.NullSpaceBasis();
        if (basis.Length == 0) return SymbolicResult.Evaluated(Ex.Fn("vector", Enumerable.Repeat(Ex.Int(0), m.Columns).ToArray()), NullSpace);
        return Matrix(new ExactMatrix(m.Columns, basis.Length, Enumerable.Range(0, m.Columns).SelectMany(i => basis.Select(v => v[i]))), NullSpace);
    }

    private static SymbolicResult CharpolyOf(ExactMatrix m, ExpressionNode variable)
    {
        if (variable is not SymbolExpression symbol) return SymbolicResult.Failed("The second argument must be a variable name.", CharacteristicPolynomial);
        var polynomial = m.CharacteristicPolynomial();
        if (!polynomial.IsOk) return SymbolicResult.Failed(polynomial.Diagnostic ?? "No characteristic polynomial.", CharacteristicPolynomial);
        // highest degree first, a negative coefficient as a subtraction, so the display reads x^3 - 16x^2 - 12x + 3 and never "+ -12 x"
        ExpressionNode? sum = null;
        for (var k = polynomial.Value!.Length - 1; k >= 0; k--)
        {
            var coefficient = polynomial.Value[k];
            if (coefficient == VoltaMathEngine.Numerics.Rational.Zero) continue;
            var magnitude = coefficient < VoltaMathEngine.Numerics.Rational.Zero ? -coefficient : coefficient;
            var power = k == 0 ? null : k == 1 ? Ex.Sym(symbol.Name) : Ex.Pow(Ex.Sym(symbol.Name), k);
            var term = power is null ? Ex.Rat(magnitude) : magnitude == VoltaMathEngine.Numerics.Rational.One ? power : Ex.Mul(Ex.Rat(magnitude), power);
            sum = sum is null ? (coefficient < VoltaMathEngine.Numerics.Rational.Zero ? Ex.Neg(term) : term)
                : coefficient < VoltaMathEngine.Numerics.Rational.Zero ? Ex.Sub(sum, term) : Ex.Add(sum, term);
        }
        sum ??= Ex.Int(0);
        return SymbolicResult.Evaluated(sum, CharacteristicPolynomial);
    }
}
