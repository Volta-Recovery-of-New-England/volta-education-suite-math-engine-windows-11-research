using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Multivariable;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Solving;

namespace VoltaMathEngine.Formulas;

/// <summary>
/// Worked lines for the matrix operations whose input is made of rational numbers: the intermediate matrices and polynomials of the method, put
/// in with the question's own entries. Each builder reads the question and the answer the provider already returned and re-derives only what a
/// person would write down on the way (a Gram matrix, a reduced form, a factor); it never replaces the answer. When the input is not rational
/// the builders return nothing and the method sentence stands alone.
/// </summary>
internal static class LinearAlgebraExplanations
{
    private static ExpressionNode Sym(string name) => new SymbolExpression(name);
    private static ExpressionNode Num(int value) => LiteralExpression.Integer(value);
    private static ExpressionNode Fn(string name, params ExpressionNode[] args) => new FunctionExpression(name, args);
    private static ExpressionNode Eq(ExpressionNode left, ExpressionNode right) => new BinaryExpression("=", left, right);
    private static ExpressionNode Mul(ExpressionNode left, ExpressionNode right) => new BinaryExpression("*", left, right);
    private static ExpressionNode Sub(ExpressionNode left, ExpressionNode right) => new BinaryExpression("-", left, right);
    private static ExpressionNode Transposed(ExpressionNode node) => new BinaryExpression("^", node, Sym("T"));
    private static ExpressionNode Inverse(ExpressionNode node) => new BinaryExpression("^", node, new UnaryExpression("-", Num(1)));
    private static SolveDisplayLine Line(string caption, ExpressionNode? math = null) => new(caption, math);
    private static ExpressionNode Show(ExactMatrix m) => LinearAlgebraProvider.FromExact(m).ToExpression();

    private static bool TryExactArgument(ExpressionNode node, out ExactMatrix exact)
    {
        exact = default!;
        if (node is not MatrixExpression { Rows: > 0, Columns: > 0 } m) return false;
        var source = ExpressionMatrix.FromRows(Enumerable.Range(0, m.Rows).Select(i => Enumerable.Range(0, m.Columns).Select(j => m[i, j])));
        return LinearAlgebraProvider.TryExact(source, out exact);
    }

    private static bool TryExactVector(ExpressionNode node, out Rational[] values)
    {
        values = [];
        if (node is not FunctionExpression { Name: "vector" } v) return false;
        var list = new Rational[v.Arguments.Length];
        for (var i = 0; i < list.Length; i++) if (!Ex.TryRational(v.Arguments[i], out list[i])) return false;
        values = list;
        return true;
    }

    private static ExpressionNode Polynomial(IReadOnlyList<Rational> ascending, string variable)
    {
        ExpressionNode? sum = null;
        for (var degree = ascending.Count - 1; degree >= 0; degree--)
        {
            var coefficient = ascending[degree];
            if (coefficient == Rational.Zero) continue;
            var negative = coefficient < Rational.Zero;
            var magnitude = negative ? -coefficient : coefficient;
            ExpressionNode power = degree == 0 ? Num(1) : degree == 1 ? Sym(variable) : new BinaryExpression("^", Sym(variable), Num(degree));
            ExpressionNode term = degree == 0 ? Ex.Rat(magnitude) : magnitude == Rational.One ? power : Mul(Ex.Rat(magnitude), power);
            sum = sum is null ? (negative ? new UnaryExpression("-", term) : term) : new BinaryExpression(negative ? "-" : "+", sum, term);
        }
        return sum ?? Num(0);
    }

    private static MatrixExpression ShiftedByLambda(MatrixExpression m)
        => new(m.Rows, m.Columns, [.. Enumerable.Range(0, m.Rows).SelectMany(i => Enumerable.Range(0, m.Columns).Select(j => i == j ? Sub(m[i, j], Sym("λ")) : m[i, j]))]);

    /// <summary>The Gram matrix, its characteristic polynomial and its roots: where the singular values come from.</summary>
    internal static IReadOnlyList<SolveDisplayLine> Svd(FunctionExpression call, ExpressionNode result)
    {
        if (call.Arguments.Length < 1 || !TryExactArgument(call.Arguments[0], out var a)) return [];
        var wide = a.Rows < a.Columns;
        var gram = wide ? a * a.Transpose() : a.Transpose() * a;
        var original = call.Arguments[0];
        var lines = new List<SolveDisplayLine>
        {
            Line(wide ? "The matrix has no more rows than columns, so form the smaller Gram matrix A times A transposed; its eigenvalues are the squares of the singular values."
                      : "Form the Gram matrix A transposed times A; its eigenvalues are the squares of the singular values.",
                 wide ? Eq(Mul(original, Transposed(original)), Show(gram)) : Eq(Mul(Transposed(original), original), Show(gram)))
        };
        if (gram.CharacteristicPolynomial() is { IsOk: true, Value: { } coefficients })
            lines.Add(Line("The eigenvalues are the roots of its characteristic polynomial.", Eq(Polynomial(coefficients, "λ"), Num(0))));
        if (ExactSurdSpectrum.TryRealRoots(gram, out var roots))
            lines.Add(Line("Solving gives the eigenvalues, largest first.", Eq(Sym("λ"), Fn("vector", [.. roots.OrderByDescending(static r => r.Approximation).Select(static r => r.Node)]))));
        if (call.Arguments.Length > 1 && call.Arguments[1] is SymbolExpression { Name: "S" })
            lines.Add(Line("The singular values are the square roots of the eigenvalues.", Eq(Sym("σ"), result)));
        return lines;
    }

    /// <summary>Adds the expanded characteristic polynomial and its roots to the definition line.</summary>
    internal static IReadOnlyList<SolveDisplayLine> EigenvalueSteps(FunctionExpression call, ExpressionNode result)
    {
        if (call.Arguments.Length != 1 || !TryExactArgument(call.Arguments[0], out var a) || !a.IsSquare) return [];
        var lines = new List<SolveDisplayLine>();
        if (a.CharacteristicPolynomial() is { IsOk: true, Value: { } coefficients })
            lines.Add(Line("Expanding the determinant gives the characteristic polynomial.", Eq(Polynomial(coefficients, "λ"), Num(0))));
        lines.Add(Line("Its roots are the eigenvalues.", Eq(Sym("λ"), result)));
        return lines;
    }

    internal static IReadOnlyList<SolveDisplayLine> CharacteristicPolynomial(FunctionExpression call, ExpressionNode result)
    {
        if (call.Arguments.Length < 1 || call.Arguments[0] is not MatrixExpression { Rows: > 0 } m || m.Rows != m.Columns) return [];
        return [Line("Subtract λ from each diagonal entry.", ShiftedByLambda(m)),
                Line("The determinant of that matrix is the characteristic polynomial.", Eq(Fn("det", ShiftedByLambda(m)), result))];
    }

    internal static IReadOnlyList<SolveDisplayLine> Rank(FunctionExpression call, ExpressionNode result)
    {
        if (call.Arguments.Length != 1 || !TryExactArgument(call.Arguments[0], out var a)) return [];
        var reduction = a.ReducedRowEchelon();
        return [Line("Row reduce the matrix.", Eq(Fn("rref", call.Arguments[0]), Show(reduction.Matrix))),
                Line($"There {(reduction.Rank == 1 ? "is 1 pivot" : $"are {reduction.Rank} pivots")}, one in each nonzero row, so the rank is {reduction.Rank}.", null)];
    }

    internal static IReadOnlyList<SolveDisplayLine> NullSpace(FunctionExpression call, ExpressionNode result)
    {
        if (call.Arguments.Length < 1 || !TryExactArgument(call.Arguments[0], out var a)) return [];
        var reduction = a.ReducedRowEchelon();
        var free = Enumerable.Range(0, a.Columns).Where(j => !reduction.PivotColumns.Contains(j)).Select(static j => j + 1).ToArray();
        return [Line("Row reduce the matrix.", Eq(Fn("rref", call.Arguments[0]), Show(reduction.Matrix))),
                Line(free.Length == 0 ? "Every column has a pivot, so only the zero vector solves A x = 0."
                                      : $"Column{(free.Length > 1 ? "s" : "")} {string.Join(", ", free)} {(free.Length > 1 ? "have" : "has")} no pivot, so {(free.Length > 1 ? "those variables are" : "that variable is")} free; each free variable gives one basis vector.", null)];
    }

    internal static IReadOnlyList<SolveDisplayLine> Solve(FunctionExpression call, ExpressionNode result)
    {
        if (call.Arguments.Length < 2 || !TryExactArgument(call.Arguments[0], out var a) || !TryExactVector(call.Arguments[1], out var b) || b.Length != a.Rows) return [];
        var augmented = new ExactMatrix(a.Rows, a.Columns + 1, Enumerable.Range(0, a.Rows).SelectMany(i => Enumerable.Range(0, a.Columns).Select(j => a[i, j]).Append(b[i])));
        var reduction = augmented.ReducedRowEchelon();
        return [Line("Write the augmented matrix [A | b] and row reduce it.", Eq(Fn("rref", Show(augmented)), Show(reduction.Matrix))),
                Line("Read the solution from the reduced rows.", Eq(Sym("x"), result))];
    }

    internal static IReadOnlyList<SolveDisplayLine> LeastSquares(FunctionExpression call, ExpressionNode result)
    {
        if (call.Arguments.Length < 2 || !TryExactArgument(call.Arguments[0], out var a) || !TryExactVector(call.Arguments[1], out var b) || b.Length != a.Rows) return [];
        var column = new ExactMatrix(b.Length, 1, b);
        if (a.Rank() == a.Columns)
            return [Line("The columns are independent, so the least squares solution solves the normal equations Aᵀ A x = Aᵀ b.", Eq(Mul(Show(a.Transpose() * a), Sym("x")), Show(a.Transpose() * column))),
                    Line("Solving them gives the estimate.", Eq(Sym("x"), result))];
        return [Line("The columns are dependent, so the normal equations have many solutions; the answer is the one of least length, x = pinv(A) b.", Eq(Sym("x"), Mul(Fn("pinv", call.Arguments[0]), Show(column)))),
                Line("That vector is the estimate.", Eq(Sym("x"), result))];
    }

    internal static IReadOnlyList<SolveDisplayLine> Lu(FunctionExpression call, ExpressionNode result)
    {
        if (call.Arguments.Length < 1 || !TryExactArgument(call.Arguments[0], out var a) || !a.IsSquare) return [];
        if (ExactDecompositions.Lu(a, "P") is not { } p || ExactDecompositions.Lu(a, "L") is not { } l || ExactDecompositions.Lu(a, "U") is not { } u) return [];
        return [Line("Eliminate column by column, taking the largest entry as the pivot; the multipliers used fill L below its diagonal and the rows left over are U.", null),
                Line("The three factors satisfy P A = L U.", Eq(Mul(p, call.Arguments[0]), Mul(l, u)))];
    }

    internal static IReadOnlyList<SolveDisplayLine> Cholesky(FunctionExpression call, ExpressionNode result)
    {
        if (call.Arguments.Length < 1 || !TryExactArgument(call.Arguments[0], out var a)) return [];
        var lines = new List<SolveDisplayLine>();
        if (ExactDecompositions.Ldl(a) is { } ldl)
        {
            var pivots = new ExactMatrix(a.Rows, a.Rows, Enumerable.Range(0, a.Rows * a.Rows).Select(k => k / a.Rows == k % a.Rows ? ldl.D[k / a.Rows] : Rational.Zero));
            lines.Add(Line("Eliminate to write A as M D Mᵀ, with M unit lower triangular and the pivots on the diagonal of D. Every pivot is positive, so A is positive definite.",
                           Eq(call.Arguments[0], Mul(Mul(Show(ldl.M), Show(pivots)), Transposed(Show(ldl.M))))));
        }
        lines.Add(Line("Scale column j of M by the square root of the jth pivot to get L.", null));
        lines.Add(Line("Check: L times its transpose gives back A.", Eq(Mul(result, Transposed(result)), call.Arguments[0])));
        return lines;
    }

    internal static IReadOnlyList<SolveDisplayLine> Pinv(FunctionExpression call, ExpressionNode result)
    {
        if (call.Arguments.Length != 1 || !TryExactArgument(call.Arguments[0], out var a)) return [];
        var reduction = a.ReducedRowEchelon();
        if (reduction.Rank == 0) return [Line("Every entry is zero, so the pseudo-inverse is the zero matrix of the transposed shape.", null)];
        var c = new ExactMatrix(a.Rows, reduction.Rank, Enumerable.Range(0, a.Rows).SelectMany(i => reduction.PivotColumns.Select(j => a[i, j])));
        var f = new ExactMatrix(reduction.Rank, a.Columns, Enumerable.Range(0, reduction.Rank).SelectMany(i => Enumerable.Range(0, a.Columns).Select(j => reduction.Matrix[i, j])));
        return [Line("Split A into independent columns C (the pivot columns) times the nonzero rows F of its reduced form.", Eq(call.Arguments[0], Mul(Show(c), Show(f)))),
                Line("The pseudo-inverse is Fᵀ (F Fᵀ)⁻¹ (Cᵀ C)⁻¹ Cᵀ.", Eq(Fn("pinv", Sym("A")), Mul(Mul(Mul(Transposed(Sym("F")), Inverse(Mul(Sym("F"), Transposed(Sym("F"))))), Inverse(Mul(Transposed(Sym("C")), Sym("C")))), Transposed(Sym("C"))))),
                Line("With these C and F the product is the answer.", Eq(Fn("pinv", call.Arguments[0]), result))];
    }

    internal static IReadOnlyList<SolveDisplayLine> Product(FunctionExpression call, ExpressionNode result)
    {
        if (call.Arguments.Length != 2 || call.Arguments[0] is not MatrixExpression { Rows: > 0 } a || call.Arguments[1] is not MatrixExpression { Columns: > 0 } b || a.Columns != b.Rows) return [];
        var terms = Enumerable.Range(0, a.Columns).Select(k => Mul(a[0, k], b[k, 0])).Aggregate((left, right) => new BinaryExpression("+", left, right));
        return [Line("The entry in row 1, column 1 is row 1 of the first matrix times column 1 of the second.", Eq(Sym("c_11"), terms)),
                Line("The other entries follow the same rule, giving the product.", Eq(Mul(call.Arguments[0], call.Arguments[1]), result))];
    }

    internal static IReadOnlyList<SolveDisplayLine> Power(FunctionExpression call, ExpressionNode result)
    {
        if (call.Arguments.Length != 2 || call.Arguments[0] is not MatrixExpression m || !Ex.TryRational(call.Arguments[1], out var exponent) || !exponent.Denominator.IsOne) return [];
        var n = (int)exponent.Numerator;
        if (n is < 2 or > 4) return n < 0 ? [Line("A negative power is the inverse raised to the matching positive power.", null)] : [];
        var chain = Enumerable.Repeat((ExpressionNode)m, n).Aggregate(Mul);
        return [Line($"Multiply A by itself {n} times.", Eq(new BinaryExpression("^", m, Num(n)), chain)),
                Line("Carrying out the products gives the result.", Eq(new BinaryExpression("^", m, Num(n)), result))];
    }
}
