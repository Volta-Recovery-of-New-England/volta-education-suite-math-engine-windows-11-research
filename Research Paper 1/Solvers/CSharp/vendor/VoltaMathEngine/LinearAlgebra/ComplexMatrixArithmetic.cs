using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Transforms;

namespace VoltaMathEngine.LinearAlgebra;

/// <summary>
/// Matrix and vector operations when the entries are complex numbers with rational parts, such as [[1+i, 2i], [3, 4-i]]: sums, products, powers, the
/// transpose and conjugate transpose, determinant, trace, rank, inverse, and eigenvalues. Everything but the eigenvalues is exact. The eigenvalues are
/// exact for a 2 by 2 matrix when its discriminant has an exact complex square root, and otherwise numerical.
/// </summary>
public static class ComplexMatrixArithmetic
{
    private const string Operation = "complex-matrix";

    private sealed record Grid(ComplexRational[,] Data, bool IsVector)
    {
        public int Rows => Data.GetLength(0);
        public int Columns => Data.GetLength(1);
    }

    private sealed class Refusal(string message) : Exception(message);

    /// <summary>The result of an operation on matrices with complex entries, or null when the expression has none (or is not one of these operations).</summary>
    public static SymbolicResult? TryEvaluate(ExpressionNode expression, bool allowRealEntries = false)
    {
        if (!Mentions(expression)) return null;
        try
        {
            var sawComplex = false;
            var value = Value(expression, ref sawComplex);
            if (!sawComplex && !allowRealEntries) return null;
            return SymbolicResult.Evaluated(ToExpression(value), Operation);
        }
        catch (Refusal refusal) { return SymbolicResult.Failed(refusal.Message, Operation); }
        catch (NotSupportedException) { return null; }
    }

    private static bool Mentions(ExpressionNode node) => node switch
    {
        MatrixExpression => true,
        FunctionExpression { Name: "vector" } => true,
        FunctionExpression call => call.Arguments.Any(Mentions),
        BinaryExpression binary => Mentions(binary.Left) || Mentions(binary.Right),
        UnaryExpression unary => Mentions(unary.Operand),
        _ => false
    };

    // ---- reading entries -----------------------------------------------------------------------------------------------------------

    private static bool TryEntry(ExpressionNode node, out ComplexRational value)
    {
        value = default;
        if (Ex.TryRational(node, out var real)) { value = ComplexRational.Real(real); return true; }
        switch (node)
        {
            case SymbolExpression { Name: "i" }:
                value = new(Rational.Zero, Rational.One); return true;
            case UnaryExpression { Operator: "-", Operand: var operand } when TryEntry(operand, out var inner):
                value = new(-inner.Re, -inner.Im); return true;
            case BinaryExpression { Operator: "+" or "-" or "*" or "/" } binary when TryEntry(binary.Left, out var l) && TryEntry(binary.Right, out var r):
                if (binary.Operator == "/" && r.NormSquared == Rational.Zero) return false;
                value = binary.Operator switch { "+" => l + r, "-" => l - r, "*" => l * r, _ => l / r };
                return true;
            case BinaryExpression { Operator: "^", Left: var b, Right: var e } when TryEntry(b, out var baseValue) && Ex.TryRational(e, out var exponent) && exponent.Denominator.IsOne && BigInteger.Abs(exponent.Numerator) <= 64:
                var result = ComplexRational.Real(Rational.One);
                for (var k = 0; k < (int)BigInteger.Abs(exponent.Numerator); k++) result *= baseValue;
                if (exponent.Numerator.Sign < 0)
                {
                    if (result.NormSquared == Rational.Zero) return false;
                    result = ComplexRational.Real(Rational.One) / result;
                }
                value = result;
                return true;
            default:
                return false;
        }
    }

    // ---- writing results -----------------------------------------------------------------------------------------------------------

    private static ExpressionNode ToExpression(object value) => value switch
    {
        ComplexRational scalar => Write(scalar),
        Grid { IsVector: true } vector => Ex.Fn("vector", Enumerable.Range(0, vector.Rows).Select(i => Write(vector.Data[i, 0])).ToArray()),
        Grid grid => new MatrixExpression(grid.Rows, grid.Columns, Enumerable.Range(0, grid.Rows).SelectMany(i => Enumerable.Range(0, grid.Columns).Select(j => Write(grid.Data[i, j])))),
        ExpressionNode node => node,
        _ => throw new Refusal("The result cannot be written.")
    };

    private static ExpressionNode Write(ComplexRational z)
    {
        if (z.Im == Rational.Zero) return Ex.Rat(z.Re);
        var magnitude = z.Im.Numerator.Sign < 0 ? -z.Im : z.Im;
        ExpressionNode unit = magnitude == Rational.One ? Ex.Sym("i") : Ex.Mul(Ex.Rat(magnitude), Ex.Sym("i"));
        if (z.Re == Rational.Zero) return z.Im.Numerator.Sign < 0 ? new UnaryExpression("-", unit) : unit;
        return z.Im.Numerator.Sign < 0 ? Ex.Sub(Ex.Rat(z.Re), unit) : Ex.Add(Ex.Rat(z.Re), unit);
    }

    private static ExpressionNode WriteApproximate(Complex z)
    {
        static double Clean(double v) => Math.Abs(v) < 1e-12 ? 0 : v;
        var (re, im) = (Clean(z.Real), Clean(z.Imaginary));
        if (im == 0) return ApproximateNumber.Write(re);
        var imaginary = Math.Abs(im) == 1 ? (ExpressionNode)Ex.Sym("i") : Ex.Mul(ApproximateNumber.Write(Math.Abs(im)), Ex.Sym("i"));
        if (re == 0) return im < 0 ? new UnaryExpression("-", imaginary) : imaginary;
        return im < 0 ? Ex.Sub(ApproximateNumber.Write(re), imaginary) : Ex.Add(ApproximateNumber.Write(re), imaginary);
    }

    // ---- evaluating the expression -------------------------------------------------------------------------------------------------

    private static object Value(ExpressionNode node, ref bool sawComplex)
    {
        switch (node)
        {
            case MatrixExpression matrix:
                var data = new ComplexRational[matrix.Rows, matrix.Columns];
                for (var i = 0; i < matrix.Rows; i++)
                    for (var j = 0; j < matrix.Columns; j++)
                    {
                        if (!TryEntry(matrix[i, j], out var entry)) throw new NotSupportedException();
                        if (entry.Im != Rational.Zero) sawComplex = true;
                        data[i, j] = entry;
                    }
                return new Grid(data, false);
            case FunctionExpression { Name: "vector" } vector:
                var column = new ComplexRational[vector.Arguments.Length, 1];
                for (var i = 0; i < vector.Arguments.Length; i++)
                {
                    if (!TryEntry(vector.Arguments[i], out var entry)) throw new NotSupportedException();
                    if (entry.Im != Rational.Zero) sawComplex = true;
                    column[i, 0] = entry;
                }
                return new Grid(column, true);
            case UnaryExpression { Operator: "-" } negated:
                return Scale(new(-Rational.One, Rational.Zero), Value(negated.Operand, ref sawComplex));
            case BinaryExpression binary:
                return Binary(binary, ref sawComplex);
            case FunctionExpression call:
                return Call(call, ref sawComplex);
            default:
                if (!TryEntry(node, out var scalar)) throw new NotSupportedException();
                if (scalar.Im != Rational.Zero) sawComplex = true;
                return scalar;
        }
    }

    private static object Scale(ComplexRational factor, object value) => value switch
    {
        ComplexRational scalar => factor * scalar,
        Grid grid => Map(grid, x => factor * x),
        _ => throw new NotSupportedException()
    };

    private static Grid Map(Grid grid, Func<ComplexRational, ComplexRational> f)
    {
        var result = new ComplexRational[grid.Rows, grid.Columns];
        for (var i = 0; i < grid.Rows; i++) for (var j = 0; j < grid.Columns; j++) result[i, j] = f(grid.Data[i, j]);
        return new(result, grid.IsVector);
    }

    private static Grid Multiply(Grid a, Grid b)
    {
        if (a.Columns != b.Rows) throw new Refusal($"A {a.Rows} by {a.Columns} matrix cannot be multiplied by a {b.Rows} by {b.Columns} matrix.");
        var result = new ComplexRational[a.Rows, b.Columns];
        for (var i = 0; i < a.Rows; i++)
            for (var j = 0; j < b.Columns; j++)
            {
                var sum = ComplexRational.Zero;
                for (var k = 0; k < a.Columns; k++) sum += a.Data[i, k] * b.Data[k, j];
                result[i, j] = sum;
            }
        return new(result, b.IsVector);
    }

    private static Grid Identity(int n)
    {
        var data = new ComplexRational[n, n];
        for (var i = 0; i < n; i++) for (var j = 0; j < n; j++) data[i, j] = i == j ? ComplexRational.Real(Rational.One) : ComplexRational.Zero;
        return new(data, false);
    }

    private static object Binary(BinaryExpression binary, ref bool sawComplex)
    {
        var left = Value(binary.Left, ref sawComplex);
        var right = Value(binary.Right, ref sawComplex);
        switch (binary.Operator)
        {
            case "+" or "-":
            {
                var sign = binary.Operator == "-" ? new ComplexRational(-Rational.One, Rational.Zero) : ComplexRational.Real(Rational.One);
                if (left is ComplexRational x && right is ComplexRational y) return x + sign * y;
                if (left is Grid a && right is Grid b)
                {
                    if (a.Rows != b.Rows || a.Columns != b.Columns) throw new Refusal($"A {a.Rows} by {a.Columns} matrix and a {b.Rows} by {b.Columns} matrix cannot be added.");
                    var sum = new ComplexRational[a.Rows, a.Columns];
                    for (var i = 0; i < a.Rows; i++) for (var j = 0; j < a.Columns; j++) sum[i, j] = a.Data[i, j] + sign * b.Data[i, j];
                    return new Grid(sum, a.IsVector);
                }
                throw new Refusal("A matrix, a vector and a number must each be added to its own kind.");
            }
            case "*":
                return (left, right) switch
                {
                    (ComplexRational s, var other) => Scale(s, other),
                    (var other, ComplexRational s) => Scale(s, other),
                    (Grid { IsVector: false } a, Grid b) => Multiply(a, b),
                    _ => throw new Refusal("Two vectors are not multiplied with *. Use dot(a, b).")
                };
            case "/":
                if (right is ComplexRational d && d.NormSquared != Rational.Zero) return Scale(ComplexRational.Real(Rational.One) / d, left);
                throw new Refusal("A matrix or vector can only be divided by a nonzero number.");
            case "^":
                if (left is Grid { IsVector: false } matrix && right is ComplexRational { Im.Numerator.IsZero: true } exponent && exponent.Re.Denominator.IsOne && BigInteger.Abs(exponent.Re.Numerator) <= 4096)
                {
                    if (matrix.Rows != matrix.Columns) throw new Refusal("Only a square matrix can be raised to a power.");
                    var n = (int)BigInteger.Abs(exponent.Re.Numerator);
                    var baseGrid = exponent.Re.Numerator.Sign < 0 ? Inverse(matrix) : matrix;
                    var result = Identity(matrix.Rows);
                    for (var k = 0; k < n; k++) result = Multiply(result, baseGrid);
                    return result;
                }
                if (left is ComplexRational z && right is ComplexRational { Im.Numerator.IsZero: true } e && e.Re.Denominator.IsOne && BigInteger.Abs(e.Re.Numerator) <= 64)
                {
                    var result = ComplexRational.Real(Rational.One);
                    for (var k = 0; k < (int)BigInteger.Abs(e.Re.Numerator); k++) result *= z;
                    if (e.Re.Numerator.Sign < 0) { if (result.NormSquared == Rational.Zero) throw new Refusal("Zero has no negative power."); result = ComplexRational.Real(Rational.One) / result; }
                    return result;
                }
                throw new NotSupportedException();
            default:
                throw new NotSupportedException();
        }
    }

    private static Grid Transpose(Grid g)
    {
        var result = new ComplexRational[g.Columns, g.Rows];
        for (var i = 0; i < g.Rows; i++) for (var j = 0; j < g.Columns; j++) result[j, i] = g.Data[i, j];
        return new(result, false);
    }

    private static ComplexRational Conjugate(ComplexRational z) => new(z.Re, -z.Im);

    private static void RequireSquare(Grid g, string what)
    {
        if (g.IsVector || g.Rows != g.Columns) throw new Refusal($"The {what} needs a square matrix.");
    }

    /// <summary>Row reduction in place; returns the rank and the determinant of a square matrix.</summary>
    private static (int Rank, ComplexRational Determinant) Eliminate(ComplexRational[,] a, ComplexRational[,]? companion = null)
    {
        var (rows, columns) = (a.GetLength(0), a.GetLength(1));
        var determinant = ComplexRational.Real(Rational.One);
        var rank = 0;
        for (var column = 0; column < columns && rank < rows; column++)
        {
            var pivot = -1;
            for (var r = rank; r < rows; r++) if (a[r, column].NormSquared != Rational.Zero) { pivot = r; break; }
            if (pivot < 0) { determinant = ComplexRational.Zero; continue; }
            if (pivot != rank)
            {
                SwapRows(a, pivot, rank);
                if (companion is not null) SwapRows(companion, pivot, rank);
                determinant = new(-determinant.Re, -determinant.Im);
            }
            var lead = a[rank, column];
            determinant *= lead;
            for (var j = 0; j < columns; j++) a[rank, j] = a[rank, j] / lead;
            if (companion is not null) for (var j = 0; j < companion.GetLength(1); j++) companion[rank, j] = companion[rank, j] / lead;
            for (var r = 0; r < rows; r++)
            {
                if (r == rank || a[r, column].NormSquared == Rational.Zero) continue;
                var factor = a[r, column];
                for (var j = 0; j < columns; j++) a[r, j] -= factor * a[rank, j];
                if (companion is not null) for (var j = 0; j < companion.GetLength(1); j++) companion[r, j] -= factor * companion[rank, j];
            }
            rank++;
        }
        return (rank, rows == columns && rank == rows ? determinant : ComplexRational.Zero);
    }

    private static void SwapRows(ComplexRational[,] a, int p, int q)
    {
        for (var j = 0; j < a.GetLength(1); j++) (a[p, j], a[q, j]) = (a[q, j], a[p, j]);
    }

    private static ComplexRational[,] Copy(ComplexRational[,] a) => (ComplexRational[,])a.Clone();

    private static ComplexRational Determinant(Grid g)
    {
        RequireSquare(g, "determinant");
        return Eliminate(Copy(g.Data)).Determinant;
    }

    private static Grid Inverse(Grid g)
    {
        RequireSquare(g, "inverse");
        var work = Copy(g.Data);
        var identity = Identity(g.Rows).Data;
        var (rank, _) = Eliminate(work, identity);
        if (rank < g.Rows) throw new Refusal("The matrix has no inverse because its determinant is zero.");
        return new(identity, false);
    }

    private static ComplexRational Trace(Grid g)
    {
        RequireSquare(g, "trace");
        var sum = ComplexRational.Zero;
        for (var i = 0; i < g.Rows; i++) sum += g.Data[i, i];
        return sum;
    }

    private static object Call(FunctionExpression call, ref bool sawComplex)
    {
        var name = call.Name.ToLowerInvariant();
        if (name == "charpoly" && call.Arguments is [var matrixArgument, SymbolExpression variable] && Value(matrixArgument, ref sawComplex) is Grid polynomialSource)
            return CharpolyExpression(polynomialSource, variable.Name);
        if (name == "schur" && call.Arguments is [var schurArgument, SymbolExpression { Name: "Q" or "T" } factor] && Value(schurArgument, ref sawComplex) is Grid schurSource)
            return SchurExpression(schurSource, factor.Name);
        var arguments = new List<object>();
        foreach (var argument in call.Arguments) arguments.Add(Value(argument, ref sawComplex));
        switch (name, arguments)
        {
            case ("transpose", [Grid g]): return Transpose(g);
            case ("ctranspose" or "adjoint" or "hermitian", [Grid g]): return Map(Transpose(g), Conjugate);
            case ("conj" or "conjugate", [Grid g]): return Map(g, Conjugate);
            case ("conj" or "conjugate", [ComplexRational z]): return Conjugate(z);
            case ("determinant" or "det", [Grid g]): return Determinant(g);
            case ("trace", [Grid g]): return Trace(g);
            case ("rank", [Grid g]): return ComplexRational.Real(new Rational(Eliminate(Copy(g.Data)).Rank, 1));
            case ("inverse" or "inv", [Grid g]): return Inverse(g);
            case ("matmul", [Grid a, Grid b]): return Multiply(a, b);
            case ("mpow", [Grid, ComplexRational]): return Binary(new BinaryExpression("^", call.Arguments[0], call.Arguments[1]), ref sawComplex);
            case ("dot", [Grid { IsVector: true } a, Grid { IsVector: true } b]) when a.Rows == b.Rows:
                var dot = ComplexRational.Zero;
                for (var i = 0; i < a.Rows; i++) dot += a.Data[i, 0] * b.Data[i, 0];
                return dot;
            case ("eigenvalues", [Grid g]): return Eigenvalues(g);
            case ("rref", [Grid g]): { var work = Copy(g.Data); Eliminate(work); return new Grid(work, false); }
            case ("nullspace", [Grid g]): return NullSpace(g);
            case ("linsolve", [Grid a, Grid { IsVector: true } b]) when a.Rows == b.Rows: return Solve(a, b);
            default: throw new NotSupportedException();
        }
    }

    /// <summary>The complex Schur factor of a matrix with complex entries: Q is unitary and T upper triangular, and both are numerical.</summary>
    private static ExpressionNode SchurExpression(Grid g, string factor)
    {
        RequireSquare(g, "Schur form");
        var data = new Complex[g.Rows, g.Columns];
        for (var i = 0; i < g.Rows; i++) for (var j = 0; j < g.Columns; j++) data[i, j] = ToComplex(g.Data[i, j]);
        var outcome = new ComplexDenseMatrix(data).Schur();
        if (!outcome.IsOk) throw new Refusal(outcome.Diagnostic ?? "The Schur form was not produced.");
        var m = factor == "Q" ? outcome.Value!.Q : outcome.Value!.T;
        return new MatrixExpression(g.Rows, g.Columns, Enumerable.Range(0, g.Rows).SelectMany(i => Enumerable.Range(0, g.Columns).Select(j => WriteApproximate(m[i, j]))));
    }

    private static object NullSpace(Grid g)
    {
        var work = Copy(g.Data);
        var (rank, _) = Eliminate(work);
        var (rows, columns) = (g.Rows, g.Columns);
        var pivots = new List<int>();
        for (var r = 0; r < rank; r++)
            for (var c = 0; c < columns; c++)
                if (work[r, c].NormSquared != Rational.Zero) { pivots.Add(c); break; }
        var free = Enumerable.Range(0, columns).Where(c => !pivots.Contains(c)).ToArray();
        if (free.Length == 0) return new Grid(ZeroColumn(columns), true);
        var basis = new ComplexRational[columns, free.Length];
        for (var k = 0; k < free.Length; k++)
        {
            for (var i = 0; i < columns; i++) basis[i, k] = ComplexRational.Zero;
            basis[free[k], k] = ComplexRational.Real(Rational.One);
            for (var r = 0; r < rank; r++) basis[pivots[r], k] = new ComplexRational(-work[r, free[k]].Re, -work[r, free[k]].Im);
        }
        _ = rows;
        return new Grid(basis, false);
    }

    private static ComplexRational[,] ZeroColumn(int rows)
    {
        var z = new ComplexRational[rows, 1];
        for (var i = 0; i < rows; i++) z[i, 0] = ComplexRational.Zero;
        return z;
    }

    private static object Solve(Grid a, Grid b)
    {
        var (rows, columns) = (a.Rows, a.Columns);
        var augmented = new ComplexRational[rows, columns + 1];
        for (var i = 0; i < rows; i++) { for (var j = 0; j < columns; j++) augmented[i, j] = a.Data[i, j]; augmented[i, columns] = b.Data[i, 0]; }
        var (rank, _) = Eliminate(augmented);
        var pivots = new List<int>();
        for (var r = 0; r < rank; r++)
            for (var c = 0; c <= columns; c++)
                if (augmented[r, c].NormSquared != Rational.Zero) { pivots.Add(c); break; }
        if (pivots.Contains(columns)) throw new Refusal($"The system is inconsistent: the reduced system contradicts itself at row {pivots.IndexOf(columns) + 1}.");
        var free = Enumerable.Range(0, columns).Where(c => !pivots.Contains(c)).ToArray();
        var names = free.Length == 1 ? new[] { "t" } : Enumerable.Range(1, free.Length).Select(static k => "t" + k).ToArray();
        var entries = new ExpressionNode[columns];
        for (var c = 0; c < columns; c++)
        {
            var pivotRow = pivots.IndexOf(c);
            ExpressionNode sum = pivotRow >= 0 ? Write(augmented[pivotRow, columns]) : Ex.Int(0);
            for (var k = 0; k < free.Length; k++)
            {
                if (pivotRow < 0) { if (free[k] == c) sum = Ex.Add(sum, Ex.Sym(names[k])); continue; }
                var coefficient = augmented[pivotRow, free[k]];
                if (coefficient.NormSquared == Rational.Zero) continue;
                sum = Ex.Add(sum, Ex.Mul(Write(new ComplexRational(-coefficient.Re, -coefficient.Im)), Ex.Sym(names[k])));
            }
            entries[c] = free.Length == 0 ? Write(augmented[pivotRow, columns]) : sum;
        }
        return Ex.Fn("vector", entries);
    }

    private static ExpressionNode CharpolyExpression(Grid g, string variable)
    {
        RequireSquare(g, "characteristic polynomial");
        var c = CharacteristicPolynomial(g);
        ExpressionNode? sum = null;
        for (var k = c.Length - 1; k >= 0; k--)
        {
            var coefficient = c[k];
            if (coefficient.NormSquared == Rational.Zero) continue;
            ExpressionNode? power = k == 0 ? null : k == 1 ? Ex.Sym(variable) : Ex.Pow(Ex.Sym(variable), k);
            var isReal = coefficient.Im == Rational.Zero;
            var negative = isReal && coefficient.Re < Rational.Zero;
            var shown = negative ? new ComplexRational(-coefficient.Re, Rational.Zero) : coefficient;
            var isOne = isReal && shown.Re == Rational.One;
            ExpressionNode term = power is null ? Write(shown) : isOne ? power : Ex.Mul(Write(shown), power);
            sum = sum is null ? (negative ? Ex.Neg(term) : term) : negative ? Ex.Sub(sum, term) : Ex.Add(sum, term);
        }
        return sum ?? Ex.Int(0);
    }

    // ---- eigenvalues ---------------------------------------------------------------------------------------------------------------

    private static ExpressionNode Eigenvalues(Grid g)
    {
        RequireSquare(g, "eigenvalues");
        var rest = CharacteristicPolynomial(g);
        var found = new List<(double Re, double Im, ExpressionNode Node)>();
        void Add(ComplexRational z) => found.Add((ToDouble(z.Re), ToDouble(z.Im), Write(z)));

        // Every eigenvalue that is a complex number with rational parts: its norm is a root of a rational polynomial, so the candidates come from factoring that polynomial.
        foreach (var candidate in CandidateRoots(rest))
            while (rest.Length > 1 && Evaluate(rest, candidate).NormSquared == Rational.Zero)
            {
                Add(candidate);
                rest = Deflate(rest, candidate);
            }

        if (rest.Length == 2) Add(new ComplexRational(-rest[0].Re, -rest[0].Im));
        else if (rest.Length == 3 && TryExactQuadratic(rest, out var pair)) foreach (var z in pair) Add(z);
        else if (rest.Length == 3 && rest.All(static z => z.Im == Rational.Zero))
        {
            // x^2 + b x + c with rational b and c: the roots are -b/2 +- sqrt(b^2 - 4c)/2, real or a conjugate pair
            var (b, c) = (rest[1].Re, rest[0].Re);
            var discriminant = b * b - new Rational(4, 1) * c;
            var centre = -b / new Rational(2, 1);
            var half = Ex.Div(Ex.Fn("sqrt", Ex.Rat(discriminant < Rational.Zero ? -discriminant : discriminant)), Ex.Int(2));
            var root = Math.Sqrt(Math.Abs(ToDouble(discriminant))) / 2;
            ExpressionNode Join(bool plus, ExpressionNode radical)
            {
                if (centre == Rational.Zero) return plus ? radical : new UnaryExpression("-", radical);
                return plus ? Ex.Add(Ex.Rat(centre), radical) : Ex.Sub(Ex.Rat(centre), radical);
            }
            var unit = discriminant < Rational.Zero ? Ex.Mul(half, Ex.Sym("i")) : half;
            found.Add((ToDouble(centre) - (discriminant < Rational.Zero ? 0 : root), discriminant < Rational.Zero ? -root : 0, Join(false, unit)));
            found.Add((ToDouble(centre) + (discriminant < Rational.Zero ? 0 : root), discriminant < Rational.Zero ? root : 0, Join(true, unit)));
        }
        else if (TryCubic(rest, out var cubic)) found.AddRange(cubic);
        else if (rest.Length > 1)
            foreach (var z in Roots(rest)) found.Add((z.Real, z.Imaginary, WriteApproximate(z)));

        return Ex.Fn("vector", found.OrderBy(static r => Math.Round(r.Re, 9)).ThenBy(static r => Math.Round(r.Im, 9)).Select(static r => r.Node).ToArray());
    }

    /// <summary>
    /// Whether an irreducible cubic factor of the characteristic polynomial is written in closed form (Cardano's radicals, or the trigonometric form when
    /// all three roots are real). The closed forms are long and nest radicals, so this is on only for the ResearchPerform preset and custom settings.
    /// </summary>
    public static bool ClosedFormCubics { get; set; }

    private static bool TryCubic(ComplexRational[] rest, out List<(double Re, double Im, ExpressionNode Node)> roots)
    {
        roots = [];
        if (!ClosedFormCubics || rest.Length != 4 || rest.Any(static z => z.Im != Rational.Zero)) return false;
        Rational a = rest[2].Re, b = rest[1].Re, c = rest[0].Re;
        var three = new Rational(3, 1);
        var p = b - a * a / three;
        var q = new Rational(2, 1) * a * a * a / new Rational(27, 1) - a * b / three + c;
        var delta = q * q / new Rational(4, 1) + p * p * p / new Rational(27, 1);
        var shift = -a / three;
        double dp = ToDouble(p), dq = ToDouble(q), dShift = ToDouble(shift);
        ExpressionNode Shifted(ExpressionNode t) => shift == Rational.Zero ? t : Ex.Add(t, Ex.Rat(shift));
        if (delta > Rational.Zero)
        {
            var radical = Ex.Fn("sqrt", Ex.Rat(delta));
            var rootDelta = Math.Sqrt(ToDouble(delta));
            var minusHalfQ = Ex.Rat(-q / new Rational(2, 1));
            double a1 = -dq / 2 + rootDelta, b1 = -dq / 2 - rootDelta;
            ExpressionNode Cube(ExpressionNode radicand, double approximate)
                => approximate < 0 ? new UnaryExpression("-", Ex.Pow(new UnaryExpression("-", radicand), Ex.Rat(new Rational(1, 3)))) : Ex.Pow(radicand, Ex.Rat(new Rational(1, 3)));
            var u = Cube(Ex.Add(minusHalfQ, radical), a1);
            var v = Cube(Ex.Sub(minusHalfQ, radical), b1);
            double du = Math.Cbrt(a1), dv = Math.Cbrt(b1);
            var real = Shifted(Ex.Add(u, v));
            var centre = Shifted(Ex.Div(new UnaryExpression("-", Ex.Add(u, v)), Ex.Int(2)));
            var spread = Ex.Mul(Ex.Div(Ex.Fn("sqrt", Ex.Int(3)), Ex.Int(2)), Ex.Mul(Ex.Sub(u, v), Ex.Sym("i")));
            double cr = -(du + dv) / 2 + dShift, ci = Math.Sqrt(3) / 2 * (du - dv);
            roots.Add((du + dv + dShift, 0, real));
            roots.Add((cr, -Math.Abs(ci), Ex.Sub(centre, Ex.Mul(Ex.Div(Ex.Fn("sqrt", Ex.Int(3)), Ex.Int(2)), Ex.Mul(Ex.Sub(u, v), Ex.Sym("i"))))));
            roots.Add((cr, Math.Abs(ci), Ex.Add(centre, spread)));
            return true;
        }
        if (delta < Rational.Zero && p < Rational.Zero)
        {
            // three real roots: t_k = 2 sqrt(-p/3) cos(arccos((3q / 2p) sqrt(-3/p)) / 3 - 2 pi k / 3)
            var amplitude = Ex.Mul(Ex.Int(2), Ex.Fn("sqrt", Ex.Rat(-p / three)));
            var argument = Ex.Mul(Ex.Div(Ex.Mul(Ex.Int(3), Ex.Rat(q)), Ex.Mul(Ex.Int(2), Ex.Rat(p))), Ex.Fn("sqrt", Ex.Rat(-three / p)));
            var phase = Ex.Div(Ex.Fn("arccos", argument), Ex.Int(3));
            var dAmplitude = 2 * Math.Sqrt(-dp / 3);
            var dPhase = Math.Acos(Math.Clamp(3 * dq / (2 * dp) * Math.Sqrt(-3 / dp), -1, 1)) / 3;
            for (var k = 0; k < 3; k++)
            {
                var angle = k == 0 ? phase : Ex.Sub(phase, Ex.Div(Ex.Mul(Ex.Mul(Ex.Int(2), Ex.Int(k)), Ex.Pi), Ex.Int(3)));
                roots.Add((dAmplitude * Math.Cos(dPhase - 2 * Math.PI * k / 3) + dShift, 0, Shifted(Ex.Mul(amplitude, Ex.Fn("cos", angle)))));
            }
            return true;
        }
        return false;
    }

    private static ComplexRational Evaluate(ComplexRational[] polynomial, ComplexRational x)
    {
        var value = ComplexRational.Zero;
        for (var i = polynomial.Length - 1; i >= 0; i--) value = value * x + polynomial[i];
        return value;
    }

    /// <summary>The polynomial (low degree first) divided by x - root; the remainder is zero when root is a root.</summary>
    private static ComplexRational[] Deflate(ComplexRational[] polynomial, ComplexRational root)
    {
        var quotient = new ComplexRational[polynomial.Length - 1];
        var carry = ComplexRational.Zero;
        for (var i = polynomial.Length - 1; i >= 1; i--)
        {
            carry = polynomial[i] + carry * root;
            quotient[i - 1] = carry;
        }
        return quotient;
    }

    /// <summary>
    /// Complex numbers with rational parts that could be roots: p(x) times its conjugate polynomial has rational coefficients, and its linear factors
    /// and the quadratic factors with an exact square root give every such root of p, along with some roots of the conjugate that are tested away.
    /// </summary>
    private static IEnumerable<ComplexRational> CandidateRoots(ComplexRational[] p)
    {
        var norm = new Rational[2 * p.Length - 1];
        for (var i = 0; i < norm.Length; i++) norm[i] = Rational.Zero;
        for (var a = 0; a < p.Length; a++)
            for (var b = 0; b < p.Length; b++)
                norm[a + b] += (p[a] * Conjugate(p[b])).Re;
        PolyFactorization factorization;
        try { factorization = PolynomialFactoring.Factor(new RPoly(norm)); }
        catch (ArgumentException) { yield break; }
        foreach (var factor in factorization.Factors)
        {
            var poly = factor.Poly;
            if (poly.Degree == 1) yield return ComplexRational.Real(-poly[0] / poly[1]);
            else if (poly.Degree == 2)
            {
                var (a, b, c) = (poly[2], poly[1], poly[0]);
                if (!TrySquareRoot(ComplexRational.Real(b * b - new Rational(4, 1) * a * c), out var root)) continue;
                var denominator = ComplexRational.Real(new Rational(2, 1) * a);
                var minusB = ComplexRational.Real(-b);
                yield return (minusB + root) / denominator;
                yield return (minusB - root) / denominator;
            }
        }
    }

    /// <summary>Monic characteristic polynomial coefficients c[0] + c[1] x + ... + x^n, by the Faddeev-LeVerrier recurrence.</summary>
    private static ComplexRational[] CharacteristicPolynomial(Grid g)
    {
        var n = g.Rows;
        var c = new ComplexRational[n + 1];
        c[n] = ComplexRational.Real(Rational.One);
        var zeros = new ComplexRational[n, n];
        for (var i = 0; i < n; i++) for (var j = 0; j < n; j++) zeros[i, j] = ComplexRational.Zero;
        var m = new Grid(zeros, false);
        for (var k = 1; k <= n; k++)
        {
            // M_k = A M_(k-1) + c[n-k+1] I, and c[n-k] = -trace(A M_k) / k
            var next = Multiply(g, m);
            for (var i = 0; i < n; i++) next.Data[i, i] += c[n - k + 1];
            m = next;
            var trace = Trace(Multiply(g, m));
            var divisor = new Rational(k, 1);
            c[n - k] = new ComplexRational(-trace.Re / divisor, -trace.Im / divisor);
        }
        return c;
    }

    private static bool TryExactQuadratic(ComplexRational[] c, out ComplexRational[] roots)
    {
        roots = [];
        // x^2 + b x + c0 has the roots (-b +- sqrt(b^2 - 4 c0)) / 2
        var b = c[1];
        var discriminant = b * b - ComplexRational.Real(new Rational(4, 1)) * c[0];
        if (!TrySquareRoot(discriminant, out var root)) return false;
        var half = ComplexRational.Real(new Rational(1, 2));
        var minusB = new ComplexRational(-b.Re, -b.Im);
        roots = [(minusB + root) * half, (minusB - root) * half];
        return true;
    }

    /// <summary>The exact square root of a + b i when its modulus is rational and both half-sums are rational squares.</summary>
    private static bool TrySquareRoot(ComplexRational z, out ComplexRational root)
    {
        root = ComplexRational.Zero;
        if (z.Im == Rational.Zero)
        {
            if (z.Re >= Rational.Zero && PolynomialFactoring.TryRationalSquareRoot(z.Re, out var real)) { root = ComplexRational.Real(real); return true; }
            if (z.Re < Rational.Zero && PolynomialFactoring.TryRationalSquareRoot(-z.Re, out var imaginary)) { root = new(Rational.Zero, imaginary); return true; }
            return false;
        }
        if (!PolynomialFactoring.TryRationalSquareRoot(z.NormSquared, out var modulus)) return false;
        var half = new Rational(1, 2);
        if (!PolynomialFactoring.TryRationalSquareRoot((modulus + z.Re) * half, out var re) || !PolynomialFactoring.TryRationalSquareRoot((modulus - z.Re) * half, out var im)) return false;
        root = new(re, z.Im.Numerator.Sign < 0 ? -im : im);
        return true;
    }

    private static double ToDouble(Rational r) => r.ToDouble();

    private static Complex ToComplex(ComplexRational z) => new(ToDouble(z.Re), ToDouble(z.Im));

    /// <summary>All roots of the polynomial by the Durand-Kerner iteration.</summary>
    private static Complex[] Roots(ComplexRational[] coefficients)
    {
        var n = coefficients.Length - 1;
        var p = coefficients.Select(ToComplex).ToArray();
        var scale = 1 + p.Take(n).Max(Complex.Abs);
        var roots = Enumerable.Range(0, n).Select(k => Complex.FromPolarCoordinates(scale, 2 * Math.PI * k / n + 0.4)).ToArray();
        Complex Evaluate(Complex x) { var v = Complex.Zero; for (var i = n; i >= 0; i--) v = v * x + p[i]; return v; }
        for (var iteration = 0; iteration < 500; iteration++)
        {
            var change = 0.0;
            for (var i = 0; i < n; i++)
            {
                var denominator = Complex.One;
                for (var j = 0; j < n; j++) if (j != i) denominator *= roots[i] - roots[j];
                if (denominator == Complex.Zero) denominator = new Complex(1e-12, 0);
                var step = Evaluate(roots[i]) / denominator;
                roots[i] -= step;
                change = Math.Max(change, Complex.Abs(step));
            }
            if (change < 1e-15 * scale) break;
        }
        return roots.OrderBy(r => r.Real).ThenBy(r => r.Imaginary).ToArray();
    }
}
