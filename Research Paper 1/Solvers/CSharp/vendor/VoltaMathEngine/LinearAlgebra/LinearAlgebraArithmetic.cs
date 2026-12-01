using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Multivariable;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.LinearAlgebra;

/// <summary>
/// Matrices and vectors written with the ordinary operators: A + B, A - B, A * B, 2A, A / 2, A^2, A^-1, and the vector forms norm, dot and cross. Every
/// piece is computed by <see cref="ExactMatrix"/> and <see cref="ExactVector"/>; this class only reads the expression and puts the answer back. Entries
/// that are not rational numbers, and shapes that do not fit, give no result here.
/// </summary>
public static class LinearAlgebraArithmetic
{
    private const string Operation = "matrix-arithmetic";

    public static SymbolicResult? TryEvaluate(ExpressionNode expression)
    {
        if (!MentionsMatrix(expression)) return null;
        try
        {
            if (Value(expression, out var failure) is { } value) return SymbolicResult.Evaluated(ToExpression(value), Operation);
            // entries that are not rational numbers (symbols, radicals, pi, e, i) are computed exactly in the symbolic ring
            if (SymbolicMatrixAlgebra.Arithmetic(expression, Operation) is { } symbolic) return symbolic;
            return failure is null ? null : SymbolicResult.Failed(failure, Operation);
        }
        catch (ArgumentException exception)
        {
            return SymbolicResult.Failed(exception.Message, Operation);
        }
    }

    /// <summary>
    /// An expression that nests operations over matrices (det(A^T), A^T * B, det(inv(A))) whose entries are not all rational, computed exactly in one pass in
    /// the symbolic ring so that no inner step is left half evaluated. Null when every entry is rational or the ring does not cover the expression.
    /// </summary>
    public static SymbolicResult? TrySymbolic(ExpressionNode expression)
    {
        if (!MentionsMatrix(expression)) return null;
        var nested = expression switch
        {
            FunctionExpression call => call.Arguments.Any(static a => a is BinaryExpression or UnaryExpression || a is FunctionExpression { Name: not "vector" }),
            _ => true
        };
        if (!nested) return null;
        // a refusal here is never final: the expression may belong to another provider (a Jacobian of sin(x), a gradient), which then gets its turn
        try { return Value(expression, out _) is not null ? null : SymbolicMatrixAlgebra.Arithmetic(expression, Operation) is { IsSuccess: true } done ? done : null; }
        catch (ArgumentException) { return null; }
    }

    private static bool MentionsMatrix(ExpressionNode node) => node switch
    {
        MatrixExpression => true,
        FunctionExpression { Name: "vector" } => true,
        FunctionExpression call => call.Arguments.Any(MentionsMatrix),
        BinaryExpression binary => MentionsMatrix(binary.Left) || MentionsMatrix(binary.Right),
        UnaryExpression unary => MentionsMatrix(unary.Operand),
        _ => false
    };

    private static ExpressionNode ToExpression(object value) => value switch
    {
        ExactMatrix matrix => LinearAlgebraProvider.FromExact(matrix).ToExpression(),
        ExactVector vector => Ex.Fn("vector", vector.Entries.Select(Ex.Rat).ToArray()),
        Rational scalar => Ex.Rat(scalar),
        ExpressionNode node => node,
        _ => throw new ArgumentException("The result cannot be written.")
    };

    private static object? Value(ExpressionNode node, out string? failure)
    {
        failure = null;
        switch (node)
        {
            case MatrixExpression matrix:
                var rows = ExpressionMatrix.FromRows(Enumerable.Range(0, matrix.Rows).Select(i => Enumerable.Range(0, matrix.Columns).Select(j => matrix[i, j])));
                if (LinearAlgebraProvider.TryExact(rows, out var exact)) return exact;
                failure = "Matrix arithmetic is exact and needs every entry to be a rational number.";
                return null;
            case FunctionExpression { Name: "vector" } vector:
                var entries = new List<Rational>();
                foreach (var argument in vector.Arguments)
                {
                    if (!Ex.TryRational(argument, out var entry)) { failure = "Vector arithmetic is exact and needs every entry to be a rational number."; return null; }
                    entries.Add(entry);
                }
                return new ExactVector(entries);
            case UnaryExpression { Operator: "-" } negated:
                return Value(negated.Operand, out failure) is { } inner ? Scale(new Rational(-1, 1), inner) : null;
            case BinaryExpression binary:
                return Binary(binary, out failure);
            case FunctionExpression call:
                return Call(call, out failure);
            default:
                return Ex.TryRational(node, out var scalar) ? scalar : null;
        }
    }

    private static object? Scale(Rational factor, object value) => value switch
    {
        ExactMatrix matrix => factor * matrix,
        ExactVector vector => factor * vector,
        Rational scalar => factor * scalar,
        _ => null
    };

    private static object? Binary(BinaryExpression binary, out string? failure)
    {
        failure = null;
        var left = Value(binary.Left, out failure);
        if (left is null) return null;
        var right = Value(binary.Right, out failure);
        if (right is null) return null;
        switch (binary.Operator)
        {
            case "+" or "-":
            {
                var sign = binary.Operator == "-" ? new Rational(-1, 1) : Rational.One;
                return (left, right) switch
                {
                    (ExactMatrix a, ExactMatrix b) => a + (ExactMatrix)Scale(sign, b)!,
                    (ExactVector a, ExactVector b) => a + (ExactVector)Scale(sign, b)!,
                    (Rational x, Rational y) => x + sign * y,
                    _ => Fail("These two cannot be added: a matrix, a vector and a number must each be added to its own kind.", out failure)
                };
            }
            case "*":
                return (left, right) switch
                {
                    (Rational s, var other) => Scale(s, other),
                    (var other, Rational s) => Scale(s, other),
                    (ExactMatrix a, ExactMatrix b) => a.Columns == b.Rows ? a * b : Fail($"A {a.Rows} by {a.Columns} matrix cannot be multiplied by a {b.Rows} by {b.Columns} matrix.", out failure),
                    (ExactMatrix a, ExactVector v) => a.Columns == v.Dimension ? ColumnToVector(a * v.ToColumnMatrix()) : Fail("The matrix and the vector do not have matching sizes.", out failure),
                    _ => Fail("Two vectors are not multiplied with *. Use dot(a, b) or cross(a, b).", out failure)
                };
            case "/":
                return right is Rational d && d != Rational.Zero
                    ? Scale(Rational.One / d, left)
                    : Fail("A matrix or vector can only be divided by a nonzero number.", out failure);
            case "^":
                if (left is ExactMatrix matrix && right is Rational exponent && exponent.Denominator == System.Numerics.BigInteger.One && System.Numerics.BigInteger.Abs(exponent.Numerator) <= 4096)
                {
                    if (exponent.Numerator.Sign < 0)
                    {
                        var inverse = matrix.Inverse();
                        if (!inverse.IsOk) return Fail(inverse.Diagnostic ?? "The matrix has no inverse.", out failure);
                        var positive = inverse.Value!.Power((int)-exponent.Numerator);
                        return positive.IsOk ? positive.Value : Fail(positive.Diagnostic ?? "The power is undefined.", out failure);
                    }
                    var power = matrix.Power((int)exponent.Numerator);
                    return power.IsOk ? power.Value : Fail(power.Diagnostic ?? "The power is undefined.", out failure);
                }
                return left is Rational baseValue && right is Rational e && e.Denominator == System.Numerics.BigInteger.One && System.Numerics.BigInteger.Abs(e.Numerator) <= 64 && (baseValue != Rational.Zero || e.Numerator.Sign > 0)
                    ? Power(baseValue, (int)e.Numerator)
                    : null;
            default:
                return null;
        }
    }

    private static Rational Power(Rational b, int n)
    {
        var result = Rational.One;
        for (var i = 0; i < Math.Abs(n); i++) result *= b;
        return n < 0 ? Rational.One / result : result;
    }

    private static object? Fail(string message, out string? failure)
    {
        failure = message;
        return null;
    }

    private static ExactVector ColumnToVector(ExactMatrix column) => new(Enumerable.Range(0, column.Rows).Select(i => column[i, 0]));

    private static object? Call(FunctionExpression call, out string? failure)
    {
        failure = null;
        var arguments = new List<object>();
        foreach (var argument in call.Arguments)
        {
            if (Value(argument, out failure) is not { } value) return null;
            arguments.Add(value);
        }
        switch (call.Name.ToLowerInvariant(), arguments)
        {
            case ("norm", [ExactVector v]):
                return v.ExactEuclideanNorm() is { } norm ? norm : Ex.Fn("sqrt", Ex.Rat(v.SquaredNorm()));
            case ("dot", [ExactVector a, ExactVector b]) when a.Dimension == b.Dimension:
                return a.Dot(b);
            case ("cross", [ExactVector a, ExactVector b]) when a.Dimension == 3 && b.Dimension == 3:
                return a.Cross(b);
            case ("transpose", [ExactMatrix m]):
                return m.Transpose();
            case ("inverse" or "inv", [ExactMatrix m]):
                var inverse = m.Inverse();
                return inverse.IsOk ? inverse.Value : Fail(inverse.Diagnostic ?? "The matrix has no inverse.", out failure);
            case ("determinant" or "det", [ExactMatrix m]) when m.IsSquare:
                return m.Determinant().Value;
            case ("trace", [ExactMatrix m]) when m.IsSquare:
                return m.Trace();
            case ("rank", [ExactMatrix m]):
                return new Rational(m.Rank(), 1);
            case ("matmul", [ExactMatrix a, ExactMatrix b]) when a.Columns == b.Rows:
                return a * b;
            case ("mpow", [ExactMatrix m, Rational n]) when n.Denominator == System.Numerics.BigInteger.One && System.Numerics.BigInteger.Abs(n.Numerator) <= 4096 && n.Numerator.Sign >= 0:
                var power = m.Power((int)n.Numerator);
                return power.IsOk ? power.Value : Fail(power.Diagnostic ?? "The power is undefined.", out failure);
            default:
                return null;
        }
    }
}
