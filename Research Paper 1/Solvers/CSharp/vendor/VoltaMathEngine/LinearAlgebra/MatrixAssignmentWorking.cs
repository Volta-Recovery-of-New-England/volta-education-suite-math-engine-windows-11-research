using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Multivariable;
using VoltaMathEngine.Solving;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.LinearAlgebra;

/// <summary>
/// What is shown when a square matrix is given a name, as in A = [[0,-1],[1,0]]: the matrix itself, its eigenvalues, e^A, and for a 2 by 2 matrix the
/// behaviour of x' = Ax. Each value comes from the operation that owns it (eigenvalues, odematexp, odelinstab); a value that operation refuses is left out.
/// </summary>
public static class MatrixAssignmentWorking
{
    public static SolveDisplay Build(ExpressionNode given, MatrixExpression matrix)
    {
        var square = matrix.Rows == matrix.Columns;
        var name = given is BinaryExpression { Operator: "=", Left: var left } ? left : new SymbolExpression("A");
        var context = new SymbolicContext(AssumptionContext.Empty);
        var steps = new List<SolveDisplayLine>();
        if (!square) return new SolveDisplay("Matrix", given, steps, [], ["The matrix is stored under its name. Eigenvalues, the determinant and the inverse are given for square matrices."], []);
        void Property(string caption, string function, ExpressionNode display)
        {
            var call = (FunctionExpression)Ex.Fn(function, matrix);
            var value = ComplexMatrixArithmetic.TryEvaluate(call, allowRealEntries: true) is { IsSuccess: true, Expression: { } computed } ? computed : Run(call, context);
            if (value is not null) steps.Add(new(caption, new BinaryExpression("=", display, value)));
        }
        Property("Eigenvalues of the matrix.", "eigenvalues", Ex.Fn("eigenvalues", name));
        Property("Determinant.", "determinant", Ex.Fn("determinant", name));
        Property("Trace.", "trace", Ex.Fn("trace", name));
        Property("Inverse.", "inverse", Ex.Fn("inverse", name));
        if (matrix.TraversePreOrder().OfType<SymbolExpression>().Any(static s => s.Name == "i")) Property("Conjugate transpose.", "ctranspose", Ex.Fn("ctranspose", name));
        if (Run((FunctionExpression)Ex.Fn("odematexp", matrix, Ex.Int(1)), context) is { } exponential)
            steps.Add(new("Matrix exponential e^A.", new BinaryExpression("=", Ex.Fn("exp", name), exponential)));
        if (matrix.Rows == 2 && Run((FunctionExpression)Ex.Fn("odelinstab", matrix[0, 0], matrix[0, 1], matrix[1, 0], matrix[1, 1]), context) is { } behaviour)
            steps.Add(new($"Behaviour of x' = Ax at the origin: {Readable(behaviour)}.", null));
        var notes = steps.Count == 0 ? new[] { "The matrix is stored under its name." } : [];
        return new SolveDisplay("Matrix", given, steps, [], notes, []);
    }

    private static string Readable(ExpressionNode node) => VoltaMathEngine.Ui.ReadableMathFormatter.Format(node).Replace('_', ' ');

    private static ExpressionNode? Run(FunctionExpression call, SymbolicContext context)
        => ProviderCalls.TryEvaluate(call, context) is { IsSuccess: true, Expression: { } result } ? result : null;
}
