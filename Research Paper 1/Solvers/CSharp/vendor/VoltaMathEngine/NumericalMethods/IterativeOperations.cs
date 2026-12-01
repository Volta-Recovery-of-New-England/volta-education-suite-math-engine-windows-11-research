using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.NumericalMethods;

/// <summary>
/// Typed calls for the iterative linear solvers: jacobi, gaussseidel, conjgrad and gmres, each taking a matrix object and a right-hand side written as vector(...).
/// A run that does not reach the requested tolerance is reported as a refusal with its status, never as an answer.
/// </summary>
public static class IterativeOperations
{
    public const string Jacobi = "jacobi-iteration";
    public const string GaussSeidel = "gauss-seidel-iteration";
    public const string ConjugateGradient = "conjugate-gradient";
    public const string Gmres = "gmres";

    public static IEnumerable<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All { get; } =
    [
        (Jacobi, "Solve A x = b by Jacobi iteration, as jacobi(A, vector(b))", (e, _) => Run(e, "jacobi", Jacobi, IterativeSolvers.Jacobi)),
        (GaussSeidel, "Solve A x = b by Gauss-Seidel iteration, as gaussseidel(A, vector(b))", (e, _) => Run(e, "gaussseidel", GaussSeidel, IterativeSolvers.GaussSeidel)),
        (ConjugateGradient, "Solve A x = b for a symmetric positive definite A by conjugate gradients, as conjgrad(A, vector(b))", (e, _) => Run(e, "conjgrad", ConjugateGradient, IterativeSolvers.ConjugateGradient)),
        (Gmres, "Solve A x = b by restarted GMRES, as gmres(A, vector(b))", (e, _) => Run(e, "gmres", Gmres, (a, b, tolerance, budget, start) => IterativeSolvers.Gmres(a, b, tolerance, budget, 30, start)))
    ];

    private delegate NumericalOutcome<double[]> Method(DenseMatrix a, IReadOnlyList<double> b, NumericalTolerance tolerance, NumericalBudget budget, IReadOnlyList<double>? start);

    private static SymbolicResult Run(ExpressionNode expression, string name, string operation, Method method)
    {
        if (expression is not FunctionExpression call || !call.Name.Equals(name, StringComparison.OrdinalIgnoreCase) || call.Arguments.Length != 2)
            return SymbolicResult.Failed($"The {operation} operation expects {name} with 2 arguments.", operation);
        if (call.Arguments[0] is not MatrixExpression matrix) return SymbolicResult.Failed("The first argument must be a matrix object.", operation);
        if (matrix.Rows != matrix.Columns) return SymbolicResult.Failed("The matrix must be square.", operation);
        if (call.Arguments[1] is not FunctionExpression { Name: "vector" } vector || vector.Arguments.Length != matrix.Rows)
            return SymbolicResult.Failed("The right-hand side must be vector(...) with one entry per row of the matrix.", operation);
        var entries = new double[matrix.Rows * matrix.Columns];
        for (var i = 0; i < matrix.Rows; i++)
            for (var j = 0; j < matrix.Columns; j++)
                if (!NumericalOperations.TryConstant(matrix[i, j], out entries[i * matrix.Columns + j])) return SymbolicResult.Failed("Every matrix entry must be a finite number.", operation);
        var b = new double[vector.Arguments.Length];
        for (var i = 0; i < b.Length; i++)
            if (!NumericalOperations.TryConstant(vector.Arguments[i], out b[i])) return SymbolicResult.Failed("Every entry of the right-hand side must be a finite number.", operation);
        NumericalOutcome<double[]> outcome;
        try
        {
            var settings = NumericalSettings.Active;
            outcome = method(new DenseMatrix(matrix.Rows, matrix.Columns, entries), b, settings.Tolerance, settings.Budget, null);
        }
        catch (Exception exception) when (exception is ArgumentException or InvalidOperationException)
        {
            return SymbolicResult.Failed(exception.Message, operation);
        }

        return outcome.Converged && outcome.Value is { } solution && solution.All(double.IsFinite)
            ? SymbolicResult.Evaluated(Ex.Fn("vector", solution.Select(NumericalOperations.Number).ToArray()), operation)
            : SymbolicResult.Failed($"{outcome.Method}: {outcome.Status}. {outcome.Diagnostic}", operation);
    }
}
