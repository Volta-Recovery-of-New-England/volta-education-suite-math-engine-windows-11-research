namespace VoltaMathEngine.Expressions;

/// <summary>Raised when an expression needs an engine that no provider has registered; the message is the structured diagnostic.</summary>
public sealed class ProviderUnavailableException(string providerId) : NotSupportedException("provider-unavailable:" + providerId)
{
    public string ProviderId { get; } = providerId;
}

/// <summary>
/// Names the engine that owns evaluation of each structural form. The editor can build, store and draw these forms; evaluating
/// one is refused with the owning provider's identifier until that provider registers.
/// </summary>
public static class StructuralProviders
{
    public const string SequenceSeries = "sequence-series-engine";
    public const string DifferentialCalculus = "differential-calculus";
    public const string MultivariableCalculus = "multivariable-calculus";
    public const string MatrixOperations = "matrix-operations";

    /// <summary>The provider an expression node itself needs, or null when the node is evaluated by the built-in engines.</summary>
    public static string? Required(ExpressionNode node) => node switch
    {
        BoundExpression { BinderKind: "summation" or "product" } => SequenceSeries,
        BoundExpression { BinderKind: "integral" } => DifferentialCalculus,
        MatrixExpression => MatrixOperations,
        FunctionExpression function when function.Name.ToLowerInvariant() is "diff" or "limit" => DifferentialCalculus,
        FunctionExpression function when function.Name.ToLowerInvariant() is "partial" or "grad" or "divergence" or "curl" or "laplacian" or "hessian" or "jacobian" or "jacobiandet" or "classify" or "lagrange" or "globalextrema" or "integral2" or "integral3" => MultivariableCalculus,
        FunctionExpression function when function.Name.ToLowerInvariant() is "vector" or "determinant" or "inverse" or "transpose" or "ctranspose" or "rank" or "rref" or "trace" or "eigenvalues" or "linsolve" or "mpow" or "nullspace" or "charpoly" or "matmul" or "lu" or "qr" or "cholesky" or "schur" or "svd" or "pinv" or "lstsq" or "einsum" or "lpmax" or "lpmin" => MatrixOperations,
        _ => null
    };

    /// <summary>The first provider needed anywhere in the tree, in pre-order, or null.</summary>
    public static string? FirstRequired(ExpressionNode expression)
        => expression.TraversePreOrder().Select(Required).FirstOrDefault(static provider => provider is not null);
}
