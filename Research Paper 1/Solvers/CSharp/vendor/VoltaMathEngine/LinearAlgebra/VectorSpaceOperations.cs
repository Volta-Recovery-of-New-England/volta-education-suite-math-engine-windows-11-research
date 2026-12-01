using System.Collections.Immutable;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.LinearAlgebra;

/// <summary>
/// Typed calls for exact vector-space work: projection, Gram-Schmidt, independence, a basis from spanning vectors, span coefficients, coordinates in a basis
/// and orthogonality. Every vector is written vector(...) with rational entries, and the arithmetic is exact. A handler refuses a call that is not its own
/// in the shared wording, which is how the call name is found.
/// </summary>
public static class VectorSpaceOperations
{
    public const string Projection = "vector-projection";
    public const string GramSchmidt = "gram-schmidt";
    public const string Independence = "vector-independence";
    public const string BasisOf = "spanning-basis";
    public const string SpanCoefficients = "span-coefficients";
    public const string Coordinates = "basis-coordinates";
    public const string Orthogonality = "vector-orthogonality";

    public static IEnumerable<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All { get; } =
    [
        (Projection, "Projection of one vector onto another, as proj(v, u)", (e, _) => Run(e, "proj", Projection, 2, 2, EvaluateProjection)),
        (GramSchmidt, "Orthogonal vectors with the same span, as gramschmidt(v1, v2, ...)", (e, _) => Run(e, "gramschmidt", GramSchmidt, 1, 16, EvaluateGramSchmidt)),
        (Independence, "Whether vectors are linearly independent, as independent(v1, v2, ...)", (e, _) => Run(e, "independent", Independence, 1, 16, EvaluateIndependence)),
        (BasisOf, "An independent subset of the vectors with the same span, as basisof(v1, v2, ...)", (e, _) => Run(e, "basisof", BasisOf, 1, 16, EvaluateBasis)),
        (SpanCoefficients, "Coefficients that write a target vector from others, as spancoef(target, v1, v2, ...)", (e, _) => Run(e, "spancoef", SpanCoefficients, 2, 17, EvaluateSpan)),
        (Coordinates, "Coordinates of a vector in a basis, as coords(target, b1, b2, ...)", (e, _) => Run(e, "coords", Coordinates, 2, 17, EvaluateCoordinates)),
        (Orthogonality, "Whether two vectors are orthogonal, as orthogonal(u, v)", (e, _) => Run(e, "orthogonal", Orthogonality, 2, 2, EvaluateOrthogonal))
    ];

    private static SymbolicResult Run(ExpressionNode expression, string name, string operation, int min, int max, Func<ImmutableArray<ExpressionNode>, string, ExpressionNode, SymbolicResult> body)
    {
        if (expression is not FunctionExpression call || !call.Name.Equals(name, StringComparison.OrdinalIgnoreCase) || call.Arguments.Length < min || call.Arguments.Length > max)
            return SymbolicResult.Failed($"The {operation} operation expects {name} with {(min == max ? min.ToString() : min + " to " + max)} arguments.", operation);
        try
        {
            return body(call.Arguments, operation, expression);
        }
        catch (Exception exception) when (exception is ArgumentException or InvalidOperationException)
        {
            return SymbolicResult.Failed(exception.Message, operation);
        }
    }

    private static bool TryVector(ExpressionNode node, out ExactVector vector)
    {
        vector = null!;
        if (node is not FunctionExpression { Name: "vector" } list || list.Arguments.Length == 0) return false;
        var entries = new Rational[list.Arguments.Length];
        for (var i = 0; i < entries.Length; i++) if (!Ex.TryRational(list.Arguments[i], out entries[i])) return false;
        vector = new ExactVector(entries);
        return true;
    }

    private static bool TryVectors(IEnumerable<ExpressionNode> nodes, string operation, out List<ExactVector> vectors, out SymbolicResult? failure)
    {
        vectors = [];
        foreach (var node in nodes)
        {
            if (!TryVector(node, out var vector)) { failure = SymbolicResult.Failed("Each vector must be written vector(...) with exact rational entries.", operation); return false; }
            if (vectors.Count > 0 && vector.Dimension != vectors[0].Dimension) { failure = SymbolicResult.Failed("The vectors must all have the same number of entries.", operation); return false; }
            vectors.Add(vector);
        }

        failure = null;
        return true;
    }

    private static ExpressionNode ToNode(ExactVector vector) => Ex.Fn("vector", vector.Entries.Select(static e => Ex.Rat(e)).ToArray());

    private static SymbolicResult EvaluateProjection(ImmutableArray<ExpressionNode> args, string operation, ExpressionNode original)
    {
        if (!TryVectors(args, operation, out var vectors, out var failure)) return failure!;
        var result = VectorSpaces.Project(vectors[0], vectors[1]);
        return result.IsOk ? SymbolicResult.Evaluated(ToNode(result.Value.Projection), operation) : SymbolicResult.Failed(result.Diagnostic ?? "The projection is not defined.", operation);
    }

    private static SymbolicResult EvaluateGramSchmidt(ImmutableArray<ExpressionNode> args, string operation, ExpressionNode original)
    {
        if (!TryVectors(args, operation, out var vectors, out var failure)) return failure!;
        var (orthogonal, dependent) = VectorSpaces.GramSchmidt(vectors);
        if (orthogonal.IsDefaultOrEmpty) return SymbolicResult.Failed("Every vector is zero, so there is nothing to orthogonalize.", operation);
        if (!dependent.IsDefaultOrEmpty)
            return SymbolicResult.Failed("Vector " + string.Join(", ", dependent.Select(static i => i + 1)) + " depends on the earlier vectors, so it adds nothing. Remove it and try again.", operation);
        return SymbolicResult.Evaluated(Ex.Fn("vector", orthogonal.Select(ToNode).ToArray()), operation);
    }

    private static SymbolicResult EvaluateIndependence(ImmutableArray<ExpressionNode> args, string operation, ExpressionNode original)
    {
        if (!TryVectors(args, operation, out var vectors, out var failure)) return failure!;
        return SymbolicResult.Evaluated(new SymbolExpression(VectorSpaces.AreIndependent(vectors) ? "independent" : "dependent"), operation);
    }

    private static SymbolicResult EvaluateBasis(ImmutableArray<ExpressionNode> args, string operation, ExpressionNode original)
    {
        if (!TryVectors(args, operation, out var vectors, out var failure)) return failure!;
        var indices = VectorSpaces.BasisIndices(vectors);
        return indices.IsDefaultOrEmpty
            ? SymbolicResult.Failed("Every vector is zero, so the span has no basis.", operation)
            : SymbolicResult.Evaluated(Ex.Fn("vector", indices.Select(i => ToNode(vectors[i])).ToArray()), operation);
    }

    private static SymbolicResult EvaluateSpan(ImmutableArray<ExpressionNode> args, string operation, ExpressionNode original)
    {
        if (!TryVectors(args, operation, out var vectors, out var failure)) return failure!;
        var result = VectorSpaces.SpanCoefficients(vectors.Skip(1).ToList(), vectors[0]);
        return result.IsOk && !result.Value.IsDefault
            ? SymbolicResult.Evaluated(Ex.Fn("vector", result.Value.Select(static c => Ex.Rat(c)).ToArray()), operation)
            : SymbolicResult.Failed(result.Diagnostic ?? "The target is not in the span.", operation);
    }

    private static SymbolicResult EvaluateCoordinates(ImmutableArray<ExpressionNode> args, string operation, ExpressionNode original)
    {
        if (!TryVectors(args, operation, out var vectors, out var failure)) return failure!;
        var result = VectorSpaces.CoordinatesIn(vectors.Skip(1).ToList(), vectors[0]);
        return result.IsOk && result.Value is { } coordinates
            ? SymbolicResult.Evaluated(ToNode(coordinates), operation)
            : SymbolicResult.Failed(result.Diagnostic ?? "The vector has no coordinates in that basis.", operation);
    }

    private static SymbolicResult EvaluateOrthogonal(ImmutableArray<ExpressionNode> args, string operation, ExpressionNode original)
    {
        if (!TryVectors(args, operation, out var vectors, out var failure)) return failure!;
        return SymbolicResult.Evaluated(new SymbolExpression(VectorSpaces.AreOrthogonal(vectors[0], vectors[1]) ? "orthogonal" : "not-orthogonal"), operation);
    }
}
