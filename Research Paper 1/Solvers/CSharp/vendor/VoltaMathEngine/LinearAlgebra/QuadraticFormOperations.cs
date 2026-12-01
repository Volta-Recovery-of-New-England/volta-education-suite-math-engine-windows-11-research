using System.Collections.Immutable;
using System.Globalization;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.LinearAlgebra;

/// <summary>
/// Calculator calls for symmetric bilinear and quadratic forms: inertia(S) and congruence(S, P) or congruence(S, D). A rational matrix takes the exact route
/// (Lagrange's method, checked by Sturm counting); a matrix of other real constants takes Bunch–Kaufman LDLᵀ with a stated tolerance.
/// </summary>
internal static class QuadraticFormOperations
{
    internal const string InertiaOperation = "quadratic-form-inertia";
    internal const string CongruenceOperation = "quadratic-form-congruence";

    internal static ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =>
    [
        (InertiaOperation, "Inertia (n₊, n₋, n₀), signature n₊ − n₋ and rank of a symmetric matrix, exactly over ℚ or numerically with a tolerance", (e, _) => Inertia(e)),
        (CongruenceOperation, "Congruence diagonalization PᵀSP = D of a symmetric rational matrix by Lagrange's method: congruence(S, P) or congruence(S, D)", (e, _) => Congruence(e)),
    ];

    // inertia(S) or inertia(S, field) with field R (the default), Q or F2.
    private static SymbolicResult Inertia(ExpressionNode expression)
    {
        if (expression is not FunctionExpression { Name: "inertia" } call || call.Arguments.Length is < 1 or > 2)
            return SymbolicResult.Failed($"The {InertiaOperation} operation expects inertia with 1 or 2 arguments.", InertiaOperation);
        if (call.Arguments.Length == 2 && FieldRefusal(call.Arguments[1], InertiaOperation) is { } refused) return refused;
        return LinearAlgebraOperations.MatrixArg(call.Arguments[0], InertiaOperation, matrix =>
        {
            if (!matrix.IsSquare) return SymbolicResult.Failed("A quadratic form needs a square matrix.", InertiaOperation);
            if (LinearAlgebraProvider.TryExact(matrix, out var exact)) return ExactInertia(exact);
            if (!LinearAlgebraOperations.TryConstants(matrix, out var values))
                return SymbolicResult.Failed("The inertia needs every entry to be a real constant; symbolic entries have no sign to decide.", InertiaOperation);
            return NumericalInertiaResult(DenseMatrix.FromRows(values));
        });
    }

    private static SymbolicResult? FieldRefusal(ExpressionNode field, string operation) => field switch
    {
        SymbolExpression { Name: "R" } => null,
        SymbolExpression { Name: "Q" } => SymbolicResult.Failed(
            $"{QuadraticForms.ClassificationOverRationals}: classifying forms up to equivalence over ℚ (Hasse–Minkowski) is out of scope; over ℝ the inertia classifies the form.", operation),
        SymbolExpression { Name: "F2" } or LiteralExpression { Value: "2" } => SymbolicResult.Failed(
            $"{QuadraticForms.CharacteristicTwo}: in characteristic 2 a symmetric form cannot be diagonalized by completing squares, so Lagrange's method does not apply.", operation),
        _ => SymbolicResult.Failed("The field is R (the real numbers, the default), Q, or F2.", operation),
    };

    private static SymbolicResult ExactInertia(ExactMatrix s)
    {
        if (!s.IsSymmetric()) return SymbolicResult.Failed("A quadratic form needs a symmetric matrix; S is not equal to its transpose.", InertiaOperation);
        var diagonal = QuadraticForms.Diagonalize(s)!;
        var check = QuadraticForms.Apply(s, diagonal.P);
        var sturm = QuadraticForms.SturmInertia(s)!.Value;
        var inertia = diagonal.Inertia;
        var notes = new List<string>
        {
            "Route: exact. Lagrange's method over ℚ gives PᵀSP = D with P invertible, and the signs of D give the inertia.",
            $"D = diag({string.Join(", ", diagonal.D.Select(static d => d.ToString()))}), in the order of the pivoting rule.",
            check.Equals(ExactMatrix.FromRows(Diagonal(diagonal.D))) ? "PᵀSP = D holds exactly." : "PᵀSP = D does not hold exactly.",
            $"Sturm counting of the real roots of the characteristic polynomial, with multiplicity, gives {sturm}.",
            $"Signature {inertia.Signature} ({QuadraticForms.SignatureConvention}), rank {inertia.Rank}, {Words(inertia.Definiteness)}.",
        };
        if (!check.Equals(ExactMatrix.FromRows(Diagonal(diagonal.D))) || sturm != inertia)
            return SymbolicResult.Failed($"The exact inertia {inertia} and the Sturm count {sturm} disagree, so neither is reported.", InertiaOperation) with { Notes = notes };
        return SymbolicResult.Evaluated(Triple(inertia), InertiaOperation) with { Notes = notes, Rules = ["quadratic-form-inertia-exact-lagrange"] };
    }

    private static SymbolicResult NumericalInertiaResult(DenseMatrix s)
    {
        if (QuadraticForms.Numerical(s) is not { } result)
            return SymbolicResult.Failed("A quadratic form needs a symmetric matrix; S is not symmetric to the tolerance.", InertiaOperation);
        var inertia = result.Inertia;
        var notes = new List<string>
        {
            $"Route: numerical. Bunch–Kaufman LDLᵀ in floating point; a pivot is counted as zero when its size is at most {Number(result.Threshold)} ({result.Tolerance}, scaled by the largest entry).",
            $"Pivots: {string.Join(", ", result.Pivots.Select(Number))}.",
            $"Signature {inertia.Signature} ({QuadraticForms.SignatureConvention}), rank {inertia.Rank}, {Words(inertia.Definiteness)}.",
        };
        if (!result.IsConditional)
            return SymbolicResult.Evaluated(Triple(inertia), InertiaOperation) with { Notes = notes, Rules = ["quadratic-form-inertia-numerical-bunch-kaufman"] };
        notes.Insert(0, $"Conditional: {result.WithinTolerance} pivot{(result.WithinTolerance == 1 ? " is" : "s are")} nonzero but within the tolerance of zero, so the count of zeros, and the classification, depend on the tolerance. Exact entries would decide it.");
        return SymbolicResult.Conditional(Triple(inertia), new Dictionary<string, string> { ["tolerance"] = Number(result.Threshold) }, InertiaOperation) with { Notes = notes };
    }

    // congruence(S, P) or congruence(S, D)
    private static SymbolicResult Congruence(ExpressionNode expression)
    {
        if (expression is not FunctionExpression { Name: "congruence", Arguments.Length: 2 } call)
            return SymbolicResult.Failed($"The {CongruenceOperation} operation expects congruence with 2 arguments.", CongruenceOperation);
        if (call.Arguments[1] is not SymbolExpression { Name: "P" or "D" } factor)
            return SymbolicResult.Failed("The second argument names the factor wanted: P or D.", CongruenceOperation);
        return LinearAlgebraOperations.MatrixArg(call.Arguments[0], CongruenceOperation, matrix =>
        {
            if (!LinearAlgebraProvider.TryExact(matrix, out var exact))
                return SymbolicResult.Failed("The congruence is exact and needs every entry to be a rational number; for real constants, inertia gives the numerical classification.", CongruenceOperation);
            if (QuadraticForms.Diagonalize(exact) is not { } diagonal)
                return SymbolicResult.Failed("A quadratic form needs a square symmetric matrix.", CongruenceOperation);
            var holds = QuadraticForms.Apply(exact, diagonal.P).Equals(ExactMatrix.FromRows(Diagonal(diagonal.D)));
            if (!holds) return SymbolicResult.Failed("PᵀSP = D did not hold exactly, so the congruence is not reported.", CongruenceOperation);
            var notes = new List<string>
            {
                "Congruence is S ↦ PᵀSP, not similarity; P is invertible but not orthogonal, so D holds signs, not eigenvalues.",
                "PᵀSP = D was checked exactly.",
                $"Inertia {diagonal.Inertia}, signature {diagonal.Inertia.Signature} ({QuadraticForms.SignatureConvention}).",
            };
            ExpressionNode answer = factor.Name == "P"
                ? new MatrixExpression(diagonal.P.Rows, diagonal.P.Columns, [.. diagonal.P.ToArrays().SelectMany(static r => r.Select(static v => Ex.Rat(v)))])
                : Ex.Fn("vector", diagonal.D.Select(static d => Ex.Rat(d)).ToArray());
            return SymbolicResult.Evaluated(answer, CongruenceOperation) with { Notes = notes, Rules = ["quadratic-form-congruence-lagrange"] };
        });
    }

    private static Rational[][] Diagonal(Rational[] d) =>
        [.. Enumerable.Range(0, d.Length).Select(i => Enumerable.Range(0, d.Length).Select(j => i == j ? d[i] : Rational.Zero).ToArray())];

    private static ExpressionNode Triple(Inertia inertia) => Ex.Fn("vector", Ex.Int(inertia.Positive), Ex.Int(inertia.Negative), Ex.Int(inertia.Zero));

    internal static string Words(Definiteness definiteness) => definiteness switch
    {
        Definiteness.PositiveDefinite => "positive definite",
        Definiteness.NegativeDefinite => "negative definite",
        Definiteness.PositiveSemidefinite => "positive semidefinite",
        Definiteness.NegativeSemidefinite => "negative semidefinite",
        Definiteness.Indefinite => "indefinite",
        _ => "empty",
    };

    private static string Number(double value) => value.ToString("G6", CultureInfo.InvariantCulture);
}
