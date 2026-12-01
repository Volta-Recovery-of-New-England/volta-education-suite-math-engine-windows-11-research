using System.Collections.Immutable;
using System.Globalization;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Multivariable;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.LinearAlgebra;

/// <summary>
/// Calculator calls for exact canonical forms: <c>jordan</c>, <c>jordanp</c>, <c>ratform</c>, <c>invfactors</c> and <c>similar</c>. Every one of them needs
/// rational entries. A matrix of other real constants is refused, because rounding can change the block structure; a refusal starts with its code.
/// </summary>
internal static class CanonicalFormOperations
{
    internal const string JordanOperation = "matrix-jordan-form";
    internal const string JordanTransformationOperation = "matrix-jordan-transformation";
    internal const string RationalFormOperation = "matrix-rational-canonical-form";
    internal const string InvariantFactorsOperation = "matrix-invariant-factors";
    internal const string SimilarityOperation = "matrix-similarity";

    internal static ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =>
    [
        (JordanOperation, "Jordan canonical form J of a square rational matrix, with each eigenvalue's blocks and rank sequence", (e, _) => LinearAlgebraOperations.Run(e, "jordan", JordanOperation, 1, args => Jordan(args[0], transformation: false))),
        (JordanTransformationOperation, "Transformation P with A = P J P⁻¹ for a square rational matrix whose eigenvalues are all rational", (e, _) => LinearAlgebraOperations.Run(e, "jordanp", JordanTransformationOperation, 1, args => Jordan(args[0], transformation: true))),
        (RationalFormOperation, "Rational canonical (Frobenius) form of a square rational matrix, the companion matrices of its invariant factors", (e, _) => LinearAlgebraOperations.Run(e, "ratform", RationalFormOperation, 1, args => RationalForm(args[0]))),
        (InvariantFactorsOperation, "Invariant factors of a square rational matrix as polynomials in a named variable, each dividing the next", (e, _) => LinearAlgebraOperations.Run(e, "invfactors", InvariantFactorsOperation, 2, args => InvariantFactors(args[0], args[1]))),
        (SimilarityOperation, "Whether two square rational matrices are similar over ℚ, decided by their invariant factors", (e, _) => LinearAlgebraOperations.Run(e, "similar", SimilarityOperation, 2, args => Similar(args[0], args[1]))),
    ];

    private const string SymbolicEntries = "This operation is exact and needs every matrix entry to be a rational number; symbolic entries are not supported here.";

    /// <summary>
    /// Reads a rational matrix. A matrix of real constants that are not all rational is refused with the floating-point code, since the canonical forms
    /// are discontinuous in the entries.
    /// </summary>
    private static SymbolicResult Exact(ExpressionNode node, string operation, Func<ExactMatrix, SymbolicResult> body)
    {
        if (node is not MatrixExpression m) return SymbolicResult.Failed("Each matrix argument must be a matrix object.", operation);
        var source = ExpressionMatrix.FromRows(Enumerable.Range(0, m.Rows).Select(r => Enumerable.Range(0, m.Columns).Select(c => m[r, c])));
        if (!LinearAlgebraOperations.NumericalArgument && LinearAlgebraProvider.TryExact(source, out var exact))
        {
            try
            {
                return body(exact);
            }
            catch (Exception exception) when (exception is ArgumentException or InvalidOperationException or OverflowException)
            {
                return SymbolicResult.Failed(exception.Message, operation);
            }
        }
        if (LinearAlgebraOperations.TryConstants(source, out var values))
        {
            var refusal = CanonicalForms.JordanOfNumerical(DenseMatrix.FromRows(values));
            return SymbolicResult.Failed(refusal.Message.StartsWith(refusal.Refusal!, StringComparison.Ordinal) ? refusal.Message : $"{refusal.Refusal}: {refusal.Message}", operation);
        }
        return SymbolicResult.Failed(SymbolicEntries, operation);
    }

    private static SymbolicResult Refused(string? code, string message, string operation, List<string>? notes = null)
    {
        var text = code is null || message.StartsWith(code, StringComparison.Ordinal) ? message : $"{code}: {message}";
        var failed = SymbolicResult.Failed(text, operation);
        return notes is { Count: > 0 } ? failed with { Notes = notes } : failed;
    }

    private static ExpressionNode MatrixNode(ExactMatrix m) =>
        new MatrixExpression(m.Rows, m.Columns, [.. m.ToArrays().SelectMany(static r => r.Select(static v => Ex.Rat(v)))]);

    /// <summary>A polynomial given from the constant term up, highest degree first, with a negative coefficient written as a subtraction.</summary>
    private static ExpressionNode PolynomialNode(IReadOnlyList<Rational> coefficients, string variable)
    {
        ExpressionNode? sum = null;
        for (var k = coefficients.Count - 1; k >= 0; k--)
        {
            var coefficient = coefficients[k];
            if (coefficient == Rational.Zero) continue;
            var negative = coefficient < Rational.Zero;
            var magnitude = negative ? -coefficient : coefficient;
            var power = k == 0 ? null : k == 1 ? Ex.Sym(variable) : Ex.Pow(Ex.Sym(variable), k);
            var term = power is null ? Ex.Rat(magnitude) : magnitude == Rational.One ? power : Ex.Mul(Ex.Rat(magnitude), power);
            sum = sum is null ? (negative ? Ex.Neg(term) : term) : negative ? Ex.Sub(sum, term) : Ex.Add(sum, term);
        }
        return sum ?? Ex.Int(0);
    }

    private static string Join(IEnumerable<int> values) => string.Join(", ", values.Select(static v => v.ToString(CultureInfo.InvariantCulture)));

    // ---- Jordan form ---------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult Jordan(ExpressionNode node, bool transformation)
    {
        var operation = transformation ? JordanTransformationOperation : JordanOperation;
        return Exact(node, operation, a =>
        {
            var form = CanonicalForms.Jordan(a);
            if (form.IsRefused) return Refused(form.Refusal, form.Message, operation);
            if (form.Status == CanonicalFormStatus.Unverified) return Refused(null, "No Jordan form is reported because an exact check failed. " + form.Message, operation);

            var notes = new List<string>
            {
                $"Characteristic polynomial: {CanonicalForms.FormatPolynomial(form.CharacteristicPolynomial)}.",
                $"Minimal polynomial: {CanonicalForms.FormatPolynomial(form.MinimalPolynomial)}"
                    + (form.MinimalPolynomialVerified ? "; m(A) = 0 and no proper divisor of the same shape annihilates A, checked exactly." : "."),
            };
            foreach (var group in form.Groups)
            {
                var root = group.Eigenvalue is { } lambda
                    ? $"Eigenvalue {lambda}"
                    : $"Each root of {CanonicalForms.FormatPolynomial(group.Factor)}" + (group.IrreducibilityVerified ? "" : " (not proved irreducible over ℚ)");
                var factor = group.Eigenvalue is { } value ? $"A − ({value})I" : $"p(A) with p = {CanonicalForms.FormatPolynomial(group.Factor)}";
                notes.Add($"{root}: blocks of size {Join(group.BlockSizes)}; algebraic multiplicity {group.AlgebraicMultiplicity}, geometric multiplicity {group.GeometricMultiplicity}. "
                    + $"Ranks of the powers of {factor}: {Join(group.RankSequence)}.");
            }
            notes.Add("Block order: rational eigenvalues ascending, then factors of higher degree; blocks of one eigenvalue in decreasing size, with 1 on the superdiagonal.");

            if (form.J is null)
                return Refused(form.Refusal, form.Message, operation, notes);
            if (form.TransformationVerified) notes.Add("A·P = P·J and det P ≠ 0 were checked exactly. P is not unique; J is.");
            if (!string.IsNullOrWhiteSpace(form.Message)) notes.Add(form.Message);
            var answer = transformation ? form.P! : form.J;
            return ApproximationOperations.Report(operation, MatrixNode(answer), ApproximationStatus.Exact, notes);
        });
    }

    // ---- rational canonical form ---------------------------------------------------------------------------------------------------------

    private static SymbolicResult RationalForm(ExpressionNode node) => Exact(node, RationalFormOperation, a =>
    {
        var form = CanonicalForms.Frobenius(a);
        if (form.IsRefused) return Refused(form.Refusal, form.Message, RationalFormOperation);
        if (form.Status != CanonicalFormStatus.Exact || form.C is null)
            return Refused(null, "No rational canonical form is reported because an exact check failed. " + form.Message, RationalFormOperation);
        var notes = new List<string>
        {
            $"Invariant factors: {form.SimilarityKey}.",
            "Elementary divisors: " + string.Join(", ", form.ElementaryDivisors.Select(static d => d.Exponent == 1
                ? CanonicalForms.FormatPolynomial(d.Factor)
                : $"({CanonicalForms.FormatPolynomial(d.Factor)})^{d.Exponent.ToString(CultureInfo.InvariantCulture)}"))
                + (form.ElementaryDivisorsVerified ? "." : "; at least one factor was not proved irreducible over ℚ, so these may split further."),
            CanonicalForms.CompanionConvention,
        };
        if (form.TransformationVerified) notes.Add("A·P = P·C and det P ≠ 0 were checked exactly.");
        if (!string.IsNullOrWhiteSpace(form.Message)) notes.Add(form.Message);
        return ApproximationOperations.Report(RationalFormOperation, MatrixNode(form.C), ApproximationStatus.Exact, notes);
    });

    private static SymbolicResult InvariantFactors(ExpressionNode node, ExpressionNode variable)
    {
        if (variable is not SymbolExpression symbol) return SymbolicResult.Failed("The second argument must be a variable name.", InvariantFactorsOperation);
        return Exact(node, InvariantFactorsOperation, a =>
        {
            var form = CanonicalForms.Frobenius(a);
            if (form.IsRefused) return Refused(form.Refusal, form.Message, InvariantFactorsOperation);
            if (form.Status != CanonicalFormStatus.Exact)
                return Refused(null, "No invariant factors are reported because an exact check failed. " + form.Message, InvariantFactorsOperation);
            var notes = new List<string>
            {
                "Each invariant factor divides the next, the last is the minimal polynomial, and their product is the characteristic polynomial; all three were checked exactly.",
                "Two rational matrices are similar over ℚ exactly when they have the same invariant factors.",
            };
            var answer = Ex.Fn("vector", [.. form.InvariantFactors.Select(f => PolynomialNode(f, symbol.Name))]);
            return ApproximationOperations.Report(InvariantFactorsOperation, answer, ApproximationStatus.Exact, notes);
        });
    }

    private static SymbolicResult Similar(ExpressionNode left, ExpressionNode right) => Exact(left, SimilarityOperation, a => Exact(right, SimilarityOperation, b =>
    {
        var decision = CanonicalForms.AreSimilar(a, b);
        if (decision.Similar is not { } similar) return Refused(decision.Refusal, decision.Message, SimilarityOperation);
        var notes = new List<string>
        {
            $"Invariant factors of A: {(decision.KeyA.Length == 0 ? "none" : decision.KeyA)}.",
            $"Invariant factors of B: {(decision.KeyB.Length == 0 ? "none" : decision.KeyB)}.",
            decision.Message,
        };
        if (decision.Transformation is { } s)
            notes.Add("S = " + string.Join("; ", s.ToArrays().Select(static row => "[" + string.Join(", ", row.Select(static v => v.ToString())) + "]")) + ".");
        return ApproximationOperations.Report(SimilarityOperation, LiteralExpression.Boolean(similar), ApproximationStatus.Exact, notes);
    }));
}
