using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Symbolics;

internal enum SumOfSquaresVerdict
{
    /// <summary>p = zᵀQz exactly and Q is positive semidefinite, so p ≥ 0 everywhere.</summary>
    Nonnegative,
    /// <summary>As <see cref="Nonnegative"/>, and Q is positive definite with every degree-one monomial in z, so p &gt; 0 away from the origin.</summary>
    PositiveAwayFromOrigin,
    /// <summary>The certificate is malformed or does not hold. Nothing is concluded about p.</summary>
    Rejected,
}

internal sealed record SumOfSquaresCheck(SumOfSquaresVerdict Verdict, string Detail);

/// <summary>
/// Exact verification of a supplied sum-of-squares certificate: a monomial vector z and a symmetric rational Gram matrix Q with p = zᵀQz. The identity is
/// checked coefficient by coefficient in exact arithmetic and Q's definiteness is decided exactly from its characteristic polynomial, so an accepted certificate
/// is a proof. Finding a certificate is a semidefinite program and is not done here; a rejected certificate says nothing about whether p is nonnegative.
/// </summary>
internal static class SumOfSquaresCertificate
{
    internal static SumOfSquaresCheck Verify(SparsePolynomial p, IReadOnlyList<PolynomialMonomial> basis, ExactMatrix gram, IReadOnlyList<string> variables)
    {
        var n = basis.Count;
        if (n == 0) return new(SumOfSquaresVerdict.Rejected, "the monomial vector is empty");
        if (gram.Rows != n || gram.Columns != n) return new(SumOfSquaresVerdict.Rejected, $"the Gram matrix is {gram.Rows}×{gram.Columns}, not {n}×{n}");
        if (basis.Distinct().Count() != n) return new(SumOfSquaresVerdict.Rejected, "the monomial vector repeats a monomial");
        if (!gram.IsSymmetric()) return new(SumOfSquaresVerdict.Rejected, "the Gram matrix is not symmetric");

        var expanded = SparsePolynomial.Zero;
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
                if (gram[i, j] != Rational.Zero)
                    expanded = expanded.Add(SparsePolynomial.FromTerm(basis[i].Multiply(basis[j]), gram[i, j]));
        var difference = p.Subtract(expanded);
        if (!difference.IsZero)
            return new(SumOfSquaresVerdict.Rejected, $"p − zᵀQz = {difference.ToExpression().CanonicalForm} is not zero");

        var definiteness = DenseSpectral.ClassifyExact(gram);
        if (definiteness is not (Definiteness.PositiveDefinite or Definiteness.PositiveSemidefinite))
            return new(SumOfSquaresVerdict.Rejected, $"the Gram matrix is {definiteness}, not positive semidefinite");

        var linear = variables.All(v => basis.Any(m => m.Exponents.Count == 1 && m.Exponents.TryGetValue(v, out var power) && power == 1));
        if (definiteness == Definiteness.PositiveDefinite && linear)
            return new(SumOfSquaresVerdict.PositiveAwayFromOrigin, "p = zᵀQz exactly with Q positive definite and every variable in z, so p > 0 for x ≠ 0");
        return new(SumOfSquaresVerdict.Nonnegative, "p = zᵀQz exactly with Q positive semidefinite, so p ≥ 0");
    }
}
