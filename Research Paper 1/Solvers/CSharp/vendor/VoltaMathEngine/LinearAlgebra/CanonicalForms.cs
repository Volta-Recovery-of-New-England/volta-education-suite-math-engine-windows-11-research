using System.Collections.Immutable;
using System.Globalization;
using System.Numerics;
using System.Text;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.NumericalMethods.Approximation;

namespace VoltaMathEngine.LinearAlgebra;

/// <summary>Codes for canonical form requests this module refuses. Each refusal message starts with its code followed by ": ".</summary>
public static class CanonicalFormCodes
{
    /// <summary>The Jordan transformation P needs arithmetic in the splitting field of an irreducible factor of degree two or more, and that provider is not registered.</summary>
    public const string JordanExtensionProviderMissing = "unsupported:jordan-extension-provider-missing";

    /// <summary>The Jordan form of a floating-point matrix is refused: the block structure is not stable under rounding.</summary>
    public const string JordanNumericalInput = "unsupported:jordan-numerical-input";

    /// <summary>The rational canonical form over a finite field or an algebraic extension needs field arithmetic whose provider is not registered.</summary>
    public const string RationalFormFieldProviderMissing = "unsupported:rational-form-field-provider-missing";

    /// <summary>The rational canonical form was asked over a coefficient ring that is not a field, such as the integers.</summary>
    public const string RationalFormNonField = "unsupported:rational-form-non-field";

    /// <summary>A matrix above <see cref="CanonicalForms.MaximumDimension"/>.</summary>
    public const string SizeLimit = ApproximationCodes.SizeLimit;

    /// <summary>A malformed request, such as a matrix that is not square.</summary>
    public const string InvalidArgument = ApproximationCodes.InvalidArgument;
}

/// <summary>How far a canonical form result goes and how far it can be trusted.</summary>
public enum CanonicalFormStatus
{
    /// <summary>The form and its transformation were computed in exact rational arithmetic, and A·P = P·(form) and det P ≠ 0 were checked exactly.</summary>
    Exact,
    /// <summary>The form is exact and checked, but the transformation was refused because it needs a field provider that is not registered.</summary>
    TransformationRefused,
    /// <summary>An exact check failed. Nothing in the result may be relied on.</summary>
    Unverified,
    /// <summary>The matrix is larger than <see cref="CanonicalForms.MaximumDimension"/>.</summary>
    ResourceLimited,
    /// <summary>The request was refused; the refusal code says why.</summary>
    Refused,
}

/// <summary>The coefficient domain a rational canonical form is asked over. Only the rationals are supported.</summary>
public enum CoefficientDomain
{
    /// <summary>The field of rational numbers. Supported.</summary>
    Rationals,
    /// <summary>The ring of integers. It is not a field, so the rational canonical form is refused.</summary>
    Integers,
    /// <summary>A finite field GF(p^k). Refused: its arithmetic provider is not registered.</summary>
    FiniteField,
    /// <summary>An algebraic extension of the rationals. Refused: its arithmetic provider is not registered.</summary>
    AlgebraicExtension,
}

/// <summary>
/// The Jordan blocks that belong to one monic factor of the characteristic polynomial. For a linear factor x − λ the blocks are those of the rational
/// eigenvalue λ. For a factor of degree d ≥ 2, every one of its d roots has exactly these blocks. Multiplicities and block sizes are per root.
/// </summary>
/// <param name="Factor">The monic factor, coefficients from the constant term up.</param>
/// <param name="Eigenvalue">The rational eigenvalue when the factor is linear, otherwise null.</param>
/// <param name="IrreducibilityVerified">True when the factor was shown to be irreducible over the rationals. The block structure holds for every root either way.</param>
/// <param name="BlockSizes">The block sizes of each root, in decreasing order.</param>
/// <param name="AlgebraicMultiplicity">The multiplicity of each root in the characteristic polynomial.</param>
/// <param name="GeometricMultiplicity">The dimension of the eigenspace of each root, which is the number of blocks.</param>
/// <param name="RankSequence">rank(Factor(A)^k) for k = 0 up to the largest block size.</param>
public sealed record JordanBlockGroup(
    ImmutableArray<Rational> Factor,
    Rational? Eigenvalue,
    bool IrreducibilityVerified,
    ImmutableArray<int> BlockSizes,
    int AlgebraicMultiplicity,
    int GeometricMultiplicity,
    ImmutableArray<int> RankSequence)
{
    /// <summary>The degree of the factor, which is the number of roots that share these blocks.</summary>
    public int Degree => Factor.Length - 1;
}

/// <summary>
/// The Jordan canonical form A = P·J·P⁻¹ of an exact square matrix. J is described by <see cref="Groups"/> in the order of its diagonal. When every
/// eigenvalue is rational, J, P and P⁻¹ are rational matrices. When a factor of degree two or more is present, J is still exact as a block structure
/// over the roots of that factor, and P is refused.
/// </summary>
/// <param name="Status">Exact when J and P are exact and checked; TransformationRefused when J is exact and P is refused.</param>
/// <param name="Refusal">The refusal code, or null.</param>
/// <param name="Message">What was computed, what was checked, and why anything was refused.</param>
/// <param name="Dimension">The size n of the matrix.</param>
/// <param name="CharacteristicPolynomial">det(xI − A), coefficients from the constant term up.</param>
/// <param name="MinimalPolynomial">The product of each factor raised to its largest block size.</param>
/// <param name="Groups">The block groups in the order of J.</param>
/// <param name="Field">The field J and P live in: "Q" when every eigenvalue is rational, otherwise the splitting field over Q of the listed factors.</param>
/// <param name="J">The Jordan matrix when every eigenvalue is rational, otherwise null.</param>
/// <param name="P">The transformation with A·P = P·J when every eigenvalue is rational, otherwise null.</param>
/// <param name="PInverse">The inverse of P, or null.</param>
/// <param name="MinimalPolynomialVerified">True when m(A) = 0 and dropping one power of any factor leaves a nonzero matrix, both checked exactly.</param>
/// <param name="TransformationVerified">True when A·P = P·J and det P ≠ 0 were checked exactly.</param>
public sealed record JordanForm(
    CanonicalFormStatus Status,
    string? Refusal,
    string Message,
    int Dimension,
    ImmutableArray<Rational> CharacteristicPolynomial,
    ImmutableArray<Rational> MinimalPolynomial,
    ImmutableArray<JordanBlockGroup> Groups,
    string Field,
    ExactMatrix? J,
    ExactMatrix? P,
    ExactMatrix? PInverse,
    bool MinimalPolynomialVerified,
    bool TransformationVerified)
{
    /// <summary>
    /// True when there is no form at all: the request was refused or resource-limited. A result whose transformation alone was refused carries a refusal
    /// code but is not refused, because its block structure is exact.
    /// </summary>
    public bool IsRefused => Status is CanonicalFormStatus.Refused or CanonicalFormStatus.ResourceLimited;
}

/// <summary>One elementary divisor Factor^Exponent of a matrix over the rationals.</summary>
/// <param name="Factor">The monic factor, coefficients from the constant term up.</param>
/// <param name="Exponent">The power of the factor.</param>
/// <param name="Polynomial">Factor^Exponent, coefficients from the constant term up.</param>
/// <param name="IrreducibilityVerified">True when the factor was shown to be irreducible over the rationals.</param>
public sealed record ElementaryDivisor(ImmutableArray<Rational> Factor, int Exponent, ImmutableArray<Rational> Polynomial, bool IrreducibilityVerified);

/// <summary>
/// The rational canonical (Frobenius) form A = P·C·P⁻¹ over the rationals, and the primary rational canonical form built from the elementary divisors.
/// </summary>
/// <param name="Status">Exact when C and P were computed and checked; otherwise the reason there is no form.</param>
/// <param name="Refusal">The refusal code, or null.</param>
/// <param name="Message">What was computed and checked.</param>
/// <param name="Dimension">The size n of the matrix.</param>
/// <param name="Domain">The coefficient domain asked for.</param>
/// <param name="InvariantFactors">The monic invariant factors f₁ | f₂ | … | f_k, coefficients from the constant term up. f_k is the minimal polynomial.</param>
/// <param name="CharacteristicPolynomial">det(xI − A), which equals the product of the invariant factors.</param>
/// <param name="MinimalPolynomial">The last invariant factor.</param>
/// <param name="C">The block diagonal matrix of the companion matrices of the invariant factors, in the convention <see cref="CanonicalForms.CompanionConvention"/>.</param>
/// <param name="P">The transformation with A·P = P·C.</param>
/// <param name="ElementaryDivisors">The prime power factors of the invariant factors, grouped by factor in the eigenvalue order of the Jordan form, exponents decreasing.</param>
/// <param name="ElementaryDivisorsVerified">True when every factor of the elementary divisors was shown to be irreducible over the rationals.</param>
/// <param name="PrimaryForm">The block diagonal matrix of the companion matrices of the elementary divisors.</param>
/// <param name="PrimaryTransformation">The transformation with A·Q = Q·PrimaryForm.</param>
/// <param name="TransformationVerified">True when A·P = P·C and det P ≠ 0 were checked exactly.</param>
/// <param name="PrimaryTransformationVerified">True when A·Q = Q·PrimaryForm and det Q ≠ 0 were checked exactly.</param>
/// <param name="SimilarityKey">The invariant factors written as text. Two rational matrices are similar over Q exactly when their keys are equal.</param>
public sealed record RationalCanonicalForm(
    CanonicalFormStatus Status,
    string? Refusal,
    string Message,
    int Dimension,
    CoefficientDomain Domain,
    ImmutableArray<ImmutableArray<Rational>> InvariantFactors,
    ImmutableArray<Rational> CharacteristicPolynomial,
    ImmutableArray<Rational> MinimalPolynomial,
    ExactMatrix? C,
    ExactMatrix? P,
    ImmutableArray<ElementaryDivisor> ElementaryDivisors,
    bool ElementaryDivisorsVerified,
    ExactMatrix? PrimaryForm,
    ExactMatrix? PrimaryTransformation,
    bool TransformationVerified,
    bool PrimaryTransformationVerified,
    string SimilarityKey)
{
    public bool IsRefused => Refusal is not null;
}

/// <summary>
/// The decision whether two rational matrices are similar over Q, with both lists of invariant factors as evidence. When they are similar,
/// <see cref="Transformation"/> is an invertible S with A·S = S·B, checked exactly.
/// </summary>
public sealed record SimilarityDecision(
    CanonicalFormStatus Status,
    string? Refusal,
    bool? Similar,
    string Message,
    ImmutableArray<ImmutableArray<Rational>> InvariantFactorsA,
    ImmutableArray<ImmutableArray<Rational>> InvariantFactorsB,
    string KeyA,
    string KeyB,
    ExactMatrix? Transformation);

/// <summary>
/// Exact canonical forms of square matrices over the rationals: the Jordan form and the rational canonical (Frobenius) form.
/// <para>
/// The invariant factors come from a cyclic decomposition. A vector whose local minimal polynomial is the minimal polynomial of the current invariant
/// subspace W is built by merging the local minimal polynomials of a basis of W. Its cyclic subspace Z has an invariant complement in W: with a functional
/// y that vanishes on v, Av, …, A^(d−2)v and is 1 on A^(d−1)v, the complement is the part of W where y, yA, …, yA^(d−1) all vanish. Repeating on the
/// complement gives the invariant factors in decreasing divisibility order. The product of the invariant factors is checked against the characteristic
/// polynomial, the divisibility chain is checked, and A·P = P·C with det P ≠ 0 is checked exactly.
/// </para>
/// <para>
/// The Jordan block structure of each factor p of degree d comes from the ranks r_k = rank(p(A)^k): each root of p has (r_(k−1) − r_k)/d blocks of size at
/// least k. Factors are split by the exponents they carry in the invariant factors, so every root of a reported factor has the same blocks even when the
/// factor was not proved irreducible. The rank structure is cross-checked against those exponents.
/// </para>
/// <para>
/// Eigenvalue order: rational eigenvalues ascend; factors of degree two or more follow, ordered by degree and then by their coefficients compared from the
/// constant term up. Within an eigenvalue, blocks are in decreasing size. A Jordan block has the eigenvalue on the diagonal and 1 on the superdiagonal.
/// The transformation P is not unique; only J is canonical, up to the block order fixed here. The order of the conjugate roots of an irrational factor
/// is not canonical over Q.
/// </para>
/// <para>
/// An ExactMatrix always has at least one row and one column, so an empty 0×0 matrix cannot reach this module; it is refused when the matrix is constructed.
/// </para>
/// </summary>
public static class CanonicalForms
{
    /// <summary>The largest dimension accepted. Exact rank sequences and cyclic decompositions above it are refused as resource-limited.</summary>
    public const int MaximumDimension = 12;

    /// <summary>The companion matrix convention used for both canonical forms.</summary>
    public const string CompanionConvention =
        "The companion matrix of the monic x^d + c_(d-1) x^(d-1) + ... + c_0 has ones on the subdiagonal and -c_0, ..., -c_(d-1) down the last column. "
        + "It is the matrix of A on the basis v, Av, ..., A^(d-1)v of a cyclic subspace.";

    private const long RootSearchBound = 1_000_000_000_000;
    private const int RootCandidateLimit = 200_000;
    private const long EigenvalueScanLimit = 200_000;

    // ---- public entries ---------------------------------------------------------------------------------------------------------------------------

    /// <summary>The Jordan canonical form of an exact square matrix.</summary>
    public static JordanForm Jordan(ExactMatrix a)
    {
        ArgumentNullException.ThrowIfNull(a);
        if (!a.IsSquare) return JordanRefused(CanonicalFormStatus.Refused, CanonicalFormCodes.InvalidArgument, $"The Jordan form needs a square matrix; this one is {a.Rows}x{a.Columns}.", a.Rows);
        if (a.Rows > MaximumDimension)
            return JordanRefused(CanonicalFormStatus.ResourceLimited, CanonicalFormCodes.SizeLimit, $"The exact Jordan form is supported up to dimension {MaximumDimension}; this matrix has dimension {a.Rows}.", a.Rows);
        var analysis = Analyze(a);
        if (analysis.Failure is not null)
            return new(CanonicalFormStatus.Unverified, null, analysis.Failure, a.Rows, analysis.Characteristic, [], [], "Q", null, null, null, false, false);
        try
        {
            return JordanFrom(a, analysis);
        }
        catch (CheckFailedException failure)
        {
            return new(CanonicalFormStatus.Unverified, null, "An exact check failed: " + failure.Message, a.Rows, analysis.Characteristic, [], [], "Q", null, null, null, false, false);
        }
    }

    /// <summary>
    /// The refusal for a floating-point matrix. The Jordan form is discontinuous in the entries, so rounding can change every block; the Schur form and
    /// pseudospectra are the stable tools for such input.
    /// </summary>
    public static JordanForm JordanOfNumerical(DenseMatrix a)
    {
        ArgumentNullException.ThrowIfNull(a);
        return JordanRefused(CanonicalFormStatus.Refused, CanonicalFormCodes.JordanNumericalInput,
            "The Jordan form of a floating-point matrix is not computed: an arbitrarily small change in the entries can change the block structure. "
            + "Use the Schur form for a stable triangular form, and pseudospectra to see how sensitive the eigenvalues are. Enter the matrix with exact "
            + "rational entries for an exact Jordan form.", a.Rows);
    }

    /// <summary>The rational canonical form over the given coefficient domain. Only <see cref="CoefficientDomain.Rationals"/> is supported.</summary>
    public static RationalCanonicalForm Frobenius(ExactMatrix a, CoefficientDomain domain = CoefficientDomain.Rationals)
    {
        ArgumentNullException.ThrowIfNull(a);
        switch (domain)
        {
            case CoefficientDomain.Integers:
                return FrobeniusRefused(CanonicalFormStatus.Refused, CanonicalFormCodes.RationalFormNonField, domain,
                    "The rational canonical form is defined over a field, and the integers are not a field. Ask over the rationals, or use a Smith normal form over the integers.", a.Rows);
            case CoefficientDomain.FiniteField:
            case CoefficientDomain.AlgebraicExtension:
                return FrobeniusRefused(CanonicalFormStatus.Refused, CanonicalFormCodes.RationalFormFieldProviderMissing, domain,
                    "The rational canonical form over " + (domain == CoefficientDomain.FiniteField ? "a finite field" : "an algebraic extension")
                    + " needs arithmetic in that field, and that provider is not registered. Only the rationals are supported.", a.Rows);
        }
        if (!a.IsSquare) return FrobeniusRefused(CanonicalFormStatus.Refused, CanonicalFormCodes.InvalidArgument, domain, $"The rational canonical form needs a square matrix; this one is {a.Rows}x{a.Columns}.", a.Rows);
        if (a.Rows > MaximumDimension)
            return FrobeniusRefused(CanonicalFormStatus.ResourceLimited, CanonicalFormCodes.SizeLimit, domain, $"The exact rational canonical form is supported up to dimension {MaximumDimension}; this matrix has dimension {a.Rows}.", a.Rows);
        var analysis = Analyze(a);
        if (analysis.Failure is not null)
            return new(CanonicalFormStatus.Unverified, null, analysis.Failure, a.Rows, domain, [], analysis.Characteristic, [], null, null, [], false, null, null, false, false, "");
        try
        {
            return FrobeniusFrom(a, analysis, domain);
        }
        catch (CheckFailedException failure)
        {
            return new(CanonicalFormStatus.Unverified, null, "An exact check failed: " + failure.Message, a.Rows, domain, [], analysis.Characteristic, [], null, null, [], false, null, null, false, false, "");
        }
    }

    /// <summary>Decides whether A and B are similar over Q by comparing their invariant factors.</summary>
    public static SimilarityDecision AreSimilar(ExactMatrix a, ExactMatrix b)
    {
        ArgumentNullException.ThrowIfNull(a);
        ArgumentNullException.ThrowIfNull(b);
        var fa = Frobenius(a);
        var fb = Frobenius(b);
        foreach (var form in new[] { fa, fb })
            if (form.Status != CanonicalFormStatus.Exact)
                return new(form.Status, form.Refusal, null, "No decision: " + form.Message, fa.InvariantFactors, fb.InvariantFactors, fa.SimilarityKey, fb.SimilarityKey, null);
        if (a.Rows != b.Rows)
            return new(CanonicalFormStatus.Exact, null, false, $"Not similar: the matrices have different sizes ({a.Rows} and {b.Rows}).",
                fa.InvariantFactors, fb.InvariantFactors, fa.SimilarityKey, fb.SimilarityKey, null);
        if (fa.SimilarityKey != fb.SimilarityKey)
            return new(CanonicalFormStatus.Exact, null, false, "Not similar over Q: the invariant factors differ (" + fa.SimilarityKey + " against " + fb.SimilarityKey + ").",
                fa.InvariantFactors, fb.InvariantFactors, fa.SimilarityKey, fb.SimilarityKey, null);
        // A = Pa C Pa⁻¹ and B = Pb C Pb⁻¹, so S = Pa Pb⁻¹ gives A S = S B.
        var inverse = fb.P!.Inverse();
        if (!inverse.IsOk)
            return new(CanonicalFormStatus.Unverified, null, null, "The transformation of B is singular, which contradicts its own check.", fa.InvariantFactors, fb.InvariantFactors, fa.SimilarityKey, fb.SimilarityKey, null);
        var s = fa.P! * inverse.Value!;
        var verified = (a * s).Equals(s * b) && !Determinant(s).Numerator.IsZero;
        if (!verified)
            return new(CanonicalFormStatus.Unverified, null, null, "The invariant factors agree, but the exact check of A·S = S·B failed.", fa.InvariantFactors, fb.InvariantFactors, fa.SimilarityKey, fb.SimilarityKey, s);
        return new(CanonicalFormStatus.Exact, null, true, "Similar over Q: both matrices have the invariant factors " + fa.SimilarityKey + ". S = Pa·Pb⁻¹ satisfies A·S = S·B, checked exactly.",
            fa.InvariantFactors, fb.InvariantFactors, fa.SimilarityKey, fb.SimilarityKey, s);
    }

    /// <summary>The companion matrix of a monic polynomial given from the constant term up, in the convention <see cref="CompanionConvention"/>.</summary>
    public static ExactMatrix Companion(IReadOnlyList<Rational> monic)
    {
        ArgumentNullException.ThrowIfNull(monic);
        if (monic.Count < 2 || monic[^1] != Rational.One) throw new ArgumentException("The polynomial must be monic of degree at least one.", nameof(monic));
        var d = monic.Count - 1;
        var entries = Filled(d * d);
        for (var i = 0; i + 1 < d; i++) entries[(i + 1) * d + i] = Rational.One;
        for (var i = 0; i < d; i++) entries[i * d + d - 1] = -monic[i];
        return new ExactMatrix(d, d, entries);
    }

    /// <summary>A Jordan block of the given size with the eigenvalue on the diagonal and 1 on the superdiagonal.</summary>
    public static ExactMatrix JordanBlock(Rational eigenvalue, int size)
    {
        if (size < 1) throw new ArgumentException("A Jordan block has size at least one.", nameof(size));
        var entries = Filled(size * size);
        for (var i = 0; i < size; i++)
        {
            entries[i * size + i] = eigenvalue;
            if (i + 1 < size) entries[i * size + i + 1] = Rational.One;
        }
        return new ExactMatrix(size, size, entries);
    }

    /// <summary>A polynomial given from the constant term up, written in the variable x, for example "x^2 - 2".</summary>
    public static string FormatPolynomial(IReadOnlyList<Rational> coefficients)
    {
        ArgumentNullException.ThrowIfNull(coefficients);
        var text = new StringBuilder();
        for (var k = coefficients.Count - 1; k >= 0; k--)
        {
            var c = coefficients[k];
            if (c == Rational.Zero) continue;
            var negative = c < Rational.Zero;
            var magnitude = negative ? -c : c;
            text.Append(text.Length == 0 ? (negative ? "-" : "") : (negative ? " - " : " + "));
            var power = k == 0 ? "" : k == 1 ? "x" : "x^" + k.ToString(CultureInfo.InvariantCulture);
            if (k == 0) text.Append(magnitude.ToString());
            else if (magnitude == Rational.One) text.Append(power);
            else text.Append(magnitude.ToString()).Append(' ').Append(power);
        }
        return text.Length == 0 ? "0" : text.ToString();
    }

    // ---- shared analysis --------------------------------------------------------------------------------------------------------------------------

    private sealed class CheckFailedException(string message) : Exception(message);

    /// <summary>One pairwise coprime, square-free factor of the characteristic polynomial with its exponent in each invariant factor (ascending order).</summary>
    private sealed record Piece(RPoly Poly, bool Verified, bool RootSearchComplete, int[] Exponents)
    {
        public int Multiplicity => Exponents.Sum();
    }

    private sealed record Analysis(
        ImmutableArray<Rational> Characteristic,
        List<RPoly> Invariants,
        List<Rational[]> Generators,
        ExactMatrix? C,
        ExactMatrix? P,
        List<Piece> Pieces,
        string? Failure);

    private static Analysis Analyze(ExactMatrix a)
    {
        var n = a.Rows;
        var characteristicOutcome = a.CharacteristicPolynomial();
        var characteristic = characteristicOutcome.Value;
        if (!characteristicOutcome.IsOk) return new([], [], [], null, null, [], "The characteristic polynomial could not be formed.");
        try
        {
            var chi = new RPoly(characteristic);
            var (invariants, generators) = CyclicDecomposition(a);

            // The invariant factors must divide in a chain and multiply to the characteristic polynomial.
            for (var i = 0; i + 1 < invariants.Count; i++)
                if (!invariants[i + 1].DivRem(invariants[i]).Remainder.IsZero)
                    throw new CheckFailedException($"invariant factor {FormatPolynomial(invariants[i].Coefficients)} does not divide {FormatPolynomial(invariants[i + 1].Coefficients)}.");
            var product = invariants.Aggregate(RPoly.One, static (acc, f) => acc.Mul(f));
            if (!product.SameAs(chi)) throw new CheckFailedException("the product of the invariant factors is not the characteristic polynomial.");

            var columns = new List<Rational[]>();
            for (var i = 0; i < invariants.Count; i++) columns.AddRange(Krylov(a, generators[i], invariants[i].Degree));
            var p = FromColumns(columns, n);
            var c = BlockDiagonal(invariants.Select(f => Companion(f.Coefficients)).ToList());
            if (!(a * p).Equals(p * c)) throw new CheckFailedException("A·P = P·C does not hold for the rational canonical form.");
            if (Determinant(p).Numerator.IsZero) throw new CheckFailedException("the transformation of the rational canonical form is singular.");

            var pieces = Pieces(chi, invariants, EigenvalueBound(a));
            return new(characteristic, invariants, generators, c, p, pieces, null);
        }
        catch (CheckFailedException failure)
        {
            return new(characteristic, [], [], null, null, [], "An exact check failed: " + failure.Message);
        }
    }

    /// <summary>
    /// Splits V into cyclic subspaces. Returns the invariant factors in ascending divisibility order with one generator for each, so that the Krylov bases
    /// of the generators, concatenated, form P.
    /// </summary>
    private static (List<RPoly> Invariants, List<Rational[]> Generators) CyclicDecomposition(ExactMatrix a)
    {
        var n = a.Rows;
        var basis = Enumerable.Range(0, n).Select(i => Unit(n, i)).ToList();
        var factors = new List<RPoly>();
        var generators = new List<Rational[]>();
        while (basis.Count > 0)
        {
            var v = basis[0];
            var mu = LocalMinimal(a, v);
            foreach (var b in basis.Skip(1))
            {
                var mb = LocalMinimal(a, b);
                if (mu.DivRem(mb).Remainder.IsZero) continue;
                (v, mu) = Merge(a, v, mu, b, mb);
            }
            var d = mu.Degree;
            var krylov = Krylov(a, v, d);

            // y with y·A^i v = 0 for i < d − 1 and y·A^(d−1) v = 1.
            var kt = FromColumns(krylov, n).Transpose();
            var target = Filled(d);
            target[d - 1] = Rational.One;
            var solution = kt.Solve(target);
            if (solution.Kind == SolutionKind.Inconsistent) throw new CheckFailedException("the Krylov vectors of a generator are dependent.");
            var functionals = new List<Rational[]>();
            var y = solution.Particular.ToArray();
            for (var i = 0; i < d; i++)
            {
                functionals.Add(y);
                y = RowTimes(y, a);
            }
            var rest = new List<Rational[]>();
            if (basis.Count > d)
            {
                var m = FromRows(functionals, n) * FromColumns(basis, n);
                foreach (var coefficients in m.NullSpaceBasis())
                {
                    var w = Filled(n);
                    for (var j = 0; j < basis.Count; j++)
                        if (coefficients[j] != Rational.Zero)
                            for (var r = 0; r < n; r++) w[r] += coefficients[j] * basis[j][r];
                    rest.Add(w);
                }
            }
            if (rest.Count != basis.Count - d) throw new CheckFailedException("the invariant complement of a cyclic subspace has the wrong dimension.");
            factors.Add(mu);
            generators.Add(v);
            basis = rest;
        }
        factors.Reverse();
        generators.Reverse();
        return (factors, generators);
    }

    /// <summary>From vectors u and w with local minimal polynomials a and b, a vector whose local minimal polynomial is lcm(a, b).</summary>
    private static (Rational[] Vector, RPoly Minimal) Merge(ExactMatrix matrix, Rational[] u, RPoly a, Rational[] w, RPoly b)
    {
        // Coprime a1 | a and b1 | b with a1·b1 = lcm(a, b): each shared root goes to the side where its exponent is larger.
        var a1 = a;
        var b1 = b.DivRem(RPoly.Gcd(a, b)).Quotient;
        for (var guard = 0; guard <= a.Degree; guard++)
        {
            var h = RPoly.Gcd(a1, b1);
            if (h.Degree < 1) break;
            a1 = a1.DivRem(h).Quotient;
            b1 = b1.Mul(h);
        }
        var uPart = ApplyPolynomial(a.DivRem(a1).Quotient, matrix, u);
        var wPart = ApplyPolynomial(b.DivRem(b1).Quotient, matrix, w);
        var merged = uPart.Zip(wPart, static (x, y) => x + y).ToArray();
        var minimal = LocalMinimal(matrix, merged);
        if (!minimal.SameAs(a1.Mul(b1).Monic())) throw new CheckFailedException("merging two vectors did not give the least common multiple of their minimal polynomials.");
        return (merged, minimal);
    }

    /// <summary>The monic polynomial of least degree with p(A)v = 0.</summary>
    private static RPoly LocalMinimal(ExactMatrix a, Rational[] v)
    {
        var n = a.Rows;
        if (v.All(static x => x == Rational.Zero)) return RPoly.One;
        var sequence = new List<Rational[]> { v };
        for (var k = 1; k <= n; k++)
        {
            var next = Times(a, sequence[^1]);
            var solution = FromColumns(sequence, n).Solve(next);
            if (solution.Kind != SolutionKind.Inconsistent)
            {
                var coefficients = new Rational[k + 1];
                for (var i = 0; i < k; i++) coefficients[i] = -solution.Particular[i];
                coefficients[k] = Rational.One;
                return new RPoly(coefficients);
            }
            sequence.Add(next);
        }
        throw new CheckFailedException("no linear dependence was found among the Krylov vectors.");
    }

    /// <summary>
    /// Pairwise coprime square-free factors of the characteristic polynomial, each split until it carries one exponent per invariant factor, in the
    /// documented eigenvalue order.
    /// </summary>
    private static List<Piece> Pieces(RPoly chi, List<RPoly> invariants, (BigInteger Denominator, BigInteger Bound) eigenvalueBound)
    {
        var factorization = PolynomialFactoring.Factor(chi);
        var certified = factorization.Factors.Select(static f => f.Poly).Concat(factorization.Unfactored.Select(static f => f.Poly))
            .SelectMany(f => Certify(f, eigenvalueBound)).ToList();

        // Split each factor by its exponent in every invariant factor. A part of a factor that was not proved irreducible is certified again.
        var pieces = new List<Piece>();
        foreach (var (poly, verified, _) in certified)
        {
            var current = new List<(RPoly Poly, List<int> Exponents)> { (poly, []) };
            foreach (var f in invariants)
            {
                var next = new List<(RPoly, List<int>)>();
                foreach (var (h, exponents) in current)
                    foreach (var (part, exponent) in SplitByExponent(h, f))
                        next.Add((part, [.. exponents, exponent]));
                current = next;
            }
            foreach (var (part, exponents) in current)
            {
                if (verified) pieces.Add(new Piece(part, true, true, [.. exponents]));
                else pieces.AddRange(Certify(part, eigenvalueBound).Select(c => new Piece(c.Poly, c.Verified, c.RootSearchComplete, [.. exponents])));
            }
        }

        // Each invariant factor must be the product of the pieces raised to their exponents.
        for (var i = 0; i < invariants.Count; i++)
        {
            var product = pieces.Aggregate(RPoly.One, (acc, piece) => acc.Mul(piece.Poly.Pow(piece.Exponents[i])));
            if (!product.SameAs(invariants[i])) throw new CheckFailedException($"the factors of the characteristic polynomial do not rebuild the invariant factor {FormatPolynomial(invariants[i].Coefficients)}.");
        }
        pieces.Sort(static (x, y) => ComparePolynomials(x.Poly, y.Poly));
        return pieces;
    }

    /// <summary>
    /// Splits off rational roots and reports whether each remaining factor is proved irreducible over Q: degree one always; degree two when the
    /// discriminant is not a rational square; degree three when it has no rational root. Higher degrees are not proved irreducible here. Rational roots
    /// are searched by the rational root theorem and, when its candidates are too many, among the values k/D allowed by the eigenvalue bound.
    /// </summary>
    private static List<(RPoly Poly, bool Verified, bool RootSearchComplete)> Certify(RPoly start, (BigInteger Denominator, BigInteger Bound) eigenvalueBound)
    {
        var work = new Stack<RPoly>([start]);
        var certified = new List<(RPoly Poly, bool Verified, bool RootSearchComplete)>();
        while (work.Count > 0)
        {
            var poly = work.Pop().Monic();
            if (poly.Degree < 1) continue;
            if (poly.Degree == 1) { certified.Add((poly, true, true)); continue; }
            if (poly.Degree == 2)
            {
                var discriminant = poly[1] * poly[1] - new Rational(4, 1) * poly[0];
                if (PolynomialFactoring.TryRationalSquareRoot(discriminant, out var root))
                {
                    var two = new Rational(2, 1);
                    work.Push(new RPoly([(poly[1] - root) / two, Rational.One]));
                    work.Push(new RPoly([(poly[1] + root) / two, Rational.One]));
                }
                else certified.Add((poly, true, true));
                continue;
            }
            var found = FindRationalRoot(poly, out var rationalRoot);
            if (found is null) found = ScanRationalRoot(poly, eigenvalueBound, out rationalRoot);
            switch (found)
            {
                case true:
                    var linear = new RPoly([-rationalRoot, Rational.One]);
                    work.Push(linear);
                    work.Push(poly.DivRem(linear).Quotient);
                    break;
                case false:
                    certified.Add((poly, poly.Degree == 3, true));
                    break;
                default:
                    certified.Add((poly, false, false));
                    break;
            }
        }
        return certified;
    }

    /// <summary>Splits a square-free h into parts whose roots all have the same exponent in f (zero included).</summary>
    private static List<(RPoly Part, int Exponent)> SplitByExponent(RPoly h, RPoly f)
    {
        // levels[e] holds the roots of h whose exponent in f is at least e.
        var levels = new List<RPoly> { h };
        var remaining = f;
        while (levels.Count <= f.Degree + 1)
        {
            var level = RPoly.Gcd(levels[^1], remaining);
            if (level.Degree < 1) break;
            levels.Add(level);
            remaining = remaining.DivRem(level).Quotient;
        }
        var parts = new List<(RPoly, int)>();
        for (var e = 0; e < levels.Count; e++)
        {
            var exact = e + 1 < levels.Count ? levels[e].DivRem(levels[e + 1]).Quotient : levels[e];
            if (exact.Degree >= 1) parts.Add((exact.Monic(), e));
        }
        return parts;
    }

    /// <summary>Linear factors by ascending root; then by degree; then by coefficients compared from the constant term up.</summary>
    private static int ComparePolynomials(RPoly x, RPoly y)
    {
        if (x.Degree != y.Degree) return x.Degree.CompareTo(y.Degree);
        if (x.Degree == 1) return (-x[0]).CompareTo(-y[0]);
        for (var i = 0; i <= x.Degree; i++)
        {
            var c = x[i].CompareTo(y[i]);
            if (c != 0) return c;
        }
        return 0;
    }

    /// <summary>
    /// D and B such that every rational eigenvalue of A is k/D for an integer k with |k| ≤ B. D clears the denominators of A, so D·A is an integer
    /// matrix; a rational eigenvalue of an integer matrix is an integer, and it is bounded by the largest absolute row sum.
    /// </summary>
    private static (BigInteger Denominator, BigInteger Bound) EigenvalueBound(ExactMatrix a)
    {
        var denominator = BigInteger.One;
        for (var i = 0; i < a.Rows; i++)
            for (var j = 0; j < a.Columns; j++) denominator = denominator / BigInteger.GreatestCommonDivisor(denominator, a[i, j].Denominator) * a[i, j].Denominator;
        var bound = BigInteger.Zero;
        for (var i = 0; i < a.Rows; i++)
        {
            var sum = BigInteger.Zero;
            for (var j = 0; j < a.Columns; j++) sum += BigInteger.Abs(a[i, j].Numerator * (denominator / a[i, j].Denominator));
            bound = BigInteger.Max(bound, sum);
        }
        return (denominator, bound);
    }

    /// <summary>A root of the form k/D with |k| ≤ B: true when found, false when the whole range was scanned, null when the range exceeds the scan limit.</summary>
    private static bool? ScanRationalRoot(RPoly poly, (BigInteger Denominator, BigInteger Bound) eigenvalueBound, out Rational root)
    {
        root = Rational.Zero;
        var (scale, bound) = eigenvalueBound;
        if (bound > EigenvalueScanLimit) return null;
        // g(k) = L·D^d·poly(k/D) has integer coefficients and vanishes exactly at the roots k/D.
        var d = poly.Degree;
        var common = poly.Coefficients.Aggregate(BigInteger.One, static (acc, c) => acc / BigInteger.GreatestCommonDivisor(acc, c.Denominator) * c.Denominator);
        var integers = new BigInteger[d + 1];
        for (var i = 0; i <= d; i++) integers[i] = poly[i].Numerator * (common / poly[i].Denominator) * BigInteger.Pow(scale, d - i);
        var limit = (long)bound;
        for (var k = -limit; k <= limit; k++)
        {
            var value = BigInteger.Zero;
            for (var i = d; i >= 0; i--) value = value * k + integers[i];
            if (value.IsZero) { root = new Rational(k, scale); return true; }
        }
        return false;
    }

    /// <summary>A rational root by the rational root theorem: true when found, false when there is none, null when the coefficients are too large to decide.</summary>
    private static bool? FindRationalRoot(RPoly poly, out Rational root)
    {
        root = Rational.Zero;
        if (poly[0] == Rational.Zero) return true;
        var denominator = poly.Coefficients.Aggregate(BigInteger.One, static (acc, c) => acc / BigInteger.GreatestCommonDivisor(acc, c.Denominator) * c.Denominator);
        var integers = poly.Coefficients.Select(c => c.Numerator * (denominator / c.Denominator)).ToArray();
        var constant = BigInteger.Abs(integers[0]);
        var leading = BigInteger.Abs(integers[^1]);
        if (constant > RootSearchBound || leading > RootSearchBound) return null;
        var numerators = Divisors(constant);
        var denominators = Divisors(leading);
        if ((long)numerators.Count * denominators.Count > RootCandidateLimit) return null;
        foreach (var p in numerators)
            foreach (var q in denominators)
                foreach (var sign in new[] { 1, -1 })
                {
                    var candidate = new Rational(sign * p, q);
                    if (poly.Evaluate(candidate) == Rational.Zero) { root = candidate; return true; }
                }
        return false;
    }

    private static List<BigInteger> Divisors(BigInteger value)
    {
        var divisors = new List<BigInteger>();
        for (BigInteger d = 1; d * d <= value; d++)
            if ((value % d).IsZero)
            {
                divisors.Add(d);
                if (d * d != value) divisors.Add(value / d);
            }
        return divisors;
    }

    // ---- Jordan -----------------------------------------------------------------------------------------------------------------------------------

    private static JordanForm JordanFrom(ExactMatrix a, Analysis analysis)
    {
        var n = a.Rows;
        var groups = new List<JordanBlockGroup>();
        foreach (var piece in analysis.Pieces)
        {
            var d = piece.Poly.Degree;
            var multiplicity = piece.Multiplicity;
            var power = a.EvaluatePolynomial(piece.Poly.Coefficients);
            var ranks = new List<int> { n };
            var current = ExactMatrix.Identity(n);
            var floor = n - d * multiplicity;
            while (ranks[^1] > floor)
            {
                current *= power;
                var rank = current.Rank();
                if (rank >= ranks[^1]) throw new CheckFailedException($"the ranks of powers of {FormatPolynomial(piece.Poly.Coefficients)} stopped falling above n minus the multiplicity.");
                ranks.Add(rank);
            }
            if (ranks[^1] != floor) throw new CheckFailedException($"the ranks of powers of {FormatPolynomial(piece.Poly.Coefficients)} fell below n minus the multiplicity.");
            var atLeast = new List<int>();
            for (var k = 1; k < ranks.Count; k++)
            {
                var drop = ranks[k - 1] - ranks[k];
                if (drop % d != 0) throw new CheckFailedException($"a rank drop of {drop} is not a multiple of the degree {d} of {FormatPolynomial(piece.Poly.Coefficients)}.");
                atLeast.Add(drop / d);
            }
            var sizes = new List<int>();
            for (var k = atLeast.Count; k >= 1; k--)
            {
                var exactly = atLeast[k - 1] - (k < atLeast.Count ? atLeast[k] : 0);
                if (exactly < 0) throw new CheckFailedException("the number of blocks of size at least k increased with k.");
                for (var copy = 0; copy < exactly; copy++) sizes.Add(k);
            }
            var fromInvariants = piece.Exponents.Where(static e => e > 0).OrderByDescending(static e => e).ToArray();
            if (!sizes.SequenceEqual(fromInvariants))
                throw new CheckFailedException($"the block sizes from ranks ({string.Join(", ", sizes)}) disagree with the exponents in the invariant factors ({string.Join(", ", fromInvariants)}).");
            if (sizes.Sum() != multiplicity) throw new CheckFailedException("the block sizes do not add up to the algebraic multiplicity.");
            groups.Add(new([.. piece.Poly.Coefficients], d == 1 ? -piece.Poly[0] : null, piece.Verified, [.. sizes], multiplicity, sizes.Count, [.. ranks]));
        }

        // The minimal polynomial: each factor to its largest block size, checked against the last invariant factor and by evaluation.
        var minimal = analysis.Pieces.Zip(groups).Aggregate(RPoly.One, static (acc, pair) => acc.Mul(pair.First.Poly.Pow(pair.Second.BlockSizes[0])));
        if (!minimal.SameAs(analysis.Invariants[^1])) throw new CheckFailedException("the minimal polynomial from the blocks is not the last invariant factor.");
        var minimalVerified = IsZeroMatrix(a.EvaluatePolynomial(minimal.Coefficients))
            && analysis.Pieces.All(piece => !IsZeroMatrix(a.EvaluatePolynomial(minimal.DivRem(piece.Poly).Quotient.Coefficients)));
        if (!minimalVerified) throw new CheckFailedException("m(A) is not zero, or dropping one power of a factor still gives zero.");

        var irrational = analysis.Pieces.Where(static p => p.Poly.Degree >= 2).ToList();
        var characteristic = analysis.Characteristic;
        var minimalCoefficients = minimal.Coefficients.ToImmutableArray();
        if (irrational.Count > 0)
        {
            var names = string.Join(", ", irrational.Select(p => FormatPolynomial(p.Poly.Coefficients)));
            var unproved = irrational.Where(static p => !p.Verified).Select(p => FormatPolynomial(p.Poly.Coefficients)).ToList();
            var incomplete = irrational.Where(static p => !p.RootSearchComplete).Select(p => FormatPolynomial(p.Poly.Coefficients)).ToList();
            var message = $"{CanonicalFormCodes.JordanExtensionProviderMissing}: the transformation P needs arithmetic in the splitting field of {names}, and that provider is not registered. "
                + "J is exact: its block structure was decided over Q from the ranks of p(A)^k and agrees with the invariant factors."
                + (unproved.Count > 0 ? $" The factor {string.Join(", ", unproved)} was not proved irreducible over Q; every one of its roots has the reported blocks." : "")
                + (incomplete.Count > 0 ? $" The rational root search for {string.Join(", ", incomplete)} stopped at its size limit, so that factor may still have rational roots." : "");
            return new(CanonicalFormStatus.TransformationRefused, CanonicalFormCodes.JordanExtensionProviderMissing, message, n, characteristic, minimalCoefficients,
                [.. groups], "the splitting field over Q of " + names, null, null, null, true, false);
        }

        // Every eigenvalue is rational: build Jordan chains.
        var columns = new List<Rational[]>();
        var blocks = new List<ExactMatrix>();
        foreach (var group in groups)
        {
            var lambda = group.Eigenvalue!.Value;
            var nMatrix = a - (lambda * ExactMatrix.Identity(n));
            foreach (var chain in JordanChains(nMatrix, group.BlockSizes))
            {
                columns.AddRange(chain);
                blocks.Add(JordanBlock(lambda, chain.Count));
            }
        }
        var p = FromColumns(columns, n);
        var j = BlockDiagonal(blocks);
        if (!(a * p).Equals(p * j)) throw new CheckFailedException("A·P = P·J does not hold.");
        var inverse = p.Inverse();
        if (!inverse.IsOk) throw new CheckFailedException("the Jordan transformation P is singular.");
        return new(CanonicalFormStatus.Exact, null,
            "Every eigenvalue is rational. J and P are exact; A·P = P·J and det P ≠ 0 were checked exactly. P is not unique; J is canonical up to the documented block order.",
            n, characteristic, minimalCoefficients, [.. groups], "Q", j, p, inverse.Value, true, true);
    }

    /// <summary>
    /// Jordan chains of N = A − λI for the given block sizes (decreasing). Each chain is (N^(s−1)t, …, Nt, t) for a top vector t of level s. A new top of
    /// level k is a vector of ker N^k outside the span of ker N^(k−1) and of the level-k images of the tops already chosen.
    /// </summary>
    private static List<List<Rational[]>> JordanChains(ExactMatrix nMatrix, ImmutableArray<int> sizes)
    {
        var n = nMatrix.Rows;
        var top = sizes[0];
        var kernels = new List<List<Rational[]>> { new() };
        var power = ExactMatrix.Identity(n);
        for (var k = 1; k <= top; k++)
        {
            power *= nMatrix;
            kernels.Add([.. power.NullSpaceBasis().Select(static v => v.ToArray())]);
        }
        var chains = new List<List<Rational[]>>();
        var images = new List<Rational[]>();
        for (var k = top; k >= 1; k--)
        {
            var needed = sizes.Count(s => s == k);
            var span = new List<Rational[]>(kernels[k - 1]);
            span.AddRange(images);
            var rank = RankOf(span, n);
            if (rank != span.Count) throw new CheckFailedException($"the chain vectors at level {k} are not independent of the lower kernel.");
            var tops = new List<Rational[]>();
            foreach (var candidate in kernels[k])
            {
                if (tops.Count == needed) break;
                span.Add(candidate);
                var next = RankOf(span, n);
                if (next > rank) { tops.Add(candidate); rank = next; }
                else span.RemoveAt(span.Count - 1);
            }
            if (tops.Count != needed) throw new CheckFailedException($"found {tops.Count} new chain tops at level {k} where {needed} were needed.");
            foreach (var t in tops)
            {
                var chain = new List<Rational[]> { t };
                for (var i = 1; i < k; i++) chain.Insert(0, Times(nMatrix, chain[0]));
                chains.Add(chain);
            }
            images = [.. images.Concat(tops).Select(v => Times(nMatrix, v))];
        }
        // Chains were created from the longest down, which is the decreasing block order.
        return chains;
    }

    // ---- rational canonical form --------------------------------------------------------------------------------------------------------------

    private static RationalCanonicalForm FrobeniusFrom(ExactMatrix a, Analysis analysis, CoefficientDomain domain)
    {
        var n = a.Rows;
        var invariants = analysis.Invariants;

        // Primary decomposition of each cyclic block: u = (f_i / h^e)(A) v_i generates the h^e part of Z(v_i).
        var primaryBlocks = new List<(int Piece, int Exponent, List<Rational[]> Columns)>();
        for (var i = 0; i < invariants.Count; i++)
            for (var pi = 0; pi < analysis.Pieces.Count; pi++)
            {
                var piece = analysis.Pieces[pi];
                var e = piece.Exponents[i];
                if (e == 0) continue;
                var prime = piece.Poly.Pow(e);
                var u = ApplyPolynomial(invariants[i].DivRem(prime).Quotient, a, analysis.Generators[i]);
                primaryBlocks.Add((pi, e, Krylov(a, u, prime.Degree)));
            }
        var ordered = primaryBlocks.OrderBy(static b => b.Piece).ThenByDescending(static b => b.Exponent).ToList();
        var divisors = ordered.Select(b =>
        {
            var piece = analysis.Pieces[b.Piece];
            return new ElementaryDivisor([.. piece.Poly.Coefficients], b.Exponent, [.. piece.Poly.Pow(b.Exponent).Coefficients], piece.Verified);
        }).ToImmutableArray();
        var q = FromColumns(ordered.SelectMany(static b => b.Columns).ToList(), n);
        var primary = BlockDiagonal(divisors.Select(static d => Companion(d.Polynomial)).ToList());
        var primaryVerified = (a * q).Equals(q * primary) && !Determinant(q).Numerator.IsZero;
        if (!primaryVerified) throw new CheckFailedException("A·Q = Q·(primary form) does not hold, or Q is singular.");

        var factors = invariants.Select(static f => f.Coefficients.ToImmutableArray()).ToImmutableArray();
        var key = SimilarityKeyOf(invariants);
        var allVerified = divisors.All(static d => d.IrreducibilityVerified);
        var message = $"Invariant factors {key}. Their product is the characteristic polynomial and each divides the next; A·P = P·C and det P ≠ 0 were checked exactly. "
            + "The primary form and its transformation Q were checked the same way."
            + (allVerified ? "" : " Some factors of the elementary divisors were not proved irreducible over Q, so the primary form may not be fully split.");
        return new(CanonicalFormStatus.Exact, null, message, n, domain, factors, analysis.Characteristic, factors[^1], analysis.C, analysis.P,
            divisors, allVerified, primary, q, true, true, key);
    }

    private static string SimilarityKeyOf(List<RPoly> invariants) => string.Join(" | ", invariants.Select(static f => FormatPolynomial(f.Coefficients)));

    // ---- refusals ---------------------------------------------------------------------------------------------------------------------------------

    private static JordanForm JordanRefused(CanonicalFormStatus status, string code, string reason, int dimension)
        => new(status, code, code + ": " + reason, dimension, [], [], [], "", null, null, null, false, false);

    private static RationalCanonicalForm FrobeniusRefused(CanonicalFormStatus status, string code, CoefficientDomain domain, string reason, int dimension)
        => new(status, code, code + ": " + reason, dimension, domain, [], [], [], null, null, [], false, null, null, false, false, "");

    // ---- small exact helpers ----------------------------------------------------------------------------------------------------------------------

    private static Rational[] Filled(int length)
    {
        var values = new Rational[length];
        Array.Fill(values, Rational.Zero);
        return values;
    }

    private static Rational[] Unit(int n, int index)
    {
        var v = Filled(n);
        v[index] = Rational.One;
        return v;
    }

    private static Rational[] Times(ExactMatrix a, IReadOnlyList<Rational> v)
    {
        var result = Filled(a.Rows);
        for (var i = 0; i < a.Rows; i++)
            for (var j = 0; j < a.Columns; j++)
                if (v[j] != Rational.Zero) result[i] += a[i, j] * v[j];
        return result;
    }

    private static Rational[] RowTimes(IReadOnlyList<Rational> y, ExactMatrix a)
    {
        var result = Filled(a.Columns);
        for (var i = 0; i < a.Rows; i++)
            if (y[i] != Rational.Zero)
                for (var j = 0; j < a.Columns; j++) result[j] += y[i] * a[i, j];
        return result;
    }

    private static Rational[] ApplyPolynomial(RPoly p, ExactMatrix a, Rational[] v)
    {
        var result = Filled(v.Length);
        for (var k = p.Degree; k >= 0; k--)
        {
            result = Times(a, result);
            for (var i = 0; i < v.Length; i++) result[i] += p[k] * v[i];
        }
        return result;
    }

    private static List<Rational[]> Krylov(ExactMatrix a, Rational[] v, int count)
    {
        var vectors = new List<Rational[]>();
        var current = v;
        for (var i = 0; i < count; i++)
        {
            vectors.Add(current);
            current = Times(a, current);
        }
        return vectors;
    }

    private static ExactMatrix FromColumns(IReadOnlyList<Rational[]> columns, int rows)
    {
        var entries = new Rational[rows * columns.Count];
        for (var i = 0; i < rows; i++)
            for (var j = 0; j < columns.Count; j++) entries[i * columns.Count + j] = columns[j][i];
        return new ExactMatrix(rows, columns.Count, entries);
    }

    private static ExactMatrix FromRows(IReadOnlyList<Rational[]> rows, int columns)
        => new(rows.Count, columns, rows.SelectMany(static r => r));

    private static int RankOf(IReadOnlyList<Rational[]> vectors, int n) => vectors.Count == 0 ? 0 : FromColumns(vectors, n).Rank();

    private static ExactMatrix BlockDiagonal(IReadOnlyList<ExactMatrix> blocks)
    {
        var n = blocks.Sum(static b => b.Rows);
        var entries = Filled(n * n);
        var offset = 0;
        foreach (var block in blocks)
        {
            for (var i = 0; i < block.Rows; i++)
                for (var j = 0; j < block.Columns; j++) entries[(offset + i) * n + offset + j] = block[i, j];
            offset += block.Rows;
        }
        return new ExactMatrix(n, n, entries);
    }

    private static bool IsZeroMatrix(ExactMatrix m)
    {
        for (var i = 0; i < m.Rows; i++)
            for (var j = 0; j < m.Columns; j++)
                if (m[i, j] != Rational.Zero) return false;
        return true;
    }

    private static Rational Determinant(ExactMatrix m)
    {
        var outcome = m.Determinant();
        return outcome.IsOk ? outcome.Value : Rational.Zero;
    }
}
