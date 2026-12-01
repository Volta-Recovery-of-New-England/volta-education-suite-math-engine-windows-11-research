using System.Collections.Immutable;
using System.Globalization;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.LinearAlgebra;

/// <summary>
/// A k-form on R^n in floating point, written in the basis e_I = e_{i1}∧…∧e_{ik} for the k-subsets I = {i1 &lt; … &lt; ik} of {0, …, n-1} taken in
/// lexicographic order (<see cref="ExteriorAlgebra.Subsets"/>). Coefficient j belongs to subset j of that list. A degree above n gives the zero space and
/// an empty coefficient list.
/// </summary>
/// <param name="Dimension">The dimension n of the underlying space.</param>
/// <param name="Degree">The degree k.</param>
/// <param name="Coefficients">The C(n, k) coordinates in the lexicographic subset basis.</param>
public sealed record ExteriorForm(int Dimension, int Degree, ImmutableArray<double> Coefficients)
{
    /// <summary>The basis subsets, 0-based, in the order of <see cref="Coefficients"/>.</summary>
    public ImmutableArray<ImmutableArray<int>> Basis => ExteriorAlgebra.Subsets(Dimension, Degree);
}

/// <summary>A k-form on Q^n with exact rational coordinates, in the same lexicographic subset basis as <see cref="ExteriorForm"/>.</summary>
/// <param name="Dimension">The dimension n of the underlying space.</param>
/// <param name="Degree">The degree k.</param>
/// <param name="Coefficients">The C(n, k) coordinates in the lexicographic subset basis.</param>
public sealed record ExactExteriorForm(int Dimension, int Degree, ImmutableArray<Rational> Coefficients)
{
    /// <summary>The basis subsets, 0-based, in the order of <see cref="Coefficients"/>.</summary>
    public ImmutableArray<ImmutableArray<int>> Basis => ExteriorAlgebra.Subsets(Dimension, Degree);

    /// <summary>True when every coordinate is exactly zero.</summary>
    public bool IsZero => Coefficients.All(static c => c == Rational.Zero);
}

/// <summary>
/// The k-th compound matrix of a matrix, or the refusal that replaced it. Row r of the compound belongs to the k-subset <see cref="RowSubsets"/>[r] of the
/// row indices and column c to <see cref="ColumnSubsets"/>[c] of the column indices, both in lexicographic order of increasing 0-based index tuples.
/// </summary>
/// <param name="Order">The order k.</param>
/// <param name="Status">Exact for an exact matrix, numerical for a floating-point one, or the status of the refusal.</param>
/// <param name="Refusal">The refusal code, or null when the compound was produced.</param>
/// <param name="Value">The floating-point compound, for a <see cref="DenseMatrix"/> input.</param>
/// <param name="ExactValue">The exact compound, for an <see cref="ExactMatrix"/> input.</param>
/// <param name="RowSubsets">The row subsets in order.</param>
/// <param name="ColumnSubsets">The column subsets in order.</param>
/// <param name="Method">The algorithm.</param>
/// <param name="Message">A summary, or for a refusal the code followed by the reason.</param>
public sealed record CompoundMatrixResult(
    int Order,
    ApproximationStatus Status,
    string? Refusal,
    DenseMatrix? Value,
    ExactMatrix? ExactValue,
    ImmutableArray<ImmutableArray<int>> RowSubsets,
    ImmutableArray<ImmutableArray<int>> ColumnSubsets,
    string Method,
    string Message)
{
    /// <summary>True when no compound was produced.</summary>
    public bool IsRefused => Refusal is not null;
}

/// <summary>A form produced by a wedge product or a Hodge star, or the refusal that replaced it.</summary>
/// <param name="Status">Exact for rational input, numerical for floating-point input, or the status of the refusal.</param>
/// <param name="Refusal">The refusal code, or null when a form was produced.</param>
/// <param name="Form">The floating-point form.</param>
/// <param name="ExactForm">The exact form.</param>
/// <param name="Method">The algorithm.</param>
/// <param name="Message">A summary, or for a refusal the code followed by the reason.</param>
public sealed record ExteriorResult(ApproximationStatus Status, string? Refusal, ExteriorForm? Form, ExactExteriorForm? ExactForm, string Method, string Message)
{
    /// <summary>True when no form was produced.</summary>
    public bool IsRefused => Refusal is not null;
}

/// <summary>
/// Compound matrices and the exterior algebra of R^n and Q^n. Subsets are 0-based and ordered lexicographically as increasing index tuples, so for n = 3
/// and k = 2 the order is {0,1}, {0,2}, {1,2}, written 12, 13, 23 in 1-based notation. The k-th compound C_k(A) holds every k×k minor det A[I, J] at row I
/// and column J. The wedge of k vectors has the k×k minors of the n×k matrix of the vectors as its coordinates. The wedge of two forms uses the shuffle
/// sign e_I∧e_J = sign(I, J) e_{I∪J}, where sign(I, J) is -1 to the number of pairs i in I, j in J with i &gt; j, and is zero when I and J meet. The
/// Hodge star of Euclidean R^n with the standard orientation is ⋆e_I = sign(I, I^c) e_{I^c}, so that e_I∧⋆e_I = e_0∧…∧e_{n-1}. Exact input is computed
/// in rational arithmetic and floating-point input in double precision.
/// </summary>
public static class ExteriorAlgebra
{
    /// <summary>The largest number of rows or columns of a floating-point compound matrix, which is the dense matrix bound.</summary>
    public const int CompoundDimensionLimit = 256;

    /// <summary>The largest number of rows or columns of an exact compound matrix, which is the exact matrix bound.</summary>
    public const int ExactCompoundDimensionLimit = ExactMatrix.MaximumDimension;

    /// <summary>The largest number of entries (minors) an exact compound matrix may have, since each entry is a rational determinant.</summary>
    public const int ExactCompoundEntryLimit = 65_536;

    /// <summary>The largest basis size C(n, k) of a form this class builds.</summary>
    public const int FormBasisLimit = 4096;

    private const string CompoundMethod = "k×k minors in lexicographic subset order";
    private const string ExactCompoundMethod = "k×k minors by exact rational elimination in lexicographic subset order";
    private const string WedgeVectorsMethod = "k×k minors of the n×k matrix of the vectors";
    private const string WedgeFormsMethod = "shuffle-sign product of basis forms";
    private const string HodgeMethod = "Euclidean Hodge star with the standard orientation";

    // ---- combinatorics ------------------------------------------------------------------------------------------------------------------------

    /// <summary>The binomial coefficient C(n, k), saturating at <see cref="long.MaxValue"/>. It is zero when k is negative or above n.</summary>
    public static long Binomial(int n, int k)
    {
        if (n < 0 || k < 0 || k > n) return 0;
        k = Math.Min(k, n - k);
        long result = 1;
        for (var i = 1; i <= k; i++)
        {
            // result * (n - k + i) / i is an integer at every step; the division is done through the gcd so the product cannot overflow early
            long numerator = n - k + i;
            long denominator = i;
            var g = Gcd(result, denominator);
            result /= g;
            denominator /= g;
            numerator /= denominator;
            if (result > long.MaxValue / numerator) return long.MaxValue;
            result *= numerator;
        }
        return result;
    }

    private static long Gcd(long a, long b)
    {
        while (b != 0) (a, b) = (b, a % b);
        return a;
    }

    /// <summary>The k-subsets of {0, …, n-1} as increasing tuples in lexicographic order. Empty when k is above n; the single empty subset when k is 0.</summary>
    public static ImmutableArray<ImmutableArray<int>> Subsets(int n, int k)
    {
        if (n < 0 || k < 0) throw new ArgumentOutOfRangeException(nameof(k), "The dimension and the subset size must be nonnegative.");
        if (k > n) return [];
        var count = Binomial(n, k);
        if (count > FormBasisLimit * (long)FormBasisLimit) throw new ArgumentException("There are too many subsets to list.");
        var builder = ImmutableArray.CreateBuilder<ImmutableArray<int>>((int)count);
        var current = Enumerable.Range(0, k).ToArray();
        while (true)
        {
            builder.Add([.. current]);
            var i = k - 1;
            while (i >= 0 && current[i] == n - k + i) i--;
            if (i < 0) break;
            current[i]++;
            for (var j = i + 1; j < k; j++) current[j] = current[j - 1] + 1;
        }
        return builder.MoveToImmutable();
    }

    /// <summary>The position of an increasing 0-based subset of {0, …, n-1} in the lexicographic order of <see cref="Subsets"/>.</summary>
    public static int SubsetIndex(IReadOnlyList<int> subset, int n)
    {
        var k = subset.Count;
        long rank = 0;
        var previous = -1;
        for (var i = 0; i < k; i++)
        {
            if (subset[i] <= previous || subset[i] >= n) throw new ArgumentException("The subset must be increasing and inside {0, …, n-1}.");
            for (var v = previous + 1; v < subset[i]; v++) rank += Binomial(n - 1 - v, k - 1 - i);
            previous = subset[i];
        }
        return checked((int)rank);
    }

    /// <summary>
    /// The shuffle sign of two increasing subsets: -1 to the number of pairs i in <paramref name="first"/>, j in <paramref name="second"/> with i &gt; j, or
    /// zero when the subsets share an index. It is the sign with e_I∧e_J = sign(I, J) e_{I∪J}.
    /// </summary>
    public static int ShuffleSign(IReadOnlyList<int> first, IReadOnlyList<int> second)
    {
        var inversions = 0;
        foreach (var i in first)
            foreach (var j in second)
            {
                if (i == j) return 0;
                if (i > j) inversions++;
            }
        return inversions % 2 == 0 ? 1 : -1;
    }

    private static int[] Complement(IReadOnlyList<int> subset, int n) => Enumerable.Range(0, n).Where(i => !subset.Contains(i)).ToArray();

    private static int[] Union(IReadOnlyList<int> a, IReadOnlyList<int> b) => [.. a.Concat(b).Order()];

    // ---- compound matrices -------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The k-th compound matrix C_k(A) of an m×n floating-point matrix: the C(m, k)×C(n, k) matrix of k×k minors in lexicographic subset order. It
    /// satisfies the Cauchy-Binet formula C_k(AB) = C_k(A)C_k(B), and for square A its determinant is det(A)^C(n-1, k-1) (Sylvester-Franke) and its
    /// eigenvalues are the products of k eigenvalues of A over the k-subsets of the spectrum. C_0(A) = [1], C_1(A) = A and C_n(A) = [det A] for n×n A.
    /// Each side is limited to <see cref="CompoundDimensionLimit"/>; above it the result is resource-limited.
    /// </summary>
    public static CompoundMatrixResult Compound(DenseMatrix a, int k)
    {
        if (k < 0 || k > Math.Min(a.Rows, a.Columns))
            return CompoundRefused(k, ApproximationStatus.Unverified, TensorDecompositionCodes.InvalidArgument, CompoundMethod,
                Invariant($"the order k = {k} must be between 0 and min(m, n) = {Math.Min(a.Rows, a.Columns)}."));
        var rows = Binomial(a.Rows, k);
        var columns = Binomial(a.Columns, k);
        if (rows > CompoundDimensionLimit || columns > CompoundDimensionLimit)
            return CompoundRefused(k, ApproximationStatus.ResourceLimited, TensorDecompositionCodes.SizeLimit, CompoundMethod,
                Invariant($"C_{k} of a {a.Rows}×{a.Columns} matrix is {rows}×{columns}, above the floating-point limit of {CompoundDimensionLimit} per side."));
        var rowSubsets = Subsets(a.Rows, k);
        var columnSubsets = Subsets(a.Columns, k);
        var data = new double[rows * columns];
        var block = new double[k, k];
        for (var r = 0; r < rows; r++)
            for (var c = 0; c < columns; c++)
            {
                for (var i = 0; i < k; i++)
                    for (var j = 0; j < k; j++)
                        block[i, j] = a[rowSubsets[r][i], columnSubsets[c][j]];
                data[r * columns + c] = Determinant(block, k);
            }
        var value = new DenseMatrix((int)rows, (int)columns, data);
        return new(k, ApproximationStatus.Numerical, null, value, null, rowSubsets, columnSubsets, CompoundMethod,
            Invariant($"C_{k} of a {a.Rows}×{a.Columns} matrix: {rows}×{columns} minors computed in floating point by partial-pivoting elimination."));
    }

    /// <summary>
    /// The k-th compound matrix C_k(A) of an m×n exact matrix, computed in rational arithmetic. Each side is limited to
    /// <see cref="ExactCompoundDimensionLimit"/> and the number of entries to <see cref="ExactCompoundEntryLimit"/>; above either the result is
    /// resource-limited.
    /// </summary>
    public static CompoundMatrixResult Compound(ExactMatrix a, int k)
    {
        if (k < 0 || k > Math.Min(a.Rows, a.Columns))
            return CompoundRefused(k, ApproximationStatus.Unverified, TensorDecompositionCodes.InvalidArgument, ExactCompoundMethod,
                Invariant($"the order k = {k} must be between 0 and min(m, n) = {Math.Min(a.Rows, a.Columns)}."));
        var rows = Binomial(a.Rows, k);
        var columns = Binomial(a.Columns, k);
        if (rows > ExactCompoundDimensionLimit || columns > ExactCompoundDimensionLimit || rows * columns > ExactCompoundEntryLimit)
            return CompoundRefused(k, ApproximationStatus.ResourceLimited, TensorDecompositionCodes.SizeLimit, ExactCompoundMethod,
                Invariant($"C_{k} of a {a.Rows}×{a.Columns} matrix is {rows}×{columns}, above the exact limits of {ExactCompoundDimensionLimit} per side and {ExactCompoundEntryLimit} entries."));
        var rowSubsets = Subsets(a.Rows, k);
        var columnSubsets = Subsets(a.Columns, k);
        var data = new Rational[rows * columns];
        var block = new Rational[k, k];
        for (var r = 0; r < rows; r++)
            for (var c = 0; c < columns; c++)
            {
                for (var i = 0; i < k; i++)
                    for (var j = 0; j < k; j++)
                        block[i, j] = a[rowSubsets[r][i], columnSubsets[c][j]];
                data[r * columns + c] = Determinant(block, k);
            }
        var value = new ExactMatrix((int)rows, (int)columns, data);
        return new(k, ApproximationStatus.Exact, null, null, value, rowSubsets, columnSubsets, ExactCompoundMethod,
            Invariant($"C_{k} of a {a.Rows}×{a.Columns} matrix: {rows}×{columns} minors computed exactly."));
    }

    private static CompoundMatrixResult CompoundRefused(int k, ApproximationStatus status, string code, string method, string reason)
        => new(k, status, code, null, null, [], [], method, code + ": " + reason);

    /// <summary>The determinant of the leading k×k block by Gaussian elimination with partial pivoting. A zero pivot column gives exactly zero.</summary>
    private static double Determinant(double[,] source, int k)
    {
        if (k == 0) return 1;
        var a = (double[,])source.Clone();
        var det = 1.0;
        for (var col = 0; col < k; col++)
        {
            var pivot = col;
            for (var i = col + 1; i < k; i++) if (Math.Abs(a[i, col]) > Math.Abs(a[pivot, col])) pivot = i;
            if (a[pivot, col] == 0) return 0;
            if (pivot != col)
            {
                for (var j = 0; j < k; j++) (a[pivot, j], a[col, j]) = (a[col, j], a[pivot, j]);
                det = -det;
            }
            det *= a[col, col];
            for (var i = col + 1; i < k; i++)
            {
                var factor = a[i, col] / a[col, col];
                if (factor == 0) continue;
                for (var j = col; j < k; j++) a[i, j] -= factor * a[col, j];
            }
        }
        return det;
    }

    /// <summary>The determinant of the leading k×k block by exact rational elimination.</summary>
    private static Rational Determinant(Rational[,] source, int k)
    {
        if (k == 0) return Rational.One;
        var a = (Rational[,])source.Clone();
        var det = Rational.One;
        for (var col = 0; col < k; col++)
        {
            var pivot = col;
            while (pivot < k && a[pivot, col] == Rational.Zero) pivot++;
            if (pivot == k) return Rational.Zero;
            if (pivot != col)
            {
                for (var j = 0; j < k; j++) (a[pivot, j], a[col, j]) = (a[col, j], a[pivot, j]);
                det = -det;
            }
            det *= a[col, col];
            for (var i = col + 1; i < k; i++)
            {
                if (a[i, col] == Rational.Zero) continue;
                var factor = a[i, col] / a[col, col];
                for (var j = col; j < k; j++) a[i, j] -= factor * a[col, j];
            }
        }
        return det;
    }

    // ---- wedge products ----------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The wedge v_1∧…∧v_k of k floating-point vectors in R^n: coordinate I is the minor of the rows I of the n×k matrix whose columns are the vectors.
    /// The basis size C(n, k) is limited to <see cref="FormBasisLimit"/>.
    /// </summary>
    public static ExteriorResult WedgeOfVectors(IReadOnlyList<IReadOnlyList<double>> vectors)
    {
        if (CheckVectors(vectors.Select(static v => v.Count).ToArray(), out var n) is { } invalid) return invalid;
        if (vectors.Any(static v => v.Any(static x => !double.IsFinite(x))))
            return Refused(TensorDecompositionCodes.NonFiniteValue, ApproximationStatus.Unverified, WedgeVectorsMethod, "every coordinate must be a finite number.");
        var k = vectors.Count;
        if (BasisTooLarge(n, k) is { } limited) return limited;
        var subsets = Subsets(n, k);
        var block = new double[k, k];
        var coefficients = new double[subsets.Length];
        for (var s = 0; s < subsets.Length; s++)
        {
            for (var i = 0; i < k; i++)
                for (var j = 0; j < k; j++)
                    block[i, j] = vectors[j][subsets[s][i]];
            coefficients[s] = Determinant(block, k);
        }
        return new(ApproximationStatus.Numerical, null, new ExteriorForm(n, k, [.. coefficients]), null, WedgeVectorsMethod,
            Invariant($"The wedge of {k} vectors in R^{n} has {subsets.Length} coordinates, computed in floating point."));
    }

    /// <summary>The wedge v_1∧…∧v_k of k rational vectors in Q^n, computed exactly. Linearly dependent vectors give exactly the zero form.</summary>
    public static ExteriorResult WedgeOfVectors(IReadOnlyList<IReadOnlyList<Rational>> vectors)
    {
        if (CheckVectors(vectors.Select(static v => v.Count).ToArray(), out var n) is { } invalid) return invalid;
        var k = vectors.Count;
        if (BasisTooLarge(n, k) is { } limited) return limited;
        var subsets = Subsets(n, k);
        var block = new Rational[k, k];
        var coefficients = new Rational[subsets.Length];
        for (var s = 0; s < subsets.Length; s++)
        {
            for (var i = 0; i < k; i++)
                for (var j = 0; j < k; j++)
                    block[i, j] = vectors[j][subsets[s][i]];
            coefficients[s] = Determinant(block, k);
        }
        return new(ApproximationStatus.Exact, null, null, new ExactExteriorForm(n, k, [.. coefficients]), WedgeVectorsMethod,
            Invariant($"The wedge of {k} vectors in Q^{n} has {subsets.Length} coordinates, computed exactly."));
    }

    private static ExteriorResult? CheckVectors(int[] lengths, out int n)
    {
        n = lengths.Length == 0 ? 0 : lengths[0];
        if (lengths.Length == 0) return Refused(TensorDecompositionCodes.InvalidArgument, ApproximationStatus.Unverified, WedgeVectorsMethod, "at least one vector is needed.");
        var first = n;
        if (first < 1 || lengths.Any(l => l != first))
            return Refused(TensorDecompositionCodes.InvalidArgument, ApproximationStatus.Unverified, WedgeVectorsMethod, "the vectors must be nonempty and of one length.");
        return null;
    }

    private static ExteriorResult? BasisTooLarge(int n, int k)
    {
        var size = Binomial(n, k);
        return size > FormBasisLimit
            ? Refused(TensorDecompositionCodes.SizeLimit, ApproximationStatus.ResourceLimited, WedgeVectorsMethod,
                Invariant($"the space of {k}-forms on a space of dimension {n} has dimension {size}, above the limit of {FormBasisLimit}."))
            : null;
    }

    /// <summary>
    /// The wedge α∧β of a p-form and a q-form on the same R^n, using the shuffle sign on basis forms. It satisfies graded anticommutativity
    /// α∧β = (-1)^(pq) β∧α. A degree p + q above n gives the zero space.
    /// </summary>
    public static ExteriorResult Wedge(ExteriorForm alpha, ExteriorForm beta)
    {
        if (CheckForms(alpha.Dimension, alpha.Degree, alpha.Coefficients.Length, beta.Dimension, beta.Degree, beta.Coefficients.Length) is { } invalid) return invalid;
        var n = alpha.Dimension;
        var degree = alpha.Degree + beta.Degree;
        var result = new double[Math.Max(0, Binomial(n, degree))];
        if (result.Length > 0)
        {
            var left = alpha.Basis;
            var right = beta.Basis;
            for (var i = 0; i < left.Length; i++)
            {
                if (alpha.Coefficients[i] == 0) continue;
                for (var j = 0; j < right.Length; j++)
                {
                    var sign = ShuffleSign(left[i], right[j]);
                    if (sign == 0 || beta.Coefficients[j] == 0) continue;
                    result[SubsetIndex(Union(left[i], right[j]), n)] += sign * alpha.Coefficients[i] * beta.Coefficients[j];
                }
            }
        }
        return new(ApproximationStatus.Numerical, null, new ExteriorForm(n, degree, [.. result]), null, WedgeFormsMethod,
            Invariant($"The wedge of a {alpha.Degree}-form and a {beta.Degree}-form on R^{n} is a {degree}-form, computed in floating point."));
    }

    /// <summary>The wedge α∧β of a p-form and a q-form on the same Q^n, computed exactly with the shuffle sign.</summary>
    public static ExteriorResult Wedge(ExactExteriorForm alpha, ExactExteriorForm beta)
    {
        if (CheckForms(alpha.Dimension, alpha.Degree, alpha.Coefficients.Length, beta.Dimension, beta.Degree, beta.Coefficients.Length) is { } invalid) return invalid;
        var n = alpha.Dimension;
        var degree = alpha.Degree + beta.Degree;
        var result = Enumerable.Repeat(Rational.Zero, (int)Math.Max(0, Binomial(n, degree))).ToArray();
        if (result.Length > 0)
        {
            var left = alpha.Basis;
            var right = beta.Basis;
            for (var i = 0; i < left.Length; i++)
            {
                if (alpha.Coefficients[i] == Rational.Zero) continue;
                for (var j = 0; j < right.Length; j++)
                {
                    var sign = ShuffleSign(left[i], right[j]);
                    if (sign == 0 || beta.Coefficients[j] == Rational.Zero) continue;
                    var term = alpha.Coefficients[i] * beta.Coefficients[j];
                    var index = SubsetIndex(Union(left[i], right[j]), n);
                    result[index] = sign > 0 ? result[index] + term : result[index] - term;
                }
            }
        }
        return new(ApproximationStatus.Exact, null, null, new ExactExteriorForm(n, degree, [.. result]), WedgeFormsMethod,
            Invariant($"The wedge of a {alpha.Degree}-form and a {beta.Degree}-form on Q^{n} is a {degree}-form, computed exactly."));
    }

    private static ExteriorResult? CheckForms(int n, int p, int pCount, int m, int q, int qCount)
    {
        if (n != m || n < 1)
            return Refused(TensorDecompositionCodes.InvalidArgument, ApproximationStatus.Unverified, WedgeFormsMethod, "both forms must live on the same space of positive dimension.");
        if (p < 0 || q < 0 || pCount != Binomial(n, p) || qCount != Binomial(n, q))
            return Refused(TensorDecompositionCodes.InvalidArgument, ApproximationStatus.Unverified, WedgeFormsMethod, "a form must have C(n, k) coordinates for its degree k.");
        if (Binomial(n, p) > FormBasisLimit || Binomial(n, q) > FormBasisLimit || Binomial(n, p + q) > FormBasisLimit)
            return Refused(TensorDecompositionCodes.SizeLimit, ApproximationStatus.ResourceLimited, WedgeFormsMethod,
                Invariant($"a form space involved has dimension above the limit of {FormBasisLimit}."));
        return null;
    }

    // ---- Hodge star -------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The Hodge star of a k-form on Euclidean R^n with the standard orientation: ⋆e_I = sign(I, I^c) e_{I^c}. Applying it twice gives (-1)^(k(n-k)) times
    /// the form.
    /// </summary>
    public static ExteriorResult HodgeStar(ExteriorForm alpha)
    {
        if (CheckStar(alpha.Dimension, alpha.Degree, alpha.Coefficients.Length) is { } invalid) return invalid;
        var n = alpha.Dimension;
        var degree = n - alpha.Degree;
        var result = new double[Binomial(n, degree)];
        var basis = alpha.Basis;
        for (var i = 0; i < basis.Length; i++)
        {
            var complement = Complement(basis[i], n);
            result[SubsetIndex(complement, n)] = ShuffleSign(basis[i], complement) * alpha.Coefficients[i];
        }
        return new(ApproximationStatus.Numerical, null, new ExteriorForm(n, degree, [.. result]), null, HodgeMethod,
            Invariant($"The Hodge star of a {alpha.Degree}-form on R^{n} is a {degree}-form."));
    }

    /// <summary>The Hodge star of an exact k-form on Q^n with the Euclidean metric and the standard orientation.</summary>
    public static ExteriorResult HodgeStar(ExactExteriorForm alpha)
    {
        if (CheckStar(alpha.Dimension, alpha.Degree, alpha.Coefficients.Length) is { } invalid) return invalid;
        var n = alpha.Dimension;
        var degree = n - alpha.Degree;
        var result = new Rational[Binomial(n, degree)];
        var basis = alpha.Basis;
        for (var i = 0; i < basis.Length; i++)
        {
            var complement = Complement(basis[i], n);
            var c = alpha.Coefficients[i];
            result[SubsetIndex(complement, n)] = ShuffleSign(basis[i], complement) > 0 ? c : -c;
        }
        return new(ApproximationStatus.Exact, null, null, new ExactExteriorForm(n, degree, [.. result]), HodgeMethod,
            Invariant($"The Hodge star of a {alpha.Degree}-form on Q^{n} is a {degree}-form, computed exactly."));
    }

    private static ExteriorResult? CheckStar(int n, int k, int count)
    {
        if (n < 1 || k < 0 || k > n || count != Binomial(n, k))
            return Refused(TensorDecompositionCodes.InvalidArgument, ApproximationStatus.Unverified, HodgeMethod, "the form must have a degree between 0 and n and C(n, k) coordinates.");
        if (Binomial(n, k) > FormBasisLimit)
            return Refused(TensorDecompositionCodes.SizeLimit, ApproximationStatus.ResourceLimited, HodgeMethod,
                Invariant($"the space of {k}-forms has dimension above the limit of {FormBasisLimit}."));
        return null;
    }

    private static ExteriorResult Refused(string code, ApproximationStatus status, string method, string reason) => new(status, code, null, null, method, code + ": " + reason);

    private static string Invariant(FormattableString text) => text.ToString(CultureInfo.InvariantCulture);
}
