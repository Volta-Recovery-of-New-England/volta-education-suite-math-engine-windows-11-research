using System.Collections.Immutable;
using System.Globalization;
using VoltaMathEngine.NumericalMethods.Approximation;

namespace VoltaMathEngine.LinearAlgebra;

/// <summary>Codes for tensor decomposition and exterior algebra requests that are refused. Each refusal message starts with its code followed by ": ".</summary>
public static class TensorDecompositionCodes
{
    /// <summary>
    /// The rank of a tensor was requested. Deciding tensor rank is NP-hard over the reals and the rationals (Håstad; Hillar and Lim), so no method for it is
    /// offered. A CP decomposition at a stated rank and the multilinear ranks from the HOSVD are offered instead.
    /// </summary>
    public const string TensorRankDetermination = "unsupported:tensor-rank-determination";

    /// <summary>A one-sided Jacobi SVD of an unfolding did not converge within its sweep bound.</summary>
    public const string SvdNoConvergence = "unsupported:tensor-svd-no-convergence";

    /// <summary>A request above a size limit of this implementation.</summary>
    public const string SizeLimit = ApproximationCodes.SizeLimit;

    /// <summary>A malformed request: a wrong order, shape, rank, tolerance or degree.</summary>
    public const string InvalidArgument = ApproximationCodes.InvalidArgument;

    /// <summary>An entry is not a finite number.</summary>
    public const string NonFiniteValue = ApproximationCodes.NonFiniteValue;
}

/// <summary>
/// A higher-order SVD (Tucker decomposition by the method of de Lathauwer, De Moor and Vandewalle), possibly truncated, with its measured properties.
/// The factor of mode n holds the leading left singular vectors of the mode-n unfolding, and the core is S = X ×₁ U₁ᵀ ×₂ … ×_d U_dᵀ. The all-orthogonality,
/// ordering and full reconstruction figures are measured on the full (untruncated) core; the error figures describe the truncation.
/// </summary>
/// <param name="Status">Numerical when every measured check passed, unverified when one failed, or the status of the refusal. Never certified.</param>
/// <param name="Refusal">The refusal code, or null when a decomposition was produced.</param>
/// <param name="Core">The core tensor of shape R₁×…×R_d, where R_n are <see cref="Ranks"/>.</param>
/// <param name="Factors">The factor matrices, I_n×R_n with orthonormal columns.</param>
/// <param name="ModeSingularValues">For each mode, all I_n singular values of the unfolding in non-increasing order, padded with zeros.</param>
/// <param name="MultilinearRanks">For each mode, the number of singular values above <see cref="RankThreshold"/>.</param>
/// <param name="RankThreshold">The threshold the multilinear ranks used: the tolerance applied to the Frobenius norm of the tensor.</param>
/// <param name="Ranks">The ranks kept in each mode.</param>
/// <param name="FrobeniusNorm">The Frobenius norm of the tensor.</param>
/// <param name="ReconstructionError">The measured ‖X - X̂‖ of the (possibly truncated) decomposition.</param>
/// <param name="RelativeReconstructionError">The measured ‖X - X̂‖ / ‖X‖.</param>
/// <param name="ErrorBound">The square root of the sum over modes of the squared discarded singular values, which bounds ‖X - X̂‖.</param>
/// <param name="BestErrorLowerBound">The largest discarded tail of a single mode, which is no larger than the error of the best approximation at these ranks.</param>
/// <param name="FullReconstructionError">The measured relative reconstruction error of the full HOSVD.</param>
/// <param name="AllOrthogonality">The largest |⟨S_{i_n=a}, S_{i_n=b}⟩| over modes and a ≠ b for the full core, divided by ‖X‖².</param>
/// <param name="SliceNormDeviation">The largest |‖S_{i_n=a}‖ - σ_a^(n)| over modes and a for the full core, divided by ‖X‖.</param>
/// <param name="OrderingHolds">True when the slice norms of the full core are non-increasing in every mode, up to 1e-12‖X‖.</param>
/// <param name="FactorOrthonormality">The largest ‖UᵀU - I‖_F over the full factor matrices.</param>
/// <param name="Caveats">Checks that failed.</param>
/// <param name="Method">The algorithm and the unfolding convention.</param>
/// <param name="Message">A summary, or for a refusal the code followed by the reason.</param>
public sealed record HosvdResult(
    ApproximationStatus Status,
    string? Refusal,
    Tensor? Core,
    ImmutableArray<DenseMatrix> Factors,
    ImmutableArray<ImmutableArray<double>> ModeSingularValues,
    ImmutableArray<int> MultilinearRanks,
    double RankThreshold,
    ImmutableArray<int> Ranks,
    double FrobeniusNorm,
    double ReconstructionError,
    double RelativeReconstructionError,
    double ErrorBound,
    double BestErrorLowerBound,
    double FullReconstructionError,
    double AllOrthogonality,
    double SliceNormDeviation,
    bool OrderingHolds,
    double FactorOrthonormality,
    ImmutableArray<string> Caveats,
    string Method,
    string Message)
{
    /// <summary>True when no decomposition was produced.</summary>
    public bool IsRefused => Refusal is not null;
}

/// <summary>
/// A tensor train (TT) decomposition by the TT-SVD algorithm of Oseledets. Core k has shape r_{k-1}×n_k×r_k with r_0 = r_d = 1, and
/// X[i_1, …, i_d] = G_1[0, i_1, :] G_2[:, i_2, :] … G_d[:, i_d, 0].
/// </summary>
/// <param name="Status">Numerical when the measured error is within the bound, unverified otherwise, or the status of the refusal. Never certified.</param>
/// <param name="Refusal">The refusal code, or null when a decomposition was produced.</param>
/// <param name="Cores">The d cores.</param>
/// <param name="Ranks">The d + 1 TT ranks r_0, …, r_d.</param>
/// <param name="Epsilon">The requested relative accuracy ε.</param>
/// <param name="TruncationThreshold">The per-step threshold δ = ε‖X‖ / √(d - 1).</param>
/// <param name="ErrorBound">The guaranteed bound ε‖X‖.</param>
/// <param name="DiscardedBound">The square root of the sum of the squared discarded singular values over all steps, which is at most ε‖X‖ and bounds the error.</param>
/// <param name="ActualError">The measured ‖X - X_TT‖ from the reconstructed train.</param>
/// <param name="RelativeError">The measured ‖X - X_TT‖ / ‖X‖.</param>
/// <param name="FrobeniusNorm">The Frobenius norm of the tensor.</param>
/// <param name="StepSingularValues">The singular values of the unfolding at each of the d - 1 steps.</param>
/// <param name="ParameterCount">The number of entries in all cores.</param>
/// <param name="Method">The algorithm and the reshaping convention.</param>
/// <param name="Message">A summary, or for a refusal the code followed by the reason.</param>
public sealed record TensorTrainResult(
    ApproximationStatus Status,
    string? Refusal,
    ImmutableArray<Tensor> Cores,
    ImmutableArray<int> Ranks,
    double Epsilon,
    double TruncationThreshold,
    double ErrorBound,
    double DiscardedBound,
    double ActualError,
    double RelativeError,
    double FrobeniusNorm,
    ImmutableArray<ImmutableArray<double>> StepSingularValues,
    long ParameterCount,
    string Method,
    string Message)
{
    /// <summary>True when no decomposition was produced.</summary>
    public bool IsRefused => Refusal is not null;
}

/// <summary>How a CP-ALS run ended.</summary>
public enum CpAlsState
{
    /// <summary>The change in fit between two sweeps fell below the tolerance, or the residual reached zero.</summary>
    Converged,
    /// <summary>The iteration limit was reached first.</summary>
    IterationLimit,
}

/// <summary>
/// Measurements that detect a degenerate CP fit, where two or more components grow without bound while cancelling each other. This happens when the
/// tensor has no best rank-R approximation (de Silva and Lim), as for a tensor of border rank below its rank.
/// </summary>
/// <param name="Congruence">The R×R matrix of Tucker congruence coefficients: entry (r, s) is the product over modes of the cosines between column r and column s.</param>
/// <param name="MinimumCongruence">The smallest off-diagonal congruence, or 1 when R = 1.</param>
/// <param name="MostNegativePair">The 0-based components of <see cref="MinimumCongruence"/>, or (0, 0) when R = 1.</param>
/// <param name="ComponentNorms">The weights λ_r, which are the norms of the rank-one components.</param>
/// <param name="NormGrowth">The largest weight at the end divided by the largest weight halfway through the run, at sweep ⌈iterations / 2⌉.</param>
/// <param name="CancellationRatio">The sum of the weights divided by the norm of the model. It is at most √R for orthogonal components and grows without bound in a degenerate fit.</param>
/// <param name="DivergingComponents">True when <see cref="MinimumCongruence"/> is below <see cref="TensorDecompositions.DivergingCongruence"/> and the weights grew over the second half of the run (<see cref="NormGrowth"/> above <see cref="TensorDecompositions.DivergingNormGrowth"/>).</param>
/// <param name="Summary">One sentence on what was found.</param>
public sealed record CpDegeneracyDiagnostics(
    DenseMatrix Congruence,
    double MinimumCongruence,
    (int First, int Second) MostNegativePair,
    ImmutableArray<double> ComponentNorms,
    double NormGrowth,
    double CancellationRatio,
    bool DivergingComponents,
    string Summary);

/// <summary>
/// A CP (CANDECOMP/PARAFAC) decomposition at a given rank R by alternating least squares, X ≈ Σ_r λ_r a_r⁽¹⁾∘…∘a_r⁽ᵈ⁾ with unit-norm columns and
/// nonnegative weights. The fit is a measured figure, not a bound.
/// </summary>
/// <param name="Status">Numerical for a converged run without degeneracy, unverified for a degenerate run, resource-limited when the iteration limit was reached without degeneracy, or the status of the refusal. Never certified.</param>
/// <param name="Refusal">The refusal code, or null when a decomposition was produced.</param>
/// <param name="Rank">The requested rank R.</param>
/// <param name="Weights">The weights λ_r, nonnegative; signs are carried by the factors.</param>
/// <param name="Factors">The factor matrices, I_n×R with unit-norm columns (a column is zero only when its weight is zero).</param>
/// <param name="Fit">The measured fit 1 - ‖X - X̂‖ / ‖X‖, with X̂ reconstructed explicitly.</param>
/// <param name="RelativeError">The measured ‖X - X̂‖ / ‖X‖.</param>
/// <param name="Iterations">The number of ALS sweeps run.</param>
/// <param name="State">How the run ended.</param>
/// <param name="FitHistory">The fit after each sweep.</param>
/// <param name="ReseededColumns">How many times a column that collapsed to zero was replaced by the deterministic fill vector.</param>
/// <param name="Diagnostics">The degeneracy measurements.</param>
/// <param name="Notes">Sentences on the start, the reseeding and any degeneracy.</param>
/// <param name="Method">The algorithm.</param>
/// <param name="Message">A summary, or for a refusal the code followed by the reason.</param>
public sealed record CpResult(
    ApproximationStatus Status,
    string? Refusal,
    int Rank,
    ImmutableArray<double> Weights,
    ImmutableArray<DenseMatrix> Factors,
    double Fit,
    double RelativeError,
    int Iterations,
    CpAlsState State,
    ImmutableArray<double> FitHistory,
    int ReseededColumns,
    CpDegeneracyDiagnostics? Diagnostics,
    ImmutableArray<string> Notes,
    string Method,
    string Message)
{
    /// <summary>True when no decomposition was produced.</summary>
    public bool IsRefused => Refusal is not null;

    /// <summary>True when the run ended by convergence.</summary>
    public bool Converged => State == CpAlsState.Converged;
}

/// <summary>The answer to a request for the rank of a tensor, which is always a refusal.</summary>
/// <param name="Status">Unverified: nothing was computed.</param>
/// <param name="Refusal">Always <see cref="TensorDecompositionCodes.TensorRankDetermination"/>.</param>
/// <param name="Message">The code followed by the reason and the alternatives.</param>
public sealed record TensorRankResult(ApproximationStatus Status, string Refusal, string Message);

/// <summary>
/// Decompositions of dense real tensors: the higher-order SVD and its truncation, the tensor train SVD and the CP decomposition by alternating least
/// squares, with the unfolding, folding, mode product and Khatri-Rao product they rest on.
/// <para>
/// Unfolding convention (Kolda and Bader): the mode-n unfolding X_(n) has I_n rows, and entry (i_1, …, i_d) goes to row i_n and column
/// Σ_{k≠n} i_k J_k with J_k = Π_{m&lt;k, m≠n} I_m (0-based), so the earliest remaining index varies fastest along a row. For the 3×4×2 tensor with frontal
/// slices [[1,4,7,10],[2,5,8,11],[3,6,9,12]] and [[13,…,22],[14,…,23],[15,…,24]] the mode-1 unfolding is
/// [[1,4,7,10,13,16,19,22],[2,5,8,11,14,17,20,23],[3,6,9,12,15,18,21,24]]. The <see cref="Tensor"/> type itself stores entries row-major.
/// </para>
/// <para>
/// Every SVD here is a one-sided Jacobi SVD applied to the shorter side of the unfolding, so the conditioning is never squared by forming a Gram
/// matrix. The shorter side of every unfolding is limited to <see cref="SvdSideLimit"/>, and each mode dimension of a HOSVD or CP input to
/// <see cref="ModeDimensionLimit"/>, because the factors are dense matrices. No random number generator is used anywhere: CP-ALS starts from the HOSVD
/// factors and fills extra columns from a fixed Weyl sequence. Tensor rank determination is not offered (<see cref="TensorRank"/>).
/// </para>
/// </summary>
public static class TensorDecompositions
{
    private const double Epsilon = 2.220446049250313e-16;

    /// <summary>The largest mode dimension a HOSVD or CP input may have, which is the dense matrix bound.</summary>
    public const int ModeDimensionLimit = 256;

    /// <summary>The largest length of the shorter side of any unfolding passed to the Jacobi SVD.</summary>
    public const int SvdSideLimit = 256;

    /// <summary>The largest CP rank, which is the dense matrix bound on the columns of a factor.</summary>
    public const int CpRankLimit = 256;

    /// <summary>The default iteration limit of CP-ALS.</summary>
    public const int DefaultCpIterations = 1000;

    /// <summary>The default CP-ALS tolerance on the change in fit between sweeps.</summary>
    public const double DefaultCpTolerance = 1e-13;

    /// <summary>The congruence below which a pair of components counts as cancelling.</summary>
    public const double DivergingCongruence = -0.85;

    /// <summary>The growth of the largest weight over the second half of a run above which the weights count as growing.</summary>
    public const double DivergingNormGrowth = 1.01;

    /// <summary>The allowance for rounding when a measured error is compared with its bound, as a multiple of ‖X‖.</summary>
    public const double RoundingAllowance = 1e-12;

    /// <summary>
    /// A CP column whose norm after an update is at most this multiple of ‖X‖ counts as collapsed and is replaced by its fill vector, so that a column
    /// that is zero in exact arithmetic is not normalized out of rounding noise into an arbitrary direction.
    /// </summary>
    public const double CollapseTolerance = 1e-12;

    private const double CheckBound = 1e-10;
    private const int SweepLimit = 60;

    /// <summary>The unfolding convention, as stated in results.</summary>
    public const string UnfoldingConvention =
        "Kolda-Bader mode-n unfolding: entry (i_1, …, i_d) goes to row i_n and column Σ_{k≠n} i_k J_k with J_k = Π_{m<k, m≠n} I_m, so the earliest remaining index varies fastest";

    /// <summary>The message of the tensor rank refusal.</summary>
    public const string TensorRankRefusalMessage = TensorDecompositionCodes.TensorRankDetermination +
        ": the rank of a tensor is not computed, because deciding it is NP-hard over the reals and the rationals (Håstad; Hillar and Lim). A CP decomposition at a stated rank, with its measured fit, and the multilinear ranks from the HOSVD are offered instead.";

    private const string HosvdMethod = "higher-order SVD (de Lathauwer, De Moor and Vandewalle) by one-sided Jacobi SVDs of the mode-n unfoldings";
    private const string TtMethod = "TT-SVD (Oseledets) by sequential δ-truncated one-sided Jacobi SVDs of row-major reshapings";
    private const string CpMethod = "CP alternating least squares with the Khatri-Rao product and the Hadamard product of Gram matrices, solved by pseudoinverse, columns normalized each update";

    // ---- tensor rank --------------------------------------------------------------------------------------------------------------------------

    /// <summary>Refuses to compute the rank of a tensor, with <see cref="TensorDecompositionCodes.TensorRankDetermination"/>. Nothing is computed.</summary>
    public static TensorRankResult TensorRank(Tensor x)
    {
        ArgumentNullException.ThrowIfNull(x);
        return new(ApproximationStatus.Unverified, TensorDecompositionCodes.TensorRankDetermination, TensorRankRefusalMessage);
    }

    // ---- unfolding, folding and products ------------------------------------------------------------------------------------------------------

    /// <summary>The mode-n unfolding (0-based mode) as a rank-2 tensor of shape I_n × (N / I_n), in the Kolda-Bader column order.</summary>
    public static Tensor Unfold(Tensor x, int mode)
    {
        if (mode < 0 || mode >= x.Rank) throw new ArgumentOutOfRangeException(nameof(mode), "The mode must be an axis of the tensor.");
        var shape = x.Shape.ToArray();
        var columns = shape[mode] == 0 ? 0 : x.Length / shape[mode];
        return new([shape[mode], columns], UnfoldData(x.Data, shape, mode));
    }

    /// <summary>Folds a mode-n unfolding back into a tensor of the given shape; the inverse of <see cref="Unfold"/>.</summary>
    public static Tensor Fold(Tensor unfolded, int mode, IReadOnlyList<int> shape)
    {
        var dims = shape.ToArray();
        if (mode < 0 || mode >= dims.Length) throw new ArgumentOutOfRangeException(nameof(mode), "The mode must be an axis of the shape.");
        var count = dims.Aggregate(1L, static (p, d) => p * d);
        if (unfolded.Rank != 2 || unfolded.Shape[0] != dims[mode] || (long)unfolded.Shape[0] * unfolded.Shape[1] != count)
            throw new ArgumentException("The unfolding does not match the shape and mode.");
        var data = new double[count];
        var source = unfolded.Data;
        var map = UnfoldMap(dims, mode);
        for (var offset = 0; offset < data.Length; offset++) data[offset] = source[map[offset]];
        return new(dims, data);
    }

    /// <summary>
    /// The mode-n product X ×_n U (0-based mode) with a J×I_n matrix U, which replaces axis n by an axis of length J: (X ×_n U)_(n) = U X_(n). With
    /// <paramref name="transpose"/> the product is with Uᵀ.
    /// </summary>
    public static Tensor ModeProduct(Tensor x, DenseMatrix u, int mode, bool transpose = false)
    {
        if (mode < 0 || mode >= x.Rank) throw new ArgumentOutOfRangeException(nameof(mode), "The mode must be an axis of the tensor.");
        var inner = transpose ? u.Rows : u.Columns;
        var outer = transpose ? u.Columns : u.Rows;
        if (inner != x.Shape[mode]) throw new ArgumentException(Invariant($"The matrix must have {x.Shape[mode]} {(transpose ? "rows" : "columns")} to multiply mode {mode}."));
        var shape = x.Shape.ToArray();
        var result = ModeProductData(x.Data, shape, mode, outer, (j, i) => transpose ? u[i, j] : u[j, i]);
        shape[mode] = outer;
        return new(shape, result);
    }

    /// <summary>
    /// The Khatri-Rao (columnwise Kronecker) product of matrices with a common number of columns R, as a rank-2 tensor of shape (Π I_k) × R. Column r is
    /// a_r⁽¹⁾ ⊗ a_r⁽²⁾ ⊗ …, so the index of the first matrix varies slowest. With the factors listed from the last mode down, it is the matrix with
    /// X_(n) = A_n diag(λ) (A_d ⊙ … ⊙ A_{n+1} ⊙ A_{n-1} ⊙ … ⊙ A_1)ᵀ under the Kolda-Bader unfolding.
    /// </summary>
    public static Tensor KhatriRao(IReadOnlyList<DenseMatrix> matrices)
    {
        if (matrices.Count == 0) throw new ArgumentException("At least one matrix is needed.");
        var r = matrices[0].Columns;
        if (matrices.Any(m => m.Columns != r)) throw new ArgumentException("Every matrix must have the same number of columns.");
        var rows = matrices.Aggregate(1L, static (p, m) => p * m.Rows);
        if (rows * r > LinearResourceProfile.Standard.MaximumTensorElements) throw new ArgumentException("The Khatri-Rao product has more entries than the tensor bound.");
        return new([(int)rows, r], KhatriRaoData(matrices, r));
    }

    /// <summary>Reconstructs a Tucker model S ×₁ U₁ ×₂ … ×_d U_d from a core and its factors.</summary>
    public static Tensor TuckerReconstruct(Tensor core, IReadOnlyList<DenseMatrix> factors)
    {
        if (factors.Count != core.Rank) throw new ArgumentException("There must be one factor per mode of the core.");
        var result = core;
        for (var n = 0; n < factors.Count; n++) result = ModeProduct(result, factors[n], n);
        return result;
    }

    /// <summary>Reconstructs the full tensor from tensor train cores of shapes r_{k-1}×n_k×r_k with r_0 = r_d = 1.</summary>
    public static Tensor TensorTrainReconstruct(IReadOnlyList<Tensor> cores)
    {
        if (cores.Count == 0 || cores.Any(static c => c.Rank != 3)) throw new ArgumentException("Every core must have rank 3.");
        if (cores[0].Shape[0] != 1 || cores[^1].Shape[2] != 1) throw new ArgumentException("The boundary ranks must be 1.");
        for (var k = 1; k < cores.Count; k++)
            if (cores[k].Shape[0] != cores[k - 1].Shape[2]) throw new ArgumentException(Invariant($"Core {k} does not connect to core {k - 1}."));
        var current = cores[0].Data.ToArray();
        long rows = cores[0].Shape[1];
        var rank = cores[0].Shape[2];
        for (var k = 1; k < cores.Count; k++)
        {
            var n = cores[k].Shape[1];
            var next = cores[k].Shape[2];
            var g = cores[k].Data;
            if (rows * n * next > LinearResourceProfile.Standard.MaximumTensorElements) throw new ArgumentException("The reconstruction has more entries than the tensor bound.");
            var product = new double[rows * n * next];
            for (long p = 0; p < rows; p++)
                for (var a = 0; a < rank; a++)
                {
                    var m = current[p * rank + a];
                    if (m == 0) continue;
                    for (var i = 0; i < n; i++)
                    {
                        var target = (p * n + i) * next;
                        var source = (a * n + i) * next;
                        for (var b = 0; b < next; b++) product[target + b] += m * g[(int)source + b];
                    }
                }
            current = product;
            rows *= n;
            rank = next;
        }
        return new(cores.Select(static c => c.Shape[1]).ToArray(), current);
    }

    /// <summary>Reconstructs Σ_r λ_r a_r⁽¹⁾∘…∘a_r⁽ᵈ⁾ from CP weights and factors.</summary>
    public static Tensor CpReconstruct(IReadOnlyList<double> weights, IReadOnlyList<DenseMatrix> factors)
    {
        if (factors.Count == 0 || factors.Any(f => f.Columns != weights.Count)) throw new ArgumentException("Every factor must have one column per weight.");
        var shape = factors.Select(static f => f.Rows).ToArray();
        return new(shape, CpReconstructData(weights, factors, shape));
    }

    // ---- HOSVD -------------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The higher-order SVD of a tensor of order at least 2, truncated to <paramref name="ranks"/> when they are given (each between 1 and I_n) and full
    /// otherwise. The multilinear ranks count the mode singular values above <paramref name="tolerance"/> applied to ‖X‖ (default
    /// <see cref="LinearTolerance.Standard"/>). The truncation error is measured and compared with the bound √(Σ_n Σ_{i&gt;R_n} σ_i⁽ⁿ⁾²), which is at most √d
    /// times the error of the best approximation at those ranks.
    /// </summary>
    public static HosvdResult Hosvd(Tensor x, IReadOnlyList<int>? ranks = null, LinearTolerance? tolerance = null)
    {
        tolerance ??= LinearTolerance.Standard;
        if (CheckTensor(x, ModeDimensionLimit) is { } invalid) return HosvdRefused(invalid.Code, invalid.Status, invalid.Reason);
        var d = x.Rank;
        var shape = x.Shape.ToArray();
        if (ranks is not null && (ranks.Count != d || ranks.Where((r, n) => r < 1 || r > shape[n]).Any()))
            return HosvdRefused(TensorDecompositionCodes.InvalidArgument, ApproximationStatus.Unverified, "there must be one rank per mode, each between 1 and the mode dimension.");
        var kept = ranks is null ? shape : ranks.ToArray();
        var norm = Norm(x.Data);

        var fullFactors = new DenseMatrix[d];
        var singular = new ImmutableArray<double>[d];
        for (var n = 0; n < d; n++)
        {
            var columns = x.Length / shape[n];
            var svd = LeftSvd(UnfoldData(x.Data, shape, n), shape[n], columns, complete: true);
            if (svd is null)
                return HosvdRefused(TensorDecompositionCodes.SvdNoConvergence, ApproximationStatus.ResourceLimited,
                    Invariant($"the Jacobi SVD of the mode-{n + 1} unfolding did not converge within {SweepLimit} sweeps."));
            fullFactors[n] = svd.Value.U;
            singular[n] = svd.Value.Sigma;
        }
        var threshold = tolerance.Threshold(norm);
        var multilinear = singular.Select(s => s.Count(v => v > threshold)).ToImmutableArray();

        // the full core and its measured properties
        var fullCore = x;
        for (var n = 0; n < d; n++) fullCore = ModeProduct(fullCore, fullFactors[n], n, transpose: true);
        var fullError = Norm(Subtract(x.Data, TuckerReconstruct(fullCore, fullFactors).Data));
        var scale = Math.Max(norm, double.Epsilon);
        double allOrthogonality = 0, sliceDeviation = 0;
        var ordered = true;
        for (var n = 0; n < d; n++)
        {
            var gram = SliceGram(fullCore, n);
            var sliceNorms = Enumerable.Range(0, shape[n]).Select(a => Math.Sqrt(Math.Max(0, gram[a, a]))).ToArray();
            for (var a = 0; a < shape[n]; a++)
            {
                for (var b = 0; b < shape[n]; b++) if (a != b) allOrthogonality = Math.Max(allOrthogonality, norm > 0 ? Math.Abs(gram[a, b]) / norm / norm : Math.Abs(gram[a, b]));
                sliceDeviation = Math.Max(sliceDeviation, Math.Abs(sliceNorms[a] - singular[n][a]) / scale);
                if (a > 0 && sliceNorms[a] > sliceNorms[a - 1] + RoundingAllowance * norm) ordered = false;
            }
        }
        var orthonormality = fullFactors.Max(static u => (u.Transpose() * u - DenseMatrix.Identity(u.Columns)).FrobeniusNorm());

        // the truncation
        var factors = fullFactors.Select((u, n) => kept[n] == shape[n] ? u : Columns(u, kept[n])).ToArray();
        var core = x;
        for (var n = 0; n < d; n++) core = ModeProduct(core, factors[n], n, transpose: true);
        var error = Norm(Subtract(x.Data, TuckerReconstruct(core, factors).Data));
        var tails = singular.Select((s, n) => s.Skip(kept[n]).Sum(static v => v * v)).ToArray();
        var bound = Math.Sqrt(tails.Sum());
        var lower = Math.Sqrt(tails.Max());

        var caveats = new List<string>();
        if (fullError / scale > CheckBound) caveats.Add(Invariant($"The full HOSVD reconstructs the tensor only to a relative error of {fullError / scale:G3}."));
        if (orthonormality > CheckBound) caveats.Add(Invariant($"A factor matrix departs from orthonormality by {orthonormality:G3}."));
        if (allOrthogonality > CheckBound) caveats.Add(Invariant($"The core slices are orthogonal only to {allOrthogonality:G3} relative to ‖X‖²."));
        if (!ordered) caveats.Add("The slice norms of the core are not non-increasing.");
        if (error > bound + RoundingAllowance * norm) caveats.Add(Invariant($"The measured error {error:G6} exceeds the bound {bound:G6}."));
        var status = caveats.Count == 0 ? ApproximationStatus.Numerical : ApproximationStatus.Unverified;
        var message = Invariant($"HOSVD of a {string.Join("×", shape)} tensor at ranks ({string.Join(", ", kept)}): measured error {error:G6} against the bound {bound:G6}; multilinear ranks ({string.Join(", ", multilinear)}) at threshold {threshold:G3}.");
        return new(status, null, core, [.. factors], [.. singular], multilinear, threshold, [.. kept], norm, error, error / scale, bound, lower,
            fullError / scale, allOrthogonality, sliceDeviation, ordered, orthonormality, [.. caveats], HosvdMethod + "; " + UnfoldingConvention, message);
    }

    private static HosvdResult HosvdRefused(string code, ApproximationStatus status, string reason)
        => new(status, code, null, [], [], [], double.NaN, [], double.NaN, double.NaN, double.NaN, double.NaN, double.NaN, double.NaN, double.NaN, double.NaN,
            false, double.NaN, [], HosvdMethod, code + ": " + reason);

    /// <summary>The Gram matrix of the slices of a tensor along one mode: entry (a, b) is ⟨S_{i_n=a}, S_{i_n=b}⟩.</summary>
    private static double[,] SliceGram(Tensor s, int mode)
    {
        var shape = s.Shape.ToArray();
        var unfolded = UnfoldData(s.Data, shape, mode);
        var m = shape[mode];
        var columns = s.Length / m;
        var gram = new double[m, m];
        for (var a = 0; a < m; a++)
            for (var b = a; b < m; b++)
            {
                double sum = 0;
                for (var j = 0; j < columns; j++) sum += unfolded[a * columns + j] * unfolded[b * columns + j];
                gram[a, b] = sum;
                gram[b, a] = sum;
            }
        return gram;
    }

    // ---- TT-SVD ------------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The TT-SVD of a tensor of order at least 2 at relative accuracy ε ≥ 0. Step k reshapes the remainder row-major into an (r_{k-1} n_k) × (rest)
    /// matrix and keeps the smallest rank r_k whose discarded singular values have a root sum of squares at most δ = ε‖X‖ / √(d - 1), so
    /// ‖X - X_TT‖ ≤ ε‖X‖. The error of the returned train is measured by reconstructing it.
    /// </summary>
    public static TensorTrainResult TensorTrainSvd(Tensor x, double epsilon)
    {
        if (CheckTensor(x, int.MaxValue) is { } invalid) return TtRefused(epsilon, invalid.Code, invalid.Status, invalid.Reason);
        if (!double.IsFinite(epsilon) || epsilon < 0)
            return TtRefused(epsilon, TensorDecompositionCodes.InvalidArgument, ApproximationStatus.Unverified, "ε must be a finite nonnegative number.");
        var d = x.Rank;
        var shape = x.Shape.ToArray();
        var norm = Norm(x.Data);
        var delta = epsilon * norm / Math.Sqrt(d - 1);
        var cores = new List<Tensor>();
        var ranks = new List<int> { 1 };
        var steps = new List<ImmutableArray<double>>();
        double discarded = 0;
        var remainder = x.Data.ToArray();
        for (var k = 0; k < d - 1; k++)
        {
            var rows = ranks[^1] * shape[k];
            var columns = remainder.Length / rows;
            if (Math.Min(rows, columns) > SvdSideLimit)
                return TtRefused(epsilon, TensorDecompositionCodes.SizeLimit, ApproximationStatus.ResourceLimited,
                    Invariant($"the step-{k + 1} unfolding is {rows}×{columns}; its shorter side is above the limit of {SvdSideLimit}."));
            var svd = LeftSvd(remainder, rows, columns, complete: false);
            if (svd is null)
                return TtRefused(epsilon, TensorDecompositionCodes.SvdNoConvergence, ApproximationStatus.ResourceLimited,
                    Invariant($"the Jacobi SVD at step {k + 1} did not converge within {SweepLimit} sweeps."));
            var sigma = svd.Value.Sigma;
            steps.Add(sigma);
            // the smallest r >= 1 whose tail root sum of squares is at most delta
            var r = sigma.Length;
            double tail = 0;
            while (r > 1 && Math.Sqrt(tail + sigma[r - 1] * sigma[r - 1]) <= delta) { tail += sigma[r - 1] * sigma[r - 1]; r--; }
            discarded += tail;
            var u = svd.Value.U;
            var coreData = new double[rows * r];
            for (var i = 0; i < rows; i++) for (var b = 0; b < r; b++) coreData[i * r + b] = u[i, b];
            cores.Add(new Tensor([ranks[^1], shape[k], r], coreData));
            // the next remainder is U_rᵀ times the current one: r × columns, row-major
            var next = new double[r * columns];
            for (var b = 0; b < r; b++)
                for (var i = 0; i < rows; i++)
                {
                    var w = u[i, b];
                    if (w == 0) continue;
                    for (var j = 0; j < columns; j++) next[b * columns + j] += w * remainder[i * columns + j];
                }
            remainder = next;
            ranks.Add(r);
        }
        cores.Add(new Tensor([ranks[^1], shape[d - 1], 1], remainder));
        ranks.Add(1);
        var approximation = TensorTrainReconstruct(cores);
        var error = Norm(Subtract(x.Data, approximation.Data));
        var bound = epsilon * norm;
        var discardedBound = Math.Sqrt(discarded);
        var status = error <= bound + RoundingAllowance * norm ? ApproximationStatus.Numerical : ApproximationStatus.Unverified;
        var parameters = cores.Sum(static c => (long)c.Length);
        var message = Invariant($"TT-SVD of a {string.Join("×", shape)} tensor at ε = {epsilon:G3}: TT ranks ({string.Join(", ", ranks)}), measured error {error:G6} against the bound ε‖X‖ = {bound:G6}.")
            + (status == ApproximationStatus.Numerical ? "" : " The measured error exceeds the bound.");
        return new(status, null, [.. cores], [.. ranks], epsilon, delta, bound, discardedBound, error, norm == 0 ? 0 : error / norm, norm, [.. steps], parameters,
            TtMethod, message);
    }

    private static TensorTrainResult TtRefused(double epsilon, string code, ApproximationStatus status, string reason)
        => new(status, code, [], [], epsilon, double.NaN, double.NaN, double.NaN, double.NaN, double.NaN, double.NaN, [], 0, TtMethod, code + ": " + reason);

    // ---- CP-ALS ------------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The CP decomposition of a nonzero tensor of order at least 2 at rank R by alternating least squares. Each update of mode n sets
    /// A_n = X_(n) (A_d ⊙ … ⊙ A_{n+1} ⊙ A_{n-1} ⊙ … ⊙ A_1) V⁺ with V the Hadamard product of the Gram matrices A_mᵀA_m over m ≠ n, then normalizes the
    /// columns into the weights. The start is the leading R left singular vectors of each unfolding (the HOSVD factors), with columns beyond I_n filled
    /// from a fixed Weyl sequence, unless <paramref name="initialFactors"/> are given. A column that collapses to zero is replaced by its fill vector and
    /// counted; a column counts as collapsed when its norm is at most <see cref="CollapseTolerance"/> times ‖X‖. The run stops when the fit changes by less than <paramref name="tolerance"/> or after <paramref name="maximumIterations"/> sweeps.
    /// <para>
    /// A run whose components diverge (<see cref="CpDegeneracyDiagnostics.DivergingComponents"/>) is unverified, even when it also reached the iteration
    /// limit, because the best rank-R approximation may not exist (de Silva and Lim); that is a property of the tensor, not a failure of the method. A
    /// run that reached the iteration limit without that sign is resource-limited, and a converged run is numerical. The fit is a measured figure; nothing
    /// is certified.
    /// </para>
    /// </summary>
    public static CpResult CpAls(Tensor x, int rank, int maximumIterations = DefaultCpIterations, double tolerance = DefaultCpTolerance,
        IReadOnlyList<DenseMatrix>? initialFactors = null)
    {
        if (CheckTensor(x, ModeDimensionLimit) is { } invalid) return CpRefused(rank, invalid.Code, invalid.Status, invalid.Reason);
        if (rank < 1 || rank > CpRankLimit)
            return CpRefused(rank, TensorDecompositionCodes.InvalidArgument, ApproximationStatus.Unverified, Invariant($"the rank must be between 1 and {CpRankLimit}."));
        if (maximumIterations < 1 || !double.IsFinite(tolerance) || tolerance < 0)
            return CpRefused(rank, TensorDecompositionCodes.InvalidArgument, ApproximationStatus.Unverified, "the iteration limit must be positive and the tolerance finite and nonnegative.");
        var d = x.Rank;
        var shape = x.Shape.ToArray();
        var norm = Norm(x.Data);
        if (norm == 0)
            return CpRefused(rank, TensorDecompositionCodes.InvalidArgument, ApproximationStatus.Unverified, "the zero tensor has no CP fit to measure, since the fit divides by ‖X‖.");
        var notes = new List<string>();

        var factors = new double[d][,];
        if (initialFactors is not null)
        {
            if (initialFactors.Count != d || initialFactors.Where((f, n) => f.Rows != shape[n] || f.Columns != rank).Any())
                return CpRefused(rank, TensorDecompositionCodes.InvalidArgument, ApproximationStatus.Unverified, Invariant($"there must be one initial factor per mode, I_n×{rank}."));
            for (var n = 0; n < d; n++) factors[n] = ToArray(initialFactors[n]);
            notes.Add("The run started from the given factors.");
        }
        else
        {
            for (var n = 0; n < d; n++)
            {
                var svd = LeftSvd(UnfoldData(x.Data, shape, n), shape[n], x.Length / shape[n], complete: true);
                if (svd is null)
                    return CpRefused(rank, TensorDecompositionCodes.SvdNoConvergence, ApproximationStatus.ResourceLimited,
                        Invariant($"the Jacobi SVD of the mode-{n + 1} unfolding did not converge within {SweepLimit} sweeps."));
                var a = new double[shape[n], rank];
                for (var r = 0; r < rank; r++)
                {
                    var column = r < shape[n] ? svd.Value.U.Column(r) : FillVector(n, r, shape[n]);
                    for (var i = 0; i < shape[n]; i++) a[i, r] = column[i];
                }
                factors[n] = a;
            }
            notes.Add(rank <= shape.Min()
                ? "The run started from the leading left singular vectors of each unfolding (the HOSVD factors)."
                : "The run started from the HOSVD factors, with columns beyond a mode dimension filled from a fixed Weyl sequence.");
        }

        var weights = new double[rank];
        var history = new List<double>();
        var maxWeights = new List<double>();
        var reseeded = 0;
        var state = CpAlsState.IterationLimit;
        var previousFit = double.NaN;
        var fit = double.NaN;
        var error = double.NaN;
        var iterations = 0;
        while (iterations < maximumIterations)
        {
            iterations++;
            for (var n = 0; n < d; n++)
            {
                var v = new double[rank, rank];
                for (var r = 0; r < rank; r++) for (var s = 0; s < rank; s++) v[r, s] = 1;
                for (var m = 0; m < d; m++)
                {
                    if (m == n) continue;
                    var a = factors[m];
                    for (var r = 0; r < rank; r++)
                        for (var s = r; s < rank; s++)
                        {
                            double dot = 0;
                            for (var i = 0; i < shape[m]; i++) dot += a[i, r] * a[i, s];
                            v[r, s] *= dot;
                            if (s != r) v[s, r] *= dot;
                        }
                }
                var mttkrp = Mttkrp(x.Data, shape, n, factors, rank);
                var pinv = DenseSpectral.PseudoInverse(new DenseMatrix(rank, rank, Flatten(v)));
                if (!pinv.IsOk)
                    return CpRefused(rank, TensorDecompositionCodes.SvdNoConvergence, ApproximationStatus.ResourceLimited,
                        "the pseudoinverse of the Hadamard product of Gram matrices could not be formed: " + pinv.Diagnostic);
                var p = pinv.Value!;
                var updated = new double[shape[n], rank];
                for (var i = 0; i < shape[n]; i++)
                    for (var r = 0; r < rank; r++)
                    {
                        double sum = 0;
                        for (var s = 0; s < rank; s++) sum += mttkrp[i * rank + s] * p[s, r];
                        updated[i, r] = sum;
                    }
                for (var r = 0; r < rank; r++)
                {
                    double squares = 0;
                    for (var i = 0; i < shape[n]; i++) squares += updated[i, r] * updated[i, r];
                    var length = Math.Sqrt(squares);
                    if (length > CollapseTolerance * norm && double.IsFinite(length))
                    {
                        for (var i = 0; i < shape[n]; i++) updated[i, r] /= length;
                        weights[r] = length;
                    }
                    else
                    {
                        var fill = FillVector(n, r, shape[n]);
                        for (var i = 0; i < shape[n]; i++) updated[i, r] = fill[i];
                        weights[r] = 0;
                        reseeded++;
                    }
                }
                factors[n] = updated;
            }
            var model = CpReconstructData(weights, factors.Select(static f => ToMatrix(f)).ToArray(), shape);
            error = Norm(Subtract(x.Data, model));
            fit = 1 - error / norm;
            history.Add(fit);
            maxWeights.Add(weights.Max());
            if (error == 0 || (iterations > 1 && Math.Abs(fit - previousFit) < tolerance)) { state = CpAlsState.Converged; break; }
            previousFit = fit;
        }

        var factorMatrices = factors.Select(static f => ToMatrix(f)).ToImmutableArray();
        var diagnostics = Diagnose(factors, weights, maxWeights, norm, CpReconstructData(weights, factorMatrices, shape));
        if (reseeded > 0) notes.Add(Invariant($"A column collapsed to zero {reseeded} time(s) and was replaced by its fill vector."));
        ApproximationStatus status;
        if (diagnostics.DivergingComponents)
        {
            status = ApproximationStatus.Unverified;
            notes.Add("Components diverge while cancelling each other, so a best rank-" + rank.ToString(CultureInfo.InvariantCulture)
                + " approximation may not exist (de Silva and Lim). This is a property of the tensor, not a failure of the method; the fit is a measured figure only.");
        }
        else status = state == CpAlsState.Converged ? ApproximationStatus.Numerical : ApproximationStatus.ResourceLimited;
        if (state == CpAlsState.IterationLimit) notes.Add(Invariant($"The iteration limit of {maximumIterations} sweeps was reached before the fit settled."));
        var message = Invariant($"CP-ALS at rank {rank} on a {string.Join("×", shape)} tensor: fit {fit:G12} after {iterations} sweeps, {(state == CpAlsState.Converged ? "converged" : "iteration limit reached")}. ")
            + diagnostics.Summary;
        return new(status, null, rank, [.. weights], factorMatrices, fit, error / norm, iterations, state, [.. history], reseeded, diagnostics, [.. notes], CpMethod, message);
    }

    private static CpResult CpRefused(int rank, string code, ApproximationStatus status, string reason)
        => new(status, code, rank, [], [], double.NaN, double.NaN, 0, CpAlsState.IterationLimit, [], 0, null, [], CpMethod, code + ": " + reason);

    private static CpDegeneracyDiagnostics Diagnose(double[][,] factors, double[] weights, List<double> maxWeights, double norm, double[] model)
    {
        var rank = weights.Length;
        var congruence = new double[rank * rank];
        var minimum = 1.0;
        var pair = (0, 0);
        for (var r = 0; r < rank; r++)
            for (var s = 0; s < rank; s++)
            {
                var product = 1.0;
                foreach (var a in factors)
                {
                    double dot = 0, rr = 0, ss = 0;
                    for (var i = 0; i < a.GetLength(0); i++) { dot += a[i, r] * a[i, s]; rr += a[i, r] * a[i, r]; ss += a[i, s] * a[i, s]; }
                    product *= rr == 0 || ss == 0 ? 0 : dot / Math.Sqrt(rr * ss);
                }
                congruence[r * rank + s] = product;
                if (r < s && product < minimum) { minimum = product; pair = (r, s); }
            }
        var half = maxWeights[(maxWeights.Count - 1) / 2];
        var growth = half > 0 ? maxWeights[^1] / half : double.PositiveInfinity;
        var modelNorm = Norm(model);
        var cancellation = modelNorm > 0 ? weights.Sum() / modelNorm : double.PositiveInfinity;
        var diverging = rank > 1 && minimum < DivergingCongruence && growth > DivergingNormGrowth;
        var summary = rank == 1
            ? "A rank-1 model has no pairs to compare."
            : Invariant($"The smallest congruence is {minimum:G6} between components {pair.Item1 + 1} and {pair.Item2 + 1}; the largest weight is {weights.Max():G6} ({weights.Max() / norm:G6} ‖X‖), it grew by a factor {growth:G6} over the second half of the run, and the weights sum to {cancellation:G6} times the norm of the model.")
              + (diverging ? " The components are diverging." : "");
        return new(new DenseMatrix(rank, rank, congruence), minimum, pair, [.. weights], growth, cancellation, diverging, summary);
    }

    /// <summary>X_(n) times the Khatri-Rao product of the other factors listed from the last mode down, as an I_n × R row-major array.</summary>
    private static double[] Mttkrp(IReadOnlyList<double> data, int[] shape, int mode, double[][,] factors, int rank)
    {
        var others = Enumerable.Range(0, shape.Length).Where(m => m != mode).Reverse().Select(m => ToMatrix(factors[m])).ToArray();
        var khatriRao = KhatriRaoData(others, rank);
        var unfolded = UnfoldData(data, shape, mode);
        var rows = shape[mode];
        var columns = data.Count / rows;
        var result = new double[rows * rank];
        for (var i = 0; i < rows; i++)
            for (var j = 0; j < columns; j++)
            {
                var value = unfolded[i * columns + j];
                if (value == 0) continue;
                for (var r = 0; r < rank; r++) result[i * rank + r] += value * khatriRao[j * rank + r];
            }
        return result;
    }

    /// <summary>A unit vector of the given length from a fixed Weyl sequence, distinct for each mode and column. No random number generator is used.</summary>
    private static double[] FillVector(int mode, int column, int length)
    {
        const double golden = 0.6180339887498949;
        var v = new double[length];
        for (var i = 0; i < length; i++)
        {
            var t = (i + 1) * (column + 1) * golden + (mode + 1) * 0.4142135623730951;
            v[i] = t - Math.Floor(t) - 0.5;
        }
        var norm = Norm(v);
        if (norm == 0) { v[0] = 1; return v; }
        for (var i = 0; i < length; i++) v[i] /= norm;
        return v;
    }

    // ---- shared helpers -----------------------------------------------------------------------------------------------------------------------

    private readonly record struct Invalid(string Code, ApproximationStatus Status, string Reason);

    private static Invalid? CheckTensor(Tensor x, int modeLimit)
    {
        if (x.Rank < 2) return new(TensorDecompositionCodes.InvalidArgument, ApproximationStatus.Unverified, "the tensor must have order at least 2.");
        if (x.Shape.Any(static n => n < 1)) return new(TensorDecompositionCodes.InvalidArgument, ApproximationStatus.Unverified, "every mode must have length at least 1.");
        if (x.Data.Any(static v => !double.IsFinite(v))) return new(TensorDecompositionCodes.NonFiniteValue, ApproximationStatus.Unverified, "every entry must be a finite number.");
        if (x.Shape.Any(n => n > modeLimit))
            return new(TensorDecompositionCodes.SizeLimit, ApproximationStatus.ResourceLimited, Invariant($"a mode dimension is above the limit of {modeLimit}."));
        return null;
    }

    /// <summary>The offset in the row-major unfolding of each row-major tensor offset.</summary>
    private static int[] UnfoldMap(int[] shape, int mode)
    {
        var count = shape.Aggregate(1, static (p, d) => p * d);
        var columns = count / shape[mode];
        var weight = new int[shape.Length];
        var w = 1;
        for (var k = 0; k < shape.Length; k++)
        {
            if (k == mode) continue;
            weight[k] = w;
            w *= shape[k];
        }
        var map = new int[count];
        var index = new int[shape.Length];
        for (var offset = 0; offset < count; offset++)
        {
            var column = 0;
            for (var k = 0; k < shape.Length; k++) if (k != mode) column += index[k] * weight[k];
            map[offset] = index[mode] * columns + column;
            for (var k = shape.Length - 1; k >= 0; k--)
            {
                if (++index[k] < shape[k]) break;
                index[k] = 0;
            }
        }
        return map;
    }

    private static double[] UnfoldData(IReadOnlyList<double> data, int[] shape, int mode)
    {
        var map = UnfoldMap(shape, mode);
        var result = new double[data.Count];
        for (var offset = 0; offset < map.Length; offset++) result[map[offset]] = data[offset];
        return result;
    }

    private static double[] ModeProductData(IReadOnlyList<double> data, int[] shape, int mode, int outer, Func<int, int, double> matrix)
    {
        var before = 1;
        for (var k = 0; k < mode; k++) before *= shape[k];
        var after = 1;
        for (var k = mode + 1; k < shape.Length; k++) after *= shape[k];
        var inner = shape[mode];
        var coefficients = new double[outer, inner];
        for (var j = 0; j < outer; j++) for (var i = 0; i < inner; i++) coefficients[j, i] = matrix(j, i);
        var result = new double[before * outer * after];
        for (var b = 0; b < before; b++)
            for (var j = 0; j < outer; j++)
                for (var i = 0; i < inner; i++)
                {
                    var c = coefficients[j, i];
                    if (c == 0) continue;
                    var source = (b * inner + i) * after;
                    var target = (b * outer + j) * after;
                    for (var t = 0; t < after; t++) result[target + t] += c * data[source + t];
                }
        return result;
    }

    private static double[] KhatriRaoData(IReadOnlyList<DenseMatrix> matrices, int rank)
    {
        double[] current = [.. Enumerable.Repeat(1.0, rank)];
        var rows = 1;
        foreach (var m in matrices)
        {
            var next = new double[rows * m.Rows * rank];
            for (var p = 0; p < rows; p++)
                for (var i = 0; i < m.Rows; i++)
                    for (var r = 0; r < rank; r++)
                        next[(p * m.Rows + i) * rank + r] = current[p * rank + r] * m[i, r];
            current = next;
            rows *= m.Rows;
        }
        return current;
    }

    private static double[] CpReconstructData(IReadOnlyList<double> weights, IReadOnlyList<DenseMatrix> factors, int[] shape)
    {
        var count = shape.Aggregate(1, static (p, d) => p * d);
        var result = new double[count];
        var index = new int[shape.Length];
        for (var offset = 0; offset < count; offset++)
        {
            double sum = 0;
            for (var r = 0; r < weights.Count; r++)
            {
                var term = weights[r];
                for (var k = 0; k < shape.Length && term != 0; k++) term *= factors[k][index[k], r];
                sum += term;
            }
            result[offset] = sum;
            for (var k = shape.Length - 1; k >= 0; k--)
            {
                if (++index[k] < shape[k]) break;
                index[k] = 0;
            }
        }
        return result;
    }

    private readonly record struct LeftSvdResult(DenseMatrix U, ImmutableArray<double> Sigma);

    /// <summary>
    /// The left singular vectors and singular values of an m×n row-major matrix by one-sided Jacobi rotations on the shorter side. When m ≤ n the rows are
    /// orthogonalized, which gives all m left singular vectors; otherwise the columns are, which gives n of them, completed to m when
    /// <paramref name="complete"/> is set. Singular values are non-increasing and padded with zeros to the number of columns of U. Each column of U has
    /// its largest entry positive. Null when the sweeps do not converge.
    /// </summary>
    private static LeftSvdResult? LeftSvd(double[] a, int m, int n, bool complete)
    {
        var scale = Norm(a);
        var noiseFloor = 4 * Epsilon * scale * scale;
        List<double[]> uColumns;
        double[] sigma;
        if (m <= n)
        {
            // rows of b are rotated until mutually orthogonal; j accumulates the rotations, so a = jᵀ b and the rows of j are left singular vectors
            var b = Enumerable.Range(0, m).Select(i => a.AsSpan(i * n, n).ToArray()).ToArray();
            var j = Enumerable.Range(0, m).Select(i => { var e = new double[m]; e[i] = 1; return e; }).ToArray();
            if (!Rotate(b, j, noiseFloor)) return null;
            var norms = b.Select(static row => Norm(row)).ToArray();
            var order = Enumerable.Range(0, m).OrderByDescending(i => norms[i]).ToArray();
            uColumns = order.Select(i => j[i]).ToList();
            sigma = order.Select(i => norms[i]).ToArray();
        }
        else
        {
            // columns of a are rotated until mutually orthogonal: a v = b, and the normalized columns of b are left singular vectors
            var b = Enumerable.Range(0, n).Select(c => Enumerable.Range(0, m).Select(i => a[i * n + c]).ToArray()).ToArray();
            var v = Enumerable.Range(0, n).Select(i => { var e = new double[n]; e[i] = 1; return e; }).ToArray();
            if (!Rotate(b, v, noiseFloor)) return null;
            var norms = b.Select(static column => Norm(column)).ToArray();
            var order = Enumerable.Range(0, n).OrderByDescending(i => norms[i]).ToArray();
            var cutoff = (norms.Length == 0 ? 0 : norms.Max()) * 1e-14 * Math.Max(m, n);
            uColumns = [];
            var values = new List<double>();
            foreach (var c in order)
            {
                if (norms[c] > cutoff) { uColumns.Add(b[c].Select(x => x / norms[c]).ToArray()); values.Add(norms[c]); }
            }
            var target = complete ? m : n;
            Complete(uColumns, m, target);
            while (values.Count < uColumns.Count) values.Add(0);
            sigma = [.. values];
        }
        foreach (var column in uColumns)
        {
            var largest = 0;
            for (var i = 1; i < column.Length; i++) if (Math.Abs(column[i]) > Math.Abs(column[largest]) + 1e-12) largest = i;
            if (column[largest] < 0) for (var i = 0; i < column.Length; i++) column[i] = -column[i];
        }
        return new(DenseMatrix.FromColumns(uColumns), [.. sigma]);
    }

    /// <summary>Cyclic one-sided Jacobi sweeps that make the vectors of <paramref name="b"/> mutually orthogonal, applying each rotation to <paramref name="j"/> too.</summary>
    private static bool Rotate(double[][] b, double[][] j, double noiseFloor)
    {
        var count = b.Length;
        for (var sweep = 0; sweep < SweepLimit; sweep++)
        {
            var converged = true;
            for (var p = 0; p < count - 1; p++)
                for (var q = p + 1; q < count; q++)
                {
                    var x = b[p];
                    var y = b[q];
                    double alpha = 0, beta = 0, gamma = 0;
                    for (var i = 0; i < x.Length; i++) { alpha += x[i] * x[i]; beta += y[i] * y[i]; gamma += x[i] * y[i]; }
                    if (gamma == 0 || Math.Abs(gamma) <= 1e-15 * Math.Sqrt(alpha * beta)) continue;
                    if (Math.Abs(gamma) > noiseFloor) converged = false;
                    var zeta = (beta - alpha) / (2 * gamma);
                    var t = Math.Sign(zeta == 0 ? 1 : zeta) / (Math.Abs(zeta) + Math.Sqrt(1 + zeta * zeta));
                    var c = 1 / Math.Sqrt(1 + t * t);
                    var s = c * t;
                    for (var i = 0; i < x.Length; i++) { var (u, w) = (x[i], y[i]); x[i] = c * u - s * w; y[i] = s * u + c * w; }
                    var jp = j[p];
                    var jq = j[q];
                    for (var i = 0; i < jp.Length; i++) { var (u, w) = (jp[i], jq[i]); jp[i] = c * u - s * w; jq[i] = s * u + c * w; }
                }
            if (converged) return true;
        }
        return false;
    }

    /// <summary>Extends orthonormal columns of length m to <paramref name="target"/> columns by Gram-Schmidt against the standard basis.</summary>
    private static void Complete(List<double[]> columns, int m, int target)
    {
        for (var e = 0; e < m && columns.Count < target; e++)
        {
            var candidate = new double[m];
            candidate[e] = 1;
            for (var pass = 0; pass < 2; pass++)
                foreach (var other in columns)
                {
                    double dot = 0;
                    for (var i = 0; i < m; i++) dot += candidate[i] * other[i];
                    for (var i = 0; i < m; i++) candidate[i] -= dot * other[i];
                }
            var norm = Norm(candidate);
            if (norm > 1e-8) columns.Add(candidate.Select(x => x / norm).ToArray());
        }
    }

    private static double Norm(IReadOnlyList<double> values)
    {
        // scaled sum of squares, so very large or very small entries neither overflow nor underflow
        double scale = 0, sum = 1;
        foreach (var v in values)
        {
            if (v == 0) continue;
            var a = Math.Abs(v);
            if (a > scale) { sum = 1 + sum * (scale / a) * (scale / a); scale = a; }
            else sum += (a / scale) * (a / scale);
        }
        return scale * Math.Sqrt(sum);
    }

    private static double[] Subtract(IReadOnlyList<double> a, IReadOnlyList<double> b)
    {
        var result = new double[a.Count];
        for (var i = 0; i < result.Length; i++) result[i] = a[i] - b[i];
        return result;
    }

    private static DenseMatrix Columns(DenseMatrix u, int count) => DenseMatrix.FromColumns(Enumerable.Range(0, count).Select(u.Column).ToArray());

    private static double[,] ToArray(DenseMatrix m)
    {
        var a = new double[m.Rows, m.Columns];
        for (var i = 0; i < m.Rows; i++) for (var j = 0; j < m.Columns; j++) a[i, j] = m[i, j];
        return a;
    }

    private static DenseMatrix ToMatrix(double[,] a)
    {
        var rows = a.GetLength(0);
        var columns = a.GetLength(1);
        var data = new double[rows * columns];
        for (var i = 0; i < rows; i++) for (var j = 0; j < columns; j++) data[i * columns + j] = a[i, j];
        return new DenseMatrix(rows, columns, data);
    }

    private static double[] Flatten(double[,] a) => ToMatrix(a).ToArrays().SelectMany(static r => r).ToArray();

    private static string Invariant(FormattableString text) => text.ToString(CultureInfo.InvariantCulture);
}
