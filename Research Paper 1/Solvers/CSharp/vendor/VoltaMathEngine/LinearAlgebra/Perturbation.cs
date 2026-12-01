using System.Collections.Immutable;
using System.Globalization;
using System.Numerics;
using VoltaMathEngine.NumericalMethods.Approximation;

namespace VoltaMathEngine.LinearAlgebra;

/// <summary>Codes for perturbation requests this module refuses. Each refusal message starts with its code followed by ": ".</summary>
public static class PerturbationCodes
{
    /// <summary>The matrix is defective, or numerically defective, so the Bauer–Fike theorem does not apply.</summary>
    public const string NonDiagonalizable = "unsupported:perturbation-non-diagonalizable";

    /// <summary>A theorem for symmetric matrices was asked of a matrix or perturbation that is not symmetric within the standard tolerance.</summary>
    public const string NotSymmetric = "unsupported:perturbation-not-symmetric";

    /// <summary>The separation the Davis–Kahan theorem divides by is zero, negative, or no larger than rounding error, so the bound says nothing.</summary>
    public const string VacuousGap = "unsupported:perturbation-vacuous-gap";

    /// <summary>The eigendecomposition or Schur form the bound needs could not be computed.</summary>
    public const string DecompositionFailed = "unsupported:perturbation-decomposition-failed";

    /// <summary>A matrix or grid above a size limit of this module.</summary>
    public const string SizeLimit = ApproximationCodes.SizeLimit;

    /// <summary>A malformed request: mismatched sizes, a nonsquare matrix, an invalid grid, level or subspace dimension.</summary>
    public const string InvalidArgument = ApproximationCodes.InvalidArgument;

    /// <summary>An entry that is not a finite number.</summary>
    public const string NonFiniteValue = ApproximationCodes.NonFiniteValue;
}

/// <summary>What kind of statement a perturbation figure is. Every figure is evaluated in floating point, so none of them is a certified enclosure.</summary>
public enum PerturbationBoundKind
{
    /// <summary>The bound of a theorem whose hypotheses were checked, evaluated in floating point. It is not a certified enclosure.</summary>
    TheoremBound,
    /// <summary>A first-order estimate: it describes the effect of a perturbation as the perturbation tends to zero, and is not a bound.</summary>
    FirstOrderEstimate,
    /// <summary>Values sampled on a grid. Level curves and maxima drawn from them are estimates, not certified sets or bounds.</summary>
    GridSample,
    /// <summary>No figure was produced: the request was refused, or the bound is vacuous.</summary>
    None,
}

/// <summary>Why an eigenvalue has the condition number it is reported with.</summary>
public enum EigenvalueConditionKind
{
    /// <summary>A simple eigenvalue: the condition number is 1/|yᴴx| with unit right eigenvector x and left eigenvector y.</summary>
    Simple,
    /// <summary>A simple eigenvalue whose computed 1/|yᴴx| exceeds the defectiveness limit, so it cannot be told from a defective one in double precision. Reported as infinite.</summary>
    NumericallyDefective,
    /// <summary>A repeated eigenvalue whose eigenspace is smaller than its multiplicity. Reported as infinite.</summary>
    Defective,
    /// <summary>A repeated eigenvalue with a complete eigenspace. The condition number of one eigenvalue of the cluster is not defined; it is reported as NaN.</summary>
    RepeatedComplete,
}

/// <summary>
/// The condition number of one eigenvalue. <see cref="Condition"/> is the reported figure (finite, infinite, or NaN for "not defined");
/// <see cref="ComputedValue"/> is the raw 1/|yᴴx| from the computed eigenvectors, or NaN when it was not formed.
/// </summary>
public sealed record EigenvalueCondition(Complex Eigenvalue, double Condition, double ComputedValue, EigenvalueConditionKind Kind, int ClusterSize, string Description);

/// <summary>
/// The condition numbers of all eigenvalues of a square matrix, with the 2-norm condition number of the eigenvector matrix (unit columns) and the
/// residual max(‖A − QTQᴴ‖_F / ‖A‖_F, ‖QᴴQ − I‖_F) of the Schur form they were read from.
/// </summary>
public sealed record EigenvalueConditionReport(
    ApproximationStatus Status,
    string? Refusal,
    PerturbationBoundKind Kind,
    string BoundType,
    ImmutableArray<EigenvalueCondition> Conditions,
    double EigenvectorCondition,
    bool Diagonalizable,
    double Residual,
    string Message)
{
    public bool IsRefused => Refusal is not null;
}

/// <summary>
/// Weyl's theorem for a symmetric matrix A and a symmetric perturbation E: |λᵢ(A + E) − λᵢ(A)| ≤ ‖E‖₂ for the eigenvalues in ascending order.
/// <see cref="Bound"/> is ‖E‖₂; <see cref="ObservedMaximumChange"/> is the largest computed change when E itself was given. The residual is the largest
/// relative residual ‖AV − VΛ‖_F / ‖A‖_F of the eigendecompositions used.
/// </summary>
public sealed record WeylBound(
    ApproximationStatus Status,
    string? Refusal,
    PerturbationBoundKind Kind,
    string BoundType,
    ImmutableArray<double> Eigenvalues,
    ImmutableArray<double> PerturbedEigenvalues,
    double PerturbationNorm,
    double? Bound,
    double? ObservedMaximumChange,
    double Residual,
    string Message)
{
    public bool IsRefused => Refusal is not null;
}

/// <summary>
/// The Bauer–Fike theorem for a diagonalizable A = VΛV⁻¹: every eigenvalue of A + E lies within κ₂(V)‖E‖₂ of some eigenvalue of A. V has unit columns.
/// <see cref="ObservedMaximumDistance"/> is, when E itself was given, the largest distance from a computed eigenvalue of A + E to the nearest eigenvalue of A.
/// </summary>
public sealed record BauerFikeBound(
    ApproximationStatus Status,
    string? Refusal,
    PerturbationBoundKind Kind,
    string BoundType,
    ImmutableArray<Complex> Eigenvalues,
    ImmutableArray<EigenvalueCondition> Conditions,
    double EigenvectorCondition,
    double PerturbationNorm,
    double? Bound,
    ImmutableArray<Complex> PerturbedEigenvalues,
    double? ObservedMaximumDistance,
    double Residual,
    string Message)
{
    public bool IsRefused => Refusal is not null;
}

/// <summary>
/// The Davis–Kahan sin θ theorem for the invariant subspace of the k lowest eigenvalues of a symmetric A under a symmetric perturbation E.
/// <see cref="Gap"/> is δ = λ̂ₖ₊₁ − λₖ (the (k+1)-th eigenvalue of A + E minus the k-th of A, ascending order); <see cref="Bound"/> is ‖E‖_F / δ and
/// <see cref="ResidualBound"/> the sharper ‖EVₖ‖_F / δ. <see cref="YuWangSamworthBound"/> is 2 min(√k ‖E‖₂, ‖E‖_F) / (λₖ₊₁ − λₖ), which needs only
/// the eigenvalues of A. <see cref="ObservedSinTheta"/> is ‖sin Θ‖_F = ‖V̂⊥ᵀVₖ‖_F from the computed eigenvectors.
/// </summary>
public sealed record DavisKahanBound(
    ApproximationStatus Status,
    string? Refusal,
    PerturbationBoundKind Kind,
    string BoundType,
    int Dimension,
    ImmutableArray<double> Eigenvalues,
    ImmutableArray<double> PerturbedEigenvalues,
    double Gap,
    double OriginalGap,
    double PerturbationFrobeniusNorm,
    double PerturbationSpectralNorm,
    double? Bound,
    double? ResidualBound,
    double? YuWangSamworthBound,
    double ObservedSinTheta,
    bool Vacuous,
    double Residual,
    string Message)
{
    public bool IsRefused => Refusal is not null;
}

/// <summary>
/// Sensitivity of a computed solution x̂ of Ax = b. The condition numbers come from an explicitly computed inverse X ≈ A⁻¹; <see cref="Residual"/> is
/// ρ = ‖AX − I‖∞, and the true ‖A⁻¹‖∞ lies in [‖X‖∞ / (1 + ρ), ‖X‖∞ / (1 − ρ)] when ρ &lt; 1.
/// <list type="bullet">
/// <item><see cref="NormwiseCondition"/>: κ∞(A) = ‖A‖∞‖A⁻¹‖∞. <see cref="SpectralCondition"/>: κ₂(A) = σ_max / σ_min from the SVD.</item>
/// <item><see cref="SkeelCondition"/>: ‖ |A⁻¹||A||x̂| ‖∞ / ‖x̂‖∞, evaluated at the computed solution.</item>
/// <item><see cref="NormwiseBackwardError"/>: the Rigal–Gaches η = ‖r‖∞ / (‖A‖∞‖x̂‖∞ + ‖b‖∞), r = b − Ax̂.</item>
/// <item><see cref="ComponentwiseBackwardError"/>: the Oettli–Prager ω = maxᵢ |rᵢ| / (|A||x̂| + |b|)ᵢ, with the 0/0 convention of <see cref="ZeroOverZeroConvention"/>.</item>
/// <item><see cref="NormwiseForwardEstimate"/>: η ‖A⁻¹‖∞ (‖A‖∞‖x̂‖∞ + ‖b‖∞) / ‖x̂‖∞, a first-order estimate of ‖x − x̂‖∞ / ‖x̂‖∞.</item>
/// <item><see cref="ComponentwiseForwardEstimate"/>: ω ‖ |A⁻¹|(|A||x̂| + |b|) ‖∞ / ‖x̂‖∞; with the exact inverse it bounds ‖x − x̂‖∞ / ‖x̂‖∞, here it is evaluated with X.</item>
/// </list>
/// </summary>
public sealed record LinearSystemSensitivity(
    ApproximationStatus Status,
    string? Refusal,
    PerturbationBoundKind Kind,
    string BoundType,
    double NormwiseCondition,
    double SpectralCondition,
    double SkeelCondition,
    double NormwiseBackwardError,
    double ComponentwiseBackwardError,
    double NormwiseForwardEstimate,
    double ComponentwiseForwardEstimate,
    double ResidualNorm,
    string ZeroOverZeroConvention,
    double Residual,
    string Message)
{
    public bool IsRefused => Refusal is not null;
}

/// <summary>How σ_min(zI − A) is evaluated at a point.</summary>
public enum SigmaMinMethod
{
    /// <summary>The full SVD for matrices up to <see cref="Perturbation.SvdDimension"/> rows, inverse Lanczos above that.</summary>
    Automatic,
    /// <summary>Inverse Lanczos on (zI − T)ᴴ(zI − T) with triangular solves, falling back to the full SVD if it does not converge.</summary>
    InverseLanczos,
    /// <summary>The full SVD of zI − T through the real embedding [[Re, −Im], [Im, Re]].</summary>
    Svd,
}

/// <summary>
/// One value of σ_min(zI − A). <see cref="Method"/> is "inverse-lanczos", "svd", "svd-after-lanczos-failure", "singular-shift" (z equals a diagonal entry
/// of T exactly, so σ_min is 0), or "refused".
/// </summary>
public sealed record SigmaMinValue(double Value, string Method, int Iterations, bool Converged);

/// <summary>A rectangular grid of points x + iy in the complex plane with <see cref="XCount"/> × <see cref="YCount"/> evenly spaced points, ends included.</summary>
public sealed record PseudospectrumGrid(double XMin, double XMax, int XCount, double YMin, double YMax, int YCount)
{
    /// <summary>The number of grid points.</summary>
    public long Points => (long)XCount * YCount;

    /// <summary>The i-th x coordinate.</summary>
    public double X(int i) => XCount == 1 ? XMin : XMin + (XMax - XMin) * i / (XCount - 1);

    /// <summary>The j-th y coordinate.</summary>
    public double Y(int j) => YCount == 1 ? YMin : YMin + (YMax - YMin) * j / (YCount - 1);

    /// <summary>A grid covering the given points (normally the eigenvalues) with a margin on every side.</summary>
    public static PseudospectrumGrid Covering(IEnumerable<Complex> points, double margin, int xCount, int yCount)
    {
        ArgumentNullException.ThrowIfNull(points);
        var list = points.ToList();
        if (list.Count == 0) return new(-margin, margin, xCount, -margin, margin, yCount);
        return new(list.Min(static p => p.Real) - margin, list.Max(static p => p.Real) + margin, xCount,
            list.Min(static p => p.Imaginary) - margin, list.Max(static p => p.Imaginary) + margin, yCount);
    }
}

/// <summary>
/// Derived data for one level ε of a sampled pseudospectrum. <see cref="AbscissaEstimate"/> is the largest x of a grid point with σ_min ≤ ε, a grid
/// estimate of the pseudospectral abscissa α_ε, or null when no grid point lies in Λ_ε. When <see cref="ReachesRightEdge"/> is true the set continues
/// past the grid and the true α_ε is larger; when <see cref="ReachesBoundary"/> is true the level curve is cut off by the grid somewhere.
/// </summary>
public sealed record PseudospectralLevel(double Epsilon, double? AbscissaEstimate, int PointsInside, bool ReachesRightEdge, bool ReachesBoundary);

/// <summary>
/// Level-curve data for the ε-pseudospectra Λ_ε(A) = {z : σ_min(zI − A) ≤ ε}. <see cref="SigmaMin"/> holds σ_min at every grid point, one row per y
/// coordinate (row j, column i is the point X[i] + i Y[j]). <see cref="KreissEstimate"/> is the largest (Re z) / σ_min(zI − A) over grid points with
/// Re z &gt; 0, an estimate of the Kreiss constant; it is infinite when an eigenvalue has positive real part and null when no grid point has Re z &gt; 0.
/// The residual is that of the Schur form, max(‖A − QTQᴴ‖_F / ‖A‖_F, ‖QᴴQ − I‖_F).
/// </summary>
public sealed record PseudospectrumResult(
    ApproximationStatus Status,
    string? Refusal,
    PerturbationBoundKind Kind,
    string BoundType,
    ImmutableArray<double> X,
    ImmutableArray<double> Y,
    ImmutableArray<ImmutableArray<double>> SigmaMin,
    ImmutableArray<double> Levels,
    ImmutableArray<PseudospectralLevel> LevelData,
    ImmutableArray<Complex> Eigenvalues,
    double? KreissEstimate,
    bool KreissAtGridEdge,
    string Method,
    int LanczosPoints,
    int SvdPoints,
    int FallbackPoints,
    int UnconvergedPoints,
    string StartVector,
    string SamplingNote,
    double Residual,
    string Message)
{
    public bool IsRefused => Refusal is not null;
}

/// <summary>
/// Evaluates σ_min(zI − A) at many points from one complex Schur form A = QTQᴴ. Since Q is unitary, σ_min(zI − A) = σ_min(zI − T), and each inverse
/// Lanczos step costs two triangular solves, O(n²). The Lanczos start vector is fixed (<see cref="Perturbation.StartVectorDescription"/>), because no random
/// number generator provider is registered; the same input always gives the same output.
/// </summary>
public sealed class ResolventEvaluator
{
    private readonly Complex[,] _t;
    private readonly Complex[,] _tc;
    private readonly Complex[] _start;

    internal ResolventEvaluator(ApproximationStatus status, string? refusal, ComplexSchur? schur, double residual, string message)
    {
        Status = status;
        Refusal = refusal;
        Schur = schur;
        Residual = residual;
        Message = message;
        var n = schur?.T.Rows ?? 0;
        Dimension = n;
        _t = schur?.T.ToArray() ?? new Complex[0, 0];
        _tc = new Complex[n, n];
        for (var i = 0; i < n; i++) for (var j = 0; j < i; j++) _tc[i, j] = Complex.Conjugate(_t[j, i]);
        Eigenvalues = [.. Enumerable.Range(0, n).Select(i => _t[i, i])];
        _start = Perturbation.StartVector(n);
    }

    /// <summary>Numerical when the Schur residual passed its check, Unverified when it did not, and the refusal status otherwise.</summary>
    public ApproximationStatus Status { get; }
    public string? Refusal { get; }
    public bool IsRefused => Refusal is not null;
    public ComplexSchur? Schur { get; }
    public int Dimension { get; }

    /// <summary>The eigenvalues, read from the diagonal of T.</summary>
    public ImmutableArray<Complex> Eigenvalues { get; }

    /// <summary>max(‖A − QTQᴴ‖_F / ‖A‖_F, ‖QᴴQ − I‖_F).</summary>
    public double Residual { get; }
    public string Message { get; }

    /// <summary>σ_min(zI − A). Inverse Lanczos returns a Ritz value, so up to rounding its result is never below the true σ_min.</summary>
    public SigmaMinValue SmallestSingularValue(Complex z, SigmaMinMethod method = SigmaMinMethod.Automatic)
    {
        if (IsRefused) return new(double.NaN, "refused", 0, false);
        if (method == SigmaMinMethod.Svd || (method == SigmaMinMethod.Automatic && Dimension <= Perturbation.SvdDimension)) return SvdValue(z, "svd");
        var lanczos = Lanczos(z);
        return lanczos.Converged ? lanczos : SvdValue(z, "svd-after-lanczos-failure") with { Iterations = lanczos.Iterations };
    }

    private SigmaMinValue SvdValue(Complex z, string method)
    {
        var n = Dimension;
        var m = new Complex[n, n];
        for (var i = 0; i < n; i++)
            for (var j = i; j < n; j++)
                m[i, j] = i == j ? z - _t[i, i] : -_t[i, j];
        var values = Perturbation.ComplexSingularValues(m);
        return values is null ? new(double.NaN, method, 0, false) : new(values[^1], method, 0, true);
    }

    private SigmaMinValue Lanczos(Complex z)
    {
        var n = Dimension;
        var d = new Complex[n];
        for (var i = 0; i < n; i++)
        {
            d[i] = z - _t[i, i];
            if (d[i] == Complex.Zero) return new(0, "singular-shift", 0, true);
        }
        var basis = new List<Complex[]>();
        var alpha = new List<double>();
        var beta = new List<double>();
        var q = (Complex[])_start.Clone();
        Complex[]? previous = null;
        var theta = double.NaN;
        for (var j = 0; j < n; j++)
        {
            basis.Add(q);
            var u = ApplyInverse(d, q);
            if (u is null) return new(double.NaN, "inverse-lanczos", j + 1, false);
            var a = Perturbation.Dot(q, u).Real;
            Perturbation.Axpy(u, -a, q);
            if (previous is not null) Perturbation.Axpy(u, -beta[^1], previous);
            // full reorthogonalization, twice, keeps the basis orthonormal to working precision, so n steps span the whole space
            for (var pass = 0; pass < 2; pass++)
                foreach (var b in basis) Perturbation.Axpy(u, -Perturbation.Dot(b, u), b);
            var norm = Perturbation.Norm(u);
            alpha.Add(a);
            var top = TopRitz(alpha, beta);
            if (top is null) return new(double.NaN, "inverse-lanczos", j + 1, false);
            theta = top.Value.Value;
            if (!(theta > 0) || !double.IsFinite(theta)) return new(double.NaN, "inverse-lanczos", j + 1, false);
            // |β s_last| bounds the distance from the Ritz value to an eigenvalue of the operator
            if (norm * Math.Abs(top.Value.Last) <= Perturbation.LanczosTolerance * theta || norm <= 2.220446049250313e-16 * theta)
                return new(1 / Math.Sqrt(theta), "inverse-lanczos", j + 1, true);
            beta.Add(norm);
            previous = q;
            q = new Complex[n];
            for (var i = 0; i < n; i++) q[i] = u[i] / norm;
        }
        return new(double.IsFinite(theta) && theta > 0 ? 1 / Math.Sqrt(theta) : double.NaN, "inverse-lanczos", n, false);
    }

    /// <summary>(zI − T)⁻¹(zI − T)⁻ᴴ v: a forward solve with (zI − T)ᴴ, then a back solve with zI − T. Null when the result is not finite.</summary>
    private Complex[]? ApplyInverse(Complex[] d, Complex[] v)
    {
        var n = Dimension;
        var w = new Complex[n];
        for (var i = 0; i < n; i++)
        {
            var sum = v[i];
            for (var j = 0; j < i; j++) sum += _tc[i, j] * w[j];
            w[i] = sum / Complex.Conjugate(d[i]);
        }
        var u = new Complex[n];
        for (var i = n - 1; i >= 0; i--)
        {
            var sum = w[i];
            for (var j = i + 1; j < n; j++) sum += _t[i, j] * u[j];
            u[i] = sum / d[i];
        }
        foreach (var x in u) if (!double.IsFinite(x.Real) || !double.IsFinite(x.Imaginary)) return null;
        return u;
    }

    /// <summary>The largest eigenvalue of the Lanczos tridiagonal matrix and the last component of its unit eigenvector.</summary>
    private static (double Value, double Last)? TopRitz(List<double> alpha, List<double> beta)
    {
        // reversing the matrix turns the last component into the first, which the tridiagonal solver tracks at O(k²) cost
        var reversedDiagonal = Enumerable.Reverse(alpha).ToArray();
        var reversedOff = Enumerable.Reverse(beta).ToArray();
        var eigen = SymmetricTridiagonal.Solve(reversedDiagonal, reversedOff);
        return eigen is null ? null : (eigen.Values[^1], eigen.FirstComponents[^1]);
    }
}

/// <summary>
/// Perturbation bounds and condition numbers for eigenvalues, eigenvectors and linear systems, and sampled pseudospectra. Each result states what kind
/// of figure it carries: the bound of a theorem whose hypotheses were checked, a first-order estimate, or a grid sample. Every figure is evaluated in
/// floating point, so a theorem's bound is not a certified enclosure. Each decomposition a figure depends on has its residual checked and reported, and a
/// residual above <see cref="ResidualTolerance"/> makes the result Unverified. A bound that rests on a gap or diagonalizability hypothesis checked
/// numerically is Conditional. Everything runs on the dense routines; the sparse Krylov code is not used.
/// </summary>
public static class Perturbation
{
    private const double Epsilon = 2.220446049250313e-16;

    /// <summary>The largest matrix accepted; it is the limit of the dense complex Schur routine every eigenvalue path relies on.</summary>
    public const int MaximumDimension = 256;

    /// <summary>The largest number of grid points a pseudospectrum may have.</summary>
    public const int MaximumGridPoints = 40_000;

    /// <summary>The largest product of grid points and n² a pseudospectrum may have, which bounds the work of the triangular solves.</summary>
    public const double MaximumGridWork = 2.5e8;

    /// <summary>The largest relative decomposition residual a result may have and still be labelled Numerical, Conditional or Estimate.</summary>
    public const double ResidualTolerance = 1e-10;

    /// <summary>
    /// Above this, an eigenvector matrix condition κ₂(V) or an eigenvalue condition 1/|yᴴx| is treated as numerically defective. It is near the reciprocal
    /// square root of the unit roundoff, where a computed eigenvector basis loses all accuracy.
    /// </summary>
    public const double DefectiveConditionLimit = 1e8;

    /// <summary>Matrices up to this size use the full SVD for σ_min under <see cref="SigmaMinMethod.Automatic"/>.</summary>
    public const int SvdDimension = 4;

    /// <summary>Inverse Lanczos stops when the Ritz residual |β s_last| is below this fraction of the Ritz value.</summary>
    public const double LanczosTolerance = 1e-11;

    /// <summary>The fixed inverse Lanczos start vector.</summary>
    public const string StartVectorDescription =
        "Inverse Lanczos starts from the fixed vector with entries 1 + sin(j)/2 + i cos(√2 j)/2, j = 1, ..., n, normalized; no random number generator provider is registered, so the start vector is deterministic.";

    /// <summary>The 0/0 convention of the Oettli–Prager backward error.</summary>
    public const string ZeroOverZeroConvention =
        "A row with (|A||x̂| + |b|)ᵢ = 0 contributes 0 to ω; such a row has rᵢ = 0, because |rᵢ| never exceeds (|A||x̂| + |b|)ᵢ.";

    private const string SamplingNote =
        "σ_min was evaluated at the grid points only. Level curves drawn from these samples are sampled, not certified, and can miss features finer than the grid spacing.";

    // ---- Weyl ---------------------------------------------------------------------------------------------------------------------------------

    /// <summary>Weyl's theorem for symmetric A and symmetric E, with the eigenvalues of A + E and the largest observed change.</summary>
    public static WeylBound Weyl(DenseMatrix a, DenseMatrix e)
    {
        ArgumentNullException.ThrowIfNull(a);
        ArgumentNullException.ThrowIfNull(e);
        if (CheckSquare(a, "A") is { } bad) return WeylRefused(bad.Status, bad.Code, bad.Text);
        if (e.Rows != a.Rows || e.Columns != a.Columns) return WeylRefused(ApproximationStatus.Unverified, PerturbationCodes.InvalidArgument, "E must have the same size as A.");
        if (!AllFinite(e)) return WeylRefused(ApproximationStatus.Unverified, PerturbationCodes.NonFiniteValue, "Every entry of E must be finite.");
        if (!a.IsSymmetric() || !e.IsSymmetric()) return WeylRefused(ApproximationStatus.Unverified, PerturbationCodes.NotSymmetric, "Weyl's theorem needs symmetric A and symmetric E.");
        var eigenE = DenseSpectral.SymmetricEigenSystem(e);
        if (!eigenE.IsOk) return WeylRefused(ApproximationStatus.Unverified, PerturbationCodes.DecompositionFailed, $"The eigendecomposition of E failed: {eigenE.Diagnostic}");
        var norm = eigenE.Value!.Values.Length == 0 ? 0 : eigenE.Value.Values.Max(Math.Abs);
        var core = WeylCore(a, norm, a + e);
        var residual = Math.Max(core.Residual, Relative(eigenE.Residual, e.FrobeniusNorm()));
        return core with { Residual = residual, Status = ApproximationStatuses.Weakest(core.Status, ResidualStatus(residual, ApproximationStatus.Numerical)) };
    }

    /// <summary>Weyl's theorem for symmetric A and any symmetric perturbation with ‖E‖₂ no larger than <paramref name="perturbationNorm"/>.</summary>
    public static WeylBound Weyl(DenseMatrix a, double perturbationNorm)
    {
        ArgumentNullException.ThrowIfNull(a);
        if (CheckSquare(a, "A") is { } bad) return WeylRefused(bad.Status, bad.Code, bad.Text);
        if (!double.IsFinite(perturbationNorm) || perturbationNorm < 0) return WeylRefused(ApproximationStatus.Unverified, PerturbationCodes.InvalidArgument, "The perturbation norm must be finite and nonnegative.");
        if (!a.IsSymmetric()) return WeylRefused(ApproximationStatus.Unverified, PerturbationCodes.NotSymmetric, "Weyl's theorem needs a symmetric A.");
        return WeylCore(a, perturbationNorm, null);
    }

    private static WeylBound WeylCore(DenseMatrix a, double norm, DenseMatrix? perturbed)
    {
        var eigenA = DenseSpectral.SymmetricEigenSystem(a);
        if (!eigenA.IsOk) return WeylRefused(ApproximationStatus.Unverified, PerturbationCodes.DecompositionFailed, $"The eigendecomposition of A failed: {eigenA.Diagnostic}");
        var residual = Relative(eigenA.Residual, a.FrobeniusNorm());
        ImmutableArray<double> perturbedValues = [];
        double? observed = null;
        if (perturbed is not null)
        {
            var eigenP = DenseSpectral.SymmetricEigenSystem(perturbed);
            if (!eigenP.IsOk) return WeylRefused(ApproximationStatus.Unverified, PerturbationCodes.DecompositionFailed, $"The eigendecomposition of A + E failed: {eigenP.Diagnostic}");
            residual = Math.Max(residual, Relative(eigenP.Residual, perturbed.FrobeniusNorm()));
            perturbedValues = [.. eigenP.Value!.Values];
            observed = eigenA.Value!.Values.Zip(eigenP.Value.Values, static (x, y) => Math.Abs(x - y)).DefaultIfEmpty(0).Max();
        }
        var status = ResidualStatus(residual, ApproximationStatus.Numerical);
        var message = string.Create(CultureInfo.InvariantCulture,
            $"Each eigenvalue of A + E lies within ‖E‖₂ = {F(norm)} of the eigenvalue of A with the same index (ascending order). Decomposition residual {F(residual)}.")
            + (observed is { } o ? string.Create(CultureInfo.InvariantCulture, $" Largest computed change {F(o)}.") : "")
            + (status == ApproximationStatus.Unverified ? $" The residual exceeds {F(ResidualTolerance)}, so the eigenvalues it rests on are unverified." : "");
        return new(status, null, PerturbationBoundKind.TheoremBound, "bound from Weyl's theorem, evaluated in floating point",
            [.. eigenA.Value!.Values], perturbedValues, norm, norm, observed, residual, message);
    }

    private static WeylBound WeylRefused(ApproximationStatus status, string code, string text)
        => new(status, code, PerturbationBoundKind.None, "none", [], [], double.NaN, null, null, double.NaN, $"{code}: {text}");

    // ---- eigenvalue conditions and Bauer–Fike -------------------------------------------------------------------------------------------------

    /// <summary>The condition number of every eigenvalue of a square matrix, with κ₂(V) of the eigenvector matrix.</summary>
    public static EigenvalueConditionReport EigenvalueConditions(DenseMatrix a)
    {
        ArgumentNullException.ThrowIfNull(a);
        if (CheckSquare(a, "A") is { } bad) return ConditionRefused(bad.Status, bad.Code, bad.Text);
        var spectrum = Analyze(a);
        if (spectrum.Refusal is not null) return ConditionRefused(spectrum.Status, spectrum.Refusal, spectrum.Message);
        var status = ResidualStatus(spectrum.Residual, ApproximationStatus.Estimate);
        var message = string.Create(CultureInfo.InvariantCulture,
            $"To first order, a simple eigenvalue λ moves by at most about κ(λ)‖E‖₂ under a small perturbation E. κ₂(V) = {F(spectrum.EigenvectorCondition)}; Schur residual {F(spectrum.Residual)}. ")
            + spectrum.Message;
        return new(status, null, PerturbationBoundKind.FirstOrderEstimate, "first-order estimate: |δλ| ≈ κ(λ)‖E‖₂ for a simple eigenvalue",
            [.. spectrum.Conditions], spectrum.EigenvectorCondition, spectrum.Diagonalizable, spectrum.Residual, message);
    }

    private static EigenvalueConditionReport ConditionRefused(ApproximationStatus status, string code, string text)
        => new(status, code, PerturbationBoundKind.None, "none", [], double.NaN, false, double.NaN, text.StartsWith(code, StringComparison.Ordinal) ? text : $"{code}: {text}");

    /// <summary>The Bauer–Fike theorem for A and the given perturbation E, with the eigenvalues of A + E and the largest observed distance.</summary>
    public static BauerFikeBound BauerFike(DenseMatrix a, DenseMatrix e)
    {
        ArgumentNullException.ThrowIfNull(a);
        ArgumentNullException.ThrowIfNull(e);
        if (CheckSquare(a, "A") is { } bad) return BauerFikeRefused(bad.Status, bad.Code, bad.Text);
        if (e.Rows != a.Rows || e.Columns != a.Columns) return BauerFikeRefused(ApproximationStatus.Unverified, PerturbationCodes.InvalidArgument, "E must have the same size as A.");
        if (!AllFinite(e)) return BauerFikeRefused(ApproximationStatus.Unverified, PerturbationCodes.NonFiniteValue, "Every entry of E must be finite.");
        var svd = DenseSpectral.SingularValueDecomposition(e);
        if (!svd.IsOk) return BauerFikeRefused(ApproximationStatus.Unverified, PerturbationCodes.DecompositionFailed, $"The SVD of E failed: {svd.Diagnostic}");
        var norm = svd.Value!.SingularValues.DefaultIfEmpty(0).Max();
        var perturbed = DenseSpectral.Eigenvalues(a + e);
        return BauerFikeCore(a, norm, perturbed.IsOk ? perturbed.Value : null);
    }

    /// <summary>The Bauer–Fike theorem for A and any perturbation with ‖E‖₂ no larger than <paramref name="perturbationNorm"/>.</summary>
    public static BauerFikeBound BauerFike(DenseMatrix a, double perturbationNorm)
    {
        ArgumentNullException.ThrowIfNull(a);
        if (CheckSquare(a, "A") is { } bad) return BauerFikeRefused(bad.Status, bad.Code, bad.Text);
        if (!double.IsFinite(perturbationNorm) || perturbationNorm < 0) return BauerFikeRefused(ApproximationStatus.Unverified, PerturbationCodes.InvalidArgument, "The perturbation norm must be finite and nonnegative.");
        return BauerFikeCore(a, perturbationNorm, null);
    }

    private static BauerFikeBound BauerFikeCore(DenseMatrix a, double norm, Complex[]? perturbed)
    {
        var spectrum = Analyze(a);
        if (spectrum.Refusal is not null) return BauerFikeRefused(spectrum.Status, spectrum.Refusal, spectrum.Message);
        var eigenvalues = spectrum.Conditions.Select(static c => c.Eigenvalue).ToImmutableArray();
        ImmutableArray<Complex> perturbedValues = perturbed is null ? [] : [.. perturbed];
        double? observed = perturbed is null || perturbed.Length == 0 ? null : perturbed.Max(mu => eigenvalues.Min(l => Complex.Abs(mu - l)));
        if (!spectrum.Diagonalizable)
        {
            var text = string.Create(CultureInfo.InvariantCulture,
                $"{PerturbationCodes.NonDiagonalizable}: A is not diagonalizable to working precision (κ₂(V) = {F(spectrum.EigenvectorCondition)}, limit {F(DefectiveConditionLimit)}), so the Bauer–Fike theorem does not apply. The condition number of a defective eigenvalue is infinite; the pseudospectrum Λ_ε(A) describes its sensitivity instead. ")
                + spectrum.Message;
            return new(ApproximationStatus.Unverified, PerturbationCodes.NonDiagonalizable, PerturbationBoundKind.None, "none", eigenvalues, [.. spectrum.Conditions],
                spectrum.EigenvectorCondition, norm, null, perturbedValues, observed, spectrum.Residual, text);
        }
        var bound = spectrum.EigenvectorCondition * norm;
        var status = ResidualStatus(spectrum.Residual, ApproximationStatus.Conditional);
        var message = string.Create(CultureInfo.InvariantCulture,
            $"Every eigenvalue of A + E lies within κ₂(V)‖E‖₂ = {F(spectrum.EigenvectorCondition)} × {F(norm)} = {F(bound)} of some eigenvalue of A. The bound holds on the condition that A is diagonalizable, which was checked numerically (κ₂(V) below {F(DefectiveConditionLimit)}, no repeated eigenvalue with a deficient eigenspace). Schur residual {F(spectrum.Residual)}.")
            + (observed is { } o ? string.Create(CultureInfo.InvariantCulture, $" Largest computed distance {F(o)}.") : "");
        return new(status, null, PerturbationBoundKind.TheoremBound, "bound from the Bauer–Fike theorem, evaluated in floating point with a computed eigenvector matrix",
            eigenvalues, [.. spectrum.Conditions], spectrum.EigenvectorCondition, norm, bound, perturbedValues, observed, spectrum.Residual, message);
    }

    private static BauerFikeBound BauerFikeRefused(ApproximationStatus status, string code, string text)
        => new(status, code, PerturbationBoundKind.None, "none", [], [], double.NaN, double.NaN, null, [], null, double.NaN, text.StartsWith(code, StringComparison.Ordinal) ? text : $"{code}: {text}");

    // ---- Davis–Kahan --------------------------------------------------------------------------------------------------------------------------

    /// <summary>The Davis–Kahan sin θ bound for the invariant subspace of the <paramref name="k"/> lowest eigenvalues of symmetric A under symmetric E.</summary>
    public static DavisKahanBound DavisKahan(DenseMatrix a, DenseMatrix e, int k)
    {
        ArgumentNullException.ThrowIfNull(a);
        ArgumentNullException.ThrowIfNull(e);
        if (CheckSquare(a, "A") is { } bad) return DavisKahanRefused(bad.Status, bad.Code, bad.Text, k);
        var n = a.Rows;
        if (e.Rows != n || e.Columns != n) return DavisKahanRefused(ApproximationStatus.Unverified, PerturbationCodes.InvalidArgument, "E must have the same size as A.", k);
        if (!AllFinite(e)) return DavisKahanRefused(ApproximationStatus.Unverified, PerturbationCodes.NonFiniteValue, "Every entry of E must be finite.", k);
        if (k < 1 || k >= n) return DavisKahanRefused(ApproximationStatus.Unverified, PerturbationCodes.InvalidArgument, $"The subspace dimension must be between 1 and n − 1 = {n - 1}.", k);
        if (!a.IsSymmetric() || !e.IsSymmetric()) return DavisKahanRefused(ApproximationStatus.Unverified, PerturbationCodes.NotSymmetric, "The Davis–Kahan theorem needs symmetric A and symmetric E.", k);
        var sum = a + e;
        var eigenA = DenseSpectral.SymmetricEigenSystem(a);
        var eigenP = DenseSpectral.SymmetricEigenSystem(sum);
        var eigenE = DenseSpectral.SymmetricEigenSystem(e);
        if (!eigenA.IsOk || !eigenP.IsOk || !eigenE.IsOk)
            return DavisKahanRefused(ApproximationStatus.Unverified, PerturbationCodes.DecompositionFailed, "A symmetric eigendecomposition failed.", k);
        var residual = Math.Max(Relative(eigenA.Residual, a.FrobeniusNorm()), Math.Max(Relative(eigenP.Residual, sum.FrobeniusNorm()), Relative(eigenE.Residual, e.FrobeniusNorm())));
        var lambda = eigenA.Value!.Values;
        var lambdaHat = eigenP.Value!.Values;
        var v = eigenA.Value.Vectors;
        var vHat = eigenP.Value.Vectors;
        var normF = e.FrobeniusNorm();
        var norm2 = eigenE.Value!.Values.Max(Math.Abs);
        var gap = lambdaHat[k] - lambda[k - 1];
        var originalGap = lambda[k] - lambda[k - 1];
        // eigenvalues computed in floating point are uncertain at the level of a few rounding errors in the matrix scale; a gap below that is not a gap
        var roundoff = 100 * n * Epsilon * Math.Max(a.FrobeniusNorm(), sum.FrobeniusNorm());

        // ‖sin Θ‖_F = ‖V̂⊥ᵀ Vₖ‖_F, formed from the complement of the perturbed subspace so that small angles keep their digits
        var sinSquared = 0.0;
        for (var p = k; p < n; p++)
            for (var q = 0; q < k; q++)
            {
                var dot = 0.0;
                for (var i = 0; i < n; i++) dot += vHat[i, p] * v[i, q];
                sinSquared += dot * dot;
            }
        var observed = Math.Sqrt(sinSquared);

        double? yws = originalGap > roundoff ? 2 * Math.Min(Math.Sqrt(k) * norm2, normF) / originalGap : null;
        ImmutableArray<double> values = [.. lambda];
        ImmutableArray<double> perturbedValues = [.. lambdaHat];
        if (gap <= roundoff)
        {
            var text = string.Create(CultureInfo.InvariantCulture,
                $"{PerturbationCodes.VacuousGap}: the separation δ = λ̂{k + 1} − λ{k} = {F(gap)} is not larger than the rounding level {F(roundoff)}, so the Davis–Kahan bound is vacuous and no number is given.");
            return new(ApproximationStatus.Unverified, PerturbationCodes.VacuousGap, PerturbationBoundKind.None, "none: the Davis–Kahan separation is not positive",
                k, values, perturbedValues, gap, originalGap, normF, norm2, null, null, yws, observed, true, residual, text);
        }
        var ev = e * DenseMatrix.FromColumns([.. Enumerable.Range(0, k).Select(v.Column)]);
        var bound = normF / gap;
        var residualBound = ev.FrobeniusNorm() / gap;
        var status = ResidualStatus(residual, ApproximationStatus.Conditional);
        var message = string.Create(CultureInfo.InvariantCulture,
            $"Davis–Kahan sin θ theorem with δ = λ̂{k + 1} − λ{k} = {F(gap)}, the separation between the {k} lowest eigenvalues of A and the remaining eigenvalues of A + E: ‖sin Θ‖_F ≤ ‖EVₖ‖_F / δ = {F(residualBound)} ≤ ‖E‖_F / δ = {F(bound)}. The bound holds on the condition δ > 0, which was checked numerically. Computed ‖sin Θ‖_F = {F(observed)}. Decomposition residual {F(residual)}.")
            + (yws is { } y ? string.Create(CultureInfo.InvariantCulture, $" The Yu–Wang–Samworth variant, which uses only the gap λ{k + 1} − λ{k} = {F(originalGap)} of A, gives {F(y)}.") : "");
        return new(status, null, PerturbationBoundKind.TheoremBound, "bound from the Davis–Kahan sin θ theorem (δ = λ̂ₖ₊₁ − λₖ), evaluated in floating point",
            k, values, perturbedValues, gap, originalGap, normF, norm2, bound, residualBound, yws, observed, false, residual, message);
    }

    private static DavisKahanBound DavisKahanRefused(ApproximationStatus status, string code, string text, int k)
        => new(status, code, PerturbationBoundKind.None, "none", k, [], [], double.NaN, double.NaN, double.NaN, double.NaN, null, null, null, double.NaN, false, double.NaN, $"{code}: {text}");

    // ---- linear systems -----------------------------------------------------------------------------------------------------------------------

    /// <summary>Condition numbers, backward errors and forward error estimates for a computed solution <paramref name="solution"/> of Ax = b.</summary>
    public static LinearSystemSensitivity LinearSystem(DenseMatrix a, IReadOnlyList<double> b, IReadOnlyList<double> solution)
    {
        ArgumentNullException.ThrowIfNull(a);
        ArgumentNullException.ThrowIfNull(b);
        ArgumentNullException.ThrowIfNull(solution);
        if (CheckSquare(a, "A") is { } bad) return LinearRefused(bad.Status, bad.Code, bad.Text);
        var n = a.Rows;
        if (b.Count != n || solution.Count != n) return LinearRefused(ApproximationStatus.Unverified, PerturbationCodes.InvalidArgument, "b and x̂ must have as many entries as A has rows.");
        if (b.Any(static x => !double.IsFinite(x)) || solution.Any(static x => !double.IsFinite(x))) return LinearRefused(ApproximationStatus.Unverified, PerturbationCodes.NonFiniteValue, "Every entry of b and x̂ must be finite.");

        var r = ResidualVector(a, solution, b);
        var normA = a.NormInfinity();
        var normX = solution.Max(Math.Abs);
        var normB = b.Max(Math.Abs);
        var normR = r.Max(Math.Abs);
        var denominator = normA * normX + normB;
        var eta = denominator == 0 ? (normR == 0 ? 0 : double.PositiveInfinity) : normR / denominator;
        var absAx = new double[n];
        for (var i = 0; i < n; i++)
        {
            var s = 0.0;
            for (var j = 0; j < n; j++) s += Math.Abs(a[i, j]) * Math.Abs(solution[j]);
            absAx[i] = s;
        }
        var omega = 0.0;
        for (var i = 0; i < n; i++)
        {
            var den = absAx[i] + Math.Abs(b[i]);
            if (den == 0) { if (r[i] != 0) omega = double.PositiveInfinity; continue; }
            omega = Math.Max(omega, Math.Abs(r[i]) / den);
        }

        var spectral = DenseSpectral.ConditionNumber(a);
        var inverse = a.Inverse();
        if (!inverse.IsOk)
        {
            var text = string.Create(CultureInfo.InvariantCulture,
                $"A is singular to working precision ({inverse.Diagnostic}), so κ∞(A), the Skeel condition number and the forward error estimates are infinite. Backward errors: η = {F(eta)}, ω = {F(omega)}.");
            return new(ApproximationStatus.Estimate, null, PerturbationBoundKind.FirstOrderEstimate, LinearBoundType, double.PositiveInfinity, spectral, double.PositiveInfinity,
                eta, omega, double.PositiveInfinity, double.PositiveInfinity, normR, ZeroOverZeroConvention, double.NaN, text);
        }
        var x = inverse.Value!;
        var check = (a * x - DenseMatrix.Identity(n)).NormInfinity();
        var normInverse = x.NormInfinity();
        var kappa = normA * normInverse;
        double skeel, componentwiseCondition;
        if (normX == 0)
        {
            skeel = double.NaN;
            componentwiseCondition = double.NaN;
        }
        else
        {
            var worstSkeel = 0.0;
            var worstFull = 0.0;
            for (var i = 0; i < n; i++)
            {
                double s = 0, t = 0;
                for (var j = 0; j < n; j++)
                {
                    s += Math.Abs(x[i, j]) * absAx[j];
                    t += Math.Abs(x[i, j]) * (absAx[j] + Math.Abs(b[j]));
                }
                worstSkeel = Math.Max(worstSkeel, s);
                worstFull = Math.Max(worstFull, t);
            }
            skeel = worstSkeel / normX;
            componentwiseCondition = worstFull / normX;
        }
        var normwiseForward = normX == 0 ? double.NaN : eta * normInverse * denominator / normX;
        var componentwiseForward = omega * componentwiseCondition;
        var status = check < 0.5 ? ApproximationStatus.Estimate : ApproximationStatus.Unverified;
        var message = string.Create(CultureInfo.InvariantCulture,
            $"κ∞(A) = {F(kappa)}, κ₂(A) = {F(spectral)}, Skeel condition {F(skeel)}. Backward errors: Rigal–Gaches η = {F(eta)}, Oettli–Prager ω = {F(omega)}. Forward error estimates ‖x − x̂‖∞/‖x̂‖∞: {F(normwiseForward)} (normwise, first order), {F(componentwiseForward)} (componentwise). The inverse used has ‖AX − I‖∞ = {F(check)}")
            + (check < 1 ? string.Create(CultureInfo.InvariantCulture, $", so ‖A⁻¹‖∞ lies in [{F(normInverse / (1 + check))}, {F(normInverse / (1 - check))}].") : ", so it does not determine ‖A⁻¹‖∞.");
        return new(status, null, PerturbationBoundKind.FirstOrderEstimate, LinearBoundType, kappa, spectral, skeel, eta, omega, normwiseForward, componentwiseForward,
            normR, ZeroOverZeroConvention, check, message);
    }

    private const string LinearBoundType =
        "condition numbers from an explicitly computed inverse and exact backward error formulas (Rigal–Gaches, Oettli–Prager), evaluated in floating point; forward errors are first-order estimates";

    private static LinearSystemSensitivity LinearRefused(ApproximationStatus status, string code, string text)
        => new(status, code, PerturbationBoundKind.None, "none", double.NaN, double.NaN, double.NaN, double.NaN, double.NaN, double.NaN, double.NaN, double.NaN, ZeroOverZeroConvention, double.NaN, $"{code}: {text}");

    /// <summary>b − Ax̂ with each entry accumulated in twice the working precision (error-free products and sums), then rounded once.</summary>
    private static double[] ResidualVector(DenseMatrix a, IReadOnlyList<double> x, IReadOnlyList<double> b)
    {
        var n = a.Rows;
        var r = new double[n];
        for (var i = 0; i < n; i++)
        {
            double sum = b[i], error = 0;
            for (var j = 0; j < n; j++)
            {
                var p = -a[i, j] * x[j];
                if (p == 0) continue;
                var pe = Math.FusedMultiplyAdd(-a[i, j], x[j], -p);
                var t = sum + p;
                var z = t - sum;
                error += (sum - (t - z)) + (p - z) + pe;
                sum = t;
            }
            r[i] = sum + error;
        }
        return r;
    }

    // ---- pseudospectra ------------------------------------------------------------------------------------------------------------------------

    /// <summary>Computes the complex Schur form of A once, checks its residual, and returns an evaluator for σ_min(zI − A).</summary>
    public static ResolventEvaluator Resolvent(DenseMatrix a)
    {
        ArgumentNullException.ThrowIfNull(a);
        if (CheckSquare(a, "A") is { } bad) return new(bad.Status, bad.Code, null, double.NaN, $"{bad.Code}: {bad.Text}");
        var schur = DenseSpectral.Schur(a);
        if (!schur.IsOk)
        {
            var (status, code) = schur.Status == LinearStatus.ResourceLimit
                ? (ApproximationStatus.ResourceLimited, PerturbationCodes.SizeLimit)
                : (ApproximationStatus.Unverified, PerturbationCodes.DecompositionFailed);
            return new(status, code, null, double.NaN, $"{code}: the complex Schur form failed: {schur.Diagnostic}");
        }
        var residual = SchurResidual(schur);
        var verdict = ResidualStatus(residual, ApproximationStatus.Numerical);
        var message = string.Create(CultureInfo.InvariantCulture, $"Complex Schur form with residual {F(residual)}.")
            + (verdict == ApproximationStatus.Unverified ? $" The residual exceeds {F(ResidualTolerance)}, so σ_min values computed from it are unverified." : "");
        return new(verdict, null, schur.Value, residual, message);
    }

    /// <summary>
    /// σ_min(zI − A) on every point of <paramref name="grid"/>, with the levels ε, the grid estimates of the pseudospectral abscissa for each level and the
    /// grid estimate of the Kreiss constant.
    /// </summary>
    public static PseudospectrumResult Pseudospectrum(DenseMatrix a, PseudospectrumGrid grid, IReadOnlyList<double> levels, SigmaMinMethod method = SigmaMinMethod.Automatic)
    {
        ArgumentNullException.ThrowIfNull(a);
        ArgumentNullException.ThrowIfNull(grid);
        ArgumentNullException.ThrowIfNull(levels);
        if (CheckSquare(a, "A") is { } bad) return PseudospectrumRefused(bad.Status, bad.Code, bad.Text);
        if (grid.XCount < 1 || grid.YCount < 1 || !double.IsFinite(grid.XMin) || !double.IsFinite(grid.XMax) || !double.IsFinite(grid.YMin) || !double.IsFinite(grid.YMax)
            || grid.XMin > grid.XMax || grid.YMin > grid.YMax)
            return PseudospectrumRefused(ApproximationStatus.Unverified, PerturbationCodes.InvalidArgument, "The grid needs finite ordered bounds and at least one point in each direction.");
        if (levels.Any(static l => !double.IsFinite(l) || l <= 0))
            return PseudospectrumRefused(ApproximationStatus.Unverified, PerturbationCodes.InvalidArgument, "Every level ε must be finite and positive.");
        var n = a.Rows;
        if (grid.Points > MaximumGridPoints)
            return PseudospectrumRefused(ApproximationStatus.ResourceLimited, PerturbationCodes.SizeLimit, $"The grid has {grid.Points} points; at most {MaximumGridPoints} are accepted.");
        if (grid.Points * (double)n * n > MaximumGridWork)
            return PseudospectrumRefused(ApproximationStatus.ResourceLimited, PerturbationCodes.SizeLimit,
                string.Create(CultureInfo.InvariantCulture, $"Grid points × n² is {F(grid.Points * (double)n * n)}; at most {F(MaximumGridWork)} is accepted. Use a coarser grid."));

        var evaluator = Resolvent(a);
        if (evaluator.IsRefused) return PseudospectrumRefused(evaluator.Status, evaluator.Refusal!, evaluator.Message);

        var xs = Enumerable.Range(0, grid.XCount).Select(grid.X).ToImmutableArray();
        var ys = Enumerable.Range(0, grid.YCount).Select(grid.Y).ToImmutableArray();
        var rows = ImmutableArray.CreateBuilder<ImmutableArray<double>>(grid.YCount);
        int lanczos = 0, svd = 0, fallback = 0, unconverged = 0;
        var sigma = new double[grid.YCount, grid.XCount];
        for (var j = 0; j < grid.YCount; j++)
        {
            var row = new double[grid.XCount];
            for (var i = 0; i < grid.XCount; i++)
            {
                var value = evaluator.SmallestSingularValue(new Complex(xs[i], ys[j]), method);
                switch (value.Method)
                {
                    case "inverse-lanczos" or "singular-shift": lanczos++; break;
                    case "svd-after-lanczos-failure": fallback++; break;
                    case "svd": svd++; break;
                }
                if (!value.Converged || !double.IsFinite(value.Value)) unconverged++;
                row[i] = value.Value;
                sigma[j, i] = value.Value;
            }
            rows.Add([.. row]);
        }

        var levelData = ImmutableArray.CreateBuilder<PseudospectralLevel>();
        foreach (var epsilon in levels)
        {
            double? abscissa = null;
            int inside = 0;
            bool right = false, boundary = false;
            for (var j = 0; j < grid.YCount; j++)
                for (var i = 0; i < grid.XCount; i++)
                {
                    if (!(sigma[j, i] <= epsilon)) continue;
                    inside++;
                    if (abscissa is null || xs[i] > abscissa) abscissa = xs[i];
                    if (i == grid.XCount - 1) right = true;
                    if (i == 0 || j == 0 || i == grid.XCount - 1 || j == grid.YCount - 1) boundary = true;
                }
            levelData.Add(new(epsilon, abscissa, inside, right, boundary));
        }

        double? kreiss = null;
        var kreissEdge = false;
        if (evaluator.Eigenvalues.Any(static l => l.Real > 0)) kreiss = double.PositiveInfinity;
        else
        {
            for (var j = 0; j < grid.YCount; j++)
                for (var i = 0; i < grid.XCount; i++)
                {
                    if (!(xs[i] > 0) || double.IsNaN(sigma[j, i])) continue;
                    var ratio = sigma[j, i] == 0 ? double.PositiveInfinity : xs[i] / sigma[j, i];
                    if (kreiss is null || ratio > kreiss)
                    {
                        kreiss = ratio;
                        kreissEdge = i == grid.XCount - 1 || j == 0 || j == grid.YCount - 1;
                    }
                }
        }

        var status = ApproximationStatuses.Weakest(ApproximationStatus.Estimate, evaluator.Status, unconverged > 0 ? ApproximationStatus.Unverified : ApproximationStatus.Estimate);
        var methodText = lanczos + fallback > 0 ? "inverse Lanczos on the triangular Schur factor" + (svd + fallback > 0 ? ", full SVD at some points" : "") : "full SVD of zI − T";
        var message = string.Create(CultureInfo.InvariantCulture,
            $"σ_min(zI − A) on a {grid.XCount} × {grid.YCount} grid ({methodText}). Schur residual {F(evaluator.Residual)}. The pseudospectral abscissa and Kreiss constant figures are grid estimates, not bounds; inverse Lanczos returns Ritz values, which do not fall below the true σ_min except by rounding.")
            + (fallback > 0 ? $" Inverse Lanczos did not converge at {fallback} points, which used the full SVD instead." : "")
            + (unconverged > 0 ? $" {unconverged} points have no converged value, so the result is unverified." : "")
            + (kreiss is { } kv && double.IsPositiveInfinity(kv) && evaluator.Eigenvalues.Any(static l => l.Real > 0) ? " An eigenvalue has positive real part, so the Kreiss constant is infinite." : "")
            + (kreiss is null ? " No grid point has Re z > 0, so the Kreiss constant is not available on this grid." : "");
        return new(status, null, PerturbationBoundKind.GridSample,
            "σ_min(zI − A) sampled on a grid, evaluated in floating point; level curves are sampled, not certified, and derived maxima are grid estimates",
            xs, ys, rows.ToImmutable(), [.. levels], levelData.ToImmutable(), evaluator.Eigenvalues, kreiss, kreissEdge,
            lanczos + fallback > 0 ? "inverse-lanczos" : "svd", lanczos, svd, fallback, unconverged, StartVectorDescription, SamplingNote, evaluator.Residual, message);
    }

    private static PseudospectrumResult PseudospectrumRefused(ApproximationStatus status, string code, string text)
        => new(status, code, PerturbationBoundKind.None, "none", [], [], [], [], [], [], null, false, "none", 0, 0, 0, 0, StartVectorDescription, SamplingNote, double.NaN,
            text.StartsWith(code, StringComparison.Ordinal) ? text : $"{code}: {text}");

    // ---- spectral analysis shared by the eigenvalue conditions and Bauer–Fike ----------------------------------------------------------------

    private sealed record Spectrum(
        ApproximationStatus Status,
        string? Refusal,
        List<EigenvalueCondition> Conditions,
        double EigenvectorCondition,
        bool Diagonalizable,
        double Residual,
        string Message);

    /// <summary>
    /// Eigenvalues, eigenvalue condition numbers and κ₂(V) from the complex Schur form. Eigenvalues within √u ‖A‖_F of each other are grouped into
    /// clusters (single linkage). A cluster of m is defective when T − cI, c the cluster mean, has fewer than m singular values below
    /// max(10 × spread, 100 n u ‖A‖_F); otherwise its eigenvectors are an orthonormal basis of that numerical null space. Simple eigenvalues take right and
    /// left eigenvectors of T by substitution, perturbing a zero divisor to u ‖T‖_F as the reference implementations do.
    /// </summary>
    private static Spectrum Analyze(DenseMatrix a)
    {
        var schur = DenseSpectral.Schur(a);
        if (!schur.IsOk)
        {
            var (status, code) = schur.Status == LinearStatus.ResourceLimit
                ? (ApproximationStatus.ResourceLimited, PerturbationCodes.SizeLimit)
                : (ApproximationStatus.Unverified, PerturbationCodes.DecompositionFailed);
            return new(status, code, [], double.NaN, false, double.NaN, $"{code}: the complex Schur form failed: {schur.Diagnostic}");
        }
        var residual = SchurResidual(schur);
        var t = schur.Value!.T.ToArray();
        var n = t.GetLength(0);
        var lambda = Enumerable.Range(0, n).Select(i => t[i, i]).ToArray();
        var normT = Math.Max(schur.Value.T.FrobeniusNorm(), double.Epsilon);
        var clusterTolerance = Math.Sqrt(Epsilon) * Math.Max(a.FrobeniusNorm(), double.Epsilon);
        var small = Math.Max(Epsilon * normT, double.Epsilon);

        // single-linkage clusters by union-find
        var parent = Enumerable.Range(0, n).ToArray();
        int Find(int i) { while (parent[i] != i) i = parent[i] = parent[parent[i]]; return i; }
        for (var i = 0; i < n; i++)
            for (var j = i + 1; j < n; j++)
                if (Complex.Abs(lambda[i] - lambda[j]) <= clusterTolerance) parent[Find(i)] = Find(j);
        var clusters = Enumerable.Range(0, n).GroupBy(Find).Select(static g => g.ToArray()).ToList();

        var conditions = new EigenvalueCondition?[n];
        var vectors = new Complex[n][];
        var anyDefective = false;
        var notes = new List<string>();
        foreach (var cluster in clusters)
        {
            if (cluster.Length == 1)
            {
                var k = cluster[0];
                var right = RightEigenvector(t, k, small);
                var left = LeftEigenvector(t, k, small);
                vectors[k] = right;
                var overlap = Complex.Abs(Dot(left, right));
                var computed = overlap == 0 ? double.PositiveInfinity : Norm(left) * Norm(right) / overlap;
                if (computed > DefectiveConditionLimit || double.IsNaN(computed))
                {
                    conditions[k] = new(lambda[k], double.PositiveInfinity, computed, EigenvalueConditionKind.NumericallyDefective, 1,
                        string.Create(CultureInfo.InvariantCulture, $"computed 1/|yᴴx| = {F(computed)} exceeds {F(DefectiveConditionLimit)}, so the eigenvalue cannot be told from a defective one in double precision; reported as infinite"));
                    anyDefective = true;
                }
                else conditions[k] = new(lambda[k], computed, computed, EigenvalueConditionKind.Simple, 1, "1/|yᴴx| for a simple eigenvalue with unit right and left eigenvectors");
                continue;
            }
            var m = cluster.Length;
            var center = cluster.Aggregate(Complex.Zero, (s, i) => s + lambda[i]) / m;
            var spread = cluster.Max(i => Complex.Abs(lambda[i] - center));
            var shifted = (Complex[,])t.Clone();
            for (var i = 0; i < n; i++) shifted[i, i] -= center;
            var svd = EmbeddingSvd(shifted);
            var threshold = Math.Max(10 * spread, 100 * n * Epsilon * normT);
            Complex[][]? nullBasis = null;
            var geometricMultiplicity = 0;
            if (svd is not null)
            {
                geometricMultiplicity = CountSmall(svd, threshold);
                if (geometricMultiplicity >= m)
                {
                    var basis = NullBasis(svd, n, m, threshold, out var found);
                    if (found >= m) nullBasis = basis;
                }
            }
            if (nullBasis is null)
            {
                anyDefective = true;
                foreach (var k in cluster)
                {
                    vectors[k] = RightEigenvector(t, k, small);
                    conditions[k] = new(lambda[k], double.PositiveInfinity, double.NaN, EigenvalueConditionKind.Defective, m,
                        string.Create(CultureInfo.InvariantCulture, $"repeated {m} times (to within {F(clusterTolerance)}) with an eigenspace of numerical dimension {geometricMultiplicity} at tolerance {F(threshold)}; a defective eigenvalue has infinite condition number"));
                }
                notes.Add(string.Create(CultureInfo.InvariantCulture, $"The eigenvalue near {FC(center)} is repeated {m} times with an eigenspace of numerical dimension {geometricMultiplicity}."));
            }
            else
            {
                for (var c = 0; c < m; c++)
                {
                    var k = cluster[c];
                    vectors[k] = nullBasis[c];
                    conditions[k] = new(lambda[k], double.NaN, double.NaN, EigenvalueConditionKind.RepeatedComplete, m,
                        $"repeated {m} times with a complete eigenspace; the condition number of a single eigenvalue of the cluster is not defined");
                }
                notes.Add(string.Create(CultureInfo.InvariantCulture, $"The eigenvalue near {FC(center)} is repeated {m} times with a complete eigenspace."));
            }
        }

        double kappaV;
        if (anyDefective && conditions.Any(static c => c!.Kind == EigenvalueConditionKind.Defective)) kappaV = double.PositiveInfinity;
        else
        {
            var y = new Complex[n, n];
            for (var j = 0; j < n; j++)
            {
                var norm = Norm(vectors[j]);
                for (var i = 0; i < n; i++) y[i, j] = vectors[j][i] / norm;
            }
            var s = ComplexSingularValues(y);
            kappaV = s is null ? double.NaN : s[^1] == 0 ? double.PositiveInfinity : s[0] / s[^1];
        }
        var diagonalizable = !anyDefective && double.IsFinite(kappaV) && kappaV <= DefectiveConditionLimit;
        var verdict = ResidualStatus(residual, ApproximationStatus.Numerical);
        var message = string.Join(" ", notes)
            + (verdict == ApproximationStatus.Unverified ? $" The Schur residual exceeds {F(ResidualTolerance)}, so the figures are unverified." : "");
        return new(verdict, null, [.. conditions.Select(static c => c!)], kappaV, diagonalizable, residual, message.Trim());
    }

    /// <summary>A right eigenvector of upper triangular T for the eigenvalue T[k, k], by back substitution, rescaled whenever an entry grows past 1e100.</summary>
    private static Complex[] RightEigenvector(Complex[,] t, int k, double small)
    {
        var n = t.GetLength(0);
        var lambda = t[k, k];
        var y = new Complex[n];
        y[k] = Complex.One;
        for (var i = k - 1; i >= 0; i--)
        {
            var sum = Complex.Zero;
            for (var j = i + 1; j <= k; j++) sum += t[i, j] * y[j];
            var d = t[i, i] - lambda;
            if (Complex.Abs(d) < small) d = small;
            y[i] = -sum / d;
            if (Complex.Abs(y[i]) > 1e100) for (var j = i; j <= k; j++) y[j] *= 1e-100;
        }
        return y;
    }

    /// <summary>A left eigenvector w (wᴴT = λwᴴ) of upper triangular T for T[k, k], by forward substitution on Tᴴ.</summary>
    private static Complex[] LeftEigenvector(Complex[,] t, int k, double small)
    {
        var n = t.GetLength(0);
        var lambda = Complex.Conjugate(t[k, k]);
        var w = new Complex[n];
        w[k] = Complex.One;
        for (var i = k + 1; i < n; i++)
        {
            var sum = Complex.Zero;
            for (var j = k; j < i; j++) sum += Complex.Conjugate(t[j, i]) * w[j];
            var d = Complex.Conjugate(t[i, i]) - lambda;
            if (Complex.Abs(d) < small) d = small;
            w[i] = -sum / d;
            if (Complex.Abs(w[i]) > 1e100) for (var j = k; j <= i; j++) w[j] *= 1e-100;
        }
        return w;
    }

    /// <summary>The number of complex singular values (embedding values counted in pairs, rounded up) at or below the threshold.</summary>
    private static int CountSmall(Svd svd, double threshold) => (svd.SingularValues.Count(s => s <= threshold) + 1) / 2;

    /// <summary>
    /// An orthonormal basis of up to m complex vectors for the numerical null space of a complex matrix, from the right singular vectors of its real
    /// embedding: a null vector [p; q] of the embedding is the null vector p + iq of the matrix, and each one appears with its multiple by i, so the
    /// candidates are orthogonalized and the duplicates dropped.
    /// </summary>
    private static Complex[][] NullBasis(Svd svd, int n, int m, double threshold, out int found)
    {
        var chosen = new List<Complex[]>();
        var values = svd.SingularValues;
        for (var column = values.Length - 1; column >= 0 && chosen.Count < m; column--)
        {
            if (values[column] > threshold) break;
            var candidate = new Complex[n];
            for (var i = 0; i < n; i++) candidate[i] = new Complex(svd.V[i, column], svd.V[i + n, column]);
            for (var pass = 0; pass < 2; pass++)
                foreach (var c in chosen) Axpy(candidate, -Dot(c, candidate), c);
            var norm = Norm(candidate);
            if (norm < 0.5) continue;
            for (var i = 0; i < n; i++) candidate[i] /= norm;
            chosen.Add(candidate);
        }
        found = chosen.Count;
        return [.. chosen];
    }

    // ---- shared helpers -----------------------------------------------------------------------------------------------------------------------

    /// <summary>The singular values of a complex matrix in descending order, from the real 2n × 2n embedding (each value appears there twice).</summary>
    internal static double[]? ComplexSingularValues(Complex[,] m)
    {
        var svd = EmbeddingSvd(m);
        if (svd is null) return null;
        var s = svd.SingularValues;
        var result = new double[s.Length / 2];
        for (var i = 0; i < result.Length; i++) result[i] = 0.5 * (s[2 * i] + s[2 * i + 1]);
        return result;
    }

    private static Svd? EmbeddingSvd(Complex[,] m)
    {
        var rows = m.GetLength(0);
        var columns = m.GetLength(1);
        var data = new double[4 * rows * columns];
        var width = 2 * columns;
        for (var i = 0; i < rows; i++)
            for (var j = 0; j < columns; j++)
            {
                var z = m[i, j];
                data[i * width + j] = z.Real;
                data[i * width + j + columns] = -z.Imaginary;
                data[(i + rows) * width + j] = z.Imaginary;
                data[(i + rows) * width + j + columns] = z.Real;
            }
        var svd = DenseSpectral.SingularValueDecomposition(new DenseMatrix(2 * rows, width, data));
        return svd.IsOk ? svd.Value : null;
    }

    /// <summary>The Lanczos start vector: entries 1 + sin(j)/2 + i cos(√2 j)/2 for j = 1, ..., n, normalized.</summary>
    internal static Complex[] StartVector(int n)
    {
        var v = new Complex[n];
        for (var j = 0; j < n; j++) v[j] = new Complex(1 + 0.5 * Math.Sin(j + 1), 0.5 * Math.Cos(Math.Sqrt(2) * (j + 1)));
        var norm = Norm(v);
        if (norm > 0) for (var j = 0; j < n; j++) v[j] /= norm;
        return v;
    }

    /// <summary>xᴴy.</summary>
    internal static Complex Dot(Complex[] x, Complex[] y)
    {
        var s = Complex.Zero;
        for (var i = 0; i < x.Length; i++) s += Complex.Conjugate(x[i]) * y[i];
        return s;
    }

    /// <summary>y ← y + a x.</summary>
    internal static void Axpy(Complex[] y, Complex a, Complex[] x)
    {
        if (a == Complex.Zero) return;
        for (var i = 0; i < y.Length; i++) y[i] += a * x[i];
    }

    internal static double Norm(Complex[] x)
    {
        var scale = 0.0;
        foreach (var z in x) scale = Math.Max(scale, Math.Max(Math.Abs(z.Real), Math.Abs(z.Imaginary)));
        if (scale == 0 || !double.IsFinite(scale)) return scale;
        var s = 0.0;
        foreach (var z in x) { var re = z.Real / scale; var im = z.Imaginary / scale; s += re * re + im * im; }
        return scale * Math.Sqrt(s);
    }

    private static double SchurResidual(LinearOutcome<ComplexSchur> schur)
    {
        var q = schur.Value!.Q;
        var unitarity = (q.ConjugateTranspose() * q - ComplexDenseMatrix.Identity(q.Rows)).FrobeniusNorm();
        return Math.Max(schur.Residual, unitarity);
    }

    private static ApproximationStatus ResidualStatus(double residual, ApproximationStatus passing)
        => residual <= ResidualTolerance ? passing : ApproximationStatus.Unverified;

    private static double Relative(double residual, double norm) => norm == 0 ? residual : residual / norm;

    private static bool AllFinite(DenseMatrix m)
    {
        for (var i = 0; i < m.Rows; i++) for (var j = 0; j < m.Columns; j++) if (!double.IsFinite(m[i, j])) return false;
        return true;
    }

    private static (ApproximationStatus Status, string Code, string Text)? CheckSquare(DenseMatrix a, string name)
    {
        if (!a.IsSquare || a.Rows == 0) return (ApproximationStatus.Unverified, PerturbationCodes.InvalidArgument, $"{name} must be a nonempty square matrix.");
        if (a.Rows > MaximumDimension) return (ApproximationStatus.ResourceLimited, PerturbationCodes.SizeLimit, $"{name} has {a.Rows} rows; at most {MaximumDimension} are accepted.");
        if (!AllFinite(a)) return (ApproximationStatus.Unverified, PerturbationCodes.NonFiniteValue, $"Every entry of {name} must be finite.");
        return null;
    }

    private static string F(double value) => value.ToString("G4", CultureInfo.InvariantCulture);

    private static string FC(Complex value) => value.Imaginary == 0 ? F(value.Real) : $"{F(value.Real)} {(value.Imaginary < 0 ? "−" : "+")} {F(Math.Abs(value.Imaginary))}i";
}
