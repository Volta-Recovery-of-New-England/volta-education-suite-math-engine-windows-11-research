using System.Collections.Immutable;
using System.Globalization;
using System.Numerics;
using System.Text;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.LinearAlgebra;

/// <summary>The matrix equations <see cref="MatrixEquations"/> solves.</summary>
public enum MatrixEquationKind
{
    /// <summary>AX + XB = C.</summary>
    Sylvester,
    /// <summary>AX + XA* + Q = 0.</summary>
    ContinuousLyapunov,
    /// <summary>AXA* − X + Q = 0.</summary>
    DiscreteStein,
    /// <summary>AᵀX + XA − XBR⁻¹BᵀX + Q = 0.</summary>
    ContinuousRiccati,
    /// <summary>AᵀXA − X − AᵀXB(R + BᵀXB)⁻¹BᵀXA + Q = 0.</summary>
    DiscreteRiccati,
}

/// <summary>Codes for matrix equations that are refused. Each is written as <c>unsupported:</c> followed by the reason.</summary>
public static class MatrixEquationCodes
{
    /// <summary>The Sylvester or Lyapunov operator is singular: A and −B share an eigenvalue, so the solution is not unique for every right-hand side.</summary>
    public const string SylvesterSingular = "unsupported:sylvester-singular";

    /// <summary>The Stein operator is singular: two eigenvalues of A satisfy λ·conj(μ) = 1.</summary>
    public const string SteinSingular = "unsupported:stein-singular";

    /// <summary>The Riccati equation has no stabilizing solution: a rank test failed, or the Hamiltonian or symplectic spectrum touches the stability boundary.</summary>
    public const string RiccatiNoStabilizingSolution = "unsupported:riccati-no-stabilizing-solution";

    /// <summary>A Schur or QZ iteration did not converge within its bound.</summary>
    public const string NoConvergence = "unsupported:schur-no-convergence";
}

/// <summary>
/// sep(A, −B), the smallest singular value of the operator X ↦ AX + XB (or of another linear matrix operator), with a label that says how it was obtained.
/// <see cref="FromKroneckerSvd"/> is true when it was read from the SVD of the formed Kronecker matrix; otherwise it is an inverse power iteration
/// estimate with <see cref="Iterations"/> steps.
/// </summary>
public sealed record SeparationEstimate(double Value, string Label, bool FromKroneckerSvd, int Iterations);

/// <summary>
/// The answer to a matrix equation. A solved equation carries its solution (real, complex or exact), the relative residual recomputed from the data, a
/// separation or conditioning figure with a label, and sentences of evidence for solvability and uniqueness. A refused equation carries a code, a message
/// that starts with the code, and, where one exists, the eigenvalue or polynomial that witnesses the refusal.
/// </summary>
/// <param name="Kind">The equation.</param>
/// <param name="Status">The weakest label of every part of the computation.</param>
/// <param name="Refusal">The refusal code, or null when a solution was produced.</param>
/// <param name="Solution">The real solution, when the data was real.</param>
/// <param name="ComplexSolution">The complex solution, when the data was complex.</param>
/// <param name="ExactSolution">The exact solution, from the exact rational route.</param>
/// <param name="RelativeResidual">The Frobenius norm of the substituted equation relative to the norms of its terms.</param>
/// <param name="Separation">The separation of the solving operator (or of the closed-loop operator for a Riccati equation).</param>
/// <param name="SeparationLabel">How <paramref name="Separation"/> was obtained.</param>
/// <param name="Evidence">Sentences that support solvability and uniqueness: eigenvalue margins, stability tests and rank tests with their singular values.</param>
/// <param name="Caveats">Conditions under which the usual guarantees do not apply, such as an unstable A for a Lyapunov equation.</param>
/// <param name="ClosedLoopEigenvalues">For a Riccati equation, the eigenvalues of the closed-loop matrix.</param>
/// <param name="WitnessEigenvalue">For a refusal, the eigenvalue that makes the operator singular, when it is known.</param>
/// <param name="WitnessPolynomial">For an exact refusal without a rational witness, the common factor of the characteristic polynomials.</param>
/// <param name="SchurReconstruction">The relative reconstruction error of the (reordered) Schur form used, or NaN when none was used.</param>
/// <param name="SchurUnitarity">The loss of unitarity of the Schur vectors used, or NaN when none was used.</param>
/// <param name="Method">The algorithm.</param>
/// <param name="Message">A summary, or for a refusal the code followed by the reason.</param>
public sealed record MatrixEquationResult(
    MatrixEquationKind Kind,
    ApproximationStatus Status,
    string? Refusal,
    DenseMatrix? Solution,
    ComplexDenseMatrix? ComplexSolution,
    ExactMatrix? ExactSolution,
    double RelativeResidual,
    double Separation,
    string SeparationLabel,
    ImmutableArray<string> Evidence,
    ImmutableArray<string> Caveats,
    ImmutableArray<Complex> ClosedLoopEigenvalues,
    Complex? WitnessEigenvalue,
    string? WitnessPolynomial,
    double SchurReconstruction,
    double SchurUnitarity,
    string Method,
    string Message)
{
    /// <summary>True when no solution was produced.</summary>
    public bool IsRefused => Refusal is not null;
}

/// <summary>
/// Solvers for the Sylvester equation AX + XB = C, the continuous Lyapunov equation AX + XA* + Q = 0, the discrete Stein equation AXA* − X + Q = 0 and
/// the continuous and discrete algebraic Riccati equations. The linear equations are solved by the Bartels-Stewart method on complex Schur forms, with
/// an exact rational route by Kronecker vectorization. The continuous Riccati equation is solved by Laub's Schur method on the Hamiltonian matrix and the
/// discrete one by QZ on the symplectic pencil, each with its stable subspace moved to the front by reordering the Schur form. Every residual is
/// recomputed from the data, independently of the solver, and every solution carries a separation figure whose label says whether it came from the SVD
/// of the Kronecker matrix or from an inverse power iteration. No random number generator is used: the iteration starts from a fixed vector.
/// </summary>
public static class MatrixEquations
{
    private const double Epsilon = 2.220446049250313e-16;

    /// <summary>The largest Kronecker matrix (rows of X times columns of X) whose SVD gives sep directly; above it sep is estimated by inverse iteration.</summary>
    public const int KroneckerSvdLimit = 64;

    /// <summary>The largest dimension of A or B the numerical linear solvers accept.</summary>
    public const int DenseDimensionLimit = 256;

    /// <summary>The largest state dimension n the Riccati solvers accept; their Hamiltonian or pencil has dimension 2n.</summary>
    public const int RiccatiDimensionLimit = 128;

    /// <summary>The largest dimension for which the exact refusal names its witness from the characteristic polynomials.</summary>
    public const int ExactWitnessDimensionLimit = 32;

    /// <summary>The label of a separation read from the SVD of the formed Kronecker matrix.</summary>
    public const string SvdSeparationLabel = "computed from the SVD of the Kronecker matrix";

    /// <summary>The label of a separation estimated by inverse power iteration.</summary>
    public const string IterativeSeparationLabel =
        "estimated by inverse power iteration on K*K from a deterministic start vector (no random number generator is used); an estimate, not a bound";

    /// <summary>The label used when the exact route needs no conditioning figure.</summary>
    public const string ExactSeparationLabel = "not computed: the exact solution was substituted back with a zero residual";

    private const string NotComputedLabel = "not computed";

    private const int IterationLimit = 200;
    private const double LinearResidualBound = 1e-10;
    private const double RiccatiResidualBound = 1e-8;
    private const double ImaginaryBound = 1e-8;
    private const double SeparationConditionalBound = 1e-8;
    private const double BoundaryRefusal = 1e-7;
    private const double BoundaryConditional = 1e-6;
    private const double RankTolerance = 1e-10;
    private const double SubspaceTolerance = 1e-10;

    private const string BartelsStewart = "Bartels-Stewart on complex Schur forms";
    private const string ScalarDivision = "scalar division";
    private const string SteinBartelsStewart = "Bartels-Stewart for the Stein equation on the complex Schur form";
    private const string LaubSchur = "Laub's Schur method on the Hamiltonian matrix with an ordered complex Schur form";
    private const string SymplecticQz = "QZ on the symplectic pencil with an ordered generalized Schur form";
    private const string ExactSteinMethod = "exact Stein solve by Kronecker vectorization";

    // ---- Sylvester ------------------------------------------------------------------------------------------------------------------------------

    /// <summary>Solves AX + XB = C for real A (n × n), B (m × m) and C (n × m). The solution is real.</summary>
    public static MatrixEquationResult Sylvester(DenseMatrix a, DenseMatrix b, DenseMatrix c)
    {
        ArgumentNullException.ThrowIfNull(a);
        ArgumentNullException.ThrowIfNull(b);
        ArgumentNullException.ThrowIfNull(c);
        return SylvesterCore(ToComplex(a), ToComplex(b), ToComplex(c), real: true);
    }

    /// <summary>Solves AX + XB = C for complex A (n × n), B (m × m) and C (n × m).</summary>
    public static MatrixEquationResult Sylvester(ComplexDenseMatrix a, ComplexDenseMatrix b, ComplexDenseMatrix c)
    {
        ArgumentNullException.ThrowIfNull(a);
        ArgumentNullException.ThrowIfNull(b);
        ArgumentNullException.ThrowIfNull(c);
        return SylvesterCore(a.ToArray(), b.ToArray(), c.ToArray(), real: false);
    }

    private static MatrixEquationResult SylvesterCore(Complex[,] a, Complex[,] b, Complex[,] c, bool real)
    {
        const MatrixEquationKind kind = MatrixEquationKind.Sylvester;
        int n = a.GetLength(0), m = b.GetLength(0);
        if (n == 0 || m == 0 || a.GetLength(1) != n || b.GetLength(1) != m)
            return Refuse(kind, ApproximationCodes.InvalidArgument, BartelsStewart, "A and B must be nonempty square matrices.");
        if (c.GetLength(0) != n || c.GetLength(1) != m)
            return Refuse(kind, ApproximationCodes.InvalidArgument, BartelsStewart, Invariant($"C must be {n} x {m} to match A and B."));
        if (!AllFinite(a) || !AllFinite(b) || !AllFinite(c))
            return Refuse(kind, ApproximationCodes.InvalidArgument, BartelsStewart, "Every entry must be a finite number.");
        if (n > DenseDimensionLimit || m > DenseDimensionLimit)
            return TooLarge(kind, BartelsStewart, Invariant($"The Schur route accepts A and B up to {DenseDimensionLimit} rows; these have {n} and {m}."));
        var method = n == 1 && m == 1 ? ScalarDivision : BartelsStewart;

        if (!TrySchur(a, out var qa, out var ta, out var schurA))
            return Refuse(kind, MatrixEquationCodes.NoConvergence, method, schurA ?? "The Schur iteration did not converge.", status: ApproximationStatus.ResourceLimited);
        if (!TrySchur(b, out var qb, out var tb, out var schurB))
            return Refuse(kind, MatrixEquationCodes.NoConvergence, method, schurB ?? "The Schur iteration did not converge.", status: ApproximationStatus.ResourceLimited);

        var normA = Norm(a);
        var normB = Norm(b);
        var scale = Math.Max(normA + normB, double.Epsilon);
        var (gap, wi, wj) = SylvesterGap(ta, tb);
        var floor = 1e3 * Math.Max(n, m) * Epsilon;
        var margin = gap / scale;
        if (margin <= floor)
        {
            var lambda = ta[wi, wi];
            return Refuse(kind, MatrixEquationCodes.SylvesterSingular, method,
                Invariant($"A and −B share the eigenvalue {Format(lambda)}: the eigenvalue {Format(lambda)} of A and {Format(tb[wj, wj])} of B sum to {gap:G3}, ") +
                "so AX + XB = C has no unique solution.",
                [Invariant($"The smallest |λ + μ| over eigenvalues λ of A and μ of B is {gap:G3}, relative margin {margin:G3}, at or below the threshold {floor:G3}.")],
                witness: lambda);
        }

        var op = SylvesterOperator(a, b, qa, ta, qb, tb);
        var xc = op.Solve(c);
        var evidence = new List<string>
        {
            Invariant($"The spectra of A and −B are disjoint: the smallest |λ + μ| over eigenvalues λ of A and μ of B is {gap:G3} (relative margin {margin:G3}), so the solution exists and is unique for every C."),
        };
        var caveats = new List<string>();
        var parts = new List<ApproximationStatus> { ApproximationStatus.Numerical };
        var (reconstruction, unitarity) = (Math.Max(Reconstruction(a, qa, ta), Reconstruction(b, qb, tb)), Math.Max(Unitarity(qa), Unitarity(qb)));
        CheckSchur(reconstruction, unitarity, 2 * Math.Max(n, m), parts, caveats);

        var x = Finish(xc, real, parts, caveats);
        var residual = Norm(Sub(Add(Mul(a, x), Mul(x, b)), c)) / Math.Max(scale * Norm(x) + Norm(c), double.Epsilon);
        CheckResidual(residual, LinearResidualBound, parts, caveats);

        var sep = Separation(op, forceIterative: false);
        var sepRelative = sep.Value / scale;
        evidence.Add(Invariant($"sep(A, −B) = {sep.Value:G6}, {sep.Label}; relative to ‖A‖ + ‖B‖ it is {sepRelative:G3}."));
        AddSeparationStatus(sep, sepRelative, parts, caveats);

        var status = ApproximationStatuses.Weakest(parts);
        var message = Invariant($"Solved AX + XB = C by {method}; relative residual {residual:G3}; sep(A, −B) = {sep.Value:G6}, {sep.Label}. ") + ApproximationStatuses.StatusLine(status);
        return Solved(kind, status, x, real, residual, sep, evidence, caveats, [], reconstruction, unitarity, method, message);
    }

    // ---- continuous Lyapunov --------------------------------------------------------------------------------------------------------------------

    /// <summary>Solves AX + XAᵀ + Q = 0 for real square A and Q.</summary>
    public static MatrixEquationResult ContinuousLyapunov(DenseMatrix a, DenseMatrix q)
    {
        ArgumentNullException.ThrowIfNull(a);
        ArgumentNullException.ThrowIfNull(q);
        return LyapunovCore(ToComplex(a), ToComplex(q), real: true);
    }

    /// <summary>Solves AX + XAᴴ + Q = 0 for complex square A and Q.</summary>
    public static MatrixEquationResult ContinuousLyapunov(ComplexDenseMatrix a, ComplexDenseMatrix q)
    {
        ArgumentNullException.ThrowIfNull(a);
        ArgumentNullException.ThrowIfNull(q);
        return LyapunovCore(a.ToArray(), q.ToArray(), real: false);
    }

    private static MatrixEquationResult LyapunovCore(Complex[,] a, Complex[,] q, bool real)
    {
        const MatrixEquationKind kind = MatrixEquationKind.ContinuousLyapunov;
        var n = a.GetLength(0);
        if (n == 0 || a.GetLength(1) != n) return Refuse(kind, ApproximationCodes.InvalidArgument, BartelsStewart, "A must be a nonempty square matrix.");
        if (q.GetLength(0) != n || q.GetLength(1) != n) return Refuse(kind, ApproximationCodes.InvalidArgument, BartelsStewart, Invariant($"Q must be {n} x {n} to match A."));
        if (!AllFinite(a) || !AllFinite(q)) return Refuse(kind, ApproximationCodes.InvalidArgument, BartelsStewart, "Every entry must be a finite number.");
        if (n > DenseDimensionLimit) return TooLarge(kind, BartelsStewart, Invariant($"The Schur route accepts A up to {DenseDimensionLimit} rows; this one has {n}."));
        var method = n == 1 ? ScalarDivision : BartelsStewart;

        if (!TrySchur(a, out var qa, out var ta, out var why))
            return Refuse(kind, MatrixEquationCodes.NoConvergence, method, why ?? "The Schur iteration did not converge.", status: ApproximationStatus.ResourceLimited);
        // Aᴴ = (QJ)(J Tᴴ J)(QJ)ᴴ with J the reversal, and J Tᴴ J is upper triangular; the same eigenvalues pair up exactly.
        var (qb, tb) = ReversedAdjointSchur(qa, ta);
        var ah = H(a);

        var normA = Norm(a);
        var scale = Math.Max(2 * normA, double.Epsilon);
        var (gap, wi, wj) = SylvesterGap(ta, tb);
        var floor = 1e3 * n * Epsilon;
        var margin = gap / scale;
        if (margin <= floor)
        {
            var lambda = ta[wi, wi];
            return Refuse(kind, MatrixEquationCodes.SylvesterSingular, method,
                Invariant($"A and −A* share the eigenvalue {Format(lambda)}: λ = {Format(lambda)} and μ = {Format(ta[n - 1 - wj, n - 1 - wj])} of A have λ + conj(μ) = {gap:G3}, ") +
                "so the Lyapunov equation has no unique solution.",
                [Invariant($"The smallest |λ + conj(μ)| over eigenvalues λ, μ of A is {gap:G3}, relative margin {margin:G3}, at or below the threshold {floor:G3}.")],
                witness: lambda);
        }

        var op = SylvesterOperator(a, ah, qa, ta, qb, tb);
        var xc = op.Solve(Scale(-1, q));
        var hermitianQ = IsHermitian(q);
        if (hermitianQ) xc = Scale(0.5, Add(xc, H(xc)));

        var evidence = new List<string>
        {
            Invariant($"No two eigenvalues of A satisfy λ + conj(μ) = 0: the smallest |λ + conj(μ)| is {gap:G3} (relative margin {margin:G3}), so the solution is unique."),
        };
        var caveats = new List<string>();
        var parts = new List<ApproximationStatus> { ApproximationStatus.Numerical };
        var maxReal = Enumerable.Range(0, n).Max(i => ta[i, i].Real);
        var stable = maxReal < 0;
        double? minQ = hermitianQ ? MinHermitianEigenvalue(q) : null;
        var psdQ = minQ is { } mq && mq >= -1e3 * n * Epsilon * Math.Max(Norm(q), double.Epsilon);
        if (stable)
            evidence.Add(Invariant($"A is stable: the largest real part of an eigenvalue is {maxReal:G6}."));
        else
            caveats.Add(Invariant($"A is not stable (the largest real part of an eigenvalue is {maxReal:G6}); a solution exists and is unique here, but it is not guaranteed to be positive semidefinite."));
        if (!hermitianQ) caveats.Add("Q is not Hermitian, so the solution is not guaranteed to be Hermitian or positive semidefinite.");
        else if (!psdQ) caveats.Add(Invariant($"Q is not positive semidefinite (its smallest eigenvalue is {minQ:G6}), so the solution is not guaranteed to be positive semidefinite."));
        else evidence.Add(Invariant($"Q is Hermitian positive semidefinite (smallest eigenvalue {minQ:G6})."));

        var (reconstruction, unitarity) = (Reconstruction(a, qa, ta), Unitarity(qa));
        CheckSchur(reconstruction, unitarity, n, parts, caveats);
        var x = Finish(xc, real, parts, caveats);
        if (stable && psdQ && MinHermitianEigenvalue(x) is { } minX)
            evidence.Add(Invariant($"With A stable and Q positive semidefinite, X = ∫ e^(At) Q e^(A*t) dt is positive semidefinite; its computed smallest eigenvalue is {minX:G6}."));

        var residual = Norm(Add(Add(Mul(a, x), Mul(x, ah)), q)) / Math.Max(scale * Norm(x) + Norm(q), double.Epsilon);
        CheckResidual(residual, LinearResidualBound, parts, caveats);
        var sep = Separation(op, forceIterative: false);
        var sepRelative = sep.Value / scale;
        evidence.Add(Invariant($"sep(A, −A*) = {sep.Value:G6}, {sep.Label}; relative to 2‖A‖ it is {sepRelative:G3}."));
        AddSeparationStatus(sep, sepRelative, parts, caveats);

        var status = ApproximationStatuses.Weakest(parts);
        var message = Invariant($"Solved AX + XA* + Q = 0 by {method}; relative residual {residual:G3}; sep(A, −A*) = {sep.Value:G6}, {sep.Label}. ") + ApproximationStatuses.StatusLine(status);
        return Solved(kind, status, x, real, residual, sep, evidence, caveats, [], reconstruction, unitarity, method, message);
    }

    // ---- discrete Stein -------------------------------------------------------------------------------------------------------------------------

    /// <summary>Solves AXAᵀ − X + Q = 0 for real square A and Q.</summary>
    public static MatrixEquationResult DiscreteStein(DenseMatrix a, DenseMatrix q)
    {
        ArgumentNullException.ThrowIfNull(a);
        ArgumentNullException.ThrowIfNull(q);
        return SteinCore(ToComplex(a), ToComplex(q), real: true);
    }

    /// <summary>Solves AXAᴴ − X + Q = 0 for complex square A and Q.</summary>
    public static MatrixEquationResult DiscreteStein(ComplexDenseMatrix a, ComplexDenseMatrix q)
    {
        ArgumentNullException.ThrowIfNull(a);
        ArgumentNullException.ThrowIfNull(q);
        return SteinCore(a.ToArray(), q.ToArray(), real: false);
    }

    private static MatrixEquationResult SteinCore(Complex[,] a, Complex[,] q, bool real)
    {
        const MatrixEquationKind kind = MatrixEquationKind.DiscreteStein;
        var n = a.GetLength(0);
        if (n == 0 || a.GetLength(1) != n) return Refuse(kind, ApproximationCodes.InvalidArgument, SteinBartelsStewart, "A must be a nonempty square matrix.");
        if (q.GetLength(0) != n || q.GetLength(1) != n) return Refuse(kind, ApproximationCodes.InvalidArgument, SteinBartelsStewart, Invariant($"Q must be {n} x {n} to match A."));
        if (!AllFinite(a) || !AllFinite(q)) return Refuse(kind, ApproximationCodes.InvalidArgument, SteinBartelsStewart, "Every entry must be a finite number.");
        if (n > DenseDimensionLimit) return TooLarge(kind, SteinBartelsStewart, Invariant($"The Schur route accepts A up to {DenseDimensionLimit} rows; this one has {n}."));
        var method = n == 1 ? ScalarDivision : SteinBartelsStewart;

        if (!TrySchur(a, out var qa, out var ta, out var why))
            return Refuse(kind, MatrixEquationCodes.NoConvergence, method, why ?? "The Schur iteration did not converge.", status: ApproximationStatus.ResourceLimited);
        var normA = Norm(a);
        var scale = normA * normA + 1;
        var (gap, wi, wj) = SteinGap(ta);
        var floor = 1e3 * n * Epsilon;
        var margin = gap / scale;
        if (margin <= floor)
        {
            var lambda = ta[wi, wi];
            return Refuse(kind, MatrixEquationCodes.SteinSingular, method,
                Invariant($"A has eigenvalues λ = {Format(lambda)} and μ = {Format(ta[wj, wj])} with λ·conj(μ) − 1 = {gap:G3}, so AXA* − X + Q = 0 has no unique solution."),
                [Invariant($"The smallest |λ·conj(μ) − 1| over eigenvalues λ, μ of A is {gap:G3}, relative margin {margin:G3}, at or below the threshold {floor:G3}.")],
                witness: lambda);
        }

        var ah = H(a);
        var op = SteinOperator(a, qa, ta);
        var xc = op.Solve(Scale(-1, q));
        var hermitianQ = IsHermitian(q);
        if (hermitianQ) xc = Scale(0.5, Add(xc, H(xc)));

        var radius = Enumerable.Range(0, n).Max(i => Complex.Abs(ta[i, i]));
        var evidence = new List<string>
        {
            Invariant($"No two eigenvalues of A satisfy λ·conj(μ) = 1: the smallest |λ·conj(μ) − 1| is {gap:G3} (relative margin {margin:G3}), so the solution is unique."),
        };
        var caveats = new List<string>();
        var parts = new List<ApproximationStatus> { ApproximationStatus.Numerical };
        double? minQ = hermitianQ ? MinHermitianEigenvalue(q) : null;
        var psdQ = minQ is { } mq && mq >= -1e3 * n * Epsilon * Math.Max(Norm(q), double.Epsilon);
        if (radius < 1) evidence.Add(Invariant($"The spectral radius of A is {radius:G6}, below 1."));
        else caveats.Add(Invariant($"The spectral radius of A is {radius:G6}, not below 1; the solution is unique here but is not guaranteed to be positive semidefinite."));
        if (!hermitianQ) caveats.Add("Q is not Hermitian, so the solution is not guaranteed to be Hermitian or positive semidefinite.");
        else if (!psdQ) caveats.Add(Invariant($"Q is not positive semidefinite (its smallest eigenvalue is {minQ:G6}), so the solution is not guaranteed to be positive semidefinite."));
        else evidence.Add(Invariant($"Q is Hermitian positive semidefinite (smallest eigenvalue {minQ:G6})."));

        var (reconstruction, unitarity) = (Reconstruction(a, qa, ta), Unitarity(qa));
        CheckSchur(reconstruction, unitarity, n, parts, caveats);
        var x = Finish(xc, real, parts, caveats);
        if (radius < 1 && psdQ && MinHermitianEigenvalue(x) is { } minX)
            evidence.Add(Invariant($"With spectral radius below 1 and Q positive semidefinite, X = Σ AᵏQ(A*)ᵏ is positive semidefinite; its computed smallest eigenvalue is {minX:G6}."));

        var axa = Mul(Mul(a, x), ah);
        var residual = Norm(Add(Sub(axa, x), q)) / Math.Max(normA * normA * Norm(x) + Norm(x) + Norm(q), double.Epsilon);
        CheckResidual(residual, LinearResidualBound, parts, caveats);
        var sep = Separation(op, forceIterative: false);
        var sepRelative = sep.Value / scale;
        evidence.Add(Invariant($"The smallest singular value of the Stein operator X ↦ AXA* − X is {sep.Value:G6}, {sep.Label}; relative to ‖A‖² + 1 it is {sepRelative:G3}."));
        AddSeparationStatus(sep, sepRelative, parts, caveats);

        var status = ApproximationStatuses.Weakest(parts);
        var message = Invariant($"Solved AXA* − X + Q = 0 by {method}; relative residual {residual:G3}; Stein separation {sep.Value:G6}, {sep.Label}. ") + ApproximationStatuses.StatusLine(status);
        return Solved(kind, status, x, real, residual, sep, evidence, caveats, [], reconstruction, unitarity, method, message);
    }

    // ---- continuous Riccati ---------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The stabilizing solution of AᵀX + XA − XBR⁻¹BᵀX + Q = 0, with A n × n, B n × m, Q symmetric positive semidefinite n × n and R symmetric positive
    /// definite m × m. The closed-loop matrix A − BR⁻¹BᵀX is reported with its eigenvalues.
    /// </summary>
    public static MatrixEquationResult ContinuousRiccati(DenseMatrix a, DenseMatrix b, DenseMatrix q, DenseMatrix r)
    {
        const MatrixEquationKind kind = MatrixEquationKind.ContinuousRiccati;
        if (ValidateRiccati(kind, LaubSchur, a, b, q, r, out var g) is { } invalid) return invalid;
        var n = a.Rows;
        var evidence = new List<string>();
        if (RankTests(kind, LaubSchur, a, b, q, discrete: false, evidence) is { } rankRefusal) return rankRefusal;

        // H = [[A, −G], [−Q, −Aᵀ]]
        var h = new Complex[2 * n, 2 * n];
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
            {
                h[i, j] = a[i, j];
                h[i, n + j] = -g[i, j];
                h[n + i, j] = -q[i, j];
                h[n + i, n + j] = -a[j, i];
            }
        if (!TrySchur(h, out var u, out var t, out var why))
            return Refuse(kind, MatrixEquationCodes.NoConvergence, LaubSchur, why ?? "The Schur iteration did not converge.", evidence, status: ApproximationStatus.ResourceLimited);
        var normH = Math.Max(Norm(h), double.Epsilon);
        var axis = Enumerable.Range(0, 2 * n).Min(i => Math.Abs(t[i, i].Real)) / normH;
        if (axis <= BoundaryRefusal)
        {
            var closest = Enumerable.Range(0, 2 * n).MinBy(i => Math.Abs(t[i, i].Real));
            return Refuse(kind, MatrixEquationCodes.RiccatiNoStabilizingSolution, LaubSchur,
                Invariant($"the Hamiltonian matrix has the eigenvalue {Format(t[closest, closest])} on the imaginary axis (|Re λ| / ‖H‖ = {axis:G3}, threshold {BoundaryRefusal:G3}), so there is no stabilizing solution."),
                evidence, witness: t[closest, closest]);
        }
        evidence.Add(Invariant($"The Hamiltonian matrix has no eigenvalue on the imaginary axis: the smallest |Re λ| / ‖H‖ is {axis:G3}."));

        Reorder(2 * n, k => t[k, k].Real < 0, k => SwapSchur(t, u, k));
        var stableFirst = Enumerable.Range(0, n).All(i => t[i, i].Real < 0) && Enumerable.Range(n, n).All(i => t[i, i].Real > 0);
        var reconstruction = Reconstruction(h, u, t);
        var unitarity = Unitarity(u);
        if (!stableFirst)
            return Refuse(kind, MatrixEquationCodes.RiccatiNoStabilizingSolution, LaubSchur,
                "the Hamiltonian matrix does not have exactly n eigenvalues in the open left half-plane, so there is no stabilizing solution.", evidence);

        var parts = new List<ApproximationStatus> { ApproximationStatus.Numerical };
        var caveats = new List<string>();
        if (axis <= BoundaryConditional)
        {
            parts.Add(ApproximationStatus.Conditional);
            caveats.Add(Invariant($"A Hamiltonian eigenvalue lies near the imaginary axis (|Re λ| / ‖H‖ = {axis:G3}), so the stable subspace is ill-determined."));
        }
        CheckSchur(reconstruction, unitarity, 2 * n, parts, caveats);
        evidence.Add(Invariant($"The reordered Schur form puts the {n} stable eigenvalues first; reconstruction ‖H − UTU*‖/‖H‖ = {reconstruction:G3}, unitarity ‖U*U − I‖ = {unitarity:G3}."));

        var x = GraphSolution(kind, LaubSchur, u, n, evidence, parts, caveats, out var graphRefusal);
        if (graphRefusal is not null || x is null) return graphRefusal!;

        var xa = x * a;
        var xgx = x * g * x;
        var res = a.Transpose() * x + xa - xgx + q;
        var residual = res.FrobeniusNorm() / Math.Max(2 * a.FrobeniusNorm() * x.FrobeniusNorm() + xgx.FrobeniusNorm() + q.FrobeniusNorm(), double.Epsilon);
        CheckResidual(residual, RiccatiResidualBound, parts, caveats);

        var closed = a - g * x;
        var closedLoop = DenseSpectral.Eigenvalues(closed);
        ImmutableArray<Complex> eigenvalues = closedLoop.IsOk ? [.. closedLoop.Value!] : [];
        if (!closedLoop.IsOk || eigenvalues.Any(static v => v.Real >= 0))
        {
            parts.Add(ApproximationStatus.Unverified);
            caveats.Add("The closed-loop matrix A − GX is not confirmed stable, so the computed solution is not confirmed to be the stabilizing one.");
        }
        else evidence.Add(Invariant($"The closed-loop matrix A − BR⁻¹BᵀX is stable: the largest real part of its eigenvalues is {eigenvalues.Max(static v => v.Real):G6}."));

        // Conditioning: the closed-loop Lyapunov operator Y ↦ A_clᵀY + YA_cl.
        var closedC = ToComplex(closed);
        var sep = ClosedLoopSeparation(closedC, discrete: false, out var sepFailure);
        var sepScale = Math.Max(2 * closed.FrobeniusNorm(), double.Epsilon);
        if (sepFailure is null)
        {
            evidence.Add(Invariant($"sep(A_clᵀ, −A_cl) of the closed-loop Lyapunov operator is {sep.Value:G6}, {sep.Label}; relative to 2‖A_cl‖ it is {sep.Value / sepScale:G3}."));
            AddSeparationStatus(sep, sep.Value / sepScale, parts, caveats);
        }
        else { parts.Add(ApproximationStatus.Unverified); caveats.Add(sepFailure); }

        var status = ApproximationStatuses.Weakest(parts);
        var message = Invariant($"Solved the continuous algebraic Riccati equation by {LaubSchur}; relative residual {residual:G3}; closed-loop eigenvalues {string.Join(", ", eigenvalues.Select(Format))}. ")
            + ApproximationStatuses.StatusLine(status);
        return Solved(kind, status, ToComplex(x), real: true, residual, sep, evidence, caveats, eigenvalues, reconstruction, unitarity, LaubSchur, message);
    }

    // ---- discrete Riccati -----------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The stabilizing solution of AᵀXA − X − AᵀXB(R + BᵀXB)⁻¹BᵀXA + Q = 0, with A n × n, B n × m, Q symmetric positive semidefinite and R symmetric
    /// positive definite. The closed-loop matrix A − B(R + BᵀXB)⁻¹BᵀXA is reported with its eigenvalues.
    /// </summary>
    public static MatrixEquationResult DiscreteRiccati(DenseMatrix a, DenseMatrix b, DenseMatrix q, DenseMatrix r)
    {
        const MatrixEquationKind kind = MatrixEquationKind.DiscreteRiccati;
        if (ValidateRiccati(kind, SymplecticQz, a, b, q, r, out var g) is { } invalid) return invalid;
        var n = a.Rows;
        var evidence = new List<string>();
        if (RankTests(kind, SymplecticQz, a, b, q, discrete: true, evidence) is { } rankRefusal) return rankRefusal;

        // L = [[A, 0], [−Q, I]], M = [[I, G], [0, Aᵀ]]
        var l = new Complex[2 * n, 2 * n];
        var mm = new Complex[2 * n, 2 * n];
        for (var i = 0; i < n; i++)
        {
            l[n + i, n + i] = 1;
            mm[i, i] = 1;
            for (var j = 0; j < n; j++)
            {
                l[i, j] = a[i, j];
                l[n + i, j] = -q[i, j];
                mm[i, n + j] = g[i, j];
                mm[n + i, n + j] = a[j, i];
            }
        }
        var qz = GeneralizedEigen.Qz(l, mm);
        if (qz.Status == ApproximationStatus.ResourceLimited || qz.Schur is null)
            return Refuse(kind, MatrixEquationCodes.NoConvergence, SymplecticQz, "The QZ iteration on the symplectic pencil did not finish: " + qz.Message, evidence, status: ApproximationStatus.ResourceLimited);
        if (qz.Refusal is not null)
            return Refuse(kind, MatrixEquationCodes.RiccatiNoStabilizingSolution, SymplecticQz, "the symplectic pencil is not a regular pencil the QZ route can order: " + qz.Message, evidence);

        var s = qz.Schur.S.ToArray();
        var tt = qz.Schur.T.ToArray();
        var qq = qz.Schur.Q.ToArray();
        var z = qz.Schur.Z.ToArray();
        double CircleDistance(int i)
        {
            var (alpha, beta) = (Complex.Abs(s[i, i]), Complex.Abs(tt[i, i]));
            var top = Math.Max(alpha, beta);
            return top == 0 ? 0 : Math.Abs(alpha - beta) / top;
        }
        var circle = Enumerable.Range(0, 2 * n).Min(CircleDistance);
        if (circle <= BoundaryRefusal)
        {
            var closest = Enumerable.Range(0, 2 * n).MinBy(CircleDistance);
            Complex? lambda = Complex.Abs(tt[closest, closest]) == 0 ? null : s[closest, closest] / tt[closest, closest];
            return Refuse(kind, MatrixEquationCodes.RiccatiNoStabilizingSolution, SymplecticQz,
                Invariant($"the symplectic pencil has the eigenvalue {(lambda is { } v ? Format(v) : "0/0")} on the unit circle (relative distance {circle:G3}, threshold {BoundaryRefusal:G3}), so there is no stabilizing solution."),
                evidence, witness: lambda);
        }
        evidence.Add(Invariant($"The symplectic pencil has no eigenvalue on the unit circle: the smallest relative distance ||α| − |β|| / max(|α|, |β|) is {circle:G3}."));

        Reorder(2 * n, k => Complex.Abs(s[k, k]) < Complex.Abs(tt[k, k]), k => SwapPencil(s, tt, qq, z, k));
        var insideFirst = Enumerable.Range(0, n).All(i => Complex.Abs(s[i, i]) < Complex.Abs(tt[i, i]))
            && Enumerable.Range(n, n).All(i => Complex.Abs(s[i, i]) > Complex.Abs(tt[i, i]));
        var reconstruction = Math.Max(Norm(Sub(Mul(Mul(qq, s), H(z)), l)) / Math.Max(Norm(l), double.Epsilon),
            Norm(Sub(Mul(Mul(qq, tt), H(z)), mm)) / Math.Max(Norm(mm), double.Epsilon));
        var unitarity = Math.Max(Unitarity(qq), Unitarity(z));
        if (!insideFirst)
            return Refuse(kind, MatrixEquationCodes.RiccatiNoStabilizingSolution, SymplecticQz,
                "the symplectic pencil does not have exactly n eigenvalues inside the unit circle, so there is no stabilizing solution.", evidence);

        var parts = new List<ApproximationStatus> { ApproximationStatus.Numerical };
        var caveats = new List<string>();
        if (circle <= BoundaryConditional)
        {
            parts.Add(ApproximationStatus.Conditional);
            caveats.Add(Invariant($"A pencil eigenvalue lies near the unit circle (relative distance {circle:G3}), so the stable deflating subspace is ill-determined."));
        }
        CheckSchur(reconstruction, unitarity, 2 * n, parts, caveats);
        evidence.Add(Invariant($"The reordered generalized Schur form puts the {n} eigenvalues inside the unit circle first; reconstruction {reconstruction:G3}, unitarity {unitarity:G3}."));

        var x = GraphSolution(kind, SymplecticQz, z, n, evidence, parts, caveats, out var graphRefusal);
        if (graphRefusal is not null || x is null) return graphRefusal!;

        var bt = b.Transpose();
        var w = r + bt * x * b;
        var gain = w.SolveMany(bt * x * a);
        if (!gain.IsOk)
            return Refuse(kind, MatrixEquationCodes.RiccatiNoStabilizingSolution, SymplecticQz, "R + BᵀXB is singular for the computed X: " + gain.Diagnostic, evidence);
        var atxa = a.Transpose() * x * a;
        var correction = a.Transpose() * x * b * gain.Value!;
        var res = atxa - x - correction + q;
        var residual = res.FrobeniusNorm() / Math.Max(atxa.FrobeniusNorm() + x.FrobeniusNorm() + correction.FrobeniusNorm() + q.FrobeniusNorm(), double.Epsilon);
        CheckResidual(residual, RiccatiResidualBound, parts, caveats);

        var closed = a - b * gain.Value!;
        var closedLoop = DenseSpectral.Eigenvalues(closed);
        ImmutableArray<Complex> eigenvalues = closedLoop.IsOk ? [.. closedLoop.Value!] : [];
        var radius = eigenvalues.Length == 0 ? double.NaN : eigenvalues.Max(static v => Complex.Abs(v));
        if (!closedLoop.IsOk || !(radius < 1))
        {
            parts.Add(ApproximationStatus.Unverified);
            caveats.Add("The closed-loop spectral radius is not confirmed below 1, so the computed solution is not confirmed to be the stabilizing one.");
        }
        else evidence.Add(Invariant($"The closed-loop matrix A − B(R + BᵀXB)⁻¹BᵀXA has spectral radius {radius:G6}, below 1."));

        var closedC = ToComplex(closed);
        var sep = ClosedLoopSeparation(closedC, discrete: true, out var sepFailure);
        var sepScale = closed.FrobeniusNorm() * closed.FrobeniusNorm() + 1;
        if (sepFailure is null)
        {
            evidence.Add(Invariant($"The smallest singular value of the closed-loop Stein operator Y ↦ A_clᵀYA_cl − Y is {sep.Value:G6}, {sep.Label}; relative to ‖A_cl‖² + 1 it is {sep.Value / sepScale:G3}."));
            AddSeparationStatus(sep, sep.Value / sepScale, parts, caveats);
        }
        else { parts.Add(ApproximationStatus.Unverified); caveats.Add(sepFailure); }

        var status = ApproximationStatuses.Weakest(parts);
        var message = Invariant($"Solved the discrete algebraic Riccati equation by {SymplecticQz}; relative residual {residual:G3}; closed-loop spectral radius {radius:G6}. ")
            + ApproximationStatuses.StatusLine(status);
        return Solved(kind, status, ToComplex(x), real: true, residual, sep, evidence, caveats, eigenvalues, reconstruction, unitarity, SymplecticQz, message);
    }

    // ---- separation -----------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// sep(A, −B) = min over ‖X‖_F = 1 of ‖AX + XB‖_F, the smallest singular value of I ⊗ A + Bᵀ ⊗ I. For n·m up to <see cref="KroneckerSvdLimit"/> it is
    /// read from the SVD of that Kronecker matrix; above it, or when <paramref name="forceIterative"/> is set, it is estimated by inverse power iteration on
    /// K*K, using a Sylvester solve and its adjoint solve on the Schur forms, from a deterministic start vector.
    /// </summary>
    public static SeparationEstimate Separation(DenseMatrix a, DenseMatrix b, bool forceIterative = false)
    {
        ArgumentNullException.ThrowIfNull(a);
        ArgumentNullException.ThrowIfNull(b);
        if (!a.IsSquare || !b.IsSquare || a.Rows == 0 || b.Rows == 0) throw new ArgumentException("A and B must be nonempty square matrices.");
        var (ac, bc) = (ToComplex(a), ToComplex(b));
        if (!TrySchur(ac, out var qa, out var ta, out var whyA)) throw new InvalidOperationException(whyA);
        if (!TrySchur(bc, out var qb, out var tb, out var whyB)) throw new InvalidOperationException(whyB);
        return Separation(SylvesterOperator(ac, bc, qa, ta, qb, tb), forceIterative);
    }

    private static SeparationEstimate ClosedLoopSeparation(Complex[,] closed, bool discrete, out string? failure)
    {
        var closedT = Tr(closed);
        failure = null;
        if (!TrySchur(closedT, out var q1, out var t1, out var why))
        {
            failure = "The Schur form of the closed-loop matrix did not converge, so no conditioning figure was computed: " + why;
            return new(double.NaN, NotComputedLabel, false, 0);
        }
        if (discrete) return Separation(SteinOperator(closedT, q1, t1), forceIterative: false);
        var (q2, t2) = ReversedAdjointSchur(q1, t1);
        return Separation(SylvesterOperator(closedT, closed, q1, t1, q2, t2), forceIterative: false);
    }

    /// <summary>A linear operator on n × m matrices with its solve and adjoint solve.</summary>
    private sealed record MatrixOperator(int Rows, int Columns, Func<Complex[,], Complex[,]> Apply, Func<Complex[,], Complex[,]> Solve, Func<Complex[,], Complex[,]> SolveAdjoint);

    private static SeparationEstimate Separation(MatrixOperator op, bool forceIterative)
    {
        var size = op.Rows * op.Columns;
        if (!forceIterative && size <= KroneckerSvdLimit)
        {
            // Column k of the Kronecker matrix is vec(L(E_k)) for the k-th unit matrix in column-major order.
            var k = new Complex[size, size];
            for (var col = 0; col < size; col++)
            {
                var unit = new Complex[op.Rows, op.Columns];
                unit[col % op.Rows, col / op.Rows] = 1;
                var image = op.Apply(unit);
                for (var j = 0; j < op.Columns; j++)
                    for (var i = 0; i < op.Rows; i++)
                        k[i + j * op.Rows, col] = image[i, j];
            }
            var sigma = SmallestSingularValue(k);
            if (double.IsFinite(sigma)) return new(sigma, SvdSeparationLabel, true, 0);
        }

        // Inverse power iteration on K*K: x ← K⁻¹ K⁻ᴴ x. Each value 1/‖K⁻ᴴx‖ with ‖x‖ = 1 is at least σ_min, so the estimate approaches it from above.
        var x = new Complex[op.Rows, op.Columns];
        for (var i = 0; i < op.Rows; i++)
            for (var j = 0; j < op.Columns; j++)
                x[i, j] = Math.Sin(1 + i + 1.618033988749895 * j * (j + 1)) + 0.5 * Math.Cos(0.7 * i * (i + 2) - 0.3 * j);
        x = Scale(1 / Norm(x), x);
        var estimate = double.NaN;
        var iterations = 0;
        for (var step = 1; step <= IterationLimit; step++)
        {
            iterations = step;
            var y = op.SolveAdjoint(x);
            var ny = Norm(y);
            if (!double.IsFinite(ny) || ny == 0) return new(0, IterativeSeparationLabel, false, iterations);
            var next = 1 / ny;
            var zz = op.Solve(y);
            var nz = Norm(zz);
            if (!double.IsFinite(nz) || nz == 0) return new(0, IterativeSeparationLabel, false, iterations);
            x = Scale(1 / nz, zz);
            var done = !double.IsNaN(estimate) && Math.Abs(next - estimate) <= 1e-10 * next;
            estimate = next;
            if (done) break;
        }
        return new(estimate, IterativeSeparationLabel, false, iterations);
    }

    private static MatrixOperator SylvesterOperator(Complex[,] a, Complex[,] b, Complex[,] qa, Complex[,] ta, Complex[,] qb, Complex[,] tb)
    {
        int n = a.GetLength(0), m = b.GetLength(0);
        return new(n, m,
            x => Add(Mul(a, x), Mul(x, b)),
            c => Mul(Mul(qa, TriangularSylvester(ta, tb, Mul(Mul(H(qa), c), qb))), H(qb)),
            // AᴴY + YBᴴ = G is, after the conjugate transpose, B W + W A = Gᴴ with W = Yᴴ.
            g => H(Mul(Mul(qb, TriangularSylvester(tb, ta, Mul(Mul(H(qb), H(g)), qa))), H(qa))));
    }

    private static MatrixOperator SteinOperator(Complex[,] a, Complex[,] qa, Complex[,] ta)
    {
        var n = a.GetLength(0);
        var ah = H(a);
        return new(n, n,
            x => Sub(Mul(Mul(a, x), ah), x),
            c => Mul(Mul(qa, TriangularStein(ta, Mul(Mul(H(qa), c), qa))), H(qa)),
            g => Mul(Mul(qa, TriangularSteinAdjoint(ta, Mul(Mul(H(qa), g), qa))), H(qa)));
    }

    // ---- triangular solvers ---------------------------------------------------------------------------------------------------------------------

    /// <summary>Solves T Y + Y R = F with T and R upper triangular, column by column; column j is a back substitution with T + R_jj I.</summary>
    private static Complex[,] TriangularSylvester(Complex[,] t, Complex[,] r, Complex[,] f)
    {
        int n = t.GetLength(0), m = r.GetLength(0);
        var y = new Complex[n, m];
        var rhs = new Complex[n];
        for (var j = 0; j < m; j++)
        {
            for (var i = 0; i < n; i++)
            {
                var sum = f[i, j];
                for (var k = 0; k < j; k++) sum -= r[k, j] * y[i, k];
                rhs[i] = sum;
            }
            var shift = r[j, j];
            for (var i = n - 1; i >= 0; i--)
            {
                var sum = rhs[i];
                for (var l = i + 1; l < n; l++) sum -= t[i, l] * y[l, j];
                y[i, j] = sum / (t[i, i] + shift);
            }
        }
        return y;
    }

    /// <summary>Solves T Y Tᴴ − Y = F with T upper triangular, from the last column back; column j is a back substitution with conj(T_jj) T − I.</summary>
    private static Complex[,] TriangularStein(Complex[,] t, Complex[,] f)
    {
        var n = t.GetLength(0);
        var y = new Complex[n, n];
        var w = new Complex[n];
        var rhs = new Complex[n];
        for (var j = n - 1; j >= 0; j--)
        {
            for (var i = 0; i < n; i++)
            {
                Complex sum = 0;
                for (var l = j + 1; l < n; l++) sum += y[i, l] * Complex.Conjugate(t[j, l]);
                w[i] = sum;
            }
            for (var i = 0; i < n; i++)
            {
                var sum = f[i, j];
                for (var k = i; k < n; k++) sum -= t[i, k] * w[k];
                rhs[i] = sum;
            }
            var c = Complex.Conjugate(t[j, j]);
            for (var i = n - 1; i >= 0; i--)
            {
                var sum = rhs[i];
                for (var l = i + 1; l < n; l++) sum -= c * t[i, l] * y[l, j];
                y[i, j] = sum / (c * t[i, i] - 1);
            }
        }
        return y;
    }

    /// <summary>Solves Tᴴ V T − V = F with T upper triangular, from the first column on; column j is a forward substitution with T_jj Tᴴ − I.</summary>
    private static Complex[,] TriangularSteinAdjoint(Complex[,] t, Complex[,] f)
    {
        var n = t.GetLength(0);
        var v = new Complex[n, n];
        var w = new Complex[n];
        var rhs = new Complex[n];
        for (var j = 0; j < n; j++)
        {
            for (var i = 0; i < n; i++)
            {
                Complex sum = 0;
                for (var l = 0; l < j; l++) sum += v[i, l] * t[l, j];
                w[i] = sum;
            }
            for (var i = 0; i < n; i++)
            {
                var sum = f[i, j];
                for (var k = 0; k <= i; k++) sum -= Complex.Conjugate(t[k, i]) * w[k];
                rhs[i] = sum;
            }
            var c = t[j, j];
            for (var i = 0; i < n; i++)
            {
                var sum = rhs[i];
                for (var l = 0; l < i; l++) sum -= c * Complex.Conjugate(t[l, i]) * v[l, j];
                v[i, j] = sum / (c * Complex.Conjugate(t[i, i]) - 1);
            }
        }
        return v;
    }

    private static (double Gap, int I, int J) SylvesterGap(Complex[,] ta, Complex[,] tb)
    {
        var (best, bi, bj) = (double.PositiveInfinity, 0, 0);
        for (var i = 0; i < ta.GetLength(0); i++)
            for (var j = 0; j < tb.GetLength(0); j++)
            {
                var d = Complex.Abs(ta[i, i] + tb[j, j]);
                if (d < best) (best, bi, bj) = (d, i, j);
            }
        return (best, bi, bj);
    }

    private static (double Gap, int I, int J) SteinGap(Complex[,] t)
    {
        var (best, bi, bj) = (double.PositiveInfinity, 0, 0);
        for (var i = 0; i < t.GetLength(0); i++)
            for (var j = 0; j < t.GetLength(0); j++)
            {
                var d = Complex.Abs(t[i, i] * Complex.Conjugate(t[j, j]) - 1);
                if (d < best) (best, bi, bj) = (d, i, j);
            }
        return (best, bi, bj);
    }

    // ---- Schur reordering -----------------------------------------------------------------------------------------------------------------------

    /// <summary>Moves every selected diagonal position to the front, keeping the relative order within each group, by adjacent swaps.</summary>
    private static void Reorder(int size, Func<int, bool> select, Action<int> swap)
    {
        var front = 0;
        for (var j = 0; j < size; j++)
        {
            if (!select(j)) continue;
            for (var k = j - 1; k >= front; k--) swap(k);
            front++;
        }
    }

    /// <summary>
    /// Swaps the diagonal entries k and k + 1 of an upper triangular Schur form T with Schur vectors Q, by the unitary rotation whose first column is the
    /// eigenvector [T_k,k+1; T_k+1,k+1 − T_kk] of the 2 × 2 block for its second eigenvalue. T ← GᴴTG and Q ← QG.
    /// </summary>
    private static void SwapSchur(Complex[,] t, Complex[,] q, int k)
    {
        var v1 = t[k, k + 1];
        var v2 = t[k + 1, k + 1] - t[k, k];
        var norm = Hypot(Complex.Abs(v1), Complex.Abs(v2));
        if (norm == 0) return;
        v1 /= norm;
        v2 /= norm;
        RotateRows(t, k, v1, v2);
        RotateColumns(t, k, v1, v2);
        RotateColumns(q, k, v1, v2);
        t[k + 1, k] = 0;
    }

    /// <summary>
    /// Swaps the diagonal pairs k and k + 1 of a generalized Schur form (S, T) with Qᴴ L Z = S and Qᴴ M Z = T. The right rotation's first column is the
    /// eigenvector of the 2 × 2 pencil block for its second pair; the left rotation then maps the parallel images of that vector under S and T to e₁.
    /// </summary>
    private static void SwapPencil(Complex[,] s, Complex[,] t, Complex[,] q, Complex[,] z, int k)
    {
        var w1 = t[k + 1, k + 1] * s[k, k] - s[k + 1, k + 1] * t[k, k];
        var w2 = t[k + 1, k + 1] * s[k, k + 1] - s[k + 1, k + 1] * t[k, k + 1];
        var (x1, x2) = (-w2, w1);
        var norm = Hypot(Complex.Abs(x1), Complex.Abs(x2));
        if (norm == 0) return;
        x1 /= norm;
        x2 /= norm;
        RotateColumns(s, k, x1, x2);
        RotateColumns(t, k, x1, x2);
        RotateColumns(z, k, x1, x2);
        var sNorm = Hypot(Complex.Abs(s[k, k]), Complex.Abs(s[k + 1, k]));
        var tNorm = Hypot(Complex.Abs(t[k, k]), Complex.Abs(t[k + 1, k]));
        var (y1, y2, yNorm) = sNorm >= tNorm ? (s[k, k], s[k + 1, k], sNorm) : (t[k, k], t[k + 1, k], tNorm);
        if (yNorm == 0) return;
        y1 /= yNorm;
        y2 /= yNorm;
        RotateRows(s, k, y1, y2);
        RotateRows(t, k, y1, y2);
        RotateColumns(q, k, y1, y2);
        s[k + 1, k] = 0;
        t[k + 1, k] = 0;
    }

    /// <summary>Rows k and k + 1 ← Gᴴ times them, for G = [[v1, −conj(v2)], [v2, conj(v1)]].</summary>
    private static void RotateRows(Complex[,] m, int k, Complex v1, Complex v2)
    {
        var (c1, c2) = (Complex.Conjugate(v1), Complex.Conjugate(v2));
        for (var col = 0; col < m.GetLength(1); col++)
        {
            var (x, y) = (m[k, col], m[k + 1, col]);
            m[k, col] = c1 * x + c2 * y;
            m[k + 1, col] = -v2 * x + v1 * y;
        }
    }

    /// <summary>Columns k and k + 1 ← them times G, for G = [[v1, −conj(v2)], [v2, conj(v1)]].</summary>
    private static void RotateColumns(Complex[,] m, int k, Complex v1, Complex v2)
    {
        var (c1, c2) = (Complex.Conjugate(v1), Complex.Conjugate(v2));
        for (var row = 0; row < m.GetLength(0); row++)
        {
            var (x, y) = (m[row, k], m[row, k + 1]);
            m[row, k] = x * v1 + y * v2;
            m[row, k + 1] = -x * c2 + y * c1;
        }
    }

    private static (Complex[,] Q, Complex[,] T) ReversedAdjointSchur(Complex[,] q, Complex[,] t)
    {
        var n = t.GetLength(0);
        var qr = new Complex[n, n];
        var tr = new Complex[n, n];
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
            {
                qr[i, j] = q[i, n - 1 - j];
                tr[i, j] = Complex.Conjugate(t[n - 1 - j, n - 1 - i]);
            }
        return (qr, tr);
    }

    // ---- Riccati helpers ------------------------------------------------------------------------------------------------------------------------

    private static MatrixEquationResult? ValidateRiccati(MatrixEquationKind kind, string method, DenseMatrix a, DenseMatrix b, DenseMatrix q, DenseMatrix r, out DenseMatrix g)
    {
        ArgumentNullException.ThrowIfNull(a);
        ArgumentNullException.ThrowIfNull(b);
        ArgumentNullException.ThrowIfNull(q);
        ArgumentNullException.ThrowIfNull(r);
        g = DenseMatrix.Zero(1, 1);
        var n = a.Rows;
        if (n == 0 || !a.IsSquare) return Refuse(kind, ApproximationCodes.InvalidArgument, method, "A must be a nonempty square matrix.");
        if (b.Rows != n || b.Columns == 0) return Refuse(kind, ApproximationCodes.InvalidArgument, method, Invariant($"B must have {n} rows to match A."));
        var m = b.Columns;
        if (q.Rows != n || q.Columns != n) return Refuse(kind, ApproximationCodes.InvalidArgument, method, Invariant($"Q must be {n} x {n} to match A."));
        if (r.Rows != m || r.Columns != m) return Refuse(kind, ApproximationCodes.InvalidArgument, method, Invariant($"R must be {m} x {m} to match the columns of B."));
        foreach (var matrix in new[] { a, b, q, r })
            for (var i = 0; i < matrix.Rows; i++)
                for (var j = 0; j < matrix.Columns; j++)
                    if (!double.IsFinite(matrix[i, j])) return Refuse(kind, ApproximationCodes.InvalidArgument, method, "Every entry must be a finite number.");
        if (n > RiccatiDimensionLimit)
            return TooLarge(kind, method, Invariant($"The Riccati solvers accept n up to {RiccatiDimensionLimit}, since they work on a matrix of dimension 2n; this A has {n} rows."));
        if (!q.IsSymmetric()) return Refuse(kind, ApproximationCodes.InvalidArgument, method, "Q must be symmetric.");
        var qEigen = DenseSpectral.SymmetricEigenSystem(q);
        var qFloor = -1e3 * n * Epsilon * Math.Max(q.FrobeniusNorm(), double.Epsilon);
        if (!qEigen.IsOk || qEigen.Value!.Values.Min() < qFloor)
            return Refuse(kind, ApproximationCodes.InvalidArgument, method,
                Invariant($"Q must be positive semidefinite; its smallest eigenvalue is {(qEigen.IsOk ? qEigen.Value!.Values.Min() : double.NaN):G6}."));
        if (!r.IsSymmetric() || !r.Cholesky().IsOk) return Refuse(kind, ApproximationCodes.InvalidArgument, method, "R must be symmetric positive definite.");
        var rInvBt = r.SolveMany(b.Transpose());
        if (!rInvBt.IsOk) return Refuse(kind, ApproximationCodes.InvalidArgument, method, "R must be symmetric positive definite: " + rInvBt.Diagnostic);
        var gRaw = b * rInvBt.Value!;
        g = 0.5 * (gRaw + gRaw.Transpose());
        return null;
    }

    /// <summary>
    /// The rank tests: rank [A − λI, B] = n (stabilizability) and rank [A − λI; Q] = n (detectability, since ker Q = ker Q^(1/2) for positive semidefinite Q)
    /// at every eigenvalue λ of A with Re λ ≥ 0 (continuous) or |λ| ≥ 1 (discrete). The rank is read from the smallest singular value.
    /// </summary>
    private static MatrixEquationResult? RankTests(MatrixEquationKind kind, string method, DenseMatrix a, DenseMatrix b, DenseMatrix q, bool discrete, List<string> evidence)
    {
        var n = a.Rows;
        var m = b.Columns;
        var spectrum = DenseSpectral.Eigenvalues(a);
        if (!spectrum.IsOk)
            return Refuse(kind, MatrixEquationCodes.NoConvergence, method, "The eigenvalues of A for the rank tests did not converge: " + spectrum.Diagnostic, evidence, status: ApproximationStatus.ResourceLimited);
        var normA = Math.Max(a.FrobeniusNorm(), 1);
        var slack = 1e-10 * normA;
        var region = discrete ? "|λ| ≥ 1" : "Re λ ≥ 0";
        var tested = new List<Complex>();
        foreach (var lambda in spectrum.Value!)
        {
            var outside = discrete ? Complex.Abs(lambda) >= 1 - slack : lambda.Real >= -slack;
            if (!outside || tested.Any(v => Complex.Abs(v - lambda) <= 1e-10 * normA)) continue;
            tested.Add(lambda);
            var wide = new Complex[n, n + m];
            var tall = new Complex[2 * n, n];
            for (var i = 0; i < n; i++)
            {
                for (var j = 0; j < n; j++)
                {
                    var shifted = a[i, j] - (i == j ? lambda : Complex.Zero);
                    wide[i, j] = shifted;
                    tall[i, j] = shifted;
                    tall[n + i, j] = q[i, j];
                }
                for (var j = 0; j < m; j++) wide[i, n + j] = b[i, j];
            }
            var sigmaWide = SmallestSingularValue(wide);
            var sigmaTall = SmallestSingularValue(tall);
            var thresholdWide = RankTolerance * Math.Max(Norm(wide), double.Epsilon);
            var thresholdTall = RankTolerance * Math.Max(Norm(tall), double.Epsilon);
            var stabilizable = sigmaWide > thresholdWide;
            var detectable = sigmaTall > thresholdTall;
            evidence.Add(Invariant($"Stabilizability at λ = {Format(lambda)}: the smallest singular value of [A − λI, B] is {sigmaWide:G3} (threshold {thresholdWide:G3}), so its rank is {(stabilizable ? "n" : "below n")}."));
            evidence.Add(Invariant($"Detectability at λ = {Format(lambda)}: the smallest singular value of [A − λI; Q] is {sigmaTall:G3} (threshold {thresholdTall:G3}), so its rank is {(detectable ? "n" : "below n")}."));
            if (!stabilizable)
                return Refuse(kind, MatrixEquationCodes.RiccatiNoStabilizingSolution, method,
                    Invariant($"(A, B) is not stabilizable: rank [A − λI, B] < n at the eigenvalue λ = {Format(lambda)} with {region} (smallest singular value {sigmaWide:G3})."),
                    evidence, witness: lambda);
            if (!detectable)
                return Refuse(kind, MatrixEquationCodes.RiccatiNoStabilizingSolution, method,
                    Invariant($"(Q^(1/2), A) is not detectable: rank [A − λI; Q] < n at the eigenvalue λ = {Format(lambda)} with {region} (smallest singular value {sigmaTall:G3})."),
                    evidence, witness: lambda);
        }
        if (tested.Count == 0)
            evidence.Add($"A has no eigenvalue with {region}, so (A, B) is stabilizable and (Q^(1/2), A) is detectable without further tests.");
        return null;
    }

    /// <summary>X = U21 U11⁻¹ from the first n columns of a unitary 2n × 2n matrix, real part taken and symmetrized; refused when U11 is singular.</summary>
    private static DenseMatrix? GraphSolution(MatrixEquationKind kind, string method, Complex[,] u, int n, List<string> evidence, List<ApproximationStatus> parts, List<string> caveats, out MatrixEquationResult? refusal)
    {
        refusal = null;
        var u11 = Block(u, 0, 0, n, n);
        var u21 = Block(u, n, 0, n, n);
        var sigma = SmallestSingularValue(u11);
        if (!(sigma > SubspaceTolerance))
        {
            refusal = Refuse(kind, MatrixEquationCodes.RiccatiNoStabilizingSolution, method,
                Invariant($"the stable subspace is not the graph of a matrix: the smallest singular value of U11 is {sigma:G3} (threshold {SubspaceTolerance:G3})."), evidence);
            return null;
        }
        evidence.Add(Invariant($"The stable subspace is the graph of X: the smallest singular value of U11 is {sigma:G3}."));
        // X U11 = U21, so U11ᵀ Xᵀ = U21ᵀ.
        var xt = ComplexSolve(Tr(u11), Tr(u21));
        if (xt is null)
        {
            refusal = Refuse(kind, MatrixEquationCodes.RiccatiNoStabilizingSolution, method, "U11 is numerically singular, so X = U21 U11⁻¹ is not defined.", evidence);
            return null;
        }
        var xc = Tr(xt);
        var x = Finish(xc, real: true, parts, caveats);
        var dense = RealMatrix(x);
        var asymmetry = (dense - dense.Transpose()).FrobeniusNorm() / Math.Max(dense.FrobeniusNorm(), double.Epsilon);
        evidence.Add(Invariant($"Before symmetrizing, ‖X − Xᵀ‖/‖X‖ = {asymmetry:G3}."));
        return 0.5 * (dense + dense.Transpose());
    }

    // ---- exact routes ---------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// Solves AX + XB = C exactly over the rationals by Kronecker vectorization. A singular equation is refused with the shared eigenvalue: a rational root
    /// of gcd(charpoly(A), charpoly(−B)) when it has one, and otherwise that gcd.
    /// </summary>
    public static MatrixEquationResult SylvesterExact(ExactMatrix a, ExactMatrix b, ExactMatrix c)
    {
        ArgumentNullException.ThrowIfNull(a);
        ArgumentNullException.ThrowIfNull(b);
        ArgumentNullException.ThrowIfNull(c);
        const MatrixEquationKind kind = MatrixEquationKind.Sylvester;
        var outcome = ExactMatrixEquations.Sylvester(a, b, c);
        return ExactResult(kind, outcome, a, b, () => (new Rational(-1, 1) * b).CharacteristicPolynomial(),
            "A and −B", residual: x => a * x + x * b - c);
    }

    /// <summary>Solves AX + XAᵀ + Q = 0 exactly over the rationals, as the Sylvester equation AX + XAᵀ = −Q.</summary>
    public static MatrixEquationResult ContinuousLyapunovExact(ExactMatrix a, ExactMatrix q)
    {
        ArgumentNullException.ThrowIfNull(a);
        ArgumentNullException.ThrowIfNull(q);
        const MatrixEquationKind kind = MatrixEquationKind.ContinuousLyapunov;
        if (!a.IsSquare || a.Rows == 0) return Refuse(kind, ApproximationCodes.InvalidArgument, ExactMatrixEquations.SylvesterMethod, "A must be a nonempty square matrix.");
        if (q.Rows != a.Rows || q.Columns != a.Columns) return Refuse(kind, ApproximationCodes.InvalidArgument, ExactMatrixEquations.SylvesterMethod, Invariant($"Q must be {a.Rows} x {a.Rows} to match A."));
        var at = a.Transpose();
        var outcome = ExactMatrixEquations.Sylvester(a, at, new Rational(-1, 1) * q);
        return ExactResult(kind, outcome, a, at, () => (new Rational(-1, 1) * a).CharacteristicPolynomial(),
            "A and −Aᵀ", residual: x => a * x + x * at + q);
    }

    /// <summary>
    /// Solves AXAᵀ − X + Q = 0 exactly over the rationals from (A ⊗ A − I) vec X = −vec Q. A singular equation is refused with a rational eigenvalue r of
    /// A for which 1/r is also an eigenvalue, when one exists, and otherwise the common factor of charpoly(A) and its reciprocal polynomial.
    /// </summary>
    public static MatrixEquationResult DiscreteSteinExact(ExactMatrix a, ExactMatrix q)
    {
        ArgumentNullException.ThrowIfNull(a);
        ArgumentNullException.ThrowIfNull(q);
        const MatrixEquationKind kind = MatrixEquationKind.DiscreteStein;
        if (!a.IsSquare || a.Rows == 0) return Refuse(kind, ApproximationCodes.InvalidArgument, ExactSteinMethod, "A must be a nonempty square matrix.");
        var n = a.Rows;
        if (q.Rows != n || q.Columns != n) return Refuse(kind, ApproximationCodes.InvalidArgument, ExactSteinMethod, Invariant($"Q must be {n} x {n} to match A."));
        var size = (long)n * n;
        if (size > ExactMatrixEquations.KroneckerDimensionLimit)
            return TooLarge(kind, ExactSteinMethod,
                Invariant($"The vectorized system has {size} unknowns; the exact route forms it for at most {ExactMatrixEquations.KroneckerDimensionLimit}."), ApproximationCodes.SizeLimit);

        // Unknown index of X[i, j] is i + j·n; row (i, j) of (A ⊗ A − I) vec X is Σ A[i, k] A[j, l] X[k, l] − X[i, j] = −Q[i, j].
        var k = (int)size;
        var entries = new Rational[k * k];
        Array.Fill(entries, Rational.Zero);
        var rhs = new Rational[k];
        for (var j = 0; j < n; j++)
            for (var i = 0; i < n; i++)
            {
                var row = i + j * n;
                rhs[row] = -q[i, j];
                for (var l = 0; l < n; l++)
                    for (var kk = 0; kk < n; kk++)
                        entries[row * k + kk + l * n] += a[i, kk] * a[j, l];
                entries[row * k + row] -= Rational.One;
            }
        var solution = new ExactMatrix(k, k, entries).Solve(rhs);
        if (solution.Kind != SolutionKind.Unique)
        {
            var (witness, polynomial, text) = SteinWitness(a);
            return Refuse(kind, MatrixEquationCodes.SteinSingular, ExactSteinMethod,
                text + (solution.Kind == SolutionKind.Inconsistent ? " For this Q the equation has no solution at all." : " For this Q it has a family of solutions."),
                ["The exact elimination of (A ⊗ A − I) vec X = −vec Q found a singular system."], witness: witness, witnessPolynomial: polynomial, status: ApproximationStatus.Exact);
        }
        var x = new ExactMatrix(n, n, Enumerable.Range(0, n * n).Select(index => solution.Particular[index / n + index % n * n]));
        var check = a * x * a.Transpose() - x + q;
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
                if (check[i, j] != Rational.Zero) throw new InvalidOperationException("The exact Stein solution failed its own substitution check.");
        return ExactSolved(kind, x, ExactSteinMethod,
            ["The exact elimination of (A ⊗ A − I) vec X = −vec Q has a unique solution, so no two eigenvalues of A have product 1.",
             "Substituting X back into AXAᵀ − X + Q gives exactly zero."]);
    }

    private static MatrixEquationResult ExactResult(MatrixEquationKind kind, LinearOutcome<ExactMatrix> outcome, ExactMatrix a, ExactMatrix b,
        Func<LinearOutcome<ImmutableArray<Rational>>> negatedCharpoly, string pair, Func<ExactMatrix, ExactMatrix> residual)
    {
        switch (outcome.Status)
        {
            case LinearStatus.Ok:
                var x = outcome.Value!;
                var check = residual(x);
                for (var i = 0; i < check.Rows; i++)
                    for (var j = 0; j < check.Columns; j++)
                        if (check[i, j] != Rational.Zero) throw new InvalidOperationException("The exact matrix-equation solution failed its substitution check.");
                return ExactSolved(kind, x, outcome.Method,
                    [$"The exact elimination of the vectorized system has a unique solution, so {pair} share no eigenvalue.",
                     "Substituting X back into the equation gives exactly zero."]);
            case LinearStatus.ResourceLimit:
                return TooLarge(kind, outcome.Method, outcome.Diagnostic ?? "The exact route is above its size limit.", ApproximationCodes.SizeLimit);
            case LinearStatus.Singular:
                if (a.Rows > ExactWitnessDimensionLimit || b.Rows > ExactWitnessDimensionLimit)
                    return Refuse(kind, MatrixEquationCodes.SylvesterSingular, outcome.Method,
                        Invariant($"{pair} share an eigenvalue; the witness is not named for matrices above {ExactWitnessDimensionLimit} rows. ") + outcome.Diagnostic,
                        [outcome.Diagnostic ?? ""], status: ApproximationStatus.Exact);
                var common = RPoly.Gcd(new RPoly(a.CharacteristicPolynomial().Value!), new RPoly(negatedCharpoly().Value!));
                var roots = common.Degree >= 1 ? ExactMatrix.RationalRoots(common.Coefficients) : [];
                var detail = outcome.Diagnostic ?? "";
                if (roots.Length > 0)
                {
                    var root = roots[0].Root;
                    return Refuse(kind, MatrixEquationCodes.SylvesterSingular, outcome.Method,
                        $"{pair} share the eigenvalue {root}. {detail}",
                        [$"gcd(charpoly({pair.Split(" and ")[0]}), charpoly({pair.Split(" and ")[1]})) = {FormatPolynomial(common.Coefficients)}, which has the rational root {root}."],
                        witness: ExactMatrix.ToDouble(root), status: ApproximationStatus.Exact);
                }
                var polynomial = FormatPolynomial(common.Coefficients);
                return Refuse(kind, MatrixEquationCodes.SylvesterSingular, outcome.Method,
                    $"{pair} share the eigenvalues that are the roots of {polynomial}. {detail}",
                    [$"The common factor of the two characteristic polynomials is {polynomial}, which has no rational root."],
                    witnessPolynomial: polynomial, status: ApproximationStatus.Exact);
            default:
                return Refuse(kind, ApproximationCodes.InvalidArgument, outcome.Method, outcome.Diagnostic ?? "The matrices do not fit the equation.");
        }
    }

    private static (Complex? Witness, string? Polynomial, string Text) SteinWitness(ExactMatrix a)
    {
        if (a.Rows > ExactWitnessDimensionLimit)
            return (null, null, Invariant($"Two eigenvalues of A have product 1; the witness is not named for matrices above {ExactWitnessDimensionLimit} rows."));
        var p = a.CharacteristicPolynomial().Value!;
        // x^n p(1/x) has the reciprocals of the nonzero eigenvalues as its roots.
        var reciprocal = new RPoly(p.Reverse());
        var common = RPoly.Gcd(new RPoly(p), reciprocal);
        if (common.Degree < 1)
            return (null, null, "Two eigenvalues of A have product 1, but no common factor of charpoly(A) and its reciprocal was found.");
        var roots = ExactMatrix.RationalRoots(common.Coefficients);
        if (roots.Length > 0)
        {
            var r = roots[0].Root;
            return (ExactMatrix.ToDouble(r), null, $"A has the eigenvalues {r} and {Rational.One / r}, whose product is 1, so AXAᵀ − X + Q = 0 has no unique solution.");
        }
        var polynomial = FormatPolynomial(common.Coefficients);
        return (null, polynomial, $"A has eigenvalues λ and 1/λ among the roots of {polynomial}, so AXAᵀ − X + Q = 0 has no unique solution.");
    }

    private static MatrixEquationResult ExactSolved(MatrixEquationKind kind, ExactMatrix x, string method, ImmutableArray<string> evidence)
        => new(kind, ApproximationStatus.Exact, null, DenseMatrix.FromRows(x.ToDoubles()), null, x, 0, double.NaN, ExactSeparationLabel, evidence, [], [], null, null,
            double.NaN, double.NaN, method, "Solved exactly over the rationals by " + method + "; the substituted residual is exactly zero. " + ApproximationStatuses.StatusLine(ApproximationStatus.Exact));

    // ---- result helpers -------------------------------------------------------------------------------------------------------------------------

    private static MatrixEquationResult Refuse(MatrixEquationKind kind, string code, string method, string detail, IEnumerable<string>? evidence = null,
        Complex? witness = null, string? witnessPolynomial = null, ApproximationStatus status = ApproximationStatus.Unverified)
        => new(kind, status, code, null, null, null, double.NaN, double.NaN, NotComputedLabel, evidence is null ? [] : [.. evidence], [], [], witness, witnessPolynomial,
            double.NaN, double.NaN, method, code + ": " + detail);

    private static MatrixEquationResult TooLarge(MatrixEquationKind kind, string method, string detail, string code = ApproximationCodes.DenseRouteTooLarge)
        => Refuse(kind, code, method, detail, status: ApproximationStatus.ResourceLimited);

    private static MatrixEquationResult Solved(MatrixEquationKind kind, ApproximationStatus status, Complex[,] x, bool real, double residual, SeparationEstimate sep,
        List<string> evidence, List<string> caveats, ImmutableArray<Complex> closedLoop, double reconstruction, double unitarity, string method, string message)
        => new(kind, status, null, real ? RealMatrix(x) : null, real ? null : new ComplexDenseMatrix(x), null, residual, sep.Value, sep.Label, [.. evidence], [.. caveats],
            closedLoop, null, null, reconstruction, unitarity, method, message);

    /// <summary>For real data, drops the imaginary part after checking it is negligible; complex data is returned as it is.</summary>
    private static Complex[,] Finish(Complex[,] x, bool real, List<ApproximationStatus> parts, List<string> caveats)
    {
        if (!real) return x;
        var imaginary = 0.0;
        foreach (var v in x) imaginary += v.Imaginary * v.Imaginary;
        imaginary = Math.Sqrt(imaginary);
        var relative = imaginary / Math.Max(Norm(x), double.Epsilon);
        if (relative > ImaginaryBound)
        {
            parts.Add(ApproximationStatus.Unverified);
            caveats.Add(Invariant($"The data is real but the complex Schur route left an imaginary part of relative size {relative:G3} in X; the real part is reported."));
        }
        var result = new Complex[x.GetLength(0), x.GetLength(1)];
        for (var i = 0; i < x.GetLength(0); i++) for (var j = 0; j < x.GetLength(1); j++) result[i, j] = x[i, j].Real;
        return result;
    }

    private static void CheckSchur(double reconstruction, double unitarity, int n, List<ApproximationStatus> parts, List<string> caveats)
    {
        var bound = 1e3 * n * Epsilon;
        if (reconstruction <= bound && unitarity <= bound) return;
        parts.Add(ApproximationStatus.Unverified);
        caveats.Add(Invariant($"The Schur form fails its check: reconstruction {reconstruction:G3}, unitarity {unitarity:G3}, bound {bound:G3}."));
    }

    private static void CheckResidual(double residual, double bound, List<ApproximationStatus> parts, List<string> caveats)
    {
        if (residual <= bound) return;
        parts.Add(ApproximationStatus.Unverified);
        caveats.Add(Invariant($"The relative residual {residual:G3} is above {bound:G3}."));
    }

    private static void AddSeparationStatus(SeparationEstimate sep, double relative, List<ApproximationStatus> parts, List<string> caveats)
    {
        if (!sep.FromKroneckerSvd) parts.Add(ApproximationStatus.Estimate);
        if (relative < SeparationConditionalBound)
        {
            parts.Add(ApproximationStatus.Conditional);
            caveats.Add(Invariant($"The separation is tiny relative to the coefficient norms ({relative:G3}), so a small residual does not imply a small error in X."));
        }
    }

    // ---- complex dense helpers ------------------------------------------------------------------------------------------------------------------

    private static bool TrySchur(Complex[,] m, out Complex[,] q, out Complex[,] t, out string? failure)
    {
        var schur = DenseSpectral.SchurOf(m);
        if (!schur.IsOk)
        {
            (q, t, failure) = (new Complex[0, 0], new Complex[0, 0], schur.Diagnostic ?? "The Schur iteration failed.");
            return false;
        }
        (q, t, failure) = (schur.Value!.Q.ToArray(), schur.Value.T.ToArray(), null);
        return true;
    }

    private static double Reconstruction(Complex[,] m, Complex[,] q, Complex[,] t)
        => Norm(Sub(Mul(Mul(q, t), H(q)), m)) / Math.Max(Norm(m), double.Epsilon);

    private static double Unitarity(Complex[,] q) => Norm(Sub(Mul(H(q), q), Eye(q.GetLength(1))));

    /// <summary>The smallest of the min(rows, columns) singular values, through the real embedding [[Re, −Im], [Im, Re]] for complex data.</summary>
    private static double SmallestSingularValue(Complex[,] m)
    {
        int rows = m.GetLength(0), columns = m.GetLength(1);
        var real = true;
        foreach (var v in m) if (v.Imaginary != 0) { real = false; break; }
        DenseMatrix embedded;
        if (real)
            embedded = new DenseMatrix(rows, columns, Enumerable.Range(0, rows * columns).Select(k => m[k / columns, k % columns].Real));
        else
        {
            var data = new double[4 * rows * columns];
            var width = 2 * columns;
            for (var i = 0; i < rows; i++)
                for (var j = 0; j < columns; j++)
                {
                    var v = m[i, j];
                    data[i * width + j] = v.Real;
                    data[i * width + columns + j] = -v.Imaginary;
                    data[(rows + i) * width + j] = v.Imaginary;
                    data[(rows + i) * width + columns + j] = v.Real;
                }
            embedded = new DenseMatrix(2 * rows, width, data);
        }
        var svd = DenseSpectral.SingularValueDecomposition(embedded);
        return svd.IsOk && svd.Value!.SingularValues.Length > 0 ? svd.Value.SingularValues.Min() : double.PositiveInfinity;
    }

    /// <summary>Solves A X = B for complex A through the real embedding and an LU solve; null when A is singular.</summary>
    private static Complex[,]? ComplexSolve(Complex[,] a, Complex[,] b)
    {
        int n = a.GetLength(0), p = b.GetLength(1);
        var big = new double[4 * n * n];
        var rhs = new double[2 * n * p];
        for (var i = 0; i < n; i++)
        {
            for (var j = 0; j < n; j++)
            {
                var v = a[i, j];
                big[i * 2 * n + j] = v.Real;
                big[i * 2 * n + n + j] = -v.Imaginary;
                big[(n + i) * 2 * n + j] = v.Imaginary;
                big[(n + i) * 2 * n + n + j] = v.Real;
            }
            for (var j = 0; j < p; j++)
            {
                rhs[i * p + j] = b[i, j].Real;
                rhs[(n + i) * p + j] = b[i, j].Imaginary;
            }
        }
        var solved = new DenseMatrix(2 * n, 2 * n, big).SolveMany(new DenseMatrix(2 * n, p, rhs));
        if (!solved.IsOk) return null;
        var x = new Complex[n, p];
        for (var i = 0; i < n; i++) for (var j = 0; j < p; j++) x[i, j] = new Complex(solved.Value![i, j], solved.Value[n + i, j]);
        return x;
    }

    private static double? MinHermitianEigenvalue(Complex[,] x)
    {
        var eigen = new ComplexDenseMatrix(x).HermitianEigenSystem(new LinearTolerance(1e-10, 1e-10));
        return eigen.IsOk ? eigen.Value!.Values.Min() : null;
    }

    private static bool IsHermitian(Complex[,] x) => new ComplexDenseMatrix(x).IsHermitian();

    private static Complex[,] ToComplex(DenseMatrix m) => GeneralizedEigen.ToComplex(m);

    private static DenseMatrix RealMatrix(Complex[,] x)
    {
        int rows = x.GetLength(0), columns = x.GetLength(1);
        return new DenseMatrix(rows, columns, Enumerable.Range(0, rows * columns).Select(k => x[k / columns, k % columns].Real));
    }

    private static bool AllFinite(Complex[,] x)
    {
        foreach (var v in x) if (!double.IsFinite(v.Real) || !double.IsFinite(v.Imaginary)) return false;
        return true;
    }

    private static Complex[,] Mul(Complex[,] x, Complex[,] y)
    {
        int n = x.GetLength(0), inner = x.GetLength(1), m = y.GetLength(1);
        var result = new Complex[n, m];
        for (var i = 0; i < n; i++)
            for (var k = 0; k < inner; k++)
            {
                var v = x[i, k];
                if (v == Complex.Zero) continue;
                for (var j = 0; j < m; j++) result[i, j] += v * y[k, j];
            }
        return result;
    }

    private static Complex[,] Add(Complex[,] x, Complex[,] y)
    {
        var result = new Complex[x.GetLength(0), x.GetLength(1)];
        for (var i = 0; i < x.GetLength(0); i++) for (var j = 0; j < x.GetLength(1); j++) result[i, j] = x[i, j] + y[i, j];
        return result;
    }

    private static Complex[,] Sub(Complex[,] x, Complex[,] y)
    {
        var result = new Complex[x.GetLength(0), x.GetLength(1)];
        for (var i = 0; i < x.GetLength(0); i++) for (var j = 0; j < x.GetLength(1); j++) result[i, j] = x[i, j] - y[i, j];
        return result;
    }

    private static Complex[,] Scale(Complex s, Complex[,] x)
    {
        var result = new Complex[x.GetLength(0), x.GetLength(1)];
        for (var i = 0; i < x.GetLength(0); i++) for (var j = 0; j < x.GetLength(1); j++) result[i, j] = s * x[i, j];
        return result;
    }

    private static Complex[,] H(Complex[,] x)
    {
        var result = new Complex[x.GetLength(1), x.GetLength(0)];
        for (var i = 0; i < x.GetLength(0); i++) for (var j = 0; j < x.GetLength(1); j++) result[j, i] = Complex.Conjugate(x[i, j]);
        return result;
    }

    private static Complex[,] Tr(Complex[,] x)
    {
        var result = new Complex[x.GetLength(1), x.GetLength(0)];
        for (var i = 0; i < x.GetLength(0); i++) for (var j = 0; j < x.GetLength(1); j++) result[j, i] = x[i, j];
        return result;
    }

    private static Complex[,] Block(Complex[,] x, int row, int column, int rows, int columns)
    {
        var result = new Complex[rows, columns];
        for (var i = 0; i < rows; i++) for (var j = 0; j < columns; j++) result[i, j] = x[row + i, column + j];
        return result;
    }

    private static Complex[,] Eye(int n)
    {
        var result = new Complex[n, n];
        for (var i = 0; i < n; i++) result[i, i] = 1;
        return result;
    }

    private static double Norm(Complex[,] x)
    {
        var sum = 0.0;
        foreach (var v in x) sum += v.Real * v.Real + v.Imaginary * v.Imaginary;
        return Math.Sqrt(sum);
    }

    private static double Hypot(double x, double y)
    {
        var big = Math.Max(x, y);
        if (big == 0) return 0;
        var ratio = Math.Min(x, y) / big;
        return big * Math.Sqrt(1 + ratio * ratio);
    }

    // ---- formatting -----------------------------------------------------------------------------------------------------------------------------

    private static string Invariant(FormattableString text) => text.ToString(CultureInfo.InvariantCulture);

    /// <summary>A number as it is written in a message: real when the imaginary part is negligible, otherwise a + bi.</summary>
    private static string Format(Complex z)
    {
        if (Math.Abs(z.Imaginary) <= 1e-12 * Math.Max(1, Complex.Abs(z)))
            return z.Real.ToString("G6", CultureInfo.InvariantCulture);
        var re = z.Real.ToString("G6", CultureInfo.InvariantCulture);
        var im = Math.Abs(z.Imaginary).ToString("G6", CultureInfo.InvariantCulture);
        return Math.Abs(z.Real) <= 1e-12 * Complex.Abs(z) ? (z.Imaginary < 0 ? "-" : "") + im + "i" : re + (z.Imaginary < 0 ? " - " : " + ") + im + "i";
    }

    /// <summary>A polynomial in x with rational coefficients (constant term first), highest degree first.</summary>
    private static string FormatPolynomial(IReadOnlyList<Rational> coefficients)
    {
        var text = new StringBuilder();
        for (var k = coefficients.Count - 1; k >= 0; k--)
        {
            var value = coefficients[k];
            if (value == Rational.Zero) continue;
            var negative = value < Rational.Zero;
            var size = negative ? -value : value;
            var coefficient = size == Rational.One && k > 0 ? "" : size.Denominator.IsOne ? size.ToString() : "(" + size + ")";
            var monomial = k == 0 ? "" : k == 1 ? "x" : "x^" + k.ToString(CultureInfo.InvariantCulture);
            text.Append(text.Length == 0 ? (negative ? "-" : "") : negative ? " - " : " + ");
            text.Append(coefficient).Append(monomial);
        }
        return text.Length == 0 ? "0" : text.ToString();
    }
}
