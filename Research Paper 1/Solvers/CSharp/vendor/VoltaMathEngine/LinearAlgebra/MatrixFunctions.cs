using System.Collections.Immutable;
using System.Globalization;
using System.Numerics;
using VoltaMathEngine.NumericalMethods.Approximation;

namespace VoltaMathEngine.LinearAlgebra;

/// <summary>The scalar functions <see cref="MatrixFunctions"/> lifts to square matrices.</summary>
public enum MatrixFunctionKind
{
    /// <summary>The exponential.</summary>
    Exp,
    /// <summary>The principal logarithm.</summary>
    Log,
    /// <summary>The principal square root.</summary>
    Sqrt,
    /// <summary>The sine.</summary>
    Sin,
    /// <summary>The cosine.</summary>
    Cos,
    /// <summary>The hyperbolic sine.</summary>
    Sinh,
    /// <summary>The hyperbolic cosine.</summary>
    Cosh,
    /// <summary>The principal real power z^p, with the exponent in <see cref="MatrixFunction.Exponent"/>.</summary>
    Power,
    /// <summary>The matrix sign function.</summary>
    Sign,
}

/// <summary>A scalar function to apply to a matrix: its kind and, for a real power, its exponent.</summary>
/// <param name="Kind">The function.</param>
/// <param name="Exponent">The exponent p of a real power; ignored for every other kind.</param>
public readonly record struct MatrixFunction(MatrixFunctionKind Kind, double Exponent)
{
    /// <summary>The exponential.</summary>
    public static MatrixFunction Exp => new(MatrixFunctionKind.Exp, 0);
    /// <summary>The principal logarithm.</summary>
    public static MatrixFunction Log => new(MatrixFunctionKind.Log, 0);
    /// <summary>The principal square root.</summary>
    public static MatrixFunction Sqrt => new(MatrixFunctionKind.Sqrt, 0.5);
    /// <summary>The sine.</summary>
    public static MatrixFunction Sin => new(MatrixFunctionKind.Sin, 0);
    /// <summary>The cosine.</summary>
    public static MatrixFunction Cos => new(MatrixFunctionKind.Cos, 0);
    /// <summary>The hyperbolic sine.</summary>
    public static MatrixFunction Sinh => new(MatrixFunctionKind.Sinh, 0);
    /// <summary>The hyperbolic cosine.</summary>
    public static MatrixFunction Cosh => new(MatrixFunctionKind.Cosh, 0);
    /// <summary>The matrix sign function.</summary>
    public static MatrixFunction Sign => new(MatrixFunctionKind.Sign, 0);

    /// <summary>The principal real power z^p.</summary>
    public static MatrixFunction RealPower(double exponent) => new(MatrixFunctionKind.Power, exponent);

    /// <summary>True for a real power whose exponent is an integer of modest size, which is computed by repeated squaring.</summary>
    public bool IsIntegerPower => Kind == MatrixFunctionKind.Power && double.IsFinite(Exponent) && Exponent == Math.Round(Exponent) && Math.Abs(Exponent) <= 1 << 30;

    /// <summary>The name of the function as it is written in a result.</summary>
    public string Name => Kind switch
    {
        MatrixFunctionKind.Exp => "exp",
        MatrixFunctionKind.Log => "log",
        MatrixFunctionKind.Sqrt => "sqrt",
        MatrixFunctionKind.Sin => "sin",
        MatrixFunctionKind.Cos => "cos",
        MatrixFunctionKind.Sinh => "sinh",
        MatrixFunctionKind.Cosh => "cosh",
        MatrixFunctionKind.Sign => "sign",
        _ => "power " + Exponent.ToString(CultureInfo.InvariantCulture),
    };

    /// <summary>Reads a function name (exp, log, sqrt, sin, cos, sinh, cosh, sign). A real power needs its exponent and is made with <see cref="RealPower"/>.</summary>
    public static bool TryParse(string name, out MatrixFunction function)
    {
        ArgumentNullException.ThrowIfNull(name);
        MatrixFunction? found = name.Trim().ToLowerInvariant() switch
        {
            "exp" or "expm" => Exp,
            "log" or "logm" => Log,
            "sqrt" or "sqrtm" => Sqrt,
            "sin" or "sinm" => Sin,
            "cos" or "cosm" => Cos,
            "sinh" or "sinhm" => Sinh,
            "cosh" or "coshm" => Cosh,
            "sign" or "signm" => Sign,
            _ => null,
        };
        function = found ?? default;
        return found is not null;
    }
}

/// <summary>Codes for matrix functions that are refused. Each is written as <c>unsupported:</c> followed by the reason.</summary>
public static class MatrixFunctionCodes
{
    /// <summary>
    /// The principal branch does not exist: an eigenvalue lies on the closed negative real axis (logarithm, square root, non-integer power) or on the
    /// imaginary axis (sign). The message and the witness name the eigenvalue.
    /// </summary>
    public const string NoPrincipal = "unsupported:matrix-function-no-principal";

    /// <summary>A negative integer power of a singular matrix, or an iteration that met a singular matrix.</summary>
    public const string Singular = "unsupported:matrix-function-singular";

    /// <summary>A Schur iteration, Newton iteration, square-root sequence or block Taylor series did not converge within its bound.</summary>
    public const string NoConvergence = "unsupported:matrix-function-no-convergence";
}

/// <summary>
/// How the Schur-Parlett method grouped the eigenvalues. Eigenvalues closer than <see cref="Delta"/> are chained into one block; each block is evaluated by
/// a Taylor series about its mean and the blocks are coupled by Sylvester equations.
/// </summary>
/// <param name="Delta">The blocking distance.</param>
/// <param name="BlockSizes">The size of each diagonal block, in order along the reordered Schur form.</param>
/// <param name="TaylorTerms">The number of Taylor terms used for each block (0 for a 1 × 1 block, which is evaluated directly).</param>
/// <param name="Swaps">The number of adjacent swaps used to make each block contiguous.</param>
/// <param name="ReorderError">The relative error ‖T − U T′ Uᴴ‖/‖T‖ of the reordered Schur form T′.</param>
public sealed record MatrixFunctionBlocking(double Delta, ImmutableArray<int> BlockSizes, ImmutableArray<int> TaylorTerms, int Swaps, double ReorderError)
{
    /// <summary>The size of the largest block.</summary>
    public int LargestBlock => BlockSizes.IsDefaultOrEmpty ? 0 : BlockSizes.Max();
}

/// <summary>
/// The value of a matrix function. A computed value carries the matrix, a residual check recomputed from the original matrix, the commutation residual,
/// the Schur reconstruction error and, for the Schur-Parlett route, the blocking used. A refused request carries a code, a message that starts with the
/// code and, where one exists, the eigenvalue that witnesses the refusal.
/// </summary>
/// <param name="Function">The function.</param>
/// <param name="Status">The weakest label of every part of the computation.</param>
/// <param name="Refusal">The refusal code, or null when a value was produced.</param>
/// <param name="Value">The real value, for real input whose result has a negligible imaginary part.</param>
/// <param name="ComplexValue">The value as computed in complex arithmetic.</param>
/// <param name="RelativeResidual">The function-specific check described by <paramref name="ResidualLabel"/>, or NaN when none applies.</param>
/// <param name="ResidualLabel">What <paramref name="RelativeResidual"/> measures.</param>
/// <param name="CommutationResidual">‖F A − A F‖ / (‖F‖ ‖A‖) in the Frobenius norm; a primary matrix function commutes with A.</param>
/// <param name="SchurReconstruction">‖A − Q T Qᴴ‖ / ‖A‖ for the Schur form used, or NaN when none was used.</param>
/// <param name="SchurUnitarity">‖QᴴQ − I‖ for the Schur vectors used, or NaN when none was used.</param>
/// <param name="Blocking">The eigenvalue blocking, for the Schur-Parlett route.</param>
/// <param name="Iterations">Square roots taken for the logarithm, Newton steps for the sign function, matrix products for an integer power; otherwise 0.</param>
/// <param name="WitnessEigenvalue">For a refusal, the eigenvalue that witnesses it.</param>
/// <param name="Eigenvalues">The eigenvalues read from the Schur form, when one was computed.</param>
/// <param name="Evidence">Sentences that support the value: branch margins, residuals and the blocking.</param>
/// <param name="Caveats">Conditions under which the usual guarantees do not apply.</param>
/// <param name="Method">The algorithm.</param>
/// <param name="Message">A summary, or for a refusal the code followed by the reason.</param>
public sealed record MatrixFunctionEvaluation(
    MatrixFunction Function,
    ApproximationStatus Status,
    string? Refusal,
    DenseMatrix? Value,
    ComplexDenseMatrix? ComplexValue,
    double RelativeResidual,
    string ResidualLabel,
    double CommutationResidual,
    double SchurReconstruction,
    double SchurUnitarity,
    MatrixFunctionBlocking? Blocking,
    int Iterations,
    Complex? WitnessEigenvalue,
    ImmutableArray<Complex> Eigenvalues,
    ImmutableArray<string> Evidence,
    ImmutableArray<string> Caveats,
    string Method,
    string Message)
{
    /// <summary>True when no value was produced.</summary>
    public bool IsRefused => Refusal is not null;
}

/// <summary>
/// The Fréchet derivative L_f(A, E), read from the upper right block of f([[A, tE], [0, A]]) divided by t.
/// </summary>
/// <param name="Function">The function.</param>
/// <param name="Status">The weakest label of every part of the computation.</param>
/// <param name="Refusal">The refusal code, or null when a value was produced.</param>
/// <param name="Value">The real derivative, for real A and E whose result has a negligible imaginary part.</param>
/// <param name="ComplexValue">The derivative as computed in complex arithmetic.</param>
/// <param name="FunctionValue">f(A), read from the upper left block.</param>
/// <param name="DiagonalBlockAgreement">‖F₁₁ − F₂₂‖ / ‖F₁₁‖ for the two diagonal blocks of the 2n × 2n result, which must both equal f(A).</param>
/// <param name="DirectionScale">The factor t applied to E inside the block matrix, chosen so that ‖tE‖ = ‖A‖.</param>
/// <param name="SchurReconstruction">‖A − Q T Qᴴ‖ / ‖A‖ for the Schur form of A, or NaN when none was used.</param>
/// <param name="WitnessEigenvalue">For a refusal, the eigenvalue that witnesses it.</param>
/// <param name="Caveats">Conditions under which the usual guarantees do not apply.</param>
/// <param name="Method">The algorithm.</param>
/// <param name="Message">A summary, or for a refusal the code followed by the reason.</param>
public sealed record FrechetDerivativeResult(
    MatrixFunction Function,
    ApproximationStatus Status,
    string? Refusal,
    DenseMatrix? Value,
    ComplexDenseMatrix? ComplexValue,
    ComplexDenseMatrix? FunctionValue,
    double DiagonalBlockAgreement,
    double DirectionScale,
    double SchurReconstruction,
    Complex? WitnessEigenvalue,
    ImmutableArray<string> Caveats,
    string Method,
    string Message)
{
    /// <summary>True when no value was produced.</summary>
    public bool IsRefused => Refusal is not null;
}

/// <summary>
/// The relative condition number κ_f(A) = ‖L_f(A)‖ ‖A‖ / ‖f(A)‖ in the Frobenius norm. ‖L_f(A)‖ is estimated by power iteration on L*L from a fixed
/// start matrix; each iterate is ‖L(Z)‖ for a unit Z, so the estimate approaches the true norm from below. For small matrices the exact norm is also read
/// from the SVD of the n² × n² Kronecker form as a cross-check.
/// </summary>
/// <param name="Function">The function.</param>
/// <param name="Status">Estimate for a converged power iteration; weaker when a part failed.</param>
/// <param name="Refusal">The refusal code, or null when an estimate was produced.</param>
/// <param name="Condition">The estimated relative condition number.</param>
/// <param name="FrechetNorm">The power iteration estimate of ‖L_f(A)‖.</param>
/// <param name="Iterations">The number of power iteration steps.</param>
/// <param name="Converged">True when successive estimates agreed to the iteration tolerance.</param>
/// <param name="ExactFrechetNorm">The largest singular value of the Kronecker form, or NaN above <see cref="MatrixFunctions.KroneckerExactLimit"/>.</param>
/// <param name="ExactCondition">The condition number from <paramref name="ExactFrechetNorm"/>, or NaN when it was not formed.</param>
/// <param name="MatrixNorm">‖A‖ in the Frobenius norm.</param>
/// <param name="FunctionNorm">‖f(A)‖ in the Frobenius norm.</param>
/// <param name="Label">How the estimate was obtained.</param>
/// <param name="WitnessEigenvalue">For a refusal, the eigenvalue that witnesses it.</param>
/// <param name="Caveats">Conditions under which the usual guarantees do not apply.</param>
/// <param name="Method">The algorithm.</param>
/// <param name="Message">A summary, or for a refusal the code followed by the reason.</param>
public sealed record MatrixFunctionCondition(
    MatrixFunction Function,
    ApproximationStatus Status,
    string? Refusal,
    double Condition,
    double FrechetNorm,
    int Iterations,
    bool Converged,
    double ExactFrechetNorm,
    double ExactCondition,
    double MatrixNorm,
    double FunctionNorm,
    string Label,
    Complex? WitnessEigenvalue,
    ImmutableArray<string> Caveats,
    string Method,
    string Message)
{
    /// <summary>True when no estimate was produced.</summary>
    public bool IsRefused => Refusal is not null;
}

/// <summary>
/// Functions of dense square matrices, real or complex, computed in complex arithmetic. General analytic functions use the Schur-Parlett method of Davies
/// and Higham: the complex Schur form is reordered so that eigenvalues closer than 0.1 form contiguous blocks, each block is evaluated by a Taylor series
/// about its mean, and the off-diagonal blocks are solved from the block Parlett recurrence, one triangular Sylvester equation per block. The square root
/// uses the Björck-Hammarling recurrence on the complex Schur form, the logarithm uses inverse scaling and squaring with a Gauss-Legendre partial fraction
/// Padé approximant, the sign function uses the scaled Newton iteration, and real powers use exp(p log A), or repeated squaring for an integer p. The
/// Fréchet derivative comes from the 2n × 2n block matrix [[A, E], [0, A]] and the condition number from power iteration on L*L. Every check is
/// recomputed from the original matrix. No random number generator is used.
/// </summary>
public static class MatrixFunctions
{
    private const double Epsilon = 2.220446049250313e-16;

    /// <summary>The largest dimension the matrix functions accept.</summary>
    public const int DimensionLimit = 128;

    /// <summary>The largest dimension the Fréchet derivative and condition number accept; their block matrix has dimension 2n.</summary>
    public const int FrechetDimensionLimit = 64;

    /// <summary>The largest dimension for which the condition number is cross-checked against the SVD of the n² × n² Kronecker form.</summary>
    public const int KroneckerExactLimit = 8;

    /// <summary>The Schur-Parlett blocking distance: eigenvalues closer than this are evaluated together in one block.</summary>
    public const double BlockingDelta = 0.1;

    /// <summary>The function names <see cref="MatrixFunction.TryParse"/> reads, and the real power.</summary>
    public static readonly ImmutableArray<string> SupportedFunctions = ["exp", "log", "sqrt", "sin", "cos", "sinh", "cosh", "sign", "power"];

    /// <summary>The label of a condition number estimated by power iteration.</summary>
    public const string PowerIterationLabel =
        "estimated by power iteration on L*L in the Frobenius norm from a fixed start matrix (no random number generator is used); a lower estimate, not a bound";

    private const double BranchRefusal = 1e-10;
    private const double BranchConditional = 1e-6;
    private const double ImaginaryBound = 1e-8;
    private const double CheckBound = 1e-8;
    private const double TaylorRadiusFraction = 0.5;
    private const int TaylorTermLimit = 300;
    private const int SquareRootLimit = 64;
    private const double LogPadeRadius = 0.25;
    private const int LogPadeDegree = 8;
    private const int NewtonLimit = 100;
    private const int PowerIterationLimit = 100;
    private const double PowerIterationTolerance = 1e-9;

    private const string SchurParlettMethod = "Schur-Parlett with eigenvalue blocking (Davies-Higham), block Taylor series and triangular Sylvester equations";
    private const string SqrtMethod = "Björck-Hammarling square root on the complex Schur form";
    private const string LogMethod = "inverse scaling and squaring on the complex Schur form with a degree 8 Padé approximant in partial fractions";
    private const string SignMethod = "Newton iteration with determinantal scaling";
    private const string IntegerPowerMethod = "repeated squaring";
    private const string DiagonalMethod = "the scalar function applied to each diagonal entry";
    private const string RealPowerMethod = "exp(p log A) on the complex Schur form";
    private const string FrechetMethod = "the 2n × 2n block matrix [[A, tE], [0, A]] in the Schur basis of A";
    private const string ConditionMethod = "power iteration on L*L with L*(A, E) = L(A, Eᴴ)ᴴ";

    private static readonly (double Node, double Weight)[] LogPadeRule = GaussLegendreOnUnitInterval(LogPadeDegree);

    // ---- public entry points ------------------------------------------------------------------------------------------------------------------

    /// <summary>f(A) for real A by the route suited to f: Schur-Parlett for exp, sin, cos, sinh and cosh, and the dedicated method for the others.</summary>
    public static MatrixFunctionEvaluation Evaluate(DenseMatrix a, MatrixFunction function)
    {
        ArgumentNullException.ThrowIfNull(a);
        return Run(ToComplex(a), function, real: true, forceParlett: false);
    }

    /// <summary>f(A) for complex A by the route suited to f.</summary>
    public static MatrixFunctionEvaluation Evaluate(ComplexDenseMatrix a, MatrixFunction function)
    {
        ArgumentNullException.ThrowIfNull(a);
        return Run(a.ToArray(), function, real: false, forceParlett: false);
    }

    /// <summary>f(A) for real A by the Schur-Parlett method, for any function except the sign function.</summary>
    public static MatrixFunctionEvaluation SchurParlett(DenseMatrix a, MatrixFunction function)
    {
        ArgumentNullException.ThrowIfNull(a);
        return Run(ToComplex(a), function, real: true, forceParlett: true);
    }

    /// <summary>f(A) for complex A by the Schur-Parlett method, for any function except the sign function.</summary>
    public static MatrixFunctionEvaluation SchurParlett(ComplexDenseMatrix a, MatrixFunction function)
    {
        ArgumentNullException.ThrowIfNull(a);
        return Run(a.ToArray(), function, real: false, forceParlett: true);
    }

    /// <summary>The principal square root of real A.</summary>
    public static MatrixFunctionEvaluation Sqrtm(DenseMatrix a) => Evaluate(a, MatrixFunction.Sqrt);

    /// <summary>The principal square root of complex A.</summary>
    public static MatrixFunctionEvaluation Sqrtm(ComplexDenseMatrix a) => Evaluate(a, MatrixFunction.Sqrt);

    /// <summary>The principal logarithm of real A.</summary>
    public static MatrixFunctionEvaluation Logm(DenseMatrix a) => Evaluate(a, MatrixFunction.Log);

    /// <summary>The principal logarithm of complex A.</summary>
    public static MatrixFunctionEvaluation Logm(ComplexDenseMatrix a) => Evaluate(a, MatrixFunction.Log);

    /// <summary>The matrix sign function of real A.</summary>
    public static MatrixFunctionEvaluation Signm(DenseMatrix a) => Evaluate(a, MatrixFunction.Sign);

    /// <summary>The matrix sign function of complex A.</summary>
    public static MatrixFunctionEvaluation Signm(ComplexDenseMatrix a) => Evaluate(a, MatrixFunction.Sign);

    /// <summary>The principal power A^p of real A.</summary>
    public static MatrixFunctionEvaluation Power(DenseMatrix a, double exponent) => Evaluate(a, MatrixFunction.RealPower(exponent));

    /// <summary>The principal power A^p of complex A.</summary>
    public static MatrixFunctionEvaluation Power(ComplexDenseMatrix a, double exponent) => Evaluate(a, MatrixFunction.RealPower(exponent));

    /// <summary>The Fréchet derivative L_f(A, E) for real A and E.</summary>
    public static FrechetDerivativeResult FrechetDerivative(DenseMatrix a, DenseMatrix e, MatrixFunction function)
    {
        ArgumentNullException.ThrowIfNull(a);
        ArgumentNullException.ThrowIfNull(e);
        return FrechetCore(ToComplex(a), ToComplex(e), function, real: true);
    }

    /// <summary>The Fréchet derivative L_f(A, E) for complex A and E.</summary>
    public static FrechetDerivativeResult FrechetDerivative(ComplexDenseMatrix a, ComplexDenseMatrix e, MatrixFunction function)
    {
        ArgumentNullException.ThrowIfNull(a);
        ArgumentNullException.ThrowIfNull(e);
        return FrechetCore(a.ToArray(), e.ToArray(), function, real: false);
    }

    /// <summary>The relative condition number of f at real A.</summary>
    public static MatrixFunctionCondition ConditionNumber(DenseMatrix a, MatrixFunction function)
    {
        ArgumentNullException.ThrowIfNull(a);
        return ConditionCore(ToComplex(a), function, real: true);
    }

    /// <summary>The relative condition number of f at complex A.</summary>
    public static MatrixFunctionCondition ConditionNumber(ComplexDenseMatrix a, MatrixFunction function)
    {
        ArgumentNullException.ThrowIfNull(a);
        return ConditionCore(a.ToArray(), function, real: false);
    }

    // ---- evaluation ---------------------------------------------------------------------------------------------------------------------------

    private static string MethodFor(MatrixFunction f, bool forceParlett) => forceParlett ? SchurParlettMethod : f.Kind switch
    {
        MatrixFunctionKind.Sqrt => SqrtMethod,
        MatrixFunctionKind.Log => LogMethod,
        MatrixFunctionKind.Sign => SignMethod,
        MatrixFunctionKind.Power => f.IsIntegerPower ? IntegerPowerMethod : RealPowerMethod,
        _ => SchurParlettMethod,
    };

    private static MatrixFunctionEvaluation Run(Complex[,] a, MatrixFunction f, bool real, bool forceParlett)
    {
        var method = MethodFor(f, forceParlett);
        if (Validate(a, f, DimensionLimit, "matrix functions") is { } invalid) return Refuse(f, invalid.Code, method, invalid.Detail, status: invalid.Status);
        if (forceParlett && f.Kind == MatrixFunctionKind.Sign)
            return Refuse(f, ApproximationCodes.InvalidArgument, method, "The sign function is not evaluated by Schur-Parlett; use the Newton route.");
        var n = a.GetLength(0);
        var normA = Norm(a);
        var parts = new List<ApproximationStatus> { ApproximationStatus.Numerical };
        var evidence = new List<string>();
        var caveats = new List<string>();

        if (f.IsIntegerPower && !forceParlett) return IntegerPower(a, f, real, normA, parts, evidence, caveats);

        // A diagonal matrix is its own Schur form, and f acts on each diagonal entry.
        var diagonal = !forceParlett && IsDiagonal(a);
        Complex[,] q, t;
        if (diagonal)
        {
            method = DiagonalMethod;
            q = Identity(n);
            t = Copy(a);
        }
        else if (!TrySchur(a, out q, out t, out var schurDetail))
            return Refuse(f, MatrixFunctionCodes.NoConvergence, method, schurDetail, status: ApproximationStatus.ResourceLimited);
        var eigenvalues = Diagonal(t);
        var reconstruction = diagonal ? 0 : Reconstruction(a, q, t);
        var unitarity = diagonal ? 0 : Unitarity(q);
        CheckSchur(reconstruction, unitarity, n, parts, caveats);

        var branch = CheckBranch(f, eigenvalues, normA);
        if (branch.Code is not null)
        {
            var detail = branch.Detail;
            if (f.Kind == MatrixFunctionKind.Sqrt && branch.Witness == Complex.Zero) detail = ZeroEigenvalueSqrtDetail(a);
            return Refuse(f, branch.Code, method, detail, [.. branch.Evidence], witness: branch.Witness, eigenvalues: eigenvalues);
        }
        evidence.AddRange(branch.Evidence);
        if (branch.Conditional) { parts.Add(ApproximationStatus.Conditional); caveats.Add(branch.Detail); }

        Core core;
        if (diagonal)
        {
            var entrywise = new Complex[n, n];
            for (var i = 0; i < n; i++) entrywise[i, i] = Scalar(f, a[i, i]);
            core = Core.Ok(entrywise);
        }
        else if (f.Kind == MatrixFunctionKind.Sign) core = SignNewton(a);
        else
        {
            core = forceParlett ? SchurParlettTriangular(t, f) : PrimaryTriangular(t, f);
            if (core.Value is not null) core = core with { Value = Mul(Mul(q, core.Value), ConjugateTranspose(q)) };
        }
        if (core.Value is null)
            return Refuse(f, core.Code ?? MatrixFunctionCodes.NoConvergence, method, core.Detail ?? "The computation did not finish.",
                status: core.Code == MatrixFunctionCodes.NoConvergence ? ApproximationStatus.ResourceLimited : null, eigenvalues: eigenvalues);
        if (!AllFinite(core.Value))
            return Refuse(f, ApproximationCodes.NonFiniteValue, method, "The computed value has an entry that overflowed or is not a number.",
                status: ApproximationStatus.ResourceLimited, eigenvalues: eigenvalues);
        evidence.AddRange(core.Evidence);
        caveats.AddRange(core.Caveats);
        if (core.Unverified) parts.Add(ApproximationStatus.Unverified);
        var fa = core.Value;

        var commutation = Norm(Sub(Mul(fa, a), Mul(a, fa))) / Math.Max(Norm(fa) * normA, double.Epsilon);
        if (commutation > CheckBound)
        {
            parts.Add(ApproximationStatus.Unverified);
            caveats.Add(Invariant($"f(A) should commute with A, but ‖FA − AF‖/(‖F‖‖A‖) = {commutation:G3}."));
        }
        var (residual, label) = Check(f, a, fa, q, t, real, forceParlett, n, normA, commutation);
        if (double.IsFinite(residual) && residual > CheckBound * Math.Max(1, ResidualScale(f, n)))
        {
            parts.Add(ApproximationStatus.Unverified);
            caveats.Add(Invariant($"The check {label} is {residual:G3}, above its bound."));
        }
        evidence.Add(Invariant($"Check: {label} = {residual:G3}; commutation ‖FA − AF‖/(‖F‖‖A‖) = {commutation:G3}; Schur reconstruction {reconstruction:G3}."));
        if (core.Blocking is { } blocking)
            evidence.Add(Invariant($"Blocking with δ = {blocking.Delta:G3}: block sizes [{string.Join(", ", blocking.BlockSizes)}], {blocking.Swaps} swaps, reordering error {blocking.ReorderError:G3}."));

        var value = Finish(fa, real, parts, caveats, out var realValue);
        var status = ApproximationStatuses.Weakest(parts);
        var message = Invariant($"Computed {f.Name}(A) by {method}; {label} = {residual:G3}; Schur reconstruction {reconstruction:G3}. ") + ApproximationStatuses.StatusLine(status);
        return new(f, status, null, realValue, new ComplexDenseMatrix(value), residual, label, commutation, reconstruction, unitarity, core.Blocking, core.Iterations,
            null, [.. eigenvalues], [.. evidence], [.. caveats], method, message);
    }

    private static double ResidualScale(MatrixFunction f, int n) => f.Kind == MatrixFunctionKind.Sign ? n : 1;

    /// <summary>The function-specific check of a computed value, recomputed from A.</summary>
    private static (double Residual, string Label) Check(MatrixFunction f, Complex[,] a, Complex[,] fa, Complex[,] q, Complex[,] t, bool real, bool forceParlett, int n, double normA, double commutation)
    {
        var scale = Math.Max(normA, double.Epsilon);
        switch (f.Kind)
        {
            case MatrixFunctionKind.Sqrt:
                return (Norm(Sub(Mul(fa, fa), a)) / scale, "‖X² − A‖/‖A‖");
            case MatrixFunctionKind.Log:
                {
                    Complex[,]? back = null;
                    if (real)
                    {
                        var pade = DenseSpectral.ExponentialPade(RealMatrix(fa));
                        if (pade.IsOk) back = ToComplex(pade.Value!.Value);
                    }
                    else back = PadeExp(fa);
                    return back is null ? (double.NaN, "‖exp(X) − A‖/‖A‖ (not computed: the Padé denominator was singular)") : (Norm(Sub(back, a)) / scale, "‖exp(X) − A‖/‖A‖");
                }
            case MatrixFunctionKind.Sign:
                return (Norm(Sub(Mul(fa, fa), Identity(n))), "‖S² − I‖");
            case MatrixFunctionKind.Power when !f.IsIntegerPower && !forceParlett:
                {
                    var parlett = SchurParlettTriangular(t, f);
                    if (parlett.Value is null) return (double.NaN, "relative difference from Schur-Parlett z^p (not computed: " + (parlett.Detail ?? "the route refused") + ")");
                    var other = Mul(Mul(q, parlett.Value), ConjugateTranspose(q));
                    return (Norm(Sub(fa, other)) / Math.Max(Norm(fa), double.Epsilon), "‖X − Xₛₚ‖/‖X‖ against Schur-Parlett z^p");
                }
            default:
                return (commutation, "‖FA − AF‖/(‖F‖‖A‖)");
        }
    }

    /// <summary>The integer power by repeated squaring on A itself; a negative power inverts A first.</summary>
    private static MatrixFunctionEvaluation IntegerPower(Complex[,] a, MatrixFunction f, bool real, double normA, List<ApproximationStatus> parts, List<string> evidence, List<string> caveats)
    {
        var n = a.GetLength(0);
        var p = (long)f.Exponent;
        var core = IntegerPowerCore(a, p);
        if (core.Value is null) return Refuse(f, core.Code ?? MatrixFunctionCodes.Singular, IntegerPowerMethod, core.Detail ?? "A is singular.", witness: Complex.Zero);
        if (p < 0)
        {
            // A matrix whose condition number reaches 1/(nε) is singular to working precision, and its inverse carries no correct digits.
            var condition = ConditionByLu(a);
            if (!(condition < 1 / (n * Epsilon)))
                return Refuse(f, MatrixFunctionCodes.Singular, IntegerPowerMethod,
                    Invariant($"A is singular to working precision (‖A‖‖A⁻¹‖ ≈ {condition:G3} in the Frobenius norm, at least 1/(nε) = {1 / (n * Epsilon):G3}), so it has no negative power."),
                    witness: Complex.Zero);
            evidence.Add(Invariant($"‖A‖‖A⁻¹‖ ≈ {condition:G3} in the Frobenius norm."));
        }
        if (!AllFinite(core.Value))
            return Refuse(f, ApproximationCodes.NonFiniteValue, IntegerPowerMethod, "The computed power has an entry that overflowed or is not a number.", status: ApproximationStatus.ResourceLimited);
        var fa = core.Value;
        double residual;
        string label;
        if (p < 0)
        {
            var positive = IntegerPowerCore(a, -p).Value!;
            residual = Norm(Sub(Mul(positive, fa), Identity(n))) / Math.Sqrt(n);
            label = "‖A^|p| X − I‖/√n";
            if (!(residual <= CheckBound))
            {
                parts.Add(ApproximationStatus.Unverified);
                caveats.Add(Invariant($"The check {label} is {residual:G3}, above its bound."));
            }
        }
        else
        {
            residual = double.NaN;
            label = "not computed: the power is a product of copies of A";
        }
        var commutation = Norm(Sub(Mul(fa, a), Mul(a, fa))) / Math.Max(Norm(fa) * normA, double.Epsilon);
        evidence.Add(Invariant($"Computed with {core.Iterations} matrix products; commutation ‖FA − AF‖/(‖F‖‖A‖) = {commutation:G3}."));
        var value = Finish(fa, real, parts, caveats, out var realValue);
        var status = ApproximationStatuses.Weakest(parts);
        var message = Invariant($"Computed A^{p} by {IntegerPowerMethod} with {core.Iterations} products. ") + ApproximationStatuses.StatusLine(status);
        return new(f, status, null, realValue, new ComplexDenseMatrix(value), residual, label, commutation, double.NaN, double.NaN, null, core.Iterations, null, [],
            [.. evidence], [.. caveats], IntegerPowerMethod, message);
    }

    private static double ConditionByLu(Complex[,] a)
    {
        if (!TryInverse(a, out var inverse, out _)) return double.PositiveInfinity;
        return Norm(a) * Norm(inverse);
    }

    // ---- branch checks ------------------------------------------------------------------------------------------------------------------------

    private readonly record struct Branch(string? Code, Complex Witness, string Detail, bool Conditional, List<string> Evidence);

    /// <summary>
    /// Refuses an eigenvalue on the branch set of f: the closed negative real axis for the logarithm, the square root and a non-integer power, the
    /// imaginary axis for the sign function, and 0 for a negative integer power. Distances are relative to ‖A‖; an eigenvalue within the refusal band is
    /// treated as on the set, and one within the wider conditional band is reported as close.
    /// </summary>
    private static Branch CheckBranch(MatrixFunction f, Complex[] eigenvalues, double normA)
    {
        var evidence = new List<string>();
        var scale = normA;
        var refuse = BranchRefusal * scale;
        var conditional = BranchConditional * scale;
        Func<Complex, double>? distance = null;
        string set = "";
        string what = "";
        switch (f.Kind)
        {
            case MatrixFunctionKind.Log:
            case MatrixFunctionKind.Sqrt:
            case MatrixFunctionKind.Power when !f.IsIntegerPower:
                distance = NegativeAxisDistance;
                set = "the closed negative real axis";
                what = f.Kind switch { MatrixFunctionKind.Log => "principal logarithm", MatrixFunctionKind.Sqrt => "principal square root", _ => "principal power" };
                break;
            case MatrixFunctionKind.Sign:
                distance = static z => Math.Abs(z.Real);
                set = "the imaginary axis";
                what = "matrix sign";
                break;
            case MatrixFunctionKind.Power when f.Exponent < 0:
                distance = Complex.Abs;
                set = "0";
                what = "negative power";
                break;
        }
        if (distance is null) return new(null, Complex.Zero, "", false, evidence);

        var closest = Complex.Zero;
        var margin = double.PositiveInfinity;
        foreach (var lambda in eigenvalues)
        {
            var d = distance(lambda);
            if (d < margin) { margin = d; closest = lambda; }
        }
        if (eigenvalues.Length == 0) return new(null, Complex.Zero, "", false, evidence);
        var witness = Snap(f, closest, refuse);
        if (margin <= refuse)
        {
            var computed = witness == closest ? "" : Invariant($" (computed as {Format(closest)})");
            var code = f.Kind == MatrixFunctionKind.Power && f.IsIntegerPower ? MatrixFunctionCodes.Singular : MatrixFunctionCodes.NoPrincipal;
            var detail = f.Kind == MatrixFunctionKind.Power && f.IsIntegerPower
                ? Invariant($"A has the eigenvalue {Format(witness)}{computed}, so it is singular and has no negative power.")
                : Invariant($"A has the eigenvalue {Format(witness)}{computed}, which lies on {set}, so the {what} of A does not exist.");
            evidence.Add(Invariant($"The eigenvalue nearest {set} is {Format(closest)}, at distance {margin:G3}, within the refusal band {refuse:G3} (relative {BranchRefusal:G3})."));
            return new(code, witness, detail, false, evidence);
        }
        evidence.Add(Invariant($"The eigenvalue nearest {set} is {Format(closest)}, at distance {margin:G3} (relative {margin / Math.Max(scale, double.Epsilon):G3})."));
        if (margin <= conditional)
            return new(null, closest, Invariant($"The eigenvalue {Format(closest)} lies within {margin:G3} of {set} (relative {BranchConditional:G3} band); the value depends sensitively on it."), true, evidence);
        return new(null, Complex.Zero, "", false, evidence);
    }

    private static double NegativeAxisDistance(Complex z) => z.Real >= 0 ? Complex.Abs(z) : Math.Abs(z.Imaginary);

    /// <summary>Rounds the noise off a witness eigenvalue: a value within the refusal band of 0 becomes 0, and one on a refused axis drops its tiny component.</summary>
    private static Complex Snap(MatrixFunction f, Complex z, double band)
    {
        if (Complex.Abs(z) <= band) return Complex.Zero;
        if (f.Kind == MatrixFunctionKind.Sign) return Math.Abs(z.Real) <= band ? new Complex(0, z.Imaginary) : z;
        return Math.Abs(z.Imaginary) <= band ? new Complex(z.Real, 0) : z;
    }

    /// <summary>
    /// The refusal text for a square root of a matrix with the eigenvalue 0. The Jordan block sizes for 0 come from the nullities of A, A², ...; a square
    /// root exists only when the sizes, sorted, pair off with differences of at most 1 (Cross and Lancaster).
    /// </summary>
    private static string ZeroEigenvalueSqrtDetail(Complex[,] a)
    {
        var n = a.GetLength(0);
        const string head = "A has the eigenvalue 0, which lies on the closed negative real axis, so A has no principal square root.";
        if (n > 32) return head + " The Jordan structure for 0 was not analysed above 32 rows.";
        var sizes = ZeroJordanSizes(a);
        if (sizes is null) return head;
        var list = string.Join(", ", sizes);
        var sorted = sizes.OrderByDescending(static s => s).ToArray();
        var exists = true;
        for (var i = 0; i < sorted.Length; i += 2)
        {
            var partner = i + 1 < sorted.Length ? sorted[i + 1] : 0;
            if (sorted[i] - partner > 1) exists = false;
        }
        return exists
            ? head + Invariant($" Its Jordan blocks for 0 have sizes {list} (from numerical ranks of the powers of A); a square root exists but it is not principal.")
            : Invariant($"A has the eigenvalue 0 in Jordan blocks of sizes {list} (from numerical ranks of the powers of A), so A has no square root at all.");
    }

    /// <summary>The Jordan block sizes for the eigenvalue 0 from the nullities of the powers of A, or null when no zero eigenvalue is detected.</summary>
    private static int[]? ZeroJordanSizes(Complex[,] a)
    {
        var n = a.GetLength(0);
        var normA = Norm(a);
        var nullities = new List<int> { 0 };
        var power = Identity(n);
        for (var k = 1; k <= n; k++)
        {
            power = Mul(power, a);
            var tolerance = 1e-10 * Math.Max(Math.Pow(normA, k), double.Epsilon);
            var rank = NumericalRank(power, tolerance);
            if (rank < 0) return null;
            var nullity = n - rank;
            if (nullity == nullities[^1]) break;
            nullities.Add(nullity);
        }
        if (nullities.Count == 1) return null;
        // d_k = nullity(A^k) − nullity(A^{k−1}) is the number of blocks of size at least k.
        var d = new int[nullities.Count + 1];
        for (var k = 1; k < nullities.Count; k++) d[k] = nullities[k] - nullities[k - 1];
        var sizes = new List<int>();
        for (var s = 1; s < nullities.Count; s++) for (var c = 0; c < d[s] - d[s + 1]; c++) sizes.Add(s);
        return [.. sizes.OrderByDescending(static s => s)];
    }

    /// <summary>The numerical rank of a complex matrix from the SVD of its real embedding [[Re, −Im], [Im, Re]], whose singular values come in pairs.</summary>
    private static int NumericalRank(Complex[,] m, double tolerance)
    {
        var svd = DenseSpectral.SingularValueDecomposition(RealEmbedding(m));
        if (!svd.IsOk) return -1;
        return svd.Value!.SingularValues.Count(v => v > tolerance) / 2;
    }

    // ---- triangular cores ---------------------------------------------------------------------------------------------------------------------

    private sealed record Core(Complex[,]? Value, MatrixFunctionBlocking? Blocking, int Iterations, string? Code, string? Detail, bool Unverified,
        ImmutableArray<string> Evidence, ImmutableArray<string> Caveats)
    {
        public static Core Ok(Complex[,] value, int iterations = 0, MatrixFunctionBlocking? blocking = null, IEnumerable<string>? evidence = null,
            IEnumerable<string>? caveats = null, bool unverified = false)
            => new(value, blocking, iterations, null, null, unverified, evidence is null ? [] : [.. evidence], caveats is null ? [] : [.. caveats]);

        public static Core Fail(string code, string detail) => new(null, null, 0, code, detail, false, [], []);
    }

    /// <summary>f(T) for upper triangular T by the route each function uses by default.</summary>
    private static Core PrimaryTriangular(Complex[,] t, MatrixFunction f) => f.Kind switch
    {
        MatrixFunctionKind.Sqrt => SqrtTriangular(t),
        MatrixFunctionKind.Log => LogTriangular(t),
        MatrixFunctionKind.Sign => SignNewton(t),
        MatrixFunctionKind.Power when f.IsIntegerPower => IntegerPowerCore(t, (long)f.Exponent),
        MatrixFunctionKind.Power => PowerTriangular(t, f.Exponent),
        _ => SchurParlettTriangular(t, f),
    };

    /// <summary>
    /// The Schur-Parlett evaluation of f(T) for upper triangular T. The diagonal is grouped into blocks by chaining eigenvalues closer than δ, the blocks
    /// are made contiguous by adjacent unitary swaps (T = U T′ Uᴴ), each diagonal block of T′ is evaluated by a Taylor series about its mean, and each
    /// off-diagonal block solves T′ᵢᵢ Fᵢⱼ − Fᵢⱼ T′ⱼⱼ = Fᵢᵢ T′ᵢⱼ − T′ᵢⱼ Fⱼⱼ + Σₖ (Fᵢₖ T′ₖⱼ − T′ᵢₖ Fₖⱼ). The result is returned in the basis of T.
    /// </summary>
    private static Core SchurParlettTriangular(Complex[,] t, MatrixFunction f)
    {
        var n = t.GetLength(0);
        var reordered = Copy(t);
        var u = Identity(n);

        // Chain eigenvalues closer than δ into sets (union-find), then order the sets by the mean position of their members.
        var parent = Enumerable.Range(0, n).ToArray();
        int Find(int x) { while (parent[x] != x) { parent[x] = parent[parent[x]]; x = parent[x]; } return x; }
        for (var i = 0; i < n; i++)
            for (var j = i + 1; j < n; j++)
                if (Complex.Abs(t[i, i] - t[j, j]) <= BlockingDelta)
                {
                    var (ri, rj) = (Find(i), Find(j));
                    if (ri != rj) parent[Math.Max(ri, rj)] = Math.Min(ri, rj);
                }
        var roots = Enumerable.Range(0, n).Select(Find).ToArray();
        var rank = roots.Distinct()
            .Select(r => (Root: r, Mean: Enumerable.Range(0, n).Where(i => roots[i] == r).Average()))
            .OrderBy(static x => x.Mean).ThenBy(static x => x.Root)
            .Select((x, index) => (x.Root, index)).ToDictionary(static x => x.Root, static x => x.index);
        var key = roots.Select(r => rank[r]).ToArray();
        var swaps = 0;
        for (var moved = true; moved;)
        {
            moved = false;
            for (var k = 0; k + 1 < n; k++)
            {
                if (key[k] <= key[k + 1]) continue;
                SwapSchur(reordered, u, k);
                (key[k], key[k + 1]) = (key[k + 1], key[k]);
                swaps++;
                moved = true;
            }
        }
        var reorderError = swaps == 0 ? 0 : Norm(Sub(t, Mul(Mul(u, reordered), ConjugateTranspose(u)))) / Math.Max(Norm(t), double.Epsilon);

        var starts = new List<int>();
        for (var k = 0; k < n; k++) if (k == 0 || key[k] != key[k - 1]) starts.Add(k);
        starts.Add(n);
        var blocks = starts.Count - 1;
        var sizes = new int[blocks];
        var terms = new int[blocks];
        var fm = new Complex[n, n];
        for (var b = 0; b < blocks; b++)
        {
            var (s, m) = (starts[b], starts[b + 1] - starts[b]);
            sizes[b] = m;
            var tb = Block(reordered, s, s, m, m);
            if (!TryTaylorBlock(tb, f, out var fb, out terms[b], out var failure)) return Core.Fail(MatrixFunctionCodes.NoConvergence, failure);
            Put(fm, fb, s, s);
        }
        for (var j = 0; j < blocks; j++)
        {
            var (sj, mj) = (starts[j], starts[j + 1] - starts[j]);
            var tjj = Block(reordered, sj, sj, mj, mj);
            var fjj = Block(fm, sj, sj, mj, mj);
            for (var i = j - 1; i >= 0; i--)
            {
                var (si, mi) = (starts[i], starts[i + 1] - starts[i]);
                var tii = Block(reordered, si, si, mi, mi);
                var fii = Block(fm, si, si, mi, mi);
                var tij = Block(reordered, si, sj, mi, mj);
                var rhs = Sub(Mul(fii, tij), Mul(tij, fjj));
                for (var k = i + 1; k < j; k++)
                {
                    var (sk, mk) = (starts[k], starts[k + 1] - starts[k]);
                    rhs = Add(rhs, Sub(Mul(Block(fm, si, sk, mi, mk), Block(reordered, sk, sj, mk, mj)), Mul(Block(reordered, si, sk, mi, mk), Block(fm, sk, sj, mk, mj))));
                }
                var x = SolveTriangularSylvester(tii, tjj, rhs);
                Put(fm, x, si, sj);
            }
        }
        var value = swaps == 0 ? fm : Mul(Mul(u, fm), ConjugateTranspose(u));
        var blocking = new MatrixFunctionBlocking(BlockingDelta, [.. sizes], [.. terms], swaps, reorderError);
        var caveats = new List<string>();
        var unverified = false;
        if (reorderError > 1e3 * n * Epsilon)
        {
            unverified = true;
            caveats.Add(Invariant($"The reordered Schur form has relative error {reorderError:G3}."));
        }
        return Core.Ok(value, 0, blocking, caveats: caveats, unverified: unverified);
    }

    /// <summary>
    /// Evaluates f on an upper triangular block by its Taylor series about the block mean σ: F = Σ cₖ (T − σI)ᵏ with cₖ = f⁽ᵏ⁾(σ)/k!. The series stops
    /// when (T − σI)ᵏ is exactly zero, or, once k reaches the block size, after three consecutive terms below the rounding level of F. For the logarithm,
    /// the square root and powers the series is used only when every eigenvalue is within half the distance from σ to the branch set.
    /// </summary>
    private static bool TryTaylorBlock(Complex[,] tb, MatrixFunction f, out Complex[,] value, out int terms, out string failure)
    {
        var m = tb.GetLength(0);
        failure = "";
        terms = 0;
        if (m == 1)
        {
            value = new Complex[1, 1];
            value[0, 0] = Scalar(f, tb[0, 0]);
            return true;
        }
        var sigma = Complex.Zero;
        for (var i = 0; i < m; i++) sigma += tb[i, i];
        sigma /= m;
        var spread = 0.0;
        for (var i = 0; i < m; i++) spread = Math.Max(spread, Complex.Abs(tb[i, i] - sigma));
        var radius = f.Kind switch
        {
            MatrixFunctionKind.Log or MatrixFunctionKind.Sqrt => NegativeAxisDistance(sigma),
            MatrixFunctionKind.Power when f.IsIntegerPower && f.Exponent >= 0 => double.PositiveInfinity,
            MatrixFunctionKind.Power when f.IsIntegerPower => Complex.Abs(sigma),
            MatrixFunctionKind.Power => NegativeAxisDistance(sigma),
            _ => double.PositiveInfinity,
        };
        if (spread >= TaylorRadiusFraction * radius)
        {
            value = new Complex[m, m];
            failure = Invariant($"A block of {m} eigenvalues about {Format(sigma)} spreads {spread:G3}, beyond half the radius {radius:G3} within which the Taylor series of {f.Name} converges quickly.");
            return false;
        }
        var shifted = Copy(tb);
        for (var i = 0; i < m; i++) shifted[i, i] -= sigma;
        var coefficients = new TaylorCoefficients(f, sigma);
        var sum = Identity(m);
        Scale(sum, coefficients.Next());
        var power = Identity(m);
        var small = 0;
        for (var k = 1; k <= TaylorTermLimit + m; k++)
        {
            power = Mul(power, shifted);
            var c = coefficients.Next();
            var powerNorm = Norm(power);
            terms = k;
            if (c != Complex.Zero)
                for (var i = 0; i < m; i++) for (var j = i; j < m; j++) sum[i, j] += c * power[i, j];
            if (powerNorm == 0) { value = sum; return true; }
            var termNorm = Complex.Abs(c) * powerNorm;
            if (!double.IsFinite(termNorm))
            {
                // An overflowing coefficient leaves a non-finite value, which the caller refuses as an overflow rather than as slow convergence.
                if (!double.IsFinite(Complex.Abs(c)) || !AllFinite(sum)) { value = sum; return true; }
                break;
            }
            small = k >= m && termNorm <= Epsilon / 2 * Norm(sum) ? small + 1 : 0;
            if (small >= 3) { value = sum; return true; }
        }
        value = sum;
        failure = Invariant($"The Taylor series of {f.Name} for a block of {m} eigenvalues about {Format(sigma)} did not converge in {terms} terms.");
        return false;
    }

    /// <summary>The Taylor coefficients f⁽ᵏ⁾(σ)/k! of each supported function, produced in order by recurrences without factorials.</summary>
    private sealed class TaylorCoefficients(MatrixFunction f, Complex sigma)
    {
        private int _k;
        private Complex _previous;
        private double _inverseFactorial = 1;
        private Complex _negativeInversePower = Complex.One;

        public Complex Next()
        {
            var k = _k++;
            if (k > 0) _inverseFactorial /= k;
            Complex c;
            switch (f.Kind)
            {
                case MatrixFunctionKind.Exp:
                    c = k == 0 ? Complex.Exp(sigma) : _previous / k;
                    break;
                case MatrixFunctionKind.Sin:
                    c = (k % 4) switch { 0 => Complex.Sin(sigma), 1 => Complex.Cos(sigma), 2 => -Complex.Sin(sigma), _ => -Complex.Cos(sigma) } * _inverseFactorial;
                    break;
                case MatrixFunctionKind.Cos:
                    c = (k % 4) switch { 0 => Complex.Cos(sigma), 1 => -Complex.Sin(sigma), 2 => -Complex.Cos(sigma), _ => Complex.Sin(sigma) } * _inverseFactorial;
                    break;
                case MatrixFunctionKind.Sinh:
                    c = (k % 2 == 0 ? Complex.Sinh(sigma) : Complex.Cosh(sigma)) * _inverseFactorial;
                    break;
                case MatrixFunctionKind.Cosh:
                    c = (k % 2 == 0 ? Complex.Cosh(sigma) : Complex.Sinh(sigma)) * _inverseFactorial;
                    break;
                case MatrixFunctionKind.Log:
                    if (k == 0) c = Complex.Log(sigma);
                    else
                    {
                        _negativeInversePower *= -1 / sigma;
                        c = -_negativeInversePower / k;
                    }
                    break;
                default:
                    {
                        var p = f.Exponent;
                        if (f.IsIntegerPower && p >= 0)
                        {
                            // binom(p, k) σ^(p − k), exactly zero beyond k = p, computed without dividing by σ.
                            if (k > p) { c = Complex.Zero; break; }
                            var binomial = 1.0;
                            for (var j = 1; j <= k; j++) binomial = binomial * (p - k + j) / j;
                            c = binomial * IntegerPow(sigma, (long)p - k);
                        }
                        else c = k == 0 ? PrincipalPower(sigma, p) : _previous * ((p - k + 1) / k) / sigma;
                        break;
                    }
            }
            _previous = c;
            return c;
        }
    }

    private static Complex IntegerPow(Complex z, long p)
    {
        var result = Complex.One;
        var b = z;
        for (var e = p; e > 0; e >>= 1)
        {
            if ((e & 1) == 1) result *= b;
            b *= b;
        }
        return result;
    }

    private static Complex PrincipalPower(Complex z, double p) => z == Complex.Zero ? (p > 0 ? Complex.Zero : new Complex(double.NaN, double.NaN)) : Complex.Exp(p * Complex.Log(z));

    /// <summary>The scalar function at one point, on its principal branch.</summary>
    private static Complex Scalar(MatrixFunction f, Complex z) => f.Kind switch
    {
        MatrixFunctionKind.Exp => Complex.Exp(z),
        MatrixFunctionKind.Log => Complex.Log(z),
        MatrixFunctionKind.Sqrt => Complex.Sqrt(z),
        MatrixFunctionKind.Sin => Complex.Sin(z),
        MatrixFunctionKind.Cos => Complex.Cos(z),
        MatrixFunctionKind.Sinh => Complex.Sinh(z),
        MatrixFunctionKind.Cosh => Complex.Cosh(z),
        MatrixFunctionKind.Sign => z.Real >= 0 ? Complex.One : -Complex.One,
        _ => f.IsIntegerPower ? (f.Exponent >= 0 ? IntegerPow(z, (long)f.Exponent) : 1 / IntegerPow(z, -(long)f.Exponent)) : PrincipalPower(z, f.Exponent),
    };

    /// <summary>
    /// Solves T₁ X − X T₂ = R for upper triangular T₁ (m × m) and T₂ (k × k) column by column: (T₁ − (T₂)ⱼⱼ I) xⱼ = rⱼ + Σ_{l &lt; j} xₗ (T₂)ₗⱼ, each by back
    /// substitution. The diagonals of T₁ and T₂ must be disjoint.
    /// </summary>
    internal static Complex[,] SolveTriangularSylvester(Complex[,] t1, Complex[,] t2, Complex[,] r)
    {
        int m = t1.GetLength(0), k = t2.GetLength(0);
        var x = new Complex[m, k];
        var column = new Complex[m];
        for (var j = 0; j < k; j++)
        {
            for (var i = 0; i < m; i++)
            {
                var s = r[i, j];
                for (var l = 0; l < j; l++) s += x[i, l] * t2[l, j];
                column[i] = s;
            }
            var shift = t2[j, j];
            for (var i = m - 1; i >= 0; i--)
            {
                var s = column[i];
                for (var l = i + 1; l < m; l++) s -= t1[i, l] * x[l, j];
                x[i, j] = s / (t1[i, i] - shift);
            }
        }
        return x;
    }

    /// <summary>The Björck-Hammarling recurrence for the principal square root U of upper triangular T, column by column: Uⱼⱼ = √Tⱼⱼ and
    /// Uᵢⱼ = (Tᵢⱼ − Σₖ Uᵢₖ Uₖⱼ)/(Uᵢᵢ + Uⱼⱼ).</summary>
    private static Core SqrtTriangular(Complex[,] t)
    {
        var u = SqrtTriangularCore(t);
        return u is null ? Core.Fail(MatrixFunctionCodes.Singular, "Two diagonal square roots sum to zero, so the Björck-Hammarling recurrence breaks down.") : Core.Ok(u);
    }

    private static Complex[,]? SqrtTriangularCore(Complex[,] t)
    {
        var n = t.GetLength(0);
        var u = new Complex[n, n];
        for (var j = 0; j < n; j++)
        {
            u[j, j] = Complex.Sqrt(t[j, j]);
            for (var i = j - 1; i >= 0; i--)
            {
                var s = t[i, j];
                for (var k = i + 1; k < j; k++) s -= u[i, k] * u[k, j];
                var denominator = u[i, i] + u[j, j];
                if (denominator == Complex.Zero) return null;
                u[i, j] = s / denominator;
            }
        }
        return u;
    }

    /// <summary>
    /// The principal logarithm of upper triangular T by inverse scaling and squaring: square roots are taken until ‖T^(1/2^s) − I‖₁ ≤ 1/4, the degree 8
    /// Padé approximant of log(1 + X) is evaluated as Σⱼ wⱼ X (I + xⱼ X)⁻¹ with Gauss-Legendre nodes and weights on [0, 1], the sum is multiplied by 2^s,
    /// and the diagonal is replaced by the scalar logarithms of the eigenvalues.
    /// </summary>
    private static Core LogTriangular(Complex[,] t)
    {
        var n = t.GetLength(0);
        var r = Copy(t);
        var roots = 0;
        while (Norm1(Sub(r, Identity(n))) > LogPadeRadius)
        {
            if (roots >= SquareRootLimit) return Core.Fail(MatrixFunctionCodes.NoConvergence, Invariant($"‖T^(1/2^s) − I‖ did not fall below {LogPadeRadius:G3} within {SquareRootLimit} square roots."));
            var next = SqrtTriangularCore(r);
            if (next is null) return Core.Fail(MatrixFunctionCodes.Singular, "A square root in the inverse scaling sequence broke down.");
            r = next;
            roots++;
        }
        var x = Sub(r, Identity(n));
        var sum = new Complex[n, n];
        foreach (var (node, weight) in LogPadeRule)
        {
            var shiftedX = Copy(x);
            Scale(shiftedX, node);
            for (var i = 0; i < n; i++) shiftedX[i, i] += 1;
            var y = SolveUpper(shiftedX, x);
            for (var i = 0; i < n; i++) for (var j = i; j < n; j++) sum[i, j] += weight * y[i, j];
        }
        Scale(sum, Math.ScaleB(1.0, roots));
        for (var i = 0; i < n; i++) sum[i, i] = Complex.Log(t[i, i]);
        return Core.Ok(sum, roots, evidence: [Invariant($"Inverse scaling and squaring took {roots} square roots before the degree {LogPadeDegree} Padé approximant.")]);
    }

    /// <summary>T^p = exp(p log T) for upper triangular T, with the exponential by the degree 13 Padé approximant and the diagonal set to the scalar powers.</summary>
    private static Core PowerTriangular(Complex[,] t, double p)
    {
        var log = LogTriangular(t);
        if (log.Value is null) return log;
        var scaled = Copy(log.Value);
        Scale(scaled, p);
        var value = PadeExp(scaled);
        if (value is null) return Core.Fail(MatrixFunctionCodes.NoConvergence, "The Padé denominator of the exponential was singular.");
        var n = t.GetLength(0);
        for (var i = 0; i < n; i++) for (var j = 0; j < i; j++) value[i, j] = Complex.Zero;
        for (var i = 0; i < n; i++) value[i, i] = PrincipalPower(t[i, i], p);
        return Core.Ok(value, log.Iterations, evidence: log.Evidence);
    }

    /// <summary>A^p for an integer p by binary powering; a negative p inverts A first.</summary>
    private static Core IntegerPowerCore(Complex[,] a, long p)
    {
        var n = a.GetLength(0);
        var b = a;
        var products = 0;
        if (p < 0)
        {
            if (!TryInverse(a, out var inverse, out _)) return Core.Fail(MatrixFunctionCodes.Singular, "A is singular, so it has no negative power.");
            b = inverse;
            p = -p;
        }
        var result = Identity(n);
        var first = true;
        for (var e = p; e > 0; e >>= 1)
        {
            if ((e & 1) == 1)
            {
                if (first) { result = Copy(b); first = false; }
                else { result = Mul(result, b); products++; }
            }
            if (e > 1) { b = Mul(b, b); products++; }
        }
        return Core.Ok(result, products);
    }

    /// <summary>
    /// The sign function by the Newton iteration X ← (μX + (μX)⁻¹)/2 with μ = |det X|^(−1/n), the determinant taken from the LU factors as a sum of
    /// logarithms. Scaling stops once successive iterates agree to 1e-2, and the iteration stops at the tolerance or when the change stops decreasing at the
    /// rounding level.
    /// </summary>
    private static Core SignNewton(Complex[,] a)
    {
        var n = a.GetLength(0);
        var x = Copy(a);
        var scaling = true;
        var previous = double.PositiveInfinity;
        var tolerance = 10 * n * Epsilon;
        for (var k = 1; k <= NewtonLimit; k++)
        {
            if (!TryInverse(x, out var inverse, out var logAbsDet))
                return Core.Fail(MatrixFunctionCodes.Singular, Invariant($"The Newton iterate became singular at step {k}."));
            var mu = scaling ? Math.Exp(-logAbsDet / n) : 1.0;
            if (!double.IsFinite(mu) || mu == 0) mu = 1.0;
            var next = new Complex[n, n];
            for (var i = 0; i < n; i++) for (var j = 0; j < n; j++) next[i, j] = 0.5 * (mu * x[i, j] + inverse[i, j] / mu);
            var change = Norm(Sub(next, x)) / Math.Max(Norm(next), double.Epsilon);
            x = next;
            if (change <= tolerance) return Core.Ok(x, k, evidence: [Invariant($"Newton converged in {k} steps; last relative change {change:G3}.")]);
            if (change < 1e-10 && change >= previous) return Core.Ok(x, k, evidence: [Invariant($"Newton reached its rounding level in {k} steps; last relative change {change:G3}.")]);
            if (change < 1e-2) scaling = false;
            previous = change;
        }
        return Core.Fail(MatrixFunctionCodes.NoConvergence, Invariant($"The Newton iteration did not converge in {NewtonLimit} steps."));
    }

    // ---- Fréchet derivative and condition number ----------------------------------------------------------------------------------------------

    /// <summary>
    /// L(T, Eₜ) in the Schur basis: f is applied to [[T, sEₜ], [0, T]], which is already upper triangular, and the upper right block is divided by s, where
    /// s makes ‖sEₜ‖ = ‖T‖. Returns L, f(T) from the upper left block, and the agreement of the two diagonal blocks.
    /// </summary>
    private static (Complex[,]? L, Complex[,]? F, double Agreement, double Scale, Core Core) FrechetTriangular(Complex[,] t, Complex[,] et, MatrixFunction f)
    {
        var n = t.GetLength(0);
        var normE = Norm(et);
        var normT = Norm(t);
        var s = normE == 0 ? 1.0 : (normT == 0 ? 1.0 / normE : normT / normE);
        var big = new Complex[2 * n, 2 * n];
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
            {
                big[i, j] = t[i, j];
                big[n + i, n + j] = t[i, j];
                big[i, n + j] = s * et[i, j];
            }
        var core = PrimaryTriangular(big, f);
        if (core.Value is null) return (null, null, double.NaN, s, core);
        var f11 = Block(core.Value, 0, 0, n, n);
        var f22 = Block(core.Value, n, n, n, n);
        var l = Block(core.Value, 0, n, n, n);
        Scale(l, 1 / s);
        var agreement = Norm(Sub(f11, f22)) / Math.Max(Norm(f11), double.Epsilon);
        return (l, f11, agreement, s, core);
    }

    private static FrechetDerivativeResult FrechetCore(Complex[,] a, Complex[,] e, MatrixFunction f, bool real)
    {
        var method = FrechetMethod;
        if (Validate(a, f, FrechetDimensionLimit, "the Fréchet derivative") is { } invalid) return RefuseFrechet(f, invalid.Code, method, invalid.Detail, invalid.Status);
        var n = a.GetLength(0);
        if (e.GetLength(0) != n || e.GetLength(1) != n)
            return RefuseFrechet(f, ApproximationCodes.InvalidArgument, method, Invariant($"E must be {n} x {n} to match A."));
        if (!AllFinite(e)) return RefuseFrechet(f, ApproximationCodes.InvalidArgument, method, "Every entry of E must be a finite number.");
        var parts = new List<ApproximationStatus> { ApproximationStatus.Numerical };
        var caveats = new List<string>();
        if (!TrySchur(a, out var q, out var t, out var schurDetail))
            return RefuseFrechet(f, MatrixFunctionCodes.NoConvergence, method, schurDetail, ApproximationStatus.ResourceLimited);
        var reconstruction = Reconstruction(a, q, t);
        CheckSchur(reconstruction, Unitarity(q), n, parts, caveats);
        var branch = CheckBranch(f, Diagonal(t), Norm(a));
        if (branch.Code is not null) return RefuseFrechet(f, branch.Code, method, branch.Detail, witness: branch.Witness);
        if (branch.Conditional) { parts.Add(ApproximationStatus.Conditional); caveats.Add(branch.Detail); }

        var qh = ConjugateTranspose(q);
        var (lt, ft, agreement, s, core) = FrechetTriangular(t, Mul(Mul(qh, e), q), f);
        if (lt is null || ft is null)
            return RefuseFrechet(f, core.Code ?? MatrixFunctionCodes.NoConvergence, method, core.Detail ?? "The computation did not finish.",
                core.Code == MatrixFunctionCodes.NoConvergence ? ApproximationStatus.ResourceLimited : null);
        caveats.AddRange(core.Caveats);
        if (core.Unverified) parts.Add(ApproximationStatus.Unverified);
        if (agreement > CheckBound)
        {
            parts.Add(ApproximationStatus.Unverified);
            caveats.Add(Invariant($"The two diagonal blocks of the 2n × 2n result should both equal f(A), but differ by {agreement:G3} relative."));
        }
        var l = Mul(Mul(q, lt), qh);
        var fa = Mul(Mul(q, ft), qh);
        if (!AllFinite(l) || !AllFinite(fa))
            return RefuseFrechet(f, ApproximationCodes.NonFiniteValue, method, "The computed derivative has an entry that overflowed or is not a number.", ApproximationStatus.ResourceLimited);
        var value = Finish(l, real, parts, caveats, out var realValue);
        var status = ApproximationStatuses.Weakest(parts);
        var message = Invariant($"Computed L_{f.Name}(A, E) from {method}; diagonal block agreement {agreement:G3}; Schur reconstruction {reconstruction:G3}. ") +
            ApproximationStatuses.StatusLine(status);
        return new(f, status, null, realValue, new ComplexDenseMatrix(value), new ComplexDenseMatrix(fa), agreement, s, reconstruction, null, [.. caveats], method, message);
    }

    private static MatrixFunctionCondition ConditionCore(Complex[,] a, MatrixFunction f, bool real)
    {
        var method = ConditionMethod;
        if (Validate(a, f, FrechetDimensionLimit, "the condition number") is { } invalid) return RefuseCondition(f, invalid.Code, method, invalid.Detail, invalid.Status);
        var n = a.GetLength(0);
        var parts = new List<ApproximationStatus> { ApproximationStatus.Estimate };
        var caveats = new List<string>();
        if (!TrySchur(a, out var q, out var t, out var schurDetail))
            return RefuseCondition(f, MatrixFunctionCodes.NoConvergence, method, schurDetail, ApproximationStatus.ResourceLimited);
        CheckSchur(Reconstruction(a, q, t), Unitarity(q), n, parts, caveats);
        var normA = Norm(a);
        var branch = CheckBranch(f, Diagonal(t), normA);
        if (branch.Code is not null) return RefuseCondition(f, branch.Code, method, branch.Detail, witness: branch.Witness);
        if (branch.Conditional) { parts.Add(ApproximationStatus.Conditional); caveats.Add(branch.Detail); }
        var qh = ConjugateTranspose(q);

        Complex[,]? fT = null;
        string? failure = null;
        string? failureCode = null;
        Complex[,]? Apply(Complex[,] zt)
        {
            var (l, ft, agreement, _, core) = FrechetTriangular(t, zt, f);
            if (l is null) { failure = core.Detail; failureCode = core.Code; return null; }
            if (!AllFinite(l) || !AllFinite(ft!))
            {
                failure = "The Fréchet derivative has an entry that overflowed or is not a number.";
                failureCode = ApproximationCodes.NonFiniteValue;
                return null;
            }
            fT ??= ft;
            if (agreement > CheckBound && !caveats.Any(static c => c.StartsWith("A diagonal block", StringComparison.Ordinal)))
            {
                parts.Add(ApproximationStatus.Unverified);
                caveats.Add(Invariant($"A diagonal block of the 2n × 2n Fréchet evaluation disagreed by {agreement:G3} relative."));
            }
            return l;
        }

        // Fixed start Z₀[i, j] = cos(1 + i + 2.5 j) in the original basis, moved to the Schur basis; the iteration runs in the Schur basis, where the operator
        // is unitarily similar to L.
        var z0 = new Complex[n, n];
        for (var i = 0; i < n; i++) for (var j = 0; j < n; j++) z0[i, j] = Math.Cos(1 + i + 2.5 * j);
        var z = Mul(Mul(qh, z0), q);
        Scale(z, 1 / Norm(z));
        var estimate = 0.0;
        var previous = 0.0;
        var iterations = 0;
        var converged = false;
        for (var k = 1; k <= PowerIterationLimit; k++)
        {
            iterations = k;
            var w = Apply(z);
            if (w is null) return RefuseCondition(f, failureCode ?? MatrixFunctionCodes.NoConvergence, method, failure ?? "The Fréchet derivative could not be evaluated.");
            var gamma = Norm(w);
            estimate = Math.Max(estimate, gamma);
            if (gamma == 0) { converged = true; break; }
            if (k > 1 && Math.Abs(gamma - previous) <= PowerIterationTolerance * gamma) { converged = true; break; }
            previous = gamma;
            var adjoint = Apply(ConjugateTranspose(w));
            if (adjoint is null) return RefuseCondition(f, failureCode ?? MatrixFunctionCodes.NoConvergence, method, failure ?? "The Fréchet derivative could not be evaluated.");
            var y = ConjugateTranspose(adjoint);
            var normY = Norm(y);
            if (normY == 0) { converged = true; break; }
            Scale(y, 1 / normY);
            z = y;
        }
        if (!converged)
        {
            parts.Add(ApproximationStatus.Unverified);
            caveats.Add(Invariant($"The power iteration did not settle within {PowerIterationLimit} steps; the last estimate is a lower value for ‖L‖."));
        }
        var normF = Norm(fT!);
        var condition = estimate * normA / Math.Max(normF, double.Epsilon);

        var exactNorm = double.NaN;
        var exactCondition = double.NaN;
        if (n <= KroneckerExactLimit)
        {
            var columns = new Complex[n * n][];
            for (var j = 0; j < n; j++)
                for (var i = 0; i < n; i++)
                {
                    var unit = new Complex[n, n];
                    unit[i, j] = Complex.One;
                    var lt = Apply(Mul(Mul(qh, unit), q));
                    if (lt is null) return RefuseCondition(f, failureCode ?? MatrixFunctionCodes.NoConvergence, method, failure ?? "The Fréchet derivative could not be evaluated.");
                    var l = Mul(Mul(q, lt), qh);
                    var column = new Complex[n * n];
                    for (var c = 0; c < n; c++) for (var r = 0; r < n; r++) column[r + c * n] = l[r, c];
                    columns[i + j * n] = column;
                }
            var kron = new Complex[n * n, n * n];
            for (var c = 0; c < n * n; c++) for (var r = 0; r < n * n; r++) kron[r, c] = columns[c][r];
            var svd = DenseSpectral.SingularValueDecomposition(real ? RealPartMatrix(kron) : RealEmbedding(kron));
            if (svd.IsOk)
            {
                exactNorm = svd.Value!.SingularValues.Max();
                exactCondition = exactNorm * normA / Math.Max(normF, double.Epsilon);
            }
            else caveats.Add("The SVD of the Kronecker form did not finish, so the exact cross-check is missing.");
        }
        var status = ApproximationStatuses.Weakest(parts);
        var exactText = double.IsNaN(exactNorm) ? "" : Invariant($" The SVD of the Kronecker form gives ‖L‖ = {exactNorm:G6} and κ = {exactCondition:G6}.");
        var message = Invariant($"κ_{f.Name}(A) ≈ {condition:G6} with ‖L‖ ≈ {estimate:G6} after {iterations} power iteration steps, {PowerIterationLabel}.") + exactText + " " +
            ApproximationStatuses.StatusLine(status);
        return new(f, status, null, condition, estimate, iterations, converged, exactNorm, exactCondition, normA, normF, PowerIterationLabel, null, [.. caveats], method, message);
    }

    // ---- validation and refusals --------------------------------------------------------------------------------------------------------------

    private readonly record struct Invalid(string Code, string Detail, ApproximationStatus? Status);

    private static Invalid? Validate(Complex[,] a, MatrixFunction f, int limit, string what)
    {
        int n = a.GetLength(0), m = a.GetLength(1);
        if (n == 0 || n != m) return new(ApproximationCodes.InvalidArgument, "A must be a nonempty square matrix.", null);
        if (n > limit) return new(ApproximationCodes.DenseRouteTooLarge, Invariant($"The limit for {what} is {limit} rows; this matrix has {n}."), ApproximationStatus.ResourceLimited);
        if (!AllFinite(a)) return new(ApproximationCodes.InvalidArgument, "Every entry must be a finite number.", null);
        if (f.Kind == MatrixFunctionKind.Power && !double.IsFinite(f.Exponent)) return new(ApproximationCodes.InvalidArgument, "The exponent must be a finite number.", null);
        if (!Enum.IsDefined(f.Kind)) return new(ApproximationCodes.InvalidArgument, "The function is not one of the supported kinds.", null);
        return null;
    }

    private static MatrixFunctionEvaluation Refuse(MatrixFunction f, string code, string method, string detail, IEnumerable<string>? evidence = null,
        Complex? witness = null, ApproximationStatus? status = null, IEnumerable<Complex>? eigenvalues = null)
        => new(f, status ?? ApproximationStatus.Unverified, code, null, null, double.NaN, "not computed", double.NaN, double.NaN, double.NaN, null, 0, witness,
            eigenvalues is null ? [] : [.. eigenvalues], evidence is null ? [] : [.. evidence], [], method, code + ": " + detail);

    private static FrechetDerivativeResult RefuseFrechet(MatrixFunction f, string code, string method, string detail, ApproximationStatus? status = null, Complex? witness = null)
        => new(f, status ?? ApproximationStatus.Unverified, code, null, null, null, double.NaN, double.NaN, double.NaN, witness, [], method, code + ": " + detail);

    private static MatrixFunctionCondition RefuseCondition(MatrixFunction f, string code, string method, string detail, ApproximationStatus? status = null, Complex? witness = null)
        => new(f, status ?? ApproximationStatus.Unverified, code, double.NaN, double.NaN, 0, false, double.NaN, double.NaN, double.NaN, double.NaN, "not computed", witness, [],
            method, code + ": " + detail);

    // ---- Schur helpers ------------------------------------------------------------------------------------------------------------------------

    private static bool TrySchur(Complex[,] a, out Complex[,] q, out Complex[,] t, out string detail)
    {
        var outcome = DenseSpectral.SchurOf(a);
        if (!outcome.IsOk)
        {
            q = new Complex[0, 0];
            t = new Complex[0, 0];
            detail = outcome.Diagnostic ?? "The Schur iteration did not converge.";
            return false;
        }
        q = outcome.Value!.Q.ToArray();
        t = outcome.Value.T.ToArray();
        detail = "";
        return true;
    }

    private static void CheckSchur(double reconstruction, double unitarity, int n, List<ApproximationStatus> parts, List<string> caveats)
    {
        var bound = 1e3 * n * Epsilon;
        if (reconstruction <= bound && unitarity <= bound) return;
        parts.Add(ApproximationStatus.Unverified);
        caveats.Add(Invariant($"The Schur form has relative reconstruction error {reconstruction:G3} and loss of unitarity {unitarity:G3}, above {bound:G3}."));
    }

    private static double Reconstruction(Complex[,] a, Complex[,] q, Complex[,] t)
        => Norm(Sub(a, Mul(Mul(q, t), ConjugateTranspose(q)))) / Math.Max(Norm(a), double.Epsilon);

    private static double Unitarity(Complex[,] q) => Norm(Sub(Mul(ConjugateTranspose(q), q), Identity(q.GetLength(0))));

    private static Complex[] Diagonal(Complex[,] t)
    {
        var n = t.GetLength(0);
        var d = new Complex[n];
        for (var i = 0; i < n; i++) d[i] = t[i, i];
        return d;
    }

    /// <summary>
    /// Swaps the diagonal entries k and k + 1 of an upper triangular T with accumulated U, by the unitary rotation G whose first column is the eigenvector
    /// [T_k,k+1; T_k+1,k+1 − T_kk] of the 2 × 2 block for its second eigenvalue. T ← GᴴTG and U ← UG; the swapped diagonal is set exactly.
    /// </summary>
    private static void SwapSchur(Complex[,] t, Complex[,] u, int k)
    {
        var (a, c) = (t[k, k], t[k + 1, k + 1]);
        var v1 = t[k, k + 1];
        var v2 = c - a;
        var norm = Hypot(Complex.Abs(v1), Complex.Abs(v2));
        if (norm == 0) return;
        v1 /= norm;
        v2 /= norm;
        var (c1, c2) = (Complex.Conjugate(v1), Complex.Conjugate(v2));
        for (var col = 0; col < t.GetLength(1); col++)
        {
            var (x, y) = (t[k, col], t[k + 1, col]);
            t[k, col] = c1 * x + c2 * y;
            t[k + 1, col] = -v2 * x + v1 * y;
        }
        RotateColumns(t, k, v1, v2);
        RotateColumns(u, k, v1, v2);
        t[k + 1, k] = Complex.Zero;
        t[k, k] = c;
        t[k + 1, k + 1] = a;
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

    private static double Hypot(double x, double y)
    {
        var (big, small) = x >= y ? (x, y) : (y, x);
        if (big == 0) return 0;
        var ratio = small / big;
        return big * Math.Sqrt(1 + ratio * ratio);
    }

    // ---- dense complex arithmetic -------------------------------------------------------------------------------------------------------------

    private static readonly double[] PadeCoefficients =
    [
        64764752532480000.0, 32382376266240000.0, 7771770303897600.0, 1187353796428800.0, 129060195264000.0, 10559470521600.0, 670442572800.0,
        33522128640.0, 1323241920.0, 40840800.0, 960960.0, 16380.0, 182.0, 1.0,
    ];

    /// <summary>The matrix exponential of a complex matrix by the degree 13 Padé approximant with scaling and squaring (Higham 2005), or null when the denominator is singular.</summary>
    internal static Complex[,]? PadeExp(Complex[,] a)
    {
        var n = a.GetLength(0);
        const double theta13 = 5.371920351148152;
        var norm = Norm1(a);
        var squarings = norm <= theta13 ? 0 : (int)Math.Ceiling(Math.Log2(norm / theta13));
        var scaled = Copy(a);
        Scale(scaled, Math.ScaleB(1.0, -squarings));
        var c = PadeCoefficients;
        var identity = Identity(n);
        var a2 = Mul(scaled, scaled);
        var a4 = Mul(a2, a2);
        var a6 = Mul(a4, a2);
        var uInner = Add(Mul(a6, Combine(n, (c[13], a6), (c[11], a4), (c[9], a2))), Combine(n, (c[7], a6), (c[5], a4), (c[3], a2), (c[1], identity)));
        var u = Mul(scaled, uInner);
        var v = Add(Mul(a6, Combine(n, (c[12], a6), (c[10], a4), (c[8], a2))), Combine(n, (c[6], a6), (c[4], a4), (c[2], a2), (c[0], identity)));
        if (!TrySolve(Sub(v, u), Add(v, u), out var value)) return null;
        for (var i = 0; i < squarings; i++) value = Mul(value, value);
        return value;
    }

    private static Complex[,] Combine(int n, params (double Coefficient, Complex[,] Matrix)[] terms)
    {
        var result = new Complex[n, n];
        foreach (var (coefficient, matrix) in terms)
            for (var i = 0; i < n; i++) for (var j = 0; j < n; j++) result[i, j] += coefficient * matrix[i, j];
        return result;
    }

    /// <summary>LU with partial pivoting on the modulus. Returns false for an exactly zero pivot column; logAbsDet is Σ log|uᵢᵢ|.</summary>
    private static bool TryLu(Complex[,] a, out Complex[,] lu, out int[] permutation, out double logAbsDet)
    {
        var n = a.GetLength(0);
        lu = Copy(a);
        permutation = Enumerable.Range(0, n).ToArray();
        logAbsDet = 0;
        for (var k = 0; k < n; k++)
        {
            var pivot = k;
            for (var r = k + 1; r < n; r++) if (Complex.Abs(lu[r, k]) > Complex.Abs(lu[pivot, k])) pivot = r;
            if (lu[pivot, k] == Complex.Zero) return false;
            if (pivot != k)
            {
                for (var c = 0; c < n; c++) (lu[k, c], lu[pivot, c]) = (lu[pivot, c], lu[k, c]);
                (permutation[k], permutation[pivot]) = (permutation[pivot], permutation[k]);
            }
            logAbsDet += Math.Log(Complex.Abs(lu[k, k]));
            for (var r = k + 1; r < n; r++)
            {
                var multiplier = lu[r, k] / lu[k, k];
                lu[r, k] = multiplier;
                if (multiplier == Complex.Zero) continue;
                for (var c = k + 1; c < n; c++) lu[r, c] -= multiplier * lu[k, c];
            }
        }
        return true;
    }

    /// <summary>Solves A X = B by LU with partial pivoting.</summary>
    private static bool TrySolve(Complex[,] a, Complex[,] b, out Complex[,] x)
    {
        var n = a.GetLength(0);
        var columns = b.GetLength(1);
        x = new Complex[n, columns];
        if (!TryLu(a, out var lu, out var permutation, out _)) return false;
        var y = new Complex[n];
        for (var c = 0; c < columns; c++)
        {
            for (var i = 0; i < n; i++)
            {
                var s = b[permutation[i], c];
                for (var k = 0; k < i; k++) s -= lu[i, k] * y[k];
                y[i] = s;
            }
            for (var i = n - 1; i >= 0; i--)
            {
                var s = y[i];
                for (var k = i + 1; k < n; k++) s -= lu[i, k] * x[k, c];
                x[i, c] = s / lu[i, i];
            }
        }
        return true;
    }

    private static bool TryInverse(Complex[,] a, out Complex[,] inverse, out double logAbsDet)
    {
        logAbsDet = double.NaN;
        if (!TrySolve(a, Identity(a.GetLength(0)), out inverse)) return false;
        TryLu(a, out _, out _, out logAbsDet);
        return true;
    }

    /// <summary>Solves U X = B for upper triangular U by back substitution.</summary>
    private static Complex[,] SolveUpper(Complex[,] u, Complex[,] b)
    {
        var n = u.GetLength(0);
        var columns = b.GetLength(1);
        var x = new Complex[n, columns];
        for (var c = 0; c < columns; c++)
            for (var i = n - 1; i >= 0; i--)
            {
                var s = b[i, c];
                for (var k = i + 1; k < n; k++) s -= u[i, k] * x[k, c];
                x[i, c] = s / u[i, i];
            }
        return x;
    }

    private static Complex[,] Mul(Complex[,] a, Complex[,] b)
    {
        int n = a.GetLength(0), inner = a.GetLength(1), m = b.GetLength(1);
        var c = new Complex[n, m];
        for (var i = 0; i < n; i++)
            for (var k = 0; k < inner; k++)
            {
                var x = a[i, k];
                if (x == Complex.Zero) continue;
                for (var j = 0; j < m; j++) c[i, j] += x * b[k, j];
            }
        return c;
    }

    private static Complex[,] Add(Complex[,] a, Complex[,] b)
    {
        var c = new Complex[a.GetLength(0), a.GetLength(1)];
        for (var i = 0; i < a.GetLength(0); i++) for (var j = 0; j < a.GetLength(1); j++) c[i, j] = a[i, j] + b[i, j];
        return c;
    }

    private static Complex[,] Sub(Complex[,] a, Complex[,] b)
    {
        var c = new Complex[a.GetLength(0), a.GetLength(1)];
        for (var i = 0; i < a.GetLength(0); i++) for (var j = 0; j < a.GetLength(1); j++) c[i, j] = a[i, j] - b[i, j];
        return c;
    }

    private static void Scale(Complex[,] a, Complex s)
    {
        for (var i = 0; i < a.GetLength(0); i++) for (var j = 0; j < a.GetLength(1); j++) a[i, j] *= s;
    }

    private static Complex[,] Copy(Complex[,] a) => (Complex[,])a.Clone();

    private static Complex[,] Identity(int n)
    {
        var m = new Complex[n, n];
        for (var i = 0; i < n; i++) m[i, i] = Complex.One;
        return m;
    }

    private static Complex[,] ConjugateTranspose(Complex[,] a)
    {
        var c = new Complex[a.GetLength(1), a.GetLength(0)];
        for (var i = 0; i < a.GetLength(0); i++) for (var j = 0; j < a.GetLength(1); j++) c[j, i] = Complex.Conjugate(a[i, j]);
        return c;
    }

    private static Complex[,] Block(Complex[,] a, int row, int column, int rows, int columns)
    {
        var b = new Complex[rows, columns];
        for (var i = 0; i < rows; i++) for (var j = 0; j < columns; j++) b[i, j] = a[row + i, column + j];
        return b;
    }

    private static void Put(Complex[,] a, Complex[,] b, int row, int column)
    {
        for (var i = 0; i < b.GetLength(0); i++) for (var j = 0; j < b.GetLength(1); j++) a[row + i, column + j] = b[i, j];
    }

    private static double Norm(Complex[,] a)
    {
        var sum = 0.0;
        foreach (var v in a) sum += v.Real * v.Real + v.Imaginary * v.Imaginary;
        return Math.Sqrt(sum);
    }

    private static double Norm1(Complex[,] a)
    {
        var best = 0.0;
        for (var j = 0; j < a.GetLength(1); j++)
        {
            var s = 0.0;
            for (var i = 0; i < a.GetLength(0); i++) s += Complex.Abs(a[i, j]);
            best = Math.Max(best, s);
        }
        return best;
    }

    private static bool IsDiagonal(Complex[,] a)
    {
        for (var i = 0; i < a.GetLength(0); i++)
            for (var j = 0; j < a.GetLength(1); j++)
                if (i != j && a[i, j] != Complex.Zero) return false;
        return true;
    }

    private static bool AllFinite(Complex[,] a)
    {
        foreach (var v in a) if (!double.IsFinite(v.Real) || !double.IsFinite(v.Imaginary)) return false;
        return true;
    }

    private static Complex[,] ToComplex(DenseMatrix a)
    {
        var c = new Complex[a.Rows, a.Columns];
        for (var i = 0; i < a.Rows; i++) for (var j = 0; j < a.Columns; j++) c[i, j] = a[i, j];
        return c;
    }

    private static DenseMatrix RealMatrix(Complex[,] a)
    {
        int n = a.GetLength(0), m = a.GetLength(1);
        var data = new double[n * m];
        for (var i = 0; i < n; i++) for (var j = 0; j < m; j++) data[i * m + j] = a[i, j].Real;
        return new DenseMatrix(n, m, data);
    }

    private static DenseMatrix RealPartMatrix(Complex[,] a) => RealMatrix(a);

    /// <summary>The real embedding [[Re M, −Im M], [Im M, Re M]] of a complex matrix; its singular values are those of M, each repeated twice.</summary>
    private static DenseMatrix RealEmbedding(Complex[,] a)
    {
        int n = a.GetLength(0), m = a.GetLength(1);
        var data = new double[4 * n * m];
        var width = 2 * m;
        for (var i = 0; i < n; i++)
            for (var j = 0; j < m; j++)
            {
                var (re, im) = (a[i, j].Real, a[i, j].Imaginary);
                data[i * width + j] = re;
                data[i * width + m + j] = -im;
                data[(n + i) * width + j] = im;
                data[(n + i) * width + m + j] = re;
            }
        return new DenseMatrix(2 * n, 2 * m, data);
    }

    /// <summary>For real data, checks that the imaginary part is negligible and returns the real part; complex data is returned as computed.</summary>
    private static Complex[,] Finish(Complex[,] x, bool real, List<ApproximationStatus> parts, List<string> caveats, out DenseMatrix? realValue)
    {
        realValue = null;
        if (!real) return x;
        var imaginary = 0.0;
        foreach (var v in x) imaginary += v.Imaginary * v.Imaginary;
        imaginary = Math.Sqrt(imaginary);
        var relative = imaginary / Math.Max(Norm(x), double.Epsilon);
        if (relative > ImaginaryBound)
        {
            parts.Add(ApproximationStatus.Unverified);
            caveats.Add(Invariant($"The data is real but the complex route left an imaginary part of relative size {relative:G3}; the real part is reported and the complex value is kept."));
        }
        realValue = RealMatrix(x);
        return x;
    }

    // ---- Gauss-Legendre rule ------------------------------------------------------------------------------------------------------------------

    /// <summary>The m-point Gauss-Legendre nodes and weights on [0, 1], from Newton's method on the Legendre polynomial with Chebyshev starting points.</summary>
    private static (double Node, double Weight)[] GaussLegendreOnUnitInterval(int m)
    {
        var rule = new (double, double)[m];
        for (var i = 0; i < m; i++)
        {
            var x = Math.Cos(Math.PI * (i + 0.75) / (m + 0.5));
            double derivative = 0;
            for (var iteration = 0; iteration < 100; iteration++)
            {
                double p0 = 1, p1 = x;
                for (var k = 2; k <= m; k++) (p0, p1) = (p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k);
                derivative = m * (x * p1 - p0) / (x * x - 1);
                var step = p1 / derivative;
                x -= step;
                if (Math.Abs(step) <= 1e-16) break;
            }
            {
                double p0 = 1, p1 = x;
                for (var k = 2; k <= m; k++) (p0, p1) = (p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k);
                derivative = m * (x * p1 - p0) / (x * x - 1);
            }
            var weight = 2 / ((1 - x * x) * derivative * derivative);
            rule[i] = ((1 + x) / 2, weight / 2);
        }
        return rule;
    }

    // ---- formatting ---------------------------------------------------------------------------------------------------------------------------

    private static string Invariant(FormattableString text) => text.ToString(CultureInfo.InvariantCulture);

    private static string Format(Complex z)
    {
        if (Math.Abs(z.Imaginary) <= 1e-12 * Math.Max(1, Complex.Abs(z)))
            return z.Real.ToString("G6", CultureInfo.InvariantCulture);
        var re = z.Real.ToString("G6", CultureInfo.InvariantCulture);
        var im = Math.Abs(z.Imaginary).ToString("G6", CultureInfo.InvariantCulture);
        return Math.Abs(z.Real) <= 1e-12 * Complex.Abs(z) ? (z.Imaginary < 0 ? "-" : "") + im + "i" : re + (z.Imaginary < 0 ? " - " : " + ") + im + "i";
    }
}
