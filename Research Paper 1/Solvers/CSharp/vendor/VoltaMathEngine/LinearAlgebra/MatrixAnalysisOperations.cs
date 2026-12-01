using System.Collections.Immutable;
using System.Globalization;
using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Multivariable;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.LinearAlgebra;

/// <summary>
/// Calculator calls for matrix equations and perturbation theory: <c>sylvester</c>, <c>lyap</c>, <c>dlyap</c>, <c>care</c>, <c>dare</c>,
/// <c>eigcond</c>, <c>weyl</c>, <c>bauerfike</c>, <c>daviskahan</c>, <c>condsys</c>, <c>sigmamin</c> and <c>pseudoabscissa</c>, and for matrix functions: <c>sqrtm</c>, <c>logm</c>, <c>signm</c>, <c>mpowr</c>, <c>funm</c>, <c>frechet</c> and <c>funcond</c>. The linear matrix equations
/// take an exact route when every entry is rational; everything else is floating point and carries its status line. A refusal starts with its code.
/// </summary>
internal static class MatrixAnalysisOperations
{
    internal const string SylvesterOperation = "matrix-sylvester-equation";
    internal const string LyapunovOperation = "matrix-lyapunov-equation";
    internal const string SteinOperation = "matrix-stein-equation";
    internal const string CareOperation = "matrix-continuous-riccati";
    internal const string DareOperation = "matrix-discrete-riccati";
    internal const string EigenConditionOperation = "matrix-eigenvalue-condition";
    internal const string WeylOperation = "matrix-weyl-bound";
    internal const string BauerFikeOperation = "matrix-bauer-fike-bound";
    internal const string DavisKahanOperation = "matrix-davis-kahan-bound";
    internal const string LinearSensitivityOperation = "linear-system-sensitivity";
    internal const string SigmaMinOperation = "matrix-resolvent-sigma-min";
    internal const string PseudoAbscissaOperation = "matrix-pseudospectral-abscissa";
    internal const string SquareRootOperation = "matrix-principal-square-root";
    internal const string LogarithmOperation = "matrix-principal-logarithm";
    internal const string SignOperation = "matrix-sign-function";
    internal const string RealPowerOperation = "matrix-real-power";
    internal const string PrimaryFunctionOperation = "matrix-primary-function";
    internal const string FrechetOperation = "matrix-function-frechet-derivative";
    internal const string FunctionConditionOperation = "matrix-function-condition";

    /// <summary>The number of grid points per side used by <c>pseudoabscissa</c>.</summary>
    internal const int AbscissaGridSide = 121;

    internal static ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =>
    [
        (SylvesterOperation, "Solution X of the Sylvester equation A X + X B = C, exactly over ℚ or by Bartels–Stewart", (e, _) => LinearAlgebraOperations.Run(e, "sylvester", SylvesterOperation, 3, args => Linear(args, MatrixEquationKind.Sylvester, SylvesterOperation))),
        (LyapunovOperation, "Solution X of the continuous Lyapunov equation A X + X Aᵀ + Q = 0", (e, _) => LinearAlgebraOperations.Run(e, "lyap", LyapunovOperation, 2, args => Linear(args, MatrixEquationKind.ContinuousLyapunov, LyapunovOperation))),
        (SteinOperation, "Solution X of the discrete Lyapunov (Stein) equation A X Aᵀ − X + Q = 0", (e, _) => LinearAlgebraOperations.Run(e, "dlyap", SteinOperation, 2, args => Linear(args, MatrixEquationKind.DiscreteStein, SteinOperation))),
        (CareOperation, "Stabilizing solution X of the continuous algebraic Riccati equation Aᵀ X + X A − X B R⁻¹ Bᵀ X + Q = 0", (e, _) => LinearAlgebraOperations.Run(e, "care", CareOperation, 4, args => Riccati(args, discrete: false))),
        (DareOperation, "Stabilizing solution X of the discrete algebraic Riccati equation Aᵀ X A − X − Aᵀ X B (R + Bᵀ X B)⁻¹ Bᵀ X A + Q = 0", (e, _) => LinearAlgebraOperations.Run(e, "dare", DareOperation, 4, args => Riccati(args, discrete: true))),
        (EigenConditionOperation, "Condition number of each eigenvalue of a real square matrix, 1/|yᴴx| for unit right and left eigenvectors", (e, _) => LinearAlgebraOperations.Run(e, "eigcond", EigenConditionOperation, 1, args => EigenConditions(args[0]))),
        (WeylOperation, "Weyl's bound ‖E‖₂ on the change of each eigenvalue of a symmetric matrix A under a symmetric perturbation E", (e, _) => LinearAlgebraOperations.Run(e, "weyl", WeylOperation, 2, args => Weyl(args))),
        (BauerFikeOperation, "The Bauer–Fike bound κ₂(V)‖E‖₂ on how far the eigenvalues of a diagonalizable A move under a perturbation E", (e, _) => LinearAlgebraOperations.Run(e, "bauerfike", BauerFikeOperation, 2, args => BauerFike(args))),
        (DavisKahanOperation, "The Davis–Kahan sin θ bound for the subspace of the k lowest eigenvalues of a symmetric A under a symmetric perturbation E", (e, _) => LinearAlgebraOperations.Run(e, "daviskahan", DavisKahanOperation, 3, args => DavisKahan(args))),
        (LinearSensitivityOperation, "Condition numbers and backward errors of the solution of A x = b: normwise, Skeel and componentwise", (e, _) => LinearAlgebraOperations.Run(e, "condsys", LinearSensitivityOperation, 2, args => LinearSensitivity(args))),
        (SigmaMinOperation, "Smallest singular value of z I − A at z = x + y i, the distance to the nearest matrix with eigenvalue z", (e, _) => LinearAlgebraOperations.Run(e, "sigmamin", SigmaMinOperation, 3, args => SigmaMin(args))),
        (PseudoAbscissaOperation, "Grid estimate of the ε-pseudospectral abscissa, the largest real part of a point z with σ_min(z I − A) ≤ ε", (e, _) => LinearAlgebraOperations.Run(e, "pseudoabscissa", PseudoAbscissaOperation, 2, args => PseudoAbscissa(args))),
        (SquareRootOperation, "Principal square root of a real square matrix, the X with X² = A whose eigenvalues have positive real part", (e, _) => LinearAlgebraOperations.Run(e, "sqrtm", SquareRootOperation, 1, args => Function(args, MatrixFunction.Sqrt, SquareRootOperation))),
        (LogarithmOperation, "Principal logarithm of a real square matrix, the X with exp(X) = A whose eigenvalues have imaginary part in (−π, π)", (e, _) => LinearAlgebraOperations.Run(e, "logm", LogarithmOperation, 1, args => Function(args, MatrixFunction.Log, LogarithmOperation))),
        (SignOperation, "Matrix sign function of a real square matrix with no eigenvalue on the imaginary axis", (e, _) => LinearAlgebraOperations.Run(e, "signm", SignOperation, 1, args => Function(args, MatrixFunction.Sign, SignOperation))),
        (RealPowerOperation, "Principal real power A^p of a real square matrix, exp(p log A), or repeated squaring for an integer p", (e, _) => LinearAlgebraOperations.Run(e, "mpowr", RealPowerOperation, 2, args => RealPower(args))),
        (PrimaryFunctionOperation, "Primary matrix function f(A) for f among exp, log, sqrt, sin, cos, sinh, cosh and sign, by the Schur–Parlett method", (e, _) => LinearAlgebraOperations.Run(e, "funm", PrimaryFunctionOperation, 2, args => Named(args, 1, PrimaryFunctionOperation, f => Function(args, f, PrimaryFunctionOperation)))),
        (FrechetOperation, "Fréchet derivative L_f(A, E) of a primary matrix function in the direction E", (e, _) => LinearAlgebraOperations.Run(e, "frechet", FrechetOperation, 3, args => Named(args, 2, FrechetOperation, f => Frechet(args, f)))),
        (FunctionConditionOperation, "Relative condition number of a primary matrix function, ‖L_f(A)‖ ‖A‖ / ‖f(A)‖ in the Frobenius norm", (e, _) => LinearAlgebraOperations.Run(e, "funcond", FunctionConditionOperation, 2, args => Named(args, 1, FunctionConditionOperation, f => FunctionCondition(args, f)))),
    ];

    private const string ConstantEntries = "This operation needs every matrix entry to be a real constant; symbolic entries are not supported here.";

    // ---- argument helpers ----------------------------------------------------------------------------------------------------------------

    /// <summary>Reads the given matrix arguments as rational matrices when all of them are rational, and as constant matrices otherwise.</summary>
    private static SymbolicResult Matrices(ImmutableArray<ExpressionNode> args, int count, string operation, Func<ExactMatrix[]?, DenseMatrix[], SymbolicResult> body)
    {
        var sources = new ExpressionMatrix[count];
        for (var i = 0; i < count; i++)
        {
            if (args[i] is not MatrixExpression m) return SymbolicResult.Failed("Each matrix argument must be a matrix object.", operation);
            sources[i] = ExpressionMatrix.FromRows(Enumerable.Range(0, m.Rows).Select(r => Enumerable.Range(0, m.Columns).Select(c => m[r, c])));
        }
        var dense = new DenseMatrix[count];
        for (var i = 0; i < count; i++)
        {
            if (!LinearAlgebraOperations.TryConstants(sources[i], out var values)) return SymbolicResult.Failed(ConstantEntries, operation);
            dense[i] = DenseMatrix.FromRows(values);
        }
        ExactMatrix[]? exact = null;
        if (!LinearAlgebraOperations.NumericalArgument)
        {
            var candidates = new ExactMatrix[count];
            var all = true;
            for (var i = 0; i < count && all; i++) all = LinearAlgebraProvider.TryExact(sources[i], out candidates[i]);
            if (all) exact = candidates;
        }
        return Guard(operation, () => body(exact, dense));
    }

    private static SymbolicResult Guard(string operation, Func<SymbolicResult> body)
    {
        try
        {
            return body();
        }
        catch (Exception exception) when (exception is ArgumentException or InvalidOperationException or OverflowException or NotSupportedException)
        {
            return SymbolicResult.Failed(exception.Message, operation);
        }
    }

    private static bool TryVector(ExpressionNode node, out double[] values)
    {
        values = [];
        if (node is not FunctionExpression { Name: "vector" } list || list.Arguments.Length == 0) return false;
        var result = new double[list.Arguments.Length];
        for (var i = 0; i < result.Length; i++)
            if (!NumericalOperations.TryConstant(list.Arguments[i], out result[i]) || !double.IsFinite(result[i])) return false;
        values = result;
        return true;
    }

    private static string G(double value) => value.ToString("G6", CultureInfo.InvariantCulture);

    private static string G12(double value) => value.ToString("G12", CultureInfo.InvariantCulture);

    private static string ComplexText(Complex z)
    {
        var small = 1e-12 * Math.Max(1, z.Magnitude);
        var re = Math.Abs(z.Real) <= small ? 0 : z.Real;
        var im = Math.Abs(z.Imaginary) <= small ? 0 : z.Imaginary;
        if (im == 0) return G(re);
        var imaginary = $"{G(Math.Abs(im))}i";
        return re == 0 ? (im < 0 ? "−" : "") + imaginary : $"{G(re)} {(im < 0 ? "−" : "+")} {imaginary}";
    }

    private static ExpressionNode Num(double value)
    {
        if (!double.IsFinite(value)) return value switch { double.PositiveInfinity => Ex.Sym("infinity"), double.NegativeInfinity => new UnaryExpression("-", Ex.Sym("infinity")), _ => Ex.Sym("undefined") };
        if (value == 0) return Ex.Int(0);
        if (value == Math.Floor(value) && Math.Abs(value) < 1e15) return Ex.Int((long)value);
        if (Math.Abs(value) < 1e15 && Math.Abs(value) >= 1e-27
            && decimal.TryParse(value.ToString("G15", CultureInfo.InvariantCulture), NumberStyles.Float, CultureInfo.InvariantCulture, out var d) && d != 0)
            return d < 0 ? new UnaryExpression("-", LiteralExpression.Decimal(-d)) : LiteralExpression.Decimal(d);
        return Ex.Literal(value);
    }

    private static ExpressionNode ComplexNum(Complex z)
    {
        var small = 1e-12 * Math.Max(1, z.Magnitude);
        var re = Math.Abs(z.Real) <= small ? 0 : z.Real;
        var im = Math.Abs(z.Imaginary) <= small ? 0 : z.Imaginary;
        if (im == 0) return Num(re);
        ExpressionNode unit = Math.Abs(im) == 1 ? Ex.Sym("i") : new BinaryExpression("*", Num(Math.Abs(im)), Ex.Sym("i"));
        if (re == 0) return im < 0 ? new UnaryExpression("-", unit) : unit;
        return new BinaryExpression(im < 0 ? "-" : "+", Num(re), unit);
    }

    private static ExpressionNode MatrixNode(DenseMatrix m)
    {
        var entries = new ExpressionNode[m.Rows * m.Columns];
        for (var i = 0; i < m.Rows; i++)
            for (var j = 0; j < m.Columns; j++)
                entries[i * m.Columns + j] = Num(m[i, j]);
        return new MatrixExpression(m.Rows, m.Columns, entries);
    }

    private static ExpressionNode MatrixNode(ComplexDenseMatrix m)
    {
        var entries = new ExpressionNode[m.Rows * m.Columns];
        for (var i = 0; i < m.Rows; i++)
            for (var j = 0; j < m.Columns; j++)
                entries[i * m.Columns + j] = ComplexNum(m[i, j]);
        return new MatrixExpression(m.Rows, m.Columns, entries);
    }

    private static ExpressionNode MatrixNode(ExactMatrix m) =>
        new MatrixExpression(m.Rows, m.Columns, [.. m.ToArrays().SelectMany(static r => r.Select(static v => Ex.Rat(v)))]);

    // ---- matrix equations ----------------------------------------------------------------------------------------------------------------

    private static SymbolicResult Linear(ImmutableArray<ExpressionNode> args, MatrixEquationKind kind, string operation)
        => Matrices(args, args.Length, operation, (exact, dense) =>
        {
            var notes = new List<string>();
            if (exact is not null)
            {
                var exactResult = kind switch
                {
                    MatrixEquationKind.Sylvester => MatrixEquations.SylvesterExact(exact[0], exact[1], exact[2]),
                    MatrixEquationKind.ContinuousLyapunov => MatrixEquations.ContinuousLyapunovExact(exact[0], exact[1]),
                    _ => MatrixEquations.DiscreteSteinExact(exact[0], exact[1]),
                };
                if (exactResult.Status != ApproximationStatus.ResourceLimited) return Answer(exactResult, operation, notes);
                notes.Add($"The exact route stopped at its size limit ({exactResult.Message}); the equation was solved in floating point instead.");
            }
            var result = kind switch
            {
                MatrixEquationKind.Sylvester => MatrixEquations.Sylvester(dense[0], dense[1], dense[2]),
                MatrixEquationKind.ContinuousLyapunov => MatrixEquations.ContinuousLyapunov(dense[0], dense[1]),
                _ => MatrixEquations.DiscreteStein(dense[0], dense[1]),
            };
            return Answer(result, operation, notes);
        });

    private static SymbolicResult Riccati(ImmutableArray<ExpressionNode> args, bool discrete)
    {
        var operation = discrete ? DareOperation : CareOperation;
        return Matrices(args, 4, operation, (_, dense) =>
            Answer(discrete ? MatrixEquations.DiscreteRiccati(dense[0], dense[1], dense[2], dense[3]) : MatrixEquations.ContinuousRiccati(dense[0], dense[1], dense[2], dense[3]), operation, []));
    }

    private static SymbolicResult Answer(MatrixEquationResult result, string operation, List<string> notes)
    {
        notes.Insert(0, $"Method: {result.Method}.");
        notes.AddRange(result.Evidence);
        notes.AddRange(result.Caveats);
        if (result.IsRefused)
        {
            if (result.WitnessEigenvalue is { } witness) notes.Add($"Witness eigenvalue: {ComplexText(witness)}.");
            if (result.WitnessPolynomial is { } polynomial) notes.Add($"Common factor of the characteristic polynomials: {polynomial}.");
            return SymbolicResult.Failed(result.Message, operation) with { Notes = notes };
        }
        ExpressionNode answer;
        if (result.ExactSolution is { } exact)
        {
            answer = MatrixNode(exact);
            notes.Add("The solution was substituted back into the equation in exact arithmetic and the residual is zero.");
        }
        else
        {
            answer = result.Solution is { } real ? MatrixNode(real) : MatrixNode(result.ComplexSolution!);
            notes.Add($"Relative residual {G(result.RelativeResidual)}, recomputed from the returned X.");
            if (double.IsFinite(result.Separation)) notes.Add($"Separation {G(result.Separation)}, {result.SeparationLabel}. A small separation means X is sensitive to the data.");
            if (double.IsFinite(result.SchurReconstruction)) notes.Add($"Schur form: relative reconstruction error {G(result.SchurReconstruction)}, loss of unitarity {G(result.SchurUnitarity)}.");
        }
        if (!result.ClosedLoopEigenvalues.IsDefaultOrEmpty)
            notes.Add($"Closed-loop eigenvalues: {string.Join(", ", result.ClosedLoopEigenvalues.Select(ComplexText))}.");
        if (!string.IsNullOrWhiteSpace(result.Message)) notes.Add(result.Message);
        return ApproximationOperations.Report(operation, answer, result.Status, notes);
    }

    // ---- perturbation theory -------------------------------------------------------------------------------------------------------------

    private static SymbolicResult EigenConditions(ExpressionNode node)
        => Matrices([node], 1, EigenConditionOperation, (_, dense) =>
        {
            var report = Perturbation.EigenvalueConditions(dense[0]);
            if (report.IsRefused) return SymbolicResult.Failed(report.Message, EigenConditionOperation);
            var notes = new List<string> { $"Bound type: {report.BoundType}." };
            notes.AddRange(report.Conditions.Select(static c => $"λ = {ComplexText(c.Eigenvalue)}: κ = {G(c.Condition)}. {c.Description}"));
            notes.AddRange(
            [
                report.Diagonalizable
                    ? $"κ₂(V) = {G(report.EigenvectorCondition)} for the eigenvector matrix with unit columns."
                    : "The matrix is defective, or numerically indistinguishable from a defective one, so it has no well-conditioned eigenvector basis.",
                $"Schur form residual {G(report.Residual)}.",
                "A condition number shown as infinity belongs to a defective eigenvalue; undefined belongs to a repeated eigenvalue whose single members have no condition number.",
            ]);
            if (!string.IsNullOrWhiteSpace(report.Message)) notes.Add(report.Message);
            return ApproximationOperations.Report(EigenConditionOperation, Ex.Fn("vector", report.Conditions.Select(static c => Num(c.Condition)).ToArray()), report.Status, notes);
        });

    private static SymbolicResult Weyl(ImmutableArray<ExpressionNode> args)
        => Matrices(args, 2, WeylOperation, (_, dense) =>
        {
            var bound = Perturbation.Weyl(dense[0], dense[1]);
            if (bound.IsRefused || bound.Bound is not { } value) return SymbolicResult.Failed(bound.Message, WeylOperation);
            var notes = new List<string>
            {
                $"Bound type: {bound.BoundType}. Every eigenvalue of A + E, in ascending order, is within ‖E‖₂ of the eigenvalue of A in the same position.",
                $"Eigenvalues of A: {string.Join(", ", bound.Eigenvalues.Select(G))}.",
                $"Eigenvalues of A + E: {string.Join(", ", bound.PerturbedEigenvalues.Select(G))}.",
            };
            if (bound.ObservedMaximumChange is { } observed) notes.Add($"Largest change observed: {G(observed)}, within the bound {G(value)}.");
            notes.Add($"Eigendecomposition residual {G(bound.Residual)}.");
            if (!string.IsNullOrWhiteSpace(bound.Message)) notes.Add(bound.Message);
            return ApproximationOperations.Report(WeylOperation, Num(value), bound.Status, notes);
        });

    private static SymbolicResult BauerFike(ImmutableArray<ExpressionNode> args)
        => Matrices(args, 2, BauerFikeOperation, (_, dense) =>
        {
            var bound = Perturbation.BauerFike(dense[0], dense[1]);
            if (bound.IsRefused || bound.Bound is not { } value) return SymbolicResult.Failed(bound.Message, BauerFikeOperation);
            var notes = new List<string>
            {
                $"Bound type: {bound.BoundType}. Every eigenvalue of A + E lies within κ₂(V)‖E‖₂ of some eigenvalue of A.",
                $"κ₂(V) = {G(bound.EigenvectorCondition)} with unit eigenvector columns, ‖E‖₂ = {G(bound.PerturbationNorm)}.",
                $"Eigenvalues of A: {string.Join(", ", bound.Eigenvalues.Select(ComplexText))}.",
            };
            if (bound.ObservedMaximumDistance is { } observed) notes.Add($"Largest distance observed from an eigenvalue of A + E to the nearest eigenvalue of A: {G(observed)}.");
            notes.Add($"Residual {G(bound.Residual)}.");
            if (!string.IsNullOrWhiteSpace(bound.Message)) notes.Add(bound.Message);
            return ApproximationOperations.Report(BauerFikeOperation, Num(value), bound.Status, notes);
        });

    private static SymbolicResult DavisKahan(ImmutableArray<ExpressionNode> args)
    {
        if (!NumericalOperations.TryConstant(args[2], out var kValue) || kValue != Math.Floor(kValue) || kValue < 1 || kValue > int.MaxValue)
            return SymbolicResult.Failed("The third argument k is the number of lowest eigenvalues whose subspace is compared, a positive integer.", DavisKahanOperation);
        return Matrices(args, 2, DavisKahanOperation, (_, dense) =>
        {
            var bound = Perturbation.DavisKahan(dense[0], dense[1], (int)kValue);
            if (bound.IsRefused || bound.Bound is not { } value) return SymbolicResult.Failed(bound.Message, DavisKahanOperation);
            var notes = new List<string>
            {
                $"Bound type: {bound.BoundType}. The answer is ‖E‖_F / δ, a bound on ‖sin Θ‖_F between the subspaces of the {bound.Dimension} lowest eigenvalues of A and of A + E.",
                $"Gap δ = {G(bound.Gap)} (eigenvalue {bound.Dimension + 1} of A + E minus eigenvalue {bound.Dimension} of A); the gap of A alone is {G(bound.OriginalGap)}.",
            };
            if (bound.ResidualBound is { } sharper) notes.Add($"Sharper residual form ‖E Vₖ‖_F / δ = {G(sharper)}.");
            if (bound.YuWangSamworthBound is { } yws) notes.Add($"Yu–Wang–Samworth form, from the eigenvalues of A alone: {G(yws)}.");
            notes.Add($"Observed ‖sin Θ‖_F = {G(bound.ObservedSinTheta)}.");
            if (!string.IsNullOrWhiteSpace(bound.Message)) notes.Add(bound.Message);
            return ApproximationOperations.Report(DavisKahanOperation, Num(value), bound.Status, notes);
        });
    }

    private static SymbolicResult LinearSensitivity(ImmutableArray<ExpressionNode> args)
    {
        if (!TryVector(args[1], out var b))
            return SymbolicResult.Failed("The second argument b must be a vector of real constants.", LinearSensitivityOperation);
        return Matrices(args, 1, LinearSensitivityOperation, (_, dense) =>
        {
            var a = dense[0];
            if (!a.IsSquare || a.Rows != b.Length) return SymbolicResult.Failed("A must be square with as many rows as b has entries.", LinearSensitivityOperation);
            var solved = a.Solve(b);
            if (!solved.IsOk) return SymbolicResult.Failed(solved.Diagnostic ?? "A x = b could not be solved.", LinearSensitivityOperation);
            var s = Perturbation.LinearSystem(a, b, solved.Value!);
            if (s.IsRefused) return SymbolicResult.Failed(s.Message, LinearSensitivityOperation);
            var notes = new List<string>
            {
                "The answer is κ∞(A) = ‖A‖∞‖A⁻¹‖∞.",
                $"x̂ = ({string.Join(", ", solved.Value!.Select(G))}), from LU with partial pivoting.",
                $"κ₂(A) = {G(s.SpectralCondition)} from the singular values; Skeel's condition at x̂ is {G(s.SkeelCondition)}.",
                $"Backward errors: normwise η = {G(s.NormwiseBackwardError)}, componentwise ω = {G(s.ComponentwiseBackwardError)} ({s.ZeroOverZeroConvention}).",
                $"First-order forward error estimates (relative, ∞-norm): normwise {G(s.NormwiseForwardEstimate)}, componentwise {G(s.ComponentwiseForwardEstimate)}. These are estimates, not bounds.",
                $"The inverse used for the condition numbers has ‖A X − I‖∞ = {G(s.Residual)}.",
            };
            if (!string.IsNullOrWhiteSpace(s.Message)) notes.Add(s.Message);
            return ApproximationOperations.Report(LinearSensitivityOperation, Num(s.NormwiseCondition), s.Status, notes);
        });
    }

    private static SymbolicResult SigmaMin(ImmutableArray<ExpressionNode> args)
    {
        if (!NumericalOperations.TryConstant(args[1], out var x) || !NumericalOperations.TryConstant(args[2], out var y) || !double.IsFinite(x) || !double.IsFinite(y))
            return SymbolicResult.Failed("The point z = x + y i is given by two real constants x and y.", SigmaMinOperation);
        return Matrices(args, 1, SigmaMinOperation, (_, dense) =>
        {
            var resolvent = Perturbation.Resolvent(dense[0]);
            if (resolvent.IsRefused) return SymbolicResult.Failed(resolvent.Message, SigmaMinOperation);
            var z = new Complex(x, y);
            var value = resolvent.SmallestSingularValue(z);
            var status = value.Converged ? resolvent.Status : ApproximationStatuses.Weakest(resolvent.Status, ApproximationStatus.Unverified);
            var notes = new List<string>
            {
                $"σ_min(zI − A) at z = {ComplexText(z)}: the smallest ‖E‖₂ for which z is an eigenvalue of A + E. Its reciprocal is ‖(zI − A)⁻¹‖₂.",
                $"Method: {value.Method}{(value.Iterations > 0 ? $", {value.Iterations} iterations" : "")}, from the complex Schur form (residual {G(resolvent.Residual)}).",
                value.Converged ? "The iteration converged." : "The iteration did not converge, so the value is unverified.",
            };
            if (value.Method == "inverse-lanczos") notes.Add($"Start vector: {Perturbation.StartVectorDescription}");
            return ApproximationOperations.Report(SigmaMinOperation, Num(value.Value), status, notes);
        });
    }

    private static SymbolicResult PseudoAbscissa(ImmutableArray<ExpressionNode> args)
    {
        if (!NumericalOperations.TryConstant(args[1], out var epsilon) || !double.IsFinite(epsilon) || epsilon <= 0)
            return SymbolicResult.Failed("The level ε must be a positive real constant.", PseudoAbscissaOperation);
        return Matrices(args, 1, PseudoAbscissaOperation, (_, dense) =>
        {
            var a = dense[0];
            if (!a.IsSquare || a.Rows == 0) return SymbolicResult.Failed("The pseudospectrum needs a nonempty square matrix.", PseudoAbscissaOperation);
            // Λ_ε(A) lies in the disc |z| ≤ ‖A‖₂ + ε, and ‖A‖_F ≥ ‖A‖₂, so this square contains the whole set.
            var radius = a.FrobeniusNorm() + epsilon;
            var grid = new PseudospectrumGrid(-radius, radius, AbscissaGridSide, -radius, radius, AbscissaGridSide);
            var result = Perturbation.Pseudospectrum(a, grid, [epsilon]);
            if (result.IsRefused) return SymbolicResult.Failed(result.Message, PseudoAbscissaOperation);
            var level = result.LevelData[0];
            var spacing = 2 * radius / (AbscissaGridSide - 1);
            var spectralAbscissa = result.Eigenvalues.Max(static z => z.Real);
            var notes = new List<string>
            {
                $"Bound type: {result.BoundType}. σ_min(zI − A) was sampled on a {AbscissaGridSide} × {AbscissaGridSide} grid over the square |Re z|, |Im z| ≤ {G(radius)}, which contains the whole ε-pseudospectrum because ‖A‖₂ ≤ ‖A‖_F.",
                $"Grid spacing {G(spacing)}: the true abscissa can exceed the answer by up to about one spacing, and a component of the set narrower than the spacing can be missed.",
                $"Spectral abscissa (largest real part of an eigenvalue): {G(spectralAbscissa)}.",
                $"{level.PointsInside} grid points have σ_min ≤ ε.",
                result.SamplingNote,
            };
            if (result.KreissEstimate is { } kreiss) notes.Add($"Kreiss constant estimate on the grid, max over Re z > 0 of Re z / σ_min(zI − A): {G(kreiss)}{(result.KreissAtGridEdge ? ", reached at the edge of the grid" : "")}.");
            if (!string.IsNullOrWhiteSpace(result.Message)) notes.Add(result.Message);
            if (level.AbscissaEstimate is not { } abscissa)
            {
                notes.Insert(0, "No grid point lies in the ε-pseudospectrum, so the grid is too coarse for this ε; the answer is the spectral abscissa, which the pseudospectral abscissa always exceeds.");
                return ApproximationOperations.Report(PseudoAbscissaOperation, Num(spectralAbscissa), ApproximationStatuses.Weakest(result.Status, ApproximationStatus.Unverified), notes);
            }
            return ApproximationOperations.Report(PseudoAbscissaOperation, Num(Math.Max(abscissa, spectralAbscissa)), result.Status, notes);
        });
    }

    // ---- matrix functions ----------------------------------------------------------------------------------------------------------------

    private const string FunctionNames = "exp, log, sqrt, sin, cos, sinh, cosh or sign";

    /// <summary>Reads the function name at the given argument position: a bare name such as <c>sin</c>, or the same name written as a call with no arguments.</summary>
    private static SymbolicResult Named(ImmutableArray<ExpressionNode> args, int position, string operation, Func<MatrixFunction, SymbolicResult> body)
    {
        var name = args[position] switch
        {
            SymbolExpression symbol => symbol.Name,
            FunctionExpression { Arguments.Length: 0 } call => call.Name,
            _ => null,
        };
        if (name is null || !MatrixFunction.TryParse(name.ToLowerInvariant(), out var function))
            return SymbolicResult.Failed($"The function must be one of {FunctionNames}.", operation);
        return body(function);
    }

    private static void Describe(List<string> notes, string method, IEnumerable<string> evidence, IEnumerable<string> caveats, Complex? witness)
    {
        notes.Insert(0, $"Method: {method}.");
        notes.AddRange(evidence);
        notes.AddRange(caveats);
        if (witness is { } w) notes.Add($"Witness eigenvalue: {ComplexText(w)}.");
    }

    private static ExpressionNode FunctionValue(DenseMatrix? real, ComplexDenseMatrix? complex) => real is not null ? MatrixNode(real) : MatrixNode(complex!);

    private static SymbolicResult Function(ImmutableArray<ExpressionNode> args, MatrixFunction function, string operation)
        => Matrices(args, 1, operation, (_, dense) =>
        {
            var result = MatrixFunctions.Evaluate(dense[0], function);
            var notes = new List<string>();
            Describe(notes, result.Method, result.Evidence, result.Caveats, result.WitnessEigenvalue);
            if (result.IsRefused) return SymbolicResult.Failed(result.Message, operation) with { Notes = notes };
            if (double.IsFinite(result.RelativeResidual)) notes.Add($"{result.ResidualLabel}: {G(result.RelativeResidual)}, recomputed from A.");
            if (double.IsFinite(result.CommutationResidual)) notes.Add($"Commutation ‖F A − A F‖ / (‖F‖ ‖A‖): {G(result.CommutationResidual)}; a primary matrix function commutes with A.");
            if (double.IsFinite(result.SchurReconstruction)) notes.Add($"Schur form: relative reconstruction error {G(result.SchurReconstruction)}, loss of unitarity {G(result.SchurUnitarity)}.");
            if (result.Blocking is { } blocking && !blocking.BlockSizes.IsDefaultOrEmpty)
                notes.Add($"Eigenvalues closer than {G(blocking.Delta)} were grouped into blocks of size {string.Join(", ", blocking.BlockSizes)}{(blocking.Swaps > 0 ? $" after {blocking.Swaps} swaps (reordering error {G(blocking.ReorderError)})" : "")}.");
            if (result.Iterations > 0) notes.Add($"Iterations: {result.Iterations}.");
            if (result.Value is null && result.ComplexValue is not null) notes.Add("The value has a non-negligible imaginary part, so it is given as a complex matrix.");
            if (!string.IsNullOrWhiteSpace(result.Message)) notes.Add(result.Message);
            return ApproximationOperations.Report(operation, FunctionValue(result.Value, result.ComplexValue), result.Status, notes);
        });

    private static SymbolicResult RealPower(ImmutableArray<ExpressionNode> args)
    {
        if (!NumericalOperations.TryConstant(args[1], out var p) || !double.IsFinite(p))
            return SymbolicResult.Failed("The exponent p must be a real constant.", RealPowerOperation);
        return Function(args, MatrixFunction.RealPower(p), RealPowerOperation);
    }

    private static SymbolicResult Frechet(ImmutableArray<ExpressionNode> args, MatrixFunction function)
        => Matrices(args, 2, FrechetOperation, (_, dense) =>
        {
            var result = MatrixFunctions.FrechetDerivative(dense[0], dense[1], function);
            var notes = new List<string>();
            Describe(notes, result.Method, [], result.Caveats, result.WitnessEigenvalue);
            if (result.IsRefused) return SymbolicResult.Failed(result.Message, FrechetOperation) with { Notes = notes };
            if (double.IsFinite(result.DiagonalBlockAgreement)) notes.Add($"The two diagonal blocks of f([[A, tE], [0, A]]) both equal f(A) to a relative difference of {G(result.DiagonalBlockAgreement)}.");
            if (double.IsFinite(result.DirectionScale)) notes.Add($"E was scaled by t = {G(result.DirectionScale)} inside the block matrix so that ‖tE‖ = ‖A‖, and the result divided by t.");
            if (double.IsFinite(result.SchurReconstruction)) notes.Add($"Schur form of A: relative reconstruction error {G(result.SchurReconstruction)}.");
            if (!string.IsNullOrWhiteSpace(result.Message)) notes.Add(result.Message);
            return ApproximationOperations.Report(FrechetOperation, FunctionValue(result.Value, result.ComplexValue), result.Status, notes);
        });

    private static SymbolicResult FunctionCondition(ImmutableArray<ExpressionNode> args, MatrixFunction function)
        => Matrices(args, 1, FunctionConditionOperation, (_, dense) =>
        {
            var result = MatrixFunctions.ConditionNumber(dense[0], function);
            var notes = new List<string>();
            Describe(notes, result.Method, [], result.Caveats, result.WitnessEigenvalue);
            if (result.IsRefused) return SymbolicResult.Failed(result.Message, FunctionConditionOperation) with { Notes = notes };
            notes.Add($"‖L_f(A)‖ ≈ {G(result.FrechetNorm)} after {result.Iterations} steps, {result.Label}. {(result.Converged ? "The iteration settled." : "The iteration did not settle, so the value is unverified.")}");
            notes.Add($"‖A‖_F = {G(result.MatrixNorm)}, ‖f(A)‖_F = {G(result.FunctionNorm)}.");
            if (double.IsFinite(result.ExactCondition))
                notes.Add($"Cross-check from the singular values of the n² × n² Kronecker form: κ = {G12(result.ExactCondition)} (estimate {G12(result.Condition)}).");
            if (!string.IsNullOrWhiteSpace(result.Message)) notes.Add(result.Message);
            return ApproximationOperations.Report(FunctionConditionOperation, Num(result.Condition), result.Status, notes);
        });
}
