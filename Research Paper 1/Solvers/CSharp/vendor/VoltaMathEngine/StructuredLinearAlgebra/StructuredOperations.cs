using System.Collections.Immutable;
using System.Globalization;
using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.StructuredLinearAlgebra;

/// <summary>
/// Calculator calls for ill-posed problems, structured matrices, variational eigenvalue bounds, convergence theorems and radial basis functions:
/// tikhonov, tsvd and picard (regularization with a parameter rule), toeplitzmul, hankelmul, toeplitzsolve, toeplitzchol, circeig, circsolve,
/// circinv and disprank (fast structured algorithms), rayleighbound, interlace and katotemple (eigenvalue bounds for symmetric matrices), interchange, fatou and fubini (when a
/// limit and an integral, or two integrals, may be exchanged) and rbfinterp (radial basis function interpolation). Every value is computed in
/// floating point; none is certified.
/// </summary>
internal static class StructuredOperations
{
    internal const string TikhonovName = "tikhonov-regularization";
    internal const string TruncatedName = "truncated-svd";
    internal const string PicardName = "discrete-picard";
    internal const string ToeplitzMultiplyName = "toeplitz-product";
    internal const string HankelMultiplyName = "hankel-product";
    internal const string ToeplitzSolveName = "toeplitz-solve";
    internal const string CirculantEigenName = "circulant-eigenvalues";
    internal const string CirculantSolveName = "circulant-solve";
    internal const string CirculantInverseName = "circulant-inverse";
    internal const string ToeplitzCholeskyName = "toeplitz-cholesky";
    internal const string DisplacementName = "displacement-rank";
    internal const string RayleighName = "rayleigh-ritz-bound";
    internal const string InterlaceName = "cauchy-interlacing";
    internal const string KatoTempleName = "kato-temple-bound";
    internal const string InterchangeName = "limit-integral-interchange";
    internal const string FatouName = "fatou-lemma";
    internal const string FubiniName = "fubini-tonelli";
    internal const string RadialName = "radial-basis-interpolation";

    /// <summary>The largest discretization of an integral operator accepted by the kernel form of tikhonov.</summary>
    internal const int MaximumKernelPoints = 256;

    internal static ImmutableArray<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> All =>
    [
        (TikhonovName, "Tikhonov regularization of Ax ≈ b with λ given or chosen by the discrepancy principle, GCV or the L-curve: tikhonov(A, b, λ), tikhonov(A, b, discrepancy, δ), tikhonov(A, b, discrepancy, η, relative) with δ = η‖b‖, tikhonov(A, b, gcv[, δ]), tikhonov(A, b, lcurve[, δ]) (with δ the heuristic is checked against the discrepancy principle), or for ∫K(s,t)x(t)dt = g(s) on n midpoints: tikhonov(K, s, t, g, a, b, n, rule[, δ])", (e, _) => Guard(e, TikhonovName, "tikhonov", 3, 10, Tikhonov)),
        (TruncatedName, "The truncated SVD solution of Ax ≈ b from the k largest singular values, or with k chosen by the discrepancy principle: tsvd(A, b, k) or tsvd(A, b, discrepancy, δ)", (e, _) => Guard(e, TruncatedName, "tsvd", 3, 4, Truncated)),
        (PicardName, "The discrete Picard ratios |uⱼᵀb|/σⱼ of Ax ≈ b and where the data reach the noise level: picard(A, b)", (e, _) => Guard(e, PicardName, "picard", 2, 2, Picard)),
        (ToeplitzMultiplyName, "The product Tx for the Toeplitz matrix with a given first column and first row, or given entrywise and checked to be Toeplitz, by FFT in O(n log n): toeplitzmul(vector(col), vector(row), vector(x)) or toeplitzmul(T, vector(x))", (e, _) => Guard(e, ToeplitzMultiplyName, "toeplitzmul", 2, 3, ToeplitzMultiply)),
        (HankelMultiplyName, "The product Hx for the Hankel matrix with a given first column and last row, by FFT: hankelmul(vector(col), vector(lastrow), vector(x))", (e, _) => Guard(e, HankelMultiplyName, "hankelmul", 3, 3, HankelMultiply)),
        (ToeplitzSolveName, "Solves Tx = b for a symmetric or Hermitian positive definite Toeplitz matrix given by its first column, or entrywise, by the Levinson recursion: toeplitzsolve(vector(t), vector(b)) or toeplitzsolve(T, vector(b))", (e, _) => Guard(e, ToeplitzSolveName, "toeplitzsolve", 2, 2, ToeplitzSolve)),
        (ToeplitzCholeskyName, "The Cholesky factor L with T = LLᵀ of a symmetric positive definite Toeplitz matrix, by the generalized Schur algorithm in O(n²): toeplitzchol(vector(t)) or toeplitzchol(T)", (e, _) => Guard(e, ToeplitzCholeskyName, "toeplitzchol", 1, 1, ToeplitzCholesky)),
        (CirculantEigenName, "The eigenvalues of the circulant matrix with first column c, which are the DFT of c: circeig(vector(c)), circeig(vector(r), row) for the circulant with first row r, or circeig(C)", (e, _) => Guard(e, CirculantEigenName, "circeig", 1, 2, CirculantEigen)),
        (CirculantSolveName, "Solves Cx = b for the circulant with first column c by FFT, with the consistency check when C is singular: circsolve(vector(c), vector(b)), circsolve(vector(r), vector(b), row) or circsolve(C, vector(b))", (e, _) => Guard(e, CirculantSolveName, "circsolve", 2, 3, CirculantSolve)),
        (CirculantInverseName, "The first column of the inverse of the circulant with first column c, which is circulant with eigenvalues 1/ĉ: circinv(vector(c)), circinv(vector(r), row) or circinv(C)", (e, _) => Guard(e, CirculantInverseName, "circinv", 1, 2, CirculantInverse)),
        (DisplacementName, "The displacement rank of A, the rank of A − ZAZᵀ with Z the down-shift (at most 2 for Toeplitz): disprank(A)", (e, _) => Guard(e, DisplacementName, "disprank", 1, 1, Displacement)),
        (RayleighName, "Rayleigh–Ritz upper bounds for the smallest eigenvalues of a symmetric or Hermitian A from the column span of Q: rayleighbound(A, Q)", (e, _) => Guard(e, RayleighName, "rayleighbound", 2, 2, Rayleigh)),
        (InterlaceName, "The eigenvalues of a principal submatrix of a symmetric or Hermitian A and the Cauchy interlacing check: interlace(A) deletes the last row and column, interlace(A, vector(i, j, …)) deletes rows and columns i, j, …", (e, _) => Guard(e, InterlaceName, "interlace", 1, 2, Interlace)),
        (KatoTempleName, "The Rayleigh quotient upper bound for the smallest eigenvalue of a symmetric or Hermitian A, and the Kato–Temple lower bound given a lower bound a for λ₂: katotemple(A, x) or katotemple(A, x, a)", (e, _) => Guard(e, KatoTempleName, "katotemple", 2, 3, KatoTemple)),
        (InterchangeName, "Whether lim ∫ fₙ = ∫ lim fₙ on [a, b] (an end may be inf or -inf), by dominated convergence with g or monotone convergence: interchange(f, n, x, a, b) or interchange(f, n, x, a, b, g); add counting for series", (e, _) => Guard(e, InterchangeName, "interchange", 5, 7, Interchange)),
        (FatouName, "Both sides of Fatou's lemma ∫ lim inf fₙ ≤ lim inf ∫ fₙ for fₙ ≥ 0 on [a, b] (an end may be inf or -inf): fatou(f, n, x, a, b); add counting for series", (e, _) => Guard(e, FatouName, "fatou", 5, 6, Fatou)),
        (FubiniName, "Both iterated integrals of f over [a, b]×[c, d] (an end may be inf or -inf) and whether the Fubini–Tonelli theorem allows the exchange: fubini(f, x, a, b, y, c, d); add counting for sums, once for both variables or once for each", (e, _) => Guard(e, FubiniName, "fubini", 7, 9, Fubini)),
        (RadialName, "Radial basis function interpolation with a Gaussian, inverse multiquadric or multiquadric kernel and its condition number: rbfinterp(vector(nodes), vector(values), kernel, ε, x0) or, for f on n equispaced nodes in [a, b], rbfinterp(f, x, a, b, n, kernel, ε), where ε may be a vector of shape parameters to sweep", (e, _) => Guard(e, RadialName, "rbfinterp", 5, 8, Radial)),
    ];

    private static SymbolicResult Guard(ExpressionNode expression, string operation, string call, int minimum, int maximum, Func<FunctionExpression, SymbolicResult> handler)
    {
        if (expression is not FunctionExpression f || f.Name != call || f.Arguments.Length < minimum || f.Arguments.Length > maximum)
            return SymbolicResult.Failed($"The {operation} operation expects {call} with {(minimum == maximum ? minimum.ToString(CultureInfo.InvariantCulture) : $"{minimum} to {maximum}")} arguments.", operation);
        try { return handler(f); }
        catch (StructuredRefusal stop) { return SymbolicResult.Failed($"{stop.Code}: {stop.Message}", operation); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            return SymbolicResult.Failed($"refused: {ex.Message}", operation);
        }
    }

    private static SymbolicResult Report(string operation, ExpressionNode answer, ApproximationStatus status, IEnumerable<string> notes)
        => ApproximationOperations.Report(operation, answer, status, notes.Where(n => !string.IsNullOrWhiteSpace(n)).Distinct(StringComparer.Ordinal));

    private static string G(double value) => value.ToString("G10", CultureInfo.InvariantCulture);

    private static string G3(double value) => value.ToString("G3", CultureInfo.InvariantCulture);

    // ---- argument reading --------------------------------------------------------------------------------------------------------------------------

    private static string? Word(ExpressionNode node) => node is SymbolExpression { Name: var name } ? name.ToLowerInvariant() : null;

    private static string Variable(ExpressionNode node, string what)
        => node is SymbolExpression { Name: var name } ? name : throw new StructuredRefusal(StructuredCodes.InvalidArgument, $"The {what} must be a variable name.");

    private static double Number(ExpressionNode node, string what)
        => NumericalOperations.TryConstant(node, out var value) && double.IsFinite(value) ? value : throw new StructuredRefusal(StructuredCodes.InvalidArgument, $"The {what} must be a finite number.");

    private static int Count(ExpressionNode node, string what, int minimum, int maximum)
    {
        var value = Number(node, what);
        if (value != Math.Floor(value) || value < minimum || value > maximum)
            throw new StructuredRefusal(StructuredCodes.InvalidArgument, $"The {what} must be a whole number from {minimum} to {maximum}.");
        return (int)value;
    }

    private static double[] Numbers(ExpressionNode node, string what)
    {
        if (node is not FunctionExpression { Name: "vector", Arguments: var items }) throw new StructuredRefusal(StructuredCodes.InvalidArgument, $"The {what} is given as vector(…).");
        if (items.Length > StructuredMatrices.MaximumOrder) throw new StructuredRefusal(StructuredCodes.ResourceLimited, $"At most {StructuredMatrices.MaximumOrder} entries are accepted.");
        var values = new double[items.Length];
        for (var i = 0; i < items.Length; i++)
            if (!NumericalOperations.TryConstant(items[i], out values[i]) || !double.IsFinite(values[i]))
                throw new StructuredRefusal(StructuredCodes.InvalidDomain, $"Entry {i + 1} of the {what} is not a finite number.");
        return values;
    }

    private static DenseMatrix Matrix(ExpressionNode node, string what)
    {
        if (node is not MatrixExpression m) throw new StructuredRefusal(StructuredCodes.InvalidArgument, $"The {what} must be a matrix, written matrix(row(…), …).");
        var data = new double[m.Rows * m.Columns];
        for (var i = 0; i < m.Rows; i++)
            for (var j = 0; j < m.Columns; j++)
                if (!NumericalOperations.TryConstant(m[i, j], out data[i * m.Columns + j]) || !double.IsFinite(data[i * m.Columns + j]))
                    throw new StructuredRefusal(StructuredCodes.InvalidDomain, $"Entry ({i + 1}, {j + 1}) of the {what} is not a finite number.");
        return new DenseMatrix(m.Rows, m.Columns, data);
    }

    /// <summary>A constant that may be complex, such as 1 − 2i: real constants directly, others through the complex evaluator.</summary>
    private static bool TryComplexEntry(ExpressionNode node, out Complex value)
    {
        if (NumericalOperations.TryConstant(node, out var real) && double.IsFinite(real)) { value = real; return true; }
        value = Complex.NaN;
        var compiled = VoltaMathEngine.Graphing.Graph3DFastEvaluator.CompileComplex(node);
        if (compiled is null) return false;
        try { value = compiled([]); }
        catch (Exception ex) when (ex is ArithmeticException or InvalidOperationException) { return false; }
        return double.IsFinite(value.Real) && double.IsFinite(value.Imaginary);
    }

    /// <summary>A matrix that may have complex entries, as its real part and its imaginary part (null when every entry is real).</summary>
    private static (DenseMatrix Real, DenseMatrix? Imaginary) ComplexMatrix(ExpressionNode node, string what)
    {
        if (node is not MatrixExpression m) throw new StructuredRefusal(StructuredCodes.InvalidArgument, $"The {what} must be a matrix, written matrix(row(…), …).");
        var re = new double[m.Rows * m.Columns];
        var im = new double[m.Rows * m.Columns];
        for (var i = 0; i < m.Rows; i++)
            for (var j = 0; j < m.Columns; j++)
            {
                if (!TryComplexEntry(m[i, j], out var z)) throw new StructuredRefusal(StructuredCodes.InvalidDomain, $"Entry ({i + 1}, {j + 1}) of the {what} is not a finite number.");
                re[i * m.Columns + j] = z.Real;
                im[i * m.Columns + j] = z.Imaginary;
            }
        return (new DenseMatrix(m.Rows, m.Columns, re), im.Any(static v => v != 0) ? new DenseMatrix(m.Rows, m.Columns, im) : null);
    }

    private static (double[] Real, double[]? Imaginary) ComplexNumbers(ExpressionNode node, string what)
    {
        if (node is not FunctionExpression { Name: "vector", Arguments: var items }) throw new StructuredRefusal(StructuredCodes.InvalidArgument, $"The {what} is given as vector(…).");
        var re = new double[items.Length];
        var im = new double[items.Length];
        for (var i = 0; i < items.Length; i++)
        {
            if (!TryComplexEntry(items[i], out var z)) throw new StructuredRefusal(StructuredCodes.InvalidDomain, $"Entry {i + 1} of the {what} is not a finite number.");
            (re[i], im[i]) = (z.Real, z.Imaginary);
        }
        return (re, im.Any(static v => v != 0) ? im : null);
    }

    private static ExpressionNode Num(double value)
    {
        if (!double.IsFinite(value)) return value switch { double.PositiveInfinity => Ex.Sym("infinity"), double.NegativeInfinity => new UnaryExpression("-", Ex.Sym("infinity")), _ => Ex.Sym("undefined") };
        if (value == 0) return Ex.Int(0);
        if (value == Math.Floor(value) && Math.Abs(value) < 1e15) return Ex.Int((long)value);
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

    private static ExpressionNode Vector(IEnumerable<double> values) => Ex.Fn("vector", [.. values.Select(Num)]);

    // ---- regularization ----------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult Tikhonov(FunctionExpression call)
    {
        var args = call.Arguments;
        if (args[0] is MatrixExpression)
        {
            if (args.Length > 5) throw new StructuredRefusal(StructuredCodes.InvalidArgument, "The matrix form is tikhonov(A, b, rule), tikhonov(A, b, discrepancy, δ) or tikhonov(A, b, discrepancy, η, relative).");
            var e = Regularization.Expand(Matrix(args[0], "matrix"), Numbers(args[1], "data"));
            return TikhonovAnswer(e, args.Skip(2).ToArray(), "x", []);
        }
        if (args.Length < 8) throw new StructuredRefusal(StructuredCodes.InvalidArgument, "The kernel form is tikhonov(K, s, t, g, a, b, n, rule) or tikhonov(K, s, t, g, a, b, n, discrepancy, δ).");
        var s = Variable(args[1], "second argument");
        var t = Variable(args[2], "third argument");
        if (s == t) throw new StructuredRefusal(StructuredCodes.InvalidArgument, "The two kernel variables must differ.");
        var a = Number(args[4], "lower end");
        var b = Number(args[5], "upper end");
        if (!(a < b)) throw new StructuredRefusal(StructuredCodes.InvalidArgument, "The lower end must be below the upper end.");
        var n = Count(args[6], "number of points", 2, MaximumKernelPoints);
        if (!DoubleFunction.TryCompile2(args[0], s, t, out var kernel)) throw new StructuredRefusal(StructuredCodes.InvalidArgument, $"The kernel could not be evaluated as a function of {s} and {t}.");
        if (!DoubleFunction.TryCompile(args[3], s, out var g, out var diagnostic)) throw new StructuredRefusal(StructuredCodes.InvalidArgument, diagnostic);
        var h = (b - a) / n;
        var points = Enumerable.Range(0, n).Select(i => a + (i + 0.5) * h).ToArray();
        var data = new double[n * n];
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
            {
                data[i * n + j] = h * kernel(points[i], points[j]);
                if (!double.IsFinite(data[i * n + j])) throw new StructuredRefusal(StructuredCodes.InvalidDomain, $"The kernel is not finite at ({G(points[i])}, {G(points[j])}).");
            }
        var rhs = points.Select(g).ToArray();
        if (rhs.Any(v => !double.IsFinite(v))) throw new StructuredRefusal(StructuredCodes.InvalidDomain, "The right-hand side is not finite at every midpoint.");
        var expansion = Regularization.Expand(new DenseMatrix(n, n, data), rhs);
        return TikhonovAnswer(expansion, args.Skip(7).ToArray(), $"the vector x of values x({t}ᵢ)",
            [$"The integral operator was discretized by the midpoint rule on {n} points of [{G(a)}, {G(b)}] with weight {G(h)}; the answer lists x({t}) at the midpoints {t} = {G(points[0])}, {G(points[1])}, …, {G(points[^1])}.",
             "The discretization error of the midpoint rule is O(h²) for a smooth kernel and adds to the regularization error."]);
    }

    internal static SymbolicResult TikhonovAnswer(SingularExpansion e, ExpressionNode[] rule, string unknown, List<string> notes)
    {
        RegularizedSolution solution;
        var status = ApproximationStatus.Numerical;
        var word = rule.Length > 0 ? Word(rule[0]) : null;
        switch (word)
        {
            case "discrepancy":
            {
                if (rule.Length == 1)
                    throw new StructuredRefusal(StructuredCodes.InvalidParameters, "The discrepancy principle needs the noise level δ with ‖b − b_exact‖ ≤ δ: discrepancy, δ, or a relative level discrepancy, η, relative for δ = η‖b‖. Without it, use gcv, which needs no noise level.");
                var delta = NoiseLevel(e, rule, notes);
                solution = Regularization.Discrepancy(e, delta);
                notes.Add($"The discrepancy principle chose λ so that ‖Ax − b‖ = δ = {G(delta)}. Under the noise bound ‖b − b_exact‖ ≤ δ it is a convergent rule: the error tends to zero as δ does.");
                break;
            }
            case "gcv" or "lcurve":
            {
                var heuristic = word == "gcv";
                if (rule.Length > 3) throw new StructuredRefusal(StructuredCodes.InvalidArgument, $"{(heuristic ? "GCV" : "The L-curve")} takes at most the noise level δ (or η, relative) to check it against.");
                solution = heuristic ? Regularization.Gcv(e) : Regularization.LCurve(e);
                if (heuristic)
                    notes.Add("Generalized cross-validation chose λ by minimizing ‖Ax − b‖²/(m − Σfⱼ)², with no noise level. It assumes white noise and can pick a λ that is too small when the noise is correlated or the minimum is flat; it is not a convergent rule in the worst case.");
                else
                {
                    status = ApproximationStatus.Estimate;
                    notes.Add($"{StructuredCodes.Heuristic}: the L-curve corner (greatest curvature of log‖Ax − b‖ against log‖x‖) is a heuristic with no convergence guarantee, and is known to fail for some problems; treat λ as a diagnostic.");
                }
                if (rule.Length > 1)
                {
                    var delta = NoiseLevel(e, rule, notes);
                    var principled = Regularization.Discrepancy(e, delta);
                    var gap = Math.Abs(solution.ResidualNorm - delta) / delta;
                    if (gap > 0.1)
                    {
                        status = ApproximationStatus.Estimate;
                        notes.Add($"{StructuredCodes.RuleDisagreement}: with the noise level δ = {G(delta)} known, the discrepancy principle chooses λ = {G(principled.Parameter)}, but this rule's residual {G(solution.ResidualNorm)} differs from δ by {G3(100 * gap)}%. The discrepancy choice is the convergent one under the noise bound; the two disagree, so this λ is not confirmed.");
                    }
                    else
                        notes.Add($"The residual {G(solution.ResidualNorm)} agrees with the noise level δ = {G(delta)} to within {G3(100 * gap)}% (the discrepancy principle gives λ = {G(principled.Parameter)}), so the two rules agree.");
                }
                break;
            }
            case "rate" or "errorrate" or "error":
                throw new StructuredRefusal(StructuredCodes.Unverified,
                    "An error rate ‖x_λ − x_exact‖ = O(δ^(2ν/(2ν+1))) holds only under a source condition x_exact ∈ range((AᵀA)^ν) with a known ν and bound, which cannot be checked from A and b; no rate is claimed.");
            case "lowrank" or "randomized" or "randomised":
                throw new StructuredRefusal(StructuredCodes.RandomUnavailable,
                    "A randomized low-rank approximation needs a seeded random number provider, and none is registered in this engine; no local generator is substituted. The dense SVD path is used for matrices up to the size limit.");
            case null when rule.Length == 1:
                solution = Regularization.AtParameter(e, Number(rule[0], "regularization parameter λ"), "given λ");
                break;
            default:
                throw new StructuredRefusal(StructuredCodes.InvalidArgument, "The rule is a number λ ≥ 0, discrepancy with δ, gcv or lcurve.");
        }
        if (solution.Parameter > 0 && solution.Parameter < 2.220446049250313e-16 * e.Sigma[0])
            throw new StructuredRefusal(StructuredCodes.ExtremeParameter, $"λ = {G(solution.Parameter)} is below the rounding floor ε·σ₁ = {G3(2.220446049250313e-16 * e.Sigma[0])}, where it no longer regularizes in double precision; it is refused.");
        notes.Insert(0, $"Tikhonov regularization: {unknown} minimizes ‖Ax − b‖² + λ²‖x‖², computed through the SVD with filter factors fⱼ = σⱼ²/(σⱼ² + λ²).");
        notes.Add($"λ = {G(solution.Parameter)} ({solution.Rule}); residual ‖Ax − b‖ = {G(solution.ResidualNorm)}; ‖x‖ = {G(solution.SolutionNorm)}; effective number of parameters Σfⱼ = {G3(solution.EffectiveDegrees)}.");
        notes.Add($"σ₁ = {G3(e.Sigma[0])}, σ_min = {G3(e.Sigma.Where(v => v > 0).DefaultIfEmpty(0).Min())}: the condition number of the unregularized problem is {G3(e.Sigma[0] / e.Sigma.Where(v => v > 0).DefaultIfEmpty(double.NaN).Min())}.");
        return Report(TikhonovName, Vector(solution.Solution), status, notes);
    }

    /// <summary>The noise level from rule[1], either absolute δ or, with the word relative after it, δ = η‖b‖ with the substitution recorded.</summary>
    private static double NoiseLevel(SingularExpansion e, ExpressionNode[] rule, List<string> notes)
    {
        var level = Number(rule[1], "noise level");
        if (rule.Length == 2) return level;
        if (rule.Length != 3 || Word(rule[2]) != "relative")
            throw new StructuredRefusal(StructuredCodes.InvalidArgument, "After the noise level, the only further word is relative, for δ = η‖b‖.");
        if (!(level > 0) || level >= 1)
            throw new StructuredRefusal(StructuredCodes.InvalidParameters, $"A relative noise level η must satisfy 0 < η < 1; it was {G(level)}.");
        var delta = level * e.DataNorm;
        notes.Add($"The relative noise level η = {G(level)} was converted to the absolute level δ = η‖b‖ = {G(level)}·{G(e.DataNorm)} = {G(delta)}.");
        return delta;
    }

    private static SymbolicResult Truncated(FunctionExpression call)
    {
        var e = Regularization.Expand(Matrix(call.Arguments[0], "matrix"), Numbers(call.Arguments[1], "data"));
        var notes = new List<string> { "Truncated SVD: x = Σⱼ≤ₖ (uⱼᵀb/σⱼ) vⱼ, keeping the k largest singular values and discarding the rest." };
        double[] x;
        int k;
        if (Word(call.Arguments[2]) == "discrepancy")
        {
            if (call.Arguments.Length != 4) throw new StructuredRefusal(StructuredCodes.InvalidArgument, "The discrepancy principle needs the noise level: tsvd(A, b, discrepancy, δ).");
            var delta = Number(call.Arguments[3], "noise level δ");
            (x, k, var residual) = Regularization.TruncatedDiscrepancy(e, delta);
            notes.Add($"The discrepancy principle chose k = {k}, the smallest k with ‖Ax − b‖ = {G(residual)} ≤ δ = {G(delta)}.");
        }
        else
        {
            if (call.Arguments.Length != 3) throw new StructuredRefusal(StructuredCodes.InvalidArgument, "tsvd takes k or discrepancy, δ.");
            k = Count(call.Arguments[2], "truncation index k", 0, e.Rank);
            x = Regularization.Truncated(e, k);
            notes.Add($"k = {k} of rank {e.Rank}; residual ‖Ax − b‖ = {G(Regularization.TruncatedResidual(e, k))}.");
        }
        if (k > 0) notes.Add($"The smallest kept singular value is σ_k = {G3(e.Sigma[k - 1])}{(k < e.Rank ? $"; the largest discarded is {G3(e.Sigma[k])}" : "")}.");
        return Report(TruncatedName, Vector(x), ApproximationStatus.Numerical, notes);
    }

    private static SymbolicResult Picard(FunctionExpression call)
    {
        var e = Regularization.Expand(Matrix(call.Arguments[0], "matrix"), Numbers(call.Arguments[1], "data"));
        var (ratios, coefficients, noiseIndex, floored) = Regularization.Picard(e);
        var notes = new List<string>
        {
            "The discrete Picard ratios |uⱼᵀb|/σⱼ, j = 1, 2, …: the data determine the solution along vⱼ only while |uⱼᵀb| decays faster than σⱼ.",
            $"The coefficients |uⱼᵀb| are {string.Join(", ", coefficients.Take(32).Select(G3))}{(coefficients.Length > 32 ? ", …" : "")}; the singular values σⱼ are {string.Join(", ", e.Sigma.Take(Math.Min(32, ratios.Length)).Select(G3))}{(ratios.Length > 32 ? ", …" : "")}.",
        };
        if (floored > 0)
            notes.Add($"{floored} nonzero singular value{(floored == 1 ? " is" : "s are")} at or below the rounding floor ε·σ₁ = {G3(2.220446049250313e-16 * e.Sigma[0])}; {(floored == 1 ? "it is" : "they are")} zero to working precision, so no ratio is listed for {(floored == 1 ? "it" : "them")}.");
        var status = ApproximationStatus.Estimate;
        if (ratios.Length > 0 && noiseIndex == 0)
        {
            status = ApproximationStatus.Unverified;
            notes.Add($"{StructuredCodes.InconclusiveData}: the coefficients |uⱼᵀb| are at the noise level from j = 1 on, so the data determine no component of the solution and the Picard condition can be neither confirmed nor located.");
        }
        else
            notes.Add(noiseIndex < ratios.Length
                ? $"From j = {noiseIndex + 1} the coefficients |uⱼᵀb| stay at the noise level, so the ratios from there on are noise amplified by 1/σⱼ; a regularized solution should keep about {noiseIndex} component{(noiseIndex == 1 ? "" : "s")}."
                : "The coefficients |uⱼᵀb| do not level off at a noise floor over the computed spectrum, so the discrete Picard condition appears to hold.");
        return Report(PicardName, Vector(ratios), status, notes);
    }

    // ---- structured matrices -----------------------------------------------------------------------------------------------------------------------

    /// <summary>The conventions every structured-matrix result records, since the eigenvalue order and the eigenvectors depend on them.</summary>
    internal const string Convention = "Convention: fft(x)ₘ = Σₖ xₖ e^(−2πimk/n). A circulant is given by its first column c (a first row r is read as the column (r₀, r_(n−1), …, r₁)); its eigenvalues are fft(c) in the order m = 0, 1, …, n − 1, with eigenvectors the inverse-DFT columns (e^(2πijm/n))ⱼ. A Toeplitz matrix has entries tᵢ₋ⱼ from its first column (t₀, t₁, …) and first row (t₀, t₋₁, …). Z is the lower shift.";

    /// <summary>Reports a structured-matrix result, always with the convention record; a result without it is not produced.</summary>
    private static SymbolicResult Structured(string operation, ExpressionNode answer, IEnumerable<string> notes)
    {
        var all = notes.Append(Convention).ToList();
        if (!all.Contains(Convention, StringComparer.Ordinal)) throw new InvalidOperationException("A structured-matrix result must carry its convention record.");
        return Report(operation, answer, ApproximationStatus.Numerical, all);
    }

    /// <summary>The defining first column of a circulant: a vector, a vector with the word row after it (a first row), or a matrix checked to be circulant.</summary>
    private static double[] CirculantColumn(FunctionExpression call, int index, int rowFlagIndex)
    {
        var argument = call.Arguments[index];
        var byRow = call.Arguments.Length > rowFlagIndex && (Word(call.Arguments[rowFlagIndex]) == "row"
            ? true : throw new StructuredRefusal(StructuredCodes.InvalidArgument, "The optional last argument is the word row, for a circulant given by its first row."));
        if (argument is MatrixExpression)
        {
            if (byRow) throw new StructuredRefusal(StructuredCodes.InvalidArgument, "A circulant given entrywise needs no row flag.");
            return StructuredMatrices.CirculantOf(Matrix(argument, "matrix"));
        }
        var values = Numbers(argument, byRow ? "first row" : "first column");
        return byRow ? StructuredMatrices.CirculantColumnFromRow(values) : values;
    }

    private static string RowNote(FunctionExpression call, int rowFlagIndex, double[] column)
        => call.Arguments.Length > rowFlagIndex ? $"The circulant was given by its first row; its first column is ({string.Join(", ", column.Select(G))})." : "";

    private static SymbolicResult ToeplitzMultiply(FunctionExpression call)
    {
        double[] col, row, x;
        var entrywise = call.Arguments[0] is MatrixExpression;
        if (entrywise)
        {
            if (call.Arguments.Length != 2) throw new StructuredRefusal(StructuredCodes.InvalidArgument, "A Toeplitz matrix given entrywise is multiplied as toeplitzmul(T, vector(x)).");
            (col, row) = StructuredMatrices.ToeplitzOf(Matrix(call.Arguments[0], "matrix"));
            x = Numbers(call.Arguments[1], "vector");
        }
        else
        {
            if (call.Arguments.Length != 3) throw new StructuredRefusal(StructuredCodes.InvalidArgument, "The sequence form is toeplitzmul(vector(col), vector(row), vector(x)).");
            col = Numbers(call.Arguments[0], "first column");
            row = Numbers(call.Arguments[1], "first row");
            x = Numbers(call.Arguments[2], "vector");
        }
        var y = StructuredMatrices.ToeplitzMultiply(col, row, x);
        return Structured(ToeplitzMultiplyName, Vector(y),
            [entrywise ? "Every diagonal of the matrix was checked to be constant, so it is Toeplitz and is used through its first column and first row." : "",
             $"Tx for the {col.Length}×{row.Length} Toeplitz matrix, by embedding it in a circulant of order {PowerOfTwo(col.Length + row.Length - 1)} and multiplying with the FFT in O(n log n).",
             "The FFT product has a normwise error of order ε·log n·‖T‖‖x‖, so entries much smaller than that carry few correct digits."]);
    }

    private static int PowerOfTwo(int n) { var size = 1; while (size < n) size <<= 1; return size; }

    private static SymbolicResult HankelMultiply(FunctionExpression call)
    {
        var col = Numbers(call.Arguments[0], "first column");
        var last = Numbers(call.Arguments[1], "last row");
        var x = Numbers(call.Arguments[2], "vector");
        var y = StructuredMatrices.HankelMultiply(col, last, x);
        return Structured(HankelMultiplyName, Vector(y),
            [$"Hx for the {col.Length}×{col.Length} Hankel matrix Hᵢⱼ = h_(i+j), computed as T(Jx) with J the reversal and T Toeplitz, by FFT in O(n log n)."]);
    }

    /// <summary>The first column of a symmetric or Hermitian Toeplitz matrix given entrywise, as real and imaginary parts.</summary>
    private static (double[] Real, double[]? Imaginary) HermitianToeplitzColumn(ExpressionNode node)
    {
        var (a, ai) = ComplexMatrix(node, "matrix");
        if (!a.IsSquare) throw new StructuredRefusal(StructuredCodes.InvalidParameters, "The Toeplitz system needs a square matrix.");
        var (col, row) = StructuredMatrices.ToeplitzOf(a);
        double[]? coli = null, rowi = null;
        if (ai is not null) (coli, rowi) = StructuredMatrices.ToeplitzOf(ai);
        var tolerance = StructuredMatrices.StructureTolerance(a) + (ai is null ? 0 : StructuredMatrices.StructureTolerance(ai));
        for (var j = 0; j < col.Length; j++)
            if (Math.Abs(row[j] - col[j]) > tolerance || (coli is not null && Math.Abs(rowi![j] + coli[j]) > tolerance))
                throw new StructuredRefusal(StructuredCodes.WeakStabilityUnknown, $"The matrix is Toeplitz but not {(ai is null ? "symmetric" : "Hermitian")} (entry (1, {j + 1}) is not {(ai is null ? "" : "the conjugate of ")}entry ({j + 1}, 1)). The fast solve is established only for the symmetric and Hermitian positive definite cases, and no fast solver here has known stability for a general Toeplitz matrix, so it is refused; use a dense solver.");
        return (col, coli);
    }

    private static SymbolicResult ToeplitzSolve(FunctionExpression call)
    {
        var entrywise = call.Arguments[0] is MatrixExpression;
        var (t, ti) = entrywise ? HermitianToeplitzColumn(call.Arguments[0]) : ComplexNumbers(call.Arguments[0], "first column");
        var (b, bi) = ComplexNumbers(call.Arguments[1], "right-hand side");
        var checkedNote = entrywise ? "Every diagonal of the matrix was checked to be constant and the matrix to be symmetric (Hermitian when complex), so it is used through its first column." : "";
        if (ti is null && bi is null)
        {
            var x = StructuredMatrices.LevinsonSolve(t, b);
            return Structured(ToeplitzSolveName, Vector(x),
                [checkedNote, $"The symmetric Toeplitz system of order {t.Length} was solved by the Levinson recursion in O(n²); every prediction error was positive, so the matrix is positive definite and the recursion is weakly stable (its error is comparable to Cholesky's on well-conditioned problems)."]);
        }
        var tc = t.Select((v, k) => new Complex(v, ti?[k] ?? 0)).ToArray();
        var bc = b.Select((v, k) => new Complex(v, bi?[k] ?? 0)).ToArray();
        var z = StructuredMatrices.HermitianLevinsonSolve(tc, bc);
        return Structured(ToeplitzSolveName, Ex.Fn("vector", [.. z.Select(ComplexNum)]),
            [checkedNote, $"The Hermitian Toeplitz system of order {t.Length} (Tᵢⱼ = tᵢ₋ⱼ below the diagonal and its conjugate above) was solved by the Levinson recursion in O(n²); every prediction error was positive, so the matrix is Hermitian positive definite, the complex analogue of the symmetric positive definite case. The general complex Toeplitz case is not claimed."]);
    }

    private static SymbolicResult ToeplitzCholesky(FunctionExpression call)
    {
        var entrywise = call.Arguments[0] is MatrixExpression;
        double[] t;
        if (entrywise)
        {
            var (real, imaginary) = HermitianToeplitzColumn(call.Arguments[0]);
            if (imaginary is not null) throw new StructuredRefusal(StructuredCodes.InvalidArgument, "The generalized Schur factorization here is for real symmetric Toeplitz matrices.");
            t = real;
        }
        else t = Numbers(call.Arguments[0], "first column");
        var n = t.Length;
        if (n > MatrixExpression.MaxDimension)
            throw new StructuredRefusal(StructuredCodes.ResourceLimited, $"The factor of order {n} cannot be shown as a matrix; at most order {MatrixExpression.MaxDimension} is shown.");
        var l = StructuredMatrices.SchurCholesky(t);
        return Structured(ToeplitzCholeskyName, new MatrixExpression(n, n, l.Select(Num)),
            [entrywise ? "Every diagonal of the matrix was checked to be constant and the matrix to be symmetric." : "",
             "T − ZTZᵀ = GJGᵀ with J = diag(1, −1) and the two generator columns u = t/√t₀ and v = (0, t₁, …, t_(n−1))/√t₀, so T has displacement rank 2.",
             $"The generalized Schur algorithm applied {n - 1} hyperbolic rotation{(n == 2 ? "" : "s")} to the generator, each with |ρ| < 1, so every leading minor is positive and T is positive definite; L is lower triangular with a positive diagonal and T = LLᵀ, computed in O(n²)."]);
    }

    private static SymbolicResult CirculantEigen(FunctionExpression call)
    {
        var c = CirculantColumn(call, 0, 1);
        var eig = StructuredMatrices.CirculantEigenvalues(c);
        return Structured(CirculantEigenName, Ex.Fn("vector", [.. eig.Select(ComplexNum)]),
            [RowNote(call, 1, c),
             call.Arguments[0] is MatrixExpression ? "Each column of the matrix was checked to be the previous one shifted down cyclically, so it is circulant and is used through its first column." : "",
             "The circulant C with first column c is diagonalized by the inverse DFT: F*CF = diag(ĉ) with F_(jm) = e^(2πijm/n)/√n and ĉₘ = Σⱼ cⱼ e^(−2πijm/n), so its eigenvalues are ĉ₀, ĉ₁, …, in this order. With the forward-DFT columns instead the order is reversed and the identity fails."]);
    }

    private static SymbolicResult CirculantSolve(FunctionExpression call)
    {
        var c = CirculantColumn(call, 0, 2);
        var b = Numbers(call.Arguments[1], "right-hand side");
        var result = StructuredMatrices.CirculantSolve(c, b);
        var notes = new List<string> { RowNote(call, 2, c) };
        if (result.NullModes.Length == 0)
            notes.Add($"Cx = b was solved as x = F⁻¹(Fb / ĉ) by FFT; the condition number of C is max|ĉₘ|/min|ĉₘ| = {G3(result.Condition)}.");
        else
        {
            notes.Add($"C is singular: ĉₘ is zero to working precision for m = {string.Join(", ", result.NullModes)}. The consistency check passed, since |b̂ₘ| ≤ {G3(result.Inconsistency)} there against the tolerance {G3(result.ConsistencyTolerance)}, so Cx = b has solutions.");
            notes.Add($"The answer is the minimum-norm solution, with those Fourier components set to zero; adding any combination of the vectors (e^(2πijm/n))ⱼ for those m gives every other solution. Over the nonzero eigenvalues max|ĉₘ|/min|ĉₘ| = {G3(result.Condition)}.");
        }
        return Structured(CirculantSolveName, Vector(result.Solution), notes);
    }

    private static SymbolicResult CirculantInverse(FunctionExpression call)
    {
        var c = CirculantColumn(call, 0, 1);
        var (column, condition) = StructuredMatrices.CirculantInverse(c);
        return Structured(CirculantInverseName, Vector(column),
            [RowNote(call, 1, c),
             $"C⁻¹ is the circulant with eigenvalues 1/ĉₘ, so its first column is F⁻¹(1/ĉ), computed by FFT in O(n log n); the answer is that first column. The condition number of C is max|ĉₘ|/min|ĉₘ| = {G3(condition)}."]);
    }

    private static SymbolicResult Displacement(FunctionExpression call)
    {
        var (values, rank, tolerance) = StructuredMatrices.DisplacementRank(Matrix(call.Arguments[0], "matrix"));
        return Structured(DisplacementName, Ex.Int(rank),
            [$"The displacement A − ZAZᵀ (Z the lower shift) has numerical rank {rank}: singular values above n·ε·σ₁ = {G3(tolerance)} are counted.",
             $"Its leading singular values are {string.Join(", ", values.Take(4).Select(G3))}.",
             rank <= 2 ? "Every Toeplitz matrix has displacement rank at most 2, so this rank is consistent with Toeplitz-like structure (a low displacement rank alone does not make the matrix Toeplitz)." : "The displacement rank is above 2, so the matrix is not Toeplitz."]);
    }

    // ---- variational eigenvalue bounds -------------------------------------------------------------------------------------------------------------

    private static SymbolicResult Rayleigh(FunctionExpression call)
    {
        var (a, ai) = ComplexMatrix(call.Arguments[0], "matrix");
        var (q, qi) = ComplexMatrix(call.Arguments[1], "subspace basis");
        var bounds = VariationalEigen.RayleighRitz(a, q, ai, qi);
        var notes = new List<string>
        {
            $"Rayleigh–Ritz on the {bounds.RitzValues.Length}-dimensional {(ai is null && qi is null ? "" : "complex ")}column span of Q: by the Courant–Fischer theorem the i-th Ritz value θᵢ is an upper bound for the i-th smallest eigenvalue λᵢ of A.",
            $"Each θᵢ also has an eigenvalue of A within its residual ‖Ayᵢ − θᵢyᵢ‖: {string.Join(", ", bounds.Residuals.Select(G3))}.",
            "The bounds hold in exact arithmetic; computed in floating point they can be off by rounding of order ε‖A‖.",
        };
        return Report(RayleighName, Vector(bounds.RitzValues), ApproximationStatus.Numerical, notes);
    }

    private static SymbolicResult Interlace(FunctionExpression call)
    {
        var (a, ai) = ComplexMatrix(call.Arguments[0], "matrix");
        int[]? removed = null;
        if (call.Arguments.Length == 2)
            removed = Numbers(call.Arguments[1], "deleted indices").Select(v => v == Math.Floor(v) && v >= 1 && v <= a.Rows
                ? (int)v - 1 : throw new StructuredRefusal(StructuredCodes.InvalidArgument, $"The deleted indices must be whole numbers from 1 to {a.Rows}.")).ToArray();
        var result = VariationalEigen.Cauchy(a, ai, removed);
        var kind = ai is null ? "A" : "the Hermitian A";
        if (result.Vacuous)
            return Report(InterlaceName, Vector(result.Full), ApproximationStatus.Numerical,
                [$"Deleting {(result.Removed.Length == 1 ? "the only row and column" : "every row and column")} leaves an empty principal submatrix, so Cauchy's interlacing theorem is vacuous: there is nothing to interlace.",
                 $"The answer lists the eigenvalues of {kind} itself: {string.Join(", ", result.Full.Select(G3))}."]);
        var r = result.Removed.Length;
        var leadingOnly = removed is null;
        var notes = new List<string>
        {
            leadingOnly
                ? $"The answer lists the eigenvalues μ of the leading principal submatrix of order {result.Leading.Length}; Cauchy's interlacing theorem says λᵢ ≤ μᵢ ≤ λᵢ₊₁ for the eigenvalues λ of {kind}."
                : $"The answer lists the eigenvalues μ of the principal submatrix of order {result.Leading.Length} that deletes row{(r == 1 ? "" : "s")} and column{(r == 1 ? "" : "s")} {string.Join(", ", result.Removed.Select(i => i + 1))}; Cauchy's interlacing theorem says λᵢ ≤ μᵢ ≤ λᵢ₊{(r == 1 ? "₁" : SubscriptDigits(r))} for the eigenvalues λ of {kind}.",
            $"Eigenvalues of {kind}: {string.Join(", ", result.Full.Select(G3))}.",
            result.Holds
                ? $"The computed eigenvalues interlace (largest violation {G3(result.LargestViolation)}, within the rounding tolerance {G3(result.Tolerance)})."
                : $"The computed eigenvalues violate interlacing by {G3(result.LargestViolation)}, more than the rounding tolerance {G3(result.Tolerance)}; the eigensolver is inaccurate for this matrix.",
        };
        return Report(InterlaceName, Vector(result.Leading), result.Holds ? ApproximationStatus.Numerical : ApproximationStatus.Unverified, notes);
    }

    private static string SubscriptDigits(int value) => string.Concat(value.ToString(CultureInfo.InvariantCulture).Select(static c => (char)('₀' + (c - '0'))));

    private static SymbolicResult KatoTemple(FunctionExpression call)
    {
        var (a, ai) = ComplexMatrix(call.Arguments[0], "matrix");
        var (x, xi) = ComplexNumbers(call.Arguments[1], "vector");
        double? bound = call.Arguments.Length == 3 ? Number(call.Arguments[2], "lower bound a for λ₂") : null;
        var result = VariationalEigen.Bound(a, x, bound, ai, xi);
        var star = ai is null && xi is null ? "ᵀ" : "*";
        var notes = new List<string> { $"The Rayleigh quotient ρ = x{star}Ax/x{star}x = {G(result.Rho)} is an upper bound for the smallest eigenvalue λ₁; the residual is ε = ‖Ax − ρx‖/‖x‖ = {G(result.Residual)}." };
        if (result.Lower is not { } lower)
        {
            notes.Add($"{StructuredCodes.Conditional}: the lower half of the enclosure needs a number a with ρ < a ≤ λ₂, which was not given, so only the upper bound λ₁ ≤ ρ is returned; give a as the third argument for the Kato–Temple bound ρ − ε²/(a − ρ) ≤ λ₁.");
            return Report(KatoTempleName, Num(result.Upper), ApproximationStatus.Numerical, notes);
        }
        notes.Add($"Kato–Temple: if ρ < a ≤ λ₂ then ρ − ε²/(a − ρ) ≤ λ₁ ≤ ρ, so λ₁ ∈ [{G(lower)}, {G(result.Upper)}].");
        notes.Add($"The gap estimate a = {G(bound!.Value)} was checked against λ₂ = {G(result.SecondEigenvalue!.Value)} from the direct eigensolver, so a ≤ λ₂ holds up to rounding; a smaller a gives a weaker bound.");
        return Report(KatoTempleName, Vector([lower, result.Upper]), ApproximationStatus.Numerical, notes);
    }

    // ---- convergence theorems ----------------------------------------------------------------------------------------------------------------------

    private static (ExpressionNode? Extra, List<string> Measures) Trailing(ImmutableArray<ExpressionNode> args, int fixedCount)
    {
        ExpressionNode? extra = null;
        var measures = new List<string>();
        foreach (var arg in args.Skip(fixedCount))
        {
            if (ConvergenceTheorems.IsMeasureWord(arg, out var word)) measures.Add(word);
            else if (extra is null && measures.Count == 0) extra = arg;
            else throw new StructuredRefusal(StructuredCodes.InvalidArgument, "Too many arguments, or an argument after the measure.");
        }
        foreach (var measure in measures) ConvergenceTheorems.MeasureOf(measure);
        return (extra, measures);
    }

    private static MeasureKind Single(List<string> measures)
        => measures.Count <= 1
            ? ConvergenceTheorems.MeasureOf(measures.FirstOrDefault())
            : throw new StructuredRefusal(StructuredCodes.InvalidArgument, "Give at most one measure.");

    private static SymbolicResult Verdict(string operation, InterchangeVerdict verdict, string first, string second)
    {
        var notes = new List<string> { $"{verdict.Code}: {(verdict.Notes.Count > 0 ? verdict.Notes[0] : "")}" };
        notes.AddRange(verdict.Notes.Skip(1));
        ExpressionNode answer = Ex.Fn("vector", Num(verdict.First), Num(verdict.Second));
        notes.Add($"The answer lists ({first}, {second}); an undetermined side is shown as undefined and a side proved infinite as infinity.");
        return Report(operation, answer, verdict.Status, notes);
    }

    private static SymbolicResult Interchange(FunctionExpression call)
    {
        var args = call.Arguments;
        var n = Variable(args[1], "index variable");
        var x = Variable(args[2], "integration variable");
        if (n == x) throw new StructuredRefusal(StructuredCodes.InvalidArgument, "The index and the integration variable must differ.");
        var (g, measures) = Trailing(args, 5);
        var domain = ConvergenceTheorems.Domain(args[3], args[4], Single(measures));
        var verdict = ConvergenceTheorems.Interchange(args[0], n, x, domain, g);
        var s = domain.Counting ? "Σ" : "∫";
        return Verdict(InterchangeName, verdict, $"lim {s} fₙ", $"{s} lim fₙ");
    }

    private static SymbolicResult Fatou(FunctionExpression call)
    {
        var args = call.Arguments;
        var n = Variable(args[1], "index variable");
        var x = Variable(args[2], "integration variable");
        var (extra, measures) = Trailing(args, 5);
        if (extra is not null) throw new StructuredRefusal(StructuredCodes.InvalidArgument, "fatou takes f, n, x, a, b and optionally the measure.");
        var domain = ConvergenceTheorems.Domain(args[3], args[4], Single(measures));
        var verdict = ConvergenceTheorems.Fatou(args[0], n, x, domain);
        var s = domain.Counting ? "Σ" : "∫";
        return Verdict(FatouName, verdict, $"lim inf {s} fₙ", $"{s} lim inf fₙ");
    }

    private static SymbolicResult Fubini(FunctionExpression call)
    {
        var args = call.Arguments;
        var x = Variable(args[1], "first variable");
        var y = Variable(args[4], "second variable");
        if (x == y) throw new StructuredRefusal(StructuredCodes.InvalidArgument, "The two variables must differ.");
        var (extra, measures) = Trailing(args, 7);
        if (extra is not null || measures.Count > 2)
            throw new StructuredRefusal(StructuredCodes.InvalidArgument, "fubini takes f, x, a, b, y, c, d and optionally one measure for both variables or one for each.");
        var mx = ConvergenceTheorems.MeasureOf(measures.Count > 0 ? measures[0] : null);
        var my = ConvergenceTheorems.MeasureOf(measures.Count > 1 ? measures[1] : measures.Count > 0 ? measures[0] : null);
        var dx = ConvergenceTheorems.Domain(args[2], args[3], mx);
        var dy = ConvergenceTheorems.Domain(args[5], args[6], my);
        var verdict = ConvergenceTheorems.Fubini(args[0], x, dx, y, dy);
        return Verdict(FubiniName, verdict, ConvergenceTheorems.IteratedLabel(x, dx, y, dy), ConvergenceTheorems.IteratedLabel(y, dy, x, dx));
    }

    // ---- radial basis functions --------------------------------------------------------------------------------------------------------------------

    private static double[][] Nodes(ExpressionNode node)
    {
        if (node is not FunctionExpression { Name: "vector", Arguments: var items } || items.Length == 0)
            throw new StructuredRefusal(StructuredCodes.InvalidArgument, "The nodes are given as vector(x1, x2, …) or, in several dimensions, vector(vector(x1, y1), …).");
        return items.Select((item, i) => item is FunctionExpression { Name: "vector" } ? Numbers(item, $"node {i + 1}") : [Number(item, $"node {i + 1}")]).ToArray();
    }

    private static RadialKernel Kernel(ExpressionNode node)
        => RadialBasis.KernelNamed(Word(node)) ?? throw new StructuredRefusal(StructuredCodes.InvalidArgument, "The kernel is gaussian, imq (inverse multiquadric) or mq (multiquadric).");

    /// <summary>The optional last argument asks for a polynomial term of the given degree added to the expansion, which is not implemented.</summary>
    private static void RefuseAugmentation(ExpressionNode degreeNode, RadialKernel kernel)
    {
        var degree = Count(degreeNode, "augmentation degree", 0, 64);
        throw new StructuredRefusal(StructuredCodes.UnsupportedAugmentation, kernel == RadialKernel.Multiquadric
            ? $"Adding a polynomial of degree {degree} to the multiquadric expansion, with the side conditions that make the augmented system square, is not implemented. Without it the multiquadric matrix is still nonsingular for distinct nodes (Micchelli's theorem), so omit the last argument to interpolate without augmentation."
            : $"Adding a polynomial of degree {degree} to the {RadialBasis.Describe(kernel)} expansion is not implemented; the kernel is positive definite, so the interpolant without augmentation exists and is unique. Omit the last argument.");
    }

    private static string Coefficients(double[] c)
    {
        const int shown = 12;
        var list = string.Join(", ", c.Take(shown).Select(G));
        return c.Length <= shown ? $"The coefficients are c = ({list})." : $"The first {shown} of the {c.Length} coefficients are c = ({list}, …).";
    }

    private static string? NearDuplicateNote(RadialInterpolant s) => s.NearDuplicate
        ? $"Nodes {s.Closest.First} and {s.Closest.Second} are only {G3(s.Closest.Distance)} apart, {G3(s.Closest.Distance / s.Diameter)} of the spread of the nodes: near-duplicate nodes make Φ nearly singular whatever ε is, which is why cond(Φ) is large."
        : null;

    private static SymbolicResult Radial(FunctionExpression call)
    {
        var args = call.Arguments;
        if (args[0] is FunctionExpression { Name: "vector" })
        {
            if (args.Length is not (5 or 6)) throw new StructuredRefusal(StructuredCodes.InvalidArgument, "The data form is rbfinterp(vector(nodes), vector(values), kernel, ε, x0).");
            var nodes = Nodes(args[0]);
            var values = Numbers(args[1], "values");
            var kernel = Kernel(args[2]);
            if (args.Length == 6) RefuseAugmentation(args[5], kernel);
            var shape = Number(args[3], "shape parameter ε");
            var interpolant = RadialBasis.Interpolate(nodes, values, kernel, shape);
            double[] point = args[4] is FunctionExpression { Name: "vector" } ? Numbers(args[4], "evaluation point") : [Number(args[4], "evaluation point")];
            if (point.Length != nodes[0].Length) throw new StructuredRefusal(StructuredCodes.InvalidArgument, $"The evaluation point has {point.Length} coordinates but the nodes have {nodes[0].Length}.");
            var dataNotes = new List<string>
            {
                $"s(x) = Σ cⱼ φ(‖x − xⱼ‖) with the {RadialBasis.Describe(kernel)}, ε = {G(shape)}, through {nodes.Length} nodes.",
                Coefficients(interpolant.Coefficients),
                $"cond(Φ) = {G3(interpolant.Condition)}; about {Math.Max(0, 16 - Math.Log10(interpolant.Condition)):F0} of the 16 significant digits of the coefficients survive the solve.",
            };
            dataNotes.Add(interpolant.NativeNormSquared() is { } squared
                ? $"The native-space norm of s, the norm weighted by the kernel, is ‖s‖ = √(cᵀΦc) = {G(Math.Sqrt(Math.Max(0, squared)))}; it is the smallest of all interpolants of these values in that space."
                : "The multiquadric matrix Φ is indefinite, so cᵀΦc is not a norm and no native-space norm is reported.");
            if (NearDuplicateNote(interpolant) is { } near) dataNotes.Add(near);
            if (nodes[0].Length == 1 && nodes.Length >= 2)
            {
                var line = nodes.Select(p => p[0]).ToArray();
                var polynomial = RadialBasis.PolynomialInterpolant(line, values);
                dataNotes.Add($"For comparison, the polynomial of degree {nodes.Length - 1} through the same nodes has the value {G(polynomial(point[0]))} at x0.");
            }
            return Report(RadialName, Num(interpolant.Evaluate(point)), ApproximationStatus.Numerical, dataNotes);
        }
        if (args.Length is not (7 or 8)) throw new StructuredRefusal(StructuredCodes.InvalidArgument, "The function form is rbfinterp(f, x, a, b, n, kernel, ε).");
        var x = Variable(args[1], "second argument");
        if (!DoubleFunction.TryCompile(args[0], x, out var f, out var diagnostic)) throw new StructuredRefusal(StructuredCodes.InvalidArgument, diagnostic);
        var a = Number(args[2], "lower end");
        var b = Number(args[3], "upper end");
        if (!(a < b)) throw new StructuredRefusal(StructuredCodes.InvalidArgument, "The lower end must be below the upper end.");
        var count = Count(args[4], "number of nodes", 2, RadialBasis.MaximumNodes);
        var k = Kernel(args[5]);
        if (args.Length == 8) RefuseAugmentation(args[7], k);
        var sweep = args[6] is FunctionExpression { Name: "vector" };
        var shapes = sweep ? Numbers(args[6], "shape parameters ε") : [Number(args[6], "shape parameter ε")];
        if (shapes.Length == 0) throw new StructuredRefusal(StructuredCodes.InvalidArgument, "At least one shape parameter ε is needed.");
        var grid = Enumerable.Range(0, count).Select(i => a + (b - a) * i / (count - 1)).ToArray();
        var gridValues = grid.Select(f).ToArray();
        var test = Enumerable.Range(0, 1001).Select(i => a + (b - a) * i / 1000).ToArray();
        var chebyshev = RadialBasis.ChebyshevInterpolant(f, a, b, count);
        var chebyshevError = test.Max(t => Math.Abs(chebyshev(t) - f(t)));
        var equispaced = RadialBasis.PolynomialInterpolant(grid, gridValues);
        var equispacedError = test.Max(t => Math.Abs(equispaced(t) - f(t)));
        var comparison = $"For comparison, the polynomial interpolant of degree {count - 1} has largest sampled error {G3(chebyshevError)} at the Chebyshev points cos(πk/{count - 1}) and {G3(equispacedError)} on the same equispaced nodes{(equispacedError > 10 * chebyshevError ? ", where it oscillates near the ends (the Runge phenomenon)" : "")}.";
        if (!sweep)
        {
            var fitted = RadialBasis.Interpolate(grid.Select(v => new[] { v }).ToArray(), gridValues, k, shapes[0]);
            var error = test.Max(t => Math.Abs(fitted.Evaluate([t]) - f(t)));
            return Report(RadialName, Num(error), ApproximationStatus.Estimate,
                [$"The answer is the largest error |s(x) − f(x)| over 1001 equispaced points of [{G(a)}, {G(b)}], for the {RadialBasis.Describe(k)} with ε = {G(shapes[0])} on {count} equispaced nodes; it is sampled, not a bound.",
                 $"cond(Φ) = {G3(fitted.Condition)}.",
                 comparison]);
        }
        var errors = new double[shapes.Length];
        var lines = new List<string>();
        for (var i = 0; i < shapes.Length; i++)
        {
            try
            {
                var fitted = RadialBasis.Interpolate(grid.Select(v => new[] { v }).ToArray(), gridValues, k, shapes[i]);
                errors[i] = test.Max(t => Math.Abs(fitted.Evaluate([t]) - f(t)));
                lines.Add($"ε = {G(shapes[i])}: largest error {G3(errors[i])}, cond(Φ) = {G3(fitted.Condition)}");
            }
            catch (StructuredRefusal refusal) when (refusal.Code is StructuredCodes.IllConditioned or StructuredCodes.FlatLimit)
            {
                errors[i] = double.NaN;
                lines.Add($"ε = {G(shapes[i])}: {refusal.Code}, so no error is reported");
            }
        }
        var notes = new List<string>
        {
            $"The answer lists the largest error |s(x) − f(x)| over 1001 equispaced points of [{G(a)}, {G(b)}] for each ε, for the {RadialBasis.Describe(k)} on {count} equispaced nodes; each is sampled, not a bound, and an ε whose matrix is too ill-conditioned is shown as undefined.",
            string.Join("; ", lines) + ".",
        };
        var finite = Enumerable.Range(0, shapes.Length).Where(i => double.IsFinite(errors[i])).ToArray();
        if (finite.Length > 0)
        {
            var best = finite.MinBy(i => errors[i]);
            notes.Add($"Among these, ε = {G(shapes[best])} gives the smallest error. Smaller ε makes Φ more ill-conditioned and larger ε turns s into narrow spikes at the nodes, so the error falls only down to an optimum: a larger ε is not better in general.");
        }
        notes.Add(comparison);
        return Report(RadialName, Vector(errors), ApproximationStatus.Estimate, notes);
    }
}
