using System.Collections.Immutable;
using System.Globalization;
using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.DifferentialEquations;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Graphing;
using VoltaMathEngine.LinearAlgebra;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.FunctionSpaces;

/// <summary>
/// The outcome of an integral-equation or fractional-calculus computation: a value with its status and notes, or a refusal with a code from
/// <see cref="FunctionSpaceCodes"/> and the sentence that says why.
/// </summary>
public sealed record IntegralOutcome<T>(T? Value, ApproximationStatus Status, ImmutableArray<string> Notes, string? Refusal = null, string Message = "")
{
    public bool IsRefused => Refusal is not null;

    /// <summary>The refusal as it is shown: the code, a colon and the sentence.</summary>
    public string RefusalText => $"{Refusal}: {Message}";

    public static IntegralOutcome<T> Ok(T value, ApproximationStatus status, IEnumerable<string> notes) => new(value, status, [.. notes]);

    public static IntegralOutcome<T> Refuse(string code, string message) => new(default, ApproximationStatus.Unverified, [], code, message);
}

/// <summary>A refusal raised inside a computation and turned into an <see cref="IntegralOutcome{T}"/> at the public entry point.</summary>
internal sealed class IntegralRefusal(string code, string message) : Exception(message)
{
    public string Code { get; } = code;
}

/// <summary>Compilation, quadrature and display helpers shared by the integral-equation and fractional-calculus modules.</summary>
internal static class IntegralSupport
{
    /// <summary>
    /// Rewrites the functions the double-precision compilers do not read into ones they do, without changing the value:
    /// min(a, b) = (a + b − |a − b|)/2, max(a, b) = (a + b + |a − b|)/2 and erfc(z) = 1 − erf(z).
    /// </summary>
    internal static ExpressionNode Prepare(ExpressionNode node)
    {
        if (node.Children.IsDefaultOrEmpty) return node;
        var rebuilt = Symbolics.SymbolicTraversal.Rebuild(node, [.. node.Children.Select(Prepare)]);
        if (rebuilt is FunctionExpression { Name: "min" or "max", Arguments.Length: 2 } m)
        {
            var a = m.Arguments[0];
            var b = m.Arguments[1];
            var gap = new FunctionExpression("abs", [new BinaryExpression("-", a, b)]);
            var sum = new BinaryExpression("+", a, b);
            return new BinaryExpression("/", new BinaryExpression(m.Name == "min" ? "-" : "+", sum, gap), LiteralExpression.Integer(2));
        }
        if (rebuilt is FunctionExpression { Name: "erfc", Arguments.Length: 1 } e)
            return new BinaryExpression("-", LiteralExpression.Integer(1), new FunctionExpression("erf", [e.Arguments[0]]));
        return rebuilt;
    }

    /// <summary>True when the expression names the imaginary unit, so it must be compiled as a complex function.</summary>
    internal static bool IsComplex(params ExpressionNode[] nodes)
        => nodes.Any(static node => node.TraversePreOrder().Any(static n => n is SymbolExpression { Name: "i" } or NamedConstantExpression { Name: "i" }));

    /// <summary>A function of one variable, real when it can be, complex otherwise; null when it cannot be compiled.</summary>
    internal static Func<double, Complex>? TryCompile(ExpressionNode node, string variable)
    {
        var prepared = Prepare(node);
        if (!IsComplex(prepared) && DoubleFunction.TryCompile(prepared, variable, out var real, out _)) return t => real(t);
        var complex = Graph3DFastEvaluator.CompileComplex(prepared, variable);
        return complex is null ? null : t => complex([t]);
    }

    /// <summary>A function of two variables, real when it can be, complex otherwise; null when it cannot be compiled.</summary>
    internal static Func<double, double, Complex>? TryCompile2(ExpressionNode node, string first, string second)
    {
        var prepared = Prepare(node);
        if (!IsComplex(prepared) && DoubleFunction.TryCompile2(prepared, first, second, out var real)) return (s, t) => real(s, t);
        var complex = Graph3DFastEvaluator.CompileComplex(prepared, first, second);
        return complex is null ? null : (s, t) => complex([s, t]);
    }

    /// <summary>A constant, real or complex; null when the expression is not a finite constant.</summary>
    internal static Complex? Constant(ExpressionNode node)
    {
        if (NumericalOperations.TryConstant(node, out var real)) return real;
        var complex = Graph3DFastEvaluator.CompileComplex(Prepare(node));
        if (complex is null) return null;
        var value = complex([]);
        return double.IsFinite(value.Real) && double.IsFinite(value.Imaginary) ? value : null;
    }

    /// <summary>The n-point Gauss–Legendre rule mapped from [−1, 1] to [a, b].</summary>
    internal static (double[] Nodes, double[] Weights) GaussLegendre(int n, double a, double b)
    {
        var rule = OrthogonalPolynomialRules.Gauss(OrthogonalPolynomialRules.Legendre(n), n);
        if (rule.IsRefused || rule.Count != n)
            throw new IntegralRefusal(FunctionSpaceCodes.ResourceLimited, $"The {n}-point Gauss–Legendre rule could not be built: {rule.Message}");
        var half = (b - a) / 2;
        var middle = (a + b) / 2;
        return ([.. rule.Nodes.Select(t => half * t + middle)], [.. rule.Weights.Select(w => half * w)]);
    }

    /// <summary>A real number for display: shortest round-trip form.</summary>
    internal static string G(double value) => value.ToString("G6", CultureInfo.InvariantCulture);

    /// <summary>A complex number written with its parts to six significant digits, a part below 10⁻¹⁴ of the modulus shown as zero.</summary>
    internal static string Text(Complex z)
    {
        var small = 1e-14 * z.Magnitude;
        var re = Math.Abs(z.Real) <= small ? 0 : z.Real;
        var im = Math.Abs(z.Imaginary) <= small ? 0 : z.Imaginary;
        if (im == 0) return G(re);
        var imaginary = $"{G(Math.Abs(im))}i";
        return re == 0 ? (im < 0 ? "−" : "") + imaginary : $"{G(re)} {(im < 0 ? "−" : "+")} {imaginary}";
    }

    /// <summary>A complex number as an expression: a real number when the imaginary part is below 10⁻¹⁴ of the modulus, otherwise re ± im·i.</summary>
    internal static ExpressionNode Node(Complex z)
    {
        var small = 1e-14 * z.Magnitude;
        var re = Math.Abs(z.Real) <= small ? 0 : z.Real;
        var im = Math.Abs(z.Imaginary) <= small ? 0 : z.Imaginary;
        if (im == 0) return NumericalOperations.Number(re);
        var imaginary = new BinaryExpression("*", NumericalOperations.Number(Math.Abs(im)), new SymbolExpression("i"));
        if (re == 0) return im < 0 ? new UnaryExpression("-", imaginary) : imaginary;
        return new BinaryExpression(im < 0 ? "-" : "+", NumericalOperations.Number(re), imaginary);
    }

    internal static bool IsFinite(Complex z) => double.IsFinite(z.Real) && double.IsFinite(z.Imaginary);

    /// <summary>
    /// Solves the complex system M u = r through its real embedding [[Re M, −Im M], [Im M, Re M]] (or M itself when everything is real) and reports the
    /// smallest singular value of M relative to the largest. A null solution means the matrix is singular to working precision.
    /// </summary>
    internal static (Complex[]? Solution, double RelativeSingularValue) Solve(Complex[,] m, Complex[] r, bool real)
    {
        var matrix = Embed(m, real);
        var svd = DenseSpectral.SingularValueDecomposition(matrix);
        if (!svd.IsOk) throw new IntegralRefusal(FunctionSpaceCodes.ResourceLimited, $"The singular value decomposition did not finish: {svd.Diagnostic}");
        var sigma = svd.Value!.SingularValues;
        var relative = sigma[0] > 0 ? sigma[^1] / sigma[0] : 0;
        if (relative < ResonanceThreshold) return (null, relative);
        var solved = matrix.Solve(Embed(r, real));
        if (!solved.IsOk) return (null, relative);
        return (Unembed(solved.Value!, real, r.Length), relative);
    }

    /// <summary>A matrix whose smallest relative singular value falls below this is singular to working precision.</summary>
    internal const double ResonanceThreshold = 1e-12;

    /// <summary>Below this relative singular value a solution is reported with a conditioning note.</summary>
    internal const double ConditioningThreshold = 1e-8;

    internal static DenseMatrix Embed(Complex[,] m, bool real)
    {
        var n = m.GetLength(0);
        var cols = m.GetLength(1);
        if (real) return new DenseMatrix(n, cols, Enumerable.Range(0, n * cols).Select(k => m[k / cols, k % cols].Real));
        var data = new double[4 * n * cols];
        for (var i = 0; i < n; i++)
            for (var j = 0; j < cols; j++)
            {
                data[i * 2 * cols + j] = m[i, j].Real;
                data[i * 2 * cols + cols + j] = -m[i, j].Imaginary;
                data[(n + i) * 2 * cols + j] = m[i, j].Imaginary;
                data[(n + i) * 2 * cols + cols + j] = m[i, j].Real;
            }
        return new DenseMatrix(2 * n, 2 * cols, data);
    }

    internal static double[] Embed(Complex[] v, bool real) => real ? [.. v.Select(static z => z.Real)] : [.. v.Select(static z => z.Real), .. v.Select(static z => z.Imaginary)];

    internal static Complex[] Unembed(IReadOnlyList<double> v, bool real, int n)
        => real ? [.. Enumerable.Range(0, n).Select(i => new Complex(v[i], 0))] : [.. Enumerable.Range(0, n).Select(i => new Complex(v[i], v[n + i]))];

    /// <summary>The integral of a complex function on [a, b] by adaptive Gauss–Kronrod, split at the interior points given; NaN when it fails.</summary>
    internal static Complex Integrate(Func<double, Complex> f, double a, double b, params double[] breaks)
    {
        var points = new List<double> { a };
        points.AddRange(breaks.Where(p => p > a && p < b).Order());
        points.Add(b);
        var total = Complex.Zero;
        for (var k = 0; k + 1 < points.Count; k++)
        {
            var lo = points[k];
            var hi = points[k + 1];
            var re = QuadratureRules.Adaptive(t => f(t).Real, lo, hi, relativeTolerance: 1e-12, absoluteTolerance: 1e-15);
            var im = QuadratureRules.Adaptive(t => f(t).Imaginary, lo, hi, relativeTolerance: 1e-12, absoluteTolerance: 1e-15);
            if (re.IsRefused || im.IsRefused) return new Complex(double.NaN, double.NaN);
            total += new Complex(re.Value, im.Value);
        }
        return total;
    }

    /// <summary>
    /// The integral of a complex function with an integrable singularity at the ends, by tanh-sinh quadrature; the function also receives the distances
    /// to the two ends, so a power of the distance can be formed without cancellation. NaN when it fails.
    /// </summary>
    internal static Complex IntegrateSingular(Func<double, double, double, Complex> f, double a, double b)
    {
        if (!(b > a)) return Complex.Zero;
        var re = QuadratureRules.TanhSinh((t, l, r) => f(t, l, r).Real, a, b, 1e-12);
        var im = QuadratureRules.TanhSinh((t, l, r) => f(t, l, r).Imaginary, a, b, 1e-12);
        return re.IsRefused || im.IsRefused ? new Complex(double.NaN, double.NaN) : new Complex(re.Value, im.Value);
    }

    /// <summary>The convergence record of a sequence of differences between successive resolutions, each twice as fine as the one before.</summary>
    internal sealed record ConvergenceRecord(bool Stalled, double Rate, double Estimate, string Note);

    /// <summary>
    /// Geometric when the caller found the last difference at rounding level; algebraic when each of the last two observed rates log₂(dₖ₋₁/dₖ) is at
    /// least 1, with the averaged order and a Richardson estimate from the slower rate (the larger estimate, since the maximum over sample points of a
    /// kinked or singular solution decreases unevenly); stalled otherwise, with the code <see cref="FunctionSpaceCodes.ConvergenceStalled"/>.
    /// </summary>
    internal static ConvergenceRecord Classify(IReadOnlyList<double> d, bool geometric, string what, double minimumRate = 1)
    {
        if (geometric) return new(false, double.NaN, d[^1], $"Convergence: geometric; the last two {what} agree to {G(d[^1])}.");
        if (d.Count >= 3 && Rate(d[^3], d[^2]) is var r1 && Rate(d[^2], d[^1]) is var r2 && r1 >= minimumRate && r2 >= minimumRate)
        {
            var estimate = d[^1] / (Math.Pow(2, Math.Min(r1, r2)) - 1);
            return new(false, (r1 + r2) / 2, estimate,
                $"Convergence: algebraic, observed order {G((r1 + r2) / 2)} (rates {G(r1)} and {G(r2)} over the last two doublings); Richardson error estimate from the slower rate {G(estimate)}.");
        }
        return new(true, double.NaN, d.Count > 0 ? d[^1] : double.NaN,
            $"{FunctionSpaceCodes.ConvergenceStalled}: successive {what} differ by {string.Join(", ", d.Select(G))}, with no geometric or steady algebraic decrease; the value must not be relied on.");
    }

    private static double Rate(double coarse, double fine) => coarse > 0 && fine > 0 ? Math.Log2(coarse / fine) : double.NaN;

    /// <summary>The 11 equally spaced points of [a, b] that tables and convergence checks use.</summary>
    internal static double[] SamplePoints(double a, double b) => [.. Enumerable.Range(0, 11).Select(k => k == 10 ? b : a + (b - a) * k / 10.0)];

    /// <summary>The exact value of a definite integral from the calculus provider, simplified; null when it has none.</summary>
    internal static ExpressionNode? ExactIntegral(ExpressionNode integrand, string variable, ExpressionNode lower, ExpressionNode upper)
    {
        try
        {
            var result = DefiniteIntegrator.Integrate(new DefiniteIntegralRequest(integrand, variable, lower, upper));
            return result.IsExact ? Ex.SimplifyKeeping(result.ExactValue!, []) : null;
        }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException)
        {
            return null;
        }
    }
}

/// <summary>The data of a Fredholm equation of the second kind u(x) − λ ∫ₐᵇ K(x, y) u(y) dy = f(x).</summary>
public sealed record FredholmProblem(ExpressionNode Kernel, string X, string Y, ExpressionNode Forcing, ExpressionNode Lambda, double Lower, double Upper,
    ExpressionNode? LowerNode = null, ExpressionNode? UpperNode = null);

/// <summary>
/// A solution of a Fredholm equation: a closed form when the kernel is degenerate and the moments are exact, otherwise the Nyström (or product
/// integration) interpolant with its convergence record. <see cref="AdjointNullFunction"/> is the solution ψ of the adjoint homogeneous equation when λ
/// is a characteristic value.
/// </summary>
public sealed record FredholmSolution(
    string Route,
    ExpressionNode? ClosedForm,
    Func<double, Complex> Evaluate,
    bool IsReal,
    ImmutableArray<int> Levels,
    ImmutableArray<double> Differences,
    double ObservedRate,
    double ErrorEstimate,
    double RelativeSmallestSingularValue,
    double Residual,
    Func<double, Complex>? AdjointNullFunction = null);

/// <summary>One Nyström solve at a fixed number of Gauss–Legendre points.</summary>
public sealed record NystromLevel(int Points, double[] Nodes, double[] Weights, Complex[]? Values, double RelativeSmallestSingularValue, Func<double, Complex>? Evaluate)
{
    public bool IsSingular => Values is null;
}

/// <summary>The leading eigenvalues μ of an integral operator, with an error estimate for each from two resolutions.</summary>
public sealed record FredholmSpectrum(ImmutableArray<Complex> Values, ImmutableArray<double> Errors, bool Symmetric, int Points);

/// <summary>
/// Fredholm integral equations. The second kind u − λKu = f is solved exactly for a degenerate kernel Σ aᵢ(x) bᵢ(y) with exact moments, by product
/// integration for a kernel with a factor |x − y|^p, −1 &lt; p &lt; 0, and otherwise by the Nyström method on Gauss–Legendre points doubled until successive
/// interpolants agree. Each solve reports the Fredholm alternative from the smallest singular value of the discrete operator, the convergence
/// differences and rate, and a residual check by independent adaptive quadrature. At a characteristic value the solvability condition ⟨f, ψ⟩ = 0 is
/// tested against the solution ψ of the adjoint equation with the kernel conj(K(y, x)). The first kind is ill-posed and is solved only with a Tikhonov
/// parameter, labelled as regularized. No result is certified: no rigorous interval arithmetic is registered.
/// </summary>
public static class FredholmEquations
{
    /// <summary>The Gauss–Legendre point counts of the Nyström levels.</summary>
    public static readonly ImmutableArray<int> NystromLevels = [4, 8, 16, 32, 64];

    /// <summary>The panel counts of the product-trapezoid levels for a weakly singular kernel (real data, and complex data with its doubled embedding).</summary>
    public static readonly ImmutableArray<int> ProductLevels = [16, 32, 64, 128];

    private static readonly ImmutableArray<int> ComplexProductLevels = [8, 16, 32, 64];

    /// <summary>The largest number of eigenvalues fredholmeig lists.</summary>
    public const int MaximumEigenvalues = 32;

    /// <summary>A degenerate kernel with more separable terms than this goes to the Nyström method.</summary>
    public const int MaximumSeparableRank = 8;

    private const double GeometricTolerance = 1e-13;

    private sealed record Compiled(Func<double, double, Complex> Kernel, Func<double, Complex> Forcing, Complex Lambda, bool Real);

    /// <summary>
    /// A kernel g(x, y)|x − y|^p, or g(x, y) log|x − y| + h(x, y) when <paramref name="Logarithmic"/> is set, with g and the regular part h compiled.
    /// </summary>
    private sealed record WeakSingularity(double Exponent, bool Logarithmic, Func<double, double, Complex> Smooth, Func<double, double, Complex>? Regular)
    {
        /// <summary>The singular weight at a distance s = |x − y|.</summary>
        public double Weight(double distance) => Logarithmic ? Math.Log(distance) : Math.Pow(distance, Exponent);

        /// <summary>The integrals of the weight against the hat functions of a uniform mesh.</summary>
        public double[] Weights(double x, double a, double h, int panels)
            => Logarithmic ? LogWeights(x, a, h, panels) : ProductWeights(x, a, h, panels, Exponent);

        public string Factor => Logarithmic ? "log|x − y|" : $"|x − y|^{IntegralSupport.G(Exponent)}";
    }

    // ---- second kind ------------------------------------------------------------------------------------------------------------------------------

    /// <summary>Solves u(x) − λ ∫ K(x, y) u(y) dy = f(x) on [a, b]. The residual is also checked at <paramref name="point"/> when it is given.</summary>
    public static IntegralOutcome<FredholmSolution> SolveSecondKind(FredholmProblem problem, double? point = null)
    {
        try
        {
            Validate(problem.Lower, problem.Upper, problem.X, problem.Y);
            if (point is { } p0 && !(p0 >= problem.Lower && p0 <= problem.Upper))
                return IntegralOutcome<FredholmSolution>.Refuse(FunctionSpaceCodes.InvalidArgument, "The evaluation point must lie in the interval [a, b].");
            var compiled = Compile(problem);
            var singular = Singularity(problem.Kernel, problem.X, problem.Y);
            if (singular is not null) return ProductIntegration(problem, compiled, singular, point);
            var exact = TryDegenerate(problem, compiled, point);
            if (exact is not null) return exact;
            return Nystrom(problem, compiled, point);
        }
        catch (IntegralRefusal refusal)
        {
            return IntegralOutcome<FredholmSolution>.Refuse(refusal.Code, refusal.Message);
        }
    }

    /// <summary>One Nyström solve with n Gauss–Legendre points, without the convergence loop; the interpolant is u(x) = f(x) + λ Σ wⱼ K(x, yⱼ) uⱼ.</summary>
    public static IntegralOutcome<NystromLevel> Nystrom(FredholmProblem problem, int points)
    {
        try
        {
            Validate(problem.Lower, problem.Upper, problem.X, problem.Y);
            if (points < 1 || points > 128) return IntegralOutcome<NystromLevel>.Refuse(FunctionSpaceCodes.ResourceLimited, "The Nyström solve takes from 1 to 128 points.");
            var level = Level(Compile(problem), problem.Lower, problem.Upper, points);
            return IntegralOutcome<NystromLevel>.Ok(level, ApproximationStatus.Numerical, []);
        }
        catch (IntegralRefusal refusal)
        {
            return IntegralOutcome<NystromLevel>.Refuse(refusal.Code, refusal.Message);
        }
    }

    private static void Validate(double a, double b, string x, string y)
    {
        if (!double.IsFinite(a) || !double.IsFinite(b) || !(a < b))
            throw new IntegralRefusal(FunctionSpaceCodes.InvalidArgument, "The interval [a, b] must be finite with a below b.");
        if (x == y) throw new IntegralRefusal(FunctionSpaceCodes.InvalidArgument, "The two kernel variables must be different names.");
    }

    private static Compiled Compile(FredholmProblem problem)
    {
        var kernel = IntegralSupport.TryCompile2(problem.Kernel, problem.X, problem.Y)
            ?? throw new IntegralRefusal(FunctionSpaceCodes.UnsupportedKernel, $"The kernel could not be evaluated as a function of {problem.X} and {problem.Y}.");
        var forcing = IntegralSupport.TryCompile(problem.Forcing, problem.X)
            ?? throw new IntegralRefusal(FunctionSpaceCodes.InvalidArgument, $"The right-hand side could not be evaluated as a function of {problem.X}.");
        var lambda = IntegralSupport.Constant(problem.Lambda)
            ?? throw new IntegralRefusal(FunctionSpaceCodes.InvalidArgument, "λ must be a finite real or complex constant.");
        var real = !IntegralSupport.IsComplex(problem.Kernel, problem.Forcing, problem.Lambda) && lambda.Imaginary == 0;
        return new(kernel, forcing, lambda, real);
    }

    private static NystromLevel Level(Compiled c, double a, double b, int n)
    {
        var (y, w) = IntegralSupport.GaussLegendre(n, a, b);
        var m = new Complex[n, n];
        var rhs = new Complex[n];
        for (var i = 0; i < n; i++)
        {
            rhs[i] = c.Forcing(y[i]);
            if (!IntegralSupport.IsFinite(rhs[i]))
                throw new IntegralRefusal(FunctionSpaceCodes.InvalidArgument, $"The right-hand side is not finite at {IntegralSupport.G(y[i])}.");
            for (var j = 0; j < n; j++)
            {
                var k = c.Kernel(y[i], y[j]);
                if (!IntegralSupport.IsFinite(k))
                    throw new IntegralRefusal(FunctionSpaceCodes.UnsupportedKernel,
                        $"The kernel is not finite at ({IntegralSupport.G(y[i])}, {IntegralSupport.G(y[j])}); a kernel with a singularity other than a factor |x − y|^p with −1 < p < 0 or a term g(x, y) log|x − y| needs a product rule that is not available.");
                m[i, j] = (i == j ? 1 : 0) - c.Lambda * w[j] * k;
            }
        }
        var (values, relative) = IntegralSupport.Solve(m, rhs, c.Real);
        if (values is null) return new(n, y, w, null, relative, null);
        Complex Evaluate(double x)
        {
            var sum = Complex.Zero;
            for (var j = 0; j < n; j++) sum += w[j] * c.Kernel(x, y[j]) * values[j];
            return c.Forcing(x) + c.Lambda * sum;
        }
        return new(n, y, w, values, relative, Evaluate);
    }

    private static IntegralOutcome<FredholmSolution> Nystrom(FredholmProblem problem, Compiled c, double? point)
    {
        var a = problem.Lower;
        var b = problem.Upper;
        var samples = IntegralSupport.SamplePoints(a, b);
        var levels = new List<int>();
        var differences = new List<double>();
        Complex[]? previous = null;
        NystromLevel? finest = null;
        var smallest = 1.0;
        var geometric = false;
        foreach (var n in NystromLevels)
        {
            var level = Level(c, a, b, n);
            if (level.IsSingular) return Resonance(c, a, b, n, level.RelativeSmallestSingularValue, point);
            smallest = level.RelativeSmallestSingularValue;
            var current = samples.Select(level.Evaluate!).ToArray();
            levels.Add(n);
            finest = level;
            if (previous is not null) differences.Add(Enumerable.Range(0, current.Length).Max(k => Complex.Abs(current[k] - previous[k])));
            previous = current;
            var scale = Math.Max(1, current.Max(Complex.Abs));
            if (differences.Count >= 2 && differences[^1] <= GeometricTolerance * scale) { geometric = true; break; }
        }
        var u = finest!.Evaluate!;
        return Converged("Nyström method on Gauss–Legendre points", c, a, b, u, levels, differences, geometric, smallest, point, null);
    }

    /// <summary>
    /// Classifies a sequence of level differences (<see cref="IntegralSupport.Classify"/>), checks the residual and assembles the result.
    /// </summary>
    private static IntegralOutcome<FredholmSolution> Converged(string route, Compiled c, double a, double b, Func<double, Complex> u, List<int> levels,
        List<double> differences, bool geometric, double smallest, double? point, WeakSingularity? singular, double[]? mesh = null)
    {
        var notes = new List<string> { $"Route: {route}, at {string.Join(", ", levels)} points; the solution is the interpolant of the finest level." };
        var record = IntegralSupport.Classify(differences, geometric, "levels (maximum over 11 points)");
        var status = record.Stalled ? ApproximationStatus.Unverified : ApproximationStatus.Estimate;
        var rate = record.Rate;
        var estimate = record.Estimate;
        notes.Add(record.Note);
        notes.Add(Alternative(smallest));
        var scale = Math.Max(1, IntegralSupport.SamplePoints(a, b).Max(x => Complex.Abs(u(x))));
        var residual = CheckResidual(c, a, b, u, point, singular, mesh);
        var tolerance = Math.Max(1e-8 * scale, 10 * (double.IsFinite(estimate) ? estimate : 0));
        AddResidualNote(notes, residual, tolerance, ref status);
        notes.Add(RigorousNote);
        return IntegralOutcome<FredholmSolution>.Ok(new(route, null, u, c.Real, [.. levels], [.. differences], rate, estimate, smallest, residual), status, notes);
    }

    internal static readonly string RigorousNote = $"{FunctionSpaceCodes.RigorousIntervalsMissing}: no rigorous interval arithmetic is registered, so the result is not certified.";

    private static string Alternative(double smallest)
    {
        var text = $"Fredholm alternative: λ is not a characteristic value at this resolution (smallest relative singular value {IntegralSupport.G(smallest)}), so the solution is unique.";
        return smallest < IntegralSupport.ConditioningThreshold ? text + " The discrete operator is badly conditioned, so λ is close to a characteristic value and the solution is sensitive to the data." : text;
    }

    private static void AddResidualNote(List<string> notes, double residual, double tolerance, ref ApproximationStatus status)
    {
        if (!double.IsFinite(residual))
        {
            notes.Add("Residual check: the independent quadrature of the equation did not finish, so the residual could not be checked.");
            status = ApproximationStatus.Unverified;
        }
        else if (residual > tolerance)
        {
            notes.Add($"Residual check: substituting the solution into the equation by independent adaptive quadrature leaves {IntegralSupport.G(residual)}, above the tolerance {IntegralSupport.G(tolerance)}.");
            status = ApproximationStatus.Unverified;
        }
        else notes.Add($"Residual check: substituting the solution into the equation by independent adaptive quadrature leaves at most {IntegralSupport.G(residual)}.");
    }

    /// <summary>
    /// The largest |u(x) − λ ∫ K(x, y) u(y) dy − f(x)| at x = a + 0.3(b − a), a + 0.7(b − a) and the evaluation point, by adaptive quadrature split at x.
    /// For a weakly singular kernel the quadrature is also split at the nodes of the product mesh, where the interpolant u is not smooth.
    /// </summary>
    private static double CheckResidual(Compiled c, double a, double b, Func<double, Complex> u, double? point, WeakSingularity? singular, double[]? mesh = null)
    {
        var points = new List<double> { a + 0.3 * (b - a), a + 0.7 * (b - a) };
        if (point is { } p) points.Add(p);
        var worst = 0.0;
        foreach (var x in points)
        {
            Complex integral;
            if (singular is null) integral = IntegralSupport.Integrate(t => c.Kernel(x, t) * u(t), a, b, x);
            else
            {
                Complex Regular(double t) => singular.Regular is { } h ? h(x, t) : Complex.Zero;
                var breaks = (mesh ?? [a, b]).Append(x).Distinct().Order().ToArray();
                integral = Complex.Zero;
                for (var k = 0; k + 1 < breaks.Length; k++)
                {
                    double lo = breaks[k], hi = breaks[k + 1];
                    integral += IntegralSupport.IntegrateSingular(
                        (t, toLeft, toRight) => (singular.Smooth(x, t) * singular.Weight(hi == x ? toRight : lo == x ? toLeft : Math.Abs(x - t)) + Regular(t)) * u(t), lo, hi);
                }
            }
            var r = Complex.Abs(u(x) - c.Lambda * integral - c.Forcing(x));
            if (!double.IsFinite(r)) return double.NaN;
            worst = Math.Max(worst, r);
        }
        return worst;
    }

    // ---- characteristic values --------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// λ is a characteristic value at this resolution. The adjoint homogeneous equation ψ = conj(λ) K*ψ, with (K*ψ)(x) = ∫ conj(K(y, x)) ψ(y) dy, is
    /// solved from the singular vector of its discrete operator; the equation is solvable exactly when ⟨f, ψ⟩ = ∫ f conj(ψ) = 0, and then a minimum-norm
    /// solution is returned.
    /// </summary>
    private static IntegralOutcome<FredholmSolution> Resonance(Compiled c, double a, double b, int n, double smallest, double? point)
    {
        var (y, w) = IntegralSupport.GaussLegendre(n, a, b);
        var lambdaBar = Complex.Conjugate(c.Lambda);
        var adjoint = new Complex[n, n];
        var direct = new Complex[n, n];
        var f = new Complex[n];
        for (var i = 0; i < n; i++)
        {
            f[i] = c.Forcing(y[i]);
            for (var j = 0; j < n; j++)
            {
                adjoint[i, j] = (i == j ? 1 : 0) - lambdaBar * w[j] * Complex.Conjugate(c.Kernel(y[j], y[i]));
                direct[i, j] = (i == j ? 1 : 0) - c.Lambda * w[j] * c.Kernel(y[i], y[j]);
            }
        }
        var svd = DenseSpectral.SingularValueDecomposition(IntegralSupport.Embed(adjoint, c.Real));
        if (!svd.IsOk) throw new IntegralRefusal(FunctionSpaceCodes.ResourceLimited, $"The singular value decomposition did not finish: {svd.Diagnostic}");
        var v = svd.Value!.V.Column(svd.Value.V.Columns - 1);
        var psi = IntegralSupport.Unembed(v, c.Real, n);
        Complex Psi(double x)
        {
            var sum = Complex.Zero;
            for (var j = 0; j < n; j++) sum += w[j] * Complex.Conjugate(c.Kernel(y[j], x)) * psi[j];
            return lambdaBar * sum;
        }
        var inner = Complex.Zero;
        double normF = 0, normPsi = 0;
        for (var i = 0; i < n; i++)
        {
            inner += w[i] * f[i] * Complex.Conjugate(psi[i]);
            normF += w[i] * f[i].Magnitude * f[i].Magnitude;
            normPsi += w[i] * psi[i].Magnitude * psi[i].Magnitude;
        }
        var relativeInner = Complex.Abs(inner) / Math.Max(Math.Sqrt(normF * normPsi), double.Epsilon);
        if (normF == 0) relativeInner = 0;
        if (relativeInner > 1e-8)
            throw new IntegralRefusal(FunctionSpaceCodes.ResonantCharacteristicValue,
                $"λ = {IntegralSupport.Text(c.Lambda)} is a characteristic value of the kernel (smallest relative singular value {IntegralSupport.G(smallest)} at {n} points), and f is not orthogonal to the solution ψ of the adjoint equation with kernel conj(K(y, x)) (|⟨f, ψ⟩| / (‖f‖ ‖ψ‖) = {IntegralSupport.G(relativeInner)}), so by the Fredholm alternative there is no solution.");
        var least = DenseSpectral.LeastSquaresSvd(IntegralSupport.Embed(direct, c.Real), IntegralSupport.Embed(f, c.Real));
        if (!least.IsOk) throw new IntegralRefusal(FunctionSpaceCodes.ResourceLimited, $"The minimum-norm solve did not finish: {least.Diagnostic}");
        var values = IntegralSupport.Unembed(least.Value!.Estimate, c.Real, n);
        Complex U(double x)
        {
            var sum = Complex.Zero;
            for (var j = 0; j < n; j++) sum += w[j] * c.Kernel(x, y[j]) * values[j];
            return c.Forcing(x) + c.Lambda * sum;
        }
        var notes = new List<string>
        {
            $"Route: Nyström method at {n} Gauss–Legendre points.",
            $"{FunctionSpaceCodes.ResonantCharacteristicValue}: λ = {IntegralSupport.Text(c.Lambda)} is a characteristic value (smallest relative singular value {IntegralSupport.G(smallest)}). f is orthogonal to the adjoint solution ψ (|⟨f, ψ⟩| / (‖f‖ ‖ψ‖) = {IntegralSupport.G(relativeInner)}), so by the second case of the Fredholm alternative solutions exist but are not unique: adding any solution of the homogeneous equation gives another. The one shown has the smallest discrete norm.",
        };
        var status = ApproximationStatus.Numerical;
        var scale = Math.Max(1, IntegralSupport.SamplePoints(a, b).Max(x => Complex.Abs(U(x))));
        var residual = CheckResidual(c, a, b, U, point, null);
        AddResidualNote(notes, residual, 1e-8 * scale, ref status);
        notes.Add(RigorousNote);
        return IntegralOutcome<FredholmSolution>.Ok(new("Nyström method, minimum-norm solution at a characteristic value", null, U, c.Real, [n], [], double.NaN, double.NaN, smallest, residual, Psi), status, notes);
    }

    // ---- weakly singular kernels ------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// Finds a factor |x − y|^p of the kernel (written abs(x − y)^p, abs(y − x)^p, sqrt(abs(x − y)) or in a denominator). A p ≤ −1 is not integrable and is
    /// refused; a p in (−1, 0) returns the singularity with the remaining factor compiled. Without such a factor, a kernel g(x, y) log|x − y| + h(x, y)
    /// returns the logarithmic singularity (<see cref="Logarithm"/>); any other kernel returns null.
    /// </summary>
    private static WeakSingularity? Singularity(ExpressionNode kernel, string x, string y)
    {
        var factors = new List<(ExpressionNode Factor, bool Denominator)>();
        Flatten(kernel, false, factors);
        var exponent = 0.0;
        var found = false;
        var rest = new List<ExpressionNode>();
        foreach (var (factor, denominator) in factors)
        {
            if (DistancePower(factor, x, y) is { } p)
            {
                exponent += denominator ? -p : p;
                found = true;
            }
            else rest.Add(denominator ? new BinaryExpression("/", LiteralExpression.Integer(1), factor) : factor);
        }
        if (!found) return Logarithm(kernel, x, y);
        if (exponent >= 0) return null;
        if (exponent <= -1)
            throw new IntegralRefusal(FunctionSpaceCodes.UnsupportedKernel,
                $"The kernel has the factor |{x} − {y}|^{IntegralSupport.G(exponent)}, which is not integrable; product integration needs an exponent above −1.");
        var smooth = rest.Count == 0 ? LiteralExpression.Integer(1) : rest.Aggregate(static (l, r) => new BinaryExpression("*", l, r));
        var g = IntegralSupport.TryCompile2(smooth, x, y)
            ?? throw new IntegralRefusal(FunctionSpaceCodes.UnsupportedKernel, $"The factor of the kernel beside |{x} − {y}|^{IntegralSupport.G(exponent)} could not be evaluated.");
        return new(exponent, false, g, null);
    }

    /// <summary>
    /// Splits the kernel into its terms and reads each as g(x, y) log|x − y| (one factor log|x − y| or ln|x − y| in the numerator) or as a term without
    /// that factor. The g of every logarithmic term are summed, and so are the other terms, which form the regular part. Null when no term has the factor,
    /// or when a term has it more than once or in a denominator: such a kernel is not of this form.
    /// </summary>
    private static WeakSingularity? Logarithm(ExpressionNode kernel, string x, string y)
    {
        var terms = new List<(ExpressionNode Term, bool Negative)>();
        Terms(kernel, false, terms);
        ExpressionNode? smooth = null;
        ExpressionNode? regular = null;
        foreach (var (term, negative) in terms)
        {
            var factors = new List<(ExpressionNode Factor, bool Denominator)>();
            Flatten(term, false, factors);
            var logarithms = factors.Count(f => IsLogDistance(f.Factor, x, y));
            if (logarithms == 0)
            {
                regular = Add(regular, term, negative);
                continue;
            }
            if (logarithms > 1 || factors.Any(f => f.Denominator && IsLogDistance(f.Factor, x, y))) return null;
            var rest = factors.Where(f => !IsLogDistance(f.Factor, x, y))
                .Select(static f => f.Denominator ? new BinaryExpression("/", LiteralExpression.Integer(1), f.Factor) : f.Factor).ToList();
            smooth = Add(smooth, rest.Count == 0 ? LiteralExpression.Integer(1) : rest.Aggregate(static (l, r) => new BinaryExpression("*", l, r)), negative);
        }
        if (smooth is null) return null;
        var g = IntegralSupport.TryCompile2(smooth, x, y)
            ?? throw new IntegralRefusal(FunctionSpaceCodes.UnsupportedKernel, $"The factor of the kernel beside log|{x} − {y}| could not be evaluated.");
        var h = regular is null ? null : IntegralSupport.TryCompile2(regular, x, y)
            ?? throw new IntegralRefusal(FunctionSpaceCodes.UnsupportedKernel, $"The terms of the kernel without log|{x} − {y}| could not be evaluated.");
        return new(0, true, g, h);

        static ExpressionNode Add(ExpressionNode? sum, ExpressionNode term, bool negative)
        {
            if (sum is null) return negative ? new UnaryExpression("-", term) : term;
            return new BinaryExpression(negative ? "-" : "+", sum, term);
        }
    }

    private static void Terms(ExpressionNode node, bool negative, List<(ExpressionNode, bool)> terms)
    {
        switch (node)
        {
            case BinaryExpression { Operator: "+" } sum:
                Terms(sum.Left, negative, terms);
                Terms(sum.Right, negative, terms);
                break;
            case BinaryExpression { Operator: "-" } difference:
                Terms(difference.Left, negative, terms);
                Terms(difference.Right, !negative, terms);
                break;
            case UnaryExpression { Operator: "-" } minus:
                Terms(minus.Operand, !negative, terms);
                break;
            case UnaryExpression { Operator: "+" } plus:
                Terms(plus.Operand, negative, terms);
                break;
            default:
                terms.Add((node, negative));
                break;
        }
    }

    /// <summary>Whether the node is log|x − y| or ln|x − y|, the natural logarithm of abs(x − y) or abs(y − x).</summary>
    private static bool IsLogDistance(ExpressionNode node, string x, string y)
        => node is FunctionExpression { Name: "ln" or "log", Arguments: [FunctionExpression { Name: "abs", Arguments: [BinaryExpression { Operator: "-", Left: SymbolExpression l, Right: SymbolExpression r }] }] }
           && ((l.Name == x && r.Name == y) || (l.Name == y && r.Name == x));

    private static void Flatten(ExpressionNode node, bool denominator, List<(ExpressionNode, bool)> factors)
    {
        switch (node)
        {
            case BinaryExpression { Operator: "*" } product:
                Flatten(product.Left, denominator, factors);
                Flatten(product.Right, denominator, factors);
                break;
            case BinaryExpression { Operator: "/" } quotient:
                Flatten(quotient.Left, denominator, factors);
                Flatten(quotient.Right, !denominator, factors);
                break;
            default:
                factors.Add((node, denominator));
                break;
        }
    }

    /// <summary>The power p when the node is |x − y|^p in one of its written forms; null otherwise.</summary>
    private static double? DistancePower(ExpressionNode node, string x, string y)
    {
        static bool IsDistance(ExpressionNode n, string x, string y)
            => n is FunctionExpression { Name: "abs", Arguments: [BinaryExpression { Operator: "-", Left: SymbolExpression l, Right: SymbolExpression r }] }
               && ((l.Name == x && r.Name == y) || (l.Name == y && r.Name == x));
        if (IsDistance(node, x, y)) return 1;
        if (node is FunctionExpression { Name: "sqrt", Arguments: [var inner] } && IsDistance(inner, x, y)) return 0.5;
        if (node is BinaryExpression { Operator: "^" } power && IsDistance(power.Left, x, y) && NumericalOperations.TryConstant(power.Right, out var p)) return p;
        return null;
    }

    /// <summary>
    /// The integrals ∫ |x − t|^p φₖ(t) dt of the hat functions φₖ of a uniform mesh, from the exact moments of |x − t|^p on each panel; the panel that holds
    /// x is split there.
    /// </summary>
    internal static double[] ProductWeights(double x, double a, double h, int panels, double p)
        => HatWeights(x, a, h, panels, (l, r) => Moments(x, l, r, p));

    /// <summary>The integrals ∫ log|x − t| φₖ(t) dt of the hat functions φₖ of a uniform mesh, from the exact moments of log|x − t| on each panel.</summary>
    internal static double[] LogWeights(double x, double a, double h, int panels)
        => HatWeights(x, a, h, panels, (l, r) => LogMoments(x, l, r));

    private static double[] HatWeights(double x, double a, double h, int panels, Func<double, double, (double M0, double M1)> moments)
    {
        var weights = new double[panels + 1];
        for (var k = 0; k < panels; k++)
        {
            var l = a + k * h;
            var r = k + 1 == panels ? a + panels * h : a + (k + 1) * h;
            var (m0, m1) = x > l && x < r ? Sum(moments(l, x), moments(x, r)) : moments(l, r);
            weights[k] += (r * m0 - m1) / h;
            weights[k + 1] += (m1 - l * m0) / h;
        }
        return weights;

        static (double, double) Sum((double, double) s, (double, double) t) => (s.Item1 + t.Item1, s.Item2 + t.Item2);
    }

    /// <summary>
    /// ∫ log|x − t| dt and ∫ t log|x − t| dt over [l, r] when x lies outside the open panel, from the antiderivatives s(log s − 1) and s²(log s/2 − 1/4)
    /// of log s and s log s in the distance s = |x − t|, both 0 at s = 0.
    /// </summary>
    private static (double M0, double M1) LogMoments(double x, double l, double r)
    {
        static double F0(double s) => s > 0 ? s * (Math.Log(s) - 1) : 0;
        static double F1(double s) => s > 0 ? s * s * (Math.Log(s) / 2 - 0.25) : 0;
        if (x <= l)
        {
            double s1 = l - x, s2 = r - x;
            var m0 = F0(s2) - F0(s1);
            return (m0, x * m0 + F1(s2) - F1(s1));
        }
        else
        {
            double s1 = x - r, s2 = x - l;
            var m0 = F0(s2) - F0(s1);
            return (m0, x * m0 - (F1(s2) - F1(s1)));
        }
    }

    /// <summary>∫ |x − t|^p dt and ∫ t |x − t|^p dt over [l, r] when x lies outside the open panel.</summary>
    private static (double M0, double M1) Moments(double x, double l, double r, double p)
    {
        var mu = p + 1;
        if (x <= l)
        {
            double s1 = l - x, s2 = r - x;
            var m0 = (Math.Pow(s2, mu) - Math.Pow(s1, mu)) / mu;
            return (m0, x * m0 + (Math.Pow(s2, mu + 1) - Math.Pow(s1, mu + 1)) / (mu + 1));
        }
        else
        {
            double s1 = x - r, s2 = x - l;
            var m0 = (Math.Pow(s2, mu) - Math.Pow(s1, mu)) / mu;
            return (m0, x * m0 - (Math.Pow(s2, mu + 1) - Math.Pow(s1, mu + 1)) / (mu + 1));
        }
    }

    /// <summary>
    /// Product integration for K = g(x, y)|x − y|^p or K = g(x, y) log|x − y| + h(x, y): g(x, t) u(t) is replaced by its piecewise linear interpolant on a
    /// uniform mesh and the weight |x − t|^p or log|x − t| is integrated exactly, which keeps the trapezoidal order 2 for a smooth solution; the regular part
    /// h(x, t) u(t) takes the trapezoidal weights.
    /// </summary>
    private static IntegralOutcome<FredholmSolution> ProductIntegration(FredholmProblem problem, Compiled c, WeakSingularity singular, double? point)
    {
        var a = problem.Lower;
        var b = problem.Upper;
        var samples = IntegralSupport.SamplePoints(a, b);
        var levels = new List<int>();
        var differences = new List<double>();
        Complex[]? previous = null;
        Func<double, Complex>? finest = null;
        double[]? finestMesh = null;
        var smallest = 1.0;
        var geometric = false;
        foreach (var panels in c.Real ? ProductLevels : ComplexProductLevels)
        {
            var h = (b - a) / panels;
            var t = Enumerable.Range(0, panels + 1).Select(k => k == panels ? b : a + k * h).ToArray();
            var m = new Complex[panels + 1, panels + 1];
            var rhs = new Complex[panels + 1];
            for (var i = 0; i <= panels; i++)
            {
                rhs[i] = c.Forcing(t[i]);
                if (!IntegralSupport.IsFinite(rhs[i]))
                    throw new IntegralRefusal(FunctionSpaceCodes.InvalidArgument, $"The right-hand side is not finite at {IntegralSupport.G(t[i])}.");
                var omega = singular.Weights(t[i], a, h, panels);
                for (var k = 0; k <= panels; k++)
                {
                    var g = singular.Smooth(t[i], t[k]);
                    if (!IntegralSupport.IsFinite(g))
                        throw new IntegralRefusal(FunctionSpaceCodes.UnsupportedKernel, $"The factor beside {singular.Factor} is not finite at ({IntegralSupport.G(t[i])}, {IntegralSupport.G(t[k])}).");
                    var entry = omega[k] * g;
                    if (singular.Regular is { } regular)
                    {
                        var r = regular(t[i], t[k]);
                        if (!IntegralSupport.IsFinite(r))
                            throw new IntegralRefusal(FunctionSpaceCodes.UnsupportedKernel, $"The terms of the kernel without log|x − y| are not finite at ({IntegralSupport.G(t[i])}, {IntegralSupport.G(t[k])}).");
                        entry += Trapezoid(k, panels, h) * r;
                    }
                    m[i, k] = (i == k ? 1 : 0) - c.Lambda * entry;
                }
            }
            var (values, relative) = IntegralSupport.Solve(m, rhs, c.Real);
            if (values is null)
                throw new IntegralRefusal(FunctionSpaceCodes.ResonantCharacteristicValue,
                    $"λ = {IntegralSupport.Text(c.Lambda)} is a characteristic value of the weakly singular kernel at this resolution (smallest relative singular value {IntegralSupport.G(relative)}); the solvability condition is tested only for kernels without a weak singularity.");
            smallest = relative;
            var hh = h;
            var count = panels;
            Complex U(double x)
            {
                var omega = singular.Weights(x, a, hh, count);
                var sum = Complex.Zero;
                for (var k = 0; k <= count; k++)
                {
                    var weight = omega[k] * singular.Smooth(x, t[k]);
                    if (singular.Regular is { } regular) weight += Trapezoid(k, count, hh) * regular(x, t[k]);
                    sum += weight * values[k];
                }
                return c.Forcing(x) + c.Lambda * sum;
            }
            var current = samples.Select(U).ToArray();
            levels.Add(panels);
            finest = U;
            finestMesh = t;
            if (previous is not null) differences.Add(Enumerable.Range(0, current.Length).Max(k => Complex.Abs(current[k] - previous[k])));
            previous = current;
            var scale = Math.Max(1, current.Max(Complex.Abs));
            if (differences.Count >= 2 && differences[^1] <= GeometricTolerance * scale) { geometric = true; break; }
        }
        return Converged($"product trapezoid rule for the factor {singular.Factor} on a uniform mesh", c, a, b, finest!, levels, differences, geometric, smallest, point, singular, finestMesh);

        static double Trapezoid(int k, int panels, double h) => k == 0 || k == panels ? h / 2 : h;
    }

    // ---- degenerate kernels -----------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// A degenerate kernel K = Σ aᵢ(x) bᵢ(y) turns the equation into the linear system (I − λA)c = F with Aᵢⱼ = ∫ bᵢ aⱼ and Fᵢ = ∫ bᵢ f, and
    /// u = f + λ Σ cᵢ aᵢ. The moments come from the calculus provider; when A or λ is not rational, or a moment has no exact value, the Nyström method is
    /// used instead (null).
    /// </summary>
    private static IntegralOutcome<FredholmSolution>? TryDegenerate(FredholmProblem problem, Compiled c, double? point)
    {
        if (!Ex.TryRational(Ex.SimplifyKeeping(problem.Lambda, []), out var lambda)) return null;
        var terms = Separate(problem.Kernel, problem.X, problem.Y);
        if (terms is null || terms.Count == 0 || terms.Count > MaximumSeparableRank) return null;
        var lower = problem.LowerNode ?? NumericalOperations.Number(problem.Lower);
        var upper = problem.UpperNode ?? NumericalOperations.Number(problem.Upper);
        var x = problem.X;
        var y = new SymbolExpression(problem.Y);
        var r = terms.Count;
        var moments = new Rational[r * r];
        for (var i = 0; i < r; i++)
            for (var j = 0; j < r; j++)
            {
                var value = IntegralSupport.ExactIntegral(Ex.Mul(terms[i].B, Ex.Substitute(terms[j].A, x, y)), problem.Y, lower, upper);
                if (value is null || !Ex.TryRational(value, out moments[i * r + j])) return null;
            }
        var forcing = new ExpressionNode[r];
        for (var i = 0; i < r; i++)
        {
            var value = IntegralSupport.ExactIntegral(Ex.Mul(terms[i].B, Ex.Substitute(problem.Forcing, x, y)), problem.Y, lower, upper);
            if (value is null) return null;
            forcing[i] = value;
        }
        var system = ExactMatrix.Identity(r) - lambda * new ExactMatrix(r, r, moments);
        var determinant = system.Determinant();
        if (!determinant.IsOk) return null;
        var coefficients = new ExpressionNode[r];
        var notes = new List<string> { $"Route: degenerate kernel with {r} separable term{(r == 1 ? "" : "s")}; the moments are exact and the system (I − λA)c = F is solved in exact arithmetic." };
        if (determinant.Value != Rational.Zero)
        {
            var inverse = system.Inverse();
            if (!inverse.IsOk) return null;
            for (var i = 0; i < r; i++)
            {
                ExpressionNode sum = Ex.Int(0);
                for (var k = 0; k < r; k++) sum = Ex.Add(sum, Ex.Mul(Ex.Rat(inverse.Value![i, k]), forcing[k]));
                coefficients[i] = sum;
            }
            notes.Add("Fredholm alternative: det(I − λA) ≠ 0, so λ is not a characteristic value and the solution is unique.");
        }
        else
        {
            var rational = new Rational[r];
            for (var i = 0; i < r; i++)
                if (!Ex.TryRational(forcing[i], out rational[i])) return null;
            var solution = system.Solve(rational);
            if (solution.Kind == SolutionKind.Inconsistent)
                throw new IntegralRefusal(FunctionSpaceCodes.ResonantCharacteristicValue,
                    $"λ = {lambda} is a characteristic value of the kernel (det(I − λA) = 0), and the system (I − λA)c = F has no solution, so f fails the solvability condition and by the Fredholm alternative the equation has no solution.");
            for (var i = 0; i < r; i++)
            {
                ExpressionNode value = Ex.Rat(solution.Particular[i]);
                for (var k = 0; k < solution.FreeBasis.Length; k++)
                    value = Ex.Add(value, Ex.Mul(Ex.Rat(solution.FreeBasis[k][i]), new SymbolExpression($"C{k + 1}")));
                coefficients[i] = value;
            }
            var constants = string.Join(", ", Enumerable.Range(1, solution.FreeBasis.Length).Select(k => $"C{k}"));
            notes.Add($"{FunctionSpaceCodes.ResonantCharacteristicValue}: λ = {lambda} is a characteristic value (det(I − λA) = 0), and f satisfies the solvability condition, so by the second case of the Fredholm alternative the solutions form a family with the free constant{(solution.FreeBasis.Length == 1 ? "" : "s")} {constants}.");
        }
        ExpressionNode answer = problem.Forcing;
        for (var i = 0; i < r; i++) answer = Ex.Add(answer, Ex.Mul(Ex.Mul(Ex.Rat(lambda), coefficients[i]), terms[i].A));
        answer = Ex.SimplifyKeeping(answer, []);
        // The closed form is checked by substituting it into the equation with independent quadrature; free constants are checked at 0 and 1.
        var status = ApproximationStatus.Exact;
        var free = Ex.FreeSymbols(answer).Where(s => s != x).ToArray();
        var worst = 0.0;
        foreach (var trial in free.Length == 0 ? [0.0] : new[] { 0.0, 1.0 })
        {
            var substituted = free.Aggregate(answer, (node, name) => Ex.Substitute(node, name, NumericalOperations.Number(trial)));
            var evaluate = IntegralSupport.TryCompile(substituted, x);
            if (evaluate is null) { worst = double.NaN; break; }
            var residual = CheckResidual(c, problem.Lower, problem.Upper, evaluate, point, null);
            worst = double.IsFinite(residual) ? Math.Max(worst, residual) : double.NaN;
        }
        var reference = IntegralSupport.TryCompile(free.Aggregate(answer, (node, name) => Ex.Substitute(node, name, NumericalOperations.Number(0))), x);
        var scale = reference is null ? 1 : Math.Max(1, IntegralSupport.SamplePoints(problem.Lower, problem.Upper).Max(t => Complex.Abs(reference(t))));
        AddResidualNote(notes, worst, 1e-8 * scale, ref status);
        if (status != ApproximationStatus.Exact) notes.Add("The closed form failed its numerical check, so it is reported as unverified.");
        Func<double, Complex> u = reference ?? (_ => new Complex(double.NaN, double.NaN));
        return IntegralOutcome<FredholmSolution>.Ok(new("degenerate kernel, exact", answer, u, c.Real, [], [], double.NaN, 0, double.NaN, worst), status, notes);
    }

    /// <summary>
    /// Splits a kernel into separable terms aᵢ(x) bᵢ(y): a polynomial in x and y is grouped by powers of x; otherwise each term of the sum must be a product
    /// of factors that each depend on x alone, on y alone or on neither (an exponential of such a sum is split into a product). Terms with the same aᵢ are
    /// merged. Null when the kernel is not written in a separable form.
    /// </summary>
    internal static List<(ExpressionNode A, ExpressionNode B)>? Separate(ExpressionNode kernel, string x, string y)
    {
        var groups = new List<(ExpressionNode A, ExpressionNode B)>();
        void Add(ExpressionNode a, ExpressionNode b)
        {
            var index = groups.FindIndex(g => g.A.CanonicalForm == a.CanonicalForm);
            if (index < 0) groups.Add((a, b));
            else groups[index] = (a, Ex.Add(groups[index].B, b));
        }
        if (BivariatePolynomial.TryParse(kernel, x, y, out var polynomial))
        {
            foreach (var group in polynomial.Terms.GroupBy(static t => t.Key.X).OrderBy(static g => g.Key))
            {
                ExpressionNode b = Ex.Int(0);
                foreach (var term in group.OrderBy(static t => t.Key.Y)) b = Ex.Add(b, Ex.Mul(Ex.Rat(term.Value), Ex.Pow(new SymbolExpression(y), term.Key.Y)));
                Add(group.Key == 0 ? Ex.Int(1) : Ex.Pow(new SymbolExpression(x), group.Key), Ex.SimplifyKeeping(b, []));
            }
            return groups;
        }
        var terms = new List<(bool Negative, ExpressionNode Term)>();
        Terms(kernel, false, terms);
        foreach (var (negative, term) in terms)
        {
            var xs = new List<ExpressionNode>();
            var ys = new List<ExpressionNode>();
            if (!Factors(term, false, xs, ys, x, y)) return null;
            var a = xs.Count == 0 ? Ex.Int(1) : xs.Aggregate(Ex.Mul);
            var b = ys.Count == 0 ? Ex.Int(1) : ys.Aggregate(Ex.Mul);
            Add(a, negative ? Ex.Neg(b) : b);
        }
        return groups;
    }

    private static void Terms(ExpressionNode node, bool negative, List<(bool, ExpressionNode)> terms)
    {
        switch (node)
        {
            case BinaryExpression { Operator: "+" } sum:
                Terms(sum.Left, negative, terms);
                Terms(sum.Right, negative, terms);
                break;
            case BinaryExpression { Operator: "-" } difference:
                Terms(difference.Left, negative, terms);
                Terms(difference.Right, !negative, terms);
                break;
            case UnaryExpression { Operator: "-" } minus:
                Terms(minus.Operand, !negative, terms);
                break;
            default:
                terms.Add((negative, node));
                break;
        }
    }

    /// <summary>Sorts the factors of a product into those of x alone and the rest (y alone or constant); false when a factor depends on both.</summary>
    private static bool Factors(ExpressionNode node, bool denominator, List<ExpressionNode> xs, List<ExpressionNode> ys, string x, string y)
    {
        switch (node)
        {
            case BinaryExpression { Operator: "*" } product:
                return Factors(product.Left, denominator, xs, ys, x, y) && Factors(product.Right, denominator, xs, ys, x, y);
            case BinaryExpression { Operator: "/" } quotient:
                return Factors(quotient.Left, denominator, xs, ys, x, y) && Factors(quotient.Right, !denominator, xs, ys, x, y);
            case FunctionExpression { Name: "exp", Arguments: [var argument] } when Ex.Mentions(argument, x) && Ex.Mentions(argument, y):
                return SplitExponential(argument, denominator, xs, ys, x, y);
            case BinaryExpression { Operator: "^", Left: var b, Right: var argument } when IsE(b) && Ex.Mentions(argument, x) && Ex.Mentions(argument, y):
                return SplitExponential(argument, denominator, xs, ys, x, y);
        }
        var hasX = Ex.Mentions(node, x);
        var hasY = Ex.Mentions(node, y);
        if (hasX && hasY) return false;
        var factor = denominator ? Ex.Div(Ex.Int(1), node) : node;
        (hasX ? xs : ys).Add(factor);
        return true;
    }

    private static bool IsE(ExpressionNode node) => node is SymbolExpression { Name: "e" } or NamedConstantExpression { Name: "e" };

    private static bool SplitExponential(ExpressionNode argument, bool denominator, List<ExpressionNode> xs, List<ExpressionNode> ys, string x, string y)
    {
        var parts = new List<(bool Negative, ExpressionNode Term)>();
        Terms(argument, false, parts);
        foreach (var (negative, part) in parts)
        {
            if (Ex.Mentions(part, x) && Ex.Mentions(part, y)) return false;
            var exponent = negative != denominator ? Ex.Neg(part) : part;
            (Ex.Mentions(part, x) ? xs : ys).Add(Ex.Fn("exp", exponent));
        }
        return true;
    }

    // ---- eigenvalues ------------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The leading eigenvalues μ of the operator (Ku)(x) = ∫ K(x, y) u(y) dy by the Nyström method, ordered by modulus, at 32 and 64 Gauss–Legendre points;
    /// the difference between the two is the error estimate. A symmetric kernel uses the symmetric problem W^½ K W^½. The characteristic values are 1/μ.
    /// </summary>
    public static IntegralOutcome<FredholmSpectrum> Eigenvalues(ExpressionNode kernel, string x, string y, double a, double b, int count)
    {
        try
        {
            Validate(a, b, x, y);
            if (count < 1) return IntegralOutcome<FredholmSpectrum>.Refuse(FunctionSpaceCodes.InvalidArgument, "The number of eigenvalues must be a whole number of at least 1.");
            if (count > MaximumEigenvalues)
                return IntegralOutcome<FredholmSpectrum>.Refuse(FunctionSpaceCodes.ResourceLimited, $"At most {MaximumEigenvalues} eigenvalues are listed; the Nyström resolution does not support more.");
            var k = RealKernel(kernel, x, y, "The eigenvalue route");
            var symmetric = IsSymmetric(k, a, b);
            var coarse = EigenvaluesAt(k, a, b, 32, count, symmetric);
            var fine = EigenvaluesAt(k, a, b, 64, count, symmetric);
            var errors = fine.Select((mu, i) => Complex.Abs(mu - coarse[i])).ToImmutableArray();
            var notes = new List<string>
            {
                $"Route: Nyström method at 32 and 64 Gauss–Legendre points{(symmetric ? ", symmetric kernel" : "")}; the error estimate of each eigenvalue is the change between the two.",
                "Eigenvalues μ: " + string.Join(", ", fine.Select(IntegralSupport.Text)) + ".",
                "Error estimates: " + string.Join(", ", errors.Select(IntegralSupport.G)) + ".",
                "Characteristic values 1/μ: " + string.Join(", ", fine.Select(mu => mu == Complex.Zero ? "none (μ = 0)" : IntegralSupport.Text(1 / mu))) + ".",
                RigorousNote,
            };
            return IntegralOutcome<FredholmSpectrum>.Ok(new([.. fine], errors, symmetric, 64), ApproximationStatus.Estimate, notes);
        }
        catch (IntegralRefusal refusal)
        {
            return IntegralOutcome<FredholmSpectrum>.Refuse(refusal.Code, refusal.Message);
        }
    }

    private static Func<double, double, double> RealKernel(ExpressionNode kernel, string x, string y, string what)
    {
        var prepared = IntegralSupport.Prepare(kernel);
        if (IntegralSupport.IsComplex(prepared))
            throw new IntegralRefusal(FunctionSpaceCodes.UnsupportedKernel, $"{what} supports real kernels only.");
        if (!DoubleFunction.TryCompile2(prepared, x, y, out var k))
            throw new IntegralRefusal(FunctionSpaceCodes.UnsupportedKernel, $"The kernel could not be evaluated as a real function of {x} and {y}.");
        return k;
    }

    private static bool IsSymmetric(Func<double, double, double> k, double a, double b)
    {
        var (y, _) = IntegralSupport.GaussLegendre(16, a, b);
        for (var i = 0; i < y.Length; i++)
            for (var j = i + 1; j < y.Length; j++)
            {
                double p = k(y[i], y[j]), q = k(y[j], y[i]);
                if (Math.Abs(p - q) > 1e-14 * Math.Max(1, Math.Max(Math.Abs(p), Math.Abs(q)))) return false;
            }
        return true;
    }

    /// <summary>The leading eigenvalues of the Nyström matrix K(yᵢ, yⱼ) wⱼ at n points, ordered by modulus.</summary>
    internal static Complex[] EigenvaluesAt(Func<double, double, double> k, double a, double b, int n, int count, bool symmetric)
    {
        var (y, w) = IntegralSupport.GaussLegendre(n, a, b);
        var values = new double[n * n];
        for (var i = 0; i < n; i++)
            for (var j = 0; j < n; j++)
            {
                var entry = k(y[i], y[j]);
                if (!double.IsFinite(entry))
                    throw new IntegralRefusal(FunctionSpaceCodes.UnsupportedKernel, $"The kernel is not finite at ({IntegralSupport.G(y[i])}, {IntegralSupport.G(y[j])}).");
                values[i * n + j] = symmetric ? Math.Sqrt(w[i]) * entry * Math.Sqrt(w[j]) : entry * w[j];
            }
        var matrix = new DenseMatrix(n, n, values);
        Complex[] all;
        if (symmetric)
        {
            var eigen = DenseSpectral.SymmetricEigenSystem(matrix);
            if (!eigen.IsOk) throw new IntegralRefusal(FunctionSpaceCodes.ResourceLimited, $"The symmetric eigenvalue iteration did not finish: {eigen.Diagnostic}");
            all = [.. eigen.Value!.Values.Select(static v => new Complex(v, 0))];
        }
        else
        {
            var eigen = DenseSpectral.Eigenvalues(matrix);
            if (!eigen.IsOk) throw new IntegralRefusal(FunctionSpaceCodes.ResourceLimited, $"The eigenvalue iteration did not finish: {eigen.Diagnostic}");
            all = eigen.Value!;
        }
        return [.. all.OrderByDescending(static z => Math.Round(z.Magnitude, 12)).ThenByDescending(static z => z.Imaginary).Take(Math.Min(count, n))];
    }

    // ---- first kind -------------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// The first kind ∫ K(x, y) u(y) dy = g(x) is ill-posed and is refused without a Tikhonov parameter. With α &gt; 0 the regularized solution of
    /// (K*K + αI)u = K*g is computed by the Nyström method at 32 and 64 points and interpolated by u = (1/α) K*(g − Ku); it is labelled as regularized.
    /// </summary>
    public static IntegralOutcome<FredholmSolution> SolveFirstKind(ExpressionNode kernel, string x, string y, ExpressionNode right, double a, double b, double? alpha)
    {
        try
        {
            Validate(a, b, x, y);
            if (alpha is null)
                return IntegralOutcome<FredholmSolution>.Refuse(FunctionSpaceCodes.IllPosedFirstKind,
                    "An equation of the first kind is ill-posed: its solution does not depend continuously on the right-hand side. Give a Tikhonov parameter α > 0 for a regularized solution, or use tikhonov(K, x, y, g, a, b, n, rule) to have the parameter chosen by the discrepancy principle, GCV or the L-curve.");
            if (!double.IsFinite(alpha.Value) || alpha.Value <= 0)
                return IntegralOutcome<FredholmSolution>.Refuse(FunctionSpaceCodes.InvalidArgument, "The Tikhonov parameter α must be a positive real number.");
            var k = RealKernel(kernel, x, y, "The regularized first-kind route");
            var prepared = IntegralSupport.Prepare(right);
            if (IntegralSupport.IsComplex(prepared) || !DoubleFunction.TryCompile(prepared, x, out var g, out _))
                throw new IntegralRefusal(FunctionSpaceCodes.InvalidArgument, $"The right-hand side could not be evaluated as a real function of {x}.");
            var samples = IntegralSupport.SamplePoints(a, b);
            var coarse = Tikhonov(k, g, a, b, 32, alpha.Value);
            var fine = Tikhonov(k, g, a, b, 64, alpha.Value);
            var difference = samples.Max(t => Math.Abs(fine(t) - coarse(t)));
            // The discrepancy ‖Ku − g‖ at the sample points, by adaptive quadrature: it measures how far the regularized solution is from solving Ku = g.
            var discrepancy = samples.Max(t => Complex.Abs(IntegralSupport.Integrate(s => k(t, s) * fine(s), a, b, t) - g(t)));
            var notes = new List<string>
            {
                "Route: Nyström method at 32 and 64 Gauss–Legendre points for (K*K + αI)u = K*g, interpolated by u = (1/α) K*(g − Ku).",
                $"{FunctionSpaceCodes.Regularized}: this is the Tikhonov solution with α = {IntegralSupport.G(alpha.Value)}. It solves a nearby well-posed problem, not Ku = g; the discrepancy max |Ku − g| at 11 points is {IntegralSupport.G(discrepancy)}.",
                $"The two resolutions differ by {IntegralSupport.G(difference)} at 11 points; that difference is the error estimate of the regularized solution.",
                RigorousNote,
            };
            var status = double.IsFinite(difference) && double.IsFinite(discrepancy) ? ApproximationStatus.Estimate : ApproximationStatus.Unverified;
            return IntegralOutcome<FredholmSolution>.Ok(new("Tikhonov regularization", null, t => fine(t), true, [32, 64], [difference], double.NaN, difference, double.NaN, discrepancy), status, notes);
        }
        catch (IntegralRefusal refusal)
        {
            return IntegralOutcome<FredholmSolution>.Refuse(refusal.Code, refusal.Message);
        }
    }

    private static Func<double, double> Tikhonov(Func<double, double, double> k, Func<double, double> g, double a, double b, int n, double alpha)
    {
        var (y, w) = IntegralSupport.GaussLegendre(n, a, b);
        var kw = new double[n, n];
        var gv = new double[n];
        for (var i = 0; i < n; i++)
        {
            gv[i] = g(y[i]);
            if (!double.IsFinite(gv[i])) throw new IntegralRefusal(FunctionSpaceCodes.InvalidArgument, $"The right-hand side is not finite at {IntegralSupport.G(y[i])}.");
            for (var j = 0; j < n; j++)
            {
                kw[i, j] = k(y[i], y[j]) * w[j];
                if (!double.IsFinite(kw[i, j])) throw new IntegralRefusal(FunctionSpaceCodes.UnsupportedKernel, $"The kernel is not finite at ({IntegralSupport.G(y[i])}, {IntegralSupport.G(y[j])}).");
            }
        }
        // Normal equations of min ‖Au − g‖²_W + α‖u‖²_W with A = K W and W = diag(w): (Aᵀ W A + α W) u = Aᵀ W g.
        var normal = new double[n * n];
        var rhs = new double[n];
        for (var i = 0; i < n; i++)
        {
            for (var j = 0; j < n; j++)
            {
                var sum = 0.0;
                for (var l = 0; l < n; l++) sum += kw[l, i] * w[l] * kw[l, j];
                normal[i * n + j] = sum + (i == j ? alpha * w[i] : 0);
            }
            var r = 0.0;
            for (var l = 0; l < n; l++) r += kw[l, i] * w[l] * gv[l];
            rhs[i] = r;
        }
        var solved = new DenseMatrix(n, n, normal).Solve(rhs);
        if (!solved.IsOk) throw new IntegralRefusal(FunctionSpaceCodes.ResourceLimited, $"The regularized system could not be solved: {solved.Diagnostic}");
        var u = solved.Value!;
        var misfit = new double[n];
        for (var i = 0; i < n; i++)
        {
            var s = 0.0;
            for (var j = 0; j < n; j++) s += kw[i, j] * u[j];
            misfit[i] = gv[i] - s;
        }
        return t =>
        {
            var s = 0.0;
            for (var i = 0; i < n; i++) s += w[i] * k(y[i], t) * misfit[i];
            return s / alpha;
        };
    }
}
