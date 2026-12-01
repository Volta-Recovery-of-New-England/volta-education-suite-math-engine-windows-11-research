using System.Collections.Immutable;
using System.Globalization;
using VoltaMathEngine.Calculus;
using RFunc = VoltaMathEngine.Calculus.Amp.RFunc;
using VoltaMathEngine.DifferentialEquations.Analytic;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.FunctionSpaces;

/// <summary>
/// The eigenfunctions φ_1, …, φ_N of a regular Sturm–Liouville problem −(p y′)′ + q y = λ w y on [a, b] with separated end conditions, as an
/// orthogonal system in L²_w(a, b). <see cref="Weight"/> is w as an expression of <see cref="Variable"/>, used for the norm of f.
/// </summary>
internal sealed record SturmLiouvilleSystem(SturmLiouvilleProblem Problem, string Variable, ExpressionNode Weight, int Count, string Name);

/// <summary>
/// The coefficients c_n = ⟨f, φ_n⟩_w/‖φ_n‖²_w of f in the eigenfunctions of a Sturm–Liouville problem, with the eigenvalues, the computed squared
/// norms, ‖f‖²_w, the Bessel sum Σ c_n²‖φ_n‖²_w and its shortfall, and the computed departures from orthonormality.
/// </summary>
internal sealed record SturmLiouvilleExpansion(SturmLiouvilleSystem System, ImmutableArray<double> Eigenvalues, ImmutableArray<double> Coefficients,
    ImmutableArray<double> SquaredNorms, double NormSquared, double BesselSum, double Gap, double QuadratureError, double LargestOffDiagonal,
    double LargestNormalizationDefect, ApproximationStatus Status, ImmutableArray<string> Notes);

/// <summary>
/// Eigenfunction expansions for regular Sturm–Liouville problems. The eigenpairs come from <see cref="SturmLiouvilleSolver"/>, whose eigenfunctions
/// are sampled on a grid and interpolated by cubic Hermite pieces, so every inner product is integrated cell by cell on that grid. The results are
/// estimates: the eigenfunctions are numerical and no interval arithmetic is registered.
/// </summary>
internal static class SturmLiouvilleExpansions
{
    /// <summary>The largest number of eigenfunctions, the solver's own index limit.</summary>
    internal const int MaximumTerms = 20;

    internal const string SignNote = "Each φ_n is scaled to ‖φ_n‖_w = 1 and signed so that it rises from the left end: φ_n(a) > 0, or φ_n′(a) > 0 when the left end is Dirichlet. The sign of each coefficient follows that choice.";

    internal const string CompletenessNote = "The eigenfunctions of a regular Sturm–Liouville problem with separated end conditions form a complete orthogonal system in L²_w(a, b) (Coddington and Levinson, Theory of Ordinary Differential Equations), so Parseval's identity holds over all n and the shortfall through N is ‖f − S_N‖²_w.";

    private static string G(double value) => value.ToString("G6", CultureInfo.InvariantCulture);

    /// <summary>A name for the problem, such as "−(p y′)′ + q y = λ w y on [0, 1] with p = 1, q = 0, w = 1 + x".</summary>
    internal static string Describe(ExpressionNode p, ExpressionNode q, ExpressionNode w, Rational a, Rational b)
        => $"the Sturm–Liouville problem −(p y′)′ + q y = λ w y on [{a}, {b}] with p = {Ui.ReadableMathFormatter.Format(p)}, q = {Ui.ReadableMathFormatter.Format(q)} and w = {Ui.ReadableMathFormatter.Format(w)}";

    /// <summary>
    /// The system of the first <paramref name="count"/> eigenfunctions of −(p y′)′ + q y = λ w y on [a, b], where p, q and w are rational functions of
    /// <paramref name="x"/> with rational coefficients and a and b are exact rationals.
    /// </summary>
    internal static SturmLiouvilleSystem System(ExpressionNode p, ExpressionNode q, ExpressionNode w, string x, ExpressionNode a, ExpressionNode b,
        SturmLiouvilleBoundary left, SturmLiouvilleBoundary right, int count)
    {
        RFunc Coefficient(ExpressionNode node, string name) => AnalyticOperations.TryRationalFunction(node, x, out var value) ? value
            : throw new FunctionSpaceRefusal(FunctionSpaceCodes.InvalidArgument, $"The coefficient {name} of a Sturm–Liouville system must be a rational function of {x} with rational coefficients, such as 1 + {x} or 1/(1 + {x}^2).");
        Rational End(ExpressionNode node, string name) => Ex.TryRational(node, out var value) ? value
            : throw new FunctionSpaceRefusal(FunctionSpaceCodes.InvalidArgument, $"The {name} end of a Sturm–Liouville system must be an exact rational number; a singular or infinite end is not supported.");
        if (count < 1 || count > MaximumTerms)
            throw new FunctionSpaceRefusal(FunctionSpaceCodes.InvalidArgument, $"The number of eigenfunctions must be a whole number from 1 to {MaximumTerms}.");
        var (pf, qf, wf) = (Coefficient(p, "p"), Coefficient(q, "q"), Coefficient(w, "w"));
        var (lo, hi) = (End(a, "left"), End(b, "right"));
        return new(SturmLiouvilleProblem.Separated(pf, qf, wf, lo, hi, left, right), x, w, count, Describe(p, q, w, lo, hi));
    }

    /// <summary>An end condition: dirichlet (y = 0), neumann (p y′ = 0), or vector(c1, c2) with rational c1, c2 for the Robin condition c1 y + c2 p y′ = 0.</summary>
    internal static SturmLiouvilleBoundary Boundary(ExpressionNode node)
    {
        if (node is SymbolExpression symbol)
        {
            var name = symbol.Name.ToLowerInvariant();
            if (name == "dirichlet") return SturmLiouvilleBoundary.Dirichlet;
            if (name == "neumann") return SturmLiouvilleBoundary.Neumann;
        }
        if (node is FunctionExpression { Name: "vector", Arguments.Length: 2 } pair
            && Ex.TryRational(pair.Arguments[0], out var alpha1) && Ex.TryRational(pair.Arguments[1], out var alpha2)
            && new SturmLiouvilleBoundary(alpha1, alpha2) is { IsValid: true } robin)
            return robin;
        throw new FunctionSpaceRefusal(FunctionSpaceCodes.InvalidArgument,
            "An end condition must be dirichlet (the value is zero), neumann (the flux p y′ is zero), or vector(c1, c2) with rational c1 and c2, not both zero, for the Robin condition c1 y + c2 p y′ = 0.");
    }

    internal static SturmLiouvilleExpansion Expand(ExpressionNode f, SturmLiouvilleSystem system, int maximumPieces = PiecewiseIntegrals.DefaultMaximumPieces,
        int maximumPanels = PiecewiseIntegrals.DefaultMaximumPanels)
    {
        if (system.Count < 1 || system.Count > MaximumTerms)
            throw new FunctionSpaceRefusal(FunctionSpaceCodes.InvalidArgument, $"The number of eigenfunctions must be a whole number from 1 to {MaximumTerms}.");
        var problem = system.Problem;
        var x = system.Variable;

        // The problem is checked first: a request on a problem that is not regular is refused for that reason, whatever f is.
        var results = SturmLiouvilleSolver.SolveFirst(problem, system.Count);
        var last = results[^1];
        if (last.Disposition == SturmLiouvilleDisposition.Refused)
            throw new FunctionSpaceRefusal(RefusalCode(last.Refusal), last.Reason);
        if (last.Disposition == SturmLiouvilleDisposition.Blocked)
            throw new FunctionSpaceRefusal(FunctionSpaceCodes.EigenpairBlocked, $"Eigenpair number {results.Count}: {last.Reason}");
        var pairs = results.Select(result => result.Pair!).ToArray();

        var lower = Ex.Rat(problem.Left!.Value);
        var upper = Ex.Rat(problem.Right!.Value);
        var norm = FunctionNorms.Lp(f, x, lower, upper, new Rational(2, 1), system.Weight, maximumPieces, maximumPanels);
        if (!norm.IsMember) throw new FunctionSpaceRefusal(norm.Code ?? FunctionSpaceCodes.UndecidedMembership, "The function: " + norm.Message);
        var normSquared = norm.Value * norm.Value;

        var split = PiecewiseIntegrals.Split(Ex.Mul(f, system.Weight), x, lower, upper, maximumPieces);
        if (!split.Complete)
            throw new FunctionSpaceRefusal(FunctionSpaceCodes.ResourceLimited, "The breakpoints of f·w on the interval were not all found, so the quadrature cells cannot be aligned with them.");
        var pieces = new List<(double Lo, double Hi, Func<double, double> Body)>();
        foreach (var piece in split.Pieces)
        {
            if (!DoubleFunction.TryCompile(piece.Body, x, out var body, out var diagnostic))
                throw new FunctionSpaceRefusal(FunctionSpaceCodes.InvalidArgument, $"f·w could not be evaluated in floating point: {diagnostic}");
            pieces.Add((piece.Lo, piece.Hi, body));
        }
        var w = SturmLiouvilleNumerics.Evaluator(problem.W);
        var whole = new List<(double Lo, double Hi, Func<double, double> Body)> { (problem.A, problem.B, w) };

        var count = pairs.Length;
        var coefficients = new double[count];
        var squaredNorms = new double[count];
        var eigenvalues = new double[count];
        double quadratureError = 0, bessel = 0, defect = 0;
        for (var n = 0; n < count; n++)
        {
            var phi = pairs[n].Function;
            var (inner, innerError) = Cells(pieces, phi.Evaluate, phi.X);
            var (square, squareError) = Cells(whole, t => { var v = phi.Evaluate(t); return v * v; }, phi.X);
            if (!(square > 0) || !double.IsFinite(inner))
                throw new FunctionSpaceRefusal(FunctionSpaceCodes.ResourceLimited, $"The inner product with φ_{n + 1} did not give a finite value.");
            coefficients[n] = inner / square;
            squaredNorms[n] = square;
            eigenvalues[n] = pairs[n].Value;
            quadratureError += innerError + squareError;
            bessel += coefficients[n] * coefficients[n] * square;
            defect = Math.Max(defect, pairs[n].NormalizationDefect);
        }

        var offDiagonal = 0.0;
        for (var m = 0; m < count; m++)
            for (var n = m + 1; n < count; n++)
            {
                var (phiM, phiN) = (pairs[m].Function, pairs[n].Function);
                var grid = phiM.X.Concat(phiN.X).Distinct().Order().ToArray();
                var (entry, _) = Cells(whole, t => phiM.Evaluate(t) * phiN.Evaluate(t), grid);
                offDiagonal = Math.Max(offDiagonal, Math.Abs(entry) / Math.Sqrt(squaredNorms[m] * squaredNorms[n]));
            }

        var gap = normSquared - bessel;
        string? cancellation = null;
        if (gap <= OrthogonalExpansions.CancellationThreshold * normSquared)
        {
            // f lies almost in the span, so the subtraction keeps only rounding error; the shortfall is integrated directly instead.
            cancellation = string.Create(CultureInfo.InvariantCulture,
                $"Warning: ‖f‖²_w − Σ |c_n|²‖φ_n‖²_w cancelled to {gap:G3} against ‖f‖²_w = {normSquared:G6}, so the shortfall was computed directly as ‖f − S_N‖²_w.");
            gap = Residual(f, x, lower, upper, pairs, coefficients, w, maximumPieces);
        }
        var status = ApproximationStatuses.Weakest([norm.Status, ApproximationStatus.Estimate]);
        var notes = new List<string>(norm.Notes)
        {
            FunctionNorms.ConventionNote,
            $"Eigenvalues λ_1 to λ_{count}: {string.Join(", ", eigenvalues.Select(G))}. Each is index-certified by counting the zeros of its eigenfunction two ways and confirmed by two independent numerical routes.",
            SignNote,
            $"φ_n is sampled on a grid and interpolated by cubic Hermite pieces, so each inner product was integrated cell by cell on that grid by Gauss–Legendre quadrature, with double-exponential quadrature on the cells at the ends of each smooth piece of f·w; the estimated quadrature error is {G(quadratureError)}.",
            $"Computed orthogonality: the largest normalized off-diagonal entry of the Gram matrix of φ_1 to φ_{count} is {G(offDiagonal)}, and the largest departure of ‖φ_n‖²_w from 1 recorded by the solver is {G(defect)}. Each coefficient is divided by its computed ‖φ_n‖²_w.",
            string.Create(CultureInfo.InvariantCulture, $"Bessel's inequality: Σ |c_n|²‖φ_n‖²_w through N = {bessel:G15} ≤ ‖f‖²_w = {normSquared:G15}, short by {gap:G6}."),
            CompletenessNote,
            OrthogonalExpansions.UncertifiedNote,
        };
        if (cancellation is not null) notes.Add(cancellation);
        return new(system, [.. eigenvalues], [.. coefficients], [.. squaredNorms], normSquared, bessel, gap, quadratureError, offDiagonal, defect, status,
            [.. notes.Distinct(StringComparer.Ordinal)]);
    }

    /// <summary>‖f − S_N‖²_w with S_N = Σ c_n φ_n, integrated cell by cell on the union of the eigenfunction grids within each smooth piece of f.</summary>
    private static double Residual(ExpressionNode f, string x, ExpressionNode lower, ExpressionNode upper, SturmLiouvilleEigenpair[] pairs, double[] coefficients,
        Func<double, double> w, int maximumPieces)
    {
        var split = PiecewiseIntegrals.Split(f, x, lower, upper, maximumPieces);
        if (!split.Complete)
            throw new FunctionSpaceRefusal(FunctionSpaceCodes.ResourceLimited, "The breakpoints of f on the interval were not all found, so ‖f − S_N‖²_w cannot be integrated directly.");
        var grid = pairs.SelectMany(pair => pair.Function.X).Distinct().Order().ToArray();
        double partial(double t)
        {
            var sum = 0.0;
            for (var n = 0; n < pairs.Length; n++) sum += coefficients[n] * pairs[n].Function.Evaluate(t);
            return sum;
        }
        var pieces = new List<(double Lo, double Hi, Func<double, double> Body)>();
        foreach (var piece in split.Pieces)
        {
            if (!DoubleFunction.TryCompile(piece.Body, x, out var body, out var diagnostic))
                throw new FunctionSpaceRefusal(FunctionSpaceCodes.InvalidArgument, $"f could not be evaluated in floating point: {diagnostic}");
            pieces.Add((piece.Lo, piece.Hi, t => { var r = body(t) - partial(t); return r * r * w(t); }));
        }
        return Cells(pieces, static _ => 1, grid).Value;
    }

    /// <summary>The code a refusal of the problem itself is reported under.</summary>
    private static string RefusalCode(SturmLiouvilleRefusal refusal) => refusal switch
    {
        SturmLiouvilleRefusal.SingularEndpoint or SturmLiouvilleRefusal.InfiniteInterval or SturmLiouvilleRefusal.PoleInInterval or SturmLiouvilleRefusal.NotPositive
            or SturmLiouvilleRefusal.LimitClassificationOutOfScope => FunctionSpaceCodes.UnsupportedDomain,
        _ => FunctionSpaceCodes.InvalidArgument,
    };

    /// <summary>
    /// Σ over the pieces of ∫ g·φ over the piece, split at every node of <paramref name="grid"/> inside it. φ is a cubic on each grid cell, so an
    /// interior cell takes 5-point Gauss–Legendre on its two halves, with the difference from the rule on the whole cell as the error estimate; the
    /// cells that touch a piece end take double-exponential quadrature, which also integrates an end singularity of g.
    /// </summary>
    private static (double Value, double Error) Cells(IReadOnlyList<(double Lo, double Hi, Func<double, double> Body)> pieces, Func<double, double> phi, double[] grid)
    {
        double total = 0, error = 0;
        foreach (var (lo, hi, body) in pieces)
        {
            var cuts = new List<double> { lo };
            foreach (var node in grid) if (node > lo && node < hi) cuts.Add(node);
            cuts.Add(hi);
            double integrand(double t) { var g = body(t); return g == 0 ? 0 : g * phi(t); }
            for (var i = 0; i + 1 < cuts.Count; i++)
            {
                var (u, v) = (cuts[i], cuts[i + 1]);
                if (!(v > u)) continue;
                if (i == 0 || i + 2 == cuts.Count)
                {
                    var q = QuadratureRules.DoubleExponential(integrand, u, v, 1e-13);
                    if (!double.IsFinite(q.Value))
                        throw new FunctionSpaceRefusal(FunctionSpaceCodes.ResourceLimited, "An end cell of the quadrature did not give a finite value.");
                    total += q.Value;
                    error += q.ErrorEstimate;
                    continue;
                }
                var one = SturmLiouvilleSolver.GaussLegendre(integrand, u, v, 1);
                var two = SturmLiouvilleSolver.GaussLegendre(integrand, u, v, 2);
                total += two;
                error += Math.Abs(two - one);
            }
        }
        return (total, error);
    }
}
