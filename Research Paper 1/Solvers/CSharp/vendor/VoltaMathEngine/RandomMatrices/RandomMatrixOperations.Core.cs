using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.SpecialFunctions;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Ui;

namespace VoltaMathEngine.RandomMatrices;

internal static partial class RandomMatrixOperations
{
    internal const string EnsembleName = "random-matrix-ensemble";
    internal const string SampleName = "random-matrix-sample";
    internal const string SemicircleName = "semicircle-law";
    internal const string MarchenkoPasturName = "marchenko-pastur-law";
    internal const string KsName = "spectral-ks-distance";
    internal const string MehtaName = "mehta-integral";
    internal const string LogDensityName = "dyson-log-density";
    internal const string ExpectationName = "dyson-expectation";
    internal const string GasName = "dyson-gas-sample";
    internal const string KernelName = "correlation-kernel";
    internal const string CorrelationName = "correlation-function";
    internal const string ProjectionName = "projection-kernel-check";
    internal const string CountName = "counting-statistics";
    internal const string FredholmName = "fredholm-determinant";
    internal const string TracyWidomName = "tracy-widom";
    internal const string TwBetaName = "tracy-widom-beta";
    internal const string PainleveName = "painleve-ii";

    /// <summary>The largest dense matrix the sampler would build.</summary>
    internal const int DenseCap = 4000;

    private static IEnumerable<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> CoreCalls =>
    [
        (EnsembleName, "The parameters and exact moment identities of a classical ensemble: rmensemble(goe|gue|gse, N), rmensemble(wishart, p, n) or rmensemble(jacobi, p, n1, n2)", (e, _) => Guard(e, EnsembleName, "rmensemble", 1, 4, Ensemble)),
        (SampleName, "Draws eigenvalues of a classical ensemble; needs a seeded random number generator: rmsample(goe|gue|gse, N, seed), rmsample(wishart, p, n, seed) or rmsample(jacobi, p, n1, n2, seed)", (e, _) => Guard(e, SampleName, "rmsample", 2, 5, Sample)),
        (SemicircleName, "Wigner's semicircle law of variance σ²: semicircle(pdf, x), semicircle(cdf, x), semicircle(moment, k) or semicircle(support), with an optional variance last", (e, _) => Guard(e, SemicircleName, "semicircle", 1, 3, Semicircle)),
        (MarchenkoPasturName, "The Marchenko–Pastur law of XXᵀ/n with ratio c = p/n: marchenkopastur(pdf, x, c), marchenkopastur(cdf, x, c), marchenkopastur(moment, k, c) or marchenkopastur(support, c), with an optional variance last", (e, _) => Guard(e, MarchenkoPasturName, "marchenkopastur", 2, 4, MarchenkoPastur)),
        (KsName, "The Kolmogorov distance of a spectrum from its limit law, with √N times it and the count outside the support: rmks(vector(λ), semicircle) or rmks(vector(λ), mp, c), with an optional variance last", (e, _) => Guard(e, KsName, "rmks", 2, 4, KolmogorovCall)),
        (MehtaName, "The Mehta integral ∫Π|xᵢ − xⱼ|^β e^(−Σxᵢ²/2) dx, exact when β is a whole number: mehta(N, β), or mehta(N, β, ordered) for ordered points", (e, _) => Guard(e, MehtaName, "mehta", 2, 3, Mehta)),
        (LogDensityName, "The logarithm of the joint eigenvalue density Π|λᵢ − λⱼ|^β e^(−(β/4)Σλᵢ²)/Z at given points: dysonlogdensity(vector(λ), β), or with ordered", (e, _) => Guard(e, LogDensityName, "dysonlogdensity", 2, 3, LogDensity)),
        (ExpectationName, "The expectation of a linear statistic Σf(λᵢ) under the Gaussian β-ensemble by tensor Gauss–Hermite quadrature: dysonexpect(f(x), N, β) for even β and N ≤ 4", (e, _) => Guard(e, ExpectationName, "dysonexpect", 3, 3, Expectation)),
        (GasName, "Samples the Dyson log-gas by Metropolis; needs a seeded random number generator: dysongas(N, β, steps, seed)", (e, _) => Guard(e, GasName, "dysongas", 2, 4, Gas)),
        (KernelName, "A correlation kernel K(x, y): rmkernel(hermite(N), x, y) for the GUE, rmkernel(sine, x, y) or rmkernel(airy, x, y)", (e, _) => Guard(e, KernelName, "rmkernel", 3, 3, KernelCall)),
        (CorrelationName, "The n-point correlation function det[K(xᵢ, xⱼ)] of a determinantal process: rmcorrelation(kernel, vector(x))", (e, _) => Guard(e, CorrelationName, "rmcorrelation", 2, 2, Correlation)),
        (ProjectionName, "Checks that the GUE kernel K_N is a rank-N projection, Tr K = N and K² = K, on a quadrature grid: rmprojection(N)", (e, _) => Guard(e, ProjectionName, "rmprojection", 1, 1, Projection)),
        (CountName, "The mean and variance of the number of points in an interval and the probability that it is empty, from a kernel: rmcount(kernel, a, b)", (e, _) => Guard(e, CountName, "rmcount", 3, 3, Count)),
        (FredholmName, "The Fredholm determinant det(I − K) on an interval by Gauss–Legendre quadrature (Bornemann): fredholmdet(K, a, b) for a kernel sine, airy, hermite(N) or an expression in x and y, with an optional node count or logdet", (e, _) => Guard(e, FredholmName, "fredholmdet", 3, 4, FredholmCall)),
        (TracyWidomName, "The Tracy–Widom distribution for β = 1 or 2 from a Fredholm determinant, checked against Painlevé II: tracywidom(β, cdf, s), tracywidom(β, pdf, s), tracywidom(β, quantile, p) or tracywidom(β, moments)", (e, _) => Guard(e, TracyWidomName, "tracywidom", 2, 3, TracyWidomCall)),
        (TwBetaName, "The Tracy–Widom law for β = 1, 2 or 4 in the edge normalization of the tridiagonal model, from Painlevé II: twbeta(β, s), twbeta(β, s, pdf) or twbeta(β, moments)", (e, _) => Guard(e, TwBetaName, "twbeta", 2, 3, TwBeta)),
        (PainleveName, "The Hastings–McLeod solution of Painlevé II q″ = xq + 2q³, q ~ Ai at +∞, with its error bound and checks: painleve2(x), or painleve2(x, tolerance)", (e, _) => Guard(e, PainleveName, "painleve2", 1, 2, Painleve)),
    ];

    // ---- shared readers ----------------------------------------------------------------------------------------------------------------------------

    private static bool IsInfinite(ExpressionNode node)
        => node is SymbolExpression { Name: "infinity" or "inf" or "oo" or "∞" }
           || (NumericalOperations.TryConstant(node, out var v) && double.IsPositiveInfinity(v));

    /// <summary>The ensemble named by a word or by β: 1 = GOE, 2 = GUE, 4 = GSE.</summary>
    private static int ClassicalBeta(ExpressionNode node)
    {
        if (IsWord(node, "goe")) return 1;
        if (IsWord(node, "gue")) return 2;
        if (IsWord(node, "gse")) return 4;
        var beta = Beta(node);
        if (beta is not (1 or 2 or 4))
            throw Refuse(RandomMatrixCodes.BetaNotClassical, $"β = {G(beta)}: the dense classical ensembles exist for β = 1, 2 and 4 only. Other β are the tridiagonal β-ensembles (betaensemble).");
        return (int)beta;
    }

    private static string EnsembleLabel(int beta) => beta switch { 1 => "GOE", 2 => "GUE", _ => "GSE" };

    private static ExpressionNode Exact(Rational value) => Ex.Rat(value);

    private static Rational ReadRational(ExpressionNode node, string what)
        => Ex.TryRational(node, out var value) ? value : throw Refuse(RandomMatrixCodes.InvalidArgument, $"The {what} must be an exact rational number for an exact result.");

    // ---- classical ensembles -----------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult Ensemble(FunctionExpression f)
    {
        var a = f.Arguments;
        if (IsWord(a[0], "wishart", "laguerre"))
        {
            if (a.Length != 3) throw Refuse(RandomMatrixCodes.InvalidArgument, "rmensemble(wishart, p, n) takes the dimension p and the sample size n.");
            var p = Whole(a[1], "dimension p", 1, 1_000_000);
            var n = Whole(a[2], "sample size n", 1, 1_000_000);
            var c = new Rational(p, n);
            var (lo, hi) = Laws.MpEdges(c.ToDouble(), 1);
            var notes = new List<string?>
            {
                $"W = XXᵀ/n with X a p×n matrix of independent standard Gaussians (complex for β = 2). E Tr W = p exactly, since E (XXᵀ)ᵢᵢ = n.",
                $"The ratio c = p/n = {c}; the Marchenko–Pastur limit has support [{G(lo)}, {G(hi)}].",
                p > n ? $"{RandomMatrixCodes.SingularWishart}: p > n, so W has rank n and p − n = {p - n} eigenvalues are exactly zero, a point mass 1 − n/p = {Rational.One - new Rational(n, p)} reported, not hidden." : null,
                p == n ? "p = n: the smallest eigenvalue density blows up at the hard edge 0; the Marchenko–Pastur density has an x^(−1/2) singularity there." : null,
                p > DenseCap ? $"{RandomMatrixCodes.DenseTooLarge}: a dense sample would need a {p}×{p} eigensolve, above the cap of {DenseCap}." : null,
            };
            return Report(EnsembleName, Exact(new Rational(p, 1)), ApproximationStatus.Exact, notes);
        }
        if (IsWord(a[0], "jacobi", "manova"))
        {
            if (a.Length != 4) throw Refuse(RandomMatrixCodes.InvalidArgument, "rmensemble(jacobi, p, n1, n2) takes the dimension and the two sample sizes.");
            var p = Whole(a[1], "dimension p", 1, 1_000_000);
            var n1 = Whole(a[2], "first sample size n1", 1, 1_000_000);
            var n2 = Whole(a[3], "second sample size n2", 1, 1_000_000);
            if (n1 + n2 < p) throw Refuse(RandomMatrixCodes.SingularWishart, $"n1 + n2 = {n1 + n2} < p = {p}, so A + B is singular and A(A + B)⁻¹ is not defined.");
            var mean = new Rational(n1, n1 + n2);
            var notes = new List<string?>
            {
                "A ~ Wishart_p(n1) and B ~ Wishart_p(n2) independent; the eigenvalues of A(A + B)⁻¹ lie in [0, 1].",
                $"Mean eigenvalue n1/(n1 + n2) = {mean} exactly: A + B = Σ xᵢxᵢᵀ over n1 + n2 exchangeable columns, so each E Tr xᵢxᵢᵀ(A + B)⁻¹ is p/(n1 + n2), and A takes n1 of them.",
                n1 < p || n2 < p ? $"{RandomMatrixCodes.SingularWishart}: n1 < p or n2 < p, so A or B is singular and the eigenvalues have atoms at 0 or 1; the joint density of the Jacobi ensemble does not apply." : null,
            };
            return Report(EnsembleName, Exact(mean), ApproximationStatus.Exact, notes);
        }
        var beta = ClassicalBeta(a[0]);
        var (off, diag) = beta switch
        {
            1 => (new Rational(1, 1), new Rational(2, 1)),
            2 => (new Rational(1, 1), new Rational(1, 1)),
            _ => (new Rational(1, 1), new Rational(1, 2)),
        };
        var construction = beta switch
        {
            1 => "GOE: real symmetric (A + Aᵀ)/√2, off-diagonal N(0, 1), diagonal N(0, 2).",
            2 => "GUE: complex Hermitian (A + A†)/2, E|Hᵢⱼ|² = 1 off the diagonal (real and imaginary parts N(0, ½)), diagonal N(0, 1).",
            _ => "GSE: quaternion self-dual, E|qᵢⱼ|² = 1 (four components N(0, ¼)), diagonal real N(0, ½); as a 2N×2N complex Hermitian matrix every eigenvalue is a Kramers pair, and the N distinct values are returned.",
        };
        var common = new List<string?>
        {
            construction,
            $"Matrix density ∝ exp(−(β/4) Tr H²), eigenvalue density ∝ Π|λᵢ − λⱼ|^β exp(−(β/4)Σλᵢ²) with β = {beta}; normalization tag conv=beta-quarter. λ/√N has the semicircle law on [−2, 2].",
            $"Off-diagonal variance {off}, diagonal variance {diag}, edge 2.",
        };
        if (a.Length == 1) return Report(EnsembleName, Vector(Exact(off), Exact(diag), Ex.Int(2)), ApproximationStatus.Exact, common);
        if (a.Length != 2) throw Refuse(RandomMatrixCodes.InvalidArgument, "rmensemble(goe|gue|gse, N) takes one size.");
        var nn = Whole(a[1], "size N", 1, 1_000_000);
        var identity = new Rational(2 * nn, beta) + new Rational((long)nn * (nn - 1), 1);
        common.Add($"E Σλᵢ² = E Tr H² = 2N/β + N(N − 1) = {identity} for N = {nn}: N diagonal entries of variance 2/β and N(N − 1) off-diagonal ones of variance 1. This identity checks the second moment only.");
        if (nn > DenseCap) common.Add($"{RandomMatrixCodes.DenseTooLarge}: N = {nn} is above the dense cap {DenseCap}; samples of this size need the tridiagonal model (betaensemble).");
        return Report(EnsembleName, Exact(identity), ApproximationStatus.Exact, common);
    }

    private static SymbolicResult Sample(FunctionExpression f)
    {
        var a = f.Arguments;
        if (IsWord(a[0], "wishart", "laguerre"))
        {
            var p = Whole(a[1], "dimension p", 1, 1_000_000);
            if (a.Length < 3) throw Refuse(RandomMatrixCodes.InvalidArgument, "rmsample(wishart, p, n, seed) needs the sample size n.");
            var n = Whole(a[2], "sample size n", 1, 1_000_000);
            if (p > DenseCap) throw Refuse(RandomMatrixCodes.DenseTooLarge, $"p = {p} is above the dense cap {DenseCap}.");
            throw NoGenerator($"A Wishart sample (p = {p}, n = {n}{(p > n ? $", rank {n} with {p - n} exact zeros" : "")})");
        }
        if (IsWord(a[0], "jacobi", "manova"))
        {
            if (a.Length < 4) throw Refuse(RandomMatrixCodes.InvalidArgument, "rmsample(jacobi, p, n1, n2, seed) needs both sample sizes.");
            var p = Whole(a[1], "dimension p", 1, 1_000_000);
            var n1 = Whole(a[2], "first sample size n1", 1, 1_000_000);
            var n2 = Whole(a[3], "second sample size n2", 1, 1_000_000);
            if (n1 < p || n2 < p) throw Refuse(RandomMatrixCodes.SingularWishart, $"n1 = {n1} or n2 = {n2} is below p = {p}, outside the regime where the Jacobi density exists.");
            if (p > DenseCap) throw Refuse(RandomMatrixCodes.DenseTooLarge, $"p = {p} is above the dense cap {DenseCap}.");
            throw NoGenerator($"A Jacobi sample (p = {p}, n1 = {n1}, n2 = {n2})");
        }
        var beta = ClassicalBeta(a[0]);
        var size = Whole(a[1], "size N", 1, int.MaxValue);
        if (size > DenseCap) throw Refuse(RandomMatrixCodes.DenseTooLarge, $"N = {size} is above the dense cap {DenseCap}; larger samples need the tridiagonal model.");
        throw NoGenerator($"A {EnsembleLabel(beta)} sample of size {size}");
    }

    // ---- limit laws --------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult Semicircle(FunctionExpression f)
    {
        var a = f.Arguments;
        var mode = Word(a[0], "first argument", "pdf", "cdf", "moment", "support");
        var arity = mode == "support" ? 1 : 2;
        if (a.Length < arity || a.Length > arity + 1) throw Refuse(RandomMatrixCodes.InvalidArgument, $"semicircle({mode}{(arity == 2 ? ", x" : "")}) takes an optional variance after it.");
        var varNode = a.Length > arity ? a[arity] : Ex.Int(1);
        var variance = Real(varNode, "variance σ²");
        if (variance <= 0) throw Refuse(RandomMatrixCodes.InvalidArgument, "The variance must be positive.");
        var sigma = Math.Sqrt(variance);
        var law = $"semicircle of variance {G(variance)} on [{G(-2 * sigma)}, {G(2 * sigma)}]";
        switch (mode)
        {
            case "support":
                return Report(SemicircleName, Vector(Num(-2 * sigma), Num(2 * sigma)), Ex.TryRational(varNode, out var vr) && vr == Rational.One ? ApproximationStatus.Exact : ApproximationStatus.Numerical, [$"The support of the {law}."]);
            case "pdf":
                {
                    var x = Real(a[1], "point x");
                    return Report(SemicircleName, Num(Laws.SemicirclePdf(x, variance)), ApproximationStatus.Numerical, [$"√(4σ² − x²)/(2πσ²) for the {law}."]);
                }
            case "cdf":
                {
                    var x = Real(a[1], "point x");
                    return Report(SemicircleName, Num(Laws.SemicircleCdf(x, variance)), ApproximationStatus.Numerical,
                        [$"Closed form ½ + t√(4 − t²)/(4π) + arcsin(t/2)/π with t = x/σ, for the {law}."]);
                }
            default:
                {
                    var k = Whole(a[1], "moment order k", 0, 400);
                    if (Ex.TryRational(varNode, out var v))
                    {
                        var m = Laws.SemicircleMoment(k, v);
                        return Report(SemicircleName, Exact(m), ApproximationStatus.Exact,
                            [k % 2 == 1 ? "Odd moments vanish by symmetry." : $"m_{k} = σ^{k} C_{k / 2} with the Catalan number C_{k / 2} = {Laws.Catalan(k / 2)}."]);
                    }
                    var value = k % 2 == 1 ? 0 : (double)Laws.Catalan(k / 2) * Math.Pow(variance, k / 2);
                    return Report(SemicircleName, Num(value), ApproximationStatus.Numerical, [$"m_{k} = σ^{k} C_{k / 2}; the variance is not rational, so the power is in floating point."]);
                }
        }
    }

    private static SymbolicResult MarchenkoPastur(FunctionExpression f)
    {
        var a = f.Arguments;
        var mode = Word(a[0], "first argument", "pdf", "cdf", "moment", "support", "atom");
        var arity = mode is "support" or "atom" ? 2 : 3;
        if (a.Length < arity || a.Length > arity + 1) throw Refuse(RandomMatrixCodes.InvalidArgument, $"marchenkopastur({mode}, …) takes {(arity == 3 ? "a point and the ratio c" : "the ratio c")}, then an optional variance.");
        var cNode = a[arity - 1];
        var c = Real(cNode, "ratio c = p/n");
        if (c <= 0) throw Refuse(RandomMatrixCodes.InvalidRatio, $"c = {G(c)}: the ratio p/n must be positive.");
        var varNode = a.Length > arity ? a[arity] : Ex.Int(1);
        var variance = Real(varNode, "variance σ²");
        if (variance <= 0) throw Refuse(RandomMatrixCodes.InvalidArgument, "The variance must be positive.");
        var (lo, hi) = Laws.MpEdges(c, variance);
        var atom = Laws.MpAtom(c);
        var notes = new List<string?>
        {
            $"W = XXᵀ/n with entries of variance σ² = {G(variance)}, c = p/n = {G(c)}: support [{G(lo)}, {G(hi)}].",
            c > 1 ? $"{RandomMatrixCodes.AtomAtZero}: c > 1, so the law has an atom of mass 1 − 1/c = {G(atom)} at 0 and the continuous part carries mass 1/c." : null,
            c == 1 ? "c = 1: the lower edge is 0 and the density has an x^(−1/2) singularity there; the quadrature uses the θ-substitution, which removes it." : null,
        };
        switch (mode)
        {
            case "support":
                return Report(MarchenkoPasturName, Vector(Num(lo), Num(hi)), ApproximationStatus.Numerical, notes);
            case "atom":
                if (Ex.TryRational(cNode, out var cr))
                    return Report(MarchenkoPasturName, Exact(cr > Rational.One ? Rational.One - Rational.One / cr : Rational.Zero), ApproximationStatus.Exact, notes);
                return Report(MarchenkoPasturName, Num(atom), ApproximationStatus.Numerical, notes);
            case "pdf":
                {
                    var x = Real(a[1], "point x");
                    notes.Insert(0, "Density of the continuous part √((b − x)(x − a))/(2π c σ² x).");
                    return Report(MarchenkoPasturName, Num(Laws.MpPdf(x, c, variance)), ApproximationStatus.Numerical, notes);
                }
            case "cdf":
                {
                    var x = Real(a[1], "point x");
                    var (value, error) = Laws.MpCdf(x, c, variance);
                    if (error > Laws.QuadratureTolerance)
                        throw Refuse(RandomMatrixCodes.EndpointDegraded, $"The 60- and 120-node θ-substituted rules differ by {G(error)} > 10⁻¹⁰, so no CDF value is returned.");
                    notes.Insert(0, $"Quadrature in θ after x = m + h cos θ, 60 and 120 Gauss–Legendre nodes, difference {G(error)}.");
                    return Report(MarchenkoPasturName, Num(value), ApproximationStatus.Numerical, notes);
                }
            default:
                {
                    var k = Whole(a[1], "moment order k", 0, 200);
                    if (Ex.TryRational(cNode, out var cq) && Ex.TryRational(varNode, out var vq))
                    {
                        notes.Insert(0, $"m_{k} = σ^{2 * k} Σ_(j<{k}) c^j binom({k}, j) binom({k - 1}, j)/(j + 1), the Narayana sum, in exact arithmetic; the atom at 0 adds nothing for k ≥ 1.");
                        return Report(MarchenkoPasturName, Exact(Laws.MpMoment(k, cq, vq)), ApproximationStatus.Exact, notes);
                    }
                    notes.Insert(0, "The Narayana sum in floating point, since c or σ² is not rational.");
                    return Report(MarchenkoPasturName, Num(Laws.MpMoment(k, c, variance)), ApproximationStatus.Numerical, notes);
                }
        }
    }

    private static SymbolicResult KolmogorovCall(FunctionExpression f)
    {
        var a = f.Arguments;
        var sample = Reals(a[0], "spectrum");
        var n = sample.Length;
        Laws.Ks ks;
        string law;
        if (IsWord(a[1], "semicircle", "wigner"))
        {
            if (a.Length > 3) throw Refuse(RandomMatrixCodes.InvalidArgument, "rmks(vector(λ), semicircle) takes an optional variance.");
            var variance = a.Length == 3 ? Real(a[2], "variance σ²") : 1;
            if (variance <= 0) throw Refuse(RandomMatrixCodes.InvalidArgument, "The variance must be positive.");
            var sigma = Math.Sqrt(variance);
            ks = Laws.Kolmogorov(sample, x => Laws.SemicircleCdf(x, variance), -2 * sigma, 2 * sigma, sigma * Math.Pow(n, -2.0 / 3));
            law = $"the semicircle of variance {G(variance)}";
        }
        else if (IsWord(a[1], "mp", "marchenkopastur"))
        {
            if (a.Length < 3) throw Refuse(RandomMatrixCodes.InvalidArgument, "rmks(vector(λ), mp, c) needs the ratio c.");
            var c = Real(a[2], "ratio c = p/n");
            if (c <= 0) throw Refuse(RandomMatrixCodes.InvalidRatio, $"c = {G(c)}: the ratio must be positive.");
            var variance = a.Length == 4 ? Real(a[3], "variance σ²") : 1;
            if (variance <= 0) throw Refuse(RandomMatrixCodes.InvalidArgument, "The variance must be positive.");
            var (lo, hi) = Laws.MpEdges(c, variance);
            // Johnstone's edge scale for p = N eigenvalues and n = p/c samples, in units of XXᵀ/n.
            var nSamples = n / c;
            var scale = variance * (Math.Sqrt(nSamples) + Math.Sqrt(n)) * Math.Pow(1 / Math.Sqrt(nSamples) + 1 / Math.Sqrt(n), 1.0 / 3) / nSamples;
            ks = Laws.Kolmogorov(sample, x => Laws.MpCdf(x, c, variance).Value, lo, hi, scale, c > 1 ? x => Math.Abs(x) < 1e-10 : null);
            law = $"the Marchenko–Pastur law with c = {G(c)}";
        }
        else throw Refuse(RandomMatrixCodes.InvalidArgument, "The law must be semicircle or mp.");
        var notes = new List<string?>
        {
            $"Kolmogorov distance of the {n} values from {law}: max over the sorted values of max(i/N − F(xᵢ), F(xᵢ) − (i − 1)/N) = {G(ks.Distance)}; √N·KS = {G(ks.ScaledDistance)}.",
            "No p-value is given: eigenvalues of one matrix are not independent, so the Kolmogorov–Smirnov null distribution does not apply.",
            $"{ks.Outside} value(s) lie outside the support.",
            ks.OutsideBeyondFluctuation > 0
                ? $"{RandomMatrixCodes.OutsideSupport}: {ks.OutsideBeyondFluctuation} value(s) lie more than four edge fluctuation scales ({G(ks.FluctuationScale)} each, of order N^(−2/3)) outside the support; flag for the outlier analysis, not an error."
                : null,
        };
        return Report(KsName, Vector(Num(ks.Distance), Num(ks.ScaledDistance), Ex.Int(ks.Outside)), ApproximationStatus.Numerical, notes);
    }

    // ---- the Mehta integral and the Dyson gas ------------------------------------------------------------------------------------------------------

    private static SymbolicResult Mehta(FunctionExpression f)
    {
        var a = f.Arguments;
        var n = Whole(a[0], "number of points N", 1, 170);
        var beta = Beta(a[1]);
        var ordered = a.Length == 3 && (IsWord(a[2], "ordered") ? true : throw Refuse(RandomMatrixCodes.InvalidArgument, "The third argument may only be ordered."));
        var logValue = DysonGas.LogMehta(n, beta);
        if (ordered) logValue -= RealSpecialFunctions.LogGamma(n + 1);
        var value = Math.Exp(logValue);
        var notes = new List<string?>
        {
            $"∫_(ℝ^N) Π_(i<j)|xᵢ − xⱼ|^β e^(−Σxᵢ²/2) dx = (2π)^(N/2) Π_(j=1)^N Γ(1 + jβ/2)/Γ(1 + β/2) (Mehta; Livan, Novaes and Vivo eq. 2.16) for N = {n}, β = {G(beta)}{(ordered ? ", divided by N! for ordered points" : "")}.",
            $"In the weight e^(−(β/4)Σλ²) of the ensembles the normalization is this times (2/β)^(N/2 + βN(N−1)/4): log Z = {G16(DysonGas.LogZ(n, beta) - (ordered ? RealSpecialFunctions.LogGamma(n + 1) : 0))}.",
            $"Floating-point value {G16(value)}.",
        };
        // Independent checks by quadrature for small N.
        if (n == 2)
        {
            var q = DysonGas.TwoPointQuadrature(beta) / (ordered ? 2 : 1);
            notes.Add($"Check by quadrature in u = (x − y)/√2 with the kink at u = 0 kept at an end of the rule: {G16(q)}, relative difference {G(Math.Abs(q - value) / value)}.");
        }
        if (n == 3 && beta == Math.Floor(beta) && beta % 2 == 0 && beta <= 12)
        {
            var (_, z) = DysonGas.TensorExpectation(3, beta, 12 + (int)beta, _ => 1);
            // The tensor rule integrates in the weight exp(−(β/4)λ²); convert back to exp(−x²/2).
            var mehtaFromTensor = z / Math.Pow(2 / beta, 1.5 + beta * 3 * 2 / 4.0) / (ordered ? 6 : 1);
            notes.Add($"Check by the {12 + (int)beta}³-node Gauss–Hermite tensor rule, exact for this polynomial integrand: {G16(mehtaFromTensor)}, relative difference {G(Math.Abs(mehtaFromTensor - value) / value)}.");
        }
        else if (n == 3 && beta % 2 != 0) notes.Add($"{RandomMatrixCodes.NonsmoothIntegrand}: for odd or non-integer β, |Δ|^β has kinks, so the Gauss–Hermite check is not used.");
        var exact = DysonGas.ExactMehta(n, beta);
        if (exact is { } e)
        {
            var coefficient = e.Coefficient;
            if (ordered) { BigInteger nf = BigInteger.One; for (var i = 2; i <= n; i++) nf *= i; coefficient = coefficient / new Rational(nf, 1); }
            ExpressionNode node = Ex.Rat(coefficient * new Rational(BigInteger.Pow(2, e.TwoHalves / 2), 1));
            if (e.TwoHalves % 2 == 1) node = Ex.Mul(node, Ex.Fn("sqrt", Ex.Int(2)));
            if (e.PiHalves / 2 > 0) node = Ex.Mul(node, Ex.Pow(Ex.Sym("pi"), e.PiHalves / 2));
            if (e.PiHalves % 2 == 1) node = Ex.Mul(node, Ex.Fn("sqrt", Ex.Sym("pi")));
            notes.Insert(1, "β is a whole number, so every Γ(1 + jβ/2) is a factorial or a half-integer value r√π, and the integral is exact.");
            return Report(MehtaName, node, ApproximationStatus.Exact, notes);
        }
        return Report(MehtaName, Num(value), ApproximationStatus.Numerical, notes);
    }

    private static SymbolicResult LogDensity(FunctionExpression f)
    {
        var a = f.Arguments;
        var x = Reals(a[0], "points", 170);
        var beta = Beta(a[1]);
        var ordered = a.Length == 3 && (IsWord(a[2], "ordered") ? true : throw Refuse(RandomMatrixCodes.InvalidArgument, "The third argument may only be ordered."));
        var value = DysonGas.LogDensity(x, beta);
        if (ordered && double.IsFinite(value)) value += RealSpecialFunctions.LogGamma(x.Length + 1);
        var notes = new List<string?>
        {
            $"log of Π|λᵢ − λⱼ|^β e^(−(β/4)Σλᵢ²)/Z for N = {x.Length}, β = {G(beta)}, with Z from the Mehta integral; {(ordered ? "ordered points (Z divided by N!)" : "unordered points")}.",
            double.IsNegativeInfinity(value) ? $"{RandomMatrixCodes.CoincidentPoints}: two points coincide, so the density is 0 and its logarithm is −∞; returned as such, not clipped." : null,
        };
        return Report(LogDensityName, Num(value), ApproximationStatus.Numerical, notes);
    }

    private static SymbolicResult Expectation(FunctionExpression f)
    {
        var a = f.Arguments;
        var n = Whole(a[1], "number of points N", 1, 20);
        var beta = Beta(a[2]);
        Func<double, double> g;
        var label = "Σ f(λᵢ)";
        var squares = IsWord(a[0], "sumsq");
        if (squares) { g = x => x * x; label = "Σλᵢ²"; }
        else if (!DoubleFunction.TryCompile(a[0], "x", out g, out _))
            throw Refuse(RandomMatrixCodes.InvalidArgument, "The observable must be an expression in x, applied to each eigenvalue and summed, or sumsq.");
        if (beta != Math.Floor(beta) || beta % 2 != 0)
            throw Refuse(RandomMatrixCodes.NonsmoothIntegrand, $"β = {G(beta)} is not an even whole number, so |Δ|^β is not a polynomial and the Gauss–Hermite rule is not exact. The Metropolis route for such β needs a seeded random number generator ({RandomMatrixCodes.RngMissing}).");
        if (n > 4)
            throw Refuse(RandomMatrixCodes.TensorTooLarge, $"N = {n}: the tensor rule costs m^N points and is capped at N ≤ 4. Larger N need the Metropolis route, which needs a seeded random number generator ({RandomMatrixCodes.RngMissing}).");
        var m = (int)(beta * (n - 1) / 2) + 14;
        Func<double[], double> observable = p => { var s = 0.0; foreach (var v in p) s += g(v); return s; };
        var (value, _) = DysonGas.TensorExpectation(n, beta, m, observable);
        var (check, _) = DysonGas.TensorExpectation(n, beta, m + 6, observable);
        var difference = Math.Abs(value - check);
        var notes = new List<string?>
        {
            $"E {label} under Π|λᵢ − λⱼ|^β e^(−(β/4)Σλᵢ²) for N = {n}, β = {G(beta)}, by the tensor Gauss–Hermite rule with {m} nodes per coordinate; the {m + 6}-node rule differs by {G(difference)}.",
            "The rule is exact when f is a polynomial of degree below 2m − β(N − 1); for other f the difference between the two rules is the error estimate.",
            !double.IsFinite(value) ? "The observable is not finite at a quadrature node." : null,
        };
        if (squares)
        {
            var identity = 2.0 * n / beta + n * (n - 1);
            notes.Add($"Exact identity E Σλᵢ² = 2N/β + N(N − 1) = {G16(identity)}; difference {G(Math.Abs(value - identity))}.");
        }
        return Report(ExpectationName, Num(value), difference <= 1e-10 * Math.Max(1, Math.Abs(value)) ? ApproximationStatus.Numerical : ApproximationStatus.Estimate, notes);
    }

    private static SymbolicResult Gas(FunctionExpression f)
    {
        var n = Whole(f.Arguments[0], "number of points N", 1, int.MaxValue);
        var beta = Beta(f.Arguments[1]);
        if (n > 20) throw Refuse(RandomMatrixCodes.InvalidArgument, $"N = {n}: the Metropolis sampler of the log-gas is for N ≤ 20.");
        throw NoGenerator($"A Metropolis run of the Dyson gas E(x) = (β/4)Σxᵢ² − βΣlog|xᵢ − xⱼ| with N = {n}, β = {G(beta)}");
    }

    // ---- kernels and Fredholm determinants ---------------------------------------------------------------------------------------------------------

    private sealed record KernelSpec(string Label, Func<double, double, double> K, string Kind, int N);

    private static KernelSpec ReadKernel(ExpressionNode node)
    {
        if (IsWord(node, "sine")) return new("the sine kernel sin(π(x − y))/(π(x − y))", Kernels.Sine, "sine", 0);
        if (IsWord(node, "airy")) return new("the Airy kernel", Kernels.Airy, "airy", 0);
        if (node is FunctionExpression { Name: "hermite", Arguments.Length: 1 } h)
        {
            var n = Whole(h.Arguments[0], "Hermite kernel size N", 0, Kernels.MaximumHermiteN);
            return new($"the GUE Hermite kernel K_{n} (weight e^(−x²/2))", (x, y) => Kernels.Hermite(n, x, y), "hermite", n);
        }
        if (DoubleFunction.TryCompile2(node, "x", "y", out var k))
            return new($"the kernel K(x, y) = {ReadableMathFormatter.Format(node)}", k, "expression", 0);
        throw Refuse(RandomMatrixCodes.InvalidArgument, "The kernel must be sine, airy, hermite(N) or an expression in x and y.");
    }

    private static SymbolicResult KernelCall(FunctionExpression f)
    {
        var spec = ReadKernel(f.Arguments[0]);
        if (spec.Kind == "expression") throw Refuse(RandomMatrixCodes.InvalidArgument, "rmkernel evaluates the built-in kernels sine, airy and hermite(N).");
        var x = Real(f.Arguments[1], "first point x");
        var y = Real(f.Arguments[2], "second point y");
        var value = spec.K(x, y);
        var mirror = spec.K(y, x);
        var defect = Math.Abs(value - mirror);
        var notes = new List<string?>
        {
            $"{spec.Label} at ({G(x)}, {G(y)}).",
            spec.Kind == "airy" && x == y ? "On the diagonal the closed form Ai′(x)² − x Ai(x)² is used, never the 0/0 limit." : null,
            spec.Kind == "hermite" ? "φ_k from the recurrence φ_(k+1) = (xφ_k − √k φ_(k−1))/√(k + 1), φ₀ = e^(−x²/4)/(2π)^(1/4); no factorials are formed." : null,
            defect > 1e-12 * Math.Max(1, Math.Abs(value)) ? $"Symmetry defect |K(x, y) − K(y, x)| = {G(defect)} exceeds 10⁻¹²." : $"Symmetry defect {G(defect)} ≤ 10⁻¹².",
        };
        return Report(KernelName, Num(value), ApproximationStatus.Numerical, notes);
    }

    private static SymbolicResult Correlation(FunctionExpression f)
    {
        var spec = ReadKernel(f.Arguments[0]);
        var x = Reals(f.Arguments[1], "points", 60);
        var n = x.Length;
        var m = new double[n, n];
        for (var i = 0; i < n; i++) for (var j = 0; j < n; j++) m[i, j] = spec.K(x[i], x[j]);
        var value = Fredholm.LuDeterminant(m);
        if (!double.IsFinite(value)) throw Refuse(RandomMatrixCodes.InvalidArgument, "The kernel is not finite at the points.");
        if (value < -1e-12)
            throw Refuse(RandomMatrixCodes.KernelNotPsd, $"det[K(xᵢ, xⱼ)] = {G(value)} < −10⁻¹², so this kernel is not the correlation kernel of a determinantal point process.");
        return Report(CorrelationName, Num(value), ApproximationStatus.Numerical,
            [$"ρ_{n}(x₁, …, x_{n}) = det[K(xᵢ, xⱼ)] for {spec.Label}, by LU with partial pivoting.", value < 0 ? "The determinant is slightly negative but within 10⁻¹² of 0: rounding." : null]);
    }

    private static SymbolicResult Projection(FunctionExpression f)
    {
        var n = Whole(f.Arguments[0], "size N", 1, 200);
        var half = 2 * Math.Sqrt(n) + 10;
        var nodes = Math.Max(80, 4 * n + 40);
        var (x, w) = FunctionSpaces.IntegralSupport.GaussLegendre(nodes, -half, half);
        var phi = x.Select(v => Kernels.HermiteFunctions(n, v)).ToArray();
        var k = new double[nodes, nodes];
        for (var i = 0; i < nodes; i++)
            for (var j = 0; j < nodes; j++)
            {
                var s = 0.0;
                for (var q = 0; q < n; q++) s += phi[i][q] * phi[j][q];
                k[i, j] = s;
            }
        var trace = 0.0;
        for (var i = 0; i < nodes; i++) trace += w[i] * k[i, i];
        var defect = 0.0;
        for (var i = 0; i < nodes; i++)
            for (var j = 0; j < nodes; j++)
            {
                var s = 0.0;
                for (var q = 0; q < nodes; q++) s += k[i, q] * w[q] * k[q, j];
                defect = Math.Max(defect, Math.Abs(s - k[i, j]));
            }
        var traceError = Math.Abs(trace - n);
        var notes = new List<string?>
        {
            $"Tr K_N = ∫K_N(x, x) dx = {G16(trace)} by {nodes}-node Gauss–Legendre on [−{G(half)}, {G(half)}]; |Tr K − N| = {G(traceError)}.",
            $"max |K² − K| over the grid, with (K²)(x, y) = ∫K(x, z)K(z, y) dz by the same rule: {G(defect)}.",
        };
        if (traceError > 1e-9 || defect > 1e-9)
            throw Refuse(RandomMatrixCodes.ProjectionDefect, $"|Tr K − N| = {G(traceError)} or max|K² − K| = {G(defect)} exceeds 10⁻⁹.");
        notes.Add("Both are within 10⁻⁹: K_N is the kernel of the rank-N orthogonal projection onto span{φ₀, …, φ_(N−1)}.");
        return Report(ProjectionName, Vector(Num(trace), Num(defect)), ApproximationStatus.Numerical, notes);
    }

    /// <summary>Where a kernel on (a, ∞) is negligible: the diagonal drops below 10⁻¹⁷ of its size at a, searched by doubling.</summary>
    private static double TruncationPoint(KernelSpec spec, double a)
    {
        if (spec.Kind == "sine") throw Refuse(RandomMatrixCodes.InvalidArgument, "The sine kernel is not trace class on an unbounded interval: the expected number of points there is infinite.");
        if (spec.Kind == "airy") return a + TracyWidom.Window;
        if (spec.Kind == "hermite") return Math.Max(a, 0) + 2 * Math.Sqrt(spec.N) + 12;
        var scale = Math.Max(Math.Abs(spec.K(a, a)), 1e-300);
        var length = 1.0;
        while (length < 512 && Math.Abs(spec.K(a + length, a + length)) > 1e-17 * scale) length *= 2;
        if (length >= 512) throw Refuse(RandomMatrixCodes.DomainTruncated, "The kernel is not negligible within 512 of the left end, so no truncation is controlled.");
        return a + length;
    }

    private static SymbolicResult Count(FunctionExpression f)
    {
        var spec = ReadKernel(f.Arguments[0]);
        var a = Real(f.Arguments[1], "left end a");
        var infinite = IsInfinite(f.Arguments[2]);
        var b = infinite ? TruncationPoint(spec, a) : Real(f.Arguments[2], "right end b");
        if (!(b > a)) throw Refuse(RandomMatrixCodes.InvalidArgument, "The interval must have a < b.");
        var r = Fredholm.Determinant(spec.K, a, b);
        if (r.Eigenvalues is null) throw Refuse(RandomMatrixCodes.InvalidArgument, "The counting statistics need a symmetric kernel.");
        var mean = r.Trace;
        var variance = r.Trace - r.TraceOfSquare;
        var gap = r.Determinant;
        var notes = new List<string?>
        {
            $"For {spec.Label} on ({G(a)}, {(infinite ? "∞" : G(b))}): mean count Tr K_J = {G16(mean)}, variance Tr K_J − Tr K_J² = {G16(variance)}, P(no point) = det(I − K_J) = {G16(gap)}.",
            $"{r.Nodes}-node Gauss–Legendre matrix √wᵢ K(xᵢ, xⱼ) √wⱼ; eigenvalues in [{G(r.Eigenvalues.Min())}, {G(r.Eigenvalues.Max())}].",
            r.Converged ? $"The determinant changed by {G(r.ErrorEstimate)} at the last doubling." : $"{RandomMatrixCodes.NotConverged}: the last doubling changed the determinant by {G(r.ErrorEstimate)}.",
        };
        if (r.Eigenvalues.Any(m => m < -1e-12 || m > 1 + 1e-12))
            notes.Add($"{RandomMatrixCodes.KernelNotPsd}: an eigenvalue of the discretized kernel is outside [0, 1], so this is not the kernel of a determinantal process on this interval.");
        var status = r.Converged ? ApproximationStatus.Numerical : ApproximationStatus.ResourceLimited;
        if (infinite)
        {
            var longer = Fredholm.Determinant(spec.K, a, b + 2);
            notes.Add($"{RandomMatrixCodes.Truncated}: (a, ∞) was cut at L = {G(b)}; L + 2 changes the empty-interval probability by {G(Math.Abs(longer.Determinant - gap))} and the mean by {G(Math.Abs(longer.Trace - mean))}. An estimate, not a certified value.");
            status = Weakest(status, ApproximationStatus.Estimate);
        }
        return Report(CountName, Vector(Num(mean), Num(variance), Num(gap)), status, notes);
    }

    private static SymbolicResult FredholmCall(FunctionExpression f)
    {
        var args = f.Arguments;
        var spec = ReadKernel(args[0]);
        var a = Real(args[1], "left end a");
        var infinite = IsInfinite(args[2]);
        var logdet = args.Length == 4 && IsWord(args[3], "logdet");
        int? fixedNodes = args.Length == 4 && !logdet ? Whole(args[3], "node count m", 2, 400) : null;
        if (!infinite)
        {
            var bb = Real(args[2], "right end b");
            if (bb == a)
                return Report(FredholmName, logdet ? Ex.Int(0) : Ex.Int(1), ApproximationStatus.Exact, ["The interval has zero length, so K restricted to it is the zero operator and det(I − K) = 1."]);
            if (bb < a) throw Refuse(RandomMatrixCodes.InvalidArgument, "The interval must have a ≤ b.");
        }
        var b = infinite ? TruncationPoint(spec, a) : Real(args[2], "right end b");
        double value, error;
        int nodes;
        bool converged;
        double? rate = null;
        double[]? eigenvalues;
        if (fixedNodes is { } m)
        {
            var one = Fredholm.Evaluate(Fredholm.Matrix(spec.K, a, b, m));
            var two = Fredholm.Evaluate(Fredholm.Matrix(spec.K, a, b, Math.Min(2 * m, 800)));
            (value, error, nodes, converged, eigenvalues) = (one.Determinant, Math.Abs(two.Determinant - one.Determinant), m, true, one.Eigenvalues);
        }
        else
        {
            var r = Fredholm.Determinant(spec.K, a, b);
            (value, error, nodes, converged, rate, eigenvalues) = (r.Determinant, r.ErrorEstimate, r.Nodes, r.Converged, r.AlgebraicRate, r.Eigenvalues);
        }
        if (Math.Abs(value) < Fredholm.CancellationFloor)
            throw Refuse(RandomMatrixCodes.Cancellation, $"det(I − K) = {G(value)} is below 10⁻¹⁰, where rounding in the eigenvalues near 1 leaves too few correct digits in double precision; this needs multiprecision ({RandomMatrixCodes.NeedsMultiprecision}).");
        var notes = new List<string?>
        {
            $"det(I − K) for {spec.Label} on ({G(a)}, {(infinite ? "∞" : G(b))}) by Bornemann's method (bornemann-gl): det(δᵢⱼ − √wᵢ K(xᵢ, xⱼ) √wⱼ) with the {nodes}-node Gauss–Legendre rule{(eigenvalues is null ? ", by LU since the matrix is not symmetric" : ", by the eigenvalues of the symmetric matrix")}.",
            fixedNodes is null ? $"Adaptive doubling from {Fredholm.StartNodes} nodes; the last doubling changed the value by {G(error)}." : $"Declared m = {nodes}; the {Math.Min(2 * nodes, 800)}-node rule differs by {G(error)}.",
            "The convergence rate is measured, not assumed: exponential convergence (Bornemann, Theorem 6.2) holds for kernels analytic near the square, and is cited, not proved here.",
        };
        var status = ApproximationStatus.Numerical;
        if (!converged)
        {
            if (rate is { } p)
            {
                notes.Add($"{RandomMatrixCodes.NonAnalyticKernel}: the differences fall like m^(−{G(p)}) per doubling, the algebraic rate of a kernel with a kink or singularity on the square. The value is an estimate.");
                status = ApproximationStatus.Estimate;
            }
            else
            {
                notes.Add($"{RandomMatrixCodes.NotConverged}: the cap of {Fredholm.MaximumNodes} nodes was reached with the last change {G(error)} above 10⁻¹⁴.");
                status = ApproximationStatus.ResourceLimited;
            }
        }
        if (infinite)
        {
            var longer = Fredholm.Determinant(spec.K, a, b + 2);
            var t = Math.Abs(longer.Determinant - value);
            notes.Add($"{RandomMatrixCodes.DomainTruncated}: (a, ∞) was cut at L = {G(b)}; L + 2 gives {G16(longer.Determinant)}, a difference of {G(t)}. The error estimate is the larger of the two differences, {G(Math.Max(t, error))}; an estimate, never certified.");
            status = Weakest(status, ApproximationStatus.Estimate);
        }
        if (eigenvalues is not null)
            notes.Add($"Tr K ≈ {G16(eigenvalues.Sum())}; eigenvalues of the discretized kernel in [{G(eigenvalues.Min())}, {G(eigenvalues.Max())}].");
        var answer = logdet ? Num(eigenvalues is not null ? eigenvalues.Sum(mu => Math.Log(1 - mu)) : Math.Log(value)) : Num(value);
        if (logdet && value <= 0) throw Refuse(RandomMatrixCodes.InvalidArgument, $"det(I − K) = {G(value)} is not positive, so it has no real logarithm.");
        return Report(FredholmName, answer, status, notes);
    }

    // ---- Tracy–Widom and Painlevé II ---------------------------------------------------------------------------------------------------------------

    private static SymbolicResult TracyWidomCall(FunctionExpression f)
    {
        var a = f.Arguments;
        var betaValue = Beta(a[0]);
        if (betaValue == 4) throw Refuse(RandomMatrixCodes.BetaTw, "β = 4 is given by twbeta(4, s) in the edge normalization of the tridiagonal model; tracywidom covers β = 1 and 2.");
        if (betaValue is not (1 or 2)) throw Refuse(RandomMatrixCodes.BetaTw, $"β = {G(betaValue)}: tracywidom covers β = 1 and 2.");
        var beta = (int)betaValue;
        var mode = Word(a[1], "second argument", "cdf", "pdf", "quantile", "moments");
        var scaling = "s is the Tracy–Widom variable with no affine rescaling; in this engine's ensembles (weight e^(−(β/4)Tr H²)) λmax ≈ 2√N + s N^(−1/6).";
        if (mode == "moments")
        {
            if (a.Length != 2) throw Refuse(RandomMatrixCodes.InvalidArgument, "tracywidom(β, moments) takes no further argument.");
            var mo = TracyWidom.MomentsOf(x => TracyWidom.Anywhere(beta, x).Density);
            var massError = Math.Abs(mo.Mass - 1);
            var notes = new List<string?>
            {
                $"Mean, variance, skewness and excess kurtosis of F_{beta} from the Painlevé II densities {(beta == 2 ? "f₂ = F₂R" : "f₁ = F₁(q + R)/2")}, R = ∫_s^∞ q², by 100-point Gauss–Legendre on [−12, −8], [−8, 0], [0, 8] and [8, 16].",
                $"Below s = −8 the density is the left-tail asymptotic form, matched to the integration at −8; its relative error there is O(|s|^(−3/2)) of a contribution below {(beta == 1 ? "10⁻⁸" : "10⁻¹⁸")}.",
                $"Mass {G16(mo.Mass)}, |mass − 1| = {G(massError)}{(massError <= 1e-8 ? " ≤ 10⁻⁸" : " > 10⁻⁸: the quadrature did not capture the whole law")}.",
                "The window runs to 16 rather than 8 because F₁ still has mass 8·10⁻⁹ beyond 8.",
                scaling,
            };
            return Report(TracyWidomName, Vector(Num(mo.Mean), Num(mo.Variance), Num(mo.Skewness), Num(mo.ExcessKurtosis)), massError <= 1e-8 ? ApproximationStatus.Numerical : ApproximationStatus.Estimate, notes);
        }
        if (a.Length != 3) throw Refuse(RandomMatrixCodes.InvalidArgument, $"tracywidom(β, {mode}, …) takes one more argument.");
        if (mode == "quantile")
        {
            var p = Real(a[2], "probability p");
            if (!(p > 0 && p < 1)) throw Refuse(RandomMatrixCodes.QuantileOutOfBracket, $"p = {G(p)} must lie strictly between 0 and 1.");
            var q = TracyWidom.Quantile(s => TracyWidom.Painleve(beta, s).F, p, HastingsMcLeod.Floor, HastingsMcLeod.Start);
            var notes = new List<string?> { $"Solves F_{beta}(s) = {G(p)} by bracketing on [−8, 12] to 10⁻¹² in s, with F from the Painlevé II route.", scaling };
            if (q >= TracyWidom.LeftTailStart)
            {
                var fr = TracyWidom.Fredholm(beta, q);
                notes.Add($"Check: the Fredholm determinant at the root gives F = {G16(fr.Value)}, |F − p| = {G(Math.Abs(fr.Value - p))}.");
            }
            else notes.Add($"{RandomMatrixCodes.LeftTail}: the root is below −6.5, where the Fredholm check loses relative accuracy; the Painlevé value alone is used.");
            return Report(TracyWidomName, Num(q), ApproximationStatus.Numerical, notes);
        }
        var s = Real(a[2], "argument s");
        if (s < HastingsMcLeod.Floor)
            throw Refuse(RandomMatrixCodes.LeftFloor, $"s = {G(s)} is below −8: F_{beta} is below {(beta == 2 ? "10⁻¹⁹" : "10⁻⁹")} there, the Fredholm determinant has no correct digits in double precision, and the Painlevé integration amplifies its starting error past 10⁻⁷. That needs multiprecision ({RandomMatrixCodes.NeedsMultiprecision}).");
        var painleve = TracyWidom.Painleve(beta, s);
        if (mode == "cdf")
        {
            var notes = new List<string?> { scaling };
            double value;
            if (s >= TracyWidom.LeftTailStart)
            {
                var fr = TracyWidom.Fredholm(beta, s);
                value = fr.Value;
                notes.Insert(0, beta == 2
                    ? $"F₂(s) = det(I − K_Ai) on (s, ∞), truncated to (s, s + 16), {fr.Nodes} Gauss–Legendre nodes (Bornemann)."
                    : $"F₁(s) = det(I − B_s) on (0, ∞) with B_s(x, y) = Ai(x + y + s) (Ferrari and Spohn), truncated to (0, {G(Math.Max(0, -s) + 14)}), {fr.Nodes} nodes.");
                notes.Add($"Quadrature error estimate {G(fr.QuadratureError)}; truncation L → L + 2 changes it by {G(fr.TruncationError)}.");
                notes.Add($"Check by Painlevé II: {G16(painleve.F)}, difference {G(Math.Abs(painleve.F - value))}; the Painlevé value is good to a relative {G(painleve.RelativeError)} here.");
                if (!fr.Converged) notes.Add($"{RandomMatrixCodes.NotConverged}: the determinant did not settle at the node cap.");
            }
            else
            {
                value = painleve.F;
                notes.Insert(0, $"{RandomMatrixCodes.LeftTail}: s < −6.5, where F_{beta} is small and the Fredholm determinant loses relative accuracy; the value is from the Painlevé II route, with relative error at most {G(painleve.RelativeError)} from its starting data.");
            }
            return Report(TracyWidomName, Num(value), ApproximationStatus.Numerical, notes);
        }
        {
            var notes = new List<string?>
            {
                beta == 2 ? "f₂ = F₂·R with R(s) = ∫_s^∞ q², the log-derivative formula F₂′/F₂ = R of Painlevé II." : "f₁ = F₁·(q + R)/2, the log-derivative formula F₁′/F₁ = (q + R)/2 of Painlevé II.",
                $"Relative error from the Painlevé starting data at most {G(painleve.RelativeError)}.",
                scaling,
            };
            if (s >= TracyWidom.LeftTailStart + 0.1)
            {
                const double h = 0.05;
                double F(double t) => TracyWidom.Fredholm(beta, t).Value;
                var fd = (F(s - 2 * h) - 8 * F(s - h) + 8 * F(s + h) - F(s + 2 * h)) / (12 * h);
                notes.Add($"Check: the fourth-order central difference (h = 0.05) of the Fredholm CDF gives {G16(fd)}, difference {G(Math.Abs(fd - painleve.Density))} (the difference formula's own error is O(h⁴)).");
            }
            return Report(TracyWidomName, Num(painleve.Density), ApproximationStatus.Numerical, notes);
        }
    }

    private static SymbolicResult TwBeta(FunctionExpression f)
    {
        var a = f.Arguments;
        var beta = Beta(a[0]);
        if (beta is not (1 or 2 or 4))
            throw Refuse(RandomMatrixCodes.TwClosedForm, $"β = {G(beta)}: only β = 1, 2 and 4 have Tracy–Widom laws in closed form through Painlevé II; other β are laws of the stochastic Airy operator, not computed here.");
        if (IsWord(a[1], "moments"))
        {
            if (a.Length != 2) throw Refuse(RandomMatrixCodes.InvalidArgument, "twbeta(β, moments) takes no further argument.");
            var b = (int)beta;
            var mo = TracyWidom.MomentsOf(t => b == 4 ? TracyWidom.Four(t).Density : TracyWidom.Anywhere(b, t).Density);
            var massError = Math.Abs(mo.Mass - 1);
            return Report(TwBetaName, Vector(Num(mo.Mean), Num(mo.Variance), Num(mo.Skewness), Num(mo.ExcessKurtosis)), massError <= 1e-8 ? ApproximationStatus.Numerical : ApproximationStatus.Estimate,
            [
                "Mean, variance, skewness and excess kurtosis of the edge variable X = (μmax − 2√N)N^(1/6) in the limit, by 100-point Gauss–Legendre on [−12, −8], [−8, 0], [0, 8] and [8, 16] of the Painlevé II density, with the left-tail asymptotic form below the floor.",
                b == 4 ? "β = 4: X has the law K(2^(2/3)x), K = (F₁ + F₂/F₁)/2 with mean −3.262428 and variance 1.035656 in its own variable, so X has mean and variance smaller by 2^(2/3) and 2^(4/3). The conventional TW₄ (mean −2.30688) is X times 2^(1/6)." : $"β = {b}: X has the law F_{b}, the same as tracywidom({b}, moments).",
                $"Mass {G16(mo.Mass)}, |mass − 1| = {G(massError)}.",
                $"{RandomMatrixCodes.CitedUnverified}: that this is the limit of the tridiagonal edge is Ramírez–Rider–Virág's theorem, cited and not checked here; the law itself is computed.",
            ]);
        }
        var s = Real(a[1], "argument s");
        var pdf = a.Length == 3 && (IsWord(a[2], "pdf") ? true : IsWord(a[2], "cdf") ? false : throw Refuse(RandomMatrixCodes.InvalidArgument, "The third argument must be cdf or pdf."));
        var x = beta == 4 ? Math.Pow(2, 2.0 / 3) * s : s;
        if (x < HastingsMcLeod.Floor) throw Refuse(RandomMatrixCodes.LeftFloor, $"The Painlevé II argument {G(x)} is below −8, where the integration loses its digits.");
        double value, error;
        string form;
        if (beta == 4)
        {
            var (k, dk) = TracyWidom.Four(s);
            var e1 = TracyWidom.Painleve(1, x).RelativeError;
            var e2 = TracyWidom.Painleve(2, x).RelativeError;
            (value, error) = (pdf ? dk : k, 2 * (e1 + e2));
            form = "F₄(s) = K(2^(2/3)s) with K = (F₁ + F₂/F₁)/2 = cosh(U)√F₂, U = ½∫q (Ferrari and Spohn eq. 36). In Tracy and Widom's 1996 variable this is F₄(2^(1/6)s).";
        }
        else
        {
            var p = TracyWidom.Painleve((int)beta, s);
            (value, error) = (pdf ? p.Density : p.F, p.RelativeError);
            form = beta == 2 ? "F₂(s) = exp(−∫_s^∞ (x − s)q² dx) (Painlevé II)." : "F₁(s) = √F₂ exp(−½∫_s^∞ q) (Painlevé II).";
        }
        return Report(TwBetaName, Num(value), ApproximationStatus.Numerical,
        [
            form,
            $"Edge normalization of the tridiagonal β-ensemble: λmax ≈ 2√N + s N^(−1/6) in the weight e^(−(β/4)Σλ²).",
            $"Relative error from the Painlevé starting data at most {G(error)}.",
            pdf ? "Density from the log-derivative formulas F₂′/F₂ = R and F₁′/F₁ = (q + R)/2." : null,
        ]);
    }

    private static SymbolicResult Painleve(FunctionExpression f)
    {
        var x = Real(f.Arguments[0], "argument x");
        double? tolerance = f.Arguments.Length == 2 ? Real(f.Arguments[1], "tolerance") : null;
        if (tolerance is <= 0) throw Refuse(RandomMatrixCodes.InvalidArgument, "The tolerance must be positive.");
        var hm = HastingsMcLeod.Instance;
        if (hm.BlewUp) throw Refuse(RandomMatrixCodes.BlowUp, $"The backward integration left the Hastings–McLeod solution and blew up near x = {G(hm.BlowUpAt)}.");
        if (x < HastingsMcLeod.Floor) throw Refuse(RandomMatrixCodes.LeftFloor, $"x = {G(x)} is below the floor −8 of the backward integration.");
        var v = hm.At(x);
        var qError = HastingsMcLeod.DataError * v.Amplification;
        var monitor = 1e-10 * v.Amplification;
        if (tolerance is { } tol && qError > tol)
            throw Refuse(RandomMatrixCodes.UnstableShooting, $"A relative error of 10⁻¹⁵ in the starting data grows to {G(qError)} in q at x = {G(x)}, above the tolerance {G(tol)}. The Fredholm route (tracywidom, fredholm) does not have this instability.");
        var notes = new List<string?>
        {
            x > HastingsMcLeod.Start
                ? $"x > {HastingsMcLeod.Start}: q = Ai(x) to double precision (the cubic term is below Ai³)."
                : $"Taylor series of order 30 for q″ = xq + 2q³, integrated backward from x₀ = {HastingsMcLeod.Start} with q = Ai, q′ = Ai′ there ({hm.StepCount} steps).",
            $"Stability monitor: the linearized equation v″ = (x + 6q²)v, v = q at x₀, gives the amplification |v/q| = {G(v.Amplification)} at x, so a relative change 10⁻¹⁰ in the starting data moves q by {G(monitor * Math.Abs(v.Q))}; the 10⁻¹⁵ rounding of the data gives a relative error of {G(qError)}.",
            $"R(x) = ∫_x^∞ q² = {G16(v.R)}, F₂(x) = {G16(v.F2)}, F₁(x) = {G16(v.F1)}.",
        };
        if (x <= -3)
        {
            var t = Math.Sqrt(-x / 2) * (1 + 1 / (8 * x * x * x) - 73 / (128 * Math.Pow(x, 6)));
            notes.Add($"Left tail (Baik, Buckingham and DiFranco eq. 11): √(−x/2)(1 + 1/(8x³) − 73/(128x⁶)) = {G16(t)}, difference {G(Math.Abs(t - v.Q))}.");
        }
        if (x <= -4)
        {
            var c = Math.Log(v.F2) + Math.Pow(-x, 3) / 12 + Math.Log(-x) / 8;
            notes.Add($"log F₂ + |x|³/12 + (log|x|)/8 = {G(c)}, against the limit log τ₂ = (log 2)/24 + ζ′(−1) = {G(TracyWidom.LogTau2)}; the difference is O(|x|⁻³).");
        }
        if (x >= HastingsMcLeod.Floor + 0.1 && x <= HastingsMcLeod.Start - 0.1)
        {
            const double h = 0.05;
            double L(double t) => Math.Log(hm.At(t).F2);
            var second = (-L(x - 2 * h) + 16 * L(x - h) - 30 * L(x) + 16 * L(x + h) - L(x + 2 * h)) / (12 * h * h);
            notes.Add($"Check (log F₂)″ = −q²: the fourth-order difference (h = 0.05) gives {G16(second)} against −q² = {G16(-v.Q * v.Q)}, difference {G(Math.Abs(second + v.Q * v.Q))}.");
        }
        return Report(PainleveName, Vector(Num(v.Q), Num(v.DQ)), ApproximationStatus.Numerical, notes);
    }
}
