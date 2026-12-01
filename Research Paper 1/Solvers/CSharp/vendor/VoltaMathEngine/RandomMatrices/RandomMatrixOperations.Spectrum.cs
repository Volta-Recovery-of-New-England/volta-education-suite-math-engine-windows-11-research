using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.FunctionSpaces;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.SpecialFunctions;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.RandomMatrices;

internal static partial class RandomMatrixOperations
{
    internal const string FreeCumulantsName = "free-cumulants";
    internal const string FreeMomentsName = "free-moments";
    internal const string FreeConvolutionName = "free-convolution";
    internal const string RTransformName = "r-transform";
    internal const string JohnstoneName = "johnstone-threshold";
    internal const string CovarianceName = "covariance-spectrum";
    internal const string BbpOutlierName = "bbp-outlier";
    internal const string BbpInvertName = "bbp-invert";
    internal const string BetaEnsembleName = "beta-ensemble";
    internal const string GapProbabilityName = "gap-probability";
    internal const string GapSigmaName = "gap-sigma";
    internal const string GapConstantName = "gap-constant";
    internal const string GueGapName = "gue-gap";
    internal const string McVerdictName = "monte-carlo-verdict";
    internal const string SpacingRatioName = "spacing-ratio";
    internal const string McRunName = "monte-carlo-run";
    internal const string McHashName = "monte-carlo-hash";

    /// <summary>The most moments or cumulants the free conversions accept.</summary>
    internal const int MaximumMoments = 60;

    /// <summary>ln 2/3 + 3ζ′(−1), the constant in log E(0; s) = −(πs)²/8 − ¼ log(πs) + c₀ + o(1) for an interval of length s at unit density.</summary>
    internal static readonly double GapConstant = Math.Log(2) / 3 + 3 * TracyWidom.ZetaPrimeMinusOne;

    private static IEnumerable<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> SpectrumCalls =>
    [
        (FreeCumulantsName, "The free cumulants κ₁ … κₙ of a moment sequence m₁ … mₙ, exact for rational moments, after a Hankel positivity check: freecumulants(vector(m₁, …, mₙ))", (e, _) => Guard(e, FreeCumulantsName, "freecumulants", 1, 1, FreeCumulants)),
        (FreeMomentsName, "The moments m₁ … mₙ of a measure from its free cumulants κ₁ … κₙ, exact for rational cumulants: freemoments(vector(κ₁, …, κₙ))", (e, _) => Guard(e, FreeMomentsName, "freemoments", 1, 1, FreeMoments)),
        (FreeConvolutionName, "The moments of the free additive convolution μ ⊞ ν, the limit spectrum of A + UBU* for Haar U, from the moments of μ and ν: freeconvolve(vector(m), vector(m′))", (e, _) => Guard(e, FreeConvolutionName, "freeconvolve", 2, 5, FreeConvolve)),
        (RTransformName, "Voiculescu's R-transform R(w) = Σ κₖ₊₁ wᵏ: rtransform(vector(κ₁, …, κₙ)) truncated, or in closed form rtransform(semicircle[, σ²]), rtransform(mp, c) or rtransform(bernoulli)", (e, _) => Guard(e, RTransformName, "rtransform", 1, 2, RTransform)),
        (JohnstoneName, "Johnstone's Tracy–Widom threshold for the largest eigenvalue of a white Wishart matrix XXᵀ/n: johnstone(p, n), with an optional level α (default 0.05) and the word complex", (e, _) => Guard(e, JohnstoneName, "johnstone", 2, 4, Johnstone)),
        (CovarianceName, "Reads a sample covariance spectrum: the noise level σ² from the median, the eigenvalues past the Tracy–Widom edge, and the spike each implies: covspectrum(vector(λ), p, n[, α]) or covspectrum(X[, α]) for a p×n data matrix", (e, _) => Guard(e, CovarianceName, "covspectrum", 1, 4, CovarianceSpectrum)),
        (BbpOutlierName, "The BBP phase transition: where a population spike ℓ puts the top sample eigenvalue, ℓ(1 + c/(ℓ − 1)) above 1 + √c and the edge (1 + √c)² below it: bbpoutlier(ℓ, c)", (e, _) => Guard(e, BbpOutlierName, "bbpoutlier", 2, 2, BbpOutlier)),
        (BbpInvertName, "The population spike ℓ that puts the top sample eigenvalue at λ, inverting the BBP map above the edge: bbpinvert(λ, c)", (e, _) => Guard(e, BbpInvertName, "bbpinvert", 2, 2, BbpInvert)),
        (BetaEnsembleName, "The Dumitriu–Edelman β-ensemble: betaensemble(N, β) for E Σλ² exactly, betaensemble(N, β, maxcdf, x) for P(λmax ≤ x) when N ≤ 2, and sample or edge draws (need a generator)", (e, _) => Guard(e, BetaEnsembleName, "betaensemble", 2, 5, BetaEnsemble)),
        (GapProbabilityName, "The probability that an interval holds no eigenvalue in the bulk at unit density, det(I − K_sine): gapprobability(s, length) or gapprobability(s, halflength)", (e, _) => Guard(e, GapProbabilityName, "gapprobability", 1, 2, GapProbability)),
        (GapSigmaName, "The Jimbo–Miwa–Môri–Sato σ-function σ(t) = t d/dt log E(0; t/π) of the sine kernel, with its Painlevé V σ-form residual: gapsigma(t)", (e, _) => Guard(e, GapSigmaName, "gapsigma", 1, 1, GapSigma)),
        (GapConstantName, "How close log E(0; s) is to its Widom–Dyson asymptote: log E + (πs)²/8 + ¼ log(πs) against ln 2/3 + 3ζ′(−1): gapconstant(s, length|halflength[, tolerance])", (e, _) => Guard(e, GapConstantName, "gapconstant", 1, 3, GapConstantCall)),
        (GueGapName, "The probability that a GUE of size N has no eigenvalue in a central interval of L mean spacings, by the Hermite-kernel Fredholm determinant, against the sine-kernel limit: gapgue(N, L)", (e, _) => Guard(e, GueGapName, "gapgue", 2, 2, GueGap)),
        (McVerdictName, "Judges a Monte Carlo estimate against a reference: consistent within 4 standard errors, bias within an allowance, or inconsistent: mcverdict(estimate, se, T, reference[, allowance])", (e, _) => Guard(e, McVerdictName, "mcverdict", 4, 5, McVerdict)),
        (SpacingRatioName, "The mean spacing ratio ⟨r̃⟩ = ⟨min(sᵢ, sᵢ₊₁)/max(sᵢ, sᵢ₊₁)⟩: spacingratio(poisson|goe|gue|gse[, surmise]) for the reference values, or spacingratio(vector(λ)) for a spectrum", (e, _) => Guard(e, SpacingRatioName, "spacingratio", 1, 2, SpacingRatio)),
        (McRunName, "Runs a seeded Monte Carlo study of a random matrix statistic; needs a random number generator: mcrun(experiment, T, seed)", (e, _) => Guard(e, McRunName, "mcrun", 3, 3, McRun)),
        (McHashName, "Replays a keyed random stream and checks its recorded hash; needs a random number generator: mchash(seed, key)", (e, _) => Guard(e, McHashName, "mchash", 2, 2, McHash)),
    ];

    // ---- free probability --------------------------------------------------------------------------------------------------------------------------

    /// <summary>The ring operations the moment–cumulant recursions need, so one recursion serves exact rationals and doubles.</summary>
    private sealed record Field<T>(T Zero, T One, Func<T, T, T> Add, Func<T, T, T> Sub, Func<T, T, T> Mul, Action<T> Check);

    private static readonly Field<Rational> RationalField = new(Rational.Zero, Rational.One, (a, b) => a + b, (a, b) => a - b, (a, b) => a * b, _ => { });

    private static readonly Field<double> DoubleField = new(0.0, 1.0, (a, b) => a + b, (a, b) => a - b, (a, b) => a * b, v =>
    {
        if (!double.IsFinite(v) || Math.Abs(v) > 1e200)
            throw Refuse(RandomMatrixCodes.MomentGrowth, "A value passed 10²⁰⁰ in the recursion; the moments grow too fast for the conversion to mean anything in floating point. Give exact rational moments for an exact conversion.");
    });

    /// <summary>
    /// κ from m through the functional equation M(z) = 1 + Σ κₛ zˢ M(z)ˢ of the moment series M(z) = Σ mₖ zᵏ: comparing coefficients of zⁿ gives
    /// mₙ = Σ_{s≤n} κₛ [z^{n−s}] M(z)ˢ, and the s = n term is κₙ. The table Q[s][j] = [zʲ] Mˢ is filled by convolution, O(n³) operations.
    /// </summary>
    private static T[] CumulantsFromMoments<T>(T[] moments, Field<T> f)
    {
        var n = moments.Length;
        var m = new T[n + 1];
        m[0] = f.One;
        Array.Copy(moments, 0, m, 1, n);
        var q = PowerTable(m, n, f);
        var kappa = new T[n + 1];
        for (var k = 1; k <= n; k++)
        {
            var value = m[k];
            for (var s = 1; s < k; s++) value = f.Sub(value, f.Mul(kappa[s], q[s][k - s]));
            f.Check(value);
            kappa[k] = value;
        }
        return kappa[1..];
    }

    /// <summary>m from κ by the same equation, filling the power table one column at a time as each moment becomes known.</summary>
    private static T[] MomentsFromCumulants<T>(T[] cumulants, Field<T> f)
    {
        var n = cumulants.Length;
        var m = new T[n + 1];
        m[0] = f.One;
        var q = new T[n + 1][];
        for (var s = 0; s <= n; s++) { q[s] = new T[n + 1]; for (var j = 0; j <= n; j++) q[s][j] = f.Zero; q[s][0] = f.One; }
        for (var k = 1; k <= n; k++)
        {
            var value = f.Zero;
            for (var s = 1; s <= k; s++) value = f.Add(value, f.Mul(cumulants[s - 1], q[s][k - s]));
            f.Check(value);
            m[k] = value;
            // Column k of the table: [zᵏ] Mˢ = Σ_{i≤k} mᵢ [z^{k−i}] M^{s−1}.
            for (var s = 1; s <= n; s++)
            {
                var c = f.Zero;
                for (var i = 0; i <= k; i++) c = f.Add(c, f.Mul(m[i], q[s - 1][k - i]));
                f.Check(c);
                q[s][k] = c;
            }
        }
        return m[1..];
    }

    private static T[][] PowerTable<T>(T[] m, int n, Field<T> f)
    {
        var q = new T[n + 1][];
        q[0] = new T[n + 1];
        for (var j = 0; j <= n; j++) q[0][j] = f.Zero;
        q[0][0] = f.One;
        for (var s = 1; s <= n; s++)
        {
            q[s] = new T[n + 1];
            for (var j = 0; j <= n; j++)
            {
                var c = f.Zero;
                for (var i = 0; i <= j; i++) c = f.Add(c, f.Mul(m[i], q[s - 1][j - i]));
                f.Check(c);
                q[s][j] = c;
            }
        }
        return q;
    }

    /// <summary>A moment sequence: exact when every entry is rational, floating point otherwise.</summary>
    private static (Rational[]? Exact, double[] Values) ReadSequence(ExpressionNode node, string what)
    {
        if (node is not FunctionExpression { Name: "vector", Arguments: var items })
            throw Refuse(RandomMatrixCodes.InvalidArgument, $"The {what} must be a list, written vector(…).");
        if (items.Length == 0) throw Refuse(RandomMatrixCodes.InvalidArgument, $"The {what} is empty.");
        if (items.Length > MaximumMoments) throw Refuse(RandomMatrixCodes.InvalidArgument, $"The {what} has {items.Length} entries; at most {MaximumMoments} are accepted.");
        var exact = new Rational[items.Length];
        var allExact = true;
        for (var i = 0; i < items.Length && allExact; i++)
            if (Ex.TryRational(items[i], out var r)) exact[i] = r; else allExact = false;
        var values = allExact ? [.. exact.Select(r => r.ToDouble())] : Reals(node, what, MaximumMoments);
        return (allExact ? exact : null, values);
    }

    /// <summary>
    /// The Hamburger condition on m₀ = 1, m₁ … m₂ₖ: the Hankel matrix (m_{i+j}) is positive semidefinite. Symmetric elimination without pivoting: a
    /// negative pivot fails, and a zero pivot needs its whole remaining row to be zero. Exact for rationals; for doubles, relative to the largest entry.
    /// Returns null when the test passes, or the 1-based order of the failing minor.
    /// </summary>
    private static int? HankelFailure(Rational[] moments)
    {
        var k = moments.Length / 2;
        var h = new Rational[k + 1, k + 1];
        for (var i = 0; i <= k; i++) for (var j = 0; j <= k; j++) h[i, j] = i + j == 0 ? Rational.One : moments[i + j - 1];
        for (var p = 0; p <= k; p++)
        {
            var pivot = h[p, p];
            if (pivot < Rational.Zero) return p + 1;
            if (pivot == Rational.Zero)
            {
                for (var j = p + 1; j <= k; j++) if (h[p, j] != Rational.Zero) return p + 1;
                continue;
            }
            for (var i = p + 1; i <= k; i++)
            {
                var factor = h[i, p] / pivot;
                for (var j = p; j <= k; j++) h[i, j] -= factor * h[p, j];
            }
        }
        return null;
    }

    private static int? HankelFailure(double[] moments)
    {
        var k = moments.Length / 2;
        var h = new double[k + 1, k + 1];
        var scale = 1.0;
        for (var i = 0; i <= k; i++)
            for (var j = 0; j <= k; j++) { h[i, j] = i + j == 0 ? 1 : moments[i + j - 1]; scale = Math.Max(scale, Math.Abs(h[i, j])); }
        var tol = 1e-12 * scale;
        for (var p = 0; p <= k; p++)
        {
            var pivot = h[p, p];
            if (pivot < -tol) return p + 1;
            if (pivot <= tol)
            {
                for (var j = p + 1; j <= k; j++) if (Math.Abs(h[p, j]) > 1e-6 * Math.Sqrt(scale)) return p + 1;
                continue;
            }
            for (var i = p + 1; i <= k; i++)
            {
                var factor = h[i, p] / pivot;
                for (var j = p; j <= k; j++) h[i, j] -= factor * h[p, j];
            }
        }
        return null;
    }

    private static void RequirePositive((Rational[]? Exact, double[] Values) m, string which)
    {
        var failure = m.Exact is { } e ? HankelFailure(e) : HankelFailure(m.Values);
        if (failure is { } order)
            throw Refuse(RandomMatrixCodes.MomentsNotPositive, $"The Hankel matrix (m_(i+j)) of the {which} has a negative leading minor at order {order} (with m₀ = 1), so no probability measure on the real line has these moments{(m.Exact is null ? " (tested in floating point, relative to the largest entry)" : " (tested exactly)")}.");
    }

    private static string HankelNote(int count, bool exact)
        => $"Hankel test: (m_(i+j)) for i, j ≤ {count / 2} with m₀ = 1 is positive semidefinite{(exact ? " (exact elimination)" : " (floating point)")}. That is necessary for a measure on the line; for a truncated sequence it is not sufficient, and {(count % 2 == 1 ? $"the odd last moment m_{count} is not constrained by it" : "a measure exists for sure only when the matrix is positive definite or flat")}.";

    private static SymbolicResult FreeCumulants(FunctionExpression f)
    {
        var m = ReadSequence(f.Arguments[0], "moment list");
        RequirePositive(m, "moments");
        var notes = new List<string?>
        {
            "Free cumulants from the functional equation M(z) = 1 + Σ κₛ zˢ M(z)ˢ, M(z) = 1 + Σ mₖ zᵏ (Speicher's non-crossing moment–cumulant formula in generating-function form).",
            "κ₁ is the mean and κ₂ the variance; free cumulants add under free additive convolution as classical cumulants add under ordinary convolution.",
            HankelNote(m.Values.Length, m.Exact is not null),
        };
        if (m.Exact is { } exact)
        {
            var kappa = CumulantsFromMoments(exact, RationalField);
            notes.Insert(0, "Exact rational arithmetic throughout.");
            return Report(FreeCumulantsName, Vector([.. kappa.Select(Exact)]), ApproximationStatus.Exact, notes);
        }
        var k = CumulantsFromMoments(m.Values, DoubleField);
        notes.Insert(0, "Floating-point moments, so the cumulants carry rounding: the recursion subtracts terms of the size of the moments.");
        return Report(FreeCumulantsName, Vector(k), ApproximationStatus.Numerical, notes);
    }

    private static SymbolicResult FreeMoments(FunctionExpression f)
    {
        var k = ReadSequence(f.Arguments[0], "cumulant list");
        var notes = new List<string?>
        {
            "Moments from the free cumulants through M(z) = 1 + Σ κₛ zˢ M(z)ˢ.",
            "Any finite list of free cumulants gives some moment sequence; whether it belongs to a probability measure is checked on the result.",
        };
        (Rational[]? Exact, double[] Values) result;
        if (k.Exact is { } exact)
        {
            var m = MomentsFromCumulants(exact, RationalField);
            result = (m, [.. m.Select(r => r.ToDouble())]);
        }
        else result = (null, MomentsFromCumulants(k.Values, DoubleField));
        var failure = result.Exact is { } re ? HankelFailure(re) : HankelFailure(result.Values);
        notes.Add(failure is { } order
            ? $"{RandomMatrixCodes.MomentsNotPositive}: the moments fail the Hankel test at order {order}, so these cumulants are not those of a probability measure on the line; the moments are reported anyway."
            : HankelNote(result.Values.Length, result.Exact is not null));
        return result.Exact is { } exactMoments
            ? Report(FreeMomentsName, Vector([.. exactMoments.Select(Exact)]), ApproximationStatus.Exact, notes)
            : Report(FreeMomentsName, Vector(result.Values), ApproximationStatus.Numerical, notes);
    }

    private static SymbolicResult FreeConvolve(FunctionExpression f)
    {
        var a = ReadSequence(f.Arguments[0], "first moment list");
        if (f.Arguments.Length > 2)
        {
            // freeconvolve(m, m', matrixcheck, N, seed): the finite-N check against A + QBQ* with Haar Q.
            if (!IsWord(f.Arguments[2], "matrixcheck")) throw Refuse(RandomMatrixCodes.InvalidArgument, "The third argument of freeconvolve can only be matrixcheck, followed by the size N and a seed.");
            throw NoGenerator("The matrix check samples A + QBQ* with a Haar unitary Q and compares its moments with the free convolution");
        }
        var b = ReadSequence(f.Arguments[1], "second moment list");
        if (a.Values.Length != b.Values.Length)
            throw Refuse(RandomMatrixCodes.InvalidArgument, $"The moment lists have {a.Values.Length} and {b.Values.Length} entries; give the same number for both.");
        RequirePositive(a, "first moments");
        RequirePositive(b, "second moments");
        var notes = new List<string?>
        {
            "μ ⊞ ν: the free cumulants of the two laws add, κₙ(μ ⊞ ν) = κₙ(μ) + κₙ(ν), and the moments come back from the sum.",
            "This is the limit spectral law of A + UBU* with U Haar unitary (or orthogonal), A and B with limit laws μ and ν: Voiculescu's asymptotic freeness (cited, not proved here).",
        };
        if (a.Exact is { } ea && b.Exact is { } eb)
        {
            var ka = CumulantsFromMoments(ea, RationalField);
            var kb = CumulantsFromMoments(eb, RationalField);
            var sum = ka.Zip(kb, (x, y) => x + y).ToArray();
            var m = MomentsFromCumulants(sum, RationalField);
            notes.Add($"Free cumulants of the sum: {string.Join(", ", sum.Select(r => r.ToString()))}. Exact rational arithmetic.");
            return Report(FreeConvolutionName, Vector([.. m.Select(Exact)]), ApproximationStatus.Exact, notes);
        }
        var kda = CumulantsFromMoments(a.Values, DoubleField);
        var kdb = CumulantsFromMoments(b.Values, DoubleField);
        var md = MomentsFromCumulants(kda.Zip(kdb, (x, y) => x + y).ToArray(), DoubleField);
        return Report(FreeConvolutionName, Vector(md), ApproximationStatus.Numerical, notes);
    }

    private static SymbolicResult RTransform(FunctionExpression f)
    {
        var a = f.Arguments;
        var w = Ex.Sym("w");
        if (IsWord(a[0], "semicircle"))
        {
            var variance = a.Length == 2 ? a[1] : Ex.Int(1);
            if (!Ex.TryRational(variance, out var vr) && Real(variance, "variance") <= 0 || Ex.TryRational(variance, out vr) && vr <= Rational.Zero)
                throw Refuse(RandomMatrixCodes.InvalidArgument, "The variance must be positive.");
            return Report(RTransformName, Ex.Mul(variance, w), ApproximationStatus.Exact,
                ["The semicircle of variance σ² has κ₂ = σ² and every other free cumulant zero, so R(w) = σ²w: it is the free Gaussian."]);
        }
        if (IsWord(a[0], "mp", "marchenkopastur"))
        {
            if (a.Length != 2) throw Refuse(RandomMatrixCodes.InvalidArgument, "rtransform(mp, c) takes the ratio c.");
            var c = Real(a[1], "ratio c");
            if (c <= 0) throw Refuse(RandomMatrixCodes.InvalidRatio, "The ratio c must be positive.");
            return Report(RTransformName, Ex.Div(Ex.Int(1), Ex.Sub(Ex.Int(1), Ex.Mul(a[1], w))), ApproximationStatus.Exact,
            [
                "Marchenko–Pastur with variance 1 and ratio c (moments 1, 1 + c, …) has free cumulants κₙ = c^(n−1), so R(w) = 1/(1 − cw): it is the free Poisson law with rate 1/c and jump size c.",
                "The series converges for |w| < 1/c.",
            ]);
        }
        if (IsWord(a[0], "bernoulli"))
        {
            if (a.Length != 1) throw Refuse(RandomMatrixCodes.InvalidArgument, "rtransform(bernoulli) takes no further argument.");
            var root = Ex.Fn("sqrt", Ex.Add(Ex.Int(1), Ex.Mul(Ex.Int(4), Ex.Pow(w, 2))));
            return Report(RTransformName, Ex.Div(Ex.Sub(root, Ex.Int(1)), Ex.Mul(Ex.Int(2), w)), ApproximationStatus.Exact,
            [
                "The symmetric Bernoulli law ½(δ₋₁ + δ₁) has Cauchy transform G(z) = z/(z² − 1); solving G(z) = w for z and subtracting 1/w gives R(w) = (√(1 + 4w²) − 1)/(2w).",
                "Its series w − w³ + 2w⁵ − 5w⁷ + … gives κ₂ₖ = (−1)^(k−1) C_(k−1), Catalan numbers with alternating signs.",
            ]);
        }
        if (a.Length != 1) throw Refuse(RandomMatrixCodes.InvalidArgument, "rtransform(vector(κ₁, …, κₙ)) takes one list.");
        var k = ReadSequence(a[0], "cumulant list");
        ExpressionNode sum = Ex.Int(0);
        for (var i = k.Values.Length - 1; i >= 0; i--)
        {
            var coefficient = k.Exact is { } e ? Exact(e[i]) : Num(k.Values[i]);
            if (Ex.IsZero(coefficient)) continue;
            var term = i == 0 ? coefficient : Ex.Mul(coefficient, i == 1 ? w : Ex.Pow(w, i));
            sum = Ex.IsZero(sum) ? term : Ex.Add(sum, term);
        }
        return Report(RTransformName, sum, k.Exact is null ? ApproximationStatus.Numerical : ApproximationStatus.Exact,
        [
            $"R(w) = Σ κₖ₊₁ wᵏ truncated after the w^{k.Values.Length - 1} term: the {k.Values.Length} given cumulants fix the series only to that order.",
            "R_(μ⊞ν) = R_μ + R_ν, and G(R(w) + 1/w) = w for the Cauchy transform G.",
        ]);
    }

    // ---- sample covariance spectra -----------------------------------------------------------------------------------------------------------------

    private sealed record JohnstoneEdge(double Threshold, double Mu, double Sigma, double Quantile);

    /// <summary>
    /// Johnstone (2001): for X with p rows and n columns of independent N(0, 1) entries, (λmax(XXᵀ) − μ)/σ → TW₁ with μ = (√(n − 1) + √p)² and
    /// σ = (√(n − 1) + √p)(1/√(n − 1) + 1/√p)^(1/3); in the complex case (TW₂) n − 1 is replaced by n. The threshold for XXᵀ/n at level α is (μ + q σ)/n
    /// with q the 1 − α quantile.
    /// </summary>
    private static JohnstoneEdge JohnstoneThreshold(int p, int n, double alpha, int beta)
    {
        var a = Math.Sqrt(beta == 1 ? n - 1 : n);
        var b = Math.Sqrt(p);
        var mu = (a + b) * (a + b);
        var sigma = (a + b) * Math.Pow(1 / a + 1 / b, 1.0 / 3);
        var q = TracyWidom.Quantile(s => TracyWidom.Painleve(beta, s).F, 1 - alpha, HastingsMcLeod.Floor, HastingsMcLeod.Start);
        return new JohnstoneEdge((mu + q * sigma) / n, mu, sigma, q);
    }

    private static double ReadAlpha(ExpressionNode node)
    {
        var alpha = Real(node, "level α");
        if (!(alpha > 1e-9 && alpha < 0.9)) throw Refuse(RandomMatrixCodes.InvalidArgument, $"The level α = {G(alpha)} must lie between 10⁻⁹ and 0.9.");
        return alpha;
    }

    private static SymbolicResult Johnstone(FunctionExpression f)
    {
        var a = f.Arguments;
        var p = Whole(a[0], "dimension p", 1, 10_000_000);
        var n = Whole(a[1], "sample size n", 2, 10_000_000);
        var alpha = 0.05;
        var beta = 1;
        foreach (var extra in a.Skip(2))
        {
            if (IsWord(extra, "complex")) beta = 2;
            else if (IsWord(extra, "real")) beta = 1;
            else alpha = ReadAlpha(extra);
        }
        var edge = JohnstoneThreshold(p, n, alpha, beta);
        var notes = new List<string?>
        {
            $"Johnstone's centering and scaling for λmax(XXᵀ), X a {p}×{n} matrix of independent {(beta == 1 ? "real" : "complex")} standard Gaussians: μ = (√{(beta == 1 ? "(n − 1)" : "n")} + √p)² = {G(edge.Mu)}, σ = (√{(beta == 1 ? "(n − 1)" : "n")} + √p)(1/√{(beta == 1 ? "(n − 1)" : "n")} + 1/√p)^(1/3) = {G(edge.Sigma)}.",
            $"q = the {G(1 - alpha)} quantile of TW{beta} = {G16(edge.Quantile)}, from the Painlevé II CDF.",
            $"Threshold for the top eigenvalue of XXᵀ/n at level α = {G(alpha)}: (μ + qσ)/n = {G16(edge.Threshold)}, against the Marchenko–Pastur edge (1 + √(p/n))² = {G((1 + Math.Sqrt((double)p / n)) * (1 + Math.Sqrt((double)p / n)))}. With noise variance σ² multiply by σ².",
            p < 50 || n < 50 ? $"{RandomMatrixCodes.FiniteSize}: p = {p} or n = {n} is below 50; Johnstone's approximation is already good at p, n ≈ 5–10 for the real case, but the level is only roughly calibrated here." : null,
            $"{RandomMatrixCodes.NonGaussian}: the Tracy–Widom limit is for Gaussian entries; it holds for other entries with enough moments (universality, cited), not checked here.",
            p > n ? "p > n: the roles of p and n are symmetric in μ and σ, and the threshold still applies to the largest eigenvalue." : null,
        };
        return Report(JohnstoneName, Num(edge.Threshold), ApproximationStatus.Numerical, notes);
    }

    /// <summary>The median of the Marchenko–Pastur law of ratio c ≤ 1 and variance 1, by bisection on its CDF.</summary>
    private static double MpMedian(double c)
    {
        var (lo, hi) = Laws.MpEdges(c, 1);
        for (var i = 0; i < 200 && hi - lo > 1e-15 * hi; i++)
        {
            var mid = 0.5 * (lo + hi);
            if (Laws.MpCdf(mid, c, 1).Value < 0.5) lo = mid; else hi = mid;
        }
        return 0.5 * (lo + hi);
    }

    private static double Median(double[] values)
    {
        var x = values.OrderBy(v => v).ToArray();
        var n = x.Length;
        return n % 2 == 1 ? x[n / 2] : 0.5 * (x[n / 2 - 1] + x[n / 2]);
    }

    /// <summary>The spike ℓ (in noise units) with ℓ(1 + c/(ℓ − 1)) = λ: ℓ = [(1 + λ − c) + √((1 + λ − c)² − 4λ)]/2, or null below the edge.</summary>
    private static double? InvertBbp(double lambda, double c)
    {
        var b = 1 + lambda - c;
        var d = b * b - 4 * lambda;
        if (d < 0 || lambda <= (1 + Math.Sqrt(c)) * (1 + Math.Sqrt(c))) return null;
        return (b + Math.Sqrt(d)) / 2;
    }

    private static SymbolicResult CovarianceSpectrum(FunctionExpression f)
    {
        var a = f.Arguments;
        double[] eigs;
        int p, n;
        string source;
        var alpha = 0.05;
        if (a[0] is MatrixExpression)
        {
            var x = RealMatrix(a[0], "data matrix X");
            p = x.GetLength(0);
            n = x.GetLength(1);
            if (a.Length > 2) throw Refuse(RandomMatrixCodes.InvalidArgument, "covspectrum(X) takes only an optional level α after the matrix.");
            if (a.Length == 2) alpha = ReadAlpha(a[1]);
            if (p >= n) throw Refuse(RandomMatrixCodes.PAtLeastN, $"X has p = {p} rows and n = {n} columns; with p ≥ n the sample covariance is singular, n − p … eigenvalues sit at zero, and the median estimate of σ² breaks. Give more samples than variables.");
            var s = new double[p, p];
            for (var i = 0; i < p; i++)
                for (var j = i; j < p; j++)
                {
                    var sum = 0.0;
                    for (var k = 0; k < n; k++) sum += x[i, k] * x[j, k];
                    s[i, j] = s[j, i] = sum / n;
                }
            eigs = PolynomialOptimization.NumericKernels.SymmetricEigen(s).Values;
            source = $"Eigenvalues of S = XXᵀ/n for the {p}×{n} data matrix (rows are variables, columns samples; the data are not centered, as the white Wishart model assumes mean zero).";
        }
        else
        {
            if (a.Length < 3) throw Refuse(RandomMatrixCodes.InvalidArgument, "covspectrum(vector(λ), p, n) needs the dimension p and the sample size n.");
            eigs = Reals(a[0], "eigenvalue list");
            p = Whole(a[1], "dimension p", 1, 10_000_000);
            n = Whole(a[2], "sample size n", 2, 10_000_000);
            if (a.Length == 4) alpha = ReadAlpha(a[3]);
            if (eigs.Length != p) throw Refuse(RandomMatrixCodes.InvalidArgument, $"The list has {eigs.Length} eigenvalues but p = {p}; give all p eigenvalues of the sample covariance.");
            if (p >= n) throw Refuse(RandomMatrixCodes.PAtLeastN, $"p = {p} ≥ n = {n}: the sample covariance is singular with at least {p - n + 1} zero eigenvalues… the median estimate of σ² and the edge test assume p < n.");
            if (eigs.Any(v => v < 0)) throw Refuse(RandomMatrixCodes.InvalidArgument, "A sample covariance has no negative eigenvalues.");
            source = $"The {p} given eigenvalues of a sample covariance with n = {n} samples.";
        }
        var c = (double)p / n;
        var mpMedian = MpMedian(c);
        var median = Median(eigs);
        if (median <= 0) throw Refuse(RandomMatrixCodes.InvalidArgument, "The median eigenvalue is zero, so the noise level cannot be read from it.");
        var sigma2 = median / mpMedian;
        var edge = JohnstoneThreshold(p, n, alpha, 1);
        var scaled = eigs.Select(v => v / sigma2).OrderByDescending(v => v).ToArray();
        var outliers = scaled.Where(v => v > edge.Threshold).ToArray();
        var notes = new List<string?>
        {
            source,
            $"σ² = median(λ)/median(MP(c)) = {G16(median)}/{G16(mpMedian)} = {G16(sigma2)}, with c = p/n = {G(c)} and the Marchenko–Pastur median found by bisection on its CDF.",
            $"Edge test: λ/σ² above Johnstone's TW₁ threshold {G16(edge.Threshold)} at level α = {G(alpha)} (Marchenko–Pastur edge {G((1 + Math.Sqrt(c)) * (1 + Math.Sqrt(c)))}). Threshold in data units: {G16(edge.Threshold * sigma2)}.",
            outliers.Length == 0 ? "No eigenvalue is past the threshold: the spectrum is consistent with pure noise at this level." : $"{outliers.Length} eigenvalue{(outliers.Length == 1 ? " is" : "s are")} past the threshold.",
        };
        for (var i = 0; i < outliers.Length && i < 20; i++)
        {
            var ell = InvertBbp(outliers[i], c);
            notes.Add(ell is { } l
                ? $"Outlier {i + 1}: λ/σ² = {G(outliers[i])} implies a population spike ℓ = {G(l)} in noise units ({G(l * sigma2)} in data units), above the BBP threshold 1 + √c = {G(1 + Math.Sqrt(c))}."
                : $"Outlier {i + 1}: λ/σ² = {G(outliers[i])} is past the TW threshold but not past the edge (1 + √c)², so the BBP map has no spike for it ({RandomMatrixCodes.Subcritical}).");
        }
        if (outliers.Length > 0)
        {
            notes.Add($"{RandomMatrixCodes.BbpRealData}: the spikes invert the limiting BBP map on a finite sample, so they are estimates; the top eigenvalue fluctuates by O(n^(−1/2)) around ℓ(1 + c/(ℓ − 1)).");
            notes.Add($"{RandomMatrixCodes.OneSpikeBias}: the {outliers.Length} outlier{(outliers.Length == 1 ? "" : "s")} shift the median up by about one rank, so σ² is biased slightly upward, by O(1/p) relative.");
        }
        if (p < 50 || n < 50) notes.Add($"{RandomMatrixCodes.FiniteSize}: p = {p} or n = {n} is below 50, where the threshold is only roughly calibrated.");
        notes.Add($"{RandomMatrixCodes.NonGaussian}: the threshold assumes Gaussian noise.");
        notes.Add("The answer is (number of outliers, threshold in data units, σ²).");
        return Report(CovarianceName, Vector(Ex.Int(outliers.Length), Num(edge.Threshold * sigma2), Num(sigma2)), ApproximationStatus.Estimate, notes);
    }

    /// <summary>√r when r is the square of a rational, else null.</summary>
    private static Rational? RationalSqrt(Rational r)
    {
        if (r < Rational.Zero) return null;
        var a = IntegerSqrt(r.Numerator);
        var b = IntegerSqrt(r.Denominator);
        return a * a == r.Numerator && b * b == r.Denominator ? new Rational(a, b) : null;
    }

    private static BigInteger IntegerSqrt(BigInteger n)
    {
        if (n < 2) return n;
        var x = (BigInteger)Math.Sqrt((double)n);
        while (x * x > n) x--;
        while ((x + 1) * (x + 1) <= n) x++;
        return x;
    }

    /// <summary>The Marchenko–Pastur upper edge (1 + √c)² = 1 + c + 2√c, as an exact expression.</summary>
    private static ExpressionNode EdgeExpression(Rational c)
        => RationalSqrt(c) is { } root
            ? Exact((Rational.One + root) * (Rational.One + root))
            : Ex.Add(Exact(Rational.One + c), Ex.Mul(Ex.Int(2), Ex.Fn("sqrt", Exact(c))));

    private static SymbolicResult BbpOutlier(FunctionExpression f)
    {
        var a = f.Arguments;
        var ell = Real(a[0], "spike ℓ");
        var c = Real(a[1], "ratio c");
        if (c <= 0) throw Refuse(RandomMatrixCodes.InvalidRatio, "The ratio c = p/n must be positive.");
        if (ell <= 0) throw Refuse(RandomMatrixCodes.InvalidArgument, "The spike ℓ is a population variance in noise units and must be positive.");
        var exact = Ex.TryRational(a[0], out var le) & Ex.TryRational(a[1], out var ce);
        var critical = 1 + Math.Sqrt(c);
        var subcritical = exact ? le <= Rational.One || (le - Rational.One) * (le - Rational.One) <= ce : ell <= critical;
        var notes = new List<string?>
        {
            "Baik–Ben Arous–Péché: for the covariance I + (ℓ − 1)vvᵀ and p/n → c, the top eigenvalue of the sample covariance tends to ℓ(1 + c/(ℓ − 1)) when ℓ > 1 + √c, and sticks to the edge (1 + √c)² otherwise (cited; the real case is Baik–Silverstein and Paul).",
            $"BBP threshold 1 + √c = {G(critical)}.",
        };
        if (subcritical)
        {
            notes.Add($"{RandomMatrixCodes.Subcritical}: ℓ = {G(ell)} ≤ 1 + √c, so the spike leaves no outlier; the top eigenvalue is at the edge (1 + √c)² with Tracy–Widom fluctuations, and the sample eigenvector is asymptotically orthogonal to v.");
            return Report(BbpOutlierName, exact ? EdgeExpression(ce) : Num(critical * critical), exact ? ApproximationStatus.Exact : ApproximationStatus.Numerical, notes);
        }
        var overlap = (1 - c / ((ell - 1) * (ell - 1))) / (1 + c / (ell - 1));
        notes.Add($"Squared overlap of the top sample eigenvector with v: (1 − c/(ℓ − 1)²)/(1 + c/(ℓ − 1)) = {G(overlap)} (Paul).");
        if (exact)
        {
            var lambda = le + ce * le / (le - Rational.One);
            return Report(BbpOutlierName, Exact(lambda), ApproximationStatus.Exact, notes);
        }
        return Report(BbpOutlierName, Num(ell + c * ell / (ell - 1)), ApproximationStatus.Numerical, notes);
    }

    private static SymbolicResult BbpInvert(FunctionExpression f)
    {
        var a = f.Arguments;
        var lambda = Real(a[0], "eigenvalue λ");
        var c = Real(a[1], "ratio c");
        if (c <= 0) throw Refuse(RandomMatrixCodes.InvalidRatio, "The ratio c = p/n must be positive.");
        var edge = (1 + Math.Sqrt(c)) * (1 + Math.Sqrt(c));
        var exact = Ex.TryRational(a[0], out var le) & Ex.TryRational(a[1], out var ce);
        var inside = exact
            ? le <= Rational.One + ce || (le - Rational.One - ce) * (le - Rational.One - ce) <= new Rational(4, 1) * ce
            : lambda <= edge;
        if (inside)
            throw Refuse(RandomMatrixCodes.Subcritical, $"λ = {G(lambda)} is at or below the edge (1 + √c)² = {G(edge)}: an eigenvalue there is indistinguishable from the bulk, and every spike ℓ ≤ 1 + √c maps to the edge, so no spike can be read from it.");
        var notes = new List<string?>
        {
            "Inverts λ = ℓ(1 + c/(ℓ − 1)) on ℓ > 1 + √c: ℓ² − (1 + λ − c)ℓ + λ = 0, ℓ = [(1 + λ − c) + √((1 + λ − c)² − 4λ)]/2, the root above 1 + √c.",
            $"Edge (1 + √c)² = {G(edge)}.",
            $"{RandomMatrixCodes.BbpRealData}: applied to a sample eigenvalue this is an estimate; it uses the limiting map.",
        };
        if (exact)
        {
            var b = Rational.One + le - ce;
            var d = b * b - new Rational(4, 1) * le;
            if (RationalSqrt(d) is { } root) return Report(BbpInvertName, Exact((b + root) / new Rational(2, 1)), ApproximationStatus.Exact, notes);
            var expr = Ex.Div(Ex.Add(Exact(b), Ex.Fn("sqrt", Exact(d))), Ex.Int(2));
            return Report(BbpInvertName, expr, ApproximationStatus.Exact, notes);
        }
        return Report(BbpInvertName, Num(InvertBbp(lambda, c)!.Value), ApproximationStatus.Numerical, notes);
    }

    // ---- β-ensembles -------------------------------------------------------------------------------------------------------------------------------

    private static double Phi(double z) => 0.5 * RealSpecialFunctions.Erfc(-z / Math.Sqrt(2));

    private static SymbolicResult BetaEnsemble(FunctionExpression f)
    {
        var a = f.Arguments;
        var size = Whole(a[0], "size N", 1, 100_000_000);
        var beta = Beta(a[1]);
        var convention = "Dumitriu–Edelman tridiagonal model: diagonal N(0, 1), off-diagonal χ_(β(N−k))/√2, joint eigenvalue density ∝ Π|λᵢ − λⱼ|^β e^(−Σλᵢ²/2) for every β > 0. The beta-quarter eigenvalues of this engine's ensembles are μ = λ√(2/β).";
        if (a.Length == 2 || a.Length == 3 && IsWord(a[2], "betaquarter", "lambda"))
        {
            var quarter = a.Length == 3 && IsWord(a[2], "betaquarter");
            var exact = Ex.TryRational(a[1], out var br);
            var nr = new Rational(size, 1);
            var notes = new List<string?>
            {
                convention,
                "E Σλ² = E Tr H² = N + βN(N − 1)/2: each diagonal entry gives 1, and the k-th off-diagonal pair gives 2·E χ²_(β(N−k))/2 = β(N − k). Derived from the matrix, not sampled.",
                quarter ? "In the beta-quarter convention μ = λ√(2/β): E Σμ² = (2/β)(N + βN(N − 1)/2) = 2N/β + N(N − 1), the identity of rmensemble." : "Pass betaquarter as a third argument for the same identity in the beta-quarter convention, 2N/β + N(N − 1).",
            };
            if (exact)
            {
                var value = quarter ? new Rational(2 * size, 1) / br + nr * (nr - Rational.One) : nr + br * nr * (nr - Rational.One) / new Rational(2, 1);
                return Report(BetaEnsembleName, Exact(value), ApproximationStatus.Exact, notes);
            }
            var v = quarter ? 2.0 * size / beta + (double)size * (size - 1) : size + beta * size * (size - 1) / 2.0;
            return Report(BetaEnsembleName, Num(v), ApproximationStatus.Numerical, notes);
        }
        var mode = Word(a[2], "third argument", "maxcdf", "sample", "edge", "betaquarter");
        if (mode == "sample")
        {
            if (a.Length != 4) throw Refuse(RandomMatrixCodes.InvalidArgument, "betaensemble(N, β, sample, seed) takes a seed.");
            throw NoGenerator($"A β = {G(beta)} tridiagonal sample of size {size} (N normals and N − 1 chi variates)");
        }
        if (mode == "edge")
        {
            if (a.Length != 5) throw Refuse(RandomMatrixCodes.InvalidArgument, "betaensemble(N, β, edge, T, seed) takes the number of trials and a seed.");
            var trials = Whole(a[3], "number of trials T", 1, 100_000_000);
            if (trials < 100) throw Refuse(RandomMatrixCodes.TooFewTrials, $"T = {trials} trials: an edge study needs at least 100 for its standard error to mean anything.");
            throw NoGenerator($"An edge study of (μmax − 2√N)N^(1/6) with N = {size}, β = {G(beta)}, T = {trials}");
        }
        if (a.Length != 4) throw Refuse(RandomMatrixCodes.InvalidArgument, "betaensemble(N, β, maxcdf, x) takes the point x.");
        var x = Real(a[3], "point x");
        if (size == 1)
            return Report(BetaEnsembleName, Num(Phi(x)), ApproximationStatus.Numerical, [convention, "N = 1: the single eigenvalue is N(0, 1), so P(λ ≤ x) = Φ(x) for every β."]);
        if (size > 2)
            throw Refuse(RandomMatrixCodes.InvalidArgument, $"N = {size}: the closed-form largest-eigenvalue CDF is given for N ≤ 2. Larger N need the sampler, which needs a generator, or the N → ∞ limit twbeta for β = 1, 2, 4.");
        // P(max ≤ x) = 2·2^{β/2}√(2π)∫₀^∞ u^β e^{−u²/2} Φ(√2x − u) du / Z₂ with u = (λ₁ − λ₂)/√2 ≥ 0, v = (λ₁ + λ₂)/√2; u = s² removes the kink.
        double Integral(Func<double, double> phi)
        {
            var (s, w) = IntegralSupport.GaussLegendre(160, 0, Math.Sqrt(14));
            var sum = 0.0;
            for (var i = 0; i < s.Length; i++)
            {
                var u = s[i] * s[i];
                sum += w[i] * 2 * s[i] * Math.Pow(u, beta) * Math.Exp(-u * u / 2) * phi(u);
            }
            return 2 * Math.Pow(2, beta / 2) * Math.Sqrt(2 * Math.PI) * sum;
        }
        var z = Math.Exp(DysonGas.LogMehta(2, beta));
        var cdf = Integral(u => Phi(Math.Sqrt(2) * x - u)) / z;
        var mass = Integral(_ => 1) / z;
        return Report(BetaEnsembleName, Num(cdf), Math.Abs(mass - 1) < 1e-12 ? ApproximationStatus.Numerical : ApproximationStatus.Estimate,
        [
            convention,
            "N = 2: with u = (λ₁ − λ₂)/√2 and v = (λ₁ + λ₂)/√2, λmax ≤ x means v ≤ √2x − |u|, so P = 2·2^(β/2)√(2π)∫₀^∞ u^β e^(−u²/2) Φ(√2x − u) du / Z₂, Z₂ the Mehta integral (2π)Γ(1 + β)/Γ(1 + β/2).",
            $"160-point Gauss–Legendre in s = √u on [0, √14]; the same rule with Φ replaced by 1 gives total mass {G16(mass)}, |mass − 1| = {G(Math.Abs(mass - 1))}.",
        ]);
    }

    // ---- gap probabilities -------------------------------------------------------------------------------------------------------------------------

    /// <summary>The interval length from gapprobability(s, length|halflength); a missing convention is refused rather than guessed.</summary>
    private static (double Length, string Convention) ReadInterval(FunctionExpression f, int at)
    {
        var s = Real(f.Arguments[0], "interval size s");
        if (s < 0) throw Refuse(RandomMatrixCodes.InvalidArgument, "The interval size must be nonnegative.");
        if (f.Arguments.Length <= at)
            throw Refuse(RandomMatrixCodes.IntervalMismatch, "Say whether s is the length of the interval or its half-length (length or halflength): at unit density the two differ by a factor 2 in s and by (log 2)/4 in the asymptotic constant.");
        var word = Word(f.Arguments[at], "convention", "length", "halflength");
        return word == "length" ? (s, $"interval (0, {G(s)}) of length s = {G(s)} at unit density") : (2 * s, $"interval (−{G(s)}, {G(s)}) of half-length {G(s)}, length {G(2 * s)}, at unit density");
    }

    private static double LogGapAsymptote(double length) => -Math.Pow(Math.PI * length, 2) / 8 - Math.Log(Math.PI * length) / 4 + GapConstant;

    private static SymbolicResult GapProbability(FunctionExpression f)
    {
        var (length, convention) = ReadInterval(f, 1);
        if (length == 0) return Report(GapProbabilityName, Ex.Int(1), ApproximationStatus.Exact, ["An empty interval holds no eigenvalue: E = 1."]);
        var r = Fredholm.Determinant(Kernels.Sine, 0, length);
        if (r.Determinant < Fredholm.CancellationFloor)
            throw Refuse(RandomMatrixCodes.NeedsMultiprecision, $"E(0; {G(length)}) ≈ {G(r.Determinant)} is below 10⁻¹⁰, where the determinant is mostly rounding in the eigenvalues closest to 1; the asymptote gives exp({G(LogGapAsymptote(length))}) = {G(Math.Exp(LogGapAsymptote(length)))}, but a computed value needs multiprecision.");
        var distance = Math.Log(r.Determinant) - LogGapAsymptote(length);
        var sigma = SineSigma(Math.PI * length, r.Nodes);
        return Report(GapProbabilityName, Num(r.Determinant), r.Converged ? ApproximationStatus.Numerical : ApproximationStatus.Estimate,
        [
            $"E(0; s) = det(I − K_sine) on the {convention}, K_sine(x, y) = sin(π(x − y))/(π(x − y)), by {r.Nodes}-point Gauss–Legendre (Bornemann).",
            r.Converged ? $"The last doubling changed the determinant by {G(r.ErrorEstimate)}." : $"{RandomMatrixCodes.NotConverged}: the last doubling changed it by {G(r.ErrorEstimate)}.",
            $"σ(t) = t d/dt log E at t = π·{G(length)}: {G16(sigma.Value)}.",
            $"log E minus the Widom–Dyson asymptote −(πs)²/8 − ¼ log(πs) + ln 2/3 + 3ζ′(−1): {G(distance)}.",
        ]);
    }

    private sealed record SigmaValue(double Value, double Error);

    /// <summary>
    /// σ(t) = t d/dt log E(0; t/π) = −s R(s, s) with s = t/π, R = K(I − K)⁻¹ the resolvent on (0, s): d/ds log det(I − K)|_(0,s) = −R(s, s). By Nyström,
    /// R(s, s) = K(s, s) + Σ K(s, xᵢ)√wᵢ [(I − A)⁻¹]ᵢⱼ √wⱼ K(xⱼ, s); the m and 2m values differ by the error figure.
    /// </summary>
    private static SigmaValue SineSigma(double t, int nodes)
    {
        var s = t / Math.PI;
        double At(int m)
        {
            var (x, w) = IntegralSupport.GaussLegendre(m, 0, s);
            var a = new double[m, m + 1];
            for (var i = 0; i < m; i++)
            {
                for (var j = 0; j < m; j++) a[i, j] = (i == j ? 1 : 0) - Math.Sqrt(w[i]) * Kernels.Sine(x[i], x[j]) * Math.Sqrt(w[j]);
                a[i, m] = Math.Sqrt(w[i]) * Kernels.Sine(x[i], s);
            }
            var y = Solve(a, m);
            var r = 1.0;
            for (var i = 0; i < m; i++) r += Kernels.Sine(s, x[i]) * Math.Sqrt(w[i]) * y[i];
            return -s * r;
        }
        var m0 = Math.Max(nodes, 30);
        var coarse = At(m0);
        var fine = At(2 * m0);
        return new SigmaValue(fine, Math.Abs(fine - coarse));
    }

    /// <summary>Gaussian elimination with partial pivoting on the augmented m×(m + 1) matrix.</summary>
    private static double[] Solve(double[,] a, int m)
    {
        for (var c = 0; c < m; c++)
        {
            var p = c;
            for (var r = c + 1; r < m; r++) if (Math.Abs(a[r, c]) > Math.Abs(a[p, c])) p = r;
            if (a[p, c] == 0) throw Refuse(RandomMatrixCodes.Cancellation, "I − K is singular on the grid.");
            if (p != c) for (var k = c; k <= m; k++) (a[c, k], a[p, k]) = (a[p, k], a[c, k]);
            for (var r = c + 1; r < m; r++)
            {
                var factor = a[r, c] / a[c, c];
                if (factor == 0) continue;
                for (var k = c; k <= m; k++) a[r, k] -= factor * a[c, k];
            }
        }
        var y = new double[m];
        for (var r = m - 1; r >= 0; r--)
        {
            var sum = a[r, m];
            for (var k = r + 1; k < m; k++) sum -= a[r, k] * y[k];
            y[r] = sum / a[r, r];
        }
        return y;
    }

    private static SymbolicResult GapSigma(FunctionExpression f)
    {
        var t = Real(f.Arguments[0], "argument t");
        if (t <= 0) throw Refuse(RandomMatrixCodes.InvalidArgument, "σ(t) is defined for t > 0; σ(t) ~ −t/π as t → 0.");
        var length = t / Math.PI;
        var det = Fredholm.Determinant(Kernels.Sine, 0, length + 0.2);
        if (det.Determinant < Fredholm.CancellationFloor)
            throw Refuse(RandomMatrixCodes.NeedsMultiprecision, $"At t = {G(t)} the gap probability is below 10⁻¹⁰ and the resolvent is dominated by rounding; the asymptote σ ≈ −t²/4 − 1/4 = {G(-t * t / 4 - 0.25)} needs multiprecision to check.");
        var nodes = det.Nodes;
        var h = Math.Min(0.02, t / 4);
        double S(double u) => SineSigma(u, nodes).Value;
        var center = SineSigma(t, nodes);
        double sm2 = S(t - 2 * h), sm1 = S(t - h), sp1 = S(t + h), sp2 = S(t + 2 * h);
        var d1 = (sm2 - 8 * sm1 + 8 * sp1 - sp2) / (12 * h);
        var d2 = (-sm2 + 16 * sm1 - 30 * center.Value + 16 * sp1 - sp2) / (12 * h * h);
        var residual = Math.Pow(t * d2, 2) + 4 * (t * d1 - center.Value) * (t * d1 - center.Value + d1 * d1);
        var scale = Math.Pow(t * d2, 2) + 4 * Math.Abs(t * d1 - center.Value) * (Math.Abs(t * d1 - center.Value) + d1 * d1);
        var relative = Math.Abs(residual) / Math.Max(scale, 1e-300);
        var notes = new List<string?>
        {
            $"σ(t) = −s R(s, s) with s = t/π = {G(length)} and R the resolvent of the sine kernel on (0, s), by the Nyström method with {Math.Max(nodes, 30)} and {2 * Math.Max(nodes, 30)} nodes; they differ by {G(center.Error)}.",
            $"Painlevé V in σ-form (Jimbo, Miwa, Môri and Sato): (tσ″)² + 4(tσ′ − σ)(tσ′ − σ + σ′²) = 0. With fourth-order differences (h = {G(h)}), σ′ = {G(d1)}, σ″ = {G(d2)}, the residual is {G(residual)}, relative to the size of its terms {G(relative)}.",
            "Small-t behaviour σ(t) = −t/π − (t/π)² − … ; large-t behaviour σ(t) = −t²/4 − 1/4 + O(t⁻²).",
        };
        if (t >= 6) notes.Add($"Large-t check: −t²/4 − 1/4 = {G(-t * t / 4 - 0.25)}, difference {G(center.Value + t * t / 4 + 0.25)}, of order t⁻² = {G(1 / (t * t))}.");
        var status = relative < 1e-6 && center.Error < 1e-10 ? ApproximationStatus.Numerical : ApproximationStatus.Estimate;
        if (relative >= 1e-6) notes.Add($"The σ-form residual is above 10⁻⁶ relative; the value is an estimate.");
        return Report(GapSigmaName, Num(center.Value), status, notes);
    }

    private static SymbolicResult GapConstantCall(FunctionExpression f)
    {
        var (length, convention) = ReadInterval(f, 1);
        var tol = f.Arguments.Length == 3 ? Real(f.Arguments[2], "tolerance") : 1e-3;
        if (tol <= 0) throw Refuse(RandomMatrixCodes.InvalidArgument, "The tolerance must be positive.");
        if (length <= 0) throw Refuse(RandomMatrixCodes.InvalidArgument, "The asymptote is for long intervals; give s > 0.");
        var r = Fredholm.Determinant(Kernels.Sine, 0, length);
        if (r.Determinant < Fredholm.CancellationFloor)
            throw Refuse(RandomMatrixCodes.NeedsMultiprecision, $"E(0; {G(length)}) is below 10⁻¹⁰; the constant can be approached further only with multiprecision.");
        var estimate = Math.Log(r.Determinant) + Math.Pow(Math.PI * length, 2) / 8 + Math.Log(Math.PI * length) / 4;
        var distance = estimate - GapConstant;
        var notes = new List<string?>
        {
            $"log E(0; s) + (πs)²/8 + ¼ log(πs) on the {convention}, from the sine-kernel Fredholm determinant ({r.Nodes} nodes).",
            $"Widom–Dyson constant c₀ = ln 2/3 + 3ζ′(−1) = {G16(GapConstant)} (Dyson conjectured it; Krasovsky, and Ehrhardt, proved it). The distance is {G(distance)}.",
            "With the half-length variable t = πs/2 the same asymptote reads −t²/2 − ¼ log t + ln 2/12 + 3ζ′(−1): the two forms differ by (log 2)/4 in the constant, which is why the convention must be stated.",
            Math.Abs(distance) > tol ? $"{RandomMatrixCodes.AsymptoticNotReached}: the distance {G(distance)} exceeds the tolerance {G(tol)}; the corrections fall like s⁻², and the interval at which they would drop below the tolerance has E under the double-precision floor or near it." : $"Within the tolerance {G(tol)}.",
        };
        return Report(GapConstantName, Num(estimate), Math.Abs(distance) > tol ? ApproximationStatus.Estimate : ApproximationStatus.Numerical, notes);
    }

    private static SymbolicResult GueGap(FunctionExpression f)
    {
        var size = Whole(f.Arguments[0], "size N", 1, 400);
        var spacings = Real(f.Arguments[1], "number of mean spacings L");
        if (spacings < 0) throw Refuse(RandomMatrixCodes.InvalidArgument, "L must be nonnegative.");
        if (spacings == 0) return Report(GueGapName, Ex.Int(1), ApproximationStatus.Exact, ["An empty interval holds no eigenvalue."]);
        var half = spacings * Math.PI / (2 * Math.Sqrt(size));
        var r = Fredholm.Determinant((x, y) => Kernels.Hermite(size, x, y), -half, half);
        var limit = Fredholm.Determinant(Kernels.Sine, 0, spacings);
        return Report(GueGapName, Num(r.Determinant), r.Converged ? ApproximationStatus.Numerical : ApproximationStatus.Estimate,
        [
            $"GUE of size {size} in the weight e^(−Tr H²/2): the density at 0 is √N/π, so L mean spacings are the interval (−Lπ/(2√N), Lπ/(2√N)) = ±{G(half)}.",
            $"det(I − K_N) on it with the Hermite kernel K_N, {r.Nodes} Gauss–Legendre nodes, last doubling change {G(r.ErrorEstimate)}.",
            $"Sine-kernel limit E(0; {G(spacings)}) = {G16(limit.Determinant)}; the finite-N difference is {G(r.Determinant - limit.Determinant)}, of order 1/N².",
        ]);
    }

    // ---- Monte Carlo -------------------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult McVerdict(FunctionExpression f)
    {
        var a = f.Arguments;
        var estimate = Real(a[0], "estimate");
        var se = Real(a[1], "standard error");
        var trials = Whole(a[2], "number of trials T", 1, int.MaxValue);
        var reference = Real(a[3], "reference value");
        var allowance = a.Length == 5 ? Real(a[4], "bias allowance") : 0;
        if (se <= 0) throw Refuse(RandomMatrixCodes.InvalidArgument, "The standard error must be positive.");
        if (allowance < 0) throw Refuse(RandomMatrixCodes.InvalidArgument, "The bias allowance must be nonnegative.");
        if (trials < 100) throw Refuse(RandomMatrixCodes.TooFewTrials, $"T = {trials}: with fewer than 100 trials the standard error is itself too uncertain for a 4-SE verdict.");
        var deviation = estimate - reference;
        var z = deviation / se;
        string verdict;
        var notes = new List<string?> { $"z = (estimate − reference)/SE = ({G(estimate)} − {G(reference)})/{G(se)} = {G(z)} with T = {trials}." };
        if (Math.Abs(z) <= 4)
        {
            verdict = "consistent";
            notes.Add("|z| ≤ 4: consistent with the reference.");
        }
        else if (Math.Abs(deviation) <= 4 * se + allowance)
        {
            verdict = "bias";
            notes.Add($"{RandomMatrixCodes.McBias}: |z| > 4 but |estimate − reference| = {G(Math.Abs(deviation))} is within 4 SE plus the declared finite-N bias allowance {G(allowance)}.");
        }
        else
        {
            verdict = "inconsistent";
            notes.Add($"{RandomMatrixCodes.McInconsistent}: |estimate − reference| = {G(Math.Abs(deviation))} exceeds 4 SE + allowance = {G(4 * se + allowance)}.");
        }
        return Report(McVerdictName, Ex.Sym(verdict), ApproximationStatus.Exact, notes);
    }

    private static SymbolicResult SpacingRatio(FunctionExpression f)
    {
        var a = f.Arguments;
        if (a[0] is FunctionExpression { Name: "vector" })
        {
            if (a.Length != 1) throw Refuse(RandomMatrixCodes.InvalidArgument, "spacingratio(vector(λ)) takes one list.");
            var x = Reals(a[0], "eigenvalue list", 100_000).OrderBy(v => v).ToArray();
            if (x.Length < 8) throw Refuse(RandomMatrixCodes.InvalidArgument, $"{x.Length} eigenvalues are too few; the bulk half needs at least 8.");
            var lo = x.Length / 4;
            var hi = 3 * x.Length / 4;
            double sum = 0;
            var count = 0;
            for (var i = Math.Max(lo, 1); i < hi && i + 1 < x.Length; i++)
            {
                double s1 = x[i] - x[i - 1], s2 = x[i + 1] - x[i];
                if (s1 == 0 && s2 == 0) continue;
                sum += Math.Min(s1, s2) / Math.Max(s1, s2);
                count++;
            }
            var mean = sum / count;
            return Report(SpacingRatioName, Num(mean), ApproximationStatus.Numerical,
            [
                $"⟨r̃⟩ over the {count} ratios r̃ᵢ = min(sᵢ, sᵢ₊₁)/max(sᵢ, sᵢ₊₁) with centre index from N/4 to 3N/4 of the sorted spectrum, so the edges are left out. No unfolding is needed: the ratio does not depend on the local density.",
                "References (Atas, Bogomolny, Giraud and Roux 2013): Poisson 2 ln 2 − 1 ≈ 0.3863, GOE ≈ 0.5307, GUE ≈ 0.5996, GSE ≈ 0.6744.",
            ]);
        }
        var family = Word(a[0], "first argument", "poisson", "goe", "gue", "gse");
        var surmise = a.Length == 2 && (IsWord(a[1], "surmise") ? true : throw Refuse(RandomMatrixCodes.InvalidArgument, "The second argument must be surmise."));
        var sqrt3 = Ex.Fn("sqrt", Ex.Int(3));
        if (family == "poisson")
            return Report(SpacingRatioName, Ex.Sub(Ex.Mul(Ex.Int(2), Ex.Fn("ln", Ex.Int(2))), Ex.Int(1)), ApproximationStatus.Exact,
                ["Independent levels: the ratio r = sᵢ₊₁/sᵢ has density 1/(1 + r)², so ⟨min(r, 1/r)⟩ = 2 ln 2 − 1 exactly."]);
        if (surmise)
        {
            ExpressionNode value = family switch
            {
                "goe" => Ex.Sub(Ex.Int(4), Ex.Mul(Ex.Int(2), sqrt3)),
                "gue" => Ex.Sub(Ex.Div(Ex.Mul(Ex.Int(2), sqrt3), Ex.Pi), Exact(new Rational(1, 2))),
                _ => Ex.Sub(Ex.Div(Ex.Mul(Ex.Int(32), sqrt3), Ex.Mul(Ex.Int(15), Ex.Pi)), Exact(new Rational(1, 2))),
            };
            return Report(SpacingRatioName, value, ApproximationStatus.Exact,
                ["The Wigner-like surmise from 3×3 matrices, P(r) ∝ (r + r²)^β/(1 + r + r²)^(1 + 3β/2), integrates to this exactly (Atas et al. 2013). It is the 3×3 value, not the large-N one."]);
        }
        var numeric = family switch { "goe" => 0.5307, "gue" => 0.5996, _ => 0.6744 };
        return Report(SpacingRatioName, Num(numeric), ApproximationStatus.Estimate,
        [
            $"The large-N value for the {family.ToUpperInvariant()} from numerical diagonalization (Atas, Bogomolny, Giraud and Roux 2013), 0.{numeric.ToString("0.0000", System.Globalization.CultureInfo.InvariantCulture)[2..]} ± 0.0001: a fitted number, not a closed form, so the error figure is an estimate, not a bound.",
            "Pass surmise for the exact 3×3 surmise value.",
        ]);
    }

    private static SymbolicResult McRun(FunctionExpression f)
    {
        var name = f.Arguments[0] switch { SymbolExpression s => s.Name, _ => throw Refuse(RandomMatrixCodes.InvalidArgument, "The experiment is named by a word.") };
        var trials = Whole(f.Arguments[1], "number of trials T", 1, int.MaxValue);
        if (trials < 100) throw Refuse(RandomMatrixCodes.TooFewTrials, $"T = {trials}: a Monte Carlo study needs at least 100 trials.");
        throw NoGenerator($"The Monte Carlo study {name} with T = {trials}");
    }

    private static SymbolicResult McHash(FunctionExpression f)
    {
        _ = Real(f.Arguments[0], "seed");
        throw NoGenerator("Replaying a keyed stream to check its hash");
    }
}
