using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.FunctionSpaces;
using VoltaMathEngine.Graphing;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.SpecialFunctions;
using VoltaMathEngine.Symbolics;
using EM = VoltaMathEngine.RandomMatrices.EquilibriumMeasure;
using OPA = VoltaMathEngine.RandomMatrices.OrthogonalPolynomialAsymptotics;
using RH = VoltaMathEngine.RandomMatrices.RiemannHilbert;

namespace VoltaMathEngine.RandomMatrices;

internal static partial class RandomMatrixOperations
{
    private static IEnumerable<(string Name, string Description, Func<ExpressionNode, SymbolicContext, SymbolicResult> Handler)> PolynomialCalls =>
    [
        ("rmt-equilibrium-measure", "Equilibrium measure of an even quartic potential: support, density, moments, Euler–Lagrange check and regime",
            (e, _) => Guard(e, "rmt-equilibrium-measure", "eqmeasure", 1, 4, PolyEquilibrium)),
        ("rmt-coulomb-gas", "Minimiser of the discrete Coulomb gas energy compared with the equilibrium measure",
            (e, _) => Guard(e, "rmt-coulomb-gas", "coulombgas", 2, 3, PolyCoulombGas)),
        ("rmt-plancherel-rotach", "Plancherel–Rotach asymptotics of the Hermite functions against the exact recurrence",
            (e, _) => Guard(e, "rmt-plancherel-rotach", "plancherel", 2, 5, PolyPlancherel)),
        ("rmt-szego-limit", "Toeplitz determinants against the strong Szegő limit, behind a smoothness gate",
            (e, _) => Guard(e, "rmt-szego-limit", "szego", 3, 3, PolySzego)),
        ("rmt-fisher-hartwig", "Toeplitz determinants of the Fisher–Hartwig root symbol against the exact product",
            (e, _) => Guard(e, "rmt-fisher-hartwig", "fisherhartwig", 2, 2, PolyFisherHartwig)),
        ("rmt-riemann-hilbert-y", "The Fokas–Its–Kitaev Riemann–Hilbert solution Y for orthogonal polynomials with determinant, jump and normalization checks",
            (e, _) => Guard(e, "rmt-riemann-hilbert-y", "rhy", 2, 8, PolyRiemannHilbert)),
        ("rmt-riemann-hilbert-recurrence", "The recurrence coefficient a_n² read from the 1/z term of the Riemann–Hilbert solution",
            (e, _) => Guard(e, "rmt-riemann-hilbert-recurrence", "rhrecurrence", 1, 7, PolyRecurrenceFromY)),
        ("rmt-steepest-descent", "Cited Deift–Zhou statement for varying quartic weights, each line tagged cited or checked, with string-equation checks",
            (e, _) => Guard(e, "rmt-steepest-descent", "steepestdescent", 1, 5, PolySteepestDescent)),
    ];

    private static string PolyComplex(Complex z)
    {
        var small = 1e-14 * z.Magnitude;
        var re = Math.Abs(z.Real) <= small ? 0 : z.Real;
        var im = Math.Abs(z.Imaginary) <= small ? 0 : z.Imaginary;
        if (im == 0) return G(re);
        return re == 0 ? $"{G(im)}i" : $"{G(re)} {(im < 0 ? "−" : "+")} {G(Math.Abs(im))}i";
    }

    // ---- potentials ----------------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// Reads a potential from the leading arguments: a number g (V = x²/2 + g x⁴), vector(c₁, c₃) (V = c₁x²/2 + c₃x⁴/4), or a polynomial V and its variable.
    /// Returns the index of the first argument after the potential.
    /// </summary>
    private static (EM.Potential V, int Next, string Text) PolyPotential(FunctionExpression f)
    {
        var first = f.Arguments[0];
        EM.Potential v;
        int next;
        if (first is FunctionExpression { Name: "vector" } vec)
        {
            var c = Reals(vec, "coefficient vector (c₁, c₃)", 2);
            if (c.Length != 2) throw Refuse(RandomMatrixCodes.InvalidArgument, "The coefficient vector must be vector(c₁, c₃) for V = c₁x²/2 + c₃x⁴/4.");
            v = new EM.Potential(c[0], c[1], 0);
            next = 1;
        }
        else if (IsNumber(first))
        {
            var g = Real(first, "quartic coupling g");
            v = new EM.Potential(1, 4 * g, 0);
            next = 1;
        }
        else
        {
            if (f.Arguments.Length < 2 || f.Arguments[1] is not SymbolExpression variable)
                throw Refuse(RandomMatrixCodes.InvalidArgument, "Give the potential as a number g, as vector(c₁, c₃), or as a polynomial followed by its variable.");
            if (!RPoly.TryParse(first, variable.Name, out var p))
                throw Refuse(RandomMatrixCodes.InvalidArgument, $"The potential must be a polynomial in {variable.Name} with rational coefficients.");
            for (var k = 1; k <= p.Degree; k += 2)
                if (p[k] != Rational.Zero) throw Refuse(RandomMatrixCodes.NonEven, $"The potential has a nonzero coefficient of {variable.Name}^{k}; only even potentials are supported (an odd part moves the support off centre and needs a non-symmetric one-cut ansatz).");
            if (p.Degree > 4) throw Refuse(RandomMatrixCodes.PotentialDegree, $"The potential has degree {p.Degree}; only even potentials of degree 2 or 4 are supported.");
            v = new EM.Potential(2 * p[2].ToDouble(), 4 * p[4].ToDouble(), p[0].ToDouble());
            next = 2;
        }
        if (v.C3 < 0) throw Refuse(RandomMatrixCodes.NotConfining, $"The quartic coefficient c₃ = {G(v.C3)} is negative, so V → −∞ and the energy is unbounded below; no equilibrium measure exists.");
        if (EM.MassRoot(v.C1, v.C3) is null)
            throw Refuse(RandomMatrixCodes.NoMassSolution, $"The mass equation 3c₃a⁴/16 + c₁a²/4 = 1 has no positive root for c₁ = {G(v.C1)}, c₃ = {G(v.C3)} (a potential that does not grow is not confining).");
        var text = $"V = {G(v.C1)}x²/2 + {G(v.C3)}x⁴/4" + (v.V0 != 0 ? $" + {G(v.V0)}" : "");
        return (v, next, text);
    }

    /// <summary>The equilibrium measure in the requested regime, refusing with the regime code otherwise.</summary>
    private static (EM.Measure Measure, EM.Regime Regime) PolyMeasure(EM.Potential v, bool twoCut)
    {
        var solve = EM.SolveOneCut(v);
        if (!twoCut)
        {
            if (solve.Regime == EM.Regime.MultiCut)
                throw Refuse(RandomMatrixCodes.MultiCut, $"h(0) = c₁ + c₃a²/2 = {G(solve.H0)} < 0 for the one-cut ansatz, so its density would be negative near 0: the equilibrium measure has more than one cut. Ask for twocut (symmetric quartic only); no one-cut density is returned.");
            return (EM.OneCut(v, solve), solve.Regime);
        }
        if (solve.Regime == EM.Regime.Critical)
            throw Refuse(RandomMatrixCodes.Critical, $"h(0) = {G(solve.H0)} is zero within 10⁻¹⁰: the two cuts have merged at 0 (b = 0). This is the critical one-cut measure; ask for onecut to get it.");
        var m = EM.TwoCut(v);
        if (m is null)
            throw Refuse(RandomMatrixCodes.OneCut, $"h(0) = {G(solve.H0)} > 0, so the equilibrium measure has one cut [−a, a] with a² = {G(solve.A2)}; it has no two-cut form.");
        return (m, EM.Regime.MultiCut);
    }

    private static SymbolicResult PolyEquilibrium(FunctionExpression f)
    {
        var (v, next, text) = PolyPotential(f);
        double? x0 = null;
        var twoCut = false;
        for (var i = next; i < f.Arguments.Length; i++)
        {
            if (IsWord(f.Arguments[i], "onecut", "twocut")) twoCut = Word(f.Arguments[i], "regime", "onecut", "twocut") == "twocut";
            else if (x0 is null) x0 = Real(f.Arguments[i], "evaluation point x₀");
            else throw Refuse(RandomMatrixCodes.InvalidArgument, "After the potential, give at most an evaluation point and the word onecut or twocut.");
        }
        var (m, regime) = PolyMeasure(v, twoCut);
        var mass = m.Moment(0);
        if (!(Math.Abs(mass - 1) <= EM.MassTolerance))
            throw Refuse(RandomMatrixCodes.MassFailed, $"The computed density has total mass {G16(mass)}, not 1 within 10⁻¹².");
        var el = EM.Check(m);
        if (!el.Passed)
            throw Refuse(RandomMatrixCodes.EulerLagrangeFailed, $"The Euler–Lagrange check failed: spread of U = 2∫log|x − y|dμ(y) − V(x) over the support {G(el.Spread)} (tolerance 10⁻¹⁰), largest U − ℓ outside {G(el.OutsideGaps.Max())}.");
        var m2 = m.Moment(2);
        var energy = (m.MeanPotential() - el.Ell) / 2;
        var items = new List<double>();
        if (m.TwoCut) items.Add(m.B);
        items.AddRange([m.A, m2, el.Ell, energy]);
        if (x0 is double x) items.Add(m.Density(x));
        var notes = new List<string?>
        {
            $"potential: {text}",
            m.TwoCut
                ? $"two cuts [−a, −b] ∪ [b, a] with a² = {G(m.A * m.A)}, b² = {G(m.B * m.B)}; density (c₃/2π)|x|√((a² − x²)(x² − b²))"
                : $"one cut [−a, a] with a² = {G16(m.A * m.A)} (the positive root of 3c₃a⁴/16 + c₁a²/4 = 1); density h(x)√(a² − x²)/(2π) with h(x) = {G(v.C3)}x² + {G(m.H0)}",
            regime == EM.Regime.Critical
                ? $"{RandomMatrixCodes.Critical}: h(0) = {G(m.H0)} is zero within 10⁻¹⁰, so the density vanishes quadratically at 0; this is the critical measure between one and two cuts, and it is not regular"
                : $"regime: {(m.TwoCut ? "two-cut" : "one-cut")}{(el.Regular ? ", regular (h ≠ 0 on the support and U < ℓ strictly outside)" : ", not regular")}",
            v.C1 < 0 && !m.TwoCut && regime == EM.Regime.OneCut ? $"double well (c₁ < 0) still in the one-cut regime: h(0) = {G(m.H0)} > 0" : null,
            $"answer: {(m.TwoCut ? "(b, a, m₂, ℓ, I)" : "(a, m₂, ℓ, I)")}{(x0 is null ? "" : ", density at x₀")}; m₂ = ∫x²dμ, ℓ the Euler–Lagrange constant, I(μ) = −∫∫log|x − y|dμdμ + ∫V dμ = (∫V dμ − ℓ)/2",
            $"mass ∫dμ = {G16(mass)}; m₄ = {G(m.Moment(4))}",
            $"Euler–Lagrange: U = 2∫log|x − y|dμ(y) − V(x) at nine support points has spread {G(el.Spread)} around ℓ = {G16(el.Ell)}",
            $"U − ℓ outside the support at x = {List(el.OutsidePoints)}: {List(el.OutsideGaps)} (all ≤ 0)",
            "the logarithmic potential is computed from the Chebyshev series of log|z − cos θ| against the density's cosine coefficients (exact for this polynomial density); moments by 64-point Gauss–Legendre in θ",
            "existence and uniqueness of the minimiser are cited (Bleher, Prop. 4.1; Deift–Kriecherbauer–McLaughlin), not proved here",
        };
        return Report("rmt-equilibrium-measure", Vector(items), ApproximationStatus.Numerical, notes);
    }

    private static SymbolicResult PolyCoulombGas(FunctionExpression f)
    {
        var (v, next, text) = PolyPotential(f);
        if (next != f.Arguments.Length - 1) throw Refuse(RandomMatrixCodes.InvalidArgument, "coulombgas takes the potential and then the number of charges N.");
        var n = Whole(f.Arguments[next], "number of charges N", 2, 300);
        var solve = EM.SolveOneCut(v);
        var measure = solve.Regime == EM.Regime.MultiCut ? EM.TwoCut(v) : EM.OneCut(v, solve);
        var start = measure?.A ?? 2;
        var gas = EM.Coulomb(v, n, start);
        if (!gas.Converged)
            throw Refuse(RandomMatrixCodes.GasUnconverged, $"Newton's method stopped after {gas.Iterations} steps with largest gradient component {G(gas.Gradient)} (tolerance {G(1e-11 * n)}).");
        var sumSquares = gas.Points.Sum(x => x * x);
        var meanSquare = sumSquares / n;
        var edge = gas.Points.Max(Math.Abs);
        var notes = new List<string?>
        {
            $"potential: {text}; N = {n} charges",
            "answer: (⟨x²⟩, max|x|) of the minimiser of H = −Σ_(j≠k) log|x_j − x_k| + N Σ V(x_j)",
            $"Newton with a Levenberg shift converged in {gas.Iterations} steps; largest gradient component {G(gas.Gradient)}; H = {G16(gas.Energy)}",
        };
        if (v.C3 == 0)
        {
            // for V = c₁x²/2 the minimiser is √(2/(N c₁)) times the zeros of H_N, whose squares sum to N(N − 1)/2
            var exact = (n - 1) / v.C1;
            var gap = Math.Abs(sumSquares - exact);
            if (!(gap <= 1e-9 * Math.Max(1, exact)))
                throw Refuse(RandomMatrixCodes.GasUnconverged, $"For a quadratic potential the minimiser is √(2/(Nc₁)) times the Hermite zeros, so Σx² = (N − 1)/c₁ = {G(exact)}; the computed sum is {G16(sumSquares)}.");
            notes.Add($"exact identity: Σx² = (N − 1)/c₁ = {G(exact)} (scaled Hermite zeros); computed {G16(sumSquares)}, difference {G(gap)}");
        }
        if (measure is not null)
        {
            var m2 = measure.Moment(2);
            notes.Add($"equilibrium measure: m₂ = {G(m2)}, edge a = {G(measure.A)}; ⟨x²⟩ − m₂ = {G(meanSquare - m2)}, max|x| − a = {G(edge - measure.A)} (finite-N effect; no convergence rate is claimed)");
        }
        else notes.Add("the potential is critical; the comparison uses no equilibrium values");
        return Report("rmt-coulomb-gas", Vector(new[] { meanSquare, edge }), ApproximationStatus.Numerical, notes);
    }

    // ---- Plancherel–Rotach -----------------------------------------------------------------------------------------------------------------------

    private static SymbolicResult PolyPlancherel(FunctionExpression f)
    {
        var args = f.Arguments.ToList();
        var scaled = true;
        if (IsWord(args[^1], "unscaled", "scaled"))
        {
            scaled = Word(args[^1], "recurrence", "unscaled", "scaled") == "scaled";
            args.RemoveAt(args.Count - 1);
        }
        if (args.Count is not (2 or 4)) throw Refuse(RandomMatrixCodes.InvalidArgument, "plancherel takes (n, φ) or (n, φ₁, φ₂, count), optionally followed by unscaled.");
        var n = Whole(args[0], "degree n", 1, 1_000_000);
        var margin = OPA.TurningMargin(n);
        double[] phis;
        if (args.Count == 2) phis = [Real(args[1], "angle φ")];
        else
        {
            var lo = Real(args[1], "angle φ₁");
            var hi = Real(args[2], "angle φ₂");
            var count = Whole(args[3], "number of angles", 2, 2000);
            if (!(hi > lo)) throw Refuse(RandomMatrixCodes.InvalidArgument, "The angle range must have φ₁ < φ₂.");
            phis = [.. Enumerable.Range(0, count).Select(j => lo + (hi - lo) * j / (count - 1))];
        }
        foreach (var phi in phis)
        {
            if (!(phi > 0 && phi < Math.PI)) throw Refuse(RandomMatrixCodes.InvalidArgument, $"The angle φ = {G(phi)} must lie in (0, π).");
            if (Math.Min(phi, Math.PI - phi) < margin)
                throw Refuse(RandomMatrixCodes.TurningPoint, $"φ = {G(phi)} is within n^(−1/3) = {G(margin)} of {(phi < Math.PI / 2 ? "0" : "π")}: there n·sin³φ < 1, x is in the Airy layer of width n^(−1/6) around the turning point √(2n + 1), and the oscillatory form does not apply.");
        }
        var points = phis.Select(phi => OPA.Plancherel(n, phi, scaled)).ToArray();
        var under = points.FirstOrDefault(p => p.Underflow);
        if (under is not null)
            throw Refuse(RandomMatrixCodes.RecurrenceUnderflow, $"The unscaled recurrence starts from π^(−1/4)e^(−x²/2) at x = {G(under.X)}, which is below the smallest normal double (x²/2 = {G(under.X * under.X / 2)} > 708); the recurrence would return garbage. Drop unscaled to use the rescaled recurrence.");
        var notes = new List<string?>
        {
            $"ψ_n(x) = e^(−x²/2)H_n(x)/√(2ⁿ n! √π) at x = √(2n + 1) cos φ by the three-term recurrence {(scaled ? "with running rescaling (the log scale carried separately)" : "without rescaling")}",
            "leading form (2/(π²n))^(1/4)(sin φ)^(−1/2) sin[(n/2 + 1/4)(sin 2φ − 2φ) + 3π/4]; the scaled error is n(ψ_n − leading)/amplitude, which stays bounded when the relative error is O(1/n)",
            $"turning-point gate: φ must stay n^(−1/3) = {G(margin)} away from 0 and π",
            "the Plancherel–Rotach statement itself is not transcribed from the 1929 paper (not retrieved); this compares the form above with the exact function; the error constant is empirical",
        };
        if (points.Length == 1)
        {
            var p = points[0];
            notes.Insert(0, $"answer: (ψ_n(x), leading form, scaled error) at n = {n}, φ = {G(p.Phi)}, x = {G(p.X)}");
            return Report("rmt-plancherel-rotach", Vector(new[] { p.Exact, p.Leading, p.ScaledError }), ApproximationStatus.Estimate, notes);
        }
        var worst = points.MaxBy(p => Math.Abs(p.ScaledError))!;
        notes.Insert(0, $"answer: (max |scaled error|, φ where it occurs) over {points.Length} equally spaced φ in [{G(phis[0])}, {G(phis[^1])}] at n = {n}");
        return Report("rmt-plancherel-rotach", Vector(new[] { Math.Abs(worst.ScaledError), worst.Phi }), ApproximationStatus.Estimate, notes);
    }

    // ---- Szegő and Fisher–Hartwig ----------------------------------------------------------------------------------------------------------------

    private static int[] PolySizes(ExpressionNode node, int maximum)
    {
        var values = Reals(node, "list of sizes n", 16);
        return [.. values.Select((v, i) => v == Math.Floor(v) && v >= 1 && v <= maximum
            ? (int)v
            : throw Refuse(RandomMatrixCodes.InvalidArgument, $"Size {i + 1} must be a whole number from 1 to {maximum}."))];
    }

    private static SymbolicResult PolySzego(FunctionExpression f)
    {
        var sizes = PolySizes(f.Arguments[2], 400);
        Func<double, double> symbol;
        double? exactLogE = null;
        double a = 0, b = 0;
        string text;
        if (IsNumber(f.Arguments[0]) && IsNumber(f.Arguments[1]))
        {
            a = Real(f.Arguments[0], "coefficient a");
            b = Real(f.Arguments[1], "coefficient b");
            symbol = t => Math.Exp(2 * a * Math.Cos(t) + 2 * b * Math.Cos(2 * t));
            exactLogE = a * a + 2 * b * b;
            text = $"f(θ) = exp(2·{G(a)} cos θ + 2·{G(b)} cos 2θ)";
        }
        else
        {
            if (f.Arguments[1] is not SymbolExpression variable) throw Refuse(RandomMatrixCodes.InvalidArgument, "Give the symbol as numbers a, b (for exp(2a cos θ + 2b cos 2θ)) or as an expression followed by its angle variable.");
            var compiled = IntegralSupport.TryCompile(f.Arguments[0], variable.Name)
                ?? throw Refuse(RandomMatrixCodes.InvalidArgument, $"The symbol cannot be evaluated as a function of {variable.Name}.");
            symbol = t =>
            {
                var value = compiled(t);
                return Math.Abs(value.Imaginary) <= 1e-14 * Math.Max(1, Math.Abs(value.Real)) ? value.Real : double.NaN;
            };
            text = $"f({variable.Name}) given on the unit circle";
        }
        var analysis = OPA.Analyse(symbol);
        switch (analysis.Class)
        {
            case OPA.SymbolClass.NotFinite:
                throw Refuse(RandomMatrixCodes.InvalidArgument, "The symbol is not real and finite at every sample angle (a complex or singular symbol is outside this check).");
            case OPA.SymbolClass.Vanishing:
                throw Refuse(RandomMatrixCodes.FisherHartwig, $"The symbol has minimum {G(analysis.Minimum)} on the grid (maximum {G(analysis.Maximum)}): it changes sign or vanishes (a zero between samples shows as coefficients of log f decaying only like 1/k with min f below 10⁻² max f). A zero or sign change is a Fisher–Hartwig singularity, D_n then grows like E n^Ω e^(nV₀) with Ω = Σ(α_j² − β_j²), and the strong Szegő statement does not apply.");
            case OPA.SymbolClass.Jump:
                throw Refuse(RandomMatrixCodes.FisherHartwig, $"The symbol jumps: its largest step between neighbouring samples does not shrink when the grid is refined (ratio {G(analysis.JumpRatio)}). A jump is a Fisher–Hartwig singularity, and the strong Szegő statement does not apply.");
            case OPA.SymbolClass.NotSmooth:
                throw Refuse(RandomMatrixCodes.NotSmooth, $"The Fourier coefficients of log f are still {G(analysis.LogTail)} for k in [1024, 2048]: log f is not smooth enough to verify Σ|k||V_k|² < ∞ numerically, so the strong Szegő statement is not returned.");
        }
        var kappa = analysis.Maximum / analysis.Minimum;
        var worst = sizes.Max();
        if (worst * kappa * RH.MachineEpsilon > 1e-8)
            throw Refuse(RandomMatrixCodes.ToeplitzIllConditioned, $"The Toeplitz matrix has condition number up to max f/min f = {G(kappa)}, so elimination at n = {worst} cannot guarantee 8 digits of D_n.");
        var logE = exactLogE ?? analysis.LogE;
        var v0 = exactLogE is null ? analysis.V0 : 0;
        var notes = new List<string?>
        {
            $"symbol: {text}; it is positive and smooth (Fourier coefficients of log f below 10⁻¹³ by k = 1024), so the strong Szegő theorem applies",
            exactLogE is null
                ? $"V₀ = {G16(v0)}, log E = Σ_(k≥1) k V_k V_(−k) = {G16(logE)} from the FFT of log f on 4096 points; the answer is (E, D_n/(G^n E) − 1 …) with G = e^(V₀)"
                : $"V_(±1) = a, V_(±2) = b, V₀ = 0, so G = 1 and E = exp(a² + 2b²) = {G16(Math.Exp(logE))} exactly; the FFT gives log E = {G16(analysis.LogE)}",
            $"answer: (E, D_n/E − 1 for n = {string.Join(", ", sizes)}); D_n = det[c_(j−k)] by LU with partial pivoting, c_k by FFT on 4096 points",
            "the strong Szegő limit D_n ~ G^n E (Deift–Its–Krasovsky (1.9)) is cited; the computed ratios are the evidence",
        };
        if (exactLogE is not null && b == 0)
        {
            var diff = Enumerable.Range(0, 10).Max(k => Math.Abs(OPA.Coefficient(analysis.Coefficients, k).Real - OPA.BesselISeries(k, 2 * a)));
            var scale = OPA.BesselISeries(0, 2 * a);
            if (!(diff <= 1e-13 * scale))
                throw Refuse(RandomMatrixCodes.CoefficientFailed, $"The FFT coefficients disagree with the power series of I_k(2a) by {G(diff)} over k = 0 … 9.");
            notes.Add($"b = 0: the FFT coefficients agree with I_k(2a) from its power series to {G(diff)} over k = 0 … 9");
        }
        var ratios = new List<double>();
        foreach (var n in sizes)
        {
            var det = OPA.Toeplitz(k => OPA.Coefficient(analysis.Coefficients, k), n);
            ratios.Add(det.Sign > 0 ? OPA.ExpMinusOne(det.Log - n * v0 - logE) : double.NaN);
        }
        return Report("rmt-szego-limit", Vector([Math.Exp(logE), .. ratios]), ApproximationStatus.Numerical, notes);
    }

    private static SymbolicResult PolyFisherHartwig(FunctionExpression f)
    {
        var alpha = Real(f.Arguments[0], "exponent α");
        if (!(alpha > -0.5)) throw Refuse(RandomMatrixCodes.InvalidArgument, $"The root symbol |1 − e^(iθ)|^(2α) is integrable only for α > −1/2; α = {G(alpha)}.");
        if (alpha > 20) throw Refuse(RandomMatrixCodes.InvalidArgument, "α must be at most 20.");
        var sizes = PolySizes(f.Arguments[1], 256);
        var rows = new List<ExpressionNode>();
        var worstGap = 0.0;
        var notCrossChecked = new List<string>();
        var c0 = OPA.FisherHartwigCoefficient(alpha, 0);
        var logE = OPA.FisherHartwigLogConstant(alpha);
        foreach (var n in sizes)
        {
            var exactLog = OPA.FisherHartwigLogProduct(alpha, n);
            var det = OPA.Toeplitz(k => OPA.FisherHartwigCoefficient(alpha, k), n);
            var gap = det.Sign > 0 ? Math.Abs(OPA.ExpMinusOne(det.Log - exactLog)) : double.PositiveInfinity;
            // elimination loses about n·ε·κ, and κ grows like (2n)^(2|α|) for a zero (α > 0) or pole (α < 0) of order 2|α|, times c₀ when c₀ is large near α = −1/2
            var rounding = n * RH.MachineEpsilon * Math.Pow(2 * n, 2 * Math.Abs(alpha)) * Math.Max(1, c0);
            if (gap <= 1e-6 && gap <= Math.Max(1e-9, rounding))
                worstGap = Math.Max(worstGap, gap);
            else if (rounding >= 1e-6)
                notCrossChecked.Add($"n = {n} (elimination differs by {G(gap)}; its expected rounding n·ε·(2n)^(2|α|) is {G(rounding)})");
            else
                throw Refuse(RandomMatrixCodes.DeterminantFailed, $"At n = {n} the Toeplitz determinant by elimination differs from the product Π Γ(k + 1)Γ(k + 1 + 2α)/Γ(k + 1 + α)² by {G(gap)} relative, beyond its expected rounding {G(Math.Max(1e-9, rounding))}.");
            var slope = (OPA.FisherHartwigLogProduct(alpha, 2 * n) - exactLog) / Math.Log(2);
            rows.AddRange([Num(n), PolyFromLog(exactLog), Num(slope)]);
        }
        var midpoint = OPA.FisherHartwigMidpoint(alpha, 9);
        var closed = Enumerable.Range(0, 10).Select(k => OPA.FisherHartwigCoefficient(alpha, k)).ToArray();
        var coefficientGap = Enumerable.Range(0, 10).Max(k => Math.Abs(midpoint[k] - closed[k]));
        // the midpoint error for the |θ|^(2α) zero is of order M^(−1−2α)·ζ(−2α, 1/2), and ζ(−2α, 1/2) has a pole at α = −1/2 like 1/(1 + 2α)
        var expected = Math.Pow(1 << 20, -1 - 2 * alpha) / Math.Min(1, 1 + 2 * alpha);
        var summationRounding = 10 * Math.Sqrt(1 << 20) * RH.MachineEpsilon * Math.Max(1, c0);
        if (!(coefficientGap <= Math.Max(1e-10, 100 * expected) + summationRounding))
            throw Refuse(RandomMatrixCodes.CoefficientFailed, $"The closed-form coefficients c_k differ from the 2²⁰-point midpoint rule by {G(coefficientGap)} over k = 0 … 9 (expected order M^(−1−2α) = {G(expected)}).");
        var notes = new List<string?>
        {
            $"symbol |1 − e^(iθ)|^(2α) = (2 − 2cos θ)^α with α = {G(alpha)}: it {(alpha > 0 ? "vanishes" : alpha < 0 ? "is infinite" : "is 1")} at θ = 0, so the strong Szegő hypothesis fails ({RandomMatrixCodes.FisherHartwig} for the Szegő statement)",
            "answer: rows (n, D_n, log(D_2n/D_n)/log 2); D_n from the exact product Π_(k<n) Γ(k + 1)Γ(k + 1 + 2α)/Γ(k + 1 + α)²",
            notCrossChecked.Count == sizes.Length
                ? null
                : $"Toeplitz elimination with c_k = (−1)^k Γ(1 + 2α)/(Γ(1 + α + k)Γ(1 + α − k)) agrees with the product to {G(worstGap)} relative{(notCrossChecked.Count > 0 ? " where it can" : "")}",
            notCrossChecked.Count > 0
                ? $"{RandomMatrixCodes.ToeplitzIllConditioned}: elimination cannot confirm six digits at {string.Join("; ", notCrossChecked)}; those D_n are the exact product and are not cross-checked"
                : null,
            coefficientGap <= 1e-6 * Math.Max(1, c0)
                ? $"c_0 … c_5 = {List(closed.Take(6))}; the 2²⁰-point midpoint rule agrees to {G(coefficientGap)} over k = 0 … 9 (it converges like M^(−1−2α) = {G(expected)} because of the singularity at θ = 0)"
                : $"c_0 … c_5 = {List(closed.Take(6))}; the 2²⁰-point midpoint rule cannot check them at this α: it converges like M^(−1−2α)/(1 + 2α) = {G(expected)}, and differs by {G(coefficientGap)}",
            $"the slope tends to Ω = α² = {G(alpha * alpha)} (Fisher–Hartwig, Deift–Its–Krasovsky (1.10), cited: D_n ~ E n^Ω e^(nV₀) with V₀ = 0 here)",
            $"E = G(1 + α)²/G(1 + 2α) = {G(Math.Exp(logE))} (Barnes G by DLMF 5.17.4); D_n n^(−α²)/E − 1 = {string.Join(", ", sizes.Select(n => $"{G(OPA.ExpMinusOne(OPA.FisherHartwigLogProduct(alpha, n) - alpha * alpha * Math.Log(n) - logE))} at n = {n}"))}, which should shrink like 1/n",
        };
        return Report("rmt-fisher-hartwig", new MatrixExpression(sizes.Length, 3, rows), ApproximationStatus.Numerical, notes);
    }

    /// <summary>
    /// A positive number given by its natural logarithm. Below 10²⁸ it is a plain number; above, where a decimal literal cannot hold it (and above e^709,
    /// where a double cannot), it is m × 10^e with m in [1, 10) taken from the logarithm, so no digits are invented.
    /// </summary>
    private static ExpressionNode PolyFromLog(double logValue)
    {
        if (logValue < Math.Log(1e28)) return Num(Math.Exp(logValue));
        var log10 = logValue / Math.Log(10);
        var exponent = Math.Floor(log10);
        return Ex.Mul(Num(Math.Pow(10, log10 - exponent)), Ex.Pow(Ex.Int(10), Ex.Int((long)exponent)));
    }

    // ---- the Riemann–Hilbert problem -------------------------------------------------------------------------------------------------------------

    private sealed record PolyWeightSpec(Func<Complex, Complex> Weight, bool Hermite, string Text);

    /// <summary>The weight: e^(−x²) by default, or an expression in its variable continued analytically to the shifted lines.</summary>
    private static PolyWeightSpec PolyWeight(ExpressionNode? expression, ExpressionNode? variableNode)
    {
        if (expression is null) return new PolyWeightSpec(u => Complex.Exp(-u * u), true, "w(x) = e^(−x²)");
        if (variableNode is not SymbolExpression variable) throw Refuse(RandomMatrixCodes.InvalidArgument, "Give the weight as an expression followed by its variable.");
        var shifted = new BinaryExpression("+", new SymbolExpression("rhs"), new BinaryExpression("*", new SymbolExpression("rhd"), new SymbolExpression("i")));
        var compiled = Graph3DFastEvaluator.CompileComplex(Ex.Substitute(expression, variable.Name, shifted), "rhs", "rhd")
            ?? throw Refuse(RandomMatrixCodes.InvalidArgument, $"The weight cannot be evaluated at complex {variable.Name}.");
        Complex W(Complex u) => compiled([u.Real, u.Imaginary]);
        return new PolyWeightSpec(W, false, $"w({variable.Name}) given by the caller");
    }

    private static (int N, Complex Z, PolyWeightSpec Weight, double Step, int Digits) PolyRiemannHilbertArguments(FunctionExpression f, bool hasZ)
    {
        var n = Whole(f.Arguments[0], "degree n", hasZ ? 0 : 1, 60);
        var z = Complex.Zero;
        var i = 1;
        if (hasZ)
        {
            z = IntegralSupport.Constant(f.Arguments[1]) ?? throw Refuse(RandomMatrixCodes.InvalidArgument, "The point z must be a finite complex constant.");
            if (z.Imaginary == 0) throw Refuse(RandomMatrixCodes.InvalidArgument, "Y jumps across ℝ; give z off the real line (the boundary values appear in the jump check).");
            i = 2;
        }
        ExpressionNode? weight = null, variable = null;
        var step = RH.DefaultStep;
        var digits = 10;
        while (i < f.Arguments.Length)
        {
            if (IsWord(f.Arguments[i], "step", "digits"))
            {
                if (i + 1 >= f.Arguments.Length) throw Refuse(RandomMatrixCodes.InvalidArgument, "A value must follow step or digits.");
                if (Word(f.Arguments[i], "option", "step", "digits") == "step")
                {
                    step = Real(f.Arguments[i + 1], "trapezoid step");
                    if (!(step > 0 && step <= 1)) throw Refuse(RandomMatrixCodes.InvalidArgument, "The trapezoid step must lie in (0, 1].");
                }
                else digits = Whole(f.Arguments[i + 1], "number of digits", 1, 1000);
                i += 2;
            }
            else if (weight is null && i + 1 < f.Arguments.Length)
            {
                weight = f.Arguments[i];
                variable = f.Arguments[i + 1];
                i += 2;
            }
            else throw Refuse(RandomMatrixCodes.InvalidArgument, "After n (and z), give optionally a weight and its variable, then step h and digits d.");
        }
        if (digits > 15)
            throw Refuse(RandomMatrixCodes.NeedsMultiprecision, $"{digits} digits need multiprecision arithmetic (the reference check uses 250 digits); this engine computes Y in double precision, which carries at most about 15.");
        return (n, z, PolyWeight(weight, variable), step, digits);
    }

    private static RH.Grid PolyGrid(PolyWeightSpec weight, int degree, double step)
    {
        var (grid, failure) = RH.Build(weight.Weight, weight.Hermite, degree, step);
        if (failure is not null) throw Refuse(failure.Code, failure.Message);
        return grid!;
    }

    /// <summary>
    /// For a weight given by the caller, the Cauchy transforms on lines at distance 1, 0.6, 0.3 and 0.1 from ℝ must agree: moving the contour across a pole or
    /// branch point of the weight changes the integral by its residue, so a singularity in the strip shows up as a disagreement.
    /// </summary>
    private static void PolyContourConsistency(RH.Grid g, int n, Complex z)
    {
        var side = z.Imaginary > 0 ? 1 : -1;
        foreach (var k in n == 0 ? new[] { 0 } : new[] { n, n - 1 })
        {
            var far = RH.Cauchy(g, k, z, side, 1);
            foreach (var offset in new[] { 0.6, 0.3, 0.1 })
            {
                var near = RH.Cauchy(g, k, z, side, offset);
                var gap = (near.Value - far.Value).Magnitude;
                // rounding in each sum is about ε·Σ|terms| = ε·κ·|C|; a residue from a singularity is far larger
                var tolerance = (1e-9 + 100 * RH.MachineEpsilon * Math.Max(far.Kappa, near.Kappa)) * Math.Max(far.Value.Magnitude, 1e-300);
                if (!(gap <= tolerance))
                    throw Refuse(RandomMatrixCodes.WeightNotAnalytic, $"C(π_{k}w)(z) on the line at distance 1 from ℝ differs from the one at distance {G(offset)} by {G(gap)}: the weight has a singularity in the strip |Im u| ≤ 1, so the shifted-contour quadrature is not valid.");
            }
        }
    }

    private static SymbolicResult PolyRiemannHilbert(FunctionExpression f)
    {
        var (n, z, weight, step, digits) = PolyRiemannHilbertArguments(f, true);
        var g = PolyGrid(weight, Math.Max(n, 1), step);
        if (!weight.Hermite) PolyContourConsistency(g, n, z);
        var side = z.Imaginary > 0 ? 1 : -1;
        var s = RH.Assemble(g, n, z, side);
        var limit = Math.Pow(10, -digits) / (10 * RH.MachineEpsilon);
        if (s.Kappa > limit)
            throw Refuse(RandomMatrixCodes.Cancellation, $"The sums for Y at n = {n} cancel by a factor {G(s.Kappa)} (entries {List(s.EntryKappas)}, det {G(s.DetKappa)}), so double precision guarantees only about {G(Math.Floor(-Math.Log10(10 * s.Kappa * RH.MachineEpsilon)))} digits, fewer than the {digits} asked for. {RandomMatrixCodes.NeedsMultiprecision}: the reference check uses 250 digits.");
        var detResidual = (s.Det - 1).Magnitude;
        // rounding in a product of two entries, each summed with cancellation factor κ, is a few κε; quadrature failure is far larger
        var detTolerance = Math.Max(RH.CheckTolerance, 100 * s.Kappa * RH.MachineEpsilon);
        if (!(detResidual <= detTolerance))
            throw Refuse(RandomMatrixCodes.DetFailed, $"|det Y − 1| = {G(detResidual)} at z = {PolyComplex(z)} exceeds {G(detTolerance)}; with step h = {G(g.Step)} the trapezoid error near the line is about e^(−2π·distance/h).");
        var jump = RH.JumpResidual(g, n, 0.37);
        for (var k = 0; k < jump.Residuals.Length; k++)
            if (!(jump.Residuals[k] <= RH.CheckTolerance * Math.Max(jump.Scales[k], 1)))
                throw Refuse(RandomMatrixCodes.JumpFailed, $"The jump at x = 0.37 fails: |C₊ − C₋ − π_{(n == 0 ? 0 : n - k)}w| = {G(jump.Residuals[k])} > 10⁻¹⁰ (step h = {G(g.Step)}, contour distance 1, expected floor e^(−2π/h) = {G(Math.Exp(-2 * Math.PI / g.Step))}).");
        var norms = new[] { 30.0, 120, 480 }.Select(r => RH.Normalize(g, n, r)).ToArray();
        if (!double.IsFinite(norms[2].Scaled) || !(norms[2].Scaled <= 2 * norms[1].Scaled + 1e-6))
            throw Refuse(RandomMatrixCodes.NormalizationFailed, $"R·max|Y z^(−nσ₃) − I| = {List(norms.Select(q => q.Scaled))} at R = 30, 120, 480 is not bounded, so Y z^(−nσ₃) − I is not O(1/z).");
        var entries = new List<ExpressionNode>();
        for (var r = 0; r < 2; r++) for (var c = 0; c < 2; c++) entries.Add(IntegralSupport.Node(s.Y[r, c]));
        var notes = new List<string?>
        {
            $"weight {weight.Text}; n = {n}; z = {PolyComplex(z)}",
            "answer: Y(z) = [[π_n, C(π_n w)], [−2πi/h_(n−1) π_(n−1), −2πi/h_(n−1) C(π_(n−1)w)]] with C(f)(z) = (1/2πi)∫f(x)/(x − z)dx" + (n == 0 ? "; n = 0 gives [[1, C(w)], [0, 1]]" : ""),
            $"π_k from the weight by the discretized Stieltjes procedure on {g.Nodes.Length} trapezoid nodes (h = {G(g.Step)}); Cauchy transforms by trapezoid sums on the line Im u = {(side > 0 ? "−1" : "+1")}",
            $"det Y = {PolyComplex(s.Det)}, |det Y − 1| = {G(detResidual)}",
            $"jump at x = 0.37: |C₊ − C₋ − π_k w| = {List(jump.Residuals)} (floor e^(−2π/h) = {G(Math.Exp(-2 * Math.PI / g.Step))})",
            $"normalization: R·max|Y z^(−nσ₃) − I| = {List(norms.Select(q => q.Scaled))} and R²|Y₁₂/ref − 1| = {List(norms.Select(q => q.LeadingScaled))} at z = 30i, 120i, 480i (ref = −h_n/(2πi) z^(−n−1)); constant in R means O(1/z)",
            $"cancellation factor {G(s.Kappa)}: about {G(Math.Floor(-Math.Log10(10 * s.Kappa * RH.MachineEpsilon)))} digits are guaranteed in double precision (asked {digits}); larger n needs the multiprecision path, which this engine does not have",
            weight.Hermite && n >= 1 ? $"h_(n−1) on the grid {G16(g.Norms[n - 1])} vs √π (n−1)!/2^(n−1) = {G16(Math.Sqrt(Math.PI) * Math.Exp(RealSpecialFunctions.LogGamma(n)) / Math.Pow(2, n - 1))}" : null,
            "uniqueness of Y (det Y ≡ 1 by Liouville) is cited, not proved here",
        };
        return Report("rmt-riemann-hilbert-y", new MatrixExpression(2, 2, entries), ApproximationStatus.Numerical, notes);
    }

    private static SymbolicResult PolyRecurrenceFromY(FunctionExpression f)
    {
        var (n, _, weight, step, digits) = PolyRiemannHilbertArguments(f, false);
        var g = PolyGrid(weight, n, step);
        if (!weight.Hermite) PolyContourConsistency(g, n, new Complex(0.3, 0.7));
        var read = RH.ReadRecurrence(g, n);
        var limit = Math.Pow(10, -digits) / (10 * RH.MachineEpsilon);
        if (read.Kappa > limit)
            throw Refuse(RandomMatrixCodes.Cancellation, $"The contour sum for (Y₁)₁₂ cancels by a factor {G(read.Kappa)}, so double precision cannot guarantee {digits} digits. {RandomMatrixCodes.NeedsMultiprecision}: the reference check uses 250 digits.");
        var stieltjes = g.A2[n];
        var agreement = Math.Abs(read.A2 - stieltjes);
        // the readout is a contour sum with cancellation factor κ, so it carries a few κε of rounding; a quadrature failure is far larger
        var coefficientTolerance = Math.Max(1e-10, 100 * read.Kappa * RH.MachineEpsilon);
        if (!(agreement <= coefficientTolerance * Math.Max(1, stieltjes)))
            throw Refuse(RandomMatrixCodes.CoefficientFailed, $"a_n² from Y₁ is {G16(read.A2)} but h_n/h_(n−1) on the real grid is {G16(stieltjes)}.");
        var notes = new List<string?>
        {
            $"weight {weight.Text}; n = {n}",
            "answer: a_n² = (Y₁)₁₂(Y₁)₂₁, where Y z^(−nσ₃) = I + Y₁/z + …, read at z = 10²⁰i through π_k(z)/z^k so nothing overflows",
            $"(Y₁)₁₂ = {PolyComplex(read.Y1Upper)}, (Y₁)₂₁ = {PolyComplex(read.Y1Lower)}; the contour sum on Im u = −1/4 agrees with h_n/h_(n−1) on the real grid to {G(agreement)}",
            $"cancellation factor of the contour sum {G(read.Kappa)}",
        };
        if (weight.Hermite)
        {
            var gap = Math.Abs(read.A2 - n / 2.0);
            if (!(gap <= coefficientTolerance * n))
                throw Refuse(RandomMatrixCodes.CoefficientFailed, $"For the Hermite weight a_n² = n/2 = {G(n / 2.0)}, but Y₁ gives {G16(read.A2)}.");
            notes.Add($"Hermite weight: a_n² = n/2 = {G(n / 2.0)}; difference {G(gap)}");
        }
        return Report("rmt-riemann-hilbert-recurrence", Num(read.A2), ApproximationStatus.Numerical, notes);
    }

    // ---- the Deift–Zhou statement catalogue ------------------------------------------------------------------------------------------------------

    private static readonly int[] PolyDescentSizes = [20, 40, 80, 160, 320];

    /// <summary>Lanczos coefficients for e^(−N V) on a grid wide enough that N(ℓ − U(L)) ≥ 100, checked against a grid of half the step.</summary>
    private static double[] PolyLanczos(EM.Potential v, EM.Measure m, double ell, int n, int count)
    {
        var halfWidth = 1.05 * m.A;
        while (n * (ell - m.U(halfWidth)) < 100 && halfWidth < 20 * m.A) halfWidth += 0.01 * m.A;
        var step = Math.Min(6.4 / 6000, Math.PI * m.A / (10 * n));
        var coarse = RH.Lanczos(v.Value, n, count, halfWidth, step);
        var fine = RH.Lanczos(v.Value, n, count, halfWidth, step / 2);
        var gap = Enumerable.Range(1, count).Max(k => Math.Abs(coarse.A2[k] - fine.A2[k]) / Math.Max(1, Math.Abs(fine.A2[k])));
        if (!(gap <= 1e-12))
            throw Refuse(RandomMatrixCodes.CoefficientFailed, $"At N = {n} the Lanczos coefficients on steps {G(step)} and {G(step / 2)} differ by {G(gap)}.");
        return coarse.A2;
    }

    private static SymbolicResult PolySteepestDescent(FunctionExpression f)
    {
        var (v, next, text) = PolyPotential(f);
        var solve = EM.SolveOneCut(v);
        if (solve.Regime != EM.Regime.OneCut)
            throw Refuse(RandomMatrixCodes.RegimeNotCovered, $"The equilibrium measure is {(solve.Regime == EM.Regime.Critical ? "critical (h(0) = 0, Painlevé II local behaviour)" : "multi-cut (h(0) < 0)")}; the statement is returned only for one-cut regular potentials.");
        var m = EM.OneCut(v, solve);
        var el = EM.Check(m);
        if (!el.Passed || !el.Regular)
            throw Refuse(RandomMatrixCodes.RegimeNotCovered, $"The equilibrium measure is not one-cut regular (Euler–Lagrange spread {G(el.Spread)}, largest U − ℓ outside {G(el.OutsideGaps.Max())}).");
        double t = v.C1, gB = v.C3;
        var bigA = m.A * m.A / 4;
        var cited = $"{RandomMatrixCodes.CitedUnverified}:";
        var lines = new List<string?>
        {
            $"potential: {text}, string-equation form t = {G(t)}, g_B = {G(gB)}; weight e^(−N V)",
            $"[cited] {cited} the Deift–Zhou steepest descent (g-function, opening of lenses, outer parametrix, Airy local parametrices at ±a) gives the asymptotics of the orthogonal polynomials for e^(−NV) with error O(1/N) (Bleher lectures; Deift–Kriecherbauer–McLaughlin–Venakides–Zhou); the analysis is not carried out here",
            $"[cited] {cited} for a one-cut regular potential a_n² → R(n/N), the equilibrium value, uniformly for n/N in compact sets",
            $"[cited] {cited} the string equation n/N = R_n(t + g_B(R_(n−1) + R_n + R_(n+1))), R_n = a_n² (Bleher (2.46))",
            "not checked and not claimed: the local parametrices, the error estimate, Airy edge asymptotics of the polynomials, uniformity",
        };
        if (next < f.Arguments.Length) return PolySuppliedCoefficients(f, next, v, m, el.Ell, t, gB, lines);
        var residuals = new List<double>();
        var table = new List<string>();
        var notReached = new List<string>();
        double lastScaled = 0;
        double[]? profileSource = null;
        foreach (var n in PolyDescentSizes)
        {
            var r = PolyLanczos(v, m, el.Ell, n, n + 1);
            var res = RH.StringResidual(r, n, t, gB, n).Skip(1).Max();
            if (!(res <= 1e-10))
                throw Refuse(RandomMatrixCodes.StringResidualFailed, $"At N = {n} the string residual |n/N − R_n(t + g_B(R_(n−1) + R_n + R_(n+1)))| reaches {G(res)} > 10⁻¹⁰.");
            residuals.Add(res);
            var deviation = r[n] - bigA;
            lastScaled = n * (double)n * deviation;
            table.Add($"N = {n}: a_N² = {G(r[n])}, a_N² − A = {G(deviation)}, N²(a_N² − A) = {G(lastScaled)}");
            if (Math.Abs(deviation) > 1.0 / n) notReached.Add($"N = {n}");
            if (n == 160) profileSource = r;
        }
        var profile = new List<string>();
        var threshold = t < 0 ? t * t / (4 * gB) : 0;
        foreach (var k in new[] { 20, 40, 80, 120, 160 })
        {
            var alpha = k / 160.0;
            if (t < 0 && alpha < threshold) { profile.Add($"n = {k}: {RandomMatrixCodes.RegimeNotCovered} (n/N < t²/(4g_B) = {G(threshold)})"); continue; }
            profile.Add($"n = {k}: {G(profileSource![k] - RH.FixedPoint(alpha, t, gB))}");
        }
        if (gB == 0)
        {
            var r = PolyLanczos(v, m, el.Ell, 40, 41);
            var gap = Enumerable.Range(1, 40).Max(k => Math.Abs(r[k] - k / (40 * t)));
            if (!(gap <= 1e-13))
                throw Refuse(RandomMatrixCodes.CoefficientFailed, $"For a quadratic potential a_n² = n/(Nt) exactly, but the Lanczos coefficients at N = 40 differ by {G(gap)}.");
            lines.Add($"[checked] quadratic potential: a_n² = n/(Nt) exactly; Lanczos at N = 40 agrees to {G(gap)}");
        }
        var semicircle = EM.OneCut(new EM.Potential(1, 0, 0), EM.SolveOneCut(new EM.Potential(1, 0, 0)));
        var probes = new[] { -1.5, -0.5, 0.7, 1.9 }.Select(semicircle.U).ToArray();
        lines.AddRange(
        [
            $"[checked] string equation for N = {string.Join(", ", PolyDescentSizes)}: max residual over n = 1 … N is {List(residuals)} (tolerance 10⁻¹⁰); coefficients by double-precision Lanczos (Stieltjes) on a trapezoid grid, checked against half the step, never by forward recursion",
            $"[checked] a_N² → A = a²/4 = {G16(bigA)} (a² from the equilibrium measure); {string.Join("; ", table)}",
            $"[checked] profile at N = 160, a_n² − R(n/N) with R the positive root of 3g_B R² + tR − α = 0: {string.Join("; ", profile)}",
            notReached.Count > 0 ? $"{RandomMatrixCodes.AsymptoticNotReached}: |a_N² − A| exceeds 1/N at {string.Join(", ", notReached)}" : null,
            $"[checked] Euler–Lagrange constant of this potential ℓ = {G16(el.Ell)}; of the semicircle (V = x²/2) at x = −1.5, −0.5, 0.7, 1.9: {List(probes)} (exactly −1)",
            "the O(1/N²) rate of a_N² − A seen in the table is an observation, not a statement from the source",
            "answer: (A, largest string residual, N²(a_N² − A) at N = 320)",
        ]);
        return Report("rmt-steepest-descent", Vector(new[] { bigA, residuals.Max(), lastScaled }), ApproximationStatus.Unverified, lines);
    }

    private static SymbolicResult PolySuppliedCoefficients(FunctionExpression f, int next, EM.Potential v, EM.Measure m, double ell, double t, double gB, List<string?> lines)
    {
        if (f.Arguments.Length != next + 3)
            throw Refuse(RandomMatrixCodes.InvalidArgument, "To check supplied coefficients give N, vector(R_1, …, R_(N+1)) and their source, forward or lanczos.");
        var n = Whole(f.Arguments[next], "size N", 2, 400);
        var supplied = Reals(f.Arguments[next + 1], "coefficient vector", 401);
        var source = Word(f.Arguments[next + 2], "source", "forward", "lanczos");
        if (supplied.Length < n + 1) throw Refuse(RandomMatrixCodes.InvalidArgument, $"The coefficient vector needs R_1 … R_(N+1), that is {n + 1} entries; it has {supplied.Length}.");
        var r = new double[n + 2];
        for (var k = 1; k <= n + 1; k++) r[k] = supplied[k - 1];
        var residual = RH.StringResidual(r, n, t, gB, n).Skip(1).Max();
        var reference = PolyLanczos(v, m, ell, n, n + 1);
        var difference = Enumerable.Range(1, n + 1).Max(k => Math.Abs(r[k] - reference[k]));
        if (source == "forward")
            lines.Add($"{RandomMatrixCodes.StringRecursionUnstable}: the coefficients came from integrating the string equation forward, which amplifies rounding exponentially; the engine never does this and checks them against its own Lanczos coefficients");
        if (!(residual <= 1e-10))
            throw Refuse(RandomMatrixCodes.StringResidualFailed, $"The supplied coefficients have string residual {G(residual)} > 10⁻¹⁰ at N = {n}; they differ from the Lanczos coefficients by up to {G(difference)}.{(source == "forward" ? $" ({RandomMatrixCodes.StringRecursionUnstable})" : "")}");
        lines.Add($"[checked] supplied coefficients at N = {n}: string residual {G(residual)}; largest difference from the engine's Lanczos coefficients {G(difference)}");
        lines.Add("answer: (largest string residual, largest difference from Lanczos)");
        return Report("rmt-steepest-descent", Vector(new[] { residual, difference }), ApproximationStatus.Unverified, lines);
    }
}
