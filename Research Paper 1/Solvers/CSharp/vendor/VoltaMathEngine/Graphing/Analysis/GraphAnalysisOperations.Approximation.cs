using System.Numerics;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.MinimalSurfaces;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Graphing.Analysis;

internal static partial class GraphAnalysisOperations
{
    /// <summary>The code a series question carries when the sequences-and-series provider (general term, radius of convergence) is not registered.</summary>
    internal const string SeriesProviderMissing = GraphAnalysisCodes.RadiusOfConvergenceMissing;

    /// <summary>
    /// seriesdiag(f, x, a, n). The Taylor polynomial T of degree n comes from the Taylor provider. The error |f − T| is measured at a+h for h halving
    /// from a start inside the interval of convergence, and the slope of log error against log h is fitted; it should equal the index of the first
    /// nonzero Taylor coefficient past n (n + 1 unless that coefficient is 0). The radius of convergence belongs to the series provider; the nearest
    /// real singularity of f is still an exact upper bound for it.
    /// </summary>
    private static SymbolicResult Series(FunctionExpression call)
    {
        var f = call.Arguments[0];
        var x = Name(call.Arguments[1], "variable");
        var a = call.Arguments[2];
        var n = Count(call.Arguments[3], "degree", 0, TaylorRequest.MaxOrder - 8);
        var center = Number(a, "centre");
        var expansion = TaylorAnalyzer.Expand(TaylorRequest.Create(f, x, a, n + 8));
        if (expansion.Polynomial is null || expansion.Coefficients.Length < n + 1)
            throw new GraphAnalysisRefusal(GraphAnalysisCodes.Undecided, $"the Taylor coefficients of f at {Show(a)} were not found{(expansion.Diagnostic is { } d ? $": {d}" : "")}");
        var coefficients = expansion.Coefficients.OrderBy(static c => c.Order).ToList();
        ExpressionNode polynomial = Ex.Int(0);
        var shift = Ex.Sub(Ex.Sym(x), a);
        foreach (var c in coefficients.Where(c => c.Order <= n))
            if (c.Coefficient is { } value) polynomial = Ex.Add(polynomial, Ex.Mul(value, c.Order == 0 ? Ex.Int(1) : Ex.Pow(shift, c.Order)));
            else throw new GraphAnalysisRefusal(GraphAnalysisCodes.Undecided, $"the Taylor coefficient of order {c.Order} was not found exactly");
        polynomial = Simplify(polynomial);
        var notes = new List<string?> { "Read as vector(Taylor polynomial, measured order of the error, expected order, upper bound for the radius of convergence)." };

        // Expected order: the first nonzero coefficient past n.
        int? expected = null;
        foreach (var c in coefficients.Where(c => c.Order > n))
        {
            var zero = c.Coefficient is { } value && Ex.TryRational(Simplify(value), out var r) ? r == Rational.Zero : c.CoefficientValue is { } v && v == 0;
            if (!zero) { expected = c.Order; break; }
        }
        notes.Add(expected is { } e ? $"The first nonzero Taylor coefficient past degree {n} has order {e}, so the error should shrink like |x − a|^{e}." : $"The Taylor coefficients of orders {n + 1} to {n + 8} are all 0.");

        // An exact upper bound for the radius: the nearest real singularity.
        var singular = SingularityAnalyzer.Find(f, x, CalculusInterval.All);
        var nearest = singular.Points.Select(p => Math.Abs(p.Approximation - center)).Where(static d => double.IsFinite(d) && d > 0).DefaultIfEmpty(double.PositiveInfinity).Min();
        var radius = TaylorAnalyzer.Series(TaylorRequest.Create(f, x, a, n));
        ExpressionNode radiusAnswer;
        if (radius.Series is { Available: true, RadiusOfConvergence: { } given }) { radiusAnswer = given; notes.Add($"Radius of convergence from the series provider: {Show(given)}."); }
        else
        {
            radiusAnswer = double.IsPositiveInfinity(nearest) ? Ex.Sym("unknown") : Rounded(nearest);
            notes.Add($"{SeriesProviderMissing}: the radius of convergence needs the sequences-and-series provider, which is not registered. "
                + (double.IsPositiveInfinity(nearest) ? "f has no real singularity, so no real upper bound is given (complex singularities still limit the radius)." : $"The nearest real singularity is at distance {Show(nearest)}, an upper bound for the radius."));
        }

        // Measured order from a log-log fit.
        var function = Compile(f, x); var taylor = Compile(polynomial, x);
        var start = 0.5 * Math.Min(1, double.IsPositiveInfinity(nearest) ? 1 : nearest);
        var logs = new List<(double H, double E)>();
        for (var k = 0; k < 10; k++)
        {
            var h = start * Math.Pow(2, -k);
            var fv = function(center + h);
            var error = Math.Abs(fv - taylor(center + h));
            if (double.IsFinite(error) && error > 1e-11 * Math.Max(1, Math.Abs(fv))) logs.Add((Math.Log(h), Math.Log(error)));
        }
        ExpressionNode measured = Ex.Sym("undecided");
        var status = ApproximationStatus.Estimate;
        if (logs.Count >= 3)
        {
            double mh = logs.Average(static p => p.H), me = logs.Average(static p => p.E);
            var slope = logs.Sum(p => (p.H - mh) * (p.E - me)) / logs.Sum(p => (p.H - mh) * (p.H - mh));
            measured = Ex.Literal(Math.Round(slope, 3));
            var mismatch = expected is { } ex && !(Math.Abs(slope - ex) < 0.35);
            notes.Add($"log|f − T| against log h over {logs.Count} halvings of h from {Show(start)} has slope {Show(Math.Round(slope, 3))}{(expected is { } ey ? mismatch ? $", which differs from the expected order {ey}" : $", consistent with the expected order {ey}" : "")}.");
            // The mismatch is its own coded note, like every other code of this module, so a reader can find it without parsing the sentence above.
            if (mismatch) notes.Add($"{GraphAnalysisCodes.OrderMismatch}: the measured order {Show(Math.Round(slope, 3))} differs from the expected order {expected} by 0.35 or more; h may not be small enough yet, or f is not smooth enough at the centre.");
        }
        else
        {
            notes.Add("The error was at the level of floating-point rounding for every step, so its order was not measured (T may equal f, or n is high).");
            status = ApproximationStatus.Unverified;
        }
        var answer = Ex.Fn("vector", polynomial, measured, expected is { } exo ? Ex.Int(exo) : Ex.Sym("none"), radiusAnswer);
        return Report(SeriesName, answer, status, notes);
    }

    /// <summary>
    /// padepoles(f, x, m, n). The poles of the Padé approximant [m/n] at 0, each compared with the poles of [m+1/n+1]: a pole that both share (to a
    /// relative 1e-2) and that has no zero next to it is stable, and it is a pole of f when f has a singularity there; a pole that moves between the
    /// two approximants or sits next to a zero of the numerator (a Froissart doublet) is artificial, an artefact of the approximation.
    /// </summary>
    private static SymbolicResult PadePoles(FunctionExpression call)
    {
        var f = call.Arguments[0];
        var x = Name(call.Arguments[1], "variable");
        var m = Count(call.Arguments[2], "numerator degree", 0, TaylorRequest.MaxOrder);
        var n = Count(call.Arguments[3], "denominator degree", 1, TaylorRequest.MaxOrder);
        if (m + n + 2 > TaylorRequest.MaxOrder) throw new GraphAnalysisRefusal(GraphAnalysisCodes.InvalidArgument, $"m + n must be at most {TaylorRequest.MaxOrder - 2}, so that the [m+1/n+1] approximant used for comparison can be formed");
        var taylor = TaylorAnalyzer.Expand(TaylorRequest.Maclaurin(f, x, m + n + 2));
        var exact = new List<Rational>();
        foreach (var row in taylor.Coefficients.OrderBy(static c => c.Order))
            if (row.Coefficient is { } c && Ex.TryRational(Simplify(c), out var r)) exact.Add(r); else break;
        if (exact.Count < m + n + 3) throw new GraphAnalysisRefusal(GraphAnalysisCodes.Unsupported, "the Taylor coefficients of f at 0 are not all rational, so the exact Padé approximants are not formed; pade(f, x, m, n) gives the floating-point approximant");
        var first = RationalApproximation.PadeExact(exact, m, n);
        var second = RationalApproximation.PadeExact(exact, m + 1, n + 1);
        if (first.IsRefused) throw new GraphAnalysisRefusal(GraphAnalysisCodes.Undecided, first.Message);
        if (second.IsRefused) throw new GraphAnalysisRefusal(GraphAnalysisCodes.Undecided, second.Message);
        var p1 = RationalApproximation.PolesAndZeros(first);
        var p2 = RationalApproximation.PolesAndZeros(second);
        var singular = SingularityAnalyzer.Find(f, x, CalculusInterval.All);
        var notes = new List<string?> { $"Read as vector of vector(pole, kind), the poles of the [{m}/{n}] approximant with kind singular, stable, branchcut or artificial." };
        var items = new List<ExpressionNode>();
        for (var i = 0; i < p1.Poles.Length; i++)
        {
            var pole = p1.Poles[i];
            var scale = Math.Max(1, Complex.Abs(pole));
            var moved = p2.Poles.IsEmpty ? double.PositiveInfinity : p2.Poles.Min(q => Complex.Abs(q - pole)) / scale;
            var zeroGap = p1.Zeros.IsEmpty ? double.PositiveInfinity : p1.Zeros.Min(z => Complex.Abs(z - pole)) / scale;
            var residue = i < p1.Residues.Length ? Complex.Abs(p1.Residues[i]) : double.NaN;
            var atSingularity = Math.Abs(pole.Imaginary) < 1e-9 * scale && singular.Points.Any(s => Math.Abs(s.Approximation - pole.Real) < 1e-6 * scale);
            // Poles of diagonal approximants to a function with a branch point accumulate on its cut (Stahl): a real pole beyond a real singularity s,
            // on the same side of 0, that moves between orders is tracing the cut, not a pole of f and not a stray.
            var onCut = Math.Abs(pole.Imaginary) < 1e-9 * scale && singular.Points.Any(s => s.Approximation != 0 && Math.Sign(s.Approximation) == Math.Sign(pole.Real) && Math.Abs(pole.Real) >= Math.Abs(s.Approximation) * (1 - 1e-9));
            string kind;
            if (zeroGap < 1e-6) kind = "artificial";
            else if (onCut && !(atSingularity && moved < 1e-2) && moved >= 1e-2) kind = "branchcut";
            else if (atSingularity && moved < 1e-2) kind = "singular";
            else if (moved < 1e-2) kind = "stable";
            else kind = "artificial";
            var shown = Math.Abs(pole.Imaginary) < 1e-12 * scale ? Rounded(pole.Real) : Ex.Add(Rounded(pole.Real), Ex.Mul(Rounded(pole.Imaginary), Ex.Sym("i")));
            items.Add(Ex.Fn("vector", shown, Ex.Sym(kind)));
            notes.Add($"Pole {Show(shown)}: " + kind switch
            {
                "singular" => $"kept by [{m + 1}/{n + 1}] (moves by a relative {Show(moved)}) and at a singularity of f, so it is a pole of f.",
                "branchcut" => $"it moves between [{m}/{n}] and [{m + 1}/{n + 1}] but lies on the real ray beyond a singularity of f; Padé poles accumulate along a branch cut there, so it marks the cut rather than a pole of f.",
                "stable" => $"kept by [{m + 1}/{n + 1}] (moves by a relative {Show(moved)}) but not at a real singularity of f found exactly; it models a complex singularity or a branch cut of f.",
                _ when zeroGap < 1e-6 => $"a zero of the numerator lies within a relative {Show(zeroGap)} (a Froissart doublet, residue {Show(residue)}), so it is artificial.",
                _ => $"[{m + 1}/{n + 1}] has no pole within a relative 1e-2 (the nearest is a relative {Show(moved)} away), so it is artificial.",
            });
        }
        if (items.Count == 0) notes.Add($"The [{m}/{n}] approximant has no poles.");
        notes.Add("Poles are found in floating point as eigenvalues of a pencil from the exact approximant; a pole's kind is a comparison between approximants, not a proof.");
        return Report(PadePolesName, List(items), ApproximationStatus.Estimate, notes);
    }

    /// <summary>
    /// fracview(f, x, α). The Riemann–Liouville and Caputo derivatives from the fractional-calculus provider, their difference (the initial-value terms
    /// Σ f^(k)(0) x^(k−α)/Γ(k+1−α) over k &lt; ⌈α⌉), and an independent Grünwald–Letnikov check: h^(−α) Σ (−1)^k C(α, k) f(x0 − k h), which tends to the
    /// Riemann–Liouville derivative at x0 as h → 0, compared at x0 = 1 with h halving until two estimates agree.
    /// </summary>
    private static SymbolicResult FractionalView(FunctionExpression call)
    {
        var f = call.Arguments[0];
        var x = Name(call.Arguments[1], "variable");
        var alpha = call.Arguments[2];
        var order = Number(alpha, "order");
        if (!(order > 0)) throw new GraphAnalysisRefusal(GraphAnalysisCodes.InvalidArgument, "the order α must be positive");
        var rl = Call("fracderiv", f, Ex.Sym(x), alpha, Ex.Sym("rl"));
        var caputo = Call("fracderiv", f, Ex.Sym(x), alpha, Ex.Sym("caputo"));
        if (!rl.IsSuccess || rl.Expression is null) throw new GraphAnalysisRefusal(GraphAnalysisCodes.Undecided, $"the Riemann–Liouville derivative was not found: {rl.Diagnostic}");
        if (!caputo.IsSuccess || caputo.Expression is null) throw new GraphAnalysisRefusal(GraphAnalysisCodes.Undecided, $"the Caputo derivative was not found: {caputo.Diagnostic}");
        var difference = Tidy(Ex.Sub(rl.Expression, caputo.Expression));
        var notes = new List<string?>
        {
            "Read as vector(Riemann–Liouville derivative, Caputo derivative, their difference), all with base point 0.",
            $"Riemann–Liouville: {Show(rl.Expression)}. Caputo: {Show(caputo.Expression)}.",
            Ex.TryRational(difference, out var zero) && zero == Rational.Zero
                ? "The two agree: f and its derivatives below order ⌈α⌉ vanish at 0, so there are no initial-value terms."
                : $"They differ by {Show(difference)}, the initial-value terms from f and its derivatives at 0 below order ⌈α⌉; the Caputo form drops them, so the Caputo derivative of a constant is 0.",
        };

        // Grünwald–Letnikov at x0 = 1.
        const double x0 = 1;
        var function = Compile(f, x);
        var closed = Compile(rl.Expression, x)(x0);
        double Gl(int steps)
        {
            var h = x0 / steps; double weight = 1, sum = 0;
            for (var k = 0; k <= steps; k++)
            {
                if (k > 0) weight *= 1 - (order + 1) / k;
                sum += weight * function(x0 - k * h);
            }
            return sum / Math.Pow(h, order);
        }
        // Richardson on the first-order error term: 2 G(2N) − G(N).
        var coarse = Gl(4000); var fine = Gl(8000);
        var extrapolated = 2 * fine - coarse;
        var relative = Math.Abs(extrapolated - closed) / Math.Max(1e-300, Math.Abs(closed));
        var status = ApproximationStatus.Numerical;
        if (double.IsFinite(closed) && double.IsFinite(extrapolated))
        {
            var agrees = relative < 1e-3 || Math.Abs(extrapolated - closed) < 1e-6;
            notes.Add($"Grünwald–Letnikov check at x = 1: the difference sum with 4000 and 8000 steps, extrapolated, gives {Show(extrapolated)} against the closed form {Show(closed)} (relative difference {Show(relative)}){(agrees ? ", in agreement" : ", which does not agree")}.");
            if (!agrees) status = ApproximationStatus.Unverified;
        }
        else { notes.Add("The Grünwald–Letnikov check at x = 1 was not finite, so it does not confirm the closed form."); status = ApproximationStatus.Unverified; }
        foreach (var note in (rl.Notes ?? []).Concat(caputo.Notes ?? []).Where(static n => n.StartsWith("provider-missing:", StringComparison.Ordinal))) notes.Add(note);
        return Report(FractionalViewName, Ex.Fn("vector", rl.Expression, caputo.Expression, difference), status, notes);
    }

    /// <summary>
    /// extremalcheck(L, x, y, a, b, yfun). The Euler–Lagrange expression of L (from the eulerlagrange call, with y1 and y2 for y′ and y″) evaluated on
    /// y = yfun; 0 means yfun is an extremal. The functional J = ∫ L dx is then compared at yfun and at yfun ± ε η with η = sin(π(x − a)/(b − a)), which
    /// keeps the end values, together with the sign of ∂²L/∂y′² (Legendre's necessary condition). A comparison with finitely many neighbours cannot
    /// prove a minimum, so the verdict carries the weak-check-inconclusive code.
    /// </summary>
    private static SymbolicResult Extremal(FunctionExpression call)
    {
        var lagrangian = call.Arguments[0];
        var x = Name(call.Arguments[1], "independent variable");
        var y = Name(call.Arguments[2], "unknown function");
        var a = call.Arguments[3]; var b = call.Arguments[4];
        var candidate = call.Arguments[5];
        double lo = Number(a, "left end"), hi = Number(b, "right end");
        if (!(lo < hi)) throw new GraphAnalysisRefusal(GraphAnalysisCodes.InvalidArgument, "the left end must be less than the right end");
        if (Ex.FreeSymbols(candidate).Any(s => s != x)) throw new GraphAnalysisRefusal(GraphAnalysisCodes.InvalidArgument, $"the candidate must be a function of {x} alone");
        var y1 = y + "1"; var y2 = y + "2";
        var equation = Call("eulerlagrange", lagrangian, Ex.Sym(x), Ex.Sym(y), Ex.Int(2));
        if (!equation.IsSuccess || equation.Expression is null) throw new GraphAnalysisRefusal(GraphAnalysisCodes.Undecided, $"the Euler–Lagrange equation was not formed: {equation.Diagnostic}");
        var left = equation.Expression is BinaryExpression { Operator: "=" } eq ? Ex.Sub(eq.Left, eq.Right) : equation.Expression;
        var d1 = D(candidate, x); var d2 = D(d1, x);
        ExpressionNode OnCandidate(ExpressionNode e) => Ex.Substitute(Ex.Substitute(Ex.Substitute(e, y2, d2), y1, d1), y, candidate);
        var residual = Tidy(Normal(OnCandidate(left)));
        var notes = new List<string?> { "Read as vector(Euler–Lagrange residual on the candidate, J at the candidate, verdict)." };
        var isExtremal = Ex.TryRational(residual, out var zero) && zero == Rational.Zero;
        var residualFunction = isExtremal ? null : Compile(residual, x);
        if (!isExtremal && residualFunction is not null)
        {
            // A residual that does not simplify to 0 may still vanish; it is reported as not an extremal only when it is clearly nonzero somewhere.
            var largest = Enumerable.Range(0, 33).Select(k => Math.Abs(residualFunction(lo + (hi - lo) * k / 32.0))).Where(double.IsFinite).DefaultIfEmpty(double.NaN).Max();
            if (largest < 1e-10) { notes.Add($"The residual {Show(residual)} did not simplify to 0, but it is below 1e-10 at 33 points of [{Show(a)}, {Show(b)}]; it is treated as 0 numerically."); isExtremal = true; residual = Ex.Int(0); }
        }
        notes.Add(isExtremal ? "The Euler–Lagrange equation holds on the candidate, so it is an extremal (a stationary curve) of J." : $"The Euler–Lagrange residual on the candidate is {Show(residual)}, not 0, so the candidate is not an extremal.");

        var integrand = Compile(OnCandidate(lagrangian), x);
        var eta = ExtremalEta(x, a, b);
        double J(ExpressionNode curve) => ExtremalFunctional(lagrangian, x, y, curve, lo, hi);
        var value = J(candidate);
        var verdict = isExtremal ? "extremal" : "notextremal";
        if (isExtremal)
        {
            var comparisons = new List<double>();
            foreach (var epsilon in ExtremalEpsilons)
                comparisons.Add(J(Ex.Add(candidate, Ex.Mul(Ex.Literal(epsilon), eta))) - value);
            var lower = comparisons.All(static d => d > 0); var higher = comparisons.All(static d => d < 0);
            verdict = lower ? "minimumcandidate" : higher ? "maximumcandidate" : "saddle";
            notes.Add($"J(candidate) = {Show(value)}; J(candidate + ε η) − J(candidate) for ε = 0.1, 0.01, −0.01, −0.1 is {string.Join(", ", comparisons.Select(Show))}.");
            try
            {
                var legendre = Compile(OnCandidate(D(D(lagrangian, y1), y1)), x);
                var values = Enumerable.Range(0, 33).Select(k => legendre(lo + (hi - lo) * k / 32.0)).Where(double.IsFinite).ToList();
                if (values.Count > 0)
                    notes.Add(values.All(static v => v > 0) ? "∂²L/∂y′² > 0 along the candidate at 33 sample points, consistent with Legendre's necessary condition for a minimum."
                        : values.All(static v => v < 0) ? "∂²L/∂y′² < 0 along the candidate at 33 sample points, consistent with Legendre's necessary condition for a maximum."
                        : "∂²L/∂y′² changes sign along the candidate, so Legendre's condition fails for both a minimum and a maximum.");
            }
            catch (GraphAnalysisRefusal) { }
            notes.Add($"{GraphAnalysisCodes.WeakCheckInconclusive}: comparing J with a few neighbouring curves is evidence, not a proof; a minimum needs the second variation (Jacobi's condition) or convexity of L in y′.");
        }
        return Report(ExtremalName, Ex.Fn("vector", residual, Rounded(value), Ex.Sym(verdict)), isExtremal ? ApproximationStatus.Numerical : ApproximationStatus.Exact, notes);
    }
}
