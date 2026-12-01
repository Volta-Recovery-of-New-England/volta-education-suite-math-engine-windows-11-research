using System.Globalization;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.FunctionSpaces;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.StructuredLinearAlgebra;

/// <summary>
/// The verdict on an interchange of a limit and an integral, or of two integrals: the code (a justified:… code, not-justified, or unverified),
/// the status of the numbers, the two sides with their error estimates (NaN when a side could not be determined, ±∞ when it was proved infinite)
/// and the reasons.
/// </summary>
internal sealed record InterchangeVerdict(string Code, ApproximationStatus Status, double First, double FirstError, double Second, double SecondError, IReadOnlyList<string> Notes);

/// <summary>The two measures supported: Lebesgue measure on an interval and counting measure on the integers, under which integrals are series.</summary>
internal enum MeasureKind { Lebesgue, Counting }

/// <summary>
/// An interval of the real line (Lebesgue measure) or a range of integers (counting measure). An infinite end is ±∞ in <see cref="A"/> or <see cref="B"/>
/// and null in the node.
/// </summary>
internal sealed record MeasureDomain(MeasureKind Measure, double A, double B, ExpressionNode? ANode, ExpressionNode? BNode)
{
    /// <summary>The longest range of integers that is summed term by term.</summary>
    internal const int LongestExactSum = 1 << 22;

    public bool Counting => Measure == MeasureKind.Counting;

    public bool Bounded => double.IsFinite(A) && double.IsFinite(B);

    /// <summary>
    /// True for a bounded interval or a range of at most <see cref="LongestExactSum"/> integers. A side computed on such a domain cannot miss mass that
    /// moves off to infinity, which quadrature on an unbounded interval and truncated partial sums can.
    /// </summary>
    public bool Compact => Bounded && (!Counting || B - A < LongestExactSum);
}

/// <summary>
/// Decides whether lim ∫ fₙ = ∫ lim fₙ (dominated and monotone convergence, Fatou's lemma) and whether the two iterated integrals of f agree
/// (Fubini–Tonelli), for Lebesgue measure on an interval, bounded or not, and for counting measure on the integers, under which the integrals are series.
///
/// Both sides are computed: ∫ fₙ for n = 1, 2, 4, …, 2²⁰ (by adaptive quadrature on a bounded interval, double-exponential quadrature on an unbounded
/// one, and summation under counting measure), and ∫ lim fₙ from exact pointwise limits by the limit engine. When the two sides differ beyond their
/// error estimates the interchange fails, and that is reported as not-justified. On an unbounded domain quadrature at large n can miss mass that has
/// moved off to infinity, so there a numerical agreement is never taken as evidence, and a difference counts only when missing mass could not have
/// caused it. A theorem is reported as justified only when its hypotheses were established: integrability of a dominating g is decided by proof
/// (never by quadrature or partial sums), but the pointwise inequalities |fₙ| ≤ g, fₙ ≥ 0 and fₙ ≤ fₙ₊₁ can only be checked at sample points, so a
/// verdict that rests on them is conditional. A hypothesis that is refuted gives not-justified, which is not the claim that the interchange is false.
/// For Fubini, a function built only from operations continuous everywhere is continuous on a closed bounded box and so absolutely integrable, which
/// is a proof; on an unbounded box it proves nothing. Nothing here is certified.
/// </summary>
internal static class ConvergenceTheorems
{
    /// <summary>The largest index n at which ∫ fₙ is computed.</summary>
    internal const int LargestIndexExponent = 20;

    /// <summary>The number of rational sample points at which lim fₙ(x) is computed exactly on a bounded interval.</summary>
    internal const int LimitSamples = 128;

    /// <summary>The number of terms of a series summed for one partial sum; the next partial sum doubles it, and their difference is the error estimate.</summary>
    internal const int SeriesTerms = 1 << 20;

    /// <summary>The partial sum length for a series nested inside an iterated sum or integral.</summary>
    internal const int NestedSeriesTerms = 1 << 12;

    /// <summary>The longest range of integers on which every pointwise limit is computed exactly.</summary>
    internal const int ExactLimitTerms = 256;

    private static readonly int[] IndexSamples = [.. Enumerable.Range(1, 40), .. Enumerable.Range(6, LargestIndexExponent - 5).Select(k => 1 << k)];

    private static readonly HashSet<string> OtherMeasures = new(StringComparer.Ordinal) { "dirac", "probability", "haar", "hausdorff", "stieltjes", "gaussian" };

    private static readonly Rational[] ComparisonPowers = [new(2, 1), new(3, 2), new(5, 4), new(11, 10)];

    // ---- measures and domains ----------------------------------------------------------------------------------------------------------------------

    /// <summary>The measure named by a word, refusing any measure other than Lebesgue measure and counting measure.</summary>
    internal static MeasureKind MeasureOf(string? measure)
    {
        if (measure is null || measure == "lebesgue") return MeasureKind.Lebesgue;
        if (measure == "counting") return MeasureKind.Counting;
        throw new StructuredRefusal(StructuredCodes.UnsupportedMeasure,
            $"Only Lebesgue measure on an interval or a box and counting measure on the integers (for series) are supported; '{measure}' is not. Probability measures and expectations are outside these checks.");
    }

    internal static bool IsMeasureWord(ExpressionNode node, out string word)
    {
        word = node is SymbolExpression { Name: var name } ? name.ToLowerInvariant() : "";
        return word is "lebesgue" or "counting" || OtherMeasures.Contains(word);
    }

    private static bool IsInfinity(ExpressionNode node) => node is SymbolExpression { Name: var name } && name.ToLowerInvariant() is "inf" or "infinity" or "oo" or "∞";

    private static double End(ExpressionNode node, bool lower)
    {
        var negative = node is UnaryExpression { Operator: "-", Operand: var inner } && IsInfinity(inner);
        if (IsInfinity(node) || negative)
        {
            if (negative != lower)
                throw new StructuredRefusal(StructuredCodes.InvalidArgument, $"The {(lower ? "lower" : "upper")} end cannot be {(negative ? "-inf" : "inf")}.");
            return negative ? double.NegativeInfinity : double.PositiveInfinity;
        }
        if (!NumericalOperations.TryConstant(node, out var value) || !double.IsFinite(value))
            throw new StructuredRefusal(StructuredCodes.InvalidArgument, "The ends must be real numbers, inf or -inf.");
        return value;
    }

    /// <summary>The domain [a, b] under the given measure; an end may be inf or -inf.</summary>
    internal static MeasureDomain Domain(ExpressionNode a, ExpressionNode b, MeasureKind measure)
    {
        var lo = End(a, lower: true);
        var hi = End(b, lower: false);
        if (measure == MeasureKind.Counting)
        {
            if (double.IsNegativeInfinity(lo))
                throw new StructuredRefusal(StructuredCodes.InvalidArgument, "Under counting measure the index runs upward from an integer, so the lower end must be a finite integer.");
            if (lo != Math.Floor(lo) || Math.Abs(lo) > 1e12 || (double.IsFinite(hi) && (hi != Math.Floor(hi) || Math.Abs(hi) > 1e12)))
                throw new StructuredRefusal(StructuredCodes.InvalidArgument, "Under counting measure the ends must be integers, and the upper end may be inf.");
            if (!(lo <= hi)) throw new StructuredRefusal(StructuredCodes.InvalidArgument, "The lower end must not be above the upper end.");
        }
        else if (!(lo < hi)) throw new StructuredRefusal(StructuredCodes.InvalidArgument, "The lower end must be below the upper end.");
        return new(measure, lo, hi, double.IsFinite(lo) ? a : null, double.IsFinite(hi) ? b : null);
    }

    private static Func<double, double, double> Compile2(ExpressionNode body, string first, string second)
        => DoubleFunction.TryCompile2(body, first, second, out var f)
            ? f
            : throw new StructuredRefusal(StructuredCodes.InvalidArgument, $"The expression could not be evaluated as a function of {first} and {second}.");

    // ---- integrals over a domain -------------------------------------------------------------------------------------------------------------------

    private static (double Value, double Error, bool Ok) Quadrature(Func<double, double> f, double a, double b)
    {
        var result = QuadratureRules.Adaptive(f, a, b, relativeTolerance: 1e-10, absoluteTolerance: 1e-13, maximumPanels: 20_000);
        if (!result.IsRefused && double.IsFinite(result.Value)) return (result.Value, result.ErrorEstimate, result.ErrorEstimate <= 1e-6 * Math.Max(1, Math.Abs(result.Value)));
        var ts = QuadratureRules.TanhSinh(f, a, b);
        return ts.IsRefused || !double.IsFinite(ts.Value) ? (double.NaN, double.NaN, false) : (ts.Value, ts.ErrorEstimate, ts.ErrorEstimate <= 1e-6 * Math.Max(1, Math.Abs(ts.Value)));
    }

    /// <summary>
    /// ∫ f over the domain: adaptive quadrature on a bounded interval, double-exponential quadrature on an unbounded one, the exact sum over a range of
    /// at most <see cref="MeasureDomain.LongestExactSum"/> integers, and otherwise the partial sum of 2·<paramref name="terms"/> terms, whose difference
    /// from the partial sum of <paramref name="terms"/> terms is the error estimate.
    /// </summary>
    private static (double Value, double Error, bool Ok) Integrate(Func<double, double> f, MeasureDomain d, int terms = SeriesTerms, double tolerance = 1e-6, bool graded = true)
    {
        if (!d.Counting)
        {
            if (d.Bounded) return graded ? Graded(f, d.A, d.B) : Quadrature(f, d.A, d.B);
            var de = QuadratureRules.DoubleExponential(f, d.A, d.B, tolerance: 1e-11);
            if (!de.IsRefused && double.IsFinite(de.Value) && de.ErrorEstimate <= tolerance * Math.Max(1, Math.Abs(de.Value)))
                return (de.Value, de.ErrorEstimate, true);
            return Segmented(f, d, tolerance);
        }
        var exact = d.Compact && d.B - d.A < 2.0 * terms;
        var count = exact ? (long)(d.B - d.A) + 1 : 2L * terms;
        double sum = 0, compensation = 0, magnitude = 0, half = 0;
        for (long i = 0; i < count; i++)
        {
            var v = f(d.A + i);
            if (!double.IsFinite(v)) return (double.NaN, double.NaN, false);
            magnitude += Math.Abs(v);
            var y = v - compensation;
            var t = sum + y;
            compensation = t - sum - y;
            sum = t;
            if (!exact && i == terms - 1) half = sum;
        }
        var rounding = 1e-15 * magnitude;
        if (exact) return (sum, rounding, true);
        var error = Math.Abs(sum - half) + rounding;
        return (sum, error, error <= tolerance * Math.Max(1, Math.Abs(sum)));
    }

    /// <summary>
    /// ∫ f over [a, b] by adaptive quadrature on panels that halve toward each end, down to 2⁻⁴⁰ of the length, so that a spike that narrows into an
    /// end as n grows (as n·xⁿ does at x = 1) is not stepped over.
    /// </summary>
    private static (double Value, double Error, bool Ok) Graded(Func<double, double> f, double a, double b)
    {
        var length = b - a;
        var edges = new List<double> { a, a + length / 2, b };
        for (var k = 2; k <= 40; k++) { edges.Add(a + length * Math.Pow(2, -k)); edges.Add(b - length * Math.Pow(2, -k)); }
        edges = [.. edges.Distinct().Order()];
        double total = 0, error = 0;
        var ok = true;
        for (var i = 0; i + 1 < edges.Count; i++)
        {
            var (value, err, panelOk) = Quadrature(f, edges[i], edges[i + 1]);
            if (!double.IsFinite(value)) return (double.NaN, double.NaN, false);
            total += value;
            error += err;
            ok &= panelOk || err <= 1e-9;
        }
        return (total, error, ok && error <= 1e-6 * Math.Max(1, Math.Abs(total)));
    }

    /// <summary>
    /// ∫ f over an unbounded interval when double-exponential quadrature fails, as it does for a jump or a narrow bump far out: adaptive quadrature on
    /// [0, 1] and on the doubling segments [2ʲ, 2ʲ⁺¹] out to 2⁴⁰ from the finite end (or from 0 in both directions), with double-exponential
    /// quadrature on the tail beyond.
    /// </summary>
    private static (double Value, double Error, bool Ok) Segmented(Func<double, double> f, MeasureDomain d, double tolerance)
    {
        double total = 0, error = 0;
        bool Ray(double origin, int direction)
        {
            var edges = new List<double> { 0, 1 };
            for (var j = 1; j <= 40; j++) edges.Add(Math.Pow(2, j));
            for (var i = 0; i + 1 < edges.Count; i++)
            {
                var (lo, hi) = direction > 0 ? (origin + edges[i], origin + edges[i + 1]) : (origin - edges[i + 1], origin - edges[i]);
                var (value, err, _) = Quadrature(f, lo, hi);
                if (!double.IsFinite(value)) return false;
                total += value;
                error += err;
            }
            var far = origin + direction * edges[^1];
            var tail = direction > 0 ? QuadratureRules.DoubleExponential(f, far, double.PositiveInfinity, tolerance: 1e-11)
                                     : QuadratureRules.DoubleExponential(f, double.NegativeInfinity, far, tolerance: 1e-11);
            if (tail.IsRefused || !double.IsFinite(tail.Value)) return false;
            total += tail.Value;
            error += tail.ErrorEstimate;
            return true;
        }
        var ok = double.IsFinite(d.A) ? Ray(d.A, 1) : double.IsFinite(d.B) ? Ray(d.B, -1) : Ray(0, 1) && Ray(0, -1);
        return ok ? (total, error, error <= tolerance * Math.Max(1, Math.Abs(total))) : (double.NaN, double.NaN, false);
    }

    private static string Method(MeasureDomain d) => d.Counting
        ? d.Compact ? "by exact summation" : $"by partial sums of {SeriesTerms} and {2 * SeriesTerms} terms, their difference being the error estimate"
        : d.Bounded ? "by adaptive Gauss–Kronrod quadrature on panels graded toward both ends" : "by double-exponential quadrature on the unbounded interval";

    private static string Integral(MeasureDomain d) => d.Counting ? "Σ" : "∫";

    /// <summary>One side of an interchange: its value and error, whether it was computed in a way that cannot miss escaping mass, and the reasons.</summary>
    private sealed record Side(double Value, double Error, bool Reliable, List<string> Notes)
    {
        public static Side Undetermined(List<string> notes) => new(double.NaN, double.NaN, false, notes);
    }

    /// <summary>
    /// lim ∫ fₙ estimated from n = 2ᵏ, k ≤ 20: the last value, with the last change plus the integration error as its error. On an unbounded
    /// interval a change of variables that removes n is tried first, since it gives every ∫ fₙ as one integral of a fixed function and so cannot
    /// miss escaping mass; a numerical sequence that drops suddenly and then stops changing is not trusted, since that is what quadrature
    /// does when the mass of fₙ moves out beyond where it samples.
    /// </summary>
    private static Side LimitOfIntegrals(Func<double, double, double> f, ExpressionNode fn, string n, string x, MeasureDomain d, bool lower)
    {
        var notes = new List<string>();
        if (!d.Counting && !d.Compact && ChangeOfVariablesLimit(fn, n, x, d, lower) is { } invariant) return invariant;
        var values = new List<double>();
        double integrationError = 0;
        var symbol = Integral(d);
        for (var k = 0; k <= LargestIndexExponent; k++)
        {
            var index = (double)(1 << k);
            var (value, error, ok) = Integrate(t => f(index, t), d);
            if (!ok)
            {
                notes.Add($"{symbol} fₙ could not be computed reliably at n = {1 << k}, so lim {symbol} fₙ is not determined.");
                return Side.Undetermined(notes);
            }
            values.Add(value);
            integrationError = error;
        }
        if (!d.Compact && SuddenDrop(values) is { } drop)
        {
            notes.Add($"{symbol} fₙ fell from {G(values[drop - 1])} at n = {1 << (drop - 1)} to {G(values[drop])} at n = {1 << drop} after barely changing, as it does when quadrature loses mass of fₙ that has moved out beyond where it samples, so lim {symbol} fₙ is not determined.");
            return Side.Undetermined(notes);
        }
        var last = values[^1];
        var change = Math.Abs(values[^1] - values[^2]);
        if (lower)
        {
            // for Fatou the lim inf is wanted; over the tail the smallest value is the estimate
            var tail = values.Skip(values.Count - 4).ToArray();
            last = tail.Min();
            change = tail.Max() - tail.Min();
        }
        var total = change + integrationError;
        if (total > 1e-3 * Math.Max(1, Math.Abs(last)))
        {
            notes.Add($"{symbol} fₙ is still changing at n = 2²⁰ (by {G3(change)}), so lim {symbol} fₙ is not determined.");
            return Side.Undetermined(notes);
        }
        notes.Add($"lim {symbol} fₙ ≈ {G(last)}: {symbol} fₙ {Method(d)} at n = 1, 2, 4, …, 2²⁰, with the last change {G3(change)} as the error estimate.");
        if (!d.Compact)
            notes.Add(d.Counting
                ? "The partial sums stop at a finite index, so mass of fₙ that moves off to infinity as n grows may be missed: this side alone cannot show that the two sides agree."
                : "On an unbounded interval quadrature at large n can miss mass of fₙ that moves off to infinity, so this side alone cannot show that the two sides agree.");
        return new(last, total, d.Compact, notes);
    }

    /// <summary>The first index k ≥ 2 at which the sequence jumps by more than 10⁻³ of its size and by more than 100 times the step before, or null.</summary>
    private static int? SuddenDrop(List<double> values)
    {
        for (var k = 2; k < values.Count; k++)
        {
            var jump = Math.Abs(values[k] - values[k - 1]);
            if (jump > 1e-3 * Math.Max(1, Math.Abs(values[k - 1])) && jump > 100 * Math.Abs(values[k - 1] - values[k - 2])) return k;
        }
        return null;
    }

    /// <summary>
    /// lim ∫ fₙ when a change of variables removes n: on ℝ the shift x = u + φ(n), and on an interval whose ends are 0 or ±∞ the scaling
    /// x = ψ(n)·u with Jacobian ψ(n). When the transformed integrand, normalized by exact polynomial algebra, no longer mentions n, ∫ fₙ is the
    /// same number for every n, so its limit is that one integral of a fixed function and no mass can have been missed. Null otherwise.
    /// </summary>
    private static Side? ChangeOfVariablesLimit(ExpressionNode fn, string n, string x, MeasureDomain d, bool lower)
    {
        var index = Ex.Sym(n);
        var u = Ex.Sym(x);
        var candidates = new List<(ExpressionNode Integrand, string How)>();
        if (double.IsNegativeInfinity(d.A) && double.IsPositiveInfinity(d.B))
            foreach (var shift in Shifts(fn, n, x))
                candidates.Add((Ex.Substitute(fn, x, Ex.Add(u, shift)), $"the shift {x} = u + {Ui.ReadableMathFormatter.Format(shift)}"));
        if ((d.A == 0 || double.IsInfinity(d.A)) && (d.B == 0 || double.IsInfinity(d.B)))
            foreach (var scale in new[] { index, Ex.Div(Ex.Int(1), index), Ex.Pow(index, Ex.Int(2)), Ex.Fn("sqrt", index) })
                candidates.Add((Ex.Mul(scale, Ex.Substitute(fn, x, Ex.Mul(scale, u))), $"the scaling {x} = {Ui.ReadableMathFormatter.Format(scale)}·u"));
        foreach (var (integrand, how) in candidates)
        {
            if (Normalized(integrand) is not { } g || Ex.Mentions(g, n) || !DoubleFunction.TryCompile(g, x, out var fixedIntegrand, out _)) continue;
            var (value, error, ok) = Integrate(fixedIntegrand, d);
            if (!ok) return null;
            var shown = Ui.ReadableMathFormatter.Format(Ex.Substitute(g, x, Ex.Sym("u")));
            return new(value, error, true, [$"lim ∫ fₙ ≈ {G(value)}: {how} turns ∫ fₙ into ∫ {shown} du, which does not depend on n, so ∫ fₙ has this value for every n{(lower ? " and it is also the lim inf" : "")}; the integral of the fixed function is computed {Method(d)}."]);
        }
        return null;
    }

    /// <summary>
    /// Candidate shifts φ(n): for each subexpression c·x + p(n) with c a nonzero constant, the φ = −p(n)/c that turns it into c·u, then n itself.
    /// </summary>
    private static IEnumerable<ExpressionNode> Shifts(ExpressionNode fn, string n, string x)
    {
        var seen = new HashSet<string>(StringComparer.Ordinal);
        var found = new List<ExpressionNode>();
        void Walk(ExpressionNode e)
        {
            if (found.Count >= 6) return;
            if (Ex.Mentions(e, x) && Ex.Mentions(e, n)
                && Normalized(Ex.Substitute(e, x, Ex.Int(0))) is { } p
                && Normalized(Ex.Sub(Ex.Substitute(e, x, Ex.Int(1)), Ex.Substitute(e, x, Ex.Int(0)))) is { } c
                && !Ex.Mentions(c, n) && !Ex.Mentions(c, x) && NumericalOperations.TryConstant(c, out var slope) && slope != 0
                && Normalized(Ex.Sub(e, Ex.Add(Ex.Mul(c, Ex.Sym(x)), p))) is { } rest && NumericalOperations.TryConstant(rest, out var zero) && zero == 0)
            {
                var shift = Normalized(Ex.Neg(Ex.Div(p, c))) ?? Ex.Neg(Ex.Div(p, c));
                if (seen.Add(shift.CanonicalForm)) found.Add(shift);
            }
            switch (e)
            {
                case BinaryExpression b: Walk(b.Left); Walk(b.Right); break;
                case UnaryExpression un: Walk(un.Operand); break;
                case FunctionExpression fe: foreach (var argument in fe.Arguments) Walk(argument); break;
            }
        }
        Walk(fn);
        if (seen.Add(Ex.Sym(n).CanonicalForm)) found.Add(Ex.Sym(n));
        return found;
    }

    /// <summary>
    /// The expression with every polynomial subexpression expanded and every quotient of polynomials reduced, bottom up, by exact algebra; null
    /// when a reduction is valid only under a condition on the variables, since that condition would have to be checked.
    /// </summary>
    private static ExpressionNode? Normalized(ExpressionNode node)
    {
        ExpressionNode? Visit(ExpressionNode e)
        {
            ExpressionNode rebuilt;
            switch (e)
            {
                case BinaryExpression b:
                    if (Visit(b.Left) is not { } left || Visit(b.Right) is not { } right) return null;
                    rebuilt = new BinaryExpression(b.Operator, left, right);
                    break;
                case UnaryExpression un:
                    if (Visit(un.Operand) is not { } operand) return null;
                    rebuilt = new UnaryExpression(un.Operator, operand);
                    break;
                case FunctionExpression fe:
                    var arguments = new List<ExpressionNode>();
                    foreach (var argument in fe.Arguments) { if (Visit(argument) is not { } a) return null; arguments.Add(a); }
                    rebuilt = new FunctionExpression(fe.Name, arguments);
                    break;
                default:
                    return e;
            }
            var expanded = PolynomialAlgebra.Expand(rebuilt);
            if (expanded.Status == SymbolicResultStatus.Evaluated && expanded.Expression is { } polynomial) return polynomial;
            var tidy = AlgebraicNormalizer.Normalize(rebuilt);
            return tidy.Conditions.Count == 0 ? tidy.Expression : rebuilt;
        }
        try { return Visit(node); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException or InvalidCastException) { return null; }
    }

    // ---- pointwise limits --------------------------------------------------------------------------------------------------------------------------

    private static LimitResult? TryLimit(ExpressionNode body, string n)
    {
        try { return CalculusLimits.Evaluate(LimitRequest.AtInfinity(body, n, 1)); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException or InvalidCastException) { return null; }
    }

    private static bool TryConstantLimit(LimitResult? limit, out double value)
    {
        value = double.NaN;
        return limit is { Outcome: LimitOutcome.Finite, Value: { } node } && NumericalOperations.TryConstant(node, out value) && double.IsFinite(value);
    }

    /// <summary>
    /// lim fₙ as n → ∞. A piecewise branch whose condition involves n is first replaced by the branch that holds for every large n; when the limit
    /// engine finds no limit, |fₙ| → 0 still forces fₙ → 0.
    /// </summary>
    private static (ExpressionNode? Value, LimitOutcome Outcome) PointwiseLimit(ExpressionNode body, string n)
    {
        var eventual = Eventually(body, n);
        if (eventual is null) return (null, LimitOutcome.Unknown);
        var limit = TryLimit(eventual, n);
        if (limit is { Outcome: LimitOutcome.Finite, Value: { } value }) return (value, LimitOutcome.Finite);
        if (limit is { Outcome: LimitOutcome.PositiveInfinity or LimitOutcome.NegativeInfinity }) return (null, limit.Outcome);
        // a power cⁿ with 0 < c < 1 is rewritten as 1/(1/c)ⁿ, a form in which the limit engine weighs it against polynomial factors
        if (Reciprocals(eventual, n) is { } rewritten && TryLimit(rewritten, n) is { } again)
        {
            if (again is { Outcome: LimitOutcome.Finite, Value: { } found }) return (found, LimitOutcome.Finite);
            if (again is { Outcome: LimitOutcome.PositiveInfinity or LimitOutcome.NegativeInfinity }) return (null, again.Outcome);
        }
        if (TryConstantLimit(TryLimit(Ex.Fn("abs", eventual), n), out var magnitude) && magnitude == 0) return (Ex.Int(0), LimitOutcome.Finite);
        // the ratio test for sequences: |f(n + 1)/f(n)| → r < 1 forces f(n) → 0, and r > 1 forces |f(n)| → ∞
        if (TryRatioLimit(eventual, n, out var ratio))
        {
            if (Math.Abs(ratio) < 1) return (Ex.Int(0), LimitOutcome.Finite);
            if (Math.Abs(ratio) > 1) return (null, LimitOutcome.PositiveInfinity);
        }
        return (null, limit?.Outcome ?? LimitOutcome.Unknown);
    }

    private static ExpressionNode? Reciprocals(ExpressionNode body, string n)
    {
        // a product: the powers cⁿ become a denominator (1/c)ⁿ, so n·cⁿ reads as n/(1/c)ⁿ
        var factors = new List<ExpressionNode>();
        Factors(body, factors);
        if (factors.Count > 1)
        {
            var numerator = new List<ExpressionNode>();
            var denominator = new List<ExpressionNode>();
            foreach (var factor in factors)
            {
                if (factor is BinaryExpression { Operator: "^" } power && Ex.Mentions(power.Right, n) && !Ex.Mentions(power.Left, n)
                    && Ex.TryRational(power.Left, out var c) && c.Numerator.Sign > 0 && c.Numerator < c.Denominator)
                    denominator.Add(Ex.Pow(Ex.Rat(new Rational(c.Denominator, c.Numerator)), power.Right));
                else numerator.Add(factor);
            }
            if (denominator.Count > 0 && numerator.Count > 0)
                return Ex.Div(numerator.Aggregate(Ex.Mul), denominator.Aggregate(Ex.Mul));
        }
        var changed = false;
        var result = SymbolicTraversal.Replace(body, part =>
        {
            if (part is not BinaryExpression { Operator: "^" } power || !Ex.Mentions(power.Right, n) || Ex.Mentions(power.Left, n)) return null;
            if (!Ex.TryRational(power.Left, out var c) || c.Numerator.Sign <= 0 || c.Numerator >= c.Denominator) return null;
            changed = true;
            return Ex.Div(Ex.Int(1), Ex.Pow(Ex.Rat(new Rational(c.Denominator, c.Numerator)), power.Right));
        });
        return changed ? result : null;
    }

    /// <summary>
    /// lim h(k + 1)/h(k), taken factor by factor so that the limit engine never has to weigh a polynomial against an exponential: h is split into
    /// factors and divisors; a factor cᵉ⁽ᵏ⁾ with c free of k contributes c^(e(k + 1) − e(k)), a factor free of k contributes 1, and any other factor
    /// contributes lim φ(k + 1)/φ(k). The product of the finite limits is the limit of the product.
    /// </summary>
    private static bool TryRatioLimit(ExpressionNode h, string k, out double ratio)
    {
        ratio = 1;
        var up = new List<ExpressionNode>();
        var down = new List<ExpressionNode>();
        Split(h, up, down, true);
        foreach (var (factor, sign) in up.Select(f => (f, 1)).Concat(down.Select(f => (f, -1))))
        {
            if (!Ex.Mentions(factor, k)) continue;
            double r;
            if (factor is BinaryExpression { Operator: "^" } power && !Ex.Mentions(power.Left, k))
            {
                var step = Ex.Sub(Ex.Substitute(power.Right, k, Ex.Add(Ex.Sym(k), Ex.Int(1))), power.Right);
                if (!NumericalOperations.TryConstant(power.Left, out var c) || !(c > 0) || !TryConstantLimit(TryLimit(step, k), out var d)) return false;
                r = Math.Pow(c, d);
            }
            else if (!TryConstantLimit(TryLimit(Ex.Div(Ex.Substitute(factor, k, Ex.Add(Ex.Sym(k), Ex.Int(1))), factor), k), out r)) return false;
            if (!double.IsFinite(r) || (sign < 0 && r == 0)) return false;
            ratio *= sign > 0 ? r : 1 / r;
        }
        return double.IsFinite(ratio);
    }

    private static void Split(ExpressionNode node, List<ExpressionNode> up, List<ExpressionNode> down, bool numerator)
    {
        switch (node)
        {
            case BinaryExpression { Operator: "*" } product: Split(product.Left, up, down, numerator); Split(product.Right, up, down, numerator); break;
            case BinaryExpression { Operator: "/" } quotient: Split(quotient.Left, up, down, numerator); Split(quotient.Right, up, down, !numerator); break;
            case UnaryExpression { Operator: "-" } negation: Split(negation.Operand, up, down, numerator); break;
            default: (numerator ? up : down).Add(node); break;
        }
    }

    private static void Factors(ExpressionNode node, List<ExpressionNode> factors)
    {
        if (node is BinaryExpression { Operator: "*" } product) { Factors(product.Left, factors); Factors(product.Right, factors); }
        else factors.Add(node);
    }

    private sealed class Undecided : Exception;

    /// <summary>The expression with every piecewise condition that involves n replaced by its value for all large n, or null when one cannot be decided.</summary>
    internal static ExpressionNode? Eventually(ExpressionNode node, string n)
    {
        if (!node.TraversePreOrder().Any(static p => p is PiecewiseExpression)) return node;
        try { return SymbolicTraversal.Replace(node, part => part is PiecewiseExpression piecewise ? EventualBranch(piecewise, n) : null); }
        catch (Undecided) { return null; }
    }

    private static ExpressionNode EventualBranch(PiecewiseExpression piecewise, string n)
    {
        var kept = new List<PiecewiseExpression.Branch>();
        foreach (var branch in piecewise.Branches)
        {
            var value = Eventually(branch.Value, n) ?? throw new Undecided();
            if (!Ex.Mentions(branch.Condition, n)) { kept.Add(new(branch.Condition, value)); continue; }
            var holds = EventualTruth(branch.Condition, n) ?? throw new Undecided();
            if (!holds) continue;
            return kept.Count == 0 ? value : new PiecewiseExpression(kept, value);
        }
        var otherwise = piecewise.Otherwise is null ? null : Eventually(piecewise.Otherwise, n) ?? throw new Undecided();
        if (kept.Count == 0) return otherwise ?? throw new Undecided();
        return new PiecewiseExpression(kept, otherwise);
    }

    /// <summary>Whether a condition holds for every large n: a comparison L op R is decided by the limit of R − L.</summary>
    private static bool? EventualTruth(ExpressionNode condition, string n)
    {
        switch (condition)
        {
            case UnaryExpression { Operator: "!" or "not", Operand: var operand }:
                return EventualTruth(operand, n) is { } inner ? !inner : null;
            case BinaryExpression { Operator: "and" or "&&" } and:
                {
                    var (l, r) = (Truth(and.Left, n), Truth(and.Right, n));
                    return l == false || r == false ? false : l == true && r == true ? true : null;
                }
            case BinaryExpression { Operator: "or" or "||" } or:
                {
                    var (l, r) = (Truth(or.Left, n), Truth(or.Right, n));
                    return l == true || r == true ? true : l == false && r == false ? false : null;
                }
            case BinaryExpression { Operator: "<" or "<=" or ">" or ">=" or "==" or "!=" } comparison:
                {
                    if (!Ex.Mentions(comparison, n)) return null;
                    var limit = TryLimit(Ex.Sub(comparison.Right, comparison.Left), n);
                    int sign;
                    if (limit is { Outcome: LimitOutcome.PositiveInfinity }) sign = 1;
                    else if (limit is { Outcome: LimitOutcome.NegativeInfinity }) sign = -1;
                    else if (TryConstantLimit(limit, out var c) && c != 0) sign = Math.Sign(c);
                    else return null;
                    // sign > 0: eventually L < R
                    return comparison.Operator switch
                    {
                        "<" or "<=" => sign > 0,
                        ">" or ">=" => sign < 0,
                        "==" => false,
                        _ => true,
                    };
                }
            default:
                return null;
        }
    }

    // a part of a compound condition that does not mention n is not decided by n, so the compound is decided only when another part settles it
    private static bool? Truth(ExpressionNode part, string n) => Ex.Mentions(part, n) ? EventualTruth(part, n) : null;

    // ---- the integral of the limit -----------------------------------------------------------------------------------------------------------------

    private static ExpressionNode SamplePoint(ExpressionNode a, ExpressionNode b, int k, int count)
    {
        var t = new Rational(2 * k + 1, 2 * count);
        // rational ends give a rational point, which the limit engine handles best
        if (Ex.TryRational(a, out var ra) && Ex.TryRational(b, out var rb)) return Ex.Rat(ra + (rb - ra) * t);
        return UnfoldedPoint(a, b, k, count);
    }

    // the same point written as a + (b − a)·t, which some limits accept when the folded rational does not
    private static ExpressionNode UnfoldedPoint(ExpressionNode a, ExpressionNode b, int k, int count)
        => Ex.Add(a, Ex.Mul(Ex.Sub(b, a), Ex.Rat(new Rational(2 * k + 1, 2 * count))));

    /// <summary>
    /// ∫ lim fₙ. On a bounded interval, by the midpoint rule on exact pointwise limits at the rational points a + (b − a)(2k + 1)/(2M); on a short range
    /// of integers, by summing the exact limits; otherwise from lim fₙ(x) found as a function of x, whose integral is decided by proof (integrals) or by
    /// comparison and ratio tests (series).
    /// </summary>
    private static Side IntegralOfLimit(ExpressionNode fn, string n, string x, MeasureDomain d, bool lower)
    {
        if (!d.Counting && d.Bounded) return MidpointOfLimits(fn, n, x, d, lower);
        if (d.Counting && d.Bounded && d.B - d.A < ExactLimitTerms) return SumOfLimits(fn, n, x, d, lower);
        return SymbolicLimitIntegral(fn, n, x, d);
    }

    private static Side MidpointOfLimits(ExpressionNode fn, string n, string x, MeasureDomain d, bool lower)
    {
        var (a, b) = (d.A, d.B);
        var notes = new List<string>();
        var samples = new double[LimitSamples];
        for (var k = 0; k < LimitSamples; k++)
        {
            var (value, outcome) = PointwiseLimit(Ex.Substitute(fn, x, SamplePoint(d.ANode!, d.BNode!, k, LimitSamples)), n);
            if (value is null && outcome is not (LimitOutcome.PositiveInfinity or LimitOutcome.NegativeInfinity))
                (value, outcome) = PointwiseLimit(Ex.Substitute(fn, x, UnfoldedPoint(d.ANode!, d.BNode!, k, LimitSamples)), n);
            if (value is null || !NumericalOperations.TryConstant(value, out samples[k]) || !double.IsFinite(samples[k]))
            {
                var where = G(a + (b - a) * (2 * k + 1) / (2.0 * LimitSamples));
                notes.Add(outcome is LimitOutcome.PositiveInfinity or LimitOutcome.NegativeInfinity
                    ? $"fₙ(x) → ±∞ at x = {where}, so lim fₙ is not a finite function there."
                    : $"lim fₙ(x) as n → ∞ was not determined at x = {where}{(lower ? "; the lim inf of an oscillating sequence is not computed" : "")}, so ∫ lim fₙ is not determined.");
                return Side.Undetermined(notes);
            }
        }
        var h = (b - a) / LimitSamples;
        var midpoint = h * samples.Sum();
        // the midpoint rule on panels of width 2h, at the centre of each pair, is not available exactly; the two-point average on those panels gives a
        // second estimate of the same integral, and their difference is the error estimate
        double paired = 0;
        for (var k = 0; k < LimitSamples; k += 2) paired += h * (samples[k] + samples[k + 1]);
        var error = Math.Abs(midpoint - paired) + 1e-15 * Math.Abs(midpoint);
        notes.Add($"∫ lim fₙ ≈ {G(midpoint)}: lim fₙ(x) was computed exactly by the limit engine at {LimitSamples} rational points and integrated by the midpoint rule.");
        notes.AddRange(ExceptionalSet(fn, n, x, d));
        return new(midpoint, error, true, notes);
    }

    /// <summary>
    /// The ends of a bounded interval, where the midpoint samples never look: a limit that is infinite or not established there is recorded as an
    /// exceptional set of measure zero, which the theorems allow because they need convergence only almost everywhere.
    /// </summary>
    private static IEnumerable<string> ExceptionalSet(ExpressionNode fn, string n, string x, MeasureDomain d)
    {
        var exceptional = new List<string>();
        foreach (var (end, where) in new[] { (d.ANode!, d.A), (d.BNode!, d.B) })
        {
            var (value, outcome) = PointwiseLimit(Ex.Substitute(fn, x, end), n);
            if (value is not null && NumericalOperations.TryConstant(value, out var v) && double.IsFinite(v)) continue;
            exceptional.Add(outcome is LimitOutcome.PositiveInfinity or LimitOutcome.NegativeInfinity
                ? $"x = {G(where)} (fₙ → ±∞ there)"
                : $"x = {G(where)} (no limit was established there)");
        }
        if (exceptional.Count == 0) yield break;
        yield return $"Exceptional set: {string.Join(" and ", exceptional)}. A finite set has Lebesgue measure zero, and convergence almost everywhere is all that dominated and monotone convergence and Fatou's lemma need, so it does not affect the verdict.";
    }

    private static Side SumOfLimits(ExpressionNode fn, string n, string k, MeasureDomain d, bool lower)
    {
        var notes = new List<string>();
        double sum = 0;
        for (var i = (long)d.A; i <= (long)d.B; i++)
        {
            var (value, outcome) = PointwiseLimit(Ex.Substitute(fn, k, Ex.Int(i)), n);
            if (value is null || !NumericalOperations.TryConstant(value, out var v) || !double.IsFinite(v))
            {
                notes.Add(outcome is LimitOutcome.PositiveInfinity or LimitOutcome.NegativeInfinity
                    ? $"fₙ({i}) → ±∞, and under counting measure a single point has positive measure, so Σ lim fₙ is not finite."
                    : $"lim fₙ({i}) as n → ∞ was not determined{(lower ? "; the lim inf of an oscillating sequence is not computed" : "")}, and under counting measure every point counts, so Σ lim fₙ is not determined.");
                return Side.Undetermined(notes);
            }
            sum += v;
        }
        notes.Add($"Σ lim fₙ = {G(sum)}: lim fₙ({k}) was computed exactly by the limit engine at every index and summed.");
        return new(sum, 1e-15 * Math.Max(1, Math.Abs(sum)) * (d.B - d.A + 1), true, notes);
    }

    private static IEnumerable<ExpressionNode> ValidationPoints(MeasureDomain d)
    {
        if (d.Counting)
        {
            foreach (var offset in new long[] { 0, 1, 2, 5, 17, 100 })
                if (d.A + offset <= d.B) yield return Ex.Int((long)d.A + offset);
            yield break;
        }
        if (d.Bounded)
        {
            for (var k = 0; k < 6; k++) yield return SamplePoint(d.ANode!, d.BNode!, k * 3 + 1, 18);
            yield break;
        }
        foreach (var step in new[] { new Rational(1, 4), new Rational(1, 1), new Rational(5, 2), new Rational(9, 1), new Rational(40, 1), new Rational(333, 1) })
        {
            if (d.ANode is not null) yield return Ex.Add(d.ANode, Ex.Rat(step));
            else if (d.BNode is not null) yield return Ex.Sub(d.BNode, Ex.Rat(step));
            else { yield return Ex.Rat(step); yield return Ex.Rat(-step); }
        }
    }

    private static Side SymbolicLimitIntegral(ExpressionNode fn, string n, string x, MeasureDomain d)
    {
        var notes = new List<string>();
        var symbol = Integral(d);
        var (h, outcome) = PointwiseLimit(fn, n);
        if (h is null)
        {
            notes.Add(outcome is LimitOutcome.PositiveInfinity or LimitOutcome.NegativeInfinity
                ? $"fₙ({x}) → ±∞, so lim fₙ is not a finite function."
                : $"lim fₙ({x}) as n → ∞ was not found as a function of {x}, so {symbol} lim fₙ is not determined{(d.Counting ? "" : " on the unbounded interval")}.");
            return Side.Undetermined(notes);
        }
        // the limit found with x left free is checked against the limit at fixed points, where the limit engine works with a number in place of x
        var checkedPoints = 0;
        foreach (var point in ValidationPoints(d))
        {
            var (atPoint, _) = PointwiseLimit(Ex.Substitute(fn, x, point), n);
            if (atPoint is null || !NumericalOperations.TryConstant(atPoint, out var expected) || !double.IsFinite(expected)) continue;
            if (!NumericalOperations.TryConstant(Ex.Substitute(h, x, point), out var found) || Math.Abs(found - expected) > 1e-9 * Math.Max(1, Math.Abs(expected)))
            {
                notes.Add($"The limit found as a function of {x} disagrees with the limit at a fixed point, so {symbol} lim fₙ is not determined.");
                return Side.Undetermined(notes);
            }
            checkedPoints++;
        }
        var shown = Ui.ReadableMathFormatter.Format(h);
        var crossCheck = checkedPoints > 0 ? $", and agrees with the limit at {checkedPoints} fixed points" : ", and could not be cross-checked at fixed points";
        if (!d.Counting)
        {
            PiecewiseIntegral integral;
            try { integral = PiecewiseIntegrals.Integrate(h, x, d.ANode, d.BNode); }
            catch (FunctionSpaceRefusal refusal)
            {
                notes.Add($"lim fₙ({x}) = {shown}, but its integral could not be decided ({refusal.Message}).");
                return Side.Undetermined(notes);
            }
            switch (integral.Verdict)
            {
                case IntegralVerdict.Finite:
                    notes.Add($"∫ lim fₙ = {G(integral.Value)}: lim fₙ({x}) = {shown} was found by the limit engine{crossCheck}; its integral converges (proved){(integral.Status == ApproximationStatus.Exact ? " and its value is exact" : ", with a numerical value")}.");
                    return new(integral.Value, double.IsFinite(integral.ErrorEstimate) ? integral.ErrorEstimate : 0, true, notes);
                case IntegralVerdict.PositiveInfinity:
                    notes.Add($"∫ lim fₙ = ∞ (proved): lim fₙ({x}) = {shown}{crossCheck}.");
                    return new(double.PositiveInfinity, 0, true, notes);
                default:
                    notes.Add($"lim fₙ({x}) = {shown}{crossCheck}, but whether its integral converges could not be decided.");
                    return Side.Undetermined(notes);
            }
        }
        var (verdict, reason) = SeriesTest(h, x);
        switch (verdict)
        {
            case SeriesVerdict.Converges:
                {
                    if (!DoubleFunction.TryCompile(h, x, out var hf, out _))
                    {
                        notes.Add($"Σ lim fₙ converges ({reason}), but lim fₙ({x}) = {shown} could not be evaluated numerically.");
                        return Side.Undetermined(notes);
                    }
                    var (value, error, ok) = Integrate(hf, d);
                    if (!ok)
                    {
                        notes.Add($"Σ lim fₙ converges ({reason}), but its partial sums did not settle to a value.");
                        return Side.Undetermined(notes);
                    }
                    notes.Add($"Σ lim fₙ ≈ {G(value)}: lim fₙ({x}) = {shown}{crossCheck}; the series converges (proved: {reason}), and its value is a partial sum with the last doubling as the error estimate.");
                    return new(value, error, true, notes);
                }
            case SeriesVerdict.DivergesUp or SeriesVerdict.DivergesDown:
                notes.Add($"Σ lim fₙ = {(verdict == SeriesVerdict.DivergesUp ? "∞" : "−∞")} (proved: {reason}), with lim fₙ({x}) = {shown}.");
                return new(verdict == SeriesVerdict.DivergesUp ? double.PositiveInfinity : double.NegativeInfinity, 0, true, notes);
            case SeriesVerdict.Diverges:
                notes.Add($"Σ lim fₙ diverges (proved: {reason}), with lim fₙ({x}) = {shown}.");
                return Side.Undetermined(notes);
            default:
                notes.Add($"lim fₙ({x}) = {shown}{crossCheck}, but whether its series converges could not be decided.");
                return Side.Undetermined(notes);
        }
    }

    // ---- series ------------------------------------------------------------------------------------------------------------------------------------

    internal enum SeriesVerdict { Converges, DivergesUp, DivergesDown, Diverges, Undecided }

    /// <summary>
    /// Whether Σ h(k) converges, by tests that are proofs once the limit engine's limits are exact: terms that do not tend to 0 diverge; a finite limit
    /// of kᵖ·h(k) for some p &gt; 1 gives absolute convergence by comparison with Σ 1/kᵖ; the ratio test; and a nonzero limit of k·h(k) gives divergence
    /// by comparison with the harmonic series. Partial sums are never used to decide convergence.
    /// </summary>
    internal static (SeriesVerdict Verdict, string Reason) SeriesTest(ExpressionNode h, string k)
    {
        var term = TryLimit(h, k);
        if (term is { Outcome: LimitOutcome.PositiveInfinity }) return (SeriesVerdict.DivergesUp, "the terms tend to ∞");
        if (term is { Outcome: LimitOutcome.NegativeInfinity }) return (SeriesVerdict.DivergesDown, "the terms tend to −∞");
        if (TryConstantLimit(term, out var t) && t != 0)
            return (t > 0 ? SeriesVerdict.DivergesUp : SeriesVerdict.DivergesDown, $"the terms tend to {G(t)}, not to 0");
        var index = Ex.Sym(k);
        foreach (var p in ComparisonPowers)
            if (TryConstantLimit(TryLimit(Ex.Mul(Ex.Pow(index, Ex.Rat(p)), h), k), out var c))
                return (SeriesVerdict.Converges, $"k^{Show(p)}·h(k) → {G(c)}, so |h(k)| ≤ C/k^{Show(p)} for large k and the series converges absolutely by comparison with Σ 1/k^{Show(p)}");
        if (TryRatioLimit(h, k, out var ratio))
        {
            if (Math.Abs(ratio) < 1) return (SeriesVerdict.Converges, $"h(k + 1)/h(k) → {G(ratio)}, so the series converges absolutely by the ratio test");
            if (Math.Abs(ratio) > 1) return (SeriesVerdict.Diverges, $"|h(k + 1)/h(k)| → {G(Math.Abs(ratio))} > 1, so the terms grow and the series diverges by the ratio test");
        }
        var harmonic = TryLimit(Ex.Mul(index, h), k);
        if (harmonic is { Outcome: LimitOutcome.PositiveInfinity } || (TryConstantLimit(harmonic, out var hp) && hp > 0))
            return (SeriesVerdict.DivergesUp, "k·h(k) has a positive limit or tends to ∞, so the series diverges by comparison with the harmonic series");
        if (harmonic is { Outcome: LimitOutcome.NegativeInfinity } || (TryConstantLimit(harmonic, out var hn) && hn < 0))
            return (SeriesVerdict.DivergesDown, "k·h(k) has a negative limit or tends to −∞, so the series diverges by comparison with the harmonic series");
        return (SeriesVerdict.Undecided, "no test applied");
    }

    private static string Show(Rational p) => p.Denominator.IsOne ? p.Numerator.ToString(CultureInfo.InvariantCulture) : $"({p.Numerator}/{p.Denominator})";

    // ---- samples and hypotheses --------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// Sample points of the domain: a fine grid and points approaching each end of a bounded interval; a geometric grid reaching out to 2⁴⁰ on an
    /// unbounded one, so that mass far out is seen; and the first 300 integers with a geometric run beyond them under counting measure.
    /// </summary>
    private static double[] Samples(MeasureDomain d)
    {
        var points = new List<double>();
        if (d.Counting)
        {
            for (var i = 0; i < 300 && d.A + i <= d.B; i++) points.Add(d.A + i);
            for (var j = 17; j <= 80; j++)
            {
                var offset = Math.Floor(Math.Pow(2, j / 2.0));
                if (d.A + offset <= d.B && offset >= 300) points.Add(d.A + offset);
            }
            return [.. points.Distinct()];
        }
        if (d.Bounded)
        {
            for (var i = 1; i < 400; i++) points.Add(d.A + (d.B - d.A) * i / 400);
            for (var k = 1; k <= 40; k++) { points.Add(d.A + (d.B - d.A) * Math.Pow(2, -k)); points.Add(d.B - (d.B - d.A) * Math.Pow(2, -k)); }
            return [.. points];
        }
        var far = new List<double>();
        for (var j = -80; j <= 160; j++) far.Add(Math.Pow(2, j / 4.0));
        for (var i = 1; i <= 80; i++) far.Add(i / 8.0);
        if (double.IsFinite(d.A)) points.AddRange(far.Select(s => d.A + s));
        else if (double.IsFinite(d.B)) points.AddRange(far.Select(s => d.B - s));
        else { points.Add(0); points.AddRange(far); points.AddRange(far.Select(static s => -s)); }
        return [.. points];
    }

    private enum Hypothesis { Holds, Refuted, Undecided }

    private static (Hypothesis Outcome, string Reason) Dominance(Func<double, double, double> f, ExpressionNode g, string x, MeasureDomain d, double[] xs)
    {
        if (d.Counting)
        {
            if (!d.Compact)
            {
                var (verdict, reason) = SeriesTest(g, x);
                if (verdict is SeriesVerdict.DivergesUp or SeriesVerdict.Diverges or SeriesVerdict.DivergesDown)
                    return (Hypothesis.Refuted, $"g is not summable: Σ g diverges (proved: {reason}), so it cannot serve as the dominating function.");
                if (verdict != SeriesVerdict.Converges)
                    return (Hypothesis.Undecided, "Whether Σ g converges could not be proved, so dominated convergence is not established.");
            }
        }
        else
        {
            NormOutcome norm;
            try { norm = FunctionNorms.Lp(g, x, d.ANode, d.BNode, Rational.One); }
            catch (FunctionSpaceRefusal refusal)
            {
                return (Hypothesis.Undecided, $"Whether g is integrable could not be decided ({refusal.Message}), so dominated convergence is not established.");
            }
            if (norm.Membership == Membership.NotMember)
                return (Hypothesis.Refuted, "g is not integrable on the whole domain (proved), so it cannot serve as the dominating function; a g integrable on part of the domain only does not dominate on all of it.");
            if (norm.Membership != Membership.Member)
                return (Hypothesis.Undecided, "Whether g is integrable could not be proved, so dominated convergence is not established.");
        }
        if (!DoubleFunction.TryCompile(g, x, out var gf, out _)) return (Hypothesis.Undecided, "g could not be evaluated.");
        foreach (var n in IndexSamples)
            foreach (var point in xs)
            {
                var value = Math.Abs(f(n, point));
                var bound = gf(point);
                if (double.IsFinite(value) && double.IsFinite(bound) && value > bound * (1 + 1e-12) + 1e-300)
                    return (Hypothesis.Refuted, $"g does not dominate the sequence: |f_{n}({G(point)})| = {G(value)} > g = {G(bound)}.");
            }
        return (Hypothesis.Holds, "");
    }

    private static (Hypothesis Outcome, string Reason) Monotone(Func<double, double, double> f, double[] xs)
    {
        foreach (var point in xs)
        {
            var previous = f(1, point);
            if (previous < 0) return (Hypothesis.Refuted, $"Monotone convergence does not apply: f₁({G(point)}) < 0.");
            for (var n = 2; n <= 64; n++)
            {
                var current = f(n, point);
                if (!double.IsFinite(current)) continue;
                if (current < previous - 1e-12 * Math.Max(1, Math.Abs(previous)))
                    return (Hypothesis.Refuted, $"Monotone convergence does not apply: f_{n}({G(point)}) = {G(current)} < f_{n - 1} = {G(previous)}.");
                previous = current;
            }
        }
        return (Hypothesis.Holds, "");
    }

    private static bool NonNegative(Func<double, double, double> f, double[] xs)
        => IndexSamples.All(n => xs.All(point => !(f(n, point) < 0)));

    // ---- the theorems ------------------------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// Decides lim ∫ fₙ dμ = ∫ lim fₙ dμ. With a dominating g, dominated convergence is checked; without one, monotone convergence is tried.
    /// </summary>
    internal static InterchangeVerdict Interchange(ExpressionNode fn, string n, string x, MeasureDomain d, ExpressionNode? g)
    {
        var f = Compile2(fn, n, x);
        var symbol = Integral(d);
        var notes = new List<string>();
        var left = LimitOfIntegrals(f, fn, n, x, d, lower: false);
        var right = IntegralOfLimit(fn, n, x, d, lower: false);
        notes.AddRange(left.Notes);
        notes.AddRange(right.Notes);
        var xs = Samples(d);
        var bothFinite = double.IsFinite(left.Value) && double.IsFinite(right.Value);
        var gap = left.Value - right.Value;
        var differ = bothFinite && Math.Abs(gap) > 10 * (left.Error + right.Error) + 1e-8 * Math.Max(1, Math.Abs(left.Value));
        // a difference is decisive when neither side can have missed mass, or when only the left side can and it is the larger one while fₙ ≥ 0,
        // since mass that quadrature or truncation misses only lowers it
        var decisive = differ && right.Reliable && (left.Reliable || (gap > 0 && NonNegative(f, xs)));
        var agree = bothFinite && !differ && left.Reliable && right.Reliable;

        string? theorem = null;
        string? refuted = null;
        string? undecided = null;
        if (g is not null)
        {
            var (outcome, reason) = Dominance(f, g, x, d, xs);
            if (outcome == Hypothesis.Holds) theorem = StructuredCodes.JustifiedDct;
            else if (outcome == Hypothesis.Refuted) refuted = reason;
            else undecided = reason;
        }
        else
        {
            var (outcome, reason) = Monotone(f, xs);
            if (outcome == Hypothesis.Holds) theorem = StructuredCodes.JustifiedMct;
            else refuted = reason + " No dominating function was given.";
        }

        if (decisive)
        {
            notes.Insert(0, $"The two sides differ: lim {symbol} fₙ ≈ {G(left.Value)} but {symbol} lim fₙ ≈ {G(right.Value)}, so the limit and the {(d.Counting ? "sum" : "integral")} cannot be interchanged; no {(d.Counting ? "summable" : "integrable")} function dominates every fₙ.");
            if (theorem is not null)
            {
                notes.Insert(1, "The sampled hypothesis checks passed, yet the two sides differ, so a hypothesis fails between the sample points.");
                return new(StructuredCodes.Unverified, ApproximationStatus.Unverified, left.Value, left.Error, right.Value, right.Error, notes);
            }
            if (refuted is not null) notes.Insert(1, refuted);
            return new(StructuredCodes.NotJustified, ApproximationStatus.Numerical, left.Value, left.Error, right.Value, right.Error, notes);
        }
        if (differ)
            notes.Add("The two sides differ numerically, but the left side may have missed mass that moves off to infinity, so the difference is not decisive.");
        if (theorem is not null)
        {
            if (differ)
            {
                notes.Insert(0, "The sampled hypothesis checks passed, but the computed sides differ, so the verdict is left unverified.");
                return new(StructuredCodes.Unverified, ApproximationStatus.Unverified, left.Value, left.Error, right.Value, right.Error, notes);
            }
            notes.Insert(0, theorem == StructuredCodes.JustifiedDct
                ? $"Dominated convergence applies: g is {(d.Counting ? "summable" : "integrable")} (proved) and |fₙ| ≤ g held at every sample point; the pointwise inequality is checked at sample points only, so the verdict is conditional on it."
                : "Monotone convergence applies: fₙ ≥ 0 and fₙ ≤ fₙ₊₁ held at every sample point; these are checked at sample points only, so the verdict is conditional on them.");
            if (d.Counting) notes.Insert(1, "Under counting measure every point has positive measure, so the pointwise conditions are needed at every index, not almost everywhere.");
            return new(theorem, ApproximationStatus.Conditional, left.Value, left.Error, right.Value, right.Error, notes);
        }
        if (refuted is not null)
        {
            notes.Insert(0, $"{refuted} A not-justified interchange may still be valid: not-justified is not the claim that the interchange is false{(agree ? ", and here the two sides agree numerically" : "")}.");
            return new(StructuredCodes.NotJustified, ApproximationStatus.Numerical, left.Value, left.Error, right.Value, right.Error, notes);
        }
        notes.Insert(0, undecided ?? "No theorem's hypotheses were established.");
        notes.Insert(1, agree
            ? "The two sides agree numerically, but that alone does not justify the interchange."
            : "Neither a theorem's hypotheses nor a disagreement between the two sides could be established.");
        return new(StructuredCodes.Unverified, ApproximationStatus.Unverified, left.Value, left.Error, right.Value, right.Error, notes);
    }

    /// <summary>Fatou's lemma for fₙ ≥ 0: ∫ lim inf fₙ ≤ lim inf ∫ fₙ, with both sides and whether the inequality is strict.</summary>
    internal static InterchangeVerdict Fatou(ExpressionNode fn, string n, string x, MeasureDomain d)
    {
        var f = Compile2(fn, n, x);
        var symbol = Integral(d);
        var notes = new List<string>();
        var xs = Samples(d);
        foreach (var k in IndexSamples)
            foreach (var point in xs)
                if (f(k, point) < 0)
                    throw new StructuredRefusal(StructuredCodes.InvalidDomain, $"Fatou's lemma needs fₙ ≥ 0, but f_{k}({G(point)}) = {G(f(k, point))} is negative.");
        var left = LimitOfIntegrals(f, fn, n, x, d, lower: true);
        var right = IntegralOfLimit(fn, n, x, d, lower: true);
        notes.AddRange(left.Notes);
        notes.AddRange(right.Notes);
        if (!double.IsFinite(left.Value) || !double.IsFinite(right.Value))
            return new(StructuredCodes.Unverified, ApproximationStatus.Unverified, left.Value, left.Error, right.Value, right.Error, notes);
        var gap = left.Value - right.Value;
        var tolerance = 10 * (left.Error + right.Error) + 1e-8 * Math.Max(1, Math.Abs(left.Value));
        if (gap < -tolerance)
        {
            notes.Insert(0, left.Reliable
                ? "The computed sides violate Fatou's lemma, which cannot happen for fₙ ≥ 0, so fₙ ≥ 0 fails between the sample points or a side is inaccurate."
                : "The computed sides violate Fatou's lemma, which cannot happen for fₙ ≥ 0; the left side has most likely missed mass that moved off to infinity.");
            return new(StructuredCodes.Unverified, ApproximationStatus.Unverified, left.Value, left.Error, right.Value, right.Error, notes);
        }
        if (gap > tolerance && right.Reliable)
        {
            // missed mass only lowers the left side, so a strict gap stands even when the left side is not reliable
            notes.Insert(0, $"Fatou's inequality is strict here: {symbol} lim inf fₙ ≈ {G(right.Value)} < lim inf {symbol} fₙ ≈ {G(left.Value)}, so mass escapes in the limit and the interchange fails.");
            notes.Insert(1, "fₙ ≥ 0 was checked at sample points only, so the verdict is conditional on it.");
            return new(StructuredCodes.FatouStrict, ApproximationStatus.Conditional, left.Value, left.Error, right.Value, right.Error, notes);
        }
        if (!left.Reliable || !right.Reliable)
        {
            notes.Insert(0, "The two sides agree numerically, but the left side may have missed mass that moved off to infinity, so equality in Fatou's lemma is not established.");
            return new(StructuredCodes.Unverified, ApproximationStatus.Unverified, left.Value, left.Error, right.Value, right.Error, notes);
        }
        notes.Insert(0, $"The two sides of Fatou's inequality agree, {symbol} lim inf fₙ ≈ lim inf {symbol} fₙ ≈ {G(left.Value)}.");
        notes.Insert(1, "fₙ ≥ 0 was checked at sample points only, so the verdict is conditional on it.");
        return new(StructuredCodes.FatouEqual, ApproximationStatus.Conditional, left.Value, left.Error, right.Value, right.Error, notes);
    }

    /// <summary>
    /// The iterated integrals ∫(∫ f dy)dx and ∫(∫ f dx)dy, each computed numerically (nested quadrature or sums) and, for Lebesgue measure, also
    /// symbolically when the inner integral has a closed form, with the Fubini–Tonelli verdict.
    /// </summary>
    internal static InterchangeVerdict Fubini(ExpressionNode body, string x, MeasureDomain dx, string y, MeasureDomain dy)
    {
        var f = Compile2(body, x, y);
        var notes = new List<string>();
        var (dyFirst, dyError, dyExact) = Iterated(body, (xv, yv) => f(xv, yv), x, dx, y, dy, notes, IteratedLabel(x, dx, y, dy));
        var (dxFirst, dxError, dxExact) = Iterated(body, (yv, xv) => f(xv, yv), y, dy, x, dx, notes, IteratedLabel(y, dy, x, dx));
        var compact = dx.Compact && dy.Compact;
        var bothFinite = double.IsFinite(dyFirst) && double.IsFinite(dxFirst);
        var bothDetermined = !double.IsNaN(dyFirst) && !double.IsNaN(dxFirst);
        var differ = bothFinite && Math.Abs(dyFirst - dxFirst) > 10 * (dyError + dxError) + 1e-7 * Math.Max(1, Math.Abs(dyFirst));
        var infinitelyDifferent = bothDetermined && !bothFinite && dyFirst != dxFirst;
        if ((differ && (compact || (dyExact && dxExact))) || infinitelyDifferent)
        {
            notes.Insert(0, $"The iterated integrals differ ({G(dyFirst)} with {y} first, {G(dxFirst)} with {x} first), so ∬|f| = ∞ by the Fubini–Tonelli theorem and the order of integration matters.");
            return new(StructuredCodes.NotJustified, ApproximationStatus.Numerical, dyFirst, dyError, dxFirst, dxError, notes);
        }
        if (differ)
            notes.Add("The iterated integrals differ numerically, but on an unbounded domain quadrature or truncated sums can miss mass far out, so the difference is not decisive.");
        if (compact && !differ && bothFinite && ((dx.Counting && dy.Counting) || EverywhereContinuous(body)))
        {
            notes.Insert(0, dx.Counting && dy.Counting
                ? "The two sums are finite, and finite sums can always be exchanged (proved)."
                : "Fubini's theorem applies: f is built only from operations continuous everywhere, so it is continuous and bounded on the closed bounded domain and ∬|f| < ∞ (proved).");
            return new(StructuredCodes.JustifiedFubini, ApproximationStatus.Numerical, dyFirst, dyError, dxFirst, dxError, notes);
        }
        var nonnegative = true;
        var xs = Samples(dx).Where((_, i) => i % 4 == 0).ToArray();
        var ys = Samples(dy).Where((_, i) => i % 4 == 0).ToArray();
        foreach (var xv in xs)
        {
            foreach (var yv in ys)
                if (f(xv, yv) < 0) { nonnegative = false; break; }
            if (!nonnegative) break;
        }
        if (nonnegative && !differ)
        {
            notes.Insert(0, (bothFinite, bothDetermined) switch
            {
                (true, _) => "Tonelli's theorem applies if f ≥ 0, which held at every sample point: for a nonnegative function the order of integration does not matter, whether or not ∬f is finite. The verdict is conditional on f ≥ 0 between the samples.",
                (false, true) => "Tonelli's theorem applies if f ≥ 0, which held at every sample point: both iterated integrals are infinite (proved), and for a nonnegative function they are then equal in [0, ∞]. The verdict is conditional on f ≥ 0 between the samples.",
                _ => "Tonelli's theorem applies if f ≥ 0, which held at every sample point: for a nonnegative function the two iterated integrals are equal in [0, ∞], though not every value could be computed here. The verdict is conditional on f ≥ 0 between the samples.",
            });
            return new(StructuredCodes.JustifiedFubini, ApproximationStatus.Conditional, dyFirst, dyError, dxFirst, dxError, notes);
        }
        notes.Insert(0, bothFinite && !differ
            ? compact
                ? "The iterated integrals agree numerically, but ∬|f| < ∞ was not established, so Fubini's theorem is not justified by this check."
                : "The iterated integrals agree numerically, but on an unbounded domain that is not evidence and ∬|f| < ∞ was not established, so Fubini's theorem is not justified by this check."
            : "Neither iterated integral settles the question.");
        return new(StructuredCodes.Unverified, ApproximationStatus.Unverified, dyFirst, dyError, dxFirst, dxError, notes);
    }

    /// <summary>The iterated integral or sum, outer variable first, as ∫(∫ f dy) dx, Σ(Σ f) or a mixture.</summary>
    internal static string IteratedLabel(string outer, MeasureDomain dOuter, string inner, MeasureDomain dInner)
        => $"{Integral(dOuter)}({Integral(dInner)} f{(dInner.Counting ? "" : $" d{inner}")}){(dOuter.Counting ? "" : $" d{outer}")}";

    /// <summary>
    /// One iterated integral, outer variable first: symbolically when both measures are Lebesgue and the inner integral has a proved closed form
    /// (which can prove the value infinite), otherwise numerically.
    /// </summary>
    private static (double Value, double Error, bool Exact) Iterated(ExpressionNode body, Func<double, double, double> f, string outer, MeasureDomain dOuter,
        string inner, MeasureDomain dInner, List<string> notes, string label)
    {
        if (!dOuter.Counting && !dInner.Counting && SymbolicIterated(body, outer, dOuter, inner, dInner) is { } exact)
        {
            notes.Add(double.IsPositiveInfinity(exact.Value)
                ? $"{label} = ∞ (proved): {exact.How}."
                : $"{label} = {G(exact.Value)}: {exact.How}.");
            return (exact.Value, exact.Error, true);
        }
        var nested = dInner.Counting && !dInner.Compact ? NestedSeriesTerms : SeriesTerms;
        double innerError = 0;
        var failed = false;
        double Inner(double o)
        {
            var (value, error, ok) = Integrate(i => f(o, i), dInner, nested, dInner.Compact ? 1e-6 : 1e-3, graded: false);
            if (!ok) failed = true;
            innerError = Math.Max(innerError, double.IsFinite(error) ? error : 0);
            return value;
        }
        var (total, outerError, outerOk) = Integrate(Inner, dOuter, NestedSeriesTerms, dOuter.Compact ? 1e-6 : 1e-3, graded: false);
        if (failed || !outerOk || !double.IsFinite(total))
        {
            notes.Add($"{label} could not be computed.");
            return (double.NaN, double.NaN, false);
        }
        var scale = dOuter.Counting ? (dOuter.Compact ? dOuter.B - dOuter.A + 1 : 2.0 * NestedSeriesTerms) : dOuter.Bounded ? dOuter.B - dOuter.A : 1;
        notes.Add($"{label} ≈ {G(total)} by nested {(dOuter.Counting || dInner.Counting ? "summation and quadrature" : "quadrature")}.");
        return (total, outerError + innerError * scale, false);
    }

    private static (double Value, double Error, string How)? SymbolicIterated(ExpressionNode body, string outer, MeasureDomain dOuter, string inner, MeasureDomain dInner)
    {
        if (!Ex.Mentions(body, inner) && dInner.Bounded)
        {
            // ∫ f d(inner) = f · (d − c) when f does not depend on the inner variable
            var product = Ex.Mul(body, Ex.Sub(dInner.BNode!, dInner.ANode!));
            PiecewiseIntegral constantInner;
            try { constantInner = PiecewiseIntegrals.Integrate(product, outer, dOuter.ANode, dOuter.BNode); }
            catch (FunctionSpaceRefusal) { return null; }
            var form = Ui.ReadableMathFormatter.Format(product);
            return constantInner.Verdict switch
            {
                IntegralVerdict.PositiveInfinity => (double.PositiveInfinity, 0, $"the integrand does not depend on {inner}, so the inner integral is {form}, whose integral diverges to ∞ (proved)"),
                IntegralVerdict.Finite when constantInner.Status == ApproximationStatus.Exact => (constantInner.Value, 0, $"the integrand does not depend on {inner}, so the inner integral is {form}, integrated exactly"),
                _ => null,
            };
        }
        DefiniteIntegralResult innerResult;
        try { innerResult = DefiniteIntegrator.Integrate(new DefiniteIntegralRequest(body, inner, dInner.ANode, dInner.BNode, allowImproper: true)); }
        catch (Exception ex) when (ex is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException) { return null; }
        // a divergent inner integral that does not depend on the outer variable is infinite for every outer value
        if (innerResult.Convergence == IntegralConvergence.DivergesToPositiveInfinity && !Ex.Mentions(body, outer))
            return (double.PositiveInfinity, 0, $"the inner integral diverges to ∞ for every {outer} (proved)");
        if (!innerResult.IsProven || innerResult.ExactValue is not { } h || Ex.Mentions(h, inner)) return null;
        PiecewiseIntegral outerIntegral;
        try { outerIntegral = PiecewiseIntegrals.Integrate(h, outer, dOuter.ANode, dOuter.BNode); }
        catch (FunctionSpaceRefusal) { return null; }
        var shown = Ui.ReadableMathFormatter.Format(h);
        return outerIntegral.Verdict switch
        {
            IntegralVerdict.PositiveInfinity => (double.PositiveInfinity, 0, $"the inner integral is {shown}, whose integral diverges to ∞ (proved)"),
            IntegralVerdict.Finite when outerIntegral.Status == ApproximationStatus.Exact => (outerIntegral.Value, 0, $"the inner integral is {shown}, integrated exactly"),
            _ => null,
        };
    }

    private static readonly HashSet<string> ContinuousFunctions = new(StringComparer.Ordinal) { "sin", "cos", "exp", "sinh", "cosh", "tanh", "atan", "arctan", "abs" };

    /// <summary>True for an expression made only of operations continuous on all of ℝⁿ.</summary>
    internal static bool EverywhereContinuous(ExpressionNode node) => node switch
    {
        LiteralExpression or SymbolExpression or NamedConstantExpression => true,
        UnaryExpression { Operator: "-" or "+" } u => EverywhereContinuous(u.Operand),
        BinaryExpression { Operator: "+" or "-" or "*" } bin => EverywhereContinuous(bin.Left) && EverywhereContinuous(bin.Right),
        BinaryExpression { Operator: "^" } pow when pow.Right is LiteralExpression && Ex.TryRational(pow.Right, out var p) && p.Denominator.IsOne && p.Numerator.Sign >= 0
            => EverywhereContinuous(pow.Left),
        BinaryExpression { Operator: "^" } pow when Ex.IsEulerConstant(pow.Left, "") => EverywhereContinuous(pow.Right),
        FunctionExpression call when ContinuousFunctions.Contains(call.Name) => call.Arguments.All(EverywhereContinuous),
        _ => false,
    };

    private static string G(double value) => double.IsPositiveInfinity(value) ? "∞" : double.IsNegativeInfinity(value) ? "−∞" : value.ToString("G10", CultureInfo.InvariantCulture);

    private static string G3(double value) => value.ToString("G3", CultureInfo.InvariantCulture);
}
