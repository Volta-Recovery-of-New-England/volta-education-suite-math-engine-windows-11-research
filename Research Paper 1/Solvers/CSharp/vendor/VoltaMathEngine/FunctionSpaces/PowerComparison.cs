using System.Globalization;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.FunctionSpaces;

/// <summary>How the integral of a non-negative function behaves near one end of a piece.</summary>
internal enum TailVerdict { Converges, Diverges, Undecided }

/// <summary>
/// The comparison test against a power for a non-negative integrand F near one end of a smooth piece, used when the integral has no closed form.
/// With t the distance to a finite end, or |x| at an infinite end, write log F as a sum of terms. Terms with a global upper bound only make F
/// smaller, so if the rest R satisfies R/log t → A, then F ≤ C·t^(A−δ) near a finite end for every δ > 0, and the integral converges there when
/// A > −1. In the same way, dropping the terms with a global lower bound gives F ≥ c·t^(A+δ), and the integral diverges when A &lt; −1. At an
/// infinite end the inequalities are reversed. The threshold A = −1, a limit that is not found, and an unbounded oscillating term all leave the
/// end undecided. The global bounds come from <see cref="Range"/>, the limits from the calculus limit evaluator.
/// </summary>
internal static class PowerComparison
{
    /// <summary>The verdict for F ≥ 0 at the lower or upper end of a piece (a null end is infinite), with a note saying why.</summary>
    internal static (TailVerdict Verdict, string Note) AtEnd(ExpressionNode body, string x, SmoothPiece piece, bool lowerEnd)
    {
        var end = Named(lowerEnd ? piece.Lower : piece.Upper, x);
        var where = end is null ? (lowerEnd ? "-∞" : "∞") : Ui.ReadableMathFormatter.Format(end);
        var t = end is null ? (lowerEnd ? Ex.Neg(Ex.Sym(x)) : Ex.Sym(x)) : lowerEnd ? Ex.Sub(Ex.Sym(x), end) : Ex.Sub(end, Ex.Sym(x));
        var logT = Ex.Fn("log", t);
        var terms = LogTerms(body, x, piece)?.SelectMany(Summands).ToList();
        if (terms is null) return (TailVerdict.Undecided, $"log F could not be split into terms near {x} = {where}.");
        var ranges = terms.Select(Range).ToList();

        // Upper bound on F: keep only the terms with no global upper bound.
        var upper = Exponent(terms.Where((_, i) => double.IsPositiveInfinity(ranges[i].Hi)), logT, x, end, lowerEnd);
        // Lower bound on F: keep only the terms with no global lower bound.
        var lower = Exponent(terms.Where((_, i) => double.IsNegativeInfinity(ranges[i].Lo)), logT, x, end, lowerEnd);
        var finite = end is not null;
        string Rate(double a) => double.IsInfinity(a) ? (a > 0 ? "∞" : "-∞") : a.ToString("G6", CultureInfo.InvariantCulture);
        if (upper is { } up && (finite ? up > -1 : up < -1))
            return (TailVerdict.Converges,
                $"Near {x} = {where} the integrand is bounded by a constant times t^a for every a {(finite ? "below" : "above")} {Rate(up)}, where t is the distance to the end{(finite ? "" : " point")}, so its integral converges there by comparison with a power.");
        if (lower is { } low && (finite ? low < -1 : low > -1))
            return (TailVerdict.Diverges,
                $"Near {x} = {where} the integrand is at least a positive constant times t^a for every a {(finite ? "above" : "below")} {Rate(low)}, so its integral diverges there by comparison with a power.");

        // A second pass, term by term: each term's own exact limit against log t is found, and the exponents are added as exact rationals.
        // Polynomial terms are added together first, so that growth cancelling between them is seen. A term whose limit is not found may be
        // left out of an upper bound only when it is bounded above near the end, and out of a lower bound only when it is bounded below there.
        var refined = LogTerms(body, x, piece, expandHyperbolic: true)?.SelectMany(Summands).ToList();
        if (refined is not null)
        {
            var rates = refined.Select(term => TermRate(term, x, end, lowerEnd, logT, piece)).ToList();
            var polynomial = rates.Aggregate(RPoly.Zero, (sum, rate) => rate.Polynomial is { } q ? sum.Add(q) : sum);
            var polynomialRate = end is null ? PolynomialRate(polynomial, lowerEnd) : new ExactRate(0, Rational.Zero);
            var others = rates.Where(rate => rate.Polynomial is null).ToList();
            var unknown = others.Count(rate => rate.Exponent is null);
            if (Sum(others.Where(rate => rate.Exponent is not null || !rate.Above), polynomialRate) is { } upperRate && (finite ? upperRate.Exceeds(-1) : upperRate.Below(-1)))
                return (TailVerdict.Converges, unknown == 0
                    ? $"Near {x} = {where} log F / log t tends to {upperRate}, where t is the distance to the end{(finite ? "" : " point")}, so the integrand is bounded by a constant times t^a for every a {(finite ? "below" : "above")} that limit and its integral converges there by comparison with a power."
                    : $"Near {x} = {where} the integrand is bounded by a constant times t^a for every a {(finite ? "below" : "above")} {upperRate}, where t is the distance to the end{(finite ? "" : " point")}, once the terms of log F that are bounded above there are left out, so its integral converges there by comparison with a power.");
            // An upper bound alone suffices for convergence: a term whose limit is not found but whose size is at most C·|x|^d·e^(P(x)) at an
            // infinite end is replaced by P(x) + d·log t, and the polynomial parts are added to the exact ones before the rate is read.
            if (end is null && others.Any(rate => rate.Exponent is null && !rate.Above && rate.UpperPolynomial is not null))
            {
                var bounded = others.Aggregate(polynomial, (sum, rate) => rate.Exponent is null && !rate.Above && rate.UpperPolynomial is { } q ? sum.Add(q) : sum);
                var bounds = others.Select(rate => rate.Exponent is null && !rate.Above && rate.UpperPower is { } d ? rate with { Exponent = new ExactRate(0, d) } : rate);
                if (Sum(bounds.Where(rate => rate.Exponent is not null || !rate.Above), PolynomialRate(bounded, lowerEnd)) is { } boundRate && boundRate.Below(-1))
                    return (TailVerdict.Converges,
                        $"Near {x} = {where} the integrand is bounded by a constant times t^a for every a above {boundRate}, where t is the distance to the end point, once each term of log F whose limit was not found is replaced by an upper bound on its size, so its integral converges there by comparison with a power.");
            }
            if (Sum(others.Where(rate => rate.Exponent is not null || !rate.Below), polynomialRate) is { } lowerRate)
            {
                if (finite ? lowerRate.Below(-1) : lowerRate.Exceeds(-1))
                    return (TailVerdict.Diverges, unknown == 0
                        ? $"Near {x} = {where} log F / log t tends to {lowerRate}, so the integrand is at least a positive constant times t^a for every a {(finite ? "above" : "below")} that limit and its integral diverges there by comparison with a power."
                        : $"Near {x} = {where} the integrand is at least a positive constant times t^a for every a {(finite ? "above" : "below")} {lowerRate}, once the terms of log F that are bounded below there are left out, so its integral diverges there by comparison with a power.");
                // At the threshold itself: when every term is its exponent times log t plus a part bounded near the end, F is at least a
                // positive constant over t, and the integral of 1/t diverges at 0 and at ∞.
                if (unknown == 0 && lowerRate is { Infinite: 0 } && lowerRate.Value == -Rational.One && others.All(rate => rate.Tame) && polynomialRate.Infinite == 0)
                    return (TailVerdict.Diverges,
                        $"Near {x} = {where} log F is −log t plus a part that stays bounded, where t is the distance to the end{(finite ? "" : " point")}, so the integrand is at least a positive constant over t and its integral diverges there.");
                // Bertrand's test: when each term is its exponent times log t plus a multiple of log |log t| plus a bounded part, F is within
                // constant factors of |log t|^β / t, and with s = log t the integral is that of |s|^β, which converges exactly when β < −1.
                // A term that is o(log |log t|), such as log log |log t|, multiplies F by a factor between |log t|^(−δ) and |log t|^δ for every
                // δ > 0, so it changes nothing when β ≠ −1. At β = −1, when each such term is γ₁·ℓ₃ + γ₂·ℓ₄ + … + γ_m·ℓ_(m+2) plus a bounded
                // part, with ℓ₁ = |log t| and each ℓ_(j+1) = log ℓ_j, F is within constant factors of ℓ₁^(−1)·ℓ₂^(γ₁)·…·ℓ_(m+1)^(γ_m) / t. With
                // u = ℓ_j the integral of ℓ_j^γ / (t·ℓ₁·…·ℓ_(j−1)) is that of u^γ, so at the first level where the exponent is not −1 the
                // integral converges exactly when that exponent is below −1, the deeper factors lying between ℓ_j^(−δ) and ℓ_j^δ for every
                // δ > 0; when every exponent is −1 the integral is ℓ_(m+2), which diverges. Otherwise β = −1 is left undecided.
                if (unknown == 0 && lowerRate is { Infinite: 0 } && lowerRate.Value == -Rational.One && polynomialRate.Infinite == 0
                    && others.All(rate => rate.Tame || rate.LogLog is not null || rate.SubLogLog))
                {
                    var beta = others.Aggregate(Rational.Zero, (sum, rate) => rate.LogLog is { } c ? sum + c : sum);
                    if (others.Any(rate => rate.SubLogLog))
                    {
                        if (beta != -Rational.One)
                            return (beta < -Rational.One ? TailVerdict.Converges : TailVerdict.Diverges,
                                $"Near {x} = {where} the integrand is |log t|^({beta}) / t times a factor whose logarithm is small against log |log t|, so it lies between |log t|^({beta} − δ) / t and |log t|^({beta} + δ) / t for every δ > 0, where t is the distance to the end{(finite ? "" : " point")}, and since {beta} {(beta < -Rational.One ? "< −1 its integral converges" : "> −1 its integral diverges")} there by Bertrand's test.");
                        if (DeepSum(others.Where(rate => rate.SubLogLog).Select(rate => rate.Deep)) is { Length: > 0 } gammas)
                        {
                            var level = Array.FindIndex(gammas, gamma => gamma != -Rational.One);
                            var shown = level < 0 ? gammas.Length : level + 1;
                            var factor = string.Concat(Enumerable.Range(0, shown).Select(j => $"·({string.Concat(Enumerable.Repeat("log ", j + 1))}|log t|)^({gammas[j]})"));
                            var further = shown == 1 ? "a level" : $"{shown} levels";
                            if (level < 0)
                                return (TailVerdict.Diverges, $"Near {x} = {where} the integrand is within constant factors of |log t|^(−1){factor} / t, where t is the distance to the end{(finite ? "" : " point")}, and with every one of those exponents −1 its integral diverges there by Bertrand's test taken {further} further.");
                            var gamma = gammas[level];
                            return gamma < -Rational.One
                                ? (TailVerdict.Converges, $"Near {x} = {where} the integrand is within constant factors of |log t|^(−1){factor} / t, where t is the distance to the end{(finite ? "" : " point")}, and since {gamma} < −1 its integral converges there by Bertrand's test taken {further} further.")
                                : (TailVerdict.Diverges, $"Near {x} = {where} the integrand is within constant factors of |log t|^(−1){factor} / t, where t is the distance to the end{(finite ? "" : " point")}, and since {gamma} ≥ −1 its integral diverges there by Bertrand's test taken {further} further.");
                        }
                    }
                    else return beta < -Rational.One
                        ? (TailVerdict.Converges, $"Near {x} = {where} the integrand is within constant factors of |log t|^({beta}) / t, where t is the distance to the end{(finite ? "" : " point")}, and since {beta} < −1 its integral converges there by Bertrand's test.")
                        : (TailVerdict.Diverges, $"Near {x} = {where} the integrand is within constant factors of |log t|^({beta}) / t, where t is the distance to the end{(finite ? "" : " point")}, and since {beta} ≥ −1 its integral diverges there by Bertrand's test.");
                }
            }
        }
        return (TailVerdict.Undecided, $"The comparison with a power near {x} = {where} was not decided.");
    }

    /// <summary>
    /// An end point with the symbols e and π read as the constants, as the solver may write a root such as e^1 with e as a plain symbol, which
    /// the limit evaluator would otherwise treat as an unknown.
    /// </summary>
    private static ExpressionNode? Named(ExpressionNode? end, string x) => end is null ? null : SymbolicTraversal.Replace(end, node => node switch
    {
        SymbolExpression { Name: "e" } when x != "e" => Ex.E,
        SymbolExpression { Name: "pi" or "π" } when x != "pi" && x != "π" => Ex.Pi,
        _ => null,
    });

    /// <summary>An exponent that is a rational number or ±∞, compared with a threshold exactly.</summary>
    private readonly record struct ExactRate(int Infinite, Rational Value)
    {
        public bool Exceeds(int threshold) => Infinite > 0 || Infinite == 0 && Value > new Rational(threshold, 1);
        public bool Below(int threshold) => Infinite < 0 || Infinite == 0 && Value < new Rational(threshold, 1);
        public override string ToString() => Infinite > 0 ? "∞" : Infinite < 0 ? "-∞" : Value.ToString();
    }

    /// <summary>
    /// One term of log F near an end: its exact exponent against log t when found; whether it is bounded above or below there; whether it is
    /// its exponent times log t plus a part bounded near the end; for a polynomial term, the polynomial itself, whose exponent is read only
    /// after all the polynomial terms are added; and, for a term that is not tame but is its exponent times log t plus c·log |log t| plus a
    /// bounded part, the coefficient c. SubLogLog marks a term that is its exponent times log t plus a part small against log |log t|; Deep,
    /// when set on such a term, holds the coefficients γ₁, …, γ_m when that part is γ₁·ℓ₃ + … + γ_m·ℓ_(m+2) plus a bounded part, with
    /// ℓ₁ = |log t| and each ℓ_(j+1) = log ℓ_j.
    /// </summary>
    /// For a term whose exponent is not found, at an infinite end, UpperPolynomial and UpperPower may give an upper bound P(x) + d·log |x| + C.
    private readonly record struct TermRateResult(ExactRate? Exponent, bool Above, bool Below, bool Tame, RPoly? Polynomial = null, Rational? LogLog = null,
        RPoly? UpperPolynomial = null, Rational? UpperPower = null, bool SubLogLog = false, Rational[]? Deep = null);

    /// <summary>The rate of a polynomial term p(x) against log |x| at an infinite end: ±∞ by the sign p takes there, or 0 for a constant.</summary>
    private static ExactRate PolynomialRate(RPoly polynomial, bool lowerEnd) => polynomial.Degree >= 1
        ? new ExactRate(polynomial.Lead > Rational.Zero == (polynomial.Degree % 2 == 0 || !lowerEnd) ? 1 : -1, Rational.Zero)
        : new ExactRate(0, Rational.Zero);

    /// <summary>
    /// An upper bound on |u| as x tends to an infinite end, read from the form of u: for every ε > 0, |u| ≤ C_ε·|x|^(d+ε)·e^(P(x)) there. e^(Q)
    /// for a polynomial Q gives e^(Q), a polynomial of degree n gives |x|^n, products add the bounds, constant quotients and abs keep them, a
    /// positive rational power scales them, a sum keeps the bound of whichever side dominates at the end, cosh q and sinh q for a polynomial q
    /// give e^(|q|), a quotient a/b subtracts a lower bound on |b| (<see cref="LowerBound"/>) from the bound on a, and log |v|, when v has both
    /// bounds, gives |x|^m with m the larger degree of their two polynomials, since |log |v|| is at most a constant plus a multiple of log |x|
    /// plus |P| on both sides, and log |x| ≤ C_ε·|x|^ε. Any other part bounded for every x gives a constant. Null when no bound is read. Every
    /// use compares the bound with the threshold strictly, so the ε never matters.
    /// </summary>
    private static (RPoly P, Rational D)? GrowthBound(ExpressionNode u, string x, bool lowerEnd, int depth = 0)
    {
        if (depth > 32) return null;
        if (u is FunctionExpression { Name: "exp", Arguments.Length: 1 } e && RPoly.TryParse(e.Arguments[0], x, out var q)) return (q, Rational.Zero);
        if (RPoly.TryParse(u, x, out var p)) return (RPoly.Zero, new Rational(p.IsZero ? 0 : p.Degree, 1));
        // The structure is read first, so that a factor such as e^(−x²) keeps its decay even inside a product that is bounded overall.
        switch (u)
        {
            case UnaryExpression { Operator: "-" } n:
                return GrowthBound(n.Operand, x, lowerEnd, depth + 1);
            case FunctionExpression { Name: "abs", Arguments.Length: 1 } a:
                return GrowthBound(a.Arguments[0], x, lowerEnd, depth + 1);
            case FunctionExpression { Name: "sqrt", Arguments.Length: 1 } r when GrowthBound(r.Arguments[0], x, lowerEnd, depth + 1) is { } inner:
                return (inner.P.Scale(new Rational(1, 2)), inner.D * new Rational(1, 2));
            case BinaryExpression { Operator: "^" } w when Ex.TryRational(w.Right, out var power) && power > Rational.Zero && GrowthBound(w.Left, x, lowerEnd, depth + 1) is { } inner:
                return (inner.P.Scale(power), inner.D * power);
            case BinaryExpression { Operator: "/" } d when NumericalOperations.TryConstant(d.Right, out var c) && c != 0 && double.IsFinite(c):
                return GrowthBound(d.Left, x, lowerEnd, depth + 1);
            case BinaryExpression { Operator: "/" } d when GrowthBound(d.Left, x, lowerEnd, depth + 1) is { } top && LowerBound(d.Right, x, lowerEnd, depth + 1) is { } bottom:
                return (top.P.Sub(bottom.P), top.D - bottom.D);
            case BinaryExpression { Operator: "*" } m when GrowthBound(m.Left, x, lowerEnd, depth + 1) is { } left && GrowthBound(m.Right, x, lowerEnd, depth + 1) is { } right:
                return (left.P.Add(right.P), left.D + right.D);
            case FunctionExpression { Name: "cosh" or "sinh", Arguments.Length: 1 } h when RPoly.TryParse(h.Arguments[0], x, out var hq) && hq.Degree >= 1:
                return (Toward(hq, lowerEnd), Rational.Zero);
            case FunctionExpression { Name: "log" or "ln", Arguments.Length: 1 } l:
            {
                var v = l.Arguments[0] is FunctionExpression { Name: "abs", Arguments.Length: 1 } inner ? inner.Arguments[0] : l.Arguments[0];
                if (GrowthBound(v, x, lowerEnd, depth + 1) is { } above && LowerBound(v, x, lowerEnd, depth + 1) is { } below)
                    return (RPoly.Zero, new Rational(Math.Max(above.P.IsZero ? 0 : above.P.Degree, below.P.IsZero ? 0 : below.P.Degree), 1));
                break;
            }
            case BinaryExpression { Operator: "+" or "-" } s when GrowthBound(s.Left, x, lowerEnd, depth + 1) is { } left && GrowthBound(s.Right, x, lowerEnd, depth + 1) is { } right:
            {
                // |a ± b| ≤ 2·max(|a|, |b|). The larger bound at the end is the one whose P grows faster there; when the two P differ by a
                // constant, the larger P is kept with the larger power of |x|.
                var gap = left.P.Sub(right.P);
                var larger = left.D > right.D ? left.D : right.D;
                if (gap.Degree <= 0) return (gap.IsZero || gap.Lead > Rational.Zero ? left.P : right.P, larger);
                var leftWins = gap.Lead > Rational.Zero == (gap.Degree % 2 == 0 || !lowerEnd);
                return leftWins ? left : right;
            }
        }
        var (lo, hi) = Range(u, tight: true);
        return double.IsFinite(lo) && double.IsFinite(hi) ? (RPoly.Zero, Rational.Zero) : null;
    }

    /// <summary>
    /// A lower bound on |u| as x tends to an infinite end, in the same form: for every ε > 0, |u| ≥ c_ε·|x|^(d−ε)·e^(P(x)) there, with c_ε > 0.
    /// A nonzero constant or polynomial of degree n gives |x|^n, e^(Q) gives e^(Q), cosh q and sinh q for a polynomial q of degree at least 1
    /// give e^(|q|)/4, products add the bounds, abs and negation keep them, a positive rational power scales them, and a quotient a/b subtracts
    /// the upper bound on |b| (<see cref="GrowthBound"/>). A sum a ± b keeps the lower bound of a when the upper bound of b is strictly smaller
    /// at the end, its polynomial falling behind, or differing by a constant with a smaller power of |x|, since then |b/a| → 0 and
    /// |a ± b| ≥ |a|/2 there. log |v| with |v| ≥ c·|x|^d·e^(P) is at least a constant times |x|^n when P has degree n ≥ 1 and tends to ∞, and
    /// at least a positive constant when P is constant and d > 0. Null for anything else, including a sum whose parts may cancel.
    /// </summary>
    private static (RPoly P, Rational D)? LowerBound(ExpressionNode u, string x, bool lowerEnd, int depth)
    {
        if (depth > 32) return null;
        if (u is FunctionExpression { Name: "exp", Arguments.Length: 1 } e && RPoly.TryParse(e.Arguments[0], x, out var q)) return (q, Rational.Zero);
        if (RPoly.TryParse(u, x, out var p)) return p.IsZero ? null : (RPoly.Zero, new Rational(p.Degree, 1));
        return u switch
        {
            UnaryExpression { Operator: "-" } n => LowerBound(n.Operand, x, lowerEnd, depth + 1),
            FunctionExpression { Name: "abs", Arguments.Length: 1 } a => LowerBound(a.Arguments[0], x, lowerEnd, depth + 1),
            FunctionExpression { Name: "sqrt", Arguments.Length: 1 } r when LowerBound(r.Arguments[0], x, lowerEnd, depth + 1) is { } inner
                => (inner.P.Scale(new Rational(1, 2)), inner.D * new Rational(1, 2)),
            BinaryExpression { Operator: "^" } w when Ex.TryRational(w.Right, out var power) && power > Rational.Zero && LowerBound(w.Left, x, lowerEnd, depth + 1) is { } inner
                => (inner.P.Scale(power), inner.D * power),
            BinaryExpression { Operator: "*" } m when LowerBound(m.Left, x, lowerEnd, depth + 1) is { } left && LowerBound(m.Right, x, lowerEnd, depth + 1) is { } right
                => (left.P.Add(right.P), left.D + right.D),
            BinaryExpression { Operator: "/" } d when LowerBound(d.Left, x, lowerEnd, depth + 1) is { } top && GrowthBound(d.Right, x, lowerEnd, depth + 1) is { } bottom
                => (top.P.Sub(bottom.P), top.D - bottom.D),
            FunctionExpression { Name: "cosh" or "sinh", Arguments.Length: 1 } h when RPoly.TryParse(h.Arguments[0], x, out var r) && r.Degree >= 1
                => (Toward(r, lowerEnd), Rational.Zero),
            BinaryExpression { Operator: "+" or "-" } s => Dominant(s.Left, s.Right, x, lowerEnd, depth) ?? Dominant(s.Right, s.Left, x, lowerEnd, depth),
            FunctionExpression { Name: "log" or "ln", Arguments.Length: 1 } l
                when LowerBound(l.Arguments[0] is FunctionExpression { Name: "abs", Arguments.Length: 1 } inner ? inner.Arguments[0] : l.Arguments[0], x, lowerEnd, depth + 1) is { } v
                => !v.P.IsZero && v.P.Degree >= 1 ? (PolynomialRate(v.P, lowerEnd).Infinite > 0 ? (RPoly.Zero, new Rational(v.P.Degree, 1)) : null)
                    : v.D > Rational.Zero ? (RPoly.Zero, Rational.Zero) : null,
            _ when NumericalOperations.TryConstant(u, out var c) && double.IsFinite(c) && c != 0 => (RPoly.Zero, Rational.Zero),
            _ => null,
        };
    }

    /// <summary>The lower bound of a, when a strictly outgrows b at the end, so that |a ± b| ≥ |a|/2 there; null otherwise.</summary>
    private static (RPoly P, Rational D)? Dominant(ExpressionNode a, ExpressionNode b, string x, bool lowerEnd, int depth)
    {
        if (LowerBound(a, x, lowerEnd, depth + 1) is not { } low || GrowthBound(b, x, lowerEnd, depth + 1) is not { } high) return null;
        var gap = low.P.Sub(high.P);
        var ahead = !gap.IsZero && gap.Degree >= 1 ? PolynomialRate(gap, lowerEnd).Infinite > 0 : low.D > high.D;
        return ahead ? low : null;
    }

    /// <summary>|q| near an infinite end for a polynomial q of degree at least 1: q itself where q tends to ∞ there, −q where it tends to −∞.</summary>
    private static RPoly Toward(RPoly q, bool lowerEnd) => PolynomialRate(q, lowerEnd).Infinite > 0 ? q : q.Scale(-Rational.One);

    /// <summary>The sum of the exponents of the kept terms and the polynomial part, or null when one has no exponent or +∞ meets −∞.</summary>
    private static ExactRate? Sum(IEnumerable<TermRateResult> kept, ExactRate polynomial)
    {
        var total = polynomial.Value;
        bool up = polynomial.Infinite > 0, down = polynomial.Infinite < 0;
        foreach (var rate in kept)
        {
            if (rate.Exponent is not { } e) return null;
            if (e.Infinite > 0) up = true; else if (e.Infinite < 0) down = true; else total += e.Value;
        }
        if (up && down) return null;
        return up ? new ExactRate(1, Rational.Zero) : down ? new ExactRate(-1, Rational.Zero) : new ExactRate(0, total);
    }

    /// <summary>
    /// The exact limit of term / log t at the end, with a rational factor taken out first. At an infinite end |p| for a polynomial p is ±p by
    /// the sign of its leading term there. A polynomial term is returned as a polynomial. log |p| has the degree of p as its exponent at an
    /// infinite end and the multiplicity of the root at a rational finite end; at any other finite end it is bounded above, since p stays
    /// bounded there. Other terms go to the limit evaluator, and are bounded above or below when their global range is.
    /// </summary>
    private static TermRateResult TermRate(ExpressionNode term, string x, ExpressionNode? end, bool lowerEnd, ExpressionNode logT, SmoothPiece piece, int depth = 0)
    {
        // Bounds are needed only near the end, so at a finite end the variable is kept within distance 1 of it inside the piece.
        var near = end is null ? (piece.Lo, piece.Hi) : lowerEnd ? (piece.Lo, Math.Min(piece.Hi, piece.Lo + 1)) : (Math.Max(piece.Lo, piece.Hi - 1), piece.Hi);
        var (lo, hi) = Range(term, tight: true, (x, near.Item1, near.Item2));
        var above = !double.IsNaN(hi) && !double.IsPositiveInfinity(hi);
        var below = !double.IsNaN(lo) && !double.IsNegativeInfinity(lo);
        var k = Rational.One;
        var rest = term;
        while (true)
        {
            if (rest is UnaryExpression { Operator: "-" } minus) { k = -k; rest = minus.Operand; }
            else if (rest is BinaryExpression { Operator: "*" } m && Ex.TryRational(m.Left, out var c)) { k *= c; rest = m.Right; }
            else if (rest is BinaryExpression { Operator: "*" } n && Ex.TryRational(n.Right, out var d)) { k *= d; rest = n.Left; }
            else if (rest is BinaryExpression { Operator: "/" } q && Ex.TryRational(q.Right, out var e) && !e.Numerator.IsZero) { k /= e; rest = q.Left; }
            else break;
        }
        var zero = new ExactRate(0, Rational.Zero);
        if (k.Numerator.IsZero || !Ex.Mentions(rest, x)) return new(zero, true, true, true);
        // A term bounded above and below for every x, such as log(2 + sin(1/x)), is a bounded part near any end.
        if (above && below) return new(zero, true, true, true);
        ExactRate Scaled(ExactRate rate) => rate.Infinite != 0 ? new ExactRate(k > Rational.Zero ? rate.Infinite : -rate.Infinite, Rational.Zero) : new ExactRate(0, k * rate.Value);
        if (end is null)
        {
            var sign = lowerEnd ? -1 : 1;
            rest = SymbolicTraversal.Replace(rest, node => node is FunctionExpression { Name: "abs", Arguments.Length: 1 } abs && RPoly.TryParse(abs.Arguments[0], x, out var p) && !p.IsZero
                ? (p.Lead > Rational.Zero == (p.Degree % 2 == 0 || sign > 0) ? abs.Arguments[0] : Ex.Neg(abs.Arguments[0]))
                : null);
        }
        if (RPoly.TryParse(rest, x, out var polynomial)) return new(null, true, true, true, polynomial.Scale(k));
        var logArgument = rest is FunctionExpression { Name: "log" or "ln", Arguments.Length: 1 } log
            ? log.Arguments[0] is FunctionExpression { Name: "abs", Arguments.Length: 1 } inner ? inner.Arguments[0] : log.Arguments[0]
            : null;
        // log cosh u = |u| + log(1 + e^(−2|u|)) − log 2 and log |sinh u| = |u| + log(1 − e^(−2|u|)) − log 2, so for a polynomial u of degree at
        // least 1 at an infinite end, where |u| is ±u and tends to ∞, each is a polynomial plus a bounded part; sech and csch are their negatives.
        if (end is null && logArgument is FunctionExpression { Name: "cosh" or "sinh" or "sech" or "csch", Arguments.Length: 1 } hyperbolic
            && RPoly.TryParse(hyperbolic.Arguments[0], x, out var u) && u.Degree >= 1)
        {
            var positive = u.Lead > Rational.Zero == (u.Degree % 2 == 0 || !lowerEnd);
            var reciprocal = hyperbolic.Name is "sech" or "csch";
            return new(null, true, true, true, (positive != reciprocal ? u : u.Neg()).Scale(k));
        }
        // A term whose exponent is not found at an infinite end still carries an upper bound when its size can be bounded: k·log |u| with
        // k > 0 from an upper bound on |u|, and with k < 0 from a lower bound, since |u| ≥ c·|x|^(d−ε)·e^(P) gives k·log |u| ≤ k·P + k·(d−ε)·log |x| + C.
        TermRateResult Unknown() => end is null && logArgument is not null
            && (k > Rational.Zero ? GrowthBound(logArgument, x, lowerEnd) : LowerBound(logArgument, x, lowerEnd, 0)) is { } bound
            ? new(null, above, below, false, UpperPolynomial: bound.P.Scale(k), UpperPower: k * bound.D)
            : new(null, above, below, false);
        if (logArgument is not null && RPoly.TryParse(logArgument, x, out var inside) && !inside.IsZero)
        {
            if (end is null) return new(Scaled(new ExactRate(0, new Rational(inside.Degree, 1))), above, below, true);
            if (Ex.TryRational(end, out var at))
            {
                var multiplicity = 0;
                for (var p = inside; p.Evaluate(at) == Rational.Zero; p = p.Derivative()) multiplicity++;
                return new(Scaled(new ExactRate(0, new Rational(multiplicity, 1))), above, below, true);
            }
            // A polynomial is bounded near a finite end, so log |p| is bounded above there and −log |p| below.
            above |= k > Rational.Zero;
            below |= k < Rational.Zero;
        }
        else if (logArgument is not null && depth < 4 && LogOfKnownSize(logArgument, x, end, lowerEnd, logT, piece, depth) is { } nested)
            return nested.Polynomial is { } leading
                ? new(null, above, below, true, leading.Scale(k))
                : new(Scaled(nested.Exponent), above, below, nested.Tame, LogLog: nested.LogLog is { } c ? k * c : null, SubLogLog: nested.SubLogLog,
                    Deep: nested.Deep?.Select(g => k * g).ToArray());
        var ratio = Ex.Div(rest, logT);
        var request = end is null ? LimitRequest.AtInfinity(ratio, x, lowerEnd ? -1 : 1) : LimitRequest.At(ratio, x, end, lowerEnd ? LimitDirection.FromRight : LimitDirection.FromLeft);
        LimitResult limit;
        try { limit = CalculusLimits.Evaluate(request); }
        catch (Exception e) when (e is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException) { return Unknown(); }
        if (!limit.IsExact) return Unknown();
        ExactRate? found = limit.Outcome switch
        {
            LimitOutcome.PositiveInfinity => new ExactRate(1, Rational.Zero),
            LimitOutcome.NegativeInfinity => new ExactRate(-1, Rational.Zero),
            LimitOutcome.Finite when limit.Value is { } v && Ex.TryRational(v, out var r) => new ExactRate(0, r),
            _ => null,
        };
        return found is { } f ? new(Scaled(f), above, below, false) : Unknown();
    }

    /// <summary>
    /// The exponent of log |h| against log t at the end, read from how h itself behaves there, for an h that the limit evaluator cannot take the
    /// logarithm of. When h tends to a finite limit other than 0, log |h| is bounded, so its exponent is 0 and it is tame. When |h| tends to ∞
    /// and h / log t has a finite exact limit (found the same way, one level down), |h| is at most a constant times |log t|, so log |h| lies
    /// between a constant and log |log t| plus a constant, and its exponent is exactly 0; when that limit is not 0, log |h| is log |log t| plus a
    /// bounded part, so its log |log t| coefficient is 1. When h tends to 0 and h / t^m (h·t^m at an infinite
    /// end) has a finite limit other than 0 for some m from 1 to 4, log |h| is ±m·log t plus a bounded part; at a finite end c where h(c) is
    /// exactly 0 and h′(c) is clearly not 0, the same holds with m = 1. A limit is read as not 0 only when it is clearly apart from 0 in double
    /// arithmetic, so that a value that is exactly 0 but rounds to a tiny number is never taken for a bounded logarithm. At an infinite end, when
    /// h is a polynomial q of degree n ≥ 1 plus a bounded part, log |h| is n·log |x| plus a bounded part. When h is the logarithm of 1 plus a
    /// vanishing part, it has that part's size, as <see cref="LogNearOne"/> says. When none of these applies and h is a
    /// sum, its leading summand is used, as <see cref="Leading"/> says. Polynomial, when set, means log |h| is that polynomial plus a bounded
    /// part. SubLogLog means log |h| is small against log |log t|, as when h tends to ∞ like log |log t|, and Deep holds its coefficients
    /// against log log |log t| and the iterated logarithms beyond it when the rest is bounded. Null otherwise.
    /// </summary>
    private static SummandRate? LogOfKnownSize(ExpressionNode h, string x, ExpressionNode? end, bool lowerEnd, ExpressionNode logT,
        SmoothPiece piece, int depth)
    {
        LimitResult? Exact(ExpressionNode expression)
        {
            var request = end is null ? LimitRequest.AtInfinity(expression, x, lowerEnd ? -1 : 1) : LimitRequest.At(expression, x, end, lowerEnd ? LimitDirection.FromRight : LimitDirection.FromLeft);
            try { return CalculusLimits.Evaluate(request) is { IsExact: true } limit ? limit : null; }
            catch (Exception e) when (e is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException) { return null; }
        }
        static bool ClearlyNonZero(double c) => double.IsFinite(c) && Math.Abs(c) > 1e-9;
        static bool FiniteNonZero(LimitResult? limit) =>
            limit is { Outcome: LimitOutcome.Finite, Value: { } v } && NumericalOperations.TryConstant(v, out var c) && ClearlyNonZero(c);
        var zero = new ExactRate(0, Rational.Zero);
        var limitOfH = Exact(h);
        if (FiniteNonZero(limitOfH)) return new(zero, true, null, null, false);
        if (limitOfH is { Outcome: LimitOutcome.PositiveInfinity or LimitOutcome.NegativeInfinity })
        {
            var inner = TermRate(h, x, end, lowerEnd, logT, piece, depth + 1);
            if (inner.Exponent is { Infinite: 0 } e)
            {
                if (!e.Value.Numerator.IsZero) return new(zero, false, Rational.One, null, false);
                // h tends to ∞ and is c·log |log t| plus a bounded part with c ≠ 0: then log |h| is log log |log t| plus a bounded part.
                if (inner.LogLog is not null) return new(zero, false, null, null, true, [Rational.One]);
                // h tends to ∞ and is itself small against log |log t|: then 0 ≤ log |h| ≤ log log |log t| + C near the end, which is small
                // against log |log t|. When h is γ·ℓ_j plus multiples of deeper iterated logarithms plus a bounded part, γ being its first
                // coefficient that is not 0, h = γ·ℓ_j·(1 + o(1)) and log |h| is ℓ_(j+1) plus a bounded part, one level further down.
                if (inner.SubLogLog && inner.Deep is { } deep && Array.FindIndex(deep, g => !g.Numerator.IsZero) is var first and >= 0)
                    return new(zero, false, null, null, true, [.. Enumerable.Repeat(Rational.Zero, first + 1), Rational.One]);
                return new(zero, false, null, null, inner.SubLogLog);
            }
            // h = q + O(1) with q of degree n ≥ 1 means |h| / |x|^n tends to the absolute value of q's leading coefficient.
            if (end is null && inner.Polynomial is { Degree: >= 1 } q && inner.Tame) return new(new ExactRate(0, new Rational(q.Degree, 1)), true, null, null, false);
        }
        if (limitOfH is { Outcome: LimitOutcome.Finite, Value: { } at } && NumericalOperations.TryConstant(at, out var value) && !ClearlyNonZero(value))
        {
            // Each test below is sound on its own: h / t^m tending to a finite C other than 0 means h = C·t^m·(1 + o(1)) whatever h tends to.
            var t = ((FunctionExpression)logT).Arguments[0];
            for (var m = 1; m <= 4; m++)
            {
                var scaled = end is null ? Ex.Mul(h, Ex.Pow(t, Ex.Int(m))) : Ex.Div(h, Ex.Pow(t, Ex.Int(m)));
                if (FiniteNonZero(Exact(scaled))) return new(new ExactRate(0, new Rational(end is null ? -m : m, 1)), true, null, null, false);
            }
            if (end is not null && ExactForm(LogOfE(Ex.Substitute(h, x, end))) is { } exactly && exactly.Coefficient.Numerator.IsZero
                && new CalculusDifferentiator().Differentiate(h, x).Expression is { } slope
                && NumericalOperations.TryConstant(Ex.Substitute(slope, x, end), out var derivative) && ClearlyNonZero(derivative))
                return new(new ExactRate(0, Rational.One), true, null, null, false);
        }
        if (LogNearOne(h, x, end, lowerEnd, logT, piece, depth) is { } nearOne) return nearOne;
        return Leading(h, x, end, lowerEnd, logT, piece, depth);
    }

    /// <summary>
    /// log |h| for h = log g, or log |g|, where g is rational constants adding to exactly 1 plus a part r that tends to 0 at the end, as its
    /// exponent shows: then log g / r tends to 1, so log |h| = log |r| + o(1) and h has r's size. Null otherwise.
    /// </summary>
    private static SummandRate? LogNearOne(ExpressionNode h, string x, ExpressionNode? end,
        bool lowerEnd, ExpressionNode logT, SmoothPiece piece, int depth)
    {
        if (depth >= 4 || h is not FunctionExpression { Name: "log" or "ln", Arguments.Length: 1 } log) return null;
        var g = log.Arguments[0] is FunctionExpression { Name: "abs", Arguments.Length: 1 } abs ? abs.Arguments[0] : log.Arguments[0];
        var constant = Rational.Zero;
        ExpressionNode? rest = null;
        foreach (var summand in Summands(g))
        {
            if (!Ex.Mentions(summand, x))
            {
                if (!Ex.TryRational(summand, out var c)) return null;
                constant += c;
            }
            else rest = rest is null ? summand : Ex.Add(rest, summand);
        }
        if (rest is null || constant != Rational.One) return null;
        // A single summand is sized from its own log terms, so that a product such as 1/(x·log² x) keeps its log |log t| coefficient.
        var size = Summands(rest).Skip(1).Any()
            ? LogOfKnownSize(rest, x, end, lowerEnd, logT, piece, depth + 1)
            : RateOf(rest, x, end, lowerEnd, logT, piece, depth + 1);
        if (size is null) return null;
        // r tends to 0: its exponent is above 0 at a finite end, where t tends to 0, and below 0 at an infinite one.
        var (exponent, polynomial) = (size.Value.Exponent, size.Value.Polynomial);
        var vanishes = end is null
            ? polynomial is null && (exponent.Infinite < 0 || exponent is { Infinite: 0 } e && e.Value < Rational.Zero)
            : exponent.Infinite > 0 || exponent is { Infinite: 0 } f && f.Value > Rational.Zero;
        return vanishes ? size : null;
    }

    /// <summary>
    /// log |h| for a sum h through its leading summand. Each summand S gets the exact limit of log |S| / log t from its own terms, as in
    /// <see cref="RateOf"/>. When one summand A has an exponent strictly beyond every other's in the direction that dominates at the end
    /// (smaller at a finite end, larger at an infinite one, where ±∞ beyond a finite value counts and two equal infinities do not), every other
    /// summand B has |B / A| → 0: with a and b the exponents, |B| ≤ C·t^(b−δ) and |A| ≥ c·t^(a+δ) near a finite end for every δ > 0. So
    /// log |h| = log |A| + log |1 + Σ B / A| = log |A| + o(1), and log |h| has A's exponent, A's log |log t| coefficient, and A's polynomial
    /// part. Two summands with the same finite exponent are told apart by their log |log t| coefficients when both are known (0 for a tame
    /// summand or one whose remainder is small against log |log t|): log |B| − log |A| is (c_B − c_A)·log |log t| plus a part small against
    /// log |log t|, which tends to −∞ when c_A > c_B, at either kind of end, so x·log |x| leads x at 0. Any other tie, or a summand whose
    /// exponent is not found, gives no decision, since the leading parts may cancel, as in 1/x − 1/sin x at 0.
    /// </summary>
    private static SummandRate? Leading(ExpressionNode h, string x, ExpressionNode? end, bool lowerEnd, ExpressionNode logT,
        SmoothPiece piece, int depth)
    {
        var summands = Summands(h).ToList();
        if (summands.Count < 2 || depth >= 4) return null;
        var rates = new List<SummandRate>();
        foreach (var summand in summands)
        {
            if (RateOf(summand, x, end, lowerEnd, logT, piece, depth) is not { } rate) return null;
            rates.Add(rate);
        }
        // The log |log t| coefficient of a summand whose remainder beyond it is small against log |log t|; null when that is not known.
        static Rational? LogLogOf(SummandRate rate) => rate.LogLog ?? (rate.Tame || rate.SubLogLog ? Rational.Zero : null);
        // Dominates(a, b): a summand of rate a outgrows one of rate b at this end, strictly.
        bool Dominates(SummandRate a, SummandRate b)
        {
            var (first, second) = end is null ? (a.Exponent, b.Exponent) : (b.Exponent, a.Exponent);
            if (first.Infinite > 0) return second.Infinite <= 0;
            if (second.Infinite < 0) return first.Infinite >= 0;
            if (first.Infinite != 0 || second.Infinite != 0) return false;
            if (first.Value != second.Value) return first.Value > second.Value;
            return LogLogOf(a) is { } ca && LogLogOf(b) is { } cb && ca > cb;
        }
        for (var i = 0; i < rates.Count; i++)
        {
            if (!rates.Where((_, j) => j != i).All(other => Dominates(rates[i], other))) continue;
            return rates[i];
        }
        return null;
    }

    /// <summary>
    /// The exact limit of log |S| / log t for one summand S; whether log |S| is that exponent times log t plus a bounded part; its log |log t|
    /// coefficient when it is that plus c·log |log t| plus a bounded part; and, at an infinite end, the polynomial p when log |S| is p plus a
    /// bounded part; whether it is its exponent times log t plus a part small against log |log t|; and, when that part is a combination of
    /// log log |log t| and the iterated logarithms beyond it plus a bounded part, its coefficients.
    /// </summary>
    private readonly record struct SummandRate(ExactRate Exponent, bool Tame, Rational? LogLog, RPoly? Polynomial, bool SubLogLog = false, Rational[]? Deep = null);

    /// <summary>The rate of one summand from its log terms, each found exactly, with the polynomial terms added first; null when one is not found.</summary>
    private static SummandRate? RateOf(ExpressionNode summand, string x, ExpressionNode? end, bool lowerEnd, ExpressionNode logT, SmoothPiece piece, int depth)
    {
        var terms = LogTerms(summand, x, piece, expandHyperbolic: true)?.SelectMany(Summands).ToList();
        if (terms is null) return null;
        var rates = terms.Select(term => TermRate(term, x, end, lowerEnd, logT, piece, depth + 1)).ToList();
        var polynomial = rates.Aggregate(RPoly.Zero, (sum, rate) => rate.Polynomial is { } q ? sum.Add(q) : sum);
        var polynomialRate = end is null ? PolynomialRate(polynomial, lowerEnd) : new ExactRate(0, Rational.Zero);
        var others = rates.Where(rate => rate.Polynomial is null).ToList();
        if (Sum(others, polynomialRate) is not { } exponent) return null;
        var tame = others.All(rate => rate.Tame);
        if (polynomialRate.Infinite != 0)
        {
            // A polynomial that grows at the end outweighs every power of log t, so the summand is that polynomial plus a bounded part only
            // when the other terms are tame and their exponents add to 0.
            var bounded = tame && others.All(rate => rate.Exponent is { Infinite: 0 })
                && others.Aggregate(Rational.Zero, (sum, rate) => sum + rate.Exponent!.Value.Value) == Rational.Zero;
            return new SummandRate(exponent, false, null, bounded ? polynomial : null);
        }
        if (tame) return new SummandRate(exponent, true, null, null);
        if (others.Any(rate => rate.SubLogLog))
        {
            // Small parts add to a small part, but beside a nonzero multiple of log |log t| they are not a bounded part.
            var small = others.All(rate => rate.Tame || rate.LogLog is not null || rate.SubLogLog)
                && others.Aggregate(Rational.Zero, (sum, rate) => rate.LogLog is { } d ? sum + d : sum).Numerator.IsZero;
            // When each small part is a combination of iterated logarithms plus a bounded part, so is their sum.
            var deep = small ? DeepSum(others.Where(rate => rate.SubLogLog).Select(rate => rate.Deep)) : null;
            return new SummandRate(exponent, false, null, null, small, deep);
        }
        if (!others.All(rate => rate.Tame || rate.LogLog is not null)) return new SummandRate(exponent, false, null, null);
        var c = others.Aggregate(Rational.Zero, (sum, rate) => rate.Tame ? sum : sum + rate.LogLog!.Value);
        return c.Numerator.IsZero ? new SummandRate(exponent, true, null, null) : new SummandRate(exponent, false, c, null);
    }

    /// <summary>
    /// A product or quotient with the powers of each base merged into one, b^r·b^s = b^(r+s) wherever both sides are defined, or null when no
    /// two factors share a base.
    /// </summary>
    private static ExpressionNode? Merged(ExpressionNode node)
    {
        var factors = new List<(ExpressionNode Base, Rational Exponent)>();
        void Collect(ExpressionNode part, Rational exponent)
        {
            switch (part)
            {
                case BinaryExpression { Operator: "*" } product:
                    Collect(product.Left, exponent);
                    Collect(product.Right, exponent);
                    break;
                case BinaryExpression { Operator: "/" } quotient:
                    Collect(quotient.Left, exponent);
                    Collect(quotient.Right, -exponent);
                    break;
                case BinaryExpression { Operator: "^" } power when Ex.TryRational(power.Right, out var r):
                    factors.Add((power.Left, exponent * r));
                    break;
                default:
                    factors.Add((part, exponent));
                    break;
            }
        }
        Collect(node, Rational.One);
        var merged = factors.GroupBy(factor => factor.Base.CanonicalForm)
            .Select(same => (same.First().Base, Exponent: same.Aggregate(Rational.Zero, (sum, factor) => sum + factor.Exponent))).ToList();
        if (merged.Count == factors.Count) return null;
        return merged.Where(factor => !factor.Exponent.Numerator.IsZero)
            .Select(factor => factor.Exponent == Rational.One ? factor.Base : Ex.Pow(factor.Base, Ex.Rat(factor.Exponent)))
            .DefaultIfEmpty(Ex.Int(1)).Aggregate(Ex.Mul);
    }

    /// <summary>The coefficients of a sum of combinations of iterated logarithms, level by level, or null when one of them is not known.</summary>
    private static Rational[]? DeepSum(IEnumerable<Rational[]?> parts)
    {
        var sum = new List<Rational>();
        foreach (var part in parts)
        {
            if (part is null) return null;
            for (var j = 0; j < part.Length; j++)
            {
                if (j == sum.Count) sum.Add(Rational.Zero);
                sum[j] += part[j];
            }
        }
        return [.. sum];
    }

    /// <summary>
    /// The same constant with log(e^p), log(exp p) and log e replaced by p, p and 1 from the inside out, so that an end at a tower of powers of e
    /// such as e^(e^e) is undone by the iterated logarithms that put it there.
    /// </summary>
    private static ExpressionNode LogOfE(ExpressionNode node) => node switch
    {
        FunctionExpression { Name: "log" or "ln", Arguments.Length: 1 } log => LogOfE(log.Arguments[0]) switch
        {
            BinaryExpression { Operator: "^", Left: NamedConstantExpression { Name: "e" } } power => power.Right,
            FunctionExpression { Name: "exp", Arguments.Length: 1 } exp => exp.Arguments[0],
            NamedConstantExpression { Name: "e" } => Ex.Int(1),
            var argument => Ex.Fn(log.Name, argument),
        },
        BinaryExpression binary => new BinaryExpression(binary.Operator, LogOfE(binary.Left), LogOfE(binary.Right)),
        UnaryExpression unary => new UnaryExpression(unary.Operator, LogOfE(unary.Operand)),
        FunctionExpression function => Ex.Fn(function.Name, [.. function.Arguments.Select(LogOfE)]),
        _ => node,
    };

    /// <summary>
    /// The exact value of a constant as r·e^q with r and q rational, for constants built from rationals, e and exp of a rational by +, −, ×, ÷,
    /// powers and log, where log(e^q) = q; null for anything else, including a sum of different powers of e.
    /// </summary>
    private static (Rational Coefficient, Rational Exponent)? ExactForm(ExpressionNode node)
    {
        if (Ex.TryRational(node, out var r)) return (r, Rational.Zero);
        switch (node)
        {
            case NamedConstantExpression { Name: "e" }:
                return (Rational.One, Rational.One);
            case UnaryExpression { Operator: "-" } minus:
                return ExactForm(minus.Operand) is { } negated ? (-negated.Coefficient, negated.Exponent) : null;
            case UnaryExpression { Operator: "+" } plus:
                return ExactForm(plus.Operand);
            case BinaryExpression { Operator: "*" or "/" } product when ExactForm(product.Left) is { } a && ExactForm(product.Right) is { } b:
                if (product.Operator == "*") return (a.Coefficient * b.Coefficient, a.Exponent + b.Exponent);
                return b.Coefficient.Numerator.IsZero ? null : (a.Coefficient / b.Coefficient, a.Exponent - b.Exponent);
            case BinaryExpression { Operator: "+" or "-" } sum when ExactForm(sum.Left) is { } a && ExactForm(sum.Right) is { } b:
            {
                var right = sum.Operator == "+" ? b.Coefficient : -b.Coefficient;
                if (a.Coefficient.Numerator.IsZero) return (right, b.Exponent);
                if (right.Numerator.IsZero) return a;
                return a.Exponent == b.Exponent ? (a.Coefficient + right, a.Exponent) : null;
            }
            case BinaryExpression { Operator: "^" } power when ExactForm(power.Left) is { } b && ExactForm(power.Right) is { Exponent.Numerator.IsZero: true } n:
            {
                var k = n.Coefficient;
                if (b.Coefficient == Rational.One) return (Rational.One, b.Exponent * k);
                if (!k.Denominator.IsOne || System.Numerics.BigInteger.Abs(k.Numerator) > 64 || b.Coefficient.Numerator.IsZero && k <= Rational.Zero) return null;
                var result = Rational.One;
                for (var i = 0; i < (int)System.Numerics.BigInteger.Abs(k.Numerator); i++) result *= b.Coefficient;
                return (k < Rational.Zero ? Rational.One / result : result, b.Exponent * k);
            }
            case FunctionExpression { Name: "exp", Arguments.Length: 1 } exp when ExactForm(exp.Arguments[0]) is { Exponent.Numerator.IsZero: true } u:
                return (Rational.One, u.Coefficient);
            case FunctionExpression { Name: "log" or "ln", Arguments.Length: 1 } log when ExactForm(log.Arguments[0]) is { } u && u.Coefficient == Rational.One:
                return (u.Exponent, Rational.Zero);
            default:
                return null;
        }
    }

    /// <summary>
    /// The rational a with node ~ C·t^a at a finite end, C finite and not 0, where t is the distance to the end: a is the exact limit of
    /// log |node| / log t, and the limit of log |node| − a·log t is then confirmed exactly to be finite. Null when either is not found.
    /// </summary>
    internal static Rational? Order(ExpressionNode node, string x, SmoothPiece piece, bool lowerEnd)
    {
        var end = lowerEnd ? piece.Lower : piece.Upper;
        if (end is null) return null;
        if (!Ex.Mentions(node, x)) return NumericalOperations.TryConstant(node, out var c) && c != 0 && double.IsFinite(c) ? Rational.Zero : null;
        var t = lowerEnd ? Ex.Sub(Ex.Sym(x), end) : Ex.Sub(end, Ex.Sym(x));
        var terms = LogTerms(node, x, piece);
        if (terms is null || terms.Count == 0) return null;
        var side = lowerEnd ? LimitDirection.FromRight : LimitDirection.FromLeft;
        LimitResult? Exact(ExpressionNode expression)
        {
            try { return CalculusLimits.Evaluate(LimitRequest.At(expression, x, end, side)) is { IsExact: true } limit ? limit : null; }
            catch (Exception e) when (e is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException) { return null; }
        }
        if (Exact(Ex.SimplifyKeeping(Ex.Div(terms.Aggregate(Ex.Add), Ex.Fn("log", t)), [])) is not { Outcome: LimitOutcome.Finite, Value: { } exponent } || !Ex.TryRational(exponent, out var a))
            return null;
        // log |node| − a·log t tending to a finite L means |node|/t^a → exp(L), which is finite and not 0.
        var remainder = Exact(Ex.SimplifyKeeping(Ex.Sub(terms.Aggregate(Ex.Add), Ex.Mul(Ex.Rat(a), Ex.Fn("log", t))), []));
        return remainder is { Outcome: LimitOutcome.Finite, Value: { } value } && NumericalOperations.TryConstant(value, out var constant) && double.IsFinite(constant)
            ? a : null;
    }

    /// <summary>The limit of (Σ terms)/log t at the end, or null when it is not found. No terms means the exponent 0.</summary>
    private static double? Exponent(IEnumerable<ExpressionNode> terms, ExpressionNode logT, string x, ExpressionNode? end, bool lowerEnd)
    {
        var list = terms.ToList();
        if (list.Count == 0) return 0;
        var sum = list.Aggregate(Ex.Add);
        var ratio = Ex.Div(sum, logT);
        var request = end is null ? LimitRequest.AtInfinity(ratio, x, lowerEnd ? -1 : 1) : LimitRequest.At(ratio, x, end, lowerEnd ? LimitDirection.FromRight : LimitDirection.FromLeft);
        LimitResult limit;
        try { limit = CalculusLimits.Evaluate(request); }
        catch (Exception e) when (e is ArgumentException or InvalidOperationException or NotSupportedException or ArithmeticException) { return null; }
        // Only an exact limit decides; a rational limit is compared with the threshold exactly, any other constant only when it is clearly apart.
        if (!limit.IsExact) return null;
        return limit.Outcome switch
        {
            LimitOutcome.PositiveInfinity => double.PositiveInfinity,
            LimitOutcome.NegativeInfinity => double.NegativeInfinity,
            LimitOutcome.Finite when limit.Value is { } v && Ex.TryRational(v, out var r) => r == -Rational.One ? -1.0 : r.ToDouble(),
            LimitOutcome.Finite when limit.Value is { } v && NumericalOperations.TryConstant(v, out var a) && Math.Abs(a + 1) > 1e-9 => a,
            _ => null,
        };
    }

    /// <summary>
    /// Terms whose sum is log |node| wherever node is not zero, or null when a part cannot be taken apart. Products, quotients, constant powers,
    /// square roots, absolute values, negation and exp are split; a positive base to a variable power gives exponent·log base; anything else is one
    /// term log |part|, written log part when the part is positive at the sample point of the piece. With <paramref name="expandHyperbolic"/>,
    /// sech, cosh, sinh, csch and coth are written out exactly through log cosh u = |u| + log(1 + e^(−2|u|)) − log 2 and
    /// log |sinh u| = |u| + log(1 − e^(−2|u|)) − log 2, so their growth or decay becomes a term of its own.
    /// </summary>
    internal static List<ExpressionNode>? LogTerms(ExpressionNode node, string x, SmoothPiece piece, bool expandHyperbolic = false)
    {
        if (!Ex.Mentions(node, x))
            return NumericalOperations.TryConstant(node, out var c) && c != 0 && double.IsFinite(c) ? [] : null;
        switch (node)
        {
            case BinaryExpression { Operator: "*" } product:
                return Join(LogTerms(product.Left, x, piece, expandHyperbolic), LogTerms(product.Right, x, piece, expandHyperbolic), 1);
            case BinaryExpression { Operator: "/" } quotient:
                return Join(LogTerms(quotient.Left, x, piece, expandHyperbolic), LogTerms(quotient.Right, x, piece, expandHyperbolic), -1);
            case UnaryExpression { Operator: "-" } negation:
                return LogTerms(negation.Operand, x, piece, expandHyperbolic);
            case BinaryExpression { Operator: "^" } power when !Ex.Mentions(power.Right, x) && Ex.TryRational(power.Right, out var r):
                return LogTerms(power.Left, x, piece, expandHyperbolic)?.Select(term => Ex.Mul(Ex.Rat(r), term)).ToList();
            case BinaryExpression { Operator: "^" } power when PositiveAtSample(power.Left, x, piece):
                return [Ex.Mul(power.Right, Ex.Fn("log", power.Left))];
            case FunctionExpression { Name: "sqrt", Arguments.Length: 1 } root:
                return LogTerms(root.Arguments[0], x, piece, expandHyperbolic)?.Select(term => Ex.Mul(Ex.Rat(new Rational(1, 2)), term)).ToList();
            case FunctionExpression { Name: "abs", Arguments.Length: 1 } magnitude:
                return LogTerms(magnitude.Arguments[0], x, piece, expandHyperbolic);
            case FunctionExpression { Name: "exp", Arguments.Length: 1 } exponential:
                return [exponential.Arguments[0]];
            case FunctionExpression { Name: "cosh" or "sech" or "sinh" or "csch" or "coth", Arguments.Length: 1 } hyperbolic when expandHyperbolic:
            {
                var u = hyperbolic.Arguments[0];
                var cosh = LogCosh(u);
                var sinh = LogAbsSinh(u);
                return hyperbolic.Name switch
                {
                    "cosh" => cosh,
                    "sech" => [.. cosh.Select(Ex.Neg)],
                    "sinh" => sinh,
                    "csch" => [.. sinh.Select(Ex.Neg)],
                    _ => [.. cosh, .. sinh.Select(Ex.Neg)],
                };
            }
            default:
                return [Ex.Fn("log", PositiveAtSample(node, x, piece) ? node : Ex.Fn("abs", node))];
        }
    }

    /// <summary>log cosh u = |u| + log(1 + e^(−2|u|)) − log 2, exactly, for every real u.</summary>
    private static List<ExpressionNode> LogCosh(ExpressionNode u)
        => [Ex.Fn("abs", u), Ex.Fn("log", Ex.Add(Ex.Int(1), Ex.Fn("exp", Ex.Mul(Ex.Int(-2), Ex.Fn("abs", u))))), Ex.Neg(Ex.Fn("log", Ex.Int(2)))];

    /// <summary>log |sinh u| = |u| + log(1 − e^(−2|u|)) − log 2, exactly, for every real u other than 0.</summary>
    private static List<ExpressionNode> LogAbsSinh(ExpressionNode u)
        => [Ex.Fn("abs", u), Ex.Fn("log", Ex.Sub(Ex.Int(1), Ex.Fn("exp", Ex.Mul(Ex.Int(-2), Ex.Fn("abs", u))))), Ex.Neg(Ex.Fn("log", Ex.Int(2)))];

    /// <summary>The summands of a sum, with constant factors and negation distributed over them, so that a bounded summand is dropped on its own.</summary>
    internal static IEnumerable<ExpressionNode> Summands(ExpressionNode node) => node switch
    {
        BinaryExpression { Operator: "+" } sum => Summands(sum.Left).Concat(Summands(sum.Right)),
        BinaryExpression { Operator: "-" } difference => Summands(difference.Left).Concat(Summands(difference.Right).Select(Ex.Neg)),
        UnaryExpression { Operator: "-" } negation => Summands(negation.Operand).Select(Ex.Neg),
        BinaryExpression { Operator: "*" } product when Ex.TryRational(product.Left, out var k) => Summands(product.Right).Select(term => Ex.Mul(Ex.Rat(k), term)),
        BinaryExpression { Operator: "*" } product when Ex.TryRational(product.Right, out var k) => Summands(product.Left).Select(term => Ex.Mul(Ex.Rat(k), term)),
        BinaryExpression { Operator: "/" } quotient when Ex.TryRational(quotient.Right, out var k) && !k.Numerator.IsZero => Summands(quotient.Left).Select(term => Ex.Div(term, Ex.Rat(k))),
        _ => [node],
    };

    private static List<ExpressionNode>? Join(List<ExpressionNode>? left, List<ExpressionNode>? right, int sign)
        => left is null || right is null ? null : [.. left, .. sign > 0 ? right : right.Select(Ex.Neg)];

    /// <summary>A product of interval ends with 0·∞ read as 0, the convention under which the corner products bound an interval product.</summary>
    private static double Times(double a, double b) => a == 0 || b == 0 ? 0 : a * b;

    private static bool PositiveAtSample(ExpressionNode node, string x, SmoothPiece piece)
    {
        if (!DoubleFunction.TryCompile(node, x, out var f, out _)) return false;
        var sample = PiecewiseIntegrals.SampleOf(piece.Lo, piece.Hi);
        return f(sample.ToDouble()) > 0;
    }

    /// <summary>
    /// Bounds that hold for every real value of the variable, or (−∞, ∞) when none is known. Constants, sin, cos, tanh, atan and erf are bounded;
    /// sums, products, constant quotients, whole powers, abs, exp and log of a bounded non-negative part carry the bounds through. With
    /// <paramref name="tight"/>, sech and cosh are bounded too, products and powers carry one-sided bounds through infinite sides with 0·∞ read as
    /// 0, and a log term is read as log |u|, the meaning <see cref="LogTerms"/> gives it, so a bounded u bounds it above. With a
    /// <paramref name="domain"/>, the variable it names is bounded by the ends of the piece, and the bounds hold on that piece only. Also with
    /// <paramref name="tight"/>, powers of one base in a product are merged first, so that x²·cos(1/x)·(1/x²) is bounded as cos(1/x) is.
    /// </summary>
    internal static (double Lo, double Hi) Range(ExpressionNode node) => Range(node, tight: false);

    private static (double Lo, double Hi) Range(ExpressionNode node, bool tight, (string X, double Lo, double Hi)? domain = null)
    {
        const double inf = double.PositiveInfinity;
        if (NumericalOperations.TryConstant(node, out var c) && double.IsFinite(c)) return (c, c);
        switch (node)
        {
            case FunctionExpression { Name: "sech", Arguments.Length: 1 } when tight: return (0, 1);
            case FunctionExpression { Name: "cosh", Arguments.Length: 1 } when tight: return (1, inf);
            case FunctionExpression { Name: "log" or "ln", Arguments.Length: 1 } l when tight:
            {
                var (lo, hi) = Range(l.Arguments[0], tight, domain);
                var top = Math.Max(Math.Abs(lo), Math.Abs(hi));
                if (lo > 0) return (Math.Log(lo), Math.Log(hi));
                if (hi < 0) return (Math.Log(-hi), Math.Log(-lo));
                return (-inf, top == 0 ? -inf : Math.Log(top));
            }
            case BinaryExpression { Operator: "*" or "/" } when tight && Merged(node) is { } merged:
                return Range(merged, tight, domain);
            case BinaryExpression { Operator: "*" } m when tight:
            {
                var (a, b) = Range(m.Left, tight, domain);
                var (p, q) = Range(m.Right, tight, domain);
                double[] corners = [Times(a, p), Times(a, q), Times(b, p), Times(b, q)];
                return (corners.Min(), corners.Max());
            }
            case BinaryExpression { Operator: "^" } p when tight && Ex.TryRational(p.Right, out var r) && r.Denominator.IsOne && r.Numerator.Sign >= 0 && r.Numerator <= 64:
            {
                var (a, b) = Range(p.Left, tight, domain);
                var n = (int)r.Numerator;
                double ea = Math.Pow(a, n), eb = Math.Pow(b, n);
                if (n % 2 == 1) return (ea, eb);
                return (a <= 0 && b >= 0 ? 0 : Math.Min(ea, eb), Math.Max(ea, eb));
            }
            case FunctionExpression { Name: "sin" or "cos" or "tanh" or "erf", Arguments.Length: 1 }: return (-1, 1);
            case FunctionExpression { Name: "atan" or "arctan", Arguments.Length: 1 }: return (-Math.PI / 2, Math.PI / 2);
            case FunctionExpression { Name: "exp", Arguments.Length: 1 } e:
            {
                var (lo, hi) = Range(e.Arguments[0], tight, domain);
                return (Math.Exp(lo), Math.Exp(hi));
            }
            case FunctionExpression { Name: "abs", Arguments.Length: 1 } a:
            {
                var (lo, hi) = Range(a.Arguments[0], tight, domain);
                return (lo >= 0 ? lo : hi <= 0 ? -hi : 0, Math.Max(Math.Abs(lo), Math.Abs(hi)));
            }
            case FunctionExpression { Name: "log" or "ln", Arguments.Length: 1 } l:
            {
                var (lo, hi) = Range(l.Arguments[0], tight, domain);
                return lo < 0 ? (-inf, inf) : (lo > 0 ? Math.Log(lo) : -inf, Math.Log(hi));
            }
            case UnaryExpression { Operator: "-" } n:
            {
                var (lo, hi) = Range(n.Operand, tight, domain);
                return (-hi, -lo);
            }
            case BinaryExpression { Operator: "+" } s:
            {
                var (a, b) = Range(s.Left, tight, domain);
                var (p, q) = Range(s.Right, tight, domain);
                return (a + p, b + q);
            }
            case BinaryExpression { Operator: "-" } d:
            {
                var (a, b) = Range(d.Left, tight, domain);
                var (p, q) = Range(d.Right, tight, domain);
                return (a - q, b - p);
            }
            case BinaryExpression { Operator: "*" } m:
            {
                var (a, b) = Range(m.Left, tight, domain);
                var (p, q) = Range(m.Right, tight, domain);
                if (double.IsInfinity(a) || double.IsInfinity(b) || double.IsInfinity(p) || double.IsInfinity(q)) return (-inf, inf);
                double[] corners = [a * p, a * q, b * p, b * q];
                return (corners.Min(), corners.Max());
            }
            case BinaryExpression { Operator: "/" } q when NumericalOperations.TryConstant(q.Right, out var k) && k != 0 && double.IsFinite(k):
            {
                var (a, b) = Range(q.Left, tight, domain);
                return k > 0 ? (a / k, b / k) : (b / k, a / k);
            }
            case BinaryExpression { Operator: "^" } p when Ex.TryRational(p.Right, out var r) && r.Denominator.IsOne && r.Numerator.Sign >= 0 && r.Numerator <= 64:
            {
                var (a, b) = Range(p.Left, tight, domain);
                if (double.IsInfinity(a) || double.IsInfinity(b)) return (-inf, inf);
                var n = (int)r.Numerator;
                double ea = Math.Pow(a, n), eb = Math.Pow(b, n);
                if (n % 2 == 1) return (ea, eb);
                return (a <= 0 && b >= 0 ? 0 : Math.Min(ea, eb), Math.Max(ea, eb));
            }
            case SymbolExpression symbol when domain is { } piece && symbol.Name == piece.X:
                return (piece.Lo, piece.Hi);
            default:
                return (-inf, inf);
        }
    }
}
