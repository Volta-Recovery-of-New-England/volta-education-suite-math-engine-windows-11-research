using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.NumericalMethods;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.FunctionSpaces;

/// <summary>
/// Divergence at one end of a piece through averaging over the periods of an oscillating factor, for an integrand F ≥ 0 that the comparison with
/// a power leaves undecided because of a factor such as sin(1/x) near 0 or sin x near ∞.
///
/// Since F ≥ 0 it is the product of the magnitudes of its factors, F = |G|^e·V with e > 0. Call a phase θ admissible when θ − b = r·v with a
/// constant b, a rational r ≠ 0 and v = ±k·|x − c|^q for one fixed v, with k ≠ 0, q &lt; 0 at the finite end c and q > 0 at an infinite end, so
/// that u = |v| runs to ∞ at the end and x is an explicit power function of u. Write G = A + B, where every summand of A is a constant times one
/// common factor w times a product of whole positive powers of sines and cosines of admissible phases and of positive powers of their magnitudes,
/// so that A = w·Q(u) with Q a trigonometric polynomial in u whose frequencies are rational multiples of one another. Q is then periodic, and it
/// is checked not to vanish identically by finding a point near the end where A is not zero. Write V = V₀·Π |trig_j θ_j|^(m_j), with the sines
/// and cosines of admissible phases among the other factors, m_j > 0, taken out, and do the same for |w|^e = |w₀|^e·Π |trig_j θ_j|^(n_j). Suppose
/// the comparison with a power proves ∫|w₀|^e·V₀ = ∞ at the end and ∫|B_i|^e·V &lt; ∞ for each summand B_i of B.
///
/// The divergence verdict rests on a lower bound |w₀|^e·V₀ ≥ E near the end with ∫E = ∞, where E is a constant times a power of t, of |log t|
/// and of log |log t|, t being the distance to the end. In the variable u, W(u) = E(x(u))·|x′(u)| is a logarithmico-exponential function, so it
/// is eventually monotone by Hardy's theorem, and ∫W du = ∫E dt = ∞. The oscillating part Ψ(u) = |Q(u)|^e·Π |trig_j θ_j|^(n_j)·Π |trig_j θ_j|^(m_j)
/// is continuous and periodic with period T, and it vanishes only at isolated points because each factor is a power of the magnitude of a
/// real-analytic function that is not identically zero, so its mean m over a period is positive. Over the n-th period ∫Ψ·W is at least m times
/// the integral of W over the period after it when W decreases, and over the period before it when W increases. Either way ∫Ψ·W du = ∞, that is
/// ∫|A|^e·V = ∞. Since |A|^e ≤ 2^(e−1)·(|G|^e + |B|^e) for e ≥ 1, and |A|^e ≤ |G|^e + |B|^e for e &lt; 1, with ∫|B|^e·V &lt; ∞ by the same
/// inequalities over the summands, ∫F = ∞ at that end.
/// </summary>
internal static class OscillationAveraging
{
    private const int MaxFactors = 12;
    private const int MaxSummands = 8;

    /// <summary>A divergence verdict for F ≥ 0 at the lower or upper end of a piece (a null end is infinite), or null when the rule does not apply.</summary>
    internal static (TailVerdict Verdict, string Note)? AtEnd(ExpressionNode body, string x, SmoothPiece piece, bool lowerEnd)
    {
        var endNode = lowerEnd ? piece.Lower : piece.Upper;
        Rational? end = null;
        if (endNode is not null)
        {
            if (!Ex.TryRational(endNode, out var c)) return null;
            end = c;
        }
        var factors = new List<(ExpressionNode Base, Rational Exponent)>();
        if (!Magnitudes(body, Rational.One, x, factors) || factors.Count > MaxFactors) return null;
        var where = end is null ? (lowerEnd ? "-∞" : "∞") : Ui.ReadableMathFormatter.Format(endNode!);
        for (var i = 0; i < factors.Count; i++)
        {
            var (g, e) = factors[i];
            if (e <= Rational.Zero) continue;
            var rest = factors.Where((_, j) => j != i).ToList();
            var summands = PowerComparison.Summands(g).Where(term => !Ex.IsZero(term)).ToList();
            if (summands.Count > MaxSummands) continue;
            var signed = summands.Select(term =>
            {
                var list = new List<(ExpressionNode Base, Rational Exponent)>();
                return SignedFactors(term, Rational.One, x, list) ? list : null;
            }).ToList();
            for (var s = 0; s < summands.Count; s++)
            {
                var parts = new List<(ExpressionNode Base, Rational Exponent)>();
                if (!Magnitudes(summands[s], Rational.One, x, parts)) continue;
                var phases = parts.Select(part => Phase(part.Base)).OfType<ExpressionNode>().Where(theta => Class(theta, x) is not null)
                    .DistinctBy(theta => Class(theta, x)).ToList();
                foreach (var theta in phases)
                {
                    // Phases whose varying parts are rational multiples of one another oscillate together: the product of their sines and
                    // cosines is periodic in the same u.
                    var key = Class(theta, x);
                    bool Oscillating((ExpressionNode Base, Rational Exponent) part) => Phase(part.Base) is { } other && Class(other, x) == key;
                    // A sine or cosine of such a phase to a negative power is unbounded, not a periodic factor with a positive mean.
                    if (parts.Concat(rest).Any(part => Oscillating(part) && part.Exponent <= Rational.Zero)) continue;
                    if (!PhaseRunsThroughPeriods(theta, x, end)) continue;
                    var group = Group(summands, signed, s, Oscillating, x, piece, lowerEnd);
                    // Sines and cosines of such phases among the other factors of F join the periodic factor.
                    IEnumerable<(ExpressionNode Base, Rational Exponent)>? common = group.Count == 1
                        ? parts.Where(part => !Oscillating(part)).Select(part => (part.Base, part.Exponent * e))
                        : CommonMagnitudes(signed[s]!, Oscillating, e, x);
                    if (common is null) continue;
                    var weight = common.Concat(rest.Where(part => !Oscillating(part)));
                    if (PowerComparison.AtEnd(Product(weight), x, piece, lowerEnd).Verdict != TailVerdict.Diverges) continue;
                    var othersConverge = true;
                    for (var r = 0; r < summands.Count && othersConverge; r++)
                    {
                        if (group.Contains(r)) continue;
                        var other = new List<(ExpressionNode Base, Rational Exponent)>();
                        othersConverge = Magnitudes(summands[r], Rational.One, x, other)
                            && PowerComparison.AtEnd(Product(other.Select(part => (part.Base, part.Exponent * e)).Concat(rest)), x, piece, lowerEnd).Verdict == TailVerdict.Converges;
                    }
                    if (!othersConverge) continue;
                    var phase = Ui.ReadableMathFormatter.Format(theta);
                    var multiples = group.SelectMany(r => signed[r] ?? parts).Concat(parts).Concat(rest)
                        .Any(part => Oscillating(part) && Varying(Phase(part.Base)!, x) != Varying(theta, x));
                    var through = multiples
                        ? $"sines and cosines of {phase} and of phases that vary as rational multiples of it, which run"
                        : $"the sine or cosine of {phase}, which runs";
                    return (TailVerdict.Diverges, group.Count == summands.Count
                        ? $"Near {x} = {where} the integrand oscillates through {through} through infinitely many periods there. With the periodic factor left out the integral diverges there by comparison, and averaging over the periods, where the periodic factor has a positive mean, shows that the integral diverges there."
                        : group.Count == 1
                            ? $"Near {x} = {where} one term of the integrand oscillates through {through} through infinitely many periods there. With the periodic factor left out that term's integral diverges there by comparison while each other term's integral converges, and averaging over the periods, where the periodic factor has a positive mean, shows that the integral diverges there."
                            : $"Near {x} = {where} some terms of the integrand oscillate together through {through} through infinitely many periods there. With their periodic factor left out the integral of those terms diverges there by comparison while each other term's integral converges, and averaging over the periods, where the periodic factor has a positive mean, shows that the integral diverges there.");
                }
            }
        }
        return null;
    }

    /// <summary>
    /// The summands that are a constant times the same factor as summand s times sines and cosines of the oscillating phases, when together they
    /// are not identically zero near the end; otherwise summand s alone.
    /// </summary>
    private static List<int> Group(List<ExpressionNode> summands, List<List<(ExpressionNode Base, Rational Exponent)>?> signed, int s,
        Func<(ExpressionNode Base, Rational Exponent), bool> oscillating, string x, SmoothPiece piece, bool lowerEnd)
    {
        if (signed[s] is not { } own || !Periodic(own, oscillating)) return [s];
        var key = WeightKey(own, oscillating);
        var group = Enumerable.Range(0, summands.Count)
            .Where(r => signed[r] is { } list && Periodic(list, oscillating) && WeightKey(list, oscillating) == key).ToList();
        return group.Count > 1 && NotIdenticallyZero(group.Select(r => summands[r]).ToList(), x, piece, lowerEnd) ? group : [s];
    }

    /// <summary>
    /// True when every sine or cosine of the oscillating phases in a summand is a whole positive power, or a positive power of its magnitude, so
    /// that the sum of such summands over a common factor is a periodic trigonometric polynomial or its magnitude.
    /// </summary>
    private static bool Periodic(List<(ExpressionNode Base, Rational Exponent)> factors, Func<(ExpressionNode Base, Rational Exponent), bool> oscillating)
        => factors.Where(oscillating).All(part => part.Exponent > Rational.Zero && (part.Base is FunctionExpression { Name: "abs" } || part.Exponent.Denominator.IsOne));

    /// <summary>The factors of a summand other than the oscillating ones, as one key, so that summands with equal keys share that factor exactly.</summary>
    private static string WeightKey(List<(ExpressionNode Base, Rational Exponent)> factors, Func<(ExpressionNode Base, Rational Exponent), bool> oscillating)
        => string.Join(" · ", factors.Where(part => !oscillating(part)).GroupBy(part => part.Base.CanonicalForm)
            .Select(same => (Base: same.Key, Exponent: same.Aggregate(Rational.Zero, (sum, part) => sum + part.Exponent)))
            .Where(part => part.Exponent != Rational.Zero).OrderBy(part => part.Base, StringComparer.Ordinal).Select(part => $"({part.Base})^({part.Exponent})"));

    /// <summary>
    /// The magnitudes of the factor a group of summands shares, to the power e, with sines and cosines of the oscillating phases taken out to join
    /// the periodic factor, or null when one of those is to a negative power.
    /// </summary>
    private static IEnumerable<(ExpressionNode Base, Rational Exponent)>? CommonMagnitudes(List<(ExpressionNode Base, Rational Exponent)> factors,
        Func<(ExpressionNode Base, Rational Exponent), bool> oscillating, Rational e, string x)
    {
        var magnitudes = new List<(ExpressionNode Base, Rational Exponent)>();
        foreach (var (b, r) in factors.Where(part => !oscillating(part)))
            if (!Magnitudes(b, r * e, x, magnitudes)) return null;
        return magnitudes.Any(part => oscillating(part) && part.Exponent <= Rational.Zero) ? null : magnitudes.Where(part => !oscillating(part)).ToList();
    }

    /// <summary>
    /// True when the sum of the terms is clearly not zero at some point near the end, so that the periodic factor of the sum does not vanish
    /// identically. A sum that is zero up to rounding counts as zero.
    /// </summary>
    private static bool NotIdenticallyZero(List<ExpressionNode> terms, string x, SmoothPiece piece, bool lowerEnd)
    {
        var compiled = new List<Func<double, double>>();
        foreach (var term in terms)
        {
            if (!DoubleFunction.TryCompile(term, x, out var f, out _)) return false;
            compiled.Add(f);
        }
        var end = lowerEnd ? piece.Lo : piece.Hi;
        var other = lowerEnd ? piece.Hi : piece.Lo;
        var inward = lowerEnd ? 1.0 : -1.0;
        for (var k = 1; k <= 12; k++)
        {
            var point = double.IsInfinity(end)
                ? -inward * ((double.IsInfinity(other) ? 0 : Math.Abs(other)) + 1) * (1 + 1.37 * k * k)
                : end + inward * (double.IsInfinity(other) ? 1 : Math.Abs(other - end)) * Math.Pow(0.5, k) * (1 + 0.137 * k);
            var values = compiled.Select(f => f(point)).ToList();
            if (values.Any(value => !double.IsFinite(value))) continue;
            var size = values.Sum(Math.Abs);
            if (size > 0 && Math.Abs(values.Sum()) > 1e-6 * size) return true;
        }
        return false;
    }

    /// <summary>The argument of a sine or cosine, or of its magnitude, or null for any other factor.</summary>
    private static ExpressionNode? Phase(ExpressionNode node) => node switch
    {
        FunctionExpression { Name: "sin" or "cos", Arguments.Length: 1 } trig => trig.Arguments[0],
        FunctionExpression { Name: "abs", Arguments.Length: 1 } magnitude => Phase(magnitude.Arguments[0]),
        _ => null,
    };

    /// <summary>The part of a phase that varies with x, as a canonical form, or null when it is not a single summand.</summary>
    private static string? Varying(ExpressionNode theta, string x)
    {
        var varying = PowerComparison.Summands(theta).Where(term => Ex.Mentions(term, x)).ToList();
        return varying.Count == 1 ? varying[0].CanonicalForm : null;
    }

    /// <summary>
    /// The part of a phase that varies with x with a rational factor and its sign taken off, as a canonical form marked when it is a reciprocal,
    /// so that phases of one class, such as 1/x and 3/(2x), vary as rational multiples of one another; null when the varying part is not a single
    /// summand.
    /// </summary>
    private static string? Class(ExpressionNode theta, string x)
    {
        var varying = PowerComparison.Summands(theta).Where(term => Ex.Mentions(term, x)).ToList();
        if (varying.Count != 1) return null;
        var v = varying[0];
        var reciprocal = false;
        while (true)
        {
            switch (v)
            {
                case UnaryExpression { Operator: "-" } negation:
                    v = negation.Operand;
                    continue;
                case BinaryExpression { Operator: "*" } product when Ex.TryRational(product.Left, out var k) && !k.Numerator.IsZero:
                    v = product.Right;
                    continue;
                case BinaryExpression { Operator: "*" } product when Ex.TryRational(product.Right, out var k) && !k.Numerator.IsZero:
                    v = product.Left;
                    continue;
                case BinaryExpression { Operator: "/" } quotient when Ex.TryRational(quotient.Right, out var k) && !k.Numerator.IsZero:
                    v = quotient.Left;
                    continue;
                case BinaryExpression { Operator: "/" } quotient when Ex.TryRational(quotient.Left, out var k) && !k.Numerator.IsZero:
                    v = quotient.Right;
                    reciprocal = !reciprocal;
                    continue;
            }
            return (reciprocal ? "1 / " : "") + v.CanonicalForm;
        }
    }

    /// <summary>
    /// True when θ is a constant plus k·|x − c|^q up to sign, with every factor of the varying part a power of x − c for one rational c, and
    /// |θ − b| tends to ∞ at the end: q &lt; 0 with c the end itself, or q > 0 at an infinite end.
    /// </summary>
    private static bool PhaseRunsThroughPeriods(ExpressionNode theta, string x, Rational? end)
    {
        var varying = PowerComparison.Summands(theta).Where(term => Ex.Mentions(term, x)).ToList();
        if (varying.Count != 1) return false;
        var factors = new List<(ExpressionNode Base, Rational Exponent)>();
        if (!Magnitudes(varying[0], Rational.One, x, factors) || factors.Count == 0) return false;
        Rational? root = null;
        var q = Rational.Zero;
        foreach (var (b, r) in factors)
        {
            if (!RPoly.TryParse(b, x, out var p) || p.Degree < 1) return false;
            // p = λ·(x − c)^n exactly, with c read from the second coefficient.
            var n = p.Degree;
            var c = -p[n - 1] / (p.Lead * new Rational(n, 1));
            if (!p.SameAs(RPoly.X.Sub(RPoly.Const(c)).Pow(n).Scale(p.Lead))) return false;
            if (root is { } known && known != c) return false;
            root = c;
            q += r * new Rational(n, 1);
        }
        return end is { } finite ? root == finite && q < Rational.Zero : q > Rational.Zero;
    }

    /// <summary>
    /// The factors whose magnitudes multiply to |node|, each with its exponent: products, quotients, constant powers, square roots, absolute values
    /// and negation are taken apart, and nonzero constants are dropped. False when a constant factor is zero or not a finite number.
    /// </summary>
    private static bool Magnitudes(ExpressionNode node, Rational exponent, string x, List<(ExpressionNode Base, Rational Exponent)> factors)
    {
        if (!Ex.Mentions(node, x)) return NumericalOperations.TryConstant(node, out var c) && c != 0 && double.IsFinite(c);
        switch (node)
        {
            case BinaryExpression { Operator: "*" } product:
                return Magnitudes(product.Left, exponent, x, factors) && Magnitudes(product.Right, exponent, x, factors);
            case BinaryExpression { Operator: "/" } quotient:
                return Magnitudes(quotient.Left, exponent, x, factors) && Magnitudes(quotient.Right, -exponent, x, factors);
            case UnaryExpression { Operator: "-" } negation:
                return Magnitudes(negation.Operand, exponent, x, factors);
            case BinaryExpression { Operator: "^" } power when !Ex.Mentions(power.Right, x) && Ex.TryRational(power.Right, out var r):
                return Magnitudes(power.Left, exponent * r, x, factors);
            case FunctionExpression { Name: "sqrt", Arguments.Length: 1 } root:
                return Magnitudes(root.Arguments[0], exponent * new Rational(1, 2), x, factors);
            case FunctionExpression { Name: "abs", Arguments.Length: 1 } magnitude:
                return Magnitudes(magnitude.Arguments[0], exponent, x, factors);
            default:
                factors.Add((node, exponent));
                return true;
        }
    }

    /// <summary>
    /// Factors whose product is node up to a nonzero constant factor, signs included: products, quotients, negation and whole powers are taken
    /// apart, an absolute value becomes the magnitudes of its factors, each written |b|, and anything else is one factor. The exponent stays a
    /// whole number outside absolute values, so that the factors multiply back to node exactly. False when a constant factor is zero or not a
    /// finite number.
    /// </summary>
    private static bool SignedFactors(ExpressionNode node, Rational exponent, string x, List<(ExpressionNode Base, Rational Exponent)> factors)
    {
        if (!Ex.Mentions(node, x)) return NumericalOperations.TryConstant(node, out var c) && c != 0 && double.IsFinite(c);
        switch (node)
        {
            case BinaryExpression { Operator: "*" } product:
                return SignedFactors(product.Left, exponent, x, factors) && SignedFactors(product.Right, exponent, x, factors);
            case BinaryExpression { Operator: "/" } quotient:
                return SignedFactors(quotient.Left, exponent, x, factors) && SignedFactors(quotient.Right, -exponent, x, factors);
            case UnaryExpression { Operator: "-" } negation:
                return SignedFactors(negation.Operand, exponent, x, factors);
            case BinaryExpression { Operator: "^" } power when !Ex.Mentions(power.Right, x) && Ex.TryRational(power.Right, out var r) && r.Denominator.IsOne:
                return SignedFactors(power.Left, exponent * r, x, factors);
            case FunctionExpression { Name: "abs", Arguments.Length: 1 } magnitude:
            {
                var inner = new List<(ExpressionNode Base, Rational Exponent)>();
                if (!Magnitudes(magnitude.Arguments[0], exponent, x, inner)) return false;
                factors.AddRange(inner.Select(part => ((ExpressionNode)Ex.Fn("abs", part.Base), part.Exponent)));
                return true;
            }
            default:
                factors.Add((node, exponent));
                return true;
        }
    }

    /// <summary>Π |b|^r over the factors, or 1 when there are none.</summary>
    private static ExpressionNode Product(IEnumerable<(ExpressionNode Base, Rational Exponent)> factors)
        => factors.Where(f => f.Exponent != Rational.Zero).Select(f => Ex.Pow(Ex.Fn("abs", f.Base), Ex.Rat(f.Exponent)))
            .Aggregate(Ex.Int(1), Ex.Mul);
}
