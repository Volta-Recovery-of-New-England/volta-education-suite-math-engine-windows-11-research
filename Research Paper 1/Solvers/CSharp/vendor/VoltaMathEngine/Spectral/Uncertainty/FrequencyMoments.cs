using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.FunctionSpaces;
using VoltaMathEngine.NumericalMethods.Approximation;
using VoltaMathEngine.Symbolics;
using VoltaMathEngine.Transforms;

namespace VoltaMathEngine.Spectral;

/// <summary>
/// The four integrals behind the spreads of a real f, taken on the frequency side when the fourier operation's table gives F(w) = ∫ f(x) e^(−iwx) dx
/// in closed form. With that kernel Plancherel reads ∫ g·conj(h) dx = (1/2π) ∫ G·conj(H) dw, x·f has the transform i·F′ and f′ has i·w·F, so
/// ‖f‖² = (1/2π) ∫ |F|², ∫ x f² = (1/2π) ∫ Re(i F′ conj F) = (1/2π) ∫ (Re F′·Im F − Im F′·Re F), ∫ x² f² = (1/2π) ∫ |F′|² and
/// ‖f′‖² = (1/2π) ∫ w² |F|². F is a sum of table terms, so each integrand is expanded over pairs of terms and every pair is integrated on its own;
/// a moment's status is the weakest of its pairs' statuses, and the route gives nothing when any pair is not shown finite.
/// Each pair is bounded by Cauchy–Schwarz: |T_j·T_k| ≤ (|T_j|² + |T_k|²)/2, and the same with w·T or T′ in either place. So once the diagonal
/// pairs of ‖f‖², ∫ x² f² and ‖f′‖² are shown finite, every other pair, and every pair of the first moment, converges absolutely and may be
/// integrated by quadrature where its antiderivative has no limit in closed form.
/// The caller has already proven x·f in L², so F is in H¹ and equals an absolutely continuous function almost everywhere; the table's form of F
/// is smooth between finitely many breakpoints, so its classical derivative there is that function's weak derivative, and a jump in one term of
/// F can only appear cancelled by the others.
/// </summary>
internal static class FrequencyMoments
{
    /// <summary>The most terms of F expanded in pairs; the number of integrals grows with its square.</summary>
    private const int LargestTermCount = 8;

    internal sealed record Moment(double Value, ApproximationStatus Status, double ErrorEstimate);

    /// <summary>The moments with the transform they came from and the name of its variable.</summary>
    internal sealed record Moments(Moment Norm, Moment First, Moment Second, Moment Derivative, ExpressionNode Transform, string Variable);

    /// <summary>The moments, or null when the transform is not in the table, cannot be split or differentiated, or a pair is not shown finite.</summary>
    internal static Moments? TryCompute(ExpressionNode f, string x)
    {
        var w = x == "w" ? "v" : "w";
        var handler = SeriesTransformOperations.All.First(static o => o.Name == SeriesTransformOperations.FourierTransform).Handler;
        var transform = handler(Ex.Fn("fourier", f, Ex.Sym(x), Ex.Sym(w)), new SymbolicContext(AssumptionContext.Empty));
        if (transform.Status != SymbolicResultStatus.Evaluated || transform.Expression is null) return null;
        var terms = new List<ExpressionNode>();
        Terms(transform.Expression, negate: false, terms);
        if (terms.Count == 0 || terms.Count > LargestTermCount) return null;

        var differentiator = new CalculusDifferentiator();
        var parts = new List<(ExpressionNode Re, ExpressionNode Im, ExpressionNode DRe, ExpressionNode DIm)>();
        foreach (var term in terms)
        {
            if (ComplexParts.Split(term) is not { } split) return null;
            if (differentiator.Differentiate(split.Re, w).Expression is not { } dre || differentiator.Differentiate(split.Im, w).Expression is not { } dim) return null;
            parts.Add((split.Re, split.Im, Ex.SimplifyKeeping(dre, []), Ex.SimplifyKeeping(dim, [])));
        }

        var square = Ex.Pow(Ex.Sym(w), 2);
        var norm = Sum(parts.Count, (j, k) => Dot(parts[j].Re, parts[k].Re, parts[j].Im, parts[k].Im), symmetric: true, dominated: false, w);
        var second = norm is null ? null : Sum(parts.Count, (j, k) => Dot(parts[j].DRe, parts[k].DRe, parts[j].DIm, parts[k].DIm), symmetric: true, dominated: false, w);
        var derivative = second is null ? null : Sum(parts.Count, (j, k) => Dot(parts[j].Re, parts[k].Re, parts[j].Im, parts[k].Im) is { } d ? Ex.Mul(square, d) : null, symmetric: true, dominated: false, w);
        var first = derivative is null ? null : Sum(parts.Count, (j, k) => Difference(parts[j].DRe, parts[k].Im, parts[j].DIm, parts[k].Re), symmetric: false, dominated: true, w);
        return first is null ? null : new Moments(norm!, first, second!, derivative!, transform.Expression, w);
    }

    /// <summary>The additive terms of a sum, with the sign of a subtracted or negated term moved into the term.</summary>
    private static void Terms(ExpressionNode node, bool negate, List<ExpressionNode> terms)
    {
        switch (node)
        {
            case BinaryExpression { Operator: "+" } sum: Terms(sum.Left, negate, terms); Terms(sum.Right, negate, terms); return;
            case BinaryExpression { Operator: "-" } difference: Terms(difference.Left, negate, terms); Terms(difference.Right, !negate, terms); return;
            case UnaryExpression { Operator: "-" } minus: Terms(minus.Operand, !negate, terms); return;
            default: terms.Add(negate ? Ex.Neg(node) : node); return;
        }
    }

    /// <summary>a·b + c·d with the products that vanish left out; null when both vanish.</summary>
    private static ExpressionNode? Dot(ExpressionNode a, ExpressionNode b, ExpressionNode c, ExpressionNode d)
    {
        var first = Ex.IsZero(a) || Ex.IsZero(b) ? null : Ex.Mul(a, b);
        var second = Ex.IsZero(c) || Ex.IsZero(d) ? null : Ex.Mul(c, d);
        return first is null ? second : second is null ? first : Ex.Add(first, second);
    }

    /// <summary>a·b − c·d with the products that vanish left out; null when both vanish.</summary>
    private static ExpressionNode? Difference(ExpressionNode a, ExpressionNode b, ExpressionNode c, ExpressionNode d)
    {
        var first = Ex.IsZero(a) || Ex.IsZero(b) ? null : Ex.Mul(a, b);
        var second = Ex.IsZero(c) || Ex.IsZero(d) ? null : Ex.Mul(c, d);
        return first is null ? (second is null ? null : Ex.Neg(second)) : second is null ? first : Ex.Sub(first, second);
    }

    /// <summary>
    /// (1/2π) times the sum over pairs (j, k) of the integral over the line of integrand(j, k). A symmetric integrand is integrated once for each
    /// unordered pair, doubled off the diagonal; its diagonal pairs are sums of squares, so they are integrated first as non-negative, and the
    /// pairs off it then converge absolutely by Cauchy–Schwarz. With dominated set, every pair is already known to converge absolutely.
    /// Null when any pair is not shown finite.
    /// </summary>
    private static Moment? Sum(int count, Func<int, int, ExpressionNode?> integrand, bool symmetric, bool dominated, string w)
    {
        var value = 0.0;
        var error = 0.0;
        var statuses = new List<ApproximationStatus> { ApproximationStatus.Exact };
        var pairs = new List<(int J, int K)>();
        for (var j = 0; j < count; j++)
            for (var k = symmetric ? j : 0; k < count; k++)
                pairs.Add((j, k));
        // Diagonal pairs first, so the pairs off it are integrated only once their bound is known to be finite.
        foreach (var (j, k) in pairs.OrderBy(static p => p.J == p.K ? 0 : 1))
        {
            if (integrand(j, k) is not { } body) continue;
            var diagonal = symmetric && j == k;
            var piece = PiecewiseIntegrals.Integrate(PiecewiseIntegrals.Split(body, w, null, null), w,
                absolutelyConvergent: dominated || (symmetric && !diagonal), nonNegative: diagonal);
            if (!piece.IsFinite) return null;
            var weight = symmetric && j != k ? 2 : 1;
            value += weight * piece.Value;
            error += weight * piece.ErrorEstimate;
            statuses.Add(piece.Status);
        }
        var scale = 1 / (2 * Math.PI);
        return new Moment(value * scale, ApproximationStatuses.Weakest([.. statuses]), error * scale);
    }
}
