using System.Collections.Concurrent;
using System.Collections.Immutable;
using System.Globalization;
using System.Numerics;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;
using static VoltaMathEngine.Calculus.Ex;

namespace VoltaMathEngine.Calculus;

/// <summary>A repeating or terminating shape found in a derivative sequence.</summary>
public enum DerivativePatternKind { None, Terminates, Periodic, Eigenfunction }

public sealed record DerivativePattern(DerivativePatternKind Kind, int Period, ExpressionNode? Factor, string Description);

/// <summary>The n-th derivative, with the chain of single derivatives that produced it.</summary>
public sealed record HigherDerivativeResult(CalculusStatus Status, ExpressionNode Source, string Variable, int Order, ExpressionNode? Expression,
    ImmutableArray<DerivativeResult> Chain, ImmutableArray<DomainCondition> Conditions, bool FromCache, string? Diagnostic = null)
{
    public bool IsExact => Status == CalculusStatus.Exact;

    internal static HigherDerivativeResult Refused(CalculusStatus status, ExpressionNode source, string variable, int order, string diagnostic)
        => new(status, source, variable, order, null, [], [], false, diagnostic);
}

/// <summary>One row of a derivative sequence table.</summary>
public sealed record DerivativeSequenceRow(int Order, ExpressionNode Expression, bool Exact);

/// <summary>Whether a derivative exists at a point, which is a separate question from whether the derivative formula evaluates there.</summary>
public enum PointExistence { Exists, FormulaInvalidAtPoint, BoundaryUndetermined, Undetermined }

public sealed record PointDerivativeResult(CalculusStatus Status, ExpressionNode Source, string Variable, ExpressionNode Point, int Order, PointExistence Existence,
    ExpressionNode? Exact, double? Approximate, ImmutableArray<DomainCondition> FailedConditions, string? Diagnostic = null);

/// <summary>
/// Repeated differentiation with a memo, the generalized Leibniz rule and pattern detection. The memo is a pure speed-up: results with the cache
/// disabled are identical, and <see cref="Invalidate"/> clears it.
/// </summary>
public sealed class HigherDerivatives(CalculusDifferentiator? engine = null, bool useCache = true, DerivativeOptions? options = null)
{
    /// <summary>No limit beyond what an int can hold: a long derivative is the person's own compute, and a derivative that reaches zero ends early.</summary>
    public const int MaxOrder = int.MaxValue;

    // Above this size the general simplifier takes seconds per derivative, so a large derivative is presented with like terms merged instead.
    private const int FullSimplifyNodeLimit = 160;

    private readonly CalculusDifferentiator _engine = engine ?? new CalculusDifferentiator();
    private readonly DerivativeOptions _options = options ?? new DerivativeOptions();
    private readonly ConcurrentDictionary<(string Expression, string Variable, int Order), HigherDerivativeResult> _cache = new();

    public int CacheCount => _cache.Count;
    public void Invalidate() => _cache.Clear();

    /// <summary>The order given as an expression, accepted only when it is a non-negative integer.</summary>
    public HigherDerivativeResult Nth(ExpressionNode expression, string variable, ExpressionNode order)
    {
        ArgumentNullException.ThrowIfNull(order);
        if (!TryRational(order, out var value) || value.Denominator != BigInteger.One)
            return HigherDerivativeResult.Refused(CalculusStatus.Unsupported, expression, variable, 0, "The derivative order must be a non-negative integer.");
        if (value < Rational.Zero || value.Numerator > MaxOrder)
            return HigherDerivativeResult.Refused(CalculusStatus.Unsupported, expression, variable, 0,
                value < Rational.Zero ? "The derivative order must be a non-negative integer." : "The derivative order exceeds " + MaxOrder.ToString(CultureInfo.InvariantCulture) + ".");
        return Nth(expression, variable, (int)value.Numerator);
    }

    public HigherDerivativeResult Nth(ExpressionNode expression, string variable, int order)
    {
        ArgumentNullException.ThrowIfNull(expression);
        if (string.IsNullOrWhiteSpace(variable)) throw new ArgumentException("A differentiation variable is required.", nameof(variable));
        if (order < 0 || order > MaxOrder)
            return HigherDerivativeResult.Refused(CalculusStatus.Unsupported, expression, variable, order,
                order < 0 ? "The derivative order must be a non-negative integer." : "The derivative order exceeds " + MaxOrder.ToString(CultureInfo.InvariantCulture) + ".");
        if (order == 0) return new(CalculusStatus.Exact, expression, variable, 0, expression, [], [], false);
        var key = (expression.CanonicalForm, variable, order);
        if (useCache && _cache.TryGetValue(key, out var cached)) return cached with { Source = expression, FromCache = true };
        var result = Compute(expression, variable, order);
        if (useCache) _cache[key] = result;
        return result;
    }

    private HigherDerivativeResult Compute(ExpressionNode expression, string variable, int order)
    {
        var chain = new List<DerivativeResult>();
        var conditions = new List<DomainCondition>();
        // A quotient whose denominator varies is repeatedly differentiated as a product with a negative power, so the denominator grows by one power per order
        // instead of being squared each time.
        var current = order >= 3 ? NegativePowers(expression, variable) : expression;
        var first = 1;
        // A Taylor polynomial asks for every order in turn, so the highest exact lower order already in the memo is continued rather than recomputed.
        // Orders below three are differentiated in quotient form, which grows much faster, so only a chain built in negative-power form is continued.
        var lowest = order >= 3 ? 3 : 1;
        var source = expression.CanonicalForm;
        if (useCache && _cache.Where(e => e.Key.Expression == source && e.Key.Variable == variable && e.Key.Order >= lowest && e.Key.Order < order)
                .OrderByDescending(e => e.Key.Order).Select(e => e.Value).FirstOrDefault() is { IsExact: true, Expression: { } known } nearest)
        {
            chain.AddRange(nearest.Chain);
            conditions.AddRange(nearest.Conditions);
            if (IsZero(known)) return nearest with { Order = order, FromCache = false };
            current = order >= 3 ? NegativePowers(known, variable) : known;
            first = nearest.Order + 1;
        }
        for (var step = first; step <= order; step++)
        {
            // Intermediate orders skip the general simplifier, whose cost grows far faster than the expression; folding constants and merging like
            // terms keeps them exact and compact, and the requested order is still simplified in full.
            var intermediate = order >= 3 && _options.Simplify && (step < order || NodeCount(current) > FullSimplifyNodeLimit);
            var next = _engine.Differentiate(current, variable, intermediate ? _options with { Simplify = false } : _options);
            if (intermediate && next.Expression is not null) next = next with { Expression = SpecialValues.Fold(next.Expression) };
            if (next.Expression is null)
                return new(next.Status, expression, variable, order, null, [.. chain], [.. conditions], false, "Differentiation stopped at order " + step.ToString(CultureInfo.InvariantCulture) + ": " + next.Diagnostic);
            chain.Add(next);
            foreach (var condition in next.Conditions)
                if (!conditions.Any(c => c.Relation == condition.Relation && c.Subject.Equals(condition.Subject))) conditions.Add(condition);
            // Like terms are merged at every order; the product rule otherwise doubles the term count each time and a sixth derivative takes minutes.
            var collected = order >= 2 ? LikeTerms.Collect(next.Expression) : next.Expression;
            current = order >= 3 && step < order ? NegativePowers(collected, variable) : collected;
            if (!next.IsExact)
                return new(next.Status, expression, variable, order, current, [.. chain], [.. conditions], false,
                    "Differentiation left unevaluated parts at order " + step.ToString(CultureInfo.InvariantCulture) + ": " + next.Diagnostic);
            // every higher derivative of zero is zero, so a polynomial asked for a very high order stops here
            if (IsZero(current)) break;
        }
        return new(CalculusStatus.Exact, expression, variable, order, current, [.. chain], [.. conditions], false);
    }

    private static ExpressionNode NegativePowers(ExpressionNode node, string variable)
    {
        switch (node)
        {
            case BinaryExpression { Operator: "/" } quotient when Mentions(quotient.Right, variable):
                return Mul(NegativePowers(quotient.Left, variable), Pow(NegativePowers(quotient.Right, variable), Int(-1)));
            case BinaryExpression binary:
                return new BinaryExpression(binary.Operator, NegativePowers(binary.Left, variable), NegativePowers(binary.Right, variable));
            case UnaryExpression unary:
                return new UnaryExpression(unary.Operator, NegativePowers(unary.Operand, variable));
            case FunctionExpression function when function.Name.ToLowerInvariant() is not ("diff" or "limit"):
                return new FunctionExpression(function.Name, [.. function.Arguments.Select(a => NegativePowers(a, variable))]);
            default:
                return node;
        }
    }

    /// <summary>The derivatives of order 0 through <paramref name="maxOrder"/>, stopping early once a derivative is unevaluated or identically zero.</summary>
    public ImmutableArray<DerivativeSequenceRow> Sequence(ExpressionNode expression, string variable, int maxOrder)
    {
        ArgumentNullException.ThrowIfNull(expression);
        if (maxOrder < 0 || maxOrder > MaxOrder) throw new ArgumentOutOfRangeException(nameof(maxOrder));
        var rows = new List<DerivativeSequenceRow> { new(0, expression, true) };
        var current = expression;
        for (var order = 1; order <= maxOrder; order++)
        {
            var next = _engine.Differentiate(current, variable, _options);
            if (next.Expression is null) break;
            rows.Add(new(order, next.Expression, next.IsExact));
            if (!next.IsExact || IsZero(next.Expression)) break;
            current = next.Expression;
        }
        return [.. rows];
    }

    /// <summary>
    /// The generalized Leibniz rule for the n-th derivative of a product: the sum over k of C(n,k) f^(k) g^(n-k). It is built from the derivative
    /// sequences of the two factors, so it can be checked against differentiating the product directly.
    /// </summary>
    public HigherDerivativeResult Leibniz(ExpressionNode f, ExpressionNode g, string variable, int order)
    {
        ArgumentNullException.ThrowIfNull(f);
        ArgumentNullException.ThrowIfNull(g);
        if (order < 0 || order > MaxOrder)
            return HigherDerivativeResult.Refused(CalculusStatus.Unsupported, Mul(f, g), variable, order, "The derivative order must be between 0 and " + MaxOrder.ToString(CultureInfo.InvariantCulture) + ".");
        var source = Mul(f, g);
        var left = Sequence(f, variable, order);
        var right = Sequence(g, variable, order);
        ExpressionNode total = Int(0);
        var conditions = new List<DomainCondition>();
        for (var k = 0; k <= order; k++)
        {
            var a = k < left.Length ? left[k] : null;
            var b = order - k < right.Length ? right[order - k] : null;
            if (a is null || b is null)
            {
                if (a is null && left[^1].Exact && IsZero(left[^1].Expression) || b is null && right[^1].Exact && IsZero(right[^1].Expression)) continue;
                return HigherDerivativeResult.Refused(CalculusStatus.Unevaluated, source, variable, order, "A factor could not be differentiated to order " + order.ToString(CultureInfo.InvariantCulture) + ".");
            }
            if (!a.Exact || !b.Exact)
                return HigherDerivativeResult.Refused(CalculusStatus.Unevaluated, source, variable, order, "A factor has an unevaluated derivative at order " + (a.Exact ? order - k : k).ToString(CultureInfo.InvariantCulture) + ".");
            var term = Mul(Mul(Int((long)Binomial(order, k)), a.Expression), b.Expression);
            total = Add(total, term);
        }
        var simplified = SimplifyKeeping(total, conditions);
        return new(CalculusStatus.Exact, source, variable, order, simplified, [], [.. conditions], false);
    }

    private static BigInteger Binomial(int n, int k)
    {
        BigInteger result = BigInteger.One;
        for (var i = 1; i <= k; i++) result = result * (n - k + i) / i;
        return result;
    }

    /// <summary>The derivative of a given order at a point, kept apart from the question of whether it exists there.</summary>
    public PointDerivativeResult AtPoint(ExpressionNode expression, string variable, ExpressionNode point, int order = 1)
    {
        ArgumentNullException.ThrowIfNull(expression);
        ArgumentNullException.ThrowIfNull(point);
        if (order < 0 || order > MaxOrder)
            return new(CalculusStatus.Unsupported, expression, variable, point, order, PointExistence.Undetermined, null, null, [], "The derivative order must be between 0 and " + MaxOrder.ToString(CultureInfo.InvariantCulture) + ".");
        if (Mentions(point, variable))
            return new(CalculusStatus.Unsupported, expression, variable, point, order, PointExistence.Undetermined, null, null, [], "The point must not mention the differentiation variable.");
        var higher = Nth(expression, variable, order);
        if (higher.Expression is null || !higher.IsExact)
            return new(higher.Status == CalculusStatus.Exact ? CalculusStatus.Unevaluated : higher.Status, expression, variable, point, order, PointExistence.Undetermined, null, null, [], higher.Diagnostic);

        // Every single derivative in the chain records the piecewise boundaries it crossed.
        var boundaryHit = higher.Chain.Any(single => single.BoundaryPoints.Any(b => TryEqual(b, point)));
        var exact = Substitute(higher.Expression, variable, point);
        // Special values are folded and like terms merged first, so a large derivative at a point usually reduces to a number before the general simplifier runs.
        var reduced = LikeTerms.Collect(SpecialValues.Fold(exact));
        var simplifiedExact = TryRational(reduced, out var number) ? Rat(number) : SimplifyKeeping(reduced, []);
        double? approximate = null;
        if (DoubleFunction.TryCompile(higher.Expression, variable, out var compiled, out _) && DoubleFunction.TryCompile(point, "\u0000", out var pointFunction, out _))
        {
            var x = pointFunction(0);
            var value = compiled(x);
            if (double.IsFinite(value)) approximate = value;
        }

        var failed = new List<DomainCondition>();
        foreach (var condition in higher.Conditions)
        {
            if (DoubleFunction.TryCompile(condition.Subject, variable, out var subject, out _) && DoubleFunction.TryCompile(point, "\u0000", out var at, out _))
            {
                var v = subject(at(0));
                var holds = !double.IsNaN(v) && condition.Relation switch
                {
                    DomainRelation.NonZero => v != 0,
                    DomainRelation.Positive => v > 0,
                    DomainRelation.NonNegative => v >= 0,
                    _ => true
                };
                if (!holds) failed.Add(condition);
            }
        }
        var existence = boundaryHit ? PointExistence.BoundaryUndetermined
            : failed.Count > 0 ? PointExistence.FormulaInvalidAtPoint
            : approximate is not null ? PointExistence.Exists : PointExistence.Undetermined;
        var diagnostic = existence switch
        {
            PointExistence.BoundaryUndetermined => "The point is a piecewise boundary. One-sided derivatives are required to decide existence.",
            PointExistence.FormulaInvalidAtPoint => "The derivative formula's validity conditions fail at the point. The derivative may still exist, and a limit of the difference quotient decides it.",
            PointExistence.Undetermined => "The derivative formula did not evaluate to a finite number at the point.",
            _ => null
        };
        var showValue = existence == PointExistence.Exists;
        return new(CalculusStatus.Exact, expression, variable, point, order, existence, showValue ? simplifiedExact : null, showValue ? approximate : null, [.. failed], diagnostic);
    }

    private static bool TryEqual(ExpressionNode a, ExpressionNode b)
    {
        if (a.Equals(b)) return true;
        return TryRational(a, out var x) && TryRational(b, out var y) && x == y;
    }

    /// <summary>
    /// Looks for structure in the derivative sequence: it reaches zero (polynomial-like), it returns to the function after a period (sine, cosine),
    /// or each derivative is a constant multiple of the function (exponential). A pattern is reported only when the symbolic forms match exactly.
    /// </summary>
    public DerivativePattern DetectPattern(ExpressionNode expression, string variable, int maxOrder = 12)
    {
        var rows = Sequence(expression, variable, maxOrder);
        if (rows.Any(static row => !row.Exact)) return new(DerivativePatternKind.None, 0, null, "A derivative in the sequence is unevaluated, so no pattern is claimed.");
        if (rows.Length > 1 && IsZero(rows[^1].Expression) && rows.Length - 1 <= maxOrder)
            return new(DerivativePatternKind.Terminates, rows.Length - 1, null, "The derivative of order " + (rows.Length - 1).ToString(CultureInfo.InvariantCulture) + " is zero.");
        var baseForm = Normal(rows[0].Expression);
        for (var period = 1; period < rows.Length; period++)
            if (Normal(rows[period].Expression) == baseForm)
                return new(DerivativePatternKind.Periodic, period, null, "The derivative of order " + period.ToString(CultureInfo.InvariantCulture) + " equals the function.");
        if (rows.Length > 2 && TryConstantRatio(rows[0].Expression, rows[1].Expression, variable, out var factor))
        {
            var consistent = true;
            for (var order = 1; order < rows.Length && consistent; order++)
                consistent = Normal(rows[order].Expression) == Normal(Mul(factor, rows[order - 1].Expression))
                    || IsZero(SimplifyKeeping(Sub(rows[order].Expression, Mul(factor, rows[order - 1].Expression)), []));
            if (consistent) return new(DerivativePatternKind.Eigenfunction, 1, factor, "Each derivative is the previous one times " + factor.CanonicalForm + ".");
        }
        return new(DerivativePatternKind.None, 0, null, "No termination, period or constant ratio appears in the first " + maxOrder.ToString(CultureInfo.InvariantCulture) + " derivatives.");
    }


    /// <summary>
    /// A rational constant c with g = c f, found by comparing the two at sample points and then confirmed by the caller on exact forms.
    /// Sampling only proposes the candidate; it never decides the pattern.
    /// </summary>
    private static bool TryConstantRatio(ExpressionNode f, ExpressionNode g, string variable, out ExpressionNode factor)
    {
        factor = Int(0);
        if (!DoubleFunction.TryCompile(f, variable, out var fFunction, out _) || !DoubleFunction.TryCompile(g, variable, out var gFunction, out _)) return false;
        double? candidate = null;
        foreach (var x in new[] { 0.37, 0.91, 1.43, 2.17 })
        {
            var denominator = fFunction(x);
            var numerator = gFunction(x);
            if (!double.IsFinite(denominator) || !double.IsFinite(numerator) || Math.Abs(denominator) < 1e-9) continue;
            var ratio = numerator / denominator;
            if (candidate is null) candidate = ratio;
            else if (Math.Abs(candidate.Value - ratio) > 1e-9 * Math.Max(1, Math.Abs(ratio))) return false;
        }
        if (candidate is not { } value || Math.Abs(value) < 1e-12) return false;
        for (var q = 1; q <= 12; q++)
        {
            var p = Math.Round(value * q);
            if (Math.Abs(value - p / q) < 1e-9) { factor = Rat(new Rational(new BigInteger(p), q)); return true; }
        }
        return false;
    }
    private static string Normal(ExpressionNode node) => SymbolicEngine.Canonicalize(node).CanonicalForm;
}
