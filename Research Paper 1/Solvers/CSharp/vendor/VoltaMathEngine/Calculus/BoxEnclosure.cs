using System.Numerics;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Substrate;

namespace VoltaMathEngine.Calculus;

/// <summary>A closed box: one rational interval per variable.</summary>
internal sealed class RationalBox
{
    private readonly Dictionary<string, CertifiedEnclosure> _ranges;

    internal RationalBox(IReadOnlyDictionary<string, CertifiedEnclosure> ranges) => _ranges = new(ranges, StringComparer.Ordinal);

    internal IReadOnlyDictionary<string, CertifiedEnclosure> Ranges => _ranges;

    internal static RationalBox Around(IReadOnlyList<string> variables, IReadOnlyList<Rational> centre, Rational radius) =>
        new(variables.Select((v, i) => (v, new CertifiedEnclosure(centre[i] - radius, centre[i] + radius))).ToDictionary(p => p.v, p => p.Item2));

    internal static RationalBox Point(IReadOnlyList<string> variables, IReadOnlyList<Rational> point) =>
        new(variables.Select((v, i) => (v, CertifiedEnclosure.Exact(point[i]))).ToDictionary(p => p.v, p => p.Item2));

    internal IReadOnlyDictionary<string, Rational> Midpoint => _ranges.ToDictionary(p => p.Key, p => (p.Value.Lower + p.Value.Upper) / new Rational(2, 1), StringComparer.Ordinal);

    internal (RationalBox Left, RationalBox Right) Bisect()
    {
        var widest = _ranges.MaxBy(p => p.Value.Width);
        var mid = (widest.Value.Lower + widest.Value.Upper) / new Rational(2, 1);
        var left = new Dictionary<string, CertifiedEnclosure>(_ranges, StringComparer.Ordinal) { [widest.Key] = new(widest.Value.Lower, mid) };
        var right = new Dictionary<string, CertifiedEnclosure>(_ranges, StringComparer.Ordinal) { [widest.Key] = new(mid, widest.Value.Upper) };
        return (new(left), new(right));
    }
}

/// <summary>
/// A certified enclosure of an expression over a box of several variables, in exact rational interval arithmetic. Sums, differences, products, quotients
/// whose divisor excludes zero and integer powers are exact, so a polynomial at a rational point gives its exact value and an even power keeps its exact lower
/// bound 0. exp, ln, sqrt, sin, cos and tan, rational powers of positive bases and the constants π and e use <see cref="RationalElementaryBounds"/>.
/// Anything else, an unknown symbol, or a division by an interval containing zero gives null, so a bound is either certified or absent.
/// </summary>
internal static class BoxEnclosure
{
    /// <summary>Endpoints whose numerator or denominator exceed this many bits are rounded outward to the grid 2^−64.</summary>
    private const long CompactBits = 512;

    internal static CertifiedEnclosure? Of(ExpressionNode node, RationalBox box) => Eval(node, box.Ranges);

    private static CertifiedEnclosure Compact(CertifiedEnclosure e)
    {
        bool Large(Rational r) => r.Numerator.GetBitLength() > CompactBits || r.Denominator.GetBitLength() > CompactBits;
        if (!Large(e.Lower) && !Large(e.Upper)) return e;
        return new(RationalElementaryBounds.FloorToGrid(e.Lower), RationalElementaryBounds.CeilToGrid(e.Upper));
    }

    private static CertifiedEnclosure? Eval(ExpressionNode node, IReadOnlyDictionary<string, CertifiedEnclosure> box)
    {
        if (Ex.TryRational(node, out var exact)) return CertifiedEnclosure.Exact(exact);
        switch (node)
        {
            case SymbolExpression { Name: var name }:
                return box.TryGetValue(name, out var range) ? range : null;
            case NamedConstantExpression { Name: "pi" or "π" }:
                return RationalElementaryBounds.Pi;
            case NamedConstantExpression { Name: "e" }:
                return RationalElementaryBounds.E;
            case UnaryExpression { Operator: "-", Operand: var operand }:
                return Eval(operand, box) is { } inner ? new(-inner.Upper, -inner.Lower) : null;
            case UnaryExpression { Operator: "+", Operand: var plus }:
                return Eval(plus, box);
            case BinaryExpression { Operator: "^" } power:
                return Power(power, box);
            case BinaryExpression { Operator: var op } binary:
            {
                if (Eval(binary.Left, box) is not { } a || Eval(binary.Right, box) is not { } b) return null;
                var result = op switch
                {
                    "+" => a.Add(b),
                    "-" => a.Subtract(b),
                    "*" => a.Multiply(b),
                    "/" => a.Divide(b),
                    _ => null,
                };
                return result is null ? null : Compact(result);
            }
            case FunctionExpression { Arguments.Length: 1 } function:
                return Eval(function.Arguments[0], box) is { } argument ? Function(function.Name.ToLowerInvariant(), argument) : null;
            default:
                return null;
        }
    }

    private static CertifiedEnclosure? Power(BinaryExpression node, IReadOnlyDictionary<string, CertifiedEnclosure> box)
    {
        if (node.Left is NamedConstantExpression { Name: "e" })
            return Eval(node.Right, box) is { } exponent ? RationalElementaryBounds.Exp(exponent) : null;
        if (Eval(node.Left, box) is not { } b) return null;
        if (Ex.TryRational(node.Right, out var p))
        {
            if (p.Denominator.IsOne && BigInteger.Abs(p.Numerator) <= 64)
            {
                var n = (int)p.Numerator;
                var positive = Compact(RationalElementaryBounds.ExactPower(b, Math.Abs(n)));
                return n >= 0 ? positive : CertifiedEnclosure.Exact(Rational.One).Divide(positive) is { } inverse ? Compact(inverse) : null;
            }
            if (p == new Rational(1, 2)) return RationalElementaryBounds.Sqrt(b);
        }
        // b^y = exp(y ln b) for a base bounded away from zero.
        if (b.Lower <= Rational.Zero || Eval(node.Right, box) is not { } y || RationalElementaryBounds.Ln(b) is not { } log) return null;
        return RationalElementaryBounds.Exp(Compact(y.Multiply(log)));
    }

    private static CertifiedEnclosure? Function(string name, CertifiedEnclosure a) => name switch
    {
        "exp" => RationalElementaryBounds.Exp(a),
        "ln" => RationalElementaryBounds.Ln(a),
        "sqrt" => RationalElementaryBounds.Sqrt(a),
        "sin" => RationalElementaryBounds.Sin(a),
        "cos" => RationalElementaryBounds.Cos(a),
        "tan" => RationalElementaryBounds.Sin(a) is { } s && RationalElementaryBounds.Cos(a) is { } c ? s.Divide(c) : null,
        "abs" => a.Lower >= Rational.Zero ? a : a.Upper <= Rational.Zero ? new(-a.Upper, -a.Lower) : new(Rational.Zero, a.Upper > -a.Lower ? a.Upper : -a.Lower),
        _ => null,
    };
}

internal enum SignTarget
{
    Positive,
    NonNegative,
    Negative,
    NonPositive,
}

internal enum BoxSignOutcome
{
    /// <summary>The condition holds at every point of the box.</summary>
    Proven,
    /// <summary>A point of the box violates the condition; the witness is that point.</summary>
    Refuted,
    /// <summary>Some sub-box has no enclosure (an unsupported function, or a possible division by zero), so nothing is claimed.</summary>
    NoEnclosure,
    /// <summary>The sub-box cap was reached before every sub-box was decided, so nothing is claimed.</summary>
    ResourceLimited,
}

/// <summary>The result of a sign decision on a box. <see cref="Straddle"/> is the last sub-box whose enclosure contained values on both sides of the
/// condition, with that enclosure, when the cap ended the search.</summary>
internal sealed record BoxSignResult(BoxSignOutcome Outcome, IReadOnlyDictionary<string, Rational>? Witness, int BoxesExamined, string Detail,
    RationalBox? Straddle = null, CertifiedEnclosure? StraddleEnclosure = null);

/// <summary>
/// Decides a sign condition of an expression on a box by certified enclosure and bisection of the widest side. A sub-box is settled when its enclosure
/// satisfies the condition, and the condition is refuted only at a point whose own enclosure violates it. When the cap is reached or a sub-box has no
/// enclosure, nothing is claimed: a condition that holds only with equality somewhere, such as x² − 2x + 1 ≥ 0, normally ends resource-limited.
/// </summary>
internal static class BoxSign
{
    internal const int DefaultMaximumBoxes = 4096;

    internal static BoxSignResult Prove(ExpressionNode expression, RationalBox box, SignTarget target, int maximumBoxes = DefaultMaximumBoxes)
    {
        var queue = new Queue<RationalBox>();
        queue.Enqueue(box);
        var examined = 0;
        (RationalBox Box, CertifiedEnclosure Enclosure)? straddle = null;
        while (queue.Count > 0)
        {
            if (examined >= maximumBoxes)
                return new(BoxSignOutcome.ResourceLimited, null, examined, $"{queue.Count} sub-box(es) undecided after {examined} examined", straddle?.Box, straddle?.Enclosure);
            var current = queue.Dequeue();
            examined++;
            if (BoxEnclosure.Of(expression, current) is not { } enclosure)
                return new(BoxSignOutcome.NoEnclosure, null, examined, "no certified enclosure on a sub-box");
            if (Satisfies(enclosure, target)) continue;
            var midpoint = current.Midpoint;
            if (Violates(enclosure, target)) return new(BoxSignOutcome.Refuted, midpoint, examined, "the enclosure of a whole sub-box violates the condition");
            var point = BoxEnclosure.Of(expression, new RationalBox(midpoint.ToDictionary(p => p.Key, p => CertifiedEnclosure.Exact(p.Value))));
            if (point is { } value && Violates(value, target)) return new(BoxSignOutcome.Refuted, midpoint, examined, "the value at a point violates the condition");
            straddle = (current, enclosure);
            var (left, right) = current.Bisect();
            queue.Enqueue(left);
            queue.Enqueue(right);
        }
        return new(BoxSignOutcome.Proven, null, examined, $"every one of {examined} sub-box enclosure(s) satisfies the condition");
    }

    private static bool Satisfies(CertifiedEnclosure e, SignTarget target) => target switch
    {
        SignTarget.Positive => e.Lower > Rational.Zero,
        SignTarget.NonNegative => e.Lower >= Rational.Zero,
        SignTarget.Negative => e.Upper < Rational.Zero,
        _ => e.Upper <= Rational.Zero,
    };

    private static bool Violates(CertifiedEnclosure e, SignTarget target) => target switch
    {
        SignTarget.Positive => e.Upper <= Rational.Zero,
        SignTarget.NonNegative => e.Upper < Rational.Zero,
        SignTarget.Negative => e.Lower >= Rational.Zero,
        _ => e.Lower > Rational.Zero,
    };
}

internal enum LocalDefinitenessOutcome
{
    /// <summary>V(c) = 0 and V &gt; 0 on the box minus c.</summary>
    PositiveDefinite,
    /// <summary>V(c) ≠ 0, or c is not a critical point, or the Hessian at c has a negative diagonal entry: V is not positive definite at c.</summary>
    NotPositiveDefinite,
    Unknown,
}

internal sealed record LocalDefinitenessResult(LocalDefinitenessOutcome Outcome, Rational? Radius, string Detail);

/// <summary>
/// Local positive definiteness of a smooth expression V at a rational point c. V(c) = 0 and ∇V(c) = 0 must come out exactly zero from point enclosures
/// (polynomial parts are exact, and sin 0, cos 0, exp 0 and ln 1 are exact). Then, on the box B = c ± r, every leading principal minor of the interval
/// Hessian must have a positive lower bound. Every matrix in the interval Hessian is then positive definite, and Taylor's theorem with the Lagrange remainder
/// on the convex box gives V(x) = ½ (x − c)ᵀ H(ξ) (x − c) &gt; 0 for x ≠ c in B. Radii 1, 1/2, 1/4, … are tried. Only exp, ln, sqrt, sin, cos and tan may
/// appear, so that finite enclosures of the second derivatives on B mean V is twice continuously differentiable there.
/// </summary>
internal static class LocalDefiniteness
{
    internal const int MaximumDimension = 6;
    private static readonly HashSet<string> Smooth = new(StringComparer.OrdinalIgnoreCase) { "exp", "ln", "sqrt", "sin", "cos", "tan" };

    internal static LocalDefinitenessResult Decide(ExpressionNode v, IReadOnlyList<string> variables, IReadOnlyList<Rational> centre, int halvings = 20)
    {
        if (variables.Count == 0 || variables.Count > MaximumDimension || centre.Count != variables.Count)
            return new(LocalDefinitenessOutcome.Unknown, null, "dimension outside 1 to " + MaximumDimension);
        if (!OnlySmooth(v)) return new(LocalDefinitenessOutcome.Unknown, null, "the expression contains a function that is not known to be smooth");
        var point = RationalBox.Point(variables, centre);
        switch (ExactZero(v, point))
        {
            case false: return new(LocalDefinitenessOutcome.NotPositiveDefinite, null, "V is not zero at the point");
            case null: return new(LocalDefinitenessOutcome.Unknown, null, "V at the point could not be shown to be exactly zero");
        }
        var differentiator = new CalculusDifferentiator();
        var gradient = new ExpressionNode[variables.Count];
        for (var i = 0; i < variables.Count; i++)
        {
            if (Derivative(differentiator, v, variables[i]) is not { } d) return new(LocalDefinitenessOutcome.Unknown, null, $"no exact derivative in {variables[i]}");
            switch (ExactZero(d, point))
            {
                case false: return new(LocalDefinitenessOutcome.NotPositiveDefinite, null, $"the point is not a critical point (dV/d{variables[i]} ≠ 0)");
                case null: return new(LocalDefinitenessOutcome.Unknown, null, $"dV/d{variables[i]} at the point could not be shown to be exactly zero");
            }
            gradient[i] = d;
        }
        var hessian = new ExpressionNode[variables.Count, variables.Count];
        for (var i = 0; i < variables.Count; i++)
            for (var j = i; j < variables.Count; j++)
            {
                if (Derivative(differentiator, gradient[i], variables[j]) is not { } d) return new(LocalDefinitenessOutcome.Unknown, null, "no exact second derivative");
                hessian[i, j] = hessian[j, i] = d;
            }
        for (var i = 0; i < variables.Count; i++)
            if (BoxEnclosure.Of(hessian[i, i], point) is { } diagonal && diagonal.Upper < Rational.Zero)
                return new(LocalDefinitenessOutcome.NotPositiveDefinite, null, $"d²V/d{variables[i]}² < 0 at the point, so V decreases along that axis");

        var radius = Rational.One;
        for (var step = 0; step <= halvings; step++, radius /= new Rational(2, 1))
        {
            var box = RationalBox.Around(variables, centre, radius);
            var entries = new CertifiedEnclosure[variables.Count, variables.Count];
            var enclosed = true;
            for (var i = 0; i < variables.Count && enclosed; i++)
                for (var j = 0; j < variables.Count && enclosed; j++)
                {
                    if (BoxEnclosure.Of(hessian[i, j], box) is { } e) entries[i, j] = e;
                    else enclosed = false;
                }
            if (!enclosed) continue;
            var allPositive = true;
            for (var k = 1; k <= variables.Count && allPositive; k++)
                allPositive = Determinant(entries, k).Lower > Rational.Zero;
            if (allPositive)
                return new(LocalDefinitenessOutcome.PositiveDefinite, radius, $"V(c) = 0, grad V(c) = 0 exactly, and every leading minor of the interval Hessian on c ± {radius} is positive");
        }
        return new(LocalDefinitenessOutcome.Unknown, null, "the interval Hessian was not shown positive definite on any box tried (a degenerate Hessian, such as for x^4 + y^2, needs a higher-order argument)");
    }

    private static ExpressionNode? Derivative(CalculusDifferentiator differentiator, ExpressionNode node, string variable)
    {
        var result = differentiator.Differentiate(node, variable);
        return result.Status == CalculusStatus.Exact ? result.Expression : null;
    }

    /// <summary>True when the point enclosure is exactly [0, 0], false when it excludes 0, null otherwise.</summary>
    private static bool? ExactZero(ExpressionNode node, RationalBox point)
    {
        if (BoxEnclosure.Of(node, point) is not { } e) return null;
        if (e.Lower == Rational.Zero && e.Upper == Rational.Zero) return true;
        return e.Contains(Rational.Zero) ? null : false;
    }

    private static bool OnlySmooth(ExpressionNode node) =>
        node is not FunctionExpression f || Smooth.Contains(f.Name) ? node.Children.All(OnlySmooth) : false;

    /// <summary>The determinant of the leading k×k block by Laplace expansion along the first row, in interval arithmetic.</summary>
    private static CertifiedEnclosure Determinant(CertifiedEnclosure[,] m, int k)
    {
        var rows = Enumerable.Range(0, k).ToArray();
        return Laplace(m, rows, rows);
    }

    private static CertifiedEnclosure Laplace(CertifiedEnclosure[,] m, int[] rows, int[] columns)
    {
        if (rows.Length == 1) return m[rows[0], columns[0]];
        var total = CertifiedEnclosure.Exact(Rational.Zero);
        var restRows = rows[1..];
        for (var c = 0; c < columns.Length; c++)
        {
            var restColumns = columns.Where((_, i) => i != c).ToArray();
            var term = m[rows[0], columns[c]].Multiply(Laplace(m, restRows, restColumns));
            total = c % 2 == 0 ? total.Add(term) : total.Subtract(term);
        }
        return total;
    }
}
