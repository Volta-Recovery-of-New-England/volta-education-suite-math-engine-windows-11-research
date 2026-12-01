using System.Collections.Immutable;
using System.Globalization;
using VoltaMathEngine.Calculus;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Substrate;

namespace VoltaMathEngine.Optimization.Convex;

/// <summary>Curvature of an expression in a disciplined convex derivation. Constant and affine are both convex and concave.</summary>
internal enum Curvature { Constant, Affine, Convex, Concave, Unknown }

internal static class CurvatureRules
{
    internal static bool IsConvex(this Curvature c) => c is Curvature.Constant or Curvature.Affine or Curvature.Convex;

    internal static bool IsConcave(this Curvature c) => c is Curvature.Constant or Curvature.Affine or Curvature.Concave;

    internal static Curvature Negate(this Curvature c) => c switch { Curvature.Convex => Curvature.Concave, Curvature.Concave => Curvature.Convex, _ => c };

    /// <summary>The curvature of a sum: affine parts do not change it, and convex plus concave is unknown.</summary>
    internal static Curvature Sum(Curvature a, Curvature b) => (a, b) switch
    {
        (Curvature.Unknown, _) or (_, Curvature.Unknown) => Curvature.Unknown,
        (Curvature.Constant, _) => b,
        (_, Curvature.Constant) => a,
        (Curvature.Affine, _) => b,
        (_, Curvature.Affine) => a,
        _ when a == b => a,
        _ => Curvature.Unknown,
    };

    internal static string Word(this Curvature c) => c.ToString().ToLowerInvariant();

    internal static bool TryParse(string text, out Curvature curvature) => Enum.TryParse(text, ignoreCase: true, out curvature) && Enum.IsDefined(curvature);
}

/// <summary>Which signs an expression can take on the domain: a set of negative, zero and positive. All three is an unknown sign.</summary>
internal readonly record struct Sign(bool Negative, bool Zero, bool Positive)
{
    internal static Sign Unknown { get; } = new(true, true, true);
    internal static Sign PositiveOnly { get; } = new(false, false, true);
    internal static Sign NonNegative { get; } = new(false, true, true);
    internal static Sign ZeroOnly { get; } = new(false, true, false);

    internal bool IsNonNegative => !Negative;
    internal bool IsPositive => !Negative && !Zero;
    internal bool IsNonPositive => !Positive;
    internal bool IsNegative => !Positive && !Zero;

    internal static Sign Of(Rational value) => new(value < Rational.Zero, value == Rational.Zero, value > Rational.Zero);

    internal static Sign Of(int sign) => new(sign < 0, sign == 0, sign > 0);

    internal Sign Negate() => new(Positive, Zero, Negative);

    public static Sign operator +(Sign a, Sign b) => new(a.Negative || b.Negative, (a.Zero && b.Zero) || (a.Negative && b.Positive) || (a.Positive && b.Negative), a.Positive || b.Positive);

    public static Sign operator *(Sign a, Sign b) => new((a.Negative && b.Positive) || (a.Positive && b.Negative), a.Zero || b.Zero, (a.Positive && b.Positive) || (a.Negative && b.Negative));

    /// <summary>A short code such as "0+" for nonnegative; the checker parses it back.</summary>
    internal string Code => (Negative ? "-" : "") + (Zero ? "0" : "") + (Positive ? "+" : "") is { Length: > 0 } s ? s : "none";

    internal static bool TryParse(string code, out Sign sign)
    {
        sign = default;
        if (code.Length == 0 || code.Any(static c => c is not ('-' or '0' or '+'))) return false;
        sign = new(code.Contains('-'), code.Contains('0'), code.Contains('+'));
        return true;
    }

    internal string Word => this switch
    {
        { IsPositive: true } => "positive",
        { IsNegative: true } => "negative",
        { Negative: false, Zero: true, Positive: false } => "zero",
        { IsNonNegative: true } => "nonnegative",
        { IsNonPositive: true } => "nonpositive",
        _ => "of unknown sign",
    };
}

/// <summary>One variable's range: an interval whose ends are rational or infinite (null), each open or closed.</summary>
internal sealed record VariableRange(string Name, Rational? Lower, bool LowerClosed, Rational? Upper, bool UpperClosed)
{
    internal static VariableRange Whole(string name) => new(name, null, false, null, false);

    internal bool IsBounded => Lower is not null && Upper is not null;

    internal bool IsWhole => Lower is null && Upper is null;

    internal bool Contains(Rational value) =>
        (Lower is not { } lo || (LowerClosed ? value >= lo : value > lo)) && (Upper is not { } hi || (UpperClosed ? value <= hi : value < hi));

    internal bool ContainsInterior(Rational value) => (Lower is not { } lo || value > lo) && (Upper is not { } hi || value < hi);

    internal string Text
    {
        get
        {
            if (IsWhole) return $"{Name} ∈ ℝ";
            var lower = Lower is { } lo ? (LowerClosed ? "[" : "(") + ConvexText.Number(lo) : "(−∞";
            var upper = Upper is { } hi ? ConvexText.Number(hi) + (UpperClosed ? "]" : ")") : "∞)";
            return $"{Name} ∈ {lower}, {upper}";
        }
    }

    internal VariableRange Tighten(Rational? lower, bool lowerClosed, Rational? upper, bool upperClosed)
    {
        var (lo, loC) = (Lower, LowerClosed);
        if (lower is { } l && (lo is null || l > lo.Value || (l == lo.Value && !lowerClosed))) (lo, loC) = (l, lowerClosed);
        var (hi, hiC) = (Upper, UpperClosed);
        if (upper is { } u && (hi is null || u < hi.Value || (u == hi.Value && !upperClosed))) (hi, hiC) = (u, upperClosed);
        return this with { Lower = lo, LowerClosed = loC, Upper = hi, UpperClosed = hiC };
    }

    /// <summary>A rational point strictly inside the range, preferring small integers.</summary>
    internal Rational InteriorPoint()
    {
        foreach (var candidate in new long[] { 0, 1, -1, 2, -2 })
            if (ContainsInterior(new Rational(candidate, 1))) return new(candidate, 1);
        return (Lower, Upper) switch
        {
            ({ } lo, { } hi) => (lo + hi) / new Rational(2, 1),
            ({ } lo, null) => lo + Rational.One,
            (null, { } hi) => hi - Rational.One,
            _ => Rational.Zero,
        };
    }
}

/// <summary>A sublevel constraint g ≤ 0 (or g &lt; 0) whose g has a convex derivation, so the set it cuts out is convex.</summary>
internal sealed record DomainConstraint(ExpressionNode G, bool Strict, string Text);

/// <summary>
/// The declared domain: a box of variable ranges, intersected with convex sublevel sets and with the sets where an affine symmetric matrix is positive
/// definite. Every part is convex, so the domain is convex. Only a declared domain is accepted; none is assumed.
/// </summary>
internal sealed record ConvexDomain(ImmutableArray<string> Variables, ImmutableArray<VariableRange> Ranges, ImmutableArray<DomainConstraint> Constraints,
    ImmutableArray<MatrixExpression> PositiveDefinite)
{
    internal VariableRange Range(string name) => Ranges.First(r => r.Name == name);

    internal bool IsBox => Constraints.IsEmpty && PositiveDefinite.IsEmpty;

    internal bool IsBounded => Ranges.All(static r => r.IsBounded);

    internal bool IsWhole => IsBox && Ranges.All(static r => r.IsWhole);

    internal string Text
    {
        get
        {
            var parts = Ranges.Select(static r => r.Text).Concat(Constraints.Select(static c => c.Text))
                .Concat(PositiveDefinite.Select(static m => $"{Calculus.Variations.VariationalAlgebra.Text(m)} ≻ 0"));
            return string.Join(", ", parts);
        }
    }

    internal static ConvexDomain Box(IReadOnlyList<VariableRange> ranges) =>
        new([.. ranges.Select(static r => r.Name)], [.. ranges], [], []);

    /// <summary>The closed box of the ranges with finite ends, for interval enclosures. Null when a range is unbounded.</summary>
    internal RationalBox? ClosedBox() => IsBounded
        ? new RationalBox(Ranges.ToDictionary(static r => r.Name, static r => new CertifiedEnclosure(r.Lower!.Value, r.Upper!.Value)))
        : null;
}

/// <summary>An affine expression Σ aᵢ xᵢ + c with rational coefficients.</summary>
internal sealed record AffineForm(ImmutableDictionary<string, Rational> Coefficients, Rational Constant)
{
    internal bool IsConstant => Coefficients.Values.All(static c => c == Rational.Zero);

    internal IEnumerable<string> Variables => Coefficients.Where(static p => p.Value != Rational.Zero).Select(static p => p.Key);

    internal static AffineForm Of(Rational constant) => new(ImmutableDictionary<string, Rational>.Empty.WithComparers(StringComparer.Ordinal), constant);

    private AffineForm Combine(AffineForm other, Rational scale)
    {
        var builder = Coefficients.ToBuilder();
        foreach (var (name, value) in other.Coefficients)
            builder[name] = (builder.TryGetValue(name, out var existing) ? existing : Rational.Zero) + scale * value;
        return new(builder.ToImmutable(), Constant + scale * other.Constant);
    }

    private AffineForm Scale(Rational factor) => new(Coefficients.ToImmutableDictionary(static p => p.Key, p => p.Value * factor, StringComparer.Ordinal), Constant * factor);

    /// <summary>Reads an affine expression in the variables, or null when the expression is not affine with rational coefficients.</summary>
    internal static AffineForm? TryRead(ExpressionNode node, IReadOnlyCollection<string> variables)
    {
        if (Ex.TryRational(node, out var value)) return Of(value);
        switch (node)
        {
            case SymbolExpression { Name: var name } when variables.Contains(name):
                return new(ImmutableDictionary<string, Rational>.Empty.WithComparers(StringComparer.Ordinal).Add(name, Rational.One), Rational.Zero);
            case UnaryExpression { Operator: "-", Operand: var operand }:
                return TryRead(operand, variables)?.Scale(-Rational.One);
            case UnaryExpression { Operator: "+", Operand: var operand }:
                return TryRead(operand, variables);
            case BinaryExpression { Operator: "+" or "-" } sum:
                if (TryRead(sum.Left, variables) is not { } a || TryRead(sum.Right, variables) is not { } b) return null;
                return a.Combine(b, sum.Operator == "+" ? Rational.One : -Rational.One);
            case BinaryExpression { Operator: "*" } product:
                {
                    var left = TryRead(product.Left, variables);
                    var right = TryRead(product.Right, variables);
                    if (left is null || right is null) return null;
                    if (left.IsConstant) return right.Scale(left.Constant);
                    if (right.IsConstant) return left.Scale(right.Constant);
                    return null;
                }
            case BinaryExpression { Operator: "/" } quotient:
                {
                    if (TryRead(quotient.Left, variables) is not { } left || TryRead(quotient.Right, variables) is not { IsConstant: true } right || right.Constant == Rational.Zero) return null;
                    return left.Scale(Rational.One / right.Constant);
                }
            default:
                return null;
        }
    }

    /// <summary>The sign of the form on a box of ranges, from its exact infimum and supremum and whether each is attained.</summary>
    internal Sign SignOn(IReadOnlyList<VariableRange> ranges)
    {
        // Infimum: each term takes its lower end when the coefficient is positive and its upper end when negative.
        var (low, lowFinite, lowAttained) = (Constant, true, true);
        var (high, highFinite, highAttained) = (Constant, true, true);
        foreach (var (name, a) in Coefficients)
        {
            if (a == Rational.Zero) continue;
            var range = ranges.First(r => r.Name == name);
            var (forLow, forLowClosed) = a > Rational.Zero ? (range.Lower, range.LowerClosed) : (range.Upper, range.UpperClosed);
            var (forHigh, forHighClosed) = a > Rational.Zero ? (range.Upper, range.UpperClosed) : (range.Lower, range.LowerClosed);
            if (forLow is { } l) { low += a * l; lowAttained &= forLowClosed; } else lowFinite = false;
            if (forHigh is { } h) { high += a * h; highAttained &= forHighClosed; } else highFinite = false;
        }
        var canBeNegative = !lowFinite || low < Rational.Zero;
        var canBePositive = !highFinite || high > Rational.Zero;
        var canBeZero = (!lowFinite || low < Rational.Zero || (low == Rational.Zero && lowAttained)) && (!highFinite || high > Rational.Zero || (high == Rational.Zero && highAttained));
        return new(canBeNegative, canBeZero, canBePositive);
    }

    internal ExpressionNode ToExpression()
    {
        ExpressionNode result = Ex.Rat(Constant);
        foreach (var (name, a) in Coefficients.OrderBy(static p => p.Key, StringComparer.Ordinal))
            if (a != Rational.Zero) result = Ex.Add(result, Ex.Mul(Ex.Rat(a), Ex.Sym(name)));
        return result;
    }
}

internal static class ConvexText
{
    internal static string Number(Rational value) => value.Denominator.IsOne
        ? value.Numerator.ToString(CultureInfo.InvariantCulture)
        : $"{value.Numerator.ToString(CultureInfo.InvariantCulture)}/{value.Denominator.ToString(CultureInfo.InvariantCulture)}";

    /// <summary>Reads back n or n/d as written by <see cref="Number"/>.</summary>
    internal static bool TryParseNumber(string text, out Rational value)
    {
        value = Rational.Zero;
        var parts = text.Trim().Split('/');
        if (parts.Length is < 1 or > 2) return false;
        if (!System.Numerics.BigInteger.TryParse(parts[0], NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture, out var n)) return false;
        var d = System.Numerics.BigInteger.One;
        if (parts.Length == 2 && (!System.Numerics.BigInteger.TryParse(parts[1], NumberStyles.None, CultureInfo.InvariantCulture, out d) || d.IsZero)) return false;
        value = new Rational(n, d);
        return true;
    }

    internal static string Point(IReadOnlyList<string> variables, IReadOnlyDictionary<string, Rational> point) =>
        string.Join(", ", variables.Select(v => $"{v} = {Number(point[v])}"));
}
