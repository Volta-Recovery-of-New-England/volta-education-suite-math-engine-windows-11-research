using System.Collections.Immutable;
using System.Globalization;
using System.Numerics;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Substrate;

/// <summary>
/// A finite set of expressions in canonical form: duplicates removed and members ordered by canonical text. Membership is syntactic;
/// two members that are only mathematically equal stay distinct, which is reported rather than guessed.
/// </summary>
public sealed class FiniteExpressionSet : IEquatable<FiniteExpressionSet>
{
    public static FiniteExpressionSet Empty { get; } = new([]);

    private FiniteExpressionSet(ImmutableArray<ExpressionNode> members) => Members = members;

    public ImmutableArray<ExpressionNode> Members { get; }
    public int Count => Members.Length;

    public static FiniteExpressionSet Of(IEnumerable<ExpressionNode> members)
    {
        ArgumentNullException.ThrowIfNull(members);
        var unique = members.GroupBy(static member => member.CanonicalForm, StringComparer.Ordinal).Select(static group => group.First())
            .OrderBy(static member => member.CanonicalForm, StringComparer.Ordinal);
        return new([.. unique]);
    }

    public bool Contains(ExpressionNode member) => Members.Any(existing => existing.Equals(member));
    public FiniteExpressionSet Union(FiniteExpressionSet other) => Of(Members.Concat(other.Members));
    public FiniteExpressionSet Intersect(FiniteExpressionSet other) => Of(Members.Where(other.Contains));
    public FiniteExpressionSet Difference(FiniteExpressionSet other) => Of(Members.Where(member => !other.Contains(member)));
    public bool IsSubsetOf(FiniteExpressionSet other) => Members.All(other.Contains);

    public bool Equals(FiniteExpressionSet? other) => other is not null && Members.Length == other.Members.Length && Members.Zip(other.Members).All(pair => pair.First.Equals(pair.Second));
    public override bool Equals(object? obj) => obj is FiniteExpressionSet other && Equals(other);
    public override int GetHashCode() => StringComparer.Ordinal.GetHashCode(ToString());
    public override string ToString() => "{" + string.Join(",", Members.Select(static member => member.CanonicalForm)) + "}";
}

/// <summary>One value of a multi-valued result, labelled by the branch policy that selects it and optionally limited to a domain.</summary>
public sealed record BranchValue(string BranchLabel, ExpressionNode Value, DomainSet? ValidOn = null, int Multiplicity = 1);

/// <summary>All values a multi-valued function can take under a policy, with one value optionally marked principal.</summary>
public sealed class MultiValuedResult
{
    private MultiValuedResult(string policyId, ImmutableArray<BranchValue> branches, string? principalLabel)
        => (PolicyId, Branches, PrincipalLabel) = (policyId, branches, principalLabel);

    public string PolicyId { get; }
    public ImmutableArray<BranchValue> Branches { get; }
    public string? PrincipalLabel { get; }

    public static (MultiValuedResult? Result, SubstrateDiagnostic Diagnostic) Create(string policyId, IEnumerable<BranchValue> branches, string? principalLabel = null)
    {
        if (string.IsNullOrWhiteSpace(policyId)) return (null, new(SubstrateRefusalKind.InvalidDescriptor, "policy", "A multi-valued result needs a branch policy id."));
        var list = branches.OrderBy(static branch => branch.BranchLabel, StringComparer.Ordinal).ToImmutableArray();
        if (list.IsEmpty) return (null, new(SubstrateRefusalKind.InvalidDescriptor, policyId, "A multi-valued result needs at least one branch."));
        if (list.Any(static branch => branch.Multiplicity < 1))
            return (null, new(SubstrateRefusalKind.InvalidDescriptor, policyId, "A branch multiplicity must be at least one."));
        if (list.Any(static branch => string.IsNullOrWhiteSpace(branch.BranchLabel)) || list.Select(static branch => branch.BranchLabel).Distinct(StringComparer.Ordinal).Count() != list.Length)
            return (null, new(SubstrateRefusalKind.DuplicateIdentifier, policyId, "Branch labels must be present and distinct."));
        if (principalLabel is not null && list.All(branch => branch.BranchLabel != principalLabel))
            return (null, new(SubstrateRefusalKind.UnknownIdentifier, principalLabel, "The principal label names no branch."));
        return (new(policyId, list, principalLabel), SubstrateDiagnostic.None);
    }

    /// <summary>The number of values counted with multiplicity, for example the degree of a polynomial whose roots are the branches.</summary>
    public int TotalMultiplicity => Branches.Sum(static branch => branch.Multiplicity);

    public BranchValue? Principal => PrincipalLabel is null ? null : Branches.First(branch => branch.BranchLabel == PrincipalLabel);

    /// <summary>The values valid at a rational point; branches without a domain are valid everywhere.</summary>
    public IReadOnlyList<BranchValue> ValidAt(Rational point) => [.. Branches.Where(branch => branch.ValidOn is null || branch.ValidOn.Contains(point))];

    /// <summary>The branch values as a set, discarding labels and domains.</summary>
    public FiniteExpressionSet AsSet() => FiniteExpressionSet.Of(Branches.Select(static branch => branch.Value));
}

/// <summary>Moves between relational conditions on one variable and the interval sets they describe.</summary>
public static class ConditionIntervals
{
    /// <summary>Interval set of the values of <paramref name="variable"/> satisfying the condition, or a refusal naming what is unsupported.</summary>
    public static (IntervalSet? Set, SubstrateDiagnostic Diagnostic) TryToIntervalSet(ExpressionNode condition, string variable)
    {
        var set = Convert(condition, variable);
        return set is null
            ? (null, new(SubstrateRefusalKind.OutsideDomain, condition.CanonicalForm, "The condition is not a boolean combination of comparisons of one variable with rational constants."))
            : (set, SubstrateDiagnostic.None);
    }

    /// <summary>A condition satisfied exactly by the members of the set.</summary>
    public static ExpressionNode ToCondition(IntervalSet set, string variable)
    {
        if (set.IsEmpty) return LiteralExpression.Boolean(false);
        var symbol = new SymbolExpression(variable);
        ExpressionNode? result = null;
        foreach (var interval in set.Intervals)
        {
            ExpressionNode piece;
            if (interval.Lower is null && interval.Upper is null) piece = LiteralExpression.Boolean(true);
            else if (interval.Lower is { } lo && interval.Upper is { } hi && lo == hi) piece = new BinaryExpression("==", symbol, Constant(lo));
            else
            {
                var parts = new List<ExpressionNode>();
                if (interval.Lower is { } lower) parts.Add(new BinaryExpression(interval.LowerClosed ? ">=" : ">", symbol, Constant(lower)));
                if (interval.Upper is { } upper) parts.Add(new BinaryExpression(interval.UpperClosed ? "<=" : "<", symbol, Constant(upper)));
                piece = parts.Aggregate(static (a, b) => new BinaryExpression("and", a, b));
            }
            result = result is null ? piece : new BinaryExpression("or", result, piece);
        }
        return result!;
    }

    private static IntervalSet? Convert(ExpressionNode node, string variable)
    {
        switch (node)
        {
            case LiteralExpression { LiteralKind: LiteralKind.Boolean, Value: var value }:
                return bool.Parse(value) ? IntervalSet.All : IntervalSet.Empty;
            case UnaryExpression { Operator: "!" or "not", Operand: var operand }:
                return Convert(operand, variable)?.Complement();
            case BinaryExpression { Operator: "and" or "&&" } and:
                return Combine(Convert(and.Left, variable), Convert(and.Right, variable), static (a, b) => a.Intersect(b));
            case BinaryExpression { Operator: "or" or "||" } or:
                return Combine(Convert(or.Left, variable), Convert(or.Right, variable), static (a, b) => a.Union(b));
            case BinaryExpression { Operator: "==" or "!=" or "<" or "<=" or ">" or ">=" } comparison:
                return Comparison(comparison, variable);
            default:
                return null;
        }
    }

    private static IntervalSet? Combine(IntervalSet? left, IntervalSet? right, Func<IntervalSet, IntervalSet, IntervalSet> operation)
        => left is null || right is null ? null : operation(left, right);

    private static IntervalSet? Comparison(BinaryExpression comparison, string variable)
    {
        string op;
        Rational value;
        if (comparison.Left is SymbolExpression left && left.Name.Equals(variable, StringComparison.OrdinalIgnoreCase) && TryRational(comparison.Right) is { } right)
            (op, value) = (comparison.Operator, right);
        else if (comparison.Right is SymbolExpression rightSymbol && rightSymbol.Name.Equals(variable, StringComparison.OrdinalIgnoreCase) && TryRational(comparison.Left) is { } leftValue)
            (op, value) = (Reverse(comparison.Operator), leftValue);
        else if (comparison.Left is FunctionExpression { Name: "abs", Arguments.Length: 1 } leftAbs && TryRational(comparison.Right) is { } leftBound)
            return Distance(leftAbs.Arguments[0], comparison.Operator, leftBound, variable);
        else if (comparison.Right is FunctionExpression { Name: "abs", Arguments.Length: 1 } rightAbs && TryRational(comparison.Left) is { } rightBound)
            return Distance(rightAbs.Arguments[0], Reverse(comparison.Operator), rightBound, variable);
        else return null;
        return op switch
        {
            "==" => IntervalSet.Point(value),
            "!=" => IntervalSet.Point(value).Complement(),
            "<" => IntervalSet.Of(RealInterval.Create(null, false, value, false)),
            "<=" => IntervalSet.Of(RealInterval.Create(null, false, value, true)),
            ">" => IntervalSet.Of(RealInterval.Create(value, false, null, false)),
            ">=" => IntervalSet.Of(RealInterval.Create(value, true, null, false)),
            _ => null
        };
    }

    /// <summary>
    /// The values of the variable with |p·x + q| compared with the bound c, for rational p ≠ 0 and q: the distance from x to −q/p compared
    /// with c/|p|. A distance below a negative bound holds nowhere, and a distance at least a negative bound holds everywhere.
    /// </summary>
    private static IntervalSet? Distance(ExpressionNode inner, string op, Rational bound, string variable)
    {
        if (TryLinear(inner, variable) is not (var slope, var intercept) || slope == Rational.Zero) return null;
        var centre = -intercept / slope;
        var radius = bound / (slope < Rational.Zero ? -slope : slope);
        IntervalSet Within(bool closed) => radius < Rational.Zero || radius == Rational.Zero && !closed
            ? IntervalSet.Empty
            : radius == Rational.Zero ? IntervalSet.Point(centre) : IntervalSet.Of(RealInterval.Create(centre - radius, closed, centre + radius, closed));
        IntervalSet Exactly() => radius < Rational.Zero ? IntervalSet.Empty : IntervalSet.Point(centre - radius).Union(IntervalSet.Point(centre + radius));
        return op switch
        {
            "<" => Within(false),
            "<=" => Within(true),
            ">" => Within(true).Complement(),
            ">=" => Within(false).Complement(),
            "==" => Exactly(),
            "!=" => Exactly().Complement(),
            _ => null
        };
    }

    /// <summary>The rational slope and intercept of a node that is linear in the variable with rational coefficients, or null.</summary>
    private static (Rational Slope, Rational Intercept)? TryLinear(ExpressionNode node, string variable)
    {
        if (node is SymbolExpression symbol && symbol.Name.Equals(variable, StringComparison.OrdinalIgnoreCase)) return (Rational.One, Rational.Zero);
        if (TryRational(node) is { } constant) return (Rational.Zero, constant);
        switch (node)
        {
            case UnaryExpression { Operator: "-", Operand: var operand } when TryLinear(operand, variable) is (var s, var i):
                return (-s, -i);
            case BinaryExpression { Operator: "+" or "-" } sum when TryLinear(sum.Left, variable) is (var ls, var li) && TryLinear(sum.Right, variable) is (var rs, var ri):
                return sum.Operator == "+" ? (ls + rs, li + ri) : (ls - rs, li - ri);
            case BinaryExpression { Operator: "*" } product when TryRational(product.Left) is { } factor && TryLinear(product.Right, variable) is (var s, var i):
                return (factor * s, factor * i);
            case BinaryExpression { Operator: "*" } product when TryRational(product.Right) is { } factor && TryLinear(product.Left, variable) is (var s, var i):
                return (factor * s, factor * i);
            case BinaryExpression { Operator: "/" } quotient when TryRational(quotient.Right) is { } divisor && divisor != Rational.Zero && TryLinear(quotient.Left, variable) is (var s, var i):
                return (s / divisor, i / divisor);
            default:
                return null;
        }
    }

    private static string Reverse(string op) => op switch { "<" => ">", "<=" => ">=", ">" => "<", ">=" => "<=", _ => op };

    private static Rational? TryRational(ExpressionNode node)
    {
        switch (node)
        {
            case LiteralExpression { LiteralKind: LiteralKind.Integer, Value: var integer } when BigInteger.TryParse(integer, CultureInfo.InvariantCulture, out var whole):
                return new Rational(whole, 1);
            case LiteralExpression { LiteralKind: LiteralKind.Decimal, Value: var text }:
                return ParseDecimal(text);
            case UnaryExpression { Operator: "-", Operand: var operand }:
                return TryRational(operand) is { } inner ? -inner : null;
            case BinaryExpression { Operator: "/", Left: var numerator, Right: var denominator }
                when TryRational(numerator) is { } top && TryRational(denominator) is { } bottom && bottom != Rational.Zero:
                return top / bottom;
            default:
                return null;
        }
    }

    private static Rational? ParseDecimal(string text)
    {
        var negative = text.StartsWith('-');
        var digits = negative ? text[1..] : text;
        var parts = digits.Split('.');
        if (parts.Length > 2 || !parts.All(static part => part.All(char.IsAsciiDigit)) || parts[0].Length == 0) return null;
        var fraction = parts.Length == 2 ? parts[1] : "";
        if (!BigInteger.TryParse(parts[0] + fraction, CultureInfo.InvariantCulture, out var scaled)) return null;
        var value = new Rational(scaled, BigInteger.Pow(10, fraction.Length));
        return negative ? -value : value;
    }

    private static ExpressionNode Constant(Rational value)
    {
        ExpressionNode Whole(BigInteger number) => number.Sign < 0
            ? new UnaryExpression("-", LiteralExpression.Integer(BigInteger.Negate(number)))
            : LiteralExpression.Integer(number);
        return value.Denominator.IsOne ? Whole(value.Numerator) : new BinaryExpression("/", Whole(value.Numerator), Whole(value.Denominator));
    }
}
