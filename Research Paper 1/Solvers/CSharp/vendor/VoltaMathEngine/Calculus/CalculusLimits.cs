using System.Collections.Immutable;
using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Calculus;

/// <summary>Which side of the approach point a limit is taken from. Limits at infinity have only one side, set by the sign of the infinity.</summary>
public enum LimitDirection { TwoSided, FromLeft, FromRight }

/// <summary>
/// What a limit turned out to be. <see cref="DoesNotExist"/> is a proven statement (the sides disagree, or an infinity has no consistent sign);
/// <see cref="Unknown"/> means no registered strategy decided it. <see cref="OutsideDomain"/> means the expression is undefined on the requested side.
/// </summary>
public enum LimitOutcome { Finite, PositiveInfinity, NegativeInfinity, Oscillatory, DoesNotExist, OutsideDomain, Unknown }

/// <summary>The value of the expression at the approach point itself, which is a separate fact from the limit.</summary>
public enum FunctionValueStatus { Defined, Undefined, Unknown }

public sealed record FunctionValue(FunctionValueStatus Status, ExpressionNode? Value, string? Reason);

/// <summary>A limit problem: the expression, the variable, where it approaches, and from which side.</summary>
public sealed record LimitRequest
{
    private LimitRequest(ExpressionNode expression, string variable, ExpressionNode? point, int infinitySign, LimitDirection direction)
    {
        Expression = expression ?? throw new ArgumentNullException(nameof(expression));
        if (string.IsNullOrWhiteSpace(variable)) throw new ArgumentException("A limit variable is required.", nameof(variable));
        Variable = variable;
        Point = point;
        InfinitySign = infinitySign;
        Direction = direction;
    }

    public ExpressionNode Expression { get; }
    public string Variable { get; }
    /// <summary>The finite approach point, or null when the variable approaches infinity.</summary>
    public ExpressionNode? Point { get; }
    /// <summary>+1 or -1 for approach to plus or minus infinity; 0 for a finite point.</summary>
    public int InfinitySign { get; }
    public LimitDirection Direction { get; }
    public bool IsAtInfinity => Point is null;

    public static LimitRequest At(ExpressionNode expression, string variable, ExpressionNode point, LimitDirection direction = LimitDirection.TwoSided)
    {
        ArgumentNullException.ThrowIfNull(point);
        if (Ex.Mentions(point, variable)) throw new ArgumentException("The approach point must not mention the limit variable.", nameof(point));
        return new(expression, variable, point, 0, direction);
    }

    public static LimitRequest AtInfinity(ExpressionNode expression, string variable, int sign)
    {
        if (sign is not (1 or -1)) throw new ArgumentOutOfRangeException(nameof(sign), "The sign of the infinity must be +1 or -1.");
        return new(expression, variable, null, sign, sign > 0 ? LimitDirection.FromLeft : LimitDirection.FromRight);
    }
}

/// <summary>Bounds on the work a limit evaluation may do.</summary>
public sealed record LimitOptions(int MaxDepth = 10, int MaxLHopitalApplications = 6, int MaxRationalizations = 2);

/// <summary>
/// A limit outcome with the strategy that decided it, the rule at each step and the theorems relied on. Two-sided results keep both one-sided
/// results. The function value at the point is reported separately because an undefined value does not mean the limit fails to exist.
/// </summary>
public sealed record LimitResult(LimitRequest Request, LimitOutcome Outcome, ExpressionNode? Value, CalculusStatus Status, string Strategy,
    ImmutableArray<CalculusRuleStep> Steps, ImmutableArray<TheoremApplication> Theorems, LimitResult? Left, LimitResult? Right,
    FunctionValue? FunctionValue, string? Diagnostic = null)
{
    public bool IsExact => Status == CalculusStatus.Exact;
    public IEnumerable<string> RuleIds => Steps.Select(static s => s.RuleId).Distinct(StringComparer.Ordinal);

    internal static LimitResult Refused(LimitRequest request, CalculusStatus status, string diagnostic)
        => new(request, LimitOutcome.Unknown, null, status, "none", [], [], null, null, null, diagnostic);
}

/// <summary>Evaluates limits symbolically. Anything outside the registered strategies is reported as unknown, never guessed.</summary>
public static class CalculusLimits
{
    public static LimitResult Evaluate(LimitRequest request, LimitOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(request);
        if (CalculusProviders.ForeignProvider(request.Expression) is { } provider)
            return LimitResult.Refused(request, CalculusStatus.ProviderUnavailable, "provider-unavailable:" + provider);
        var active = options ?? new LimitOptions();
        var value = LimitFunctionValue.At(request);
        if (request.IsAtInfinity)
        {
            var only = new LimitSolver(request, request.InfinitySign, active).Run();
            return only with { FunctionValue = null };
        }
        switch (request.Direction)
        {
            case LimitDirection.FromRight: return new LimitSolver(request, 1, active).Run() with { FunctionValue = value };
            case LimitDirection.FromLeft: return new LimitSolver(request, -1, active).Run() with { FunctionValue = value };
        }
        var right = new LimitSolver(request with { }, 1, active).Run();
        var left = new LimitSolver(request with { }, -1, active).Run();
        return Combine(request, left, right, value);
    }

    private static LimitResult Combine(LimitRequest request, LimitResult left, LimitResult right, FunctionValue? value)
    {
        var steps = ImmutableArray.CreateBuilder<CalculusRuleStep>();
        steps.AddRange(left.Steps);
        steps.AddRange(right.Steps);
        var theorems = left.Theorems.AddRange(right.Theorems);
        var strategy = left.Strategy == right.Strategy ? left.Strategy : StrategyRank.Higher(left.Strategy, right.Strategy);
        LimitResult Make(LimitOutcome outcome, ExpressionNode? v, CalculusStatus status, string? diagnostic)
        {
            var all = steps.ToImmutable().Insert(0, new CalculusRuleStep("limit-one-sided", "The two one-sided limits were computed separately and compared.", request.Expression, v));
            return new(request, outcome, v, status, strategy, all, theorems, left, right, value, diagnostic);
        }

        if (left.Outcome == LimitOutcome.Unknown || right.Outcome == LimitOutcome.Unknown)
            return Make(LimitOutcome.Unknown, null, CalculusStatus.Unevaluated, "One side is undetermined: " + (left.Outcome == LimitOutcome.Unknown ? left.Diagnostic : right.Diagnostic));
        if (left.Outcome == LimitOutcome.OutsideDomain && right.Outcome == LimitOutcome.OutsideDomain)
            return Make(LimitOutcome.OutsideDomain, null, CalculusStatus.Exact, "The expression is undefined on both sides of the point.");
        if (left.Outcome == LimitOutcome.OutsideDomain || right.Outcome == LimitOutcome.OutsideDomain)
            return Make(LimitOutcome.DoesNotExist, null, CalculusStatus.Exact,
                "The expression is undefined on the " + (left.Outcome == LimitOutcome.OutsideDomain ? "left" : "right") + " of the point, so only the one-sided limit on the other side can exist.");
        if (left.Outcome == right.Outcome)
        {
            if (left.Outcome == LimitOutcome.Finite)
            {
                if (LimitEquality.SameValue(left.Value!, right.Value!)) return Make(LimitOutcome.Finite, left.Value, CalculusStatus.Exact, null);
                return Make(LimitOutcome.DoesNotExist, null, CalculusStatus.Exact, "The one-sided limits are finite and different: a jump.");
            }
            if (left.Outcome is LimitOutcome.PositiveInfinity or LimitOutcome.NegativeInfinity) return Make(left.Outcome, null, CalculusStatus.Exact, null);
            if (left.Outcome == LimitOutcome.Oscillatory) return Make(LimitOutcome.Oscillatory, null, CalculusStatus.Exact, null);
        }
        return Make(LimitOutcome.DoesNotExist, null, CalculusStatus.Exact, "The one-sided limits do not agree.");
    }
}

internal static class LimitEquality
{
    internal static bool SameValue(ExpressionNode a, ExpressionNode b)
    {
        if (a.Equals(b)) return true;
        if (Ex.TryRational(a, out var x) && Ex.TryRational(b, out var y)) return x == y;
        var difference = Ex.SimplifyKeeping(Ex.Sub(a, b), []);
        return Ex.IsZero(difference);
    }
}

internal static class StrategyRank
{
    private static readonly string[] Order =
    [
        "limit-lhopital", "limit-log-transform", "limit-rationalization", "limit-rational-reduction", "limit-simplification", "limit-squeeze",
        "limit-dominant-term", "limit-infinite-divergence", "limit-piecewise-branch", "limit-direct-substitution"
    ];

    internal static string Higher(string a, string b) => Array.IndexOf(Order, a) is var i && Array.IndexOf(Order, b) is var j && (i < 0 ? int.MaxValue : i) <= (j < 0 ? int.MaxValue : j) ? a : b;

    internal static string Choose(IEnumerable<string> rules)
    {
        var present = rules.ToHashSet(StringComparer.Ordinal);
        return Order.FirstOrDefault(present.Contains) ?? "none";
    }
}
