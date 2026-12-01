using System.Collections.Immutable;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Calculus;

/// <summary>What a quadrature provider can do. A request that needs a capability the provider lacks is refused, not approximated.</summary>
[Flags]
public enum QuadratureCapabilities
{
    None = 0,
    FixedPartition = 1,
    Adaptive = 2,
    HighPrecision = 4,
    InfiniteRange = 8,
    EndpointSingular = 16
}

public enum QuadratureMethod { Adaptive, FixedPartition }

/// <summary>Why a quadrature run ended. Only <see cref="Converged"/> and <see cref="FixedRuleCompleted"/> mean the requested work was finished.</summary>
public enum QuadratureTermination
{
    Converged,
    FixedRuleCompleted,
    ToleranceNotReached,
    EvaluationLimit,
    NonFiniteValue,
    UnsupportedRequest,
    Unavailable
}

/// <summary>How much the reported error figure can be trusted: an estimate from refinement, a bound the provider proved, or a certified enclosure.</summary>
public enum QuadratureErrorKind { None, Estimate, Bound, Certified }

/// <summary>
/// One request for the numerical value of a single smooth segment. K decides the segments, the orientation and what the answer means; the provider
/// only evaluates. The source expression travels with the compiled function so a high-precision provider can work from the exact form.
/// </summary>
public sealed record QuadratureRequest(
    ExpressionNode Source,
    string Variable,
    Func<double, double> Function,
    double Lower,
    double Upper,
    QuadratureMethod Method,
    double Tolerance,
    int MaximumEvaluations,
    int PrecisionDigits,
    FixedPartitionPlan? Plan = null);

/// <summary>What a provider returns for one segment.</summary>
public sealed record QuadratureOutcome(
    QuadratureTermination Termination,
    double Value,
    double AchievedError,
    QuadratureErrorKind ErrorKind,
    int Evaluations,
    int Subdivisions,
    int AchievedDigits,
    string Method,
    string? Diagnostic = null)
{
    public bool Finished => Termination is QuadratureTermination.Converged or QuadratureTermination.FixedRuleCompleted;

    public static QuadratureOutcome Refused(QuadratureTermination termination, string diagnostic)
        => new(termination, double.NaN, double.PositiveInfinity, QuadratureErrorKind.None, 0, 0, 0, "none", diagnostic);
}

/// <summary>The seam Group N fills. K never integrates numerically on its own.</summary>
public interface IQuadratureProvider
{
    string ProviderId { get; }
    QuadratureCapabilities Capabilities { get; }
    QuadratureOutcome Integrate(QuadratureRequest request);
}

/// <summary>The default provider: contract-complete and explicitly unavailable.</summary>
public sealed class UnavailableQuadratureProvider : IQuadratureProvider
{
    public static UnavailableQuadratureProvider Instance { get; } = new();

    private UnavailableQuadratureProvider() { }

    public string ProviderId => CalculusStrategyCatalog.QuadratureProvider;
    public QuadratureCapabilities Capabilities => QuadratureCapabilities.None;

    public QuadratureOutcome Integrate(QuadratureRequest request)
        => QuadratureOutcome.Refused(QuadratureTermination.Unavailable, "No numerical quadrature provider is registered, so numerical integration is unavailable.");
}

public enum FixedPartitionRule { Trapezoid, Simpson }

/// <summary>
/// A composite rule written as data: n subintervals of [0, 1] with an exact rational weight at each node. A node at fraction t of the way from a to b
/// carries weight (b - a) times its entry. Because the weights are exact, polynomial exactness can be checked without evaluating any function.
/// </summary>
public sealed record FixedPartitionPlan(FixedPartitionRule Rule, int Subintervals, ImmutableArray<Rational> Fractions, ImmutableArray<Rational> Weights, int OrderOfAccuracy, int ExactDegree, string ErrorBoundFormula)
{
    public static FixedPartitionPlan Create(FixedPartitionRule rule, int subintervals)
    {
        if (subintervals < 1) throw new ArgumentOutOfRangeException(nameof(subintervals), "A fixed partition needs at least one subinterval.");
        if (subintervals > 1_000_000) throw new ArgumentOutOfRangeException(nameof(subintervals), "The partition is larger than the supported bound.");
        if (rule == FixedPartitionRule.Simpson && subintervals % 2 != 0) throw new ArgumentOutOfRangeException(nameof(subintervals), "Simpson's rule needs an even number of subintervals.");
        var n = subintervals;
        var fractions = ImmutableArray.CreateBuilder<Rational>(n + 1);
        var weights = ImmutableArray.CreateBuilder<Rational>(n + 1);
        for (var i = 0; i <= n; i++)
        {
            fractions.Add(new Rational(i, n));
            var interior = i != 0 && i != n;
            if (rule == FixedPartitionRule.Trapezoid) weights.Add(new Rational(interior ? 2 : 1, 2 * n));
            else weights.Add(new Rational(interior ? (i % 2 == 1 ? 4 : 2) : 1, 3 * n));
        }
        return rule == FixedPartitionRule.Trapezoid
            ? new(rule, n, fractions.ToImmutable(), weights.ToImmutable(), 2, 1, "|error| <= (b - a) h^2 / 12 * sup|f''| on [a, b], with h = (b - a) / n; applies only where f'' exists and its supremum is established.")
            : new(rule, n, fractions.ToImmutable(), weights.ToImmutable(), 4, 3, "|error| <= (b - a) h^4 / 180 * sup|f''''| on [a, b], with h = (b - a) / n; applies only where f'''' exists and its supremum is established.");
    }

    /// <summary>The exact value the rule gives for t^k on [0, 1]. Equal to 1/(k+1) exactly when the rule integrates that power without error.</summary>
    public Rational ApplyToPower(int power)
    {
        var total = Rational.Zero;
        for (var i = 0; i < Fractions.Length; i++)
        {
            var term = Weights[i];
            for (var k = 0; k < power; k++) term *= Fractions[i];
            total += term;
        }
        return total;
    }
}
