using System.Numerics;
using VoltaMathEngine.Numerics;

namespace VoltaMathEngine.Substrate;

public enum PrecisionOperation { Add, Subtract, Multiply, Divide, Power, Transcendental }

/// <summary>A magnitude with the number of significant decimal digits that can be trusted.</summary>
public sealed record PrecisionQuantity(double Magnitude, int TrustedDigits)
{
    public PrecisionQuantity Validate() => TrustedDigits < 0 || double.IsNaN(Magnitude) || double.IsInfinity(Magnitude)
        ? throw new ArgumentException("A precision quantity needs a finite magnitude and non-negative digits.") : this;
}

/// <summary>Tracks trusted digits through arithmetic: products keep the weaker operand, sums lose digits to cancellation.</summary>
public static class PrecisionPropagation
{
    public static int Propagate(PrecisionOperation operation, PrecisionQuantity left, PrecisionQuantity? right = null)
    {
        left.Validate();
        right?.Validate();
        if (operation is PrecisionOperation.Transcendental or PrecisionOperation.Power && right is null) return left.TrustedDigits;
        var weaker = right is null ? left.TrustedDigits : Math.Min(left.TrustedDigits, right.TrustedDigits);
        return operation switch
        {
            PrecisionOperation.Add or PrecisionOperation.Subtract => Math.Max(0, weaker - CancelledDigits(operation, left, right!)),
            _ => weaker
        };
    }

    // Digits lost when the result is much smaller than the larger operand, estimated from the magnitude ratio.
    private static int CancelledDigits(PrecisionOperation operation, PrecisionQuantity left, PrecisionQuantity right)
    {
        var result = operation == PrecisionOperation.Add ? left.Magnitude + right.Magnitude : left.Magnitude - right.Magnitude;
        var largest = Math.Max(Math.Abs(left.Magnitude), Math.Abs(right.Magnitude));
        if (largest == 0) return 0;
        if (result == 0) return int.MaxValue / 2;
        var lost = (int)Math.Floor(Math.Log10(largest / Math.Abs(result)));
        return Math.Max(0, lost);
    }
}

/// <summary>A named rule giving the guard digits to carry for an operation. Selection is by id, not by registration order.</summary>
public sealed record GuardPrecisionPolicy(string PolicyId, int SchemaVersion, Func<PrecisionOperation, int, int> GuardDigits);

public sealed class GuardPrecisionPolicyRegistry
{
    public const string DefaultPolicyId = "fixed-guard";
    private readonly Dictionary<string, GuardPrecisionPolicy> policies = new(StringComparer.Ordinal);

    public GuardPrecisionPolicyRegistry()
    {
        policies[DefaultPolicyId] = new(DefaultPolicyId, 1, static (_, requested) => Math.Max(2, requested / 10));
        policies["cancellation-aware"] = new("cancellation-aware", 1, static (operation, requested) =>
            operation is PrecisionOperation.Subtract or PrecisionOperation.Add ? Math.Max(4, requested / 2) : Math.Max(2, requested / 10));
    }

    public SubstrateDiagnostic Register(GuardPrecisionPolicy policy)
    {
        if (string.IsNullOrWhiteSpace(policy.PolicyId) || policy.SchemaVersion < 1 || policy.GuardDigits is null)
            return new(SubstrateRefusalKind.InvalidDescriptor, policy.PolicyId ?? "", "A guard policy needs an id, a schema version and a rule.");
        return policies.TryAdd(policy.PolicyId, policy)
            ? SubstrateDiagnostic.None
            : new(SubstrateRefusalKind.DuplicateIdentifier, policy.PolicyId, "A guard policy id can be registered once.");
    }

    public IReadOnlyList<string> PolicyIds => [.. policies.Keys.OrderBy(static id => id, StringComparer.Ordinal)];

    /// <summary>The working precision to compute at: requested digits plus the policy's guard digits.</summary>
    public (int WorkingDigits, SubstrateDiagnostic Diagnostic) WorkingPrecision(string policyId, PrecisionOperation operation, int requestedDigits)
    {
        if (!policies.TryGetValue(policyId, out var policy))
            return (requestedDigits, new(SubstrateRefusalKind.UnknownIdentifier, policyId, "No guard policy is registered under this id."));
        if (requestedDigits is < 1 or > 1000)
            return (requestedDigits, new(SubstrateRefusalKind.InvalidDescriptor, "requested", "Requested precision must be between 1 and 1000 digits."));
        return (requestedDigits + Math.Max(0, policy.GuardDigits(operation, requestedDigits)), SubstrateDiagnostic.None);
    }

    /// <summary>Applies a policy to an evaluation context, replacing only its guard digits.</summary>
    public (EvaluationContext Context, SubstrateDiagnostic Diagnostic) Apply(string policyId, PrecisionOperation operation, EvaluationContext context)
    {
        var (working, diagnostic) = WorkingPrecision(policyId, operation, context.RequestedPrecision);
        return diagnostic.IsRefusal ? (context, diagnostic) : (context with { GuardDigits = working - context.RequestedPrecision }, diagnostic);
    }
}

/// <summary>A value kept at full exact precision beside its rounded display form. Capturing never mutates the stored value.</summary>
public sealed record CapturedValue(Rational Stored, string Displayed, int DisplayDigits);

public static class RoundingBoundary
{
    /// <summary>Rounds to a number of decimal places for display only; the stored rational is returned unchanged.</summary>
    public static CapturedValue Capture(Rational value, int decimalPlaces, RoundingPolicy policy)
    {
        if (decimalPlaces is < 0 or > 1000) throw new ArgumentOutOfRangeException(nameof(decimalPlaces));
        var scale = BigInteger.Pow(10, decimalPlaces);
        var scaled = value.Numerator * scale;
        var quotient = BigInteger.DivRem(scaled, value.Denominator, out var remainder);
        if (!remainder.IsZero)
        {
            var twice = BigInteger.Abs(remainder) * 2;
            var half = twice.CompareTo(value.Denominator);
            var away = scaled.Sign;
            var roundAway = policy switch
            {
                RoundingPolicy.TowardZero => false,
                RoundingPolicy.AwayFromZero => half >= 0,
                _ => half > 0 || (half == 0 && !quotient.IsEven)
            };
            if (roundAway) quotient += away;
        }
        var negative = quotient.Sign < 0;
        var digits = BigInteger.Abs(quotient).ToString().PadLeft(decimalPlaces + 1, '0');
        var text = decimalPlaces == 0 ? digits : digits[..^decimalPlaces] + "." + digits[^decimalPlaces..];
        return new(value, (negative ? "-" : "") + text, decimalPlaces);
    }
}

/// <summary>
/// Four independent claims about a computed value. Certification, heuristic estimation, achieved precision and display precision
/// are distinct fields; a heuristic estimate is never reported as certified.
/// </summary>
/// <summary>Why an approximation stopped refining.</summary>
public enum ApproximationTermination { Unspecified, Exact, ReachedRequestedPrecision, BudgetExhausted, CertifiedBound, Diverged }

public sealed record ApproximationQuality
{
    public ApproximationQuality(Rational value, CertifiedEnclosure? certified, double? heuristicError, int achievedDigits, int displayDigits,
        double? residual = null, int? requestedDigits = null, ApproximationTermination termination = ApproximationTermination.Unspecified)
    {
        if (residual is { } remainder && (double.IsNaN(remainder) || double.IsInfinity(remainder) || remainder < 0))
            throw new ArgumentException("A residual must be finite and non-negative.");
        if (requestedDigits is < 1) throw new ArgumentOutOfRangeException(nameof(requestedDigits));
        if (!Enum.IsDefined(termination)) throw new ArgumentOutOfRangeException(nameof(termination));
        Residual = residual;
        RequestedDigits = requestedDigits;
        Termination = termination;
        if (certified is not null && !certified.Contains(value))
            throw new ArgumentException("A certified enclosure must contain the value it certifies.");
        if (heuristicError is { } error && (double.IsNaN(error) || double.IsInfinity(error) || error < 0))
            throw new ArgumentException("A heuristic error estimate must be finite and non-negative.");
        if (achievedDigits < 0 || displayDigits < 0) throw new ArgumentOutOfRangeException(nameof(achievedDigits));
        Value = value;
        Certified = certified;
        HeuristicError = heuristicError;
        AchievedDigits = achievedDigits;
        DisplayDigits = displayDigits;
    }

    public Rational Value { get; }
    public CertifiedEnclosure? Certified { get; }
    public double? HeuristicError { get; }
    public int AchievedDigits { get; }
    public int DisplayDigits { get; }
    public double? Residual { get; }
    public int? RequestedDigits { get; }
    public ApproximationTermination Termination { get; }
    public bool IsCertified => Certified is not null;
    /// <summary>True when a precision was requested and the achieved digits fall short of it.</summary>
    public bool FallsShortOfRequest => RequestedDigits is { } requested && AchievedDigits < requested;

    /// <summary>Changes only how many digits are shown. Value, enclosure, estimate and achieved precision are untouched.</summary>
    public ApproximationQuality WithDisplayDigits(int displayDigits) => new(Value, Certified, HeuristicError, AchievedDigits, displayDigits, Residual, RequestedDigits, Termination);
}
