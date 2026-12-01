using System.Collections.Immutable;
using System.Security.Cryptography;
using System.Text;
using VoltaMathEngine.Expressions;
using VoltaMathEngine.Numerics;
using VoltaMathEngine.Symbolics;

namespace VoltaMathEngine.Substrate;

/// <summary>The set of real values a symbol or expression may take, as an interval union with explicit algebra.</summary>
public sealed class DomainSet : IEquatable<DomainSet>
{
    public static DomainSet Reals { get; } = new(IntervalSet.All);
    public static DomainSet None { get; } = new(IntervalSet.Empty);

    public DomainSet(IntervalSet values) => Values = values ?? throw new ArgumentNullException(nameof(values));
    public IntervalSet Values { get; }
    public bool IsEmpty => Values.IsEmpty;

    public DomainSet Intersect(DomainSet other) => new(Values.Intersect(other.Values));
    public DomainSet Union(DomainSet other) => new(Values.Union(other.Values));
    public DomainSet Complement() => new(Values.Complement());
    public DomainSet Difference(DomainSet other) => new(Values.Difference(other.Values));
    public bool Contains(Rational value) => Values.Contains(value);

    /// <summary>The domain implied by restrictions that constrain a single symbol; restrictions on other expressions are returned unapplied.</summary>
    public static (DomainSet Domain, IReadOnlyList<DomainRestriction> Unapplied) FromRestrictions(string symbol, IEnumerable<DomainRestriction> restrictions)
    {
        var domain = Reals;
        var unapplied = new List<DomainRestriction>();
        foreach (var restriction in restrictions)
        {
            if (restriction.Expression is not SymbolExpression target || target.Name != symbol) { unapplied.Add(restriction); continue; }
            domain = domain.Intersect(new DomainSet(restriction.Kind switch
            {
                DomainRestrictionKind.ExcludedZero => IntervalSet.Point(Rational.Zero).Complement(),
                DomainRestrictionKind.Nonnegative => IntervalSet.Of(RealInterval.Create(Rational.Zero, true, null, false)),
                DomainRestrictionKind.Positive => IntervalSet.Of(RealInterval.Create(Rational.Zero, false, null, false)),
                _ => IntervalSet.All
            }));
        }
        return (domain, unapplied);
    }

    public bool Equals(DomainSet? other) => other is not null && Values.Equals(other.Values);
    public override bool Equals(object? obj) => obj is DomainSet other && Equals(other);
    public override int GetHashCode() => Values.GetHashCode();
    public override string ToString() => Values.ToString();
}

/// <summary>A registered branch policy for a multi-valued function. Its id, not its position or label, is its meaning.</summary>
public sealed record BranchPolicyDescriptor(string PolicyId, string FunctionFamily, int SchemaVersion, string Description);

public sealed class BranchPolicyRegistry
{
    public const string PrincipalPolicyId = "principal";
    private readonly Dictionary<string, BranchPolicyDescriptor> policies = new(StringComparer.Ordinal);

    public BranchPolicyRegistry() => policies[PrincipalPolicyId] = new(PrincipalPolicyId, "complex-multivalued", 1, "Principal value with the standard branch cuts.");

    public SubstrateDiagnostic Register(BranchPolicyDescriptor descriptor)
    {
        if (string.IsNullOrWhiteSpace(descriptor.PolicyId) || string.IsNullOrWhiteSpace(descriptor.FunctionFamily) || descriptor.SchemaVersion < 1)
            return new(SubstrateRefusalKind.InvalidDescriptor, descriptor.PolicyId ?? "", "A branch policy needs an id, a function family and a schema version.");
        return policies.TryAdd(descriptor.PolicyId, descriptor)
            ? SubstrateDiagnostic.None
            : new(SubstrateRefusalKind.DuplicateIdentifier, descriptor.PolicyId, "A branch policy id can be registered once.");
    }

    public IReadOnlyList<BranchPolicyDescriptor> List() => [.. policies.Values.OrderBy(static p => p.PolicyId, StringComparer.Ordinal)];

    public bool TryGet(string policyId, out BranchPolicyDescriptor descriptor) => policies.TryGetValue(policyId, out descriptor!);

    /// <summary>Maps the engine's existing convention enum onto a registered policy id.</summary>
    public static string IdFor(ComplexBranchConvention convention) => convention switch
    {
        ComplexBranchConvention.Principal => PrincipalPolicyId,
        _ => throw new ArgumentOutOfRangeException(nameof(convention))
    };
}

/// <summary>Stable, named results that are not ordinary values.</summary>
public enum SpecialOutcomeKind { Undefined, Indeterminate, PositiveInfinity, NegativeInfinity, ComplexInfinity, DomainViolation, BranchCut, Overflow, ProviderUnavailable }

public sealed record SpecialOutcomeDescriptor(SpecialOutcomeKind Kind, string OutcomeId, NumericFailureKind? FailureKind, SymbolicResultStatus ResultStatus);

public static class SpecialOutcomeTaxonomy
{
    private static readonly ImmutableArray<SpecialOutcomeDescriptor> All =
    [
        new(SpecialOutcomeKind.Undefined, "undefined", NumericFailureKind.Undefined, SymbolicResultStatus.Failed),
        new(SpecialOutcomeKind.Indeterminate, "indeterminate", NumericFailureKind.Undefined, SymbolicResultStatus.Incomplete),
        new(SpecialOutcomeKind.PositiveInfinity, "positive-infinity", null, SymbolicResultStatus.Evaluated),
        new(SpecialOutcomeKind.NegativeInfinity, "negative-infinity", null, SymbolicResultStatus.Evaluated),
        new(SpecialOutcomeKind.ComplexInfinity, "complex-infinity", NumericFailureKind.DivisionByZero, SymbolicResultStatus.Failed),
        new(SpecialOutcomeKind.DomainViolation, "domain-violation", NumericFailureKind.Domain, SymbolicResultStatus.Conditional),
        new(SpecialOutcomeKind.BranchCut, "branch-cut", NumericFailureKind.Domain, SymbolicResultStatus.Conditional),
        new(SpecialOutcomeKind.Overflow, "overflow", NumericFailureKind.Overflow, SymbolicResultStatus.Failed),
        new(SpecialOutcomeKind.ProviderUnavailable, "provider-unavailable", NumericFailureKind.Unsupported, SymbolicResultStatus.Incomplete)
    ];

    public static IReadOnlyList<SpecialOutcomeDescriptor> Descriptors => All;

    public static SpecialOutcomeDescriptor Describe(SpecialOutcomeKind kind) => All.First(descriptor => descriptor.Kind == kind);

    public static bool TryFromId(string outcomeId, out SpecialOutcomeDescriptor descriptor)
    {
        descriptor = All.FirstOrDefault(item => item.OutcomeId == outcomeId)!;
        return descriptor is not null;
    }

    /// <summary>Classifies a host double so NaN and infinities become named outcomes rather than leaking through.</summary>
    public static SpecialOutcomeKind? Classify(double value)
        => double.IsNaN(value) ? SpecialOutcomeKind.Undefined
        : double.IsPositiveInfinity(value) ? SpecialOutcomeKind.PositiveInfinity
        : double.IsNegativeInfinity(value) ? SpecialOutcomeKind.NegativeInfinity
        : null;
}

/// <summary>An assumption that cannot hold together with another about the same symbol.</summary>
public sealed record AssumptionContradiction(string Symbol, AssumptionPredicateKind First, AssumptionPredicateKind Second);

/// <summary>Several predicates per symbol, composed by scope. Nothing is overwritten; incompatible predicates are reported.</summary>
public sealed class AssumptionSet
{
    private static readonly (AssumptionPredicateKind A, AssumptionPredicateKind B)[] Incompatible =
        [(AssumptionPredicateKind.Positive, AssumptionPredicateKind.Negative)];

    private readonly ImmutableSortedDictionary<string, ImmutableSortedSet<AssumptionPredicateKind>> bySymbol;

    private readonly ImmutableSortedDictionary<string, ImmutableSortedSet<string>> sources;

    private AssumptionSet(ImmutableSortedDictionary<string, ImmutableSortedSet<AssumptionPredicateKind>> bySymbol, ImmutableSortedDictionary<string, ImmutableSortedSet<string>> sources)
        => (this.bySymbol, this.sources) = (bySymbol, sources);

    public static AssumptionSet Empty { get; } = new(ImmutableSortedDictionary.Create<string, ImmutableSortedSet<AssumptionPredicateKind>>(StringComparer.Ordinal),
        ImmutableSortedDictionary.Create<string, ImmutableSortedSet<string>>(StringComparer.Ordinal));

    private static string SourceKey(string symbol, AssumptionPredicateKind predicate) => symbol + "|" + predicate;

    /// <summary>Where an assumption came from, so a contradiction can name the scopes that disagree. Empty when no source was recorded.</summary>
    public IReadOnlyCollection<string> SourcesOf(string symbol, AssumptionPredicateKind predicate)
        => sources.TryGetValue(SourceKey(symbol, predicate), out var found) ? found : [];

    public IReadOnlyCollection<AssumptionPredicateKind> PredicatesOf(string symbol)
        => bySymbol.TryGetValue(symbol, out var set) ? set : [];

    public AssumptionSet With(string symbol, AssumptionPredicateKind predicate, string? source = null)
    {
        _ = new SymbolExpression(symbol);
        var set = bySymbol.TryGetValue(symbol, out var existing) ? existing : ImmutableSortedSet<AssumptionPredicateKind>.Empty;
        var key = SourceKey(symbol, predicate);
        var recorded = sources.TryGetValue(key, out var known) ? known : ImmutableSortedSet.Create<string>(StringComparer.Ordinal);
        return new(bySymbol.SetItem(symbol, set.Add(predicate)), source is null ? sources : sources.SetItem(key, recorded.Add(source)));
    }

    /// <summary>The outer scope's assumptions plus this scope's. Contradictions are reported, never resolved by order.</summary>
    public (AssumptionSet Composed, IReadOnlyList<AssumptionContradiction> Contradictions) Compose(AssumptionSet inner)
    {
        var merged = this;
        foreach (var (symbol, predicates) in inner.bySymbol)
        foreach (var predicate in predicates)
        {
            merged = merged.With(symbol, predicate);
            foreach (var origin in inner.SourcesOf(symbol, predicate)) merged = merged.With(symbol, predicate, origin);
        }
        return (merged, merged.Contradictions());
    }

    public IReadOnlyList<AssumptionContradiction> Contradictions()
    {
        var found = new List<AssumptionContradiction>();
        foreach (var (symbol, predicates) in bySymbol)
        foreach (var (a, b) in Incompatible)
            if (predicates.Contains(a) && predicates.Contains(b)) found.Add(new(symbol, a, b));
        return found;
    }

    /// <summary>Whether a predicate holds given the stored ones, following implications such as integer implying rational and real.</summary>
    public AssumptionTruthValue Holds(string symbol, AssumptionPredicateKind predicate)
    {
        var known = PredicatesOf(symbol);
        if (known.Any(item => Implies(item, predicate))) return AssumptionTruthValue.True;
        if (known.Any(item => Excludes(item, predicate))) return AssumptionTruthValue.False;
        return AssumptionTruthValue.Unknown;
    }

    /// <summary>Projects to the engine's single-value context using the strongest predicate; the extra predicates are dropped, so this is lossy.</summary>
    public AssumptionContext ToLegacyContext()
    {
        var values = new Dictionary<string, string>(StringComparer.Ordinal);
        foreach (var (symbol, predicates) in bySymbol)
            values[symbol] = predicates.OrderBy(Strength).First().ToString().ToLowerInvariant();
        return new(values);
    }

    private static int Strength(AssumptionPredicateKind kind) => kind switch
    {
        AssumptionPredicateKind.Integer => 0,
        AssumptionPredicateKind.Rational => 1,
        AssumptionPredicateKind.Positive => 2,
        AssumptionPredicateKind.Negative => 2,
        AssumptionPredicateKind.Nonzero => 3,
        AssumptionPredicateKind.Real => 4,
        _ => 5
    };

    private static bool Implies(AssumptionPredicateKind held, AssumptionPredicateKind wanted)
    {
        if (held == wanted) return true;
        return (held, wanted) switch
        {
            (AssumptionPredicateKind.Integer, AssumptionPredicateKind.Rational or AssumptionPredicateKind.Real or AssumptionPredicateKind.Complex) => true,
            (AssumptionPredicateKind.Rational, AssumptionPredicateKind.Real or AssumptionPredicateKind.Complex) => true,
            (AssumptionPredicateKind.Real, AssumptionPredicateKind.Complex) => true,
            (AssumptionPredicateKind.Positive or AssumptionPredicateKind.Negative, AssumptionPredicateKind.Nonzero or AssumptionPredicateKind.Real or AssumptionPredicateKind.Complex) => true,
            _ => false
        };
    }

    private static bool Excludes(AssumptionPredicateKind held, AssumptionPredicateKind wanted)
        => (held == AssumptionPredicateKind.Positive && wanted == AssumptionPredicateKind.Negative)
        || (held == AssumptionPredicateKind.Negative && wanted == AssumptionPredicateKind.Positive);
}

/// <summary>
/// Builds a semantic identity from an expression plus the context that changes its meaning. Branch policy, special-outcome
/// handling and domain are part of identity; presentation choices are not.
/// </summary>
public static class SemanticIdentity
{
    public static string Key(ExpressionNode expression, string branchPolicyId, DomainSet? domain = null, SpecialOutcomeKind? outcome = null)
        => $"{expression.CanonicalForm}|branch={branchPolicyId}|domain={(domain ?? DomainSet.Reals)}|outcome={(outcome is { } kind ? SpecialOutcomeTaxonomy.Describe(kind).OutcomeId : "none")}";

    public static string Hash(string key) => Convert.ToHexString(SHA256.HashData(Encoding.UTF8.GetBytes(key)));
}
