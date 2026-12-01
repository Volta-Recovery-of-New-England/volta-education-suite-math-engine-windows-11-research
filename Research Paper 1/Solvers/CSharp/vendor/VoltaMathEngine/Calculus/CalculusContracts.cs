using System.Collections.Immutable;
using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Calculus;

/// <summary>Whether a theorem hypothesis was established. A theorem name is never offered as justification unless every hypothesis is Verified.</summary>
public enum PrerequisiteStatus { Verified, Disproven, Unknown }

/// <summary>One hypothesis of a theorem, with what established or refuted it.</summary>
public sealed record TheoremPrerequisite(string Hypothesis, PrerequisiteStatus Status, string Evidence);

/// <summary>A theorem relied on by a result, with each hypothesis recorded. The theorem may be cited only when <see cref="IsApplicable"/> holds.</summary>
public sealed record TheoremApplication(string Theorem, ImmutableArray<TheoremPrerequisite> Prerequisites)
{
    public PrerequisiteStatus Status => Prerequisites.Any(static p => p.Status == PrerequisiteStatus.Disproven)
        ? PrerequisiteStatus.Disproven
        : Prerequisites.All(static p => p.Status == PrerequisiteStatus.Verified) ? PrerequisiteStatus.Verified : PrerequisiteStatus.Unknown;

    public bool IsApplicable => Status == PrerequisiteStatus.Verified;
}

public enum DomainRelation { NonZero, Positive, NonNegative, Holds }

/// <summary>A condition under which a calculus result is valid, kept so a simplification can never silently widen the domain.</summary>
public sealed record DomainCondition(ExpressionNode Subject, DomainRelation Relation, string Reason)
{
    public ExpressionNode ToExpression() => Relation switch
    {
        DomainRelation.NonZero => new BinaryExpression("!=", Subject, Ex.Int(0)),
        DomainRelation.Positive => new BinaryExpression(">", Subject, Ex.Int(0)),
        DomainRelation.NonNegative => new BinaryExpression(">=", Subject, Ex.Int(0)),
        _ => Subject
    };
}

/// <summary>One rule application in a calculus derivation: the rule identifier from the strategy catalog, a note, and the expressions it connects.</summary>
public sealed record CalculusRuleStep(string RuleId, string Note, ExpressionNode? Input = null, ExpressionNode? Output = null);

/// <summary>How completely a calculus operation produced its result.</summary>
public enum CalculusStatus
{
    /// <summary>The whole result is an exact expression.</summary>
    Exact,
    /// <summary>Some sub-results are exact and the rest are kept as unevaluated exact calculus objects.</summary>
    PartiallyUnevaluated,
    /// <summary>No registered rule applies; the exact calculus object is preserved.</summary>
    Unevaluated,
    /// <summary>The input is outside the supported forms. This is not a statement about the mathematics.</summary>
    Unsupported,
    /// <summary>A needed engine owned by another group is not registered.</summary>
    ProviderUnavailable
}

public enum CalculusStrategyKind { Limit, Derivative, Antiderivative, DefiniteIntegral, Theorem, CurveAnalysis, Approximation }

public enum StrategyAvailability { Supported, ProviderGated }

/// <summary>One entry of the machine-readable catalog: a strategy, what it needs to hold, and where it is available.</summary>
public sealed record CalculusStrategy(string Id, CalculusStrategyKind Kind, string Preconditions, StrategyAvailability Availability = StrategyAvailability.Supported, string? ProviderId = null);
