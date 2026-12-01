using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Verification;

public enum ExpressionEquivalenceStatus { ProvenEquivalent, EquivalentSubjectToConditions, ProvenNonEquivalent, Unknown }
public sealed record EquivalenceCondition(string Predicate, ExpressionNode Expression);

/// <summary>Separates exact evidence, conditional claims, counterexamples, and inconclusive checks.</summary>
public sealed record ExpressionEquivalenceOutcome(
    ExpressionEquivalenceStatus Status,
    string Strategy,
    ExpressionNode Left,
    ExpressionNode Right,
    IReadOnlyList<EquivalenceCondition> Conditions,
    string? LeftWitness = null,
    string? RightWitness = null,
    Derivation? ReductionDerivation = null,
    NumericalCounterexampleResult? NumericalEvidence = null)
{
    public ExpressionEquivalenceOutcome Validate()
    {
        if (!Enum.IsDefined(Status) || string.IsNullOrWhiteSpace(Strategy) || Left is null || Right is null || Conditions is null ||
            Status == ExpressionEquivalenceStatus.ProvenNonEquivalent && (LeftWitness is null || RightWitness is null) ||
            Status != ExpressionEquivalenceStatus.ProvenNonEquivalent && (LeftWitness is not null || RightWitness is not null) ||
            ReductionDerivation is not null && !ReductionDerivation.IsValid ||
            NumericalEvidence is not null && (NumericalEvidence.Validate().Status == CounterexampleSearchStatus.CounterexampleFound) != (Status == ExpressionEquivalenceStatus.ProvenNonEquivalent && Strategy == "seeded-numerical-counterexample"))
            throw new ArgumentException("Expression-equivalence evidence is inconsistent.");
        return this;
    }

    public static ExpressionEquivalenceOutcome Equivalent(string strategy, IReadOnlyList<EquivalenceCondition> conditions, ExpressionNode left, ExpressionNode right, Derivation? reduction = null)
        => new ExpressionEquivalenceOutcome(conditions.Count == 0 ? ExpressionEquivalenceStatus.ProvenEquivalent : ExpressionEquivalenceStatus.EquivalentSubjectToConditions, strategy, left, right, conditions, ReductionDerivation: reduction).Validate();

    public static ExpressionEquivalenceOutcome NonEquivalent(string strategy, ExpressionNode left, ExpressionNode right, string leftWitness, string rightWitness)
        => new ExpressionEquivalenceOutcome(ExpressionEquivalenceStatus.ProvenNonEquivalent, strategy, left, right, [], leftWitness, rightWitness).Validate();

    public static ExpressionEquivalenceOutcome Conditional(string strategy, IReadOnlyList<EquivalenceCondition> conditions, ExpressionNode left, ExpressionNode right, Derivation? reduction = null)
        => new ExpressionEquivalenceOutcome(ExpressionEquivalenceStatus.EquivalentSubjectToConditions, strategy, left, right, conditions, ReductionDerivation: reduction).Validate();

    public static ExpressionEquivalenceOutcome Unknown(string strategy, ExpressionNode left, ExpressionNode right, Derivation? reduction = null)
        => new ExpressionEquivalenceOutcome(ExpressionEquivalenceStatus.Unknown, strategy, left, right, [], ReductionDerivation: reduction).Validate();
}
