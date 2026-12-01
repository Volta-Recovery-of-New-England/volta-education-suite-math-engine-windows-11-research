namespace VoltaMathEngine.Verification;

public sealed record DerivationVerificationSummary(
    VerificationStatus Status,
    IReadOnlyList<VerificationStatus> IncludedStepStatuses,
    int PrunedBranchCount,
    int UnresolvedBranchCount)
{
    public DerivationVerificationSummary Validate()
    {
        if (!Enum.IsDefined(Status) || IncludedStepStatuses is null || IncludedStepStatuses.Any(value => !Enum.IsDefined(value)) ||
            PrunedBranchCount < 0 || UnresolvedBranchCount < 0)
            throw new ArgumentException("Derivation verification summary is inconsistent.");
        return this;
    }
}

/// <summary>Aggregates child evidence without allowing incomplete or disproven evidence to become verified.</summary>
public static class DerivationVerificationStatusAggregator
{
    public static DerivationVerificationSummary Aggregate(Derivation derivation)
    {
        ArgumentNullException.ThrowIfNull(derivation);
        if (!derivation.IsValid) throw new ArgumentException("Only valid derivations can be aggregated.", nameof(derivation));
        return Create(derivation.Steps.Select(step => step.Verification).ToArray(), 0, 0);
    }

    public static DerivationVerificationSummary Aggregate(HierarchicalDerivation derivation,
        Func<TransformationRecord, VerificationStatus> verifyTransformation)
    {
        ArgumentNullException.ThrowIfNull(derivation);
        ArgumentNullException.ThrowIfNull(verifyTransformation);
        derivation.Validate();
        var statuses = new List<VerificationStatus>();
        var pruned = 0;
        var unresolved = 0;
        void Visit(HierarchicalDerivationNode node)
        {
            statuses.Add(verifyTransformation(node.Transformation));
            foreach (var child in node.Children) Visit(child);
            foreach (var alternative in node.Alternatives)
            {
                switch (alternative.State)
                {
                    case DerivationBranchState.Valid:
                        Visit(alternative.Root);
                        break;
                    case DerivationBranchState.Pruned:
                    case DerivationBranchState.Contradictory:
                        pruned++;
                        break;
                    case DerivationBranchState.Unresolved:
                        unresolved++;
                        statuses.Add(VerificationStatus.Indeterminate);
                        break;
                    default:
                        throw new ArgumentOutOfRangeException(nameof(derivation), "A branch has an unsupported state.");
                }
            }
        }

        Visit(derivation.Root);
        return Create(statuses, pruned, unresolved);
    }

    private static DerivationVerificationSummary Create(IReadOnlyList<VerificationStatus> statuses, int pruned, int unresolved)
    {
        if (statuses.Count == 0) throw new ArgumentException("At least one derivation step is required.", nameof(statuses));
        var aggregate = statuses.Contains(VerificationStatus.VerificationError) ? VerificationStatus.VerificationError
            : statuses.Contains(VerificationStatus.Invalid) ? VerificationStatus.Invalid
            : statuses.Contains(VerificationStatus.Unverified) ? VerificationStatus.Unverified
            : statuses.Contains(VerificationStatus.Indeterminate) ? VerificationStatus.Indeterminate
            : VerificationStatus.Verified;
        return new DerivationVerificationSummary(aggregate, statuses.ToArray(), pruned, unresolved).Validate();
    }
}
