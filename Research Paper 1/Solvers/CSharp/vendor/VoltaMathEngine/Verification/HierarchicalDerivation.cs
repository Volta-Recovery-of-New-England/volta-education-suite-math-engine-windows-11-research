using VoltaMathEngine.Expressions;

namespace VoltaMathEngine.Verification;

/// <summary>A derivation node that composes existing transformation records into an inspectable tree.</summary>
public sealed record HierarchicalDerivationNode(
    string Id,
    int Order,
    TransformationRecord Transformation,
    IReadOnlyList<HierarchicalDerivationNode> Children,
    IReadOnlyList<DerivationAlternative> Alternatives)
{
    public static HierarchicalDerivationNode Leaf(string id, TransformationRecord transformation)
        => new(id, 1, transformation, [], []);
}

public enum DerivationBranchState { Valid, Pruned, Contradictory, Unresolved }

/// <summary>An alternative continuation records the condition and why it remains or leaves the solution set.</summary>
public sealed record DerivationAlternative(
    string Id,
    HierarchicalDerivationNode Root,
    ExpressionNode? Condition = null,
    DerivationBranchState State = DerivationBranchState.Unresolved,
    string? DecisionEvidence = null);

/// <summary>Validated hierarchical composition over MU1 transformation records.</summary>
public sealed record HierarchicalDerivation(HierarchicalDerivationNode Root, ProvenanceCoverage Coverage = ProvenanceCoverage.Unavailable)
{
    public HierarchicalDerivation Validate()
    {
        ArgumentNullException.ThrowIfNull(Root);
        if (!Enum.IsDefined(Coverage)) throw new ArgumentException("Derivation provenance coverage is invalid.");
        var identifiers = new HashSet<string>(StringComparer.Ordinal);
        ValidateNode(Root, identifiers, true);
        return this;
    }

    public IReadOnlyList<TransformationRecord> LeafTransformations
    {
        get
        {
            Validate();
            var leaves = new List<TransformationRecord>();
            CollectLeaves(Root, leaves);
            return leaves;
        }
    }

    private static void ValidateNode(HierarchicalDerivationNode node, ISet<string> identifiers, bool isRoot)
    {
        ArgumentNullException.ThrowIfNull(node);
        if (string.IsNullOrWhiteSpace(node.Id) || !identifiers.Add(node.Id) || node.Order < 1 || isRoot && node.Order != 1)
            throw new ArgumentException("Derivation node identity or order is invalid.");
        ArgumentNullException.ThrowIfNull(node.Transformation);
        if (node.Transformation.Before is null || node.Transformation.After is null ||
            string.IsNullOrWhiteSpace(node.Transformation.OperationId) || node.Transformation.Assumptions is null)
            throw new ArgumentException("Derivation transformations must retain valid MU1 records.");
        ArgumentNullException.ThrowIfNull(node.Children);
        ArgumentNullException.ThrowIfNull(node.Alternatives);
        ValidateOrderedChildren(node.Children, identifiers);
        foreach (var alternative in node.Alternatives)
        {
            ArgumentNullException.ThrowIfNull(alternative);
            if (string.IsNullOrWhiteSpace(alternative.Id) || !identifiers.Add(alternative.Id))
                throw new ArgumentException("Derivation alternative identities must be stable and unique.");
            if (alternative.Condition is null || !Enum.IsDefined(alternative.State))
                throw new ArgumentException("Derivation branches require a canonical condition and recognized state.");
            if (alternative.State is DerivationBranchState.Pruned or DerivationBranchState.Contradictory or DerivationBranchState.Unresolved &&
                string.IsNullOrWhiteSpace(alternative.DecisionEvidence))
                throw new ArgumentException("Rejected or unresolved branches require evidence explaining their disposition.");
            ValidateNode(alternative.Root, identifiers, true);
        }
    }

    private static void ValidateOrderedChildren(IReadOnlyList<HierarchicalDerivationNode> children, ISet<string> identifiers)
    {
        for (var index = 0; index < children.Count; index++)
        {
            var child = children[index] ?? throw new ArgumentException("Derivation child is required.");
            if (child.Order != index + 1) throw new ArgumentException("Derivation child order must be contiguous.");
            ValidateNode(child, identifiers, false);
        }
    }

    private static void CollectLeaves(HierarchicalDerivationNode node, ICollection<TransformationRecord> leaves)
    {
        if (node.Children.Count == 0 && node.Alternatives.Count == 0) leaves.Add(node.Transformation);
        foreach (var child in node.Children) CollectLeaves(child, leaves);
        foreach (var alternative in node.Alternatives) CollectLeaves(alternative.Root, leaves);
    }
}
